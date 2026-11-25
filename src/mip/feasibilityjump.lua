-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/feasibilityjump.hh, HiGHS 1.16.0. MIT licence.
--
-- The Feasibility Jump heuristic (namespace external_feasibilityjump, which
-- is the table H.external_feasibilityjump).
--
--   local fj = H.external_feasibilityjump
--   local solver = fj.FeasibilityJumpSolver.new(logOptions [, seed [, equalityTolerance
--       [, violationTolerance [, weightUpdateDecay]]]])
--   solver:addVar(vartype, lb, ub, objCoeff)
--   solver:addConstraint(sense, rhs, numCoeffs, rowVarIdxs, rowCoeffs, relax_continuous [, offset])
--       rowVarIdxs and rowCoeffs are vectors and the row starts at offset (0 if left out):
--       the C++ takes pointers
--   solver:solve(initialValues, callback): initialValues is a vector (or nil for nullptr);
--       callback(status) gets an FJStatus table { totalEffort, effortSinceLastImprovement,
--       numVars, solutionObjectiveValue, solution } (solution a vector, or nil for nullptr)
--       and returns fj.Terminate or fj.Continue
--
-- std::mt19937 and std::uniform_real_distribution<double>(0, 1) are carried
-- over bit for bit (the latter as libstdc++'s generate_canonical computes it:
-- two draws of 32 bits), so a seed gives the same run as in HiGHS.
-- The template parameters F of setValue and forEachVarMove are Lua functions.
-- The size_t counters are numbers; effortAtLastLogging starts at
-- -kMinEffortToLogging, where the C++ wraps around, which gives the same
-- comparisons. The logging lines (highsLogDev) are dropped.
-- user_terminate also calls H.tick() where it calls the callback: a cancelled
-- solve terminates, as if the callback had said so.
local H = LibILP.highs

local vec, vecNew, vecPush, vecPop, vecResize, vecClear = H.vec, H.vecNew, H.vecPush, H.vecPop, H.vecResize, H.vecClear
local mullo32 = H.u64.mullo32
local bxor, band, bor, rshift, lshift = bit.bxor, bit.band, bit.bor, bit.rshift, bit.lshift
local math_abs, math_min, math_floor, math_ceil = math.abs, math.min, math.floor, math.ceil
local stdmax = H.stdmax
local setmetatable = setmetatable

local TWO32 = 4294967296
local inf = math.huge
local NAN = 0 / 0
local INT_MAX = 2147483647
local INT_MIN = -2147483648
local UINT_MAX = 4294967295

local fj = {}
H.external_feasibilityjump = fj

-- enum RowType
fj.RowType = { Equal = 0, Lte = 1, Gte = 2 }
fj.Equal, fj.Lte, fj.Gte = 0, 1, 2
-- enum VarType
fj.VarType = { Continuous = 0, Integer = 1 }
fj.Continuous, fj.Integer = 0, 1
-- enum CallbackControlFlow
fj.CallbackControlFlow = { Terminate = 0, Continue = 1 }
fj.Terminate, fj.Continue = 0, 1

local Equal, Lte, Gte = 0, 1, 2
local Continuous, Integer = 0, 1
local Terminate = 0

local isfinite = H.isfinite -- (NaN-safe in the game: util/HighsVec)

--------------------------------------------------------------------------
-- std::mt19937
--------------------------------------------------------------------------
local mt19937 = {}
mt19937.__index = mt19937
fj.mt19937 = mt19937

function mt19937.new(seed)
    local mt = {}
    mt[0] = (seed or 5489) % TWO32
    for i = 1, 623 do
        local prev = mt[i - 1]
        local x = bxor(prev, rshift(prev, 30)) % TWO32
        mt[i] = (mullo32(1812433253, x) + i) % TWO32
    end
    return setmetatable({ mt = mt, index = 624 }, mt19937)
end

local function twist(self)
    local mt = self.mt
    for i = 0, 623 do
        local y = band(mt[i], 0x80000000) % TWO32 + band(mt[(i + 1) % 624], 0x7fffffff)
        local v = bxor(mt[(i + 397) % 624], math_floor(y / 2))
        if y % 2 == 1 then v = bxor(v, 0x9908b0df) end
        mt[i] = v % TWO32
    end
    self.index = 0
end

-- operator(): a number in [0, 2^32)
function mt19937:next()
    if self.index >= 624 then twist(self) end
    local y = self.mt[self.index]
    self.index = self.index + 1
    y = bxor(y, rshift(y, 11))
    y = bxor(y, band(lshift(y, 7), 0x9d2c5680))
    y = bxor(y, band(lshift(y, 15), 0xefc60000))
    y = bxor(y, rshift(y, 18))
    return y % TWO32
end

-- std::uniform_real_distribution<double>(0., 1.)(rng), as libstdc++ computes it
local function uniformReal01(rng)
    local sum = rng:next()
    sum = sum + rng:next() * TWO32
    local ret = sum / (TWO32 * TWO32)
    -- if (__ret >= 1) __ret = std::nextafter(1, 0)
    if ret >= 1 then ret = 1 - 2 ^ -53 end
    return ret
end
fj.uniformReal01 = uniformReal01

-- Measures if two doubles are equal within a tolerance
local function eq(a, b, tol) return math_abs(a - b) < tol end
fj.eq = eq

-- struct IdxCoeff
local function newIdxCoeff(idx, coeff) return { idx = idx, coeff = coeff } end
fj.IdxCoeff = { new = newIdxCoeff }

--------------------------------------------------------------------------
-- struct Constraint
--------------------------------------------------------------------------
local Constraint = {}
Constraint.__index = Constraint
fj.Constraint = Constraint

function Constraint.new()
    return setmetatable({ sense = Equal, rhs = 0, coeffs = vec(), weight = 0, incumbentLhs = 0, violatedIdx = 0 },
        Constraint)
end

-- Computes the constraint's contribution to the feasibility score:
-- If the constraint is satisfied by the given LHS value, returns 0.
-- If the constraint is violated by the given LHS value, returns -|lhs-rhs|.
function Constraint:score(lhs)
    if self.sense == Equal then
        return -math_abs(lhs - self.rhs)
    elseif self.sense == Lte then
        return -(stdmax(0., lhs - self.rhs))
    else
        return -(stdmax(0., self.rhs - lhs))
    end
end

-- Constraint.score(c, lhs) for the loops of this file (c is a Constraint):
-- stdmax(0., d) written out with its tests in the same order (isnan(0.) is
-- false: it is left out), then negated
local function cscore(c, lhs)
    local sense = c.sense
    if sense == Equal then return -math_abs(lhs - c.rhs) end
    local d
    if sense == Lte then d = lhs - c.rhs else d = c.rhs - lhs end
    local m = 0.
    if not (d ~= d or (d == 0 and d == 1)) and 0. < d then m = d end
    return -m
end

-- A potential new value for a variable, including its score.
local Move = {}
fj.Move = Move

function Move.undef() return { value = NAN, score = -inf } end

--------------------------------------------------------------------------
-- class Problem
--------------------------------------------------------------------------
-- Stores the MIP problem, an incumbent assignment, and the set of constraints
-- that are violated in the current incumbent assignment. This set is maintained
-- when changes are given to the incumbent assignment using `setValue`.
local Problem = {}
Problem.__index = Problem
fj.Problem = Problem

function Problem.new(equalityTolerance, violationTolerance)
    return setmetatable({
        equalityTolerance = equalityTolerance,
        violationTolerance = violationTolerance,
        vars = vec(),
        constraints = vec(),
        incumbentAssignment = vec(),
        violatedConstraints = vec(),
        usedRelaxContinuous = false,
        nNonzeros = 0,
        incumbentObjective = NAN,
    }, Problem)
end

function Problem:addVar(vartype, lb, ub, objCoeff)
    local idx = self.vars.n
    local var = { vartype = vartype, lb = lb, ub = ub, objectiveCoeff = objCoeff, coeffs = vec() }
    vecPush(self.vars, var)
    vecPush(self.incumbentAssignment, lb)
    return idx
end

function Problem:addConstraint(sense, rhs, numCoeffs, rowVarIdxs, rowCoeffs, relax_continuous, offset)
    offset = offset or 0
    local vars = self.vars
    if relax_continuous ~= 0 then self.usedRelaxContinuous = true end

    -- If we are relaxing continuous variables, an equality needs to be split
    -- into Gte and Lte.
    if relax_continuous > 0 and sense == Equal then
        local anyContinuous = false
        for i = 0, numCoeffs - 1 do
            if vars[rowVarIdxs[offset + i]].vartype == Continuous then
                anyContinuous = true
                break
            end
        end
        if anyContinuous then
            self:addConstraint(Gte, rhs, numCoeffs, rowVarIdxs, rowCoeffs, relax_continuous, offset)
            self:addConstraint(Lte, rhs, numCoeffs, rowVarIdxs, rowCoeffs, relax_continuous, offset)
            return INT_MAX
        end
    end

    local coeffs = vec()
    for i = 0, numCoeffs - 1 do
        local varIdx = rowVarIdxs[offset + i]
        local coeff = rowCoeffs[offset + i]
        if relax_continuous > 0 and vars[varIdx].vartype == Continuous then
            if sense == Lte then
                if coeff >= 0. then
                    rhs = rhs - coeff * vars[varIdx].lb
                else
                    rhs = rhs - coeff * vars[varIdx].ub
                end
            elseif sense == Gte then
                if coeff >= 0. then
                    rhs = rhs - coeff * vars[varIdx].ub
                else
                    rhs = rhs - coeff * vars[varIdx].lb
                end
            else
                return INT_MIN
            end
        else
            vecPush(coeffs, newIdxCoeff(varIdx, coeff))
        end
    end

    if coeffs.n == 0 then
        local ok
        if sense == Lte then
            ok = 0 <= rhs + self.equalityTolerance
        elseif sense == Gte then
            ok = 0 + self.equalityTolerance >= rhs
        else
            ok = eq(0, rhs, self.equalityTolerance)
        end

        return ok and INT_MAX or INT_MIN
    end

    local newConstraintIdx = self.constraints.n
    for k = 0, coeffs.n - 1 do
        local c = coeffs[k]
        vecPush(vars[c.idx].coeffs, newIdxCoeff(newConstraintIdx, c.coeff))
    end

    self.nNonzeros = self.nNonzeros + coeffs.n
    local newConstraint = Constraint.new()
    newConstraint.coeffs = coeffs
    newConstraint.incumbentLhs = NAN
    newConstraint.violatedIdx = -1
    newConstraint.rhs = rhs
    newConstraint.sense = sense
    newConstraint.weight = 1.0

    vecPush(self.constraints, newConstraint)
    return newConstraintIdx
end

function Problem:resetIncumbent(initialValues)
    local vars, constraints = self.vars, self.constraints
    local incumbentAssignment = self.incumbentAssignment
    -- Set the initial values, if given.

    if initialValues then
        for i = 0, vars.n - 1 do incumbentAssignment[i] = initialValues[i] end
    end
    -- std::copy(initialValues, initialValues + vars.size(),
    -- incumbentAssignment);

    -- Reset the incumbent objective.
    self.incumbentObjective = 0
    for i = 0, vars.n - 1 do
        self.incumbentObjective = self.incumbentObjective + vars[i].objectiveCoeff * incumbentAssignment[i]
    end

    -- Reset the constraint LHSs and the violatedConstraints list.
    local violatedConstraints = self.violatedConstraints
    vecClear(violatedConstraints)
    local work = 0 -- (the port's yield point: every 64 rows or 1024 nonzeros)
    for cIdx = 0, constraints.n - 1 do
        local cstr = constraints[cIdx]

        cstr.incumbentLhs = 0.0
        local coeffs = cstr.coeffs
        work = work + 16 + coeffs.n
        if work >= 1024 then
            work = 0
            H.tick()
        end
        for k = 0, coeffs.n - 1 do
            local vc = coeffs[k]
            cstr.incumbentLhs = cstr.incumbentLhs + vc.coeff * incumbentAssignment[vc.idx]
        end

        if cscore(cstr, cstr.incumbentLhs) < -self.violationTolerance then
            cstr.violatedIdx = violatedConstraints.n
            vecPush(violatedConstraints, cIdx)
        else
            cstr.violatedIdx = -1
        end
    end
end

-- Updates a variable assignment for `varIdx` to `newValue`.
-- Takes a function parameter f that receives a LhsModification
-- for every variable/constraint combination (except for `varIdx` itself)
-- where the LHS of the constraint has changed.
-- (the LhsModification { varIdx, constraintIdx, coeff, oldLhs, newLhs } passed
-- to f is one table, filled anew for each call: f gets it by value in C++
-- and keeps no copy)
local lhsModification = { varIdx = 0, constraintIdx = 0, coeff = 0, oldLhs = 0, newLhs = 0 }
function Problem:setValue(varIdx, newValue, f)
    local constraints = self.constraints
    local violatedConstraints = self.violatedConstraints
    local violationTolerance = self.violationTolerance
    local dt = 0
    local steps = 0 -- (inner passes since the last yield point, over all constraints)
    local oldValue = self.incumbentAssignment[varIdx]
    local delta = (newValue - oldValue)
    self.incumbentAssignment[varIdx] = newValue
    self.incumbentObjective = self.incumbentObjective + self.vars[varIdx].objectiveCoeff * delta
    -- printf("Setting v%d to from %g to value %g\n", varIdx, oldValue, newValue);

    -- Update the LHSs of all involved constraints.
    local varCoeffs = self.vars[varIdx].coeffs
    for k = 0, varCoeffs.n - 1 do
        local cstrCoeff = varCoeffs[k]
        local cstr = constraints[cstrCoeff.idx]
        local oldLhs = cstr.incumbentLhs
        local newLhs = oldLhs + cstrCoeff.coeff * delta
        cstr.incumbentLhs = newLhs
        local newCost = cscore(cstr, newLhs)

        -- Add/remove from the violatedConstraints list.
        if newCost < -violationTolerance and cstr.violatedIdx == -1 then
            -- Became violated.
            cstr.violatedIdx = violatedConstraints.n
            vecPush(violatedConstraints, cstrCoeff.idx)
        end
        if newCost >= -violationTolerance and cstr.violatedIdx ~= -1 then
            -- Became satisfied.
            local lastViolatedIdx = violatedConstraints.n - 1
            local lastConstraintIdx = violatedConstraints[lastViolatedIdx]
            local thisViolatedIdx = cstr.violatedIdx
            violatedConstraints[thisViolatedIdx], violatedConstraints[lastViolatedIdx] =
                violatedConstraints[lastViolatedIdx], violatedConstraints[thisViolatedIdx]
            constraints[lastConstraintIdx].violatedIdx = thisViolatedIdx
            cstr.violatedIdx = -1
            vecPop(violatedConstraints)
        end

        -- Now, report the changes in LHS for other variables.
        local cstrCoeffs = cstr.coeffs
        dt = dt + cstrCoeffs.n
        for kk = 0, cstrCoeffs.n - 1 do
            steps = steps + 1
            if steps % 16 == 0 then H.tick() end -- (the port's yield point; before m is filled)
            local varCoeff = cstrCoeffs[kk]
            if varCoeff.idx ~= varIdx then
                local m = lhsModification
                m.varIdx = varCoeff.idx
                m.constraintIdx = cstrCoeff.idx
                m.coeff = varCoeff.coeff
                m.oldLhs = oldLhs
                m.newLhs = newLhs
                f(m)
            end
        end
    end

    return dt
end

local function modifyMove(mod, problem, move)
    local c = problem.constraints[mod.constraintIdx]
    local incumbent = problem.incumbentAssignment[mod.varIdx]
    local oldModifiedLhs = mod.oldLhs + mod.coeff * (move.value - incumbent)
    local oldScoreTerm = c.weight * (cscore(c, oldModifiedLhs) - cscore(c, mod.oldLhs))
    local newModifiedLhs = mod.newLhs + mod.coeff * (move.value - incumbent)
    local newScoreTerm = c.weight * (cscore(c, newModifiedLhs) - cscore(c, mod.newLhs))
    move.score = move.score + (newScoreTerm - oldScoreTerm) -- (move.score += newScoreTerm - oldScoreTerm)
end
fj.modifyMove = modifyMove

--------------------------------------------------------------------------
-- class JumpMove
--------------------------------------------------------------------------
-- Stores current moves and computes updated jump values for
-- the "Jump" move type.
local JumpMove = {}
JumpMove.__index = JumpMove
fj.JumpMove = JumpMove

function JumpMove.new(equalityTolerance)
    return setmetatable({ equalityTolerance = equalityTolerance, moves = vec(), bestShiftBuffer = vec() }, JumpMove)
end

function JumpMove:init(problem)
    -- moves.resize(problem.vars.size()): new moves are value-initialised
    local moves = self.moves
    for i = moves.n, problem.vars.n - 1 do moves[i] = { value = 0, score = 0 } end
    moves.n = problem.vars.n
end

function JumpMove:forEachVarMove(varIdx, f) f(self.moves[varIdx]) end

-- std::sort of std::pair<double, double>: by first, then second
local function pairLess(a, b)
    if a.first ~= b.first then return a.first < b.first end
    return a.second < b.second
end

-- bestShiftBuffer.push_back({ first, second }): the pair table left in the slot
-- by an earlier call is filled again (the buffer's tables are read only here,
-- through their slots, and the sort only permutes them within [0, n))
local function pushShift(buffer, first, second)
    local n = buffer.n
    local item = buffer[n]
    if item then
        item.first, item.second = first, second
    else
        buffer[n] = { first = first, second = second }
    end
    buffer.n = n + 1
end

-- (the constraint's one or two bound pairs: written before they are read)
local constraintBounds = {}

function JumpMove:updateValue(problem, varIdx)
    local equalityTolerance = self.equalityTolerance
    local bestShiftBuffer = self.bestShiftBuffer
    vecClear(bestShiftBuffer)
    local varIncumbentValue = problem.incumbentAssignment[varIdx]
    local var = problem.vars[varIdx]
    local lower = var.lb
    local upper = var.ub
    local currentValue = lower -- can be -inf!

    local currentSlope = 0.0

    local cells = var.coeffs
    for k = 0, cells.n - 1 do
        if k % 512 == 511 then H.tick() end -- (the port's yield point: a long column)
        local cell = cells[k]
        local constraint = problem.constraints[cell.idx]

        local numBounds
        if constraint.sense == Lte then
            constraintBounds[1], constraintBounds[2] = -inf, constraint.rhs
            numBounds = 1
        elseif constraint.sense == Gte then
            constraintBounds[1], constraintBounds[2] = constraint.rhs, inf
            numBounds = 1
        else
            constraintBounds[1], constraintBounds[2] = -inf, constraint.rhs
            constraintBounds[3], constraintBounds[4] = constraint.rhs, inf
            numBounds = 2
        end

        for b = 1, numBounds do
            local boundFirst, boundSecond = constraintBounds[2 * b - 1], constraintBounds[2 * b]
            local residualIncumbent = constraint.incumbentLhs - cell.coeff * varIncumbentValue

            local boundForValidLower, boundForValidUpper
            if cell.coeff < 0. then
                boundForValidLower = boundSecond
                boundForValidUpper = boundFirst
            else
                boundForValidLower = boundFirst
                boundForValidUpper = boundSecond
            end
            local validFirst = ((1.0 / cell.coeff) * (boundForValidLower - residualIncumbent))
            local validSecond = ((1.0 / cell.coeff) * (boundForValidUpper - residualIncumbent))

            if var.vartype == Integer then
                validFirst, validSecond = math_ceil(validFirst - equalityTolerance),
                    math_floor(validSecond + equalityTolerance)
            end

            if validFirst > currentValue then
                currentSlope = currentSlope - constraint.weight
                if validFirst < upper then
                    pushShift(bestShiftBuffer, validFirst, constraint.weight)
                end
            end

            if validSecond <= currentValue then
                currentSlope = currentSlope + constraint.weight
            elseif validSecond < upper then
                pushShift(bestShiftBuffer, validSecond, constraint.weight)
            end
        end
    end

    if isfinite(lower) then pushShift(bestShiftBuffer, lower, 0) end
    if isfinite(upper) then pushShift(bestShiftBuffer, upper, 0) end
    -- std::sort(bestShiftBuffer.begin(), bestShiftBuffer.end()): equal pairs
    -- are interchangeable, so any sort gives the same sequence; it is
    -- libstdc++'s algorithm all the same (H.std_sort, in Lua so that a long
    -- sort can give the frame back)
    H.std_sort(bestShiftBuffer, 0, bestShiftBuffer.n, pairLess)

    -- We only care about relative scores, so can pick an arbitrary start level
    local currentScore = 0.0
    if bestShiftBuffer.n == 0 then
        currentValue = varIncumbentValue
    else
        currentValue = bestShiftBuffer[0].first
    end

    local bestScore = currentScore
    local bestValue = currentValue

    for k = 0, bestShiftBuffer.n - 1 do
        local item = bestShiftBuffer[k]
        currentScore = currentScore + (item.first - currentValue) * currentSlope
        currentSlope = currentSlope + item.second
        currentValue = item.first

        if eq(bestValue, varIncumbentValue, equalityTolerance) or
            (not eq(currentValue, varIncumbentValue, equalityTolerance) and currentScore < bestScore) then
            -- Different to everywhere else (!)
            -- Here the score represents infeasibility (not improvement)
            -- Hence the minimization
            bestScore = currentScore
            bestValue = currentValue
        end

        -- Slope is always increasing, so if we have a valid value, we can quit
        -- as soon as the slope turns nonnegative, since we must already have
        -- visited the minimum.
        if not eq(bestValue, varIncumbentValue, equalityTolerance) and currentSlope >= 0. then break end
    end

    self.moves[varIdx].value = bestValue
end

--------------------------------------------------------------------------
-- class FeasibilityJumpSolver
--------------------------------------------------------------------------
local FeasibilityJumpSolver = {}
FeasibilityJumpSolver.__index = FeasibilityJumpSolver
fj.FeasibilityJumpSolver = FeasibilityJumpSolver

local kLoggingFrequency = 100000 -- Originally 100000
local kLoggingHeaderFrequency = 50

function FeasibilityJumpSolver.new(_logOptions, seed, equalityTolerance, violationTolerance, _weightUpdateDecay)
    if seed == nil then seed = 0 end
    if equalityTolerance == nil then equalityTolerance = 1e-5 end
    if violationTolerance == nil then violationTolerance = 1e-5 end
    if _weightUpdateDecay == nil then _weightUpdateDecay = 1.0 end
    local self = setmetatable({
        problem = Problem.new(equalityTolerance, violationTolerance),
        jumpMove = JumpMove.new(equalityTolerance),

        goodVarsSet = vec(),
        goodVarsSetIdx = vec(),

        rng = nil,

        bestObjective = inf,
        objectiveWeight = 0.0,
        bestViolationScore = math.huge, -- SIZE_MAX
        effortAtLastCallback = 0,
        effortAtLastImprovement = 0,
        effortAtLastLogging = 0,
        totalEffort = 0,

        weightUpdateDecay = 0,
        weightUpdateIncrement = 1.0,

        nBumps = 0,

        need_logging_header = true,

        -- The probability of choosing a random positive-score variable.
        randomVarProbability = 0.001,

        -- The probability of choosing a variable using a random constraint's
        -- non-zero coefficient after updating weights.
        randomCellProbability = 0.01,

        -- The number of moves to evaluate, if there are many positive-score
        -- variables available.
        maxMovesToEvaluate = 25,

        kLoggingFrequency = kLoggingFrequency,
        kLoggingHeaderFrequency = kLoggingHeaderFrequency,
        kMinEffortToLogging = 500 * kLoggingFrequency,
        kMinRelativeObjectiveImprovement = 1e-4,

        logOptions = _logOptions,
    }, FeasibilityJumpSolver)
    self.weightUpdateDecay = _weightUpdateDecay
    self.rng = mt19937.new(seed % TWO32)
    return self
end

function FeasibilityJumpSolver:addVar(vartype, lb, ub, objCoeff)
    vecPush(self.goodVarsSetIdx, -1)
    return self.problem:addVar(vartype, lb, ub, objCoeff)
end

function FeasibilityJumpSolver:addConstraint(sense, rhs, numCoeffs, rowVarIdxs, rowCoeffs, relax_continuous, offset)
    return self.problem:addConstraint(sense, rhs, numCoeffs, rowVarIdxs, rowCoeffs, relax_continuous, offset)
end

function FeasibilityJumpSolver:solve(initialValues, callback)
    local problem = self.problem
    -- (highsLogDev "starting solve": dropped)

    self:init(initialValues)

    self.effortAtLastLogging = -self.kMinEffortToLogging -- Enabling step=0 logging
    local num_logging_lines_since_header = 0
    local step = 0
    while step < INT_MAX do
        H.tick() -- (the port's yield point)
        if self:user_terminate(callback, nil) then break end

        if step % kLoggingFrequency == 0 and self.totalEffort > self.effortAtLastLogging + self.kMinEffortToLogging then
            if self.need_logging_header then
                self:logging(0, true)
                num_logging_lines_since_header = 0
            end
            self:logging(step)
            num_logging_lines_since_header = num_logging_lines_since_header + 1
            self.need_logging_header = num_logging_lines_since_header == kLoggingHeaderFrequency
        end

        if problem.violatedConstraints.n < self.bestViolationScore then
            self.effortAtLastImprovement = self.totalEffort
            self.bestViolationScore = problem.violatedConstraints.n
        end

        if problem.violatedConstraints.n == 0 and problem.incumbentObjective < self.bestObjective then
            local relative_objective_improvement = (self.bestObjective - problem.incumbentObjective) /
                stdmax(1.0, math_abs(problem.incumbentObjective))
            if relative_objective_improvement > self.kMinRelativeObjectiveImprovement then
                self.effortAtLastImprovement = self.totalEffort
                self.bestObjective = problem.incumbentObjective
                if self:user_terminate(callback, problem.incumbentAssignment) then break end
                -- Repeat the header in case user callback logs new solution
                self.need_logging_header = true
            end
        end

        if problem.vars.n == 0 then break end

        local var = self:selectVariable()
        if var == UINT_MAX then break end
        self:doVariableMove(var)
        step = step + 1
    end

    return 0
end

function FeasibilityJumpSolver:logging(step, header)
    -- (the lines of highsLogDev are dropped; the state they keep is not)
    if not header then self.effortAtLastLogging = self.totalEffort end
end

function FeasibilityJumpSolver:init(initialValues)
    local problem = self.problem
    problem:resetIncumbent(initialValues)
    self.jumpMove:init(problem)
    self.totalEffort = self.totalEffort + problem.nNonzeros

    -- Reset the variable scores.
    vecClear(self.goodVarsSet)
    local work = 0 -- (the port's yield point: every 64 columns or 1024 nonzeros)
    for i = 0, problem.vars.n - 1 do
        work = work + 16 + problem.vars[i].coeffs.n
        if work >= 1024 then
            work = 0
            H.tick()
        end
        self:resetMoves(i)
    end
end

-- self:bestMove(varIdx).score without the Move table: the best score starts at
-- -inf (Move.undef()) and takes the one move's score if that is greater
local function bestMoveScore(self, varIdx)
    local bestScore = -inf
    local move = self.jumpMove.moves[varIdx]
    if move.score > bestScore then bestScore = move.score end
    return bestScore
end

function FeasibilityJumpSolver:selectVariable()
    local problem = self.problem
    local rng = self.rng
    local goodVarsSet = self.goodVarsSet
    if goodVarsSet.n ~= 0 then
        if uniformReal01(rng) < self.randomVarProbability then return goodVarsSet[rng:next() % goodVarsSet.n] end

        local sampleSize = math_min(self.maxMovesToEvaluate, goodVarsSet.n)
        self.totalEffort = self.totalEffort + sampleSize

        local bestScore = -inf
        local bestVar = UINT_MAX
        for _ = 0, sampleSize - 1 do
            local setidx = rng:next() % goodVarsSet.n
            local varIdx = goodVarsSet[setidx]
            local moveScore = bestMoveScore(self, varIdx) -- self:bestMove(varIdx).score
            if moveScore > bestScore then
                bestScore = moveScore
                bestVar = varIdx
            end
        end
        return bestVar
    end

    -- Local minimum, update weights.
    self:updateWeights()

    if problem.violatedConstraints.n ~= 0 then
        local cstrIdx = problem.violatedConstraints[rng:next() % problem.violatedConstraints.n]
        local constraint = problem.constraints[cstrIdx]

        if uniformReal01(rng) < self.randomCellProbability then
            return constraint.coeffs[rng:next() % constraint.coeffs.n].idx
        end

        local bestScore = -inf
        local bestVarIdx = UINT_MAX

        local coeffs = constraint.coeffs
        for k = 0, coeffs.n - 1 do
            local cell = coeffs[k]
            local moveScore = bestMoveScore(self, cell.idx) -- self:bestMove(cell.idx).score
            if moveScore > bestScore then
                bestScore = moveScore
                bestVarIdx = cell.idx
            end
        end
        return bestVarIdx
    end

    -- Fallback to random choice.
    return rng:next() % problem.vars.n
end

function FeasibilityJumpSolver:updateWeights()
    local problem = self.problem
    -- (highsLogDev "Reached a local minimum.": dropped)
    self.nBumps = self.nBumps + 1
    local rescaleAllWeights = false
    local dt = 0
    local weightUpdateIncrement = self.weightUpdateIncrement

    if problem.violatedConstraints.n == 0 then
        self.objectiveWeight = self.objectiveWeight + weightUpdateIncrement
        if self.objectiveWeight > 1.0e20 then rescaleAllWeights = true end

        dt = dt + problem.vars.n
        for varIdx = 0, problem.vars.n - 1 do
            if varIdx % 256 == 255 then H.tick() end -- (the port's yield point)
            -- (self:forEachMove(varIdx, f) is f(self.jumpMove.moves[varIdx]): the lambda written out)
            local move = self.jumpMove.moves[varIdx]
            -- -= to align objective minimization with score maximization
            move.score = move.score - weightUpdateIncrement * problem.vars[varIdx].objectiveCoeff *
                (move.value - problem.incumbentAssignment[varIdx])
        end
    else
        local violatedConstraints = problem.violatedConstraints
        for k = 0, violatedConstraints.n - 1 do
            if k % 16 == 15 then H.tick() end -- (the port's yield point)
            local cIdx = violatedConstraints[k]
            local constraint = problem.constraints[cIdx]
            constraint.weight = constraint.weight + weightUpdateIncrement
            if constraint.weight > 1.0e20 then rescaleAllWeights = true end

            local coeffs = constraint.coeffs
            dt = dt + coeffs.n
            for kk = 0, coeffs.n - 1 do
                if kk % 128 == 127 then H.tick() end -- (the port's yield point: a long row)
                local cell = coeffs[kk]
                do -- (self:forEachMove(cell.idx, function(move) ... end), written out)
                    local move = self.jumpMove.moves[cell.idx]
                    local candidateLhs = constraint.incumbentLhs +
                        cell.coeff * (move.value - problem.incumbentAssignment[cell.idx])
                    local diff = weightUpdateIncrement *
                        (cscore(constraint, candidateLhs) - cscore(constraint, constraint.incumbentLhs))
                    move.score = move.score + diff
                end

                self:updateGoodMoves(cell.idx)
            end
        end
    end

    self.weightUpdateIncrement = self.weightUpdateIncrement / self.weightUpdateDecay
    if rescaleAllWeights then
        self.weightUpdateIncrement = self.weightUpdateIncrement * 1.0e-20
        self.objectiveWeight = self.objectiveWeight * 1.0e-20

        for k = 0, problem.constraints.n - 1 do
            local c = problem.constraints[k]
            c.weight = c.weight * 1.0e-20
        end
        dt = dt + problem.constraints.n

        for i = 0, problem.vars.n - 1 do
            if i % 64 == 63 then H.tick() end -- (the port's yield point)
            self:resetMoves(i)
        end
    end

    self.totalEffort = self.totalEffort + dt
end

function FeasibilityJumpSolver:bestMove(varIdx)
    local best = Move.undef()
    -- (self:forEachMove(varIdx, function(move) ... end), written out)
    local move = self.jumpMove.moves[varIdx]
    if move.score > best.score then
        best.value = move.value
        best.score = move.score
    end

    return best
end

function FeasibilityJumpSolver:doVariableMove(varIdx)
    local problem = self.problem
    -- First, we get the best move for the variable;
    local m = self:bestMove(varIdx)
    local newValue = m.value
    -- assert(!isnan(newValue));

    -- Update the incumbent solution.
    self.totalEffort = self.totalEffort + problem:setValue(varIdx, newValue, function(mod)
        -- (self:forEachMove(mod.varIdx, function(move) modifyMove(mod, problem, move) end), written out)
        modifyMove(mod, problem, self.jumpMove.moves[mod.varIdx])
        self:updateGoodMoves(mod.varIdx)
    end)

    self:resetMoves(varIdx)
end

function FeasibilityJumpSolver:updateGoodMoves(varIdx)
    local goodVarsSet, goodVarsSetIdx = self.goodVarsSet, self.goodVarsSetIdx
    local anyGoodMoves = bestMoveScore(self, varIdx) > 0. -- self:bestMove(varIdx).score > 0.
    if anyGoodMoves and goodVarsSetIdx[varIdx] == -1 then
        -- Became good, add to good set.
        goodVarsSetIdx[varIdx] = goodVarsSet.n
        vecPush(goodVarsSet, varIdx)
    elseif not anyGoodMoves and goodVarsSetIdx[varIdx] ~= -1 then
        -- Became bad, remove from good set.
        local lastSetIdx = goodVarsSet.n - 1
        local lastVarIdx = goodVarsSet[lastSetIdx]
        local thisSetIdx = goodVarsSetIdx[varIdx]
        goodVarsSet[thisSetIdx], goodVarsSet[lastSetIdx] = goodVarsSet[lastSetIdx], goodVarsSet[thisSetIdx]
        goodVarsSetIdx[lastVarIdx] = thisSetIdx
        goodVarsSetIdx[varIdx] = -1
        vecPop(goodVarsSet)
    end
end

function FeasibilityJumpSolver:forEachMove(varIdx, f)
    self.jumpMove:forEachVarMove(varIdx, f)

    -- TODO: here, we can add more move types.
    -- upDownMove.forEachVarMove(varIdx, f);
end

function FeasibilityJumpSolver:resetMoves(varIdx)
    local problem = self.problem
    local var = problem.vars[varIdx]
    self.totalEffort = self.totalEffort + var.coeffs.n
    self.jumpMove:updateValue(problem, varIdx)

    local objectiveWeight = self.objectiveWeight
    do -- (self:forEachMove(varIdx, function(move) ... end), written out)
        local move = self.jumpMove.moves[varIdx]
        move.score = 0.0
        -- -= to align objective minimization with score maximization
        move.score = move.score - objectiveWeight * var.objectiveCoeff *
            (move.value - problem.incumbentAssignment[varIdx])

        local cells = var.coeffs
        for k = 0, cells.n - 1 do
            if k % 512 == 511 then H.tick() end -- (the port's yield point: a long column)
            local cell = cells[k]
            local constraint = problem.constraints[cell.idx]
            local candidateLhs = constraint.incumbentLhs +
                cell.coeff * (move.value - problem.incumbentAssignment[varIdx])
            move.score = move.score +
                constraint.weight * (cscore(constraint, candidateLhs) - cscore(constraint, constraint.incumbentLhs))
        end
    end

    self:updateGoodMoves(varIdx)
end

function FeasibilityJumpSolver:user_terminate(callback, solution)
    local CALLBACK_EFFORT = 500000 -- Originally 500000
    if solution ~= nil or self.totalEffort - self.effortAtLastCallback > CALLBACK_EFFORT then
        -- (highsLogDev "calling user termination.": dropped)
        self.effortAtLastCallback = self.totalEffort

        local status = {
            totalEffort = self.totalEffort,
            effortSinceLastImprovement = self.totalEffort - self.effortAtLastImprovement,

            solution = solution,
            numVars = self.problem.vars.n,
            solutionObjectiveValue = self.problem.incumbentObjective,
        }

        local result = callback(status)
        -- (the port's check for a cancelled solve)
        if H.tick() then result = Terminate end
        if result == Terminate then
            -- (highsLogDev "quitting.": dropped)
            return true
        end
    end
    return false
end
