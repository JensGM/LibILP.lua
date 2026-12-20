-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsLpRelaxation.cpp and HighsLpRelaxation.h, HiGHS 1.16.0. MIT licence.
--
-- The LP relaxation of the MIP, held in a Highs object (lpsolver): the rows
-- of the model and the cuts from the cut pools, row ageing and removal, the
-- LP solves and their status, dual proofs and Farkas certificates, the
-- fractional integers, and the stored basis.
--
-- Calling conventions of this file:
--   H.HighsLpRelaxation.new(mipsolver)   HighsLpRelaxation(const HighsMipSolver& mip)
--   H.HighsLpRelaxation.new(other)       the copy constructor (other a HighsLpRelaxation), also other:copy()
--   H.HighsLpRelaxation.Status.kOptimal ...   enum class Status
--   H.HighsLpRelaxation.LpRow            the private struct LpRow (LpRow.cut(index, cutpoolindex), LpRow.model(index))
--   getRow(row)                          returns len, inds, vals, offset: the row is inds[offset + i],
--                                        vals[offset + i] for i = 0 .. len - 1 (pointers in C++)
--   getDualProof()                       returns inds, vals, rhs, len (the vectors themselves)
--   computeDualProof(globaldomain, upperbound, inds, vals [, extractCliques])   returns ok, rhs
--   computeDualInfProof(globaldomain, inds, vals)                               returns ok, rhs
--       (inds and vals are filled in place, rhs is returned)
--   getCutPool(cut_lower, cut_upper, cut_matrix)   returns num_col, num_cut; the vectors and the
--                                        matrix are filled in place
--   removeCuts(ndelcuts, deletemask), removeCuts(): told apart by the number of arguments
--   resolveLp([domain]), run([resolve_on_error]), setObjectiveLimit([objlim]), setIterationLimit([limit]),
--   performAging([deleteRows]), removeObsoleteRows([notifyPool]), flushDomain(domain [, continuous]):
--       the C++ defaults for what is left out
--   scaledOptimal(status), unscaledPrimalFeasible(status), unscaledDualFeasible(status): static,
--       HighsLpRelaxation.scaledOptimal(status); they also accept being called with a colon
--   playground()                         returns a Playground; Lua has no destructors, so its owner
--                                        calls playground:destroy() where the C++ object goes out
--                                        of scope (~Playground)
--   std::shared_ptr<const HighsBasis>    the HighsBasis table, shared; nil for nullptr
--   fractionalints                       a vector of pairs { first = col, second = value }
--
-- Profiling records (HighsProfiling::solveCall, setSubMip, running) and the
-- logging are dropped, as everywhere in the port. Without mipsolver.timer_
-- the MIP clock reads 0.
local H = LibILP.highs

local vec, vecPush, vecClear, vecResize, vecCopy, vecAssign = H.vec, H.vecPush, H.vecClear, H.vecResize, H.vecCopy,
    H.vecAssign
local HighsCDouble = H.HighsCDouble
local HVector = H.HVector
local HighsSparseVectorSum = H.HighsSparseVectorSum
local HighsHashTable = H.HighsHashTable
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local kHighsTiny = H.kHighsTiny
-- (std::numeric_limits<double>::min)(), as in HighsSparseVectorSum
local kDoubleMin = 2.2250738585072014e-308
local math_abs, math_max, math_floor, math_ceil = math.abs, math.max, math.floor, math.ceil
local stdmax, stdmin = H.stdmax, H.stdmin
local setmetatable, getmetatable, rawequal, type = setmetatable, getmetatable, rawequal, type

local HighsBasisStatus = H.HighsBasisStatus
local HighsModelStatus = H.HighsModelStatus
local HighsStatus = H.HighsStatus
local MatrixFormat = H.MatrixFormat

-- enum class HighsBoundType { kLower, kUpper } (mip/HighsDomainChange.lua)
local kLower = 0
local kUpper = 1

-- A name of another part of the port, read when it is needed.
local function need(name)
    local value = H[name]
    if value == nil then H.notPorted(name) end
    return value
end

-- std::round: halfway cases away from zero
local function round(x)
    if x >= 0 then
        local r = math_floor(x)
        if x - r >= 0.5 then r = r + 1 end
        return r
    end
    local r = math_floor(-x)
    if -x - r >= 0.5 then r = r + 1 end
    return -r
end

-- mipsolver.timer_.read(): 0 without a timer
local function mipTimerRead(mipsolver)
    local timer = mipsolver.timer_
    if timer == nil then return 0 end
    return timer:read()
end

local HighsLpRelaxation = {}
HighsLpRelaxation.__index = HighsLpRelaxation
H.HighsLpRelaxation = HighsLpRelaxation

-- enum class Status
local Status = {
    kNotSet = 0,
    kOptimal = 1,
    kInfeasible = 2,
    kUnscaledDualFeasible = 3,
    kUnscaledPrimalFeasible = 4,
    kUnscaledInfeasible = 5,
    kUnbounded = 6,
    kError = 7,
}
HighsLpRelaxation.Status = Status

--------------------------------------------------------------------------
-- struct LpRow
--------------------------------------------------------------------------
local LpRow = {}
LpRow.__index = LpRow
HighsLpRelaxation.LpRow = LpRow

-- enum Origin { kModel, kCutPool }
LpRow.Origin = { kModel = 0, kCutPool = 1 }
LpRow.kModel = 0
LpRow.kCutPool = 1
local kModel, kCutPool = 0, 1

function LpRow.new(origin, index, age, cutpoolindex)
    return setmetatable({ origin = origin, index = index, age = age, cutpoolindex = cutpoolindex }, LpRow)
end

function LpRow:copy() return LpRow.new(self.origin, self.index, self.age, self.cutpoolindex) end

function LpRow.cut(index, cutpoolindex) return LpRow.new(kCutPool, index, 0, cutpoolindex) end

function LpRow.model(index) return LpRow.new(kModel, index, 0, -1) end

-- void get(const HighsMipSolver& mipsolver, HighsInt& len, const HighsInt*& inds, const double*& vals) const:
-- returns len, inds, vals, offset
function LpRow:get(mipsolver)
    local origin = self.origin
    if origin == kCutPool then
        local len, inds, vals, offset = mipsolver.mipdata_.cutpools[self.cutpoolindex]:getCut(self.index)
        return len, inds, vals, offset or 0
    elseif origin == kModel then
        local len, inds, vals, offset = mipsolver.mipdata_:getRow(self.index)
        return len, inds, vals, offset or 0
    end
end

function LpRow:getRowLen(mipsolver)
    local origin = self.origin
    if origin == kCutPool then
        return mipsolver.mipdata_.cutpools[self.cutpoolindex]:getRowLength(self.index)
    elseif origin == kModel then
        return mipsolver.mipdata_.ARstart_[self.index + 1] - mipsolver.mipdata_.ARstart_[self.index]
    end

    return -1
end

function LpRow:isIntegral(mipsolver)
    local origin = self.origin
    if origin == kCutPool then
        return mipsolver.mipdata_.cutpools[self.cutpoolindex]:cutIsIntegral(self.index)
    elseif origin == kModel then
        return mipsolver.mipdata_.rowintegral[self.index]
    end

    return false
end

function LpRow:getMaxAbsVal(mipsolver)
    local origin = self.origin
    if origin == kCutPool then
        return mipsolver.mipdata_.cutpools[self.cutpoolindex]:getMaxAbsCutCoef(self.index)
    elseif origin == kModel then
        return mipsolver.mipdata_.maxAbsRowCoef[self.index]
    end

    return 0.0
end

--------------------------------------------------------------------------
-- class Playground
--------------------------------------------------------------------------
local Playground = {}
Playground.__index = Playground
HighsLpRelaxation.Playground = Playground

function Playground.new(lp) return setmetatable({ lp = lp, iterateStored = false }, Playground) end

function Playground:solveLp(localdom)
    local lp = self.lp
    if self.iterateStored then
        lp:flushDomain(localdom)
        lp:getLpSolver():getIterate()
    else
        lp:getLpSolver():putIterate()
        lp:flushDomain(localdom)
        self.iterateStored = true
    end

    return lp:run(false)
end

-- ~Playground()
function Playground:destroy()
    if self.iterateStored then
        self.lp:getLpSolver():getIterate()
        self.lp:run()
        -- If desired, here is the place to clear the stored iterate
    end
    -- the object is gone: nothing more happens when destroy() is called again
    self.iterateStored = false
end

--------------------------------------------------------------------------
-- HighsLpRelaxation
--------------------------------------------------------------------------
function HighsLpRelaxation:setProfiling(profiling)
    self.lpsolver:setProfiling(profiling)
end

-- void getCutPool(HighsInt& num_col, HighsInt& num_cut, std::vector<double>& cut_lower,
--     std::vector<double>& cut_upper, HighsSparseMatrix& cut_matrix) const: returns num_col, num_cut
function HighsLpRelaxation:getCutPool(cut_lower, cut_upper, cut_matrix)
    local lp = self.lpsolver:getLp()
    local num_col = lp.num_col_
    local num_lp_row = lp.num_row_
    local num_model_row = self.mipsolver:numRow()
    local num_cut = num_lp_row - num_model_row
    vecResize(cut_lower, num_cut)
    vecResize(cut_upper, num_cut)
    -- Get a map from row index to cut row index
    local cut_row_index = vec()
    vecAssign(cut_row_index, num_lp_row, -1)
    local cut_num = 0
    local lprows = self.lprows
    for iRow = 0, lp.num_row_ - 1 do
        if lprows[iRow].origin == kCutPool then
            cut_row_index[iRow] = cut_num
            cut_lower[cut_num] = lp.row_lower_[iRow]
            cut_upper[cut_num] = lp.row_upper_[iRow]
            cut_num = cut_num + 1
        end
    end

    cut_matrix.num_col_ = lp.num_col_
    cut_matrix.num_row_ = num_cut
    cut_matrix.format_ = MatrixFormat.kRowwise

    local cut_matrix_length = vec()
    vecAssign(cut_matrix_length, num_cut, 0)
    local a_matrix = lp.a_matrix_
    for iCol = 0, lp.num_col_ - 1 do
        for iEl = a_matrix.start_[iCol], a_matrix.start_[iCol + 1] - 1 do
            local iCut = cut_row_index[a_matrix.index_[iEl]]
            if iCut >= 0 then cut_matrix_length[iCut] = cut_matrix_length[iCut] + 1 end
        end
    end
    vecResize(cut_matrix.start_, num_cut + 1)
    cut_matrix.start_[0] = 0
    local num_cut_nz = 0
    for iCut = 0, num_cut - 1 do
        local length = cut_matrix_length[iCut]
        cut_matrix_length[iCut] = cut_matrix.start_[iCut]
        num_cut_nz = num_cut_nz + length
        cut_matrix.start_[iCut + 1] = num_cut_nz
    end
    vecResize(cut_matrix.index_, num_cut_nz)
    vecResize(cut_matrix.value_, num_cut_nz)
    for iCol = 0, lp.num_col_ - 1 do
        for iEl = a_matrix.start_[iCol], a_matrix.start_[iCol + 1] - 1 do
            local iCut = cut_row_index[a_matrix.index_[iEl]]
            if iCut >= 0 then
                cut_matrix.index_[cut_matrix_length[iCut]] = iCol
                cut_matrix.value_[cut_matrix_length[iCut]] = a_matrix.value_[iEl]
                cut_matrix_length[iCut] = cut_matrix_length[iCut] + 1
            end
        end
    end
    return num_col, num_cut
end

function HighsLpRelaxation:slackLower(row, globaldom)
    local lprow = self.lprows[row]
    local origin = lprow.origin
    if origin == kCutPool then
        return globaldom:getMinCutActivity(self.mipsolver.mipdata_.cutpools[lprow.cutpoolindex], lprow.index)
    elseif origin == kModel then
        local rowlower = self:rowLower(row)
        if rowlower ~= -kHighsInf then return rowlower end
        return globaldom:getMinActivity(lprow.index)
    end

    return -kHighsInf
end

function HighsLpRelaxation:slackUpper(row, globaldom)
    local rowupper = self:rowUpper(row)
    local lprow = self.lprows[row]
    local origin = lprow.origin
    if origin == kCutPool then
        return rowupper
    elseif origin == kModel then
        if rowupper ~= kHighsInf then return rowupper end
        return globaldom:getMaxActivity(lprow.index)
    end

    return kHighsInf
end

local function newFields(mipsolver)
    return {
        mipsolver = mipsolver,
        lpsolver = need("Highs").new(),
        lprows = vec(),
        fractionalints = vec(),
        dualproofvals = vec(),
        dualproofinds = vec(),
        dualproofbuffer = vec(),
        colLbBuffer = vec(),
        colUbBuffer = vec(),
        row_ep = HVector.new(),
        row_ap = HighsSparseVectorSum.new(),
        dualproofrhs = 0.0,
        hasdualproof = false,
        objective = -kHighsInf,
        basischeckpoint = nil,
        currentbasisstored = false,
        numlpiters = 0,
        lastAgeCall = 0,
        avgSolveIters = 0,
        numSolved = 0,
        epochs = 0,
        maxNumFractional = 0,
        status = Status.kNotSet,
        adjustSymBranchingCol = true,
        solved_first_lp = true,
        worker_ = nil,
    }
end

-- HighsLpRelaxation(const HighsMipSolver& mipsolver), and the copy constructor
-- HighsLpRelaxation(const HighsLpRelaxation& other)
function HighsLpRelaxation.new(mipsolver)
    if getmetatable(mipsolver) == HighsLpRelaxation then return HighsLpRelaxation.copy(mipsolver) end

    -- Used when creating the instance of HighsMipSolverData in
    -- HighsMipSolver::run()
    local self = setmetatable(newFields(mipsolver), HighsLpRelaxation)
    local lpsolver = self.lpsolver
    lpsolver:setOptionValue("output_flag", false)
    lpsolver:setOptionValue("random_seed", mipsolver.options_mip_.random_seed)
    -- Set primal feasibility tolerance for LP solves according to
    -- mip_feasibility_tolerance, and smaller tolerance for dual
    -- feasibility
    lpsolver:setOptionValue("primal_feasibility_tolerance", mipsolver.options_mip_:getMipPrimalFeasibilityTolerance())
    lpsolver:setOptionValue("dual_feasibility_tolerance", mipsolver.options_mip_:getMipDualFeasibilityTolerance())
    self.status = Status.kNotSet
    self.numlpiters = 0
    self.avgSolveIters = 0
    self.numSolved = 0
    self.epochs = 0
    self.maxNumFractional = 0
    self.lastAgeCall = 0
    self.objective = -kHighsInf
    self.currentbasisstored = false
    self.adjustSymBranchingCol = true
    self.solved_first_lp = true
    self.row_ep.size = 0
    return self
end

-- Used in LP-based primal heuristics (RINS, RENS, tryRoundedPoint,
-- randomizedRounding, shifting, feasibilityPump) to create a local LP
-- relaxation using the MIP solver's LP relaxation
function HighsLpRelaxation:copy()
    local other = self
    local self = setmetatable(newFields(other.mipsolver), HighsLpRelaxation)
    local lprows = vec()
    for i = 0, other.lprows.n - 1 do vecPush(lprows, other.lprows[i]:copy()) end
    self.lprows = lprows
    local fractionalints = vec()
    for i = 0, other.fractionalints.n - 1 do
        local f = other.fractionalints[i]
        vecPush(fractionalints, { first = f.first, second = f.second })
    end
    self.fractionalints = fractionalints
    self.objective = other.objective
    self.basischeckpoint = other.basischeckpoint
    self.currentbasisstored = other.currentbasisstored
    self.adjustSymBranchingCol = other.adjustSymBranchingCol
    self.worker_ = nil

    local lpsolver = self.lpsolver
    lpsolver:setOptionValue("output_flag", false)
    lpsolver:passOptions(other.lpsolver:getOptions())
    lpsolver:passModel(other.lpsolver:getLp())
    lpsolver:setBasis(other.lpsolver:getBasis())
    vecResize(self.colLbBuffer, self.mipsolver:numCol())
    vecResize(self.colUbBuffer, self.mipsolver:numCol())
    self.status = Status.kNotSet
    self.numlpiters = 0
    self.avgSolveIters = 0
    self.numSolved = 0
    self.epochs = 0
    self.maxNumFractional = 0
    self.lastAgeCall = 0
    self.objective = -kHighsInf
    self.solved_first_lp = true
    self.row_ep.size = 0
    return self
end

function HighsLpRelaxation:playground() return Playground.new(self) end

function HighsLpRelaxation:loadModel()
    local mipsolver = self.mipsolver
    local lpmodel = mipsolver.model_:copy()
    local worker_ = self.worker_
    lpmodel.col_lower_ = vecCopy(worker_ and worker_:getGlobalDomain().col_lower_ or
        mipsolver.mipdata_:getDomain().col_lower_)
    lpmodel.col_upper_ = vecCopy(worker_ and worker_:getGlobalDomain().col_upper_ or
        mipsolver.mipdata_:getDomain().col_upper_)
    lpmodel.offset_ = 0
    local lprows = self.lprows
    vecClear(lprows)
    for i = 0, lpmodel.num_row_ - 1 do vecPush(lprows, LpRow.model(i)) end
    vecClear(lpmodel.integrality_)
    local num_col = lpmodel.num_col_
    local lpsolver = self.lpsolver
    lpsolver:clearSolver()
    lpsolver:clearModel()
    lpsolver:passModel(lpmodel)
    vecResize(self.colLbBuffer, num_col)
    vecResize(self.colUbBuffer, num_col)
end

-- void getRow(HighsInt row, HighsInt& len, const HighsInt*& inds, const double*& vals) const:
-- returns len, inds, vals, offset
function HighsLpRelaxation:getRow(row) return self.lprows[row]:get(self.mipsolver) end

function HighsLpRelaxation:isRowIntegral(row) return self.lprows[row]:isIntegral(self.mipsolver) end

function HighsLpRelaxation:setAdjustSymmetricBranchingCol(adjustSymBranchingCol)
    self.adjustSymBranchingCol = adjustSymBranchingCol
end

function HighsLpRelaxation:resetToGlobalDomain(globaldom)
    self.lpsolver:changeColsBounds(0, self.mipsolver:numCol() - 1, globaldom.col_lower_, globaldom.col_upper_)
end

function HighsLpRelaxation:computeBasicDegenerateDuals(threshold, localdom, globaldom, conflictpool, pseudocost,
                                                       getdualproof)
    local lpsolver = self.lpsolver
    if not lpsolver:hasInvert() then return end

    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local k = 0
    local lp = lpsolver:getLp()
    local basis = lpsolver:getBasis()
    local solution = lpsolver:getSolution()
    local integral_cols = mipdata.integral_cols
    for p = 0, integral_cols.n - 1 do
        local col = integral_cols[p]
        repeat
            if basis.col_status[col] ~= HighsBasisStatus.kBasic then break end
            local lb = lp.col_lower_[col]
            local ub = lp.col_upper_[col]
            if ub - lb < mipdata.feastol then break end

            if solution.col_value[col] - lb < ub - solution.col_value[col] then
                if solution.col_value[col] > lb + mipdata.feastol then break end

                solution.col_dual[col] = 1.0
                k = k + 1
            else
                if solution.col_value[col] < ub - mipdata.feastol then break end

                solution.col_dual[col] = -1.0
                k = k + 1
            end
        until true
    end

    if k == 0 then return end

    local num_row = lp.num_row_
    local num_col = lp.num_col_
    local row_ep, row_ap = self.row_ep, self.row_ap

    if row_ep.size < num_row then
        row_ep:setup(num_row)

        if row_ap.values.n < num_col then
            row_ap:setDimension(num_col)
            -- dualproofvals.reserve(num_col); dualproofinds.reserve(num_col): nothing to do
        end
    end

    local basicIndex = lpsolver:getBasicVariablesArray()

    local row = 0
    while k > 0 do
        repeat
            local var = basicIndex[row]
            if var >= num_col then break end
            if math_abs(solution.col_dual[var]) ~= 1.0 then break end

            k = k - 1
            H.tick() -- (the port's yield point)
            lpsolver:getBasisInverseRowSparse(row, row_ep)

            local sign = solution.col_dual[var]
            solution.col_dual[var] = 0.0
            local degenerateColDual = kHighsInf
            for i = 0, row_ep.count - 1 do
                local iRow = row_ep.index[i]
                local lb = lp.row_lower_[iRow]
                local ub = lp.row_upper_[iRow]
                if lb ~= ub then
                    local dual = solution.row_dual[iRow]

                    local val = -sign * row_ep.array[iRow]
                    if val > 0 then
                        if solution.row_value[iRow] - lb > mipdata.feastol then
                            degenerateColDual = stdmin(degenerateColDual, -dual / val)
                            if degenerateColDual < threshold then break end
                        end
                    else
                        if ub - solution.row_value[iRow] > mipdata.feastol then
                            degenerateColDual = stdmin(degenerateColDual, -dual / val)
                            if degenerateColDual < threshold then break end
                        end
                    end
                end
            end

            if degenerateColDual < threshold then break end

            row_ap:clear()
            -- row_ap:add(inds[off + j], row_ep.array[iRow] * vals[off + j]) written out
            -- (HighsSparseVectorSum.add with a number value: entry:add(value) is
            -- pairAddNum, entry:set(value) is value, 0.0)
            local apValues, apNonzeroinds = row_ap.values, row_ap.nonzeroinds
            for i = 0, row_ep.count - 1 do
                if i % 32 == 31 then H.tick() end -- (the port's yield point)
                local iRow = row_ep.index[i]

                local len, inds, vals, off = self:getRow(iRow)

                for j = 0, len - 1 do
                    local index = inds[off + j]
                    local value = row_ep.array[iRow] * vals[off + j]
                    local entry = apValues[index]
                    local hi, lo = entry.hi, entry.lo
                    if hi + lo ~= 0.0 then
                        local x = value + hi
                        local z = x - value
                        hi, lo = x, lo + ((value - (x - z)) + (hi - z))
                    else
                        hi, lo = value, 0.0
                        apNonzeroinds[apNonzeroinds.n] = index
                        apNonzeroinds.n = apNonzeroinds.n + 1
                    end
                    if hi + lo == 0.0 then hi, lo = kDoubleMin, 0.0 end
                    entry.hi, entry.lo = hi, lo
                end
            end

            local eps = mipdata.epsilon
            row_ap:cleanup(function(_, val) return math_abs(val) <= eps end)

            local nonzeroinds = row_ap.nonzeroinds
            for q = 0, nonzeroinds.n - 1 do
                local iCol = nonzeroinds[q]
                if iCol ~= var then
                    local lb = lp.col_lower_[iCol]
                    local ub = lp.col_upper_[iCol]
                    if lb ~= ub then
                        local dual = solution.col_dual[iCol]

                        local val = sign * row_ap:getValue(iCol)
                        if val > mipdata.epsilon then
                            if solution.col_value[iCol] - lb > mipdata.feastol then
                                degenerateColDual = stdmin(degenerateColDual, -dual / val)
                                if degenerateColDual < threshold then break end
                            end
                        elseif val < -mipdata.epsilon then
                            if ub - solution.col_value[iCol] > mipdata.feastol then
                                degenerateColDual = stdmin(degenerateColDual, -dual / val)
                                if degenerateColDual < threshold then break end
                            end
                        end
                    end
                end
            end

            if degenerateColDual < threshold then break end

            if degenerateColDual == kHighsInf and getdualproof then
                local rhs = HighsCDouble.new(0)
                for i = 0, row_ep.count - 1 do
                    local iRow = row_ep.index[i]
                    local lb = lp.row_lower_[iRow]
                    local ub = lp.row_upper_[iRow]

                    local val = sign * row_ep.array[iRow]
                    if ub == lb or val > mipdata.epsilon then
                        rhs:add(val * ub)
                    elseif val < -mipdata.epsilon then
                        rhs:add(val * lb)
                    else
                        rhs:add(val * solution.row_value[iRow])
                    end
                end

                local dualproofvals = self.dualproofvals
                vecResize(dualproofvals, nonzeroinds.n)
                for i = 0, nonzeroinds.n - 1 do dualproofvals[i] = sign * row_ap:getValue(nonzeroinds[i]) end

                local domchg = H.HighsDomainChange.new()
                domchg.column = var
                if sign == 1.0 then
                    domchg.boundtype = kUpper
                    domchg.boundval = lp.col_lower_[var]
                else
                    domchg.boundtype = kLower
                    domchg.boundval = lp.col_upper_[var]
                end

                localdom:conflictAnalyzeReconvergence(domchg, nonzeroinds, dualproofvals, nonzeroinds.n,
                    rhs:double(), conflictpool, globaldom, pseudocost)

                break
            end

            solution.col_dual[var] = sign * degenerateColDual
        until true
        row = row + 1
    end
end

function HighsLpRelaxation:getAvgSolveIters() return self.avgSolveIters end

function HighsLpRelaxation:getRowLen(row) return self.lprows[row]:getRowLen(self.mipsolver) end

function HighsLpRelaxation:getMaxAbsRowVal(row) return self.lprows[row]:getMaxAbsVal(self.mipsolver) end

function HighsLpRelaxation:getLp() return self.lpsolver:getLp() end

function HighsLpRelaxation:getSolution() return self.lpsolver:getSolution() end

function HighsLpRelaxation:rowLower(row) return self.lpsolver:getLp().row_lower_[row] end

function HighsLpRelaxation:rowUpper(row) return self.lpsolver:getLp().row_upper_[row] end

function HighsLpRelaxation:colLower(col, globaldom)
    local lp = self.lpsolver:getLp()
    if col < lp.num_col_ then return lp.col_lower_[col] end
    return self:slackLower(col - lp.num_col_, globaldom)
end

function HighsLpRelaxation:colUpper(col, globaldom)
    local lp = self.lpsolver:getLp()
    if col < lp.num_col_ then return lp.col_upper_[col] end
    return self:slackUpper(col - lp.num_col_, globaldom)
end

function HighsLpRelaxation:isColIntegral(col)
    local num_col = self.lpsolver:getLp().num_col_
    if col < num_col then return self.mipsolver:isColIntegral(col) end
    return self:isRowIntegral(col - num_col)
end

function HighsLpRelaxation:solutionValue(col)
    local num_col = self.lpsolver:getLp().num_col_
    if col < num_col then return self:getSolution().col_value[col] end
    return self:getSolution().row_value[col - num_col]
end

function HighsLpRelaxation:getStatus() return self.status end

function HighsLpRelaxation:getSolverInfo() return self.lpsolver:getInfo() end

function HighsLpRelaxation:getNumLpIterations() return self.numlpiters end

function HighsLpRelaxation:integerFeasible()
    local status = self.status
    if (status == Status.kOptimal or status == Status.kUnscaledPrimalFeasible) and self.fractionalints.n == 0 then
        return true
    end

    return false
end

function HighsLpRelaxation:setMipWorker(worker) self.worker_ = worker end

function HighsLpRelaxation:computeBestEstimate(ps)
    local estimate = HighsCDouble.new(self.objective)

    local fractionalints = self.fractionalints
    if fractionalints.n ~= 0 then
        -- because the pseudocost may be zero, we add an offset to the pseudocost so
        -- that we always have some part of the estimate depending on the
        -- fractionality.

        local increase = HighsCDouble.new(0.0)
        local mipdata = self.mipsolver.mipdata_
        local offset = mipdata.feastol * stdmax(math_abs(self.objective), 1.0) / mipdata.integral_cols.n

        for i = 0, fractionalints.n - 1 do
            local f = fractionalints[i]
            increase:add(stdmin(ps:getPseudocostUp(f.first, f.second, offset),
                ps:getPseudocostDown(f.first, f.second, offset)))
        end

        estimate:add(increase:double())
    end

    return estimate:double()
end

function HighsLpRelaxation:computeLPDegneracy(localdomain)
    local lpsolver = self.lpsolver
    if not lpsolver:getSolution().dual_valid or not lpsolver:getBasis().valid then return 1.0 end

    local dualFeasTol = lpsolver:getInfo().max_dual_infeasibility

    local basis = lpsolver:getBasis()
    local sol = lpsolver:getSolution()
    local lp = lpsolver:getLp()

    local numFixedRows = 0
    local numInequalities = 0
    local numBasicEqualities = 0

    local numRows = self:numRows()
    for i = 0, numRows - 1 do
        if lp.row_lower_[i] ~= lp.row_upper_[i] then
            numInequalities = numInequalities + 1

            if basis.row_status[i] ~= HighsBasisStatus.kBasic then
                if math_abs(sol.row_dual[i]) > dualFeasTol then numFixedRows = numFixedRows + 1 end
            end
        else
            if basis.row_status[i] == HighsBasisStatus.kBasic then numBasicEqualities = numBasicEqualities + 1 end
        end
    end

    local numAlreadyFixedCols = 0
    local numFixedCols = 0
    local numCols = self:numCols()
    for i = 0, numCols - 1 do
        if basis.col_status[i] ~= HighsBasisStatus.kBasic then
            if math_abs(sol.col_dual[i]) > dualFeasTol then
                numFixedCols = numFixedCols + 1
            elseif localdomain.col_lower_[i] == localdomain.col_upper_[i] then
                numAlreadyFixedCols = numAlreadyFixedCols + 1
            end
        end
    end

    local base = numCols - numAlreadyFixedCols + numInequalities + numBasicEqualities - numRows

    local degenerateColumnShare = base > 0 and 1.0 - (numFixedCols + numFixedRows) / base or 0.0

    local varConsRatio = numRows > 0 and (numCols + numInequalities + numBasicEqualities - numFixedCols - numFixedRows -
        numAlreadyFixedCols) / numRows or 1.0
    local fac1 = degenerateColumnShare < 0.8 and 1.0 or 10.0 ^ (10 * (degenerateColumnShare - 0.7))
    local fac2 = varConsRatio < 2.0 and 1.0 or 10.0 * varConsRatio

    return fac1 * fac2
end

-- static bool scaledOptimal(Status status) (also callable with a colon)
function HighsLpRelaxation.scaledOptimal(a, b)
    local status = a
    if type(a) == "table" then status = b end
    return status == Status.kOptimal or status == Status.kUnscaledDualFeasible or
        status == Status.kUnscaledPrimalFeasible or status == Status.kUnscaledInfeasible
end

-- static bool unscaledPrimalFeasible(Status status)
function HighsLpRelaxation.unscaledPrimalFeasible(a, b)
    local status = a
    if type(a) == "table" then status = b end
    return status == Status.kOptimal or status == Status.kUnscaledPrimalFeasible
end

-- static bool unscaledDualFeasible(Status status)
function HighsLpRelaxation.unscaledDualFeasible(a, b)
    local status = a
    if type(a) == "table" then status = b end
    return status == Status.kOptimal or status == Status.kUnscaledDualFeasible
end

function HighsLpRelaxation:storeBasis()
    if not self.currentbasisstored and self.lpsolver:getBasis().valid then
        self.basischeckpoint = self.lpsolver:getBasis():copy()
        self.currentbasisstored = true
    end
end

function HighsLpRelaxation:getStoredBasis() return self.basischeckpoint end

function HighsLpRelaxation:setStoredBasis(basis)
    self.basischeckpoint = basis
    self.currentbasisstored = false
end

function HighsLpRelaxation:getMipSolver() return self.mipsolver end

function HighsLpRelaxation:getNumModelRows() return self.mipsolver:numRow() end

function HighsLpRelaxation:numRows() return self.lpsolver:getNumRow() end

function HighsLpRelaxation:numCols() return self.lpsolver:getNumCol() end

function HighsLpRelaxation:numNonzeros() return self.lpsolver:getNumNz() end

function HighsLpRelaxation:addCuts(cutset)
    local numcuts = cutset:numCuts()
    if numcuts > 0 then
        self.status = Status.kNotSet
        self.currentbasisstored = false
        self.basischeckpoint = nil

        local lprows = self.lprows
        for i = 0, numcuts - 1 do vecPush(lprows, LpRow.cut(cutset.cutindices[i], cutset.cutpools[i])) end

        local success = self.lpsolver:addRows(numcuts, cutset.lower_, cutset.upper_, cutset.ARvalue_.n,
            cutset.ARstart_, cutset.ARindex_, cutset.ARvalue_) == HighsStatus.kOk
        local _ = success
        cutset:clear()
    end
end

function HighsLpRelaxation:removeObsoleteRows(notifyPool)
    if notifyPool == nil then notifyPool = true end
    local nlprows = self:numRows()
    local nummodelrows = self:getNumModelRows()
    local deletemask = vec()
    local lprows = self.lprows
    local mipdata = self.mipsolver.mipdata_

    local ndelcuts = 0
    for i = nummodelrows, nlprows - 1 do
        if self.lpsolver:getBasis().row_status[i] == HighsBasisStatus.kBasic then
            if ndelcuts == 0 then vecResize(deletemask, nlprows) end
            ndelcuts = ndelcuts + 1
            deletemask[i] = 1
            if notifyPool then
                mipdata.cutpools[lprows[i].cutpoolindex]:lpCutRemoved(lprows[i].index, mipdata:parallelLockActive())
            end
        end
    end

    self:removeCuts(ndelcuts, deletemask)
end

function HighsLpRelaxation:removeWorkerSpecificRows()
    local nlprows = self:numRows()
    local nummodelrows = self:getNumModelRows()
    local deletemask = vec()
    local lprows = self.lprows

    local ndelcuts = 0
    for i = nummodelrows, nlprows - 1 do
        if lprows[i].cutpoolindex > 0 then
            if ndelcuts == 0 then vecResize(deletemask, nlprows) end
            ndelcuts = ndelcuts + 1
            deletemask[i] = 1
        end
    end

    if ndelcuts > 0 then
        local root_basis = self.mipsolver.mipdata_.firstrootbasis:copy()
        vecResize(root_basis.row_status, self:numRows(), HighsBasisStatus.kBasic)
        self:getLpSolver():setBasis(root_basis)
    end

    self:removeCuts(ndelcuts, deletemask)
end

-- void removeCuts(HighsInt ndelcuts, std::vector<HighsInt>& deletemask), and void removeCuts()
function HighsLpRelaxation:removeCuts(ndelcuts, deletemask)
    local lpsolver = self.lpsolver
    local mipsolver = self.mipsolver
    local lprows = self.lprows
    if ndelcuts == nil then
        local nlprows = lpsolver:getNumRow()
        local modelrows = mipsolver:numRow()

        lpsolver:deleteRows(modelrows, nlprows - 1)
        local mipdata = mipsolver.mipdata_
        for i = modelrows, nlprows - 1 do
            if lprows[i].origin == kCutPool then
                mipdata.cutpools[lprows[i].cutpoolindex]:lpCutRemoved(lprows[i].index, mipdata:parallelLockActive())
            end
        end
        vecResize(lprows, modelrows)
        return
    end

    if ndelcuts > 0 then
        local basis = lpsolver:getBasis():copy()
        local nlprows = lpsolver:getNumRow()
        lpsolver:deleteRows(deletemask)
        for i = mipsolver:numRow(), nlprows - 1 do
            if deletemask[i] >= 0 then
                lprows[deletemask[i]] = lprows[i]:copy()
                basis.row_status[deletemask[i]] = basis.row_status[i]
            end
        end

        vecResize(basis.row_status, basis.row_status.n - ndelcuts)
        vecResize(lprows, lprows.n - ndelcuts)

        basis.debug_origin_name = "HighsLpRelaxation::removeCuts"
        lpsolver:setBasis(basis)
        lpsolver:optimizeLp()
    end
end

function HighsLpRelaxation:performAging(deleteRows)
    local lpsolver = self.lpsolver
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local agelimit

    if lpsolver:getInfo().basis_validity == H.kBasisValidityInvalid or
        lpsolver:getInfo().max_dual_infeasibility > mipdata.feastol or not lpsolver:getSolution().dual_valid then
        return
    end

    if deleteRows then
        agelimit = mipsolver.options_mip_.mip_lp_age_limit

        self.epochs = self.epochs + 1
        if self.epochs % math_max(math_floor(agelimit / 2), 2) ~= 0 then
            agelimit = kHighsIInf
        elseif self.epochs < agelimit then
            agelimit = self.epochs
        end
    else
        if self.lastAgeCall == self.numlpiters then return end
        agelimit = kHighsIInf
    end

    self.lastAgeCall = self.numlpiters

    local nlprows = self:numRows()
    local nummodelrows = self:getNumModelRows()
    local deletemask = vec()
    local lprows = self.lprows

    local ndelcuts = 0
    for i = nummodelrows, nlprows - 1 do
        if lpsolver:getBasis().row_status[i] == HighsBasisStatus.kBasic then
            if deleteRows or lprows[i].age ~= 0 then lprows[i].age = lprows[i].age + 1 end
            if lprows[i].age > agelimit then
                if ndelcuts == 0 then vecResize(deletemask, nlprows) end
                ndelcuts = ndelcuts + 1
                deletemask[i] = 1
                mipdata.cutpools[lprows[i].cutpoolindex]:lpCutRemoved(lprows[i].index, mipdata:parallelLockActive())
            end
        elseif math_abs(lpsolver:getSolution().row_dual[i]) > lpsolver:getOptions().dual_feasibility_tolerance then
            lprows[i].age = 0
        end
    end

    self:removeCuts(ndelcuts, deletemask)
end

function HighsLpRelaxation:resetAges()
    local lpsolver = self.lpsolver
    local mipdata = self.mipsolver.mipdata_

    if lpsolver:getInfo().basis_validity == H.kBasisValidityInvalid or
        lpsolver:getInfo().max_dual_infeasibility > mipdata.feastol or not lpsolver:getSolution().dual_valid then
        return
    end

    local nlprows = self:numRows()
    local nummodelrows = self:getNumModelRows()
    local lprows = self.lprows

    for i = nummodelrows, nlprows - 1 do
        if lpsolver:getBasis().row_status[i] ~= HighsBasisStatus.kBasic and
            math_abs(lpsolver:getSolution().row_dual[i]) > lpsolver:getOptions().dual_feasibility_tolerance then
            lprows[i].age = 0
        end
    end
end

function HighsLpRelaxation:notifyCutPoolsLpCopied(n)
    local nlprows = self:numRows()
    local modelrows = self.mipsolver:numRow()
    local lprows = self.lprows
    local mipdata = self.mipsolver.mipdata_
    for i = modelrows, nlprows - 1 do
        if lprows[i].origin == kCutPool then
            mipdata.cutpools[lprows[i].cutpoolindex]:increaseNumLps(lprows[i].index, n)
        end
    end
end

function HighsLpRelaxation:flushDomain(domain, continuous)
    if continuous == nil then continuous = false end
    if domain:getChangedCols().n ~= 0 then
        if rawequal(domain, self.mipsolver.mipdata_:getDomain()) then continuous = true end
        self.currentbasisstored = false
        if not continuous then domain:removeContinuousChangedCols() end
        local numChgCols = domain:getChangedCols().n
        if numChgCols == 0 then return end
        local chgCols = domain:getChangedCols()
        local colLbBuffer, colUbBuffer = self.colLbBuffer, self.colUbBuffer
        for i = 0, numChgCols - 1 do
            local col = chgCols[i]
            colLbBuffer[i] = domain.col_lower_[col]
            colUbBuffer[i] = domain.col_upper_[col]
        end

        self.lpsolver:changeColsBounds(numChgCols, domain:getChangedCols(), colLbBuffer, colUbBuffer)

        domain:clearChangedCols()
    end
end

-- void getDualProof(const HighsInt*& inds, const double*& vals, double& rhs, HighsInt& len):
-- returns inds, vals, rhs, len
function HighsLpRelaxation:getDualProof()
    return self.dualproofinds, self.dualproofvals, self.dualproofrhs, self.dualproofinds.n
end

-- HighsDomain::tightenCoefficients(inds, vals, len, double& rhs): rhs is passed in and returned
local function tightenCoefficients(globaldomain, inds, vals, len, rhs)
    local newrhs = globaldomain:tightenCoefficients(inds, vals, len, rhs)
    if newrhs ~= nil then return newrhs end
    return rhs
end

-- bool computeDualProof(const HighsDomain& globaldomain, double upperbound, std::vector<HighsInt>& inds,
--     std::vector<double>& vals, double& rhs, bool extractCliques = true) const: returns ok, rhs
-- (HiGHS compiles the variant after #else; the one under #if 0 is not ported)
function HighsLpRelaxation:computeDualProof(globaldomain, upperbound, inds, vals, extractCliques)
    if extractCliques == nil then extractCliques = true end
    local lpsolver = self.lpsolver
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local row_dual = vecCopy(lpsolver:getSolution().row_dual)

    local lp = lpsolver:getLp()

    local upper = HighsCDouble.new(upperbound)

    for i = 0, lp.num_row_ - 1 do
        if i % 256 == 255 then H.tick() end -- (the port's yield point)
        -- @FlipRowDual row_dual[i] < 0 became row_dual[i] > 0
        if row_dual[i] > 0 then
            if lp.row_lower_[i] ~= -kHighsInf then
                -- @FlipRowDual += became -=
                upper:sub(HighsCDouble.new(row_dual[i]) * lp.row_lower_[i])
            else
                row_dual[i] = 0
            end
            -- @FlipRowDual row_dual[i] > 0 became row_dual[i] < 0
        elseif row_dual[i] < 0 then
            if lp.row_upper_[i] ~= kHighsInf then
                -- @FlipRowDual += became -=
                upper:sub(HighsCDouble.new(row_dual[i]) * lp.row_upper_[i])
            else
                row_dual[i] = 0
            end
        end
    end

    vecClear(inds)
    vecClear(vals)
    local a_matrix = lp.a_matrix_
    local col_value = lpsolver:getSolution().col_value
    local termIsZero = H.termIsZero
    for i = 0, lp.num_col_ - 1 do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        repeat
            local start = a_matrix.start_[i]
            local finish = a_matrix.start_[i + 1]

            local exactVal = HighsCDouble.new(lp.col_cost_[i])

            for j = start, finish - 1 do
                if row_dual[a_matrix.index_[j]] ~= 0 then
                    -- @FlipRowDual += became -=
                    exactVal:sub(HighsCDouble.new(a_matrix.value_[j]) * row_dual[a_matrix.index_[j]])
                end
            end

            local val = exactVal:double()

            if termIsZero(val, globaldomain.col_lower_[i], globaldomain.col_upper_[i], mipdata.epsilon) then break end

            local removeValue = math_abs(val) <= mipdata.feastol

            if not removeValue and
                (globaldomain.col_lower_[i] == globaldomain.col_upper_[i] or mipsolver:isColContinuous(i)) then
                if val > 0 then
                    removeValue = col_value[i] - globaldomain.col_lower_[i] <= mipdata.feastol
                else
                    removeValue = globaldomain.col_upper_[i] - col_value[i] <= mipdata.feastol
                end
            end

            if removeValue then
                if val < 0 then
                    if globaldomain.col_upper_[i] == kHighsInf then return false, nil end
                    upper:sub(exactVal * globaldomain.col_upper_[i])
                else
                    if globaldomain.col_lower_[i] == -kHighsInf then return false, nil end

                    upper:sub(exactVal * globaldomain.col_lower_[i])
                end

                break
            end

            vecPush(vals, val)
            vecPush(inds, i)
        until true
    end

    local rhs = upper:double()
    rhs = tightenCoefficients(globaldomain, inds, vals, inds.n, rhs)

    mipdata.debugSolution:checkCut(inds, vals, inds.n, rhs)
    if extractCliques and not mipdata:parallelLockActive() then
        mipdata.cliquetable:extractCliquesFromCut(mipsolver, inds, vals, inds.n, rhs)
    end

    return true, rhs
end

function HighsLpRelaxation:storeDualInfProof()
    local lpsolver = self.lpsolver
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    self.hasdualproof = false
    if lpsolver:getInfo().basis_validity == H.kBasisValidityInvalid then return end
    local num_row = lpsolver:getNumRow()
    local num_col = lpsolver:getNumCol()
    local row_ep, row_ap = self.row_ep, self.row_ap

    if row_ep.size < num_row then
        row_ep:setup(num_row)

        if row_ap.values.n < num_col then
            row_ap:setDimension(num_col)
            -- dualproofvals.reserve(num_col); dualproofinds.reserve(num_col): nothing to do
        end
    end

    local _, hasdualproof = lpsolver:getDualRaySparse(row_ep)
    self.hasdualproof = hasdualproof and true or false

    if not self.hasdualproof then
        -- highsLogDev(..., "no dual ray stored\n")
        return
    end

    local dualproofinds, dualproofvals = self.dualproofinds, self.dualproofvals
    vecClear(dualproofinds)
    vecClear(dualproofvals)
    self.dualproofrhs = kHighsInf
    local lp = lpsolver:getLp()

    local upper = HighsCDouble.new(0.0)
    row_ap:clear()

    for i = 0, row_ep.count - 1 do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        repeat
            local iRow = row_ep.index[i]
            local weight = -row_ep.array[iRow]
            if math_abs(weight) * self:getMaxAbsRowVal(iRow) <= mipdata.epsilon then
                break
            elseif weight > 0 then
                if lp.row_upper_[iRow] == kHighsInf then break end
                upper:add(HighsCDouble.new(weight) * lp.row_upper_[iRow])
            else
                if lp.row_lower_[iRow] == -kHighsInf then break end
                upper:add(HighsCDouble.new(weight) * lp.row_lower_[iRow])
            end

            local len, inds, vals, off = self:getRow(iRow)

            for j = 0, len - 1 do row_ap:add(inds[off + j], HighsCDouble.new(weight) * vals[off + j]) end
        until true
    end

    local worker_ = self.worker_
    local globaldomain
    if worker_ and mipdata:parallelLockActive() then
        globaldomain = worker_:getGlobalDomain()
    else
        globaldomain = mipdata:getDomain()
    end

    local termIsZero = H.termIsZero
    local nonzeros = row_ap:getNonzeros()
    for k = 0, nonzeros.n - 1 do
        if k % 64 == 63 then H.tick() end -- (the port's yield point)
        local i = nonzeros[k]
        repeat
            local exactVal = row_ap:getValueCDouble(i)
            local val = exactVal:double()

            if termIsZero(val, globaldomain.col_lower_[i], globaldomain.col_upper_[i], mipdata.epsilon) then break end

            local removeValue = math_abs(val) <= mipdata.feastol

            if not removeValue and
                (globaldomain.col_lower_[i] == globaldomain.col_upper_[i] or mipsolver:isColContinuous(i)) then
                -- remove continuous entries and globally fixed entries whenever the
                -- local LP's bound is not tighter than the global bound
                if val > 0 then
                    removeValue = lp.col_lower_[i] - globaldomain.col_lower_[i] <= mipdata.feastol
                else
                    removeValue = globaldomain.col_upper_[i] - lp.col_upper_[i] <= mipdata.feastol
                end
            end

            if removeValue then
                if val < 0 then
                    if globaldomain.col_upper_[i] == kHighsInf then
                        self.hasdualproof = false
                        return
                    end
                    upper:sub(exactVal * globaldomain.col_upper_[i])
                else
                    if globaldomain.col_lower_[i] == -kHighsInf then
                        self.hasdualproof = false
                        return
                    end
                    upper:sub(exactVal * globaldomain.col_lower_[i])
                end

                break
            end

            vecPush(dualproofvals, val)
            vecPush(dualproofinds, i)
        until true
    end

    self.dualproofrhs = upper:double()
    self.dualproofrhs = tightenCoefficients(globaldomain, dualproofinds, dualproofvals, dualproofinds.n,
        self.dualproofrhs)

    mipdata.debugSolution:checkCut(dualproofinds, dualproofvals, dualproofinds.n, self.dualproofrhs)

    if not mipdata:parallelLockActive() then
        mipdata.cliquetable:extractCliquesFromCut(mipsolver, dualproofinds, dualproofvals, dualproofinds.n,
            self.dualproofrhs)
    end
end

function HighsLpRelaxation:storeDualUBProof()
    vecClear(self.dualproofinds)
    vecClear(self.dualproofvals)

    local mipdata = self.mipsolver.mipdata_
    if self.lpsolver:getSolution().dual_valid then
        local worker_ = self.worker_
        local use_worker_info = worker_ and mipdata:parallelLockActive()
        local ok, rhs = self:computeDualProof(use_worker_info and worker_:getGlobalDomain() or mipdata:getDomain(),
            use_worker_info and worker_.upper_limit or mipdata.upper_limit, self.dualproofinds, self.dualproofvals)
        self.hasdualproof = ok
        if rhs ~= nil then self.dualproofrhs = rhs end
    else
        self.hasdualproof = false
    end

    if not self.hasdualproof then self.dualproofrhs = kHighsInf end
end

function HighsLpRelaxation:checkDualProof()
    if not self.hasdualproof then return true end
    if self.dualproofrhs == kHighsInf then return false end

    local dualproofinds, dualproofvals = self.dualproofinds, self.dualproofvals
    local len = dualproofinds.n

    local viol = HighsCDouble.new(-self.dualproofrhs)

    local lp = self.lpsolver:getLp()

    for i = 0, len - 1 do
        local col = dualproofinds[i]
        if dualproofvals[i] > 0 then
            if lp.col_lower_[col] == -kHighsInf then return false end
            viol:add(dualproofvals[i] * lp.col_lower_[col])
        else
            if lp.col_upper_[col] == kHighsInf then return false end
            viol:add(dualproofvals[i] * lp.col_upper_[col])
        end
    end

    return viol:double() > self.mipsolver.mipdata_.feastol
end

-- bool computeDualInfProof(const HighsDomain& globaldomain, std::vector<HighsInt>& inds,
--     std::vector<double>& vals, double& rhs) const: returns ok, rhs
function HighsLpRelaxation:computeDualInfProof(globaldomain, inds, vals)
    if not self.hasdualproof then return false, nil end

    -- inds = dualproofinds; vals = dualproofvals; (copied into the vectors given)
    local dualproofinds, dualproofvals = self.dualproofinds, self.dualproofvals
    for i = 0, dualproofinds.n - 1 do inds[i] = dualproofinds[i] end
    inds.n = dualproofinds.n
    for i = 0, dualproofvals.n - 1 do vals[i] = dualproofvals[i] end
    vals.n = dualproofvals.n
    return true, self.dualproofrhs
end

function HighsLpRelaxation:recoverBasis()
    if self.basischeckpoint then
        self.lpsolver:setBasis(self.basischeckpoint, "HighsLpRelaxation::recoverBasis")
        self.currentbasisstored = true
    end
end

function HighsLpRelaxation:setObjectiveLimit(objlim)
    if objlim == nil then objlim = kHighsInf end
    local mipdata = self.mipsolver.mipdata_
    local offset
    if mipdata.objectiveFunction:isIntegral() then
        offset = 0.5 / mipdata.objectiveFunction:integralScale()
    else
        offset = stdmax(1000.0 * mipdata.feastol, math_abs(objlim) * kHighsTiny)
    end

    self.lpsolver:setOptionValue("objective_bound", objlim + offset)
end

function HighsLpRelaxation:run(resolve_on_error)
    if resolve_on_error == nil then resolve_on_error = true end
    local lpsolver = self.lpsolver
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local info = lpsolver:getInfo()
    local this_time_limit = stdmax(lpsolver:getRunTime() + mipsolver.options_mip_.time_limit -
        mipTimerRead(mipsolver), 0.0)
    lpsolver:setOptionValue("time_limit", this_time_limit)
    -- lpsolver.setOptionValue("output_flag", true);
    local valid_basis = lpsolver:getBasis().valid

    -- (the "MIP-Timing: start first LP solve" log line is dropped)
    -- Determine the solver
    --
    -- Currently use simplex by default, unless IPM is requested
    -- explicitly and there is no basis. Later pass mip_lp_solver and
    -- take action on failure in SolveLp
    local useIpm = need("useIpm")
    local kSimplexString, kHipoString, kIpxString = H.kSimplexString, H.kHipoString, H.kIpxString
    local _, solver = lpsolver:getOptionValue("solver")
    local use_solver
    if valid_basis then
        use_solver = kSimplexString
    else
        local mip_lp_solver = mipsolver.options_mip_.mip_lp_solver
        if useIpm(mip_lp_solver) then
            local use_hipo = mip_lp_solver == kHipoString
            -- Later still, pass mip_lp_solver and take action on failure in
            -- solveLp
            use_solver = use_hipo and kHipoString or kIpxString
        else
            use_solver = kSimplexString
        end
    end
    local callstatus
    -- Now allowing the use of IPM at the root node
    lpsolver:setOptionValue("solver", use_solver)
    local use_ipm = useIpm(use_solver)
    local use_simplex = not use_ipm
    if use_ipm then
        -- (ipm_logging and dump_ipm_lp are false in HiGHS: their code is not ported)
        callstatus = lpsolver:optimizeLp()
        if callstatus == HighsStatus.kError then
            -- highsLogDev(..., "HighsLpRelaxation::run HiPO has failed : status = %s Try IPX\n", ...)
            lpsolver:setOptionValue("solver", kSimplexString)
            use_simplex = true
        end
    end
    if use_simplex then
        -- (the profiling of the sub-MIP clock is dropped)
        callstatus = lpsolver:optimizeLp()
    end
    -- Revert the value of lpsolver.options_.solver
    lpsolver:setOptionValue("solver", solver)
    H.tick() -- (the port's yield point)
    -- (the "MIP-Timing: finish first LP solve" log line is dropped)
    self.solved_first_lp = true
    local itercount = -1
    if use_simplex then
        itercount = math_max(0, info.simplex_iteration_count)
        self.numlpiters = self.numlpiters + itercount
    end

    if callstatus == HighsStatus.kError then
        lpsolver:clearSolver()

        if resolve_on_error then
            -- still an error: now try to solve with presolve from scratch
            lpsolver:setOptionValue("simplex_strategy", H.kSimplexStrategyDual)
            lpsolver:setOptionValue("presolve", H.kHighsOnString)
            local retval = self:run(false)
            lpsolver:setOptionValue("presolve", H.kHighsOffString)

            return retval
        end

        self:recoverBasis()

        return Status.kError
    end

    local model_status = lpsolver:getModelStatus()
    if model_status == HighsModelStatus.kObjectiveBound then
        self.numSolved = self.numSolved + 1
        if itercount >= 0 then
            self.avgSolveIters = self.avgSolveIters + (itercount - self.avgSolveIters) / self.numSolved
        end

        self:storeDualUBProof()
        return Status.kInfeasible
    elseif model_status == HighsModelStatus.kInfeasible then
        self.numSolved = self.numSolved + 1
        if itercount >= 0 then
            self.avgSolveIters = self.avgSolveIters + (itercount - self.avgSolveIters) / self.numSolved
        end

        self:storeDualInfProof()
        -- if (true || checkDualProof()) return Status::kInfeasible;
        do return Status.kInfeasible end
    elseif model_status == HighsModelStatus.kUnbounded then
        -- If unboundedness is detected in the presolved LP, then
        -- postsolve cannot be run, so there is no basis. Returning
        -- Status::kError as a result yielded #1962, where the root node
        -- is unbounded.
        -- (the warning for an unbounded LP without basis is dropped)
        if info.primal_solution_status == H.kSolutionStatusFeasible then
            local worker_ = self.worker_
            if not mipdata:parallelLockActive() or not worker_ then
                mipdata:trySolution(lpsolver:getSolution().col_value, need("kSolutionSourceUnbounded"))
            else
                worker_:trySolution(lpsolver:getSolution().col_value, need("kSolutionSourceUnbounded"))
            end
        end

        return Status.kUnbounded
    elseif model_status == HighsModelStatus.kUnknown or model_status == HighsModelStatus.kOptimal then
        if model_status == HighsModelStatus.kUnknown then
            if info.basis_validity == H.kBasisValidityInvalid then return Status.kError end
            -- fall through
        end
        self.numSolved = self.numSolved + 1
        if itercount >= 0 then
            self.avgSolveIters = self.avgSolveIters + (itercount - self.avgSolveIters) / self.numSolved
        end
        if info.max_primal_infeasibility <= mipdata.feastol and info.max_dual_infeasibility <= mipdata.feastol then
            return Status.kOptimal
        end

        if info.max_primal_infeasibility <= mipdata.feastol then return Status.kUnscaledPrimalFeasible end

        if info.max_dual_infeasibility <= mipdata.feastol then return Status.kUnscaledDualFeasible end

        if model_status == HighsModelStatus.kOptimal then return Status.kUnscaledInfeasible end

        return Status.kError
    elseif model_status == HighsModelStatus.kIterationLimit then
        if not mipsolver.submip and resolve_on_error then
            -- Highs instantiation
            local ipm = need("Highs").new()
            ipm:setProfiling(mipsolver.profiling_)
            ipm:setOptionValue("output_flag", false)
            -- check if only root presolve is allowed
            local use_presolve = not mipsolver.options_mip_.mip_root_presolve_only
            local presolve = use_presolve and H.kHighsChooseString or H.kHighsOffString
            ipm:setOptionValue("presolve", presolve)
            -- Determine the solver
            local mip_ipm_solver = mipsolver.options_mip_.mip_ipm_solver
            -- Currently use HiPO by default and take action on failure
            -- here. Later pass mip_ipm_solver and take action on failure in
            -- solveLp
            local use_hipo = mip_ipm_solver == kHipoString
            -- Later still, pass mip_ipm_solver and take action on failure in
            -- solveLp
            local ipm_solver = use_hipo and kHipoString or kIpxString
            ipm:setOptionValue("solver", ipm_solver)
            ipm:setOptionValue("ipm_iteration_limit", 200)
            ipm:passModel(lpsolver:getLp())
            -- todo @ Julian : If you remove this you can see the looping on
            -- istanbul-no-cutoff
            ipm:setOptionValue("simplex_iteration_limit", info.simplex_iteration_count)
            -- (ipm_logging is false in HiGHS: its code is not ported)
            ipm:optimizeLp()
            if use_hipo and not ipm:getBasis().valid then
                -- HiPO has failed to get a solution, so try IPX
                ipm:setOptionValue("solver", kIpxString)
                ipm:optimizeLp()
            end
            lpsolver:setBasis(ipm:getBasis(), "HighsLpRelaxation::run IPM basis")
            return self:run(false)
        end

        -- printf("error: lpsolver reached iteration limit\n");
        return Status.kError
    elseif model_status == HighsModelStatus.kTimeLimit then
        return Status.kError
    else
        -- (the warning "LP solved to unexpected status" is dropped)
        return Status.kError
    end
end

-- Status resolveLp(HighsDomain* domain = nullptr)
function HighsLpRelaxation:resolveLp(domain)
    local lpsolver = self.lpsolver
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local fractionalints = self.fractionalints
    vecClear(fractionalints)

    local solveagain
    repeat
        solveagain = false
        if domain then self:flushDomain(domain) end
        self.status = self:run()
        H.tick() -- (the port's yield point)
        local status = self.status

        if status == Status.kUnscaledInfeasible or status == Status.kUnscaledDualFeasible or
            status == Status.kUnscaledPrimalFeasible or status == Status.kOptimal then
            local fracints = HighsHashTable.new(self.maxNumFractional,
                { default = function() return { first = 0.0, second = 0 } end })
            local sol = lpsolver:getSolution()

            local objsum = HighsCDouble.new(0)
            local roundable = true
            local worker_ = self.worker_
            local globaldom
            if worker_ and mipdata:parallelLockActive() then
                globaldom = worker_:getGlobalDomain()
            else
                globaldom = mipdata:getDomain()
            end

            local fractionality = H.fractionality
            local integral_cols = mipdata.integral_cols
            for p = 0, integral_cols.n - 1 do
                if p % 64 == 63 then H.tick() end -- (the port's yield point)
                local i = integral_cols[p]
                repeat
                    -- for the fractionality we assume that LP bounds are not violated
                    -- bounds that are violated by the unscaled LP are indicated by the
                    -- return status already
                    local val = stdmax(stdmin(sol.col_value[i], lpsolver:getLp().col_upper_[i]),
                        lpsolver:getLp().col_lower_[i])

                    if fractionality(val) > mipdata.feastol then
                        local col = i
                        roundable = roundable and (mipdata.uplocks[col] == 0 or mipdata.downlocks[col] == 0)

                        local subst = mipdata.cliquetable:getSubstitution(col)
                        while subst ~= nil do
                            if lpsolver:getLp().col_lower_[subst.replace.col] ==
                                lpsolver:getLp().col_upper_[subst.replace.col] then
                                if domain then
                                    domain:fixCol(col, subst.replace:weight(lpsolver:getLp().col_lower_))
                                    if domain:infeasible() then
                                        self.objective = kHighsInf
                                        self.status = Status.kInfeasible
                                        return self.status
                                    end
                                else
                                    break
                                end
                            end

                            -- Spot cases where a global domain change during the search has
                            -- led to a clique and the local domain has branched into a state
                            -- where the clique subst. would be invalid for the local domain.
                            -- TODO: Turn into assert when search becomes parallel
                            if domain then
                                local replace_val = subst.replace.val == 0 and 1.0 - val or val
                                local replace_lb = domain.col_lower_[subst.replace.col]
                                local replace_ub = domain.col_upper_[subst.replace.col]
                                local feastol = mipdata.feastol
                                if (replace_val < replace_lb - feastol) or (replace_val > replace_ub + feastol) then
                                    break
                                end
                            end

                            col = subst.replace.col
                            if subst.replace.val == 0 then val = 1.0 - val end

                            subst = mipdata.cliquetable:getSubstitution(col)
                        end

                        if self.adjustSymBranchingCol then
                            col = mipdata.symmetries:getBranchingColumn(self:getLp().col_lower_,
                                self:getLp().col_upper_, col)
                        end

                        local pair = fracints:index(col).value_
                        pair.first = pair.first + val
                        pair.second = pair.second + 1
                    else
                        if lpsolver:getBasis().col_status[i] == HighsBasisStatus.kBasic then break end

                        local glb = globaldom.col_lower_[i]
                        local gub = globaldom.col_upper_[i]

                        if stdmin(gub - sol.col_value[i], sol.col_value[i] - glb) <= mipdata.feastol then break end

                        local matrix = lpsolver:getLp().a_matrix_
                        local colStart = matrix.start_[i] +
                            (mipsolver.model_.a_matrix_.start_[i + 1] - mipsolver.model_.a_matrix_.start_[i])
                        local colEnd = matrix.start_[i + 1]

                        -- skip further checks if the column has no entry in any cut
                        if colStart == colEnd then break end

                        local lprows = self.lprows
                        for j = colStart, colEnd - 1 do
                            local row = matrix.index_[j]

                            -- age is already zero, so irrelevant whether we reset it
                            -- check that row has no slack in the current solution
                            if lprows[row].age ~= 0 and
                                not (sol.row_value[row] < self:getLp().row_upper_[row] - mipdata.feastol) then
                                lprows[row].age = 0
                            end
                        end
                    end
                until true
            end

            self.maxNumFractional = math_max(fracints:size(), self.maxNumFractional)

            if domain and domain:getChangedCols().n ~= 0 then
                -- printf("resolving due to fixings of substituted columns\n");
                solveagain = true
            else
                for entry in fracints:iter() do
                    vecPush(fractionalints, { first = entry:key(), second = entry:value().first / entry:value().second })
                end

                if roundable and fractionalints.n ~= 0 then
                    local roundsol = vecCopy(sol.col_value)

                    for k = 0, fractionalints.n - 1 do
                        if k % 128 == 127 then H.tick() end -- (the port's yield point)
                        local fracint = fractionalints[k]
                        -- get column index
                        local col = fracint.first
                        -- round based on locks and sign of objective coefficient
                        if mipdata.uplocks[col] == 0 and (mipsolver:colCost(col) < 0 or mipdata.downlocks[col] ~= 0) then
                            -- round up
                            local col_upper = lpsolver:getLp().col_upper_[col]
                            roundsol[col] = stdmin(math_ceil(fracint.second - mipdata.feastol),
                                col_upper == kHighsInf and kHighsInf or math_floor(col_upper + mipdata.feastol))
                        else
                            -- round down
                            local col_lower = lpsolver:getLp().col_lower_[col]
                            roundsol[col] = stdmax(math_floor(fracint.second + mipdata.feastol),
                                col_lower == -kHighsInf and -kHighsInf or math_ceil(col_lower - mipdata.feastol))
                        end
                    end

                    local cliquesubst = mipdata.cliquetable:getSubstitutions()
                    for k = cliquesubst.n - 1, 0, -1 do
                        if cliquesubst[k].replace.val == 0 then
                            roundsol[cliquesubst[k].substcol] = 1 - roundsol[cliquesubst[k].replace.col]
                        else
                            roundsol[cliquesubst[k].substcol] = roundsol[cliquesubst[k].replace.col]
                        end
                    end

                    for i = 0, mipsolver:numCol() - 1 do
                        if i % 256 == 255 then H.tick() end -- (the port's yield point)
                        objsum:add(HighsCDouble.new(roundsol[i]) * mipsolver:colCost(i))
                    end

                    if not mipdata:parallelLockActive() or not worker_ then
                        mipdata:addIncumbent(roundsol, objsum:double(), need("kSolutionSourceSolveLp"))
                    else
                        worker_:addIncumbent(roundsol, objsum:double(), need("kSolutionSourceSolveLp"))
                    end
                    objsum = HighsCDouble.new(0)
                end

                for i = 0, mipsolver:numCol() - 1 do
                    if i % 256 == 255 then H.tick() end -- (the port's yield point)
                    objsum:add(HighsCDouble.new(sol.col_value[i]) * mipsolver:colCost(i))
                end

                if fractionalints.n == 0 and not HighsLpRelaxation.unscaledPrimalFeasible(self.status) then
                    local fixSol = vecCopy(sol.col_value)
                    local lp = lpsolver:getLp()
                    for i = 0, mipsolver:numCol() - 1 do
                        if i % 256 == 255 then H.tick() end -- (the port's yield point)
                        if fixSol[i] < lp.col_lower_[i] then
                            fixSol[i] = lp.col_lower_[i]
                        elseif fixSol[i] > lp.col_upper_[i] then
                            fixSol[i] = lp.col_upper_[i]
                        elseif mipsolver:isColIntegral(i) then
                            fixSol[i] = round(fixSol[i])
                        end
                    end

                    if mipdata:checkSolution(fixSol) then
                        -- const_cast<std::vector<double>&>(sol.col_value) = std::move(fixSol):
                        -- copied into the live vector
                        local col_value = sol.col_value
                        for i = 0, fixSol.n - 1 do col_value[i] = fixSol[i] end
                        col_value.n = fixSol.n
                        if HighsLpRelaxation.unscaledDualFeasible(self.status) then
                            self.status = Status.kOptimal
                        else
                            self.status = Status.kUnscaledPrimalFeasible
                        end
                    end
                end

                self.objective = objsum:double()
            end
        elseif status == Status.kInfeasible then
            self.objective = kHighsInf
        end
    until not solveagain

    return self.status
end

function HighsLpRelaxation:getLpSolver() return self.lpsolver end

-- getFractionalIntegers() const and non-const: the vector itself
function HighsLpRelaxation:getFractionalIntegers() return self.fractionalints end

function HighsLpRelaxation:getObjective() return self.objective end

function HighsLpRelaxation:setIterationLimit(limit)
    if limit == nil then limit = kHighsIInf end
    self.lpsolver:setOptionValue("simplex_iteration_limit", limit)
end

function HighsLpRelaxation:setSolvedFirstLp(solved_first_lp_) self.solved_first_lp = solved_first_lp_ end
