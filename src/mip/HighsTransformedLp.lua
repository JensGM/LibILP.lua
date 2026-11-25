-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsTransformedLp.cpp and HighsTransformedLp.h, HiGHS 1.16.0. MIT licence.
--
-- LP transformations useful for cutting plane separation. This includes
-- bound substitution with simple and variable bounds, handling of slack
-- variables, flipping the complementation of integers.
--
-- How the C++ is carried over:
--   * bestVub and bestVlb are vectors of { first = column, second = VarBound }.
--   * transform(vals, upper, solval, inds, rhs, integersPositive [, preferVbds [, enforceSameBds]])
--     returns the result, rhs, integersPositive (double& and bool& in C++);
--     untransform(vals, inds, rhs [, integral]) returns the result, rhs. The
--     vectors are changed in place.
--   * lprelaxation:getRow(row) is read as returning len, inds, vals and,
--     optionally, the position of the row's first entry (0 if not returned).
--   * The assert on lprelaxation.scaledOptimal(lprelaxation.getStatus()) is
--     left out, as all asserts are.
local H = LibILP.highs

local vecResize = H.vecResize
local HighsCDouble = H.HighsCDouble
-- (transform's and untransform's HighsCDouble tmpRhs is kept as two numbers
-- thi, tlo: x:sub(v), x:add(v) with v a number are pairSubNum, pairAddNum)
local pairSubNum, pairAddNum = HighsCDouble.pairSubNum, HighsCDouble.pairAddNum
local kHighsInf = H.kHighsInf
local math_abs, math_floor = math.abs, math.floor
local stdmin = H.stdmin

-- enum class BoundType : uint8_t
local kUnused, kSimpleUb, kSimpleLb, kVariableUb, kVariableLb = 0, 1, 2, 3, 4

local HighsTransformedLp = {}
HighsTransformedLp.__index = HighsTransformedLp
H.HighsTransformedLp = HighsTransformedLp

HighsTransformedLp.BoundType = {
    kUnused = kUnused,
    kSimpleUb = kSimpleUb,
    kSimpleLb = kSimpleLb,
    kVariableUb = kVariableUb,
    kVariableLb = kVariableLb,
}

-- std::round
local function round(x)
    if x >= 0 then return math_floor(x + 0.5) end
    return -math_floor(-x + 0.5)
end

function HighsTransformedLp.new(lprelaxation, implications, globaldom)
    local VarBound = H.HighsImplications.VarBound
    local self = setmetatable({
        lprelaxation = lprelaxation,
        globaldom_ = globaldom,
        bestVub = H.vec(),
        bestVlb = H.vec(),
        simpleLbDist = H.vec(),
        simpleUbDist = H.vec(),
        lbDist = H.vec(),
        ubDist = H.vec(),
        boundDist = H.vec(),
        boundTypes = H.vec(),
        vectorsum = H.HighsSparseVectorSum.new(),
    }, HighsTransformedLp)
    local mipsolver = implications.mipsolver
    local mipdata = mipsolver.mipdata_
    local feastol = mipdata.feastol
    local lpSolution = lprelaxation:getLpSolver():getSolution()
    local col_value, row_value = lpSolution.col_value, lpSolution.row_value

    local numTransformedCol = lprelaxation:numCols() + lprelaxation:numRows()

    local boundDist, simpleLbDist, simpleUbDist = self.boundDist, self.simpleLbDist, self.simpleUbDist
    local lbDist, ubDist, bestVlb, bestVub = self.lbDist, self.ubDist, self.bestVlb, self.bestVub
    vecResize(boundDist, numTransformedCol, 0.0)
    vecResize(simpleLbDist, numTransformedCol, 0.0)
    vecResize(simpleUbDist, numTransformedCol, 0.0)
    vecResize(lbDist, numTransformedCol, 0.0)
    vecResize(ubDist, numTransformedCol, 0.0)
    -- bestVlb.resize(numTransformedCol, std::make_pair(-1, VarBound())), the
    -- same for bestVub: every entry starts as one shared pair per vector. No
    -- code writes to an entry whose column is -1 (the constructor and
    -- transform replace such an entry, or write only where the column is not
    -- -1, and nothing outside this file sees the vectors), so the shared pair
    -- is read as the C++'s separate copies would be.
    local defaultVlb = { first = -1, second = VarBound.new() }
    local defaultVub = { first = -1, second = VarBound.new() }
    for i = 0, numTransformedCol - 1 do
        if i % 256 == 255 then H.tick() end -- (the port's yield point)
        bestVlb[i] = defaultVlb
        bestVub[i] = defaultVub
    end
    bestVlb.n, bestVub.n = numTransformedCol, numTransformedCol
    vecResize(self.boundTypes, numTransformedCol, kUnused)
    self.vectorsum:setDimension(numTransformedCol)
    H.tick() -- (the port's yield point)

    local globaldom_ = globaldom
    local continuous_cols = mipdata.continuous_cols
    for k = 0, continuous_cols.n - 1 do
        if k % 32 == 31 then H.tick() end -- (the port's yield point)
        local col = continuous_cols[k]
        if not mipdata:parallelLockActive() then mipdata.implications:cleanupVarbounds(col) end

        if globaldom_:infeasible() then return self end

        if not globaldom_:isFixed(col) then
            local bestub = globaldom_.col_upper_[col]
            simpleUbDist[col] = bestub - col_value[col]
            if simpleUbDist[col] <= feastol then simpleUbDist[col] = 0.0 end
            local first, second
            first, second, bestub = implications:getBestVub(col, lpSolution, bestub, globaldom_)
            bestVub[col] = { first = first, second = second }

            local bestlb = globaldom_.col_lower_[col]
            simpleLbDist[col] = col_value[col] - bestlb
            if simpleLbDist[col] <= feastol then simpleLbDist[col] = 0.0 end
            first, second, bestlb = implications:getBestVlb(col, lpSolution, bestlb, globaldom_)
            bestVlb[col] = { first = first, second = second }

            lbDist[col] = col_value[col] - bestlb
            if lbDist[col] <= feastol then lbDist[col] = 0.0 end
            ubDist[col] = bestub - col_value[col]
            if ubDist[col] <= feastol then ubDist[col] = 0.0 end

            boundDist[col] = stdmin(lbDist[col], ubDist[col])
        end
    end

    local nearestInteger = H.HighsIntegers.nearestInteger
    local integral_cols = mipdata.integral_cols
    for k = 0, integral_cols.n - 1 do
        if k % 32 == 31 then H.tick() end -- (the port's yield point)
        local col = integral_cols[k]
        local bestub = globaldom_.col_upper_[col]
        local bestlb = globaldom_.col_lower_[col]

        if not mipdata:parallelLockActive() then mipdata.implications:cleanupVarbounds(col) end

        if globaldom_:infeasible() then return self end
        simpleUbDist[col] = bestub - col_value[col]
        if simpleUbDist[col] <= feastol then simpleUbDist[col] = 0.0 end

        simpleLbDist[col] = col_value[col] - bestlb
        if simpleLbDist[col] <= feastol then simpleLbDist[col] = 0.0 end
        local simpleBndDist = stdmin(simpleLbDist[col], simpleUbDist[col])
        if simpleBndDist > 0 and math_abs(nearestInteger(col_value[col]) - col_value[col]) < feastol then
            local first, second
            first, second, bestub = mipdata.implications:getBestVub(col, lpSolution, bestub, globaldom_)
            bestVub[col] = { first = first, second = second }
            first, second, bestlb = mipdata.implications:getBestVlb(col, lpSolution, bestlb, globaldom_)
            bestVlb[col] = { first = first, second = second }

            lbDist[col] = col_value[col] - bestlb
            if lbDist[col] <= feastol then lbDist[col] = 0.0 end
            ubDist[col] = bestub - col_value[col]
            if ubDist[col] <= feastol then ubDist[col] = 0.0 end
            boundDist[col] = stdmin(lbDist[col], ubDist[col])
            if boundDist[col] > simpleBndDist + feastol then
                lbDist[col] = simpleLbDist[col]
                ubDist[col] = simpleUbDist[col]
                boundDist[col] = simpleBndDist
                bestVub[col].first = -1
                bestVlb[col].first = -1
            end
        else
            lbDist[col] = simpleLbDist[col]
            ubDist[col] = simpleUbDist[col]
            boundDist[col] = simpleBndDist
        end
    end

    -- setup information of slackVariables
    local numLpRow = lprelaxation:numRows()
    local indexOffset = mipsolver:numCol()
    for row = 0, numLpRow - 1 do
        if row % 64 == 63 then H.tick() end -- (the port's yield point)
        local slackIndex = indexOffset + row
        local bestub = lprelaxation:slackUpper(row, globaldom_)
        local bestlb = lprelaxation:slackLower(row, globaldom_)

        if bestlb ~= bestub then
            lbDist[slackIndex] = row_value[row] - bestlb
            if lbDist[slackIndex] <= feastol then lbDist[slackIndex] = 0.0 end
            simpleLbDist[slackIndex] = lbDist[slackIndex]

            ubDist[slackIndex] = bestub - row_value[row]
            if ubDist[slackIndex] <= feastol then ubDist[slackIndex] = 0.0 end
            simpleUbDist[slackIndex] = ubDist[slackIndex]

            boundDist[slackIndex] = stdmin(lbDist[slackIndex], ubDist[slackIndex])
        end
    end
    return self
end

function HighsTransformedLp:boundDistance(col) return self.boundDist[col] end

function HighsTransformedLp:getGlobaldom() return self.globaldom_ end

function HighsTransformedLp:initMultiRowTransform()
    local boundTypes = self.boundTypes
    for i = 0, boundTypes.n - 1 do boundTypes[i] = kUnused end
end

-- bool transform(std::vector<double>& vals, std::vector<double>& upper, std::vector<double>& solval,
--                std::vector<HighsInt>& inds, double& rhs, bool& integralPositive, bool preferVbds = false,
--                bool enforceSameBds = false): returns the result, rhs, integersPositive
function HighsTransformedLp:transform(vals, upper, solval, inds, rhs, integersPositive, preferVbds, enforceSameBds)
    if preferVbds == nil then preferVbds = false end
    if enforceSameBds == nil then enforceSameBds = false end
    local lprelaxation, globaldom_ = self.lprelaxation, self.globaldom_
    local vectorsum = self.vectorsum
    local bestVub, bestVlb = self.bestVub, self.bestVlb
    local lbDist, ubDist, boundDist = self.lbDist, self.ubDist, self.boundDist
    local simpleLbDist, simpleUbDist = self.simpleLbDist, self.simpleUbDist
    local boundTypes = self.boundTypes

    local thi, tlo = rhs, 0.0 -- tmpRhs = HighsCDouble.new(rhs)

    local mip = lprelaxation:getMipSolver()
    local feastol = mip.mipdata_.feastol
    local slackOffset = lprelaxation:numCols()

    local numNz = inds.n

    local getLb = function(col)
        if col < slackOffset then return globaldom_.col_lower_[col] end
        return lprelaxation:slackLower(col - slackOffset, globaldom_)
    end

    local getUb = function(col)
        if col < slackOffset then return globaldom_.col_upper_[col] end
        return lprelaxation:slackUpper(col - slackOffset, globaldom_)
    end

    -- (the first loop below has getLb, getUb, remove and tmpRhs.sub written
    -- out: the same reads, calls and operations in the same order; the
    -- domain's bound vectors are the same tables throughout, nothing in the
    -- loop replaces them, and the option is not changed)
    local col_lower, col_upper = globaldom_.col_lower_, globaldom_.col_upper_
    local small_matrix_value = mip.options_mip_.small_matrix_value

    local i = 0
    while i < numNz do
        if i % 32 == 31 then H.tick() end -- (the port's yield point)
        local col = inds[i]

        local lb, ub
        if col < slackOffset then
            lb = col_lower[col]
            ub = col_upper[col]
        else
            lb = lprelaxation:slackLower(col - slackOffset, globaldom_)
            ub = lprelaxation:slackUpper(col - slackOffset, globaldom_)
        end

        local nextElement = false
        if ub - lb < small_matrix_value then
            -- tmpRhs -= std::min(lb, ub) * vals[i]
            local a = -(stdmin(lb, ub) * vals[i])
            local x = a + thi
            local z = x - a
            tlo = tlo + ((a - (x - z)) + (thi - z))
            thi = x
            -- remove(i)
            numNz = numNz - 1
            inds[i] = inds[numNz]
            vals[i] = vals[numNz]
            inds[numNz] = 0
            vals[numNz] = 0
            nextElement = true -- continue (without moving to the next element)
        end

        if not nextElement then
            if lb == -kHighsInf and ub == kHighsInf then
                vectorsum:clear()
                return false, rhs, integersPositive
            end

            local vub, vlb = bestVub[col], bestVlb[col]

            -- the code below uses the difference between the column upper and lower
            -- bounds as the upper bound for the slack from the variable upper bound
            -- constraint (upper[j] = ub - lb) and thus assumes that the variable upper
            -- bound constraints are tight. this assumption may not be satisfied when
            -- new bound changes were derived during cut generation and, therefore, we
            -- tighten the best variable upper bound.
            if vub.first ~= -1 and vub.second:maxValue() > ub + feastol then
                local redundant = mip.mipdata_.implications:cleanupVub(col, vub.first, vub.second,
                    ub, false)
                if redundant then
                    vub.first = -1
                    ubDist[col] = simpleUbDist[col]
                    boundDist[col] = stdmin(lbDist[col], ubDist[col])
                end
            end

            -- the code below uses the difference between the column upper and lower
            -- bounds as the upper bound for the slack from the variable lower bound
            -- constraint (upper[j] = ub - lb) and thus assumes that the variable lower
            -- bound constraints are tight. this assumption may not be satisfied when
            -- new bound changes were derived during cut generation and, therefore, we
            -- tighten the best variable lower bound.
            if vlb.first ~= -1 and vlb.second:minValue() < lb - feastol then
                local redundant = mip.mipdata_.implications:cleanupVlb(col, vlb.first, vlb.second,
                    lb, false)
                if redundant then
                    vlb.first = -1
                    lbDist[col] = simpleLbDist[col]
                    boundDist[col] = stdmin(lbDist[col], ubDist[col])
                end
            end

            -- store the old bound type so that we can restore it if the continuous
            -- column is relaxed out anyways. This allows to correctly transform and
            -- then untransform multiple base rows which is useful to compute cuts based
            -- on several transformed base rows. It could otherwise lead to bugs if a
            -- column is first transformed with a simple bound and not relaxed but for
            -- another base row is transformed and relaxed with a variable bound. Should
            -- the non-relaxed column now be untransformed we would wrongly use the
            -- variable bound even though this is not the correct way to untransform the
            -- column.
            local oldBoundType = boundTypes[col]

            if enforceSameBds and oldBoundType ~= kUnused then
                -- Don't allow different bound types to be used in stacked
                -- transformations unless they're going to be relaxed out
                -- This ensures that a single call to untransform remains valid
                if lprelaxation:isColIntegral(col) and (ub - lb <= 1.5 or boundDist[col] ~= 0.0 or
                        simpleLbDist[col] == 0 or simpleUbDist[col] == 0) then
                    i = i + 1
                    nextElement = true
                elseif oldBoundType == kSimpleLb or oldBoundType == kSimpleUb then
                    if lbDist[col] < ubDist[col] and vals[i] > 0 then
                        boundTypes[col] = kSimpleLb
                    elseif ubDist[col] < lbDist[col] and vals[i] < 0 then
                        boundTypes[col] = kSimpleUb
                    end
                end
            elseif lprelaxation:isColIntegral(col) then
                if ub - lb <= 1.5 or boundDist[col] ~= 0.0 or simpleLbDist[col] == 0 or simpleUbDist[col] == 0 then
                    -- since we skip the handling of variable bound constraints for all
                    -- binary and some general-integer variables here, the bound type used
                    -- should be a simple lower or upper bound
                    if simpleLbDist[col] < simpleUbDist[col] - feastol then
                        boundTypes[col] = kSimpleLb
                    elseif simpleUbDist[col] < simpleLbDist[col] - feastol then
                        boundTypes[col] = kSimpleUb
                    elseif vals[i] > 0 then
                        boundTypes[col] = kSimpleLb
                    else
                        boundTypes[col] = kSimpleUb
                    end
                    i = i + 1
                    nextElement = true
                elseif vlb.first == -1 or ubDist[col] < lbDist[col] - feastol then
                    boundTypes[col] = kVariableUb
                elseif vub.first == -1 or lbDist[col] < ubDist[col] - feastol then
                    boundTypes[col] = kVariableLb
                elseif vals[i] > 0 then
                    boundTypes[col] = kVariableUb
                else
                    boundTypes[col] = kVariableLb
                end
            else
                if lbDist[col] < ubDist[col] - feastol then
                    if vlb.first == -1 then
                        boundTypes[col] = kSimpleLb
                    elseif preferVbds or vals[i] > 0 or simpleLbDist[col] > lbDist[col] + feastol then
                        boundTypes[col] = kVariableLb
                    else
                        boundTypes[col] = kSimpleLb
                    end
                elseif ubDist[col] < lbDist[col] - feastol then
                    if vub.first == -1 then
                        boundTypes[col] = kSimpleUb
                    elseif preferVbds or vals[i] < 0 or simpleUbDist[col] > ubDist[col] + feastol then
                        boundTypes[col] = kVariableUb
                    else
                        boundTypes[col] = kSimpleUb
                    end
                elseif vals[i] > 0 then
                    if vlb.first ~= -1 then
                        boundTypes[col] = kVariableLb
                    elseif preferVbds and vub.first ~= -1 then
                        boundTypes[col] = kVariableUb
                    else
                        boundTypes[col] = kSimpleLb
                    end
                else
                    if vub.first ~= -1 then
                        boundTypes[col] = kVariableUb
                    elseif preferVbds and vlb.first ~= -1 then
                        boundTypes[col] = kVariableLb
                    else
                        boundTypes[col] = kSimpleUb
                    end
                end
            end

            if not nextElement then
                local bt = boundTypes[col]
                -- (each branch that relaxes the column away ends with remove(i))
                local relax = false
                if bt == kSimpleLb then
                    if vals[i] > 0 then
                        -- relax away using lower bound
                        thi, tlo = pairSubNum(thi, tlo, lb * vals[i])
                        boundTypes[col] = oldBoundType
                        relax = true
                    end
                elseif bt == kSimpleUb then
                    if vals[i] < 0 then
                        -- relax away using upper bound
                        thi, tlo = pairSubNum(thi, tlo, ub * vals[i])
                        boundTypes[col] = oldBoundType
                        relax = true
                    end
                elseif bt == kVariableLb then
                    thi, tlo = pairSubNum(thi, tlo, vlb.second.constant * vals[i])
                    vectorsum:add(vlb.first, vals[i] * vlb.second.coef)
                    if vals[i] > 0 then
                        boundTypes[col] = oldBoundType
                        relax = true
                    end
                elseif bt == kVariableUb then
                    thi, tlo = pairSubNum(thi, tlo, vub.second.constant * vals[i])
                    vectorsum:add(vub.first, vals[i] * vub.second.coef)
                    vals[i] = -vals[i]
                    if vals[i] > 0 then
                        boundTypes[col] = oldBoundType
                        relax = true
                    end
                else -- kUnused
                    vectorsum:clear()
                    return false, rhs, integersPositive
                end
                if relax then
                    -- remove(i)
                    numNz = numNz - 1
                    inds[i] = inds[numNz]
                    vals[i] = vals[numNz]
                    inds[numNz] = 0
                    vals[numNz] = 0
                else
                    -- move to next element
                    i = i + 1
                end
            end
        end
    end

    if vectorsum:getNonzeros().n ~= 0 then
        for k = 0, numNz - 1 do
            if vals[k] ~= 0.0 then vectorsum:add(inds[k], vals[k]) end
        end

        local maxError = 0.0
        local termIsZero = H.termIsZero
        local epsilon = mip.mipdata_.epsilon
        local IsZero = function(col, val)
            if termIsZero(val, getLb(col), getUb(col), epsilon) then return true end
            return false
        end

        vectorsum:cleanup(IsZero)
        if maxError > feastol then
            vectorsum:clear()
            return false, rhs, integersPositive
        end

        -- inds = vectorsum.getNonzeros(): a copy into the caller's vector
        local nonzeros = vectorsum:getNonzeros()
        numNz = nonzeros.n
        for k = 0, numNz - 1 do inds[k] = nonzeros[k] end
        inds.n = numNz

        vecResize(vals, numNz, 0.0)
        -- (vectorsum:getValue(index) written out: entry.hi + entry.lo)
        local values = vectorsum.values
        for j = 0, numNz - 1 do
            local entry = values[inds[j]]
            vals[j] = entry.hi + entry.lo
        end

        vectorsum:clear()
    else
        vecResize(vals, numNz, 0.0)
        vecResize(inds, numNz, 0)
    end

    for j = 0, numNz - 1 do
        local col = inds[j]

        local skip = enforceSameBds and boundTypes[col] ~= kUnused

        if not skip then
            -- get bounds (getLb, getUb written out)
            local lb, ub
            if col < slackOffset then
                lb = col_lower[col]
                ub = col_upper[col]
            else
                lb = lprelaxation:slackLower(col - slackOffset, globaldom_)
                ub = lprelaxation:slackUpper(col - slackOffset, globaldom_)
            end

            -- variable should not be free

            -- set bound type for previously unprocessed integer-constrained variables
            if not lprelaxation:isColIntegral(col) and boundTypes[col] ~= kUnused then skip = true end

            -- do not overwrite bound type for integral slacks from vlb / vub
            -- constraints
            if not skip and (boundTypes[col] == kVariableLb or boundTypes[col] == kVariableUb) then skip = true end

            if not skip then
                -- complement integers to make coefficients positive if both bounds are
                -- finite; otherwise, complement integers with closest bound.
                -- take into account 'integersPositive' provided by caller.
                if integersPositive then
                    if (lb ~= -kHighsInf and vals[j] > 0) or ub == kHighsInf then
                        boundTypes[col] = kSimpleLb
                    else
                        boundTypes[col] = kSimpleUb
                    end
                else
                    if lbDist[col] < ubDist[col] then
                        boundTypes[col] = kSimpleLb
                    else
                        boundTypes[col] = kSimpleUb
                    end
                end
            end
        end
    end

    vecResize(upper, numNz, 0.0)
    vecResize(solval, numNz, 0.0)

    for j = 0, numNz - 1 do
        local col = inds[j]

        -- (getLb, getUb written out)
        local lb, ub
        if col < slackOffset then
            lb = col_lower[col]
            ub = col_upper[col]
        else
            lb = lprelaxation:slackLower(col - slackOffset, globaldom_)
            ub = lprelaxation:slackUpper(col - slackOffset, globaldom_)
        end

        upper[j] = ub - lb

        local bt = boundTypes[col]
        if bt == kSimpleLb then
            -- shift (lower bound): tmpRhs -= lb * vals[j]
            local a = -(lb * vals[j])
            local x = a + thi
            local z = x - a
            tlo = tlo + ((a - (x - z)) + (thi - z))
            thi = x
            solval[j] = lbDist[col]
        elseif bt == kSimpleUb then
            -- complement (upper bound): tmpRhs -= ub * vals[j]
            local a = -(ub * vals[j])
            local x = a + thi
            local z = x - a
            tlo = tlo + ((a - (x - z)) + (thi - z))
            thi = x
            vals[j] = -vals[j]
            solval[j] = ubDist[col]
        elseif bt == kVariableLb then
            solval[j] = lbDist[col]
        elseif bt == kVariableUb then
            solval[j] = ubDist[col]
        else -- kUnused
            return false, rhs, integersPositive
        end

        -- check if all integer-constrained variables have positive coefficients
        if lprelaxation:isColIntegral(col) then integersPositive = integersPositive and vals[j] > 0 end
    end

    rhs = (thi + tlo)

    if numNz == 0 and rhs >= -feastol then return false, rhs, integersPositive end

    return true, rhs, integersPositive
end

-- bool untransform(std::vector<double>& vals, std::vector<HighsInt>& inds, double& rhs, bool integral = false):
-- returns the result, rhs
function HighsTransformedLp:untransform(vals, inds, rhs, integral)
    if integral == nil then integral = false end
    local lprelaxation, globaldom_ = self.lprelaxation, self.globaldom_
    local vectorsum = self.vectorsum
    local bestVub, bestVlb = self.bestVub, self.bestVlb
    local boundTypes = self.boundTypes

    local thi, tlo = rhs, 0.0 -- tmpRhs = HighsCDouble.new(rhs)
    local mip = lprelaxation:getMipSolver()
    local slackOffset = mip:numCol()

    local numNz = inds.n

    for i = 0, numNz - 1 do
        if vals[i] ~= 0.0 then
            local col = inds[i]

            local bt = boundTypes[col]
            if bt == kVariableLb then
                thi, tlo = pairAddNum(thi, tlo, bestVlb[col].second.constant * vals[i])
                vectorsum:add(bestVlb[col].first, -vals[i] * bestVlb[col].second.coef)
                vectorsum:add(col, vals[i])
            elseif bt == kVariableUb then
                thi, tlo = pairSubNum(thi, tlo, bestVub[col].second.constant * vals[i])
                vectorsum:add(bestVub[col].first, vals[i] * bestVub[col].second.coef)
                vectorsum:add(col, -vals[i])
            elseif bt == kSimpleLb then
                if col < slackOffset then
                    thi, tlo = pairAddNum(thi, tlo, vals[i] * globaldom_.col_lower_[col])
                    vectorsum:add(col, vals[i])
                else
                    local row = col - slackOffset
                    thi, tlo = pairAddNum(thi, tlo, vals[i] * lprelaxation:slackLower(row, globaldom_))

                    local rowlen, rowinds, rowvals, rowstart = lprelaxation:getRow(row)
                    rowstart = rowstart or 0

                    for j = 0, rowlen - 1 do vectorsum:add(rowinds[rowstart + j], vals[i] * rowvals[rowstart + j]) end
                end
            elseif bt == kSimpleUb then
                if col < slackOffset then
                    thi, tlo = pairSubNum(thi, tlo, vals[i] * globaldom_.col_upper_[col])
                    vectorsum:add(col, -vals[i])
                else
                    local row = col - slackOffset
                    thi, tlo = pairSubNum(thi, tlo, vals[i] * lprelaxation:slackUpper(row, globaldom_))
                    vals[i] = -vals[i]

                    local rowlen, rowinds, rowvals, rowstart = lprelaxation:getRow(row)
                    rowstart = rowstart or 0

                    for j = 0, rowlen - 1 do vectorsum:add(rowinds[rowstart + j], vals[i] * rowvals[rowstart + j]) end
                end
            else -- kUnused
                vectorsum:clear()
                return false, rhs
            end
        end
    end

    if integral then
        -- if the cut is integral, we just round all coefficient values and the
        -- right hand side to the nearest integral value, as small deviation
        -- only come from numerical errors during resubstitution of slack variables

        local IsZero = function(col, val) return math_abs(val) < 0.5 end

        vectorsum:cleanup(IsZero)
        rhs = round(thi + tlo)
    else
        local abort = false
        local termIsZero = H.termIsZero
        local epsilon, feastol = mip.mipdata_.epsilon, mip.mipdata_.feastol
        local IsZero = function(col, val)
            if termIsZero(val, globaldom_.col_lower_[col], globaldom_.col_upper_[col], epsilon) then return true end
            local absval = math_abs(val)

            if absval <= feastol then
                if val > 0 then
                    if globaldom_.col_lower_[col] == -kHighsInf then
                        abort = true
                    else
                        thi, tlo = pairSubNum(thi, tlo, val * globaldom_.col_lower_[col])
                    end
                else
                    if globaldom_.col_upper_[col] == kHighsInf then
                        abort = true
                    else
                        thi, tlo = pairSubNum(thi, tlo, val * globaldom_.col_upper_[col])
                    end
                end
                return true
            end
            return false
        end

        vectorsum:cleanup(IsZero)
        if abort then
            vectorsum:clear()
            return false, rhs
        end
        rhs = (thi + tlo)
    end

    -- inds = vectorsum.getNonzeros(): a copy into the caller's vector
    local nonzeros = vectorsum:getNonzeros()
    numNz = nonzeros.n
    for k = 0, numNz - 1 do inds[k] = nonzeros[k] end
    inds.n = numNz
    vecResize(vals, numNz, 0.0)

    if integral then
        for i = 0, numNz - 1 do vals[i] = round(vectorsum:getValue(inds[i])) end
    else
        for i = 0, numNz - 1 do vals[i] = vectorsum:getValue(inds[i]) end
    end
    vectorsum:clear()

    return true, rhs
end
