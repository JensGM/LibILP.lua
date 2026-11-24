-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsPathSeparator.cpp and HighsPathSeparator.h, HiGHS 1.16.0. MIT licence.
--
-- Cuts from aggregations of rows along paths of continuous variables, and
-- path mixing cuts.
--
-- Differences in form:
--   - lpRelaxation:getRow(i) returns len, rowinds, rowvals, offset (the C++
--     fills a length and two pointers); the row is rowinds[offset + j].
--   - generateCut, transform, untransform and finalizeAndAddCut return their
--     result followed by their in-out scalars (rhs; for transform rhs and
--     integralPositive).
--   - std::exp2(std::ceil(std::log2(x))) is computed from math.frexp, which
--     gives the same, exact, result.
local H = LibILP.highs

local vec, vecNew, vecPush, vecClear, vecResize, vecCopy = H.vec, H.vecNew, H.vecPush, H.vecClear, H.vecResize,
    H.vecCopy
local kHighsInf = H.kHighsInf
local kHighsTiny = H.kHighsTiny
local HighsCDouble = H.HighsCDouble
local HighsHashTable = H.HighsHashTable
local math_abs, math_frexp = math.abs, math.frexp
local stdmax = H.stdmax
local setmetatable = setmetatable

local function class(name)
    local c = H[name]
    if not c or not c.new then H.notPorted(name) end
    return c
end

-- enum class RowType : int8_t
local RowType = { kUnusuable = -2, kGeq = -1, kEq = 0, kLeq = 1 }

-- std::exp2(std::ceil(std::log2(x))) for x > 0
local function exp2CeilLog2(x)
    local m, e = math_frexp(x)
    if m == 0.5 then return 2 ^ (e - 1) end
    return 2 ^ e
end

local HighsPathSeparator = setmetatable({}, { __index = H.HighsSeparator })
HighsPathSeparator.__index = HighsPathSeparator
H.HighsPathSeparator = HighsPathSeparator
HighsPathSeparator.RowType = RowType

function HighsPathSeparator.new(mipsolver)
    local self = H.HighsSeparator.new(mipsolver, H.kPathAggrSepaString)
    self.randgen = class("HighsRandom").new()
    self.randgen:initialise(mipsolver.options_mip_.random_seed)
    return setmetatable(self, HighsPathSeparator)
end

function HighsPathSeparator:separateLpSolution(lpRelaxation, lpAggregator, transLp, cutpool)
    local mip = lpRelaxation:getMipSolver()
    local lp = lpRelaxation:getLp()
    local lpSolution = lpRelaxation:getSolution()
    local randgen = self.randgen
    local feastol = mip.mipdata_.feastol
    local a_start, a_index, a_value = lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_

    local rowtype = vecNew(lp.num_row_, 0)
    for i = 0, lp.num_row_ - 1 do
        if lp.row_lower_[i] == lp.row_upper_[i] then
            rowtype[i] = RowType.kEq
        else
            local lowerslack = kHighsInf
            local upperslack = kHighsInf

            if lp.row_lower_[i] ~= -kHighsInf then lowerslack = lpSolution.row_value[i] - lp.row_lower_[i] end

            if lp.row_upper_[i] ~= kHighsInf then upperslack = lp.row_upper_[i] - lpSolution.row_value[i] end

            if lowerslack > feastol and upperslack > feastol then
                rowtype[i] = RowType.kUnusuable
            elseif lowerslack < upperslack then
                rowtype[i] = RowType.kGeq
            else
                rowtype[i] = RowType.kLeq
            end
        end
    end

    local numContinuous = vecNew(lp.num_row_, 0)

    local continuous_cols = mip.mipdata_.continuous_cols
    local maxAggrRowSize = 0
    for k = 0, continuous_cols.n - 1 do
        local col = continuous_cols[k]
        if transLp:boundDistance(col) ~= 0.0 then
            maxAggrRowSize = maxAggrRowSize + a_start[col + 1] - a_start[col]
            for i = a_start[col], a_start[col + 1] - 1 do
                numContinuous[a_index[i]] = numContinuous[a_index[i]] + 1
            end
        end
    end

    H.tick() -- (the port's yield point)
    local colSubstitutions = vec()
    for k = 0, lp.num_col_ - 1 do colSubstitutions[k] = { first = -1, second = 0.0 } end
    colSubstitutions.n = lp.num_col_

    -- identify equality rows where only a single continuous variable with nonzero
    -- transformed solution value is present. Mark those columns and remember the
    -- rows so that we can always substitute such columns away using this equation
    -- and block the equation from being used as a start row
    for i = 0, lp.num_row_ - 1 do
        if rowtype[i] == RowType.kEq and numContinuous[i] == 1 then
            local len, rowinds, rowvals, offset = lpRelaxation:getRow(i)
            offset = offset or 0

            -- find continuous variable
            local col = -1
            local val = 0.0
            for j = 0, len - 1 do
                local c = rowinds[offset + j]
                if not mip:isColIntegral(c) and transLp:boundDistance(c) ~= 0.0 then
                    col = c
                    val = rowvals[offset + j]
                    break
                end
            end

            if colSubstitutions[col].first == -1 then
                colSubstitutions[col].first = i
                colSubstitutions[col].second = val
                rowtype[i] = RowType.kUnusuable
            end
        end
    end

    -- for each continuous variable with nonzero transformed solution value
    -- remember the <= and == rows where it is present with a positive coefficient
    -- in its set of in-arc rows. Treat >= rows as <= rows with reversed sign
    -- The reason to only store one set of rows for one sign of the coefficients
    -- is that this directs the selection to be more diverse. Consider
    -- aggregations of 2 rows where we allow both directions. When one of the rows
    -- is used as start row we can always select the other one. When we only
    -- project out variables with negative coefficients we give the aggregation
    -- path an orientation and avoid this situation. For each aggregation of rows
    -- the cut generation will try the reversed orientation in any case too.

    H.tick() -- (the port's yield point)
    local inArcRows = vec()
    local colInArcs = vec()
    local outArcRows = vec()
    local colOutArcs = vec()
    for k = 0, lp.num_col_ - 1 do
        colInArcs[k] = { first = 0, second = 0 }
        colOutArcs[k] = { first = 0, second = 0 }
    end
    colInArcs.n = lp.num_col_
    colOutArcs.n = lp.num_col_

    for k = 0, continuous_cols.n - 1 do
        local col = continuous_cols[k]
        if transLp:boundDistance(col) ~= 0.0 and colSubstitutions[col].first == -1 then
            colInArcs[col].first = inArcRows.n
            colOutArcs[col].first = outArcRows.n
            for i = a_start[col], a_start[col + 1] - 1 do
                local t = rowtype[a_index[i]]
                if t == RowType.kLeq then
                    if a_value[i] < 0 then
                        vecPush(inArcRows, { first = a_index[i], second = a_value[i] })
                    else
                        vecPush(outArcRows, { first = a_index[i], second = a_value[i] })
                    end
                elseif t == RowType.kGeq then
                    if a_value[i] > 0 then
                        vecPush(inArcRows, { first = a_index[i], second = a_value[i] })
                    else
                        vecPush(outArcRows, { first = a_index[i], second = a_value[i] })
                    end
                elseif t == RowType.kEq then
                    vecPush(inArcRows, { first = a_index[i], second = a_value[i] })
                    vecPush(outArcRows, { first = a_index[i], second = a_value[i] })
                end
                -- (kUnusuable: continue)
            end

            colInArcs[col].second = inArcRows.n
            colOutArcs[col].second = outArcRows.n
        end
    end

    local cutGen = class("HighsCutGeneration").new(lpRelaxation, cutpool)
    local baseRowInds = vec()
    local baseRowVals = vec()
    local maxPathLen = 6
    local currentPath = {}
    -- std::vector<std::pair<std::vector<HighsInt>, std::vector<double>>>
    local aggregatedPath = vec()
    local scales = {}
    H.tick() -- (the port's yield point)
    for i = 0, lp.num_row_ - 1 do
        if i % 8 == 7 then H.tick() end -- (the port's yield point)
        local usable = true
        local t = rowtype[i]
        if t == RowType.kUnusuable then
            usable = false
        elseif t == RowType.kEq then
            if lpSolution.row_dual[i] <= mip.mipdata_.epsilon then
                scales[0] = 1.0
                scales[1] = -1.0
            else
                scales[0] = -1.0
                scales[1] = 1.0
            end
        elseif t == RowType.kLeq then
            scales[0] = 1.0
            scales[1] = -1.0
        elseif t == RowType.kGeq then
            scales[0] = -1.0
            scales[1] = 1.0
        end

        if usable then
            local success = false

            for s = 0, 1 do
                lpAggregator:addRow(i, scales[s])

                currentPath[0] = i
                local currPathLen = 1

                local function isRowInCurrentPath(row)
                    for j = 0, currPathLen - 1 do
                        if currentPath[j] == row then return true end
                    end
                    return false
                end

                local tryNegatedScale = false
                local maxWeight = 1. / feastol
                local minWeight = feastol

                local function checkWeight(w)
                    w = math_abs(w)
                    return w <= maxWeight and w >= minWeight
                end

                local function skipCol(col, colArcs, arcRows, otherColArcs, otherArcRows)
                    if currPathLen == 1 and not tryNegatedScale then
                        if colArcs[col].second - colArcs[col].first <= currPathLen then
                            for k = colArcs[col].first, colArcs[col].second - 1 do
                                if arcRows[k].first ~= i then
                                    tryNegatedScale = true
                                    break
                                end
                            end
                        else
                            tryNegatedScale = true
                        end
                    end

                    if otherColArcs[col].first == otherColArcs[col].second then return true end
                    if otherColArcs[col].second - otherColArcs[col].first <= currPathLen then
                        for k = otherColArcs[col].first, otherColArcs[col].second - 1 do
                            if not isRowInCurrentPath(otherArcRows[k].first) then return false end
                        end
                        return true
                    end
                    return false
                end

                -- bool findRow(bestArcCol, val, colArcs, arcRows, HighsInt& row, double& weight):
                -- returns the result, row and weight
                local function findRow(bestArcCol, val, colArcs, arcRows, row, weight)
                    local arcRow = randgen:integer(colArcs[bestArcCol].first, colArcs[bestArcCol].second)
                    local r = arcRows[arcRow].first
                    local w = -val / arcRows[arcRow].second
                    if not isRowInCurrentPath(r) and checkWeight(w) then return true, r, w end

                    for nextRow = arcRow + 1, colArcs[bestArcCol].second - 1 do
                        r = arcRows[nextRow].first
                        w = -val / arcRows[nextRow].second
                        if not isRowInCurrentPath(r) and checkWeight(w) then return true, r, w end
                    end

                    for nextRow = colArcs[bestArcCol].first, arcRow - 1 do
                        r = arcRows[nextRow].first
                        w = -val / arcRows[nextRow].second
                        if not isRowInCurrentPath(r) and checkWeight(w) then return true, r, w end
                    end

                    return false, row, weight
                end

                vecClear(aggregatedPath)

                while currPathLen ~= maxPathLen do
                    H.tick() -- (the port's yield point)
                    lpAggregator:getCurrentAggregation(baseRowInds, baseRowVals, false)
                    local baseRowLen = baseRowInds.n
                    local addedSubstitutionRows = false

                    local bestOutArcCol = -1
                    local outArcColVal = 0.0
                    local outArcColBoundDist = 0.0

                    local bestInArcCol = -1
                    local inArcColVal = 0.0
                    local inArcColBoundDist = 0.0

                    for j = 0, baseRowLen - 1 do
                        local col = baseRowInds[j]
                        if not (col >= lp.num_col_ or transLp:boundDistance(col) == 0.0 or
                                lpRelaxation:isColIntegral(col)) then
                            if colSubstitutions[col].first ~= -1 then
                                addedSubstitutionRows = true
                                lpAggregator:addRow(colSubstitutions[col].first,
                                    -baseRowVals[j] / colSubstitutions[col].second)
                            elseif not addedSubstitutionRows then
                                if baseRowVals[j] < 0 then
                                    if not skipCol(col, colOutArcs, outArcRows, colInArcs, inArcRows) then
                                        if bestOutArcCol == -1 or transLp:boundDistance(col) > outArcColBoundDist then
                                            bestOutArcCol = col
                                            outArcColVal = baseRowVals[j]
                                            outArcColBoundDist = transLp:boundDistance(col)
                                        end
                                    end
                                else
                                    if not skipCol(col, colInArcs, inArcRows, colOutArcs, outArcRows) then
                                        if bestInArcCol == -1 or transLp:boundDistance(col) > inArcColBoundDist then
                                            bestInArcCol = col
                                            inArcColVal = baseRowVals[j]
                                            inArcColBoundDist = transLp:boundDistance(col)
                                        end
                                    end
                                end
                            end
                        end
                    end

                    if not addedSubstitutionRows then
                        -- generate cut
                        local rhs = 0
                        success, rhs = cutGen:generateCut(transLp, baseRowInds, baseRowVals, rhs)

                        lpAggregator:getCurrentAggregation(baseRowInds, baseRowVals, true)
                        if aggregatedPath.n ~= 0 or bestOutArcCol ~= -1 or bestInArcCol ~= -1 then
                            vecPush(aggregatedPath, { first = vecCopy(baseRowInds), second = vecCopy(baseRowVals) })
                        end

                        -- generate reverse cut
                        rhs = 0
                        local reverseSuccess
                        reverseSuccess, rhs = cutGen:generateCut(transLp, baseRowInds, baseRowVals, rhs)
                        success = success or reverseSuccess

                        if success or (bestOutArcCol == -1 and bestInArcCol == -1) then break end

                        -- we prefer to use an out edge if the bound distances are equal in
                        -- feasibility tolerance otherwise we choose an inArc. This tie
                        -- breaking is arbitrary, but we should direct the substitution to
                        -- prefer one direction to increase diversity.
                        local row = -1
                        local weight = 0.0
                        local found
                        if bestInArcCol == -1 or
                            (bestOutArcCol ~= -1 and outArcColBoundDist >= inArcColBoundDist - feastol) then
                            found, row, weight = findRow(bestOutArcCol, outArcColVal, colInArcs, inArcRows, row, weight)
                            if not found then
                                if bestInArcCol == -1 then break end
                                found, row, weight =
                                    findRow(bestInArcCol, inArcColVal, colOutArcs, outArcRows, row, weight)
                                if not found then break end
                            end
                        else
                            found, row, weight = findRow(bestInArcCol, inArcColVal, colOutArcs, outArcRows, row, weight)
                            if not found then break end
                        end

                        currentPath[currPathLen] = row
                        lpAggregator:addRow(row, weight)
                        currPathLen = currPathLen + 1
                    end
                end

                -- if the path has length at least 2 try to separate a path mixing cut
                local pathLen = aggregatedPath.n
                if pathLen > 1 then
                    -- generate path mixing cut
                    local indexPos = HighsHashTable.new(nil, { default = 0 })

                    local inds = vec()
                    local solval = vec()
                    local upper = vec()
                    local isIntegral = vec()

                    local rhs = vecNew(pathLen, 0.0)
                    local tmpUpper = vec()
                    local tmpSolval = vec()

                    local delta = 1.0

                    transLp:initMultiRowTransform()

                    for k = 0, pathLen - 1 do
                        local integralPositive = false

                        local ok
                        ok, rhs[k], integralPositive = transLp:transform(aggregatedPath[k].second, tmpUpper, tmpSolval,
                            aggregatedPath[k].first, rhs[k], integralPositive, false, true)
                        if not ok then
                            pathLen = k
                            break
                        end

                        if k == 0 then
                            if rhs[k] > kHighsTiny then
                                pathLen = k
                                break
                            end
                            if rhs[k] >= -feastol then rhs[k] = 0 end
                        elseif rhs[k] >= rhs[k - 1] - feastol then
                            pathLen = k
                            break
                        end

                        delta = stdmax(math_abs(rhs[k]), delta)

                        local pathInds, pathVals = aggregatedPath[k].first, aggregatedPath[k].second
                        local len = pathInds.n
                        for j = 0, len - 1 do
                            local index = pathInds[j]
                            local pos = indexPos:index(index)
                            if pos.value_ == 0 then
                                vecPush(inds, index)
                                vecPush(solval, tmpSolval[j])
                                vecPush(upper, tmpUpper[j])
                                vecPush(isIntegral, lpRelaxation:isColIntegral(index))
                                if isIntegral[isIntegral.n - 1] then delta = stdmax(math_abs(pathVals[j]), delta) end
                                pos.value_ = inds.n
                            else
                                if isIntegral[pos.value_ - 1] then delta = stdmax(math_abs(pathVals[j]), delta) end
                            end
                        end
                    end

                    if pathLen > 1 then
                        delta = exp2CeilLog2(delta + 1.0)

                        local numInds = inds.n

                        local cutRhs = HighsCDouble.new(0.0)
                        local cutVals = vecNew(numInds, 0.0)
                        local maxFrac = vecNew(numInds, 0.0)
                        local downSum = vec()
                        local fSum = vec()
                        for j = 0, numInds - 1 do
                            downSum[j] = HighsCDouble.new(0.0)
                            fSum[j] = HighsCDouble.new(0.0)
                        end
                        downSum.n = numInds
                        fSum.n = numInds

                        local fLast = 0
                        local scale = -1.0 / delta

                        for k = 0, pathLen - 1 do
                            local f = rhs[k] * scale
                            local fDiff = HighsCDouble.new(f) - fLast
                            local pathInds, pathVals = aggregatedPath[k].first, aggregatedPath[k].second
                            local len = pathInds.n
                            cutRhs:add(fDiff)
                            for j = 0, len - 1 do
                                local ii = indexPos:index(pathInds[j]).value_ - 1

                                local gj = pathVals[j] * scale

                                if not isIntegral[ii] then
                                    cutVals[ii] = stdmax(cutVals[ii], gj)
                                else
                                    local gjdown = math.floor(gj)
                                    local hj = gj - gjdown
                                    maxFrac[ii] = stdmax(maxFrac[ii], hj)
                                    downSum[ii]:add(fDiff * gjdown)
                                    fSum[ii]:add(fDiff)

                                    if fSum[ii]:lt(maxFrac[ii]) then
                                        cutVals[ii] = (downSum[ii] + fSum[ii]):double()
                                    else
                                        cutVals[ii] = (downSum[ii] + maxFrac[ii]):double()
                                    end
                                end
                            end

                            if k > 0 then
                                local viol = cutRhs:double()
                                for j = 0, numInds - 1 do viol = viol - solval[j] * cutVals[j] end

                                viol = viol * delta

                                if viol > 10 * feastol then
                                    scale = -delta
                                    local cutRhsVal = cutRhs:double() * scale
                                    for j = 0, numInds - 1 do cutVals[j] = cutVals[j] * scale end

                                    for j = numInds - 1, 0, -1 do
                                        if math_abs(cutVals[j]) <= mip.mipdata_.epsilon then
                                            numInds = numInds - 1
                                            cutVals[j], cutVals[numInds] = cutVals[numInds], cutVals[j]
                                            inds[j], inds[numInds] = inds[numInds], inds[j]
                                        end
                                    end

                                    vecResize(cutVals, numInds)
                                    vecResize(inds, numInds)

                                    local ok
                                    ok, cutRhsVal = transLp:untransform(cutVals, inds, cutRhsVal)
                                    if ok then
                                        local added
                                        added, cutRhsVal = cutGen:finalizeAndAddCut(transLp:getGlobaldom(), inds, cutVals,
                                            cutRhsVal)
                                        success = success or added
                                    end

                                    -- printf("cut is violated for k = %d\n", k);
                                    break
                                end
                            end
                            fLast = f
                        end
                    end
                end

                lpAggregator:clear()

                if not tryNegatedScale then break end
            end
        end
    end
end
