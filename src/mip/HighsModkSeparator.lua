-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsModkSeparator.cpp and HighsModkSeparator.h, HiGHS 1.16.0. MIT licence.
--
-- Mod-k cuts (k = 2, 3, 5, 7) from the system of tight integral rows, solved
-- in GF(k) by HighsGFkSolve.
--
-- Differences in form:
--   - The template separateModKCuts<k> takes k as its first argument.
--   - lpRelaxation:getRow(row) returns len, rowinds, rowvals, offset (the
--     C++ fills a length and two pointers).
--   - transform and generateCut return their result followed by their in-out
--     scalars (rhs and integralPositive; rhs).
--   - The keys of usedWeights (HighsHashTable<std::vector<SolutionEntry>>)
--     are copies of the weights, hashed by the 32-bit words of their entries
--     (index, weight) as the C++ hashes the bytes of the vector.
local H = LibILP.highs

local vec, vecNew, vecPush, vecClear, vecResize = H.vec, H.vecNew, H.vecPush, H.vecClear, H.vecResize
local HighsHashTable = H.HighsHashTable
local HighsHashHelpers = H.HighsHashHelpers
local HighsIntegers = H.HighsIntegers
local math_abs, math_fmod = math.abs, math.fmod
local setmetatable = setmetatable

local TWO32 = 4294967296

local function class(name)
    local c = H[name]
    if not c or not c.new then H.notPorted(name) end
    return c
end

-- HighsHashTable<std::vector<HighsGFkSolve::SolutionEntry>>
local weightWords = {}
local usedWeightsFunctions = {
    hash = function(weights)
        for i = 0, weights.n - 1 do
            weightWords[2 * i] = weights[i].index % TWO32
            weightWords[2 * i + 1] = weights[i].weight % TWO32
        end
        return HighsHashHelpers.vector_hash(weightWords, 2 * weights.n)
    end,
    equal = function(a, b)
        if a.n ~= b.n then return false end
        for i = 0, a.n - 1 do
            if a[i].index ~= b[i].index or a[i].weight ~= b[i].weight then return false end
        end
        return true
    end,
}

-- template <HighsInt k, typename FoundModKCut>
-- static bool separateModKCuts(intSystemValue, intSystemIndex, intSystemStart,
--                              const HighsCutPool& cutpool, HighsInt numCol, FoundModKCut&& foundModKCut)
local function separateModKCuts(k, intSystemValue, intSystemIndex, intSystemStart, cutpool, numCol, foundModKCut)
    local GFkSolve = class("HighsGFkSolve").new()

    local numCuts = cutpool:getNumCuts()

    GFkSolve:fromCSC(k, intSystemValue, intSystemIndex, intSystemStart, numCol + 1)
    GFkSolve:setRhs(k, numCol, 1)
    GFkSolve:solve(k, foundModKCut)

    return cutpool:getNumCuts() ~= numCuts
end

local HighsModkSeparator = setmetatable({}, { __index = H.HighsSeparator })
HighsModkSeparator.__index = HighsModkSeparator
H.HighsModkSeparator = HighsModkSeparator
HighsModkSeparator.separateModKCuts = separateModKCuts

function HighsModkSeparator.new(mipsolver)
    local self = H.HighsSeparator.new(mipsolver, H.kModKSepaString)
    return setmetatable(self, HighsModkSeparator)
end

function HighsModkSeparator:separateLpSolution(lpRelaxation, lpAggregator, transLp, cutpool)
    local mipsolver = lpRelaxation:getMipSolver()
    local lp = lpRelaxation:getLp()
    local mipdata = mipsolver.mipdata_
    local a_start, a_index = lp.a_matrix_.start_, lp.a_matrix_.index_

    local skipRow = vecNew(lp.num_row_, false)

    -- mark all rows that have continuous variables with a nonzero solution value
    -- in the transformed LP to be skipped
    local continuous_cols = mipdata.continuous_cols
    for c = 0, continuous_cols.n - 1 do
        local col = continuous_cols[c]
        if transLp:boundDistance(col) ~= 0 then
            local start = a_start[col]
            local end_ = a_start[col + 1]

            for i = start, end_ - 1 do skipRow[a_index[i]] = true end
        end
    end

    local cutGen = class("HighsCutGeneration").new(lpRelaxation, cutpool)

    -- std::vector<std::pair<HighsInt, double>>
    local integralScales = vec()
    local intSystemValue = vec()
    local intSystemIndex = vec()
    local intSystemStart = vec()

    vecPush(intSystemStart, 0)

    local inds = vec()
    local vals = vec()
    local scaleVals = vec()

    local upper = vec()
    local solval = vec()
    local rhs

    local lpSolution = lpRelaxation:getSolution()
    local numNonzeroRhs = 0
    -- HighsInt maxIntRowLen = 1000 + 0.1 * lp.num_col_ (truncated)
    local maxIntRowLen = math.floor(1000 + 0.1 * lp.num_col_)
    local feastol, epsilon = mipdata.feastol, mipdata.epsilon

    for row = 0, lp.num_row_ - 1 do
        if row % 16 == 15 then H.tick() end -- (the port's yield point)
        -- (a `continue` of the C++ loop is the end of this block)
        local leqRow
        local use = not skipRow[row]

        if use then
            if lp.row_upper_[row] - lpSolution.row_value[row] <= feastol then
                leqRow = true
            elseif lpSolution.row_value[row] - lp.row_lower_[row] <= feastol then
                leqRow = false
            else
                use = false
            end
        end

        local rowlen
        if use then
            local rowinds, rowvals, offset
            rowlen, rowinds, rowvals, offset = lpRelaxation:getRow(row)
            offset = offset or 0

            vecResize(inds, rowlen)
            vecResize(vals, rowlen)
            if leqRow then
                rhs = lp.row_upper_[row]
                for i = 0, rowlen - 1 do
                    inds[i] = rowinds[offset + i]
                    vals[i] = rowvals[offset + i]
                end
            else
                rhs = -lp.row_lower_[row]
                for i = 0, rowlen - 1 do
                    inds[i] = rowinds[offset + i]
                    vals[i] = -rowvals[offset + i]
                end
            end

            local integralPositive = false
            local ok
            ok, rhs, integralPositive = transLp:transform(vals, upper, solval, inds, rhs, integralPositive, true)
            if not ok then use = false end
        end

        if use then
            rowlen = inds.n
            if rowlen > maxIntRowLen then
                local intRowLen = 0
                for i = 0, rowlen - 1 do
                    if not (solval[i] <= feastol) and not mipsolver:isColContinuous(inds[i]) then
                        intRowLen = intRowLen + 1
                    end
                end

                -- skip row if either too long or 0 = 0 row
                if intRowLen > maxIntRowLen or (intRowLen == 0 and math_abs(rhs) <= epsilon) then use = false end
            end
        end

        if use then
            local intscale
            local intrhs

            if not lpRelaxation:isRowIntegral(row) then
                vecClear(scaleVals)
                for i = 0, rowlen - 1 do
                    if not mipsolver:isColContinuous(inds[i]) then
                        if solval[i] > feastol then vecPush(scaleVals, vals[i]) end
                    end
                end

                if math_abs(rhs) > epsilon then vecPush(scaleVals, -rhs) end
                if scaleVals.n == 0 then use = false end

                if use then
                    intscale = HighsIntegers.integralScale(scaleVals, feastol, epsilon)
                    if intscale == 0.0 or intscale > 1e6 then use = false end
                end

                if use then
                    intrhs = HighsIntegers.nearestInteger(intscale * rhs)

                    for i = 0, rowlen - 1 do
                        if not mipsolver:isColContinuous(inds[i]) then
                            if solval[i] > feastol then
                                vecPush(intSystemIndex, inds[i])
                                vecPush(intSystemValue, HighsIntegers.nearestInteger(intscale * vals[i]))
                            end
                        end
                    end
                end
            else
                intscale = 1.0
                intrhs = HighsIntegers.nearestInteger(rhs)

                for i = 0, rowlen - 1 do
                    if solval[i] > feastol then
                        vecPush(intSystemIndex, inds[i])
                        vecPush(intSystemValue, HighsIntegers.nearestInteger(vals[i]))
                    end
                end
            end

            if use then
                if intrhs ~= 0 then numNonzeroRhs = numNonzeroRhs + 1 end

                vecPush(intSystemIndex, lp.num_col_)
                vecPush(intSystemValue, intrhs)
                vecPush(intSystemStart, intSystemValue.n)
                vecPush(integralScales, { first = row, second = intscale })
            end
        end
    end

    if integralScales.n == 0 or numNonzeroRhs == 0 then return end

    local usedWeights = HighsHashTable.new(nil, usedWeightsFunctions)
    -- std::unordered_set<std::vector<HighsGFkSolve::SolutionEntry>,
    --                   HighsVectorHasher, HighsVectorEqual>
    --    usedWeights;
    local k
    local function foundCut(weights, rhsIndex)
        -- cuts which come from a single row can already be found with the
        -- aggregation heuristic
        if weights.n == 0 then return end

        -- pdqsort(weights.begin(), weights.end()): by index, which is distinct
        for i = 1, weights.n - 1 do
            local x = weights[i]
            local j = i - 1
            while j >= 0 and x.index < weights[j].index do
                weights[j + 1] = weights[j]
                j = j - 1
            end
            weights[j + 1] = x
        end
        local key = vec()
        for i = 0, weights.n - 1 do key[i] = { index = weights[i].index, weight = weights[i].weight } end
        key.n = weights.n
        if not usedWeights:insert(key) then return end

        for i = 0, weights.n - 1 do
            local w = weights[i]
            local weight = integralScales[w.index].second * (math_fmod(w.weight * (k - 1), k) / k)
            local row = integralScales[w.index].first
            lpAggregator:addRow(row, weight)
        end

        lpAggregator:getCurrentAggregation(inds, vals, false)

        rhs = 0.0
        local _
        _, rhs = cutGen:generateCut(transLp, inds, vals, rhs, true)

        if k ~= 2 then
            lpAggregator:clear()
            for i = 0, weights.n - 1 do
                local w = weights[i]
                local weight = integralScales[w.index].second * (w.weight / k)
                local row = integralScales[w.index].first
                lpAggregator:addRow(row, weight)
            end
        end

        lpAggregator:getCurrentAggregation(inds, vals, true)

        rhs = 0.0
        _, rhs = cutGen:generateCut(transLp, inds, vals, rhs, true)

        lpAggregator:clear()
    end

    k = 2
    if separateModKCuts(2, intSystemValue, intSystemIndex, intSystemStart, cutpool, lp.num_col_, foundCut) then
        return
    end

    usedWeights:clear()
    k = 3
    if separateModKCuts(3, intSystemValue, intSystemIndex, intSystemStart, cutpool, lp.num_col_, foundCut) then
        return
    end

    usedWeights:clear()
    k = 5
    if separateModKCuts(5, intSystemValue, intSystemIndex, intSystemStart, cutpool, lp.num_col_, foundCut) then
        return
    end

    usedWeights:clear()
    k = 7
    if separateModKCuts(7, intSystemValue, intSystemIndex, intSystemStart, cutpool, lp.num_col_, foundCut) then
        return
    end
end
