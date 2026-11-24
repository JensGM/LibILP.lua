-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsTableauSeparator.cpp and HighsTableauSeparator.h, HiGHS 1.16.0. MIT licence.
--
-- Cuts from rows of the simplex tableau of fractional basic integer
-- variables.
--
-- Differences in form:
--   - pdqsort and pdqsort_branchless are a stable sort: the orders of the
--     first two sorts are total (they end on a hash); the last one
--     (FractionalInteger::operator<, by score) keeps fractional variables
--     of equal score in the order they had, where pdqsort_branchless leaves
--     them in an order of its own.
--   - HighsHashHelpers::hash(numTries + basisIndex) hashes an int64_t:
--     HighsHashHelpers.hash_u64 of its two halves.
--   - mipdata_.debugSolution.checkRowAggregation is not called: it does
--     nothing unless HiGHS is built with HIGHS_DEBUGSOL.
--   - generateCut(transLp, inds, vals, rhs) returns the result and rhs (an
--     in-out double& in C++).
local H = LibILP.highs

local vec, vecPush, vecResize = H.vec, H.vecPush, H.vecResize
local kHighsInf = H.kHighsInf
local HighsStatus = H.HighsStatus
local hash_u64 = H.HighsHashHelpers.hash_u64
local fractionality = H.fractionality
local math_abs, math_min, math_max, math_floor = math.abs, math.min, math.max, math.floor
local setmetatable = setmetatable
local table_sort = table.sort

local TWO32 = 4294967296

local function class(name)
    local c = H[name]
    if not c or not c.new then H.notPorted(name) end
    return c
end

-- struct FractionalInteger
local FractionalInteger = {}
FractionalInteger.__index = FractionalInteger

-- FractionalInteger(HighsInt basisIndex, double fractionality)
function FractionalInteger.new(basisIndex, fractionality_)
    return setmetatable({
        fractionality = fractionality_,
        row_ep_norm2 = 0.0,
        score = -1.0,
        basisIndex = basisIndex,
        -- std::vector<std::pair<HighsInt, double>>
        row_ep = vec(),
    }, FractionalInteger)
end

-- bool operator<(const FractionalInteger& other) const
function FractionalInteger.lt(a, b) return a.score > b.score end

local HighsTableauSeparator = setmetatable({}, { __index = H.HighsSeparator })
HighsTableauSeparator.__index = HighsTableauSeparator
H.HighsTableauSeparator = HighsTableauSeparator
HighsTableauSeparator.FractionalInteger = FractionalInteger

function HighsTableauSeparator.new(mipsolver)
    local self = H.HighsSeparator.new(mipsolver, H.kTableauSepaString)
    self.numTries = 0
    return setmetatable(self, HighsTableauSeparator)
end

-- a stable sort of v[0 .. v.n - 1] by less
local function stableSort(v, less)
    local list = {}
    for i = 0, v.n - 1 do list[i + 1] = { v[i], i } end
    table_sort(list, function(a, b)
        if less(a[1], b[1]) then return true end
        if less(b[1], a[1]) then return false end
        return a[2] < b[2]
    end)
    for i = 0, v.n - 1 do v[i] = list[i + 1][1] end
end

-- std::make_pair(score, hash(numTries + basisIndex)): hi, lo of the hash
local function hashOf(x)
    local lo = x % TWO32
    return hash_u64((x - lo) / TWO32, lo)
end

-- std::make_pair(s1, h1) > std::make_pair(s2, h2)
local function pairGreater(s1, h1hi, h1lo, s2, h2hi, h2lo)
    if s1 ~= s2 then return s1 > s2 end
    if h1hi ~= h2hi then return h1hi > h2hi end
    return h1lo > h2lo
end

function HighsTableauSeparator:separateLpSolution(lpRelaxation, lpAggregator, transLp, cutpool)
    local lpSolver = lpRelaxation:getLpSolver()
    if not lpSolver:hasInvert() then return end

    local mip = lpRelaxation:getMipSolver()
    if cutpool:getNumAvailableCuts() > mip.options_mip_.mip_pool_soft_limit then return end

    local basisinds = lpRelaxation:getLpSolver():getBasicVariablesArray()
    local numRow = lpRelaxation:numRows()
    local numCol = lpRelaxation:numCols()

    local cutGen = class("HighsCutGeneration").new(lpRelaxation, cutpool)

    local baseRowInds = vec()
    local baseRowVals = vec()

    local lpSolution = lpRelaxation:getSolution()
    local feastol = mip.mipdata_.feastol

    local fractionalBasisvars = vec()
    for i = 0, numRow - 1 do
        local my_fractionality
        local skip = false
        if basisinds[i] >= numCol then
            local row = basisinds[i] - numCol

            if not lpRelaxation:isRowIntegral(row) then
                skip = true
            else
                my_fractionality = fractionality(lpSolution.row_value[row])
            end
        else
            local col = basisinds[i]
            if mip:isColContinuous(col) then
                skip = true
            else
                my_fractionality = fractionality(lpSolution.col_value[col])
            end
        end

        if not skip and not (my_fractionality < 1000 * feastol) then
            vecPush(fractionalBasisvars, FractionalInteger.new(i, my_fractionality))
        end
    end

    if fractionalBasisvars.n == 0 then return end
    local maxTries = 5000 + self:getNumCalls() * 50 +
        math_floor((mip.mipdata_.total_lp_iterations - mip.mipdata_.heuristic_lp_iterations) / 10)
    if self.numTries >= maxTries then return end

    maxTries = maxTries - self.numTries

    maxTries = math_min(maxTries, 200 + math_floor(0.1 * math_min(numRow, mip.mipdata_.integral_cols.n)))

    if fractionalBasisvars.n > maxTries then
        local edgeWt = lpRelaxation:getLpSolver():getDualEdgeWeights()
        local numTries = self.numTries
        if edgeWt then
            -- printf("choosing %ld/%zu with DSE weights\n", maxTries, fractionalBasisvars.size());
            stableSort(fractionalBasisvars, function(fracint1, fracint2)
                local score1 = fracint1.fractionality * (1.0 - fracint1.fractionality) / edgeWt[fracint1.basisIndex]
                local score2 = fracint2.fractionality * (1.0 - fracint2.fractionality) / edgeWt[fracint2.basisIndex]
                local h1hi, h1lo = hashOf(numTries + fracint1.basisIndex)
                local h2hi, h2lo = hashOf(numTries + fracint2.basisIndex)
                return pairGreater(score1, h1hi, h1lo, score2, h2hi, h2lo)
            end)
        else
            -- printf("choosing %ld/%zu without DSE weights\n", maxTries, fractionalBasisvars.size());
            stableSort(fractionalBasisvars, function(fracint1, fracint2)
                local h1hi, h1lo = hashOf(numTries + fracint1.basisIndex)
                local h2hi, h2lo = hashOf(numTries + fracint2.basisIndex)
                return pairGreater(fracint1.fractionality, h1hi, h1lo, fracint2.fractionality, h2hi, h2lo)
            end)
        end

        vecResize(fractionalBasisvars, maxTries)
    end

    local rowEpBuffer = class("HVector").new()
    rowEpBuffer:setup(numRow)

    self.numTries = self.numTries + fractionalBasisvars.n

    for k = 0, fractionalBasisvars.n - 1 do
        local fracvar = fractionalBasisvars[k]
        -- (a `continue` of the C++ loop is the end of this block)
        if lpSolver:getBasisInverseRowSparse(fracvar.basisIndex, rowEpBuffer) == HighsStatus.kOk then
            -- handled by other separator
            if rowEpBuffer.count ~= 1 then
                fracvar.row_ep_norm2 = 0.0
                local minWeight = kHighsInf
                local maxWeight = 0.0
                for j = 0, rowEpBuffer.count - 1 do
                    local row = rowEpBuffer.index[j]
                    local weight = rowEpBuffer.array[row]
                    local maxAbsRowVal = lpRelaxation:getMaxAbsRowVal(row)

                    local scaledWeight = maxAbsRowVal * math_abs(weight)
                    if not (scaledWeight <= feastol) then
                        minWeight = math_min(minWeight, scaledWeight)
                        maxWeight = math_max(maxWeight, scaledWeight)
                        fracvar.row_ep_norm2 = fracvar.row_ep_norm2 + scaledWeight * scaledWeight
                        vecPush(fracvar.row_ep, { first = row, second = weight })
                    end
                end

                if fracvar.row_ep.n > 1 then
                    if maxWeight / minWeight <= 1e4 then
                        fracvar.score = fracvar.fractionality * (1.0 - fracvar.fractionality) / fracvar.row_ep_norm2
                    end
                end
            end
        end
    end

    -- fractionalBasisvars.erase(std::remove_if(..., score <= feastol), end)
    local out = 0
    for k = 0, fractionalBasisvars.n - 1 do
        local fracInteger = fractionalBasisvars[k]
        if not (fracInteger.score <= feastol) then
            fractionalBasisvars[out] = fracInteger
            out = out + 1
        end
    end
    vecResize(fractionalBasisvars, out)

    if fractionalBasisvars.n == 0 then return end

    stableSort(fractionalBasisvars, FractionalInteger.lt)
    local bestScore = -1.0

    local numCuts = cutpool:getNumCuts()
    local bestScoreFac = { [0] = 0.0025, 0.01 }

    for k = 0, fractionalBasisvars.n - 1 do
        local fracvar = fractionalBasisvars[k]
        if cutpool:getNumCuts() - numCuts >= 1000 then break end

        if fracvar.score < bestScoreFac[(cutpool:getNumCuts() - numCuts >= 50) and 1 or 0] * bestScore then break end

        local row_ep = fracvar.row_ep
        for r = 0, row_ep.n - 1 do lpAggregator:addRow(row_ep[r].first, row_ep[r].second) end

        lpAggregator:getCurrentAggregation(baseRowInds, baseRowVals, false)

        -- 10 * (baseRowInds.size() - fracvar.row_ep.size()) > 10000 + numCol(),
        -- in size_t: a negative difference wraps around to a huge number
        local sizeDiff = baseRowInds.n - row_ep.n
        local tooLong = sizeDiff < 0 or 10 * sizeDiff > 10000 + mip:numCol()
        local skip = false
        if tooLong then
            lpAggregator:clear()
            skip = true
        end

        if not skip then
            local len = baseRowInds.n
            if len > row_ep.n then
                local maxAbsVal = 0.0
                local minAbsVal = kHighsInf
                for i = 0, len - 1 do
                    if baseRowInds[i] < mip:numCol() then
                        maxAbsVal = math_max(math_abs(baseRowVals[i]), maxAbsVal)
                        minAbsVal = math_min(math_abs(baseRowVals[i]), minAbsVal)
                    end
                end
                if maxAbsVal / minAbsVal > 1e6 then
                    lpAggregator:clear()
                    skip = true
                end
            end
        end

        if not skip then
            -- (mip.mipdata_->debugSolution.checkRowAggregation(...): only with HIGHS_DEBUGSOL)

            local rhs = 0
            local _
            _, rhs = cutGen:generateCut(transLp, baseRowInds, baseRowVals, rhs)
            if transLp:getGlobaldom():infeasible() then break end

            lpAggregator:getCurrentAggregation(baseRowInds, baseRowVals, true)
            rhs = 0
            _, rhs = cutGen:generateCut(transLp, baseRowInds, baseRowVals, rhs)
            if transLp:getGlobaldom():infeasible() then break end

            lpAggregator:clear()
            if bestScore == -1.0 and cutpool:getNumCuts() ~= numCuts then bestScore = fracvar.score end
        end
    end
end
