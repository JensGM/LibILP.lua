-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveColStuffing.cpp, HiGHS 1.16.0. MIT licence.
--
-- A method of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- The lambdas' reference arguments (sums, flags, counters) are passed in and
-- returned. The candidates are sorted stably where HiGHS uses pdqsort.
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveColStuffing.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsInf = H.kHighsInf
local HighsVarType = H.HighsVarType
local HighsCDouble = H.HighsCDouble
local math_abs = math.abs
local stdmax, stdmin = H.stdmax, H.stdmin


function HPresolve:singletonColStuffing(postsolve_stack, col)
    -- singleton column stuffing
    -- see Gamrath, G., Koch, T., Martin, A. et al., Progress in presolving
    -- for mixed integer programming, Math. Prog. Comp. 7, 367–398 (2015).
    local model = self.model
    local primal_feastol = self.primal_feastol
    local Avalue, Acol = self.Avalue, self.Acol
    local result

    -- count number of fixed columns
    local numFixedCols = 0

    -- struct candidate: { col = , val = , multiplier = }

    local function isSingleton(col)
        return not self.colDeleted[col] and self.colsize[col] == 1 and model.col_lower_[col] ~= model.col_upper_[col]
    end

    local function sortCols(vec)
        H.HPresolveSort(vec, 0, vec.n, function(c1, c2)
            return model.col_cost_[c1.col] / c1.val < model.col_cost_[c2.col] / c2.val
        end)
    end

    -- lambda for updating row activity bounds
    ---@param sumLower HighsCDouble
    ---@param sumUpper HighsCDouble
    ---@param aj number
    ---@param lowerSumBound number
    ---@param upperSumBound number
    local function updateActivityBounds(sumLower, sumUpper, sumLowerFinite, sumUpperFinite, aj, lowerSumBound,
                                        upperSumBound)
        sumLowerFinite = sumLowerFinite and math_abs(lowerSumBound) ~= kHighsInf
        sumUpperFinite = sumUpperFinite and math_abs(upperSumBound) ~= kHighsInf
        if sumLowerFinite then sumLower:add(aj * HighsCDouble.new(lowerSumBound)) end
        if sumUpperFinite then sumUpper:add(aj * HighsCDouble.new(upperSumBound)) end
        return sumLowerFinite, sumUpperFinite
    end

    -- lambda for storing a candidate: returns minWeight, maxWeight, numIntegerCandidates
    local function addCandidate(candidates, col, val, direction, minWeight, maxWeight, numIntegerCandidates)
        if model.integrality_[col] == HighsVarType.kInteger then numIntegerCandidates = numIntegerCandidates + 1 end

        minWeight = stdmin(minWeight, direction * val)
        maxWeight = stdmax(maxWeight, direction * val)
        H.vecPush(candidates, { col = col, val = val, multiplier = direction })
        return minWeight, maxWeight, numIntegerCandidates
    end

    -- lambda for fixing a variable
    local function fixCol(col, direction)
        local r
        if direction < 0 then
            r = self:fixColToLower(postsolve_stack, col)
        else
            r = self:fixColToUpper(postsolve_stack, col)
        end
        if r ~= Result.kOk then return r end
        return Result.kOk
    end

    -- lambda for computing candidates for stuffing; the sums are changed in
    -- place, and it returns the bool, then sumLowerFinite, sumUpperFinite,
    -- numIntegerCandidates, minWeight, maxWeight
    local function computeCandidates(row, direction, candidates, sumLower, sumUpper, allowIntegerCandidates)
        -- vectors for candidates and activity bounds
        H.vecClear(candidates)
        sumLower:set(0.0)
        sumUpper:set(0.0)
        local sumLowerFinite = true
        local sumUpperFinite = true
        local numIntegerCandidates = 0
        local minWeight = kHighsInf
        local maxWeight = -kHighsInf

        local passes = 0 -- (for the port's yield point)
        for index, value in self:getRowVector(row):iter() do
            passes = passes + 1
            if passes % 32 == 0 then H.tick() end -- (the port's yield point)
            -- get column index, coefficient, cost and bounds
            local j = index
            local aj = direction * value
            local cj = model.col_cost_[j]
            local sumLowerBound = model.col_lower_[j]
            local sumUpperBound = model.col_upper_[j]
            local isCandidate = allowIntegerCandidates or model.integrality_[j] ~= HighsVarType.kInteger
            if isSingleton(j) then
                -- check singleton
                if aj > 0 then
                    if cj >= 0 then
                        -- dual fixing: fix to lower bound
                        sumUpperBound = sumLowerBound
                    elseif isCandidate then
                        -- candidate for stuffing
                        sumUpperBound = sumLowerBound
                        minWeight, maxWeight, numIntegerCandidates = addCandidate(candidates, j, aj, 1, minWeight,
                            maxWeight, numIntegerCandidates)
                    end
                else
                    -- aj < 0
                    if cj <= 0 then
                        -- dual fixing: fix to upper bound
                        sumLowerBound = sumUpperBound
                    elseif isCandidate then
                        -- candidate for stuffing; multiply column with -1
                        sumLowerBound = sumUpperBound
                        minWeight, maxWeight, numIntegerCandidates = addCandidate(candidates, j, aj, -1, minWeight,
                            maxWeight, numIntegerCandidates)
                    end
                end
            end
            -- update activities
            if aj < 0 then sumLowerBound, sumUpperBound = sumUpperBound, sumLowerBound end
            sumLowerFinite, sumUpperFinite = updateActivityBounds(sumLower, sumUpper, sumLowerFinite, sumUpperFinite,
                aj, sumLowerBound, sumUpperBound)
            if not sumLowerFinite and not sumUpperFinite then
                return false, sumLowerFinite, sumUpperFinite, numIntegerCandidates, minWeight, maxWeight
            end
        end
        return true, sumLowerFinite, sumUpperFinite, numIntegerCandidates, minWeight, maxWeight
    end

    -- lambda for computing and checking candidates for stuffing; returns the
    -- bool, then sumLowerFinite, sumUpperFinite
    local function checkCandidates(row, direction, candidates, sumLower, sumUpper)
        -- number of integer candidates and weights
        local numIntegerCandidates
        local minWeight
        local maxWeight
        local sumLowerFinite, sumUpperFinite
        local ok

        -- compute candidates
        ok, sumLowerFinite, sumUpperFinite, numIntegerCandidates, minWeight, maxWeight = computeCandidates(row,
            direction, candidates, sumLower, sumUpper, true)
        if ok then
            -- return if there are no integer columns
            if numIntegerCandidates == 0 then return true, sumLowerFinite, sumUpperFinite end
            -- all columns need to have same weights if we only have integer
            -- columns
            if numIntegerCandidates == candidates.n then
                if minWeight ~= maxWeight then return false, sumLowerFinite, sumUpperFinite end
                return true, sumLowerFinite, sumUpperFinite
            end
        end

        -- recompute candidates without integer columns
        if numIntegerCandidates > 0 then
            ok, sumLowerFinite, sumUpperFinite, numIntegerCandidates, minWeight, maxWeight = computeCandidates(row,
                direction, candidates, sumLower, sumUpper, false)
            if ok then return true, sumLowerFinite, sumUpperFinite end
        end

        return false, sumLowerFinite, sumUpperFinite
    end

    -- lambda for actual stuffing
    local function checkRow(row, rhs, direction)
        -- skip row if rhs is not finite
        if direction * rhs == kHighsInf then return Result.kOk end

        -- vectors for candidates and activity bounds
        local candidates = H.vec()
        local sumLower = HighsCDouble.new(0.0)
        local sumUpper = HighsCDouble.new(0.0)
        local sumLowerFinite
        local sumUpperFinite
        local ok

        -- compute candidates
        ok, sumLowerFinite, sumUpperFinite = checkCandidates(row, direction, candidates, sumLower, sumUpper)
        if not ok then return Result.kOk end

        -- sort candidates
        sortCols(candidates)

        -- check candidates
        for k = 0, candidates.n - 1 do
            if k % 8 == 7 then H.tick() end -- (the port's yield point)
            local t = candidates[k]
            -- both bounds have to be finite
            if model.col_lower_[t.col] == -kHighsInf or model.col_upper_[t.col] == kHighsInf then break end
            -- compute delta (bound difference)
            local delta = t.multiplier * t.val *
                (HighsCDouble.new(model.col_upper_[t.col]) - HighsCDouble.new(model.col_lower_[t.col]))
            -- check if variable can be fixed
            if sumUpperFinite and (delta - (direction * rhs - sumUpper)):le(primal_feastol) then
                numFixedCols = numFixedCols + 1
                local r = fixCol(t.col, t.multiplier)
                if r ~= Result.kOk then return r end
            elseif sumLowerFinite and (delta - (sumLower - direction * rhs)):le(primal_feastol) then
                -- Previously
                --
                -- direction * rhs <= sumLower + primal_feastol
                --
                -- But this led to fixing at -t.multiplier until row activity
                -- was at its bound, which is primal optmal but degenerate,
                -- and does not yield an optimal basis if column costs are
                -- positive
                numFixedCols = numFixedCols + 1
                local r = fixCol(t.col, -t.multiplier)
                if r ~= Result.kOk then return r end
            end
            -- update row activities
            if sumLowerFinite then sumLower:add(delta) end
            if sumUpperFinite then sumUpper:add(delta) end
        end

        return Result.kOk
    end

    -- consider only non-fixed singleton columns
    if not isSingleton(col) then return Result.kOk end

    -- get row index
    local row = self.Arow[self.colhead[col]]

    -- return if we have an empty or singleton row, a large row, or the row is
    -- ranged
    local maxStuffingRowSize = 1000
    if self.rowsize[row] <= 1 or self.rowsize[row] > maxStuffingRowSize or self:isRanged(row) then
        return Result.kOk
    end

    -- check row
    result = checkRow(row, model.row_upper_[row], 1)
    if result ~= Result.kOk then return result end
    result = checkRow(row, model.row_lower_[row], -1)
    if result ~= Result.kOk then return result end

    -- (the "Singleton column stuffing fixed %d columns" dev log line is dropped)

    return Result.kOk
end
