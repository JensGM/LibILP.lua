-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveSparsify.cpp, HiGHS 1.16.0. MIT licence.
--
-- A method of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- The std::map<double, HighsInt> possibleScales is a sorted list of keys with
-- their values (lower_bound by binary search, emplace keeps the order).
-- A HighsPostsolveStack::Nonzero is { index = , value = }.
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveSparsify.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsIInf = H.kHighsIInf
local HighsVarType = H.HighsVarType
local HighsCDouble = H.HighsCDouble
local math_abs, math_sqrt = math.abs, math.sqrt


-- std::map<double, HighsInt>
local function newScaleMap() return { keys = {}, values = {}, n = 0 } end

local function mapClear(m) m.n = 0 end

-- lower_bound(key): the position (1-based) of the first key >= key, n + 1 for end()
local function mapLowerBound(m, key)
    local lo, hi = 1, m.n + 1
    local keys = m.keys
    while lo < hi do
        local mid = math.floor((lo + hi) / 2)
        if keys[mid] < key then
            lo = mid + 1
        else
            hi = mid
        end
    end
    return lo
end

-- emplace(key, value): does nothing if the key is there
local function mapEmplace(m, key, value)
    local p = mapLowerBound(m, key)
    if p <= m.n and m.keys[p] == key then return end
    for i = m.n, p, -1 do
        m.keys[i + 1] = m.keys[i]
        m.values[i + 1] = m.values[i]
    end
    m.keys[p] = key
    m.values[p] = value
    m.n = m.n + 1
end

function HPresolve:sparsify(postsolve_stack)
    local model = self.model
    local options = self.options
    local Avalue, Arow, Acol = self.Avalue, self.Arow, self.Acol
    local rowDeleted, colsize, rowsizeInteger = self.rowDeleted, self.colsize, self.rowsizeInteger
    local analysis_ = self.analysis_
    local result

    local sparsifyRows = H.vec()
    local logging_on = analysis_.logging_on_
    if logging_on then analysis_:startPresolveRuleLog(H.kPresolveRuleSparsify) end
    result = self:removeRowSingletons(postsolve_stack)
    if result ~= Result.kOk then return result end
    result = self:removeDoubletonEquations(postsolve_stack)
    if result ~= Result.kOk then return result end

    local minNonzeroVal = math_sqrt(self.primal_feastol)

    -- for (const auto& eq : equations) tmpEquations.emplace_back(eq.second);
    local tmpEquations = H.HPresolveEquationRows(self)
    for t = 0, tmpEquations.n - 1 do
        local eqrow = tmpEquations[t]
        if not rowDeleted[eqrow] then
            -- (`continue` in the C++ is a break out of this repeat ... until true block)
            repeat
                self:storeRow(eqrow)
                local rowpositions = self.rowpositions

                local sparsestCol = -1
                local secondSparsestCol = -1
                local sparsestColLen = kHighsIInf
                local secondSparsestColLen = kHighsIInf
                for k = 0, rowpositions.n - 1 do
                    local nzPos = rowpositions[k]
                    local col = Acol[nzPos]
                    if colsize[col] < sparsestColLen then
                        secondSparsestCol = sparsestCol
                        secondSparsestColLen = sparsestColLen
                        sparsestCol = col
                        sparsestColLen = colsize[col]
                    elseif colsize[col] < secondSparsestColLen then
                        secondSparsestCol = col
                        secondSparsestColLen = colsize[col]
                    end
                end

                local possibleScales = newScaleMap()
                H.vecClear(sparsifyRows)

                for index, value in self:getColumnVector(sparsestCol):iter() do
                    local candRow = index
                    local colNzValue = value
                    if candRow ~= eqrow then
                        mapClear(possibleScales)

                        local misses = 0
                        -- allow no fillin if a completely continuous row is used to cancel a
                        -- row that has integers as there are instances where this leads to a
                        -- huge deterioration of cut performance
                        local maxMisses = 1
                        if rowsizeInteger[eqrow] == 0 and rowsizeInteger[candRow] ~= 0 then maxMisses = maxMisses - 1 end
                        for k = 0, rowpositions.n - 1 do
                            local index, value = Acol[rowpositions[k]], Avalue[rowpositions[k]]
                            local candRowVal
                            local skip = false
                            if index == sparsestCol then
                                candRowVal = colNzValue
                            else
                                local nzPos = self:findNonzero(candRow, index)
                                if nzPos == -1 then
                                    if model.integrality_[index] == HighsVarType.kInteger and
                                        model.col_upper_[index] - model.col_lower_[index] > 1.5 then
                                        -- do not allow fillin of general integers
                                        misses = 2
                                        break
                                    end
                                    misses = misses + 1
                                    if misses > maxMisses then break end
                                    skip = true
                                else
                                    candRowVal = Avalue[nzPos]
                                end
                            end

                            if not skip then
                                local scale = -candRowVal / value
                                if math_abs(scale) <= 1e3 then
                                    local scaleTolerance = minNonzeroVal / math_abs(value)
                                    local it = mapLowerBound(possibleScales, scale - scaleTolerance)
                                    if it <= possibleScales.n and
                                        math_abs(possibleScales.keys[it] - scale) <= scaleTolerance then
                                        -- there already is a scale that is very close and could produce
                                        -- a matrix value for this nonzero that is below the allowed
                                        -- threshold. Therefore we check if the matrix value is small enough
                                        -- for this nonzero to be deleted, in which case the number of
                                        -- deleted nonzeros for the other scale is increased. If it is not
                                        -- small enough we do not use this scale or the other one because
                                        -- such small matrix values may lead to numerical troubles.

                                        -- scale is already marked to be numerically bad
                                        if possibleScales.values[it] ~= -1 then
                                            if math_abs(possibleScales.keys[it] * value + candRowVal) <=
                                                options.small_matrix_value then
                                                possibleScales.values[it] = possibleScales.values[it] + 1
                                            else
                                                possibleScales.values[it] = -1
                                            end
                                        end
                                    else
                                        mapEmplace(possibleScales, scale, 1)
                                    end
                                end
                            end
                        end

                        if not (misses > maxMisses or possibleScales.n == 0) then
                            local numCancel = 0
                            local scale = 0.0

                            for s = 1, possibleScales.n do
                                local first, second = possibleScales.keys[s], possibleScales.values[s]
                                if second > misses then
                                    if second > numCancel or (second == numCancel and math_abs(first) < math_abs(scale)) then
                                        scale = first
                                        numCancel = second
                                    end
                                end
                            end

                            -- cancels at least one nonzero if the scale cancels more than there is
                            -- fillin
                            if numCancel > misses then H.vecPush(sparsifyRows, { index = candRow, value = scale }) end
                        end
                    end
                end

                if model.integrality_[sparsestCol] ~= HighsVarType.kInteger or
                    (model.col_upper_[sparsestCol] - model.col_lower_[sparsestCol]) < 1.5 then
                    -- now check for rows which do not contain the sparsest column but all
                    -- other columns by scanning the second sparsest column
                    for index, value in self:getColumnVector(secondSparsestCol):iter() do
                        local candRow = index
                        local colNzValue = value
                        -- (the C++ `continue`s)
                        if candRow ~= eqrow and not (rowsizeInteger[eqrow] == 0 and rowsizeInteger[candRow] ~= 0) and
                            -- if the row has a nonzero for the sparsest column we have already
                            -- checked it
                            self:findNonzero(candRow, sparsestCol) == -1 then
                            mapClear(possibleScales)
                            local skip = false
                            for k = 0, rowpositions.n - 1 do
                                local index, value = Acol[rowpositions[k]], Avalue[rowpositions[k]]
                                local candRowVal
                                if index == secondSparsestCol then
                                    candRowVal = colNzValue
                                else
                                    local nzPos = self:findNonzero(candRow, index)
                                    -- we already have a miss for the sparsest column, so with another
                                    -- one we want to skip the row
                                    skip = nzPos == -1
                                    if skip then break end

                                    candRowVal = Avalue[nzPos]
                                end

                                local scale = -candRowVal / value
                                if math_abs(scale) <= 1e3 then
                                    local scaleTolerance = minNonzeroVal / math_abs(value)
                                    local it = mapLowerBound(possibleScales, scale - scaleTolerance)
                                    if it <= possibleScales.n and
                                        math_abs(possibleScales.keys[it] - scale) <= scaleTolerance then
                                        -- there already is a scale that is very close and could produce
                                        -- a matrix value for this nonzero that is below the allowed
                                        -- threshold. Therefore we check if the matrix value is small
                                        -- enough for this nonzero to be deleted, in which case the number
                                        -- of deleted nonzeros for the other scale is increased. If it is
                                        -- not small enough we do not use this scale or the other one
                                        -- because such small matrix values may lead to numerical
                                        -- troubles.

                                        -- scale is already marked to be numerically bad
                                        if possibleScales.values[it] ~= -1 then
                                            if math_abs(possibleScales.keys[it] * value + candRowVal) <=
                                                options.small_matrix_value then
                                                possibleScales.values[it] = possibleScales.values[it] + 1
                                            else
                                                -- mark scale to be numerically bad
                                                possibleScales.values[it] = -1
                                            end
                                        end
                                    else
                                        mapEmplace(possibleScales, scale, 1)
                                    end
                                end
                            end

                            if not (skip or possibleScales.n == 0) then
                                local numCancel = 0
                                local scale = 0.0

                                for s = 1, possibleScales.n do
                                    local first, second = possibleScales.keys[s], possibleScales.values[s]
                                    if second > 1 then
                                        if second > numCancel or
                                            (second == numCancel and math_abs(first) < math_abs(scale)) then
                                            scale = first
                                            numCancel = second
                                        end
                                    end
                                end

                                -- cancels at least one nonzero if the scale cancels more than there
                                -- is fillin
                                if numCancel > 1 then H.vecPush(sparsifyRows, { index = candRow, value = scale }) end
                            end
                        end
                    end
                end

                if sparsifyRows.n == 0 then break end

                postsolve_stack:equalityRowAdditions(eqrow, self:getStoredRow(), sparsifyRows)
                local rhs = model.row_lower_[eqrow]
                for s = 0, sparsifyRows.n - 1 do
                    local sparsifyRow = sparsifyRows[s]
                    local row = sparsifyRow.index
                    local scale = sparsifyRow.value

                    self:addToRowLower(row, HighsCDouble.new(scale) * rhs)
                    self:addToRowUpper(row, HighsCDouble.new(scale) * rhs)

                    for k = 0, rowpositions.n - 1 do
                        local pos = rowpositions[k]
                        self:addToMatrix(row, Acol[pos], scale * Avalue[pos])
                    end

                    self:reinsertEquation(row)
                end

                result = self:checkLimits(postsolve_stack)
                if result ~= Result.kOk then return result end
                result = self:removeRowSingletons(postsolve_stack)
                if result ~= Result.kOk then return result end
                result = self:removeDoubletonEquations(postsolve_stack)
                if result ~= Result.kOk then return result end
            until true
        end
    end

    analysis_.logging_on_ = logging_on
    if logging_on then analysis_:stopPresolveRuleLog(H.kPresolveRuleSparsify) end

    return Result.kOk
end
