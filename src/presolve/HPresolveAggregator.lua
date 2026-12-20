-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveAggregator.cpp, HiGHS 1.16.0. MIT licence.
--
-- Methods of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- void HPresolve::substitute(row, col, rhs) is HPresolve:substituteRowColRhs
-- here: HPresolve.lua has the other overload, substitute(substcol, staycol,
-- offset, scale, row), and sends a call of substitute with three arguments
-- to this one. The substitution opportunities are sorted stably where HiGHS
-- uses pdqsort (the order is total, so the result is the same).
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveAggregator.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local HighsVarType = H.HighsVarType
local HighsCDouble = H.HighsCDouble
local HighsHashHelpers = H.HighsHashHelpers
local math_abs, math_min = math.abs, math.min


-- std::remove_if followed by erase, on a vector, keeping the order
local function eraseIf(v, pred)
    local k = 0
    for i = 0, v.n - 1 do
        local x = v[i]
        if not pred(x) then
            v[k] = x
            k = k + 1
        end
    end
    for i = k, v.n - 1 do v[i] = nil end
    v.n = k
end

function HPresolve:aggregator(postsolve_stack)
    local model = self.model
    local options = self.options
    local rowDeleted, colDeleted = self.rowDeleted, self.colDeleted
    local rowsize, colsize = self.rowsize, self.colsize
    local Avalue, Arow = self.Avalue, self.Arow
    local analysis_ = self.analysis_
    local substitutionOpportunities = self.substitutionOpportunities
    local result

    local logging_on = analysis_.logging_on_
    if logging_on then analysis_:startPresolveRuleLog(H.kPresolveRuleAggregator) end
    eraseIf(substitutionOpportunities, function(p)
        local row = p.first
        local col = p.second
        return rowDeleted[row] or colDeleted[col] or not self:isImpliedFree(col) or not self:isDualImpliedFree(row)
    end)

    -- std::make_tuple(HighsHashHelpers::hash(std::make_pair(uint32_t(first), uint32_t(second))), first, second)
    local function less(nz1, nz2)
        local minLen1 = math_min(rowsize[nz1.first], colsize[nz1.second])
        local minLen2 = math_min(rowsize[nz2.first], colsize[nz2.second])
        if minLen1 == 2 and minLen2 ~= 2 then return true end
        if minLen2 == 2 and minLen1 ~= 2 then return false end

        local sizeProd1 = rowsize[nz1.first] * colsize[nz1.second]
        local sizeProd2 = rowsize[nz2.first] * colsize[nz2.second]
        if sizeProd1 < sizeProd2 then return true end
        if sizeProd2 < sizeProd1 then return false end
        if minLen1 < minLen2 then return true end
        if minLen2 < minLen1 then return false end

        local h1hi, h1lo = HighsHashHelpers.hash({ first = nz1.first, second = nz1.second })
        local h2hi, h2lo = HighsHashHelpers.hash({ first = nz2.first, second = nz2.second })
        if h1hi ~= h2hi then return h1hi < h2hi end
        if h1lo ~= h2lo then return h1lo < h2lo end
        if nz1.first ~= nz2.first then return nz1.first < nz2.first end
        return nz1.second < nz2.second
    end
    H.HPresolveSort(substitutionOpportunities, 0, substitutionOpportunities.n, less)

    local nfail = 0
    local i = 0
    while i < substitutionOpportunities.n do
        if i % 8 == 7 then H.tick() end -- (the port's yield point)
        local row = substitutionOpportunities[i].first
        local col = substitutionOpportunities[i].second

        -- (`continue` in the C++ is `goto continue` here: a repeat ... until true block)
        repeat
            if rowDeleted[row] or colDeleted[col] or not self:isImpliedFree(col) or not self:isDualImpliedFree(row) then
                substitutionOpportunities[i].first = -1
                break
            end

            local nzPos = self:findNonzero(row, col)
            if nzPos == -1 then
                substitutionOpportunities[i].first = -1
                break
            end
            if model.integrality_[col] == HighsVarType.kInteger then
                local impliedIntegral = self:isImpliedIntegral(col)
                result = impliedIntegral:result()
                if result ~= Result.kOk then return result end
                if not impliedIntegral:flag() then break end
            end

            -- in the case where the row has length two or the column has length two
            -- we always do the substitution since the fillin can never be problematic
            if rowsize[row] == 2 or colsize[col] == 2 then
                self:storeRow(row)
                self:substituteFreeCol(postsolve_stack, row, col, true)
                substitutionOpportunities[i].first = -1
                result = self:removeRowSingletons(postsolve_stack)
                if result ~= Result.kOk then return result end
                result = self:checkLimits(postsolve_stack)
                if result ~= Result.kOk then return result end
                break
            end

            local maxVal = rowsize[row] < colsize[col] and self:getMaxAbsRowVal(row) or self:getMaxAbsColVal(col)
            if math_abs(Avalue[nzPos]) < maxVal * options.presolve_pivot_threshold then
                maxVal = rowsize[row] < colsize[col] and self:getMaxAbsColVal(col) or self:getMaxAbsRowVal(row)
                if math_abs(Avalue[nzPos]) < maxVal * options.presolve_pivot_threshold then
                    substitutionOpportunities[i].first = -1
                    break
                end
            end

            self:storeRow(row)
            local fillin = -(rowsize[row] + colsize[col] - 1)
            for index in self:getColumnVector(col):iter() do
                if index ~= row then
                    fillin = fillin + self:countFillin(index)

                    if fillin > options.presolve_substitution_maxfillin then break end
                end
            end

            if fillin > options.presolve_substitution_maxfillin then
                nfail = nfail + 1
                -- if the fill in is too much for multiple tries, then we stop
                -- as this indicates that the rows/columns are becoming too dense
                -- for substitutions
                if nfail == 3 then
                    i = substitutionOpportunities.n -- (break out of the outer loop)
                end
                break
            end

            nfail = 0
            self:substituteFreeCol(postsolve_stack, row, col, true)
            substitutionOpportunities[i].first = -1
            result = self:removeRowSingletons(postsolve_stack)
            if result ~= Result.kOk then return result end
            result = self:checkLimits(postsolve_stack)
            if result ~= Result.kOk then return result end
        until true
        i = i + 1
    end

    eraseIf(substitutionOpportunities, function(p) return p.first == -1 end)

    analysis_.logging_on_ = logging_on
    if logging_on then analysis_:stopPresolveRuleLog(H.kPresolveRuleAggregator) end
    return Result.kOk
end

function HPresolve:countFillin(row)
    local fillin = 0
    local rowpositions, Acol = self.rowpositions, self.Acol
    for k = 0, rowpositions.n - 1 do
        local rowiter = rowpositions[k]
        if self:findNonzero(row, Acol[rowiter]) == -1 then fillin = fillin + 1 end
    end

    return fillin
end

-- void substituteFreeCol(postsolve_stack, row, col, bool relaxRowDualBounds = false)
function HPresolve:substituteFreeCol(postsolve_stack, row, col, relaxRowDualBounds)
    local rhs, rowType = self:dualImpliedFreeGetRhsAndRowType(row, relaxRowDualBounds or false)

    postsolve_stack:freeColSubstitution(row, col, rhs, self.model.col_cost_[col], rowType, self:getStoredRow(),
        self:getColumnVector(col))

    -- todo, check integrality of coefficients and allow this
    self:substituteRowColRhs(row, col, rhs)
end

-- void HPresolve::substitute(HighsInt row, HighsInt col, double rhs)
function HPresolve:substituteRowColRhs(row, col, rhs)
    local model = self.model
    local options = self.options
    local Avalue, Arow, Acol, Anext = self.Avalue, self.Arow, self.Acol, self.Anext
    local pos = self:findNonzero(row, col)

    local substrowscale = -1.0 / Avalue[pos]

    self:markRowDeleted(row)
    self:markColDeleted(col)

    -- substitute the column in each row where it occurs
    local rowpositions = self.rowpositions
    local coliter = self.colhead[col]
    while coliter ~= -1 do
        H.tick() -- (the port's yield point)
        local colrow = Arow[coliter]
        local colval = Avalue[coliter]

        -- walk to the next position before doing any modifications, because
        -- the current position will be deleted in the loop below
        local colpos = coliter
        coliter = Anext[coliter]

        -- skip the row that is used for substitution
        if row ~= colrow then
            -- cancels out and bounds of dual row for this column do not need to be
            -- updated
            self:unlink(colpos)

            -- determine the scale for the substitution row for addition to this row
            local scale = colval * substrowscale

            -- adjust the sides
            self:addToRowLower(colrow, HighsCDouble.new(scale) * rhs)
            self:addToRowUpper(colrow, HighsCDouble.new(scale) * rhs)

            for k = 0, rowpositions.n - 1 do
                local rowiter = rowpositions[k]
                if Acol[rowiter] ~= col then self:addToMatrix(colrow, Acol[rowiter], scale * Avalue[rowiter]) end
            end

            -- check if this is an equation row and it now has a different size
            self:reinsertEquation(colrow)
        end
    end

    -- substitute column in the objective function
    if model.col_cost_[col] ~= 0.0 then
        local objscale = HighsCDouble.new(model.col_cost_[col]) * substrowscale
        model.offset_ = (model.offset_ - objscale * rhs):double()
        for k = 0, rowpositions.n - 1 do
            local rowiter = rowpositions[k]
            local c = Acol[rowiter]
            model.col_cost_[c] = (model.col_cost_[c] + objscale * Avalue[rowiter]):double()
            if math_abs(model.col_cost_[c]) <= options.small_matrix_value then model.col_cost_[c] = 0.0 end
        end
        model.col_cost_[col] = 0.0
    end

    -- finally remove the entries of the row that was used for substitution
    for k = 0, rowpositions.n - 1 do self:unlink(rowpositions[k]) end
end
