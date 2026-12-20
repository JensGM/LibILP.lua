-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveProbingUtil.cpp, HiGHS 1.16.0. MIT licence.
--
-- Methods of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- Reference parameters are passed in and returned after the result:
--   result, firstCall = presolve:prepareProbing(postsolve_stack, firstCall)
--   result, numVarsFixed, numBndsTightened, numVarsSubstituted, liftedNonZeros =
--       presolve:finaliseProbing(postsolve_stack, firstCall, numVarsFixed, numBndsTightened,
--                                numVarsSubstituted, liftedNonZeros)
--   result, numDelCol = presolve:applyConflictGraphSubstitutions(postsolve_stack, numDelCol)
-- The coefficients of a row are sorted stably where HiGHS uses pdqsort.
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveProbingUtil.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsInf = H.kHighsInf
local kHighsTiny = H.kHighsTiny
local HighsCDouble = H.HighsCDouble
local math_abs = math.abs

function HPresolve:normaliseCliqueRows(postsolve_stack)
    local model = self.model
    local options = self.options
    local primal_feastol = self.primal_feastol
    local Avalue, Acol = self.Avalue, self.Acol
    local rowsize, rowsizeInteger, rowDeleted = self.rowsize, self.rowsizeInteger, self.rowDeleted
    local result

    -- struct nonZero: { index = , value = , complementation = , position = }

    -- update is changed in place
    ---@param scale number
    ---@param update HighsCDouble
    local function transformRow(row, nzs, scale, update)
        H.vecClear(nzs)
        update:set(0.0)

        local rowpositions = self.rowpositions
        for k = 0, rowpositions.n - 1 do
            local rowiter = rowpositions[k]
            local col = Acol[rowiter]
            local val = scale * Avalue[rowiter]

            if val < 0 then
                H.vecPush(nzs, { index = col, value = -val, complementation = -1, position = rowiter })
                update:add(HighsCDouble.new(val) * model.col_upper_[col])
            else
                H.vecPush(nzs, { index = col, value = val, complementation = 1, position = rowiter })
                update:add(HighsCDouble.new(val) * model.col_lower_[col])
            end
        end
    end

    -- maximum dynamism
    local maxDynamism = 1e5

    local nzs = H.vec()
    local perm = H.vec()
    local rowCoefsInt = H.vec()

    for row = 0, model.num_row_ - 1 do
        -- (`continue` in the C++ is a break out of this repeat ... until true block)
        repeat
            -- skip deleted and non-all-integer rows
            if rowDeleted[row] or rowsize[row] <= 1 or rowsizeInteger[row] ~= rowsize[row] then break end

            -- skip redundant rows
            if self:isRedundant(row) then break end

            -- store row
            self:storeRow(row)
            local rowpositions = self.rowpositions

            -- skip rows that are not all-binary
            local allBinary = true
            local isSetPpc = true
            H.vecClear(rowCoefsInt)
            local nComp = 0
            for k = 0, rowpositions.n - 1 do
                local index, value = Acol[rowpositions[k]], Avalue[rowpositions[k]]
                allBinary = self:isBinary(index)
                if not allBinary then break end
                isSetPpc = isSetPpc and math_abs(value) == 1.0
                H.vecPush(rowCoefsInt, value)
                if value < 0 then nComp = nComp + 1 end
            end
            if not allBinary then break end

            -- skip row if it is already setppc
            if isSetPpc and model.row_upper_[row] == 1.0 - nComp then break end

            -- skip row if dynamism is too large
            -- (computeDynamism(getStoredRow()), over the stored positions)
            local minAbsCoef = kHighsInf
            local maxAbsCoef = -kHighsInf
            for k = 0, rowpositions.n - 1 do
                local absCoef = math_abs(Avalue[rowpositions[k]])
                minAbsCoef = H.stdmin(minAbsCoef, absCoef)
                maxAbsCoef = H.stdmax(maxAbsCoef, absCoef)
            end
            if (HighsCDouble.new(maxAbsCoef) / HighsCDouble.new(minAbsCoef)):gt(maxDynamism) then break end

            -- compute scaling factor that makes all coefficients integral
            local intScale = H.HighsIntegers.integralScale(rowCoefsInt, options.small_matrix_value,
                options.small_matrix_value)
            if intScale == 0 or intScale > 1e3 then break end

            -- check if lhs / rhs are redundant
            local lhs = -kHighsInf
            local rhs = kHighsInf
            if self.impliedRowBounds:getSumLower(row) < model.row_lower_[row] - primal_feastol then
                lhs = model.row_lower_[row]
            end
            if self.impliedRowBounds:getSumUpper(row) > model.row_upper_[row] + primal_feastol then
                rhs = model.row_upper_[row]
            end

            -- transform row
            local direction = rhs < kHighsInf and 1 or -1
            local update = HighsCDouble.new(0.0)
            transformRow(row, nzs, direction * intScale, update)

            -- update lhs / rhs
            lhs = lhs * direction * intScale
            rhs = rhs * direction * intScale
            if direction < 0 then lhs, rhs = rhs, lhs end
            if lhs > -kHighsInf then lhs = HighsCDouble.ceil(lhs - update - primal_feastol):double() end
            if rhs < kHighsInf then rhs = HighsCDouble.floor(rhs - update + primal_feastol):double() end

            -- equation?
            local equation = rhs == lhs

            -- after rounding, a ranged row may have become an equation; skip if still
            -- ranged and not an equation
            if lhs > -kHighsInf and rhs < kHighsInf and not equation then break end

            -- sort by descending coefficient value
            local numBin = nzs.n
            H.vecResize(perm, numBin)
            for k = 0, numBin - 1 do perm[k] = k end -- std::iota
            H.HPresolveSort(perm, 0, numBin, function(a, b) return nzs[a].value > nzs[b].value end)

            -- trivial fixings: variables with coefficient > rhs must be zero
            -- in the complemented space
            local start = 0
            for j = 0, numBin - 1 do
                if nzs[perm[j]].value <= rhs + primal_feastol then break end
                local col = nzs[perm[j]].index
                if nzs[perm[j]].complementation == -1 then
                    result = self:fixColToUpper(postsolve_stack, col)
                else
                    result = self:fixColToLower(postsolve_stack, col)
                end
                if result ~= Result.kOk then return result end
                start = start + 1
            end

            -- skip row if there are less than two remaining variables or two smallest
            -- remaining coefficients do not form a clique
            if numBin - start < 2 or nzs[perm[numBin - 2]].value + nzs[perm[numBin - 1]].value <= rhs + primal_feastol then
                break
            end

            -- for equations, normalisation to x1 + ... + xn = 1 is only valid
            -- for set partitioning rows where all coefficients equal rhs
            if equation and (nzs[perm[start]].value ~= nzs[perm[numBin - 1]].value or nzs[perm[start]].value ~= rhs) then
                break
            end

            -- re-store row since trivial fixings may have removed nonzeros
            self:storeRow(row)

            -- scale so that we have a <= inequality or equation
            intScale = intScale * direction
            self:scaleStoredRow(row, intScale, true)

            -- normalize remaining coefficients to ±1
            local numComp = 0
            for j = start, numBin - 1 do
                local pos = nzs[perm[j]].position
                local delta = nzs[perm[j]].complementation - Avalue[pos]
                if delta ~= 0.0 then self:addToMatrix(row, nzs[perm[j]].index, delta) end
                if nzs[perm[j]].complementation == -1 then numComp = numComp + 1 end
            end

            -- update row bounds
            self:changeRowUpper(row, 1.0 - numComp)
            if equation then self:changeRowLower(row, 1.0 - numComp) end
        until true
    end

    return Result.kOk
end

function HPresolve:prepareProbing(postsolve_stack, firstCall)
    local model = self.model
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local domain = mipdata:getDomain()
    local cliquetable = mipdata.cliquetable
    local result

    self:shrinkProblem(postsolve_stack)
    H.tick() -- (the port's yield point)

    -- first call?
    firstCall = not mipdata.cliquesExtracted

    -- todo: rows that become setppc after domain propagation (below) are
    -- not normalised and thus cannot be deleted by clique merging
    if firstCall then
        result = self:normaliseCliqueRows(postsolve_stack)
        if result ~= Result.kOk then return result, firstCall end
    end

    H.tick() -- (the port's yield point)
    self:toCSC(model.a_matrix_.value_, model.a_matrix_.index_, model.a_matrix_.start_)
    H.tick() -- (the port's yield point)
    self:okFromCSC(model.a_matrix_.value_, model.a_matrix_.index_, model.a_matrix_.start_)

    cliquetable:setMaxEntries(self:numNonzeros())

    -- first tighten all bounds if they have an implied bound that is tighter
    -- than their column bound before probing this is not done for continuous
    -- columns since it may allow stronger dual presolve and more aggregations
    local hugeBound = self.primal_feastol / kHighsTiny
    local implColLower, implColUpper = self.implColLower, self.implColUpper
    for i = 0, model.num_col_ - 1 do
        if i % 64 == 63 then H.tick() end -- (the port's yield point)
        if math_abs(implColLower[i]) <= hugeBound and implColLower[i] > model.col_lower_[i] then
            result = self:changeColLower(i, implColLower[i])
            if result ~= Result.kOk then return result, firstCall end
        end

        if math_abs(implColUpper[i]) <= hugeBound and implColUpper[i] < model.col_upper_[i] then
            result = self:changeColUpper(i, implColUpper[i])
            if result ~= Result.kOk then return result, firstCall end
        end
    end

    -- prepare for domain propagation
    H.tick() -- (the port's yield point)
    mipdata:setupDomainPropagation()
    H.tick() -- (the port's yield point)
    -- (the C++ assigns a new HighsDomain to getDomain(), so the reference
    -- `domain` sees it; HighsMipSolverData.lua replaces the object, so the
    -- reference is read again)
    domain = mipdata:getDomain()

    domain:propagate()
    if domain:infeasible() then return Result.kPrimalInfeasible, firstCall end

    -- extract cliques that are part of the formulation every time before probing
    -- after the first call we only add cliques that directly correspond to set
    -- packing constraints so that the clique merging step can extend/delete them
    if firstCall then
        mipdata.cliquesExtracted = true

        cliquetable:extractCliques(mipsolver)
        H.tick() -- (the port's yield point)
        if domain:infeasible() then return Result.kPrimalInfeasible, firstCall end

        -- during presolve we keep the objective upper bound without the current
        -- offset so we need to update it

        if mipdata.upper_limit ~= kHighsInf then
            local tmpLimit = mipdata.upper_limit
            mipdata.upper_limit = tmpLimit - model.offset_
            cliquetable:extractObjCliques(mipsolver)
            mipdata.upper_limit = tmpLimit
            if domain:infeasible() then return Result.kPrimalInfeasible, firstCall end
        end

        domain:propagate()
        if domain:infeasible() then return Result.kPrimalInfeasible, firstCall end
    end

    cliquetable:cleanupFixed(domain)
    if domain:infeasible() then return Result.kPrimalInfeasible, firstCall end

    return Result.kOk, firstCall
end

function HPresolve:finaliseProbing(postsolve_stack, firstCall, numVarsFixed, numBndsTightened, numVarsSubstituted,
                                   liftedNonZeros)
    local model = self.model
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local domain = mipdata:getDomain()
    local cliquetable = mipdata.cliquetable
    local rowDeleted, colDeleted = self.rowDeleted, self.colDeleted
    local result

    local function ret(r) return r, numVarsFixed, numBndsTightened, numVarsSubstituted, liftedNonZeros end

    cliquetable:cleanupFixed(domain)

    if not firstCall then cliquetable:extractCliques(mipsolver, false) end
    cliquetable:runCliqueMerging(domain)

    -- apply changes from probing

    -- first delete redundant clique inequalities
    local deletedRows = cliquetable:getDeletedRows()
    for k = 0, deletedRows.n - 1 do
        local delrow = deletedRows[k]
        if not rowDeleted[delrow] then self:removeRow(delrow) end
    end
    H.vecClear(cliquetable:getDeletedRows())

    -- add nonzeros from clique lifting before removing fixed variables, since
    -- this might lead to stronger constraint sides
    local extensionvars = cliquetable:getCliqueExtensions()
    liftedNonZeros = liftedNonZeros + extensionvars.n
    for k = 0, extensionvars.n - 1 do
        local cliqueextension = extensionvars[k]
        if rowDeleted[cliqueextension.first] then
            liftedNonZeros = liftedNonZeros - 1
        else
            local val = 1.0
            if cliqueextension.second.val == 0 then
                self:addToRowLower(cliqueextension.first, HighsCDouble.new(-1))
                self:addToRowUpper(cliqueextension.first, HighsCDouble.new(-1))
                val = -1.0
            end
            self:addToMatrix(cliqueextension.first, cliqueextension.second.col, val)
        end
    end
    H.vecClear(extensionvars)

    -- now remove fixed columns and tighten domains
    for i = 0, model.num_col_ - 1 do
        if not colDeleted[i] then
            local newLowerBnd = model.col_lower_[i] < domain.col_lower_[i]
            local newUpperBnd = model.col_upper_[i] > domain.col_upper_[i]
            if newLowerBnd then
                result = self:changeColLower(i, domain.col_lower_[i])
                if result ~= Result.kOk then return ret(result) end
            end
            if newUpperBnd then
                result = self:changeColUpper(i, domain.col_upper_[i])
                if result ~= Result.kOk then return ret(result) end
            end
            if domain:isFixed(i) then
                numVarsFixed = numVarsFixed + 1
                postsolve_stack:removedFixedCol(i, model.col_lower_[i], 0.0, H.HighsEmptySlice.new())
                result = self:removeFixedCol(i)
                if result ~= Result.kOk then return ret(result) end
            else
                if newLowerBnd then numBndsTightened = numBndsTightened + 1 end
                if newUpperBnd then numBndsTightened = numBndsTightened + 1 end
            end
            -- Do not check limits here: rows have already been deleted by the
            -- clique table above without postsolve entries, relying on all
            -- column fixings being applied to justify their redundancy.
            -- HPRESOLVE_CHECKED_CALL(checkLimits(postsolve_stack));
        end
    end

    -- finally apply substitutions
    result, numVarsSubstituted = self:applyConflictGraphSubstitutions(postsolve_stack, numVarsSubstituted)
    if result ~= Result.kOk then return ret(result) end

    -- aggregate variable bounds now that the clique table is populated
    self:aggregateVarBounds()

    return ret(self:checkLimits(postsolve_stack))
end

function HPresolve:applyConflictGraphSubstitutions(postsolve_stack, numDelCol)
    local model = self.model
    local mipdata = self.mipsolver.mipdata_
    local cliquetable = mipdata.cliquetable
    local implications = mipdata.implications
    local colDeleted = self.colDeleted
    local RowType = H.HighsPostsolveStack.RowType
    local result

    local substitutions = implications.substitutions
    for k = 0, substitutions.n - 1 do
        local substitution = substitutions[k]
        if not (colDeleted[substitution.substcol] or colDeleted[substitution.staycol]) then
            numDelCol = numDelCol + 1

            postsolve_stack:doubletonEquation(-1, substitution.substcol, substitution.staycol, 1.0, -substitution.scale,
                substitution.offset, model.col_lower_[substitution.substcol], model.col_upper_[substitution.substcol],
                0.0, false, false, RowType.kEq, H.HighsEmptySlice.new())
            result = self:substitute(substitution.substcol, substitution.staycol, substitution.offset,
                substitution.scale)
            if result ~= Result.kOk then return result, numDelCol end
            result = self:checkLimits(postsolve_stack)
            if result ~= Result.kOk then return result, numDelCol end
        end
    end

    H.vecClear(implications.substitutions)

    local cliqueSubstitutions = cliquetable:getSubstitutions()
    for k = 0, cliqueSubstitutions.n - 1 do
        local subst = cliqueSubstitutions[k]
        if not (colDeleted[subst.substcol] or colDeleted[subst.replace.col]) then
            local scale
            local offset

            numDelCol = numDelCol + 1

            if subst.replace.val == 0 then
                scale = -1.0
                offset = 1.0
            else
                scale = 1.0
                offset = 0.0
            end

            postsolve_stack:doubletonEquation(-1, subst.substcol, subst.replace.col, 1.0, -scale, offset,
                model.col_lower_[subst.substcol], model.col_upper_[subst.substcol], 0.0, false, false, RowType.kEq,
                H.HighsEmptySlice.new())
            result = self:substitute(subst.substcol, subst.replace.col, offset, scale)
            if result ~= Result.kOk then return result, numDelCol end
            result = self:checkLimits(postsolve_stack)
            if result ~= Result.kOk then return result, numDelCol end
        end
    end

    H.vecClear(cliquetable:getSubstitutions())

    return Result.kOk, numDelCol
end
