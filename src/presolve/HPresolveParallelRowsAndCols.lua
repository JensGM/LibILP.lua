-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveParallelRowsAndCols.cpp, HiGHS 1.16.0. MIT licence.
--
-- Methods of HPresolve (src/presolve/HPresolve.lua, which loads first).
--
-- The hashes are uint64_t: two numbers (H.u64 in util/HighsHash.lua), and a
-- bucket key is the string of the two. The std::unordered_multimap buckets
-- keeps the rows (columns) with equal hashes together; here a key maps to the
-- list of its entries in the order the multimap has them (libstdc++):
-- find() is the first of the list, emplace_hint(hint, ...) puts the new entry
-- after the hint when the hint has the same key, and first in the list
-- otherwise, and erase(it) returns the entry after the erased one.
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveParallelRowsAndCols.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsInf = H.kHighsInf
local HighsVarType = H.HighsVarType
local HighsCDouble = H.HighsCDouble
local HighsHashHelpers = H.HighsHashHelpers
local math_abs = math.abs
local table_insert, table_remove = table.insert, table.remove


local function hashKey(hi, lo) return hi .. ":" .. lo end

function HPresolve:detectParallelRowsAndCols(postsolve_stack)
    local model = self.model
    local options = self.options
    local primal_feastol = self.primal_feastol
    local mipsolver = self.mipsolver
    local Avalue, Arow, Acol, Anext = self.Avalue, self.Arow, self.Acol, self.Anext
    local rowsize, colsize, rowsizeSingleton = self.rowsize, self.colsize, self.rowsizeSingleton
    local rowDeleted, colDeleted = self.rowDeleted, self.colDeleted
    local analysis_ = self.analysis_
    local result

    local logging_on = analysis_.logging_on_
    if logging_on then analysis_:startPresolveRuleLog(H.kPresolveRuleParallelRowsAndCols) end

    -- std::vector<std::pair<double, HighsInt>> rowMax, colMax: first and second apart
    local rowMaxFirst = H.vecNew(rowsize.n, 0.0)
    local rowMaxSecond = H.vecNew(rowsize.n, 0)
    local colMaxFirst = H.vecNew(colsize.n, 0.0)
    local colMaxSecond = H.vecNew(colsize.n, 0)

    local nnz = Avalue.n
    -- the initial row hashes are the numbers of non-singleton columns in the rows
    local rowHashHi = H.vecNew(rowsize.n, 0)
    local rowHashLo = H.vecNew(rowsize.n, 0)
    for r = 0, rowsize.n - 1 do rowHashLo[r] = rowsize[r] - rowsizeSingleton[r] end
    local colHashHi = H.vecNew(colsize.n, 0)
    local colHashLo = H.vecNew(colsize.n, 0)
    for c = 0, colsize.n - 1 do colHashLo[c] = colsize[c] end

    -- Step 1: Determine scales for rows and columns
    for i = 0, nnz - 1 do
        if i % 512 == 511 then H.tick() end -- (the port's yield point)
        if Avalue[i] ~= 0.0 then
            if colsize[Acol[i]] == 1 then
                colMaxFirst[Acol[i]] = Avalue[i]
            else
                local absVal = math_abs(Avalue[i])
                local absRowMax = math_abs(rowMaxFirst[Arow[i]])

                -- among the largest values which are equal in tolerance
                -- we use the nonzero with the smallest row/column index for the column/row
                -- scale so that we ensure that duplicate rows/columns are scaled to have
                -- the same sign
                if absVal >= absRowMax - options.small_matrix_value then
                    -- we are greater or equal with tolerances, check if we are either
                    -- strictly larger or equal with a smaller index and remember the signed
                    -- nonzero if one of those things is the case
                    if absVal > absRowMax + options.small_matrix_value or Acol[i] < rowMaxSecond[Arow[i]] then
                        rowMaxFirst[Arow[i]] = Avalue[i]
                        rowMaxSecond[Arow[i]] = Acol[i]
                    end
                end

                local absColMax = math_abs(colMaxFirst[Acol[i]])
                if absVal >= absColMax - options.small_matrix_value then
                    if absVal > absColMax + options.small_matrix_value or Arow[i] < colMaxSecond[Acol[i]] then
                        colMaxFirst[Acol[i]] = Avalue[i]
                        colMaxSecond[Acol[i]] = Arow[i]
                    end
                end
            end
        end
    end

    -- Step 2: Compute hash values for rows and columns excluding singleton
    -- columns
    for i = 0, nnz - 1 do
        if i % 64 == 63 then H.tick() end -- (the port's yield point)
        if Avalue[i] ~= 0.0 then
            if colsize[Acol[i]] == 1 then
                colHashHi[Acol[i]] = 0
                colHashLo[Acol[i]] = Arow[i]
            else
                local r, c = Arow[i], Acol[i]
                rowHashHi[r], rowHashLo[r] = HighsHashHelpers.sparse_combine(rowHashHi[r], rowHashLo[r], c, 0,
                    HighsHashHelpers.double_hash_code(Avalue[i] / rowMaxFirst[r]))
                colHashHi[c], colHashLo[c] = HighsHashHelpers.sparse_combine(colHashHi[c], colHashLo[c], r, 0,
                    HighsHashHelpers.double_hash_code(Avalue[i] / colMaxFirst[c]))
            end
        end
    end

    -- Step 3: Loop over the rows and columns and put them into buckets using the
    -- computed hash values. Whenever a bucket already contains a row/column,
    -- check if we can apply a (nearly) parallel row reduction or a
    -- parallel/dominated column reduction.
    local buckets = {}

    for i = 0, model.num_col_ - 1 do
        if i % 32 == 31 then H.tick() end -- (the port's yield point)
        -- (`continue` in the C++ is a break out of this repeat ... until true block)
        repeat
            if colDeleted[i] then break end
            if colsize[i] == 0 then
                result = self:colPresolve(postsolve_stack, i)
                if result ~= Result.kOk then return result end
                break
            end
            local key = hashKey(colHashHi[i], colHashLo[i])
            local group = buckets[key]
            -- it = buckets.find(...): position it in the group; last = it
            local it = 1
            local last = (group ~= nil and group[1] ~= nil) and 1 or nil

            local delCol = -1
            local parallelColCandidate = -2

            while group ~= nil and group[it] ~= nil do
                parallelColCandidate = group[it]
                last = it
                it = it + 1

                -- (`continue` inside: a break out of the inner repeat ... until true block;
                -- `break` of the while: the flag stop)
                local stop = false
                repeat
                    -- we want to check if the columns are parallel, first rule out
                    -- hash collisions with different size columns
                    if colsize[i] ~= colsize[parallelColCandidate] then break end
                    -- The columns have the same length. Next we determine whether domination
                    -- is possible in one of the directions, and if it is we designate the
                    -- dominating column as column 2. The first thing we check is whether the
                    -- the objective value of one of the (scaled) columns is strictly better
                    -- then the objective value of the other column which rules out domination
                    -- in one direction.

                    local col = -1
                    local duplicateCol = -1
                    local colScale

                    -- helpers for checking dominance between parallel columns which is
                    -- possible for different cases of the variable types: if col can be
                    -- increased infinitely in which case duplicateCol can be fixed to its
                    -- lower bound. duplicateCol can be decreased infinitely in which case col
                    -- can be fixed to its upper bound. for both cases we exploit that the
                    -- column that remains unfixed can always compensate for the fixed column.
                    -- This only holds if the compensating column can compensate exactly for
                    -- feasible value of the fixed column. In the continuous case this
                    -- trivially holds. In the case where both variables are integer and the
                    -- scale is +- 1 this also holds trivially. If the scale is > 1 and both
                    -- variables are integer, this only holds in one direction. We can apply
                    -- the reduction due to the following reasoning: Applying the scale to
                    -- col, means we change its meaning and it is not an integer variable
                    -- anymore, but a variable that moves on multiples of 1/scale. As we have
                    -- taken care that the scale is >=1 and integral for two integer
                    -- variables, the scaled column can always exactly compensate for the
                    -- other column as it can move by 1/k with k being integer. Hence every
                    -- kth allowed value is integral and no integral value is skipped. If the
                    -- compensating column is integral
                    local checkColImplBounds = true
                    local checkDuplicateColImplBounds = true
                    local function colUpperInf()
                        if not checkColImplBounds then return false end
                        if mipsolver == nil then
                            -- for LP we check strict redundancy of the bounds as otherwise dual
                            -- postsolve might fail when the bound is used in the optimal solution
                            if colScale > 0 then return self:isUpperStrictlyImplied(col) end
                            return self:isLowerStrictlyImplied(col)
                        else
                            -- for MIP we do not need dual postsolve so the reduction is valid if
                            -- the bound is weakly redundant
                            if colScale > 0 then return self:isUpperImplied(col) end
                            return self:isLowerImplied(col)
                        end
                    end

                    local function colLowerInf()
                        if not checkColImplBounds then return false end
                        if mipsolver == nil then
                            if colScale > 0 then return self:isLowerStrictlyImplied(col) end
                            return self:isUpperStrictlyImplied(col)
                        else
                            if colScale > 0 then return self:isLowerImplied(col) end
                            return self:isUpperImplied(col)
                        end
                    end

                    local function duplicateColUpperInf()
                        if not checkDuplicateColImplBounds then return false end
                        if mipsolver == nil then
                            return self:isUpperStrictlyImplied(duplicateCol)
                        else
                            return self:isUpperImplied(duplicateCol)
                        end
                    end

                    local function duplicateColLowerInf()
                        if not checkDuplicateColImplBounds then return false end
                        if mipsolver == nil then
                            return self:isLowerStrictlyImplied(duplicateCol)
                        else
                            return self:isLowerImplied(duplicateCol)
                        end
                    end

                    -- Now check the if the variable types rule out domination in one
                    -- direction and already skip the column if that rules out domination in
                    -- both directions due to the previous check on the objective.
                    if model.integrality_[i] == HighsVarType.kInteger and
                        model.integrality_[parallelColCandidate] == HighsVarType.kInteger then
                        -- both variables are integral, hence the scale must be integral
                        -- therefore first choose the smaller colMax value for col2, then check
                        -- integrality of colMax[col1] / colMax[col2].
                        if math_abs(colMaxFirst[i]) < math_abs(colMaxFirst[parallelColCandidate]) then
                            col = i
                            duplicateCol = parallelColCandidate
                        else
                            col = parallelColCandidate
                            duplicateCol = i
                        end

                        local scaleCand = colMaxFirst[duplicateCol] / colMaxFirst[col]
                        local frac
                        frac, colScale = H.fractionality(scaleCand)
                        if frac > options.small_matrix_value then break end

                        -- if the scale is larger than 1, duplicate column cannot compensate for
                        -- all values of scaled col due to integrality as the scaled column
                        -- moves on a grid of 1/scale.
                        --
                        -- ToDo: Check whether this is too restrictive
                        if colScale ~= 1.0 then checkDuplicateColImplBounds = false end
                    elseif model.integrality_[i] == HighsVarType.kInteger then
                        col = i
                        duplicateCol = parallelColCandidate
                        colScale = colMaxFirst[duplicateCol] / colMaxFirst[col]

                        -- as col is integral and duplicateCol is not col cannot compensate for
                        -- duplicate col
                        checkColImplBounds = false
                    else
                        col = parallelColCandidate
                        duplicateCol = i
                        colScale = colMaxFirst[duplicateCol] / colMaxFirst[col]

                        -- as col might be integral and duplicateCol is not integral. In that
                        -- case col cannot compensate for duplicate col
                        checkColImplBounds = model.integrality_[parallelColCandidate] ~= HighsVarType.kInteger
                    end

                    local objDiff = (model.col_cost_[col] * HighsCDouble.new(colScale) - model.col_cost_[duplicateCol])
                        :double()
                    -- if (std::abs(objDiff) > options->small_matrix_value) continue;
                    local kMergeParallelCols = 0
                    local kDominanceColToUpper = 1
                    local kDominanceColToLower = 2
                    local kDominanceDuplicateColToUpper = 3
                    local kDominanceDuplicateColToLower = 4

                    local reductionCase = kMergeParallelCols
                    -- now do the case distinctions for dominated columns
                    -- the cases are a lot simpler due to the helper functions
                    -- for checking the infinite bounds which automatically
                    -- incorporate the check for the variable types that allow domination.
                    if objDiff < -options.dual_feasibility_tolerance then
                        -- scaled col is better than duplicate col
                        if colUpperInf() and model.col_lower_[duplicateCol] ~= -kHighsInf then
                            reductionCase = kDominanceDuplicateColToLower
                        elseif duplicateColLowerInf() and (colScale < 0 or model.col_upper_[col] ~= kHighsInf) and
                            (colScale > 0 or model.col_lower_[col] ~= -kHighsInf) then
                            reductionCase = colScale > 0 and kDominanceColToUpper or kDominanceColToLower
                        else
                            break
                        end
                    elseif objDiff > options.dual_feasibility_tolerance then
                        -- duplicate col is better than scaled col
                        if colLowerInf() and model.col_upper_[duplicateCol] ~= kHighsInf then
                            reductionCase = kDominanceDuplicateColToUpper
                        elseif duplicateColUpperInf() and (colScale < 0 or model.col_lower_[col] ~= -kHighsInf) and
                            (colScale > 0 or model.col_upper_[col] ~= kHighsInf) then
                            reductionCase = colScale > 0 and kDominanceColToLower or kDominanceColToUpper
                        else
                            break
                        end
                    else
                        if colUpperInf() and model.col_lower_[duplicateCol] ~= -kHighsInf then
                            reductionCase = kDominanceDuplicateColToLower
                        elseif colLowerInf() and model.col_upper_[duplicateCol] ~= kHighsInf then
                            reductionCase = kDominanceDuplicateColToUpper
                        elseif duplicateColUpperInf() and (colScale < 0 or model.col_lower_[col] ~= -kHighsInf) and
                            (colScale > 0 or model.col_upper_[col] ~= kHighsInf) then
                            reductionCase = colScale > 0 and kDominanceColToLower or kDominanceColToUpper
                        elseif duplicateColLowerInf() and (colScale < 0 or model.col_upper_[col] ~= kHighsInf) and
                            (colScale > 0 or model.col_lower_[col] ~= -kHighsInf) then
                            reductionCase = colScale > 0 and kDominanceColToUpper or kDominanceColToLower
                        end
                    end
                    if reductionCase == kMergeParallelCols then
                        local x_int = model.integrality_[col] == HighsVarType.kInteger
                        local illegal_scale = true
                        if x_int then
                            -- The only possible reduction if the column parallelism check
                            -- succeeds is to merge the two columns into one. If one column is
                            -- integral this means we have restrictions on integers and need to
                            -- check additional conditions to allow the merging of two integer
                            -- columns, or a continuous column and an integer.
                            if model.integrality_[duplicateCol] ~= HighsVarType.kInteger then
                                -- only one column is integral which cannot be duplicateCol due to
                                -- the way we assign the columns above
                                --
                                -- Scale must not exceed 1/(y_u-y_l) in magnitude
                                illegal_scale = math_abs(colScale * (model.col_upper_[duplicateCol] -
                                    model.col_lower_[duplicateCol])) < 1.0 - primal_feastol
                            else
                                -- Both columns integer
                                -- Scale must be integer and not exceed (x_u-x_l)+1 in magnitude
                                local scale_limit = model.col_upper_[col] - model.col_lower_[col] + 1 + primal_feastol
                                illegal_scale = math_abs(colScale) > scale_limit
                            end
                            if illegal_scale then break end
                        else
                            -- Neither column integer: no problem with
                        end
                    end

                    local parallel = true
                    -- now check whether the coefficients are actually parallel
                    for index, value, pos in self:getColumnVector(col):iter() do
                        local duplicateColRowPos = self:findNonzero(index, duplicateCol)
                        parallel = duplicateColRowPos ~= -1
                        if not parallel then break end

                        parallel = HighsCDouble.abs(Avalue[duplicateColRowPos] - HighsCDouble.new(colScale) * Avalue[pos])
                            :le(options.small_matrix_value)
                        if not parallel then break end
                    end

                    if not parallel then break end

                    if reductionCase == kDominanceDuplicateColToLower then
                        delCol = duplicateCol
                        result = self:fixColToLower(postsolve_stack, duplicateCol)
                        if result ~= Result.kOk then return result end
                    elseif reductionCase == kDominanceDuplicateColToUpper then
                        delCol = duplicateCol
                        result = self:fixColToUpper(postsolve_stack, duplicateCol)
                        if result ~= Result.kOk then return result end
                    elseif reductionCase == kDominanceColToLower then
                        delCol = col
                        result = self:fixColToLower(postsolve_stack, col)
                        if result ~= Result.kOk then return result end
                    elseif reductionCase == kDominanceColToUpper then
                        delCol = col
                        result = self:fixColToUpper(postsolve_stack, col)
                        if result ~= Result.kOk then return result end
                    elseif reductionCase == kMergeParallelCols then
                        local ok_merge = postsolve_stack:duplicateColumn(colScale, model.col_lower_[col],
                            model.col_upper_[col], model.col_lower_[duplicateCol], model.col_upper_[duplicateCol], col,
                            duplicateCol, model.integrality_[col] == HighsVarType.kInteger,
                            model.integrality_[duplicateCol] == HighsVarType.kInteger, options.mip_feasibility_tolerance)
                        if not ok_merge then break end
                        -- When merging a continuous variable into an integer
                        -- variable, the integer will become continuous - since any
                        -- value in its range can be mapped back to an integer and a
                        -- continuous variable. Hence the number of integer
                        -- variables in the rows corresponding to the former integer
                        -- variable reduces.
                        --
                        -- With the opposite - merging an integer variable into a
                        -- continuous variable - the retained variable is
                        -- continuous, so no action is required
                        local rowsizeIntReduction = model.integrality_[duplicateCol] ~= HighsVarType.kInteger and
                            model.integrality_[col] == HighsVarType.kInteger
                        if rowsizeIntReduction then model.integrality_[col] = HighsVarType.kContinuous end

                        self:markChangedCol(col)

                        -- compute bounds of merged variable
                        local mergeLower = 0
                        local mergeUpper = 0
                        if colScale > 0 then
                            mergeLower = model.col_lower_[col] + colScale * model.col_lower_[duplicateCol]
                            mergeUpper = model.col_upper_[col] + colScale * model.col_upper_[duplicateCol]
                        else
                            mergeLower = model.col_lower_[col] + colScale * model.col_upper_[duplicateCol]
                            mergeUpper = model.col_upper_[col] + colScale * model.col_lower_[duplicateCol]
                        end

                        if mipsolver ~= nil and mipsolver.mipdata_.cliquesExtracted then
                            self.presolveCliqueTable:eliminateCol(col)
                        end

                        -- change bounds
                        result = self:changeColBounds(col, mergeLower, mergeUpper)
                        if result ~= Result.kOk then return result end

                        -- mark duplicate column as deleted
                        self:markColDeleted(duplicateCol)
                        -- remove all nonzeros of duplicateCol
                        local coliter = self.colhead[duplicateCol]
                        while coliter ~= -1 do
                            local colpos = coliter
                            local colrow = Arow[coliter]

                            -- if an integer column was merged into a continuous one make
                            -- sure to update the integral rowsize
                            if rowsizeIntReduction then
                                self.rowsizeInteger[colrow] = self.rowsizeInteger[colrow] - 1
                            end

                            coliter = Anext[coliter]

                            self:unlink(colpos)

                            self:reinsertEquation(colrow)
                        end
                        -- set cost to zero
                        model.col_cost_[duplicateCol] = 0
                        delCol = duplicateCol

                        -- remove implied bounds, since they might in general not be valid
                        -- anymore
                        self:resetColImpliedBounds(col)

                        -- if an implicit integer and an integer column were merged, check if
                        -- merged continuous column is implicit integer after merge
                        if rowsizeIntReduction and model.integrality_[duplicateCol] == HighsVarType.kImplicitInteger then
                            local impliedInteger = self:isImpliedInteger(col)
                            result = impliedInteger:result()
                            if result ~= Result.kOk then return result end
                            if impliedInteger:flag() then self:convertImpliedInteger(col, -1, true) end
                        end
                    end

                    stop = true
                until true
                if stop then break end
            end

            if delCol ~= -1 then
                if delCol ~= i then table_remove(group, last) end

                -- we could have new row singletons since a column was removed. Remove
                -- those rows immediately
                result = self:checkLimits(postsolve_stack)
                if result ~= Result.kOk then return result end
                result = self:removeRowSingletons(postsolve_stack)
                if result ~= Result.kOk then return result end
            else
                -- buckets.emplace_hint(last, colHashes[i], i)
                if group == nil then
                    buckets[key] = { i }
                elseif last ~= nil then
                    table_insert(group, last + 1, i)
                else
                    table_insert(group, 1, i)
                end
            end
        until true
    end

    buckets = {}

    -- Iterate non-cut rows before cut rows so that when a cut is
    -- parallel to a non-cut, the non-cut is already in the bucket as
    -- the surviving row and the cut is removed. This prevents a cut
    -- from absorbing a non-cut constraint which would cause the
    -- constraint to be lost when moveCutsToPool removes it.
    local rowOrder = H.vecNew(model.num_row_, 0)
    for r = 0, model.num_row_ - 1 do rowOrder[r] = r end -- std::iota
    H.HPresolveSort(rowOrder, 0, rowOrder.n, function(a, b)
        local cutA, cutB = postsolve_stack:isCutRow(a), postsolve_stack:isCutRow(b)
        if cutA ~= cutB then return not cutA end
        return a < b
    end)

    for rowIndex = 0, model.num_row_ - 1 do
        if rowIndex % 32 == 31 then H.tick() end -- (the port's yield point)
        local i = rowOrder[rowIndex]
        -- (`continue` in the C++ is a break out of this repeat ... until true block)
        repeat
            if rowDeleted[i] then break end
            if rowsize[i] <= 1 or (rowsize[i] == 2 and self:isEquation(i)) or rowsize[i] == rowsizeSingleton[i] then
                result = self:rowPresolve(postsolve_stack, i)
                if result ~= Result.kOk then return result end
                break
            end
            local key = hashKey(rowHashHi[i], rowHashLo[i])
            local group = buckets[key]
            local found = group ~= nil and group[1] ~= nil
            -- it and last are positions in the group, last = nil for a hint that is
            -- not in the group (end() or the entry after the group)
            local it = 1
            local last = found and 1 or nil

            -- equalityRowAddition is only called if row i or the candidate row
            -- contains singleton columns, i.e. if one of the rows is not exactly
            -- parallel. hence, if may_require_basis_postsolve_ is true, row i is
            -- skipped here if it contains singleton columns, and a candidate row is
            -- skipped below if it contains singleton columns
            if self.may_require_basis_postsolve_ and rowsizeSingleton[i] ~= 0 then break end

            -- reductions with row i change or delete row i or the candidate rows, and
            -- the rowPresolve called by equalityRowAddition can also change other
            -- rows. hence, the hashes and the row maxima computed above only serve as
            -- filters, and the parallel check below uses the current rows
            --
            -- delRow is the row that the last reduction with row i changed or
            -- deleted, and -1 if there was no reduction. delRow = i means that row i
            -- has changed or has been deleted
            local delRow = -1
            if found then self:storeRow(i) end
            while group ~= nil and group[it] ~= nil do
                local parallelRowCand = group[it]
                last = it
                it = it + 1

                local stop = false
                repeat
                    if rowDeleted[parallelRowCand] then break end

                    local numSingleton = rowsizeSingleton[i]
                    local numSingletonCandidate = rowsizeSingleton[parallelRowCand]

                    if self.may_require_basis_postsolve_ and numSingletonCandidate ~= 0 then break end

                    if rowsize[i] - numSingleton ~= rowsize[parallelRowCand] - numSingletonCandidate then break end

                    if numSingletonCandidate > 1 or numSingleton > 1 then
                        -- we only handle the case where the rows have at most one extra
                        -- singleton except when one row has no extra singleton and is an
                        -- equation. In that case we sparsify the other row by adding the
                        -- equation and can subsequently solve it as an individual component as
                        -- it is a row which only contains singletons
                        if (numSingleton ~= 0 or not self:isEquation(i)) and
                            (numSingletonCandidate ~= 0 or not self:isEquation(parallelRowCand)) then
                            break
                        end
                    elseif numSingletonCandidate ~= numSingleton then
                        -- if only one of the two constraints has an extra singleton,
                        -- we require at least one of the constraints to be an equation
                        -- if that is the case we can add that equation to the other row
                        -- and will make it into either a row singleton or a doubleton equation
                        -- which is removed afterwards
                        if not self:isEquation(i) and not self:isEquation(parallelRowCand) then break end
                    end

                    local rowScale = rowMaxFirst[parallelRowCand] / rowMaxFirst[i]
                    -- check parallel case
                    local parallel = true
                    local rowpositions = self.rowpositions
                    for k = 0, rowpositions.n - 1 do
                        local index, value = Acol[rowpositions[k]], Avalue[rowpositions[k]]
                        if colsize[index] ~= 1 then -- skip singletons
                            local nzPos = self:findNonzero(parallelRowCand, index)
                            parallel = nzPos ~= -1
                            if not parallel then break end

                            parallel = HighsCDouble.abs(Avalue[nzPos] - HighsCDouble.new(rowScale) * value)
                                :le(options.small_matrix_value)
                            if not parallel then break end
                        end
                    end
                    if not parallel then break end

                    if numSingleton == 0 and numSingletonCandidate == 0 then
                        local rowLowerTightened = false
                        local rowUpperTightened = false
                        local newUpper
                        local newLower
                        if rowScale > 0 then
                            newUpper = model.row_upper_[i] * rowScale
                            newLower = model.row_lower_[i] * rowScale
                        else
                            newLower = model.row_upper_[i] * rowScale
                            newUpper = model.row_lower_[i] * rowScale
                        end

                        local rowDualLower, rowDualUpper = self.rowDualLower, self.rowDualUpper
                        if newUpper < model.row_upper_[parallelRowCand] then
                            if newUpper < model.row_lower_[parallelRowCand] - primal_feastol then
                                return Result.kPrimalInfeasible
                            end

                            if newUpper < model.row_lower_[parallelRowCand] then
                                newUpper = model.row_lower_[parallelRowCand]
                            end

                            if newUpper < model.row_upper_[parallelRowCand] then
                                rowUpperTightened = true
                                if rowScale > 0 then
                                    local tmp = rowDualLower[i] / rowScale
                                    rowDualLower[i] = rowDualLower[parallelRowCand] * rowScale
                                    rowDualLower[parallelRowCand] = tmp
                                else
                                    local tmp = rowDualUpper[i] / rowScale
                                    rowDualUpper[i] = rowDualLower[parallelRowCand] * rowScale
                                    rowDualLower[parallelRowCand] = tmp
                                end

                                self:changeRowUpper(parallelRowCand, newUpper, true)
                            end
                        end

                        if newLower > model.row_lower_[parallelRowCand] then
                            if newLower > model.row_upper_[parallelRowCand] + primal_feastol then
                                return Result.kPrimalInfeasible
                            end

                            if newLower > model.row_upper_[parallelRowCand] then
                                newLower = model.row_upper_[parallelRowCand]
                            end

                            if newLower > model.row_lower_[parallelRowCand] then
                                -- the rows lower bound is tightened
                                -- instead of updating the activities of dual constraints, we
                                -- can simply swap the bounds on the row duals. If the old
                                -- lower bound on the row dual was finite, the new row dual
                                -- lower bound is infinite as the new row lower bound must be
                                -- a finite value. This infinite contribution, was, however,
                                -- already counted from the parallel row. Therefore by
                                -- swapping the bounds unlinking the other row will not
                                -- decrease the infinity counter, but simply remove a bound
                                -- with zero contribution. For a negative scale we need to
                                -- swap with the negated upper bound of the row dual of row i.
                                rowLowerTightened = true
                                if rowScale > 0 then
                                    local tmp = rowDualUpper[i] / rowScale
                                    rowDualUpper[i] = rowDualUpper[parallelRowCand] * rowScale
                                    rowDualUpper[parallelRowCand] = tmp
                                else
                                    local tmp = rowDualLower[i] / rowScale
                                    rowDualLower[i] = rowDualUpper[parallelRowCand] * rowScale
                                    rowDualUpper[parallelRowCand] = tmp
                                end

                                self:changeRowLower(parallelRowCand, newLower, true)
                            end
                        end
                        -- remove implied bounds, since they might in general not be valid
                        -- anymore
                        self:resetRowDualImpliedBounds(parallelRowCand)

                        postsolve_stack:duplicateRow(parallelRowCand, rowUpperTightened, rowLowerTightened, i, rowScale)
                        delRow = i
                        self:markRowDeleted(i)
                        rowpositions = self.rowpositions
                        for k = 0, rowpositions.n - 1 do self:unlink(rowpositions[k]) end
                        stop = true
                        break
                    elseif self:isEquation(i) then
                        -- row i is equation and parallel (except for singletons)
                        -- add to the row parallelRowCand
                        result = self:equalityRowAddition(postsolve_stack, i, parallelRowCand, -rowScale,
                            self:getStoredRow())
                        if result ~= Result.kOk then return result end
                        delRow = parallelRowCand
                        -- the candidate row has changed, remove it from the buckets
                        -- (last = buckets.erase(last): the entry after it, or none in the group)
                        table_remove(group, last)
                        it = it - 1
                        if group[last] == nil then last = nil end
                        -- equalityRowAddition calls rowPresolve, which can delete or change
                        -- row i and overwrite rowpositions. stop if row i is deleted or only
                        -- contains singleton columns
                        if rowDeleted[i] or rowsize[i] == rowsizeSingleton[i] then
                            stop = true
                            break
                        end
                        self:storeRow(i)
                    elseif self:isEquation(parallelRowCand) then
                        -- the row parallelRowCand is an equation; add it to the other row
                        result = self:equalityRowAddition(postsolve_stack, parallelRowCand, i,
                            -rowMaxFirst[i] / rowMaxFirst[parallelRowCand], self:getRowVector(parallelRowCand))
                        if result ~= Result.kOk then return result end
                        -- row i has changed or has been deleted, stop scanning
                        delRow = i
                        stop = true
                        break
                    else
                        -- todo: two inequalities with one singleton. check whether the rows can
                        -- be converted to equations by introducing a shared slack variable
                        -- which is the case if the singletons have similar properties
                        -- (objective sign, bounds, scaled coefficient) and the scaled right
                        -- hand sides match. Then the case reduces to adding one equation to the
                        -- other and substituting one of the singletons due to the resulting
                        -- doubleton equation.
                    end
                until true
                if stop then break end
            end

            -- reinsert row i only if it is unchanged and contains non-singleton
            -- columns. the rowPresolve called by equalityRowAddition may also have
            -- deleted row i
            if delRow ~= i and not rowDeleted[i] and rowsize[i] ~= rowsizeSingleton[i] then
                -- buckets.emplace_hint(last, rowHashes[i], i)
                if group == nil then
                    buckets[key] = { i }
                elseif last ~= nil then
                    table_insert(group, last + 1, i)
                else
                    table_insert(group, 1, i)
                end
            end

            if delRow ~= -1 then
                result = self:checkLimits(postsolve_stack)
                if result ~= Result.kOk then return result end
            end
        until true
    end

    analysis_.logging_on_ = logging_on
    if logging_on then analysis_:stopPresolveRuleLog(H.kPresolveRuleParallelRowsAndCols) end

    return Result.kOk
end

-- template <typename RowStorageFormat>
-- Result equalityRowAddition(postsolve_stack, stayrow, removerow, scale, rowvector)
function HPresolve:equalityRowAddition(postsolve_stack, stayrow, removerow, scale, rowvector)
    local model = self.model
    local Avalue, Acol = self.Avalue, self.Acol
    -- extract non-zero positions
    local stay_rowpositions = H.vec()
    self:getRowPositions(stayrow, stay_rowpositions)

    -- update postsolve information
    postsolve_stack:equalityRowAddition(removerow, stayrow, scale, rowvector)

    -- iterate over non-zero positions instead of iterating over the
    -- HighsMatrixSlice because the latter contains pointers to Acol and Avalue
    -- that may be invalidated if these vectors are reallocated
    -- (see std::vector::push_back performed in HPresolve::addToMatrix).
    for k = 0, stay_rowpositions.n - 1 do
        local rowiter = stay_rowpositions[k]
        local pos = self:findNonzero(removerow, Acol[rowiter])
        if pos ~= -1 then
            self:unlink(pos) -- all common nonzeros are cancelled, as the rows are
            -- parallel
        else -- might introduce a singleton
            self:addToMatrix(removerow, Acol[rowiter], scale * Avalue[rowiter])
        end
    end

    self:addToRowLower(removerow, HighsCDouble.new(scale) * model.row_upper_[stayrow])
    self:addToRowUpper(removerow, HighsCDouble.new(scale) * model.row_upper_[stayrow])
    -- equalityRowAddition changes the size of removerow (unlink for
    -- common nonzeros, addToMatrix for the rest), so removerow must be
    -- re-keyed in the size-ordered equations set, otherwise the next
    -- removeDoubletonEquations (in rowPresolve, for example) finds a
    -- stale size
    --
    self:reinsertEquation(removerow)
    --
    -- row is now a singleton row, doubleton equation, or a row
    -- that contains only singletons and we let the normal row presolve
    -- handle the cases
    local result = self:rowPresolve(postsolve_stack, removerow)
    if result ~= Result.kOk then return result end
    return Result.kOk
end
