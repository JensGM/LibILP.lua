-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveInitialSweep.cpp and HPresolveInitialSweep.h, HiGHS 1.16.0. MIT licence.
--
--   HPresolveInitialSweep sweep(lp, options, allow_rule, primal_feastol)
--       local sweep = H.HPresolveInitialSweep.new(lp, options, allow_rule, primal_feastol)
--   sweep.run(postsolve_stack)         sweep:run(postsolve_stack)   (H.HPresolveInitialSweep.Result.kOk, ...)
--   sweep.numDeletedRows() / Cols()    sweep:numDeletedRows(), sweep:numDeletedCols()
--
-- The private checkColBounds(col, isFixed) returns result, isFixed.
-- postsolve_stack.removedModelFixedCol receives the column's nonzeros through
-- two pointers into the matrix (index_.data() + iEl); here the col_nnz
-- entries are copied into two vectors that start at 0.
local H = LibILP.highs

local kHighsInf = H.kHighsInf
local HighsVarType = H.HighsVarType
local HighsCDouble = H.HighsCDouble
local math_abs = math.abs
local stdmax = H.stdmax

local HPresolveInitialSweep = {}
HPresolveInitialSweep.__index = HPresolveInitialSweep
H.HPresolveInitialSweep = HPresolveInitialSweep

-- enum class Result
local Result = {
    kOk = 0,
    kPrimalInfeasible = 1,
    kDualInfeasible = 2,
}
HPresolveInitialSweep.Result = Result

function HPresolveInitialSweep.new(lp, options, allow_rule, primal_feastol)
    return setmetatable({
        lp_ = lp,
        options_ = options,
        allow_rule_ = allow_rule,
        primal_feastol_ = primal_feastol,
        num_deleted_rows_ = 0,
        num_deleted_cols_ = 0,
    }, HPresolveInitialSweep)
end

function HPresolveInitialSweep:numDeletedRows() return self.num_deleted_rows_ end

function HPresolveInitialSweep:numDeletedCols() return self.num_deleted_cols_ end

-- Result checkColBounds(HighsInt col, bool& isFixed): returns result, isFixed
function HPresolveInitialSweep:checkColBounds(col)
    local lp_ = self.lp_
    local boundDiff = lp_.col_upper_[col] - lp_.col_lower_[col]
    local max_abs_col_value = 0
    local a_matrix = lp_.a_matrix_
    for iEl = a_matrix.start_[col], a_matrix.start_[col + 1] - 1 do
        max_abs_col_value = stdmax(math_abs(a_matrix.value_[iEl]), max_abs_col_value)
    end
    local isFixed = false
    -- Check for simple infeasibility in the original LP should
    -- already have been carried out in
    -- HPresolve::checkOriginalLpBounds()
    if boundDiff <= self.primal_feastol_ and
        (boundDiff <= self.options_.small_matrix_value or max_abs_col_value * boundDiff <= self.primal_feastol_) then
        -- check for unboundedness
        if math_abs(lp_.col_lower_[col]) == kHighsInf then return Result.kDualInfeasible, isFixed end
        -- column is fixed
        isFixed = true
    end
    return Result.kOk, isFixed
end

function HPresolveInitialSweep:emptyCol(postsolve_stack, col)
    local lp_ = self.lp_
    local col_nnz = lp_.a_matrix_.start_[col + 1] - lp_.a_matrix_.start_[col]
    local cost = lp_.col_cost_[col]
    local lower = lp_.col_lower_[col]
    local upper = lp_.col_upper_[col]

    if (cost > 0 and lower == -kHighsInf) or (cost < 0 and upper == kHighsInf) then
        if math_abs(cost) <= self.options_.dual_feasibility_tolerance then
            cost = 0
        else
            return Result.kDualInfeasible
        end
    end
    local fixval = kHighsInf
    if cost > 0 then
        fixval = lower
        if fixval == -kHighsInf then return Result.kDualInfeasible end
    elseif cost < 0 or math_abs(upper) < math_abs(lower) then
        fixval = upper
        if fixval == kHighsInf then return Result.kDualInfeasible end
    elseif lower ~= -kHighsInf then
        fixval = lower
        if fixval == -kHighsInf then return Result.kDualInfeasible end
    else
        fixval = 0.0
    end
    postsolve_stack:removedModelFixedCol(col, fixval, cost, col_nnz, nil, nil)
    lp_.offset_ = lp_.offset_ + cost * fixval
    if col == lp_.fme_obj_col_ then lp_.fme_obj_col_ = -1 end
    return Result.kOk
end

function HPresolveInitialSweep:removeFixedCol(col)
    local lp_ = self.lp_
    local fixval = lp_.col_lower_[col]
    if col == lp_.fme_obj_col_ then lp_.fme_obj_col_ = -1 end
    local a_matrix = lp_.a_matrix_
    for iEl = a_matrix.start_[col], a_matrix.start_[col + 1] - 1 do
        local colrow = a_matrix.index_[iEl]
        local colval = a_matrix.value_[iEl]
        if lp_.row_lower_[colrow] ~= -kHighsInf then
            lp_.row_lower_[colrow] = lp_.row_lower_[colrow] - colval * fixval
        end
        if lp_.row_upper_[colrow] ~= kHighsInf then
            lp_.row_upper_[colrow] = lp_.row_upper_[colrow] - colval * fixval
        end
    end
    lp_.offset_ = lp_.offset_ + lp_.col_cost_[col] * fixval
    lp_.col_cost_[col] = 0
end

function HPresolveInitialSweep:emptyRow(postsolve_stack, row)
    local lp_ = self.lp_
    if lp_.row_upper_[row] < -self.primal_feastol_ or lp_.row_lower_[row] > self.primal_feastol_ then
        return Result.kPrimalInfeasible
    end
    postsolve_stack:redundantRow(row)
    return Result.kOk
end

function HPresolveInitialSweep:getMaxAbsColVal(col)
    local a_matrix = self.lp_.a_matrix_
    local maxVal = 0.0
    for iEl = a_matrix.start_[col], a_matrix.start_[col + 1] - 1 do
        maxVal = stdmax(math_abs(a_matrix.value_[iEl]), maxVal)
    end
    return maxVal
end

function HPresolveInitialSweep:singletonRow(postsolve_stack, row, col, val)
    local lp_ = self.lp_
    local sr, lb, ub, lowerTightened, upperTightened = H.computeSingletonRowBounds(val, lp_.row_lower_[row],
        lp_.row_upper_[row], lp_.col_lower_[col], lp_.col_upper_[col], self.primal_feastol_,
        self:getMaxAbsColVal(col), lp_.integrality_[col] ~= HighsVarType.kContinuous)
    if sr == H.SingletonRowResult.kRedundant then
        postsolve_stack:redundantRow(row)
        return Result.kOk
    end
    if sr == H.SingletonRowResult.kPrimalInfeasible then return Result.kPrimalInfeasible end

    postsolve_stack:singletonRow(row, col, val, lowerTightened, upperTightened)

    lp_.col_lower_[col] = lb
    lp_.col_upper_[col] = ub
    return Result.kOk
end

function HPresolveInitialSweep:run(postsolve_stack)
    local lp_ = self.lp_
    local allow_rule_ = self.allow_rule_
    local primal_feastol_ = self.primal_feastol_
    local a_matrix = lp_.a_matrix_
    local have_col_names = lp_.col_names_.n > 0
    local have_row_names = lp_.row_names_.n > 0
    local original_num_col = lp_.num_col_
    local original_num_row = lp_.num_row_

    local num_fixed_col = 0
    local num_empty_col = 0
    local num_empty_row = 0
    local num_singleton_row = 0
    local num_redundant_row = 0
    local num_col = 0
    local nnz = 0
    local isFixed
    local result

    local newColIndex = H.vecNew(lp_.num_col_, 0)
    local row_count = H.vecNew(lp_.num_row_, 0)
    -- Col of row is used to identify the column containing each
    -- singleton row, and val_of_row the matrix entry of the singleton
    local col_of_row = H.vecNew(lp_.num_row_, -1)
    local val_of_row = H.vecNew(lp_.num_row_, 0)
    local compute_implied_bounds = allow_rule_[H.kPresolveRuleRedundantRow]
    -- Compute the implied bounds on rows
    local implied_row_lower = H.vec()
    local implied_row_upper = H.vec()
    if compute_implied_bounds then
        for iRow = 0, lp_.num_row_ - 1 do
            implied_row_lower[iRow] = HighsCDouble.new(0)
            implied_row_upper[iRow] = HighsCDouble.new(0)
        end
        implied_row_lower.n = lp_.num_row_
        implied_row_upper.n = lp_.num_row_
    end

    -- Pass through the columns, identifying any that are empty or
    -- fixed, so can be removed, updating the LP in place.
    for iCol = 0, lp_.num_col_ - 1 do
        if iCol % 32 == 31 then H.tick() end -- (the port's yield point)
        local col_nnz = a_matrix.start_[iCol + 1] - a_matrix.start_[iCol]
        result, isFixed = self:checkColBounds(iCol)
        if result ~= Result.kOk then return result end
        if allow_rule_[H.kPresolveRuleEmptyCol] and col_nnz == 0 then
            -- Remove empty column
            result = self:emptyCol(postsolve_stack, iCol)
            if result ~= Result.kOk then return result end
            newColIndex[iCol] = -1
            num_empty_col = num_empty_col + 1
            self.num_deleted_cols_ = self.num_deleted_cols_ + 1
        elseif allow_rule_[H.kPresolveRuleFixedCol] and isFixed then
            -- Remove fixed column
            -- use pointer arithmetic since iEl equals the number of nonzeros if
            -- this column and all remaining columns are empty
            -- (the pointers index_.data() + iEl and value_.data() + iEl are the
            -- two vectors and the offset iEl)
            local iEl = a_matrix.start_[iCol]
            postsolve_stack:removedModelFixedCol(iCol, lp_.col_lower_[iCol], lp_.col_cost_[iCol], col_nnz,
                a_matrix.index_, a_matrix.value_, iEl)
            self:removeFixedCol(iCol)
            newColIndex[iCol] = -1
            num_fixed_col = num_fixed_col + 1
            self.num_deleted_cols_ = self.num_deleted_cols_ + 1
        else
            -- Column retained: update the LP in place by shifting the cost,
            -- bounds, any names, and the matrix data. Also compute this
            -- column's contribution to the implied row bounds.
            newColIndex[iCol] = num_col
            if num_col < iCol then
                lp_.col_cost_[num_col] = lp_.col_cost_[iCol]
                lp_.col_lower_[num_col] = lp_.col_lower_[iCol]
                lp_.col_upper_[num_col] = lp_.col_upper_[iCol]
                lp_.integrality_[num_col] = lp_.integrality_[iCol]
                if have_col_names then lp_.col_names_[num_col] = lp_.col_names_[iCol] end
            end
            local from_os = a_matrix.start_[iCol]
            local new_col_start = nnz
            for iEl = 0, col_nnz - 1 do
                local iRow = a_matrix.index_[from_os + iEl]
                local value = a_matrix.value_[from_os + iEl]
                row_count[iRow] = row_count[iRow] + 1
                col_of_row[iRow] = num_col
                val_of_row[iRow] = value
                a_matrix.index_[nnz] = iRow
                a_matrix.value_[nnz] = value
                nnz = nnz + 1
                if compute_implied_bounds then
                    local row_lower_bnd = value > 0 and lp_.col_lower_[num_col] or lp_.col_upper_[num_col]
                    local row_upper_bnd = value > 0 and lp_.col_upper_[num_col] or lp_.col_lower_[num_col]
                    if math_abs(row_lower_bnd) == kHighsInf then
                        implied_row_lower[iRow] = HighsCDouble.new(-kHighsInf)
                    elseif implied_row_lower[iRow]:double() > -kHighsInf then
                        implied_row_lower[iRow]:add(HighsCDouble.new(value) * row_lower_bnd)
                    end
                    if math_abs(row_upper_bnd) == kHighsInf then
                        implied_row_upper[iRow] = HighsCDouble.new(kHighsInf)
                    elseif implied_row_upper[iRow]:double() < kHighsInf then
                        implied_row_upper[iRow]:add(HighsCDouble.new(value) * row_upper_bnd)
                    end
                end
            end
            a_matrix.start_[num_col] = new_col_start
            num_col = num_col + 1
        end
    end
    a_matrix.start_[num_col] = nnz
    local num_removed_cols = num_empty_col + num_fixed_col
    H.vecResize(lp_.col_cost_, num_col)
    H.vecResize(lp_.col_lower_, num_col)
    H.vecResize(lp_.col_upper_, num_col)
    H.vecResize(lp_.integrality_, num_col)
    if have_col_names then H.vecResize(lp_.col_names_, num_col, "") end
    lp_.num_col_ = num_col
    a_matrix.num_col_ = num_col
    H.vecResize(a_matrix.start_, num_col + 1)
    H.vecResize(a_matrix.index_, nnz)
    H.vecResize(a_matrix.value_, nnz)
    if lp_.fme_obj_col_ >= 0 then lp_.fme_obj_col_ = newColIndex[lp_.fme_obj_col_] end
    postsolve_stack:compressColIndexMap(newColIndex)

    local function isRedundant(iRow)
        return implied_row_lower[iRow]:double() >= lp_.row_lower_[iRow] - primal_feastol_ and
            implied_row_upper[iRow]:double() <= lp_.row_upper_[iRow] + primal_feastol_
    end

    -- Row pass: count empty, singleton, and redundant rows
    for iRow = 0, lp_.num_row_ - 1 do
        if allow_rule_[H.kPresolveRuleEmptyRow] and row_count[iRow] == 0 then
            num_empty_row = num_empty_row + 1
        elseif allow_rule_[H.kPresolveRuleSingletonRow] and row_count[iRow] == 1 then
            num_singleton_row = num_singleton_row + 1
        elseif allow_rule_[H.kPresolveRuleRedundantRow] and isRedundant(iRow) then
            num_redundant_row = num_redundant_row + 1
        end
    end

    local num_removed_rows = num_empty_row + num_singleton_row + num_redundant_row
    if num_empty_row > 0 or num_singleton_row > 0 or num_redundant_row > 0 then
        local num_row = 0
        local has_singleton_row = H.vecNew(lp_.num_col_, false)
        local newRowIndex = H.vecNew(lp_.num_row_, 0)
        for iRow = 0, lp_.num_row_ - 1 do
            if iRow % 64 == 63 then H.tick() end -- (the port's yield point)
            if allow_rule_[H.kPresolveRuleEmptyRow] and row_count[iRow] == 0 then
                -- Remove empty row
                result = self:emptyRow(postsolve_stack, iRow)
                if result ~= Result.kOk then return result end
                newRowIndex[iRow] = -1
                self.num_deleted_rows_ = self.num_deleted_rows_ + 1
            elseif allow_rule_[H.kPresolveRuleSingletonRow] and row_count[iRow] == 1 then
                -- Remove singleton row
                has_singleton_row[col_of_row[iRow]] = true
                result = self:singletonRow(postsolve_stack, iRow, col_of_row[iRow], val_of_row[iRow])
                if result ~= Result.kOk then return result end
                newRowIndex[iRow] = -1
                self.num_deleted_rows_ = self.num_deleted_rows_ + 1
            elseif allow_rule_[H.kPresolveRuleRedundantRow] and isRedundant(iRow) then
                -- Remove redundant row
                postsolve_stack:redundantRow(iRow)
                newRowIndex[iRow] = -1
                self.num_deleted_rows_ = self.num_deleted_rows_ + 1
            else
                newRowIndex[iRow] = num_row
                if num_row < iRow then
                    lp_.row_lower_[num_row] = lp_.row_lower_[iRow]
                    lp_.row_upper_[num_row] = lp_.row_upper_[iRow]
                    if have_row_names then lp_.row_names_[num_row] = lp_.row_names_[iRow] end
                end
                num_row = num_row + 1
            end
        end

        if num_redundant_row == 0 then
            -- Only removing entries corresponding to singleton rows so
            -- there are few to remove and it can be done efficiently
            nnz = 0
            local from_col = 0
            -- Lambda for shifting column data and updating row indices
            local function shiftCols(to_col)
                for iCol = from_col, to_col - 1 do
                    local from_os = a_matrix.start_[iCol]
                    local col_nnz = a_matrix.start_[iCol + 1] - from_os
                    local new_col_start = nnz
                    for iEl = 0, col_nnz - 1 do
                        local iRow = a_matrix.index_[from_os + iEl]
                        local newRow = newRowIndex[iRow]
                        a_matrix.index_[nnz] = newRow
                        a_matrix.value_[nnz] = a_matrix.value_[from_os + iEl]
                        nnz = nnz + 1
                    end
                    a_matrix.start_[iCol] = new_col_start
                end
            end
            for iCol0 = 0, lp_.num_col_ - 1 do
                if has_singleton_row[iCol0] then
                    -- Column iCol0 contains a row singleton, so update the matrix
                    -- entries for the columns since the last with a row singleton
                    shiftCols(iCol0)
                    local from_os = a_matrix.start_[iCol0]
                    local col_nnz = a_matrix.start_[iCol0 + 1] - from_os
                    local new_col_start = nnz
                    for iEl = 0, col_nnz - 1 do
                        local iRow = a_matrix.index_[from_os + iEl]
                        local newRow = newRowIndex[iRow]
                        if newRow >= 0 then
                            a_matrix.index_[nnz] = newRow
                            a_matrix.value_[nnz] = a_matrix.value_[from_os + iEl]
                            nnz = nnz + 1
                        end
                    end
                    a_matrix.start_[iCol0] = new_col_start
                    from_col = iCol0 + 1
                end
            end
            -- Update the matrix entries for the columns since the last with a
            -- row singleton
            shiftCols(lp_.num_col_)
            a_matrix.start_[num_col] = nnz
        else
            -- Also removing redundant rows, so make the matrix rowwise and
            -- remove rows simply above
            nnz = 0
            local from_row = 0
            num_row = 0
            -- Lambda for shifting row data and updating row indices
            local function shiftRows(to_row)
                for iRow = from_row, to_row - 1 do
                    local new_row_start = nnz
                    for iEl = a_matrix.start_[iRow], a_matrix.start_[iRow + 1] - 1 do
                        a_matrix.index_[nnz] = a_matrix.index_[iEl]
                        a_matrix.value_[nnz] = a_matrix.value_[iEl]
                        nnz = nnz + 1
                    end
                    a_matrix.start_[num_row] = new_row_start
                    num_row = num_row + 1
                end
            end
            a_matrix:ensureRowwise()
            for iRow0 = 0, lp_.num_row_ - 1 do
                if newRowIndex[iRow0] < 0 then
                    -- Row iRow0 is removed, so update the matrix entries for the
                    -- rows since the last removed
                    shiftRows(iRow0)
                    from_row = iRow0 + 1
                end
            end
            -- Update the matrix entries for the rows since the last removed
            shiftRows(lp_.num_row_)
            a_matrix.start_[num_row] = nnz
            a_matrix.num_row_ = num_row
            a_matrix:ensureColwise()
        end
        H.vecResize(lp_.row_lower_, num_row)
        H.vecResize(lp_.row_upper_, num_row)
        if have_row_names then H.vecResize(lp_.row_names_, num_row, "") end
        lp_.num_row_ = num_row
        a_matrix.num_row_ = num_row
        H.vecResize(a_matrix.index_, nnz)
        H.vecResize(a_matrix.value_, nnz)
        postsolve_stack:compressRowIndexMap(newRowIndex)
    end
    -- Add doubleton equations, column singletons, variable locks

    local log_options = self.options_.log_options
    if num_fixed_col ~= 0 or num_empty_col ~= 0 then
        H.highsLogUser(log_options, H.HighsLogType.kInfo,
            "Initial sweep removes %d + %d = %d / %d empty + fixed columns\n",
            num_empty_col, num_fixed_col, num_removed_cols, original_num_col)
    end
    if num_empty_row ~= 0 or num_singleton_row ~= 0 or num_redundant_row ~= 0 then
        H.highsLogUser(log_options, H.HighsLogType.kInfo,
            "Initial sweep identifies %d + %d + %d = %d / %d empty + singleton + redundant rows\n",
            num_empty_row, num_singleton_row, num_redundant_row, num_removed_rows, original_num_row)
    end

    return Result.kOk
end
