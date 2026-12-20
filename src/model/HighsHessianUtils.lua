-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/model/HighsHessianUtils.cpp and HighsHessianUtils.h, HiGHS 1.16.0. MIT licence.
--
-- Free functions, fields of H. Vectors are changed in place, as in C++.
-- col_names (a `const std::string*` used only in messages) is not used.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HessianFormat = H.HessianFormat
local ObjSense = H.ObjSense
local HighsSparseMatrix = H.HighsSparseMatrix
local kHighsInf = H.kHighsInf
local kSquareHessianAsymmetryTolerance = H.kSquareHessianAsymmetryTolerance
local interpretCallStatus = H.interpretCallStatus
local vec, vecNew, vecResize, vecAssign, vecPush = H.vec, H.vecNew, H.vecResize, H.vecAssign, H.vecPush
local math_abs = math.abs
local stdmin, stdmax = H.stdmin, H.stdmax

function H.assessHessian(hessian, options, col_names)
    if hessian:isOracle() then return HighsStatus.kOk end
    local log_options = options.log_options
    if not hessian:legalDimensions(log_options) then return HighsStatus.kError end

    local return_status = hessian:trimDimensions(log_options)

    -- If the Hessian has no columns there is nothing left to test
    if hessian.dim_ == 0 then
        hessian:clear()
        return return_status
    end

    -- Assess the Hessian matrix
    --
    -- The start of column 0 must be zero.
    if hessian.start_[0] ~= 0 then return HighsStatus.kError end
    -- Assess Q, summing duplicates, but deferring the assessment of
    -- values (other than those which are identically zero)
    local sum_duplicates = true
    local call_status = H.assessMatrix(log_options, "HighsHessian", hessian.name_, hessian.dim_, hessian.dim_,
        hessian.start_, hessian.index_, hessian.value_, 0, kHighsInf, sum_duplicates, col_names, col_names)
    return_status = interpretCallStatus(log_options, call_status, return_status, "assessMatrix")
    if return_status == HighsStatus.kError then return return_status end

    -- Transform the Hessian to pure column-wise lower triangle format
    call_status = H.normaliseHessian(options, hessian)
    return_status = interpretCallStatus(log_options, call_status, return_status, "normaliseHessian")
    if return_status == HighsStatus.kError then return return_status end

    -- Assess values in Q
    sum_duplicates = false
    call_status = H.assessMatrix(log_options, "HighsHessian", hessian.name_, hessian.dim_, hessian.dim_,
        hessian.start_, hessian.index_, hessian.value_, options.small_matrix_value, options.large_matrix_value,
        sum_duplicates, col_names, col_names)
    return_status = interpretCallStatus(log_options, call_status, return_status, "assessMatrix")
    if return_status == HighsStatus.kError then return return_status end

    local hessian_num_nz = hessian:numNz()
    -- If the Hessian has nonzeros, complete its diagonal with explicit
    -- zeros if necessary
    if hessian_num_nz ~= 0 then
        H.completeHessianDiagonal(options, hessian)
        hessian_num_nz = hessian:numNz()
    end
    -- If entries have been removed from the matrix, resize the index
    -- and value vectors
    if hessian.index_.n > hessian_num_nz then vecResize(hessian.index_, hessian_num_nz) end
    if hessian.value_.n > hessian_num_nz then vecResize(hessian.value_, hessian_num_nz) end

    return return_status
end

function H.completeHessianDiagonal(options, hessian)
    -- Count the number of missing diagonal entries
    local num_missing_diagonal_entries = 0
    local dim = hessian.dim_
    local num_nz = hessian:numNz()
    local start_, index_, value_ = hessian.start_, hessian.index_, hessian.value_
    for iCol = 0, dim - 1 do
        local iEl = start_[iCol]
        if iEl < num_nz then
            if index_[iEl] ~= iCol then num_missing_diagonal_entries = num_missing_diagonal_entries + 1 end
        else
            num_missing_diagonal_entries = num_missing_diagonal_entries + 1
        end
    end
    if num_missing_diagonal_entries == 0 then return end
    -- There are missing diagonal entries to be inserted as explicit zeros
    local new_num_nz = hessian:numNz() + num_missing_diagonal_entries
    local to_iEl = new_num_nz
    vecResize(index_, new_num_nz)
    vecResize(value_, new_num_nz)
    local next_start = hessian:numNz()
    start_[dim] = to_iEl
    local num_missing_diagonal_entries_added = 0
    for iCol = dim - 1, 0, -1 do
        -- Shift the entries that are sure to be off-diagonal
        for iEl = next_start - 1, start_[iCol] + 1, -1 do
            to_iEl = to_iEl - 1
            index_[to_iEl] = index_[iEl]
            value_[to_iEl] = value_[iEl]
        end
        -- Now consider any first entry. If there is none, or if it's not
        -- the diagonal, then there is no diagonal entry for this column
        local no_diagonal_entry
        if start_[iCol] < next_start then
            local iEl = start_[iCol]
            -- Copy the first entry
            to_iEl = to_iEl - 1
            index_[to_iEl] = index_[iEl]
            value_[to_iEl] = value_[iEl]
            -- If the first entry isn't the diagonal, then there is no
            -- diagonal entry for this column
            no_diagonal_entry = index_[iEl] ~= iCol
        else
            no_diagonal_entry = true
        end
        if no_diagonal_entry then
            -- There is no diagonal entry, so have insert an explicit zero
            to_iEl = to_iEl - 1
            index_[to_iEl] = iCol
            value_[to_iEl] = 0
            num_missing_diagonal_entries_added = num_missing_diagonal_entries_added + 1
        end
        next_start = start_[iCol]
        start_[iCol] = to_iEl
    end
end

function H.okHessianDiagonal(options, hessian, sense)
    if sense == nil then sense = ObjSense.kMinimize end
    local min_diagonal_value = kHighsInf
    local max_diagonal_value = -kHighsInf
    local dim = hessian:isOracle() and hessian.oracle_.dim_ or hessian.dim_
    local sense_sign = sense
    local num_illegal_diagonal_value = 0
    for iCol = 0, dim - 1 do
        local diagonal_value = sense_sign * hessian:diag(iCol)
        min_diagonal_value = stdmin(diagonal_value, min_diagonal_value)
        max_diagonal_value = stdmax(diagonal_value, max_diagonal_value)
        -- Diagonal entries signed by sense must be non-negative
        if diagonal_value < 0 then num_illegal_diagonal_value = num_illegal_diagonal_value + 1 end
    end

    local certainly_not_positive_semidefinite = num_illegal_diagonal_value > 0
    return not certainly_not_positive_semidefinite
end

function H.extractTriangularHessian(options, hessian)
    if hessian:isOracle() then return HighsStatus.kError end
    -- Viewing the Hessian column-wise, remove any entries in the strict
    -- upper triangle
    local return_status = HighsStatus.kOk
    local dim = hessian.dim_
    local start_, index_, value_ = hessian.start_, hessian.index_, hessian.value_
    local nnz = 0
    for iCol = 0, dim - 1 do
        local nnz0 = nnz
        for iEl = start_[iCol], start_[iCol + 1] - 1 do
            local iRow = index_[iEl]
            if iRow >= iCol then
                index_[nnz] = iRow
                value_[nnz] = value_[iEl]
                if iRow == iCol and nnz > nnz0 then
                    -- Diagonal entry is not first in column so swap it in
                    index_[nnz] = index_[nnz0]
                    value_[nnz] = value_[nnz0]
                    index_[nnz0] = iRow
                    value_[nnz0] = value_[iEl]
                end
                nnz = nnz + 1
            end
        end
        start_[iCol] = nnz0
    end
    local num_ignored_nz = start_[dim] - nnz
    if num_ignored_nz ~= 0 then
        if hessian.format_ == HessianFormat.kTriangular then return_status = HighsStatus.kWarning end
        start_[dim] = nnz
    end
    hessian.format_ = HessianFormat.kTriangular
    return return_status
end

function H.triangularToSquareHessian(hessian, start, index, value)
    if hessian:isOracle() then return end
    local dim = hessian.dim_
    if dim <= 0 then
        vecAssign(start, 1, 0)
        return
    end
    -- Cannot use the following, since it puts the diagonal entry first
    -- in each column and, strangely, the active set QP solver seems to
    -- need the entries column-by-column in row order
    --
    --   HighsHessian square_hessian = hessian.toSquare();
    local hessian_start, hessian_index, hessian_value = hessian.start_, hessian.index_, hessian.value_
    local nnz = hessian_start[dim]
    local square_nnz = nnz + (nnz - dim)
    vecResize(start, dim + 1)
    vecResize(index, square_nnz)
    vecResize(value, square_nnz)
    local length = vecNew(dim, 0)
    for iCol = 0, dim - 1 do
        length[iCol] = length[iCol] + 1
        for iEl = hessian_start[iCol] + 1, hessian_start[iCol + 1] - 1 do
            local iRow = hessian_index[iEl]
            length[iRow] = length[iRow] + 1
            length[iCol] = length[iCol] + 1
        end
    end
    start[0] = 0
    for iCol = 0, dim - 1 do start[iCol + 1] = start[iCol] + length[iCol] end
    for iCol = 0, dim - 1 do
        local iEl = hessian_start[iCol]
        local iRow = hessian_index[iEl]
        local toEl = start[iCol]
        index[toEl] = iRow
        value[toEl] = hessian_value[iEl]
        start[iCol] = start[iCol] + 1
        for iEl = hessian_start[iCol] + 1, hessian_start[iCol + 1] - 1 do
            local iRow = hessian_index[iEl]
            local toEl = start[iRow]
            index[toEl] = iCol
            value[toEl] = hessian_value[iEl]
            start[iRow] = start[iRow] + 1
            toEl = start[iCol]
            index[toEl] = iRow
            value[toEl] = hessian_value[iEl]
            start[iCol] = start[iCol] + 1
        end
    end
    start[0] = 0
    for iCol = 0, dim - 1 do start[iCol + 1] = start[iCol] + length[iCol] end
end

function H.normaliseHessian(options, hessian)
    if hessian:isOracle() then return HighsStatus.kError end
    local dim = hessian.dim_
    local triangular = hessian.format_ == HessianFormat.kTriangular
    local square = not triangular

    local upper = HighsSparseMatrix.new()
    local upper_length = vecNew(dim, 0)
    local num_upper_nz = 0
    local num_lower_nz = 0
    for iCol = 0, dim - 1 do
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            local iRow = hessian.index_[iEl]
            if iRow < iCol then
                upper_length[iRow] = upper_length[iRow] + 1
                num_upper_nz = num_upper_nz + 1
            elseif iRow > iCol then
                num_lower_nz = num_lower_nz + 1
            end
        end
    end
    if triangular and num_upper_nz == 0 then return HighsStatus.kOk end
    -- If square, do quick check for asymmetry
    if square and num_upper_nz ~= num_lower_nz then return HighsStatus.kError end
    if num_upper_nz > 0 then
        -- Form the HighsSparseMatrix of strict upper triangular entries
        num_lower_nz = 0
        -- Define the upper starts, and use upper_length to store the
        -- element number for the next nonzero in each row
        for iRow = 0, dim - 1 do
            vecPush(upper.start_, upper.start_[iRow] + upper_length[iRow])
            upper_length[iRow] = upper.start_[iRow]
        end
        vecResize(upper.index_, num_upper_nz)
        vecResize(upper.value_, num_upper_nz)
        for iCol = 0, dim - 1 do
            -- Loop through the Hessian column, moving its upper triangular
            -- nonzeros to upper, so have to shift the lower nonzeros
            local from_el = hessian.start_[iCol]
            -- Define the new start for this lower column
            hessian.start_[iCol] = num_lower_nz
            for iEl = from_el, hessian.start_[iCol + 1] - 1 do
                local iRow = hessian.index_[iEl]
                if iRow < iCol then
                    -- Store the nonzero in the upper row
                    upper.index_[upper_length[iRow]] = iCol
                    upper.value_[upper_length[iRow]] = hessian.value_[iEl]
                    upper_length[iRow] = upper_length[iRow] + 1
                else
                    -- Shift the nonzero in the lower column
                    hessian.index_[num_lower_nz] = iRow
                    hessian.value_[num_lower_nz] = hessian.value_[iEl]
                    num_lower_nz = num_lower_nz + 1
                end
            end
        end
        hessian.start_[dim] = num_lower_nz
    else
        vecResize(upper.start_, dim + 1, 0)
    end
    -- Have to work from a copy of the Hessian if it is triangular and
    -- there are upper triangular entries to insert
    local hessian_copy
    if triangular then hessian_copy = hessian:copy() end
    local from_hessian = triangular and hessian_copy or hessian
    -- Determine the lower (upper) off-diagonal entries in each column
    -- (row) of the Hessian
    local lower_on_below_diagonal = vecNew(dim, 0)
    local upper_off_diagonal = vecNew(dim, 0)
    -- Should be no duplicates
    local debug_num_duplicate = 0
    local num_summation = 0
    local num_upper_triangle = 0
    local num_hessian_el = 0
    local num_illegal_asymmetry = 0
    local min_illegal_asymmetry = kHighsInf
    local max_illegal_asymmetry = 0
    local num_ok_asymmetry = 0
    local min_ok_asymmetry = kHighsInf
    local max_ok_asymmetry = 0
    for iCol = 0, dim - 1 do
        for iEl = from_hessian.start_[iCol], from_hessian.start_[iCol + 1] - 1 do
            local iRow = from_hessian.index_[iEl]
            if lower_on_below_diagonal[iRow] ~= 0 then debug_num_duplicate = debug_num_duplicate + 1 end
            lower_on_below_diagonal[iRow] = from_hessian.value_[iEl]
        end
        -- Now look at the corresponding row of the upper triangular
        -- matrix - deliberately referring to it as iCol and picking out
        -- its indices as iRow
        for iEl = upper.start_[iCol], upper.start_[iCol + 1] - 1 do
            local iRow = upper.index_[iEl]
            if upper_off_diagonal[iRow] ~= 0 then debug_num_duplicate = debug_num_duplicate + 1 end
            upper_off_diagonal[iRow] = upper.value_[iEl]
            if square then
                -- When square, ensure that the upper triangular value matches
                -- the corresponding lower triangular value to within the
                -- toleranace used by JuMP
                local asymmetry = math_abs(upper_off_diagonal[iRow] - lower_on_below_diagonal[iRow])
                if asymmetry > kSquareHessianAsymmetryTolerance then
                    num_illegal_asymmetry = num_illegal_asymmetry + 1
                    min_illegal_asymmetry = stdmin(asymmetry, min_illegal_asymmetry)
                    max_illegal_asymmetry = stdmax(asymmetry, max_illegal_asymmetry)
                elseif asymmetry ~= 0 then
                    num_ok_asymmetry = num_ok_asymmetry + 1
                    min_ok_asymmetry = stdmin(asymmetry, min_ok_asymmetry)
                    max_ok_asymmetry = stdmax(asymmetry, max_ok_asymmetry)
                    local average = (upper_off_diagonal[iRow] + lower_on_below_diagonal[iRow]) * 0.5
                    upper_off_diagonal[iRow] = average
                    lower_on_below_diagonal[iRow] = average
                end
                -- Don't zero the upper off diagonal entry, so that it's
                -- possible to check that nonzeros in the lower off diagonal
                -- match the upper off diagonal entry
            else
                -- When triangular, add the upper triangular value to the
                -- lower triangular value, and zero the upper triangular value
                -- so that it doesn't generate a duplicate
                num_upper_triangle = num_upper_triangle + 1
                if lower_on_below_diagonal[iRow] ~= 0 then num_summation = num_summation + 1 end
                lower_on_below_diagonal[iRow] = lower_on_below_diagonal[iRow] + upper_off_diagonal[iRow]
                upper_off_diagonal[iRow] = 0
            end
        end
        -- Now gather the nonzeros, zeroing lower_on_below_diagonal and
        -- upper_off_diagonal
        local from_el = from_hessian.start_[iCol]
        hessian.start_[iCol] = num_hessian_el
        -- Assign any nonzero diagonal entry
        local iRow = iCol
        if lower_on_below_diagonal[iRow] ~= 0 then
            hessian.index_[num_hessian_el] = iRow
            hessian.value_[num_hessian_el] = lower_on_below_diagonal[iRow]
            num_hessian_el = num_hessian_el + 1
            lower_on_below_diagonal[iRow] = 0
        end
        -- Assign nonzeros below the diagonal
        for iEl = from_el, from_hessian.start_[iCol + 1] - 1 do
            local iRow = from_hessian.index_[iEl]
            if lower_on_below_diagonal[iRow] ~= 0 then
                hessian.index_[num_hessian_el] = iRow
                hessian.value_[num_hessian_el] = lower_on_below_diagonal[iRow]
                num_hessian_el = num_hessian_el + 1
                lower_on_below_diagonal[iRow] = 0
            end
        end
        -- Assign nonzeros above the diagonal
        for iEl = upper.start_[iCol], upper.start_[iCol + 1] - 1 do
            local iRow = upper.index_[iEl]
            -- Look for nonzeros in lower_on_below_diagonal created by
            -- adding an entry that was in the upper triangle and added in
            if lower_on_below_diagonal[iRow] ~= 0 then
                hessian.index_[num_hessian_el] = iRow
                hessian.value_[num_hessian_el] = lower_on_below_diagonal[iRow]
                num_hessian_el = num_hessian_el + 1
                lower_on_below_diagonal[iRow] = 0
            end
            -- Any upper entry retained for checking symmetry for square
            -- Hessians needs to be zeroed
            upper_off_diagonal[iRow] = 0
        end
    end -- Loop iCol = 0; iCol < dim; iCol++
    hessian.start_[dim] = num_hessian_el
    hessian.format_ = HessianFormat.kTriangular
    vecResize(hessian.index_, num_hessian_el)
    vecResize(hessian.value_, num_hessian_el)
    local warning_found = false
    local error_found = false
    if num_illegal_asymmetry ~= 0 then error_found = true end
    if num_upper_triangle ~= 0 then warning_found = true end
    local return_status = HighsStatus.kOk
    if error_found then
        return_status = HighsStatus.kError
    elseif warning_found then
        return_status = HighsStatus.kWarning
    end
    return return_status
end

function H.completeHessian(full_dim, hessian)
    if hessian:isOracle() then return end
    -- Ensure that any non-zero Hessian of dimension less than the
    -- number of columns in the model is completed with explicit zero
    -- diagonal entries
    if hessian.dim_ == full_dim then return end
    local nnz = hessian:numNz()
    hessian:exactResize()
    for iCol = hessian.dim_, full_dim - 1 do
        vecPush(hessian.index_, iCol)
        vecPush(hessian.value_, 0)
        nnz = nnz + 1
        vecPush(hessian.start_, nnz)
    end
    hessian.dim_ = full_dim
end

-- (start, index and value are zero-based tables)
function H.reportHessian(log_options, dim, num_nz, start, index, value)
    if dim <= 0 then return end
    local highsLogUser, kInfo = H.highsLogUser, H.HighsLogType.kInfo
    highsLogUser(log_options, kInfo, "Hessian Index              Value\n")
    for col = 0, dim - 1 do
        highsLogUser(log_options, kInfo, "    %8d Start   %10d\n", col, start[col])
        local to_el = (col < dim - 1 and start[col + 1] or num_nz)
        for el = start[col], to_el - 1 do
            highsLogUser(log_options, kInfo, "          %8d %12g\n", index[el], value[el])
        end
    end
    highsLogUser(log_options, kInfo, "             Start   %10d\n", num_nz)
end

function H.userScaleHessian(hessian, data, apply)
    if apply == nil then apply = true end
    if hessian:isOracle() then return end
    data.num_infinite_hessian_values = 0
    if hessian.dim_ == 0 then return end
    local user_objective_scale = data.user_objective_scale
    local user_bound_scale = data.user_bound_scale
    if user_objective_scale == 0 and user_bound_scale == 0 then return end
    -- If variable bounds are scaled by bound_scale_value, then linear
    -- term in objective is scaled by bound_scale_value, but Hessian
    -- term is scaled by bound_scale_value**2, so have to scale down the
    -- Hessian values so linear and Hessian terms are both scaled by the
    -- same constant value
    local objective_scale_value = 2 ^ user_objective_scale
    local bound_scale_value = 2 ^ (-user_bound_scale)
    for iEl = 0, hessian.start_[hessian.dim_] - 1 do
        local value = hessian.value_[iEl] * objective_scale_value * bound_scale_value
        if math_abs(value) > data.infinite_cost then
            data.num_infinite_hessian_values = data.num_infinite_hessian_values + 1
        end
        if apply then hessian.value_[iEl] = value end
    end
end
