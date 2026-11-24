-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsMatrixUtils.cpp and HighsMatrixUtils.h, HiGHS 1.16.0. MIT licence.
--
-- Class-independent utilities for HiGHS: free functions, fields of H.
--
-- assessMatrix has two overloads, told apart by their sixth argument:
--   assessMatrix(log_options, class_name, matrix_name, vec_dim, num_vec, matrix_start, matrix_index,
--                matrix_value, small_matrix_value, large_matrix_value, sum_duplicates, col_names, row_names)
--   assessMatrix(log_options, class_name, matrix_name, vec_dim, num_vec, partitioned, matrix_start,
--                matrix_p_end, matrix_index, matrix_value, small_matrix_value, large_matrix_value,
--                sum_duplicates, col_names, row_names)
-- log_options is not used (there is no output); col_names and row_names only
-- serve the messages and are not used either.
--
-- The C++ finds duplicate indices with a HighsHashTable<HighsInt> or a
-- std::unordered_map: both are a plain Lua table here (only membership and
-- the stored position are used, never the order).
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local vecResize = H.vecResize
local math_abs = math.abs

function H.legalMatrixDimensions(log_options, class_name, matrix_name, num_vec, partitioned, start, p_end, index,
                                 value)
    local ok = true
    -- Assess main dimensions
    local legal_num_vec = num_vec >= 0
    ok = legal_num_vec and ok
    local legal_start_size = start.n >= num_vec + 1
    ok = legal_start_size and ok
    if partitioned then ok = p_end.n >= num_vec and ok end
    -- Possibly check the sizes of the index and value vectors. Can only
    -- do this with the number of nonzeros, and this is only known if
    -- the start vector has a legal size. Setting num_nz = 0 otherwise
    -- means that all tests pass, as they just check that the sizes of
    -- the index and value vectors are non-negative.
    local num_nz = legal_start_size and start[num_vec] or 0
    if num_nz >= 0 then
        local legal_index_size = index.n >= num_nz
        ok = legal_index_size and ok
        local legal_value_size = value.n >= num_nz
        ok = legal_value_size and ok
    else
        ok = false
    end
    return ok
end

function H.assessMatrix(log_options, class_name, matrix_name, vec_dim, num_vec, partitioned, matrix_start,
                        matrix_p_end, matrix_index, matrix_value, small_matrix_value, large_matrix_value,
                        sum_duplicates, col_names, row_names)
    if type(partitioned) ~= "boolean" then
        -- Entry point for HighsHessian: no partitioned and no matrix_p_end argument
        return H.assessMatrix(log_options, class_name, matrix_name, vec_dim, num_vec, false, partitioned, H.vec(),
            matrix_start, matrix_p_end, matrix_index, matrix_value, small_matrix_value, large_matrix_value,
            sum_duplicates)
    end
    -- Mechanism for summing duplicates and stripping out small values
    -- isn't coded for partitioned row-wise matrix, but it is generated
    -- internally from a constraint matrix, so shouldn't have duplicates
    -- (and they aren't summed in constraint matrices) and any small
    -- values it inherits (from presolve) are respected
    if not H.legalMatrixDimensions(log_options, class_name, matrix_name, num_vec, partitioned, matrix_start,
            matrix_p_end, matrix_index, matrix_value) then
        return HighsStatus.kError
    end

    if (vec_dim == 0 or num_vec == 0) and matrix_start.n > 1 and matrix_index.n > 0 and matrix_value.n > 0 then
        -- Most likely that vec_dim and/or num_vec have not been set so,
        -- rather than trimming matrix_start_, matrix_.index_ and
        -- matrix_.value_ to correspond to an empty matrix, log an error
        -- and return
        return HighsStatus.kError
    end

    local error_found = false
    local warning_found = false

    local num_nz = matrix_start[num_vec]
    -- Assess the starts
    --
    -- Check whether the first start is zero
    if matrix_start[0] ~= 0 then return HighsStatus.kError end
    -- Set up previous_start for a fictitious previous empty packed vector
    local previous_start = matrix_start[0]
    -- Set up this_start to be the first start in case num_vec = 0
    local this_start = matrix_start[0]
    local this_p_end = 0
    for ix = 0, num_vec - 1 do
        this_start = matrix_start[ix]
        local this_start_too_small = this_start < previous_start
        if this_start_too_small then return HighsStatus.kError end
        if partitioned then
            this_p_end = matrix_p_end[ix]
            local this_p_end_too_small = this_p_end < this_start
            if this_p_end_too_small then return HighsStatus.kError end
        end
        previous_start = this_start
    end
    local this_start_too_big = this_start > num_nz
    if this_start_too_big then return HighsStatus.kError end
    if partitioned then
        local this_p_end_too_big = this_p_end > num_nz
        if this_p_end_too_big then return HighsStatus.kError end
    end
    -- Assess the indices and values
    -- Count the number of acceptable indices/values
    local new_num_nz = 0
    local num_small_value = 0
    local max_small_value = 0
    local min_small_value = H.kHighsInf
    local num_large_value = 0
    local max_large_value = 0
    local min_large_value = H.kHighsInf
    local num_duplicate = 0
    -- When duplicates only have to be identified (and not summed) the C++
    -- uses highs_hash, otherwise an index-key map to identify the entry number
    -- of duplicates so they can be summed: one table from index to entry here
    local index_el_map = {}

    -- Lambda to handle matrix entry magnitude
    local function okMatrixValueMagnitude(el)
        local abs_value = math_abs(matrix_value[el])
        -- A NaN: both C++ comparisons below are false and the entry is kept;
        -- decided first, as the game's Lua compares a NaN as true
        if H.isnan(abs_value) then return true end
        -- Check that the value is not too large
        if abs_value >= large_matrix_value then
            if max_large_value < abs_value then max_large_value = abs_value end
            if min_large_value > abs_value then min_large_value = abs_value end
            num_large_value = num_large_value + 1
            return false
        end
        if abs_value <= small_matrix_value then
            if max_small_value < abs_value then max_small_value = abs_value end
            if min_small_value > abs_value then min_small_value = abs_value end
            num_small_value = num_small_value + 1
            return false
        end
        return true
    end

    for ix = 0, num_vec - 1 do
        if ix % 64 == 63 then H.tick() end -- (the port's yield point)
        local from_el = matrix_start[ix]
        local to_el = matrix_start[ix + 1]
        -- Account for any index-value pairs removed so far
        matrix_start[ix] = new_num_nz
        for el = from_el, to_el - 1 do
            -- Check the index
            local component = matrix_index[el]
            -- Check that the index is non-negative
            local legal_component = component >= 0
            if not legal_component then return HighsStatus.kError end
            -- Check that the index does not exceed the vector dimension
            legal_component = component < vec_dim
            if not legal_component then return HighsStatus.kError end
            -- If not summing duplicates, can check matrix value magnitude.
            -- This is done before checking for duplicates, so that an entry
            -- that is ignored because its value is small is not identified as
            -- a duplicate, and is not recorded, whatever the order of the
            -- entries.
            if sum_duplicates or okMatrixValueMagnitude(el) then
                -- Check whether the index has already occurred.
                local previous_el = index_el_map[component]
                if previous_el ~= nil then
                    if sum_duplicates then
                        num_duplicate = num_duplicate + 1
                        -- Sum the duplicate entry, making sure that it's been
                        -- assigned
                        matrix_value[previous_el] = matrix_value[previous_el] + matrix_value[el]
                    else
                        return HighsStatus.kError
                    end
                else
                    -- Not a duplicate, so record the index and shift the index and
                    -- value of the OK entry to the new position in the index and value
                    -- vectors, and increment the new number of nonzeros
                    index_el_map[component] = new_num_nz
                    matrix_index[new_num_nz] = matrix_index[el]
                    matrix_value[new_num_nz] = matrix_value[el]
                    new_num_nz = new_num_nz + 1
                end
            end
        end
        if sum_duplicates then
            -- Now that any duplicates have been summed, can check matrix
            -- value magnitude
            from_el = matrix_start[ix]
            to_el = new_num_nz
            -- Reset new_num_nz
            new_num_nz = matrix_start[ix]
            for el = from_el, to_el - 1 do
                if okMatrixValueMagnitude(el) then
                    -- Shift the index and value of the OK entry to the new
                    -- position in the index and value vectors, and increment
                    -- the new number of nonzeros
                    matrix_index[new_num_nz] = matrix_index[el]
                    matrix_value[new_num_nz] = matrix_value[el]
                    new_num_nz = new_num_nz + 1
                end
            end
        end

        index_el_map = {}
    end -- Loop 0; num_vec
    if num_large_value ~= 0 then error_found = true end
    if max_small_value > 0 then
        -- If the small values are explicit zeros, then no model
        -- information is lost if they are ignored, so only report and
        -- return a warning if small nonzeros are ignored
        warning_found = true
    end
    if partitioned and num_nz > new_num_nz then
        -- No entries must be lost from partitioned matrices
        error_found = true
    end

    if num_nz < new_num_nz then
        -- No entries must be gained!
        error_found = true
    end
    matrix_start[num_vec] = new_num_nz

    -- The start, index and value vectors may be larger than necessary,
    -- even if no entries have been removed from the matrix, so trim
    -- them to prevent a bug in presolve.
    local trimmed = 0

    -- For start, warn about any trimming
    trimmed = matrix_start.n - num_vec - 1
    if trimmed ~= 0 then
        vecResize(matrix_start, num_vec + 1)
        warning_found = true
    end
    -- For index and value, warn about trimming to num_nz, but not
    -- trimming to new_num_nz, since this is logged otherwise
    trimmed = matrix_index.n - num_nz
    if trimmed ~= 0 then warning_found = true end
    vecResize(matrix_index, new_num_nz)

    trimmed = matrix_value.n - num_nz
    if trimmed ~= 0 then warning_found = true end
    vecResize(matrix_value, new_num_nz)

    local return_status = HighsStatus.kOk
    if error_found then
        return_status = HighsStatus.kError
    elseif warning_found then
        return_status = HighsStatus.kWarning
    end
    return return_status
end

function H.trimMatrixDimensions(log_options, class_name, matrix_name, num_vec, partitioned, start, p_end, index, value)
    local trimmed = 0
    local status = HighsStatus.kOk

    trimmed = start.n - num_vec - 1
    if trimmed ~= 0 then
        vecResize(start, num_vec + 1)
        status = HighsStatus.kWarning
    end

    local num_nz = start[num_vec]

    if partitioned then
        trimmed = p_end.n - num_vec
        if trimmed ~= 0 then
            vecResize(p_end, num_vec)
            status = HighsStatus.kWarning
        end
    end

    trimmed = index.n - num_nz
    if trimmed ~= 0 then
        vecResize(index, num_nz)
        status = HighsStatus.kWarning
    end

    trimmed = value.n - num_nz
    if trimmed ~= 0 then
        vecResize(value, num_nz)
        status = HighsStatus.kWarning
    end

    return status
end
