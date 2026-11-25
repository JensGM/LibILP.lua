-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsLpUtils.cpp and HighsLpUtils.h, HiGHS 1.16.0. MIT licence.
--
-- Class-independent utilities for HiGHS: free functions, fields of H. Also
-- holds, as HighsLpUtils.cpp does, the methods of HighsUserScaleData (the
-- struct is declared in lp_data/HStruct.lua).
--
-- Calling conventions of this file (a C++ reference to a scalar is returned,
-- after the declared return value and in the order of the parameters; a
-- vector or a struct is changed in place; a raw pointer that C++ fills is a
-- zero-based table filled in place, nil where C++ allows nullptr):
--
--   status, has_infinite_cost = assessCosts(options, ml_col_os, index_collection, cost, has_infinite_cost,
--                                           infinite_cost)
--   assessBounds(options, type, ml_ix_os, index_collection, lower, upper, infinite_bound, integrality, names)
--       integrality (a vector of HighsVarType) and names may be nil
--   status, made_semi_variable_mods = assessSemiVariables(lp, options)
--   made_semi_variable_mods = relaxSemiVariables(lp)
--   userScaleLp(lp, data, log_options)     the overload that returns a HighsStatus (log_options a table)
--   userScaleLp(lp, data [, apply])        the overload that returns nothing (apply a boolean, true if left out)
--   offset = userScaleCosts(integrality, offset, cost, data, apply)       (double& offset is returned)
--   status, index = getIndexFromName(log_options, from_method, is_column, name, name_hash, names)
--   val = getLpMatrixCoefficient(lp, row, col)                            (double* val is returned)
--   status, valid, integral, feasible = assessLpPrimalSolution(message, options, lp, solution)
--   col_infeasibility, integer_infeasibility =
--       assessColPrimalSolution(assess_as_mip, options, primal, lower, upper, type)
--   calculateRowValuesQuad(lp, col_value, row_value [, report_row])       told apart by the third argument:
--   calculateRowValuesQuad(lp, solution [, report_row])                   a vector, or nothing or a number
--   num_sub_vector, sub_matrix_num_nz = getSubVectors(index_collection, data_dim, data0, data1, data2, matrix,
--       sub_vector_data0, sub_vector_data1, sub_vector_data2, sub_matrix_start, sub_matrix_index,
--       sub_matrix_value), and the same for getSubVectorsTranspose
--   highsVarTypeToString(type)             a HighsVarType or its number (the two overloads)
--   error, message = data:scaleError()     bool scaleError(std::string& message) const
--   warning, message = data:scaleWarning()
--
-- Files. A `FILE*` is anything with write, as io/HighsIO.lua describes. A file
-- that C++ reads through a std::ifstream is read through H.readFile(filename),
-- and the stream on its text is made by H.istringstream(text) (see "Reading"
-- in this file: it behaves as the C++ stream does for what is used here):
--   readBasisFile(log_options, lp, basis, filename)
--   readBasisStream(log_options, lp, basis, in_file)      in_file: such a stream, or the text itself
--   readSolutionFile(filename, options, lp, basis, solution, style)
-- The helpers of readSolutionFile take such a stream. Their std::string& and
-- number& parameters are passed in (where they are read or may be left as
-- they are) and returned after the bool:
--   ok = readSolutionFileIgnoreLineOk(in_file)
--   ok, keyword = readSolutionFileKeywordLineOk(keyword, in_file)
--   ok, hash, keyword, value_string, value = readSolutionFileHashKeywordIntLineOk(value, in_file)
--   ok, hash, keyword, value_string, value, qualifier_string =
--       readSolutionFileColumnHeaderLineOk(value, column_section_line_ss)
--   ok, id, value, index = readSolutionFileColumnLineOk(id, value, index, column_section_line_ss)
--   ok, id = readSolutionFileIdIgnoreLineOk(id, in_file)
--   ok, id, value = readSolutionFileIdDoubleLineOk(id, value, in_file)
-- One difference from HiGHS: where "# Columns" or "# Rows" is followed by
-- something std::stoi cannot read (it throws there, and nothing catches it),
-- the line is not OK and the file is rejected with an error status.
--
-- The functions that only write a report (reportLp and its parts,
-- reportMatrix, analyseLp) do nothing: the port has no output.
-- reportPresolveReductions logs its line through highsLogUser, as in HiGHS.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsVarType = H.HighsVarType
local HighsBasisStatus = H.HighsBasisStatus
local HighsIndexCollection = H.HighsIndexCollection
local HighsCDouble = H.HighsCDouble
local HighsSparseMatrix = H.HighsSparseMatrix
local MatrixFormat = H.MatrixFormat
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf
local kMaxSemiVariableUpper = H.kMaxSemiVariableUpper
local interpretCallStatus = H.interpretCallStatus
local highs_isInfinity = H.highs_isInfinity
local limits = H.limits
local vec, vecNew, vecResize, vecAssign, vecPush, vecClear, vecCopy = H.vec, H.vecNew, H.vecResize, H.vecAssign,
    H.vecPush, H.vecClear, H.vecCopy
local math_abs, math_max, math_floor, math_sqrt, math_log, math_huge = math.abs, math.max,
    math.floor, math.sqrt, math.log, math.huge
local stdmax, stdmin = H.stdmax, H.stdmin
local type, tonumber, string_format = type, tonumber, string.format

H.kMaxLineLength = 80

-- `!index_collection.mask_[ix]`: a mask entry is an integer in C++ (non-zero is true); booleans are
-- accepted too, as in util/HighsUtils.lua
local function maskOff(m) return not (m and m ~= 0) end

function H.assessLp(lp, options)
    local log_options = options.log_options

    if not lp:legalDimensions("assessLp", log_options) then return HighsStatus.kError end

    local return_status = lp:trimDimensions(log_options)
    local call_status = HighsStatus.kOk

    if lp.num_col_ ~= 0 then
        -- Assess the LP column costs
        local index_collection = HighsIndexCollection.new()
        index_collection.dimension_ = lp.num_col_
        index_collection.is_interval_ = true
        index_collection.from_ = 0
        index_collection.to_ = lp.num_col_ - 1
        call_status, lp.has_infinite_cost_ = H.assessCosts(options, 0, index_collection, lp.col_cost_,
            lp.has_infinite_cost_, options.infinite_cost)
        return_status = interpretCallStatus(log_options, call_status, return_status, "assessCosts")
        if return_status == HighsStatus.kError then return return_status end
        -- Assess the LP column bounds
        call_status = H.assessBounds(options, "Col", 0, index_collection, lp.col_lower_, lp.col_upper_,
            options.infinite_bound, lp:isMip() and lp.integrality_ or nil, lp.col_names_)
        return_status = interpretCallStatus(log_options, call_status, return_status, "assessBounds")
        if return_status == HighsStatus.kError then return return_status end
    end
    if lp.num_row_ ~= 0 then
        -- Assess the LP row bounds
        local index_collection = HighsIndexCollection.new()
        index_collection.dimension_ = lp.num_row_
        index_collection.is_interval_ = true
        index_collection.from_ = 0
        index_collection.to_ = lp.num_row_ - 1
        call_status = H.assessBounds(options, "Row", 0, index_collection, lp.row_lower_, lp.row_upper_,
            options.infinite_bound, nil, lp.row_names_)
        return_status = interpretCallStatus(log_options, call_status, return_status, "assessBounds")
        if return_status == HighsStatus.kError then return return_status end
    end
    -- If the LP has no columns the matrix must be empty and there is
    -- nothing left to test
    if lp.num_col_ == 0 then return return_status end

    -- From here, any LP has lp.num_col_ > 0 and lp.a_matrix_.start_[lp.num_col_]
    -- exists (as the number of nonzeros)

    -- Assess the LP matrix - even if there are no rows!
    local sum_duplicates = false
    call_status = lp.a_matrix_:assess(log_options, options.small_matrix_value, options.large_matrix_value,
        sum_duplicates, lp.col_names_, lp.row_names_)
    return_status = interpretCallStatus(log_options, call_status, return_status, "assessMatrix")
    if return_status == HighsStatus.kError then return return_status end
    -- Matrix should have been trimmed in lp.a_matrix_.assess

    return return_status
end

-- HighsStatus assessCosts(..., bool& has_infinite_cost, const double infinite_cost):
-- returns status, has_infinite_cost
function H.assessCosts(options, ml_col_os, index_collection, cost, has_infinite_cost, infinite_cost)
    local return_status = HighsStatus.kOk
    local from_k, to_k = limits(index_collection)
    if from_k > to_k then return return_status, has_infinite_cost end

    return_status = HighsStatus.kOk
    -- Work through the data to be assessed.
    --
    -- Loop is k \in [from_k...to_k) covering the entries in the
    -- interval, set or mask to be considered.
    --
    -- For an interval or mask, these values of k are the columns to be
    -- considered in a local sense, as well as the entries in the
    -- cost data to be assessed
    --
    -- For a set, these values of k are the indices in the set, from
    -- which the columns to be considered in a local sense are
    -- drawn. The entries in the cost data to be assessed correspond
    -- to the values of k
    --
    -- Adding the value of ml_col_os to local_col yields the value of
    -- ml_col, being the column in a global (whole-model) sense. This is
    -- necessary when assessing the costs of columns being added to a
    -- model, since they are specified using an interval
    -- [0...num_new_col) which must be offset by the current number of
    -- columns in the model.
    --
    local local_col
    local usr_col = -1
    local num_infinite_cost = 0
    for k = from_k, to_k do
        if index_collection.is_interval_ or index_collection.is_mask_ then
            local_col = k
        else
            local_col = index_collection.set_[k]
        end
        if index_collection.is_interval_ then
            usr_col = usr_col + 1
        else
            usr_col = k
        end
        if not (index_collection.is_mask_ and maskOff(index_collection.mask_[local_col])) then
            -- (a NaN cost: both C++ comparisons are false and it is left as it
            -- is; tested first, as the game's Lua compares a NaN as true)
            if H.isnan(cost[usr_col]) then
                -- left as it is
            elseif cost[usr_col] >= infinite_cost then
                num_infinite_cost = num_infinite_cost + 1
                cost[usr_col] = kHighsInf
            elseif cost[usr_col] <= -infinite_cost then
                num_infinite_cost = num_infinite_cost + 1
                cost[usr_col] = -kHighsInf
            end
        end
    end
    if num_infinite_cost > 0 then has_infinite_cost = true end
    return return_status, has_infinite_cost
end

function H.assessBounds(options, type, ml_ix_os, index_collection, lower, upper, infinite_bound, integrality, names)
    local return_status = HighsStatus.kOk
    local from_k, to_k = limits(index_collection)
    if from_k > to_k then return HighsStatus.kOk end

    return_status = HighsStatus.kOk
    local error_found = false
    local warning_found = false
    -- Work through the data to be assessed.
    --
    -- Loop is k \in [from_k...to_k) covering the entries in the
    -- interval, set or mask to be considered.
    --
    -- For an interval or mask, these values of k are the row/column
    -- indices to be considered in a local sense, as well as the entries
    -- in the lower and upper bound data to be assessed
    --
    -- For a set, these values of k are the indices in the set, from
    -- which the indices to be considered in a local sense are
    -- drawn. The entries in the lower and
    -- upper bound data to be assessed correspond to the values of
    -- k.
    --
    -- Adding the value of ml_ix_os to local_ix yields the value of
    -- ml_ix, being the index in a global (whole-model) sense. This is
    -- necessary when assessing the bounds of rows/columns being added
    -- to a model, since they are specified using an interval
    -- [0...num_new_row/col) which must be offset by the current number
    -- of rows/columns (generically indices) in the model.
    --
    local num_infinite_lower_bound = 0
    local num_infinite_upper_bound = 0
    local local_ix
    local ml_ix
    local usr_ix = -1
    for k = from_k, to_k do
        if index_collection.is_interval_ or index_collection.is_mask_ then
            local_ix = k
        else
            local_ix = index_collection.set_[k]
        end
        if index_collection.is_interval_ then
            usr_ix = usr_ix + 1
        else
            usr_ix = k
        end
        ml_ix = ml_ix_os + local_ix
        if not (index_collection.is_mask_ and maskOff(index_collection.mask_[local_ix])) then
            -- A NaN bound: every C++ comparison with it below is false, so it
            -- is left as it is and is not "< infinite_bound", which is an
            -- error. The game's Lua compares a NaN as true, so those answers
            -- are given here before any comparison.
            local lower_nan, upper_nan = H.isnan(lower[usr_ix]), H.isnan(upper[usr_ix])
            if not lower_nan and not highs_isInfinity(-lower[usr_ix]) then
                -- Check whether a finite lower bound will be treated as -Infinity
                local infinite_lower_bound = lower[usr_ix] <= -infinite_bound
                if infinite_lower_bound then
                    lower[usr_ix] = -kHighsInf
                    num_infinite_lower_bound = num_infinite_lower_bound + 1
                end
            end
            if not upper_nan and not highs_isInfinity(upper[usr_ix]) then
                -- Check whether a finite upper bound will be treated as Infinity
                local infinite_upper_bound = upper[usr_ix] >= infinite_bound
                if infinite_upper_bound then
                    upper[usr_ix] = kHighsInf
                    num_infinite_upper_bound = num_infinite_upper_bound + 1
                end
            end
            -- Check that the lower bound does not exceed the upper bound
            local legalLowerUpperBound = not lower_nan and not upper_nan and lower[usr_ix] <= upper[usr_ix]
            if integrality then
                -- Legal for semi-variables to have inconsistent bounds
                if integrality[usr_ix] == HighsVarType.kSemiContinuous or
                    integrality[usr_ix] == HighsVarType.kSemiInteger then
                    legalLowerUpperBound = true
                end
            end
            -- (if not legalLowerUpperBound:) Leave inconsistent bounds to be
            -- used to deduce infeasibility. Cannot lissue a warning, as they
            -- are not removed (since the infeasibility is trivially discovered
            -- when there is an attempt to solve the model) and the call to
            -- Highs::model_.assess in Highs::run cannot yield a warning.

            -- Check that the lower bound is not as much as +Infinity
            local legalLowerBound = not lower_nan and lower[usr_ix] < infinite_bound
            if not legalLowerBound then error_found = true end
            -- Check that the upper bound is not as little as -Infinity
            local legalUpperBound = not upper_nan and upper[usr_ix] > -infinite_bound
            if not legalUpperBound then error_found = true end
        end
    end
    if error_found then
        return_status = HighsStatus.kError
    elseif warning_found then
        return_status = HighsStatus.kWarning
    else
        return_status = HighsStatus.kOk
    end

    return return_status
end

-- HighsStatus assessSemiVariables(HighsLp& lp, const HighsOptions& options, bool& made_semi_variable_mods):
-- returns status, made_semi_variable_mods
function H.assessSemiVariables(lp, options)
    local made_semi_variable_mods = false
    local return_status = HighsStatus.kOk
    if lp.integrality_.n == 0 then return return_status, made_semi_variable_mods end
    local num_illegal_lower = 0
    local num_illegal_upper = 0
    local num_tightened_upper = 0
    local num_inconsistent_semi = 0
    local num_non_semi = 0
    local num_non_continuous_variables = 0
    local kLowerBoundMu = 10.0

    local save_non_semi_variable_index = lp.mods_.save_non_semi_variable_index
    local inconsistent_semi_variable_index = lp.mods_.save_inconsistent_semi_variable_index
    local inconsistent_semi_variable_lower_bound_value = lp.mods_.save_inconsistent_semi_variable_lower_bound_value
    local inconsistent_semi_variable_upper_bound_value = lp.mods_.save_inconsistent_semi_variable_upper_bound_value
    local inconsistent_semi_variable_type = lp.mods_.save_inconsistent_semi_variable_type
    local tightened_semi_variable_upper_bound_index = lp.mods_.save_tightened_semi_variable_upper_bound_index
    local tightened_semi_variable_upper_bound_value = lp.mods_.save_tightened_semi_variable_upper_bound_value

    for iCol = 0, lp.num_col_ - 1 do
        if lp.integrality_[iCol] == HighsVarType.kSemiContinuous or
            lp.integrality_[iCol] == HighsVarType.kSemiInteger then
            if lp.col_lower_[iCol] > lp.col_upper_[iCol] then
                -- Semi-variables with inconsistent bounds become continuous
                -- and fixed at zero
                num_inconsistent_semi = num_inconsistent_semi + 1
                vecPush(inconsistent_semi_variable_index, iCol)
                vecPush(inconsistent_semi_variable_lower_bound_value, lp.col_lower_[iCol])
                vecPush(inconsistent_semi_variable_upper_bound_value, lp.col_upper_[iCol])
                vecPush(inconsistent_semi_variable_type, lp.integrality_[iCol])
            elseif lp.col_lower_[iCol] == 0 then
                -- Semi-variables with zero lower bound are not semi
                num_non_semi = num_non_semi + 1
                vecPush(save_non_semi_variable_index, iCol)
                -- Semi-integer become integer so still have a non-continuous variable
                if lp.integrality_[iCol] == HighsVarType.kSemiInteger then
                    num_non_continuous_variables = num_non_continuous_variables + 1
                end
            else
                if lp.col_lower_[iCol] < 0 then
                    -- Semi-variables must have a positive lower bound
                    num_illegal_lower = num_illegal_lower + 1
                elseif lp.col_upper_[iCol] > kMaxSemiVariableUpper then
                    -- Semi-variables must have upper bound that's not too large,
                    -- so see whether the limiting value is sufficiently larger than the
                    -- lower bound
                    if kLowerBoundMu * lp.col_lower_[iCol] > kMaxSemiVariableUpper then
                        num_illegal_upper = num_illegal_upper + 1
                    else
                        -- Record the upper bound change to be made later
                        vecPush(tightened_semi_variable_upper_bound_index, iCol)
                        vecPush(tightened_semi_variable_upper_bound_value, kMaxSemiVariableUpper)
                        num_tightened_upper = num_tightened_upper + 1
                    end
                end
                num_non_continuous_variables = num_non_continuous_variables + 1
            end
        elseif lp.integrality_[iCol] == HighsVarType.kInteger then
            num_non_continuous_variables = num_non_continuous_variables + 1
        end
    end
    if num_inconsistent_semi ~= 0 then return_status = HighsStatus.kWarning end
    if num_non_semi ~= 0 then return_status = HighsStatus.kWarning end
    if num_non_continuous_variables == 0 then return_status = HighsStatus.kWarning end
    local has_illegal_bounds = num_illegal_lower ~= 0 or num_illegal_upper ~= 0
    if num_tightened_upper ~= 0 then
        return_status = HighsStatus.kWarning
        if has_illegal_bounds then
            -- Don't apply upper bound tightenings if there are illegal bounds
            vecClear(tightened_semi_variable_upper_bound_index)
            vecClear(tightened_semi_variable_upper_bound_value)
            num_tightened_upper = 0
        else
            -- Apply the upper bound tightenings, saving the over-written
            -- values
            for k = 0, num_tightened_upper - 1 do
                local use_upper_bound = tightened_semi_variable_upper_bound_value[k]
                local iCol = tightened_semi_variable_upper_bound_index[k]
                tightened_semi_variable_upper_bound_value[k] = lp.col_upper_[iCol]
                lp.col_upper_[iCol] = use_upper_bound
            end
        end
    end
    if num_inconsistent_semi ~= 0 then
        if has_illegal_bounds then
            -- Don't apply bound changes if there are illegal bounds
            vecClear(inconsistent_semi_variable_index)
            vecClear(inconsistent_semi_variable_lower_bound_value)
            vecClear(inconsistent_semi_variable_upper_bound_value)
            vecClear(inconsistent_semi_variable_type)
            num_inconsistent_semi = 0
        else
            for k = 0, num_inconsistent_semi - 1 do
                local iCol = inconsistent_semi_variable_index[k]
                lp.col_lower_[iCol] = 0
                lp.col_upper_[iCol] = 0
                lp.integrality_[iCol] = HighsVarType.kContinuous
            end
        end
    end
    if num_non_semi ~= 0 then
        if has_illegal_bounds then
            -- Don't apply type changes if there are illegal bounds
            vecClear(save_non_semi_variable_index)
            -- (num_non_semi is not zeroed in the original, so that
            -- made_semi_variable_mods below is true: kept)
        else
            for k = 0, num_non_semi - 1 do
                local iCol = save_non_semi_variable_index[k]
                if lp.integrality_[iCol] == HighsVarType.kSemiContinuous then
                    -- Semi-continuous become continuous
                    lp.integrality_[iCol] = HighsVarType.kContinuous
                else
                    -- Semi-integer become integer
                    lp.integrality_[iCol] = HighsVarType.kInteger
                end
            end
        end
    end
    if num_illegal_lower ~= 0 then return_status = HighsStatus.kError end
    if num_illegal_upper ~= 0 then return_status = HighsStatus.kError end
    made_semi_variable_mods = num_non_semi > 0 or num_inconsistent_semi > 0 or num_tightened_upper > 0
    return return_status, made_semi_variable_mods
end

-- void relaxSemiVariables(HighsLp& lp, bool& made_semi_variable_mods): returns made_semi_variable_mods
function H.relaxSemiVariables(lp)
    -- When solving relaxation, semi-variables are continuous between 0
    -- and their upper bound, so have to modify the lower bound to be
    -- zero
    local made_semi_variable_mods = false
    if lp.integrality_.n == 0 then return made_semi_variable_mods end
    local relaxed_semi_variable_lower_index = lp.mods_.save_relaxed_semi_variable_lower_bound_index
    local relaxed_semi_variable_lower_value = lp.mods_.save_relaxed_semi_variable_lower_bound_value
    for iCol = 0, lp.num_col_ - 1 do
        if lp.integrality_[iCol] == HighsVarType.kSemiContinuous or
            lp.integrality_[iCol] == HighsVarType.kSemiInteger then
            vecPush(relaxed_semi_variable_lower_index, iCol)
            vecPush(relaxed_semi_variable_lower_value, lp.col_lower_[iCol])
            lp.col_lower_[iCol] = 0
        end
    end
    made_semi_variable_mods = relaxed_semi_variable_lower_index.n > 0
    return made_semi_variable_mods
end

function H.activeModifiedUpperBounds(options, lp, col_value)
    local tightened_semi_variable_upper_bound_index = lp.mods_.save_tightened_semi_variable_upper_bound_index
    local num_tightened_upper = tightened_semi_variable_upper_bound_index.n
    local num_active_modified_upper = 0
    local min_semi_variable_margin = kHighsInf
    for k = 0, num_tightened_upper - 1 do
        local value = col_value[tightened_semi_variable_upper_bound_index[k]]
        local upper = lp.col_upper_[tightened_semi_variable_upper_bound_index[k]]
        local semi_variable_margin = upper - value
        if value > upper - options.primal_feasibility_tolerance then
            min_semi_variable_margin = 0
            num_active_modified_upper = num_active_modified_upper + 1
        else
            min_semi_variable_margin = stdmin(semi_variable_margin, min_semi_variable_margin)
        end
    end
    return (num_active_modified_upper ~= 0)
end

function H.cleanBounds(options, lp)
    local max_residual = 0
    local num_change = 0
    for iCol = 0, lp.num_col_ - 1 do
        local residual = lp.col_lower_[iCol] - lp.col_upper_[iCol]
        if residual > options.primal_feasibility_tolerance then
            return HighsStatus.kError
        elseif residual > 0 then
            num_change = num_change + 1
            max_residual = stdmax(residual, max_residual)
            local mid = 0.5 * (lp.col_lower_[iCol] + lp.col_upper_[iCol])
            lp.col_lower_[iCol] = mid
            lp.col_upper_[iCol] = mid
        end
    end
    for iRow = 0, lp.num_row_ - 1 do
        local residual = lp.row_lower_[iRow] - lp.row_upper_[iRow]
        if residual > options.primal_feasibility_tolerance then
            return HighsStatus.kError
        elseif residual > 0 then
            num_change = num_change + 1
            max_residual = stdmax(residual, max_residual)
            local mid = 0.5 * (lp.row_lower_[iRow] + lp.row_upper_[iRow])
            lp.row_lower_[iRow] = mid
            lp.row_upper_[iRow] = mid
        end
    end
    if num_change ~= 0 then return HighsStatus.kWarning end
    return HighsStatus.kOk
end

-- HighsStatus userScaleLp(HighsLp& lp, HighsUserScaleData& data, const HighsLogOptions& log_options);
-- void userScaleLp(HighsLp& lp, HighsUserScaleData& data, const bool apply = true);
function H.userScaleLp(lp, data, apply)
    if type(apply) == "table" then
        local log_options = apply
        H.userScaleLp(lp, data, false)
        local return_status = H.userScaleStatus(log_options, data)
        if return_status == HighsStatus.kError then return HighsStatus.kError end
        H.userScaleLp(lp, data)
        return return_status
    end
    if apply == nil then apply = true end
    lp.offset_ = H.userScaleCosts(lp.integrality_, lp.offset_, lp.col_cost_, data, apply)
    H.userScaleColBounds(lp.integrality_, lp.col_lower_, lp.col_upper_, data, apply)
    H.userScaleMatrix(lp.integrality_, lp.a_matrix_, data, apply)
    H.userScaleRowBounds(lp.row_lower_, lp.row_upper_, data, apply)
end

-- void userScaleCosts(const vector<HighsVarType>& integrality, double& offset, vector<double>& cost,
--                     HighsUserScaleData& data, const bool apply = true): returns offset
function H.userScaleCosts(integrality, offset, cost, data, apply)
    if apply == nil then apply = true end
    data.num_infinite_costs = 0
    local user_bound_scale = data.user_bound_scale
    local user_objective_scale = data.user_objective_scale
    if user_bound_scale == 0 and user_objective_scale == 0 then return offset end
    local num_col = cost.n
    if num_col <= 0 then return offset end
    local integrality_size = integrality.n
    local has_integrality = integrality_size > 0
    local bound_scale_value = 2 ^ user_bound_scale
    local objective_scale_value = 2 ^ user_objective_scale
    for iCol = 0, num_col - 1 do
        local value = cost[iCol]
        if has_integrality and integrality[iCol] ~= HighsVarType.kContinuous then value = value * bound_scale_value end
        value = value * objective_scale_value
        if math_abs(value) > data.infinite_cost then data.num_infinite_costs = data.num_infinite_costs + 1 end
        if apply then cost[iCol] = value end
    end
    if apply then offset = offset * (bound_scale_value * objective_scale_value) end
    return offset
end

function H.userScaleColBounds(integrality, lower, upper, data, apply)
    if apply == nil then apply = true end
    data.num_infinite_col_bounds = 0
    local user_bound_scale = data.user_bound_scale
    if user_bound_scale == 0 then return end
    local num_col = lower.n
    if num_col <= 0 then return end
    local integrality_size = integrality.n
    local has_integrality = integrality_size > 0
    local bound_scale_value = 2 ^ user_bound_scale
    for iCol = 0, num_col - 1 do
        if not has_integrality or integrality[iCol] == HighsVarType.kContinuous then
            if lower[iCol] > -kHighsInf then
                local value = lower[iCol] * bound_scale_value
                if math_abs(value) > data.infinite_bound then
                    data.num_infinite_col_bounds = data.num_infinite_col_bounds + 1
                end
                if apply then lower[iCol] = value end
            end
            if upper[iCol] < kHighsInf then
                local value = upper[iCol] * bound_scale_value
                if math_abs(value) > data.infinite_bound then
                    data.num_infinite_col_bounds = data.num_infinite_col_bounds + 1
                end
                if apply then upper[iCol] = value end
            end
        end
    end
end

function H.userScaleRowBounds(lower, upper, data, apply)
    if apply == nil then apply = true end
    data.num_infinite_row_bounds = 0
    local user_bound_scale = data.user_bound_scale
    if user_bound_scale == 0 then return end
    local num_row = lower.n
    if num_row <= 0 then return end
    local bound_scale_value = 2 ^ user_bound_scale
    for iRow = 0, num_row - 1 do
        if lower[iRow] > -kHighsInf then
            local value = lower[iRow] * bound_scale_value
            if math_abs(value) > data.infinite_bound then
                data.num_infinite_row_bounds = data.num_infinite_row_bounds + 1
            end
            if apply then lower[iRow] = value end
        end
        if upper[iRow] < kHighsInf then
            local value = upper[iRow] * bound_scale_value
            if math_abs(value) > data.infinite_bound then
                data.num_infinite_row_bounds = data.num_infinite_row_bounds + 1
            end
            if apply then upper[iRow] = value end
        end
    end
end

function H.userScaleMatrix(integrality, matrix, data, apply)
    if apply == nil then apply = true end
    data.num_small_matrix_values = 0
    data.num_large_matrix_values = 0
    local user_bound_scale = data.user_bound_scale
    if user_bound_scale == 0 then return end
    if integrality.n == 0 then return end
    local num_col = matrix.num_col_
    if num_col <= 0 then return end
    local num_row = matrix.num_row_
    if num_row <= 0 then return end
    local bound_scale_value = 2 ^ user_bound_scale
    if matrix:isColwise() then
        for iCol = 0, num_col - 1 do
            if integrality[iCol] ~= HighsVarType.kContinuous then
                for iEl = matrix.start_[iCol], matrix.start_[iCol + 1] - 1 do
                    local value = matrix.value_[iEl] * bound_scale_value
                    local abs_value = math_abs(value)
                    if abs_value <= data.small_matrix_value then
                        data.num_small_matrix_values = data.num_small_matrix_values + 1
                    elseif abs_value >= data.large_matrix_value then
                        data.num_large_matrix_values = data.num_large_matrix_values + 1
                    end
                    if apply then matrix.value_[iEl] = value end
                end
            end
        end
    else
        for iRow = 0, num_row - 1 do
            for iEl = matrix.start_[iRow], matrix.start_[iRow + 1] - 1 do
                local iCol = matrix.index_[iEl]
                if integrality[iCol] ~= HighsVarType.kContinuous then
                    local value = matrix.value_[iEl] * bound_scale_value
                    local abs_value = math_abs(value)
                    if abs_value <= data.small_matrix_value then
                        data.num_small_matrix_values = data.num_small_matrix_values + 1
                    elseif abs_value >= data.large_matrix_value then
                        data.num_large_matrix_values = data.num_large_matrix_values + 1
                    end
                    if apply then matrix.value_[iEl] = value end
                end
            end
        end
    end
end

function H.userScaleStatus(log_options, data)
    local return_status = HighsStatus.kOk
    if data:scaleWarning() then return_status = HighsStatus.kWarning end
    if data:scaleError() then return_status = HighsStatus.kError end
    return return_status
end

function H.considerScaling(options, lp)
    -- Indicate whether new scaling has been determined in the return value.
    local new_scaling = false
    -- Consider scaling the LP - either by finding new factors or by
    -- applying any existing factors
    local allow_scaling = lp.num_col_ > 0 and options.simplex_scale_strategy ~= H.kSimplexScaleStrategyOff
    if lp.scale_.has_scaling and not allow_scaling then
        -- LP had scaling before, but now it is not permitted, clear any
        -- scaling. Return true as scaling position has changed
        lp:clearScale()
        return true
    end
    local scaling_not_tried = lp.scale_.strategy == H.kSimplexScaleStrategyOff
    local new_scaling_strategy = options.simplex_scale_strategy ~= lp.scale_.strategy and
        options.simplex_scale_strategy ~= H.kSimplexScaleStrategyChoose
    local try_scaling = allow_scaling and (scaling_not_tried or new_scaling_strategy)
    if try_scaling then
        -- Scaling will be tried, so ensure that any previous scaling is not applied
        lp:unapplyScale()
        -- (analyseLp, if the analysis level asks for it: only a report)
        H.scaleLp(options, lp)
        -- If the LP is now scaled, then the scaling is new
        new_scaling = lp.is_scaled_
    elseif lp.scale_.has_scaling then
        -- Scaling factors are known, so ensure that they are applied
        lp:applyScale()
    end
    -- Ensure that either the LP has scale factors and is scaled, or
    -- it doesn't have scale factors and isn't scaled
    return new_scaling
end

function H.scaleLp(options, lp, force_scaling)
    lp:clearScaling()
    local numCol = lp.num_col_
    local numRow = lp.num_row_
    -- Scaling not well defined for models with no columns
    local colCost = lp.col_cost_
    local colLower = lp.col_lower_
    local colUpper = lp.col_upper_
    local rowLower = lp.row_lower_
    local rowUpper = lp.row_upper_

    -- Save the simplex_scale_strategy so that the option can be
    -- modified for the course of this method
    local simplex_scale_strategy = options.simplex_scale_strategy
    -- Determine the actual strategy to use
    local use_scale_strategy = simplex_scale_strategy
    if use_scale_strategy == H.kSimplexScaleStrategyChoose then
        -- HiGHS is left to choose: currently use forced equilibration, but maybe do
        -- something more intelligent
        use_scale_strategy = H.kSimplexScaleStrategyForcedEquilibration
    end
    -- Find out range of matrix values and skip matrix scaling if all
    -- |values| are in [0.2, 5]
    local no_scaling_original_matrix_min_value = 0.2
    local no_scaling_original_matrix_max_value = 5.0
    local original_matrix_min_value = kHighsInf
    local original_matrix_max_value = 0
    original_matrix_min_value, original_matrix_max_value = lp.a_matrix_:range(original_matrix_min_value,
        original_matrix_max_value)
    -- Possibly force scaling, otherwise base the decision on the range
    -- of values in the matrix, values that will be used later for
    -- reporting
    local no_scaling = false
    if not force_scaling then
        no_scaling = (original_matrix_min_value >= no_scaling_original_matrix_min_value) and
            (original_matrix_max_value <= no_scaling_original_matrix_max_value)
    end
    local scaled_matrix = false
    if no_scaling then
        -- No matrix scaling, but possible cost scaling
    else
        -- Try scaling, so assign unit factors - partly because initial
        -- factors may be assumed by the scaling method, but also because
        -- scaling factors may not be computed for empty rows/columns
        local scale = lp.scale_
        vecAssign(scale.col, numCol, 1)
        vecAssign(scale.row, numRow, 1)
        local equilibration_scaling = use_scale_strategy == H.kSimplexScaleStrategyEquilibration or
            use_scale_strategy == H.kSimplexScaleStrategyForcedEquilibration
        -- Try scaling. Value of scaled_matrix indicates whether scaling
        -- was considered valuable (and performed). If it's not valuable
        -- then the matrix remains unscaled
        if equilibration_scaling then
            scaled_matrix = H.equilibrationScaleMatrix(options, lp, use_scale_strategy)
        else
            scaled_matrix = H.maxValueScaleMatrix(options, lp, use_scale_strategy)
        end
        if scaled_matrix then
            -- Matrix is scaled, so scale the bounds and costs
            for iCol = 0, numCol - 1 do
                colLower[iCol] = colLower[iCol] / scale.col[iCol]
                colUpper[iCol] = colUpper[iCol] / scale.col[iCol]
                colCost[iCol] = colCost[iCol] * scale.col[iCol]
            end
            for iRow = 0, numRow - 1 do
                rowLower[iRow] = rowLower[iRow] * scale.row[iRow]
                rowUpper[iRow] = rowUpper[iRow] * scale.row[iRow]
            end
            scale.has_scaling = true
            scale.num_col = numCol
            scale.num_row = numRow
            scale.cost = 1.0
            lp.is_scaled_ = true
        else
            -- Matrix is not scaled, so clear the scaling
            lp:clearScaling()
        end
    end
    -- Record the scaling strategy used
    lp.scale_.strategy = use_scale_strategy
    -- Possibly scale the costs
    --  if (allow_cost_scaling) scaleSimplexCost(options, lp, scale.cost);

    -- If matrix is unscaled, then LP is only scaled if there is a cost scaling
    -- factor
    --  if (!scaled_matrix) lp.is_scaled_ = scale.cost != 1;
end

function H.equilibrationScaleMatrix(options, lp, use_scale_strategy)
    local numCol = lp.num_col_
    local numRow = lp.num_row_
    local scale = lp.scale_
    local colScale = scale.col
    local rowScale = scale.row
    local Astart = lp.a_matrix_.start_
    local Aindex = lp.a_matrix_.index_
    local Avalue = lp.a_matrix_.value_
    local colCost = lp.col_cost_

    local simplex_scale_strategy = use_scale_strategy

    local original_matrix_min_value = kHighsInf
    local original_matrix_max_value = 0
    for k = 0, Astart[numCol] - 1 do
        local value = math_abs(Avalue[k])
        original_matrix_min_value = stdmin(original_matrix_min_value, value)
        original_matrix_max_value = stdmax(original_matrix_max_value, value)
    end

    -- Include cost in scaling if minimum nonzero cost is less than 0.1
    local min_nonzero_cost = kHighsInf
    for i = 0, numCol - 1 do
        if colCost[i] ~= 0 then min_nonzero_cost = stdmin(math_abs(colCost[i]), min_nonzero_cost) end
    end
    local include_cost_in_scaling = false
    include_cost_in_scaling = min_nonzero_cost < 0.1

    -- Limits on scaling factors
    local max_allow_scale
    local min_allow_scale
    -- Now that kHighsInf =
    -- std::numeric_limits<double>::infinity(), this Qi-trick doesn't
    -- work so, in recognition, use the old value of kHighsInf
    local finite_infinity = 1e200
    max_allow_scale = 2.0 ^ options.allowed_matrix_scale_factor
    min_allow_scale = 1 / max_allow_scale

    local min_allow_col_scale = min_allow_scale
    local max_allow_col_scale = max_allow_scale
    local min_allow_row_scale = min_allow_scale
    local max_allow_row_scale = max_allow_scale

    -- Search up to 6 times
    local row_min_value = vecNew(numRow, finite_infinity)
    local row_max_value = vecNew(numRow, 1 / finite_infinity)
    for search_count = 0, 5 do
        -- Find column scale, prepare row data
        for iCol = 0, numCol - 1 do
            if iCol % 64 == 63 then H.tick() end -- (the port's yield point)
            -- For column scale (find)
            local col_min_value = finite_infinity
            local col_max_value = 1 / finite_infinity
            local abs_col_cost = math_abs(colCost[iCol])
            if include_cost_in_scaling and abs_col_cost ~= 0 then
                col_min_value = stdmin(col_min_value, abs_col_cost)
                col_max_value = stdmax(col_max_value, abs_col_cost)
            end
            for k = Astart[iCol], Astart[iCol + 1] - 1 do
                local value = math_abs(Avalue[k]) * rowScale[Aindex[k]]
                col_min_value = stdmin(col_min_value, value)
                col_max_value = stdmax(col_max_value, value)
            end
            local col_equilibration = 1 / math_sqrt(col_min_value * col_max_value)
            -- Ensure that column scale factor is not excessively large or small
            colScale[iCol] = stdmin(stdmax(min_allow_col_scale, col_equilibration), max_allow_col_scale)
            -- For row scale (only collect)
            for k = Astart[iCol], Astart[iCol + 1] - 1 do
                local iRow = Aindex[k]
                local value = math_abs(Avalue[k]) * colScale[iCol]
                row_min_value[iRow] = stdmin(row_min_value[iRow], value)
                row_max_value[iRow] = stdmax(row_max_value[iRow], value)
            end
        end

        -- For row scale (find)
        for iRow = 0, numRow - 1 do
            local row_equilibration = 1 / math_sqrt(row_min_value[iRow] * row_max_value[iRow])
            -- Ensure that row scale factor is not excessively large or small
            rowScale[iRow] = stdmin(stdmax(min_allow_row_scale, row_equilibration), max_allow_row_scale)
        end
        vecAssign(row_min_value, numRow, finite_infinity)
        vecAssign(row_max_value, numRow, 1 / finite_infinity)
    end
    -- Make it numerically better
    -- Also determine the max and min row and column scaling factors
    local min_col_scale = finite_infinity
    local max_col_scale = 1 / finite_infinity
    local min_row_scale = finite_infinity
    local max_row_scale = 1 / finite_infinity
    local log2 = math_log(2.0)
    for iCol = 0, numCol - 1 do
        colScale[iCol] = 2.0 ^ math_floor(math_log(colScale[iCol]) / log2 + 0.5)
        min_col_scale = stdmin(colScale[iCol], min_col_scale)
        max_col_scale = stdmax(colScale[iCol], max_col_scale)
    end
    for iRow = 0, numRow - 1 do
        rowScale[iRow] = 2.0 ^ math_floor(math_log(rowScale[iRow]) / log2 + 0.5)
        min_row_scale = stdmin(rowScale[iRow], min_row_scale)
        max_row_scale = stdmax(rowScale[iRow], max_row_scale)
    end
    -- Apply scaling to matrix and bounds
    local matrix_min_value = finite_infinity
    local matrix_max_value = 0
    local min_original_col_equilibration = finite_infinity
    local sum_original_log_col_equilibration = 0
    local max_original_col_equilibration = 0
    local min_original_row_equilibration = finite_infinity
    local sum_original_log_row_equilibration = 0
    local max_original_row_equilibration = 0
    local min_col_equilibration = finite_infinity
    local sum_log_col_equilibration = 0
    local max_col_equilibration = 0
    local min_row_equilibration = finite_infinity
    local sum_log_row_equilibration = 0
    local max_row_equilibration = 0
    local original_row_min_value = vecNew(numRow, finite_infinity)
    local original_row_max_value = vecNew(numRow, 1 / finite_infinity)
    vecAssign(row_min_value, numRow, finite_infinity)
    vecAssign(row_max_value, numRow, 1 / finite_infinity)
    for iCol = 0, numCol - 1 do
        if iCol % 64 == 63 then H.tick() end -- (the port's yield point)
        local original_col_min_value = finite_infinity
        local original_col_max_value = 1 / finite_infinity
        local col_min_value = finite_infinity
        local col_max_value = 1 / finite_infinity
        for k = Astart[iCol], Astart[iCol + 1] - 1 do
            local iRow = Aindex[k]
            local original_value = math_abs(Avalue[k])
            original_col_min_value = stdmin(original_value, original_col_min_value)
            original_col_max_value = stdmax(original_value, original_col_max_value)
            original_row_min_value[iRow] = stdmin(original_row_min_value[iRow], original_value)
            original_row_max_value[iRow] = stdmax(original_row_max_value[iRow], original_value)
            Avalue[k] = Avalue[k] * (colScale[iCol] * rowScale[iRow])
            local value = math_abs(Avalue[k])
            col_min_value = stdmin(value, col_min_value)
            col_max_value = stdmax(value, col_max_value)
            row_min_value[iRow] = stdmin(row_min_value[iRow], value)
            row_max_value[iRow] = stdmax(row_max_value[iRow], value)
        end
        matrix_min_value = stdmin(matrix_min_value, col_min_value)
        matrix_max_value = stdmax(matrix_max_value, col_max_value)

        local original_col_equilibration = 1 / math_sqrt(original_col_min_value * original_col_max_value)
        min_original_col_equilibration = stdmin(original_col_equilibration, min_original_col_equilibration)
        sum_original_log_col_equilibration = sum_original_log_col_equilibration + math_log(original_col_equilibration)
        max_original_col_equilibration = stdmax(original_col_equilibration, max_original_col_equilibration)
        local col_equilibration = 1 / math_sqrt(col_min_value * col_max_value)
        min_col_equilibration = stdmin(col_equilibration, min_col_equilibration)
        sum_log_col_equilibration = sum_log_col_equilibration + math_log(col_equilibration)
        max_col_equilibration = stdmax(col_equilibration, max_col_equilibration)
    end

    for iRow = 0, numRow - 1 do
        local original_row_equilibration = 1 / math_sqrt(original_row_min_value[iRow] * original_row_max_value[iRow])
        min_original_row_equilibration = stdmin(original_row_equilibration, min_original_row_equilibration)
        sum_original_log_row_equilibration = sum_original_log_row_equilibration + math_log(original_row_equilibration)
        max_original_row_equilibration = stdmax(original_row_equilibration, max_original_row_equilibration)
        local row_equilibration = 1 / math_sqrt(row_min_value[iRow] * row_max_value[iRow])
        min_row_equilibration = stdmin(row_equilibration, min_row_equilibration)
        sum_log_row_equilibration = sum_log_row_equilibration + math_log(row_equilibration)
        max_row_equilibration = stdmax(row_equilibration, max_row_equilibration)
    end
    local geomean_original_col_equilibration = math.exp(sum_original_log_col_equilibration / numCol)
    local geomean_original_row_equilibration = math.exp(sum_original_log_row_equilibration / numRow)
    local geomean_col_equilibration = math.exp(sum_log_col_equilibration / numCol)
    local geomean_row_equilibration = math.exp(sum_log_row_equilibration / numRow)

    -- Compute the mean equilibration improvement
    local geomean_original_col = stdmax(geomean_original_col_equilibration, 1 / geomean_original_col_equilibration)
    local geomean_original_row = stdmax(geomean_original_row_equilibration, 1 / geomean_original_row_equilibration)
    local geomean_col = stdmax(geomean_col_equilibration, 1 / geomean_col_equilibration)
    local geomean_row = stdmax(geomean_row_equilibration, 1 / geomean_row_equilibration)
    local mean_equilibration_improvement = math_sqrt((geomean_original_col * geomean_original_row) /
        (geomean_col * geomean_row))
    -- Compute the extreme equilibration improvement
    local original_col_ratio = max_original_col_equilibration / min_original_col_equilibration
    local original_row_ratio = max_original_row_equilibration / min_original_row_equilibration
    local col_ratio = max_col_equilibration / min_col_equilibration
    local row_ratio = max_row_equilibration / min_row_equilibration
    local extreme_equilibration_improvement = (original_col_ratio + original_row_ratio) / (col_ratio + row_ratio)
    -- Compute the max/min matrix value improvement
    local matrix_value_ratio = matrix_max_value / matrix_min_value
    local original_matrix_value_ratio = original_matrix_max_value / original_matrix_min_value
    local matrix_value_ratio_improvement = original_matrix_value_ratio / matrix_value_ratio

    local possibly_abandon_scaling = simplex_scale_strategy ~= H.kSimplexScaleStrategyForcedEquilibration
    local improvement_factor = extreme_equilibration_improvement * mean_equilibration_improvement *
        matrix_value_ratio_improvement

    local improvement_factor_required = 1.0
    local poor_improvement = improvement_factor < improvement_factor_required

    -- Possibly abandon scaling if it's not improved equilibration significantly
    if possibly_abandon_scaling and poor_improvement then
        -- Unscale the matrix
        for iCol = 0, numCol - 1 do
            for k = Astart[iCol], Astart[iCol + 1] - 1 do
                local iRow = Aindex[k]
                Avalue[k] = Avalue[k] / (colScale[iCol] * rowScale[iRow])
            end
        end
        return false
    end
    return true
end

function H.maxValueScaleMatrix(options, lp, use_scale_strategy)
    local numCol = lp.num_col_
    local numRow = lp.num_row_
    local scale = lp.scale_
    local colScale = scale.col
    local rowScale = scale.row
    local Astart = lp.a_matrix_.start_
    local Aindex = lp.a_matrix_.index_
    local Avalue = lp.a_matrix_.value_

    -- The 015(7) values refer to bit settings in FICO's scaling options.
    -- Specifically
    --
    -- 0: Row scaling
    --
    -- 1: Column scaling
    --
    -- 5: Scale by maximum element
    --
    -- 7: Scale objective function for the simplex method
    --
    -- Note that 7 is not yet implemented, so
    -- kSimplexScaleStrategyMaxValue015 and
    -- kSimplexScaleStrategyMaxValue0157 are equivalent. However, cost
    -- scaling could be well worth adding, now that the unscaled problem
    -- can be solved using scaled NLA

    local log2 = math_log(2.0)
    local max_allow_scale = 2.0 ^ options.allowed_matrix_scale_factor
    local min_allow_scale = 1 / max_allow_scale

    local min_allow_col_scale = min_allow_scale
    local max_allow_col_scale = max_allow_scale
    local min_allow_row_scale = min_allow_scale
    local max_allow_row_scale = max_allow_scale

    local min_row_scale = kHighsInf
    local max_row_scale = 0
    local original_matrix_min_value = kHighsInf
    local original_matrix_max_value = 0
    -- Determine the row scaling. Also determine the max/min row scaling
    -- factors, and max/min original matrix values
    local row_max_value = vecNew(numRow, 0)
    for iCol = 0, numCol - 1 do
        for k = Astart[iCol], Astart[iCol + 1] - 1 do
            local iRow = Aindex[k]
            local value = math_abs(Avalue[k])
            row_max_value[iRow] = stdmax(row_max_value[iRow], value)
            original_matrix_min_value = stdmin(original_matrix_min_value, value)
            original_matrix_max_value = stdmax(original_matrix_max_value, value)
        end
    end
    for iRow = 0, numRow - 1 do
        if row_max_value[iRow] ~= 0 then
            local row_scale_value = 1 / row_max_value[iRow]
            -- Convert the row scale factor to the nearest power of two, and
            -- ensure that it is not excessively large or small
            row_scale_value = 2.0 ^ math_floor(math_log(row_scale_value) / log2 + 0.5)
            row_scale_value = stdmin(stdmax(min_allow_row_scale, row_scale_value), max_allow_row_scale)
            min_row_scale = stdmin(row_scale_value, min_row_scale)
            max_row_scale = stdmax(row_scale_value, max_row_scale)
            rowScale[iRow] = row_scale_value
        end
    end
    -- Determine the column scaling, whilst applying the row scaling
    -- Also determine the max/min column scaling factors, and max/min
    -- matrix values
    local min_col_scale = kHighsInf
    local max_col_scale = 0
    local matrix_min_value = kHighsInf
    local matrix_max_value = 0
    for iCol = 0, numCol - 1 do
        local col_max_value = 0
        for k = Astart[iCol], Astart[iCol + 1] - 1 do
            local iRow = Aindex[k]
            Avalue[k] = Avalue[k] * rowScale[iRow]
            local value = math_abs(Avalue[k])
            col_max_value = stdmax(col_max_value, value)
        end
        if col_max_value ~= 0 then
            local col_scale_value = 1 / col_max_value
            -- Convert the col scale factor to the nearest power of two, and
            -- ensure that it is not excessively large or small
            col_scale_value = 2.0 ^ math_floor(math_log(col_scale_value) / log2 + 0.5)
            col_scale_value = stdmin(stdmax(min_allow_col_scale, col_scale_value), max_allow_col_scale)
            min_col_scale = stdmin(col_scale_value, min_col_scale)
            max_col_scale = stdmax(col_scale_value, max_col_scale)
            colScale[iCol] = col_scale_value
            for k = Astart[iCol], Astart[iCol + 1] - 1 do
                Avalue[k] = Avalue[k] * colScale[iCol]
                local value = math_abs(Avalue[k])
                matrix_min_value = stdmin(matrix_min_value, value)
                matrix_max_value = stdmax(matrix_max_value, value)
            end
        end
    end
    local matrix_value_ratio = matrix_max_value / matrix_min_value
    local original_matrix_value_ratio = original_matrix_max_value / original_matrix_min_value
    local matrix_value_ratio_improvement = original_matrix_value_ratio / matrix_value_ratio
    local improvement_factor = matrix_value_ratio_improvement
    local improvement_factor_required = 1.0
    local poor_improvement = improvement_factor <= improvement_factor_required
    if poor_improvement then
        -- Unscale the matrix
        for iCol = 0, numCol - 1 do
            for k = Astart[iCol], Astart[iCol + 1] - 1 do
                local iRow = Aindex[k]
                Avalue[k] = Avalue[k] / (colScale[iCol] * rowScale[iRow])
            end
        end
        return false
    else
        return true
    end
end

function H.applyScalingToLpCol(lp, col, colScale)
    if col < 0 then return HighsStatus.kError end
    if col >= lp.num_col_ then return HighsStatus.kError end
    if colScale == 0 then return HighsStatus.kError end

    lp.a_matrix_:scaleCol(col, colScale)
    lp.col_cost_[col] = lp.col_cost_[col] * colScale
    if colScale > 0 then
        lp.col_lower_[col] = lp.col_lower_[col] / colScale
        lp.col_upper_[col] = lp.col_upper_[col] / colScale
    else
        local new_upper = lp.col_lower_[col] / colScale
        lp.col_lower_[col] = lp.col_upper_[col] / colScale
        lp.col_upper_[col] = new_upper
    end
    return HighsStatus.kOk
end

function H.applyScalingToLpRow(lp, row, rowScale)
    if row < 0 then return HighsStatus.kError end
    if row >= lp.num_row_ then return HighsStatus.kError end
    if rowScale == 0 then return HighsStatus.kError end

    lp.a_matrix_:scaleRow(row, rowScale)
    if rowScale > 0 then
        lp.row_lower_[row] = lp.row_lower_[row] * rowScale
        lp.row_upper_[row] = lp.row_upper_[row] * rowScale
    else
        local new_upper = lp.row_lower_[row] * rowScale
        lp.row_lower_[row] = lp.row_upper_[row] * rowScale
        lp.row_upper_[row] = new_upper
    end
    return HighsStatus.kOk
end

function H.unscaleSolution(solution, scale)
    for iCol = 0, scale.num_col - 1 do
        solution.col_value[iCol] = solution.col_value[iCol] * scale.col[iCol]
        solution.col_dual[iCol] = solution.col_dual[iCol] / (scale.col[iCol] / scale.cost)
    end
    for iRow = 0, scale.num_row - 1 do
        solution.row_value[iRow] = solution.row_value[iRow] / scale.row[iRow]
        solution.row_dual[iRow] = solution.row_dual[iRow] * (scale.row[iRow] * scale.cost)
    end
end

function H.appendColsToLpVectors(lp, num_new_col, colCost, colLower, colUpper)
    if num_new_col == 0 then return end
    local new_num_col = lp.num_col_ + num_new_col
    vecResize(lp.col_cost_, new_num_col)
    vecResize(lp.col_lower_, new_num_col)
    vecResize(lp.col_upper_, new_num_col)
    local have_integrality = (lp.integrality_.n ~= 0)
    if have_integrality then vecResize(lp.integrality_, new_num_col, HighsVarType.kContinuous) end
    local have_names = (lp.col_names_.n ~= 0)
    if have_names then vecResize(lp.col_names_, new_num_col, "") end
    for new_col = 0, num_new_col - 1 do
        local iCol = lp.num_col_ + new_col
        lp.col_cost_[iCol] = colCost[new_col]
        lp.col_lower_[iCol] = colLower[new_col]
        lp.col_upper_[iCol] = colUpper[new_col]
        if have_names then
            -- Cannot guarantee to create unique names, so name is blank
            lp.col_hash_:addName(iCol, "")
            lp.col_names_[iCol] = ""
        end
        if have_integrality then lp.integrality_[iCol] = HighsVarType.kContinuous end
    end
end

function H.appendRowsToLpVectors(lp, num_new_row, rowLower, rowUpper)
    if num_new_row == 0 then return end
    local new_num_row = lp.num_row_ + num_new_row
    vecResize(lp.row_lower_, new_num_row)
    vecResize(lp.row_upper_, new_num_row)
    local have_names = (lp.row_names_.n ~= 0)
    if have_names then vecResize(lp.row_names_, new_num_row, "") end

    for new_row = 0, num_new_row - 1 do
        local iRow = lp.num_row_ + new_row
        lp.row_lower_[iRow] = rowLower[new_row]
        lp.row_upper_[iRow] = rowUpper[new_row]
        if have_names then
            -- Cannot guarantee to create unique names, so name is blank
            lp.row_hash_:addName(iRow, "")
            lp.row_names_[iRow] = ""
        end
    end
end

function H.deleteScale(scale, index_collection)
    local from_k, to_k = limits(index_collection)
    if from_k > to_k then return end

    local delete_from_col
    local delete_to_col
    local keep_from_col
    local keep_to_col = -1
    local current_set_entry = 0

    local col_dim = index_collection.dimension_
    local new_num_col = 0
    for k = from_k, to_k do
        delete_from_col, delete_to_col, keep_from_col, keep_to_col, current_set_entry = H.updateOutInIndex(
            index_collection, delete_from_col, delete_to_col, keep_from_col, keep_to_col, current_set_entry)
        -- Account for the initial columns being kept
        if k == from_k then new_num_col = delete_from_col end
        if delete_to_col >= col_dim - 1 then break end
        for col = keep_from_col, keep_to_col do
            scale[new_num_col] = scale[col]
            new_num_col = new_num_col + 1
        end
        if keep_to_col >= col_dim - 1 then break end
    end
end

function H.changeLpMatrixCoeff(log_options, lp, row, col, new_value, small_matrix_value)
    local a_matrix_ = lp.a_matrix_
    local abs_new_value = math_abs(new_value)
    local zero_new_value = abs_new_value <= small_matrix_value
    -- Determine whether the coefficient corresponds to an existing
    -- nonzero
    local change_el = -1
    for el = a_matrix_.start_[col], a_matrix_.start_[col + 1] - 1 do
        if a_matrix_.index_[el] == row then
            change_el = el
            break
        end
    end
    local new_num_nz = lp:numNz()
    if change_el < 0 then
        -- Coefficient doesn't correspond to an existing nonzero
        --
        -- If coefficient is small, then just ignore it
        if zero_new_value then return HighsStatus.kWarning end
        -- New nonzero goes at the end of column "col", so have to
        -- increment all subsequent start values by 1, and shift all
        -- subsequent index and value entries forward by 1 to accommodate
        -- it
        change_el = a_matrix_.start_[col + 1]
        new_num_nz = new_num_nz + 1
        vecResize(a_matrix_.index_, new_num_nz)
        vecResize(a_matrix_.value_, new_num_nz)
        for i = col + 1, lp.num_col_ do a_matrix_.start_[i] = a_matrix_.start_[i] + 1 end
        for el = new_num_nz - 1, change_el + 1, -1 do
            a_matrix_.index_[el] = a_matrix_.index_[el - 1]
            a_matrix_.value_[el] = a_matrix_.value_[el - 1]
        end
    elseif zero_new_value then
        -- Coefficient zeroes an existing nonzero
        local return_status = HighsStatus.kOk
        if abs_new_value > 0 then
            -- Warn if the new value was small but nonzero, so treated as
            -- zero. If the new value is zero, it's OK, as it's the way of
            -- zeroing nonzero entries.
            return_status = HighsStatus.kWarning
        end
        -- Zeroing an existing nonzero, so have to decrement all
        -- subsequent start values by 1, and shift all subsequent index
        -- and value entries backward by 1 to eliminate it
        new_num_nz = new_num_nz - 1
        for i = col + 1, lp.num_col_ do a_matrix_.start_[i] = a_matrix_.start_[i] - 1 end
        for el = change_el, new_num_nz - 1 do
            a_matrix_.index_[el] = a_matrix_.index_[el + 1]
            a_matrix_.value_[el] = a_matrix_.value_[el + 1]
        end
        vecResize(a_matrix_.index_, new_num_nz)
        vecResize(a_matrix_.value_, new_num_nz)
        return return_status
    end
    a_matrix_.index_[change_el] = row
    a_matrix_.value_[change_el] = new_value
    return HighsStatus.kOk
end

function H.changeLpIntegrality(lp, index_collection, new_integrality, options)
    local return_status = HighsStatus.kOk
    local from_k, to_k = limits(index_collection)
    if from_k > to_k then return return_status end

    local interval = index_collection.is_interval_
    local mask = index_collection.is_mask_
    local col_set = index_collection.set_
    local col_mask = index_collection.mask_

    local function passThroughNewIntegrality(find_non_continuous)
        local lp_col
        local usr_col = -1
        for k = from_k, to_k do
            if interval or mask then
                lp_col = k
            else
                lp_col = col_set[k]
            end
            local col = lp_col
            if interval then
                usr_col = usr_col + 1
            else
                usr_col = k
            end
            if not (mask and maskOff(col_mask[col])) then
                if find_non_continuous then
                    if new_integrality[usr_col] ~= HighsVarType.kContinuous then return true end
                else
                    lp.integrality_[col] = new_integrality[usr_col]
                end
            end
        end
        return false
    end
    local function hasNonContinuous() return passThroughNewIntegrality(true) end
    local function assignNewIntegrality() passThroughNewIntegrality(false) end

    -- If changing integrality for a problem without an integrality
    -- vector (ie an LP), check whether it is needed before creating it
    -- for the incumbent columns - which are naturally continuous -
    -- otherwise (#3476) n repeated calls setting single columns to
    -- HighsVarType::kContinuous costs O(n^2)
    if lp.integrality_.n == 0 then
        if not hasNonContinuous() then return return_status end
        vecAssign(lp.integrality_, lp.num_col_, HighsVarType.kContinuous)
    end
    -- Change the integrality to the user-supplied integrality, according to the
    -- technique
    assignNewIntegrality()

    -- If integrality_ now contains only HighsVarType::kContinuous then
    -- clear it
    if not lp:isMip() then vecClear(lp.integrality_) end
    return return_status
end

function H.changeLpCosts(lp, index_collection, new_col_cost, infinite_cost)
    local from_k, to_k = limits(index_collection)
    if from_k > to_k then return end

    local interval = index_collection.is_interval_
    local mask = index_collection.is_mask_
    local col_set = index_collection.set_
    local col_mask = index_collection.mask_

    -- Change the costs to the user-supplied costs, according to the technique
    local lp_col
    local usr_col = -1
    for k = from_k, to_k do
        if interval or mask then
            lp_col = k
        else
            lp_col = col_set[k]
        end
        local col = lp_col
        if interval then
            usr_col = usr_col + 1
        else
            usr_col = k
        end
        if not (mask and maskOff(col_mask[col])) then lp.col_cost_[col] = new_col_cost[usr_col] end
    end
    -- Check whether the LP still has an infinite cost
    if lp.has_infinite_cost_ then lp.has_infinite_cost_ = lp:hasInfiniteCost(infinite_cost) end
end

function H.changeLpColBounds(lp, index_collection, new_col_lower, new_col_upper)
    H.changeBounds(lp.col_lower_, lp.col_upper_, index_collection, new_col_lower, new_col_upper)
end

function H.changeLpRowBounds(lp, index_collection, new_row_lower, new_row_upper)
    H.changeBounds(lp.row_lower_, lp.row_upper_, index_collection, new_row_lower, new_row_upper)
end

function H.changeBounds(lower, upper, index_collection, new_lower, new_upper)
    local from_k, to_k = limits(index_collection)
    if from_k > to_k then return end

    local interval = index_collection.is_interval_
    local mask = index_collection.is_mask_
    local ix_set = index_collection.set_
    local ix_mask = index_collection.mask_

    -- Change the bounds to the user-supplied bounds, according to the technique
    local lp_ix
    local usr_ix = -1
    for k = from_k, to_k do
        if interval or mask then
            lp_ix = k
        else
            lp_ix = ix_set[k]
        end
        local ix = lp_ix
        if interval then
            usr_ix = usr_ix + 1
        else
            usr_ix = k
        end
        if not (mask and maskOff(ix_mask[ix])) then
            lower[ix] = new_lower[usr_ix]
            upper[ix] = new_upper[usr_ix]
        end
    end
end

function H.getNumInt(lp)
    local num_int = 0
    if lp.integrality_.n ~= 0 then
        for iCol = 0, lp.num_col_ - 1 do
            if lp.integrality_[iCol] == HighsVarType.kInteger then num_int = num_int + 1 end
        end
    end
    return num_int
end

function H.getLpCosts(lp, from_col, to_col, XcolCost)
    if from_col > to_col then return end
    for col = from_col, to_col do XcolCost[col - from_col] = lp.col_cost_[col] end
end

function H.getLpColBounds(lp, from_col, to_col, XcolLower, XcolUpper)
    if from_col > to_col then return end
    for col = from_col, to_col do
        if XcolLower ~= nil then XcolLower[col - from_col] = lp.col_lower_[col] end
        if XcolUpper ~= nil then XcolUpper[col - from_col] = lp.col_upper_[col] end
    end
end

function H.getLpRowBounds(lp, from_row, to_row, XrowLower, XrowUpper)
    if from_row > to_row then return end
    for row = from_row, to_row do
        if XrowLower ~= nil then XrowLower[row - from_row] = lp.row_lower_[row] end
        if XrowUpper ~= nil then XrowUpper[row - from_row] = lp.row_upper_[row] end
    end
end

-- Get a single coefficient from the matrix
--
-- void getLpMatrixCoefficient(const HighsLp& lp, const HighsInt Xrow, const HighsInt Xcol, double* val):
-- returns val
function H.getLpMatrixCoefficient(lp, Xrow, Xcol)
    local get_el = -1
    for el = lp.a_matrix_.start_[Xcol], lp.a_matrix_.start_[Xcol + 1] - 1 do
        if lp.a_matrix_.index_[el] == Xrow then
            get_el = el
            break
        end
    end
    if get_el < 0 then
        return 0
    else
        return lp.a_matrix_.value_[get_el]
    end
end

-- Methods for reporting an LP, including its row and column data and matrix:
-- the port has no output, so these do nothing (and the static getBoundType,
-- which only serves them, is not here)

-- Report the whole LP
function H.reportLp(log_options, lp, report_level) end

-- Report the LP briefly
function H.reportLpBrief(log_options, lp) end

-- Report the LP dimensions
function H.reportLpDimensions(log_options, lp) end

-- Report the LP objective sense
function H.reportLpObjSense(log_options, lp) end

-- Report the vectors of LP column data
function H.reportLpColVectors(log_options, lp) end

-- Report the vectors of LP row data
function H.reportLpRowVectors(log_options, lp) end

-- Report the LP column-wise matrix
function H.reportLpColMatrix(log_options, lp) end

function H.reportMatrix(log_options, message, num_col, num_nz, start, index, value) end

function H.analyseLp(log_options, lp) end

--------------------------------------------------------------------------
-- Reading: the port's std::ifstream and std::stringstream on a text, with
-- the behaviour of the C++ streams that the readers below rely on. A stream
-- has an end-of-file bit, set when a read runs into the end of the text, and
-- a fail bit, set when a read gets nothing; once either is set, a read does
-- nothing and sets the fail bit.
--
--   in_file:eof()             in_file.eof()
--   in_file:readString()      in_file >> string   nil if nothing was read (the C++ string is left as it was)
--   in_file:readDouble()      in_file >> double   nil if the stream was not good (the variable is left as it
--   in_file:readInt()         in_file >> int      was); 0 if what is there is no number
--   in_file:ignore(n, delim)  in_file.ignore(n, delim)
--   in_file:getline()         std::getline(in_file, line): nil if the stream was not good
--------------------------------------------------------------------------
local Stream = {}
Stream.__index = Stream

function H.istringstream(text)
    return setmetatable({ text = text, pos = 1, eofbit = false, failbit = false }, Stream)
end
local istringstream = H.istringstream

function Stream:eof() return self.eofbit end

function Stream:fail() return self.failbit end

-- std::istream::sentry: false if nothing may be read
local function sentry(self, noskipws)
    if self.eofbit or self.failbit then
        self.failbit = true
        return false
    end
    if not noskipws then
        local next_pos = self.text:find("[^ \t\n\v\f\r]", self.pos)
        if not next_pos then
            self.pos = #self.text + 1
            self.eofbit = true
            self.failbit = true
            return false
        end
        self.pos = next_pos
    end
    return true
end

function Stream:readString()
    if not sentry(self) then return nil end
    local text = self.text
    local from, to = text:find("^[^ \t\n\v\f\r]+", self.pos)
    self.pos = to + 1
    if self.pos > #text then self.eofbit = true end
    return text:sub(from, to)
end

-- The characters the C++ library takes for a number (a sign, digits, one
-- decimal point, an exponent), then their value: 0 and the fail bit if they
-- are no number
local function readNumber(self, integer)
    if not sentry(self) then return nil end
    local text = self.text
    local pos = self.pos
    local from = pos
    local c = text:sub(pos, pos)
    if c == "+" or c == "-" then pos = pos + 1 end
    local found_mantissa, found_dec, found_sci = false, false, false
    while true do
        c = text:sub(pos, pos)
        if c:find("^%d$") then
            found_mantissa = true
        elseif integer then
            break
        elseif c == "." and not found_dec and not found_sci then
            found_dec = true
        elseif (c == "e" or c == "E") and not found_sci and found_mantissa then
            found_sci = true
            local sign = text:sub(pos + 1, pos + 1)
            if sign == "+" or sign == "-" then pos = pos + 1 end
        else
            break
        end
        pos = pos + 1
    end
    self.pos = pos
    if pos > #text then self.eofbit = true end
    local token = text:sub(from, pos - 1)
    if token:sub(1, 1) == "+" then token = token:sub(2) end
    local value = tonumber(token)
    if value == nil then
        self.failbit = true
        return 0
    end
    return value
end

function Stream:readDouble() return readNumber(self, false) end

function Stream:readInt() return readNumber(self, true) end

function Stream:ignore(n, delim)
    if not sentry(self, true) then return end
    local text = self.text
    local length = #text
    local pos = self.pos
    local count = 0
    while count < n and pos <= length and text:sub(pos, pos) ~= delim do
        count = count + 1
        pos = pos + 1
    end
    if pos > length then
        self.eofbit = true
    elseif text:sub(pos, pos) == delim then
        pos = pos + 1
    end
    self.pos = pos
end

function Stream:getline()
    if not sentry(self, true) then return nil end
    local text = self.text
    local newline = text:find("\n", self.pos, true)
    local line
    if newline then
        line = text:sub(self.pos, newline - 1)
        self.pos = newline + 1
    else
        line = text:sub(self.pos)
        self.pos = #text + 1
        self.eofbit = true
        if #line == 0 then self.failbit = true end
    end
    return line
end

-- value_string[std::strspn(value_string.c_str(), kLegalIntegerCharacters)]: is there a
-- character that an integer is not written with?
local function hasIllegalIntegerCharacter(value_string) return value_string:find("[^%+%-0123456789eE]") ~= nil end

-- std::stoi: the integer the string starts with; nil where C++ throws std::invalid_argument
local function stoi(value_string)
    local digits = value_string:match("^%s*([%+%-]?%d+)")
    if not digits then return nil end
    if digits:sub(1, 1) == "+" then digits = digits:sub(2) end
    return tonumber(digits)
end

-- A copy of a HighsSolution or a HighsBasis (`HighsSolution read_solution = solution;`), and the
-- assignment into the caller's own table (`solution = read_solution;`)
local function assignStruct(to, from)
    for key, value in pairs(from) do
        if type(value) == "table" then
            to[key] = vecCopy(value)
        else
            to[key] = value
        end
    end
    return to
end

local function copyStruct(from) return assignStruct(setmetatable({}, getmetatable(from)), from) end

function H.readSolutionFile(filename, options, lp, basis, solution, style)
    local return_status = HighsStatus.kOk
    local log_options = options.log_options
    if style ~= H.kSolutionStyleRaw and style ~= H.kSolutionStyleSparse and style ~= H.kSolutionStylePartial then
        return HighsStatus.kError
    end
    -- std::ifstream in_file(filename); if (in_file.fail()) ...
    local text = H.readFile and H.readFile(filename)
    if not text then return HighsStatus.kError end
    local in_file = istringstream(text)
    local from_method = "readSolutionFile"
    local hash = ""
    local keyword = ""
    local value_string = ""
    local qualifier_string = ""
    local name = ""
    local value = 0
    local num_col = -1
    local num_row = -1
    local lp_num_col = lp.num_col_
    local lp_num_row = lp.num_row_
    local ok
    -- Define identifiers for reading in
    local read_solution = copyStruct(solution)
    local read_basis = copyStruct(basis)
    read_solution:clear()
    read_basis:clear()
    vecResize(read_solution.col_value, lp_num_col)
    vecResize(read_solution.row_value, lp_num_row)
    vecResize(read_solution.col_dual, lp_num_col)
    vecResize(read_solution.row_dual, lp_num_row)
    vecResize(read_basis.col_status, lp_num_col)
    vecResize(read_basis.row_status, lp_num_row)
    local section_name = ""
    ok, section_name = H.readSolutionFileIdIgnoreLineOk(section_name, in_file)
    if not ok then return H.readSolutionFileErrorReturn(in_file) end -- Model (status) or =obj= (value)
    local miplib_sol = section_name == "=obj="
    local have_col_names = lp.col_names_.n == lp_num_col
    local have_row_names = lp.row_names_.n == lp_num_row
    if miplib_sol then
        -- A MIPLIB solution file has nonzero solution values for a subset
        -- of the variables identified by name, so there must be column
        -- names,
        if not have_col_names then return HighsStatus.kError end
    end
    if have_col_names then
        -- Ensure that the col name hash table has been formed
        if lp.col_hash_:size() == 0 then lp.col_hash_:form(lp.col_names_) end
    end
    if have_row_names then
        -- Ensure that the row name hash table has been formed
        if lp.row_hash_:size() == 0 then lp.row_hash_:form(lp.row_names_) end
    end
    local sparse = false
    local partial = false
    if not miplib_sol then
        if not H.readSolutionFileIgnoreLineOk(in_file) then return H.readSolutionFileErrorReturn(in_file) end -- Optimal
        if not H.readSolutionFileIgnoreLineOk(in_file) then return H.readSolutionFileErrorReturn(in_file) end --
        -- # Primal solution values
        if not H.readSolutionFileIgnoreLineOk(in_file) then return H.readSolutionFileErrorReturn(in_file) end
        ok, keyword = H.readSolutionFileKeywordLineOk(keyword, in_file)
        if not ok then return H.readSolutionFileErrorReturn(in_file) end
        -- Read in the primal solution values: return warning if there is none
        if keyword == "None" then
            return H.readSolutionFileReturn(HighsStatus.kWarning, solution, basis, read_solution, read_basis, in_file)
        end
        -- If there are primal solution values then keyword is the status
        -- and the next line is objective
        if not H.readSolutionFileIgnoreLineOk(in_file) then return H.readSolutionFileErrorReturn(in_file) end -- EOL
        -- Objective
        if not H.readSolutionFileIgnoreLineOk(in_file) then return H.readSolutionFileErrorReturn(in_file) end
        -- Next line, possibly after ignoring lines giving the
        -- "Objective_bound"and "MIP_rel_gap", should be "# Columns",
        -- correct number and possibly a qualifier string, so can't be
        -- read (easily) as a std::ifstream
        local column_section_line
        while true do
            column_section_line = in_file:getline() or ""
            local column_section_line_ss = istringstream(column_section_line)
            ok, hash, keyword, value_string, num_col, qualifier_string =
                H.readSolutionFileColumnHeaderLineOk(num_col, column_section_line_ss)
            if ok then
                -- "# Columns" has been read correctly, so break
                break
            end
            -- If # hasn't been read and is "Objective_bound" or
            -- "MIP_rel_gap", look at the next line
            if not (hash ~= "#" and (hash == "Objective_bound" or hash == "MIP_rel_gap")) then
                -- Something illegal has been read, or the file has ended
                -- after the objective line (#3499) - which is perversely
                -- invalid
                return H.readSolutionFileErrorReturn(in_file)
            end
        end
        -- The default style parameter is kSolutionStyleRaw, and this
        -- still allows sparse or partial files to be read. Recognise
        -- sparse or partial files from num_col <= 0, where sparse is the
        -- default (for back-compatibility). Doesn't matter if num_col =
        -- 0, since there's nothing to read either way
        sparse = num_col <= 0
        partial = num_col <= 0 and qualifier_string == H.kHighsPartialString
        if partial then sparse = false end
        if sparse or partial then
            num_col = -num_col
        else
            if num_col ~= lp_num_col then return H.readSolutionFileErrorReturn(in_file) end
        end
    end
    local is_col = true
    local iCol = 0
    if miplib_sol then
        local num_value = 0
        vecAssign(read_solution.col_value, lp_num_col, 0)
        while true do
            -- Only false return is for encountering EOF
            ok, name, value = H.readSolutionFileIdDoubleLineOk(name, value, in_file)
            if not ok then break end
            return_status, iCol = H.getIndexFromName(log_options, from_method, is_col, name, lp.col_hash_,
                lp.col_names_)
            if return_status ~= HighsStatus.kOk then return return_status end
            read_solution.col_value[iCol] = value
            num_value = num_value + 1
            if in_file:eof() then break end
        end
    elseif sparse or partial then
        vecAssign(read_solution.col_value, lp_num_col, sparse and 0.0 or H.kHighsUndefined)
        for iX = 0, num_col - 1 do
            -- Each line should be a column name, a value and possibly an
            -- index - which is used if the model has no column names
            local column_section_line = in_file:getline() or ""
            local column_section_line_ss = istringstream(column_section_line)
            if #column_section_line == 0 then return H.readSolutionFileErrorReturn(in_file) end
            ok, name, value, iCol = H.readSolutionFileColumnLineOk(name, value, iCol, column_section_line_ss)
            if not ok then return H.readSolutionFileErrorReturn(in_file) end
            if have_col_names then
                -- Use the column name if possible
                return_status, iCol = H.getIndexFromName(log_options, from_method, is_col, name, lp.col_hash_,
                    lp.col_names_)
                if return_status ~= HighsStatus.kOk then return return_status end
            elseif iCol < 0 then
                -- No column names or index, so cannot assign the value
                return H.readSolutionFileErrorReturn(in_file)
            end
            read_solution.col_value[iCol] = value
        end
    else
        for iX = 0, num_col - 1 do
            ok, name, value = H.readSolutionFileIdDoubleLineOk(name, value, in_file)
            if not ok then return H.readSolutionFileErrorReturn(in_file) end
            if have_col_names then
                -- Use the column name if possible
                return_status, iCol = H.getIndexFromName(log_options, from_method, is_col, name, lp.col_hash_,
                    lp.col_names_)
                if return_status ~= HighsStatus.kOk then return return_status end
            else
                -- Have to assume column solution values are in the right order
                iCol = iX
            end
            read_solution.col_value[iCol] = value
        end
    end
    read_solution.value_valid = true
    if miplib_sol or sparse or partial then
        -- MIPLIB, sparse and partial format only have column values, so
        -- compute the row values and return
        if H.calculateRowValuesQuad(lp, read_solution.col_value, read_solution.row_value) ~= HighsStatus.kOk then
            return H.readSolutionFileErrorReturn(in_file)
        end
        return H.readSolutionFileReturn(HighsStatus.kOk, solution, basis, read_solution, read_basis, in_file)
    end
    -- Read in the row values: OK to have none, otherwise next line
    -- should be "Rows" and correct number
    ok, hash, keyword, value_string, num_row = H.readSolutionFileHashKeywordIntLineOk(num_row, in_file)
    if not ok then
        -- Compute the row values since there are none to read
        if H.calculateRowValuesQuad(lp, read_solution.col_value, read_solution.row_value) ~= HighsStatus.kOk then
            return H.readSolutionFileErrorReturn(in_file)
        end
        return H.readSolutionFileReturn(HighsStatus.kOk, solution, basis, read_solution, read_basis, in_file)
    end
    -- OK to read from a file with different number of rows, since the
    -- primal solution is all that's important. For example, see #1284,
    -- where the user is solving a sequence of MIPs with the same number
    -- of variables, but increasing numbers of constraints, and wants to
    -- used the solution from one MIP as the starting solution for the
    -- next.
    local iRow = 0
    local num_row_ok = num_row == lp_num_row
    is_col = false
    for iX = 0, num_row - 1 do
        ok, name, value = H.readSolutionFileIdDoubleLineOk(name, value, in_file)
        if not ok then return H.readSolutionFileErrorReturn(in_file) end
        if num_row_ok then
            if have_row_names then
                -- Use the row name if possible
                return_status, iRow = H.getIndexFromName(log_options, from_method, is_col, name, lp.row_hash_,
                    lp.row_names_)
                if return_status ~= HighsStatus.kOk then return return_status end
            else
                -- Have to assume row solution values are in the right order
                iRow = iX
            end
            read_solution.row_value[iRow] = value
        end
    end
    if not num_row_ok then
        -- Calculate the row values
        if H.calculateRowValuesQuad(lp, read_solution.col_value, read_solution.row_value) ~= HighsStatus.kOk then
            return H.readSolutionFileErrorReturn(in_file)
        end
    end
    -- OK to have no EOL
    if not H.readSolutionFileIgnoreLineOk(in_file) then
        return H.readSolutionFileReturn(HighsStatus.kOk, solution, basis, read_solution, read_basis, in_file) -- EOL
    end
    -- OK to have no blank line
    if not H.readSolutionFileIgnoreLineOk(in_file) then
        return H.readSolutionFileReturn(HighsStatus.kOk, solution, basis, read_solution, read_basis, in_file) --
    end
    -- OK to have no reference to dual solution values
    if not H.readSolutionFileIgnoreLineOk(in_file) then
        -- # Dual solution values
        return H.readSolutionFileReturn(HighsStatus.kOk, solution, basis, read_solution, read_basis, in_file)
    end
    -- If there's a reference to dual solution values, there's a keyword
    -- to indicate their status
    ok, keyword = H.readSolutionFileKeywordLineOk(keyword, in_file)
    if not ok then return H.readSolutionFileErrorReturn(in_file) end
    if keyword ~= "None" then
        if not H.readSolutionFileIgnoreLineOk(in_file) then return H.readSolutionFileErrorReturn(in_file) end -- EOL
        -- Next line should be "Columns" and correct number
        ok, hash, keyword, value_string, num_col = H.readSolutionFileHashKeywordIntLineOk(num_col, in_file)
        if not ok then
            return H.readSolutionFileReturn(HighsStatus.kOk, solution, basis, read_solution, read_basis, in_file)
        end
        local value = 0
        is_col = true
        for iX = 0, num_col - 1 do
            ok, name, value = H.readSolutionFileIdDoubleLineOk(name, value, in_file)
            if not ok then return H.readSolutionFileErrorReturn(in_file) end
            if have_col_names then
                -- Use the column name if possible
                return_status, iCol = H.getIndexFromName(log_options, from_method, is_col, name, lp.col_hash_,
                    lp.col_names_)
                if return_status ~= HighsStatus.kOk then return return_status end
            else
                -- Have to assume column dual values are in the right order
                iCol = iX
            end
            read_solution.col_dual[iCol] = value
        end
        -- Read in the col dual values: next line should be "Rows" and correct
        -- number (which the original reads into num_col: the loop is over num_row)
        ok, hash, keyword, value_string, num_col = H.readSolutionFileHashKeywordIntLineOk(num_col, in_file)
        if not ok then
            return H.readSolutionFileReturn(HighsStatus.kOk, solution, basis, read_solution, read_basis, in_file)
        end
        is_col = false
        for iX = 0, num_row - 1 do
            ok, name, value = H.readSolutionFileIdDoubleLineOk(name, value, in_file)
            if not ok then return H.readSolutionFileErrorReturn(in_file) end
            if have_row_names then
                -- Use the row name if possible
                return_status, iRow = H.getIndexFromName(log_options, from_method, is_col, name, lp.row_hash_,
                    lp.row_names_)
                if return_status ~= HighsStatus.kOk then return return_status end
            else
                -- Have to assume row dual values are in the right order
                iRow = iX
            end
            read_solution.row_dual[iRow] = value
        end
    end
    -- OK to have no EOL
    if not H.readSolutionFileIgnoreLineOk(in_file) then
        return H.readSolutionFileReturn(HighsStatus.kOk, solution, basis, read_solution, read_basis, in_file) -- EOL
    end
    -- OK to have no blank line
    if not H.readSolutionFileIgnoreLineOk(in_file) then
        return H.readSolutionFileReturn(HighsStatus.kOk, solution, basis, read_solution, read_basis, in_file) --
    end
    -- OK to have no reference to basis
    if not H.readSolutionFileIgnoreLineOk(in_file) then
        return H.readSolutionFileReturn(HighsStatus.kOk, solution, basis, read_solution, read_basis, in_file) -- # Basis
    end
    local basis_read_status = H.readBasisStream(log_options, lp, read_basis, in_file)
    -- Return with basis read status
    return H.readSolutionFileReturn(basis_read_status, solution, basis, read_solution, read_basis, in_file)
end

-- (in_file.close(): nothing to close)
function H.readSolutionFileErrorReturn(in_file) return HighsStatus.kError end

function H.readSolutionFileReturn(status, solution, basis, read_solution, read_basis, in_file)
    if status ~= HighsStatus.kOk then return status end
    -- solution = read_solution; basis = read_basis; (into the caller's tables)
    assignStruct(solution, read_solution)
    assignStruct(basis, read_basis)
    return HighsStatus.kOk
end

function H.readSolutionFileIgnoreLineOk(in_file)
    if in_file:eof() then return false end
    in_file:ignore(H.kMaxLineLength, "\n")
    return true
end

-- bool readSolutionFileKeywordLineOk(std::string& keyword, std::ifstream& in_file): returns ok, keyword
function H.readSolutionFileKeywordLineOk(keyword, in_file)
    if in_file:eof() then return false, keyword end
    keyword = in_file:readString() or keyword
    return true, keyword
end

-- bool readSolutionFileHashKeywordIntLineOk(std::string& hash, std::string& keyword, std::string& value_string,
--                                           HighsInt& value, std::ifstream& in_file):
-- returns ok, hash, keyword, value_string, value
function H.readSolutionFileHashKeywordIntLineOk(value, in_file)
    local hash = ""
    local keyword = ""
    local value_string = ""
    -- Read the hash symbol
    if in_file:eof() then return false, hash, keyword, value_string, value end
    hash = in_file:readString() or hash -- #
    if hash ~= "#" then return false, hash, keyword, value_string, value end
    -- Read the keyword
    if in_file:eof() then return false, hash, keyword, value_string, value end
    keyword = in_file:readString() or keyword -- keyword
    -- Read the value
    if in_file:eof() then return false, hash, keyword, value_string, value end
    -- Read as a string, and then check it only contains digits
    value_string = in_file:readString() or value_string
    if hasIllegalIntegerCharacter(value_string) then return false, hash, keyword, value_string, value end
    local integer = stoi(value_string) -- integer value
    -- (where there is no integer to read, std::stoi throws: here the line is not OK)
    if integer == nil then return false, hash, keyword, value_string, value end
    value = integer
    return true, hash, keyword, value_string, value
end

-- bool readSolutionFileColumnHeaderLineOk(std::string& hash, std::string& keyword, std::string& value_string,
--                                         HighsInt& value, std::string& qualifier_string,
--                                         std::stringstream& column_section_line_ss):
-- returns ok, hash, keyword, value_string, value, qualifier_string
function H.readSolutionFileColumnHeaderLineOk(value, column_section_line_ss)
    local hash = ""
    local keyword = ""
    local value_string = ""
    local qualifier_string = ""
    -- Read the hash symbol
    if column_section_line_ss:eof() then return false, hash, keyword, value_string, value, qualifier_string end
    hash = column_section_line_ss:readString() or hash -- #
    if hash ~= "#" then return false, hash, keyword, value_string, value, qualifier_string end
    -- Read the keyword
    if column_section_line_ss:eof() then return false, hash, keyword, value_string, value, qualifier_string end
    keyword = column_section_line_ss:readString() or keyword -- keyword
    -- Read the value
    if column_section_line_ss:eof() then return false, hash, keyword, value_string, value, qualifier_string end
    -- Read as a string, and then check it only contains digits
    value_string = column_section_line_ss:readString() or value_string
    if hasIllegalIntegerCharacter(value_string) then
        return false, hash, keyword, value_string, value, qualifier_string
    end
    local integer = stoi(value_string) -- integer value
    -- (where there is no integer to read, std::stoi throws: here the line is not OK)
    if integer == nil then return false, hash, keyword, value_string, value, qualifier_string end
    value = integer
    -- See whether there is a qualifier string
    if not column_section_line_ss:eof() then
        qualifier_string = column_section_line_ss:readString() or qualifier_string
        qualifier_string = qualifier_string:lower()
        if qualifier_string ~= H.kHighsSparseString and qualifier_string ~= H.kHighsPartialString then
            qualifier_string = ""
        end
    end
    return true, hash, keyword, value_string, value, qualifier_string
end

-- bool readSolutionFileColumnLineOk(std::string& id, double& value, HighsInt& index,
--                                   std::stringstream& column_section_line_ss): returns ok, id, value, index
function H.readSolutionFileColumnLineOk(id, value, index, column_section_line_ss)
    if column_section_line_ss:eof() then return false, id, value, index end
    id = column_section_line_ss:readString() or id -- Id
    if column_section_line_ss:eof() then return false, id, value, index end
    local read_value = column_section_line_ss:readDouble() -- double value
    if read_value ~= nil then value = read_value end
    -- See whether there is an index
    index = -1
    if not column_section_line_ss:eof() then
        -- Read as a string, and then check it only contains digits
        local index_string = column_section_line_ss:readString() or ""
        if hasIllegalIntegerCharacter(index_string) then return false, id, value, index end
        local integer = stoi(index_string)
        -- (where there is no integer to read, std::stoi throws: here the line is not OK)
        if integer == nil then return false, id, value, index end
        index = integer
    end
    return true, id, value, index
end

-- bool readSolutionFileIdIgnoreLineOk(std::string& id, std::ifstream& in_file): returns ok, id
function H.readSolutionFileIdIgnoreLineOk(id, in_file)
    if in_file:eof() then return false, id end
    id = in_file:readString() or id -- Id
    in_file:ignore(H.kMaxLineLength, "\n")
    return true, id
end

-- bool readSolutionFileIdDoubleLineOk(std::string& id, double& value, std::ifstream& in_file):
-- returns ok, id, value
function H.readSolutionFileIdDoubleLineOk(id, value, in_file)
    if in_file:eof() then return false, id, value end
    id = in_file:readString() or id -- Id
    if in_file:eof() then return false, id, value end
    local read_value = in_file:readDouble() -- double value
    if read_value ~= nil then value = read_value end
    return true, id, value
end

-- void assessColPrimalSolution(..., double& col_infeasibility, double& integer_infeasibility):
-- returns col_infeasibility, integer_infeasibility
function H.assessColPrimalSolution(assess_as_mip, options, primal, lower, upper, type)
    local kPrimalFeasibilityTolerance = assess_as_mip and options.mip_feasibility_tolerance or
        options.primal_feasibility_tolerance
    -- @primal_infeasibility calculation
    local col_infeasibility = 0
    if primal < lower - kPrimalFeasibilityTolerance then
        col_infeasibility = lower - primal
    elseif primal > upper + kPrimalFeasibilityTolerance then
        col_infeasibility = primal - upper
    end
    local integer_infeasibility = 0
    if assess_as_mip then
        if type == HighsVarType.kInteger or type == HighsVarType.kSemiInteger then
            integer_infeasibility = (H.fractionality(primal))
            if integer_infeasibility <= options.mip_feasibility_tolerance then integer_infeasibility = 0 end
        end
        if col_infeasibility > 0 and (type == HighsVarType.kSemiContinuous or type == HighsVarType.kSemiInteger) then
            -- Semi-variables at zero will have positive col infeasibility,
            -- so possibly zero this
            if math_abs(primal) <= options.mip_feasibility_tolerance then col_infeasibility = 0 end
            -- If there is (still) column infeasibility due to value being
            -- off zero or below lower bound, then this counts as an integer
            -- infeasibility
            if col_infeasibility ~= 0 and primal < upper then
                integer_infeasibility = stdmax(col_infeasibility, integer_infeasibility)
            end
        end
    end
    return col_infeasibility, integer_infeasibility
end

-- Determine validity, primal feasibility and (when relevant) integer
-- feasibility of a solution
--
-- HighsStatus assessLpPrimalSolution(message, options, lp, solution, bool& valid, bool& integral,
--                                    bool& feasible): returns status, valid, integral, feasible
function H.assessLpPrimalSolution(message, options, lp, solution)
    local valid = false
    local integral = false
    local feasible = false

    local num_col_infeasibilities = 0
    local max_col_infeasibility = 0
    local sum_col_infeasibilities = 0
    local num_integer_infeasibilities = 0
    local max_integer_infeasibility = 0
    local sum_integer_infeasibilities = 0
    local num_row_infeasibilities = 0
    local max_row_infeasibility = 0
    local sum_row_infeasibilities = 0
    local num_row_residuals = 0
    local max_row_residual = 0
    local sum_row_residuals = 0
    local kRowResidualTolerance = options.primal_feasibility_tolerance -- 1e-12;
    local assess_as_mip = lp:isMip() and not options.solve_relaxation
    local kPrimalFeasibilityTolerance = assess_as_mip and options.mip_feasibility_tolerance or
        options.primal_feasibility_tolerance
    -- (the original logs a header and a line for each infeasibility or
    -- residual that is more than twice the largest so far)
    local row_value = vecNew(lp.num_row_, 0)
    local have_integrality = (lp.integrality_.n ~= 0)
    if not solution.value_valid then return HighsStatus.kError, valid, integral, feasible end
    for iCol = 0, lp.num_col_ - 1 do
        local primal = solution.col_value[iCol]
        local lower = lp.col_lower_[iCol]
        local upper = lp.col_upper_[iCol]
        local type = have_integrality and lp.integrality_[iCol] or HighsVarType.kContinuous
        local col_infeasibility, integer_infeasibility = H.assessColPrimalSolution(assess_as_mip, options, primal,
            lower, upper, type)
        if col_infeasibility > 0 then
            if col_infeasibility > kPrimalFeasibilityTolerance then
                num_col_infeasibilities = num_col_infeasibilities + 1
            end
            max_col_infeasibility = stdmax(col_infeasibility, max_col_infeasibility)
            sum_col_infeasibilities = sum_col_infeasibilities + col_infeasibility
        end
        if integer_infeasibility > 0 then
            if integer_infeasibility > options.mip_feasibility_tolerance then
                num_integer_infeasibilities = num_integer_infeasibilities + 1
            end
            max_integer_infeasibility = stdmax(integer_infeasibility, max_integer_infeasibility)
            sum_integer_infeasibilities = sum_integer_infeasibilities + integer_infeasibility
        end
    end
    local return_status = H.calculateRowValuesQuad(lp, solution.col_value, row_value)
    if return_status ~= HighsStatus.kOk then return return_status, valid, integral, feasible end
    for iRow = 0, lp.num_row_ - 1 do
        local primal = solution.row_value[iRow]
        local lower = lp.row_lower_[iRow]
        local upper = lp.row_upper_[iRow]
        -- @primal_infeasibility calculation
        local row_infeasibility = 0
        if primal < lower - kPrimalFeasibilityTolerance then
            row_infeasibility = lower - primal
        elseif primal > upper + kPrimalFeasibilityTolerance then
            row_infeasibility = primal - upper
        end
        if row_infeasibility > 0 then
            if row_infeasibility > kPrimalFeasibilityTolerance then
                num_row_infeasibilities = num_row_infeasibilities + 1
            end
            max_row_infeasibility = stdmax(row_infeasibility, max_row_infeasibility)
            sum_row_infeasibilities = sum_row_infeasibilities + row_infeasibility
        end
        local row_residual = math_abs(primal - row_value[iRow])
        if row_residual > kRowResidualTolerance then
            num_row_residuals = num_row_residuals + 1
        else
            row_residual = 0
        end
        max_row_residual = stdmax(row_residual, max_row_residual)
        sum_row_residuals = sum_row_residuals + row_residual
    end
    valid = num_row_residuals == 0
    integral = valid and num_integer_infeasibilities == 0
    feasible = valid and num_col_infeasibilities == 0 and num_integer_infeasibilities == 0 and
        num_row_infeasibilities == 0
    local warning = not (integral and feasible)
    if not warning then return HighsStatus.kOk, valid, integral, feasible end
    return HighsStatus.kWarning, valid, integral, feasible
end

function H.writeBasisFile(file, options, lp, basis)
    local log_options = options.log_options
    local highsFprintfString, highsFormatToString = H.highsFprintfString, H.highsFormatToString
    -- Basis version line
    highsFprintfString(file, log_options, highsFormatToString("HiGHS_basis_file %s\n", H.kHighsBasisFileV2))
    -- Basis validity line
    if basis.valid == false then
        highsFprintfString(file, log_options, highsFormatToString("None\n"))
        return
    end
    highsFprintfString(file, log_options, highsFormatToString("Valid\n"))
    -- Column count line
    highsFprintfString(file, log_options, highsFormatToString("# Columns %d\n", lp.num_col_))
    for iCol = 0, lp.num_col_ - 1 do
        local name = lp.col_names_[iCol]
        highsFprintfString(file, log_options, highsFormatToString("%s %d\n", name, basis.col_status[iCol]))
    end
    -- Row count line
    highsFprintfString(file, log_options, highsFormatToString("# Rows %d\n", lp.num_row_))
    for iRow = 0, lp.num_row_ - 1 do
        local name = lp.row_names_[iRow]
        highsFprintfString(file, log_options, highsFormatToString("%s %d\n", name, basis.row_status[iRow]))
    end
end

-- HighsStatus getIndexFromName(log_options, from_method, is_column, name, HighsNameHash& name_hash,
--                              HighsInt& index, names): returns status, index
function H.getIndexFromName(log_options, from_method, is_column, name, name_hash, names)
    local index
    local function nameIsUnique()
        local search = name_hash.name2index[name]
        if search == nil then return false end
        if search < 0 then return false end
        index = search
        return true
    end
    if not nameIsUnique() then return HighsStatus.kError, index end
    if names[index] ~= name then
        -- If index has been used to store a duplication count that has
        -- been reduced to zero, then index will be zero, so is unlikely
        -- to be the index of name: name2index must be reformed
        name_hash:form(names)
        local name_is_unique = nameIsUnique()
        -- If name must be found and not duplicate, since these cases
        -- would have been handled after first call to nameIsUnique
        if not name_is_unique then return HighsStatus.kError, index end
        local index_ok = names[index] == name
        if not index_ok then return HighsStatus.kError, index end
    end
    return HighsStatus.kOk, index
end

function H.readBasisFile(log_options, lp, basis, filename)
    -- Opens a basis file as an ifstream
    local return_status = HighsStatus.kOk
    local text = H.readFile and H.readFile(filename)
    if text then
        local in_file = istringstream(text)
        return_status = H.readBasisStream(log_options, lp, basis, in_file)
    else
        return_status = HighsStatus.kError
    end
    return return_status
end

function H.readBasisStream(log_options, lp, basis, in_file)
    -- (a text is taken as the stream on it)
    if type(in_file) == "string" then in_file = istringstream(in_file) end
    -- Reads a basis as an ifstream, returning an error if what's read is
    -- inconsistent with the sizes of the HighsBasis passed in
    local return_status = HighsStatus.kOk
    local call_status = HighsStatus.kOk
    local from_method = "readBasisStream"
    local string_highs = in_file:readString() or ""
    local string_version = in_file:readString() or ""
    local v1 = string_version == H.kHighsBasisFileV1
    local v2 = string_version == H.kHighsBasisFileV2
    local have_col_names = lp.col_names_.n == lp.num_col_
    local have_row_names = lp.row_names_.n == lp.num_row_
    if have_col_names then
        -- Ensure that the col name hash table has been formed
        if lp.col_hash_:size() == 0 then lp.col_hash_:form(lp.col_names_) end
    end
    if have_row_names then
        -- Ensure that the row name hash table has been formed
        if lp.row_hash_:size() == 0 then lp.row_hash_:form(lp.row_names_) end
    end
    if v1 or v2 then
        if v1 then
            -- Ability to read v1 basis files is deprecated
            return_status = HighsStatus.kWarning
        end
        local keyword = in_file:readString() or ""
        if keyword == "None" then
            basis.valid = false
            return return_status
        end
        local basis_num_col = basis.col_status.n
        local basis_num_row = basis.row_status.n
        -- (int_status, name, num_col and num_row are not initialised in the
        -- original: where nothing can be read they keep what they had)
        local int_status = 0
        local name = ""
        local num_col, num_row = 0, 0
        -- Read in the columns section
        keyword = in_file:readString() or keyword
        keyword = in_file:readString() or keyword
        num_col = in_file:readInt() or num_col
        if num_col ~= basis_num_col then return HighsStatus.kError end
        local is_column = true
        if v1 then
            for iCol = 0, num_col - 1 do
                int_status = in_file:readInt() or int_status
                basis.col_status[iCol] = int_status
            end
        else
            local iCol
            for iX = 0, num_col - 1 do
                name = in_file:readString() or name
                int_status = in_file:readInt() or int_status
                if have_col_names then
                    -- Use the column name if possible
                    call_status, iCol = H.getIndexFromName(log_options, from_method, is_column, name, lp.col_hash_,
                        lp.col_names_)
                    if call_status ~= HighsStatus.kOk then return call_status end
                else
                    -- Have to assume column basis status are in the right order
                    iCol = iX
                end
                basis.col_status[iCol] = int_status
            end
        end
        -- Read in the rows section
        keyword = in_file:readString() or keyword
        keyword = in_file:readString() or keyword
        num_row = in_file:readInt() or num_row
        if num_row ~= basis_num_row then return HighsStatus.kError end
        is_column = false
        if v1 then
            for iRow = 0, num_row - 1 do
                int_status = in_file:readInt() or int_status
                basis.row_status[iRow] = int_status
            end
        else
            local iRow
            for iX = 0, num_row - 1 do
                name = in_file:readString() or name
                int_status = in_file:readInt() or int_status
                if have_row_names then
                    -- Use the row name if possible
                    call_status, iRow = H.getIndexFromName(log_options, from_method, is_column, name, lp.row_hash_,
                        lp.row_names_)
                    if call_status ~= HighsStatus.kOk then return call_status end
                else
                    -- Have to assume row solution values are in the right order
                    iRow = iX
                end
                basis.row_status[iRow] = int_status
            end
        end
    else
        return_status = HighsStatus.kError
    end
    return return_status
end

function H.calculateColDualsQuad(lp, solution)
    local correct_size = solution.row_dual.n == lp.num_row_
    local is_colwise = lp.a_matrix_:isColwise()
    local data_error = not correct_size or not is_colwise
    if data_error then return HighsStatus.kError end

    -- std::vector<HighsCDouble> col_dual_quad: each entry is complete before the next is begun
    local a_matrix_ = lp.a_matrix_
    local start_, index_, value_ = a_matrix_.start_, a_matrix_.index_, a_matrix_.value_
    local row_dual = solution.row_dual
    local col_dual_quad = vec()
    local term = HighsCDouble.new(0.0)
    for col = 0, lp.num_col_ - 1 do
        local quad = HighsCDouble.new(0.0)
        for i = start_[col], start_[col + 1] - 1 do
            local row = index_[i]
            -- col_dual_quad[col] += static_cast<HighsCDouble>(solution.row_dual[row]) * lp.a_matrix_.value_[i];
            term.hi, term.lo = row_dual[row], 0.0
            term:mul(value_[i])
            quad:add(term)
        end
        quad:add(lp.col_cost_[col])
        col_dual_quad[col] = quad
    end

    -- assign quad values to double vector
    vecResize(solution.col_dual, lp.num_col_)
    for col = 0, lp.num_col_ - 1 do solution.col_dual[col] = col_dual_quad[col]:double() end

    return HighsStatus.kOk
end

-- HighsStatus calculateRowValuesQuad(const HighsLp& lp, const std::vector<double>& col_value,
--                                    std::vector<double>& row_value, const HighsInt report_row = -1);
-- HighsStatus calculateRowValuesQuad(const HighsLp& lp, HighsSolution& solution, const HighsInt report_row = -1);
function H.calculateRowValuesQuad(lp, col_value, row_value, report_row)
    if col_value.col_value ~= nil then
        local solution = col_value
        report_row = row_value
        return H.calculateRowValuesQuad(lp, solution.col_value, solution.row_value, report_row)
    end
    local correct_size = col_value.n == lp.num_col_
    local is_colwise = lp.a_matrix_:isColwise()
    local data_error = not correct_size or not is_colwise
    if data_error then return HighsStatus.kError end

    local a_matrix_ = lp.a_matrix_
    local start_, index_, value_ = a_matrix_.start_, a_matrix_.index_, a_matrix_.value_
    local row_value_quad = vec()
    for row = 0, lp.num_row_ - 1 do row_value_quad[row] = HighsCDouble.new(0.0) end
    local term = HighsCDouble.new(0.0)
    for col = 0, lp.num_col_ - 1 do
        if col % 64 == 63 then H.tick() end -- (the port's yield point)
        for i = start_[col], start_[col + 1] - 1 do
            local row = index_[i]
            -- row_value_quad[row] += static_cast<HighsCDouble>(col_value[col]) * lp.a_matrix_.value_[i];
            term.hi, term.lo = col_value[col], 0.0
            term:mul(value_[i])
            row_value_quad[row]:add(term)
            -- (if row == report_row the original prints the contribution)
        end
    end

    -- assign quad values to double vector
    vecResize(row_value, lp.num_row_)
    for row = 0, lp.num_row_ - 1 do row_value[row] = row_value_quad[row]:double() end

    return HighsStatus.kOk
end

function H.isColDataNull(log_options, usr_col_cost, usr_col_lower, usr_col_upper)
    local null_data = false
    null_data = H.doubleUserDataNotNull(log_options, usr_col_cost, "column costs") or null_data
    null_data = H.doubleUserDataNotNull(log_options, usr_col_lower, "column lower bounds") or null_data
    null_data = H.doubleUserDataNotNull(log_options, usr_col_upper, "column upper bounds") or null_data
    return null_data
end

function H.isRowDataNull(log_options, usr_row_lower, usr_row_upper)
    local null_data = false
    null_data = H.doubleUserDataNotNull(log_options, usr_row_lower, "row lower bounds") or null_data
    null_data = H.doubleUserDataNotNull(log_options, usr_row_upper, "row upper bounds") or null_data
    return null_data
end

function H.isMatrixDataNull(log_options, usr_matrix_start, usr_matrix_index, usr_matrix_value)
    local null_data = false
    null_data = H.intUserDataNotNull(log_options, usr_matrix_start, "matrix starts") or null_data
    null_data = H.intUserDataNotNull(log_options, usr_matrix_index, "matrix indices") or null_data
    null_data = H.doubleUserDataNotNull(log_options, usr_matrix_value, "matrix values") or null_data
    return null_data
end

function H.reportPresolveReductions(log_options, presolve_status, lp, presolved_lp)
    local HighsPresolveStatus = H.HighsPresolveStatus
    local num_col_from = lp.num_col_
    local num_row_from = lp.num_row_
    local num_nz_from = lp:numNz()
    local num_col_to = 0
    local num_row_to = 0
    local num_nz_to = 0
    local message = ""

    if presolve_status == HighsPresolveStatus.kNotPresolved or presolve_status == HighsPresolveStatus.kInfeasible or
        presolve_status == HighsPresolveStatus.kUnboundedOrInfeasible then
        return
    elseif presolve_status == HighsPresolveStatus.kNotReduced then
        num_col_to = num_col_from
        num_row_to = num_row_from
        num_nz_to = num_nz_from
        message = "- Not reduced"
    elseif presolve_status == HighsPresolveStatus.kReduced or presolve_status == HighsPresolveStatus.kTimeout then
        num_col_to = presolved_lp.num_col_
        num_row_to = presolved_lp.num_row_
        num_nz_to = presolved_lp:numNz()
        message = presolve_status == HighsPresolveStatus.kTimeout and "- Timeout" or ""
    elseif presolve_status == HighsPresolveStatus.kReducedToEmpty then
        num_col_to = 0
        num_row_to = 0
        num_nz_to = 0
        message = "- Reduced to empty"
    else
        -- kOutOfMemory, kException or kMatrixValueError
        return
    end
    local nz_sign_char = "-"
    local delta_nz = num_nz_from - num_nz_to
    if num_nz_to > num_nz_from then
        delta_nz = -delta_nz
        nz_sign_char = "+"
    end
    H.highsLogUser(log_options, H.HighsLogType.kInfo,
        "Presolve reductions: rows %d(-%d); columns %d(-%d); nonzeros %d(%s%d) %s\n",
        num_row_to, (num_row_from - num_row_to), num_col_to,
        (num_col_from - num_col_to), num_nz_to, nz_sign_char, delta_nz, message)
end

function H.isLessInfeasibleDSECandidate(log_options, lp)
    local max_col_num_en = -1
    local max_allowed_col_num_en = 24
    local max_assess_col_num_en = math_max(9, max_allowed_col_num_en)
    local max_average_col_num_en = 6
    local col_length_k = vecNew(1 + max_assess_col_num_en, 0)
    local LiDSE_candidate = true
    for col = 0, lp.num_col_ - 1 do
        -- Check limit on number of entries in the column has not been breached
        local col_num_en = lp.a_matrix_.start_[col + 1] - lp.a_matrix_.start_[col]
        max_col_num_en = math_max(col_num_en, max_col_num_en)
        if col_num_en > max_assess_col_num_en then return false end
        col_length_k[col_num_en] = col_length_k[col_num_en] + 1
        for en = lp.a_matrix_.start_[col], lp.a_matrix_.start_[col + 1] - 1 do
            local value = lp.a_matrix_.value_[en]
            -- All nonzeros must be +1 or -1
            if math_abs(value) ~= 1 then return false end
        end
    end
    local average_col_num_en = lp.a_matrix_.start_[lp.num_col_]
    average_col_num_en = average_col_num_en / lp.num_col_
    LiDSE_candidate = LiDSE_candidate and average_col_num_en <= max_average_col_num_en
    return LiDSE_candidate
end

function H.withoutSemiVariables(lp_, solution, mip_feasibility_tolerance)
    local lp = lp_:copy()
    local num_col = lp.num_col_
    local num_row = lp.num_row_
    local num_semi_variables = 0
    for iCol = 0, num_col - 1 do
        if lp.integrality_[iCol] == HighsVarType.kSemiContinuous or
            lp.integrality_[iCol] == HighsVarType.kSemiInteger then
            num_semi_variables = num_semi_variables + 1
        end
    end
    -- Insert spaces for index/value of new coefficients for
    -- semi-variables
    local start = lp.a_matrix_.start_
    local index = lp.a_matrix_.index_
    local value = lp.a_matrix_.value_
    local num_nz = start[num_col]
    local new_num_nz = num_nz + 2 * num_semi_variables
    local new_el = new_num_nz
    vecResize(index, new_num_nz)
    vecResize(value, new_num_nz)
    for iCol = num_col - 1, 0, -1 do
        local from_el = start[iCol + 1] - 1
        start[iCol + 1] = new_el
        if lp.integrality_[iCol] == HighsVarType.kSemiContinuous or
            lp.integrality_[iCol] == HighsVarType.kSemiInteger then
            new_el = new_el - 2
        end
        for iEl = from_el, start[iCol], -1 do
            new_el = new_el - 1
            index[new_el] = index[iEl]
            value[new_el] = value[iEl]
        end
    end
    -- Insert the new coefficients for semi-variables
    local row_num = num_row
    for iCol = 0, num_col - 1 do
        if lp.integrality_[iCol] == HighsVarType.kSemiContinuous or
            lp.integrality_[iCol] == HighsVarType.kSemiInteger then
            local iEl = start[iCol + 1] - 2
            index[iEl] = row_num
            row_num = row_num + 1
            value[iEl] = 1
            iEl = iEl + 1
            index[iEl] = row_num
            row_num = row_num + 1
            value[iEl] = 1
        end
    end
    num_nz = start[num_col]
    new_num_nz = num_nz + 2 * num_semi_variables
    row_num = num_row
    local semi_col_num = 0
    local semi_row_num = 0
    -- Insert the new variables and their coefficients
    local have_col_names = lp.col_names_.n == lp.num_col_
    local have_row_names = lp.row_names_.n == lp.num_row_
    local have_solution = solution.value_valid
    if have_solution then
        -- Create zeroed row values for the new rows
        for iCol = 0, 2 * num_semi_variables - 1 do vecPush(solution.row_value, 0) end
    end
    for iCol = 0, num_col - 1 do
        if lp.integrality_[iCol] == HighsVarType.kSemiContinuous or
            lp.integrality_[iCol] == HighsVarType.kSemiInteger then
            local semi_lower_bound = lp.col_lower_[iCol]
            local semi_upper_bound = lp.col_upper_[iCol]
            -- Add a binary variable with zero cost
            vecPush(lp.col_cost_, 0)
            vecPush(lp.col_lower_, 0)
            vecPush(lp.col_upper_, 1)
            -- Complete x - l*y >= 0
            vecPush(lp.row_lower_, 0)
            vecPush(lp.row_upper_, kHighsInf)
            if have_col_names then
                -- Create a column name
                vecPush(lp.col_names_, "semi_binary_" .. string_format("%d", semi_col_num))
                semi_col_num = semi_col_num + 1
            end
            if have_row_names then
                -- Create a row name
                vecPush(lp.row_names_, "semi_lb_" .. string_format("%d", semi_row_num))
            end
            vecPush(index, row_num)
            row_num = row_num + 1
            vecPush(value, -semi_lower_bound)
            -- Accommodate any primal solution
            if have_solution then
                -- Record the previous solution value so any change can be
                -- determined
                local prev_primal = solution.col_value[iCol]
                if solution.col_value[iCol] <= mip_feasibility_tolerance then
                    -- Currently at or below zero, so binary is 0
                    solution.col_value[iCol] = 0
                    vecPush(solution.col_value, 0)
                else
                    -- Otherwise, solution is at least lower bound, and binary
                    -- is 1
                    solution.col_value[iCol] = stdmax(semi_lower_bound, solution.col_value[iCol])
                    vecPush(solution.col_value, 1)
                end
                local dl_primal = solution.col_value[iCol] - prev_primal
                if dl_primal ~= 0 then
                    -- Change in primal value, so update row values. NB start
                    -- has been extended to incorporate the values in this
                    -- column for the new rows. Their solution values are zero,
                    -- but will be set later
                    for iEl = start[iCol], start[iCol + 1] - 1 do
                        solution.row_value[index[iEl]] = solution.row_value[index[iEl]] + dl_primal * value[iEl]
                    end
                end
                local new_col = lp.col_cost_.n - 1
                local binary_value = solution.col_value[new_col]
                solution.row_value[row_num - 1] = solution.col_value[iCol] - semi_lower_bound * binary_value
                solution.row_value[row_num] = solution.col_value[iCol] - semi_upper_bound * binary_value
            end
            -- Complete x - u*y <= 0
            vecPush(lp.row_lower_, -kHighsInf)
            vecPush(lp.row_upper_, 0)
            if have_row_names then
                -- Create a row name
                vecPush(lp.row_names_, "semi_ub_" .. string_format("%d", semi_row_num))
                semi_row_num = semi_row_num + 1
            end
            vecPush(index, row_num)
            row_num = row_num + 1
            vecPush(value, -semi_upper_bound)
            -- Add the next start
            vecPush(start, index.n)
            vecPush(lp.integrality_, HighsVarType.kInteger)
            if lp.integrality_[iCol] == HighsVarType.kSemiContinuous then
                lp.integrality_[iCol] = HighsVarType.kContinuous
            elseif lp.integrality_[iCol] == HighsVarType.kSemiInteger then
                lp.integrality_[iCol] = HighsVarType.kInteger
            end
            -- Change the lower bound on the semi-variable to zero. Cannot
            -- do this earlier, as its original value is used in constraint
            -- 0 <= x-l*y
            lp.col_lower_[iCol] = 0
        end
    end
    num_col = num_col + num_semi_variables
    lp.num_col_ = lp.num_col_ + num_semi_variables
    lp.num_row_ = lp.num_row_ + 2 * num_semi_variables
    -- Ensure that the matrix dimensions are consistent with the LP
    -- dimensions
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    -- Clear any modifications inherited from lp_
    lp.mods_:clear()
    return lp
end

function H.removeRowsOfCountOne(log_options, lp)
    local a_start = lp.a_matrix_.start_
    local a_index = lp.a_matrix_.index_
    local a_value = lp.a_matrix_.value_
    local a_count = vec()
    local ar_count = vec()
    local ar_start = vec()
    local ar_index = vec()
    local ar_value = vec()
    local have_name = lp.row_names_.n > 0
    local num_nz = a_start[lp.num_col_]
    local num_row_count_1 = 0
    vecAssign(ar_count, lp.num_row_, 0)
    for iCol = 0, lp.num_col_ - 1 do
        for iEl = a_start[iCol], a_start[iCol + 1] - 1 do ar_count[a_index[iEl]] = ar_count[a_index[iEl]] + 1 end
    end
    vecPush(ar_start, 0)
    for iRow = 0, lp.num_row_ - 1 do
        vecPush(ar_start, ar_start[iRow] + ar_count[iRow])
        ar_count[iRow] = ar_start[iRow]
    end
    vecResize(ar_index, num_nz)
    vecResize(ar_value, num_nz)
    for iCol = 0, lp.num_col_ - 1 do
        for iEl = a_start[iCol], a_start[iCol + 1] - 1 do
            local iRow = a_index[iEl]
            ar_index[ar_count[iRow]] = iCol
            ar_value[ar_count[iRow]] = a_value[iEl]
            ar_count[iRow] = ar_count[iRow] + 1
        end
    end
    local newRow = 0
    local newEl = 0
    for iRow = 0, lp.num_row_ - 1 do
        local row_count = ar_start[iRow + 1] - ar_start[iRow]
        if row_count == 1 then
            local iCol = ar_index[ar_start[iRow]]
            local value = ar_value[ar_start[iRow]]
            if value > 0 then
                if lp.row_lower_[iRow] > -kHighsInf then
                    lp.col_lower_[iCol] = stdmax(lp.row_lower_[iRow] / value, lp.col_lower_[iCol])
                end
                if lp.row_upper_[iRow] < kHighsInf then
                    lp.col_upper_[iCol] = stdmin(lp.row_upper_[iRow] / value, lp.col_upper_[iCol])
                end
            else
                if lp.row_lower_[iRow] > -kHighsInf then
                    lp.col_upper_[iCol] = stdmin(lp.row_lower_[iRow] / value, lp.col_upper_[iCol])
                end
                if lp.row_upper_[iRow] < kHighsInf then
                    lp.col_lower_[iCol] = stdmax(lp.row_upper_[iRow] / value, lp.col_lower_[iCol])
                end
            end
            num_row_count_1 = num_row_count_1 + 1
        else
            lp.row_lower_[newRow] = lp.row_lower_[iRow]
            lp.row_upper_[newRow] = lp.row_upper_[iRow]
            if have_name then lp.row_names_[newRow] = lp.row_names_[iRow] end
            ar_start[newRow] = newEl
            for iEl = ar_start[iRow], ar_start[iRow + 1] - 1 do
                ar_index[newEl] = ar_index[iEl]
                ar_value[newEl] = ar_value[iEl]
                newEl = newEl + 1
            end
            newRow = newRow + 1
        end
    end
    ar_start[newRow] = newEl
    lp.num_row_ = newRow
    vecResize(lp.row_lower_, newRow)
    vecResize(lp.row_upper_, newRow)
    if have_name then vecResize(lp.row_names_, newRow) end

    num_nz = ar_start[lp.num_row_]
    vecAssign(a_count, lp.num_col_, 0)
    for iRow = 0, lp.num_row_ - 1 do
        for iEl = ar_start[iRow], ar_start[iRow + 1] - 1 do a_count[ar_index[iEl]] = a_count[ar_index[iEl]] + 1 end
    end
    a_start[0] = 0
    for iCol = 0, lp.num_col_ - 1 do
        a_start[iCol + 1] = a_start[iCol] + a_count[iCol]
        a_count[iCol] = a_start[iCol]
    end
    vecResize(a_index, num_nz)
    vecResize(a_value, num_nz)
    for iRow = 0, lp.num_row_ - 1 do
        for iEl = ar_start[iRow], ar_start[iRow + 1] - 1 do
            local iCol = ar_index[iEl]
            a_index[a_count[iCol]] = iRow
            a_value[a_count[iCol]] = ar_value[iEl]
            a_count[iCol] = a_count[iCol] + 1
        end
    end
end

-- void getSubVectors(index_collection, data_dim, data0, data1, data2, matrix, HighsInt& num_sub_vector,
--                    sub_vector_data0, sub_vector_data1, sub_vector_data2, HighsInt& sub_matrix_num_nz,
--                    sub_matrix_start, sub_matrix_index, sub_matrix_value):
-- returns num_sub_vector, sub_matrix_num_nz
function H.getSubVectors(index_collection, data_dim, data0, data1, data2, matrix, sub_vector_data0, sub_vector_data1,
                         sub_vector_data2, sub_matrix_start, sub_matrix_index, sub_matrix_value)
    -- Ensure that if there's no data0 then it's not required in the
    -- sub-vector
    local from_k, to_k = limits(index_collection)
    -- Surely this is checked elsewhere
    local out_from_vector
    local out_to_vector
    local in_from_vector
    local in_to_vector = -1
    local current_set_entry = 0
    local num_sub_vector = 0
    local sub_matrix_num_nz = 0
    for k = from_k, to_k do
        out_from_vector, out_to_vector, in_from_vector, in_to_vector, current_set_entry = H.updateOutInIndex(
            index_collection, out_from_vector, out_to_vector, in_from_vector, in_to_vector, current_set_entry)
        for iVector = out_from_vector, out_to_vector do
            if sub_vector_data0 ~= nil then sub_vector_data0[num_sub_vector] = data0[iVector] end
            if sub_vector_data1 ~= nil then sub_vector_data1[num_sub_vector] = data1[iVector] end
            if sub_vector_data2 ~= nil then sub_vector_data2[num_sub_vector] = data2[iVector] end
            if sub_matrix_start ~= nil then
                sub_matrix_start[num_sub_vector] = sub_matrix_num_nz + matrix.start_[iVector] -
                    matrix.start_[out_from_vector]
            end
            num_sub_vector = num_sub_vector + 1
        end
        for iEl = matrix.start_[out_from_vector], matrix.start_[out_to_vector + 1] - 1 do
            if sub_matrix_index ~= nil then sub_matrix_index[sub_matrix_num_nz] = matrix.index_[iEl] end
            if sub_matrix_value ~= nil then sub_matrix_value[sub_matrix_num_nz] = matrix.value_[iEl] end
            sub_matrix_num_nz = sub_matrix_num_nz + 1
        end
        if out_to_vector == data_dim - 1 or in_to_vector == data_dim - 1 then break end
    end
    return num_sub_vector, sub_matrix_num_nz
end

-- returns num_sub_vector, sub_matrix_num_nz, as getSubVectors
function H.getSubVectorsTranspose(index_collection, data_dim, data0, data1, data2, matrix, sub_vector_data0,
                                  sub_vector_data1, sub_vector_data2, sub_matrix_start, sub_matrix_index,
                                  sub_matrix_value)
    -- Ensure that if there's no data0 then it's not required in the
    -- sub-vector
    local from_k, to_k = limits(index_collection)
    -- Surely this is checked elsewhere
    -- "Out" means not in the set to be extracted
    -- "In" means in the set to be extracted
    local out_from_vector
    local out_to_vector
    local in_from_vector
    local in_to_vector = -1
    local current_set_entry = 0
    -- Set up a mask so that entries to be got from the matrix can be
    -- identified and have their correct index.
    local new_index = vecNew(data_dim, 0)
    local num_sub_vector = 0
    local sub_matrix_num_nz = 0
    if not index_collection.is_mask_ then
        out_to_vector = -1
        current_set_entry = 0
        for k = from_k, to_k do
            in_from_vector, in_to_vector, out_from_vector, out_to_vector, current_set_entry = H.updateOutInIndex(
                index_collection, in_from_vector, in_to_vector, out_from_vector, out_to_vector, current_set_entry)
            if k == from_k then
                -- Account for any initial vectors not being extracted
                for iVector = 0, in_from_vector - 1 do new_index[iVector] = -1 end
            end
            for iVector = in_from_vector, in_to_vector do
                new_index[iVector] = num_sub_vector
                num_sub_vector = num_sub_vector + 1
            end
            for iVector = out_from_vector, out_to_vector do new_index[iVector] = -1 end
            if out_to_vector >= data_dim - 1 then break end
        end
    else
        for iVector = 0, data_dim - 1 do
            if not maskOff(index_collection.mask_[iVector]) then
                new_index[iVector] = num_sub_vector
                num_sub_vector = num_sub_vector + 1
            else
                new_index[iVector] = -1
            end
        end
    end

    -- Bail out if no vectors are to be extracted
    if num_sub_vector == 0 then return num_sub_vector, sub_matrix_num_nz end

    for iVector = 0, data_dim - 1 do
        local new_iVector = new_index[iVector]
        if new_iVector >= 0 then
            if sub_vector_data0 ~= nil then sub_vector_data0[new_iVector] = data0[iVector] end
            if sub_vector_data1 ~= nil then sub_vector_data1[new_iVector] = data1[iVector] end
            if sub_vector_data2 ~= nil then sub_vector_data2[new_iVector] = data2[iVector] end
        end
    end
    local extract_start = sub_matrix_start ~= nil
    local extract_index = sub_matrix_index ~= nil
    local extract_value = sub_matrix_value ~= nil
    local extract_matrix = extract_index or extract_value
    -- Allocate an array of lengths for the sub-matrix to be
    -- extracted: necessary even if just the number of nonzeros is
    -- required
    local sub_matrix_length = vecNew(num_sub_vector, 0)
    -- Identify the lengths of the vectors in the sub-matrix to be extracted
    local num_vector = matrix.start_.n - 1
    for vector = 0, num_vector - 1 do
        for iEl = matrix.start_[vector], matrix.start_[vector + 1] - 1 do
            local iVector = matrix.index_[iEl]
            local new_iVector = new_index[iVector]
            if new_iVector >= 0 then sub_matrix_length[new_iVector] = sub_matrix_length[new_iVector] + 1 end
        end
    end

    if not extract_start then
        -- bail out if no matrix starts are to be extracted, but only after
        -- computing the number of nonzeros
        for iVector = 0, num_sub_vector - 1 do sub_matrix_num_nz = sub_matrix_num_nz + sub_matrix_length[iVector] end
        return num_sub_vector, sub_matrix_num_nz
    end

    -- Allocate an array of lengths for the sub-matrix to be extracted
    sub_matrix_start[0] = 0
    for iVector = 0, num_sub_vector - 2 do
        sub_matrix_start[iVector + 1] = sub_matrix_start[iVector] + sub_matrix_length[iVector]
        sub_matrix_length[iVector] = sub_matrix_start[iVector]
    end
    local iVector = num_sub_vector - 1
    sub_matrix_num_nz = sub_matrix_start[iVector] + sub_matrix_length[iVector]

    -- Bail out if matrix indices and values are not required
    if not extract_matrix then return num_sub_vector, sub_matrix_num_nz end

    sub_matrix_length[iVector] = sub_matrix_start[iVector]
    -- Fill the row-wise matrix with indices and values
    for vector = 0, num_vector - 1 do
        for iEl = matrix.start_[vector], matrix.start_[vector + 1] - 1 do
            local iVector = matrix.index_[iEl]
            local new_iVector = new_index[iVector]
            if new_iVector >= 0 then
                local row_iEl = sub_matrix_length[new_iVector]
                if extract_index then sub_matrix_index[row_iEl] = vector end
                if extract_value then sub_matrix_value[row_iEl] = matrix.value_[iEl] end
                sub_matrix_length[new_iVector] = sub_matrix_length[new_iVector] + 1
            end
        end
    end
    return num_sub_vector, sub_matrix_num_nz
end

function H.highsVarTypeToString(type)
    -- std::string highsVarTypeToString(const HighsVarType type);
    -- std::string highsVarTypeToString(const HighsInt type): out of range is "unknown" in both
    if type == HighsVarType.kContinuous then
        return "continuous"
    elseif type == HighsVarType.kInteger then
        return "integer"
    elseif type == HighsVarType.kSemiContinuous then
        return "semi continuous"
    elseif type == HighsVarType.kSemiInteger then
        return "semi integer"
    elseif type == HighsVarType.kImplicitInteger then
        return "implicit integer"
    else
        return "unknown"
    end
end

function H.initialiseUserScaleData(options, user_scale_data)
    user_scale_data:initialise(options.user_objective_scale, options.user_bound_scale, options.infinite_cost,
        options.infinite_bound, options.small_matrix_value, options.large_matrix_value)
end

local HighsUserScaleData = H.HighsUserScaleData

function HighsUserScaleData:initialise(user_objective_scale_, user_bound_scale_, infinite_cost_, infinite_bound_,
                                       small_matrix_value_, large_matrix_value_)
    self.user_objective_scale = user_objective_scale_
    self.user_bound_scale = user_bound_scale_
    self.infinite_cost = infinite_cost_
    self.infinite_bound = infinite_bound_
    self.small_matrix_value = small_matrix_value_
    self.large_matrix_value = large_matrix_value_
    self.num_infinite_costs = 0
    self.num_infinite_hessian_values = 0
    self.num_infinite_col_bounds = 0
    self.num_infinite_row_bounds = 0
    self.num_small_matrix_values = 0
    self.num_large_matrix_values = 0
    self.suggested_user_objective_scale = 0
    self.suggested_user_bound_scale = 0
    self.applied = false
end

-- bool scaleError(std::string& message) const: returns the bool and the message
function HighsUserScaleData:scaleError()
    if self.num_infinite_costs + self.num_infinite_hessian_values + self.num_infinite_col_bounds +
        self.num_infinite_row_bounds + self.num_large_matrix_values == 0 then
        return false
    end
    local ss = "User scaling of"
    if self.user_objective_scale ~= 0 then ss = ss .. string_format(" 2**(%d) for costs", self.user_objective_scale) end
    if self.user_bound_scale ~= 0 then
        if self.user_objective_scale ~= 0 then ss = ss .. " and" end
        ss = ss .. string_format(" 2**(%d) for bounds", self.user_bound_scale)
    end
    ss = ss .. " yields"
    if self.num_infinite_costs ~= 0 then
        ss = ss .. string_format(" %d infinite cost", self.num_infinite_costs)
        if self.num_infinite_costs > 1 then ss = ss .. "s" end
    end
    if self.num_infinite_hessian_values ~= 0 then
        if self.num_infinite_costs ~= 0 then
            if self.num_infinite_col_bounds ~= 0 or self.num_infinite_row_bounds ~= 0 then
                ss = ss .. ","
            else
                ss = ss .. " and"
            end
        end
        ss = ss .. string_format(" %d infinite Hessian values", self.num_infinite_hessian_values)
        if self.num_infinite_hessian_values > 1 then ss = ss .. "s" end
    end
    if self.num_infinite_col_bounds ~= 0 then
        if self.num_infinite_costs ~= 0 or self.num_infinite_hessian_values ~= 0 then
            if self.num_infinite_row_bounds ~= 0 then
                ss = ss .. ","
            else
                ss = ss .. " and"
            end
        end
        ss = ss .. string_format(" %d infinite column bound", self.num_infinite_col_bounds)
        if self.num_infinite_col_bounds > 1 then ss = ss .. "s" end
    end
    if self.num_infinite_row_bounds ~= 0 then
        if self.num_infinite_costs ~= 0 or self.num_infinite_hessian_values ~= 0 or
            self.num_infinite_col_bounds ~= 0 then
            ss = ss .. " and"
        end
        ss = ss .. string_format(" %d infinite row bound", self.num_infinite_row_bounds)
        if self.num_infinite_row_bounds > 1 then ss = ss .. "s" end
    end
    if self.num_large_matrix_values ~= 0 then
        if self.num_infinite_costs + self.num_infinite_hessian_values + self.num_infinite_col_bounds +
            self.num_infinite_row_bounds > 0 then
            ss = ss .. ", and"
        end
        ss = ss .. string_format(" %d large matrix value", self.num_large_matrix_values)
        if self.num_large_matrix_values > 1 then ss = ss .. "s" end
    end
    ss = ss .. "\n"
    return true, ss
end

-- bool scaleWarning(std::string& message) const: returns the bool and the message
function HighsUserScaleData:scaleWarning()
    if self.num_small_matrix_values == 0 then return false end
    local ss = string_format("User scaling of 2**(%d) for bounds yields %d small matrix value", self.user_bound_scale,
        self.num_small_matrix_values)
    if self.num_small_matrix_values > 1 then ss = ss .. "s" end
    ss = ss .. "\n"
    return true, ss
end
