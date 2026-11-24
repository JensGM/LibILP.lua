-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsInterface.cpp (and the declarations of Highs.h), HiGHS 1.16.0. MIT licence.
--
-- The private half of the class Highs: the methods that Highs.h declares as private and
-- HighsInterface.cpp defines, on the table H.Highs that lp_data/Highs.lua makes. They read and
-- write the data members of Highs.h under their HiGHS names (model_, options_, info_, solution_,
-- basis_, ranging_, iis_, callback_, ekk_instance_, model_status_, timer_, profiling_,
-- multi_linear_objective_, standard_form_...). Also holds, as HighsInterface.cpp does, the methods
-- of HighsIllConditioning, HighsLinearObjective and HighsProfiling (structs of lp_data/HStruct.lua).
--
-- Calling conventions of this file (PORTING.md: an array that C++ fills through a raw pointer is
-- an argument, filled in place, nil for a null pointer; a scalar that C++ returns through a
-- pointer or a reference is returned, after the declared return value):
--
--   status = highs:addColsInterface(ext_num_new_col, ext_col_cost, ext_col_lower, ext_col_upper, ext_num_new_nz,
--                                   ext_a_start, ext_a_index, ext_a_value)
--   status = highs:addRowsInterface(ext_num_new_row, ext_row_lower, ext_row_upper, ext_num_new_nz, ext_ar_start,
--                                   ext_ar_index, ext_ar_value)
--   highs:deleteColsInterface(index_collection)        a mask in index_collection.mask_ is rewritten in place
--   highs:deleteRowsInterface(index_collection)
--   num_col, num_nz = highs:getColsInterface(index_collection, cost, lower, upper, start, index, value)
--   num_row, num_nz = highs:getRowsInterface(index_collection, lower, upper, start, index, value)
--   value = highs:getCoeffInterface(ext_row, ext_col)
--   status, solution_num_nz = highs:basisSolveInterface(rhs, solution_vector, solution_indices, transpose)
--       solution_num_nz is nil when solution_indices is nil (C++ leaves *solution_num_nz alone)
--   status, has_dual_ray = highs:getDualRayInterface(has_dual_ray, dual_ray_value)
--   status, has_primal_ray = highs:getPrimalRayInterface(has_primal_ray, primal_ray_value)
--       bool& has_..._ray is not written on every path: it is passed in and returned
--   status, num_iis_col, num_iis_row = highs:extractIis(iis_col_index, iis_row_index, iis_col_bound, iis_row_bound)
--   return_status = highs:restoreInfCost(return_status)
--   try, pdlp_cleanup_iteration_limit = highs:tryPdlpCleanup(pdlp_cleanup_iteration_limit, presolved_lp_info)
--   status = highs:computeIllConditioning(ill_conditioning, constraint, method, ill_conditioning_bound)
--       ill_conditioning is cleared and filled in place
--
-- The callers of these methods, in lp_data/Highs.lua, were written at the same time as this file.
-- So that the two fit whichever way a caller reads the conventions, the methods whose C++ argument
-- list has a scalar that is returned here also take the whole C++ argument list: getColsInterface
-- (index_collection, num_col, cost, lower, upper, num_nz, start, index, value), getRowsInterface,
-- basisSolveInterface(rhs, solution_vector, solution_num_nz, solution_indices, transpose) and
-- extractIis are told apart by the number of their arguments, and so are getDualRayInterface(dual_ray_value),
-- getPrimalRayInterface(primal_ray_value) and tryPdlpCleanup(presolved_lp_info). What they return is the same.
--
--   getIisInterfaceReturn(return_status, original_options, original_callback_active): the two are copies
--       (passed by reference to const); options_ and callback_.active themselves may be passed
--   elasticityFilter(global_lower_penalty, global_upper_penalty, global_rhs_penalty, local_lower_penalty,
--       local_upper_penalty, local_rhs_penalty, get_iis): a local penalty is a vector or nil
--   callLpKktCheck(lp [, message]);  userScaleSolution(data [, update_kkt])
--   formIllConditioningLp0(ill_conditioning_lp, basic_var, constraint) and formIllConditioningLp1(...,
--       ill_conditioning_bound) fill the LP and the vector basic_var in place
--   hasRepeatedLinearObjectivePriorities([linear_objective])      nil for the null pointer
--
-- A HighsIis, the member iis_ and the local copies of it, is copied with iis:copy() and assigned with
-- iis_:assign(iis), the conventions of PORTING.md for a struct; the HighsIis constants
-- (kIisModelStatus..., kIisBoundStatus...) are plain enums of HighsIis.h, read from H when used.
--
-- HighsProfiling has its methods here. Its timer is a HighsTimer, which is not ported: without one the
-- clocks read 0 (as the run clock of lp_data/Highs.lua does). There is one thread, so numThread() is 1
-- and myThread() is 0. Its printf reports are dropped.
--
-- What this file calls and does not hold:
--   * the other half of the class (lp_data/Highs.lua): the public methods, and the private ones of
--     Highs.cpp (invalidateModelStatusSolutionAndInfo, clearStandardFormLp, ...). One of the private
--     ones that is not there when this file is loaded raises "not ported: Highs::<name>" when called.
--   * functions of files that may not be written yet, read from H when they are called:
--     getKktFailures, reportKktFailures, lpKktCheck (lp_data/HighsSolution),
--     highsStatusFromHighsModelStatus (lp_data/HighsModelUtils), formSimplexLpBasisAndFactor
--     (lp_data/HighsSolution), getRangingData (lp_data/HighsRanging), initialiseMipProfilingNames
--     and the MIP clocks (mip/MipTimer). One that is not ported raises "not ported: <name>".
--   * HighsIis (lp_data/HighsIis): the member iis_ and the constants kIisModelStatus...,
--     kIisBoundStatus... and kIisDevReport. Without it the IIS methods raise "not ported: HighsIis";
--     optionChangeAction, which every change of an option calls, then finds no valid IIS to clear.
--
-- highsLogDev and printf calls are dropped, highsLogUser calls are kept (PORTING.md, "No output").
-- `std::stringstream << double` is written with "%g" (six significant digits, as the stream does).
-- assert is dropped; where an assert stood that checks something the code relies on, a comment says so.
local H = LibILP.highs

local Highs = H.Highs

local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsBasisStatus = H.HighsBasisStatus
local HighsVarType = H.HighsVarType
local HighsLogType = H.HighsLogType
local MatrixFormat = H.MatrixFormat
local HessianFormat = H.HessianFormat
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local vec, vecNew, vecResize, vecAssign, vecPush, vecClear, vecCopy = H.vec, H.vecNew, H.vecResize, H.vecAssign,
    H.vecPush, H.vecClear, H.vecCopy
local math_abs, math_max, math_floor, math_ceil = math.abs, math.max, math.floor, math.ceil
local stdmax, stdmin = H.stdmax, H.stdmin
local string_format, table_sort, select, type, tostring = string.format, table.sort, select, type, tostring
local band = bit.band

-- A function of a file that may not be written yet, by its name in H
local function need(name)
    local found = H[name]
    if found == nil then H.notPorted(name) end
    return found
end

-- The private methods of Highs.cpp that this file calls: lp_data/Highs.lua defines them. One that
-- is not there yet says so when it is called.
for _, name in ipairs({ "clearStandardFormLp", "invalidateSolverData", "invalidateModelStatusSolutionAndInfo",
    "invalidateModelStatusAndInfo", "invalidateModelStatus", "invalidateBasis",
    "setHighsModelStatusAndClearSolutionAndBasis" }) do
    Highs[name] = Highs[name] or function() H.notPorted("Highs::" .. name) end
end

-- Read from H when called: io/HighsIO and lp_data/HighsStatus
local function highsLogUser(...) return H.highsLogUser(...) end

local function interpretCallStatus(...) return H.interpretCallStatus(...) end

-- std::vector<T> v{data, data + n}: a copy of the first n entries of an array
local function vecRange(data, n)
    local v = { n = n }
    for index = 0, n - 1 do v[index] = data[index] end
    return v
end

-- std::vector<T> to = from, where `to` is a table that others hold: copied into the same table
local function vecSet(to, from)
    local n = from.n
    for index = 0, n - 1 do to[index] = from[index] end
    to.n = n
end

-- `!index_collection.mask_[ix]`: a mask entry is an integer in C++ (non-zero is true); booleans are
-- accepted too, as in util/HighsUtils.lua
local function maskOff(m) return not (m and m ~= 0) end

-- std::signbit
local function signbit(value) return value < 0 or (value == 0 and 1 / value < 0) end

-- The member iis_ (a HighsIis), which is not there until lp_data/HighsIis is ported
local function iisOf(self)
    local iis_ = self.iis_
    if iis_ == nil then H.notPorted("HighsIis") end
    return iis_
end

function Highs:reportModelStats()
    local lp = self.model_.lp_
    local hessian = self.model_.hessian_
    local log_options = self.options_.log_options
    if not log_options.output_flag then return end
    local num_integer = 0
    local num_binary = 0
    local num_semi_continuous = 0
    local num_semi_integer = 0
    for iCol = 0, lp.integrality_.n - 1 do
        local integrality = lp.integrality_[iCol]
        if integrality == HighsVarType.kInteger then
            num_integer = num_integer + 1
            if lp.col_lower_[iCol] == 0 and lp.col_upper_[iCol] == 1 then num_binary = num_binary + 1 end
        elseif integrality == HighsVarType.kSemiContinuous then
            num_semi_continuous = num_semi_continuous + 1
        elseif integrality == HighsVarType.kSemiInteger then
            num_semi_integer = num_semi_integer + 1
        end
    end
    local problem_type
    local non_continuous = (num_integer + num_semi_continuous + num_semi_integer) ~= 0
    if self.model_:isQp() then
        if non_continuous then
            problem_type = "MIQP"
        else
            problem_type = "QP"
        end
    else
        if non_continuous then
            problem_type = "MIP"
        else
            problem_type = "LP"
        end
    end
    local a_num_nz = lp.a_matrix_:numNz()
    local q_num_nz = hessian.dim_ > 0 and hessian:numNz() or 0
    if log_options.log_dev_level and log_options.log_dev_level ~= 0 then
        -- (the same statistics, a line each, to the development log)
    else
        local highsIntToPlural = H.highsIntToPlural
        local stats_line = problem_type
        if #lp.model_name_ ~= 0 then stats_line = stats_line .. " " .. lp.model_name_ end
        stats_line = stats_line .. " has " .. string_format("%d", lp.num_row_) .. " row" ..
            highsIntToPlural(lp.num_row_) .. "; " .. string_format("%d", lp.num_col_) .. " col" ..
            highsIntToPlural(lp.num_col_)
        if q_num_nz ~= 0 then
            stats_line = stats_line .. "; " .. string_format("%d", a_num_nz) .. " matrix nonzero" ..
                highsIntToPlural(a_num_nz)
            stats_line = stats_line .. "; " .. string_format("%d", q_num_nz) .. " Hessian nonzero" ..
                highsIntToPlural(q_num_nz)
        else
            stats_line = stats_line .. "; " .. string_format("%d", a_num_nz) .. " nonzero" ..
                highsIntToPlural(a_num_nz)
        end
        if hessian:isOracle() then stats_line = stats_line .. "; Hessian as oracle" end
        if num_integer ~= 0 then
            stats_line = stats_line .. "; " .. string_format("%d", num_integer) .. " integer variable" ..
                highsIntToPlural(num_integer) .. " (" .. string_format("%d", num_binary) .. " binary)"
        end
        if num_semi_continuous ~= 0 then
            stats_line = stats_line .. "; " .. string_format("%d", num_semi_continuous) ..
                " semi-continuous variable" .. highsIntToPlural(num_semi_continuous)
        end
        if num_semi_integer ~= 0 then
            stats_line = stats_line .. "; " .. string_format("%d", num_semi_integer) .. " semi-integer variable" ..
                highsIntToPlural(num_semi_integer)
        end
        highsLogUser(log_options, HighsLogType.kInfo, "%s\n", stats_line)
    end
end

function Highs:formStandardFormLp()
    self:clearStandardFormLp()
    local lp = self.model_.lp_
    local matrix = lp.a_matrix_
    local standard_form_cost_ = self.standard_form_cost_
    local standard_form_rhs_ = self.standard_form_rhs_
    local standard_form_matrix_ = self.standard_form_matrix_
    -- Ensure that the incumbent LP and standard form LP matrices are rowwise
    matrix:ensureRowwise()
    -- Original rows are processed before columns, so that any original
    -- boxed rows can be transformed to pairs of one-sided rows,
    -- requiring the standard form matrix to be row-wise. The original
    -- columns are assumed to come before any new columns, so their
    -- costs (as a minimization) must be defined befor costs of new
    -- columns.
    -- Determine the objective scaling, and apply it to any offset
    local sense = lp.sense_
    self.standard_form_offset_ = sense * lp.offset_
    for iCol = 0, lp.num_col_ - 1 do vecPush(standard_form_cost_, sense * lp.col_cost_[iCol]) end
    standard_form_matrix_.format_ = MatrixFormat.kRowwise
    standard_form_matrix_.num_col_ = lp.num_col_
    -- Create a HighsSparseMatrix instance to store rows extracted from
    -- the original constraint matrix
    local local_row_min_nnz = math_max(lp.num_col_, 2)
    local local_row = H.HighsSparseMatrix.new()
    local_row:ensureRowwise()
    local_row.num_row_ = 1
    local_row.num_col_ = lp.num_col_
    vecResize(local_row.index_, local_row_min_nnz)
    vecResize(local_row.value_, local_row_min_nnz)
    vecResize(local_row.start_, 2)
    -- HighsInt& num_nz = local_row.start_[1]
    local_row.start_[0] = 0
    local num_fixed_row = 0
    local num_boxed_row = 0
    local num_lower_row = 0
    local num_upper_row = 0
    local num_free_row = 0
    local num_fixed_col = 0
    local num_boxed_col = 0
    local num_lower_col = 0
    local num_upper_col = 0
    local num_free_col = 0
    local slack_ix = vec()
    for iRow = 0, lp.num_row_ - 1 do
        local lower = lp.row_lower_[iRow]
        local upper = lp.row_upper_[iRow]
        if lower <= -kHighsInf and upper >= kHighsInf then
            -- Free row
            num_free_row = num_free_row + 1
        elseif lower == upper then
            -- Equality row
            num_fixed_row = num_fixed_row + 1
            local_row.start_[1] = matrix:getRow(iRow, local_row.index_, local_row.value_)
            standard_form_matrix_:addRows(local_row)
            vecPush(standard_form_rhs_, upper)
        elseif lower <= -kHighsInf then
            -- Upper bounded row, so record the slack
            num_upper_row = num_upper_row + 1
            local standard_form_row = standard_form_rhs_.n
            vecPush(slack_ix, standard_form_row + 1)
            local_row.start_[1] = matrix:getRow(iRow, local_row.index_, local_row.value_)
            standard_form_matrix_:addRows(local_row)
            vecPush(standard_form_rhs_, upper)
        elseif upper >= kHighsInf then
            -- Lower bounded row, so record the slack
            num_lower_row = num_lower_row + 1
            local standard_form_row = standard_form_rhs_.n
            vecPush(slack_ix, -(standard_form_row + 1))
            local_row.start_[1] = matrix:getRow(iRow, local_row.index_, local_row.value_)
            standard_form_matrix_:addRows(local_row)
            vecPush(standard_form_rhs_, lower)
        else
            -- Boxed row, so record the lower slack
            num_boxed_row = num_boxed_row + 1
            local standard_form_row = standard_form_rhs_.n
            vecPush(slack_ix, -(standard_form_row + 1))
            local_row.start_[1] = matrix:getRow(iRow, local_row.index_, local_row.value_)
            standard_form_matrix_:addRows(local_row)
            vecPush(standard_form_rhs_, lower)
            -- .. and upper slack, adding a copy of the row
            standard_form_row = standard_form_rhs_.n
            vecPush(slack_ix, standard_form_row + 1)
            standard_form_matrix_:addRows(local_row)
            vecPush(standard_form_rhs_, upper)
        end
    end
    -- Add rows corresponding to boxed columns
    for iCol = 0, lp.num_col_ - 1 do
        local lower = lp.col_lower_[iCol]
        local upper = lp.col_upper_[iCol]
        if lower > -kHighsInf and upper < kHighsInf then
            -- Boxed column
            --
            -- x will be replaced by x = l + X (below) with X >= 0
            --
            -- Introduce variable s >= 0 so that (with x >= l still)
            --
            -- x = u - s => x + s = u
            vecPush(standard_form_cost_, 0)
            standard_form_matrix_.num_col_ = standard_form_matrix_.num_col_ + 1
            local_row.num_col_ = local_row.num_col_ + 1
            local_row.index_[0] = iCol
            local_row.index_[1] = standard_form_matrix_.num_col_ - 1
            local_row.value_[0] = 1
            local_row.value_[1] = 1
            local_row.start_[1] = 2
            standard_form_matrix_:addRows(local_row)
            vecPush(standard_form_rhs_, upper)
        end
    end
    -- Finished with both matrices, row-wise, so ensure that the
    -- incumbent matrix leaves col-wise, and that the standard form
    -- matrix is col-wise so RHS shifts can be applied and more columns
    -- can be added
    matrix:ensureColwise()
    standard_form_matrix_:ensureColwise()
    -- (ensureColwise gives the matrix new vectors)
    local start_, index_, value_ = standard_form_matrix_.start_, standard_form_matrix_.index_,
        standard_form_matrix_.value_
    -- Work through the columns, ensuring that all have non-negativity bounds
    for iCol = 0, lp.num_col_ - 1 do
        local cost = sense * lp.col_cost_[iCol]
        local lower = lp.col_lower_[iCol]
        local upper = lp.col_upper_[iCol]
        if lower > -kHighsInf then
            -- Finite lower bound
            if upper < kHighsInf then
                if lower == upper then
                    -- Fixed column
                    num_fixed_col = num_fixed_col + 1
                else
                    -- Boxed column
                    num_boxed_col = num_boxed_col + 1
                end
            else
                -- Lower column
                num_lower_col = num_lower_col + 1
            end
            if lower ~= 0 then
                -- x >= l, so shift x-l = X >= 0, giving x = X + l
                --
                -- Cost contribution c(X+l) = cX + cl
                self.standard_form_offset_ = self.standard_form_offset_ + cost * lower
                -- Constraint contribution a(X+l) = aX + al
                for iEl = start_[iCol], start_[iCol + 1] - 1 do
                    standard_form_rhs_[index_[iEl]] = standard_form_rhs_[index_[iEl]] - value_[iEl] * lower
                end
            end
        elseif upper < kHighsInf then
            -- Upper column
            num_upper_col = num_upper_col + 1
            -- Have to operate even if u=0, since cost and column values are negated
            --
            -- x <= u, so shift u-x = X >= 0, giving x = u - X
            --
            -- Cost contribution c(u-X) = cu - cX
            self.standard_form_offset_ = self.standard_form_offset_ + cost * upper
            standard_form_cost_[iCol] = -cost
            -- Constraint contribution a(u-X) = -aX + au
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                standard_form_rhs_[index_[iEl]] = standard_form_rhs_[index_[iEl]] - value_[iEl] * upper
                value_[iEl] = -value_[iEl]
            end
        else
            -- Free column
            num_free_col = num_free_col + 1
            -- Represent as x = x+ - x-
            --
            -- where original column is now x+ >= 0
            --
            -- and x- >= 0 has negation of its cost and matrix column
            vecPush(standard_form_cost_, -cost)
            for iEl = start_[iCol], start_[iCol + 1] - 1 do
                vecPush(index_, index_[iEl])
                vecPush(value_, -value_[iEl])
            end
            vecPush(start_, index_.n)
        end
    end
    -- Now add the slack variables
    for ix = 0, slack_ix.n - 1 do
        local iRow = slack_ix[ix]
        vecPush(standard_form_cost_, 0)
        if iRow > 0 then
            vecPush(index_, iRow - 1)
            vecPush(value_, 1)
        else
            vecPush(index_, -iRow - 1)
            vecPush(value_, -1)
        end
        vecPush(start_, index_.n)
    end
    -- Now set correct values for the dimensions of this->standard_form_matrix_
    standard_form_matrix_.num_col_ = standard_form_cost_.n
    standard_form_matrix_.num_row_ = standard_form_rhs_.n
    self.standard_form_valid_ = true
    highsLogUser(self.options_.log_options, HighsLogType.kInfo,
        "Standard form LP obtained for LP with (free / lower / upper / " ..
        "boxed / fixed) variables" ..
        " (%d / %d / %d / %d / %d) and constraints" ..
        " (%d / %d / %d / %d / %d) \n",
        num_free_col, num_lower_col, num_upper_col, num_boxed_col, num_fixed_col, num_free_row, num_lower_row,
        num_upper_row, num_boxed_row, num_fixed_row)
    return HighsStatus.kOk
end

function Highs:basisForSolution()
    local lp = self.model_.lp_
    local solution_ = self.solution_
    local options_ = self.options_
    self:invalidateBasis()
    local num_basic = 0
    local basis = H.HighsBasis.new()
    -- |bound - value| <= tol; with an infinite bound and value (or a NaN
    -- value) the difference is a NaN, for which C++'s `<=` is false. Tested
    -- first, as the game's Lua compares a NaN as true.
    local function atBound(bound, value)
        local difference = math_abs(bound - value)
        return not H.isnan(difference) and difference <= options_.primal_feasibility_tolerance
    end
    for iCol = 0, lp.num_col_ - 1 do
        if atBound(lp.col_lower_[iCol], solution_.col_value[iCol]) then
            vecPush(basis.col_status, HighsBasisStatus.kLower)
        elseif atBound(lp.col_upper_[iCol], solution_.col_value[iCol]) then
            vecPush(basis.col_status, HighsBasisStatus.kUpper)
        else
            num_basic = num_basic + 1
            vecPush(basis.col_status, HighsBasisStatus.kBasic)
        end
    end
    for iRow = 0, lp.num_row_ - 1 do
        if atBound(lp.row_lower_[iRow], solution_.row_value[iRow]) then
            vecPush(basis.row_status, HighsBasisStatus.kLower)
        elseif atBound(lp.row_upper_[iRow], solution_.row_value[iRow]) then
            vecPush(basis.row_status, HighsBasisStatus.kUpper)
        else
            num_basic = num_basic + 1
            vecPush(basis.row_status, HighsBasisStatus.kBasic)
        end
    end
    return self:setBasis(basis)
end

function Highs:addColsInterface(ext_num_new_col, ext_col_cost, ext_col_lower, ext_col_upper, ext_num_new_nz,
                                ext_a_start, ext_a_index, ext_a_value)
    local return_status = HighsStatus.kOk
    local options = self.options_
    if ext_num_new_col < 0 then return HighsStatus.kError end
    if ext_num_new_nz < 0 then return HighsStatus.kError end
    if ext_num_new_col == 0 then return HighsStatus.kOk end
    if ext_num_new_col > 0 then
        if H.isColDataNull(options.log_options, ext_col_cost, ext_col_lower, ext_col_upper) then
            return HighsStatus.kError
        end
    end
    if ext_num_new_nz > 0 then
        if H.isMatrixDataNull(options.log_options, ext_a_start, ext_a_index, ext_a_value) then
            return HighsStatus.kError
        end
    end

    local lp = self.model_.lp_
    local basis = self.basis_
    local scale = lp.scale_
    -- bool& useful_basis = basis.useful;
    -- bool& lp_has_scaling = lp.scale_.has_scaling;

    -- Check that if nonzeros are to be added then the model has a positive number
    -- of rows
    if lp.num_row_ <= 0 and ext_num_new_nz > 0 then return HighsStatus.kError end

    -- Record the new number of columns
    local newNumCol = lp.num_col_ + ext_num_new_col

    local index_collection = H.HighsIndexCollection.new()
    index_collection.dimension_ = ext_num_new_col
    index_collection.is_interval_ = true
    index_collection.from_ = 0
    index_collection.to_ = ext_num_new_col - 1

    -- Take a copy of the cost and bounds that can be normalised
    local local_colCost = vecRange(ext_col_cost, ext_num_new_col)
    local local_colLower = vecRange(ext_col_lower, ext_num_new_col)
    local local_colUpper = vecRange(ext_col_upper, ext_num_new_col)

    local local_has_infinite_cost = false
    local call_status
    call_status, local_has_infinite_cost = H.assessCosts(options, lp.num_col_, index_collection, local_colCost,
        local_has_infinite_cost, options.infinite_cost)
    return_status = interpretCallStatus(options.log_options, call_status, return_status, "assessCosts")
    if return_status == HighsStatus.kError then return return_status end
    -- Assess the column bounds
    return_status = interpretCallStatus(options.log_options,
        H.assessBounds(options, "Col", lp.num_col_, index_collection, local_colLower, local_colUpper,
            options.infinite_bound, nil),
        return_status, "assessBounds")
    if return_status == HighsStatus.kError then return return_status end
    -- Form a column-wise HighsSparseMatrix of the new matrix columns so
    -- that is easy to handle and, if there are nonzeros, it can be
    -- normalised
    local local_a_matrix = H.HighsSparseMatrix.new()
    local_a_matrix.name_ = "local_a_matrix"
    local_a_matrix.num_col_ = ext_num_new_col
    local_a_matrix.num_row_ = lp.num_row_
    local_a_matrix.format_ = MatrixFormat.kColwise
    if ext_num_new_nz ~= 0 then
        local_a_matrix.start_ = vecRange(ext_a_start, ext_num_new_col)
        vecResize(local_a_matrix.start_, ext_num_new_col + 1)
        local_a_matrix.start_[ext_num_new_col] = ext_num_new_nz
        local_a_matrix.index_ = vecRange(ext_a_index, ext_num_new_nz)
        local_a_matrix.value_ = vecRange(ext_a_value, ext_num_new_nz)
        local sum_duplicates = false
        -- Assess the matrix rows
        return_status = interpretCallStatus(options.log_options,
            local_a_matrix:assess(options.log_options, options.small_matrix_value, options.large_matrix_value,
                sum_duplicates),
            return_status, "local_a_matrix.assess")
        if return_status == HighsStatus.kError then return return_status end
    else
        -- No nonzeros so, whether the constraint matrix is column-wise or
        -- row-wise, adding the empty matrix is trivial. Complete the
        -- setup of an empty column-wise HighsSparseMatrix of the new
        -- matrix columns
        vecAssign(local_a_matrix.start_, ext_num_new_col + 1, 0)
    end
    -- Now that data for new columns has been assessed and no errors can
    -- occur, append the columns to the LP vectors and matrix
    H.appendColsToLpVectors(lp, ext_num_new_col, local_colCost, local_colLower, local_colUpper)
    lp.a_matrix_:addCols(local_a_matrix)
    if lp.scale_.has_scaling then
        -- Extend the column scaling factors
        vecResize(scale.col, newNumCol)
        for iCol = 0, ext_num_new_col - 1 do scale.col[lp.num_col_ + iCol] = 1.0 end
        scale.num_col = newNumCol
        -- Apply the existing row scaling to the new columns
        local_a_matrix:applyRowScale(scale)
        -- Consider applying column scaling to the new columns.
        -- (&scale.col[lp.num_col_], a pointer into the vector: the factors of the new columns are
        -- written to a vector of their own and copied to their place)
        local new_col_scale = vecNew(ext_num_new_col, 1.0)
        local_a_matrix:considerColScaling(options.allowed_matrix_scale_factor, new_col_scale)
        for iCol = 0, ext_num_new_col - 1 do scale.col[lp.num_col_ + iCol] = new_col_scale[iCol] end
    end
    -- Update the basis corresponding to new nonbasic columns
    if basis.useful then self:appendNonbasicColsToBasisInterface(ext_num_new_col) end

    -- Possibly add blank column names
    lp:addColNames("", ext_num_new_col)

    -- Increase the number of columns in the LP
    lp.num_col_ = lp.num_col_ + ext_num_new_col

    -- Interpret possible introduction of infinite costs
    lp.has_infinite_cost_ = lp.has_infinite_cost_ or local_has_infinite_cost

    -- Deduce the consequences of adding new columns
    self:invalidateModelStatusSolutionAndInfo()

    -- Determine any implications for simplex data
    self.ekk_instance_:addCols(lp, local_a_matrix)

    -- Extend any Hessian with zeros on the diagonal
    if self.model_.hessian_.dim_ ~= 0 then H.completeHessian(lp.num_col_, self.model_.hessian_) end
    return return_status
end

function Highs:addRowsInterface(ext_num_new_row, ext_row_lower, ext_row_upper, ext_num_new_nz, ext_ar_start,
                                ext_ar_index, ext_ar_value)
    -- addRows is fundamentally different from addCols, since the new
    -- matrix data are held row-wise, so we have to insert data into the
    -- column-wise matrix of the LP.
    if H.kExtendInvertWhenAddingRows then
        if self.ekk_instance_.status_.has_nla then
            self.ekk_instance_:debugNlaCheckInvert("Start of Highs::addRowsInterface", H.kHighsDebugLevelExpensive + 1)
        end
    end
    local return_status = HighsStatus.kOk
    local options = self.options_
    if ext_num_new_row < 0 then return HighsStatus.kError end
    if ext_num_new_nz < 0 then return HighsStatus.kError end
    if ext_num_new_row == 0 then return HighsStatus.kOk end
    if ext_num_new_row > 0 then
        if H.isRowDataNull(options.log_options, ext_row_lower, ext_row_upper) then return HighsStatus.kError end
    end
    if ext_num_new_nz > 0 then
        if H.isMatrixDataNull(options.log_options, ext_ar_start, ext_ar_index, ext_ar_value) then
            return HighsStatus.kError
        end
    end

    local lp = self.model_.lp_
    local basis = self.basis_
    local scale = lp.scale_
    -- bool& useful_basis = basis.useful;

    -- bool& lp_has_scaling = lp.scale_.has_scaling;

    -- Check that if nonzeros are to be added then the model has a positive number
    -- of columns
    if lp.num_col_ <= 0 and ext_num_new_nz > 0 then return HighsStatus.kError end

    -- Record the new number of rows
    local newNumRow = lp.num_row_ + ext_num_new_row

    local index_collection = H.HighsIndexCollection.new()
    index_collection.dimension_ = ext_num_new_row
    index_collection.is_interval_ = true
    index_collection.from_ = 0
    index_collection.to_ = ext_num_new_row - 1
    -- Take a copy of the bounds that can be normalised
    local local_rowLower = vecRange(ext_row_lower, ext_num_new_row)
    local local_rowUpper = vecRange(ext_row_upper, ext_num_new_row)

    return_status = interpretCallStatus(options.log_options,
        H.assessBounds(options, "Row", lp.num_row_, index_collection, local_rowLower, local_rowUpper,
            options.infinite_bound, nil),
        return_status, "assessBounds")
    if return_status == HighsStatus.kError then return return_status end
    -- Form a row-wise HighsSparseMatrix of the new matrix rows so that
    -- is easy to handle and, if there are nonzeros, it can be
    -- normalised
    local local_ar_matrix = H.HighsSparseMatrix.new()
    local_ar_matrix.name_ = "local_ar_matrix"
    local_ar_matrix.num_col_ = lp.num_col_
    local_ar_matrix.num_row_ = ext_num_new_row
    local_ar_matrix.format_ = MatrixFormat.kRowwise
    if ext_num_new_nz ~= 0 then
        local_ar_matrix.start_ = vecRange(ext_ar_start, ext_num_new_row)
        vecResize(local_ar_matrix.start_, ext_num_new_row + 1)
        local_ar_matrix.start_[ext_num_new_row] = ext_num_new_nz
        local_ar_matrix.index_ = vecRange(ext_ar_index, ext_num_new_nz)
        local_ar_matrix.value_ = vecRange(ext_ar_value, ext_num_new_nz)
        -- Assess the matrix columns
        local sum_duplicates = false
        return_status = interpretCallStatus(options.log_options,
            local_ar_matrix:assess(options.log_options, options.small_matrix_value, options.large_matrix_value,
                sum_duplicates),
            return_status, "local_ar_matrix.assess")
        if return_status == HighsStatus.kError then return return_status end
    else
        -- No nonzeros so, whether the constraint matrix is row-wise or
        -- column-wise, adding the empty matrix is trivial. Complete the
        -- setup of an empty row-wise HighsSparseMatrix of the new matrix
        -- rows
        vecAssign(local_ar_matrix.start_, ext_num_new_row + 1, 0)
    end
    -- Now that data for new rows has been assessed and no errors can
    -- occur, append the rows to the LP vectors and matrix
    H.appendRowsToLpVectors(lp, ext_num_new_row, local_rowLower, local_rowUpper)
    lp.a_matrix_:addRows(local_ar_matrix)
    if lp.scale_.has_scaling then
        -- Extend the row scaling factors
        vecResize(scale.row, newNumRow)
        for iRow = 0, ext_num_new_row - 1 do scale.row[lp.num_row_ + iRow] = 1.0 end
        scale.num_row = newNumRow
        -- Apply the existing column scaling to the new rows
        local_ar_matrix:applyColScale(scale)
        -- Consider applying row scaling to the new rows.
        -- (&scale.row[lp.num_row_], a pointer into the vector: the factors of the new rows are
        -- written to a vector of their own and copied to their place)
        local new_row_scale = vecNew(ext_num_new_row, 1.0)
        local_ar_matrix:considerRowScaling(options.allowed_matrix_scale_factor, new_row_scale)
        for iRow = 0, ext_num_new_row - 1 do scale.row[lp.num_row_ + iRow] = new_row_scale[iRow] end
    end
    -- Update the basis corresponding to new basic rows
    if basis.useful then self:appendBasicRowsToBasisInterface(ext_num_new_row) end

    -- Possibly add blank row names
    lp:addRowNames("", ext_num_new_row)

    -- Increase the number of rows in the LP
    lp.num_row_ = lp.num_row_ + ext_num_new_row

    -- Deduce the consequences of adding new rows
    self:invalidateModelStatusSolutionAndInfo()
    -- Determine any implications for simplex data
    self.ekk_instance_:addRows(lp, local_ar_matrix)

    return return_status
end

-- static void deleteBasisEntries(std::vector<HighsBasisStatus>& status, bool& deleted_basic,
--                                bool& deleted_nonbasic, const HighsIndexCollection& index_collection,
--                                const HighsInt entry_dim): returns deleted_basic, deleted_nonbasic
local function deleteBasisEntries(status, index_collection, entry_dim)
    local from_k, to_k = H.limits(index_collection)
    -- (HiGHS leaves the two flags as they were, which is uninitialised)
    if from_k > to_k then return false, false end

    local delete_from_entry
    local delete_to_entry
    local keep_from_entry
    local keep_to_entry = -1
    local current_set_entry = 0
    local new_num_entry = 0
    local deleted_basic = false
    local deleted_nonbasic = false
    for k = from_k, to_k do
        delete_from_entry, delete_to_entry, keep_from_entry, keep_to_entry, current_set_entry = H.updateOutInIndex(
            index_collection, delete_from_entry, delete_to_entry, keep_from_entry, keep_to_entry, current_set_entry)
        -- Account for the initial entries being kept
        if k == from_k then new_num_entry = delete_from_entry end
        -- Identify whether a basic or a nonbasic entry has been deleted
        for entry = delete_from_entry, delete_to_entry do
            if status[entry] == HighsBasisStatus.kBasic then
                deleted_basic = true
            else
                deleted_nonbasic = true
            end
        end
        if delete_to_entry >= entry_dim - 1 then break end
        for entry = keep_from_entry, keep_to_entry do
            status[new_num_entry] = status[entry]
            new_num_entry = new_num_entry + 1
        end
        if keep_to_entry >= entry_dim - 1 then break end
    end
    vecResize(status, new_num_entry)
    return deleted_basic, deleted_nonbasic
end

local function deleteBasisCols(basis, index_collection, original_num_col)
    local deleted_basic, deleted_nonbasic = deleteBasisEntries(basis.col_status, index_collection, original_num_col)
    if deleted_basic then basis.valid = false end
end

local function deleteBasisRows(basis, index_collection, original_num_row)
    local deleted_basic, deleted_nonbasic = deleteBasisEntries(basis.row_status, index_collection, original_num_row)
    if deleted_nonbasic then basis.valid = false end
end

function Highs:deleteColsInterface(index_collection)
    local lp = self.model_.lp_
    lp:ensureColwise()

    -- Keep a copy of the original number of columns to check whether
    -- any columns have been removed, and if there is mask to be updated
    local original_num_col = lp.num_col_

    lp:deleteCols(index_collection)
    self.model_.hessian_:deleteCols(index_collection)
    -- Bail out if no columns were actually deleted
    if lp.num_col_ == original_num_col then return end

    -- Nontrivial deletion so reset the model_status and update any
    -- Highs basis
    self.model_status_ = HighsModelStatus.kNotset
    if self.basis_.useful then
        -- Have a full set of column basis status values, so maintain
        -- them, and only invalidate the basis if a basic column has been
        -- deleted
        deleteBasisCols(self.basis_, index_collection, original_num_col)
    end

    if lp.scale_.has_scaling then
        H.deleteScale(lp.scale_.col, index_collection)
        vecResize(lp.scale_.col, lp.num_col_)
        lp.scale_.num_col = lp.num_col_
    end
    -- Deduce the consequences of deleting columns
    self:invalidateModelStatusSolutionAndInfo()

    -- Determine any implications for simplex data
    self.ekk_instance_:deleteCols(index_collection)

    if index_collection.is_mask_ then
        -- Set the mask values to indicate the new index value of the
        -- remaining columns
        local new_col = 0
        for col = 0, original_num_col - 1 do
            if maskOff(index_collection.mask_[col]) then
                index_collection.mask_[col] = new_col
                new_col = new_col + 1
            else
                index_collection.mask_[col] = -1
            end
        end
    end
    lp.col_hash_:clear()
end

function Highs:deleteRowsInterface(index_collection)
    local lp = self.model_.lp_
    lp:ensureColwise()
    -- Keep a copy of the original number of rows to check whether
    -- any rows have been removed, and if there is mask to be updated
    local original_num_row = lp.num_row_

    lp:deleteRows(index_collection)
    -- Bail out if no rows were actually deleted
    if lp.num_row_ == original_num_row then return end

    -- Nontrivial deletion so reset the model_status and update any
    -- Highs basis
    self.model_status_ = HighsModelStatus.kNotset
    if self.basis_.useful then
        -- Have a full set of row basis status values, so maintain them,
        -- and only invalidate the basis if a nonbasic row has been
        -- deleted
        deleteBasisRows(self.basis_, index_collection, original_num_row)
    end

    if lp.scale_.has_scaling then
        H.deleteScale(lp.scale_.row, index_collection)
        vecResize(lp.scale_.row, lp.num_row_)
        lp.scale_.num_row = lp.num_row_
    end
    -- Deduce the consequences of deleting rows
    self:invalidateModelStatusSolutionAndInfo()

    -- Determine any implications for simplex data
    self.ekk_instance_:deleteRows(index_collection)
    if index_collection.is_mask_ then
        local new_row = 0
        for row = 0, original_num_row - 1 do
            if maskOff(index_collection.mask_[row]) then
                index_collection.mask_[row] = new_row
                new_row = new_row + 1
            else
                index_collection.mask_[row] = -1
            end
        end
    end
    lp.row_hash_:clear()
end

-- void getColsInterface(const HighsIndexCollection& index_collection, HighsInt& num_col, double* cost,
--                       double* lower, double* upper, HighsInt& num_nz, HighsInt* start, HighsInt* index,
--                       double* value) const: returns num_col, num_nz
function Highs:getColsInterface(index_collection, ...)
    local cost, lower, upper, start, index, value
    if select("#", ...) >= 8 then
        -- the argument list of the C++, with num_col and num_nz in it
        local _
        _, cost, lower, upper, _, start, index, value = ...
    else
        cost, lower, upper, start, index, value = ...
    end
    local lp = self.model_.lp_
    if lp.a_matrix_:isColwise() then
        return H.getSubVectors(index_collection, lp.num_col_, lp.col_cost_, lp.col_lower_, lp.col_upper_,
            lp.a_matrix_, cost, lower, upper, start, index, value)
    else
        return H.getSubVectorsTranspose(index_collection, lp.num_col_, lp.col_cost_, lp.col_lower_, lp.col_upper_,
            lp.a_matrix_, cost, lower, upper, start, index, value)
    end
end

-- void getRowsInterface(const HighsIndexCollection& index_collection, HighsInt& num_row, double* lower,
--                       double* upper, HighsInt& num_nz, HighsInt* start, HighsInt* index, double* value) const:
-- returns num_row, num_nz
function Highs:getRowsInterface(index_collection, ...)
    local lower, upper, start, index, value
    if select("#", ...) >= 7 then
        -- the argument list of the C++, with num_row and num_nz in it
        local _
        _, lower, upper, _, start, index, value = ...
    else
        lower, upper, start, index, value = ...
    end
    local lp = self.model_.lp_
    if lp.a_matrix_:isColwise() then
        return H.getSubVectorsTranspose(index_collection, lp.num_row_, nil, lp.row_lower_, lp.row_upper_,
            lp.a_matrix_, nil, lower, upper, start, index, value)
    else
        return H.getSubVectors(index_collection, lp.num_row_, nil, lp.row_lower_, lp.row_upper_, lp.a_matrix_, nil,
            lower, upper, start, index, value)
    end
end

-- void getCoeffInterface(const HighsInt ext_row, const HighsInt ext_col, double& value) const: returns value
function Highs:getCoeffInterface(ext_row, ext_col)
    local lp = self.model_.lp_
    local value = 0

    local a_matrix_ = lp.a_matrix_
    if a_matrix_:isColwise() then
        for el = a_matrix_.start_[ext_col], a_matrix_.start_[ext_col + 1] - 1 do
            if a_matrix_.index_[el] == ext_row then
                value = a_matrix_.value_[el]
                break
            end
        end
    else
        for el = a_matrix_.start_[ext_row], a_matrix_.start_[ext_row + 1] - 1 do
            if a_matrix_.index_[el] == ext_col then
                value = a_matrix_.value_[el]
                break
            end
        end
    end
    return value
end

function Highs:changeIntegralityInterface(index_collection, integrality)
    local num_integrality = H.dataSize(index_collection)
    -- If a non-positive number of integrality (may) need changing nothing needs
    -- to be done
    if num_integrality <= 0 then return HighsStatus.kOk end
    if H.highsVarTypeUserDataNotNull(self.options_.log_options, integrality, "column integrality") then
        return HighsStatus.kError
    end
    -- Take a copy of the integrality that can be normalised
    local local_integrality = vecRange(integrality, num_integrality)
    -- If changing the integrality for a set of columns, verify that the
    -- set entries are in ascending order
    local return_status = H.changeLpIntegrality(self.model_.lp_, index_collection, local_integrality, self.options_)
    -- Deduce the consequences of new integrality
    self:invalidateModelStatus()
    return return_status
end

function Highs:changeCostsInterface(index_collection, cost)
    local options_ = self.options_
    local num_cost = H.dataSize(index_collection)
    -- If a non-positive number of costs (may) need changing nothing needs to be
    -- done
    if num_cost <= 0 then return HighsStatus.kOk end
    if H.doubleUserDataNotNull(options_.log_options, cost, "column costs") then return HighsStatus.kError end
    -- Take a copy of the cost that can be normalised
    local local_colCost = vecRange(cost, num_cost)
    local return_status = HighsStatus.kOk
    local local_has_infinite_cost = false
    local call_status
    call_status, local_has_infinite_cost = H.assessCosts(options_, 0, index_collection, local_colCost,
        local_has_infinite_cost, options_.infinite_cost)
    return_status = interpretCallStatus(options_.log_options, call_status, return_status, "assessCosts")
    if return_status == HighsStatus.kError then return return_status end
    local lp = self.model_.lp_
    H.changeLpCosts(lp, index_collection, local_colCost, options_.infinite_cost)

    -- Interpret possible introduction of infinite costs
    lp.has_infinite_cost_ = lp.has_infinite_cost_ or local_has_infinite_cost

    -- Deduce the consequences of new costs
    self:invalidateModelStatusSolutionAndInfo()
    -- Determine any implications for simplex data
    self.ekk_instance_:updateStatus(H.LpAction.kNewCosts)
    return HighsStatus.kOk
end

-- bool feasibleWrtBounds(const bool columns = true) const
function Highs:feasibleWrtBounds(columns)
    if columns == nil then columns = true end
    if self.info_.primal_solution_status ~= H.kSolutionStatusFeasible then return false end
    local lp = self.model_.lp_
    local primal_feasibility_tolerance = self.options_.primal_feasibility_tolerance
    local value = columns and self.solution_.col_value or self.solution_.row_value
    local lower = columns and lp.col_lower_ or lp.row_lower_
    local upper = columns and lp.col_upper_ or lp.row_upper_
    local dim = columns and lp.num_col_ or lp.num_row_
    for iX = 0, dim - 1 do
        if value[iX] < lower[iX] - primal_feasibility_tolerance then return false end
        if value[iX] > upper[iX] + primal_feasibility_tolerance then return false end
    end
    return true
end

function Highs:changeColBoundsInterface(index_collection, col_lower, col_upper)
    local options_ = self.options_
    local num_col_bounds = H.dataSize(index_collection)
    -- If a non-positive number of costs (may) need changing nothing needs to be
    -- done
    if num_col_bounds <= 0 then return HighsStatus.kOk end
    local null_data = false
    null_data = H.doubleUserDataNotNull(options_.log_options, col_lower, "column lower bounds") or null_data
    null_data = H.doubleUserDataNotNull(options_.log_options, col_upper, "column upper bounds") or null_data
    if null_data then return HighsStatus.kError end
    -- Take a copy of the cost that can be normalised
    local local_colLower = vecRange(col_lower, num_col_bounds)
    local local_colUpper = vecRange(col_upper, num_col_bounds)
    -- If changing the bounds for a set of columns, ensure that the
    -- set and data are in ascending order
    if index_collection.is_set_ then
        H.sortSetData(index_collection.set_num_entries_, index_collection.set_, col_lower, col_upper, nil,
            local_colLower, local_colUpper, nil)
    end
    local return_status = HighsStatus.kOk
    return_status = interpretCallStatus(options_.log_options,
        H.assessBounds(options_, "col", 0, index_collection, local_colLower, local_colUpper, options_.infinite_bound,
            nil),
        return_status, "assessBounds")
    if return_status == HighsStatus.kError then return return_status end
    local lp = self.model_.lp_

    H.changeLpColBounds(lp, index_collection, local_colLower, local_colUpper)
    -- Update HiGHS basis status and (any) simplex move status of
    -- nonbasic variables whose bounds have changed
    self:setNonbasicStatusInterface(index_collection, true)
    -- Deduce the consequences of new col bounds
    if not self.basis_.useful and self:feasibleWrtBounds() then
        -- Retain the solution if there's no basis, and the solution is
        -- feasible
        self:invalidateModelStatusAndInfo()
    else
        -- Invalidate the solution
        self:invalidateModelStatusSolutionAndInfo()
    end
    -- Determine any implications for simplex data
    self.ekk_instance_:updateStatus(H.LpAction.kNewBounds)
    return return_status
end

function Highs:changeRowBoundsInterface(index_collection, lower, upper)
    local options_ = self.options_
    local num_row_bounds = H.dataSize(index_collection)
    -- If a non-positive number of costs (may) need changing nothing needs to be
    -- done
    if num_row_bounds <= 0 then return HighsStatus.kOk end
    local null_data = false
    null_data = H.doubleUserDataNotNull(options_.log_options, lower, "row lower bounds") or null_data
    null_data = H.doubleUserDataNotNull(options_.log_options, upper, "row upper bounds") or null_data
    if null_data then return HighsStatus.kError end
    -- Take a copy of the cost that can be normalised
    local local_rowLower = vecRange(lower, num_row_bounds)
    local local_rowUpper = vecRange(upper, num_row_bounds)
    -- If changing the bounds for a set of rows, ensure that the
    -- set and data are in ascending order
    if index_collection.is_set_ then
        H.sortSetData(index_collection.set_num_entries_, index_collection.set_, lower, upper, nil, local_rowLower,
            local_rowUpper, nil)
    end
    local return_status = HighsStatus.kOk
    return_status = interpretCallStatus(options_.log_options,
        H.assessBounds(options_, "row", 0, index_collection, local_rowLower, local_rowUpper, options_.infinite_bound,
            nil),
        return_status, "assessBounds")
    if return_status == HighsStatus.kError then return return_status end
    local lp = self.model_.lp_

    H.changeLpRowBounds(lp, index_collection, local_rowLower, local_rowUpper)
    -- Update HiGHS basis status and (any) simplex move status of
    -- nonbasic variables whose bounds have changed
    self:setNonbasicStatusInterface(index_collection, false)
    -- Deduce the consequences of new row bounds
    if not self.basis_.useful and self:feasibleWrtBounds(false) then
        -- Retain the solution if there's no basis, and the solution is
        -- feasible
        self:invalidateModelStatusAndInfo()
    else
        -- Invalidate the solution
        self:invalidateModelStatusSolutionAndInfo()
    end
    -- Determine any implications for simplex data
    self.ekk_instance_:updateStatus(H.LpAction.kNewBounds)
    return return_status
end

-- Change a single coefficient in the matrix
function Highs:changeCoeffInterface(ext_row, ext_col, ext_new_value)
    local options_ = self.options_
    local lp = self.model_.lp_
    -- Ensure that the LP is column-wise
    lp:ensureColwise()
    -- Should alread yhave checked that the row and column indices are
    -- legal, and that the value is not large

    local return_status = H.changeLpMatrixCoeff(options_.log_options, lp, ext_row, ext_col, ext_new_value,
        options_.small_matrix_value)
    -- Deduce the consequences of a changed element
    --
    -- ToDo: Can do something more intelligent if element is in nonbasic
    -- column
    --
    local basic_column = self.basis_.col_status[ext_col] == HighsBasisStatus.kBasic
    --
    -- For now, treat it as if it's a new row
    self:invalidateModelStatusSolutionAndInfo()

    if basic_column then
        -- Basis is retained, but is has to be viewed as alien, since the
        -- basis matrix has changed
        self.basis_.was_alien = true
        self.basis_.alien = true
    end

    -- Determine any implications for simplex data
    self.ekk_instance_:updateStatus(H.LpAction.kNewRows)
    return return_status
end

function Highs:scaleColInterface(col, scale_value)
    local return_status = HighsStatus.kOk
    local lp = self.model_.lp_
    local basis = self.basis_
    local simplex_status = self.ekk_instance_.status_

    -- Ensure that the LP is column-wise
    lp:ensureColwise()
    if col < 0 then return HighsStatus.kError end
    if col >= lp.num_col_ then return HighsStatus.kError end
    if scale_value == 0 then return HighsStatus.kError end

    return_status = interpretCallStatus(self.options_.log_options, H.applyScalingToLpCol(lp, col, scale_value),
        return_status, "applyScalingToLpCol")
    if return_status == HighsStatus.kError then return return_status end

    if scale_value < 0 and basis.valid then
        -- Negative, so flip any nonbasic status
        if basis.col_status[col] == HighsBasisStatus.kLower then
            basis.col_status[col] = HighsBasisStatus.kUpper
        elseif basis.col_status[col] == HighsBasisStatus.kUpper then
            basis.col_status[col] = HighsBasisStatus.kLower
        end
    end
    if simplex_status.initialised_for_solve then
        local simplex_basis = self.ekk_instance_.basis_
        if scale_value < 0 and simplex_status.has_basis then
            -- Negative, so flip any nonbasic status
            if simplex_basis.nonbasicMove_[col] == H.kNonbasicMoveUp then
                simplex_basis.nonbasicMove_[col] = H.kNonbasicMoveDn
            elseif simplex_basis.nonbasicMove_[col] == H.kNonbasicMoveDn then
                simplex_basis.nonbasicMove_[col] = H.kNonbasicMoveUp
            end
        end
    end
    -- Deduce the consequences of a scaled column
    self:invalidateModelStatusSolutionAndInfo()

    -- Determine any implications for simplex data
    self.ekk_instance_:updateStatus(H.LpAction.kScaledCol)
    return HighsStatus.kOk
end

function Highs:scaleRowInterface(row, scale_value)
    local return_status = HighsStatus.kOk
    local lp = self.model_.lp_
    local basis = self.basis_
    local simplex_status = self.ekk_instance_.status_

    -- Ensure that the LP is column-wise
    lp:ensureColwise()

    if row < 0 then return HighsStatus.kError end
    if row >= lp.num_row_ then return HighsStatus.kError end
    if scale_value == 0 then return HighsStatus.kError end

    return_status = interpretCallStatus(self.options_.log_options, H.applyScalingToLpRow(lp, row, scale_value),
        return_status, "applyScalingToLpRow")
    if return_status == HighsStatus.kError then return return_status end

    if scale_value < 0 and basis.valid then
        -- Negative, so flip any nonbasic status
        if basis.row_status[row] == HighsBasisStatus.kLower then
            basis.row_status[row] = HighsBasisStatus.kUpper
        elseif basis.row_status[row] == HighsBasisStatus.kUpper then
            basis.row_status[row] = HighsBasisStatus.kLower
        end
    end
    if simplex_status.initialised_for_solve then
        local simplex_basis = self.ekk_instance_.basis_
        if scale_value < 0 and simplex_status.has_basis then
            -- Negative, so flip any nonbasic status
            local var = lp.num_col_ + row
            if simplex_basis.nonbasicMove_[var] == H.kNonbasicMoveUp then
                simplex_basis.nonbasicMove_[var] = H.kNonbasicMoveDn
            elseif simplex_basis.nonbasicMove_[var] == H.kNonbasicMoveDn then
                simplex_basis.nonbasicMove_[var] = H.kNonbasicMoveUp
            end
        end
    end
    -- Deduce the consequences of a scaled row
    self:invalidateModelStatusSolutionAndInfo()

    -- Determine any implications for simplex data
    self.ekk_instance_:updateStatus(H.LpAction.kScaledRow)
    return HighsStatus.kOk
end

function Highs:setNonbasicStatusInterface(index_collection, columns)
    local highs_basis = self.basis_
    if not highs_basis.valid then return end
    local has_simplex_basis = self.ekk_instance_.status_.has_basis
    local simplex_basis = self.ekk_instance_.basis_
    local lp = self.model_.lp_
    local highs_isInfinity = H.highs_isInfinity
    local kNonbasicMoveUp, kNonbasicMoveDn, kNonbasicMoveZe = H.kNonbasicMoveUp, H.kNonbasicMoveDn, H.kNonbasicMoveZe
    local kIllegalMoveValue, kNonbasicFlagTrue = H.kIllegalMoveValue, H.kNonbasicFlagTrue

    local from_k, to_k = H.limits(index_collection)
    local ix_dim
    if columns then
        ix_dim = lp.num_col_
    else
        ix_dim = lp.num_row_
    end
    -- Surely this is checked elsewhere
    local set_from_ix
    local set_to_ix
    local ignore_from_ix
    local ignore_to_ix = -1
    local current_set_entry = 0
    -- Given a basic-nonbasic partition, all status settings are defined
    -- by the bounds unless boxed, in which case any definitive (ie not
    -- just kNonbasic) existing status is retained. Otherwise, set to
    -- bound nearer to zero
    for k = from_k, to_k do
        set_from_ix, set_to_ix, ignore_from_ix, ignore_to_ix, current_set_entry = H.updateOutInIndex(index_collection,
            set_from_ix, set_to_ix, ignore_from_ix, ignore_to_ix, current_set_entry)
        if columns then
            for iCol = set_from_ix, set_to_ix do
                if highs_basis.col_status[iCol] ~= HighsBasisStatus.kBasic then
                    -- Nonbasic column
                    local lower = lp.col_lower_[iCol]
                    local upper = lp.col_upper_[iCol]
                    local status = highs_basis.col_status[iCol]
                    local move = kIllegalMoveValue
                    if lower == upper then
                        if status == HighsBasisStatus.kNonbasic then status = HighsBasisStatus.kLower end
                        move = kNonbasicMoveZe
                    elseif not highs_isInfinity(-lower) then
                        -- Finite lower bound so boxed or lower
                        if not highs_isInfinity(upper) then
                            -- Finite upper bound so boxed
                            if status == HighsBasisStatus.kNonbasic then
                                -- No definitive status, so set to bound nearer to zero
                                if math_abs(lower) < math_abs(upper) then
                                    status = HighsBasisStatus.kLower
                                    move = kNonbasicMoveUp
                                else
                                    status = HighsBasisStatus.kUpper
                                    move = kNonbasicMoveDn
                                end
                            elseif status == HighsBasisStatus.kLower then
                                move = kNonbasicMoveUp
                            else
                                move = kNonbasicMoveDn
                            end
                        else
                            -- Lower (since upper bound is infinite)
                            status = HighsBasisStatus.kLower
                            move = kNonbasicMoveUp
                        end
                    elseif not highs_isInfinity(upper) then
                        -- Upper
                        status = HighsBasisStatus.kUpper
                        move = kNonbasicMoveDn
                    else
                        -- FREE
                        status = HighsBasisStatus.kZero
                        move = kNonbasicMoveZe
                    end
                    highs_basis.col_status[iCol] = status
                    if has_simplex_basis then
                        simplex_basis.nonbasicFlag_[iCol] = kNonbasicFlagTrue
                        simplex_basis.nonbasicMove_[iCol] = move
                    end
                end
            end
        else
            for iRow = set_from_ix, set_to_ix do
                if highs_basis.row_status[iRow] ~= HighsBasisStatus.kBasic then
                    -- Nonbasic column
                    local lower = lp.row_lower_[iRow]
                    local upper = lp.row_upper_[iRow]
                    local status = highs_basis.row_status[iRow]
                    local move = kIllegalMoveValue
                    if lower == upper then
                        if status == HighsBasisStatus.kNonbasic then status = HighsBasisStatus.kLower end
                        move = kNonbasicMoveZe
                    elseif not highs_isInfinity(-lower) then
                        -- Finite lower bound so boxed or lower
                        if not highs_isInfinity(upper) then
                            -- Finite upper bound so boxed
                            if status == HighsBasisStatus.kNonbasic then
                                -- No definitive status, so set to bound nearer to zero
                                if math_abs(lower) < math_abs(upper) then
                                    status = HighsBasisStatus.kLower
                                    move = kNonbasicMoveDn
                                else
                                    status = HighsBasisStatus.kUpper
                                    move = kNonbasicMoveUp
                                end
                            elseif status == HighsBasisStatus.kLower then
                                move = kNonbasicMoveDn
                            else
                                move = kNonbasicMoveUp
                            end
                        else
                            -- Lower (since upper bound is infinite)
                            status = HighsBasisStatus.kLower
                            move = kNonbasicMoveDn
                        end
                    elseif not highs_isInfinity(upper) then
                        -- Upper
                        status = HighsBasisStatus.kUpper
                        move = kNonbasicMoveUp
                    else
                        -- FREE
                        status = HighsBasisStatus.kZero
                        move = kNonbasicMoveZe
                    end
                    highs_basis.row_status[iRow] = status
                    if has_simplex_basis then
                        simplex_basis.nonbasicFlag_[lp.num_col_ + iRow] = kNonbasicFlagTrue
                        simplex_basis.nonbasicMove_[lp.num_col_ + iRow] = move
                    end
                end
            end
        end
        if ignore_to_ix >= ix_dim - 1 then break end
    end
end

function Highs:appendNonbasicColsToBasisInterface(ext_num_new_col)
    if ext_num_new_col == 0 then return end
    local highs_basis = self.basis_
    if not highs_basis.useful then return end
    local has_simplex_basis = self.ekk_instance_.status_.has_basis
    local simplex_basis = self.ekk_instance_.basis_
    local lp = self.model_.lp_
    local highs_isInfinity = H.highs_isInfinity
    local kNonbasicMoveUp, kNonbasicMoveDn, kNonbasicMoveZe = H.kNonbasicMoveUp, H.kNonbasicMoveDn, H.kNonbasicMoveZe

    -- Add nonbasic structurals
    local newNumCol = lp.num_col_ + ext_num_new_col
    local newNumTot = newNumCol + lp.num_row_
    vecResize(highs_basis.col_status, newNumCol, HighsBasisStatus.kLower)
    if has_simplex_basis then
        vecResize(simplex_basis.nonbasicFlag_, newNumTot)
        vecResize(simplex_basis.nonbasicMove_, newNumTot)
        -- Shift the row data in basicIndex, nonbasicFlag and nonbasicMove if
        -- necessary
        for iRow = lp.num_row_ - 1, 0, -1 do
            local iCol = simplex_basis.basicIndex_[iRow]
            if iCol >= lp.num_col_ then
                -- This basic variable is a row, so shift its index
                simplex_basis.basicIndex_[iRow] = simplex_basis.basicIndex_[iRow] + ext_num_new_col
            end
            simplex_basis.nonbasicFlag_[newNumCol + iRow] = simplex_basis.nonbasicFlag_[lp.num_col_ + iRow]
            simplex_basis.nonbasicMove_[newNumCol + iRow] = simplex_basis.nonbasicMove_[lp.num_col_ + iRow]
        end
    end
    -- Make any new columns nonbasic
    for iCol = lp.num_col_, newNumCol - 1 do
        local lower = lp.col_lower_[iCol]
        local upper = lp.col_upper_[iCol]
        local status = HighsBasisStatus.kNonbasic
        local move = H.kIllegalMoveValue
        if lower == upper then
            -- Fixed
            status = HighsBasisStatus.kLower
            move = kNonbasicMoveZe
        elseif not highs_isInfinity(-lower) then
            -- Finite lower bound so boxed or lower
            if not highs_isInfinity(upper) then
                -- Finite upper bound so boxed
                if math_abs(lower) < math_abs(upper) then
                    status = HighsBasisStatus.kLower
                    move = kNonbasicMoveUp
                else
                    status = HighsBasisStatus.kUpper
                    move = kNonbasicMoveDn
                end
            else
                -- Lower (since upper bound is infinite)
                status = HighsBasisStatus.kLower
                move = kNonbasicMoveUp
            end
        elseif not highs_isInfinity(upper) then
            -- Upper
            status = HighsBasisStatus.kUpper
            move = kNonbasicMoveDn
        else
            -- FREE
            status = HighsBasisStatus.kZero
            move = kNonbasicMoveZe
        end
        highs_basis.col_status[iCol] = status
        if has_simplex_basis then
            simplex_basis.nonbasicFlag_[iCol] = H.kNonbasicFlagTrue
            simplex_basis.nonbasicMove_[iCol] = move
        end
    end
end

function Highs:appendBasicRowsToBasisInterface(ext_num_new_row)
    if ext_num_new_row == 0 then return end
    local highs_basis = self.basis_
    if not highs_basis.useful then return end
    local has_simplex_basis = self.ekk_instance_.status_.has_basis
    local simplex_basis = self.ekk_instance_.basis_
    local lp = self.model_.lp_

    -- Add basic logicals
    -- Add the new rows to the Highs basis
    local newNumRow = lp.num_row_ + ext_num_new_row
    vecResize(highs_basis.row_status, newNumRow, HighsBasisStatus.kLower)
    for iRow = lp.num_row_, newNumRow - 1 do highs_basis.row_status[iRow] = HighsBasisStatus.kBasic end
    if has_simplex_basis then
        -- Add the new rows to the simplex basis
        local newNumTot = lp.num_col_ + newNumRow
        vecResize(simplex_basis.nonbasicFlag_, newNumTot)
        vecResize(simplex_basis.nonbasicMove_, newNumTot)
        vecResize(simplex_basis.basicIndex_, newNumRow)
        for iRow = lp.num_row_, newNumRow - 1 do
            simplex_basis.nonbasicFlag_[lp.num_col_ + iRow] = H.kNonbasicFlagFalse
            simplex_basis.nonbasicMove_[lp.num_col_ + iRow] = 0
            simplex_basis.basicIndex_[iRow] = lp.num_col_ + iRow
        end
    end
end

-- Get the basic variables, performing INVERT if necessary
function Highs:getBasicVariablesInterface(basic_variables)
    local return_status = HighsStatus.kOk
    local lp = self.model_.lp_
    local num_row = lp.num_row_
    local num_col = lp.num_col_
    local ekk_status = self.ekk_instance_.status_
    -- For an LP with no rows the solution is vacuous
    if num_row == 0 then return return_status end
    if not self.basis_.valid then
        highsLogUser(self.options_.log_options, HighsLogType.kError,
            "getBasicVariables called without a HiGHS basis\n")
        return HighsStatus.kError
    end
    if not ekk_status.has_invert then
        -- The LP has no invert to use, so have to set one up, but only
        -- for the current basis, so return_value is the rank deficiency.
        local solver_object = H.HighsLpSolverObject.new(lp, self.basis_, self.solution_, self.info_,
            self.ekk_instance_, self.callback_, self.options_, self.timer_)
        solver_object:setProfiling(self.profiling_)
        local only_from_known_basis = true
        return_status = interpretCallStatus(self.options_.log_options,
            need("formSimplexLpBasisAndFactor")(solver_object, only_from_known_basis), return_status,
            "formSimplexLpBasisAndFactor")
        if return_status ~= HighsStatus.kOk then return return_status end
    end

    local basicIndex_ = self.ekk_instance_.basis_.basicIndex_
    for row = 0, num_row - 1 do
        local var = basicIndex_[row]
        if var < num_col then
            basic_variables[row] = var
        else
            basic_variables[row] = -(1 + var - num_col)
        end
    end
    return return_status
end

-- Solve (transposed) system involving the basis matrix

-- HighsStatus basisSolveInterface(const vector<double>& rhs, double* solution_vector, HighsInt* solution_num_nz,
--                                 HighsInt* solution_indices, bool transpose): returns status, solution_num_nz
function Highs:basisSolveInterface(rhs, solution_vector, ...)
    local solution_indices, transpose
    if select("#", ...) >= 3 then
        -- the argument list of the C++, with solution_num_nz in it
        local _
        _, solution_indices, transpose = ...
    else
        solution_indices, transpose = ...
    end
    local solution_num_nz
    local return_status = HighsStatus.kOk
    local lp = self.model_.lp_
    local num_row = lp.num_row_
    -- For an LP with no rows the solution is vacuous
    if num_row == 0 then return return_status, solution_num_nz end
    -- EKK must have an INVERT, but simplex NLA may need the pointer to
    -- its LP to be refreshed so that it can use its scale factors
    -- Reset the simplex NLA LP and scale pointers for the unscaled LP
    self.ekk_instance_:setNlaPointersForLpAndScale(lp)
    -- Set up solve vector with suitably scaled RHS
    local solve_vector = H.HVector.new()
    solve_vector:setup(num_row)
    solve_vector:clear()
    local rhs_num_nz = 0
    for iRow = 0, num_row - 1 do
        if rhs[iRow] ~= 0 then
            solve_vector.index[rhs_num_nz] = iRow
            rhs_num_nz = rhs_num_nz + 1
            solve_vector.array[iRow] = rhs[iRow]
        end
    end
    solve_vector.count = rhs_num_nz
    --
    -- Note that solve_vector.count is just used to determine whether
    -- hyper-sparse solves should be used. The indices of the nonzeros
    -- in the solution are always accumulated. There's no switch (such
    -- as setting solve_vector.count = num_row+1) to not do this.
    --
    -- Get expected_density from analysis during simplex solve.
    local expected_density = 1
    if transpose then
        self.ekk_instance_:btran(solve_vector, expected_density)
    else
        self.ekk_instance_:ftran(solve_vector, expected_density)
    end
    -- Extract the solution
    if solution_indices == nil then
        -- Nonzeros in the solution not required
        if solve_vector.count > num_row then
            -- Solution nonzeros not known
            for iRow = 0, num_row - 1 do solution_vector[iRow] = solve_vector.array[iRow] end
        else
            -- Solution nonzeros are known
            for iRow = 0, num_row - 1 do solution_vector[iRow] = 0 end
            for iX = 0, solve_vector.count - 1 do
                local iRow = solve_vector.index[iX]
                solution_vector[iRow] = solve_vector.array[iRow]
            end
        end
    else
        -- Nonzeros in the solution are required
        if solve_vector.count > num_row then
            -- Solution nonzeros not known
            -- (HiGHS sets the pointer solution_num_nz, not what it points to, to zero here and then
            -- writes through it; what is meant is done)
            solution_num_nz = 0
            for iRow = 0, num_row - 1 do
                solution_vector[iRow] = 0
                if solve_vector.array[iRow] ~= 0 then
                    solution_vector[iRow] = solve_vector.array[iRow]
                    solution_indices[solution_num_nz] = iRow
                    solution_num_nz = solution_num_nz + 1
                end
            end
        else
            -- Solution nonzeros are known
            for iRow = 0, num_row - 1 do solution_vector[iRow] = 0 end
            for iX = 0, solve_vector.count - 1 do
                local iRow = solve_vector.index[iX]
                solution_vector[iRow] = solve_vector.array[iRow]
                solution_indices[iX] = iRow
            end
            solution_num_nz = solve_vector.count
        end
    end
    return HighsStatus.kOk, solution_num_nz
end

function Highs:zeroIterationCounts()
    local info_ = self.info_
    info_.simplex_iteration_count = 0
    info_.ipm_iteration_count = 0
    info_.crossover_iteration_count = 0
    info_.pdlp_iteration_count = 0
    info_.qp_iteration_count = 0
end

-- HighsStatus getDualRayInterface(bool& has_dual_ray, double* dual_ray_value): returns status, has_dual_ray.
-- Called with one argument, it is dual_ray_value and has_dual_ray starts false (as Highs::getDualRay sets it).
function Highs:getDualRayInterface(...)
    local has_dual_ray, dual_ray_value
    if select("#", ...) >= 2 then
        has_dual_ray, dual_ray_value = ...
    else
        has_dual_ray, dual_ray_value = false, ...
    end
    local return_status = HighsStatus.kOk
    local lp = self.model_.lp_
    local num_row = lp.num_row_
    local options_ = self.options_
    local ekk_instance_ = self.ekk_instance_
    -- For an LP with no rows the dual ray is vacuous
    if num_row == 0 then return return_status, has_dual_ray end
    local has_invert = ekk_instance_.status_.has_invert
    has_dual_ray = ekk_instance_.dual_ray_record_.index ~= H.kNoRayIndex

    -- Declare identifiers to save column costs, integrality, any
    -- Hessian and the presolve setting, and a flag to know when they
    -- should be recovered
    local col_cost
    local hessian = H.HighsHessian.new()
    local solve_relaxation
    local presolve
    local solver
    local allow_unbounded_or_infeasible
    local solve_feasibility_problem = false
    local is_qp = self.model_:isQp()

    if dual_ray_value ~= nil then
        -- User wants a dual ray whatever
        if not has_dual_ray or not has_invert then
            -- No dual ray is known, or no INVERT to compute it
            --
            -- No point in trying to get a dual ray if the model status is
            -- optimal
            if self.model_status_ == HighsModelStatus.kOptimal then
                highsLogUser(options_.log_options, HighsLogType.kInfo,
                    "Model status is optimal, so no dual ray is available\n")
                return return_status, has_dual_ray
            end
            highsLogUser(options_.log_options, HighsLogType.kInfo, "Solving LP to try to compute dual ray\n")
            -- Save the column costs, any Hessian, the relaxation, presolve
            -- and solver settings, so that the feasibility problem is
            -- solved to yield a basic solution
            col_cost = vecCopy(lp.col_cost_)
            if is_qp then hessian = self.model_.hessian_:copy() end
            solve_relaxation = options_.solve_relaxation
            presolve = options_.presolve
            solver = options_.solver
            allow_unbounded_or_infeasible = options_.allow_unbounded_or_infeasible
            solve_feasibility_problem = true
            -- Zero the costs and Hessian
            local zero_costs = vecNew(lp.num_col_, 0)
            -- Take a copy of the primal ray record, since this will be
            -- cleared by calling changeColsCost
            local primal_ray_record = ekk_instance_.primal_ray_record_:getRayRecord()
            self:changeColsCost(0, lp.num_col_ - 1, zero_costs)
            -- Reinstate the primal ray record
            ekk_instance_.primal_ray_record_:setRayRecord(primal_ray_record)
            if is_qp then
                local zero_hessian = H.HighsHessian.new()
                self:passHessian(zero_hessian)
            end
            --
            options_.solve_relaxation = true
            options_.presolve = H.kHighsOffString
            options_.solver = H.kSimplexString
            options_.allow_unbounded_or_infeasible = false
            local call_status = self:run()
            -- Restore the column costs, any Hessian, the relaxation,
            -- presolve and solver settings
            options_.solve_relaxation = solve_relaxation
            options_.presolve = presolve
            options_.solver = solver
            options_.allow_unbounded_or_infeasible = allow_unbounded_or_infeasible

            vecSet(lp.col_cost_, col_cost)
            if is_qp then self.model_.hessian_:assign(hessian) end
            if call_status ~= HighsStatus.kOk then return_status = call_status end
            has_dual_ray = ekk_instance_.dual_ray_record_.index ~= H.kNoRayIndex
            has_invert = ekk_instance_.status_.has_invert
        end
        if has_dual_ray then
            local dual_ray_record_ = ekk_instance_.dual_ray_record_
            if dual_ray_record_.value.n ~= 0 then
                -- Dual ray is already computed
                highsLogUser(options_.log_options, HighsLogType.kInfo, "Copying known dual ray\n")
                for iRow = 0, num_row - 1 do dual_ray_value[iRow] = dual_ray_record_.value[iRow] end
            elseif has_invert then
                -- Dual ray is known and can be calculated
                highsLogUser(options_.log_options, HighsLogType.kInfo, "Solving linear system to compute dual ray\n")
                local iRow = dual_ray_record_.index
                local rhs = vecNew(num_row, 0)
                rhs[iRow] = dual_ray_record_.sign
                -- (HighsInt* dual_ray_num_nz = 0, a null pointer)
                self:basisSolveInterface(rhs, dual_ray_value, nil, nil, true)
                -- Now save the dual ray itself
                vecResize(dual_ray_record_.value, num_row)
                for iRow = 0, num_row - 1 do dual_ray_record_.value[iRow] = dual_ray_value[iRow] end
            else
                -- Dual ray is known but cannot be calculated
                highsLogUser(options_.log_options, HighsLogType.kError,
                    "No LP invertible representation to compute dual ray\n")
                return_status = HighsStatus.kError
            end
        else
            highsLogUser(options_.log_options, HighsLogType.kInfo, "No dual ray found\n")
            return_status = HighsStatus.kOk
        end
    end
    if solve_feasibility_problem then
        -- Feasibility problem has been solved, so any objective-related
        -- information has been lost. Reverting the objective function via
        -- Highs calls clears info_, so better to just copy the data
        -- directly and set the info_ entries that are no longer valid
        --
        -- The relaxation for an infeasible MIP may be feasible - so no
        -- ray is generated - so make sure (#2415) that the primal
        -- solution status is reset
        local info_ = self.info_
        info_.primal_solution_status = H.kSolutionStatusNone
        -- Modify the objective-related information
        info_.dual_solution_status = H.kSolutionStatusNone
        info_.objective_function_value = 0
        info_:invalidateDualKkt()
        if has_dual_ray then
            -- (HiGHS asserts that there are primal or semi infeasibilities, and that the model
            -- status is kInfeasible)
        else
            -- If someone has tried to get a dual ray for a feasible problem
            -- - or if the relaxation is feasible - then any model and
            -- primal KKT status of the original model has been lost
            info_:invalidatePrimalKkt()
            self.model_status_ = HighsModelStatus.kNotset
        end
    end
    return return_status, has_dual_ray
end

-- HighsStatus getPrimalRayInterface(bool& has_primal_ray, double* primal_ray_value): returns status,
-- has_primal_ray. Called with one argument, it is primal_ray_value and has_primal_ray starts false.
function Highs:getPrimalRayInterface(...)
    local has_primal_ray, primal_ray_value
    if select("#", ...) >= 2 then
        has_primal_ray, primal_ray_value = ...
    else
        has_primal_ray, primal_ray_value = false, ...
    end
    local return_status = HighsStatus.kOk
    local lp = self.model_.lp_
    local num_row = lp.num_row_
    local num_col = lp.num_col_
    local options_ = self.options_
    local ekk_instance_ = self.ekk_instance_
    -- For an LP with no rows the primal ray is vacuous
    if num_row == 0 then return return_status, has_primal_ray end
    if self.model_:isQp() then
        highsLogUser(options_.log_options, HighsLogType.kInfo, "Cannot find primal ray for unbounded QP\n")
        return HighsStatus.kError, has_primal_ray
    end
    local has_invert = ekk_instance_.status_.has_invert
    has_primal_ray = ekk_instance_.primal_ray_record_.index ~= H.kNoRayIndex

    local solve_relaxation
    local presolve
    local solver
    local allow_unbounded_or_infeasible
    local solve_unboundedness_problem = false

    if primal_ray_value ~= nil then
        -- User wants a primal ray whatever
        if not has_primal_ray or not has_invert then
            -- No primal ray is known, or no INVERT to compute it
            --
            -- No point in trying to get a primal ray if the model status is
            -- optimal
            if self.model_status_ == HighsModelStatus.kOptimal then
                highsLogUser(options_.log_options, HighsLogType.kInfo,
                    "Model status is optimal, so no primal ray is available\n")
                return return_status, has_primal_ray
            end
            highsLogUser(options_.log_options, HighsLogType.kInfo, "Solving LP to try to compute primal ray\n")
            -- Save the relaxation, presolve and solver settings
            solve_relaxation = options_.solve_relaxation
            presolve = options_.presolve
            solver = options_.solver
            allow_unbounded_or_infeasible = options_.allow_unbounded_or_infeasible
            solve_unboundedness_problem = true
            options_.solve_relaxation = true
            options_.presolve = H.kHighsOffString
            options_.solver = H.kSimplexString
            options_.allow_unbounded_or_infeasible = false
            local call_status = self:run()
            -- Restore the relaxation, presolve and solver settings
            options_.solve_relaxation = solve_relaxation
            options_.presolve = presolve
            options_.solver = solver
            options_.allow_unbounded_or_infeasible = allow_unbounded_or_infeasible
            if call_status ~= HighsStatus.kOk then return_status = call_status end
            has_primal_ray = ekk_instance_.primal_ray_record_.index ~= H.kNoRayIndex
            has_invert = ekk_instance_.status_.has_invert
        end
        if has_primal_ray then
            local primal_ray_record_ = ekk_instance_.primal_ray_record_
            if primal_ray_record_.value.n ~= 0 then
                -- Primal ray is already computed
                highsLogUser(options_.log_options, HighsLogType.kInfo, "Copying known primal ray\n")
                for iCol = 0, num_col - 1 do primal_ray_value[iCol] = primal_ray_record_.value[iCol] end
                return return_status, has_primal_ray
            elseif has_invert then
                -- Primal ray is known and can be calculated
                highsLogUser(options_.log_options, HighsLogType.kInfo,
                    "Solving linear system to compute primal ray\n")
                local col = primal_ray_record_.index
                -- Get this pivotal column
                local column = vecNew(num_row, 0)
                local rhs = vecNew(num_row, 0)
                lp:ensureColwise()
                local primal_ray_sign = primal_ray_record_.sign
                if col < num_col then
                    local a_matrix_ = lp.a_matrix_
                    for iEl = a_matrix_.start_[col], a_matrix_.start_[col + 1] - 1 do
                        rhs[a_matrix_.index_[iEl]] = primal_ray_sign * a_matrix_.value_[iEl]
                    end
                else
                    rhs[col - num_col] = primal_ray_sign
                end
                -- (HighsInt* column_num_nz = 0, a null pointer)
                self:basisSolveInterface(rhs, column, nil, nil, false)
                -- Now zero primal_ray_value and scatter the column according to
                -- the basic variables.
                for iCol = 0, num_col - 1 do primal_ray_value[iCol] = 0 end
                for iRow = 0, num_row - 1 do
                    local iCol = ekk_instance_.basis_.basicIndex_[iRow]
                    if iCol < num_col then primal_ray_value[iCol] = column[iRow] end
                end
                if col < num_col then primal_ray_value[col] = -primal_ray_sign end
                -- Now save the primal ray itself
                vecResize(primal_ray_record_.value, num_col)
                for iCol = 0, num_col - 1 do primal_ray_record_.value[iCol] = primal_ray_value[iCol] end
            end
        else
            highsLogUser(options_.log_options, HighsLogType.kInfo, "No primal ray found\n")
            return_status = HighsStatus.kOk
        end
    end
    local is_mip = self.model_:isMip()
    if solve_unboundedness_problem then
        if is_mip then
            -- Unboundedness LP has been solved, but that will give dual
            -- solution status kInfeasible which, for a MIP is not correct
            self.info_.dual_solution_status = H.kSolutionStatusNone
            self.info_:invalidateDualKkt()
        end
        -- (if has_primal_ray, HiGHS asserts dual infeasibilities for an LP and the model status
        -- kUnbounded)
    end
    return return_status, has_primal_ray
end

function Highs:getRangingInterface()
    local solver_object = H.HighsLpSolverObject.new(self.model_.lp_, self.basis_, self.solution_, self.info_,
        self.ekk_instance_, self.callback_, self.options_, self.timer_)
    solver_object:setProfiling(self.profiling_)
    solver_object.model_status_ = self.model_status_
    return need("getRangingData")(self.ranging_, solver_object)
end

-- A constant of lp_data/HighsIis (kIisModelStatus..., kIisBoundStatus...), read when it is used
local function iisConst(name)
    local value = H[name]
    if value == nil then H.notPorted("HighsIis") end
    return value
end

-- const bool kIisDevReport = false (HighsIis.h)
local function iisDevReport()
    local value = H.kIisDevReport
    return value == true
end

-- original_options and original_callback_active are the copies the caller took (passed by
-- reference to const in C++); options_ itself may be passed, and is then copied first
function Highs:getIisInterfaceReturn(return_status, original_options, original_callback_active)
    local iis_ = iisOf(self)
    if original_options == self.options_ then original_options = original_options:copy() end
    if original_callback_active == self.callback_.active then original_callback_active = vecCopy(original_callback_active) end
    -- Restore options and callbacks
    self.options_:assign(original_options)
    for i = H.kCallbackMin, H.kCallbackMax do
        if original_callback_active[i] then self:startCallback(i) end
    end

    -- Exit early if there was an error
    if return_status == HighsStatus.kError then
        -- Report final results
        iis_:reportFinal(original_options)
        return return_status
    end

    -- A valid HighsIis instance is one for which the information is
    -- known to be correct
    --
    -- In the case of a system that's feasible this will give empty
    -- HighsIis::col_index_ and HighsIis::row_index_
    --
    -- If the system is infeasible, then it's possible that only an IS
    -- (not an IIS) has been formed. This will be identified by the
    -- HighsIis::col_bound_ and HighsIis::row_bound_ of the columns and
    -- rows in HighsIis::col_index_ and HighsIis::row_index_ being
    -- kIisStatusMaybeInConflict, rather than kIisStatusInConflict
    --
    -- The columns and rows not in HighsIis::col_index_ and
    -- HighsIis::row_index_ have HighsIis::col_bound_ and
    -- HighsIis::row_bound_ values set to kIisStatusNotInConflict

    -- If the IIS process has identified infeasibility, then set
    if iis_.status_ >= iisConst("kIisModelStatusTimeLimit") then self.model_status_ = HighsModelStatus.kInfeasible end

    local lp = self.model_.lp_
    local has_is = iis_.col_index_.n ~= 0 or iis_.row_index_.n ~= 0
    local has_iis = iis_.status_ == iisConst("kIisModelStatusIrreducible")

    local opts = self.options_:copy()
    opts.time_limit = kHighsInf
    opts.simplex_iteration_limit = kHighsIInf
    opts.objective_bound = kHighsInf

    if has_is then
        -- Construct the HighsIis LP
        iis_:setLp(lp)
        -- Check that the LP data are OK (correspond to original model
        -- reduced to HighsIis col/row and bound data).
        local lp_data_ok = iis_:lpDataOk(lp, opts)
        if not lp_data_ok then
            -- Report final results
            iis_:reportFinal(original_options)
            return HighsStatus.kError
        end
        -- Check that the HighsIis LP has the property of being infeasible
        -- and, if a true IIS is claimed, optimal/unbounded if any bound
        -- is relaxed
        local lp_ok = iis_:lpOk(opts)
        if not lp_ok then
            -- If we fail to prove infeasibility mark candidate set as invalid and
            -- return with a warning
            iis_.valid_ = false
            if iis_.status_ ~= iisConst("kIisModelStatusTimeLimit") then
                iis_.status_ = iisConst("kIisModelStatusUnknown")
            end
            -- Report final results
            iis_:reportFinal(original_options)
            return HighsStatus.kWarning
        end
    end
    -- Construct the ISS status vectors for cols and rows of original
    -- model
    iis_:setStatus(lp)
    -- Check consistency of the col/row_index_ and col/row_status_
    local index_status_ok = iis_:indexStatusOk(lp)
    if not index_status_ok then
        iis_:reportFinal(original_options)
        return HighsStatus.kError
    end

    -- Report final results
    iis_:reportFinal(original_options)
    return return_status
end

function Highs:getIisInterface()
    local iis_ = iisOf(self)
    local options_ = self.options_
    local callback_ = self.callback_
    if self.model_status_ == HighsModelStatus.kOptimal or self.model_status_ == HighsModelStatus.kUnbounded then
        -- Strange to call getIis for a model that's known to be feasible
        highsLogUser(options_.log_options, HighsLogType.kInfo,
            "Calling Highs::getIis for a model that is known to be feasible\n")
        iis_:clear()
        -- No IIS exists, so validate the empty HighsIis instance
        iis_.valid_ = true
        iis_.status_ = iisConst("kIisModelStatusFeasible")
        return self:getIisInterfaceReturn(HighsStatus.kOk, options_, callback_.active)
    end
    -- Early exit for existing valid IIS
    if iis_.valid_ then return self:getIisInterfaceReturn(HighsStatus.kOk, options_, callback_.active) end
    -- Clear IIS
    iis_:clear()
    -- Check for trivial IIS: empty infeasible row or inconsistent bounds
    local lp = self.model_.lp_
    if iis_:trivial(lp, options_) then
        return self:getIisInterfaceReturn(HighsStatus.kOk, options_, callback_.active)
    end
    local num_row = lp.num_row_
    if num_row == 0 then
        -- For an LP with no rows, the only scope for infeasibility is
        -- inconsistent columns bounds - which has already been assessed,
        -- so validate the empty HighsIis instance
        iis_.valid_ = true
        return self:getIisInterfaceReturn(HighsStatus.kOk, options_, callback_.active)
    end
    -- Look for infeasible rows based on row value bounds
    if iis_:rowValueBounds(lp, options_) then
        return self:getIisInterfaceReturn(HighsStatus.kOk, options_, callback_.active)
    end
    -- Don't continue with more expensive techniques if using the IIS
    -- light strategy
    if options_.iis_strategy == H.kIisStrategyLight then
        return self:getIisInterfaceReturn(HighsStatus.kOk, options_, callback_.active)
    end
    -- Clear IIS
    iis_:clear()
    -- Save original options
    local original_options = options_:copy()
    -- Save original active callbacks and disable all except for
    -- kCallbackLogging and kCallbackSimplexInterrupt
    local original_callback_active = vecCopy(callback_.active)
    for i = H.kCallbackMin, H.kCallbackMax do
        if i ~= H.kCallbackLogging and i ~= H.kCallbackSimplexInterrupt and callback_.active[i] then
            self:stopCallback(i)
        end
    end
    -- Zero out all clocks and set time_limit to iis_time_limit
    self:zeroAllClocks()
    self:setOptionValue("time_limit", options_.iis_time_limit)
    -- Disallow kIterationLimit and kObjectiveBound model statuses
    self:setOptionValue("simplex_iteration_limit", kHighsIInf)
    self:setOptionValue("objective_bound", kHighsInf)
    -- Disallow kUnboundedOrInfeasible model status
    self:setOptionValue("allow_unbounded_or_infeasible", false)
    -- Run model with new options if needed
    local model_status_ = self.model_status_
    if model_status_ == HighsModelStatus.kNotset or model_status_ == HighsModelStatus.kIterationLimit or
        model_status_ == HighsModelStatus.kObjectiveBound or model_status_ == HighsModelStatus.kInterrupt or
        model_status_ == HighsModelStatus.kTimeLimit or model_status_ == HighsModelStatus.kUnboundedOrInfeasible then
        highsLogUser(options_.log_options, HighsLogType.kInfo,
            "Model status is %s. Resolving to establish infeasibility " .. "before computing IIS\n\n",
            self:modelStatusToString(self.model_status_))
        local simplex_time = -self:getRunTime()
        local simplex_iterations = -self.info_.simplex_iteration_count
        self:optimizeModel()
        simplex_time = simplex_time + self:getRunTime()
        simplex_iterations = simplex_iterations + self.info_.simplex_iteration_count
        iis_.info_:update(simplex_time, simplex_iterations)
        highsLogUser(options_.log_options, HighsLogType.kInfo, "\n")
    end
    if self.model_status_ == HighsModelStatus.kOptimal or self.model_status_ == HighsModelStatus.kUnbounded then
        -- Model became feasible
        highsLogUser(options_.log_options, HighsLogType.kInfo, "Model became feasible\n")
        -- No IIS exists, so validate the empty HighsIis instance
        iis_.valid_ = true
        iis_.status_ = iisConst("kIisModelStatusFeasible")
        iis_.strategy_ = options_.iis_strategy
        return self:getIisInterfaceReturn(HighsStatus.kOk, original_options, original_callback_active)
    elseif self.model_status_ == HighsModelStatus.kTimeLimit then
        -- Time limit reached
        highsLogUser(options_.log_options, HighsLogType.kError,
            "Time limit reached prior to establishing infeasibility\n")
        iis_.status_ = iisConst("kIisModelStatusTimeLimit")
        iis_.strategy_ = options_.iis_strategy
        return self:getIisInterfaceReturn(HighsStatus.kError, original_options, original_callback_active)
    elseif self.model_status_ ~= HighsModelStatus.kInfeasible then
        -- kModelEmpty, kModelError, kSolveError, kMemoryLimit, kUnknown model
        -- status
        highsLogUser(options_.log_options, HighsLogType.kError, "Can not compute IIS for a model with status %s\n",
            self:modelStatusToString(self.model_status_))
        iis_.strategy_ = options_.iis_strategy
        return self:getIisInterfaceReturn(HighsStatus.kError, original_options, original_callback_active)
    end

    -- Construct an IS from ray or lp
    local ray_option =
    -- kIisStrategyFromRay & options_.iis_strategy;
        false
    local lp_option = band(H.kIisStrategyFromLp, options_.iis_strategy) ~= 0
    if ray_option and not self.ekk_instance_.status_.has_invert then
        -- Model is known to be infeasible, and a dual ray option is
        -- chosen, but it has no INVERT, presumably because infeasibility
        -- detected in presolve, so solve without presolve
        local presolve = options_.presolve
        options_.presolve = H.kHighsOffString

        local simplex_time = -self:getRunTime()
        local simplex_iterations = -self.info_.simplex_iteration_count
        self:optimizeModel()
        options_.presolve = presolve
        simplex_time = simplex_time + self:getRunTime()
        simplex_iterations = simplex_iterations + self.info_.simplex_iteration_count
        iis_.info_:update(simplex_time, simplex_iterations)

        -- Model should remain infeasible!
        if self.model_status_ == HighsModelStatus.kTimeLimit then
            -- Time limit reached
            iis_.status_ = iisConst("kIisModelStatusTimeLimit")
            return self:getIisInterfaceReturn(HighsStatus.kError, original_options, original_callback_active)
        elseif self.model_status_ ~= HighsModelStatus.kInfeasible then
            highsLogUser(options_.log_options, HighsLogType.kError,
                "Model status has switched from %s to %s when solving without " .. "presolve\n",
                self:modelStatusToString(HighsModelStatus.kInfeasible), self:modelStatusToString(self.model_status_))
            return self:getIisInterfaceReturn(HighsStatus.kError, original_options, original_callback_active)
        end
    end
    local has_dual_ray = self.ekk_instance_.dual_ray_record_.index ~= H.kNoRayIndex
    if ray_option and not has_dual_ray then
        highsLogUser(options_.log_options, HighsLogType.kWarning, "No known dual ray from which to compute IIS\n")
    end
    ray_option = ray_option and has_dual_ray
    local return_status = HighsStatus.kOk
    if ray_option then
        -- Compute the dual ray to identify an infeasible subset of rows
        local iRow = self.ekk_instance_.dual_ray_record_.index
        local rhs = vecNew(num_row, 0)
        rhs[iRow] = 1
        local dual_ray_value = vecNew(num_row, 0)
        self:basisSolveInterface(rhs, dual_ray_value, nil, nil, true)
        for iRow = 0, lp.num_row_ - 1 do
            if dual_ray_value[iRow] ~= 0 then vecPush(iis_.row_index_, iRow) end
        end
    elseif lp_option then
        -- Full LP option chosen or no dual ray to use
        -- Apply the elasticity filter to the whole model in order to
        -- determine an infeasible subset of rows
        return_status = self:elasticityFilter(-1.0, -1.0, 1.0, nil, nil, nil, true)
    end
    -- Do not continue if not using kIisStrategyIrreducible
    if band(H.kIisStrategyIrreducible, self.options_.iis_strategy) == 0 then
        return self:getIisInterfaceReturn(return_status, original_options, original_callback_active)
    end
    -- If neither ray and lp options were requested or if they fail to produce a
    -- valid IS, make one consisting of all constraints
    if not iis_.valid_ or iis_.status_ ~= iisConst("kIisModelStatusReducible") then
        iis_.valid_ = true
        iis_.status_ = iisConst("kIisModelStatusReducible")
        for iRow = 0, lp.num_row_ - 1 do vecPush(iis_.row_index_, iRow) end
    end

    -- A subset of infeasible rows, so at least have a reducible
    -- infeasibility set

    --  Attempt to compute a true IIS
    --
    --  To do this the matrix must be column-wise
    self.model_.lp_.a_matrix_:ensureColwise()
    return_status = iis_:deduce(lp, options_, callback_, self.basis_)

    -- Analyse the LP solution data
    local info = iis_.info_
    local num_lp_solved = info.num_lp_solved
    local min_time = info.min_simplex_time
    local sum_time = info.sum_simplex_times
    local max_time = info.max_simplex_time
    local min_iterations = info.min_simplex_iteration_count
    local sum_iterations = info.sum_simplex_iteration_counts
    local max_iterations = info.max_simplex_iteration_count

    if iisDevReport() then
        highsLogUser(options_.log_options, HighsLogType.kInfo,
            " %d cols, %d rows, %d LPs solved" .. " (min / average / max) iteration count (%6d / %6.2g / % 6d)" ..
            " and time (%6.2f / %6.2f / % 6.2f) \n",
            iis_.col_index_.n, iis_.row_index_.n, num_lp_solved, min_iterations,
            num_lp_solved > 0 and (1.0 * sum_iterations) / num_lp_solved or 0, max_iterations, min_time,
            num_lp_solved > 0 and sum_time / num_lp_solved or 0, max_time)
    end
    return self:getIisInterfaceReturn(return_status, original_options, original_callback_active)
end

function Highs:elasticityFilterReturn(return_status, original_model_name, original_model_status, original_num_col,
                                     original_num_row, original_sense, original_col_cost, original_col_lower,
                                     original_col_upper, original_integrality)
    local lp = self.model_.lp_
    -- The IIS is cleared by restoring the original LP, so save it
    local iis = iisOf(self):copy()
    local objective_function_value = self.info_.objective_function_value
    -- Delete any additional rows and columns, and restore the original
    -- column costs and bounds
    local run_status
    run_status = self:deleteRows(original_num_row, lp.num_row_ - 1)

    run_status = self:deleteCols(original_num_col, lp.num_col_ - 1)
    --
    -- Now that deleteRows and deleteCols may yield a valid basis, the
    -- lack of dual values triggers an assert in
    -- getKktFailures. Ultimately (#2081) the dual values will be
    -- available but, for now, make the basis invalid.
    self.basis_.valid = false

    run_status = self:changeColsCost(0, original_num_col - 1, original_col_cost)

    run_status = self:changeObjectiveSense(original_sense)

    run_status = self:changeColsBounds(0, original_num_col - 1, original_col_lower, original_col_upper)

    if band(H.kIisStrategyRelaxation, self.options_.iis_strategy) ~= 0 and original_integrality.n ~= 0 then
        self:changeColsIntegrality(0, original_num_col - 1, original_integrality)
    end
    -- Revert the model name
    self:passModelName(original_model_name)

    -- Clear solver data
    self:invalidateSolverData()

    if return_status == HighsStatus.kOk then
        -- Solution is invalidated by deleting rows and columns, but
        -- primal values are correct. Have to recompute row activities,
        -- though
        self.model_.lp_.a_matrix_:productQuad(self.solution_.row_value, self.solution_.col_value)
        self.solution_.value_valid = true
        -- Set the feasibility objective and any KKT failures
        self.info_.objective_function_value = objective_function_value
        need("getKktFailures")(self.options_, self.model_, self.solution_, self.basis_, self.info_)
        self.info_.valid = true
    end

    -- Revert model status
    self.model_status_ = original_model_status

    -- Restore IIS
    self.iis_:assign(iis)

    return return_status
end

function Highs:elasticityFilter(global_lower_penalty, global_upper_penalty, global_rhs_penalty, local_lower_penalty,
                               local_upper_penalty, local_rhs_penalty, get_iis)
    --  this->writeModel("infeasible.mps");
    --
    -- Solve the feasibility relaxation problem for the given penalties,
    -- continuing to act as the elasticity filter if get_iis
    -- is true, resulting in an infeasibility subset for further
    -- refinement as an IIS
    --
    -- Construct the e-LP:
    --
    -- Constraints L <= Ax <= U; l <= x <= u
    --
    -- Transformed to
    --
    -- L <= Ax + e_L - e_U <= U,
    --
    -- l <=  x + e_l - e_u <= u,
    --
    -- where the elastic variables are not used if the corresponding
    -- bound is infinite or the local/global penalty is negative.
    --
    -- x is free, and the objective is the linear function of the
    -- elastic variables given by the local/global penalties
    --
    -- col_of_ecol lists the column indices corresponding to the entries in
    -- bound_of_col_of_ecol_is_lower so that the results can be interpreted
    --
    -- row_of_ecol lists the row indices corresponding to the entries in
    -- bound_of_row_of_ecol_is_lower so that the results can be interpreted
    local col_of_ecol = vec()
    local row_of_ecol = vec()
    local bound_of_row_of_ecol_is_lower = vec()
    local bound_of_col_of_ecol_is_lower = vec()
    local erow_lower = vec()
    local erow_upper = vec()
    local erow_start = vec()
    local erow_index = vec()
    local erow_value = vec()
    -- Accumulate names for ecols and erows, re-using ecol_name for the
    -- names of row ecols after defining the names of col ecols
    local ecol_name = vec()
    local erow_name = vec()
    local ecol_cost = vec()
    local ecol_lower = vec()
    local ecol_upper = vec()
    local lp = self.model_.lp_
    local options_ = self.options_
    local evar_ix = lp.num_col_
    local run_status
    local write_model = false
    -- Take copies of the original model name, dimensions and column
    -- data vectors, as they will be modified in forming the e-LP
    local original_model_name = lp.model_name_
    local original_model_status = self:getModelStatus()
    local original_sense = lp.sense_
    local original_num_col = lp.num_col_
    local original_num_row = lp.num_row_
    local original_col_cost = vecCopy(lp.col_cost_)
    local original_col_lower = vecCopy(lp.col_lower_)
    local original_col_upper = vecCopy(lp.col_upper_)
    local original_integrality = vecCopy(lp.integrality_)
    local iis = iisOf(self):copy()
    -- Clear solver data
    self:invalidateSolverData()
    -- Give the model a new name to avoid confusing logging when the
    -- elastic LP is solved
    self:passModelName(original_model_name .. "_elastic")
    -- Zero the column costs
    local zero_costs = vecNew(original_num_col, 0)
    run_status = self:changeColsCost(0, lp.num_col_ - 1, zero_costs)
    -- Change the sense to minimize
    run_status = self:changeObjectiveSense(ObjSense.kMinimize)

    local mip_relaxation_iis = get_iis and lp:isMip() and band(H.kIisStrategyRelaxation, options_.iis_strategy) ~= 0
    if mip_relaxation_iis then
        -- Set any integrality to continuous
        local all_continuous = vecNew(original_num_col, HighsVarType.kContinuous)
        run_status = self:changeColsIntegrality(0, lp.num_col_ - 1, all_continuous)
    end

    -- For the columns
    local has_local_lower_penalty = local_lower_penalty ~= nil
    local has_global_elastic_lower = global_lower_penalty >= 0
    local has_elastic_lower = has_local_lower_penalty or has_global_elastic_lower
    local has_local_upper_penalty = local_upper_penalty ~= nil
    local has_global_elastic_upper = global_upper_penalty >= 0
    local has_elastic_upper = has_local_upper_penalty or has_global_elastic_upper
    local has_elastic_columns = has_elastic_lower or has_elastic_upper
    -- For the rows
    local has_local_rhs_penalty = local_rhs_penalty ~= nil
    local has_global_elastic_rhs = global_rhs_penalty >= 0
    local has_elastic_rows = has_local_rhs_penalty or has_global_elastic_rhs

    local col_ecol_offset = lp.num_col_
    if has_elastic_columns then
        -- Accumulate bounds to be used for columns
        local col_lower = vec()
        local col_upper = vec()
        -- When defining names, need to know the column number
        local has_col_names = lp.col_names_.n > 0
        vecPush(erow_start, 0)
        for iCol = 0, lp.num_col_ - 1 do
            local lower = lp.col_lower_[iCol]
            local upper = lp.col_upper_[iCol]
            -- Original bounds used unless e-variable introduced
            vecPush(col_lower, lower)
            vecPush(col_upper, upper)
            -- (each `continue` of the C++ is a condition on the rest of the loop body)
            -- Free columns have no erow
            if not (lower <= -kHighsInf and upper >= kHighsInf) then
                -- Get the penalty for violating the lower bounds on this column
                local lower_penalty = has_local_lower_penalty and local_lower_penalty[iCol] or global_lower_penalty
                -- Negative lower penalty and infinite upper bound implies that the
                -- bounds cannot be violated
                if not (lower_penalty < 0 and upper >= kHighsInf) then
                    -- Get the penalty for violating the upper bounds on this column
                    local upper_penalty = has_local_upper_penalty and local_upper_penalty[iCol] or
                        global_upper_penalty
                    -- Infinite upper bound and negative lower penalty implies that the
                    -- bounds cannot be violated
                    if not (lower <= -kHighsInf and upper_penalty < 0) then
                        vecPush(erow_lower, lower)
                        vecPush(erow_upper, upper)
                        if has_col_names then
                            vecPush(erow_name, "row_" .. string_format("%d", iCol) .. "_" .. lp.col_names_[iCol] ..
                                "_erow")
                        end
                        -- Define the entry for x[iCol]
                        vecPush(erow_index, iCol)
                        vecPush(erow_value, 1)
                        if lower > -kHighsInf and lower_penalty >= 0 then
                            -- New e_l variable
                            vecPush(col_of_ecol, iCol)
                            if has_col_names then
                                vecPush(ecol_name, "col_" .. string_format("%d", iCol) .. "_" ..
                                    lp.col_names_[iCol] .. "_lower")
                            end
                            -- Save the original lower bound on this column and free its
                            -- lower bound
                            vecPush(bound_of_col_of_ecol_is_lower, true)
                            col_lower[iCol] = -kHighsInf
                            vecPush(erow_index, evar_ix)
                            vecPush(erow_value, 1)
                            vecPush(ecol_cost, lower_penalty)
                            evar_ix = evar_ix + 1
                        end
                        if upper < kHighsInf and upper_penalty >= 0 then
                            -- New e_u variable
                            vecPush(col_of_ecol, iCol)
                            if has_col_names then
                                vecPush(ecol_name, "col_" .. string_format("%d", iCol) .. "_" ..
                                    lp.col_names_[iCol] .. "_upper")
                            end
                            -- Save the original upper bound on this column and free its
                            -- upper bound
                            vecPush(bound_of_col_of_ecol_is_lower, false)
                            col_upper[iCol] = kHighsInf
                            vecPush(erow_index, evar_ix)
                            vecPush(erow_value, -1)
                            vecPush(ecol_cost, upper_penalty)
                            evar_ix = evar_ix + 1
                        end
                        vecPush(erow_start, erow_index.n)
                    end
                end
            end
        end
        local num_new_col = col_of_ecol.n
        local num_new_row = erow_start.n - 1
        local num_new_nz = erow_start[num_new_row]
        -- Apply the original column bound changes
        run_status = self:changeColsBounds(0, lp.num_col_ - 1, col_lower, col_upper)
        -- Add the new columns
        vecAssign(ecol_lower, num_new_col, 0)
        vecAssign(ecol_upper, num_new_col, kHighsInf)
        run_status = self:addCols(num_new_col, ecol_cost, ecol_lower, ecol_upper, 0, nil, nil, nil)
        -- Add the new rows
        run_status = self:addRows(num_new_row, erow_lower, erow_upper, num_new_nz, erow_start, erow_index, erow_value)
        if has_col_names then
            for iCol = 0, num_new_col - 1 do self:passColName(col_ecol_offset + iCol, ecol_name[iCol]) end
            for iRow = 0, num_new_row - 1 do self:passRowName(original_num_row + iRow, erow_name[iRow]) end
        end
        if write_model then
            local _, output_flag = self:getOptionValue("output_flag")
            self:setOptionValue("output_flag", true)
            self:writeModel("")
            self:setOptionValue("output_flag", output_flag)
        end
    end
    local row_ecol_offset = lp.num_col_
    if has_elastic_rows then
        -- Add the columns corresponding to the e_L and e_U variables for
        -- the constraints
        vecClear(ecol_name)
        vecClear(ecol_cost)
        local ecol_start = vec()
        local ecol_index = vec()
        local ecol_value = vec()
        vecPush(ecol_start, 0)
        local has_row_names = lp.row_names_.n > 0
        for iRow = 0, original_num_row - 1 do
            -- Get the penalty for violating the bounds on this row
            local penalty = has_local_rhs_penalty and local_rhs_penalty[iRow] or global_rhs_penalty
            -- Negative penalty implies that the bounds cannot be violated
            if not (penalty < 0) then
                local lower = lp.row_lower_[iRow]
                local upper = lp.row_upper_[iRow]
                if lower > -kHighsInf then
                    -- Create an e-var for the row lower bound
                    vecPush(row_of_ecol, iRow)
                    if has_row_names then
                        vecPush(ecol_name, "row_" .. string_format("%d", iRow) .. "_" .. lp.row_names_[iRow] ..
                            "_lower")
                    end
                    vecPush(bound_of_row_of_ecol_is_lower, true)
                    -- Define the sub-matrix column
                    vecPush(ecol_index, iRow)
                    vecPush(ecol_value, 1)
                    vecPush(ecol_start, ecol_index.n)
                    vecPush(ecol_cost, penalty)
                    evar_ix = evar_ix + 1
                end
                if upper < kHighsInf then
                    -- Create an e-var for the row upper bound
                    vecPush(row_of_ecol, iRow)
                    if has_row_names then
                        vecPush(ecol_name, "row_" .. string_format("%d", iRow) .. "_" .. lp.row_names_[iRow] ..
                            "_upper")
                    end
                    vecPush(bound_of_row_of_ecol_is_lower, false)
                    -- Define the sub-matrix column
                    vecPush(ecol_index, iRow)
                    vecPush(ecol_value, -1)
                    vecPush(ecol_start, ecol_index.n)
                    vecPush(ecol_cost, penalty)
                    evar_ix = evar_ix + 1
                end
            end
        end
        local num_new_col = ecol_start.n - 1
        local num_new_nz = ecol_start[num_new_col]
        vecAssign(ecol_lower, num_new_col, 0)
        vecAssign(ecol_upper, num_new_col, kHighsInf)
        run_status = self:addCols(num_new_col, ecol_cost, ecol_lower, ecol_upper, num_new_nz, ecol_start, ecol_index,
            ecol_value)
        if has_row_names then
            for iCol = 0, num_new_col - 1 do self:passColName(row_ecol_offset + iCol, ecol_name[iCol]) end
        end

        if write_model then
            local _, output_flag = self:getOptionValue("output_flag")
            self:setOptionValue("output_flag", true)
            self:writeModel("")
            self:setOptionValue("output_flag", output_flag)
        end
    end

    if write_model then self:writeModel("elastic.mps") end
    -- Initial logging
    if get_iis then
        highsLogUser(options_.log_options, HighsLogType.kInfo,
            "Running elasticity filter to identify an infeasible subset of rows\n")
        iis:reportIteration(options_, 0, 0, true)
    end
    -- Working with a copy of the IIS so clear this->iis_
    self.iis_:clear()
    -- Lambda for gathering data when solving an LP
    local function solveLp()
        local output_flag = options_.output_flag
        options_.output_flag = false
        local simplex_time = -self:getRunTime()
        local simplex_iterations = -self.info_.simplex_iteration_count
        run_status = self:optimizeModel()
        simplex_time = simplex_time + self:getRunTime()
        simplex_iterations = simplex_iterations + self.info_.simplex_iteration_count
        iis.info_:update(simplex_time, simplex_iterations)
        options_.output_flag = output_flag
        return run_status
    end

    -- Solve the elastic LP
    run_status = solveLp()
    if run_status ~= HighsStatus.kOk then
        -- Failed to establish feasibility or infeasibility due to unknown error
        -- or hitting a time limit
        if self.model_status_ == HighsModelStatus.kTimeLimit then
            iis.status_ = iisConst("kIisModelStatusTimeLimit")
            if get_iis then
                highsLogUser(options_.log_options, HighsLogType.kError,
                    "Elasticity filter failed because time limit was reached\n")
            end
        else
            iis.status_ = iisConst("kIisModelStatusUnknown")
            if get_iis then
                highsLogUser(options_.log_options, HighsLogType.kError,
                    "Elasticity filter failed because it encountered an " .. "unknown model status\n")
            end
        end
        iis.valid_ = false
        self.iis_:assign(iis)
        return self:elasticityFilterReturn(HighsStatus.kError, original_model_name, original_model_status,
            original_num_col, original_num_row, original_sense, original_col_cost, original_col_lower,
            original_col_upper, original_integrality)
    end
    if iisDevReport() then self:writeSolution("", H.kSolutionStylePretty) end
    -- Model status should be optimal, unless model is unbounded
    iis.valid_ = true
    iis.status_ = self.info_.objective_function_value > 0 and iisConst("kIisModelStatusReducible") or
        iisConst("kIisModelStatusFeasible")
    if not get_iis then
        self.iis_:assign(iis)
        return self:elasticityFilterReturn(HighsStatus.kOk, original_model_name, original_model_status,
            original_num_col, original_num_row, original_sense, original_col_cost, original_col_lower,
            original_col_upper, original_integrality)
    end
    -- If getting an (I)IS, assume no elastic columns, so no additional rows

    -- Get solution
    local solution = self:getSolution()
    -- Now fix e-variables that are positive and re-solve until e-LP is
    -- infeasible
    local loop_k = 0
    -- std::unordered_set<HighsInt> row_set: a table of the rows in it, and their number
    local row_set = {}
    local row_set_size = 0

    while true do
        loop_k = loop_k + 1
        local num_fixed = 0
        if has_elastic_columns then
            for eCol = 0, col_of_ecol.n - 1 do
                if solution.col_value[col_ecol_offset + eCol] > options_.primal_feasibility_tolerance then
                    self:changeColBounds(col_ecol_offset + eCol, 0, 0)
                    num_fixed = num_fixed + 1
                end
            end
        end
        if has_elastic_rows then
            for eCol = 0, row_of_ecol.n - 1 do
                local iRow = row_of_ecol[eCol]
                if solution.col_value[row_ecol_offset + eCol] > options_.primal_feasibility_tolerance then
                    self:changeColBounds(row_ecol_offset + eCol, 0, 0)
                    num_fixed = num_fixed + 1
                    if not row_set[iRow] then
                        row_set[iRow] = true
                        row_set_size = row_set_size + 1
                    end
                end
            end
        end

        if num_fixed == 0 then
            -- No elastic variables were positive, so problem is feasible
            iis.status_ = iisConst("kIisModelStatusFeasible")
            iis:reportIteration(options_, loop_k, row_set_size, true)
            break
        end
        local run_status = solveLp()
        local model_status = self:getModelStatus()
        if run_status ~= HighsStatus.kOk then
            -- Solve failed
            if model_status == HighsModelStatus.kTimeLimit then
                iis.status_ = iisConst("kIisModelStatusTimeLimit")

                highsLogUser(options_.log_options, HighsLogType.kError,
                    "Elasticity filter failed because time limit was reached\n")
            else
                iis.status_ = iisConst("kIisModelStatusUnknown")

                highsLogUser(options_.log_options, HighsLogType.kError,
                    "Elasticity filter failed because it encountered an " .. "unknown model status\n")
            end
            iis.valid_ = false
            self.iis_:assign(iis)
            return self:elasticityFilterReturn(HighsStatus.kError, original_model_name, original_model_status,
                original_num_col, original_num_row, original_sense, original_col_cost, original_col_lower,
                original_col_upper, original_integrality)
        end
        if iisDevReport() then self:writeSolution("", H.kSolutionStylePretty) end
        local terminate = model_status == HighsModelStatus.kInfeasible
        iis:reportIteration(options_, loop_k, row_set_size, terminate)
        if terminate then break end
    end
    local num_enforced_col_ecol = 0
    local num_enforced_row_ecol = 0
    if has_elastic_columns then
        for eCol = 0, col_of_ecol.n - 1 do
            if lp.col_upper_[col_ecol_offset + eCol] == 0 then num_enforced_col_ecol = num_enforced_col_ecol + 1 end
        end
    end
    if has_elastic_rows then
        for eCol = 0, row_of_ecol.n - 1 do
            local iRow = row_of_ecol[eCol]
            if lp.col_upper_[row_ecol_offset + eCol] == 0 then
                num_enforced_row_ecol = num_enforced_row_ecol + 1
                local row_index_ = iis.row_index_
                if row_index_.n == 0 or row_index_[row_index_.n - 1] ~= iRow then vecPush(row_index_, iRow) end
            end
        end
    end
    local num_iis_row = iis.row_index_.n
    if iis.status_ == iisConst("kIisModelStatusFeasible") then
        highsLogUser(options_.log_options, HighsLogType.kInfo,
            "Elasticity filter failed to reproduce infeasibility\n")
    else
        highsLogUser(options_.log_options, HighsLogType.kInfo,
            "Elasticity filter after %d passes found an infeasible subset " .. "of %d rows\n", loop_k, row_set_size)
    end

    iis.valid_ = true
    iis.strategy_ = options_.iis_strategy
    if iis.status_ == iisConst("kIisModelStatusFeasible") then
        self.iis_:assign(iis)
        return self:elasticityFilterReturn(HighsStatus.kOk, original_model_name, original_model_status,
            original_num_col, original_num_row, original_sense, original_col_cost, original_col_lower,
            original_col_upper, original_integrality)
    end

    -- Model is infeasible because there are (at least) a positive
    -- number of rows in the infeasibility set. Hence the IIS status is
    -- reducible

    -- Have to be able to map from original row indices to position in
    -- iis.row_index_
    local in_row_index = vecNew(original_num_row, -1)
    for iX = 0, num_iis_row - 1 do in_row_index[iis.row_index_[iX]] = iX end

    -- Determine the columns with nonzeros in the row subset
    local nonzero_in_row_index = vecNew(original_num_col, false)
    local a_matrix_ = lp.a_matrix_
    if a_matrix_:isColwise() then
        for iCol = 0, original_num_col - 1 do
            for iEl = a_matrix_.start_[iCol], a_matrix_.start_[iCol + 1] - 1 do
                if in_row_index[a_matrix_.index_[iEl]] >= 0 then nonzero_in_row_index[iCol] = true end
            end
        end
    else
        for iX = 0, num_iis_row - 1 do
            local iRow = iis.row_index_[iX]
            for iEl = a_matrix_.start_[iRow], a_matrix_.start_[iRow + 1] - 1 do
                nonzero_in_row_index[a_matrix_.index_[iEl]] = true
            end
        end
    end
    -- Now form iis.col_index_ and iis.col_bound_
    for iCol = 0, original_num_col - 1 do
        if nonzero_in_row_index[iCol] then
            vecPush(iis.col_index_, iCol)
            if lp.col_lower_[iCol] > -kHighsInf then
                if lp.col_upper_[iCol] < kHighsInf then
                    -- Boxed
                    vecPush(iis.col_bound_, iisConst("kIisBoundStatusBoxed"))
                else
                    -- LB
                    vecPush(iis.col_bound_, iisConst("kIisBoundStatusLower"))
                end
            else
                if lp.col_upper_[iCol] < kHighsInf then
                    -- UB
                    vecPush(iis.col_bound_, iisConst("kIisBoundStatusUpper"))
                else
                    -- Free
                    vecPush(iis.col_bound_, iisConst("kIisBoundStatusFree"))
                end
            end
        end
    end
    -- Now, go through the elastic columns for the rows, identifying the bound
    -- that is required
    vecAssign(iis.row_bound_, num_iis_row, -1)
    for eCol = 0, row_of_ecol.n - 1 do
        local iRow = row_of_ecol[eCol]
        if lp.col_upper_[row_ecol_offset + eCol] == 0 then
            local iX = in_row_index[iRow]
            if iis.row_bound_[iX] == -1 then
                -- Unassigned
                iis.row_bound_[iX] = bound_of_row_of_ecol_is_lower[eCol] and iisConst("kIisBoundStatusLower") or
                    iisConst("kIisBoundStatusUpper")
            else
                -- Mark row as boxed when encountered twice, indicating both elastic
                -- variables were enforced
                iis.row_bound_[iX] = iisConst("kIisBoundStatusBoxed")
            end
        end
    end
    self.iis_:assign(iis)
    return self:elasticityFilterReturn(HighsStatus.kOk, original_model_name, original_model_status, original_num_col,
        original_num_row, original_sense, original_col_cost, original_col_lower, original_col_upper,
        original_integrality)
end

-- HighsStatus extractIis(HighsInt& num_iis_col, HighsInt& num_iis_row, HighsInt* iis_col_index,
--                        HighsInt* iis_row_index, HighsInt* iis_col_bound, HighsInt* iis_row_bound):
-- returns status, num_iis_col, num_iis_row. With six arguments, the first two are the C++'s num_iis_col
-- and num_iis_row, which are only written.
function Highs:extractIis(...)
    local iis_col_index, iis_row_index, iis_col_bound, iis_row_bound
    if select("#", ...) >= 6 then
        local _
        _, _, iis_col_index, iis_row_index, iis_col_bound, iis_row_bound = ...
    else
        iis_col_index, iis_row_index, iis_col_bound, iis_row_bound = ...
    end
    local iis_ = iisOf(self)
    local num_iis_col = iis_.col_index_.n
    local num_iis_row = iis_.row_index_.n
    if iis_col_index ~= nil or iis_col_bound ~= nil then
        for iCol = 0, num_iis_col - 1 do
            if iis_col_index ~= nil then iis_col_index[iCol] = iis_.col_index_[iCol] end
            if iis_col_bound ~= nil then iis_col_bound[iCol] = iis_.col_bound_[iCol] end
        end
    end
    if iis_row_index ~= nil or iis_row_bound ~= nil then
        for iRow = 0, num_iis_row - 1 do
            if iis_row_index ~= nil then iis_row_index[iRow] = iis_.row_index_[iRow] end
            if iis_row_bound ~= nil then iis_row_bound[iRow] = iis_.row_bound_[iRow] end
        end
    end
    return HighsStatus.kOk, num_iis_col, num_iis_row
end

function Highs:aFormatOk(num_nz, format)
    if num_nz == 0 then return true end
    local ok_format = format == MatrixFormat.kColwise or format == MatrixFormat.kRowwise
    if not ok_format then
        highsLogUser(self.options_.log_options, HighsLogType.kError,
            "Non-empty Constraint matrix has illegal format = %d\n", format)
    end
    return ok_format
end

function Highs:qFormatOk(num_nz, format)
    if num_nz == 0 then return true end
    local ok_format = format == HessianFormat.kTriangular or format == HessianFormat.kSquare
    if not ok_format then
        highsLogUser(self.options_.log_options, HighsLogType.kError,
            "Non-empty Hessian matrix has illegal format = %d\n", format)
    end
    return ok_format
end

function Highs:clearZeroHessian()
    local hessian = self.model_.hessian_
    if hessian.dim_ ~= 0 then
        -- Clear any zero Hessian
        if hessian:numNz() == 0 then
            highsLogUser(self.options_.log_options, HighsLogType.kInfo,
                "Hessian has dimension %d but no nonzeros, so is ignored\n", hessian.dim_)
            hessian:clear()
        end
    end
end

-- void callLpKktCheck(const HighsLp& lp, const std::string& message = "")
function Highs:callLpKktCheck(lp, message)
    if message == nil then message = "" end
    self.model_status_ = need("lpKktCheck")(self.model_status_, self.info_, lp, self.solution_, self.basis_,
        self.options_, message)
end

function Highs:invertRequirementError(method_name)
    highsLogUser(self.options_.log_options, HighsLogType.kError, "No invertible representation for %s\n",
        method_name)
    return HighsStatus.kError
end

function Highs:handleInfCost()
    local lp = self.model_.lp_
    if not lp.has_infinite_cost_ then return HighsStatus.kOk end
    local mods = lp.mods_
    local options_ = self.options_
    local inf_cost = options_.infinite_cost
    for k = 0, 1 do
        -- Pass twice: first checking that infinite costs can be handled,
        -- then handling them, so that model is unmodified if infinite
        -- costs cannot be handled
        for iCol = 0, lp.num_col_ - 1 do
            local cost = lp.col_cost_[iCol]
            -- (`continue` of the C++: the rest of the body is under this condition)
            if not (cost > -inf_cost and cost < inf_cost) then
                local lower = lp.col_lower_[iCol]
                local upper = lp.col_upper_[iCol]
                if lp:isMip() then
                    if lp.integrality_[iCol] == HighsVarType.kInteger then
                        lower = math_ceil(lower)
                        upper = math_floor(upper)
                    end
                end
                if cost <= -inf_cost then
                    if lp.sense_ == ObjSense.kMinimize then
                        -- Minimizing with -inf cost so try to fix at upper bound
                        if upper < kHighsInf then
                            if k ~= 0 then lp.col_lower_[iCol] = upper end
                        else
                            highsLogUser(options_.log_options, HighsLogType.kError,
                                "Cannot minimize with a cost on variable %d of %g and " .. "upper bound of %g\n", iCol,
                                cost, upper)
                            return HighsStatus.kError
                        end
                    else
                        -- Maximizing with -inf cost so try to fix at lower bound
                        if lower > -kHighsInf then
                            if k ~= 0 then lp.col_upper_[iCol] = lower end
                        else
                            highsLogUser(options_.log_options, HighsLogType.kError,
                                "Cannot maximize with a cost on variable %d of %g and " .. "lower bound of %g\n", iCol,
                                cost, lower)
                            return HighsStatus.kError
                        end
                    end
                else
                    if lp.sense_ == ObjSense.kMinimize then
                        -- Minimizing with inf cost so try to fix at lower bound
                        if lower > -kHighsInf then
                            if k ~= 0 then lp.col_upper_[iCol] = lower end
                        else
                            highsLogUser(options_.log_options, HighsLogType.kError,
                                "Cannot minimize with a cost on variable %d of %g and " .. "lower bound of %g\n", iCol,
                                cost, lower)
                            return HighsStatus.kError
                        end
                    else
                        -- Maximizing with inf cost so try to fix at upper bound
                        if upper < kHighsInf then
                            if k ~= 0 then lp.col_lower_[iCol] = upper end
                        else
                            highsLogUser(options_.log_options, HighsLogType.kError,
                                "Cannot maximize with a cost on variable %d of %g and " .. "upper bound of %g\n", iCol,
                                cost, upper)
                            return HighsStatus.kError
                        end
                    end
                end
                if k ~= 0 then
                    vecPush(mods.save_inf_cost_variable_index, iCol)
                    vecPush(mods.save_inf_cost_variable_cost, cost)
                    vecPush(mods.save_inf_cost_variable_lower, lower)
                    vecPush(mods.save_inf_cost_variable_upper, upper)
                    lp.col_cost_[iCol] = 0
                end
            end
        end
    end
    -- Infinite costs have been removed, but their presence in the
    -- original model is known from mods.save_inf_cost_variable_*, so
    -- set lp.has_infinite_cost_ to be false to avoid assert when run()
    -- is called using copy of model in MIP solver (See #1446)
    lp.has_infinite_cost_ = false

    return HighsStatus.kOk
end

function Highs:optionChangeAction()
    -- (without lp_data/HighsIis there is no member iis_, so no valid IIS to clear)
    local iis_ = self.iis_
    if iis_ ~= nil and iis_.valid_ and self.options_.iis_strategy ~= iis_.strategy_ then iis_:clear() end
    return HighsStatus.kOk
end

-- void restoreInfCost(HighsStatus& return_status): returns return_status
function Highs:restoreInfCost(return_status)
    local lp = self.model_.lp_
    local basis = self.basis_
    local solution_ = self.solution_
    local mods = lp.mods_
    local num_inf_cost = mods.save_inf_cost_variable_index.n
    if num_inf_cost <= 0 then return return_status end
    for ix = 0, num_inf_cost - 1 do
        local iCol = mods.save_inf_cost_variable_index[ix]
        local cost = mods.save_inf_cost_variable_cost[ix]
        local lower = mods.save_inf_cost_variable_lower[ix]
        local upper = mods.save_inf_cost_variable_upper[ix]
        local value = solution_.value_valid and solution_.col_value[iCol] or 0
        if basis.valid then
            if lp.col_lower_[iCol] == lower then
                basis.col_status[iCol] = HighsBasisStatus.kLower
            else
                basis.col_status[iCol] = HighsBasisStatus.kUpper
            end
        end
        if value ~= 0 then self.info_.objective_function_value = self.info_.objective_function_value + value * cost end
        lp.col_cost_[iCol] = cost
        lp.col_lower_[iCol] = lower
        lp.col_upper_[iCol] = upper
    end
    -- Infinite costs have been reintroduced, so reset to true the flag
    -- that was set false in Highs::handleInfCost() (See #1446)
    lp.has_infinite_cost_ = true

    if self.model_status_ == HighsModelStatus.kInfeasible then
        -- Model is infeasible with the infinite cost variables fixed at
        -- appropriate values, so model status cannot be determined
        self.model_status_ = HighsModelStatus.kUnknown
        self:setHighsModelStatusAndClearSolutionAndBasis(self.model_status_)
        return_status = need("highsStatusFromHighsModelStatus")(self.model_status_)
    end
    return return_status
end

function Highs:userScale(data)
    local options_ = self.options_
    if options_.user_objective_scale == 0 and options_.user_bound_scale == 0 then return HighsStatus.kOk end
    if self.model_.hessian_:isOracle() then
        highsLogUser(options_.log_options, HighsLogType.kWarning,
            "Hessian is represented via an oracle, so user scaling cannot " .. "be applied\n")
        return HighsStatus.kWarning
    end
    -- User objective and bound scaling data are accumulated in the
    -- HighsUserScaleData struct, in particular, there is a local copy
    -- of the user objective and bound scaling options values, and
    -- records of resulting extreme data values that prevent the user
    -- objective and bound scaling from being applied.
    need("initialiseUserScaleData")(options_, data)
    -- Determine whether user scaling yields excessively large cost,
    -- Hessian values, column/row bounds or matrix values. If not,
    -- then apply the user scaling to the model...
    if self:userScaleModel(data) == HighsStatus.kError then return HighsStatus.kError end
    -- ... and the solution
    self:userScaleSolution(data)
    -- Indicate that the scaling has been applied
    data.applied = true
    return HighsStatus.kOk
end

function Highs:userUnscale(data)
    if not data.applied then return HighsStatus.kOk end
    local options_ = self.options_
    -- Unscale the incumbent model and solution
    local status = HighsStatus.kOk
    -- Flip the scaling sign
    data.user_objective_scale = data.user_objective_scale * -1
    data.user_bound_scale = data.user_bound_scale * -1
    local unscale_status = self:userScaleModel(data)
    if unscale_status == HighsStatus.kError then
        highsLogUser(options_.log_options, HighsLogType.kError,
            "Unexpected error removing user scaling from the incumbent model\n")
    end
    local update_kkt = true
    unscale_status = self:userScaleSolution(data, update_kkt)
    highsLogUser(options_.log_options, HighsLogType.kInfo,
        "After solving the user-scaled model, the unscaled solution " .. "has objective value %.12g\n",
        self.info_.objective_function_value)
    if self.model_status_ == HighsModelStatus.kOptimal and unscale_status ~= HighsStatus.kOk then
        -- KKT errors in the unscaled optimal solution, so log a warning and
        -- return
        highsLogUser(options_.log_options, HighsLogType.kWarning,
            "User scaled problem solved to optimality, but unscaled solution " ..
            "does not satisfy feasibility and optimality tolerances\n")
        status = HighsStatus.kWarning
    end
    return status
end

function Highs:userScaleModel(data)
    -- Consider applying user objective and bound scaling to the model
    -- by first identifying whether it causes any errors due to creating
    -- extreme data values...
    local userScaleLp, userScaleHessian = need("userScaleLp"), need("userScaleHessian")
    userScaleLp(self.model_.lp_, data, false)
    userScaleHessian(self.model_.hessian_, data, false)
    local return_status = need("userScaleStatus")(self.options_.log_options, data)
    if return_status == HighsStatus.kError then return HighsStatus.kError end
    -- ... and, if not, actually apply the scaling
    userScaleLp(self.model_.lp_, data)
    userScaleHessian(self.model_.hessian_, data)
    return return_status
end

-- HighsStatus userScaleSolution(HighsUserScaleData& data, bool update_kkt = false)
function Highs:userScaleSolution(data, update_kkt)
    local return_status = HighsStatus.kOk
    if data.user_objective_scale == 0 and data.user_bound_scale == 0 then return HighsStatus.kOk end
    local objective_scale_value = 2 ^ data.user_objective_scale
    local bound_scale_value = 2 ^ data.user_bound_scale
    local lp = self.model_.lp_
    local info_ = self.info_
    local options_ = self.options_
    local solution_ = self.solution_
    local has_integrality = lp.integrality_.n ~= 0
    if info_.primal_solution_status ~= H.kSolutionStatusNone then
        if data.user_bound_scale ~= 0 then
            for iCol = 0, lp.num_col_ - 1 do
                if not (has_integrality and lp.integrality_[iCol] ~= HighsVarType.kContinuous) then
                    solution_.col_value[iCol] = solution_.col_value[iCol] * bound_scale_value
                end
            end
            for iRow = 0, lp.num_row_ - 1 do
                solution_.row_value[iRow] = solution_.row_value[iRow] * bound_scale_value
            end
        end
    end
    if info_.dual_solution_status ~= H.kSolutionStatusNone then
        if data.user_objective_scale ~= 0 then
            for iCol = 0, lp.num_col_ - 1 do
                solution_.col_dual[iCol] = solution_.col_dual[iCol] * objective_scale_value
            end
            for iRow = 0, lp.num_row_ - 1 do
                solution_.row_dual[iRow] = solution_.row_dual[iRow] * objective_scale_value
            end
        end
    end
    if not update_kkt then return return_status end
    -- In scaling the objective function value, have to consider the offset
    info_.objective_function_value = info_.objective_function_value * (bound_scale_value * objective_scale_value)
    if has_integrality then
        info_.mip_dual_bound = info_.mip_dual_bound * (bound_scale_value * objective_scale_value)
    end

    local primal_feasibility_tolerance = options_.primal_feasibility_tolerance
    -- Remember to check primal feasibility using the tolerance used
    -- when the model was solved
    if self.model_:isMip() and not options_.solve_relaxation then
        options_.primal_feasibility_tolerance = options_:getMipPrimalFeasibilityTolerance()
    end
    need("getKktFailures")(options_, self.model_, solution_, self.basis_, info_)
    -- Restore the primal feasibility tolerance
    options_.primal_feasibility_tolerance = primal_feasibility_tolerance
    if need("reportKktFailures")(self.model_.lp_, options_, info_, "After removing user scaling") then
        return HighsStatus.kWarning
    end
    return return_status
end

function H.HighsIllConditioning:clear() vecClear(self.record) end

-- How `std::stringstream << double` writes a number (six significant digits)
local function streamDouble(value) return string_format("%g", value) end

-- HighsStatus computeIllConditioning(HighsIllConditioning& ill_conditioning, const bool constraint,
--                                    const HighsInt method, const double ill_conditioning_bound)
function Highs:computeIllConditioning(ill_conditioning, constraint, method, ill_conditioning_bound)
    local kZeroMultiplier = 1e-6
    local options_ = self.options_
    ill_conditioning:clear()
    local incumbent_lp = self.model_.lp_
    local conditioning = H.Highs.new()
    local dev_conditioning = false
    conditioning:setOptionValue("output_flag", false) -- dev_conditioning);
    local basic_var = vec()
    local ill_conditioning_lp = conditioning.model_.lp_
    -- Form the ill-conditioning LP according to method
    if method == 0 then
        self:formIllConditioningLp0(ill_conditioning_lp, basic_var, constraint)
    else
        self:formIllConditioningLp1(ill_conditioning_lp, basic_var, constraint, ill_conditioning_bound)
        --    conditioning.writeModel("");
    end

    --  if (dev_conditioning) conditioning.writeModel("");

    -- Solve the ill-conditioning analysis LP
    local return_status = conditioning:run()
    local model_status = conditioning:getModelStatus()
    local type = constraint and "Constraint" or "Column"
    local failed = return_status ~= HighsStatus.kOk or (method == 0 and model_status ~= HighsModelStatus.kOptimal) or
        (method == 1 and (model_status ~= HighsModelStatus.kOptimal and model_status ~= HighsModelStatus.kInfeasible))
    if failed then
        highsLogUser(options_.log_options, HighsLogType.kInfo, "\n%s view ill-conditioning analysis has failed\n", type)
        return HighsStatus.kError
    end
    if method == 1 and model_status == HighsModelStatus.kInfeasible then
        highsLogUser(options_.log_options, HighsLogType.kInfo,
            "\n%s view ill-conditioning bound of %g is insufficient for " .. "analysis: try %g\n", type,
            ill_conditioning_bound, 1e1 * ill_conditioning_bound)
        return HighsStatus.kOk
    end
    if dev_conditioning then conditioning:writeSolution("", 1) end
    -- Extract and normalise the multipliers
    local solution = conditioning.solution_
    local multiplier_norm = 0
    for iRow = 0, incumbent_lp.num_row_ - 1 do multiplier_norm = multiplier_norm + math_abs(solution.col_value[iRow]) end
    local ill_conditioning_measure = (method == 0 and conditioning:getInfo().objective_function_value or
        solution.row_value[conditioning:getNumRow() - 1]) / multiplier_norm
    highsLogUser(options_.log_options, HighsLogType.kInfo,
        "\n%s view ill-conditioning analysis: 1-norm distance of basis matrix " ..
        "from singularity is estimated to be %g\n", type, ill_conditioning_measure)
    -- std::vector<std::pair<double, HighsInt>> abs_list
    local abs_list = vec()
    for iRow = 0, incumbent_lp.num_row_ - 1 do
        local abs_multiplier = math_abs(solution.col_value[iRow]) / multiplier_norm
        if abs_multiplier > kZeroMultiplier then vecPush(abs_list, { first = abs_multiplier, second = iRow }) end
    end
    -- std::sort of pairs: by first, then by second
    local sorted = {}
    for ix = 0, abs_list.n - 1 do sorted[ix + 1] = abs_list[ix] end
    table_sort(sorted, function(x1, x2)
        if x1.first ~= x2.first then return x1.first < x2.first end
        return x1.second < x2.second
    end)
    for ix = 0, abs_list.n - 1 do abs_list[ix] = sorted[ix + 1] end
    -- Report on ill-conditioning multipliers
    local ss = ""
    local has_row_names = incumbent_lp.row_names_.n == incumbent_lp.num_row_
    local has_col_names = incumbent_lp.col_names_.n == incumbent_lp.num_col_
    local coefficient_zero_tolerance = 1e-8
    local function printCoefficient(multiplier, first)
        if math_abs(multiplier) < coefficient_zero_tolerance then
            ss = ss .. "+ 0"
        elseif math_abs(multiplier - 1) < coefficient_zero_tolerance then
            local str = first and "" or "+ "
            ss = ss .. str
        elseif math_abs(multiplier + 1) < coefficient_zero_tolerance then
            local str = first and "-" or "- "
            ss = ss .. str
        elseif multiplier < 0 then
            local str = first and "-" or "- "
            ss = ss .. str .. streamDouble(-multiplier) .. " "
        else
            local str = first and "" or "+ "
            ss = ss .. str .. streamDouble(multiplier) .. " "
        end
    end

    for iX = abs_list.n - 1, 0, -1 do
        local iRow = abs_list[iX].second
        local record = H.HighsIllConditioningRecord.new()
        record.index = iRow
        record.multiplier = solution.col_value[iRow] / multiplier_norm
        vecPush(ill_conditioning.record, record)
    end
    local incumbent_matrix = incumbent_lp.a_matrix_
    if constraint then
        local num_nz
        local index = vecNew(incumbent_lp.num_col_, 0)
        local value = vecNew(incumbent_lp.num_col_, 0)
        for iX = 0, ill_conditioning.record.n - 1 do
            ss = ""
            local newline = false
            local iRow = ill_conditioning.record[iX].index
            local multiplier = ill_conditioning.record[iX].multiplier
            -- Extract the row corresponding to this constraint
            num_nz = incumbent_matrix:getRow(iRow, index, value)
            local row_name = has_row_names and incumbent_lp.row_names_[iRow] or ("R" .. string_format("%d", iRow))
            ss = ss .. "(Mu=" .. streamDouble(multiplier) .. ")" .. row_name .. ": "
            local lower = incumbent_lp.row_lower_[iRow]
            local upper = incumbent_lp.row_upper_[iRow]
            if lower > -kHighsInf and lower ~= upper then
                ss = ss .. streamDouble(incumbent_lp.row_lower_[iRow]) .. " <= "
            end
            for iEl = 0, num_nz - 1 do
                if newline then
                    ss = ss .. "  "
                    newline = false
                end
                local iCol = index[iEl]
                printCoefficient(value[iEl], iEl == 0)
                local col_name = has_col_names and incumbent_lp.col_names_[iCol] or ("C" .. string_format("%d", iCol))
                ss = ss .. col_name .. " "
                local length_ss = #ss
                if length_ss > 72 and iEl < num_nz - 1 then
                    highsLogUser(options_.log_options, HighsLogType.kInfo, "%s\n", ss)
                    ss = ""
                    newline = true
                end
            end
            if upper < kHighsInf then
                if lower == upper then
                    ss = ss .. "= " .. streamDouble(upper)
                else
                    ss = ss .. "<= " .. streamDouble(upper)
                end
            end
            if #ss ~= 0 then highsLogUser(options_.log_options, HighsLogType.kInfo, "%s\n", ss) end
        end
    else
        for ix = 0, ill_conditioning.record.n - 1 do
            local rec = ill_conditioning.record[ix]
            ss = ""
            local newline = false
            local multiplier = rec.multiplier
            local iCol = basic_var[rec.index]
            if iCol < incumbent_lp.num_col_ then
                local col_name = has_col_names and incumbent_lp.col_names_[iCol] or ("C" .. string_format("%d", iCol))
                ss = ss .. "(Mu=" .. streamDouble(multiplier) .. ")" .. col_name .. ": "
                for iEl = incumbent_matrix.start_[iCol], incumbent_matrix.start_[iCol + 1] - 1 do
                    if newline then
                        ss = ss .. "  "
                        newline = false
                    else
                        if iEl > incumbent_matrix.start_[iCol] then ss = ss .. " | " end
                    end
                    local iRow = incumbent_matrix.index_[iEl]
                    printCoefficient(incumbent_matrix.value_[iEl], true)
                    local row_name = has_row_names and incumbent_lp.row_names_[iRow] or
                        ("R" .. string_format("%d", iRow))
                    ss = ss .. row_name
                    local length_ss = #ss
                    if length_ss > 72 and iEl < incumbent_matrix.start_[iCol + 1] - 1 then
                        ss = ss .. " | "
                        highsLogUser(options_.log_options, HighsLogType.kInfo, "%s\n", ss)
                        ss = ""
                        newline = true
                    end
                end
            else
                local iRow = iCol - incumbent_lp.num_col_
                local col_name = has_row_names and ("Slack_" .. incumbent_lp.row_names_[iRow]) or
                    ("Slack_R" .. string_format("%d", iRow))
                ss = ss .. "(Mu=" .. streamDouble(multiplier) .. ")" .. col_name .. ": "
            end
            if #ss ~= 0 then highsLogUser(options_.log_options, HighsLogType.kInfo, "%s\n", ss) end
        end
    end
    return HighsStatus.kOk
end

-- void formIllConditioningLp0(HighsLp& ill_conditioning_lp, std::vector<HighsInt>& basic_var, const bool constraint)
function Highs:formIllConditioningLp0(ill_conditioning_lp, basic_var, constraint)
    local incumbent_lp = self.model_.lp_
    local basis_ = self.basis_
    -- Conditioning LP minimizes the infeasibilities of
    --
    -- [B^T]y = [0]; y free - for constraint view
    -- [e^T]    [1]
    --
    -- [ B ]y = [0]; y free - for column view
    -- [e^T]    [1]
    --
    ill_conditioning_lp.num_row_ = incumbent_lp.num_row_ + 1
    for iRow = 0, incumbent_lp.num_row_ - 1 do
        vecPush(ill_conditioning_lp.row_lower_, 0)
        vecPush(ill_conditioning_lp.row_upper_, 0)
    end
    vecPush(ill_conditioning_lp.row_lower_, 1)
    vecPush(ill_conditioning_lp.row_upper_, 1)
    local incumbent_matrix = incumbent_lp.a_matrix_
    incumbent_matrix:ensureColwise()
    -- (the vectors of ill_conditioning_matrix are read from it each time: ensureRowwise replaces them)
    local ill_conditioning_matrix = ill_conditioning_lp.a_matrix_
    ill_conditioning_matrix.num_row_ = ill_conditioning_lp.num_row_
    -- Form the basis matrix and
    --
    -- * For constraint view, add the column e, and transpose the
    -- * resulting matrix
    --
    -- * For column view, add a unit entry to each column
    --
    local ill_conditioning_lp_e_row = ill_conditioning_lp.num_row_ - 1
    for iCol = 0, incumbent_lp.num_col_ - 1 do
        if basis_.col_status[iCol] == HighsBasisStatus.kBasic then
            -- Basic column goes into conditioning LP, possibly with unit
            -- coefficient for constraint e^Ty=1
            vecPush(basic_var, iCol)
            vecPush(ill_conditioning_lp.col_cost_, 0)
            vecPush(ill_conditioning_lp.col_lower_, -kHighsInf)
            vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
            for iEl = incumbent_matrix.start_[iCol], incumbent_matrix.start_[iCol + 1] - 1 do
                vecPush(ill_conditioning_matrix.index_, incumbent_matrix.index_[iEl])
                vecPush(ill_conditioning_matrix.value_, incumbent_matrix.value_[iEl])
            end
            if not constraint then
                vecPush(ill_conditioning_matrix.index_, ill_conditioning_lp_e_row)
                vecPush(ill_conditioning_matrix.value_, 1.0)
            end
            vecPush(ill_conditioning_matrix.start_, ill_conditioning_matrix.index_.n)
        end
    end
    for iRow = 0, incumbent_lp.num_row_ - 1 do
        if basis_.row_status[iRow] == HighsBasisStatus.kBasic then
            -- Basic slack goes into conditioning LP
            vecPush(basic_var, incumbent_lp.num_col_ + iRow)
            vecPush(ill_conditioning_lp.col_cost_, 0)
            vecPush(ill_conditioning_lp.col_lower_, -kHighsInf)
            vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
            vecPush(ill_conditioning_matrix.index_, iRow)
            vecPush(ill_conditioning_matrix.value_, -1.0)
            if not constraint then
                vecPush(ill_conditioning_matrix.index_, ill_conditioning_lp_e_row)
                vecPush(ill_conditioning_matrix.value_, 1.0)
            end
            vecPush(ill_conditioning_matrix.start_, ill_conditioning_matrix.index_.n)
        end
    end
    if constraint then
        -- Add the column e, and transpose the resulting matrix
        for iRow = 0, incumbent_lp.num_row_ - 1 do
            vecPush(ill_conditioning_matrix.index_, iRow)
            vecPush(ill_conditioning_matrix.value_, 1.0)
        end
        vecPush(ill_conditioning_matrix.start_, ill_conditioning_matrix.index_.n)
        ill_conditioning_matrix.num_row_ = incumbent_lp.num_row_
        ill_conditioning_matrix.num_col_ = incumbent_lp.num_row_ + 1
        ill_conditioning_matrix:ensureRowwise()
        ill_conditioning_matrix.format_ = MatrixFormat.kColwise
    end
    -- Now add the variables to measure the infeasibilities
    for iRow = 0, incumbent_lp.num_row_ - 1 do
        -- Adding x_+ with cost 1
        vecPush(ill_conditioning_lp.col_cost_, 1)
        vecPush(ill_conditioning_lp.col_lower_, 0)
        vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
        vecPush(ill_conditioning_matrix.index_, iRow)
        vecPush(ill_conditioning_matrix.value_, 1.0)
        vecPush(ill_conditioning_matrix.start_, ill_conditioning_matrix.index_.n)
        -- Subtracting x_- with cost 1
        vecPush(ill_conditioning_lp.col_cost_, 1)
        vecPush(ill_conditioning_lp.col_lower_, 0)
        vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
        vecPush(ill_conditioning_matrix.index_, iRow)
        vecPush(ill_conditioning_matrix.value_, -1.0)
        vecPush(ill_conditioning_matrix.start_, ill_conditioning_matrix.index_.n)
    end
    ill_conditioning_lp.num_col_ = 3 * incumbent_lp.num_row_
    ill_conditioning_matrix.num_col_ = ill_conditioning_lp.num_col_
    ill_conditioning_matrix.num_row_ = ill_conditioning_lp.num_row_
end

-- void formIllConditioningLp1(HighsLp& ill_conditioning_lp, std::vector<HighsInt>& basic_var, const bool constraint,
--                             const double ill_conditioning_bound)
function Highs:formIllConditioningLp1(ill_conditioning_lp, basic_var, constraint, ill_conditioning_bound)
    local incumbent_lp = self.model_.lp_
    local basis_ = self.basis_
    local incumbent_num_row = incumbent_lp.num_row_
    --
    -- Using notation from Klotz14
    --
    -- For constraint view, conditioning LP minimizes the
    -- infeasibilities of c7
    --
    -- c4: B^Ty         -   s +   t   = 0
    -- c1:    y - u + w               = 0
    -- c7:        u + w               = 0
    -- c6: e^Ty                       = 1
    -- c5:               e^Ts + e^Tt <= eps
    -- y free; u, w, s, t >= 0
    --
    -- Column view uses B rather than B^T
    --
    -- Set up offsets
    --
    local c4_offset = 0
    local c1_offset = incumbent_num_row
    local c7_offset = 2 * incumbent_num_row
    local c6_offset = 3 * incumbent_num_row
    local c5_offset = 3 * incumbent_num_row + 1
    for iRow = 0, c6_offset - 1 do
        vecPush(ill_conditioning_lp.row_lower_, 0)
        vecPush(ill_conditioning_lp.row_upper_, 0)
    end
    local incumbent_matrix = incumbent_lp.a_matrix_
    incumbent_matrix:ensureColwise()
    -- (the vectors of ill_conditioning_matrix are read from it each time: ensureRowwise replaces them)
    local ill_conditioning_matrix = ill_conditioning_lp.a_matrix_
    local m = ill_conditioning_matrix
    local col_names_ = ill_conditioning_lp.col_names_
    -- Form the basis matrix and
    --
    -- * For constraint view, add the identity matrix and vector of
    -- * ones, and transpose the resulting matrix
    --
    -- * For column view, add an identity matrix column and unit entry
    -- * below each column
    --
    ill_conditioning_lp.num_col_ = 0
    for iCol = 0, incumbent_lp.num_col_ - 1 do
        if basis_.col_status[iCol] == HighsBasisStatus.kBasic then
            -- Basic column goes into ill-conditioning LP, possibly with
            -- identity matrix column for constraint y - u + w = 0 and unit
            -- entry for e^Ty = 1
            vecPush(basic_var, iCol)
            vecPush(col_names_, "y_" .. string_format("%d", ill_conditioning_lp.num_col_))
            vecPush(ill_conditioning_lp.col_cost_, 0)
            vecPush(ill_conditioning_lp.col_lower_, -kHighsInf)
            vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
            for iEl = incumbent_matrix.start_[iCol], incumbent_matrix.start_[iCol + 1] - 1 do
                vecPush(m.index_, incumbent_matrix.index_[iEl])
                vecPush(m.value_, incumbent_matrix.value_[iEl])
            end
            if not constraint then
                -- Add identity matrix column for constraint y - u + w = 0
                vecPush(m.index_, c1_offset + ill_conditioning_lp.num_col_)
                vecPush(m.value_, 1.0)
                -- Add unit entry for e^Ty = 1
                vecPush(m.index_, c6_offset)
                vecPush(m.value_, 1.0)
            end
            vecPush(m.start_, m.index_.n)
            ill_conditioning_lp.num_col_ = ill_conditioning_lp.num_col_ + 1
        end
    end

    for iRow = 0, incumbent_num_row - 1 do
        if basis_.row_status[iRow] == HighsBasisStatus.kBasic then
            -- Basic slack goes into conditioning LP
            vecPush(basic_var, incumbent_lp.num_col_ + iRow)
            vecPush(col_names_, "y_" .. string_format("%d", ill_conditioning_lp.num_col_))
            vecPush(ill_conditioning_lp.col_cost_, 0)
            vecPush(ill_conditioning_lp.col_lower_, -kHighsInf)
            vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
            vecPush(m.index_, iRow)
            vecPush(m.value_, -1.0)
            if not constraint then
                -- Add identity matrix column for constraint y - u + w = 0
                vecPush(m.index_, c1_offset + ill_conditioning_lp.num_col_)
                vecPush(m.value_, 1.0)
                -- Add unit entry for e^Ty = 1
                vecPush(m.index_, c6_offset)
                vecPush(m.value_, 1.0)
            end
            vecPush(m.start_, m.index_.n)
            ill_conditioning_lp.num_col_ = ill_conditioning_lp.num_col_ + 1
        end
    end
    if constraint then
        -- Add the identity matrix for constraint y - u + w = 0
        for iRow = 0, incumbent_num_row - 1 do
            vecPush(m.index_, iRow)
            vecPush(m.value_, 1.0)
            vecPush(m.start_, m.index_.n)
        end
        -- Add the square zero matrix of c7
        for iRow = 0, incumbent_num_row - 1 do vecPush(m.start_, m.index_.n) end
        -- Add the vector of ones for e^Ty = 1
        for iRow = 0, incumbent_num_row - 1 do
            vecPush(m.index_, iRow)
            vecPush(m.value_, 1.0)
        end
        vecPush(m.start_, m.index_.n)

        -- Transpose the resulting matrix
        m.num_col_ = c6_offset + 1
        m.num_row_ = incumbent_num_row
        m:ensureRowwise()
        m.format_ = MatrixFormat.kColwise
        m.num_col_ = incumbent_num_row
        m.num_row_ = c6_offset + 1
    end

    ill_conditioning_lp.num_row_ = 3 * incumbent_num_row + 2

    -- Now add the variables u and w
    for iRow = 0, incumbent_num_row - 1 do
        -- Adding u with cost 0
        vecPush(col_names_, "u_" .. string_format("%d", iRow))
        vecPush(ill_conditioning_lp.col_cost_, 0)
        vecPush(ill_conditioning_lp.col_lower_, 0)
        vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
        -- Contribution to c1: y - u + w = 0
        vecPush(m.index_, c1_offset + iRow)
        vecPush(m.value_, -1.0)
        -- Contribution to c7: u + w = 0
        vecPush(m.index_, c7_offset + iRow)
        vecPush(m.value_, 1.0)
        vecPush(m.start_, m.index_.n)
        ill_conditioning_lp.num_col_ = ill_conditioning_lp.num_col_ + 1
        -- Adding w with cost 0
        vecPush(col_names_, "w_" .. string_format("%d", iRow))
        vecPush(ill_conditioning_lp.col_cost_, 0)
        vecPush(ill_conditioning_lp.col_lower_, 0)
        vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
        -- Contribution to c1: y - u + w = 0
        vecPush(m.index_, c1_offset + iRow)
        vecPush(m.value_, 1.0)
        -- Contribution to c7: u + w = 0
        vecPush(m.index_, c7_offset + iRow)
        vecPush(m.value_, 1.0)
        vecPush(m.start_, m.index_.n)
        ill_conditioning_lp.num_col_ = ill_conditioning_lp.num_col_ + 1
    end
    -- Now add the variables s and t
    for iRow = 0, incumbent_num_row - 1 do
        -- Adding s with cost 0
        vecPush(col_names_, "s_" .. string_format("%d", iRow))
        vecPush(ill_conditioning_lp.col_cost_, 0)
        vecPush(ill_conditioning_lp.col_lower_, 0)
        vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
        -- Contribution to c4: B^Ty - s + t = 0
        vecPush(m.index_, c4_offset + iRow)
        vecPush(m.value_, -1.0)
        -- Contribution to c5: e^Ts + e^Tt <= eps
        vecPush(m.index_, c5_offset)
        vecPush(m.value_, 1.0)
        vecPush(m.start_, m.index_.n)
        ill_conditioning_lp.num_col_ = ill_conditioning_lp.num_col_ + 1
        -- Adding t with cost 0
        vecPush(col_names_, "t_" .. string_format("%d", iRow))
        vecPush(ill_conditioning_lp.col_cost_, 0)
        vecPush(ill_conditioning_lp.col_lower_, 0)
        vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
        -- Contribution to c4: B^Ty - s + t = 0
        vecPush(m.index_, c4_offset + iRow)
        vecPush(m.value_, 1.0)
        -- Contribution to c5: e^Ts + e^Tt <= eps
        vecPush(m.index_, c5_offset)
        vecPush(m.value_, 1.0)
        vecPush(m.start_, m.index_.n)
        ill_conditioning_lp.num_col_ = ill_conditioning_lp.num_col_ + 1
    end
    -- Add the bounds for c6: e^Ty = 1
    vecPush(ill_conditioning_lp.row_lower_, 1)
    vecPush(ill_conditioning_lp.row_upper_, 1)
    -- Add the bounds for c5: e^Ts + e^Tt <= eps
    vecPush(ill_conditioning_lp.row_lower_, -kHighsInf)
    vecPush(ill_conditioning_lp.row_upper_, ill_conditioning_bound)

    -- Now add the variables to measure the infeasibilities in
    --
    -- c7: u + w = r^+ - r^-
    for iRow = 0, incumbent_num_row - 1 do
        -- Adding r^+ with cost 1
        vecPush(col_names_, "IfsPlus_" .. string_format("%d", iRow))
        vecPush(ill_conditioning_lp.col_cost_, 1)
        vecPush(ill_conditioning_lp.col_lower_, 0)
        vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
        vecPush(m.index_, c7_offset + iRow)
        vecPush(m.value_, -1.0)
        vecPush(m.start_, m.index_.n)
        ill_conditioning_lp.num_col_ = ill_conditioning_lp.num_col_ + 1
        -- Adding r^- with cost 1
        vecPush(col_names_, "IfsMinus_" .. string_format("%d", iRow))
        vecPush(ill_conditioning_lp.col_cost_, 1)
        vecPush(ill_conditioning_lp.col_lower_, 0)
        vecPush(ill_conditioning_lp.col_upper_, kHighsInf)
        vecPush(m.index_, c7_offset + iRow)
        vecPush(m.value_, 1.0)
        vecPush(m.start_, m.index_.n)
        ill_conditioning_lp.num_col_ = ill_conditioning_lp.num_col_ + 1
    end
    m.num_col_ = ill_conditioning_lp.num_col_
    m.num_row_ = ill_conditioning_lp.num_row_
end

-- ToDo: this method shouldn't change the incumbent model irrevocably,
-- since this loses user data
function Highs:processedBoundsFindsInfeasibility()
    local options_ = self.options_
    local log_options = options_.log_options
    local lp = self.model_.lp_

    local num_true_infeasible_bound = 0
    local num_ok_infeasible_bound = 0
    local has_integrality = lp.integrality_.n > 0
    local performed_inward_integer_rounding = false
    -- Lambda for assessing infeasible bounds
    -- (double& lower and double& upper are passed in and returned: ok, lower, upper)
    local function infeasibleBoundOk(type, iX, lower, upper)
        local range = upper - lower
        -- Should only be called if lower > upper, so range < 0
        if range >= 0 then return true, lower, upper end
        if range > -options_.primal_feasibility_tolerance then
            -- Infeasibility is less than feasibility tolerance, so fix
            -- bounds at lower (upper) if lower (upper) is an integer - and
            -- both can't be integer, otherwise the range <= -1 - otherwise
            -- fix at 0.5 * (lower + upper)
            num_ok_infeasible_bound = num_ok_infeasible_bound + 1
            local report = num_ok_infeasible_bound <= 10
            local integer_lower = lower == math_floor(lower + 0.5)
            local integer_upper = upper == math_floor(upper + 0.5)
            if integer_lower then
                if report then
                    highsLogUser(log_options, HighsLogType.kInfo,
                        "%s %d bounds [%g, %g] have infeasibility = %g so set " .. "upper bound to %g\n", type, iX,
                        lower, upper, range, lower)
                end
                upper = lower
            elseif integer_upper then
                if report then
                    highsLogUser(log_options, HighsLogType.kInfo,
                        "%s %d bounds [%g, %g] have infeasibility = %g so set " .. "lower bound to %g\n", type, iX,
                        lower, upper, range, upper)
                end
                lower = upper
            else
                local mid = 0.5 * (lower + upper)
                if report then
                    highsLogUser(log_options, HighsLogType.kInfo,
                        "%s %d bounds [%g, %g] have infeasibility = %g so set " .. "both bounds to %g\n", type, iX,
                        lower, upper, range, mid)
                end
                lower = mid
                upper = mid
            end
            return true, lower, upper
        end
        -- Infeasibility is greater than feasibility tolerance, so report
        -- this (up to 10 times)
        num_true_infeasible_bound = num_true_infeasible_bound + 1
        if num_true_infeasible_bound <= 10 then
            highsLogUser(log_options, HighsLogType.kInfo, "%s %d bounds [%g, %g] have excessive infeasibility = %g%s\n",
                type, iX, lower, upper, range,
                performed_inward_integer_rounding and " after inward integer rounding" or "")
        end
        return false, lower, upper
    end

    local perform_inward_integer_rounding = not options_.solve_relaxation
    for iCol = 0, lp.num_col_ - 1 do
        performed_inward_integer_rounding = false
        local lower = lp.col_lower_[iCol]
        local upper = lp.col_upper_[iCol]
        -- (`continue` of the C++ for semi-variables: the rest of the body is under this condition)
        local semi = false
        if has_integrality then
            -- Semi-variables cannot have inconsistent bounds
            if lp.integrality_[iCol] == HighsVarType.kSemiContinuous or
                lp.integrality_[iCol] == HighsVarType.kSemiInteger then
                semi = true
            elseif perform_inward_integer_rounding and lp.integrality_[iCol] == HighsVarType.kInteger then
                -- Assess bounds after inward integer rounding
                local feastol = options_.mip_feasibility_tolerance
                local integer_lower = math_ceil(lower - feastol)
                local integer_upper = math_floor(upper + feastol)
                performed_inward_integer_rounding = integer_lower > lower or integer_upper < upper
                lower = integer_lower
                upper = integer_upper
            end
        end
        --
        if not semi and lower > upper then
            local ok
            ok, lower, upper = infeasibleBoundOk("Column", iCol, lower, upper)
            if ok then
                -- Bound infeasibility is OK (less than the tolerance), so can
                -- change the model data
                lp.col_lower_[iCol] = lower
                lp.col_upper_[iCol] = upper
            end
        end
        -- Note that any inward integer rounding can't be used to change
        -- the model data, since it may be a significant change and make
        -- the relaxation infeasible when previously it was feasible. In
        -- particular, when inward integer rounding leads to inconsistent
        -- bounds being propagated to the relaxation, this can prevent a
        -- dual ray from being constructed
    end
    -- Set performed_inward_integer_rounding = false since it's still
    -- checked in infeasibleBoundOk, and may be true from last pass with
    -- integer variable
    performed_inward_integer_rounding = false
    for iRow = 0, lp.num_row_ - 1 do
        if lp.row_lower_[iRow] > lp.row_upper_[iRow] then
            -- (the row bounds are passed by reference, so they are written back whatever the result)
            local _
            _, lp.row_lower_[iRow], lp.row_upper_[iRow] = infeasibleBoundOk("Row", iRow, lp.row_lower_[iRow],
                lp.row_upper_[iRow])
        end
    end
    if num_ok_infeasible_bound > 0 then
        highsLogUser(log_options, HighsLogType.kInfo, "Model has %d small inconsistent bound(s): rectified\n",
            num_ok_infeasible_bound)
    end
    if num_true_infeasible_bound > 0 then
        highsLogUser(log_options, HighsLogType.kInfo, "Model has %d significant inconsistent bound(s): infeasible\n",
            num_true_infeasible_bound)
    end
    return num_true_infeasible_bound > 0
end

-- bool validLinearObjective(const HighsLinearObjective& linear_objective, const HighsInt iObj) const
function Highs:validLinearObjective(linear_objective, iObj)
    local options_ = self.options_
    local linear_objective_coefficients_size = linear_objective.coefficients.n
    if linear_objective_coefficients_size ~= self.model_.lp_.num_col_ then
        highsLogUser(options_.log_options, HighsLogType.kError,
            "Coefficient vector for linear objective %s has size %d != %d = " .. "lp.num_col_\n",
            iObj >= 0 and string_format("%d", iObj) or "", linear_objective_coefficients_size, self.model_.lp_.num_col_)
        return false
    end
    if not options_.blend_multi_objectives and self:hasRepeatedLinearObjectivePriorities(linear_objective) then
        highsLogUser(options_.log_options, HighsLogType.kError,
            "Repeated priorities for lexicographic optimization is illegal\n")
        return false
    end
    return true
end

-- bool hasRepeatedLinearObjectivePriorities(const HighsLinearObjective* linear_objective = nullptr) const
function Highs:hasRepeatedLinearObjectivePriorities(linear_objective)
    -- Look for repeated values in the linear objective priorities, also
    -- comparing linear_objective if it's not a null pointer. Cost is
    -- O(n^2), but who will have more than O(1) linear objectives!
    local multi_linear_objective_ = self.multi_linear_objective_
    local num_linear_objective = multi_linear_objective_.n
    if num_linear_objective <= 0 or (num_linear_objective <= 1 and linear_objective == nil) then return false end
    for iObj0 = 0, num_linear_objective - 1 do
        local priority0 = multi_linear_objective_[iObj0].priority
        for iObj1 = iObj0 + 1, num_linear_objective - 1 do
            local priority1 = multi_linear_objective_[iObj1].priority
            if priority1 == priority0 then return true end
        end
        if linear_objective ~= nil then
            if linear_objective.priority == priority0 then return true end
        end
    end
    return false
end

function Highs:returnFromLexicographicOptimization(return_status, original_lp_num_row)
    -- Save model_status_ and info_ since they are cleared by calling
    -- deleteRows
    local model_status = self.model_status_
    local info = self.info_:copy()
    local num_linear_objective = self.multi_linear_objective_.n
    if num_linear_objective > 1 then
        self:deleteRows(original_lp_num_row, self.model_.lp_.num_row_ - 1)
        -- Recover model_status_ and info_, and then account for lack of basis or
        -- dual solution
        self.model_status_ = model_status
        local info_ = self.info_
        info_:assign(info)
        info_.objective_function_value = 0
        info_.basis_validity = H.kBasisValidityInvalid
        info_:invalidateDualKkt()
        self.solution_.value_valid = true
        vecAssign(self.model_.lp_.col_cost_, self.model_.lp_.num_col_, 0)
    end
    return return_status
end

function Highs:multiobjectiveSolve()
    local coeff_logging_size_limit = 10
    local options_ = self.options_
    local multi_linear_objective_ = self.multi_linear_objective_
    local num_linear_objective = multi_linear_objective_.n

    local lp = self.model_.lp_
    for iObj = 0, num_linear_objective - 1 do
        local multi_linear_objective = multi_linear_objective_[iObj]
        if multi_linear_objective.coefficients.n ~= lp.num_col_ then
            highsLogUser(options_.log_options, HighsLogType.kError,
                "Multiple linear objective coefficient vector %d has size " .. "incompatible with model\n", iObj)
            return HighsStatus.kError
        end
    end

    local highsFormatToString = H.highsFormatToString
    local multi_objective_log
    highsLogUser(options_.log_options, HighsLogType.kInfo, "Solving with %d multiple linear objectives, %s\n",
        num_linear_objective,
        options_.blend_multi_objectives and "blending objectives by weight" or
        "using lexicographic optimization by priority")
    highsLogUser(options_.log_options, HighsLogType.kInfo,
        "Ix      weight      offset     abs_tol     rel_tol    priority%s\n",
        lp.num_col_ < coeff_logging_size_limit and "   coefficients" or "")
    for iObj = 0, num_linear_objective - 1 do
        local linear_objective = multi_linear_objective_[iObj]
        multi_objective_log = highsFormatToString("%2d %11.6g %11.6g %11.6g %11.6g %11d  ", iObj,
            linear_objective.weight, linear_objective.offset, linear_objective.abs_tolerance,
            linear_objective.rel_tolerance, linear_objective.priority)
        if lp.num_col_ < coeff_logging_size_limit then
            for iCol = 0, lp.num_col_ - 1 do
                multi_objective_log = multi_objective_log .. highsFormatToString("%s c_{%1d} = %g",
                    iCol == 0 and "" or ",", iCol, linear_objective.coefficients[iCol])
            end
        end
        multi_objective_log = multi_objective_log .. "\n"
        highsLogUser(options_.log_options, HighsLogType.kInfo, "%s", multi_objective_log)
    end
    -- Solving with a different objective, but don't call
    -- this->clearSolver() since this loses the current solution - that
    -- may have been provided by the user (#2419). Just clear the dual
    -- data.
    --
    self:clearSolverDualData()
    if options_.blend_multi_objectives then
        -- Objectives are blended by weight and minimized
        lp.offset_ = 0
        vecAssign(lp.col_cost_, lp.num_col_, 0)
        for iObj = 0, num_linear_objective - 1 do
            local multi_linear_objective = multi_linear_objective_[iObj]
            lp.offset_ = lp.offset_ + multi_linear_objective.weight * multi_linear_objective.offset
            for iCol = 0, lp.num_col_ - 1 do
                lp.col_cost_[iCol] = lp.col_cost_[iCol] +
                    multi_linear_objective.weight * multi_linear_objective.coefficients[iCol]
            end
        end
        lp.sense_ = ObjSense.kMinimize

        multi_objective_log = highsFormatToString("Solving with blended objective")
        if lp.num_col_ < coeff_logging_size_limit then
            multi_objective_log = multi_objective_log .. highsFormatToString(": %s %g",
                lp.sense_ == ObjSense.kMinimize and "min" or "max", lp.offset_)
            for iCol = 0, lp.num_col_ - 1 do
                multi_objective_log = multi_objective_log .. highsFormatToString(" + (%g) x[%d]", lp.col_cost_[iCol],
                    iCol)
            end
        end
        multi_objective_log = multi_objective_log .. "\n"
        highsLogUser(options_.log_options, HighsLogType.kInfo, "%s", multi_objective_log)
        return self:optimizeModel()
    end

    -- Objectives are applied lexicographically
    if self.model_:isQp() and num_linear_objective > 1 then
        -- Lexicographic optimization with a single linear objective is
        -- trivially standard optimization, so is OK
        highsLogUser(options_.log_options, HighsLogType.kError,
            "Cannot perform non-trivial lexicographic optimization for QP\n")
        return HighsStatus.kError
    end
    -- Check whether there are repeated linear objective priorities
    if self:hasRepeatedLinearObjectivePriorities() then
        highsLogUser(options_.log_options, HighsLogType.kError,
            "Repeated priorities for lexicographic optimization is illegal\n")
        return HighsStatus.kError
    end
    -- std::vector<std::pair<HighsInt, HighsInt>> priority_objective, sorted by decreasing priority
    -- (std::sort with comparison(); the priorities are distinct, so the order is the same)
    local priority_objective = {}
    for iObj = 0, num_linear_objective - 1 do
        priority_objective[iObj + 1] = { first = multi_linear_objective_[iObj].priority, second = iObj }
    end
    table_sort(priority_objective, function(x1, x2) return x1.first > x2.first end)
    -- Clear LP objective
    lp.offset_ = 0
    vecAssign(lp.col_cost_, lp.num_col_, 0)
    local original_lp_num_row = lp.num_row_
    local index = vecNew(lp.num_col_, 0)
    local value = vecNew(lp.num_col_, 0)
    -- Use the solution of one MIP to provide an integer feasible
    -- solution of the next
    local solution = H.HighsSolution.new()
    for iIx = 0, num_linear_objective - 1 do
        local priority = priority_objective[iIx + 1].first
        local iObj = priority_objective[iIx + 1].second
        -- Use this objective
        local linear_objective = multi_linear_objective_[iObj]
        lp.offset_ = linear_objective.offset
        vecSet(lp.col_cost_, linear_objective.coefficients)
        lp.sense_ = linear_objective.weight > 0 and ObjSense.kMinimize or ObjSense.kMaximize
        if lp:isMip() and solution.value_valid then
            local set_solution_status = self:setSolution(solution)
            if set_solution_status == HighsStatus.kError then
                highsLogUser(options_.log_options, HighsLogType.kError,
                    "Failure to use one MIP to provide an integer feasible " .. "solution of the next\n")
                return self:returnFromLexicographicOptimization(HighsStatus.kError, original_lp_num_row)
            end
            local _, valid, integral, feasible = self:assessPrimalSolution()
            if not valid or not integral or not feasible then
                local highsBoolToString = H.highsBoolToString
                highsLogUser(options_.log_options, HighsLogType.kWarning,
                    "Failure to use one MIP to provide an integer feasible " .. "solution of the next: " ..
                    "status is valid = %s, integral = %s, feasible = %s\n", highsBoolToString(valid),
                    highsBoolToString(integral), highsBoolToString(feasible))
            end
        end
        multi_objective_log = highsFormatToString("Solving with objective %d", iObj)
        if lp.num_col_ < coeff_logging_size_limit then
            multi_objective_log = multi_objective_log .. highsFormatToString(": %s %g",
                lp.sense_ == ObjSense.kMinimize and "min" or "max", lp.offset_)
            for iCol = 0, lp.num_col_ - 1 do
                multi_objective_log = multi_objective_log .. highsFormatToString(" + (%g) x[%d]", lp.col_cost_[iCol],
                    iCol)
            end
        end
        multi_objective_log = multi_objective_log .. "\n"
        highsLogUser(options_.log_options, HighsLogType.kInfo, "%s", multi_objective_log)
        local optimize_model_status = self:optimizeModel()
        if optimize_model_status == HighsStatus.kError then
            return self:returnFromLexicographicOptimization(HighsStatus.kError, original_lp_num_row)
        end
        if self.model_status_ ~= HighsModelStatus.kOptimal then
            highsLogUser(options_.log_options, HighsLogType.kWarning, "After priority %d solve, model status is %s\n",
                priority, self:modelStatusToString(self.model_status_))
            return self:returnFromLexicographicOptimization(HighsStatus.kWarning, original_lp_num_row)
        end
        if iIx == num_linear_objective - 1 then break end
        if lp:isMip() then
            -- Save the solution to provide an integer feasible solution of
            -- the next MIP
            vecSet(solution.col_value, self.solution_.col_value)
            solution.value_valid = true
        end
        -- Add the constraint
        local nnz = 0
        for iCol = 0, lp.num_col_ - 1 do
            if lp.col_cost_[iCol] ~= 0 then
                index[nnz] = iCol
                value[nnz] = lp.col_cost_[iCol]
                nnz = nnz + 1
            end
        end
        local objective = self.info_.objective_function_value
        local add_row_status
        local lower_bound = -kHighsInf
        local upper_bound = kHighsInf
        if lp.sense_ == ObjSense.kMinimize then
            -- Minimizing, so set a greater upper bound than the objective
            if linear_objective.abs_tolerance >= 0 then upper_bound = objective + linear_objective.abs_tolerance end
            if linear_objective.rel_tolerance >= 0 then
                if objective >= 0 then
                    -- Guarantees objective of at least (1+t).f^*
                    --
                    -- so ((1+t).f^*-f^*)/f^* = t
                    upper_bound = stdmin(objective * (1.0 + linear_objective.rel_tolerance), upper_bound)
                elseif objective < 0 then
                    -- Guarantees objective of at least (1-t).f^*
                    --
                    -- so ((1-t).f^*-f^*)/f^* = -t
                    upper_bound = stdmin(objective * (1.0 - linear_objective.rel_tolerance), upper_bound)
                end
            end
            upper_bound = upper_bound - lp.offset_
        else
            -- Maximizing, so set a lesser lower bound than the objective
            if linear_objective.abs_tolerance >= 0 then lower_bound = objective - linear_objective.abs_tolerance end
            if linear_objective.rel_tolerance >= 0 then
                if objective >= 0 then
                    -- Guarantees objective of at most (1-t).f^*
                    --
                    -- so ((1-t).f^*-f^*)/f^* = -t
                    lower_bound = stdmax(objective * (1.0 - linear_objective.rel_tolerance), lower_bound)
                elseif objective < 0 then
                    -- Guarantees objective of at least (1+t).f^*
                    --
                    -- so ((1+t).f^*-f^*)/f^* = t
                    lower_bound = stdmax(objective * (1.0 + linear_objective.rel_tolerance), lower_bound)
                end
            end
            lower_bound = lower_bound - lp.offset_
        end
        if lower_bound == -kHighsInf and upper_bound == kHighsInf then
            highsLogUser(options_.log_options, HighsLogType.kWarning,
                "After priority %d solve, no objective constraint due to " .. "absolute tolerance being %g < 0," ..
                " and relative tolerance being %g < 0\n", priority, linear_objective.abs_tolerance,
                linear_objective.rel_tolerance)
        end
        multi_objective_log = highsFormatToString("Add constraint for objective %d: ", iObj)
        if nnz < coeff_logging_size_limit then
            multi_objective_log = multi_objective_log .. highsFormatToString("%g <= ", lower_bound)
            for iEl = 0, nnz - 1 do
                multi_objective_log = multi_objective_log .. highsFormatToString("%s(%g) x[%d]",
                    iEl > 0 and " + " or "", value[iEl], index[iEl])
            end
            multi_objective_log = multi_objective_log .. highsFormatToString(" <= %g\n", upper_bound)
        else
            multi_objective_log = multi_objective_log .. highsFormatToString("Bounds [%g, %g]\n", lower_bound,
                upper_bound)
        end
        highsLogUser(options_.log_options, HighsLogType.kInfo, "%s", multi_objective_log)
        add_row_status = self:addRow(lower_bound, upper_bound, nnz, index, value)
    end
    return self:returnFromLexicographicOptimization(HighsStatus.kOk, original_lp_num_row)
end

-- bool tryPdlpCleanup(HighsInt& pdlp_cleanup_iteration_limit, const HighsInfo& presolved_lp_info) const:
-- returns the bool and pdlp_cleanup_iteration_limit. Called with one argument, it is presolved_lp_info.
function Highs:tryPdlpCleanup(...)
    local pdlp_cleanup_iteration_limit, presolved_lp_info
    if select("#", ...) >= 2 then
        pdlp_cleanup_iteration_limit, presolved_lp_info = ...
    else
        presolved_lp_info = ...
    end
    local options_ = self.options_
    local info_ = self.info_
    -- Primal/dual infeasibilities/residuals can be magnified in
    -- postsolve after PDLP, and IPX without crossover can fail,
    -- both leading to model_status_ == HighsModelStatus::kUnknown.
    --
    -- If the primal/dual infeasibilities/residuals are too large, then it's not
    -- worth it, so measure this
    --
    local tolerance_margin = 1e2
    local no_cleanup = false
    local max_relative_violation = 0
    -- Lambda for updating no_cleanup and max_relative_violation
    local function noCleanup(kkt_name, kkt_error, kkt_tolerance)
        local use_kkt_tolerance = options_.kkt_tolerance ~= H.kDefaultKktTolerance and options_.kkt_tolerance or
            kkt_tolerance
        local relative_violation = kkt_error / use_kkt_tolerance
        -- (printf of a relative violation above the margin dropped)
        max_relative_violation = stdmax(relative_violation, max_relative_violation)
        no_cleanup = max_relative_violation > tolerance_margin
    end
    noCleanup("Max relative primal infeasibility", info_.max_relative_primal_infeasibility,
        options_.primal_feasibility_tolerance)
    noCleanup("Max relative dual infeasibility", info_.max_relative_dual_infeasibility,
        options_.dual_feasibility_tolerance)
    noCleanup("Max relative primal residual error", info_.max_relative_primal_residual_error,
        options_.primal_residual_tolerance)
    noCleanup("Max relative dual residual error", info_.max_relative_dual_residual_error,
        options_.dual_residual_tolerance)
    noCleanup("Primal-dual objective error", info_.primal_dual_objective_error, options_.optimality_tolerance)
    if no_cleanup then
        highsLogUser(options_.log_options, HighsLogType.kInfo,
            "No PDLP cleanup due to KKT errors exceeding tolerances by a " ..
            "max factor = %g > %g = allowed margin\n", max_relative_violation, tolerance_margin)
        return false, pdlp_cleanup_iteration_limit
    end
    --
    -- Force PDLP to be used with an iteration limit
    if presolved_lp_info.pdlp_iteration_count > 0 then
        -- PDLP was used, so allow 10% of the iterations to clean up
        local ten_percent_pdlp_iteration_count = math_floor(presolved_lp_info.pdlp_iteration_count / 10)
        pdlp_cleanup_iteration_limit = math_max(10000, ten_percent_pdlp_iteration_count)
    else
        -- IPX without crossover was used, so can only guess what PDLP iteration
        -- limit to use
        pdlp_cleanup_iteration_limit = 1000
    end
    return true, pdlp_cleanup_iteration_limit
end

function H.HighsLinearObjective:clear()
    self.weight = 0.0
    self.offset = 0.0
    vecClear(self.coefficients)
    self.abs_tolerance = 0.0
    self.rel_tolerance = 0.0
    self.priority = 0
end

-- HighsProfiling. The timer is a HighsTimer (not ported): without one, the clock reads 0, as the run
-- clock of lp_data/Highs.lua does. The run is on one thread: highs::parallel::num_threads() is 1 and
-- thread_num() is 0. The printf reports are dropped.
local HighsProfiling = H.HighsProfiling

local function profilingTimerRead(timer)
    if timer then return timer:read() end
    return 0
end

-- A copy of a HighsProfilingRecord (std::vector::assign copies the record it is given)
local function copyProfilingRecord(record)
    local copy = H.HighsProfilingRecord.new()
    copy.num_call = vecCopy(record.num_call)
    copy.run_time = vecCopy(record.run_time)
    copy.start_time = vecCopy(record.start_time)
    return copy
end

-- void initialize(HighsTimer& timer_, const bool sub_solver = false, const bool mip = false)
function HighsProfiling:initialize(timer_, sub_solver, mip)
    sub_solver = sub_solver or false
    mip = mip or false
    -- NB this->multi_threaded is set externally:
    --
    -- * true in HighsProfiling::clear()
    --
    -- * false in initializeSingleThreadedProfiling
    --
    -- Hence don't call this->clear() here!
    self.timer = timer_
    self.num_profiling_clock_ = H.kToPresolveSolvePostsolve
    vecAssign(self.name, self.num_profiling_clock_, "")
    local name = self.name
    name[H.kPresolveTime] = "Presolve"
    name[H.kSolveTime] = "Solve"
    name[H.kPostsolveTime] = "Postsolve"
    -- Now add clocks if performing subsolver profiling
    self.sub_solver_ = sub_solver
    if self.sub_solver_ then
        self.num_profiling_clock_ = H.kToSubSolver
        vecResize(name, self.num_profiling_clock_, "")
        name[H.kSubSolverDuSimplexBasis] = "Du simplex (basis)"
        name[H.kSubSolverDuSimplexNoBasis] = "Du simplex (no basis)"
        name[H.kSubSolverPrSimplexBasis] = "Pr simplex (basis)"
        name[H.kSubSolverPrSimplexNoBasis] = "Pr simplex (no basis)"
        name[H.kSubSolverHipo] = "HiPO"
        name[H.kSubSolverIpx] = "IPX"
        name[H.kSubSolverHipoAc] = "HiPO (AC)"
        name[H.kSubSolverIpxAc] = "IPX (AC)"
        name[H.kSubSolverPdlp] = "PDLP"
        name[H.kSubSolverQpAsm] = "QP ASM"
        name[H.kSubSolverMip] = "MIP"
        name[H.kSubSolverSubMip] = "Sub-MIP"
    end
    -- Now add clocks if also performing MIP profiling
    -- Cannot perform MIP profiling without subsolver profiling
    self.mip_ = sub_solver and mip
    if self.mip_ then
        self.num_profiling_clock_ = need("kToMipClock")
        vecResize(name, self.num_profiling_clock_, "")
        need("initialiseMipProfilingNames")(name)
    end
    local thread_record = H.HighsProfilingRecord.new()
    vecAssign(thread_record.num_call, self.num_profiling_clock_, 0)
    vecAssign(thread_record.run_time, self.num_profiling_clock_, 0)
    vecAssign(thread_record.start_time, self.num_profiling_clock_, 1)
    local num_thread = self:numThread()
    vecAssign(self.submip, num_thread, false)
    vecClear(self.record)
    vecClear(self.submip_record)
    for thread = 0, num_thread - 1 do
        vecPush(self.record, copyProfilingRecord(thread_record))
        vecPush(self.submip_record, copyProfilingRecord(thread_record))
    end
    self.initialized = true
end

function HighsProfiling:clear()
    self.timer = nil
    self.multi_threaded = true
    self.model_name_ = ""
    self.sub_solver_ = false
    self.mip_ = false
    self.num_profiling_clock_ = -1
    vecClear(self.name)
    vecClear(self.submip)
    vecClear(self.record)
    vecClear(self.submip_record)
    self.initialized = false
end

-- this->multi_threaded ? highs::parallel::num_threads() : 1, where num_threads() is 1 on the one
-- thread of the port
function HighsProfiling:numThread() return 1 end

-- this->multi_threaded ? highs::parallel::thread_num() : 0, where thread_num() is 0
function HighsProfiling:myThread() return 0 end

function HighsProfiling:setSubMip(submip) self.submip[self:myThread()] = submip end

function HighsProfiling:isSubMip() return self.submip[self:myThread()] end

-- Gets the MIP or sub-MIP record according to record_type which, by
-- default is kChooseRecord so this->submip is used
function HighsProfiling:getHighsProfilingRecord(record_type)
    if record_type == nil then record_type = H.kChooseRecord end
    local thread = self:myThread()
    if record_type == H.kSubMipRecord or (record_type == H.kChooseRecord and self.submip[thread]) then
        return self.submip_record[thread]
    end
    return self.record[thread]
end

-- void start(const HighsInt profiling_clock, const bool restart = false)
function HighsProfiling:start(profiling_clock, restart)
    if profiling_clock >= self.num_profiling_clock_ then return end
    -- For a sub-MIP, don't start the clock for anything but a
    -- sub-solver
    if self:isSubMip() and profiling_clock >= H.kToSubSolver then return end
    -- Start timing sub-solver profiling_clock
    local thread_record = self:getHighsProfilingRecord()
    local time_start = profilingTimerRead(self.timer)

    -- (a report when the clock kMipClockSubMipSolve starts, and when a clock that is running is
    -- started, is dropped)
    thread_record.start_time[profiling_clock] = -time_start
    if restart then thread_record.num_call[profiling_clock] = thread_record.num_call[profiling_clock] - 1 end
end

function HighsProfiling:stop(profiling_clock)
    if profiling_clock >= self.num_profiling_clock_ then return end
    -- For a sub-MIP, don't start the clock for anything but a
    -- sub-solver
    if self:isSubMip() and profiling_clock >= H.kToSubSolver then return end
    local thread_record = self:getHighsProfilingRecord()
    local time_stop = profilingTimerRead(self.timer)
    local time_start = thread_record.start_time[profiling_clock]
    local clock_running = signbit(time_start)
    if not clock_running then
        -- Check for stopping a clock that's currently stopped
        -- (reported by printf, dropped)
    else
        thread_record.num_call[profiling_clock] = thread_record.num_call[profiling_clock] + 1
        thread_record.run_time[profiling_clock] = thread_record.run_time[profiling_clock] + (time_stop + time_start)
    end
    thread_record.start_time[profiling_clock] = time_stop
end

-- double read(const HighsInt profiling_clock, const HighsInt record_type = kChooseRecord)
function HighsProfiling:read(profiling_clock, record_type)
    if record_type == nil then record_type = H.kChooseRecord end
    if profiling_clock >= self.num_profiling_clock_ then return -kHighsInf end
    local thread_record = self:getHighsProfilingRecord(record_type)
    -- If the clock is running, work out current running time
    local current_running_time = self:running(profiling_clock, record_type) and
        thread_record.start_time[profiling_clock] + profilingTimerRead(self.timer) or 0
    return thread_record.run_time[profiling_clock] + current_running_time
end

function HighsProfiling:numCall(profiling_clock, record_type)
    if record_type == nil then record_type = H.kChooseRecord end
    if profiling_clock >= self.num_profiling_clock_ then return -kHighsIInf end
    local thread_record = self:getHighsProfilingRecord(record_type)
    local this_call_counts = self:running(profiling_clock, record_type) and 1 or 0
    return thread_record.num_call[profiling_clock] + this_call_counts
end

function HighsProfiling:running(profiling_clock, record_type)
    if record_type == nil then record_type = H.kChooseRecord end
    if profiling_clock >= self.num_profiling_clock_ then return false end
    local thread_record = self:getHighsProfilingRecord(record_type)
    local time_start = thread_record.start_time[profiling_clock]
    local clock_running = signbit(time_start)
    return clock_running
end

-- void solveCall(const std::string& model, const bool submip = false)
function HighsProfiling:solveCall(model, submip)
    -- (printing = false, and the printf reports are dropped: nothing else is done)
    if self.num_profiling_clock_ <= H.kToPresolveSolvePostsolve then return end
end

-- HighsInt HighsProfiling::getSepaClockIndex(const std::string& name) {
-- assert(1==4);  return 0;}

function Highs:reportProfiling()
    local profiling_ = self.profiling_
    local options_ = self.options_
    if not profiling_.sub_solver_ then return end
    local highsFormatToString = H.highsFormatToString
    local kSubSolverMip, kSubSolverSubMip = H.kSubSolverMip, H.kSubSolverSubMip
    local kFromSubSolver, kToSubSolver = H.kFromSubSolver, H.kToSubSolver
    local num_thread = profiling_:numThread()
    local mip_time = 0
    local max_sumip_time = 0
    local record = profiling_.record
    local submip_record = profiling_.submip_record
    for thread_num = 0, num_thread - 1 do
        mip_time = stdmax(record[thread_num].run_time[kSubSolverMip], mip_time)
        max_sumip_time = stdmax(record[thread_num].run_time[kSubSolverSubMip], max_sumip_time)
    end

    local used_thread = vec()
    for thread_num = 0, num_thread - 1 do
        local used = false
        for Ix = kFromSubSolver, kToSubSolver - 1 do
            if record[thread_num].num_call[Ix] ~= 0 then used = true end
        end
        for Ix = kFromSubSolver, kToSubSolver - 1 do
            if submip_record[thread_num].num_call[Ix] ~= 0 then used = true end
        end
        if used then vecPush(used_thread, thread_num) end
    end
    local num_threads_used = used_thread.n
    local ss
    local mip_used_sub_solver = vecNew(kToSubSolver, false)
    local submip_used_sub_solver = vecNew(kToSubSolver, false)
    local to_k = max_sumip_time > 0 and 2 or 1
    local name = profiling_.name
    local sum_sum_mip_sub_solve_time = 0
    for k = 0, to_k - 1 do
        if k == 0 then
            highsLogUser(options_.log_options, HighsLogType.kInfo,
                "\nMIP sub-solver profiling: number of threads used = %d\n", num_threads_used)
        else
            highsLogUser(options_.log_options, HighsLogType.kInfo, "\nSub-MIP sub-solver profiling\n")
        end
        for thread_ix = 0, num_threads_used - 1 do
            local thread_num = used_thread[thread_ix]
            local ideal_time = k == 0 and mip_time or profiling_.record[thread_num].run_time[kSubSolverSubMip]
            -- (`continue` of the C++ when ideal_time <= 0)
            if ideal_time > 0 then
                local k_record = k == 0 and profiling_.record or profiling_.submip_record
                local used_sub_solver = k == 0 and mip_used_sub_solver or submip_used_sub_solver
                local num_call = k_record[thread_num].num_call
                local run_time = k_record[thread_num].run_time
                ss = highsFormatToString("\nThread %d\n" .. "Solver                    Calls    Time       " ..
                    "Time/call", thread_num)
                if ideal_time > 0 then ss = ss .. (k == 0 and "      MIP%" or "  Sub-MIP%") end
                highsLogUser(options_.log_options, HighsLogType.kInfo, "%s\n", ss)
                local sum_mip_sub_solve_time = 0
                for Ix = kFromSubSolver, kToSubSolver - 1 do
                    if num_call[Ix] ~= 0 then
                        used_sub_solver[Ix] = true
                        ss = highsFormatToString("%-21s %9d %11.4e %11.4e", name[Ix], num_call[Ix], run_time[Ix],
                            run_time[Ix] / (1.0 * num_call[Ix]))
                        if ideal_time > 0 and Ix ~= kSubSolverMip then
                            sum_mip_sub_solve_time = sum_mip_sub_solve_time + run_time[Ix]
                            ss = ss .. highsFormatToString("     %5.1f", 1e2 * run_time[Ix] / ideal_time)
                        end
                        highsLogUser(options_.log_options, HighsLogType.kInfo, "%s\n", ss)
                    end
                end
                sum_sum_mip_sub_solve_time = sum_sum_mip_sub_solve_time + sum_mip_sub_solve_time
                if ideal_time > 0 and sum_mip_sub_solve_time > 0 then
                    highsLogUser(options_.log_options, HighsLogType.kInfo,
                        "TOTAL                           %11.4e                 %5.1f\n", sum_mip_sub_solve_time,
                        1e2 * sum_mip_sub_solve_time / ideal_time)
                end
            end
        end
    end
    if mip_time <= 0 then return end
    if sum_sum_mip_sub_solve_time <= 0 then return end
    -- Lambda for horizontal rule
    local function hrule()
        ss = "====================="
        for thread_ix = 0, num_threads_used - 1 do ss = ss .. "======" end
        highsLogUser(options_.log_options, HighsLogType.kInfo, "%s\n", ss)
    end
    -- Determine the sub-solver percentage breakdown over all threads
    -- when solving MIPs
    highsLogUser(options_.log_options, HighsLogType.kInfo, "\nPercent (sub-)MIP time by thread\n")
    for k = 0, to_k - 1 do
        -- (`continue` of the C++ for the sub-MIP pass when max_sumip_time <= 0)
        if k == 0 or max_sumip_time > 0 then
            if k == 0 then
                ss = highsFormatToString("\nMIP sub-solver       ")
            else
                ss = highsFormatToString("\nSub-MIP sub-solver   ")
            end
            for thread_ix = 0, num_threads_used - 1 do
                local thread_num = used_thread[thread_ix]
                ss = ss .. highsFormatToString("%6d", thread_num)
            end
            highsLogUser(options_.log_options, HighsLogType.kInfo, "%s\n", ss)
            local used_sub_solver = k == 0 and mip_used_sub_solver or submip_used_sub_solver
            local k_record = k == 0 and profiling_.record or profiling_.submip_record
            local totalPct = vecNew(num_threads_used, 0)
            for Ix = kFromSubSolver + 1, kToSubSolver - 1 do
                if used_sub_solver[Ix] then
                    ss = highsFormatToString("%-21s", name[Ix])
                    for thread_ix = 0, num_threads_used - 1 do
                        local thread_num = used_thread[thread_ix]
                        local ideal_time = k == 0 and mip_time or profiling_.record[thread_num].run_time[kSubSolverSubMip]
                        local num_call = k_record[thread_num].num_call[Ix]
                        local run_time = k_record[thread_num].run_time[Ix]
                        if num_call ~= 0 and ideal_time > 0 then
                            local pct = 1e2 * run_time / ideal_time
                            totalPct[thread_ix] = totalPct[thread_ix] + pct
                            ss = ss .. highsFormatToString(" %5.1f", pct)
                        else
                            ss = ss .. "      "
                        end
                    end
                    highsLogUser(options_.log_options, HighsLogType.kInfo, "%s\n", ss)
                end
            end
            hrule()
            ss = "Total                "
            for thread_ix = 0, num_threads_used - 1 do
                if totalPct[thread_ix] ~= 0 then
                    ss = ss .. highsFormatToString(" %5.1f", totalPct[thread_ix])
                else
                    ss = ss .. "      "
                end
            end
            highsLogUser(options_.log_options, HighsLogType.kInfo, "%s\n", ss)
            hrule()
        end
    end
end
