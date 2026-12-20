-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsSolutionDebug.cpp and HighsSolutionDebug.h, HiGHS 1.16.0. MIT licence.
--
-- Debug checks of a solution, a basis and the HighsInfo that goes with them. Each returns a
-- HighsDebugStatus, kNotChecked when options.highs_debug_level is below kHighsDebugLevelCheap.
--
--   H.debugHighsLpSolution(message, solver_object)
--   H.debugHighsSolution(message, options, model, solution, basis)
--   H.debugHighsSolution(message, options, model, solution, basis, model_status, info)
--   H.debugHighsSolution(message, options, lp, hessian, solution, basis, model_status, highs_info,
--                        check_model_status_and_highs_info)
--       the three overloads are told apart by the number of their arguments (5, 7 or 9)
--   H.debugReportHighsSolution(message, log_options, highs_info, model_status)
--   H.debugBasisRightSize(options, lp, basis), H.debugPrimalSolutionRightSize(options, lp, solution),
--   H.debugDualSolutionRightSize(options, lp, solution), H.debugHighsBasisConsistent(options, lp, basis)
--   H.debugAnalysePrimalDualErrors(options, primal_dual_errors), H.debugCompareHighsInfo(options, i0, i1),
--   H.debugCompareHighsInfoObjective, ...Status, ...Infeasibility (options, highs_info0, highs_info1),
--   H.debugCompareHighsInfoDouble(name, options, v0, v1), H.debugCompareHighsInfoInteger(name, options, v0, v1)
--
-- Read from other files when called, not when loaded: getKktFailures, getPrimalDualBasisErrors,
-- getPrimalDualGlpsolErrors, resetModelStatusAndHighsInfo, isBasisConsistent, isBasisRightSize,
-- isPrimalSolutionRightSize, isDualSolutionRightSize, HighsPrimalDualErrors (lp_data/HighsSolution),
-- debugWorseStatus (lp_data/HighsDebug), highsRelativeDifference (util/HighsUtils), highsLogUser
-- (io/HighsIO). highsLogDev calls (the reports) are dropped and so is assert (PORTING.md).
local H = LibILP.highs

local HighsDebugStatus = H.HighsDebugStatus
local HighsModelStatus = H.HighsModelStatus
local HighsLogType = H.HighsLogType
local select = select

local function highsLogUser(...) return H.highsLogUser(...) end
local function debugWorseStatus(...) return H.debugWorseStatus(...) end

local large_relative_solution_param_error = 1e-12
local excessive_relative_solution_param_error = math.sqrt(large_relative_solution_param_error)

local large_residual_error = 1e-12
local excessive_residual_error = math.sqrt(large_residual_error)

-- Called from HighsSolve - solveLp
function H.debugHighsLpSolution(message, solver_object)
    -- Non-trivially expensive analysis of a solution to a model
    --
    -- Called to check the unscaled model status and solution params
    local check_model_status_and_highs_info = true
    -- Define an empty Hessian
    local hessian = H.HighsHessian.new()
    return H.debugHighsSolution(message, solver_object.options_, solver_object.lp_, hessian,
        solver_object.solution_, solver_object.basis_, solver_object.model_status_,
        solver_object.highs_info_, check_model_status_and_highs_info)
end

-- The overload (message, options, lp, hessian, solution, basis, model_status, highs_info,
-- check_model_status_and_highs_info)
local function debugHighsSolution(message, options, lp, hessian, solution, basis, model_status, highs_info,
                                  check_model_status_and_highs_info)
    -- Non-trivially expensive analysis of a solution to a model
    --
    -- Called to possibly check the model_status and highs_info,
    -- and then report on the KKT and model status, plus any errors
    if options.highs_debug_level < H.kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status
    -- Use local_model_status to for checking - or if it's not known
    local local_model_status = HighsModelStatus.kNotset
    -- Use local_highs_info to determine highs_info for
    -- checking - or if it's not known
    local local_highs_info = H.HighsInfo.new()
    if check_model_status_and_highs_info then
        local local_objective_function_value = 0
        if solution.value_valid then
            local_objective_function_value = lp:objectiveValue(solution.col_value) +
                hessian:objectiveValue(solution.col_value)
        end
        local_highs_info.objective_function_value = local_objective_function_value
    end
    local primal_dual_errors = H.HighsPrimalDualErrors.new()
    -- Determine the extent to which KKT conditions are not satisfied,
    -- accumulating data on primal/dual errors relating to any basis
    -- implications and excessive residuals
    local get_residuals = true -- options.highs_debug_level >= kHighsDebugLevelCostly;

    local gradient = H.vec()
    local is_qp = hessian.dim_ > 0
    if is_qp then
        hessian:product(solution.col_value, gradient)
    else
        H.vecAssign(gradient, lp.num_col_, 0)
    end
    for iCol = 0, lp.num_col_ - 1 do gradient[iCol] = gradient[iCol] + lp.col_cost_[iCol] end
    H.getKktFailures(options, is_qp, lp, gradient, solution, local_highs_info, get_residuals)
    H.getPrimalDualBasisErrors(options, lp, solution, basis, primal_dual_errors)
    H.getPrimalDualGlpsolErrors(options, lp, gradient, solution, primal_dual_errors)
    -- (HighsInt& references to these two members in C++: read here, after they are set)
    local num_primal_infeasibility = local_highs_info.num_primal_infeasibilities
    local num_dual_infeasibility = local_highs_info.num_dual_infeasibilities
    if check_model_status_and_highs_info then
        -- Can assume that model_status and highs_info are known, so should be
        -- checked
        local_model_status = model_status
        -- Check that highs_info is the same as when computed from scratch
        return_status = H.debugCompareHighsInfo(options, highs_info, local_highs_info)
        if return_status ~= HighsDebugStatus.kOk then return return_status end
    else
        -- Determine whether optimality can be reported
        if num_primal_infeasibility == 0 and num_dual_infeasibility == 0 then
            local_model_status = HighsModelStatus.kOptimal
        end
    end
    if check_model_status_and_highs_info and model_status == HighsModelStatus.kOptimal then
        local error_found = false
        if num_primal_infeasibility > 0 then error_found = true end
        if num_dual_infeasibility > 0 then error_found = true end
        if error_found then return HighsDebugStatus.kLogicalError end
    end
    -- Report on the solution
    H.debugReportHighsSolution(message, options.log_options, local_highs_info, local_model_status)
    -- Analyse the primal and dual errors
    return_status = H.debugAnalysePrimalDualErrors(options, primal_dual_errors)
    return return_status
end

function H.debugHighsSolution(...)
    local count = select("#", ...)
    if count == 5 then
        local message, options, model, solution, basis = ...
        -- Non-trivially expensive analysis of a solution to a model
        --
        -- Called to report on KKT errors after solving a model when only
        -- the solution (possibly only primal) and (possibly) basis are
        -- known
        --
        -- Set up a HighsModelStatus and HighsInfo just to
        -- complete the parameter list.By setting
        -- check_model_status_and_highs_info to be false they aren't
        -- used.
        local dummy_model_status
        local dummy_highs_info = H.HighsInfo.new()
        -- Call resetModelStatusAndSolutionParams to side-step compiler
        -- warning.
        dummy_model_status = H.resetModelStatusAndHighsInfo(dummy_model_status, dummy_highs_info)
        local check_model_status_and_highs_info = false
        return debugHighsSolution(message, options, model.lp_, model.hessian_, solution, basis, dummy_model_status,
            dummy_highs_info, check_model_status_and_highs_info)
    elseif count == 7 then
        local message, options, model, solution, basis, model_status, info = ...
        -- Non-trivially expensive analysis of a solution to a model
        --
        -- Called to check the HiGHS model_status and info
        --
        -- Refer to info as highs_info so general method can be used
        --
        local highs_info = info
        local check_model_status_and_highs_info = true
        return debugHighsSolution(message, options, model.lp_, model.hessian_, solution, basis, model_status,
            highs_info, check_model_status_and_highs_info)
    end
    return debugHighsSolution(...)
end

-- The reports of highsLogDev are dropped: nothing is left
function H.debugReportHighsSolution(message, log_options, highs_info, model_status) end

function H.debugHighsBasisConsistent(options, lp, basis)
    -- Cheap analysis of a HiGHS basis, checking vector sizes, numbers
    -- of basic/nonbasic variables
    if options.highs_debug_level < H.kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    if not basis.valid then return return_status end
    local consistent = H.isBasisConsistent(lp, basis)
    if not consistent then
        highsLogUser(options.log_options, HighsLogType.kError, "HiGHS basis inconsistency\n")
        return_status = HighsDebugStatus.kLogicalError
    end
    return return_status
end

function H.debugBasisRightSize(options, lp, basis)
    if options.highs_debug_level < H.kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    local right_size = H.isBasisRightSize(lp, basis)
    if not right_size then
        highsLogUser(options.log_options, HighsLogType.kError, "HiGHS basis size error\n")
        return_status = HighsDebugStatus.kLogicalError
    end
    return return_status
end

function H.debugPrimalSolutionRightSize(options, lp, solution)
    if options.highs_debug_level < H.kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    local right_size = H.isPrimalSolutionRightSize(lp, solution)
    if not right_size then
        highsLogUser(options.log_options, HighsLogType.kError, "HiGHS primal solution size error\n")
        return_status = HighsDebugStatus.kLogicalError
    end
    return return_status
end

function H.debugDualSolutionRightSize(options, lp, solution)
    if options.highs_debug_level < H.kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    local right_size = H.isDualSolutionRightSize(lp, solution)
    if not right_size then
        highsLogUser(options.log_options, HighsLogType.kError, "HiGHS dual solution size error\n")
        return_status = HighsDebugStatus.kLogicalError
    end
    return return_status
end

-- Methods below are not called externally

function H.debugAnalysePrimalDualErrors(options, primal_dual_errors)
    -- (value_adjective and report_level only served the reports, which are dropped)
    local return_status = HighsDebugStatus.kOk
    if primal_dual_errors.num_nonzero_basic_duals >= 0 then
        if primal_dual_errors.num_nonzero_basic_duals > 0 then
            return_status = HighsDebugStatus.kLogicalError
        else
            return_status = HighsDebugStatus.kOk
        end
    end
    if primal_dual_errors.num_off_bound_nonbasic >= 0 then
        if primal_dual_errors.num_off_bound_nonbasic > 0 then
            return_status = HighsDebugStatus.kLogicalError
        else
            return_status = HighsDebugStatus.kOk
        end
    end
    if primal_dual_errors.glpsol_num_primal_residual_errors >= 0 then
        if primal_dual_errors.glpsol_max_primal_residual.absolute_value > excessive_residual_error then
            return_status = HighsDebugStatus.kError
        elseif primal_dual_errors.glpsol_max_primal_residual.absolute_value > large_residual_error then
            return_status = HighsDebugStatus.kWarning
        else
            return_status = HighsDebugStatus.kOk
        end
    end
    if primal_dual_errors.glpsol_num_dual_residual_errors >= 0 then
        if primal_dual_errors.glpsol_max_dual_residual.absolute_value > excessive_residual_error then
            return_status = HighsDebugStatus.kError
        elseif primal_dual_errors.glpsol_max_dual_residual.absolute_value > large_residual_error then
            return_status = HighsDebugStatus.kWarning
        else
            return_status = HighsDebugStatus.kOk
        end
    end
    return return_status
end

function H.debugCompareHighsInfo(options, highs_info0, highs_info1)
    local return_status = HighsDebugStatus.kOk
    return_status = debugWorseStatus(H.debugCompareHighsInfoObjective(options, highs_info0, highs_info1),
        return_status)
    return_status = debugWorseStatus(H.debugCompareHighsInfoStatus(options, highs_info0, highs_info1),
        return_status)
    return_status = debugWorseStatus(H.debugCompareHighsInfoInfeasibility(options, highs_info0, highs_info1),
        return_status)
    return return_status
end

function H.debugCompareHighsInfoObjective(options, highs_info0, highs_info1)
    return H.debugCompareHighsInfoDouble("objective_function_value", options,
        highs_info0.objective_function_value, highs_info1.objective_function_value)
end

function H.debugCompareHighsInfoStatus(options, highs_info0, highs_info1)
    local return_status = HighsDebugStatus.kOk
    return_status = debugWorseStatus(H.debugCompareHighsInfoInteger("primal_status", options,
        highs_info0.primal_solution_status, highs_info1.primal_solution_status), return_status)
    return_status = debugWorseStatus(H.debugCompareHighsInfoInteger("dual_status", options,
        highs_info0.dual_solution_status, highs_info1.dual_solution_status), return_status)
    return return_status
end

function H.debugCompareHighsInfoInfeasibility(options, highs_info0, highs_info1)
    local return_status = HighsDebugStatus.kOk
    return_status = debugWorseStatus(H.debugCompareHighsInfoInteger("num_primal_infeasibility", options,
        highs_info0.num_primal_infeasibilities, highs_info1.num_primal_infeasibilities), return_status)
    return_status = debugWorseStatus(H.debugCompareHighsInfoDouble("sum_primal_infeasibility", options,
        highs_info0.sum_primal_infeasibilities, highs_info1.sum_primal_infeasibilities), return_status)
    return_status = debugWorseStatus(H.debugCompareHighsInfoDouble("max_primal_infeasibility", options,
        highs_info0.max_primal_infeasibility, highs_info1.max_primal_infeasibility), return_status)

    return_status = debugWorseStatus(H.debugCompareHighsInfoInteger("num_dual_infeasibility", options,
        highs_info0.num_dual_infeasibilities, highs_info1.num_dual_infeasibilities), return_status)
    return_status = debugWorseStatus(H.debugCompareHighsInfoDouble("sum_dual_infeasibility", options,
        highs_info0.sum_dual_infeasibilities, highs_info1.sum_dual_infeasibilities), return_status)
    return_status = debugWorseStatus(H.debugCompareHighsInfoDouble("max_dual_infeasibility", options,
        highs_info0.max_dual_infeasibility, highs_info1.max_dual_infeasibility), return_status)
    return return_status
end

function H.debugCompareHighsInfoDouble(name, options, v0, v1)
    if v0 == v1 then return HighsDebugStatus.kOk end
    local delta = H.highsRelativeDifference(v0, v1)
    local return_status = HighsDebugStatus.kOk
    if delta > excessive_relative_solution_param_error then
        return_status = HighsDebugStatus.kError
    elseif delta > large_relative_solution_param_error then
        return_status = HighsDebugStatus.kWarning
    end
    return return_status
end

function H.debugCompareHighsInfoInteger(name, options, v0, v1)
    if v0 == v1 then return HighsDebugStatus.kOk end
    return HighsDebugStatus.kLogicalError
end
