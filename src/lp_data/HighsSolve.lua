-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsSolve.cpp and HighsSolve.h, HiGHS 1.16.0. MIT licence.
--
-- Class-independent utilities for HiGHS: the dispatch to the solvers. Free functions, fields of H.
-- Also holds the classes of HighsMipSolverObject.h and HighsQpSolverObject.h, which HighsSolve.h
-- includes and no other file of the port has a place for.
--
-- Calling conventions of this file:
--
--   return_status = solveLp(solver_object, message)        solver_object a HighsLpSolverObject
--   return_status = solveMip(solver_object, message)       solver_object a HighsMipSolverObject
--   return_status = solveQp(solver_object, message)        solver_object a HighsQpSolverObject
--   The model status is written to solver_object.model_status_.
--
--   solveUnconstrainedLp: the two overloads are told apart by the number of their arguments
--     return_status = solveUnconstrainedLp(solver_object)
--     return_status, model_status = solveUnconstrainedLp(options, lp, model_status, highs_info, solution, basis)
--         (HighsModelStatus& model_status is returned; the parameter list is kept whole, as in
--         resetModelStatusAndHighsInfo(model_status, highs_info) of lp_data/HighsSolution)
--   assessExcessiveObjectiveBoundScaling(options, model, user_scale_data)
--   use_hipo = useHipo(options, specific_solver_option, lp [, logging])
--   return_status, model_status = checkOptimality(solver_type, options, info, model_status)
--         (HighsModelStatus& model_status is read and written: it is passed in and returned)
--
-- The solvers and the functions of files that may not be written yet are read from H when they are
-- called: solveLpSimplex (simplex/HApp), solveLpIpx, solveLpHipo and solveQpHipo (ipm/IpxWrapper),
-- solveLpCupdlp and solveLpHiPdlp (pdlp), solveQpAsm (qpsolver/QpAsmWrapper), H.HighsMipSolver,
-- resetModelStatusAndHighsInfo, isSolutionRightSize, getEffectiveCosts, getLpKktFailures and
-- getQpKktFailures (lp_data/HighsSolution), debugHighsLpSolution (lp_data/HighsSolutionDebug),
-- highsStatusFromHighsModelStatus and utilModelStatusToString (lp_data/HighsModelUtils). One that is
-- not ported yet raises "not ported: <name>".
--
-- SOLVE_CATCH_CALL, which in C++ catches an exception of a solver and makes it the model status
-- kSolveError or kMemoryLimit, is the plain call: no solver code runs inside pcall (PORTING.md).
-- The exception IPX throws when BASICLU cannot be initialised (no rows) is returned by solveLpIpx
-- as a further value, and handled here as the catch does.
-- The profiling clocks are started and stopped only if the solver object has a HighsProfiling.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsBasisStatus = H.HighsBasisStatus
local HighsDebugStatus = H.HighsDebugStatus
local HighsLogType = H.HighsLogType
local HighsVarType = H.HighsVarType
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local vecAssign, vecClear, vecPush, vecCopy = H.vecAssign, H.vecClear, H.vecPush, H.vecCopy
local math_abs, math_floor, math_ceil, math_log, math_frexp = math.abs, math.floor, math.ceil, math.log, math.frexp
local stdmax, stdmin = H.stdmax, H.stdmin
local string_rep = string.rep

-- A function of a file that may not be written yet, by its name in H
local function need(name)
    local found = H[name]
    if not found then H.notPorted(name) end
    return found
end

-- std::vector<T> to = from, where `to` is a table that others hold
local function vecSet(to, from)
    local n = from.n
    for index = 0, n - 1 do to[index] = from[index] end
    to.n = n
end

-- std::log2 and std::log10. log2 is exact for a power of two, as in C++, which the quotient of two
-- natural logarithms is not.
local function log2(value)
    local mantissa, exponent = math_frexp(value)
    return math_log(2 * mantissa) / math_log(2) + (exponent - 1)
end

local function log10(value)
    local math_log10 = math.log10
    if math_log10 then return math_log10(value) end
    return math_log(value) / math_log(10)
end

-- HighsMipSolverObject.h
local HighsMipSolverObject = {}
HighsMipSolverObject.__index = HighsMipSolverObject
H.HighsMipSolverObject = HighsMipSolverObject

function HighsMipSolverObject.new(lp, solution, saved_objective_and_solution, highs_info, callback, options, timer)
    return setmetatable({
        lp_ = lp,
        solution_ = solution,
        saved_objective_and_solution_ = saved_objective_and_solution,
        highs_info_ = highs_info,
        callback_ = callback,
        options_ = options,
        timer_ = timer,
        profiling_ = nil,
        model_status_ = HighsModelStatus.kNotset,
    }, HighsMipSolverObject)
end

function HighsMipSolverObject:setProfiling(profiling)
    self.profiling_ = profiling
end

-- HighsQpSolverObject.h
local HighsQpSolverObject = {}
HighsQpSolverObject.__index = HighsQpSolverObject
H.HighsQpSolverObject = HighsQpSolverObject

function HighsQpSolverObject.new(model, basis, solution, highs_info, callback, options, timer)
    return setmetatable({
        model_ = model,
        basis_ = basis,
        solution_ = solution,
        highs_info_ = highs_info,
        callback_ = callback,
        options_ = options,
        timer_ = timer,
        profiling_ = nil,
        model_status_ = HighsModelStatus.kNotset,
    }, HighsQpSolverObject)
end

function HighsQpSolverObject:setProfiling(profiling)
    self.profiling_ = profiling
end

-- The method below runs the simplex, IPX, HiPO or PDLP solver on the LP
function H.solveLp(solver_object, message)
    local return_status = HighsStatus.kOk
    local call_status
    local options = solver_object.options_
    local profiling = solver_object.profiling_
    -- Reset unscaled model status and solution params - except for
    -- iteration counts
    need("resetModelStatusAndHighsInfo")(solver_object)
    -- (HiGHS passes message + "\n" as the format)
    H.highsLogUser(options.log_options, HighsLogType.kInfo, "%s\n", message)
    if options.highs_debug_level > H.kHighsDebugLevelMin then
        -- Shouldn't have to check validity of the LP since this is done when it is
        -- loaded or modified
        call_status = H.assessLp(solver_object.lp_, options)
        -- If any errors have been found or normalisation carried out,
        -- call_status will be ERROR or WARNING, so only valid return is OK.
        return_status = H.interpretCallStatus(options.log_options, call_status, return_status, "assessLp")
        if return_status == HighsStatus.kError then return return_status end
    end
    local use_only_ipm = H.useIpm(options.solver) or options.run_centring
    local use_hipo = H.useHipo(options, H.kSolverString, solver_object.lp_)

    local use_ipx = use_only_ipm and not use_hipo
    -- Now actually solve LPs!
    --
    -- lambda for solving LP by simplex
    local function simplexSolve()
        return_status = HighsStatus.kOk
        call_status = need("solveLpSimplex")(solver_object)
        return_status = H.interpretCallStatus(options.log_options, call_status, return_status, "solveLpSimplex")
        if return_status == HighsStatus.kError then return return_status end
        if not need("isSolutionRightSize")(solver_object.lp_, solver_object.solution_) then
            H.highsLogUser(options.log_options, HighsLogType.kError, "Inconsistent solution returned from solver\n")
            return_status = HighsStatus.kError
        end
        return return_status
    end
    if solver_object.lp_.num_row_ == 0 or solver_object.lp_:numNz() == 0 then
        -- LP is unconstrained due to having no rows or a zero constraint
        -- matrix, so solve directly
        call_status = H.solveUnconstrainedLp(solver_object)
        return_status = H.interpretCallStatus(options.log_options, call_status, return_status, "solveUnconstrainedLp")
        if return_status == HighsStatus.kError then return return_status end
    elseif use_only_ipm or H.usePdlp(options.solver) then
        -- Use IPM or PDLP
        if use_only_ipm then
            -- Use IPM to solve the LP
            if use_hipo then
                -- Use HiPO to solve the LP
                call_status = need("solveLpHipo")(solver_object)
                return_status = H.interpretCallStatus(options.log_options, call_status, return_status, "solveLpHipo")
            elseif use_ipx then
                -- Use IPX to solve the LP
                local exception
                call_status, exception = need("solveLpIpx")(solver_object)
                if exception then
                    -- the catch of SOLVE_CATCH_CALL(solveLpIpx(solver_object), "IPX")
                    solver_object.model_status_ = H.handleExceptionIsOom(options.log_options, "IPX", exception) and
                        H.HighsModelStatus.kMemoryLimit or H.HighsModelStatus.kSolveError
                    call_status = H.HighsStatus.kError
                end
                return_status = H.interpretCallStatus(options.log_options, call_status, return_status, "solveLpIpx")
            end
        else
            -- Use cuPDLP-C or HiPDLP to solve the LP
            if profiling then profiling:start(H.kSubSolverPdlp) end
            if options.solver == H.kPdlpString then
                call_status = need("solveLpCupdlp")(solver_object)
            else
                call_status = need("solveLpHiPdlp")(solver_object)
            end
            if profiling then profiling:stop(H.kSubSolverPdlp) end
            return_status = H.interpretCallStatus(options.log_options, call_status, return_status, "solveLp-Pdlp")
        end
        -- Check for error return
        if return_status == HighsStatus.kError then return return_status end

        -- Non-error return requires a primal solution

        if H.useIpm(options.solver) or options.run_centring then
            -- Setting the IPM-specific values of (highs_)info_ has been done in
            -- solveLpHipo/Ipx
            local unwelcome_ipx_status = solver_object.model_status_ == HighsModelStatus.kUnknown or
                (solver_object.model_status_ == HighsModelStatus.kUnboundedOrInfeasible and
                    not options.allow_unbounded_or_infeasible)
            if unwelcome_ipx_status then
                -- When performing an analytic centre calculation, the setting
                -- of options.run_crossover is ignored, so simplex clean-up is
                -- not possible - or desirable, anyway!
                H.highsLogUser(options.log_options, HighsLogType.kWarning,
                    "Unwelcome IPX status of %s: basis is %svalid; solution is " ..
                    "%svalid; run_crossover is \"%s\"\n",
                    need("utilModelStatusToString")(solver_object.model_status_),
                    solver_object.basis_.valid and "" or "not ",
                    solver_object.solution_.value_valid and "" or "not ",
                    options.run_centring and H.kHighsOffString or options.run_crossover)
                local allow_simplex_cleanup = options.run_crossover ~= H.kHighsOffString and not options.run_centring
                if allow_simplex_cleanup then
                    -- IPX has returned a model status that HiGHS would rather
                    -- avoid, so perform simplex clean-up if crossover was allowed.
                    --
                    -- This is an unusual situation, and the cost will usually be
                    -- acceptable. Worst case is if crossover wasn't run, in which
                    -- case there's no basis to start simplex
                    --
                    -- ToDo: Check whether simplex can exploit the primal solution
                    -- returned by HiPO/IPX
                    H.highsLogUser(options.log_options, HighsLogType.kWarning,
                        "IPM solution is imprecise, so clean up with simplex\n")
                    return_status = simplexSolve()
                    if return_status == HighsStatus.kError then return return_status end
                end -- options.run_crossover == kHighsOnString
            end -- unwelcome_ipx_status
        end
    else
        -- Use Simplex
        return_status = simplexSolve()
        if return_status == HighsStatus.kError then return return_status end
    end
    -- Analyse the HiGHS (basic) solution
    if need("debugHighsLpSolution")(message, solver_object) == HighsDebugStatus.kLogicalError then
        return_status = HighsStatus.kError
    end
    return return_status
end

-- Solves an unconstrained LP without scaling, setting HighsBasis, HighsSolution
-- and HighsInfo
--
-- HighsStatus solveUnconstrainedLp(HighsLpSolverObject& solver_object);
-- HighsStatus solveUnconstrainedLp(const HighsOptions& options, const HighsLp& lp, HighsModelStatus& model_status,
--                                  HighsInfo& highs_info, HighsSolution& solution, HighsBasis& basis);
function H.solveUnconstrainedLp(options, lp, model_status, highs_info, solution, basis)
    if lp == nil then
        local solver_object = options
        local return_status
        return_status, solver_object.model_status_ = H.solveUnconstrainedLp(solver_object.options_, solver_object.lp_,
            solver_object.model_status_, solver_object.highs_info_, solver_object.solution_, solver_object.basis_)
        return return_status
    end
    -- Aliase to model status and solution parameters
    model_status = need("resetModelStatusAndHighsInfo")(model_status, highs_info)

    -- Check that the LP really is unconstrained!
    if lp.num_row_ > 0 then
        -- LP has rows, but should only be here if the constraint matrix
        -- is zero
        if lp:numNz() > 0 then return HighsStatus.kError, model_status end
    end

    H.highsLogUser(options.log_options, HighsLogType.kInfo, "Solving an unconstrained LP with %d columns\n",
        lp.num_col_)
    vecAssign(solution.col_value, lp.num_col_, 0)
    vecAssign(solution.col_dual, lp.num_col_, 0)
    vecAssign(basis.col_status, lp.num_col_, HighsBasisStatus.kNonbasic)
    -- No rows for primal solution, dual solution or basis
    vecClear(solution.row_value)
    vecClear(solution.row_dual)
    vecClear(basis.row_status)

    local primal_feasibility_tolerance = options.primal_feasibility_tolerance
    local dual_feasibility_tolerance = options.dual_feasibility_tolerance

    -- Initialise the objective value calculation. Done using
    -- HighsSolution so offset is vanilla
    local objective = lp.offset_

    highs_info.num_primal_infeasibilities = 0
    highs_info.max_primal_infeasibility = 0
    highs_info.sum_primal_infeasibilities = 0
    highs_info.num_dual_infeasibilities = 0
    highs_info.max_dual_infeasibility = 0
    highs_info.sum_dual_infeasibilities = 0

    if lp.num_row_ > 0 then
        -- Assign primal, dual and basis status for rows, checking for
        -- infeasibility
        for iRow = 0, lp.num_row_ - 1 do
            local primal_infeasibility = 0
            local lower = lp.row_lower_[iRow]
            local upper = lp.row_upper_[iRow]
            if lower > primal_feasibility_tolerance then
                -- Lower bound too large for zero activity
                primal_infeasibility = lower
            elseif upper < -primal_feasibility_tolerance then
                -- Upper bound too small for zero activity
                primal_infeasibility = -upper
            end
            vecPush(solution.row_value, 0)
            vecPush(solution.row_dual, 0)
            vecPush(basis.row_status, HighsBasisStatus.kBasic)
            if primal_infeasibility > primal_feasibility_tolerance then
                highs_info.num_primal_infeasibilities = highs_info.num_primal_infeasibilities + 1
            end
            highs_info.sum_primal_infeasibilities = highs_info.sum_primal_infeasibilities + primal_infeasibility
            highs_info.max_primal_infeasibility = stdmax(primal_infeasibility, highs_info.max_primal_infeasibility)
        end
    end

    local highs_isInfinity = H.highs_isInfinity
    for iCol = 0, lp.num_col_ - 1 do
        local cost = lp.col_cost_[iCol]
        local dual = lp.sense_ * cost
        local lower = lp.col_lower_[iCol]
        local upper = lp.col_upper_[iCol]
        local value
        local primal_infeasibility = 0
        local dual_infeasibility = -1
        local status = HighsBasisStatus.kNonbasic
        if lower > upper then
            -- Inconsistent bounds, so set the variable to lower bound,
            -- unless it's infinite. Otherwise set the variable to upper
            -- bound, unless it's infinite. Otherwise set the variable to
            -- zero.
            if highs_isInfinity(lower) then
                -- Lower bound of +inf
                if highs_isInfinity(-upper) then
                    -- Upper bound of -inf
                    value = 0
                    status = HighsBasisStatus.kZero
                    primal_infeasibility = kHighsInf
                    dual_infeasibility = math_abs(dual)
                else
                    -- Finite upper bound - since lower exceeds it
                    value = upper
                    status = HighsBasisStatus.kUpper
                    primal_infeasibility = lower - value
                    dual_infeasibility = stdmax(dual, 0.)
                end
            else
                -- Finite lower bound
                value = lower
                status = HighsBasisStatus.kLower
                primal_infeasibility = value - upper
                dual_infeasibility = stdmax(-dual, 0.)
            end
        elseif highs_isInfinity(-lower) and highs_isInfinity(upper) then
            -- Free column: set to zero and record dual infeasibility
            value = 0
            status = HighsBasisStatus.kZero
            dual_infeasibility = math_abs(dual)
        elseif dual >= dual_feasibility_tolerance then
            -- Column with sufficiently positive dual
            if not highs_isInfinity(-lower) then
                -- Set to this finite lower bound
                value = lower
                status = HighsBasisStatus.kLower
                dual_infeasibility = 0
            else
                -- Infinite lower bound so set to upper bound and record dual
                -- infeasibility
                value = upper
                status = HighsBasisStatus.kUpper
                dual_infeasibility = dual
            end
        elseif dual <= -dual_feasibility_tolerance then
            -- Column with sufficiently negative dual
            if not highs_isInfinity(upper) then
                -- Set to this finite upper bound
                value = upper
                status = HighsBasisStatus.kUpper
                dual_infeasibility = 0
            else
                -- Infinite upper bound so set to lower bound and record dual
                -- infeasibility
                value = lower
                status = HighsBasisStatus.kLower
                dual_infeasibility = -dual
            end
        else
            -- Column with sufficiently small dual: set to lower bound (if
            -- finite) otherwise upper bound
            if highs_isInfinity(-lower) then
                value = upper
                status = HighsBasisStatus.kUpper
            else
                value = lower
                status = HighsBasisStatus.kLower
            end
            dual_infeasibility = math_abs(dual)
        end
        solution.col_value[iCol] = value
        solution.col_dual[iCol] = lp.sense_ * dual
        basis.col_status[iCol] = status
        objective = objective + value * cost
        if primal_infeasibility > primal_feasibility_tolerance then
            highs_info.num_primal_infeasibilities = highs_info.num_primal_infeasibilities + 1
        end
        highs_info.sum_primal_infeasibilities = highs_info.sum_primal_infeasibilities + primal_infeasibility
        highs_info.max_primal_infeasibility = stdmax(primal_infeasibility, highs_info.max_primal_infeasibility)
        if dual_infeasibility > dual_feasibility_tolerance then
            highs_info.num_dual_infeasibilities = highs_info.num_dual_infeasibilities + 1
        end
        highs_info.sum_dual_infeasibilities = highs_info.sum_dual_infeasibilities + dual_infeasibility
        highs_info.max_dual_infeasibility = stdmax(dual_infeasibility, highs_info.max_dual_infeasibility)
    end
    highs_info.objective_function_value = objective
    solution.value_valid = true
    solution.dual_valid = true
    basis.valid = true
    basis.useful = true
    highs_info.basis_validity = H.kBasisValidityValid
    need("setSolutionStatus")(highs_info)
    if highs_info.num_primal_infeasibilities ~= 0 then
        -- Primal infeasible
        model_status = HighsModelStatus.kInfeasible
    elseif highs_info.num_dual_infeasibilities ~= 0 then
        -- Dual infeasible => primal unbounded for unconstrained LP
        model_status = HighsModelStatus.kUnbounded
    else
        model_status = HighsModelStatus.kOptimal
    end

    return HighsStatus.kOk, model_status
end

-- Assuming that any user scaling in user_scale_data has been applied,
-- determine the model coefficient ranges, assess it for values
-- outside the [small, large] range, and give appropriate scaling
-- recommendations
function H.assessExcessiveObjectiveBoundScaling(options, model, user_scale_data)
    local highsLogUser, highsFormatToString = H.highsLogUser, H.highsFormatToString
    local log_options = options.log_options
    local lp = model.lp_
    if lp.num_col_ == 0 or lp.num_row_ == 0 then return end
    local effective_cost = need("getEffectiveCosts")(lp, options)
    local user_cost_or_bound_scale = user_scale_data.user_objective_scale ~= 0 or
        user_scale_data.user_bound_scale ~= 0
    local small_objective_coefficient = H.kExcessivelySmallObjectiveCoefficient
    local large_objective_coefficient = H.kExcessivelyLargeObjectiveCoefficient
    local small_bound = H.kExcessivelySmallBoundValue
    local large_bound = H.kExcessivelyLargeBoundValue
    local large_integer_bound = H.kExcessivelyLargeIntegerBoundValue
    local message = ""
    if user_cost_or_bound_scale then
        if user_scale_data.user_objective_scale ~= 0 then
            message = message .. highsFormatToString(" user_objective_scale option value of %d",
                user_scale_data.user_objective_scale)
        end
        if user_scale_data.user_bound_scale ~= 0 then
            if user_scale_data.user_objective_scale ~= 0 then message = message .. " and" end
            message = message .. highsFormatToString(" user_bound_scale option value of %d",
                user_scale_data.user_bound_scale)
        end
        highsLogUser(log_options, HighsLogType.kInfo, "Assessing costs and bounds after applying%s\n", message)
    end
    -- Lambda for assessing a finite nonzero
    -- (double& min_value and double& max_value are returned)
    local function assessFiniteNonzero(value, min_value, max_value)
        local abs_value = math_abs(value)
        if abs_value > 0 and abs_value < kHighsInf then
            min_value = stdmin(abs_value, min_value)
            max_value = stdmax(abs_value, max_value)
        end
        return min_value, max_value
    end
    local min_continuous_col_cost = kHighsInf
    local min_noncontinuous_col_cost = kHighsInf
    local max_continuous_col_cost = -kHighsInf
    local max_noncontinuous_col_cost = -kHighsInf
    local min_effective_continuous_col_cost = kHighsInf
    local min_effective_noncontinuous_col_cost = kHighsInf
    local max_effective_continuous_col_cost = -kHighsInf
    local max_effective_noncontinuous_col_cost = -kHighsInf
    local min_continuous_col_bound = kHighsInf
    local min_noncontinuous_col_bound = kHighsInf
    local max_continuous_col_bound = -kHighsInf
    local max_noncontinuous_col_bound = -kHighsInf
    local is_mip = lp.integrality_.n ~= 0
    local num_continuous_variable = 0
    local num_noncontinuous_variable = 0
    for iCol = 0, lp.num_col_ - 1 do
        if iCol % 256 == 255 then H.tick() end -- (the port's yield point)
        if is_mip and lp.integrality_[iCol] ~= HighsVarType.kContinuous then
            min_noncontinuous_col_cost, max_noncontinuous_col_cost = assessFiniteNonzero(lp.col_cost_[iCol],
                min_noncontinuous_col_cost, max_noncontinuous_col_cost)
            min_effective_noncontinuous_col_cost, max_effective_noncontinuous_col_cost = assessFiniteNonzero(
                effective_cost[iCol], min_effective_noncontinuous_col_cost, max_effective_noncontinuous_col_cost)
            min_noncontinuous_col_bound, max_noncontinuous_col_bound = assessFiniteNonzero(lp.col_lower_[iCol],
                min_noncontinuous_col_bound, max_noncontinuous_col_bound)
            min_noncontinuous_col_bound, max_noncontinuous_col_bound = assessFiniteNonzero(lp.col_upper_[iCol],
                min_noncontinuous_col_bound, max_noncontinuous_col_bound)
            num_noncontinuous_variable = num_noncontinuous_variable + 1
        else
            min_continuous_col_cost, max_continuous_col_cost = assessFiniteNonzero(lp.col_cost_[iCol],
                min_continuous_col_cost, max_continuous_col_cost)
            min_effective_continuous_col_cost, max_effective_continuous_col_cost = assessFiniteNonzero(
                effective_cost[iCol], min_effective_continuous_col_cost, max_effective_continuous_col_cost)
            min_continuous_col_bound, max_continuous_col_bound = assessFiniteNonzero(lp.col_lower_[iCol],
                min_continuous_col_bound, max_continuous_col_bound)
            min_continuous_col_bound, max_continuous_col_bound = assessFiniteNonzero(lp.col_upper_[iCol],
                min_continuous_col_bound, max_continuous_col_bound)
            num_continuous_variable = num_continuous_variable + 1
        end
    end
    local min_col_cost = stdmin(min_continuous_col_cost, min_noncontinuous_col_cost)
    local max_col_cost = stdmax(max_continuous_col_cost, max_noncontinuous_col_cost)

    local min_effective_col_cost = stdmin(min_effective_continuous_col_cost, min_effective_noncontinuous_col_cost)
    local max_effective_col_cost = stdmax(max_effective_continuous_col_cost, max_effective_noncontinuous_col_cost)

    local min_matrix_value = kHighsInf
    local max_matrix_value = -kHighsInf
    local num_matrix_nz = lp:numNz()
    for iEl = 0, num_matrix_nz - 1 do
        min_matrix_value, max_matrix_value = assessFiniteNonzero(lp.a_matrix_.value_[iEl], min_matrix_value,
            max_matrix_value)
    end

    local min_row_bound = kHighsInf
    local max_row_bound = -kHighsInf
    for iRow = 0, lp.num_row_ - 1 do
        min_row_bound, max_row_bound = assessFiniteNonzero(lp.row_lower_[iRow], min_row_bound, max_row_bound)
        min_row_bound, max_row_bound = assessFiniteNonzero(lp.row_upper_[iRow], min_row_bound, max_row_bound)
    end

    local min_continuous_hessian_value = kHighsInf
    local max_continuous_hessian_value = -kHighsInf
    local num_hessian_nz = model.hessian_:numNz()
    for iEl = 0, num_hessian_nz - 1 do
        min_continuous_hessian_value, max_continuous_hessian_value = assessFiniteNonzero(model.hessian_.value_[iEl],
            min_continuous_hessian_value, max_continuous_hessian_value)
    end

    -- Determine the minimum and maximum overall bounds that can be
    -- scaled with user_bound_scale before zeroing extrema due to
    -- absence of finite nonzero bounds

    local min_scalable_bound = stdmin(min_continuous_col_bound, min_row_bound)
    local max_scalable_bound = stdmax(max_continuous_col_bound, max_row_bound)
    if min_scalable_bound == kHighsInf then min_scalable_bound = 0 end
    if max_scalable_bound == -kHighsInf then max_scalable_bound = 0 end

    if min_col_cost == kHighsInf then min_col_cost = 0 end
    if max_col_cost == -kHighsInf then max_col_cost = 0 end
    if min_effective_col_cost == kHighsInf then min_effective_col_cost = 0 end
    if max_effective_col_cost == -kHighsInf then max_effective_col_cost = 0 end
    if min_continuous_col_bound == kHighsInf then min_continuous_col_bound = 0 end
    if max_continuous_col_bound == -kHighsInf then max_continuous_col_bound = 0 end
    if min_noncontinuous_col_bound == kHighsInf then min_noncontinuous_col_bound = 0 end
    if max_noncontinuous_col_bound == -kHighsInf then max_noncontinuous_col_bound = 0 end
    if min_row_bound == kHighsInf then min_row_bound = 0 end
    if max_row_bound == -kHighsInf then max_row_bound = 0 end

    local min_hessian_value = min_continuous_hessian_value
    local max_hessian_value = max_continuous_hessian_value
    if min_hessian_value == kHighsInf then min_hessian_value = 0 end
    if max_hessian_value == -kHighsInf then max_hessian_value = 0 end

    -- Report on the coefficient ranges
    highsLogUser(log_options, HighsLogType.kInfo, "Coefficient ranges:\n")
    if num_matrix_nz ~= 0 then
        highsLogUser(log_options, HighsLogType.kInfo, "  Matrix  [%5.0e, %5.0e]\n", min_matrix_value,
            max_matrix_value)
    end
    if lp.num_col_ ~= 0 then
        highsLogUser(log_options, HighsLogType.kInfo, "  Cost    [%5.0e, %5.0e]\n", min_col_cost, max_col_cost)
        if min_effective_col_cost ~= min_col_cost or max_effective_col_cost ~= max_col_cost then
            highsLogUser(log_options, HighsLogType.kInfo, "  Cost    [%5.0e, %5.0e] (effective)\n",
                min_effective_col_cost, max_effective_col_cost)
        end
        if num_hessian_nz ~= 0 then
            highsLogUser(log_options, HighsLogType.kInfo, "  Hessian [%5.0e, %5.0e]\n", min_hessian_value,
                max_hessian_value)
        end
        if num_continuous_variable ~= 0 then
            highsLogUser(log_options, HighsLogType.kInfo, "  Bound   [%5.0e, %5.0e]%s\n", min_continuous_col_bound,
                max_continuous_col_bound, num_noncontinuous_variable > 0 and " (continuous)" or "")
        end
        if num_noncontinuous_variable ~= 0 then
            highsLogUser(log_options, HighsLogType.kInfo, "  Bound   [%5.0e, %5.0e]%s\n",
                min_noncontinuous_col_bound, max_noncontinuous_col_bound,
                num_continuous_variable > 0 and " (non-continuous)" or "")
        end
    end
    if lp.num_row_ ~= 0 then
        highsLogUser(log_options, HighsLogType.kInfo, "  RHS     [%5.0e, %5.0e]\n", min_row_bound, max_row_bound)
    end

    -- LPs with no columns or no finite nonzero costs will have
    -- max_col_cost = 0
    -- LPs with no columns or no finite nonzero bounds will have
    -- max_continuous_col_bound = 0 and max_noncontinuous_col_bound = 0
    -- LPs with no rows or no finite nonzero bounds will have
    -- max_row_bound = 0

    local problem = user_cost_or_bound_scale and "User-scaled problem" or "Problem"

    -- If the effective costs aren't small or large, don't report costs
    -- that are small or large
    if 0 < min_col_cost and min_col_cost < small_objective_coefficient and 0 < min_effective_col_cost and
        min_effective_col_cost < small_objective_coefficient then
        highsLogUser(log_options, HighsLogType.kWarning, "%s has some excessively small costs\n", problem)
    end
    if max_col_cost > large_objective_coefficient and max_effective_col_cost > large_objective_coefficient then
        highsLogUser(log_options, HighsLogType.kWarning, "%s has some excessively large costs\n", problem)
    end

    -- If extreme effective costs aren't different from extreme costs,
    -- don't report extreme costs
    if 0 < min_effective_col_cost and min_effective_col_cost ~= min_col_cost and
        min_effective_col_cost < small_objective_coefficient then
        highsLogUser(log_options, HighsLogType.kWarning, "%s has some excessively small effective costs\n", problem)
    end
    if max_effective_col_cost ~= max_col_cost and max_effective_col_cost > large_objective_coefficient then
        highsLogUser(log_options, HighsLogType.kWarning, "%s has some excessively large effective costs\n", problem)
    end

    if 0 < min_hessian_value and min_hessian_value < small_objective_coefficient then
        highsLogUser(log_options, HighsLogType.kWarning, "%s has some excessively small Hessian values\n", problem)
    end
    if max_hessian_value > large_objective_coefficient then
        highsLogUser(log_options, HighsLogType.kWarning, "%s has some excessively large Hessian values\n", problem)
    end
    if 0 < min_continuous_col_bound and min_continuous_col_bound < small_bound then
        highsLogUser(log_options, HighsLogType.kWarning, "%s has some excessively small bounds on%s variables\n",
            problem, is_mip and " continuous" or "")
    end
    if max_continuous_col_bound > large_bound then
        highsLogUser(log_options, HighsLogType.kWarning, "%s has some excessively large bounds on%s variables\n",
            problem, is_mip and " continuous" or "")
    end
    if 0 < min_noncontinuous_col_bound and min_noncontinuous_col_bound < small_bound then
        highsLogUser(log_options, HighsLogType.kWarning,
            "%s has some excessively small bounds on non-continuous variables\n", problem)
    end
    if max_noncontinuous_col_bound > large_integer_bound then
        highsLogUser(log_options, HighsLogType.kWarning,
            "%s has some excessively large bounds on non-continuous variables\n", problem)
    end
    if 0 < min_row_bound and min_row_bound < small_bound then
        highsLogUser(log_options, HighsLogType.kWarning, "%s has some excessively small bounds on constraints\n",
            problem)
    end
    if max_row_bound > large_bound then
        highsLogUser(log_options, HighsLogType.kWarning, "%s has some excessively large bounds on constraints\n",
            problem)
    end

    -- Lambda to determine recommended user scaling values
    local function suggestScaling(min_value, max_value, small_value, large_value)
        local ratio = 1
        if max_value > large_value then
            -- Max scalable value is large, so suggest scaling values down
            -- so that the max value is large_value
            ratio = large_value / max_value
        elseif 0 < max_value and max_value < small_value then
            -- All scalable values are small, so suggest scaling them up so
            -- the max value is small_value
            ratio = small_value / max_value
        end
        return ratio
    end

    -- Lambda to for outward rounding of log
    local function outerRoundedLog(value, base)
        local rounded_log = 0
        if base == 2 then
            rounded_log = value < 1 and math_floor(log2(value)) or math_ceil(log2(value))
        else
            rounded_log = value < 1 and math_floor(log10(value)) or math_ceil(log10(value))
        end
        return rounded_log
    end
    local suggested_bound_scaling = suggestScaling(min_scalable_bound, max_scalable_bound, small_bound, large_bound)
    -- Determine the suggested (new) value for user_bound_scale,
    -- allowing for the fact that the current value has been applied
    local dl_user_bound_scale = outerRoundedLog(suggested_bound_scaling, 2)
    user_scale_data.suggested_user_bound_scale = user_scale_data.user_bound_scale + dl_user_bound_scale
    -- Determine the order of magnitude of the suggested bound scaling -
    -- just for logging
    local suggested_bound_scale_order_of_magnitude = outerRoundedLog(suggested_bound_scaling, 10)
    -- Applying the suggested bound scaling requires the costs and
    -- matrix columns of non-continuous variables to be scaled, and any
    -- Hessian entries are also scaled
    --
    -- Determine the corresponding extreme non-continuous costs and
    -- update the extreme costs so that objective scaling can be
    -- suggested
    local suggested_user_bound_scale_value = 2.0 ^ user_scale_data.suggested_user_bound_scale
    min_effective_noncontinuous_col_cost = min_effective_noncontinuous_col_cost * suggested_user_bound_scale_value
    max_effective_noncontinuous_col_cost = max_effective_noncontinuous_col_cost * suggested_user_bound_scale_value
    min_hessian_value = min_hessian_value / suggested_user_bound_scale_value
    max_hessian_value = max_hessian_value / suggested_user_bound_scale_value

    min_effective_col_cost = stdmin(min_effective_continuous_col_cost, min_effective_noncontinuous_col_cost)
    max_effective_col_cost = stdmax(max_effective_continuous_col_cost, max_effective_noncontinuous_col_cost)
    local min_objective_coefficient = stdmin(min_effective_col_cost, min_continuous_hessian_value)
    local max_objective_coefficient = stdmax(max_effective_col_cost, max_continuous_hessian_value)
    if min_objective_coefficient == kHighsInf then min_objective_coefficient = 0 end
    if max_objective_coefficient == -kHighsInf then max_objective_coefficient = 0 end

    local suggested_objective_scaling = suggestScaling(min_objective_coefficient, max_objective_coefficient,
        small_objective_coefficient, large_objective_coefficient)
    -- Determine the suggested (new) value for user_objective_scale,
    -- allowing for the fact that the current value has been applied
    local dl_user_objective_scale = outerRoundedLog(suggested_objective_scaling, 2)
    user_scale_data.suggested_user_objective_scale = user_scale_data.user_objective_scale + dl_user_objective_scale
    -- Determine the order of magnitude of the suggested objective scaling -
    -- just for logging
    local suggested_objective_scale_order_of_magnitude = outerRoundedLog(suggested_objective_scaling, 10)

    local warning_issued = false
    -- Only report the order of magnitude scaling if there is no user
    -- scaling
    local order_of_magnitude_message = suggested_objective_scale_order_of_magnitude ~= 0 and
        user_scale_data.user_objective_scale == 0
    message = ""
    if order_of_magnitude_message then
        message = message .. highsFormatToString("   Consider scaling the objective by 1e%+1d",
            suggested_objective_scale_order_of_magnitude)
    end
    if dl_user_objective_scale ~= 0 then
        if not order_of_magnitude_message then
            message = message .. "   Consider"
        else
            message = message .. ", or"
        end
        message = message .. highsFormatToString(" setting the user_objective_scale option to %d",
            user_scale_data.suggested_user_objective_scale)
    end
    if order_of_magnitude_message or dl_user_objective_scale ~= 0 then
        highsLogUser(log_options, HighsLogType.kWarning, "%s\n", message)
        warning_issued = true
    end

    message = ""
    order_of_magnitude_message = suggested_bound_scale_order_of_magnitude ~= 0 and
        user_scale_data.user_bound_scale == 0
    message = ""
    if order_of_magnitude_message then
        message = message .. highsFormatToString("   Consider scaling the    bounds by 1e%+1d",
            suggested_bound_scale_order_of_magnitude)
    end
    if dl_user_bound_scale ~= 0 then
        if not order_of_magnitude_message then
            message = message .. "   Consider"
        else
            message = message .. ", or"
        end
        message = message .. highsFormatToString(" setting the user_bound_scale option to %d",
            user_scale_data.suggested_user_bound_scale)
    end
    if order_of_magnitude_message or dl_user_bound_scale ~= 0 then
        highsLogUser(log_options, HighsLogType.kWarning, "%s\n", message)
        warning_issued = true
    end

    -- Assess the reationship between extreme objective/bound values and
    -- feasibility tolerances
    local use_mip_feasibility_tolerances = model:isMip() and not options.solve_relaxation
    local use_primal_feasibility_tolerance = use_mip_feasibility_tolerances and
        options:getMipPrimalFeasibilityTolerance() or options.primal_feasibility_tolerance
    local use_dual_feasibility_tolerance = use_mip_feasibility_tolerances and
        options:getMipDualFeasibilityTolerance() or options.dual_feasibility_tolerance
    local max_objective = stdmax(max_effective_col_cost, max_hessian_value)
    local max_bound = stdmax(max_continuous_col_bound, stdmax(max_noncontinuous_col_bound, max_row_bound))
    local primal_ratio = max_bound / use_primal_feasibility_tolerance
    local dual_ratio = max_objective / use_dual_feasibility_tolerance
    local primal_fragile = primal_ratio > 1e-1 / H.kHighsMacheps
    local dual_fragile = dual_ratio > 1e-1 / H.kHighsMacheps
    local numerically_fragile = primal_fragile or dual_fragile
    if numerically_fragile then
        local blanks = string_rep(" ", #problem)
        if primal_fragile then
            highsLogUser(log_options, HighsLogType.kWarning,
                "%s has excessively large ratio (%.1g) between max variable " ..
                "or constraint bound" ..
                " (%.1g) and primal feasibility tolerance (%.1g)\n",
                problem, primal_ratio, max_bound, use_primal_feasibility_tolerance)
        end
        if dual_fragile then
            highsLogUser(log_options, HighsLogType.kWarning,
                "%s has excessively large ratio (%.1g) between max " ..
                "objective coefficient" ..
                " (%.1g) and dual feasibility tolerance (%.1g)\n",
                primal_fragile and blanks or problem, dual_ratio, max_objective, use_dual_feasibility_tolerance)
        end
        highsLogUser(log_options, HighsLogType.kWarning, "   Improve scaling and/or increase tolerance\n")
        warning_issued = true
    end
    -- Give a scary warning to users asking too much of HiGHS!
    if warning_issued then
        highsLogUser(log_options, HighsLogType.kWarning,
            "%s is badly scaled, %swhich may compromise the speed, accuracy " ..
            "and reliability of solvers in HiGHS\n",
            problem, numerically_fragile and "particularly relative to tolerances, " or "")
    end
end

-- HighsExternalApi::isAvailable<HighsExtras::hipo>()
local function hipoAvailable()
    local HighsExternalApi = H.HighsExternalApi
    if HighsExternalApi == nil or H.HighsExtras == nil then return false end
    return HighsExternalApi.isAvailable(H.HighsExtras.hipo) and true or false
end

-- Decide whether to use the HiPO IPM solver
function H.useHipo(options, specific_solver_option, lp, logging)
    -- specific_solver_option wll be "solver", "mip_lp_solver" or
    -- "mip_ipm_solver" according to context
    local specific_solver_option_value = specific_solver_option == H.kSolverString and options.solver or
        (specific_solver_option == H.kMipLpSolverString and options.mip_lp_solver or options.mip_ipm_solver)
    -- In the MIP solver there are situations where IPM must be used
    local force_ipm = specific_solver_option == H.kMipIpmSolverString

    -- Initialize to value for valgrind.
    local use_hipo = false

    if specific_solver_option_value == H.kIpxString then
        use_hipo = false
    elseif specific_solver_option_value == H.kIpmString or specific_solver_option_value == H.kHipoString or
        force_ipm then
        use_hipo = hipoAvailable()
    end
    if options.run_centring then use_hipo = false end
    -- Later decide between HiPO and IPX based on LP properties
    if specific_solver_option == H.kMipIpmSolverString then return use_hipo end
    -- Later decide between simplex, HiPO and IPX based on LP properties
    return use_hipo
end

function H.solveQp(solver_object, message)
    local model_ = solver_object.model_
    local solution = solver_object.solution_
    local info = solver_object.highs_info_
    local options = solver_object.options_
    local profiling = solver_object.profiling_
    -- HighsModelStatus& model_status = solver_object.model_status_: written to the solver object

    -- Check that the model is column-wise
    local lp = model_.lp_
    local hessian = model_.hessian_
    local dim = hessian.dim_
    -- (if dim > 0, HiGHS asserts that the Hessian is triangular and not an oracle; otherwise that
    -- it is a valid oracle)
    if not (dim > 0) then dim = hessian.oracle_.dim_ end
    if dim ~= lp.num_col_ then
        solver_object.model_status_ = HighsModelStatus.kModelError
        solution.value_valid = false
        solution.dual_valid = false
        return HighsStatus.kError
    end

    local call_status

    -- Choose solver
    local use_hipo = (options.solver == H.kHipoString or options.solver == H.kIpmString) and hipoAvailable()

    if use_hipo then
        -- Need to convert oracle to an explicit Hessian without an oracle
        local was_oracle = hessian:isOracle()
        local oracle_call = hessian.oracle_.call_
        if was_oracle then
            hessian:formFromOracle()
            hessian.oracle_.call_ = nil
        end
        -- Run HiPO
        if profiling then profiling:start(H.kSubSolverHipo) end
        call_status = need("solveQpHipo")(solver_object)
        if profiling then profiling:stop(H.kSubSolverHipo) end
        -- Restore any oracle call;
        hessian.oracle_.call_ = oracle_call
    else
        -- Run the active set QP solver
        if profiling then profiling:start(H.kSubSolverQpAsm) end
        call_status = need("solveQpAsm")(solver_object)
        if profiling then profiling:stop(H.kSubSolverQpAsm) end
    end
    local return_status = call_status
    if return_status == HighsStatus.kError then return return_status end

    -- Get the objective and any KKT failures
    info.objective_function_value = model_:objectiveValue(solution.col_value)
    need("getQpKktFailures")(options, model_, solution, info)
    info.valid = true
    if solver_object.model_status_ == HighsModelStatus.kOptimal then
        return_status, solver_object.model_status_ = H.checkOptimality("QP", options, info,
            solver_object.model_status_)
        return return_status
    end
    return return_status
end

-- HighsStatus checkOptimality(const std::string& solver_type, const HighsOptions& options, const HighsInfo& info,
--                             HighsModelStatus& model_status): returns status, model_status
function H.checkOptimality(solver_type, options, info, model_status)
    local highsLogUser, highsFormatToString = H.highsLogUser, H.highsFormatToString
    -- Check for infeasibility measures incompatible with optimality
    -- Cannot expect to have no dual_infeasibilities since the QP solver
    -- (and, of course, the MIP solver) give no dual information
    if info.num_primal_infeasibilities == 0 and info.num_dual_infeasibilities <= 0 then
        -- Consider semi-continuous infeasibilities
        if info.num_semi_infeasibilities > 0 then
            highsLogUser(options.log_options, HighsLogType.kError,
                "%s solver claims optimality, but with num/max/sum %d/%g/%g " ..
                "semi-variable infeasibilities: consider solving with " ..
                "smaller mip_feasibility_tolerance\n",
                solver_type, info.num_semi_infeasibilities, info.max_semi_infeasibility,
                info.sum_semi_infeasibilities)
            model_status = HighsModelStatus.kSolveError
            highsLogUser(options.log_options, HighsLogType.kError, "Setting model status to %s\n",
                need("utilModelStatusToString")(model_status))
            return HighsStatus.kError, model_status
        end
        return HighsStatus.kOk, model_status
    end
    model_status = HighsModelStatus.kSolveError
    local ss = highsFormatToString("%s solver claims optimality, but with num/max/sum " .. "primal(%d/%g/%g)",
        solver_type, info.num_primal_infeasibilities, info.max_primal_infeasibility, info.sum_primal_infeasibilities)
    if info.num_dual_infeasibilities > 0 then
        ss = ss .. highsFormatToString("and dual(%d/%g/%g)", info.num_dual_infeasibilities,
            info.max_dual_infeasibility, info.sum_dual_infeasibilities)
    end
    ss = ss .. " infeasibilities\n"
    local report_string = ss
    highsLogUser(options.log_options, HighsLogType.kError, "%s", report_string)
    highsLogUser(options.log_options, HighsLogType.kError, "Setting model status to %s\n",
        need("utilModelStatusToString")(model_status))
    return HighsStatus.kError, model_status
end

function H.solveMip(solver_object, message)
    local lp = solver_object.lp_
    local solution = solver_object.solution_
    local saved_objective_and_solution = solver_object.saved_objective_and_solution_
    local info = solver_object.highs_info_
    local callback = solver_object.callback_
    local options = solver_object.options_
    local profiling = solver_object.profiling_
    -- HighsModelStatus& model_status = solver_object.model_status_: written to the solver object

    -- Run the MIP solver
    local log_dev_level = options.log_dev_level
    -- Check that the model isn't row-wise
    local has_semi_variables = lp:hasSemiVariables()
    local use_lp
    if has_semi_variables then
        -- Replace any semi-variables by a continuous/integer variable and
        -- a (temporary) binary. Any initial solution must accommodate this.
        use_lp = H.withoutSemiVariables(lp, solution, options.primal_feasibility_tolerance)
    end
    local mip = has_semi_variables and use_lp or lp
    local HighsMipSolver = H.HighsMipSolver
    if not HighsMipSolver then H.notPorted("HighsMipSolver") end
    local solver = HighsMipSolver.new(callback, options, mip, solution)
    solver:setProfiling(profiling)
    if profiling then profiling:start(H.kSubSolverMip) end
    solver:run()
    if profiling then profiling:stop(H.kSubSolverMip) end
    options.log_dev_level = log_dev_level
    -- Set the return_status, model status and, for completeness, scaled
    -- model status
    local return_status = need("highsStatusFromHighsModelStatus")(solver.modelstatus_)
    solver_object.model_status_ = solver.modelstatus_
    -- Extract the solution
    if solver.solution_objective_ ~= kHighsInf then
        -- There is a primal solution
        --
        -- If the original model has semi-variables, its solution is
        -- (still) given by the first lp.num_col_ entries of the
        -- solution from the MIP solver
        --
        -- #2547 This resize is unnecessary
        vecSet(solution.col_value, solver.solution_)
        -- saved_objective_and_solution = solver.saved_objective_and_solution_
        local from = solver.saved_objective_and_solution_
        for index = 0, from.n - 1 do
            local objective_solution = H.HighsObjectiveSolution.new()
            objective_solution.objective = from[index].objective
            objective_solution.col_value = vecCopy(from[index].col_value)
            saved_objective_and_solution[index] = objective_solution
        end
        saved_objective_and_solution.n = from.n
        lp.a_matrix_:productQuad(solution.row_value, solution.col_value)
        solution.value_valid = true
    else
        -- There is no primal solution: should be so by default
    end
    -- Check that no modified upper bounds for semi-variables are active
    if solution.value_valid and H.activeModifiedUpperBounds(options, lp, solution.col_value) then
        solution.value_valid = false
        solver_object.model_status_ = HighsModelStatus.kSolveError
        return_status = HighsStatus.kError
    end
    -- There is no dual solution: should be so by default
    local basis = H.HighsBasis.new()
    -- Get the objective and any KKT failures
    info.objective_function_value = solver.solution_objective_
    -- Remember to judge primal feasibility according to
    -- mip_feasibility_tolerance, so take a copy of the original
    -- value...
    local primal_feasibility_tolerance = options:getMipPrimalFeasibilityTolerance()
    options.primal_feasibility_tolerance = primal_feasibility_tolerance
    -- NB getKktFailures sets the primal and dual solution status
    need("getLpKktFailures")(options, lp, solution, basis, info)
    -- Recover the primal feasibility tolerance
    options.primal_feasibility_tolerance = primal_feasibility_tolerance
    -- Set the MIP-specific values of info
    info.mip_node_count = solver.node_count_
    info.mip_dual_bound = solver.dual_bound_
    info.mip_gap = solver.gap_
    info.primal_dual_integral = solver.primal_dual_integral_
    -- Get the number of LP iterations, avoiding overflow if the int64_t
    -- value is too large
    local mip_total_lp_iterations = solver.total_lp_iterations_
    info.simplex_iteration_count = mip_total_lp_iterations > kHighsIInf and -1 or mip_total_lp_iterations
    info.valid = true
    if solver_object.model_status_ == HighsModelStatus.kOptimal then
        return_status, solver_object.model_status_ = H.checkOptimality("MIP", options, info,
            solver_object.model_status_)
    end
    -- Overwrite max infeasibility to include integrality if there is a solution
    if solver.solution_objective_ ~= kHighsInf then
        -- (HiGHS reports, to the development log, a mis-match between the max bound violation
        -- returned by the MIP solver and the value obtained from the solution)
        info.max_integrality_violation = solver.integrality_violation_
        if info.max_integrality_violation > options.mip_feasibility_tolerance then
            info.primal_solution_status = H.kSolutionStatusInfeasible
        end
    end
    return return_status
end
