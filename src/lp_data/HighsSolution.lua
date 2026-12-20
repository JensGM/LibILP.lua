-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsSolution.cpp and HighsSolution.h, HiGHS 1.16.0. MIT licence.
--
-- Also holds, as HighsSolution.cpp does, the methods of HighsSolution,
-- HighsBasis and HighsObjectiveSolution (the structs are declared in
-- lp_data/HStruct.lua), and the structs HighsError and HighsPrimalDualErrors.
--
-- Calling conventions of this file (a C++ reference to a scalar is returned,
-- after the declared return value and in the order of the parameters; structs
-- and vectors are changed in place):
--
--   getKktFailures(options, model, solution, basis, highs_info [, primal_dual_errors [, get_residuals]])
--   getKktFailures(options, is_qp, lp, gradient, solution, highs_info [, get_residuals])
--       the two overloads are told apart by their second argument (a HighsModel or a boolean)
--   primal_infeasibility, dual_infeasibility, semi_infeasibility, at_status, mid_status =
--       getVariableKktFailures(primal_feasibility_tolerance, dual_feasibility_tolerance,
--                              mip_feasibility_tolerance, lower, upper, value, dual, integrality [, index])
--   model_status = lpNoBasisKktCheck(model_status, info, lp, solution, options, message)
--   model_status = lpKktCheck(model_status, info, lp, solution, basis, options, message)
--   effective_costs = getEffectiveCosts(lp, options)                         (a new vector)
--   ok, num_complementarity_violations, max_complementarity_violation =
--       getComplementarityViolations(lp, solution, optimality_tolerance)
--   ok, dual_objective_value = computeDualObjectiveValue(model, solution)
--   ok, dual_objective_value = computeDualObjectiveValue(gradient, lp, solution)    gradient a vector or nil
--   resetModelStatusAndHighsInfo(solver_object)
--   model_status = resetModelStatusAndHighsInfo(model_status, highs_info)
--   assessUserColValues(lp, options, num_entries, index, value [, perform_feasibility_check])   index may be nil
--   solution:copy(), solution:assign(other), basis:copy(), basis:assign(other)
--       the copy constructor and the copy assignment of HighsSolution and HighsBasis
--
-- std::vector<char> constraint_type is a vector of one-character strings.
-- print() of HighsError, HighsSolution and HighsBasis writes to H.stdout.
--
-- Read from other packages when called, not when loaded:
--   IpxSolution (ipm/IpxSolution.h, package 11): any table with its fields (num_col, num_row,
--       ipx_col_value, ipx_row_value, ipx_col_dual, ipx_row_dual, ipx_col_status, ipx_row_status)
--   HighsLpSolverObject (lp_data/HighsLpSolverObject.h, the second half of package 5): any table with
--       lp_, basis_, options_, ekk_instance_, model_status_ and highs_info_
--   HEkk (package 4), as solver_object.ekk_instance_: its lp_, status_.has_basis, moveLp(solver_object),
--       setBasis(basis) and initialiseSimplexLpBasisAndFactor(only_from_known_basis)
--   H.HFactor (package 3) with setupGeneral, build and row_with_no_pivot, and its constants
--       H.kDefaultPivotThreshold and H.kDefaultPivotTolerance, by accommodateAlienBasis
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsVarType = H.HighsVarType
local HighsBasisStatus = H.HighsBasisStatus
local HighsModelStatus = H.HighsModelStatus
local HighsCDouble = H.HighsCDouble
local ObjSense = H.ObjSense
local HighsSolution = H.HighsSolution
local HighsBasis = H.HighsBasis
local HighsObjectiveSolution = H.HighsObjectiveSolution
local kHighsInf = H.kHighsInf
local kHighsUndefined = H.kHighsUndefined
local kDefaultKktTolerance = H.kDefaultKktTolerance
local interpretCallStatus = H.interpretCallStatus
local highs_isInfinity = H.highs_isInfinity
local vec, vecNew, vecResize, vecAssign, vecPush, vecClear, vecCopy = H.vec, H.vecNew, H.vecResize, H.vecAssign,
    H.vecPush, H.vecClear, H.vecCopy
local math_abs, math_min = math.abs, math.min
local stdmax, stdmin = H.stdmax, H.stdmin
local type, setmetatable, string_format = type, setmetatable, string.format

-- const uint8_t kHighsSolutionLo = -1 (so 255), kHighsSolutionNo = 0, kHighsSolutionUp = 1
H.kHighsSolutionLo = 255
H.kHighsSolutionNo = 0
H.kHighsSolutionUp = 1
local kHighsSolutionLo, kHighsSolutionNo, kHighsSolutionUp = H.kHighsSolutionLo, H.kHighsSolutionNo,
    H.kHighsSolutionUp

local HighsError = {}
HighsError.__index = HighsError
H.HighsError = HighsError

function HighsError.new()
    return setmetatable({ absolute_value = 0, absolute_index = 0, relative_value = 0, relative_index = 0 }, HighsError)
end

local HighsPrimalDualErrors = {}
HighsPrimalDualErrors.__index = HighsPrimalDualErrors
H.HighsPrimalDualErrors = HighsPrimalDualErrors

function HighsPrimalDualErrors.new()
    return setmetatable({
        num_nonzero_basic_duals = 0,
        max_nonzero_basic_dual = 0,
        sum_nonzero_basic_duals = 0,
        num_off_bound_nonbasic = 0,
        max_off_bound_nonbasic = 0,
        sum_off_bound_nonbasic = 0,
        glpsol_num_primal_residual_errors = 0,
        glpsol_num_dual_residual_errors = 0,
        glpsol_max_primal_residual = HighsError.new(),
        glpsol_max_primal_infeasibility = HighsError.new(),
        glpsol_max_dual_residual = HighsError.new(),
        glpsol_max_dual_infeasibility = HighsError.new(),
    }, HighsPrimalDualErrors)
end

-- getKktFailures determines at least the KKT data in HighsInfo, and
-- possibly data in HighsPrimalDualErrors for solution logging when
-- solving LPs.
--
-- Need both a generic entry point and generic method to perform KKT
-- checking. The former is because we want to just pass a HighsModel
-- instance, its solution and basis, and the latter is to avoid code
-- duplication. Between the minimal entry point and the inner method,
-- there are specific entry points for LP and QP - because a
-- HighsModel may not exist at the calling point when solving an
-- LP/MIP - and because the basis is only used when computing
-- HighsPrimalDualErrors for LPs
--
-- Generic entry point is getKktFailures, noting that there are
-- default values of nullptr for primal_dual_errors and false for
-- get_residuals, since their calculation is not always needed
--
local getKktFailuresInner

function H.getKktFailures(options, model, solution, basis, highs_info, primal_dual_errors, get_residuals)
    if type(model) == "boolean" then
        -- (options, is_qp, lp, gradient, solution, highs_info, get_residuals)
        return getKktFailuresInner(options, model, solution, basis, highs_info, primal_dual_errors, get_residuals)
    end
    if model:isQp() then
        H.getQpKktFailures(options, model, solution, highs_info)
    else
        H.getLpKktFailures(options, model.lp_, solution, basis, highs_info, primal_dual_errors, get_residuals)
    end
end

-- Entry point for QPs
function H.getQpKktFailures(options, model, solution, highs_info)
    local gradient = vec()
    model:objectiveGradient(solution.col_value, gradient)
    local lp = model.lp_
    getKktFailuresInner(options, model:isQp(), lp, gradient, solution, highs_info)
end

-- Entry point for LPs
function H.getLpKktFailures(options, lp, solution, basis, highs_info, primal_dual_errors, get_residuals)
    getKktFailuresInner(options, false, lp, lp.col_cost_, solution, highs_info, get_residuals)
    if primal_dual_errors ~= nil then
        H.getPrimalDualBasisErrors(options, lp, solution, basis, primal_dual_errors)
        H.getPrimalDualGlpsolErrors(options, lp, lp.col_cost_, solution, primal_dual_errors)
    end
end

-- Inner method
--
-- (the values computed are fields of highs_info, which the original names
-- through references: num_primal_infeasibility is
-- highs_info.num_primal_infeasibilities, and so on)
getKktFailuresInner = function(options, is_qp, lp, gradient, solution, highs_info, get_residuals)
    if get_residuals == nil then get_residuals = false end
    local primal_feasibility_tolerance = options.primal_feasibility_tolerance
    local dual_feasibility_tolerance = options.dual_feasibility_tolerance
    local mip_feasibility_tolerance = options.mip_feasibility_tolerance
    local primal_residual_tolerance = options.primal_residual_tolerance
    local dual_residual_tolerance = options.dual_residual_tolerance
    local optimality_tolerance = options.optimality_tolerance
    if options.kkt_tolerance ~= kDefaultKktTolerance then
        primal_feasibility_tolerance = options.kkt_tolerance
        dual_feasibility_tolerance = options.kkt_tolerance
        primal_residual_tolerance = options.kkt_tolerance
        dual_residual_tolerance = options.kkt_tolerance
        optimality_tolerance = options.kkt_tolerance
    end

    local have_primal_solution = solution.value_valid
    local have_dual_solution = solution.dual_valid
    local have_integrality = (lp.integrality_.n ~= 0)

    -- Primal/dual solution status on entry can be feasible or
    -- infeasible, because it refers to the previous problem solved, so
    -- can't check whether something meaningful is being changed

    highs_info.primal_solution_status = H.kSolutionStatusNone
    highs_info.dual_solution_status = H.kSolutionStatusNone

    -- Check that there is no dual solution if there's no primal solution

    -- Invalidate all the KKT measures
    highs_info:invalidateKkt()

    local effective_costs = H.getEffectiveCosts(lp, options)

    if have_primal_solution then
        -- There's a primal solution, so check its size and initialise the
        -- infeasibility counts
        highs_info.num_primal_infeasibilities = 0
        highs_info.max_primal_infeasibility = 0
        highs_info.sum_primal_infeasibilities = 0
        highs_info.num_semi_infeasibilities = 0
        highs_info.max_semi_infeasibility = 0
        highs_info.sum_semi_infeasibilities = 0
        highs_info.num_relative_primal_infeasibilities = 0
        highs_info.max_relative_primal_infeasibility = 0
        if get_residuals then
            highs_info.num_primal_residual_errors = 0
            highs_info.max_primal_residual_error = 0
            highs_info.num_relative_primal_residual_errors = 0
            highs_info.max_relative_primal_residual_error = 0
        end
    end
    if have_dual_solution then
        -- There's a dual solution, so check its size and initialise the
        -- infeasibility counts
        highs_info.num_dual_infeasibilities = 0
        highs_info.max_dual_infeasibility = 0
        highs_info.sum_dual_infeasibilities = 0
        highs_info.num_relative_dual_infeasibilities = 0
        highs_info.max_relative_dual_infeasibility = 0
        if get_residuals then
            highs_info.num_dual_residual_errors = 0
            highs_info.max_dual_residual_error = 0
            highs_info.num_relative_dual_residual_errors = 0
            highs_info.max_relative_dual_residual_error = 0
        end
    end
    -- Without a primal solution, nothing can be done!
    if not have_primal_solution then return end

    -- Possibly compute Ax and A^Ty (to form A^Ty-c) as residual check
    -- for solution.row_value and -solution.col_dual
    local primal_activity = vec()
    local dual_activity = vec()
    if get_residuals then lp.a_matrix_:productQuad(primal_activity, solution.col_value) end
    if get_residuals and have_dual_solution then
        lp.a_matrix_:productTransposeQuad(dual_activity, solution.row_dual)
    end

    local max_col_primal_infeasibility = 0
    local max_col_dual_infeasibility = 0
    local max_relative_col_primal_infeasibility = 0
    local max_relative_col_dual_infeasibility = 0
    local primal_infeasibility
    local dual_infeasibility
    local semi_infeasibility
    local cost = 0.0
    local effective_cost = 0.0
    local lower
    local upper
    local value
    local dual = 0
    local at_status
    local mid_status
    local integrality = HighsVarType.kContinuous

    -- Compute the infinity norm of all near-active column and row
    -- bounds, since they contribute to the magnitude of the row values,
    -- and dividing their residual error by the norm gives a relative
    -- residual error: don't consider large inactive bounds, since they
    -- don't affect the model
    --
    -- In IPM without crossover, the columns and rows with values close
    -- to their bounds are marginal in driving the algorithm so, by
    -- computing the norm as we do, we capture the active bounds of all
    -- these variables.
    --
    -- In PDLP, only the constraint bounds contribute to the norm, but
    -- do the variable bounds not (also) drive the algorithm
    --
    -- In simplex the values of the nonbasic variables would be used,
    -- since they determine the RHS of the system solved for the values
    -- of the basic variables values. That said, by computing the norm
    -- as we do, we capture the active bounds of all the nonbasic variables
    highs_info.active_bound_norm = 0.0

    -- Compute the infinity norm of all near-active column duals, since
    -- they contribute to the magnitude of the row values, and dividing
    -- their residual error by the norm gives a relative residual error:
    -- don't consider large inactive bounds, since they don't affect the
    -- model
    highs_info.active_cost_norm = 0.0

    -- Pass twice through this loop, once to determine the bound and
    -- cost norms, and once to use them to assess relative
    -- infeasibilities and residual errors
    for pass = 0, 1 do
        for iVar = 0, lp.num_col_ + lp.num_row_ - 1 do
            if iVar % 128 == 127 then H.tick() end -- (the port's yield point)
            local is_col = iVar < lp.num_col_
            if is_col then
                local iCol = iVar
                cost = gradient[iCol]
                effective_cost = effective_costs[iCol]
                lower = lp.col_lower_[iCol]
                upper = lp.col_upper_[iCol]
                value = solution.col_value[iCol]
                if have_dual_solution then dual = solution.col_dual[iCol] end
                if have_integrality then integrality = lp.integrality_[iCol] end
                if pass == 0 then
                    if dual * dual < dual_feasibility_tolerance then
                        -- Dual close to zero
                        highs_info.active_cost_norm = stdmax(math_abs(effective_cost), highs_info.active_cost_norm)
                    end
                    if get_residuals and have_dual_solution then
                        -- Subtract off the gradient value
                        local q_dual_activity = HighsCDouble.new(dual_activity[iCol])
                        q_dual_activity:sub(gradient[iCol])
                        dual_activity[iCol] = q_dual_activity:double()
                    end
                end
            else
                local iRow = iVar - lp.num_col_
                lower = lp.row_lower_[iRow]
                upper = lp.row_upper_[iRow]
                value = solution.row_value[iRow]
                if have_dual_solution then dual = solution.row_dual[iRow] end
                integrality = HighsVarType.kContinuous
            end
            -- Flip dual according to lp.sense_
            dual = dual * lp.sense_
            -- Get the primal and dual infeasibility for this variable, and
            --
            -- at_status: Indicates whether the variable is close to its
            -- lower bound, upper bound or not at all. Use this as a proxy
            -- for being non-basic, so the active bound contributes to
            -- active_bound_norm for calculating relative primal measures.
            --
            -- mid_status: Indicates whether a variable with meaningful
            -- bound interval length is below the midpoint of its bound
            -- interval, or above the midpoint. The midpoint is infinite for
            -- one-sided variables. For free variables, fixed variables, or
            -- variables with small positive bound interval lengths,
            -- mid_status is returned as kHighsSolutionNo.
            primal_infeasibility, dual_infeasibility, semi_infeasibility, at_status, mid_status =
                H.getVariableKktFailures(primal_feasibility_tolerance, dual_feasibility_tolerance,
                    mip_feasibility_tolerance, lower, upper, value, dual, integrality)
            if pass == 0 then
                -- If the primal value is close to a bound then include the bound
                -- in the active bound norm
                if at_status == kHighsSolutionLo then
                    highs_info.active_bound_norm = stdmax(math_abs(lower), highs_info.active_bound_norm)
                elseif at_status == kHighsSolutionUp then
                    highs_info.active_bound_norm = stdmax(math_abs(upper), highs_info.active_bound_norm)
                end
            else
                if primal_infeasibility > 0 then
                    -- Accumulate primal infeasibilities
                    if primal_infeasibility > primal_feasibility_tolerance then
                        highs_info.num_primal_infeasibilities = highs_info.num_primal_infeasibilities + 1
                    end
                    if highs_info.max_primal_infeasibility < primal_infeasibility then
                        highs_info.max_primal_infeasibility = primal_infeasibility
                    end
                    highs_info.sum_primal_infeasibilities = highs_info.sum_primal_infeasibilities + primal_infeasibility
                    -- Determine the denominator for the relative primal
                    -- infeasibility
                    local relative_bound_measure = highs_info.active_bound_norm
                    if at_status == kHighsSolutionNo then
                        -- Primal value is infeasible, but not close to a bound:
                        -- unusual, but possible if absolute primal infeasibilities
                        -- are not small. Bound has not been included in
                        -- active_bound_norm, but should be used for local
                        -- relative infeasibility
                        if mid_status == kHighsSolutionNo or mid_status == kHighsSolutionLo then
                            -- Bound interval is short, or variable is below the
                            -- midpoint (which is only possible if lower is finite)
                            relative_bound_measure = stdmax(math_abs(lower), relative_bound_measure)
                        else
                            -- Variable is above the midpoint of the bound interval
                            -- (which is only possible if upper is finite)
                            relative_bound_measure = stdmax(math_abs(upper), relative_bound_measure)
                        end
                    end
                    local relative_primal_infeasibility = primal_infeasibility / (1.0 + relative_bound_measure)
                    if relative_primal_infeasibility > primal_feasibility_tolerance then
                        highs_info.num_relative_primal_infeasibilities =
                            highs_info.num_relative_primal_infeasibilities + 1
                    end
                    if highs_info.max_relative_primal_infeasibility < relative_primal_infeasibility then
                        highs_info.max_relative_primal_infeasibility = relative_primal_infeasibility
                    end
                end
                if semi_infeasibility > 0 then
                    -- Accumulate semi infeasibilities
                    highs_info.num_semi_infeasibilities = highs_info.num_semi_infeasibilities + 1
                    if highs_info.max_semi_infeasibility < semi_infeasibility then
                        highs_info.max_semi_infeasibility = semi_infeasibility
                    end
                    highs_info.sum_semi_infeasibilities = highs_info.sum_semi_infeasibilities + semi_infeasibility
                end
                if have_dual_solution then
                    if dual_infeasibility > 0 then
                        -- Accumulate dual infeasibilities
                        if dual_infeasibility > dual_feasibility_tolerance then
                            highs_info.num_dual_infeasibilities = highs_info.num_dual_infeasibilities + 1
                        end
                        if highs_info.max_dual_infeasibility < dual_infeasibility then
                            highs_info.max_dual_infeasibility = dual_infeasibility
                        end
                        highs_info.sum_dual_infeasibilities = highs_info.sum_dual_infeasibilities + dual_infeasibility
                        -- Determine the denominator for the relative dual
                        -- infeasibility
                        local relative_cost_measure = highs_info.active_cost_norm
                        if is_col and cost ~= 0 and dual * dual >= dual_feasibility_tolerance then
                            -- Dual value is infeasible, but not close to zero:
                            -- unusual, but possible if absolute dual infeasibilities
                            -- are not small. Hence the cost has not been included in
                            -- active_cost_norm, but should be used for local relative
                            -- infeasibility.
                            --
                            -- updateRelativeMeasure(cost, relative_cost_measure);
                            relative_cost_measure = stdmax(math_abs(effective_cost), relative_cost_measure)
                        end
                        local relative_dual_infeasibility = dual_infeasibility / (1.0 + relative_cost_measure)
                        if relative_dual_infeasibility > dual_feasibility_tolerance then
                            highs_info.num_relative_dual_infeasibilities =
                                highs_info.num_relative_dual_infeasibilities + 1
                        end
                        if highs_info.max_relative_dual_infeasibility < relative_dual_infeasibility then
                            highs_info.max_relative_dual_infeasibility = relative_dual_infeasibility
                        end
                    end
                end
                if not is_col and get_residuals then
                    local iRow = iVar - lp.num_col_
                    local primal_residual_error = math_abs(primal_activity[iRow] - solution.row_value[iRow])
                    local relative_primal_residual_error = primal_residual_error / (1.0 + highs_info.active_bound_norm)

                    if primal_residual_error > primal_residual_tolerance then
                        highs_info.num_primal_residual_errors = highs_info.num_primal_residual_errors + 1
                    end
                    if highs_info.max_primal_residual_error < primal_residual_error then
                        highs_info.max_primal_residual_error = primal_residual_error
                    end

                    if relative_primal_residual_error > primal_residual_tolerance then
                        highs_info.num_relative_primal_residual_errors =
                            highs_info.num_relative_primal_residual_errors + 1
                    end
                    if highs_info.max_relative_primal_residual_error < relative_primal_residual_error then
                        highs_info.max_relative_primal_residual_error = relative_primal_residual_error
                    end
                end
                if is_col and get_residuals and have_dual_solution then
                    local iCol = iVar
                    local dual_residual_error = math_abs(dual_activity[iCol] + solution.col_dual[iCol])
                    local relative_dual_residual_error = dual_residual_error / (1.0 + highs_info.active_cost_norm)
                    if dual_residual_error > dual_residual_tolerance then
                        highs_info.num_dual_residual_errors = highs_info.num_dual_residual_errors + 1
                    end
                    if highs_info.max_dual_residual_error < dual_residual_error then
                        highs_info.max_dual_residual_error = dual_residual_error
                    end

                    if relative_dual_residual_error > dual_residual_tolerance then
                        highs_info.num_relative_dual_residual_errors = highs_info.num_relative_dual_residual_errors + 1
                    end
                    if highs_info.max_relative_dual_residual_error < relative_dual_residual_error then
                        highs_info.max_relative_dual_residual_error = relative_dual_residual_error
                    end
                end
            end
            if pass == 1 and iVar == lp.num_col_ - 1 then
                max_col_primal_infeasibility = highs_info.max_primal_infeasibility
                max_col_dual_infeasibility = highs_info.max_dual_infeasibility
                max_relative_col_primal_infeasibility = highs_info.max_relative_primal_infeasibility
                max_relative_col_dual_infeasibility = highs_info.max_relative_dual_infeasibility
                highs_info.max_primal_infeasibility = 0
                highs_info.max_dual_infeasibility = 0
                highs_info.max_relative_primal_infeasibility = 0
                highs_info.max_relative_dual_infeasibility = 0
            end
        end
    end
    local max_row_primal_infeasibility = highs_info.max_primal_infeasibility
    local max_row_dual_infeasibility = highs_info.max_dual_infeasibility
    local max_relative_row_primal_infeasibility = highs_info.max_relative_primal_infeasibility
    local max_relative_row_dual_infeasibility = highs_info.max_relative_dual_infeasibility
    highs_info.max_primal_infeasibility = stdmax(max_col_primal_infeasibility, max_row_primal_infeasibility)
    highs_info.max_dual_infeasibility = stdmax(max_col_dual_infeasibility, max_row_dual_infeasibility)
    highs_info.max_relative_primal_infeasibility = stdmax(max_relative_col_primal_infeasibility,
        max_relative_row_primal_infeasibility)
    highs_info.max_relative_dual_infeasibility = stdmax(max_relative_col_dual_infeasibility,
        max_relative_row_dual_infeasibility)

    if have_dual_solution then
        -- Determine the sum of complementarity violations
        local have_values
        have_values, highs_info.num_complementarity_violations, highs_info.max_complementarity_violation =
            H.getComplementarityViolations(lp, solution, optimality_tolerance)
    end

    if have_dual_solution then
        -- Determine the primal-dual objective error
        --
        -- IPX computes objective_gap = (pobjective-dobjective) / (1.0 +
        -- 0.5*std::fabs(pobjective+dobjective));
        --
        -- PDLP computes dRelObjGap = fabs(dPrimalObj - dDualObj) / (1.0 +
        -- fabs(dPrimalObj) + fabs(dDualObj));
        --
        -- Use the PDLP relative primal-dual objective error
        --
        -- The dual objective for a QP has a -(1/2)x^TQx term, and this
        -- can be computed from the gradient (g = Qx + c) as
        -- -(1/2)(g-c)^Tx = (1/2)(c-g)^Tx, so pass a pointer to the
        -- gradient data if this is necessary
        local gradient_p = is_qp and gradient or nil
        local dual_objective_status, dual_objective_value = H.computeDualObjectiveValue(gradient_p, lp, solution)
        local abs_objective_difference = math_abs(highs_info.objective_function_value - dual_objective_value)
        highs_info.primal_dual_objective_error = abs_objective_difference
        local denominator = 1.0 + math_abs(highs_info.objective_function_value) + math_abs(dual_objective_value)
        highs_info.primal_dual_objective_error = highs_info.primal_dual_objective_error / denominator
    end

    -- Assign primal (and possibly dual) solution status according to
    -- existence of primal and dual feasibilities
    --
    -- For LP this may mean that primal/dual feasibility of the solution
    -- is claimed when there are residual errors, or denied when PDLP or
    -- IPX without crossover are used, since they are deemed feasible
    -- according to relative tolerances. This will be cleaned up in
    -- Highs::callLpKktCheck, when the existence of a basis determines
    -- whether absolute or relative measures are used.
    if highs_info.num_primal_infeasibilities + highs_info.num_semi_infeasibilities ~= 0 then
        highs_info.primal_solution_status = H.kSolutionStatusInfeasible
    else
        highs_info.primal_solution_status = H.kSolutionStatusFeasible
    end
    if have_dual_solution then
        if highs_info.num_dual_infeasibilities ~= 0 then
            highs_info.dual_solution_status = H.kSolutionStatusInfeasible
        else
            highs_info.dual_solution_status = H.kSolutionStatusFeasible
        end
    end
end

-- Gets the KKT failures for a variable.
--
-- Value and dual are used compute the primal and dual infeasibility
-- It's up to the calling method to ignore these if the value or dual
-- are not valid.
--
-- returns primal_infeasibility, dual_infeasibility, semi_infeasibility, at_status, mid_status
function H.getVariableKktFailures(primal_feasibility_tolerance, dual_feasibility_tolerance, mip_feasibility_tolerance,
                                  lower, upper, value, dual, integrality, index)
    -- Return the primal residual (ie infeasibility with zero tolerance)
    -- as the primal infeasibility, ensuring (cf #2653) that it doesn't
    -- exceed the primal feasibility tolerance if the standard primal
    -- infeasibility (ie infeasibility exceeding the tolerance) is zero
    local _, residual = H.infeasibility(lower, value, upper, primal_feasibility_tolerance)
    local primal_infeasibility = residual
    local dual_infeasibility
    local semi_infeasibility = 0
    -- Determine whether this value is close to a bound
    local at_status = kHighsSolutionNo
    local bound_residual = math_abs(lower - value)
    if bound_residual * bound_residual <= primal_feasibility_tolerance then
        -- Close to lower bound
        at_status = kHighsSolutionLo
    else
        -- Not close to lower bound: maybe close to upper bound
        bound_residual = math_abs(value - upper)
        if bound_residual * bound_residual <= primal_feasibility_tolerance then at_status = kHighsSolutionUp end
    end
    -- Look for dual sign errors that exceed the tolerance. For boxed
    -- variables the test is discontinuous at the midpoint, but any
    -- meaningful dual value on a meaningful interval will show up as a
    -- large complementarity error
    local mid_status = kHighsSolutionNo
    if lower < upper then
        local length = upper - lower
        -- Non-fixed variable
        if lower <= -kHighsInf and upper >= kHighsInf then
            -- Free variable
            dual_infeasibility = math_abs(dual)
        elseif length * length > primal_feasibility_tolerance then
            -- Interval length is meaningful
            --
            -- Compute the mid-point of the bound interval. This will be
            -- +infinity for LB variables; -infinity for UB variables;
            -- finite for boxed and fixed variables
            local middle = (lower + upper) * 0.5
            if value < middle then
                -- Below the mid-point, so use lower bound optimality condition:
                -- feasibility is dual >= -tolerance
                mid_status = kHighsSolutionLo
                dual_infeasibility = stdmax(-dual, 0.)
            else
                -- Below the mid-point, so use upper bound optimality condition:
                -- feasibility is dual <= tolerance
                mid_status = kHighsSolutionUp
                dual_infeasibility = stdmax(dual, 0.)
            end
        else
            -- Interval length is less than
            -- sqrt(primal_feasibility_tolerance) so dual infeasibility is
            -- hard to define
            dual_infeasibility = 0
        end
    else
        -- Fixed variable
        dual_infeasibility = 0
    end
    -- Account for semi-variables
    local semi_variable = integrality == HighsVarType.kSemiContinuous or integrality == HighsVarType.kSemiInteger
    local mid = stdmax(primal_feasibility_tolerance, lower * 0.5)
    if semi_variable then
        primal_infeasibility = 0
        semi_infeasibility = 0
        if value < mid then
            -- Value is less than half way between 0 and lower, so treat its
            -- feasibility relative to 0
            semi_infeasibility = math_abs(value)
            if semi_infeasibility < mip_feasibility_tolerance then semi_infeasibility = 0 end
        else
            if value < lower then
                semi_infeasibility = lower - value
            elseif value > upper then
                semi_infeasibility = value - upper
            end
            if semi_infeasibility < primal_feasibility_tolerance then semi_infeasibility = 0 end
        end
    end
    return primal_infeasibility, dual_infeasibility, semi_infeasibility, at_status, mid_status
end

function H.getEffectiveCosts(lp, options)
    -- Look for free column singletons that allow equations to be added
    -- into the objective and, hence, compute the effective costs of an
    -- LP: handles the case where the objective is min z, with a
    -- constraint z - c^Tx so the "true" costs are c.
    --
    -- Constants to distinguish row status: kFree (row may contain a
    -- free column singleton); >0 (position in "ID" vectors to indicate
    -- that its singleton column is to be added into costs); kUsed (row
    -- contains a free column singleton already added into costs);
    local kUsed = -2
    local kFree = -1
    local effective_costs = vecCopy(lp.col_cost_)
    local col_count = vec()
    local row_id = vecNew(lp.num_row_, kFree)
    local row_of_id = vec()
    local col_of_id = vec()
    local row_mu_of_id = vec()
    local a_matrix_ = lp.a_matrix_
    for iCol = 0, lp.num_col_ - 1 do vecPush(col_count, a_matrix_.start_[iCol + 1] - a_matrix_.start_[iCol]) end
    while true do
        vecClear(col_of_id)
        vecClear(row_of_id)
        vecClear(row_mu_of_id)
        local num_id = 0
        for iCol = 0, lp.num_col_ - 1 do
            local free_column_singleton = col_count[iCol] == 1 and lp.col_lower_[iCol] == -kHighsInf and
                lp.col_upper_[iCol] == kHighsInf and effective_costs[iCol] ~= 0
            if free_column_singleton then
                -- Potential free column singleton - so long as the row is an
                -- equation and has not already been selected for substitution
                -- into the objective
                --
                -- Find the row in the column (which may originally have had
                -- more than one entry)
                local iEl = a_matrix_.start_[iCol]
                local iRow = -1
                while iEl < a_matrix_.start_[iCol + 1] do
                    local this_row = a_matrix_.index_[iEl]
                    if row_id[this_row] == kFree then
                        iRow = this_row
                        break
                    end
                    iEl = iEl + 1
                end
                -- Row must be an equation
                if iRow >= 0 and lp.row_lower_[iRow] == lp.row_upper_[iRow] then
                    -- Found a free column singleton, so can zero its column cost,
                    -- as its effective cost is zero after substitution, so the
                    -- elimination need not be done
                    col_count[iCol] = 0
                    -- Retain the index of the free column singleton, its
                    -- corresponding row, the multiplier for the elimination, and
                    -- row_id[iRow]: this is both a marker to indicate that the row
                    -- cannot be chosen for a subsequent free column singleton, and
                    -- the position in col_of_id/row_of_id/row_mu_of_id so that
                    -- these values can be extracted when passing through the matrix
                    vecPush(col_of_id, iCol)
                    vecPush(row_of_id, iRow)
                    vecPush(row_mu_of_id, effective_costs[iCol] / a_matrix_.value_[iEl])
                    row_id[iRow] = num_id
                    num_id = num_id + 1
                end
            end
        end
        if num_id == 0 then break end
        -- Now pass through the matrix, adding multiples of selected rows
        -- into the objective
        for iCol = 0, lp.num_col_ - 1 do
            if col_count[iCol] ~= 0 then
                for iEl = a_matrix_.start_[iCol], a_matrix_.start_[iCol + 1] - 1 do
                    local id = row_id[a_matrix_.index_[iEl]]
                    if id >= 0 then
                        -- Entry in a row to be added into effective_costs: get the
                        -- multiplier, reduce the column's count and update its
                        -- effective cost
                        local row_mu = row_mu_of_id[id]
                        col_count[iCol] = col_count[iCol] - 1
                        effective_costs[iCol] = effective_costs[iCol] - row_mu * a_matrix_.value_[iEl]
                    end
                end
            end
        end
        -- Update row_id so that these rows cannot be chosen again, and
        -- zero the effective cost for the free column singletons
        for id = 0, num_id - 1 do
            local iCol = col_of_id[id]
            local iRow = row_of_id[id]
            row_id[iRow] = kUsed
            effective_costs[iCol] = 0
        end
    end
    return effective_costs
end

function H.getPrimalDualGlpsolErrors(options, lp, gradient, solution, primal_dual_errors)
    local primal_feasibility_tolerance = options.primal_feasibility_tolerance
    local dual_feasibility_tolerance = options.dual_feasibility_tolerance
    local mip_feasibility_tolerance = options.mip_feasibility_tolerance

    -- (the values computed are fields of primal_dual_errors, which the
    -- original names through references)
    local glpsol_max_primal_residual = primal_dual_errors.glpsol_max_primal_residual
    local glpsol_max_primal_infeasibility = primal_dual_errors.glpsol_max_primal_infeasibility
    local glpsol_max_dual_residual = primal_dual_errors.glpsol_max_dual_residual
    local glpsol_max_dual_infeasibility = primal_dual_errors.glpsol_max_dual_infeasibility

    -- Relative dual infeasibilities are same as absolute
    glpsol_max_primal_infeasibility:invalidate()
    glpsol_max_dual_infeasibility:invalidate()

    local have_primal_solution = solution.value_valid
    local have_dual_solution = solution.dual_valid
    local have_integrality = lp.integrality_.n ~= 0

    -- Check that there is no dual solution if there's no primal solution

    if have_primal_solution then
        -- There's a primal solution, so check its size and initialise the
        -- infeasibility counts
        glpsol_max_primal_infeasibility.absolute_value = 0
        glpsol_max_primal_infeasibility:reset()
        if have_dual_solution then
            -- There's a dual solution, so check its size and initialise the
            -- infeasibility counts
            glpsol_max_dual_infeasibility.absolute_value = 0
            glpsol_max_dual_infeasibility:reset()
        end
    end
    if have_primal_solution then
        primal_dual_errors.glpsol_num_primal_residual_errors = 0
        glpsol_max_primal_residual.absolute_value = 0
        glpsol_max_primal_residual.relative_value = 0
        glpsol_max_primal_residual:reset()
    else
        primal_dual_errors.glpsol_num_primal_residual_errors = H.kHighsIllegalResidualCount
        glpsol_max_primal_residual.absolute_value = H.kHighsIllegalResidualMeasure
        glpsol_max_primal_residual.relative_value = H.kHighsIllegalResidualMeasure
        glpsol_max_primal_residual:invalidate()
    end
    if have_dual_solution then
        primal_dual_errors.glpsol_num_dual_residual_errors = 0
        glpsol_max_dual_residual.absolute_value = 0
        glpsol_max_dual_residual.relative_value = 0
        glpsol_max_dual_residual:reset()
    else
        primal_dual_errors.glpsol_num_dual_residual_errors = H.kHighsIllegalResidualCount
        glpsol_max_dual_residual.absolute_value = H.kHighsIllegalResidualMeasure
        glpsol_max_dual_residual.relative_value = H.kHighsIllegalResidualMeasure
        glpsol_max_dual_residual:invalidate()
    end
    -- Without a primal solution, nothing can be done!
    if not have_primal_solution then return end

    -- Residuals are formed for Glpsol via their positive and negative
    -- terms so that meaningful relative values can be computed
    local primal_positive_sum = vecNew(lp.num_row_, 0)
    local primal_negative_sum = vecNew(lp.num_row_, 0)
    local dual_positive_sum = vec()
    local dual_negative_sum = vec()
    if have_dual_solution then
        vecResize(dual_positive_sum, lp.num_col_)
        vecResize(dual_negative_sum, lp.num_col_)
    end

    local primal_infeasibility
    local relative_primal_infeasibility
    local dual_infeasibility
    local semi_infeasibility
    local lower
    local upper
    local value
    local dual = 0
    local at_status
    local mid_status
    local integrality = HighsVarType.kContinuous
    for iVar = 0, lp.num_col_ + lp.num_row_ - 1 do
        if iVar < lp.num_col_ then
            local iCol = iVar
            lower = lp.col_lower_[iCol]
            upper = lp.col_upper_[iCol]
            value = solution.col_value[iCol]
            if have_dual_solution then dual = solution.col_dual[iCol] end
            if have_integrality then integrality = lp.integrality_[iCol] end
        else
            local iRow = iVar - lp.num_col_
            lower = lp.row_lower_[iRow]
            upper = lp.row_upper_[iRow]
            value = solution.row_value[iRow]
            if have_dual_solution then dual = solution.row_dual[iRow] end
            integrality = HighsVarType.kContinuous
        end
        -- Flip dual according to lp.sense_
        dual = dual * lp.sense_

        primal_infeasibility, dual_infeasibility, semi_infeasibility, at_status, mid_status =
            H.getVariableKktFailures(primal_feasibility_tolerance, dual_feasibility_tolerance,
                mip_feasibility_tolerance, lower, upper, value, dual, integrality)
        primal_infeasibility = stdmax(primal_infeasibility, semi_infeasibility)
        relative_primal_infeasibility = 0
        if mid_status == kHighsSolutionLo then
            relative_primal_infeasibility = primal_infeasibility / (1 + math_abs(lower))
        elseif mid_status == kHighsSolutionUp then
            relative_primal_infeasibility = primal_infeasibility / (1 + math_abs(upper))
        elseif lower > -kHighsInf then
            -- Variable has small bound length
            relative_primal_infeasibility = primal_infeasibility / (1 + math_abs(lower))
        end
        if glpsol_max_primal_infeasibility.absolute_value < primal_infeasibility then
            glpsol_max_primal_infeasibility.absolute_value = primal_infeasibility
            glpsol_max_primal_infeasibility.absolute_index = iVar
        end
        if glpsol_max_primal_infeasibility.relative_value < relative_primal_infeasibility then
            glpsol_max_primal_infeasibility.relative_value = relative_primal_infeasibility
            glpsol_max_primal_infeasibility.relative_index = iVar
        end
        if have_dual_solution then
            -- Accumulate dual infeasibilities
            if glpsol_max_dual_infeasibility.absolute_value < dual_infeasibility then
                glpsol_max_dual_infeasibility.absolute_value = dual_infeasibility
                glpsol_max_dual_infeasibility.absolute_index = iVar
            end
        end
        if iVar < lp.num_col_ then
            local iCol = iVar
            if have_dual_solution then
                if gradient[iCol] > 0 then
                    dual_positive_sum[iCol] = gradient[iCol]
                else
                    dual_negative_sum[iCol] = -gradient[iCol]
                end
            end
            for el = lp.a_matrix_.start_[iCol], lp.a_matrix_.start_[iCol + 1] - 1 do
                local iRow = lp.a_matrix_.index_[el]
                local Avalue = lp.a_matrix_.value_[el]
                local term = value * Avalue
                if term > 0 then
                    primal_positive_sum[iRow] = primal_positive_sum[iRow] + term
                else
                    primal_negative_sum[iRow] = primal_negative_sum[iRow] - term
                end
                -- @FlipRowDual += became -=
                if have_dual_solution then
                    local term = -solution.row_dual[iRow] * Avalue
                    if term > 0 then
                        dual_positive_sum[iCol] = dual_positive_sum[iCol] + term
                    else
                        dual_negative_sum[iCol] = dual_negative_sum[iCol] - term
                    end
                end
            end
        end
    end

    -- Relative dual infeasibilities are same as absolute
    glpsol_max_dual_infeasibility.relative_value = glpsol_max_dual_infeasibility.absolute_value
    glpsol_max_dual_infeasibility.relative_index = glpsol_max_dual_infeasibility.absolute_index
end

function H.getPrimalDualBasisErrors(options, lp, solution, basis, primal_dual_errors)
    local primal_feasibility_tolerance = options.primal_feasibility_tolerance
    local have_primal_solution = solution.value_valid
    local have_dual_solution = solution.dual_valid
    local have_basis = basis.valid

    -- Check that there is no dual solution if there's no primal solution

    -- Check that there is no basis if there's no dual solution

    if have_basis then
        primal_dual_errors.num_nonzero_basic_duals = 0
        primal_dual_errors.max_nonzero_basic_dual = 0
        primal_dual_errors.sum_nonzero_basic_duals = 0

        primal_dual_errors.num_off_bound_nonbasic = 0
        primal_dual_errors.max_off_bound_nonbasic = 0
        primal_dual_errors.sum_off_bound_nonbasic = 0
    else
        primal_dual_errors.num_nonzero_basic_duals = H.kHighsIllegalInfeasibilityCount
        primal_dual_errors.max_nonzero_basic_dual = H.kHighsIllegalInfeasibilityMeasure
        primal_dual_errors.sum_nonzero_basic_duals = H.kHighsIllegalInfeasibilityMeasure

        primal_dual_errors.num_off_bound_nonbasic = H.kHighsIllegalInfeasibilityCount
        primal_dual_errors.max_off_bound_nonbasic = H.kHighsIllegalInfeasibilityMeasure
        primal_dual_errors.sum_off_bound_nonbasic = H.kHighsIllegalInfeasibilityMeasure
    end
    -- Without a primal solution or a basis, nothing can be done!
    if not have_primal_solution or not have_basis then return end

    -- Makes no sense to get primal dual basis failures without a primal
    -- solution, dual solution and basis
    local value_residual
    local lower
    local upper
    local value
    local dual = 0
    local status
    local status_value_ok
    for iVar = 0, lp.num_col_ + lp.num_row_ - 1 do
        if iVar < lp.num_col_ then
            local iCol = iVar
            lower = lp.col_lower_[iCol]
            upper = lp.col_upper_[iCol]
            value = solution.col_value[iCol]
            dual = solution.col_dual[iCol]
            status = basis.col_status[iCol]
        else
            local iRow = iVar - lp.num_col_
            lower = lp.row_lower_[iRow]
            upper = lp.row_upper_[iRow]
            value = solution.row_value[iRow]
            dual = solution.row_dual[iRow]
            status = basis.row_status[iRow]
        end
        value_residual = stdmin(math_abs(lower - value), math_abs(value - upper))
        -- Flip dual according to lp.sense_
        dual = dual * lp.sense_
        status_value_ok = true
        -- Check that kLower and kUpper are consistent with value and
        -- bounds - for debugging QP basis errors
        --
        -- With very large values, accuracy is lost in adding/subtracting
        -- the feasibility tolerance from the bounds, so skip if this may
        -- occur
        if status == HighsBasisStatus.kLower then
            if math_abs(lower) / primal_feasibility_tolerance < 1e-16 then
                status_value_ok = value >= lower - primal_feasibility_tolerance and
                    value <= lower + primal_feasibility_tolerance
            end
        elseif status == HighsBasisStatus.kUpper then
            if math_abs(upper) / primal_feasibility_tolerance < 1e-16 then
                status_value_ok = value >= upper - primal_feasibility_tolerance and
                    value <= upper + primal_feasibility_tolerance
            end
        end
        -- (if not status_value_ok the original logs an error, and asserts in a debug build)
        if status == HighsBasisStatus.kBasic then
            local abs_basic_dual = math_abs(dual)
            if abs_basic_dual > 0 then
                primal_dual_errors.num_nonzero_basic_duals = primal_dual_errors.num_nonzero_basic_duals + 1
                primal_dual_errors.max_nonzero_basic_dual = stdmax(abs_basic_dual,
                    primal_dual_errors.max_nonzero_basic_dual)
                primal_dual_errors.sum_nonzero_basic_duals = primal_dual_errors.sum_nonzero_basic_duals + abs_basic_dual
            end
        else
            local off_bound_nonbasic = value_residual
            if off_bound_nonbasic > 0 then
                primal_dual_errors.num_off_bound_nonbasic = primal_dual_errors.num_off_bound_nonbasic + 1
            end
            primal_dual_errors.max_off_bound_nonbasic = stdmax(off_bound_nonbasic,
                primal_dual_errors.max_off_bound_nonbasic)
            primal_dual_errors.sum_off_bound_nonbasic = primal_dual_errors.sum_off_bound_nonbasic + off_bound_nonbasic
        end
    end
end

-- bool getComplementarityViolations(lp, solution, optimality_tolerance, HighsInt& num_complementarity_violation,
--                                   double& max_complementarity_violation):
-- returns the bool, num_complementarity_violation, max_complementarity_violation
function H.getComplementarityViolations(lp, solution, optimality_tolerance)
    local num_complementarity_violation = H.kHighsIllegalComplementarityCount
    local max_complementarity_violation = H.kHighsIllegalComplementarityViolation
    if not solution.dual_valid then return false, num_complementarity_violation, max_complementarity_violation end

    num_complementarity_violation = 0
    max_complementarity_violation = 0
    local primal_residual = 0
    for iVar = 0, lp.num_col_ + lp.num_row_ - 1 do
        local is_col = iVar < lp.num_col_
        local iRow = iVar - lp.num_col_
        local primal = is_col and solution.col_value[iVar] or solution.row_value[iRow]
        local dual = is_col and solution.col_dual[iVar] or solution.row_dual[iRow]
        local lower = is_col and lp.col_lower_[iVar] or lp.row_lower_[iRow]
        local upper = is_col and lp.col_upper_[iVar] or lp.row_upper_[iRow]
        if lower <= -kHighsInf and upper >= kHighsInf then
            -- Free
            primal_residual = 1
        else
            local mid = (lower + upper) * 0.5
            primal_residual = primal < mid and math_abs(lower - primal) or math_abs(upper - primal)
        end
        local dual_residual = math_abs(dual)
        local complementarity_violation = primal_residual * dual_residual
        if complementarity_violation > optimality_tolerance then
            num_complementarity_violation = num_complementarity_violation + 1
        end
        max_complementarity_violation = stdmax(complementarity_violation, max_complementarity_violation)
    end
    return true, num_complementarity_violation, max_complementarity_violation
end

-- void lpNoBasisKktCheck(HighsModelStatus& model_status, ...): returns model_status
function H.lpNoBasisKktCheck(model_status, info, lp, solution, options, message)
    local basis = HighsBasis.new()
    return H.lpKktCheck(model_status, info, lp, solution, basis, options, message)
end

-- void lpKktCheck(HighsModelStatus& model_status, ...): returns model_status
function H.lpKktCheck(model_status, info, lp, solution, basis, options, message)
    if not solution.value_valid then return model_status end
    local primal_feasibility_tolerance = options.primal_feasibility_tolerance
    local dual_feasibility_tolerance = options.dual_feasibility_tolerance
    local primal_residual_tolerance = options.primal_residual_tolerance
    local dual_residual_tolerance = options.dual_residual_tolerance
    local optimality_tolerance = options.optimality_tolerance
    if options.kkt_tolerance ~= kDefaultKktTolerance then
        primal_feasibility_tolerance = options.kkt_tolerance
        dual_feasibility_tolerance = options.kkt_tolerance
        primal_residual_tolerance = options.kkt_tolerance
        dual_residual_tolerance = options.kkt_tolerance
        optimality_tolerance = options.kkt_tolerance
    end
    info.objective_function_value = lp:objectiveValue(solution.col_value)

    local get_residuals = not basis.valid
    H.getLpKktFailures(options, lp, solution, basis, info, nil, get_residuals)

    if model_status == HighsModelStatus.kOptimal then H.reportKktFailures(lp, options, info, message) end

    -- get_residuals is false when there is a valid basis, since
    -- residual errors are assumed to be small, so
    -- info.num_primal_residual_errors = -1, since they aren't
    -- known. Hence don't consider this in identifying unboundedness
    -- from HighsModelStatus::kUnboundedOrInfeasible
    if model_status == HighsModelStatus.kUnboundedOrInfeasible and info.num_primal_infeasibilities == 0 and
        (not get_residuals or info.num_primal_residual_errors == 0) then
        model_status = HighsModelStatus.kUnbounded
    end

    -- (foundOptimalityError, which the original calls where it finds a
    -- failure, only serves the log)

    local max_primal_tolerance_relative_violation = 0
    local max_dual_tolerance_relative_violation = 0
    local primal_dual_objective_tolerance_relative_violation = 0
    local max_allowed_tolerance_relative_violation = 1e2

    if basis.valid then
        if info.num_primal_infeasibilities > 0 then
            max_primal_tolerance_relative_violation = stdmax(info.max_primal_infeasibility /
                primal_feasibility_tolerance, max_primal_tolerance_relative_violation)
        end
        if info.num_dual_infeasibilities > 0 then
            max_dual_tolerance_relative_violation = stdmax(info.max_dual_infeasibility / dual_feasibility_tolerance,
                max_dual_tolerance_relative_violation)
        end
        -- An optimal basic solution has no complementarity violations
        -- by construction, and can be assumed to have no relative
        -- primal or dual residual errors or meaningful primal dual
        -- objective error
        local have_residual_errors = info.num_primal_residual_errors ~= H.kHighsIllegalResidualCount
        if have_residual_errors then
            max_primal_tolerance_relative_violation = stdmax(info.max_relative_primal_residual_error /
                primal_residual_tolerance, max_primal_tolerance_relative_violation)
            max_dual_tolerance_relative_violation = stdmax(info.max_relative_dual_residual_error /
                dual_residual_tolerance, max_dual_tolerance_relative_violation)
        end
        primal_dual_objective_tolerance_relative_violation = info.primal_dual_objective_error / optimality_tolerance
        -- (unexpected_error_if_optimal, with the dual objective computed
        -- for it, only serves the log and the assertions of a debug build)

        -- Infeasibility of the primal and dual solutions based on number
        -- of primal/dual infeasibilities should have been set in
        -- getKktFailures, but qualify this if the residuals are
        -- meaningful
        if info.num_primal_infeasibilities == 0 then info.primal_solution_status = H.kSolutionStatusFeasible end
        if info.num_dual_infeasibilities == 0 then info.dual_solution_status = H.kSolutionStatusFeasible end
        -- Overrule feasibility if large relative tolerance failures have
        -- occurred - pretty inconceivable since absolute residuals should
        -- be small with a basis
        if max_primal_tolerance_relative_violation > max_allowed_tolerance_relative_violation then
            info.primal_solution_status = H.kSolutionStatusInfeasible
        end
        if max_dual_tolerance_relative_violation > max_allowed_tolerance_relative_violation then
            info.dual_solution_status = H.kSolutionStatusInfeasible
        end
    else
        -- A solution without a basis may have primal or dual residual
        -- errors, and complementarity errors - due to the convergence
        -- being based on relative primal-dual objective error, so test
        -- the latter
        local tolerance_relative_violation = info.max_relative_primal_infeasibility / primal_feasibility_tolerance
        max_primal_tolerance_relative_violation = stdmax(tolerance_relative_violation,
            max_primal_tolerance_relative_violation)
        tolerance_relative_violation = info.max_relative_dual_infeasibility / dual_feasibility_tolerance
        max_dual_tolerance_relative_violation = stdmax(tolerance_relative_violation,
            max_dual_tolerance_relative_violation)
        tolerance_relative_violation = info.max_relative_primal_residual_error / primal_residual_tolerance
        max_primal_tolerance_relative_violation = stdmax(tolerance_relative_violation,
            max_primal_tolerance_relative_violation)
        tolerance_relative_violation = info.max_relative_dual_residual_error / dual_residual_tolerance
        max_dual_tolerance_relative_violation = stdmax(tolerance_relative_violation,
            max_dual_tolerance_relative_violation)
        if info.primal_dual_objective_error > optimality_tolerance then
            primal_dual_objective_tolerance_relative_violation = info.primal_dual_objective_error / optimality_tolerance
        end
        -- Set the primal and dual solution status according to tolerance failure
        if max_primal_tolerance_relative_violation > max_allowed_tolerance_relative_violation then
            info.primal_solution_status = H.kSolutionStatusInfeasible
        else
            info.primal_solution_status = H.kSolutionStatusFeasible
        end
        if max_dual_tolerance_relative_violation > max_allowed_tolerance_relative_violation then
            info.dual_solution_status = H.kSolutionStatusInfeasible
        else
            info.dual_solution_status = H.kSolutionStatusFeasible
        end
    end
    local max_tolerance_relative_violation = primal_dual_objective_tolerance_relative_violation
    max_tolerance_relative_violation = stdmax(max_primal_tolerance_relative_violation,
        max_tolerance_relative_violation)
    max_tolerance_relative_violation = stdmax(max_dual_tolerance_relative_violation, max_tolerance_relative_violation)
    --
    -- Now see whether optimality is compromised or permitted given the tolerance
    -- failures
    if model_status == HighsModelStatus.kOptimal then
        if max_tolerance_relative_violation > max_allowed_tolerance_relative_violation then
            model_status = HighsModelStatus.kUnknown
        end
    elseif model_status == HighsModelStatus.kUnknown and
        max_tolerance_relative_violation <= max_allowed_tolerance_relative_violation then
        model_status = HighsModelStatus.kOptimal
    end
    return model_status
end

-- bool computeDualObjectiveValue(const HighsModel& model, const HighsSolution& solution,
--                                double& dual_objective_value);
-- bool computeDualObjectiveValue(const double* gradient, const HighsLp& lp, const HighsSolution& solution,
--                                double& dual_objective_value);
-- return the bool and dual_objective_value
function H.computeDualObjectiveValue(gradient, lp, solution)
    if solution == nil then
        local model
        model, solution = gradient, lp
        lp = model.lp_
        if not model:isQp() then return H.computeDualObjectiveValue(nil, lp, solution) end
        -- Model is QP, so compute gradient Qx + c so generic
        -- computeDualObjectiveValue can be used
        gradient = vec()
        model:objectiveGradient(solution.col_value, gradient)
        return H.computeDualObjectiveValue(gradient, lp, solution)
    end
    local dual_objective_value = 0
    if not solution.dual_valid then return false, dual_objective_value end
    -- #2184 Make sure that the solution corresponds to this LP
    local extended_dual_objective_value = HighsCDouble.new(lp.offset_)
    if gradient then
        -- The dual objective for a QP has a -(1/2)x^TQx term, and this
        -- can be computed from the gradient (g = Qx + c) as
        -- -(1/2)(g-c)^Tx = (1/2)(c-g)^Tx, a pointer to the gradient data
        -- is passed if this is necessary
        local extended_quad_value = HighsCDouble.new(0)
        for iCol = 0, lp.num_col_ - 1 do
            local extended_coefficient = HighsCDouble.new(lp.col_cost_[iCol])
            extended_coefficient:sub(HighsCDouble.new(gradient[iCol]))
            extended_coefficient:mul(solution.col_value[iCol])
            extended_quad_value:add(extended_coefficient)
        end
        -- extended_dual_objective_value += 0.5 * extended_quad_value;
        extended_quad_value:mul(0.5)
        extended_dual_objective_value:add(extended_quad_value)
    end
    local bound = 0
    local term = HighsCDouble.new(0)
    for iVar = 0, lp.num_col_ + lp.num_row_ - 1 do
        local is_col = iVar < lp.num_col_
        local iRow = iVar - lp.num_col_
        local primal = is_col and solution.col_value[iVar] or solution.row_value[iRow]
        local dual = is_col and solution.col_dual[iVar] or solution.row_dual[iRow]
        local lower = is_col and lp.col_lower_[iVar] or lp.row_lower_[iRow]
        local upper = is_col and lp.col_upper_[iVar] or lp.row_upper_[iRow]
        if lower <= -kHighsInf and upper >= kHighsInf then
            -- Free
            bound = 1
        else
            local mid = (lower + upper) * 0.5
            bound = primal < mid and lower or upper
        end
        -- extended_dual_objective_value += HighsCDouble(bound) * dual;
        term.hi, term.lo = bound, 0.0
        term:mul(dual)
        extended_dual_objective_value:add(term)
    end
    dual_objective_value = extended_dual_objective_value:double()
    return true, dual_objective_value
end

function HighsError:print(message)
    H.stdout:write(string_format("\n%s\nAbsolute value = %11.4g; index = %9d\nRelative value = %11.4g; index = %9d\n",
        message, self.absolute_value, self.absolute_index, self.relative_value, self.relative_index))
end

function HighsError:reset()
    self.absolute_value = 0
    self.absolute_index = 0
    self.relative_value = 0
    self.relative_index = 0
end

function HighsError:invalidate()
    self.absolute_value = H.kHighsIllegalErrorValue
    self.absolute_index = H.kHighsIllegalErrorIndex
    self.relative_value = H.kHighsIllegalErrorValue
    self.relative_index = H.kHighsIllegalErrorIndex
end

function H.computeObjectiveValue(lp, solution)
    local objective_value = 0
    for iCol = 0, lp.num_col_ - 1 do
        objective_value = objective_value + lp.col_cost_[iCol] * solution.col_value[iCol]
    end
    objective_value = objective_value + lp.offset_
    return objective_value
end

-- Refine any HighsBasisStatus::kNonbasic settings according to the LP
-- and any solution values
function H.refineBasis(lp, solution, basis)
    local have_highs_solution = solution.value_valid

    local num_col = lp.num_col_
    local num_row = lp.num_row_
    for iCol = 0, num_col - 1 do
        if basis.col_status[iCol] == HighsBasisStatus.kNonbasic then
            local lower = lp.col_lower_[iCol]
            local upper = lp.col_upper_[iCol]
            local status = HighsBasisStatus.kNonbasic
            if lower == upper then
                status = HighsBasisStatus.kLower
            elseif not highs_isInfinity(-lower) then
                if not highs_isInfinity(upper) then
                    if have_highs_solution then
                        if solution.col_value[iCol] < 0.5 * (lower + upper) then
                            status = HighsBasisStatus.kLower
                        else
                            status = HighsBasisStatus.kUpper
                        end
                    else
                        if math_abs(lower) < math_abs(upper) then
                            status = HighsBasisStatus.kLower
                        else
                            status = HighsBasisStatus.kUpper
                        end
                    end
                else
                    status = HighsBasisStatus.kLower
                end
            elseif not highs_isInfinity(upper) then
                status = HighsBasisStatus.kUpper
            else
                status = HighsBasisStatus.kZero
            end
            basis.col_status[iCol] = status
        end
    end

    for iRow = 0, num_row - 1 do
        if basis.row_status[iRow] == HighsBasisStatus.kNonbasic then
            local lower = lp.row_lower_[iRow]
            local upper = lp.row_upper_[iRow]
            local status = HighsBasisStatus.kNonbasic
            if lower == upper then
                status = HighsBasisStatus.kLower
            elseif not highs_isInfinity(-lower) then
                if not highs_isInfinity(upper) then
                    if have_highs_solution then
                        if solution.row_value[iRow] < 0.5 * (lower + upper) then
                            status = HighsBasisStatus.kLower
                        else
                            status = HighsBasisStatus.kUpper
                        end
                    else
                        if math_abs(lower) < math_abs(upper) then
                            status = HighsBasisStatus.kLower
                        else
                            status = HighsBasisStatus.kUpper
                        end
                    end
                else
                    status = HighsBasisStatus.kLower
                end
            elseif not highs_isInfinity(upper) then
                status = HighsBasisStatus.kUpper
            else
                status = HighsBasisStatus.kZero
            end
            basis.row_status[iRow] = status
        end
    end
end

function H.ipxSolutionToHighsSolution(options, lp, rhs, constraint_type, ipx_num_col, ipx_num_row, ipx_x,
                                      ipx_slack_vars, ipx_y, ipx_zl, ipx_zu, highs_solution)
    -- Resize the HighsSolution
    vecResize(highs_solution.col_value, lp.num_col_)
    vecResize(highs_solution.row_value, lp.num_row_)
    vecResize(highs_solution.col_dual, lp.num_col_)
    vecResize(highs_solution.row_dual, lp.num_row_)

    local ipx_col_value = ipx_x
    local ipx_row_value = ipx_slack_vars

    -- Row activities are needed to set activity values of free rows -
    -- which are ignored by IPX
    local row_activity = vec()
    local get_row_activities = ipx_num_row < lp.num_row_
    if get_row_activities then vecAssign(row_activity, lp.num_row_, 0) end
    local ipx_slack = lp.num_col_
    for iCol = 0, lp.num_col_ - 1 do
        local value = ipx_col_value[iCol]
        if get_row_activities then
            -- Accumulate row activities to assign value to free rows
            for el = lp.a_matrix_.start_[iCol], lp.a_matrix_.start_[iCol + 1] - 1 do
                local row = lp.a_matrix_.index_[el]
                row_activity[row] = row_activity[row] + value * lp.a_matrix_.value_[el]
            end
        end
        local dual = ipx_zl[iCol] - ipx_zu[iCol]
        highs_solution.col_value[iCol] = value
        highs_solution.col_dual[iCol] = dual
    end
    local ipx_row = 0
    ipx_slack = lp.num_col_
    for iRow = 0, lp.num_row_ - 1 do
        local lower = lp.row_lower_[iRow]
        local upper = lp.row_upper_[iRow]
        if lower <= -kHighsInf and upper >= kHighsInf then
            -- Free row - removed by IPX so set it to its row activity
            highs_solution.row_value[iRow] = row_activity[iRow]
            highs_solution.row_dual[iRow] = 0
        else
            -- Non-free row, so IPX will have it
            local value = 0
            local dual = 0
            if (lower > -kHighsInf and upper < kHighsInf) and (lower < upper) then
                -- Boxed row - look at its slack
                value = ipx_col_value[ipx_slack]
                dual = ipx_zl[ipx_slack] - ipx_zu[ipx_slack]
                -- Update the slack to be used for boxed rows
                ipx_slack = ipx_slack + 1
            else
                value = rhs[ipx_row] - ipx_row_value[ipx_row]
                dual = ipx_y[ipx_row]
            end
            highs_solution.row_value[iRow] = value
            highs_solution.row_dual[iRow] = dual
            -- Update the IPX row index
            ipx_row = ipx_row + 1
        end
    end

    if lp.sense_ == ObjSense.kMaximize then
        -- Flip dual values since original LP is maximization
        for iCol = 0, lp.num_col_ - 1 do highs_solution.col_dual[iCol] = highs_solution.col_dual[iCol] * -1 end
        for iRow = 0, lp.num_row_ - 1 do highs_solution.row_dual[iRow] = highs_solution.row_dual[iRow] * -1 end
    end

    -- Indicate that the primal and dual solution are known
    highs_solution.value_valid = true
    highs_solution.dual_valid = true
    return HighsStatus.kOk
end

function H.ipxBasicSolutionToHighsBasicSolution(log_options, lp, rhs, constraint_type, ipx_solution, highs_basis,
                                                highs_solution)
    -- Resize the HighsSolution and HighsBasis
    vecResize(highs_solution.col_value, lp.num_col_)
    vecResize(highs_solution.row_value, lp.num_row_)
    vecResize(highs_solution.col_dual, lp.num_col_)
    vecResize(highs_solution.row_dual, lp.num_row_)
    vecResize(highs_basis.col_status, lp.num_col_)
    vecResize(highs_basis.row_status, lp.num_row_)

    local ipx_col_value = ipx_solution.ipx_col_value
    local ipx_row_value = ipx_solution.ipx_row_value
    local ipx_col_dual = ipx_solution.ipx_col_dual
    local ipx_row_dual = ipx_solution.ipx_row_dual
    local ipx_col_status = ipx_solution.ipx_col_status
    local ipx_row_status = ipx_solution.ipx_row_status

    -- Set up meaningful names for values of ipx_col_status and ipx_row_status to
    -- be used later in comparisons
    local ipx_basic = 0
    local ipx_nonbasic_at_lb = -1
    local ipx_nonbasic_at_ub = -2
    local ipx_superbasic = -3
    -- Row activities are needed to set activity values of free rows -
    -- which are ignored by IPX
    local row_activity = vec()
    local get_row_activities = ipx_solution.num_row < lp.num_row_
    if get_row_activities then vecAssign(row_activity, lp.num_row_, 0) end
    local num_basic_variables = 0
    for col = 0, lp.num_col_ - 1 do
        local unrecognised = false
        if ipx_col_status[col] == ipx_basic then
            -- Column is basic
            highs_basis.col_status[col] = HighsBasisStatus.kBasic
            highs_solution.col_value[col] = ipx_col_value[col]
            highs_solution.col_dual[col] = 0
        else
            -- Column is nonbasic. Setting of ipx_col_status is consistent
            -- with dual value for fixed columns
            if ipx_col_status[col] == ipx_nonbasic_at_lb then
                -- Column is at lower bound
                highs_basis.col_status[col] = HighsBasisStatus.kLower
                highs_solution.col_value[col] = ipx_col_value[col]
                highs_solution.col_dual[col] = ipx_col_dual[col]
            elseif ipx_col_status[col] == ipx_nonbasic_at_ub then
                -- Column is at upper bound
                highs_basis.col_status[col] = HighsBasisStatus.kUpper
                highs_solution.col_value[col] = ipx_col_value[col]
                highs_solution.col_dual[col] = ipx_col_dual[col]
            elseif ipx_col_status[col] == ipx_superbasic then
                -- Column is superbasic
                highs_basis.col_status[col] = HighsBasisStatus.kZero
                highs_solution.col_value[col] = ipx_col_value[col]
                highs_solution.col_dual[col] = ipx_col_dual[col]
            else
                unrecognised = true
            end
        end
        if unrecognised then return HighsStatus.kError end
        if get_row_activities then
            -- Accumulate row activities to assign value to free rows
            for el = lp.a_matrix_.start_[col], lp.a_matrix_.start_[col + 1] - 1 do
                local row = lp.a_matrix_.index_[el]
                row_activity[row] = row_activity[row] + highs_solution.col_value[col] * lp.a_matrix_.value_[el]
            end
        end
        if highs_basis.col_status[col] == HighsBasisStatus.kBasic then num_basic_variables = num_basic_variables + 1 end
    end
    local ipx_row = 0
    local ipx_slack = lp.num_col_
    local num_boxed_rows = 0
    local num_boxed_rows_basic = 0
    local num_boxed_row_slacks_basic = 0
    for row = 0, lp.num_row_ - 1 do
        local unrecognised = false
        local lower = lp.row_lower_[row]
        local upper = lp.row_upper_[row]
        if lower <= -kHighsInf and upper >= kHighsInf then
            -- Free row - removed by IPX so make it basic at its row activity
            highs_basis.row_status[row] = HighsBasisStatus.kBasic
            highs_solution.row_value[row] = row_activity[row]
            highs_solution.row_dual[row] = 0
        else
            -- Non-free row, so IPX will have it
            if (lower > -kHighsInf and upper < kHighsInf) and (lower < upper) then
                -- Boxed row - look at its slack
                num_boxed_rows = num_boxed_rows + 1
                local slack_value = ipx_col_value[ipx_slack]
                local slack_dual = ipx_col_dual[ipx_slack]
                local value = slack_value
                -- @FlipRowDual -slack_dual became slack_dual
                local dual = slack_dual
                if ipx_row_status[ipx_row] == ipx_basic then
                    -- Row is basic
                    num_boxed_rows_basic = num_boxed_rows_basic + 1
                    highs_basis.row_status[row] = HighsBasisStatus.kBasic
                    highs_solution.row_value[row] = value
                    highs_solution.row_dual[row] = 0
                elseif ipx_col_status[ipx_slack] == ipx_basic then
                    -- Slack is basic
                    num_boxed_row_slacks_basic = num_boxed_row_slacks_basic + 1
                    highs_basis.row_status[row] = HighsBasisStatus.kBasic
                    highs_solution.row_value[row] = value
                    highs_solution.row_dual[row] = 0
                elseif ipx_col_status[ipx_slack] == ipx_nonbasic_at_lb then
                    -- Slack at lower bound
                    highs_basis.row_status[row] = HighsBasisStatus.kLower
                    highs_solution.row_value[row] = value
                    highs_solution.row_dual[row] = dual
                elseif ipx_col_status[ipx_slack] == ipx_nonbasic_at_ub then
                    -- Slack is at its upper bound
                    highs_basis.row_status[row] = HighsBasisStatus.kUpper
                    highs_solution.row_value[row] = value
                    highs_solution.row_dual[row] = dual
                else
                    unrecognised = true
                end
                -- Update the slack to be used for boxed rows
                ipx_slack = ipx_slack + 1
            elseif ipx_row_status[ipx_row] == ipx_basic then
                -- Row is basic
                highs_basis.row_status[row] = HighsBasisStatus.kBasic
                highs_solution.row_value[row] = rhs[ipx_row] - ipx_row_value[ipx_row]
                highs_solution.row_dual[row] = 0
            else
                -- Nonbasic row at fixed value, lower bound or upper bound
                -- (const ipx::Int ipx_nonbasic_row = -1;)
                local value = rhs[ipx_row] - ipx_row_value[ipx_row]
                -- @FlipRowDual -ipx_row_dual[ipx_row]; became ipx_row_dual[ipx_row];
                local dual = ipx_row_dual[ipx_row]
                if constraint_type[ipx_row] == ">" then
                    -- Row is at its lower bound
                    highs_basis.row_status[row] = HighsBasisStatus.kLower
                    highs_solution.row_value[row] = value
                    highs_solution.row_dual[row] = dual
                elseif constraint_type[ipx_row] == "<" then
                    -- Row is at its upper bound
                    highs_basis.row_status[row] = HighsBasisStatus.kUpper
                    highs_solution.row_value[row] = value
                    highs_solution.row_dual[row] = dual
                elseif constraint_type[ipx_row] == "=" then
                    -- Row is at its fixed value: set HighsBasisStatus according
                    -- to sign of dual.
                    --
                    -- Don't worry about maximization problems. IPX solves them
                    -- as minimizations with negated costs, so a negative dual
                    -- yields HighsBasisStatus::kUpper here, and dual signs are
                    -- then flipped below, so HighsBasisStatus::kUpper will have
                    -- corresponding positive dual.
                    highs_basis.row_status[row] = dual >= 0 and HighsBasisStatus.kLower or HighsBasisStatus.kUpper
                    highs_solution.row_value[row] = value
                    highs_solution.row_dual[row] = dual
                else
                    unrecognised = true
                end
            end
            -- Update the IPX row index
            ipx_row = ipx_row + 1
        end
        if unrecognised then return HighsStatus.kError end
        if highs_basis.row_status[row] == HighsBasisStatus.kBasic then num_basic_variables = num_basic_variables + 1 end
    end

    if lp.sense_ == ObjSense.kMaximize then
        -- Flip dual values since original LP is maximization
        for iCol = 0, lp.num_col_ - 1 do highs_solution.col_dual[iCol] = highs_solution.col_dual[iCol] * -1 end
        for iRow = 0, lp.num_row_ - 1 do highs_solution.row_dual[iRow] = highs_solution.row_dual[iRow] * -1 end
    end

    -- Indicate that the primal solution, dual solution and basis are valid
    highs_solution.value_valid = true
    highs_solution.dual_valid = true
    highs_basis.valid = true
    highs_basis.useful = true
    return HighsStatus.kOk
end

function H.formSimplexLpBasisAndFactorReturn(return_status, solver_object)
    local lp = solver_object.lp_
    local ekk_lp = solver_object.ekk_instance_.lp_
    if lp.is_moved_ then lp:moveBackLpAndUnapplyScaling(ekk_lp) end
    return return_status
end

function H.formSimplexLpBasisAndFactor(solver_object, only_from_known_basis)
    if only_from_known_basis == nil then only_from_known_basis = false end
    -- Ideally, forms a SimplexBasis from the HighsBasis in the
    -- HighsLpSolverObject
    --
    -- If only_from_known_basis is true and
    -- initialiseSimplexLpBasisAndFactor finds that there is no simplex
    -- basis, then its error return is passed down
    --
    -- If only_from_known_basis is false, then the basis is completed
    -- with logicals if it is rank deficient (from singularity or being
    -- incomplete)
    --
    local return_status = HighsStatus.kOk
    local call_status
    local lp = solver_object.lp_
    local basis = solver_object.basis_
    local options = solver_object.options_
    local ekk_instance = solver_object.ekk_instance_
    local ekk_status = ekk_instance.status_
    lp:ensureColwise()
    local passed_scaled = lp.is_scaled_
    -- Consider scaling the LP
    if not passed_scaled then H.considerScaling(options, lp) end
    local check_basis = basis.alien or (not basis.valid and basis.useful)
    if check_basis then
        -- The basis needs to be checked for rank deficiency, and possibly
        -- completed if it is rectangular
        --
        -- If it's not valid but useful, but not alien,
        -- accommodateAlienBasis will assert, so make the basis alien
        basis.alien = true
        H.accommodateAlienBasis(solver_object)
        basis.alien = false
        -- Unapply any scaling used only for factorization to check and
        -- complete the basis
        if not passed_scaled then lp:unapplyScale() end
        -- Check that any scaling the LP arrived with has not been removed
        return HighsStatus.kOk
    end
    -- Move the HighsLpSolverObject's LP to EKK
    ekk_instance:moveLp(solver_object)
    if not ekk_status.has_basis then
        -- The Ekk instance has no simplex basis, so pass the HiGHS basis
        local call_status = ekk_instance:setBasis(basis)
        return_status = interpretCallStatus(options.log_options, call_status, return_status, "setBasis")
        if return_status == HighsStatus.kError then
            return H.formSimplexLpBasisAndFactorReturn(return_status, solver_object)
        end
    end
    -- Now form the invert
    call_status = ekk_instance:initialiseSimplexLpBasisAndFactor(only_from_known_basis)
    -- If the current basis cannot be inverted, return an error
    if call_status ~= HighsStatus.kOk then
        return H.formSimplexLpBasisAndFactorReturn(HighsStatus.kError, solver_object)
    end
    -- Once the invert is formed, move back the LP and remove any scaling.
    return H.formSimplexLpBasisAndFactorReturn(HighsStatus.kOk, solver_object)
end

function H.accommodateAlienBasis(solver_object)
    local lp = solver_object.lp_
    local basis = solver_object.basis_
    local options = solver_object.options_
    local num_row = lp.num_row_
    local num_col = lp.num_col_
    local basic_index = vec()
    for iCol = 0, num_col - 1 do
        if basis.col_status[iCol] == HighsBasisStatus.kBasic then vecPush(basic_index, iCol) end
    end
    for iRow = 0, num_row - 1 do
        if basis.row_status[iRow] == HighsBasisStatus.kBasic then vecPush(basic_index, num_col + iRow) end
    end
    local num_basic_variables = basic_index.n
    local HFactor = H.HFactor
    if not (HFactor and HFactor.setupGeneral) then H.notPorted("HFactor (accommodateAlienBasis)") end
    local factor = HFactor.new()
    factor:setupGeneral(lp.a_matrix_, num_basic_variables, basic_index, H.kDefaultPivotThreshold,
        H.kDefaultPivotTolerance, H.kHighsDebugLevelMin, options.log_options)
    local rank_deficiency = factor:build()
    -- Must not have timed out
    -- Deduce the basis from basic_index
    --
    -- Set all basic variables to nonbasic
    for iCol = 0, num_col - 1 do
        if basis.col_status[iCol] == HighsBasisStatus.kBasic then
            basis.col_status[iCol] = HighsBasisStatus.kNonbasic
        end
    end
    for iRow = 0, num_row - 1 do
        if basis.row_status[iRow] == HighsBasisStatus.kBasic then
            basis.row_status[iRow] = HighsBasisStatus.kNonbasic
        end
    end
    -- Set at most the first num_row variables in basic_index to basic
    local use_basic_variables = math_min(num_row, num_basic_variables)
    -- num_basic_variables is no longer needed, so can be used as a check
    num_basic_variables = 0
    for iRow = 0, use_basic_variables - 1 do
        local iVar = basic_index[iRow]
        if iVar < num_col then
            basis.col_status[iVar] = HighsBasisStatus.kBasic
        else
            basis.row_status[iVar - num_col] = HighsBasisStatus.kBasic
        end
        num_basic_variables = num_basic_variables + 1
    end
    -- Complete the assignment of basic variables using the logicals of
    -- non-pivotal rows
    local num_missing = num_row - num_basic_variables
    for k = 0, num_missing - 1 do
        local iRow = factor.row_with_no_pivot[rank_deficiency + k]
        basis.row_status[iRow] = HighsBasisStatus.kBasic
        num_basic_variables = num_basic_variables + 1
    end
end

-- void resetModelStatusAndHighsInfo(HighsLpSolverObject& solver_object);
-- void resetModelStatusAndHighsInfo(HighsModelStatus& model_status, HighsInfo& highs_info): returns model_status
function H.resetModelStatusAndHighsInfo(model_status, highs_info)
    if highs_info == nil then
        local solver_object = model_status
        solver_object.model_status_ = H.resetModelStatusAndHighsInfo(solver_object.model_status_,
            solver_object.highs_info_)
        return
    end
    model_status = HighsModelStatus.kNotset
    highs_info.objective_function_value = 0
    highs_info.primal_solution_status = H.kSolutionStatusNone
    highs_info.dual_solution_status = H.kSolutionStatusNone
    highs_info:invalidateKkt()
    return model_status
end

function H.isBasisConsistent(lp, basis)
    if not H.isBasisRightSize(lp, basis) then return false end
    local num_basic_variables = 0
    for iCol = 0, lp.num_col_ - 1 do
        if basis.col_status[iCol] == HighsBasisStatus.kBasic then num_basic_variables = num_basic_variables + 1 end
    end
    for iRow = 0, lp.num_row_ - 1 do
        if basis.row_status[iRow] == HighsBasisStatus.kBasic then num_basic_variables = num_basic_variables + 1 end
    end
    return num_basic_variables == lp.num_row_
end

function H.isColPrimalSolutionRightSize(lp, solution) return solution.col_value.n == lp.num_col_ end

function H.isRowPrimalSolutionRightSize(lp, solution) return solution.row_value.n == lp.num_row_ end

function H.isPrimalSolutionRightSize(lp, solution)
    return H.isColPrimalSolutionRightSize(lp, solution) and H.isRowPrimalSolutionRightSize(lp, solution)
end

function H.isColDualSolutionRightSize(lp, solution) return solution.col_dual.n == lp.num_col_ end

function H.isRowDualSolutionRightSize(lp, solution) return solution.row_dual.n == lp.num_row_ end

function H.isDualSolutionRightSize(lp, solution)
    return H.isColDualSolutionRightSize(lp, solution) and H.isRowDualSolutionRightSize(lp, solution)
end

function H.isSolutionRightSize(lp, solution)
    return H.isPrimalSolutionRightSize(lp, solution) and H.isDualSolutionRightSize(lp, solution)
end

function H.isBasisRightSize(lp, basis)
    return basis.col_status.n == lp.num_col_ and basis.row_status.n == lp.num_row_
end

-- (what it logs is dropped: it says whether there are KKT failures)
function H.reportKktFailures(lp, options, info, message)
    local mip_feasibility_tolerance = options.mip_feasibility_tolerance
    local optimality_tolerance = options.optimality_tolerance
    local solved_as_mip = lp:isMip() and not options.solve_relaxation
    if solved_as_mip then
        -- primal_feasibility_tolerance = mip_feasibility_tolerance;
    elseif options.kkt_tolerance ~= kDefaultKktTolerance then
        mip_feasibility_tolerance = options.kkt_tolerance
        optimality_tolerance = options.kkt_tolerance
    end

    local complementarity_error = not solved_as_mip and info.primal_dual_objective_error > optimality_tolerance
    local integrality_error = solved_as_mip and info.max_integrality_violation >= mip_feasibility_tolerance
    local has_kkt_failures = integrality_error or info.num_primal_infeasibilities > 0 or
        info.num_dual_infeasibilities > 0 or info.num_primal_residual_errors > 0 or
        info.num_dual_residual_errors > 0 or complementarity_error
    return has_kkt_failures
end

function H.assessUserColValues(lp, options, num_entries, index, value, perform_feasibility_check)
    if perform_feasibility_check == nil then perform_feasibility_check = true end
    local packed = index ~= nil
    if packed then
        if num_entries < 0 then return HighsStatus.kError end
        if num_entries == 0 then
            -- No solution provided, which suggests a user error so, rather
            -- than going on to define a completely undefined start
            -- solution, issue a warning amd return
            return HighsStatus.kWarning
        end
    else
        -- lp.num_col_ entries of value will be used, so num_entries
        -- should reflect this
        if num_entries ~= lp.num_col_ then return HighsStatus.kError end
    end
    local return_status = HighsStatus.kOk
    local to_ix = packed and num_entries or lp.num_col_
    local num_duplicates = 0
    local is_set = vecNew(lp.num_col_, false)
    local num_infeasible_value = 0
    local max_warning = 10
    local has_integrality = lp.integrality_.n > 0
    local assess_as_mip = lp:isMip() and not options.solve_relaxation
    local kPrimalFeasibilityTolerance = assess_as_mip and options.mip_feasibility_tolerance or
        options.primal_feasibility_tolerance
    for iX = 0, to_ix - 1 do
        local iCol = packed and index[iX] or iX
        if iCol < 0 or iCol >= lp.num_col_ then return HighsStatus.kError end
        -- Count duplicates, and record that this value has been set, so
        -- future duplicates can be spotted
        if is_set[iCol] then num_duplicates = num_duplicates + 1 end
        is_set[iCol] = true
        -- Don't test undefined values for feasibility!
        if not (not perform_feasibility_check or value[iX] == kHighsUndefined) then
            local type = has_integrality and lp.integrality_[iCol] or HighsVarType.kContinuous
            local col_infeasibility, integer_infeasibility = H.assessColPrimalSolution(assess_as_mip, options,
                value[iX], lp.col_lower_[iCol], lp.col_upper_[iCol], type)
            if col_infeasibility > kPrimalFeasibilityTolerance or
                integer_infeasibility > options.mip_feasibility_tolerance then
                num_infeasible_value = num_infeasible_value + 1
                return_status = HighsStatus.kWarning
            end
        end
    end
    if num_duplicates > 0 then return_status = HighsStatus.kWarning end
    if num_infeasible_value > max_warning then return_status = HighsStatus.kWarning end
    return return_status
end

function H.assignUserColValues(num_col, col_value, num_entries, index, value)
    local packed = index ~= nil
    local to_ix = packed and num_entries or num_col
    vecAssign(col_value, num_col, kHighsUndefined)
    for iX = 0, to_ix - 1 do
        local iCol = packed and index[iX] or iX
        col_value[iCol] = value[iX]
    end
end

function HighsSolution:hasUndefined()
    local col_value = self.col_value
    for iCol = 0, col_value.n - 1 do
        if col_value[iCol] == kHighsUndefined then return true end
    end
    return false
end

function HighsSolution:invalidate()
    self.value_valid = false
    self.dual_valid = false
end

function HighsSolution:clear()
    self:invalidate()
    vecClear(self.col_value)
    vecClear(self.row_value)
    vecClear(self.col_dual)
    vecClear(self.row_dual)
end

function HighsSolution:print(prefix, message)
    local stdout = H.stdout
    local num_col = self.col_value.n
    local num_row = self.row_value.n
    stdout:write(string_format("%s HighsSolution(num_col = %d, num_row = %d): %s\n", prefix, num_col, num_row, message))
    for iCol = 0, num_col - 1 do
        stdout:write(string_format("%s col_value[%3d] = %11.4g\n", prefix, iCol, self.col_value[iCol]))
    end
    for iRow = 0, num_row - 1 do
        stdout:write(string_format("%s row_value[%3d] = %11.4g\n", prefix, iRow, self.row_value[iRow]))
    end
    num_col = self.col_dual.n
    num_row = self.row_dual.n
    stdout:write(string_format("%s HighsSolution(num_col = %d, num_row = %d): %s\n", prefix, num_col, num_row, message))
    for iCol = 0, num_col - 1 do
        stdout:write(string_format("%s col_dual[%3d] = %11.4g\n", prefix, iCol, self.col_dual[iCol]))
    end
    for iRow = 0, num_row - 1 do
        stdout:write(string_format("%s row_dual[%3d] = %11.4g\n", prefix, iRow, self.row_dual[iRow]))
    end
end

-- HighsSolution& operator=(const HighsSolution&): into the same table, and its vectors
function HighsSolution:assign(solution)
    self.value_valid = solution.value_valid
    self.dual_valid = solution.dual_valid
    for _, name in ipairs({ "col_value", "col_dual", "row_value", "row_dual" }) do
        local to, from = self[name], solution[name]
        for index = 0, from.n - 1 do to[index] = from[index] end
        to.n = from.n
    end
    return self
end

-- HighsSolution(const HighsSolution&)
function HighsSolution:copy() return HighsSolution.new():assign(self) end

function HighsObjectiveSolution:clear() vecClear(self.col_value) end

function HighsBasis:print(prefix, message)
    self:printScalars(prefix, message)
    if not self.useful then return end
    local stdout = H.stdout
    for iCol = 0, self.col_status.n - 1 do
        stdout:write(string_format("%s HighsBasis: col_status[%2d] = %d\n", prefix, iCol, self.col_status[iCol]))
    end
    for iRow = 0, self.row_status.n - 1 do
        stdout:write(string_format("%s HighsBasis: row_status[%2d] = %d\n", prefix, iRow, self.row_status[iRow]))
    end
end

function HighsBasis:printScalars(prefix, message)
    local stdout = H.stdout
    local num_col = self.col_status.n
    local num_row = self.row_status.n
    stdout:write(string_format("\n%s HighsBasis(num_col = %d, num_row = %d): %s\n", prefix, num_col, num_row, message))
    stdout:write(string_format("%s valid = %d\n", prefix, self.valid and 1 or 0))
    stdout:write(string_format("%s alien = %d\n", prefix, self.alien and 1 or 0))
    stdout:write(string_format("%s useful = %d\n", prefix, self.useful and 1 or 0))
    stdout:write(string_format("%s was_alien = %d\n", prefix, self.was_alien and 1 or 0))
    stdout:write(string_format("%s debug_id = %d\n", prefix, self.debug_id))
    stdout:write(string_format("%s debug_update_count = %d\n", prefix, self.debug_update_count))
    stdout:write(string_format("%s debug_origin_name = %s\n", prefix, self.debug_origin_name))
end

function HighsBasis:invalidate()
    self.valid = false
    self.alien = true
    self.useful = false
    self.was_alien = true
    self.debug_id = -1
    self.debug_update_count = -1
    self.debug_origin_name = "None"
end

function HighsBasis:clear()
    self:invalidate()
    vecClear(self.row_status)
    vecClear(self.col_status)
end

-- HighsBasis& operator=(const HighsBasis&): into the same table, and its vectors
function HighsBasis:assign(basis)
    self.valid = basis.valid
    self.alien = basis.alien
    self.useful = basis.useful
    self.was_alien = basis.was_alien
    self.debug_id = basis.debug_id
    self.debug_update_count = basis.debug_update_count
    self.debug_origin_name = basis.debug_origin_name
    for _, name in ipairs({ "col_status", "row_status" }) do
        local to, from = self[name], basis[name]
        for index = 0, from.n - 1 do to[index] = from[index] end
        to.n = from.n
    end
    return self
end

-- HighsBasis(const HighsBasis&)
function HighsBasis:copy() return HighsBasis.new():assign(self) end
