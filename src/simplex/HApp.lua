-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HApp.h, HiGHS 1.16.0. MIT licence.
--
-- Single method to solve an LP with the simplex method. Solves the
-- scaled LP then analyses the unscaled solution. If it doesn't satisfy
-- the required tolerances, tolerances for the scaled LP are
-- identified which, if used, might yield an unscaled solution that
-- satisfies the required tolerances.
--
-- If possible, it sets the HiGHS basis and solution
--
--   return_status = H.solveLpSimplex(solver_object)
--
-- solver_object is a HighsLpSolverObject (lp_data/HighsLpSolverObject.h): a table with the fields
-- lp_, basis_, solution_, highs_info_, ekk_instance_, callback_, options_, timer_, profiling_ and
-- model_status_. Its members are references in C++: the tables are changed in place, never
-- replaced (the solution and the basis that HEkk returns are copied into solution_ and basis_),
-- and the model status is written to solver_object.model_status_.
--
-- The functions of the support of the Highs class that it calls are read from H when they are
-- called: considerScaling and unscaleSolution (lp_data/HighsLpUtils), formSimplexLpBasisAndFactor,
-- refineBasis and resetModelStatusAndHighsInfo (lp_data/HighsSolution) and
-- highsStatusFromHighsModelStatus (lp_data/HighsModelUtils). One that is not ported yet raises
-- "not ported: <name>". The profiling clocks are not ported (PORTING.md, "No output").
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsDebugStatus = H.HighsDebugStatus
local SimplexAlgorithm = H.SimplexAlgorithm

-- A function of another package, by its name in H
local function need(name)
    local found = H[name]
    if not found then H.notPorted(name) end
    return found
end

local function vecSet(to, from)
    local n = from.n
    for i = 0, n - 1 do to[i] = from[i] end
    to.n = n
    return to
end

-- solution = ekk_instance.getSolution(): into the solution of the solver object
local function assignSolution(to, from)
    to.value_valid = from.value_valid
    to.dual_valid = from.dual_valid
    vecSet(to.col_value, from.col_value)
    vecSet(to.col_dual, from.col_dual)
    vecSet(to.row_value, from.row_value)
    vecSet(to.row_dual, from.row_dual)
end

-- basis = ekk_instance.getHighsBasis(ekk_lp): into the basis of the solver object
local function assignBasis(to, from)
    to.valid = from.valid
    to.alien = from.alien
    to.useful = from.useful
    to.was_alien = from.was_alien
    to.debug_id = from.debug_id
    to.debug_update_count = from.debug_update_count
    to.debug_origin_name = from.debug_origin_name
    vecSet(to.col_status, from.col_status)
    vecSet(to.row_status, from.row_status)
end

function H.returnFromSolveLpSimplex(solver_object, return_status)
    local ekk_instance = solver_object.ekk_instance_
    local incumbent_lp = solver_object.lp_
    -- Copy the simplex iteration count to highs_info_ from ekk_instance
    solver_object.highs_info_.simplex_iteration_count = ekk_instance.iteration_count_
    -- (HiGHS stops whichever profiling clock was running)
    -- Ensure that the incumbent LP is neither moved, nor scaled
    -- Cannot expect any more with an error return, and safer to clear
    -- HEkk than try to retain any data
    if return_status == HighsStatus.kError then
        ekk_instance:clear()
        return return_status
    end
    --
    -- Ensure that there is an invert for the current LP
    -- Ensure that simplex NLA is set up
    -- Set the simplex NLA scaling
    ekk_instance:setNlaPointersForLpAndScale(incumbent_lp)
    local alt_debug_level = -1
    if ekk_instance:debugNlaCheckInvert("HApp: returnFromSolveLpSimplex", alt_debug_level) ==
        HighsDebugStatus.kError then
        return_status = HighsStatus.kError
    end
    if solver_object.model_status_ == HighsModelStatus.kOptimal then
        solver_object.highs_info_.num_complementarity_violations = 0
        solver_object.highs_info_.max_complementarity_violation = 0
    end
    return return_status
end

local returnFromSolveLpSimplex = H.returnFromSolveLpSimplex

function H.solveLpSimplex(solver_object)
    local return_status = HighsStatus.kOk
    local call_status
    local options = solver_object.options_
    local incumbent_lp = solver_object.lp_
    local solution = solver_object.solution_
    local scaled_model_status = HighsModelStatus.kUnknown
    local highs_info = solver_object.highs_info_
    local basis = solver_object.basis_

    local ekk_instance = solver_object.ekk_instance_
    local ekk_lp = ekk_instance.lp_
    local ekk_info = ekk_instance.info_
    local ekk_basis = ekk_instance.basis_
    local status = ekk_instance.status_

    local highsStatusFromHighsModelStatus = need("highsStatusFromHighsModelStatus")

    -- incumbent_lp = std::move(ekk_lp): the incumbent LP takes its members back, and the LP of
    -- the HEkk is left with empty ones of its own
    local function moveBackLp()
        incumbent_lp:moveAssign(ekk_lp)
    end

    -- Check that any retained Ekk data - basis and NLA - are OK on entry
    local retained_ekk_data_ok = ekk_instance:debugRetainedDataOk(incumbent_lp) ~= HighsDebugStatus.kLogicalError
    if not retained_ekk_data_ok then return_status = HighsStatus.kError end
    -- (HiGHS starts the profiling clock of the simplex solver here)
    -- Copy the simplex iteration count from highs_info_ to ekk_instance, just for
    -- convenience
    ekk_instance.iteration_count_ = highs_info.simplex_iteration_count

    -- Reset the model status and HighsInfo values in case of premature
    -- return
    need("resetModelStatusAndHighsInfo")(solver_object)

    -- Initialise the simplex stats
    ekk_instance:initialiseSimplexStats()

    -- Assumes that the LP has a positive number of rows, since
    -- unconstrained LPs should be solved in solveLp
    local positive_num_row = solver_object.lp_.num_row_ > 0
    if not positive_num_row then return H.returnFromSolveLpSimplex(solver_object, HighsStatus.kError) end
    -- On entry to solveLpSimplex, the incumbent LP is assumed to be
    -- unscaled and not moved
    -- Consider scaling the LP - either with any existing scaling, or by
    -- considering computing scaling factors if there are none - and
    -- then move to EKK
    need("considerScaling")(options, incumbent_lp)
    --
    if not status.has_basis and not basis.valid and basis.useful then
        -- There is no simplex basis, but there is a useful HiGHS basis
        -- that is not validated
        local form_status = need("formSimplexLpBasisAndFactor")(solver_object)
        if form_status ~= HighsStatus.kOk then return returnFromSolveLpSimplex(solver_object, HighsStatus.kError) end
        -- formSimplexLpBasisAndFactor may introduce variables with
        -- HighsBasisStatus::kNonbasic, so refine it
        need("refineBasis")(incumbent_lp, solution, basis)
        basis.valid = true
    end
    -- Check that scaling has not been removed
    -- Move the LP to EKK, updating other EKK pointers and any simplex
    -- NLA pointers, since they may have moved if the LP has been
    -- modified
    ekk_instance:moveLp(solver_object)
    if not status.has_basis then
        -- There is no simplex basis, so use any HiGHS basis
        if basis.valid then
            call_status = ekk_instance:setBasis(basis)
            if call_status == HighsStatus.kError then
                incumbent_lp:moveBackLpAndUnapplyScaling(ekk_lp)
                return returnFromSolveLpSimplex(solver_object, call_status)
            end
        else
            -- Starting from a logical basis, so consider dualizing and/or
            -- permuting the LP
            if options.simplex_dualize_strategy == H.kHighsOptionChoose or
                options.simplex_dualize_strategy == H.kHighsOptionOn then
                -- Dualize unless we choose not to
                local dualize_lp = true
                if options.simplex_dualize_strategy == H.kHighsOptionChoose then
                    if incumbent_lp.num_row_ < 10 * incumbent_lp.num_col_ then dualize_lp = false end
                end
                if dualize_lp then ekk_instance:dualize() end
            end
            if options.simplex_permute_strategy == H.kHighsOptionChoose or
                options.simplex_permute_strategy == H.kHighsOptionOn then
                -- Permute the LP
                ekk_instance:permute()
            end
        end
    end
    -- These local illegal values are over-written with correct values
    -- if the scaled LP is solved in order to take correct algorithmic
    -- decisions if the unscaled LP is solved later
    local num_unscaled_primal_infeasibilities = H.kHighsIllegalInfeasibilityCount
    local num_unscaled_dual_infeasibilities = H.kHighsIllegalInfeasibilityCount
    -- Record whether the unscaled LP is to be solved, and has been
    -- solved. It's not solved if it's proved to be infeasible using the
    -- ray from the scaled LP, in which case the solution (FWIW) and
    -- basis are taken from the unscaled solution of the scaled LP.
    local solve_unscaled_lp = false
    local solved_unscaled_lp = false
    if not incumbent_lp.scale_.has_scaling then
        --
        -- Solve the unscaled LP with unscaled NLA
        --
        solve_unscaled_lp = true
        return_status = ekk_instance:solve()
        solved_unscaled_lp = true
        ekk_instance:unpermute()
        ekk_instance:undualize()
        if options.cost_scale_factor ~= 0 then
            ekk_instance.model_status_ = HighsModelStatus.kNotset
            return_status = HighsStatus.kError
        end
        --
    else
        -- Indicate that there is no (current) need to refine the solution
        -- by solving the unscaled LP with scaled NLA
        local refine_solution = false
        if options.simplex_unscaled_solution_strategy == H.kSimplexUnscaledSolutionStrategyNone or
            options.simplex_unscaled_solution_strategy == H.kSimplexUnscaledSolutionStrategyRefine then
            -- Check that the incumbent LP has scaling and is scaled
            --
            -- Solve the scaled LP!
            --
            return_status = ekk_instance:solve()
            ekk_instance:unpermute()
            ekk_instance:undualize()
            --
            if options.cost_scale_factor ~= 0 then
                ekk_instance.model_status_ = HighsModelStatus.kNotset
                return_status = HighsStatus.kError
            end
            if return_status == HighsStatus.kError then
                incumbent_lp:moveBackLpAndUnapplyScaling(ekk_lp)
                return returnFromSolveLpSimplex(solver_object, return_status)
            end
            -- Copy solution data from the EKK instance
            scaled_model_status = ekk_instance.model_status_
            highs_info.objective_function_value = ekk_info.primal_objective_value
            highs_info.simplex_iteration_count = ekk_instance.iteration_count_
            assignSolution(solution, ekk_instance:getSolution())
            assignBasis(basis, ekk_instance:getHighsBasis(ekk_lp))
            highs_info.basis_validity = H.kBasisValidityValid
            incumbent_lp:moveBackLpAndUnapplyScaling(ekk_lp)
            -- Now that the incumbent LP is unscaled, to use the simplex NLA
            -- requires scaling to be applied
            ekk_instance:setNlaPointersForLpAndScale(incumbent_lp)
            need("unscaleSolution")(solution, incumbent_lp.scale_)
            -- Determine whether the unscaled LP has been solved
            H.getUnscaledInfeasibilities(options, incumbent_lp.scale_, ekk_basis, ekk_info, highs_info)
            num_unscaled_primal_infeasibilities = highs_info.num_primal_infeasibilities
            num_unscaled_dual_infeasibilities = highs_info.num_dual_infeasibilities
            -- Determine whether the unscaled solution has infeasibilities
            -- after the scaled LP has been solved to optimality
            local scaled_optimality_but_unscaled_infeasibilities = scaled_model_status == HighsModelStatus.kOptimal and
                (num_unscaled_primal_infeasibilities ~= 0 or num_unscaled_dual_infeasibilities ~= 0)
            -- Determine whether the unscaled solution has primal
            -- infeasibilities after the scaled LP has been solved to the
            -- objective target
            local scaled_objective_target_but_unscaled_primal_infeasibilities =
                scaled_model_status == HighsModelStatus.kObjectiveTarget and highs_info.num_primal_infeasibilities > 0
            -- Determine whether the unscaled solution has dual
            -- infeasibilities after the scaled LP has been solved to the
            -- objective bound
            local scaled_objective_bound_but_unscaled_dual_infeasibilities =
                scaled_model_status == HighsModelStatus.kObjectiveBound and highs_info.num_dual_infeasibilities > 0
            -- Determine whether refinement will take place
            refine_solution = options.simplex_unscaled_solution_strategy == H.kSimplexUnscaledSolutionStrategyRefine and
                (scaled_optimality_but_unscaled_infeasibilities or
                    scaled_model_status == HighsModelStatus.kInfeasible or
                    scaled_model_status == HighsModelStatus.kUnboundedOrInfeasible or
                    scaled_model_status == HighsModelStatus.kUnbounded or
                    scaled_objective_bound_but_unscaled_dual_infeasibilities or
                    scaled_objective_target_but_unscaled_primal_infeasibilities or
                    scaled_model_status == HighsModelStatus.kUnknown)
            -- Handle the case when refinement will not take place
            if not refine_solution then
                solver_object.model_status_ = scaled_model_status
                return_status = highsStatusFromHighsModelStatus(solver_object.model_status_)
                return returnFromSolveLpSimplex(solver_object, return_status)
            end
        else
            -- LP is scaled, but simplex_unscaled_solution_strategy is
            -- kSimplexUnscaledSolutionStrategyDirect, so have to move back
            -- the LP and unscale it
            incumbent_lp:moveBackLpAndUnapplyScaling(ekk_lp)
        end
        -- Solve the unscaled LP using scaled NLA. This requires pointers of
        -- a scaled matrix to be passed to the HFactor instance. Use the
        -- incumbent LP for this.
        --
        -- Check that the incumbent LP has been moved back and is unscaled
        -- Move the incumbent LP
        ekk_instance:moveLp(solver_object)
        -- If refining after proving primal infeasibility of the scaled
        -- LP, see whether the proof still holds for the unscaled LP. If
        -- it does, then there's no need to solve the unscaled LP
        solve_unscaled_lp = true
        if scaled_model_status == HighsModelStatus.kInfeasible and
            ekk_instance.dual_ray_record_.index ~= H.kNoRayIndex then
            ekk_instance:setNlaPointersForLpAndScale(ekk_lp)
            if ekk_instance:proofOfPrimalInfeasibility() then solve_unscaled_lp = false end
        end
        if solve_unscaled_lp then
            -- Save options/strategies that may be changed
            local simplex_strategy = options.simplex_strategy
            local dual_simplex_cost_perturbation_multiplier = options.dual_simplex_cost_perturbation_multiplier
            local simplex_dual_edge_weight_strategy = ekk_info.dual_edge_weight_strategy
            -- #1865 exposed that this should not be
            -- HighsModelStatus::kObjectiveBound, but
            -- HighsModelStatus::kObjectiveTarget, since if the latter is
            -- the model status for the scaled LP, any primal
            -- infeasibilities should be small, but must be cleaned up
            -- before (hopefully) a few phase 2 primal simplex iterations
            -- are required to attain the target for the unscaled LP
            --
            -- In #1865, phase 2 primal simplex was forced with large primal
            -- infeasibilities
            if num_unscaled_primal_infeasibilities == 0 or scaled_model_status == HighsModelStatus.kObjectiveTarget then
                -- Only dual infeasibilities, or objective target reached (in
                -- primal phase 2) - so primal infeasibilities should be small
                -- - so use primal simplex phase 2
                options.simplex_strategy = H.kSimplexStrategyPrimal
            else
                -- There are unscaled primal infeasibilities, so use dual
                -- simplex
                options.simplex_strategy = H.kSimplexStrategyDual
                -- Using dual simplex, so force Devex if starting from an advanced
                -- basis with no steepest edge weights
                if (status.has_basis or basis.valid) and not status.has_dual_steepest_edge_weights then
                    ekk_info.dual_edge_weight_strategy = H.kSimplexEdgeWeightStrategyDevex
                end
            end
            --
            -- Solve the unscaled LP with scaled NLA
            --
            -- Force the simplex solver to start in phase 1 if solving the
            -- LP directly as unscaled, or using primal simplex to clean up
            -- small dual infeasibilities after the scaled LP yielded model
            -- status HighsModelStatus::kObjectiveTarget. Otherwise force
            -- the simplex solver to start in phase 2
            local force_phase2 = (options.simplex_unscaled_solution_strategy ~=
                    H.kSimplexUnscaledSolutionStrategyDirect) and
                (scaled_model_status ~= HighsModelStatus.kObjectiveTarget)
            return_status = ekk_instance:solve(force_phase2)
            solved_unscaled_lp = true
            if scaled_model_status ~= HighsModelStatus.kObjectiveBound and
                ekk_instance.model_status_ == HighsModelStatus.kObjectiveBound then
                -- it may happen that the unscaled LP detected status kObjectiveBound
                -- for the first time in which case we again call solve with primal
                -- simplex if not dual feasible
                local objective_bound_refinement = ekk_info.num_dual_infeasibilities > 0
                if objective_bound_refinement then
                    options.simplex_strategy = H.kSimplexStrategyPrimal
                    return_status = ekk_instance:solve(force_phase2)
                end
            end
            -- Restore the options/strategies that may have been changed
            options.simplex_strategy = simplex_strategy
            options.dual_simplex_cost_perturbation_multiplier = dual_simplex_cost_perturbation_multiplier
            ekk_info.dual_edge_weight_strategy = simplex_dual_edge_weight_strategy
        end
    end
    if solved_unscaled_lp then
        -- Copy solution data from the EKK istance
        scaled_model_status = ekk_instance.model_status_
        highs_info.objective_function_value = ekk_info.primal_objective_value
        highs_info.simplex_iteration_count = ekk_instance.iteration_count_
        assignSolution(solution, ekk_instance:getSolution())
        assignBasis(basis, ekk_instance:getHighsBasis(ekk_lp))
        highs_info.basis_validity = H.kBasisValidityValid
    end
    -- Move the incumbent LP back from Ekk
    moveBackLp()
    incumbent_lp.is_moved_ = false
    ekk_instance:setNlaPointersForLpAndScale(incumbent_lp)
    if return_status == HighsStatus.kError then
        -- Error return, so make sure that the unscaled and scaled model
        -- status values are the same, and that they correspond to an
        -- error return
        solver_object.model_status_ = scaled_model_status
        return_status = highsStatusFromHighsModelStatus(solver_object.model_status_)
        return returnFromSolveLpSimplex(solver_object, HighsStatus.kError)
    end
    if solved_unscaled_lp then
        -- The unscaled LP has been solved - either directly, or because
        -- there was no scaling. Copy values into HighsInfo from solving
        -- the scaled LP.
        highs_info.num_primal_infeasibilities = ekk_info.num_primal_infeasibilities
        highs_info.max_primal_infeasibility = ekk_info.max_primal_infeasibility
        highs_info.sum_primal_infeasibilities = ekk_info.sum_primal_infeasibilities
        highs_info.num_dual_infeasibilities = ekk_info.num_dual_infeasibilities
        highs_info.max_dual_infeasibility = ekk_info.max_dual_infeasibility
        highs_info.sum_dual_infeasibilities = ekk_info.sum_dual_infeasibilities
    else
        -- The unscaled LP has not been solved because the scaled LP was
        -- infeasible and the proof of infeasibility held for the unscaled
        -- LP. Hence the values in HighsInfo that are set (above) by the
        -- call to getUnscaledInfeasibilities are correct
    end
    H.setSolutionStatus(highs_info)
    solver_object.model_status_ = scaled_model_status
    return_status = highsStatusFromHighsModelStatus(solver_object.model_status_)
    return returnFromSolveLpSimplex(solver_object, return_status)
end
