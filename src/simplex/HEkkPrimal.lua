-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HEkkPrimal.cpp and HEkkPrimal.h, HiGHS 1.16.0. MIT licence.
--
-- Phase 2 primal simplex solver for HiGHS (and its phase 1): the class HEkkPrimal.
--
--   local primal_solver = H.HEkkPrimal.new(ekk_instance)    -- HEkkPrimal(HEkk& simplex)
--   local return_status = primal_solver:solve(force_phase2)
--
-- How the port carries the C++ over:
--
--   * The members keep their names (ekk_instance_, analysis, num_col, solve_phase, variable_in,
--     row_out, edge_weight_, col_aq, row_ep, ...). The reference ekk_instance_ is the HEkk itself,
--     and analysis the table ekk_instance_.analysis_. Members that C++ leaves uninitialised until
--     they are first set (variable_in, alpha_row, num_flip_since_rebuild, ...) start at 0.
--   * ph1SorterR and ph1SorterT are vectors of pairs { first = theta, second = index }; pdqsort of
--     such a vector is a sort by first, then by second (local sortPairs). The pairs of one sort
--     are distinct, so any correct sort gives pdqsort's order.
--   * shiftBound(lower, iVar, value, random_value, bound, shift) has bound (in-out) and shift
--     (out) as references in C++: both are returned, in that order.
--   * The overloads debugPrimalSteepestEdgeWeights(message) and
--     debugPrimalSteepestEdgeWeights(alt_debug_level) are told apart by the type of the argument.
--   * The cleanup with the dual simplex reads H.HEkkDual when it is needed: while it is not
--     ported, that call raises "not ported: HEkkDual".
--   * HiGHS's logging, printf reports, timers and assert() are dropped (PORTING.md, "No output");
--     the analysis calls that only record or report (iterationReport, invertReport) are kept, as
--     the HighsSimplexAnalysis of the port has them.
local H = LibILP.highs

local HVector = H.HVector
local HSet = H.HSet
local HighsRandom = H.HighsRandom
local vec, vecResize, vecAssign, vecPush, vecClear = H.vec, H.vecResize, H.vecAssign, H.vecPush, H.vecClear
local abs, max, min = math.abs, math.max, math.min
local stdmax, stdmin = H.stdmax, H.stdmin

local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsDebugStatus = H.HighsDebugStatus
local SimplexAlgorithm = H.SimplexAlgorithm
local EdgeWeightMode = H.EdgeWeightMode

local kHighsInf = H.kHighsInf
local kNonbasicFlagTrue, kNonbasicFlagFalse = H.kNonbasicFlagTrue, H.kNonbasicFlagFalse
local kSolvePhaseUnknown, kSolvePhaseExit, kSolvePhaseError = H.kSolvePhaseUnknown, H.kSolvePhaseExit, H.kSolvePhaseError
local kSolvePhase1, kSolvePhase2, kSolvePhaseOptimal = H.kSolvePhase1, H.kSolvePhase2, H.kSolvePhaseOptimal
local kSolvePhaseOptimalCleanup, kSolvePhaseTabooBasis = H.kSolvePhaseOptimalCleanup, H.kSolvePhaseTabooBasis
local kRebuildReasonNo = H.kRebuildReasonNo
local kRebuildReasonPossiblyOptimal = H.kRebuildReasonPossiblyOptimal
local kRebuildReasonPossiblySingularBasis = H.kRebuildReasonPossiblySingularBasis
local kRebuildReasonPossiblyPrimalUnbounded = H.kRebuildReasonPossiblyPrimalUnbounded
local kRebuildReasonPossiblyPhase1Feasible = H.kRebuildReasonPossiblyPhase1Feasible
local kRebuildReasonPrimalInfeasibleInPrimalSimplex = H.kRebuildReasonPrimalInfeasibleInPrimalSimplex
local kRebuildReasonUpdateLimitReached = H.kRebuildReasonUpdateLimitReached
local kRebuildReasonCleanup = H.kRebuildReasonCleanup
local kNoRowSought, kNoRowChosen = H.kNoRowSought, H.kNoRowChosen
local kSimplexPrimalCorrectionStrategyNone = H.kSimplexPrimalCorrectionStrategyNone
local kSimplexPrimalCorrectionStrategyInRebuild = H.kSimplexPrimalCorrectionStrategyInRebuild
local kSimplexPrimalCorrectionStrategyAlways = H.kSimplexPrimalCorrectionStrategyAlways

-- const SimplexAlgorithm algorithm = SimplexAlgorithm::kPrimal;
local algorithm = SimplexAlgorithm.kPrimal

-- pdqsort(v.begin(), v.end()) for a vector of pairs { first = , second = }: by first, then second
-- (H.pdqsort, which yields while it sorts)
local function sortPairs(v) H.pdqsort(v, 0, v.n) end

local HEkkPrimal = {}
HEkkPrimal.__index = HEkkPrimal
H.HEkkPrimal = HEkkPrimal

-- HEkkPrimal(HEkk& simplex) : ekk_instance_(simplex) { initialiseInstance(); }
function HEkkPrimal.new(simplex)
    -- (port) the six HVectors of the solve buffer are taken from a pool kept for the HEkk,
    -- renewed (see HEkkDual.new); releaseVectors() gives them back after solve()
    local pool = HVector.poolFor(simplex)
    local self = setmetatable({
        -- References:
        ekk_instance_ = simplex,
        -- Pointers:
        analysis = nil,
        -- Class data members
        num_col = 0,
        num_row = 0,
        num_tot = 0,
        solve_phase = 0,
        edge_weight_mode = EdgeWeightMode.kDevex,
        primal_feasibility_tolerance = 0,
        dual_feasibility_tolerance = 0,
        objective_target = 0,
        rebuild_reason = 0,
        -- Pivot related
        variable_in = 0,
        move_in = 0,
        row_out = 0,
        variable_out = 0,
        move_out = 0,
        theta_dual = 0,
        theta_primal = 0,
        value_in = 0,
        alpha_col = 0,
        alpha_row = 0,
        numericalTrouble = 0,

        num_flip_since_rebuild = 0,
        -- Primal phase 1 tools
        ph1SorterR = vec(),
        ph1SorterT = vec(),
        -- Edge weights
        -- Edge weight
        edge_weight_ = vec(),
        num_devex_iterations_ = 0,
        num_bad_devex_weight_ = 0,
        devex_index_ = vec(),
        -- Nonbasic free column data.
        num_free_col = 0,
        nonbasic_free_col_set = HSet.new(),
        -- Hyper-sparse CHUZC data
        use_hyper_chuzc = false,
        initialise_hyper_chuzc = false,
        done_next_chuzc = false,
        max_num_hyper_chuzc_candidates = 50,
        num_hyper_chuzc_candidates = 0,
        hyper_chuzc_candidate = vec(),
        hyper_chuzc_measure = vec(),
        hyper_chuzc_candidate_set = HSet.new(),
        max_hyper_chuzc_non_candidate_measure = 0,
        max_changed_measure_value = 0,
        max_changed_measure_column = 0,
        report_hyper_chuzc = false,
        -- Solve buffer
        row_ep = HVector.fromPool(pool),
        row_ap = HVector.fromPool(pool),
        col_aq = HVector.fromPool(pool),
        col_basic_feasibility_change = HVector.fromPool(pool),
        row_basic_feasibility_change = HVector.fromPool(pool),
        col_steepest_edge = HVector.fromPool(pool),
        random_ = HighsRandom.new(), -- Just for checking PSE weights

        max_max_local_primal_infeasibility_ = 0,
        max_max_ignored_violation_ = 0,
        max_max_primal_correction_ = 0,
        last_header_iteration_count_ = 0,

        primal_correction_strategy = kSimplexPrimalCorrectionStrategyAlways,
        debug_max_relative_primal_steepest_edge_weight_error = 0,

        check_iter = 9999999,
        check_column = -2133,
    }, HEkkPrimal)
    self:initialiseInstance()
    return self
end

-- (port, not in HiGHS) gives the six HVectors of new() back to the pool of the HEkk, in the
-- reverse order of taking, once solve() has returned; the solver must not be used after it.
-- The C++ frees them with the solver.
function HEkkPrimal:releaseVectors()
    local pool = HVector.poolFor(self.ekk_instance_)
    local toPool = HVector.toPool
    toPool(pool, self.col_steepest_edge)
    toPool(pool, self.row_basic_feasibility_change)
    toPool(pool, self.col_basic_feasibility_change)
    toPool(pool, self.col_aq)
    toPool(pool, self.row_ap)
    toPool(pool, self.row_ep)
end

function HEkkPrimal:solve(pass_force_phase2)
    if pass_force_phase2 == nil then pass_force_phase2 = false end
    local ekk_instance_ = self.ekk_instance_
    -- Initialise control data for a particular solve
    self:initialiseSolve()
    -- Assumes that the LP has a positive number of rows
    if ekk_instance_:isUnconstrainedLp() then return ekk_instance_:returnFromSolve(HighsStatus.kError) end

    local options = ekk_instance_.options_
    local info = ekk_instance_.info_
    local status = ekk_instance_.status_

    if not status.has_invert then
        -- (HiGHS logs "HEkkPrimal::solve called without INVERT")
        return ekk_instance_:returnFromSolve(HighsStatus.kError)
    end

    if self:debugPrimalSimplex("Initialise", true) == HighsDebugStatus.kLogicalError then
        return ekk_instance_:returnFromSolve(HighsStatus.kError)
    end

    -- Get the nonbasic free column set
    self:getNonbasicFreeColumnSet()

    local primal_feasible_with_unperturbed_bounds = info.num_primal_infeasibilities == 0
    local force_phase2 = pass_force_phase2 or
        info.max_primal_infeasibility * info.max_primal_infeasibility < options.primal_feasibility_tolerance
    -- Determine whether the solution is near-optimal. Values 1000 and
    -- 1e-3 (ensuring sum<1) are unimportant, as the sum of dual
    -- infeasibilities for near-optimal solutions is typically many
    -- orders of magnitude smaller than 1, and the sum of dual
    -- infeasibilities will be very much larger for non-trivial LPs
    -- that are primal feasible for a logical or crash basis.
    --
    -- Consider there to be no primal infeasibilities if there are none,
    -- or if phase 2 is forced, in which case any primal infeasibilities
    -- will be shifted
    local no_simplex_primal_infeasibilities = primal_feasible_with_unperturbed_bounds or force_phase2
    local near_optimal = info.num_dual_infeasibilities < 1000 and info.max_dual_infeasibility < 1e-3 and
        no_simplex_primal_infeasibilities
    -- (HiGHS saves the unperturbed primal infeasibility data here, for a report that is switched off,
    -- and logs whether the solution is near-optimal)

    -- Perturb bounds according to whether the solution is near-optimal
    local perturb_bounds = not near_optimal
    if perturb_bounds and info.primal_simplex_bound_perturbation_multiplier ~= 0 then
        ekk_instance_:initialiseBound(SimplexAlgorithm.kPrimal, kSolvePhaseUnknown, perturb_bounds)
        ekk_instance_:initialiseNonbasicValueAndMove()
        ekk_instance_:computePrimal()
        ekk_instance_:computeSimplexPrimalInfeasible()
    end

    -- Check whether the time/iteration limit has been reached. First
    -- point at which a non-error return can occur
    if ekk_instance_:bailout() then return ekk_instance_:returnFromSolve(HighsStatus.kWarning) end

    -- Now to do some iterations!
    local num_primal_infeasibility = ekk_instance_.info_.num_primal_infeasibilities
    self.solve_phase = num_primal_infeasibility > 0 and kSolvePhase1 or kSolvePhase2
    if force_phase2 then
        -- Dual infeasibilities without cost perturbation involved
        -- fixed variables or were (at most) small, so can easily be
        -- removed by flips for and fixed variables shifts for the rest
        self.solve_phase = kSolvePhase2
        -- (HiGHS has a report here that is switched off: local_report = false)
    end
    if ekk_instance_:debugOkForSolve(algorithm, self.solve_phase) == HighsDebugStatus.kLogicalError then
        return ekk_instance_:returnFromSolve(HighsStatus.kError)
    end
    -- Resize the copy of scattered edge weights for backtracking
    vecResize(info.backtracking_basis_edge_weight_, self.num_tot)

    -- The major solving loop
    --
    -- Possibly write out the column header for iteration reports, and
    -- initialise records for primal correction reporting
    self:localReportIter(true)
    self:correctPrimal(true)
    while self.solve_phase ~= 0 do
        local it0 = ekk_instance_.iteration_count_
        -- When starting a new phase the (updated) primal objective function
        -- value isn't known. Indicate this so that when the value
        -- computed from scratch in rebuild() isn't checked against the
        -- updated value
        status.has_primal_objective_value = false
        if self.solve_phase == kSolvePhaseUnknown then
            -- Determine the number of primal infeasibilities, and hence the solve
            -- phase
            ekk_instance_:computeSimplexPrimalInfeasible()
            num_primal_infeasibility = ekk_instance_.info_.num_primal_infeasibilities
            self.solve_phase = num_primal_infeasibility > 0 and kSolvePhase1 or kSolvePhase2
            if info.backtracking_ then
                -- Backtracking
                ekk_instance_:initialiseCost(SimplexAlgorithm.kPrimal, self.solve_phase)
                ekk_instance_:initialiseNonbasicValueAndMove()
                -- Can now forget that we might have been backtracking
                info.backtracking_ = false
            end
        end
        if self.solve_phase == kSolvePhase1 then
            --
            -- Phase 1
            --
            -- solve_phase = kSolvePhase1 if the iteration or time limit has
            -- been reached
            --
            -- solve_phase = kSolvePhase2 if there are no primal infeasibilities
            --
            -- solve_phase = kSolvePhaseUnknown if backtracking
            --
            -- solve_phase = kSolvePhaseExit if primal infeasibility is
            -- detected, in which case model_status_ =
            -- HighsModelStatus::kInfeasible is set
            --
            -- solve_phase = kSolvePhaseTabooBasis is set if only basis change is
            -- taboo
            --
            -- solve_phase = kSolvePhaseError is set if an error occurs
            self:solvePhase1()
            info.primal_phase1_iteration_count = info.primal_phase1_iteration_count +
                (ekk_instance_.iteration_count_ - it0)
        elseif self.solve_phase == kSolvePhase2 then
            --
            -- Phase 2
            --
            -- solve_phase = kSolvePhaseOptimal if there are no dual
            -- infeasibilities
            --
            -- solve_phase = kSolvePhase1 if there are primal
            -- infeasibilities
            --
            -- solve_phase = kSolvePhase2 if the iteration or time limit has
            -- been reached
            --
            -- solve_phase = kSolvePhaseOptimalCleanup if, after removing bound
            -- shifts, there are primal infeasibilities to clean up
            --
            -- solve_phase = kSolvePhaseUnknown if backtracking
            --
            -- solve_phase = kSolvePhaseExit if primal unboundedness is
            -- detected, in which case model_status_ =
            -- HighsModelStatus::kUnbounded is set
            --
            -- solve_phase = kSolvePhaseTabooBasis is set if only basis change is
            -- taboo
            --
            -- solve_phase = kSolvePhaseError is set if an error occurs
            self:solvePhase2()
            info.primal_phase2_iteration_count = info.primal_phase2_iteration_count +
                (ekk_instance_.iteration_count_ - it0)
        else
            -- Should only be kSolvePhase1 or kSolvePhase2
            ekk_instance_.model_status_ = HighsModelStatus.kSolveError
            return ekk_instance_:returnFromSolve(HighsStatus.kError)
        end
        -- Return if bailing out from solve
        if ekk_instance_.solve_bailout_ then return ekk_instance_:returnFromSolve(HighsStatus.kWarning) end
        -- Can have all possible cases of solve_phase
        -- Look for scenarios when the major solving loop ends
        if self.solve_phase == kSolvePhaseTabooBasis then
            -- Only basis change is taboo so return HighsStatus::kWarning
            ekk_instance_.model_status_ = HighsModelStatus.kUnknown
            return ekk_instance_:returnFromSolve(HighsStatus.kWarning)
        end
        if self.solve_phase == kSolvePhaseError then
            -- Solver error so return HighsStatus::kError
            ekk_instance_.model_status_ = HighsModelStatus.kSolveError
            return ekk_instance_:returnFromSolve(HighsStatus.kError)
        end
        if self.solve_phase == kSolvePhaseExit then
            -- LP identified as not having an optimal solution
            --
            -- If infeasible, save the primal phase 1 dual values before
            -- they are overwritten with the duals for the original
            -- objective
            if ekk_instance_.model_status_ == HighsModelStatus.kInfeasible then
                local workDual = ekk_instance_.info_.workDual_
                local primal_phase1_dual = ekk_instance_.primal_phase1_dual_
                for i = 0, workDual.n - 1 do primal_phase1_dual[i] = workDual[i] end
                primal_phase1_dual.n = workDual.n
            end
            break
        end
        if self.solve_phase == kSolvePhaseOptimalCleanup then
            -- Primal infeasibilities after phase 2. Dual feasible with
            -- primal infeasibilities so use dual simplex to clean up
            break
        end
        -- If solve_phase == kSolvePhaseOptimal == 0 then major solving
        -- loop ends naturally since solve_phase is false
    end
    -- If bailing out, should have returned already
    if self.solve_phase == kSolvePhaseOptimal then ekk_instance_.model_status_ = HighsModelStatus.kOptimal end

    if self.solve_phase == kSolvePhaseOptimalCleanup then
        ekk_instance_:computePrimalObjectiveValue()
        -- Use dual to clean up. This almost always yields optimality,
        -- and shouldn't yield infeasibility - since the current point
        -- is dual feasible - but can yield
        -- unboundedness. Time/iteration limit return is, of course,
        -- possible, as are solver error
        local return_status = HighsStatus.kOk
        -- Switch off any bound perturbation
        local save_dual_simplex_cost_perturbation_multiplier = info.dual_simplex_cost_perturbation_multiplier
        info.dual_simplex_cost_perturbation_multiplier = 0
        local simplex_strategy = info.simplex_strategy
        info.simplex_strategy = H.kSimplexStrategyDualPlain
        local HEkkDual = H.HEkkDual
        if not HEkkDual then H.notPorted("HEkkDual") end
        local dual_solver = HEkkDual.new(ekk_instance_)
        local call_status = dual_solver:solve(true)
        dual_solver:releaseVectors() -- (port: the C++ frees them with the solver)
        -- Restore any bound perturbation
        info.dual_simplex_cost_perturbation_multiplier = save_dual_simplex_cost_perturbation_multiplier
        info.simplex_strategy = simplex_strategy
        return_status = H.interpretCallStatus(options.log_options, call_status, return_status, "HEkkDual::solve")
        -- Reset called_return_from_solve_ to be false, since it's
        -- called for this solve
        ekk_instance_.called_return_from_solve_ = false
        if return_status ~= HighsStatus.kOk then return ekk_instance_:returnFromSolve(return_status) end
        -- (HiGHS warns if optimality comes with primal or dual infeasibilities)
    end
    if ekk_instance_:debugOkForSolve(algorithm, self.solve_phase) == HighsDebugStatus.kLogicalError then
        return ekk_instance_:returnFromSolve(HighsStatus.kError)
    end
    return ekk_instance_:returnFromSolve(HighsStatus.kOk)
end

function HEkkPrimal:initialiseInstance()
    local ekk_instance_ = self.ekk_instance_
    -- Called in constructor for HEkkPrimal class
    self.analysis = ekk_instance_.analysis_

    self.num_col = ekk_instance_.lp_.num_col_
    self.num_row = ekk_instance_.lp_.num_row_
    self.num_tot = self.num_col + self.num_row
    local num_col, num_row, num_tot = self.num_col, self.num_row, self.num_tot

    -- Setup local vectors
    self.col_aq:setup(num_row)
    self.row_ep:setup(num_row)
    self.row_ap:setup(num_col)
    self.col_basic_feasibility_change:setup(num_row)
    self.row_basic_feasibility_change:setup(num_col)
    self.col_steepest_edge:setup(num_row)

    -- (ph1SorterR.reserve(num_row) and ph1SorterT.reserve(num_row): nothing to do)

    self.num_free_col = 0
    local workLower_, workUpper_ = ekk_instance_.info_.workLower_, ekk_instance_.info_.workUpper_
    for iCol = 0, num_tot - 1 do
        if workLower_[iCol] == -kHighsInf and workUpper_[iCol] == kHighsInf then
            -- Free column
            self.num_free_col = self.num_free_col + 1
        end
    end
    -- Set up the HSet instances, possibly using the internal error reporting and
    -- debug option
    local options_ = ekk_instance_.options_
    local debug = options_.highs_debug_level > H.kHighsDebugLevelCheap
    if self.num_free_col ~= 0 then
        self.nonbasic_free_col_set:setup(self.num_free_col, num_tot, options_.output_flag,
            options_.log_options.log_stream, debug)
    end
    -- Set up the hyper-sparse CHUZC data
    vecResize(self.hyper_chuzc_candidate, 1 + self.max_num_hyper_chuzc_candidates)
    vecResize(self.hyper_chuzc_measure, 1 + self.max_num_hyper_chuzc_candidates)
    self.hyper_chuzc_candidate_set:setup(self.max_num_hyper_chuzc_candidates, num_tot, options_.output_flag,
        options_.log_options.log_stream, debug)
end

function HEkkPrimal:initialiseSolve()
    local ekk_instance_ = self.ekk_instance_
    local options_ = ekk_instance_.options_
    -- Copy values of simplex solver options to dual simplex options
    self.primal_feasibility_tolerance = options_.primal_feasibility_tolerance
    self.dual_feasibility_tolerance = options_.dual_feasibility_tolerance
    self.objective_target = options_.objective_target

    ekk_instance_.status_.has_primal_objective_value = false
    ekk_instance_.status_.has_dual_objective_value = false

    ekk_instance_.model_status_ = HighsModelStatus.kNotset
    ekk_instance_.solve_bailout_ = false
    ekk_instance_.called_return_from_solve_ = false
    ekk_instance_.exit_algorithm_ = SimplexAlgorithm.kPrimal

    self.rebuild_reason = kRebuildReasonNo
    if not ekk_instance_.status_.has_dual_steepest_edge_weights then
        -- No dual weights to maintain, so ensure that the vectors are
        -- assigned since they are used around factorization and when
        -- setting up the backtracking information. ToDo Eliminate this
        -- opacity
        vecAssign(ekk_instance_.dual_edge_weight_, self.num_row, 1.0)
        vecResize(ekk_instance_.scattered_dual_edge_weight_, self.num_tot)
    end
    local edge_weight_strategy = options_.simplex_primal_edge_weight_strategy
    if edge_weight_strategy == H.kSimplexEdgeWeightStrategyChoose or
        edge_weight_strategy == H.kSimplexEdgeWeightStrategyDevex then
        -- By default, use Devex
        self.edge_weight_mode = EdgeWeightMode.kDevex
    elseif edge_weight_strategy == H.kSimplexEdgeWeightStrategyDantzig then
        self.edge_weight_mode = EdgeWeightMode.kDantzig
    else
        self.edge_weight_mode = EdgeWeightMode.kSteepestEdge
    end
    if self.edge_weight_mode == EdgeWeightMode.kDantzig then
        vecAssign(self.edge_weight_, self.num_tot, 1.0)
    elseif self.edge_weight_mode == EdgeWeightMode.kDevex then
        self:initialiseDevexFramework()
    elseif self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
        self:computePrimalSteepestEdgeWeights()
    end
end

function HEkkPrimal:solvePhase1()
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local status = ekk_instance_.status_
    -- When starting a new phase the (updated) primal objective function
    -- value isn't known. Indicate this so that when the value
    -- computed from scratch in build() isn't checked against the
    -- updated value
    status.has_primal_objective_value = false
    status.has_dual_objective_value = false
    -- Possibly bail out immediately if iteration limit is current value
    if ekk_instance_:bailout() then return end
    -- If there's no backtracking basis, save the initial basis in case of
    -- backtracking
    if not info.valid_backtracking_basis_ then ekk_instance_:putBacktrackingBasis() end

    -- Main solving structure
    while true do
        --
        -- Rebuild
        --
        -- solve_phase = kSolvePhaseError is set if the basis matrix is singular
        self:rebuild()
        if self.solve_phase == kSolvePhaseError then return end
        if self.solve_phase == kSolvePhaseUnknown then return end
        if ekk_instance_:bailout() then return end
        --
        -- solve_phase = kSolvePhase2 is set if no primal infeasibilities
        -- are found in rebuild(), in which case return for phase 2
        if self.solve_phase == kSolvePhase2 then break end

        while true do
            self:iterate()
            if ekk_instance_:bailout() then return end
            if self.solve_phase == kSolvePhaseError then return end
            if self.rebuild_reason ~= 0 then break end
        end
        -- If the data are fresh from rebuild() and no flips have
        -- occurred, possibly break out of the outer loop to see what's
        -- occurred
        local finished = status.has_fresh_rebuild and self.num_flip_since_rebuild == 0 and
            not ekk_instance_:rebuildRefactor(self.rebuild_reason)
        if finished and ekk_instance_:tabooBadBasisChange() then
            -- A bad basis change has had to be made taboo without any other
            -- basis changes or flips having been performed from a fresh
            -- rebuild. In other words, the only basis change that could be
            -- made is not permitted, so no definitive statement about the
            -- LP can be made.
            self.solve_phase = kSolvePhaseTabooBasis
            return
        end
        if finished then break end
    end
    -- If bailing out, should have returned already
    --
    -- Will only have accurate simplex info if moving to phase 2 - but
    -- should check primal feasibility and residual information if LP
    -- is primal infeasible
    if self:debugPrimalSimplex("End of solvePhase1") == HighsDebugStatus.kLogicalError then
        self.solve_phase = kSolvePhaseError
        return
    end
    if self.solve_phase == kSolvePhase1 then
        -- Determine whether primal infeasibility has been identified
        if self.variable_in < 0 then
            -- Optimal in phase 1, so should have primal infeasibilities
            if ekk_instance_.info_.bounds_shifted or ekk_instance_.info_.bounds_perturbed then
                -- Remove any bound shifts or perturbations and return to
                -- phase 1
                self:cleanup()
            else
                ekk_instance_.model_status_ = HighsModelStatus.kInfeasible
                self.solve_phase = kSolvePhaseExit
            end
        end
    end
    -- (if moving to phase 2 without allowing bound perturbation, HiGHS logs a warning)
end

function HEkkPrimal:solvePhase2()
    local ekk_instance_ = self.ekk_instance_
    local status = ekk_instance_.status_
    -- When starting a new phase the (updated) primal objective function
    -- value isn't known. Indicate this so that when the value
    -- computed from scratch in build() isn't checked against the
    -- updated value
    status.has_primal_objective_value = false
    status.has_dual_objective_value = false
    -- Possibly bail out immediately if iteration limit is current value
    if ekk_instance_:bailout() then return end
    self:phase2UpdatePrimal(true)

    -- If there's no backtracking basis Save the initial basis in case of
    -- backtracking
    if not ekk_instance_.info_.valid_backtracking_basis_ then ekk_instance_:putBacktrackingBasis() end

    -- Main solving structure
    while true do
        --
        -- Rebuild
        --
        -- solve_phase = kSolvePhaseError is set if the basis matrix is singular
        self:rebuild()
        if self.solve_phase == kSolvePhaseError then return end
        if self.solve_phase == kSolvePhaseUnknown then return end
        if ekk_instance_:bailout() then return end
        --
        -- solve_phase = kSolvePhase1 is set if primal infeasibilities
        -- are found in rebuild(), in which case return for phase 1
        if self.solve_phase == kSolvePhase1 then break end

        while true do
            self:iterate()
            if ekk_instance_:bailout() then return end
            if self.solve_phase == kSolvePhaseError then return end
            if self.rebuild_reason ~= 0 then break end
        end
        -- If the data are fresh from rebuild() and no flips have
        -- occurred, possibly break out of the outer loop to see what's
        -- occurred
        local finished = status.has_fresh_rebuild and self.num_flip_since_rebuild == 0 and
            not ekk_instance_:rebuildRefactor(self.rebuild_reason)
        if finished and ekk_instance_:tabooBadBasisChange() then
            -- A bad basis change has had to be made taboo without any other
            -- basis changes or flips having been performed from a fresh
            -- rebuild. In other words, the only basis change that could be
            -- made is not permitted, so no definitive statement about the
            -- LP can be made.
            self.solve_phase = kSolvePhaseTabooBasis
            return
        end
        if finished then break end
    end
    -- If bailing out, should have returned already
    if self:debugPrimalSimplex("End of solvePhase2") == HighsDebugStatus.kLogicalError then
        self.solve_phase = kSolvePhaseError
        return
    end
    if self.solve_phase == kSolvePhase1 then
        -- (HiGHS logs "primal-return-phase1")
    elseif self.variable_in == -1 then
        -- There is no candidate in CHUZC, even after rebuild so probably optimal
        --
        -- Remove any bound perturbations and see if basis is still primal feasible
        self:cleanup()
        if ekk_instance_.info_.num_primal_infeasibilities > 0 then
            -- There are primal infeasibilities, so consider performing dual
            -- simplex iterations to get primal feasibility
            self.solve_phase = kSolvePhaseOptimalCleanup
        else
            -- There are no primal infeasibilities so optimal!
            self.solve_phase = kSolvePhaseOptimal
            ekk_instance_.model_status_ = HighsModelStatus.kOptimal
            ekk_instance_:computeDualObjectiveValue() -- Why?
        end
    elseif self.row_out == kNoRowSought then
        -- CHUZR has not been performed - because the chosen reduced cost
        -- was unattractive when computed from scratch and no rebuild was
        -- required. This is very rare and should be handled otherwise
        --
        -- (HiGHS prints row_out and the solve number, and asserts)
    else
        -- No candidate in CHUZR
        --
        -- (HiGHS prints row_out if it is a row, and asserts that CHUZR found no row)
        --
        -- There is no candidate in CHUZR, so probably primal unbounded
        if ekk_instance_.info_.bounds_shifted or ekk_instance_.info_.bounds_perturbed then
            -- If the bounds have been shifted or perturbed, clean up and
            -- return
            self:cleanup()
            -- If there are primal infeasibilities, go back to phase 1
            if ekk_instance_.info_.num_primal_infeasibilities > 0 then self.solve_phase = kSolvePhase1 end
        else
            -- The bounds have not been perturbed, so primal unbounded
            self.solve_phase = kSolvePhaseExit
            -- Primal unbounded, so save primal ray
            self:savePrimalRay()
            -- Model status should be unset
            ekk_instance_.model_status_ = HighsModelStatus.kUnbounded
        end
    end
end

function HEkkPrimal:cleanup()
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    if not info.bounds_shifted and not info.bounds_perturbed then return end
    -- Remove perturbation and don't permit further perturbation
    ekk_instance_:initialiseBound(SimplexAlgorithm.kPrimal, self.solve_phase, false)
    ekk_instance_:initialiseNonbasicValueAndMove()
    info.allow_bound_perturbation = false
    -- (HiGHS has, commented out, a copy of the original baseValue for debugCleanup)
    --
    -- Compute the primal values
    ekk_instance_:computePrimal()
    -- Compute the primal infeasibilities
    ekk_instance_:computeSimplexPrimalInfeasible()

    -- Compute the primal objective value
    ekk_instance_:computePrimalObjectiveValue()
    -- Now that there's a new primal_objective_value, reset the updated
    -- value
    info.updated_primal_objective_value = info.primal_objective_value

    --  if (!info.run_quiet) {
    -- Report the dual infeasibilities
    ekk_instance_:computeSimplexDualInfeasible()
    -- In phase 1, report the simplex LP dual infeasibilities
    -- In phase 2, report the simplex dual infeasibilities (known)
    self:reportRebuild(kRebuildReasonCleanup)
end

function HEkkPrimal:rebuild()
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local status = ekk_instance_.status_
    -- Clear taboo flag from any bad basis changes
    ekk_instance_:clearBadBasisChangeTabooFlag()

    -- Record whether the update objective value should be tested. If
    -- the objective value is known, then the updated objective value
    -- should be correct - once the correction due to recomputing the
    -- dual values has been applied.
    --
    -- Note that computePrimalObjectiveValue sets
    -- has_primal_objective_value
    --
    -- Have to do this before INVERT, as this permutes the indices of
    -- basic variables, and baseValue only corresponds to the new
    -- ordering once computePrimal has been called
    local check_updated_objective_value = status.has_primal_objective_value
    local previous_primal_objective_value = -kHighsInf
    if check_updated_objective_value then
        previous_primal_objective_value = info.updated_primal_objective_value
    end

    -- Decide whether refactorization should be performed
    local refactor_basis_matrix = ekk_instance_:rebuildRefactor(self.rebuild_reason)

    -- Take a local copy of the rebuild reason and then reset the global value
    local local_rebuild_reason = self.rebuild_reason
    self.rebuild_reason = kRebuildReasonNo
    if refactor_basis_matrix then
        -- Get a nonsingular inverse if possible. One of three things
        -- happens: Current basis is nonsingular; Current basis is
        -- singular and last nonsingular basis is refactorized as
        -- nonsingular - or found singular. Latter is code failure.
        if not ekk_instance_:getNonsingularInverse(self.solve_phase) then
            self.solve_phase = kSolvePhaseError
            return
        end
        -- Record the synthetic clock for INVERT, and zero it for UPDATE
        ekk_instance_:resetSyntheticClock()
    end
    if not ekk_instance_.status_.has_ar_matrix then
        -- Don't have the row-wise matrix, so reinitialise it
        --
        -- Should only happen when backtracking
        ekk_instance_:initialisePartitionedRowwiseMatrix()
    end

    if info.backtracking_ then
        -- If backtracking, may change phase, so drop out
        self.solve_phase = kSolvePhaseUnknown
        return
    end

    ekk_instance_:computePrimal()
    if self.solve_phase == kSolvePhase2 then
        local correct_primal_ok = self:correctPrimal()
    end
    self:getBasicPrimalInfeasibility()
    if info.num_primal_infeasibilities > 0 then
        -- Primal infeasibilities so should be in phase 1
        if self.solve_phase == kSolvePhase2 then
            -- (HiGHS logs "HEkkPrimal::rebuild switching back to phase 1 from phase 2")
            self.solve_phase = kSolvePhase1
        end
        self:phase1ComputeDual()
    else
        -- No primal infeasibilities so in phase 2. Reset costs if was
        -- previously in phase 1
        if self.solve_phase == kSolvePhase1 then
            ekk_instance_:initialiseCost(SimplexAlgorithm.kPrimal, self.solve_phase)
            self.solve_phase = kSolvePhase2
        end
        ekk_instance_:computeDual()
    end
    ekk_instance_:computeSimplexDualInfeasible()
    ekk_instance_:computePrimalObjectiveValue()
    if check_updated_objective_value then
        -- Apply the objective value correction due to computing primal
        -- values from scratch.
        local primal_objective_value_correction = info.primal_objective_value - previous_primal_objective_value
        info.updated_primal_objective_value = info.updated_primal_objective_value + primal_objective_value_correction
    end
    -- Now that there's a new dual_objective_value, reset the updated
    -- value
    info.updated_primal_objective_value = info.primal_objective_value

    self:reportRebuild(local_rebuild_reason)

    -- Record the synthetic clock for INVERT, and zero it for UPDATE
    ekk_instance_:resetSyntheticClock()

    -- Determine whether to use hyper-sparse CHUZC
    if self.solve_phase == kSolvePhase1 then
        self.use_hyper_chuzc = false
    else
        self.use_hyper_chuzc = false -- true;
    end
    self:hyperChooseColumnClear()

    self.num_flip_since_rebuild = 0
    -- Data are fresh from rebuild
    status.has_fresh_rebuild = true
end

function HEkkPrimal:iterate()
    local ekk_instance_ = self.ekk_instance_
    local from_check_iter = 15
    local to_check_iter = from_check_iter + 10
    if ekk_instance_.debug_solve_report_ then
        ekk_instance_.debug_iteration_report_ = ekk_instance_.iteration_count_ >= from_check_iter and
            ekk_instance_.iteration_count_ <= to_check_iter
        -- (HiGHS prints the iteration if it is reported)
    end

    if self:debugPrimalSimplex("Before iteration") == HighsDebugStatus.kLogicalError then
        self.solve_phase = kSolvePhaseError
        return
    end
    -- Initialise row_out so that aborting iteration before CHUZR due to
    -- numerical test of chosen reduced cost can be spotted - and
    -- eliminates the unassigned read that can occur when the first
    -- iteration is aborted in primal clean-up
    self.row_out = kNoRowSought
    -- Perform CHUZC
    --
    self:chuzc()
    if self.variable_in == -1 then
        self.rebuild_reason = kRebuildReasonPossiblyOptimal
        return
    end

    -- Perform FTRAN - and dual value cross-check to decide whether to use the
    -- variable
    --
    -- rebuild_reason = kRebuildReasonPossiblySingularBasis is set if
    -- numerical trouble is detected
    if not self:useVariableIn() then return end

    -- Perform CHUZR
    if self.solve_phase == kSolvePhase1 then
        self:phase1ChooseRow()
        if self.row_out == kNoRowChosen then
            -- (HiGHS logs "Primal phase 1 choose row failed")
            self.solve_phase = kSolvePhaseError
            return
        end
    else
        self:chooseRow()
    end

    -- Consider whether to perform a bound swap - either because it's
    -- shorter than the pivoting step or, in the case of Phase 1,
    -- because it's cheaper than pivoting - which may be questionable
    --
    -- rebuild_reason = kRebuildReasonPossiblyPrimalUnbounded is set
    -- in phase 2 if there's no pivot or bound swap. In phase 1 there is
    -- always a pivot at this stage since row_out < 0 is trapped (above)
    -- as an error.
    self:considerBoundSwap()
    if self.rebuild_reason == kRebuildReasonPossiblyPrimalUnbounded then return end

    if self.row_out >= 0 then
        --
        -- Perform unit BTRAN and PRICE to get pivotal row - and do a
        -- numerical check.
        --
        -- rebuild_reason = kRebuildReasonPossiblySingularBasis is set
        -- if numerical trouble is detected
        self:assessPivot()
        if self.rebuild_reason ~= 0 then return end
    end

    if self:isBadBasisChange() then return end

    -- Any pivoting is numerically acceptable, so perform update.
    --
    -- rebuild_reason =
    -- kRebuildReasonPrimalInfeasibleInPrimalSimplex is set if a
    -- primal infeasibility is found in phase 2
    --
    -- rebuild_reason = kRebuildReasonPossiblyPhase1Feasible is set in
    -- phase 1 if the number of primal infeasibilities is reduced to
    -- zero
    --
    -- rebuild_reason = kRebuildReasonUpdateLimitReached is set in
    -- either phase if the update count reaches the limit!
    --
    -- rebuild_reason = kRebuildReasonSyntheticClockSaysInvert is
    -- set in updateFactor() if it is considered to be more efficient to
    -- reinvert.
    self:update()
    -- Force rebuild if there are no infeasibilities in phase 1
    if ekk_instance_.info_.num_primal_infeasibilities == 0 and self.solve_phase == kSolvePhase1 then
        self.rebuild_reason = kRebuildReasonPossiblyPhase1Feasible
    end

    -- (HiGHS checks here that rebuild_reason is one of those that update() can set, and prints it if not)
end

function HEkkPrimal:chuzc()
    local ekk_instance_ = self.ekk_instance_
    local workDual = ekk_instance_.info_.workDual_
    ekk_instance_:applyTabooVariableIn(workDual, 0)
    if self.use_hyper_chuzc then
        -- Perform hyper-sparse CHUZC and then check result using full CHUZC
        if not self.done_next_chuzc then self:chooseColumn(true) end
        local check_hyper_chuzc = true
        if check_hyper_chuzc then
            local hyper_sparse_variable_in = self.variable_in
            self:chooseColumn(false)
            local hyper_sparse_measure = 0
            if hyper_sparse_variable_in >= 0 then
                local squared_dual_infeasibility = workDual[hyper_sparse_variable_in] *
                    workDual[hyper_sparse_variable_in]
                hyper_sparse_measure = squared_dual_infeasibility / self.edge_weight_[hyper_sparse_variable_in]
            end
            local measure = 0
            if self.variable_in >= 0 then
                local squared_dual_infeasibility = workDual[self.variable_in] * workDual[self.variable_in]
                measure = squared_dual_infeasibility / self.edge_weight_[self.variable_in]
            end
            local abs_measure_error = abs(hyper_sparse_measure - measure)
            local measure_error = abs_measure_error > 1e-12

            -- todo this fails on some rarer occasions, e.g. on glass4
            self.variable_in = hyper_sparse_variable_in
        end
    else
        self:chooseColumn(false)
    end
    ekk_instance_:unapplyTabooVariableIn(workDual)
end

function HEkkPrimal:chooseColumn(hyper_sparse)
    if hyper_sparse == nil then hyper_sparse = false end
    local ekk_instance_ = self.ekk_instance_
    local nonbasicMove = ekk_instance_.basis_.nonbasicMove_
    local workDual = ekk_instance_.info_.workDual_
    local edge_weight_ = self.edge_weight_
    local dual_feasibility_tolerance = self.dual_feasibility_tolerance
    local best_measure = 0
    self.variable_in = -1

    local local_use_hyper_chuzc = hyper_sparse
    -- Consider nonbasic free columns first
    local num_nonbasic_free_col = self.nonbasic_free_col_set:count()
    if local_use_hyper_chuzc then
        if not self.initialise_hyper_chuzc then self:hyperChooseColumn() end
        if self.initialise_hyper_chuzc then
            self.num_hyper_chuzc_candidates = 0
            if num_nonbasic_free_col ~= 0 then
                local nonbasic_free_col_set_entry = self.nonbasic_free_col_set:entry()
                for ix = 0, num_nonbasic_free_col - 1 do
                    local iCol = nonbasic_free_col_set_entry[ix]
                    local dual_infeasibility = abs(workDual[iCol])
                    if dual_infeasibility > dual_feasibility_tolerance then
                        local measure = dual_infeasibility * dual_infeasibility / edge_weight_[iCol]
                        self.num_hyper_chuzc_candidates = H.addToDecreasingHeap(self.num_hyper_chuzc_candidates,
                            self.max_num_hyper_chuzc_candidates, self.hyper_chuzc_measure,
                            self.hyper_chuzc_candidate, measure, iCol)
                    end
                end
            end
            -- Now look at other columns
            for iCol = 0, self.num_tot - 1 do
                local dual_infeasibility = -nonbasicMove[iCol] * workDual[iCol]
                if dual_infeasibility > dual_feasibility_tolerance then
                    local measure = dual_infeasibility * dual_infeasibility / edge_weight_[iCol]
                    self.num_hyper_chuzc_candidates = H.addToDecreasingHeap(self.num_hyper_chuzc_candidates,
                        self.max_num_hyper_chuzc_candidates, self.hyper_chuzc_measure, self.hyper_chuzc_candidate,
                        measure, iCol)
                end
            end
            -- Sort the heap
            H.sortDecreasingHeap(self.num_hyper_chuzc_candidates, self.hyper_chuzc_measure,
                self.hyper_chuzc_candidate)
            self.initialise_hyper_chuzc = false
            -- Choose the first entry - if there is one
            if self.num_hyper_chuzc_candidates ~= 0 then
                self.variable_in = self.hyper_chuzc_candidate[1]
                best_measure = self.hyper_chuzc_measure[1]
                self.max_hyper_chuzc_non_candidate_measure =
                    self.hyper_chuzc_measure[self.num_hyper_chuzc_candidates]
            end
        end
    else
        -- Choose any attractive nonbasic free column
        if num_nonbasic_free_col ~= 0 then
            local nonbasic_free_col_set_entry = self.nonbasic_free_col_set:entry()
            for ix = 0, num_nonbasic_free_col - 1 do
                local iCol = nonbasic_free_col_set_entry[ix]
                local dual_infeasibility = abs(workDual[iCol])
                if dual_infeasibility > dual_feasibility_tolerance and
                    dual_infeasibility * dual_infeasibility > best_measure * edge_weight_[iCol] then
                    self.variable_in = iCol
                    best_measure = dual_infeasibility * dual_infeasibility / edge_weight_[iCol]
                end
            end
        end
        -- Now look at other columns
        local variable_in = self.variable_in
        for iCol = 0, self.num_tot - 1 do
            local dual_infeasibility = -nonbasicMove[iCol] * workDual[iCol]
            if dual_infeasibility > dual_feasibility_tolerance and
                dual_infeasibility * dual_infeasibility > best_measure * edge_weight_[iCol] then
                variable_in = iCol
                best_measure = dual_infeasibility * dual_infeasibility / edge_weight_[iCol]
            end
        end
        self.variable_in = variable_in
    end
end

function HEkkPrimal:useVariableIn()
    -- rebuild_reason = kRebuildReasonPossiblySingularBasis is set if
    -- numerical trouble is detected
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local workDual = info.workDual_
    local variable_in = self.variable_in
    local updated_theta_dual = workDual[variable_in]
    -- Determine the move direction - can't use nonbasicMove_[variable_in]
    -- due to free columns
    self.move_in = updated_theta_dual > 0 and -1 or 1
    -- Unless the variable is free, nonbasicMove[variable_in] should be the same
    -- as move_in
    --
    -- FTRAN
    --
    -- Compute pivot column
    ekk_instance_:pivotColumnFtran(variable_in, self.col_aq)
    -- Compute the dual for the pivot column and compare it with the
    -- updated value
    local computed_theta_dual = ekk_instance_:computeDualForTableauColumn(variable_in, self.col_aq)
    ekk_instance_:debugUpdatedDual(updated_theta_dual, computed_theta_dual)
    -- Feed in the computed dual value.
    --
    -- The sum of dual infeasibilities (and maybe max dual
    -- infeasibility) will be wrong, but there's a big tolerance on
    -- this in debugSimplex. Have to be careful (below) if the computed
    -- dual value is no longer a dual infeasibility
    info.workDual_[variable_in] = computed_theta_dual
    -- Reassign theta_dual to be the computed value
    self.theta_dual = info.workDual_[variable_in]
    -- Determine whether theta_dual is too small or has changed sign
    local theta_dual_small = abs(self.theta_dual) <= self.dual_feasibility_tolerance
    local theta_dual_sign_error = updated_theta_dual * computed_theta_dual <= 0

    -- If theta_dual is small, then it's no longer a dual infeasibility,
    -- so reduce the number of dual infeasibilities. Otherwise an error
    -- is identified in debugSimplex
    if theta_dual_small then
        ekk_instance_.info_.num_dual_infeasibilities = ekk_instance_.info_.num_dual_infeasibilities - 1
    end
    if theta_dual_small or theta_dual_sign_error then
        -- The computed dual is small or has a sign error, so don't use it
        --
        -- (HiGHS logs the chosen variable and its computed and updated duals)
        --
        -- If a significant computed dual has sign error, consider reinverting
        if not theta_dual_small and info.update_count > 0 then
            self.rebuild_reason = kRebuildReasonPossiblySingularBasis
        end
        self:hyperChooseColumnClear()
        return false
    end
    return true
end

function HEkkPrimal:phase1ChooseRow()
    local info = self.ekk_instance_.info_
    local baseLower = info.baseLower_
    local baseUpper = info.baseUpper_
    local baseValue = info.baseValue_
    local col_aq = self.col_aq
    local col_aq_array, col_aq_index = col_aq.array, col_aq.index
    local num_row = self.num_row
    local move_in = self.move_in
    local primal_feasibility_tolerance = self.primal_feasibility_tolerance
    local ph1SorterR, ph1SorterT = self.ph1SorterR, self.ph1SorterT
    -- Collect phase 1 theta lists
    --

    local dPivotTol = info.update_count < 10 and 1e-9 or (info.update_count < 20 and 1e-8 or 1e-7)
    vecClear(ph1SorterR)
    vecClear(ph1SorterT)
    for i = 0, col_aq.count - 1 do
        local iRow = col_aq_index[i]
        local dAlpha = col_aq_array[iRow] * move_in

        -- When the basic variable x[i] decrease
        if dAlpha > dPivotTol then
            -- Whether it can become feasible by going below its upper bound
            if baseValue[iRow] > baseUpper[iRow] + primal_feasibility_tolerance then
                local dFeasTheta = (baseValue[iRow] - baseUpper[iRow] - primal_feasibility_tolerance) / dAlpha
                vecPush(ph1SorterR, { first = dFeasTheta, second = iRow })
                vecPush(ph1SorterT, { first = dFeasTheta, second = iRow })
            end
            -- Whether it can become infeasible (again) by going below its
            -- lower bound
            if baseValue[iRow] > baseLower[iRow] - primal_feasibility_tolerance and baseLower[iRow] > -kHighsInf then
                local dRelaxTheta = (baseValue[iRow] - baseLower[iRow] + primal_feasibility_tolerance) / dAlpha
                local dTightTheta = (baseValue[iRow] - baseLower[iRow]) / dAlpha
                vecPush(ph1SorterR, { first = dRelaxTheta, second = iRow - num_row })
                vecPush(ph1SorterT, { first = dTightTheta, second = iRow - num_row })
            end
        end

        -- When the basic variable x[i] increase
        if dAlpha < -dPivotTol then
            -- Whether it can become feasible by going above its lower bound
            if baseValue[iRow] < baseLower[iRow] - primal_feasibility_tolerance then
                local dFeasTheta = (baseValue[iRow] - baseLower[iRow] + primal_feasibility_tolerance) / dAlpha
                vecPush(ph1SorterR, { first = dFeasTheta, second = iRow - num_row })
                vecPush(ph1SorterT, { first = dFeasTheta, second = iRow - num_row })
            end
            -- Whether it can become infeasible (again) by going above its
            -- upper bound
            if baseValue[iRow] < baseUpper[iRow] + primal_feasibility_tolerance and baseUpper[iRow] < kHighsInf then
                local dRelaxTheta = (baseValue[iRow] - baseUpper[iRow] - primal_feasibility_tolerance) / dAlpha
                local dTightTheta = (baseValue[iRow] - baseUpper[iRow]) / dAlpha
                vecPush(ph1SorterR, { first = dRelaxTheta, second = iRow })
                vecPush(ph1SorterT, { first = dTightTheta, second = iRow })
            end
        end
    end

    -- When there are no candidates at all, we can leave it here
    if ph1SorterR.n == 0 then
        self.row_out = kNoRowChosen
        self.variable_out = -1
        return
    end

    -- Now sort the relaxed theta to find the final break point. TODO:
    -- Consider partial sort. Or heapify [O(n)] and then pop k points
    -- [kO(log(n))].

    sortPairs(ph1SorterR)
    local dMaxTheta = ph1SorterR[0].first
    local dGradient = abs(self.theta_dual)
    for i = 0, ph1SorterR.n - 1 do
        local candidate = ph1SorterR[i]
        local dMyTheta = candidate.first
        local index = candidate.second
        local iRow = index >= 0 and index or index + num_row
        dGradient = dGradient - abs(col_aq_array[iRow])
        -- Stop when the gradient start to decrease
        if dGradient <= 0 then break end
        dMaxTheta = dMyTheta
    end

    -- Find out the biggest possible alpha for pivot
    sortPairs(ph1SorterT)
    local dMaxAlpha = 0.0
    local iLast = ph1SorterT.n
    for i = 0, ph1SorterT.n - 1 do
        local dMyTheta = ph1SorterT[i].first
        local index = ph1SorterT[i].second
        local iRow = index >= 0 and index or index + num_row
        local dAbsAlpha = abs(col_aq_array[iRow])
        -- Stop when the theta is too large
        if dMyTheta > dMaxTheta then
            iLast = i
            break
        end
        -- Update the maximal possible alpha
        if dMaxAlpha < dAbsAlpha then dMaxAlpha = dAbsAlpha end
    end

    -- Finally choose a pivot with good enough alpha, working backwards
    self.row_out = kNoRowChosen
    self.variable_out = -1
    self.move_out = 0
    for i = iLast, 1, -1 do
        local index = ph1SorterT[i - 1].second
        local iRow = index >= 0 and index or index + num_row
        local dAbsAlpha = abs(col_aq_array[iRow])
        if dAbsAlpha > dMaxAlpha * 0.1 then
            self.row_out = iRow
            self.move_out = index >= 0 and 1 or -1
            break
        end
    end
end

function HEkkPrimal:chooseRow()
    local info = self.ekk_instance_.info_
    local baseLower = info.baseLower_
    local baseUpper = info.baseUpper_
    local baseValue = info.baseValue_
    local col_aq = self.col_aq
    local col_aq_array, col_aq_index = col_aq.array, col_aq.index
    local move_in = self.move_in
    local primal_feasibility_tolerance = self.primal_feasibility_tolerance
    -- Initialize
    local row_out = kNoRowChosen

    -- Choose row pass 1
    local alphaTol = info.update_count < 10 and 1e-9 or (info.update_count < 20 and 1e-8 or 1e-7)

    local relaxTheta = 1e100
    local relaxSpace
    for i = 0, col_aq.count - 1 do
        local iRow = col_aq_index[i]
        local alpha = col_aq_array[iRow] * move_in
        if alpha > alphaTol then
            relaxSpace = baseValue[iRow] - baseLower[iRow] + primal_feasibility_tolerance
            if relaxSpace < relaxTheta * alpha then relaxTheta = relaxSpace / alpha end
        elseif alpha < -alphaTol then
            relaxSpace = baseValue[iRow] - baseUpper[iRow] - primal_feasibility_tolerance
            if relaxSpace > relaxTheta * alpha then relaxTheta = relaxSpace / alpha end
        end
    end

    local bestAlpha = 0
    for i = 0, col_aq.count - 1 do
        local iRow = col_aq_index[i]
        local alpha = col_aq_array[iRow] * move_in
        if alpha > alphaTol then
            -- Positive pivotal column entry
            local tightSpace = baseValue[iRow] - baseLower[iRow]
            if tightSpace < relaxTheta * alpha then
                if bestAlpha < alpha then
                    bestAlpha = alpha
                    row_out = iRow
                end
            end
        elseif alpha < -alphaTol then
            -- Negative pivotal column entry
            local tightSpace = baseValue[iRow] - baseUpper[iRow]
            if tightSpace > relaxTheta * alpha then
                if bestAlpha < -alpha then
                    bestAlpha = -alpha
                    row_out = iRow
                end
            end
        end
    end
    self.row_out = row_out
end

function HEkkPrimal:considerBoundSwap()
    local info = self.ekk_instance_.info_
    local workLower = info.workLower_
    local workUpper = info.workUpper_
    local baseLower = info.baseLower_
    local baseUpper = info.baseUpper_
    local workValue = info.workValue_
    local baseValue = info.baseValue_
    local row_out = self.row_out

    -- Compute the primal theta and see if we should have done a bound
    -- flip instead
    if row_out == kNoRowChosen then
        -- No binding ratio in CHUZR, so flip or unbounded
        self.theta_primal = self.move_in * kHighsInf
        self.move_out = 0
    else
        -- Determine the step to the leaving bound
        --
        self.alpha_col = self.col_aq.array[row_out]
        -- In Phase 1, move_out depends on whether the leaving variable is
        -- becoming feasible - moves up to lower (down to upper) - or
        -- remaining feasible - moves down to lower (up to upper) - so
        -- can't be set so easily as in phase 2
        if self.solve_phase == kSolvePhase2 then self.move_out = self.alpha_col * self.move_in > 0 and -1 or 1 end
        self.theta_primal = 0
        if self.move_out == 1 then
            self.theta_primal = (baseValue[row_out] - baseUpper[row_out]) / self.alpha_col
        else
            self.theta_primal = (baseValue[row_out] - baseLower[row_out]) / self.alpha_col
        end
    end

    -- Look to see if there is a bound flip
    local flipped = false
    local variable_in = self.variable_in
    local lower_in = workLower[variable_in]
    local upper_in = workUpper[variable_in]
    self.value_in = workValue[variable_in] + self.theta_primal
    if self.move_in > 0 then
        if self.value_in > upper_in + self.primal_feasibility_tolerance then
            flipped = true
            self.row_out = kNoRowChosen
            self.value_in = upper_in
            self.theta_primal = upper_in - lower_in
        end
    else
        if self.value_in < lower_in - self.primal_feasibility_tolerance then
            flipped = true
            self.row_out = kNoRowChosen
            self.value_in = lower_in
            self.theta_primal = lower_in - upper_in
        end
    end
    local pivot_or_flipped = self.row_out >= 0 or flipped
    if self.solve_phase == kSolvePhase2 then
        -- Check for possible unboundedness
        if not pivot_or_flipped then
            self.rebuild_reason = kRebuildReasonPossiblyPrimalUnbounded
            return
        end
    end
    -- Check for possible error
end

function HEkkPrimal:assessPivot()
    local ekk_instance_ = self.ekk_instance_
    -- Record the pivot entry
    self.alpha_col = self.col_aq.array[self.row_out]
    self.variable_out = ekk_instance_.basis_.basicIndex_[self.row_out]

    -- Compute the tableau row
    --
    -- BTRAN
    --
    -- Compute unit BTran for tableau row and FT update
    ekk_instance_:unitBtran(self.row_out, self.row_ep)
    --
    -- PRICE
    --
    local quad_precision = false
    ekk_instance_:tableauRowPrice(quad_precision, self.row_ep, self.row_ap)

    -- Checks row-wise pivot against column-wise pivot for
    -- numerical trouble
    --
    -- rebuild_reason = kRebuildReasonPossiblySingularBasis is set if
    -- numerical trouble is detected
    self:updateVerify()
end

function HEkkPrimal:update()
    local ekk_instance_ = self.ekk_instance_
    -- Perform update operations that are independent of phase
    local info = ekk_instance_.info_
    local flipped = self.row_out < 0
    if flipped then
        self.variable_out = self.variable_in
        self.alpha_col = 0
        self.numericalTrouble = 0
        info.workValue_[self.variable_in] = self.value_in
        ekk_instance_.basis_.nonbasicMove_[self.variable_in] = -self.move_in
    else
        -- Adjust perturbation if leaving equation
        self:adjustPerturbedEquationOut()
    end

    -- Start hyper-sparse CHUZC, that takes place through phase1Update()
    self:hyperChooseColumnStart()

    if self.solve_phase == kSolvePhase1 then
        -- Update primal values
        self:phase1UpdatePrimal()

        -- Update the duals with respect to feasibility changes
        self:basicFeasibilityChangeUpdateDual()

        -- For hyper-sparse CHUZC, analyse the duals that have just changed
        self:hyperChooseColumnBasicFeasibilityChange()
    else
        -- Update primal values, and identify any infeasibilities
        --
        -- rebuild_reason =
        -- kRebuildReasonPrimalInfeasibleInPrimalSimplex is set if a
        -- primal infeasibility is found
        self:phase2UpdatePrimal()
    end

    if flipped then
        info.primal_bound_swap = info.primal_bound_swap + 1
        ekk_instance_:invalidateDualInfeasibilityRecord()
        self:iterationAnalysis()
        self:localReportIter()
        self.num_flip_since_rebuild = self.num_flip_since_rebuild + 1
        -- Update the synthetic clock for UPDATE
        ekk_instance_.total_synthetic_tick_ = ekk_instance_.total_synthetic_tick_ + self.col_aq.synthetic_tick
        return
    end

    -- Now set the value of the entering variable
    info.baseValue_[self.row_out] = self.value_in
    -- Consider whether the entering value is feasible and, if not, take
    -- action
    --
    -- rebuild_reason =
    -- kRebuildReasonPrimalInfeasibleInPrimalSimplex is set in
    -- phase 2 if a primal infeasibility is found
    self:considerInfeasibleValueIn()

    -- Update the dual values
    self.theta_dual = info.workDual_[self.variable_in]
    self:updateDual()

    -- Update any non-unit primal edge weights
    if self.edge_weight_mode == EdgeWeightMode.kDevex then
        self:updateDevex()
    elseif self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
        self:debugPrimalSteepestEdgeWeights("before update")
        self:updatePrimalSteepestEdgeWeights()
    end

    -- If entering column was nonbasic free, remove it from the set
    self:removeNonbasicFreeColumn()

    -- For hyper-sparse CHUZC, analyse the duals and weights that have
    -- just changed
    self:hyperChooseColumnDualChange()

    if ekk_instance_.status_.has_dual_steepest_edge_weights then
        ekk_instance_:devDebugDualSteepestEdgeWeights("before update")
        self:updateDualSteepestEdgeWeights()
    end
    -- Perform pivoting
    --
    -- Transform the vectors used in updateFactor if the simplex NLA involves
    -- scaling
    ekk_instance_:transformForUpdate(self.col_aq, self.row_ep, self.variable_in, self.row_out)
    --
    -- Update the sets of indices of basic and nonbasic variables
    ekk_instance_:updatePivots(self.variable_in, self.row_out, self.move_out)
    --
    -- Update the invertible representation of the basis matrix
    self.rebuild_reason = ekk_instance_:updateFactor(self.col_aq, self.row_ep, self.row_out, self.rebuild_reason)

    if ekk_instance_.status_.has_dual_steepest_edge_weights then
        ekk_instance_:devDebugDualSteepestEdgeWeights("after  update")
    end
    if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
        self:debugPrimalSteepestEdgeWeights("after update")
    end
    --
    -- Update the row-wise representation of the nonbasic columns
    ekk_instance_:updateMatrix(self.variable_in, self.variable_out)
    if info.update_count >= info.update_limit then self.rebuild_reason = kRebuildReasonUpdateLimitReached end

    -- Update the iteration count
    ekk_instance_.iteration_count_ = ekk_instance_.iteration_count_ + 1

    -- Reset the devex when there are too many errors
    if self.edge_weight_mode == EdgeWeightMode.kDevex and self.num_bad_devex_weight_ > H.kAllowedNumBadDevexWeight then
        self:initialiseDevexFramework()
    end

    -- Report on the iteration
    self:iterationAnalysis()
    self:localReportIter()

    -- Update the synthetic clock for UPDATE
    ekk_instance_.total_synthetic_tick_ = ekk_instance_.total_synthetic_tick_ + self.col_aq.synthetic_tick
    ekk_instance_.total_synthetic_tick_ = ekk_instance_.total_synthetic_tick_ + self.row_ep.synthetic_tick

    -- Perform hyper-sparse CHUZC
    self:hyperChooseColumn()
end

function HEkkPrimal:hyperChooseColumn()
    if not self.use_hyper_chuzc then return end
    if self.initialise_hyper_chuzc then return end
    local ekk_instance_ = self.ekk_instance_
    local nonbasicMove = ekk_instance_.basis_.nonbasicMove_
    local nonbasicFlag = ekk_instance_.basis_.nonbasicFlag_
    local workDual = ekk_instance_.info_.workDual_
    local edge_weight_ = self.edge_weight_
    local best_measure = self.max_changed_measure_value
    self.variable_in = -1
    if self.max_changed_measure_column >= 0 then
        -- Use max_changed_measure_column if it is well defined and has
        -- nonzero dual. It may have been zeroed because it is taboo
        if workDual[self.max_changed_measure_column] ~= 0 then self.variable_in = self.max_changed_measure_column end
    end
    local consider_nonbasic_free_column = self.nonbasic_free_col_set:count() ~= 0
    if self.num_hyper_chuzc_candidates ~= 0 then
        for iEntry = 1, self.num_hyper_chuzc_candidates do
            local iCol = self.hyper_chuzc_candidate[iEntry]
            if nonbasicFlag[iCol] ~= kNonbasicFlagFalse then
                -- Assess any dual infeasibility
                local dual_infeasibility = -nonbasicMove[iCol] * workDual[iCol]
                if consider_nonbasic_free_column then
                    if self.nonbasic_free_col_set:in_(iCol) then dual_infeasibility = abs(workDual[iCol]) end
                end
                if dual_infeasibility > self.dual_feasibility_tolerance then
                    if dual_infeasibility * dual_infeasibility > best_measure * edge_weight_[iCol] then
                        best_measure = dual_infeasibility * dual_infeasibility / edge_weight_[iCol]
                        self.variable_in = iCol
                    end
                end
            end
        end
    end
    if self.variable_in ~= self.max_changed_measure_column then
        self.max_hyper_chuzc_non_candidate_measure = stdmax(self.max_changed_measure_value,
            self.max_hyper_chuzc_non_candidate_measure)
    end
    if best_measure >= self.max_hyper_chuzc_non_candidate_measure then
        -- Candidate is at least as good as any unknown column, so accept it
        self.done_next_chuzc = true
    else
        -- Candidate isn't as good as best unknown column, so do a full CHUZC
        -- Shouldn't claim to have done the next CHUZC
        self.done_next_chuzc = false
        self.initialise_hyper_chuzc = true
    end
end

function HEkkPrimal:hyperChooseColumnStart()
    self.max_changed_measure_value = 0
    self.max_changed_measure_column = -1
    self.done_next_chuzc = false
end

function HEkkPrimal:hyperChooseColumnClear()
    self.initialise_hyper_chuzc = self.use_hyper_chuzc
    self.max_hyper_chuzc_non_candidate_measure = -1
    self.done_next_chuzc = false
end

function HEkkPrimal:hyperChooseColumnChangedInfeasibility(infeasibility, iCol)
    local edge_weight_ = self.edge_weight_
    if infeasibility * infeasibility > self.max_changed_measure_value * edge_weight_[iCol] then
        self.max_hyper_chuzc_non_candidate_measure = stdmax(self.max_changed_measure_value,
            self.max_hyper_chuzc_non_candidate_measure)
        self.max_changed_measure_value = infeasibility * infeasibility / edge_weight_[iCol]
        self.max_changed_measure_column = iCol
    elseif infeasibility * infeasibility > self.max_hyper_chuzc_non_candidate_measure * edge_weight_[iCol] then
        self.max_hyper_chuzc_non_candidate_measure = infeasibility * infeasibility / edge_weight_[iCol]
    end
end

function HEkkPrimal:hyperChooseColumnBasicFeasibilityChange()
    if not self.use_hyper_chuzc then return end
    local ekk_instance_ = self.ekk_instance_
    local workDual = ekk_instance_.info_.workDual_
    local nonbasicMove = ekk_instance_.basis_.nonbasicMove_
    local row_basic_feasibility_change = self.row_basic_feasibility_change
    local col_basic_feasibility_change = self.col_basic_feasibility_change
    local use_row_indices, to_entry = ekk_instance_.simplex_nla_:sparseLoopStyle(row_basic_feasibility_change.count,
        self.num_col)
    for iEntry = 0, to_entry - 1 do
        local iCol = use_row_indices and row_basic_feasibility_change.index[iEntry] or iEntry
        local dual_infeasibility = -nonbasicMove[iCol] * workDual[iCol]
        if dual_infeasibility > self.dual_feasibility_tolerance then
            self:hyperChooseColumnChangedInfeasibility(dual_infeasibility, iCol)
        end
    end
    local use_col_indices
    use_col_indices, to_entry = ekk_instance_.simplex_nla_:sparseLoopStyle(col_basic_feasibility_change.count,
        self.num_row)
    for iEntry = 0, to_entry - 1 do
        local iRow = use_col_indices and col_basic_feasibility_change.index[iEntry] or iEntry
        local iCol = self.num_col + iRow
        local dual_infeasibility = -nonbasicMove[iCol] * workDual[iCol]
        if dual_infeasibility > self.dual_feasibility_tolerance then
            self:hyperChooseColumnChangedInfeasibility(dual_infeasibility, iCol)
        end
    end
    -- Any nonbasic free columns will be handled explicitly in
    -- hyperChooseColumnDualChange, so only look at them here if not
    -- flipping
    local num_nonbasic_free_col = self.nonbasic_free_col_set:count()
    if self.row_out < 0 and num_nonbasic_free_col ~= 0 then
        local nonbasic_free_col_set_entry = self.nonbasic_free_col_set:entry()
        for iEntry = 0, num_nonbasic_free_col - 1 do
            local iCol = nonbasic_free_col_set_entry[iEntry]
            local dual_infeasibility = abs(workDual[iCol])
            if dual_infeasibility > self.dual_feasibility_tolerance then
                self:hyperChooseColumnChangedInfeasibility(dual_infeasibility, iCol)
            end
        end
    end
end

function HEkkPrimal:hyperChooseColumnDualChange()
    if not self.use_hyper_chuzc then return end
    local ekk_instance_ = self.ekk_instance_
    local workDual = ekk_instance_.info_.workDual_
    local nonbasicMove = ekk_instance_.basis_.nonbasicMove_
    local row_ap, row_ep = self.row_ap, self.row_ep
    -- Look at changes in the columns and assess any dual infeasibility
    local use_row_indices, to_entry = ekk_instance_.simplex_nla_:sparseLoopStyle(row_ap.count, self.num_col)
    for iEntry = 0, to_entry - 1 do
        local iCol = use_row_indices and row_ap.index[iEntry] or iEntry
        local dual_infeasibility = -nonbasicMove[iCol] * workDual[iCol]
        -- (HiGHS reports the measure of check_column here when report_hyper_chuzc is true)
        if dual_infeasibility > self.dual_feasibility_tolerance then
            self:hyperChooseColumnChangedInfeasibility(dual_infeasibility, iCol)
        end
    end
    -- Look at changes in the rows and assess any dual infeasibility
    local use_col_indices
    use_col_indices, to_entry = ekk_instance_.simplex_nla_:sparseLoopStyle(row_ep.count, self.num_row)
    for iEntry = 0, to_entry - 1 do
        local iRow = use_col_indices and row_ep.index[iEntry] or iEntry
        local iCol = iRow + self.num_col
        local dual_infeasibility = -nonbasicMove[iCol] * workDual[iCol]
        -- (HiGHS reports the measure of check_column here when report_hyper_chuzc is true)
        if dual_infeasibility > self.dual_feasibility_tolerance then
            self:hyperChooseColumnChangedInfeasibility(dual_infeasibility, iCol)
        end
    end
    -- Look for measure changes in any nonbasic free columns and assess
    -- any dual infeasibility
    local num_nonbasic_free_col = self.nonbasic_free_col_set:count()
    if num_nonbasic_free_col ~= 0 then
        local nonbasic_free_col_set_entry = self.nonbasic_free_col_set:entry()
        for iEntry = 0, num_nonbasic_free_col - 1 do
            local iCol = nonbasic_free_col_set_entry[iEntry]
            local dual_infeasibility = abs(workDual[iCol])
            if dual_infeasibility > self.dual_feasibility_tolerance then
                self:hyperChooseColumnChangedInfeasibility(dual_infeasibility, iCol)
            end
        end
    end
    -- Assess any dual infeasibility for the leaving column - should be dual
    -- feasible!
    local iCol = self.variable_out
    local dual_infeasibility = -nonbasicMove[iCol] * workDual[iCol]
    if dual_infeasibility > self.dual_feasibility_tolerance then
        -- (HiGHS prints "Dual infeasibility %g for leaving column!" and asserts)
        self:hyperChooseColumnChangedInfeasibility(dual_infeasibility, iCol)
    end
end

function HEkkPrimal:updateDual()
    local ekk_instance_ = self.ekk_instance_
    local workDual = ekk_instance_.info_.workDual_
    local row_ap, row_ep = self.row_ap, self.row_ep
    local num_col = self.num_col
    -- Update the duals
    local theta_dual = workDual[self.variable_in] / self.alpha_col
    self.theta_dual = theta_dual
    local row_ap_index, row_ap_array = row_ap.index, row_ap.array
    for iEl = 0, row_ap.count - 1 do
        local iCol = row_ap_index[iEl]
        workDual[iCol] = workDual[iCol] - theta_dual * row_ap_array[iCol]
    end
    local row_ep_index, row_ep_array = row_ep.index, row_ep.array
    for iEl = 0, row_ep.count - 1 do
        local iRow = row_ep_index[iEl]
        local iCol = iRow + num_col
        workDual[iCol] = workDual[iCol] - theta_dual * row_ep_array[iRow]
    end
    -- Dual for the pivot
    workDual[self.variable_in] = 0
    workDual[self.variable_out] = -theta_dual

    ekk_instance_:invalidateDualInfeasibilityRecord()
    -- After dual update in primal simplex the dual objective value is not known
    ekk_instance_.status_.has_dual_objective_value = false
end

function HEkkPrimal:phase1ComputeDual()
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local nonbasicFlag = ekk_instance_.basis_.nonbasicFlag_
    local num_col, num_row, num_tot = self.num_col, self.num_row, self.num_tot
    local primal_feasibility_tolerance = self.primal_feasibility_tolerance

    local buffer = HVector.new()
    buffer:setup(num_row)
    buffer:clear()
    buffer.count = 0
    -- Accumulate costs for checking
    vecAssign(info.workCost_, num_tot, 0)
    -- Zero the dual values
    vecAssign(info.workDual_, num_tot, 0)
    -- Determine the base value for cost perturbation
    local base = info.primal_simplex_phase1_cost_perturbation_multiplier * 5e-7
    for iRow = 0, num_row - 1 do
        local value = info.baseValue_[iRow]
        local lower = info.baseLower_[iRow]
        local upper = info.baseUpper_[iRow]
        local bound_violated = 0
        if value < lower - primal_feasibility_tolerance then
            bound_violated = -1
        elseif value > upper + primal_feasibility_tolerance then
            bound_violated = 1
        end
        if bound_violated ~= 0 then
            local cost = bound_violated
            if base ~= 0 then cost = cost * (1 + base * info.numTotRandomValue_[iRow]) end
            buffer.array[iRow] = cost
            buffer.index[buffer.count] = iRow
            buffer.count = buffer.count + 1
        end
    end
    if buffer.count <= 0 then
        -- Strange, should be a non-trivial RHS
        return
    end
    local basicIndex_ = ekk_instance_.basis_.basicIndex_
    for iRow = 0, num_row - 1 do info.workCost_[basicIndex_[iRow]] = buffer.array[iRow] end
    --
    -- Full BTRAN
    --
    ekk_instance_:fullBtran(buffer)
    --
    -- Full PRICE
    --
    local bufferLong = HVector.new()
    bufferLong:setup(num_col)
    ekk_instance_:fullPrice(buffer, bufferLong)

    for iCol = 0, num_col - 1 do info.workDual_[iCol] = -nonbasicFlag[iCol] * bufferLong.array[iCol] end
    local iCol = num_col
    for iRow = 0, num_row - 1 do
        info.workDual_[iCol] = -nonbasicFlag[iCol] * buffer.array[iRow]
        iCol = iCol + 1
    end
end

function HEkkPrimal:phase1UpdatePrimal()
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local col_aq = self.col_aq
    local col_basic_feasibility_change = self.col_basic_feasibility_change
    local primal_feasibility_tolerance = self.primal_feasibility_tolerance
    local theta_primal = self.theta_primal
    local basicIndex_ = ekk_instance_.basis_.basicIndex_
    col_basic_feasibility_change:clear()
    --
    -- Update basic primal values, identifying all the feasibility
    -- changes giving a value to col_basic_feasibility_change so that the duals
    -- can be updated.
    --
    -- Determine the base value for cost perturbation
    local base = info.primal_simplex_phase1_cost_perturbation_multiplier * 5e-7
    --  if (ekk_instance_.sparseLoopStyle(col_aq.count, num_row, to_entry)) {
    for iEl = 0, col_aq.count - 1 do
        local iRow = col_aq.index[iEl]
        info.baseValue_[iRow] = info.baseValue_[iRow] - theta_primal * col_aq.array[iRow]
        local iCol = basicIndex_[iRow]
        local was_cost = info.workCost_[iCol]
        local value = info.baseValue_[iRow]
        local lower = info.baseLower_[iRow]
        local upper = info.baseUpper_[iRow]
        local bound_violated = 0
        if value < lower - primal_feasibility_tolerance then
            bound_violated = -1.0
        elseif value > upper + primal_feasibility_tolerance then
            bound_violated = 1.0
        end
        local cost = bound_violated
        if base ~= 0 then cost = cost * (1 + base * info.numTotRandomValue_[iRow]) end
        info.workCost_[iCol] = cost
        if was_cost ~= 0 then
            if cost == 0 then info.num_primal_infeasibilities = info.num_primal_infeasibilities - 1 end
        else
            if cost ~= 0 then info.num_primal_infeasibilities = info.num_primal_infeasibilities + 1 end
        end
        local delta_cost = cost - was_cost
        if delta_cost ~= 0 then
            col_basic_feasibility_change.array[iRow] = delta_cost
            col_basic_feasibility_change.index[col_basic_feasibility_change.count] = iRow
            col_basic_feasibility_change.count = col_basic_feasibility_change.count + 1
            if iCol >= self.num_col then info.workDual_[iCol] = info.workDual_[iCol] + delta_cost end
        end
    end
    -- Don't set baseValue[row_out] yet so that dual update due to
    -- feasibility changes is done correctly
    ekk_instance_:invalidatePrimalMaxSumInfeasibilityRecord()
end

function HEkkPrimal:considerInfeasibleValueIn()
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local variable_in, value_in = self.variable_in, self.value_in
    local primal_feasibility_tolerance = self.primal_feasibility_tolerance
    -- Determine the base value for cost perturbation
    local base = info.primal_simplex_phase1_cost_perturbation_multiplier * 5e-7
    local lower = info.workLower_[variable_in]
    local upper = info.workUpper_[variable_in]
    local bound_violated = 0
    if value_in < lower - primal_feasibility_tolerance then
        bound_violated = -1
    elseif value_in > upper + primal_feasibility_tolerance then
        bound_violated = 1
    end
    if bound_violated == 0 then return end
    -- The primal value of the entering variable is not feasible
    if self.solve_phase == kSolvePhase1 then
        info.num_primal_infeasibilities = info.num_primal_infeasibilities + 1
        local cost = bound_violated
        if base ~= 0 then cost = cost * (1 + base * info.numTotRandomValue_[self.row_out]) end
        info.workCost_[variable_in] = cost
        info.workDual_[variable_in] = info.workDual_[variable_in] + cost
    elseif self.primal_correction_strategy == kSimplexPrimalCorrectionStrategyNone then
        -- @primal_infeasibility calculation
        local primal_infeasibility
        if bound_violated < 0 then
            primal_infeasibility = lower - value_in
        else
            primal_infeasibility = value_in - upper
        end
        info.num_primal_infeasibilities = info.num_primal_infeasibilities + 1
        -- (HiGHS logs the primal infeasibility of the entering variable)
        self.rebuild_reason = kRebuildReasonPrimalInfeasibleInPrimalSimplex
    else
        local bound_shift
        if bound_violated > 0 then
            -- Perturb the upper bound to accommodate the infeasibility
            info.workUpper_[variable_in], bound_shift = self:shiftBound(false, variable_in, value_in,
                info.numTotRandomValue_[variable_in], info.workUpper_[variable_in], bound_shift)
            info.workUpperShift_[variable_in] = info.workUpperShift_[variable_in] + bound_shift
        else
            -- Perturb the lower bound to accommodate the infeasibility
            info.workLower_[variable_in], bound_shift = self:shiftBound(true, variable_in, value_in,
                info.numTotRandomValue_[variable_in], info.workLower_[variable_in], bound_shift)
            info.workLowerShift_[variable_in] = info.workLowerShift_[variable_in] + bound_shift
        end
        -- Surely better to record this
        --
        --    info.bounds_shifted = true;
        info.bounds_perturbed = true
    end
    ekk_instance_:invalidatePrimalMaxSumInfeasibilityRecord()
end

function HEkkPrimal:phase2UpdatePrimal(initialise)
    if initialise then
        self.max_max_local_primal_infeasibility_ = 0
        self.max_max_ignored_violation_ = 0
        return
    end
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local col_aq = self.col_aq
    local col_aq_index, col_aq_array = col_aq.index, col_aq.array
    local theta_primal = self.theta_primal
    local primal_feasibility_tolerance = self.primal_feasibility_tolerance
    local primal_correction_strategy = self.primal_correction_strategy
    local basicIndex_ = ekk_instance_.basis_.basicIndex_
    local primal_infeasible = false
    local max_local_primal_infeasibility = 0
    local max_ignored_violation = 0
    -- If shifts are only identified in rebuild() the bounds can be
    -- ignored. If they aren't ignored, then violations lead to either
    -- identification of infeasibilities (and return to Phase 1) or
    -- shifting of bounds to accommodate them.
    --
    -- primal_correction_strategy is defined (const) as
    -- kSimplexPrimalCorrectionStrategyAlways
    local ignore_bounds = primal_correction_strategy == kSimplexPrimalCorrectionStrategyInRebuild
    local use_col_indices, to_entry = ekk_instance_.simplex_nla_:sparseLoopStyle(col_aq.count, self.num_row)
    for iEntry = 0, to_entry - 1 do
        local iRow = use_col_indices and col_aq_index[iEntry] or iEntry
        info.baseValue_[iRow] = info.baseValue_[iRow] - theta_primal * col_aq_array[iRow]
        --    if (ignore_bounds) continue;
        -- Determine whether a bound is violated and take action
        local lower = info.baseLower_[iRow]
        local upper = info.baseUpper_[iRow]
        local value = info.baseValue_[iRow]
        local bound_violated = 0
        if value < lower - primal_feasibility_tolerance then
            bound_violated = -1
        elseif value > upper + primal_feasibility_tolerance then
            bound_violated = 1
        end
        if bound_violated ~= 0 then
            -- A bound is violated
            if primal_correction_strategy == kSimplexPrimalCorrectionStrategyNone then
                -- Not used
                --
                -- @primal_infeasibility calculation
                local primal_infeasibility
                if bound_violated < 0 then
                    primal_infeasibility = lower - value
                else
                    primal_infeasibility = value - upper
                end
                max_local_primal_infeasibility = stdmax(primal_infeasibility, max_local_primal_infeasibility)
                if primal_infeasibility > primal_feasibility_tolerance then
                    info.num_primal_infeasibilities = info.num_primal_infeasibilities + 1
                    primal_infeasible = true
                end
            elseif ignore_bounds then
                -- Not used
                local ignored_violation
                if bound_violated < 0 then
                    ignored_violation = lower - value
                else
                    ignored_violation = value - upper
                end
                max_ignored_violation = stdmax(ignored_violation, max_ignored_violation)
            else
                local iCol = basicIndex_[iRow]
                local bound_shift
                if bound_violated > 0 then
                    -- Perturb the upper bound to accommodate the infeasibility
                    info.workUpper_[iCol], bound_shift = self:shiftBound(false, iCol, info.baseValue_[iRow],
                        info.numTotRandomValue_[iCol], info.workUpper_[iCol], bound_shift)
                    info.baseUpper_[iRow] = info.workUpper_[iCol]
                    info.workUpperShift_[iCol] = info.workUpperShift_[iCol] + bound_shift
                else
                    -- Perturb the lower bound to accommodate the infeasibility
                    info.workLower_[iCol], bound_shift = self:shiftBound(true, iCol, info.baseValue_[iRow],
                        info.numTotRandomValue_[iCol], info.workLower_[iCol], bound_shift)
                    info.baseLower_[iRow] = info.workLower_[iCol]
                    info.workLowerShift_[iCol] = info.workLowerShift_[iCol] + bound_shift
                end
                info.bounds_shifted = true
            end
        end
    end
    if primal_infeasible then
        self.rebuild_reason = kRebuildReasonPrimalInfeasibleInPrimalSimplex
        if max_local_primal_infeasibility > self.max_max_local_primal_infeasibility_ * 2 then
            self.max_max_local_primal_infeasibility_ = max_local_primal_infeasibility
            -- (HiGHS prints max_local_primal_infeasibility)
        end
        ekk_instance_:invalidatePrimalMaxSumInfeasibilityRecord()
    end
    if max_ignored_violation > self.max_max_ignored_violation_ * 2 then
        self.max_max_ignored_violation_ = max_ignored_violation
        -- (HiGHS prints max_ignored_violation)
    end
    info.updated_primal_objective_value = info.updated_primal_objective_value +
        info.workDual_[self.variable_in] * theta_primal
end

function HEkkPrimal:correctPrimal(initialise)
    if self.primal_correction_strategy == kSimplexPrimalCorrectionStrategyNone then return true end
    if initialise then
        self.max_max_primal_correction_ = 0
        return true
    end
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local primal_feasibility_tolerance = self.primal_feasibility_tolerance
    local basicIndex_ = ekk_instance_.basis_.basicIndex_
    local num_primal_correction = 0
    local max_primal_correction = 0
    local sum_primal_correction = 0
    local num_primal_correction_skipped = 0
    for iRow = 0, self.num_row - 1 do
        local lower = info.baseLower_[iRow]
        local upper = info.baseUpper_[iRow]
        local value = info.baseValue_[iRow]
        local bound_violated = 0
        if value < lower - primal_feasibility_tolerance then
            bound_violated = -1
        elseif value > upper + primal_feasibility_tolerance then
            bound_violated = 1
        end
        if bound_violated ~= 0 then
            if info.allow_bound_perturbation then
                local iCol = basicIndex_[iRow]
                local bound_shift
                if bound_violated > 0 then
                    -- Perturb the upper bound to accommodate the infeasibility
                    info.workUpper_[iCol], bound_shift = self:shiftBound(false, iCol, info.baseValue_[iRow],
                        info.numTotRandomValue_[iCol], info.workUpper_[iCol], bound_shift)
                    info.baseUpper_[iRow] = info.workUpper_[iCol]
                    info.workUpperShift_[iCol] = info.workUpperShift_[iCol] + bound_shift
                else
                    -- Perturb the lower bound to accommodate the infeasibility
                    info.workLower_[iCol], bound_shift = self:shiftBound(true, iCol, info.baseValue_[iRow],
                        info.numTotRandomValue_[iCol], info.workLower_[iCol], bound_shift)
                    info.baseLower_[iRow] = info.workLower_[iCol]
                    info.workLowerShift_[iCol] = info.workLowerShift_[iCol] + bound_shift
                end
                num_primal_correction = num_primal_correction + 1
                max_primal_correction = stdmax(bound_shift, max_primal_correction)
                sum_primal_correction = sum_primal_correction + bound_shift
                -- Surely better to record this
                --
                -- info.bounds_shifted = true;
                info.bounds_perturbed = true
            else
                -- Bound perturbation is not permitted
                num_primal_correction_skipped = num_primal_correction_skipped + 1
            end
        end
    end
    if num_primal_correction_skipped ~= 0 then
        -- (HiGHS logs "correctPrimal: Missed %d bound shifts")
        return false
    end
    if max_primal_correction > 2 * self.max_max_primal_correction_ then
        -- (HiGHS logs the number, max and sum of the primal corrections)
        self.max_max_primal_correction_ = max_primal_correction
    end
    return true
end

function HEkkPrimal:basicFeasibilityChangeUpdateDual()
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    -- For basic logicals, the change in the basic cost will be a
    -- component in col_basic_feasibility_change. This will lead to it being
    -- subtracted from workDual in the loop below over the
    -- nonzeros in col_basic_feasibility_change, so add it in now. For basic
    -- structurals, there will be no corresponding component in
    -- row_basic_feasibility_change, since only the nonbasic components are
    -- computed (avoided using row pricing, and basic components
    -- zeroed after column pricing). Hence there will be no
    -- subtraction in the loop below over the nonzeros in
    -- row_basic_feasibility_change. Hence, only add in the basic cost change
    -- for logicals.
    --
    -- Assumes that row_basic_feasibility_change has been set up in
    -- phase1UpdatePrimal()

    self:basicFeasibilityChangeBtran()
    self:basicFeasibilityChangePrice()
    local row_basic_feasibility_change = self.row_basic_feasibility_change
    local col_basic_feasibility_change = self.col_basic_feasibility_change
    local workDual_ = info.workDual_
    local use_row_indices, to_entry = ekk_instance_.simplex_nla_:sparseLoopStyle(row_basic_feasibility_change.count,
        self.num_col)
    for iEntry = 0, to_entry - 1 do
        local iCol = use_row_indices and row_basic_feasibility_change.index[iEntry] or iEntry
        workDual_[iCol] = workDual_[iCol] - row_basic_feasibility_change.array[iCol]
    end
    local use_col_indices
    use_col_indices, to_entry = ekk_instance_.simplex_nla_:sparseLoopStyle(col_basic_feasibility_change.count,
        self.num_row)
    for iEntry = 0, to_entry - 1 do
        local iRow = use_col_indices and col_basic_feasibility_change.index[iEntry] or iEntry
        local iCol = self.num_col + iRow
        workDual_[iCol] = workDual_[iCol] - col_basic_feasibility_change.array[iRow]
    end
    ekk_instance_:invalidateDualInfeasibilityRecord()
end

function HEkkPrimal:basicFeasibilityChangeBtran()
    -- Performs BTRAN on col_basic_feasibility_change. Make sure that
    -- col_basic_feasibility_change.count is large (>lp_.num_row_ to be
    -- sure) rather than 0 if the indices of the RHS (and true value of
    -- col_basic_feasibility_change.count) isn't known.
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    local info_ = ekk_instance_.info_
    local col_basic_feasibility_change = self.col_basic_feasibility_change
    local solver_num_row = ekk_instance_.lp_.num_row_
    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordBefore(H.kSimplexNlaBtranBasicFeasibilityChange, col_basic_feasibility_change,
            info_.col_basic_feasibility_change_density)
    end
    ekk_instance_.simplex_nla_:btran(col_basic_feasibility_change, info_.col_basic_feasibility_change_density,
        analysis.pointer_serial_factor_clocks)

    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordAfter(H.kSimplexNlaBtranBasicFeasibilityChange, col_basic_feasibility_change)
    end
    local local_col_basic_feasibility_change_density = col_basic_feasibility_change.count / solver_num_row
    info_.col_basic_feasibility_change_density = ekk_instance_:updateOperationResultDensity(
        local_col_basic_feasibility_change_density, info_.col_basic_feasibility_change_density)
end

function HEkkPrimal:basicFeasibilityChangePrice()
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    local info = ekk_instance_.info_
    local col_basic_feasibility_change = self.col_basic_feasibility_change
    local row_basic_feasibility_change = self.row_basic_feasibility_change
    local local_density = 1.0 * col_basic_feasibility_change.count / self.num_row
    local use_col_price, use_row_price_w_switch = ekk_instance_:choosePriceTechnique(info.price_strategy,
        local_density)
    if analysis.analyse_simplex_summary_data then
        if use_col_price then
            local expected_density = 1
            analysis:operationRecordBefore(H.kSimplexNlaPriceBasicFeasibilityChange, col_basic_feasibility_change,
                expected_density)
            analysis.num_col_price = analysis.num_col_price + 1
        elseif use_row_price_w_switch then
            analysis:operationRecordBefore(H.kSimplexNlaPriceBasicFeasibilityChange, col_basic_feasibility_change,
                info.col_basic_feasibility_change_density)
            analysis.num_row_price_with_switch = analysis.num_row_price_with_switch + 1
        else
            analysis:operationRecordBefore(H.kSimplexNlaPriceBasicFeasibilityChange, col_basic_feasibility_change,
                info.col_basic_feasibility_change_density)
            analysis.num_row_price = analysis.num_row_price + 1
        end
    end
    row_basic_feasibility_change:clear()
    local quad_precision = false
    if use_col_price then
        -- Perform column-wise PRICE
        ekk_instance_.lp_.a_matrix_:priceByColumn(quad_precision, row_basic_feasibility_change,
            col_basic_feasibility_change)
    elseif use_row_price_w_switch then
        -- Perform hyper-sparse row-wise PRICE, but switch if the density of
        -- row_basic_feasibility_change becomes extreme
        --
        local switch_density = H.kHyperPriceDensity
        ekk_instance_.ar_matrix_:priceByRowWithSwitch(quad_precision, row_basic_feasibility_change,
            col_basic_feasibility_change, info.row_basic_feasibility_change_density, 0, switch_density)
    else
        -- Perform hyper-sparse row-wise PRICE
        ekk_instance_.ar_matrix_:priceByRow(quad_precision, row_basic_feasibility_change,
            col_basic_feasibility_change)
    end
    if use_col_price then
        -- Column-wise PRICE computes components corresponding to basic
        -- variables, so zero these by exploiting the fact that, for basic
        -- variables, nonbasicFlag[*]=0
        local nonbasicFlag = ekk_instance_.basis_.nonbasicFlag_
        local array = row_basic_feasibility_change.array
        for iCol = 0, self.num_col - 1 do array[iCol] = array[iCol] * nonbasicFlag[iCol] end
    end
    -- Update the record of average row_basic_feasibility_change density
    local local_row_basic_feasibility_change_density = row_basic_feasibility_change.count / self.num_col
    info.row_basic_feasibility_change_density = ekk_instance_:updateOperationResultDensity(
        local_row_basic_feasibility_change_density, info.row_basic_feasibility_change_density)
    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordAfter(H.kSimplexNlaPriceBasicFeasibilityChange, row_basic_feasibility_change)
    end
end

function HEkkPrimal:initialiseDevexFramework()
    local nonbasicFlag_ = self.ekk_instance_.basis_.nonbasicFlag_
    vecAssign(self.edge_weight_, self.num_tot, 1.0)
    vecAssign(self.devex_index_, self.num_tot, 0)
    local devex_index_ = self.devex_index_
    for iCol = 0, self.num_tot - 1 do
        local nonbasicFlag = nonbasicFlag_[iCol]
        devex_index_[iCol] = nonbasicFlag * nonbasicFlag
    end
    self.num_devex_iterations_ = 0
    self.num_bad_devex_weight_ = 0
    self:hyperChooseColumnClear()
end

function HEkkPrimal:updateDevex()
    local ekk_instance_ = self.ekk_instance_
    local col_aq, row_ap, row_ep = self.col_aq, self.row_ap, self.row_ep
    local devex_index_, edge_weight_ = self.devex_index_, self.edge_weight_
    local basicIndex_ = ekk_instance_.basis_.basicIndex_
    local num_col = self.num_col
    local variable_in = self.variable_in
    -- Compute the pivot weight from the reference set
    local dPivotWeight = 0.0
    local use_col_indices, to_entry = ekk_instance_.simplex_nla_:sparseLoopStyle(col_aq.count, self.num_row)
    for iEntry = 0, to_entry - 1 do
        local iRow = use_col_indices and col_aq.index[iEntry] or iEntry
        local iCol = basicIndex_[iRow]
        local dAlpha = devex_index_[iCol] * col_aq.array[iRow]
        dPivotWeight = dPivotWeight + dAlpha * dAlpha
    end
    dPivotWeight = dPivotWeight + devex_index_[variable_in] * 1.0

    -- Check if the saved weight is too large
    if edge_weight_[variable_in] > H.kBadDevexWeightFactor * dPivotWeight then
        self.num_bad_devex_weight_ = self.num_bad_devex_weight_ + 1
    end

    -- Update the devex weight for all
    local dPivot = col_aq.array[self.row_out]
    dPivotWeight = dPivotWeight / (dPivot * dPivot)

    for iEl = 0, row_ap.count - 1 do
        local iCol = row_ap.index[iEl]
        local alpha = row_ap.array[iCol]
        local devex = dPivotWeight * alpha * alpha
        devex = devex + devex_index_[iCol] * 1.0
        if edge_weight_[iCol] < devex then edge_weight_[iCol] = devex end
    end
    for iEl = 0, row_ep.count - 1 do
        local iRow = row_ep.index[iEl]
        local iCol = iRow + num_col
        local alpha = row_ep.array[iRow]
        local devex = dPivotWeight * alpha * alpha
        devex = devex + devex_index_[iCol] * 1.0
        if edge_weight_[iCol] < devex then edge_weight_[iCol] = devex end
    end
    -- Update devex weight for the pivots
    edge_weight_[self.variable_out] = stdmax(1.0, dPivotWeight)
    edge_weight_[variable_in] = 1.0
    self.num_devex_iterations_ = self.num_devex_iterations_ + 1
end

function HEkkPrimal:computePrimalSteepestEdgeWeights()
    local ekk_instance_ = self.ekk_instance_
    local report_var = -16
    vecResize(self.edge_weight_, self.num_tot)
    local edge_weight_ = self.edge_weight_
    if ekk_instance_:logicalBasis() then
        local a_matrix = ekk_instance_.lp_.a_matrix_
        for iCol = 0, self.num_col - 1 do
            edge_weight_[iCol] = 1
            for iEl = a_matrix.start_[iCol], a_matrix.start_[iCol + 1] - 1 do
                edge_weight_[iCol] = edge_weight_[iCol] + a_matrix.value_[iEl] * a_matrix.value_[iEl]
            end
        end
    else
        local local_col_aq = HVector.new()
        local_col_aq:setup(self.num_row)
        local nonbasicFlag_ = ekk_instance_.basis_.nonbasicFlag_
        for iVar = 0, self.num_tot - 1 do
            if nonbasicFlag_[iVar] ~= 0 then
                edge_weight_[iVar] = self:computePrimalSteepestEdgeWeight(iVar, local_col_aq)
                -- (HiGHS prints the tableau column of report_var)
            end
        end
    end
end

function HEkkPrimal:computePrimalSteepestEdgeWeight(iVar, local_col_aq)
    local ekk_instance_ = self.ekk_instance_
    local info_ = ekk_instance_.info_
    local_col_aq:clear()
    ekk_instance_.lp_.a_matrix_:collectAj(local_col_aq, iVar, 1)
    local_col_aq.packFlag = false
    ekk_instance_.simplex_nla_:ftran(local_col_aq, info_.col_aq_density,
        ekk_instance_.analysis_.pointer_serial_factor_clocks)
    local local_col_aq_density = (1.0 * local_col_aq.count) / ekk_instance_.lp_.num_row_
    info_.col_aq_density = ekk_instance_:updateOperationResultDensity(local_col_aq_density, info_.col_aq_density)
    return 1 + local_col_aq:norm2()
end

function HEkkPrimal:updatePrimalSteepestEdgeWeights()
    -- Compute, for all j
    --
    -- lambda_j = hat{a}_{pj} / hat{a}_{pq}
    --
    -- Then contribution to updated weight j is
    --
    -- 1 + (hat{a}_j - lambda_j*hat{a}_q).(hat{a}_j - lambda_j*hat{a}_q)
    --
    -- = 1 + hat{a}_j.hat{a}_j - 2*lambda_j*hat{a}_qB^{-1}a_j +
    -- lambda_j^2*hat{a}_q.hat{a}_q
    --
    -- = w_j - 2*lambda_j*(hat{a}_qB^{-1})a_j + lambda_j^2*||hat{a}_q||^2
    --
    -- So need to compute mu = B^{-T}hat{a}_q
    --
    -- Note that hat{a}_pj - lambda_j*hat{a}_pq is zero, but the updated
    -- tableau entry is lambda_j, so have to add lambda_j*lambda_j
    local ekk_instance_ = self.ekk_instance_
    local a_matrix = ekk_instance_.lp_.a_matrix_
    local col_aq, row_ap, row_ep = self.col_aq, self.row_ap, self.row_ep
    local col_steepest_edge = self.col_steepest_edge
    local edge_weight_ = self.edge_weight_
    local nonbasicFlag_ = ekk_instance_.basis_.nonbasicFlag_
    local num_col = self.num_col
    col_steepest_edge:copy(col_aq)
    self:updateBtranPSE(col_steepest_edge)
    local col_aq_squared_2norm = col_aq:norm2()
    -- (HiGHS can print the pivotal column here: report_col_aq = false)
    local iVar
    local pivotal_row_value
    for iX = 0, row_ap.count + row_ep.count - 1 do
        if iX < row_ap.count then
            iVar = row_ap.index[iX]
            pivotal_row_value = row_ap.array[iVar]
        else
            local iRow = row_ep.index[iX - row_ap.count]
            iVar = num_col + iRow
            pivotal_row_value = row_ep.array[iRow]
        end
        if iVar ~= self.variable_in and nonbasicFlag_[iVar] ~= 0 then
            local lambda = pivotal_row_value / self.alpha_col
            local mu_aj = 0
            if iVar < num_col then
                for iEl = a_matrix.start_[iVar], a_matrix.start_[iVar + 1] - 1 do
                    mu_aj = mu_aj + col_steepest_edge.array[a_matrix.index_[iEl]] * a_matrix.value_[iEl]
                end
            else
                mu_aj = col_steepest_edge.array[iVar - num_col]
            end
            local min_weight = 1 + lambda * lambda
            edge_weight_[iVar] = edge_weight_[iVar] + (lambda * lambda * col_aq_squared_2norm - 2 * lambda * mu_aj)
            edge_weight_[iVar] = edge_weight_[iVar] + lambda * lambda
            if edge_weight_[iVar] < min_weight then edge_weight_[iVar] = min_weight end
        end
    end
    -- The tableau column for the variable leaving the basis is the
    -- pivotal column, divided through by the pivot, except for the
    -- value in the pivotal location, which is 1/pivot
    --
    -- We have col_aq_squared_2norm = s^2 + pivot^2, where s^2 is the
    -- sum of squares of the non-pivotal entries
    --
    -- The new weight is s^2/pivot^2 + 1/pivot^2 + 1
    --
    -- = (s^2 + pivot^2)/pivot^2 + 1/pivot^2
    --
    -- = col_aq_squared_2norm/pivot^2 + 1/pivot^2
    --
    -- = (col_aq_squared_2norm + 1) / pivot^2
    edge_weight_[self.variable_out] = (1 + col_aq_squared_2norm) / (self.alpha_col * self.alpha_col)
    edge_weight_[self.variable_in] = 0
end

function HEkkPrimal:updateDualSteepestEdgeWeights()
    local ekk_instance_ = self.ekk_instance_
    local col_steepest_edge = self.col_steepest_edge
    local row_ep = self.row_ep
    local row_out = self.row_out
    col_steepest_edge:copy(row_ep)
    self:updateFtranDSE(col_steepest_edge)
    local edge_weight = ekk_instance_.dual_edge_weight_
    -- Compute the weight from row_ep and over-write the updated weight
    if ekk_instance_.simplex_in_scaled_space_ then
        edge_weight[row_out] = row_ep:norm2()
    else
        edge_weight[row_out] = ekk_instance_.simplex_nla_:rowEp2NormInScaledSpace(row_out, row_ep)
    end
    local pivot_in_scaled_space = ekk_instance_.simplex_nla_:pivotInScaledSpace(self.col_aq, self.variable_in, row_out)
    local new_pivotal_edge_weight = edge_weight[row_out] / (pivot_in_scaled_space * pivot_in_scaled_space)
    local Kai = -2 / pivot_in_scaled_space
    ekk_instance_:updateDualSteepestEdgeWeights(row_out, self.variable_in, self.col_aq, new_pivotal_edge_weight, Kai,
        col_steepest_edge.array)
    edge_weight[row_out] = new_pivotal_edge_weight
end

function HEkkPrimal:updateFtranDSE(col_steepest_edge)
    -- For comments on scaling actions, see HEkkDual::updateFtranDSE
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    local info_ = ekk_instance_.info_
    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordBefore(H.kSimplexNlaFtranDse, col_steepest_edge, info_.row_DSE_density)
    end
    -- Apply R{-1}
    ekk_instance_.simplex_nla_:unapplyBasisMatrixRowScale(col_steepest_edge)

    -- Perform FTRAN DSE
    ekk_instance_.simplex_nla_:ftranInScaledSpace(col_steepest_edge, info_.row_DSE_density,
        analysis.pointer_serial_factor_clocks)
    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordAfter(H.kSimplexNlaFtranDse, col_steepest_edge)
    end
    local local_row_DSE_density = (1.0 * col_steepest_edge.count) / self.num_row
    info_.row_DSE_density = ekk_instance_:updateOperationResultDensity(local_row_DSE_density, info_.row_DSE_density)
end

function HEkkPrimal:updateBtranPSE(col_steepest_edge)
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    local info_ = ekk_instance_.info_
    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordBefore(H.kSimplexNlaBtranPse, col_steepest_edge, info_.col_steepest_edge_density)
    end
    -- Perform BTRAN PSE
    ekk_instance_.simplex_nla_:btran(col_steepest_edge, info_.col_steepest_edge_density,
        analysis.pointer_serial_factor_clocks)
    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordAfter(H.kSimplexNlaBtranPse, col_steepest_edge)
    end
    local local_col_steepest_edge_density = (1.0 * col_steepest_edge.count) / self.num_row
    info_.col_steepest_edge_density = ekk_instance_:updateOperationResultDensity(local_col_steepest_edge_density,
        info_.col_steepest_edge_density)
end

function HEkkPrimal:updateVerify()
    -- updateVerify for primal
    local info = self.ekk_instance_.info_
    local numerical_trouble_tolerance = 1e-7
    self.numericalTrouble = 0
    local abs_alpha_from_col = abs(self.alpha_col)
    if self.variable_in < self.num_col then
        self.alpha_row = self.row_ap.array[self.variable_in]
    else
        self.alpha_row = self.row_ep.array[self.variable_in - self.num_col]
    end
    local abs_alpha_from_row = abs(self.alpha_row)
    local abs_alpha_diff = abs(abs_alpha_from_col - abs_alpha_from_row)
    local min_abs_alpha = stdmin(abs_alpha_from_col, abs_alpha_from_row)
    self.numericalTrouble = abs_alpha_diff / min_abs_alpha
    -- (HiGHS logs the numerical check if numericalTrouble > numerical_trouble_tolerance)
    --
    -- Reinvert if the relative difference is large enough, and updates have been
    -- performed
    --
    if self.numericalTrouble > 1e-7 and info.update_count > 0 then
        self.rebuild_reason = kRebuildReasonPossiblySingularBasis
    end
end

function HEkkPrimal:iterationAnalysisData()
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    -- Possibly compute the infeasibility data
    if analysis.analyse_simplex_runtime_data then
        ekk_instance_:computeInfeasibilitiesForReporting(SimplexAlgorithm.kPrimal)
    end
    local info = ekk_instance_.info_
    analysis.simplex_strategy = H.kSimplexStrategyPrimal
    analysis.edge_weight_mode = self.edge_weight_mode
    analysis.solve_phase = self.solve_phase
    analysis.simplex_iteration_count = ekk_instance_.iteration_count_
    analysis.devex_iteration_count = self.num_devex_iterations_
    analysis.pivotal_row_index = self.row_out
    analysis.leaving_variable = self.variable_out
    analysis.entering_variable = self.variable_in
    analysis.rebuild_reason = self.rebuild_reason
    analysis.reduced_rhs_value = 0
    analysis.reduced_cost_value = 0
    analysis.edge_weight = 0
    analysis.primal_delta = 0
    analysis.primal_step = self.theta_primal
    analysis.dual_step = self.theta_dual
    analysis.pivot_value_from_column = self.alpha_col
    analysis.pivot_value_from_row = self.alpha_row
    analysis.numerical_trouble = self.numericalTrouble
    analysis.edge_weight_error = ekk_instance_.edge_weight_error_
    analysis.objective_value = info.updated_primal_objective_value
    analysis.num_primal_infeasibility = info.num_primal_infeasibilities
    analysis.num_dual_infeasibility = info.num_dual_infeasibilities
    analysis.sum_primal_infeasibility = info.sum_primal_infeasibilities
    analysis.sum_dual_infeasibility = info.sum_dual_infeasibilities
    if self.edge_weight_mode == EdgeWeightMode.kDevex and self.num_devex_iterations_ == 0 then
        analysis.num_devex_framework = analysis.num_devex_framework + 1
    end
    analysis.col_aq_density = info.col_aq_density
    analysis.row_ep_density = info.row_ep_density
    analysis.row_ap_density = info.row_ap_density
    analysis.row_DSE_density = info.row_DSE_density
    analysis.col_steepest_edge_density = info.col_steepest_edge_density
    analysis.col_basic_feasibility_change_density = info.col_basic_feasibility_change_density
    analysis.row_basic_feasibility_change_density = info.row_basic_feasibility_change_density
    analysis.col_BFRT_density = info.col_BFRT_density
    analysis.primal_col_density = info.primal_col_density
    analysis.dual_col_density = info.dual_col_density
    analysis.num_costly_DSE_iteration = info.num_costly_DSE_iteration
    analysis.costly_DSE_measure = info.costly_DSE_measure
end

function HEkkPrimal:iterationAnalysis()
    self:iterationAnalysisData()
    self.analysis:iterationReport()
    if self.analysis.analyse_simplex_summary_data then self.analysis:iterationRecord() end
end

function HEkkPrimal:localReportIterHeader()
    -- (HiGHS prints " Iter ColIn Row_Out ColOut")
end

function HEkkPrimal:localReportIter(header)
    if not self.report_hyper_chuzc then return end
    -- (HiGHS prints a line for the iteration, with the state of check_column: there is no output in
    -- the port, so only the record of the last header is kept)
    local iteration_count = self.ekk_instance_.iteration_count_
    if header then
        self:localReportIterHeader()
        self.last_header_iteration_count_ = iteration_count
    else
        if iteration_count > self.last_header_iteration_count_ + 10 then
            self:localReportIterHeader()
            self.last_header_iteration_count_ = iteration_count
        end
    end
end

function HEkkPrimal:reportRebuild(reason_for_rebuild)
    if reason_for_rebuild == nil then reason_for_rebuild = -1 end
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    self:iterationAnalysisData()
    analysis.rebuild_reason = reason_for_rebuild
    analysis.rebuild_reason_string = ekk_instance_:rebuildReason(reason_for_rebuild)
    if ekk_instance_.options_.output_flag then analysis:invertReport() end
end

function HEkkPrimal:getNonbasicFreeColumnSet()
    if self.num_free_col == 0 then return end
    local info = self.ekk_instance_.info_
    local basis = self.ekk_instance_.basis_
    local nonbasic_free_col_set = self.nonbasic_free_col_set
    nonbasic_free_col_set:clear()
    for iCol = 0, self.num_tot - 1 do
        local nonbasic_free = basis.nonbasicFlag_[iCol] == kNonbasicFlagTrue and info.workLower_[iCol] <= -kHighsInf and
            info.workUpper_[iCol] >= kHighsInf
        if nonbasic_free then nonbasic_free_col_set:add(iCol) end
    end
    --  nonbasic_free_col_set.print();
end

function HEkkPrimal:removeNonbasicFreeColumn()
    local remove_nonbasic_free_column = self.ekk_instance_.basis_.nonbasicMove_[self.variable_in] == 0
    if remove_nonbasic_free_column then
        local removed_nonbasic_free_column = self.nonbasic_free_col_set:remove(self.variable_in)
        -- (HiGHS logs an error and asserts if the column was not removed)
    end
end

function HEkkPrimal:adjustPerturbedEquationOut()
    local ekk_instance_ = self.ekk_instance_
    if not ekk_instance_.info_.bounds_perturbed then return end
    local lp = ekk_instance_.lp_
    local info = ekk_instance_.info_
    local variable_out = self.variable_out
    local num_col = self.num_col
    local lp_lower
    local lp_upper
    if variable_out < num_col then
        lp_lower = lp.col_lower_[variable_out]
        lp_upper = lp.col_upper_[variable_out]
    else
        lp_lower = -lp.row_upper_[variable_out - num_col]
        lp_upper = -lp.row_lower_[variable_out - num_col]
    end
    if lp_lower < lp_upper then return end
    -- Leaving variable is fixed
    --  double save_theta_primal = theta_primal;
    local true_fixed_value = lp_lower
    -- Modify theta_primal so that variable leaves at true fixed value
    self.theta_primal = (info.baseValue_[self.row_out] - true_fixed_value) / self.alpha_col
    info.workLower_[variable_out] = true_fixed_value
    info.workUpper_[variable_out] = true_fixed_value
    info.workRange_[variable_out] = 0
    self.value_in = info.workValue_[self.variable_in] + self.theta_primal
end

function HEkkPrimal:getBasicPrimalInfeasibility()
    -- Gets the num/max/sum of basic primal infeasibilities,
    local ekk_instance_ = self.ekk_instance_
    local primal_feasibility_tolerance = ekk_instance_.options_.primal_feasibility_tolerance
    local info = ekk_instance_.info_
    local updated_num_primal_infeasibility = info.num_primal_infeasibilities
    local num_primal_infeasibility = 0
    local max_primal_infeasibility = 0
    local sum_primal_infeasibility = 0

    for iRow = 0, self.num_row - 1 do
        local value = info.baseValue_[iRow]
        local lower = info.baseLower_[iRow]
        local upper = info.baseUpper_[iRow]
        -- @primal_infeasibility calculation
        local primal_infeasibility = 0
        if value < lower - primal_feasibility_tolerance then
            primal_infeasibility = lower - value
        elseif value > upper + primal_feasibility_tolerance then
            primal_infeasibility = value - upper
        end
        if primal_infeasibility > 0 then
            if primal_infeasibility > primal_feasibility_tolerance then
                num_primal_infeasibility = num_primal_infeasibility + 1
            end
            max_primal_infeasibility = stdmax(primal_infeasibility, max_primal_infeasibility)
            sum_primal_infeasibility = sum_primal_infeasibility + primal_infeasibility
        end
    end
    -- (the three are references to the fields of info in C++)
    info.num_primal_infeasibilities = num_primal_infeasibility
    info.max_primal_infeasibility = max_primal_infeasibility
    info.sum_primal_infeasibilities = sum_primal_infeasibility
    if updated_num_primal_infeasibility >= 0 then
        -- The number of primal infeasibilities should be correct
        local num_primal_infeasibility_ok = num_primal_infeasibility == updated_num_primal_infeasibility
    end
end

-- void shiftBound(lower, iVar, value, random_value, double& bound, double& shift): returns bound, shift
function HEkkPrimal:shiftBound(lower, iVar, value, random_value, bound, shift)
    -- If infeasibility is very large, then adding feasibility may not
    -- yield a new value (see #1144) so new_infeasibility < 0 is false,
    -- tripping the old assert
    --
    -- Ambros proposed adding feasibility
    -- *(infeasibility/scale_threshold) when
    -- infeasibility/scale_threshold > 1, but this could lead to a large
    -- value for new_infeasibility. Sounds better to accept degeneracy
    -- in this edge case.
    local feasibility = (1 + random_value) * self.primal_feasibility_tolerance
    local infeasibility
    local new_infeasibility
    if lower then
        -- Bound to shift is lower
        infeasibility = bound - value
        -- Determine the amount by which value will be feasible - so that
        -- (ideally) it's not degenerate
        shift = infeasibility + feasibility
        bound = bound - shift
        new_infeasibility = bound - value
    else
        -- Bound to shift is upper
        infeasibility = value - bound
        -- Determine the amount by which value will be feasible - so that
        -- (ideally) it's not degenerate
        shift = infeasibility + feasibility
        bound = bound + shift
        new_infeasibility = value - bound
    end
    -- (if new_infeasibility > 0, HiGHS logs the shift and its error)
    return bound, shift
end

function HEkkPrimal:savePrimalRay()
    local primal_ray_record_ = self.ekk_instance_.primal_ray_record_
    primal_ray_record_:clear()
    primal_ray_record_.index = self.variable_in
    primal_ray_record_.sign = -self.move_in
end

function HEkkPrimal:debugPrimalSimplex(message, initialise)
    if initialise == nil then initialise = false end
    local ekk_instance_ = self.ekk_instance_
    local return_status = ekk_instance_:debugSimplex(message, algorithm, self.solve_phase, initialise)
    if return_status == HighsDebugStatus.kLogicalError then return return_status end
    if initialise then return return_status end
    return_status = ekk_instance_:debugNonbasicFreeColumnSet(self.num_free_col, self.nonbasic_free_col_set)
    if return_status == HighsDebugStatus.kLogicalError then return return_status end
    return HighsDebugStatus.kOk
end

-- HighsDebugStatus debugPrimalSteepestEdgeWeights(const std::string& message);
-- HighsDebugStatus debugPrimalSteepestEdgeWeights(const HighsInt alt_debug_level = -1);
function HEkkPrimal:debugPrimalSteepestEdgeWeights(message_or_alt_debug_level)
    if type(message_or_alt_debug_level) == "string" then
        -- Possibly force the expensive check for development work
        local check_primal_edge_weights = true
        if check_primal_edge_weights then
            local check_all_primal_edge_weights = false
            local alt_debug_level = check_all_primal_edge_weights and H.kHighsDebugLevelExpensive or
                H.kHighsDebugLevelCostly
            return self:debugPrimalSteepestEdgeWeights(alt_debug_level)
        else
            return self:debugPrimalSteepestEdgeWeights(-1)
        end
    end
    local alt_debug_level = message_or_alt_debug_level
    if alt_debug_level == nil then alt_debug_level = -1 end
    local ekk_instance_ = self.ekk_instance_
    local use_debug_level = alt_debug_level >= 0 and alt_debug_level or ekk_instance_.options_.highs_debug_level
    if use_debug_level < H.kHighsDebugLevelCostly then return HighsDebugStatus.kNotChecked end
    local lp = ekk_instance_.lp_
    local num_row = lp.num_row_
    local num_tot = self.num_tot
    local nonbasic_flag = ekk_instance_.basis_.nonbasicFlag_ -- (a copy in C++; not changed here)
    local primal_steepest_edge_weight_norm = 0
    local primal_steepest_edge_weight_error = 0
    local num_check_weight
    local local_col_aq = HVector.new()
    local_col_aq:setup(num_row)
    if use_debug_level < H.kHighsDebugLevelExpensive then
        for iVar = 0, num_tot - 1 do
            primal_steepest_edge_weight_norm = primal_steepest_edge_weight_norm +
                abs(nonbasic_flag[iVar] * self.edge_weight_[iVar])
        end
        -- Just check a few weights
        num_check_weight = max(1, min(10, math.floor(num_tot / 10)))
        for iCheck = 0, num_check_weight - 1 do
            local iVar
            while true do
                iVar = self.random_:integer(num_tot)
                if nonbasic_flag[iVar] ~= 0 then break end
            end
            local true_weight = self:computePrimalSteepestEdgeWeight(iVar, local_col_aq)
            primal_steepest_edge_weight_error = primal_steepest_edge_weight_error +
                abs(self.edge_weight_[iVar] - true_weight)
        end
    else
        -- Check all weights
        num_check_weight = self.num_col
        local updated_primal_edge_weight = H.vecCopy(self.edge_weight_)
        self:computePrimalSteepestEdgeWeights()
        for iVar = 0, num_tot - 1 do
            if nonbasic_flag[iVar] ~= 0 then
                primal_steepest_edge_weight_norm = primal_steepest_edge_weight_norm + abs(self.edge_weight_[iVar])
                local error = abs(updated_primal_edge_weight[iVar] - self.edge_weight_[iVar])
                -- (HiGHS prints the weight if error > 1e-4)
                primal_steepest_edge_weight_error = primal_steepest_edge_weight_error + error
            end
        end
        local edge_weight_ = self.edge_weight_
        for iVar = 0, updated_primal_edge_weight.n - 1 do edge_weight_[iVar] = updated_primal_edge_weight[iVar] end
        edge_weight_.n = updated_primal_edge_weight.n
    end
    -- Now assess the relative error
    local relative_primal_steepest_edge_weight_error = primal_steepest_edge_weight_error /
        primal_steepest_edge_weight_norm
    local large_relative_primal_steepest_edge_weight_error = 1e-3
    if relative_primal_steepest_edge_weight_error > 10 * self.debug_max_relative_primal_steepest_edge_weight_error then
        -- (HiGHS prints the number of weights checked, the error, the norm and the relative error)
        self.debug_max_relative_primal_steepest_edge_weight_error = relative_primal_steepest_edge_weight_error
        if relative_primal_steepest_edge_weight_error > large_relative_primal_steepest_edge_weight_error then
            return HighsDebugStatus.kLargeError
        end
    end
    return HighsDebugStatus.kOk
end

function HEkkPrimal:isBadBasisChange()
    return self.ekk_instance_:isBadBasisChange(SimplexAlgorithm.kPrimal, self.variable_in, self.row_out,
        self.rebuild_reason)
end
