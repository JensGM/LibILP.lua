-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HEkkDual.h and HEkkDual.cpp, HiGHS 1.16.0. MIT licence.
--
-- The class HEkkDual: the dual simplex solver, which iterates on the data of an HEkk.
-- Its PAMI methods (HEkkDualMulti.cpp) are in simplex/HEkkDualMulti.lua.
--
--   local dual_solver = H.HEkkDual.new(ekk)
--   local return_status = dual_solver:solve(force_phase2)
--
-- How the port carries the C++ over:
--
--   * The members keep their names. The pointers into HEkk (jMove, workDual, workValue,
--     workRange, baseLower, baseUpper, baseValue) are the vectors of HEkk, which HEkk never
--     replaces (simplex/HEkk.lua); a_matrix, simplex_nla and analysis are HEkk's lp_.a_matrix_,
--     simplex_nla_ and analysis_.
--   * The arrays of the class (slice_start, slice_a_matrix, slice_ar_matrix, slice_row_ap,
--     multi_choice, multi_finish) are zero-based tables of fixed length, as in C++; slice_dualRow
--     is a vector. MChoice and MFinish are tables with their fields; the HVector_ptr fields of an
--     MFinish refer to the HVectors of an MChoice. MFinish.flipList is a vector.
--   * Methods that take an HVector* take the HVector. correctDualInfeasibilities(count) returns
--     the count it sets (a reference in C++).
--   * SIP and PAMI run on one thread (PORTING.md): what HiGHS spawns as tasks runs in order, at
--     the point where it is spawned, and a parallel for_each is a plain loop.
--   * The timers and logging are dropped (PORTING.md, "No output"); so are the debug reports that
--     only print. assert() is not carried over.
--   * The primal simplex solver that cleans up after the dual simplex is read from H when it is
--     needed (H.HEkkPrimal.new(ekk):solve(true)); while it is not ported, the call raises
--     "not ported: HEkkPrimal".
local H = LibILP.highs

local HVector = H.HVector
local HighsCDouble = H.HighsCDouble
local vec, vecNew, vecResize, vecAssign, vecPush, vecClear, vecCopy =
    H.vec, H.vecNew, H.vecResize, H.vecAssign, H.vecPush, H.vecClear, H.vecCopy
local abs, max, min, floor = math.abs, math.max, math.min, math.floor
local stdmax, stdmin = H.stdmax, H.stdmin

local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsDebugStatus = H.HighsDebugStatus
local SimplexAlgorithm = H.SimplexAlgorithm
local EdgeWeightMode = H.EdgeWeightMode
local ObjSense = H.ObjSense
local BadBasisChangeReason = H.BadBasisChangeReason
local highs_isInfinity = H.highs_isInfinity

local kHighsInf = H.kHighsInf
local kSolvePhaseError, kSolvePhaseExit, kSolvePhaseUnknown = H.kSolvePhaseError, H.kSolvePhaseExit,
    H.kSolvePhaseUnknown
local kSolvePhaseOptimal, kSolvePhase1, kSolvePhase2 = H.kSolvePhaseOptimal, H.kSolvePhase1, H.kSolvePhase2
local kSolvePhasePrimalInfeasibleCleanup = H.kSolvePhasePrimalInfeasibleCleanup
local kSolvePhaseOptimalCleanup = H.kSolvePhaseOptimalCleanup
local kSolvePhaseTabooBasis = H.kSolvePhaseTabooBasis
local kSimplexStrategyDualPlain = H.kSimplexStrategyDualPlain
local kSimplexStrategyDualTasks = H.kSimplexStrategyDualTasks
local kSimplexStrategyDualMulti = H.kSimplexStrategyDualMulti
local kRebuildReasonNo = H.kRebuildReasonNo
local kNoRowChosen = H.kNoRowChosen
local kNonbasicMoveUp = H.kNonbasicMoveUp

-- HEkkDual.h: limit on the number of column slices for parallel calculations. SIP
-- uses num_threads-2 slices; PAMI uses num_threads-1 slices
H.kHighsSlicedLimit = H.kSimplexConcurrencyLimit
local kHighsSlicedLimit = H.kHighsSlicedLimit
local kSimplexConcurrencyLimit = H.kSimplexConcurrencyLimit

local HEkkDual = {}
HEkkDual.__index = HEkkDual
H.HEkkDual = HEkkDual

-- MChoice: multiple CHUZR data
local function newMChoice()
    return {
        row_out = 0,
        baseValue = 0,
        baseLower = 0,
        baseUpper = 0,
        infeasValue = 0,
        infeasEdWt = 0,
        infeasLimit = 0,
        row_ep = HVector.new(),
        col_aq = HVector.new(),
        col_BFRT = HVector.new(),
    }
end

-- MFinish: multiple minor iteration data
local function newMFinish()
    return {
        move_in = 0,
        shiftOut = 0,
        flipList = vec(),

        row_out = 0,
        variable_out = 0,
        variable_in = 0,
        alpha_row = 0,
        theta_primal = 0,
        basicBound = 0,
        basicValue = 0,
        EdWt = 0,
        row_ep = nil,
        col_aq = nil,
        col_BFRT = nil,
    }
end

function HEkkDual.new(simplex)
    -- (port) the seven HVectors are taken from a pool kept for the HEkk, renewed: each holds
    -- what HVector.new() holds (util/HVector.lua); releaseVectors() gives them back after solve()
    local pool = HVector.poolFor(simplex)
    local self = setmetatable({
        algorithm = SimplexAlgorithm.kDual,

        -- Devex scalars
        num_devex_iterations = 0, -- Number of Devex iterations with the current framework
        new_devex_framework = false, -- Set a new Devex framework
        minor_new_devex_framework = false, -- Set a new Devex framework in PAMI minor iterations

        -- References:
        ekk_instance_ = simplex,

        -- Model
        solver_num_row = 0,
        solver_num_col = 0,
        solver_num_tot = 0,
        inv_solver_num_row = 0, -- 1.0 / solver_num_row

        a_matrix = nil,
        simplex_nla = nil,
        analysis = nil,

        jMove = nil,
        workRange = nil,
        baseLower = nil,
        baseUpper = nil,
        baseValue = nil,
        workDual = nil,
        workValue = nil,
        colLower = nil,
        colUpper = nil,
        rowLower = nil,
        rowUpper = nil,
        nonbasicFlag = nil,

        -- Retained value
        initial_basis_is_logical_ = false,

        -- Options
        edge_weight_mode = EdgeWeightMode.kSteepestEdge,
        allow_dual_steepest_edge_to_devex_switch = false,

        Tp = 0, -- Tolerance for primal
        primal_feasibility_tolerance = 0,

        Td = 0, -- Tolerance for dual
        dual_feasibility_tolerance = 0,
        objective_bound = 0,

        force_phase2 = false,
        solve_phase = 0,
        rebuild_reason = 0,

        row_ep = HVector.fromPool(pool),
        row_ap = HVector.fromPool(pool),
        col_aq = HVector.fromPool(pool),
        col_BFRT = HVector.fromPool(pool),
        col_DSE = HVector.fromPool(pool),

        dev_row_ep = HVector.fromPool(pool),
        dev_col_DSE = HVector.fromPool(pool),

        dualRow = H.HEkkDualRow.new(simplex),

        -- Solving related buffers
        dualInfeasCount = 0,

        dualRHS = H.HEkkDualRHS.new(simplex),

        -- Simplex pivotal information
        row_out = 0,
        variable_out = 0,
        move_out = 0, -- -1 from small to lower, +1 to upper
        variable_in = 0,
        delta_primal = 0,
        theta_dual = 0,
        theta_primal = 0,
        alpha_col = 0,
        alpha_row = 0,
        numericalTrouble = 0,
        -- (Local) value of computed weight
        computed_edge_weight = 0,

        check_invert_condition = false,

        -- Partitioned coefficient matrix
        slice_num = 0,
        slice_PRICE = 0,
        slice_start = {},
        slice_a_matrix = {},
        slice_ar_matrix = {},
        slice_row_ap = {},
        slice_dualRow = vec(),

        multi_num = 0,
        multi_chosen = 0,
        multi_iChoice = 0,
        multi_nFinish = 0,
        multi_iteration = 0,
        multi_chooseAgain = 0,
        multi_choice = {},
        multi_finish = {},
    }, HEkkDual)
    for i = 0, kHighsSlicedLimit do self.slice_start[i] = 0 end
    for i = 0, kHighsSlicedLimit - 1 do
        self.slice_a_matrix[i] = H.HighsSparseMatrix.new()
        self.slice_ar_matrix[i] = H.HighsSparseMatrix.new()
        self.slice_row_ap[i] = HVector.new()
    end
    for i = 0, kSimplexConcurrencyLimit - 1 do
        self.multi_choice[i] = newMChoice()
        self.multi_finish[i] = newMFinish()
    end
    -- The constructor
    self:initialiseInstance()
    self.dualRow:setup()
    self.dualRHS:setup()
    if not (self.ekk_instance_.info_.simplex_strategy == kSimplexStrategyDualPlain) then
        self:initialiseInstanceParallel(simplex)
    end
    return self
end

-- (port, not in HiGHS) gives the seven HVectors of new() back to the pool of the HEkk, in the
-- reverse order of taking, once solve() has returned; the solver must not be used after it.
-- The C++ frees them with the solver.
function HEkkDual:releaseVectors()
    local pool = HVector.poolFor(self.ekk_instance_)
    local toPool = HVector.toPool
    toPool(pool, self.dev_col_DSE)
    toPool(pool, self.dev_row_ep)
    toPool(pool, self.col_DSE)
    toPool(pool, self.col_BFRT)
    toPool(pool, self.col_aq)
    toPool(pool, self.row_ap)
    toPool(pool, self.row_ep)
end

function HEkkDual:solve(pass_force_phase2)
    if pass_force_phase2 == nil then pass_force_phase2 = false end
    local ekk_instance_ = self.ekk_instance_
    -- Initialise control data for a particular solve
    self:initialiseSolve()

    if self:debugDualSimplex("Initialise", true) == HighsDebugStatus.kLogicalError then
        return ekk_instance_:returnFromSolve(HighsStatus.kError)
    end
    -- Assumes that the LP has a positive number of rows
    if ekk_instance_:isUnconstrainedLp() then return ekk_instance_:returnFromSolve(HighsStatus.kError) end

    local options = ekk_instance_.options_
    local info = ekk_instance_.info_
    local status = ekk_instance_.status_

    if not self:dualInfoOk(ekk_instance_.lp_) then
        -- (HiGHS logs "HPrimalDual::solve has error in dual information")
        return ekk_instance_:returnFromSolve(HighsStatus.kError)
    end

    -- Possibly use Li dual steepest edge weights by not storing squared
    -- primal infeasibilities
    self:possiblyUseLiDualSteepestEdge()

    if not status.has_invert then
        -- (HiGHS logs "HDual:: Should enter solve with INVERT")
        return ekk_instance_:returnFromSolve(HighsStatus.kError)
    end

    -- Determine the duals without cost perturbation
    ekk_instance_:initialiseCost(SimplexAlgorithm.kDual, kSolvePhaseUnknown)
    ekk_instance_:computeDual()
    ekk_instance_:computeSimplexDualInfeasible()
    -- Record whether the solution with unperturbed costs is dual feasible
    local dual_feasible_with_unperturbed_costs = info.num_dual_infeasibilities == 0
    -- Force phase 2 if dual infeasibilities without cost perturbation
    -- involved fixed variables or were (at most) small
    self.force_phase2 = pass_force_phase2 or
        info.max_dual_infeasibility * info.max_dual_infeasibility < ekk_instance_.options_.dual_feasibility_tolerance
    -- Within the MIP solver, unless the basis supplied was alien, the
    -- simplex solver should be able to start from dual feasibility, so
    -- possibly debug this property. Note that debug_dual_feasible is
    -- set in HEkk::setBasis, and is false if kDebugMipNodeDualFeasible
    -- is false
    -- (HiGHS logs a warning here if ekk_instance_.debug_dual_feasible and not
    -- dual_feasible_with_unperturbed_costs)

    -- Determine whether the solution is near-optimal. Values 1000 and
    -- 1e-3 (ensuring sum<1) are unimportant, as the sum of primal
    -- infeasibilities for near-optimal solutions is typically many
    -- orders of magnitude smaller than 1, and the sum of primal
    -- infeasibilities will be very much larger for non-trivial LPs
    -- that are dual feasible for a logical or crash basis.
    --
    -- Consider there to be no dual infeasibilities if there are none,
    -- or if phase 2 is forced, in which case any dual infeasibilities
    -- will be shifted
    local no_simplex_dual_infeasibilities = dual_feasible_with_unperturbed_costs or self.force_phase2
    local near_optimal = no_simplex_dual_infeasibilities and info.num_primal_infeasibilities < 1000 and
        info.max_primal_infeasibility < 1e-3

    -- Perturb costs according to whether the solution is near-optimal
    local perturb_costs = not near_optimal
    ekk_instance_:initialiseCost(SimplexAlgorithm.kDual, kSolvePhaseUnknown, perturb_costs)
    -- Check whether the time/iteration limit has been reached. First
    -- point at which a non-error return can occur
    if ekk_instance_:bailout() then return ekk_instance_:returnFromSolve(HighsStatus.kWarning) end

    -- Consider initialising edge weights
    if status.has_dual_steepest_edge_weights then
        -- Dual steepest edge weights are known, so possibly check
        ekk_instance_:devDebugDualSteepestEdgeWeights("before solve")
    else
        -- Set up edge weights
        --
        -- Assign unit weights - necessary for Dantzig and Devex, and
        -- correct for steepest edge when B=I so, for clarity, do it for
        -- all. Also ensure that the scattering vector is the right size
        vecAssign(ekk_instance_.dual_edge_weight_, self.solver_num_row, 1.0)
        vecResize(ekk_instance_.scattered_dual_edge_weight_, self.solver_num_tot)
        if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
            -- Intending to using dual steepest edge weights
            --
            -- Exact DSE weights need to be computed if the basis contains
            -- structurals
            if ekk_instance_:logicalBasis() then
                -- Unit weights already set up for B=I
                status.has_dual_steepest_edge_weights = true
            else
                -- Non-logical basis
                if near_optimal then
                    -- Use Devex rather than compute steepest edge weights
                    self.edge_weight_mode = EdgeWeightMode.kDevex
                else
                    -- Compute steepest edge weights
                    ekk_instance_:computeDualSteepestEdgeWeights(true)
                    status.has_dual_steepest_edge_weights = true
                end
            end
        end
        if self.edge_weight_mode == EdgeWeightMode.kDevex then self:initialiseDevexFramework() end
        -- Check on consistency between edge_weight_mode and
        -- status.has_dual_steepest_edge_weights
    end
    -- Resize the copy of scattered edge weights for backtracking
    vecResize(info.backtracking_basis_edge_weight_, self.solver_num_tot)

    if perturb_costs then
        -- Compute the dual values with perturbed costs
        ekk_instance_:computeDual()
        -- Determine the number of dual infeasibilities after fixed
        -- variable flips
        self:computeDualInfeasibilitiesWithFixedVariableFlips()
        self.dualInfeasCount = info.num_dual_infeasibilities
    end

    -- Determine the solve phase
    if self.force_phase2 then
        -- Dual infeasibilities without cost perturbation involved
        -- fixed variables or were (at most) small, so can easily be
        -- removed by flips for fixed variables and shifts for the rest
        self.solve_phase = kSolvePhase2
    else
        -- Phase depends on the number of dual infeasibilities after fixed
        -- variable flips
        self.solve_phase = self.dualInfeasCount > 0 and kSolvePhase1 or kSolvePhase2
    end
    if ekk_instance_:debugOkForSolve(SimplexAlgorithm.kDual, self.solve_phase) == HighsDebugStatus.kLogicalError then
        return ekk_instance_:returnFromSolve(HighsStatus.kError)
    end
    --
    -- The major solving loop
    --
    while self.solve_phase ~= 0 do
        local it0 = ekk_instance_.iteration_count_
        -- When starting a new phase the (updated) dual objective function
        -- value isn't known. Indicate this so that when the value
        -- computed from scratch in rebuild() isn't checked against the
        -- the updated value
        status.has_dual_objective_value = false
        if self.solve_phase == kSolvePhaseUnknown then
            -- Reset the phase 2 bounds so that true number of dual
            -- infeasibilities can be determined
            ekk_instance_:initialiseBound(SimplexAlgorithm.kDual, kSolvePhaseUnknown)
            ekk_instance_:initialiseNonbasicValueAndMove()
            -- Determine the number of unavoidable dual infeasibilities, and
            -- hence the solve phase
            self:computeDualInfeasibilitiesWithFixedVariableFlips()
            self.dualInfeasCount = info.num_dual_infeasibilities
            self.solve_phase = self.dualInfeasCount > 0 and kSolvePhase1 or kSolvePhase2
            if info.backtracking_ then
                -- Backtracking, so set the bounds and primal values
                ekk_instance_:initialiseBound(SimplexAlgorithm.kDual, self.solve_phase)
                ekk_instance_:initialiseNonbasicValueAndMove()
                -- Can now forget that we might have been backtracking
                info.backtracking_ = false
            end
        end
        if self.solve_phase == kSolvePhase1 then
            -- Phase 1
            self:solvePhase1()
            info.dual_phase1_iteration_count = info.dual_phase1_iteration_count + (ekk_instance_.iteration_count_ - it0)
        elseif self.solve_phase == kSolvePhase2 then
            -- Phase 2
            self:solvePhase2()
            info.dual_phase2_iteration_count = info.dual_phase2_iteration_count + (ekk_instance_.iteration_count_ - it0)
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
            -- Only basis change is taboo
            ekk_instance_.model_status_ = HighsModelStatus.kUnknown
            return ekk_instance_:returnFromSolve(HighsStatus.kWarning)
        end
        if self.solve_phase == kSolvePhaseError then
            -- Solver error so return HighsStatus::kError
            return ekk_instance_:returnFromSolve(HighsStatus.kError)
        end
        if self.solve_phase == kSolvePhaseExit then
            -- LP identified as not having an optimal solution
            break
        end
        if self.solve_phase == kSolvePhaseOptimalCleanup or self.solve_phase == kSolvePhasePrimalInfeasibleCleanup then
            -- Dual infeasibilities after phase 2 which ends either
            --
            -- primal feasible with dual infeasibilities, so use primal
            -- simplex to clean up expecting to identify optimality
            --
            -- primal infeasible with dual infeasibilities so use primal
            -- simplex to clean up expecting to identify (primal)
            -- infeasibility
            break
        end
        -- If solve_phase == kSolvePhaseOptimal == 0 then major solving
        -- loop ends naturally since solve_phase is false
    end
    -- If bailing out, should have returned already
    -- Should only have these cases
    -- Can't be solve_phase == kSolvePhase1 since this requires simplex
    -- solver to have continued after identifying dual infeasibility.
    if self.solve_phase == kSolvePhaseOptimalCleanup or self.solve_phase == kSolvePhasePrimalInfeasibleCleanup then
        ekk_instance_.dual_simplex_cleanup_level_ = ekk_instance_.dual_simplex_cleanup_level_ + 1
        if self.solve_phase == kSolvePhasePrimalInfeasibleCleanup then
            -- Primal and dual infeasibilities aren't known when cleaning up
            -- after suspected unboundedness in dual phase 2. All that's
            -- known is that cost shifting was required to get dual
            -- feasibility after removing cost perturbations, and dual
            -- simplex iterations may also have been done. This is unlike
            -- clean-up of dual infeasibilities after suspected optimality,
            -- when no shifting and dual simplex iterations are done after
            -- removing cost perturbations.
            --
            -- Determine the primal and dual infeasibilities
            ekk_instance_:computeSimplexInfeasible()
        end
        if ekk_instance_.dual_simplex_cleanup_level_ > options.max_dual_simplex_cleanup_level then
            -- No clean up. Dual simplex was optimal or unbounded with
            -- unperturbed costs, so say that the scaled LP has been solved
            -- optimally. Optimality or infeasibility for the unscaled LP
            -- are unlikely but will still be assessed honestly, so leave it
            -- to the user to decide whether the solution can be accepted.
            if self.solve_phase == kSolvePhaseOptimalCleanup then
                ekk_instance_.model_status_ = HighsModelStatus.kOptimal
            else
                ekk_instance_.model_status_ = HighsModelStatus.kInfeasible
            end
        else
            -- Use primal simplex to clean up. This usually yields
            -- optimality or infeasibility (according to whether solve_phase
            -- is kSolvePhaseOptimalCleanup or
            -- kSolvePhasePrimalInfeasibleCleanup) but can yield
            -- unboundedness. Time/iteration limit return is, of course,
            -- possible, as are solver error
            local return_status = HighsStatus.kOk
            -- Switch off any bound perturbation
            local save_primal_simplex_bound_perturbation_multiplier = info.primal_simplex_bound_perturbation_multiplier
            info.primal_simplex_bound_perturbation_multiplier = 0
            local HEkkPrimal = H.HEkkPrimal
            if not HEkkPrimal then H.notPorted("HEkkPrimal") end
            local primal_solver = HEkkPrimal.new(ekk_instance_)
            local call_status = primal_solver:solve(true)
            primal_solver:releaseVectors() -- (port: the C++ frees them with the solver)
            -- Restore any bound perturbation
            info.primal_simplex_bound_perturbation_multiplier = save_primal_simplex_bound_perturbation_multiplier
            return_status = H.interpretCallStatus(options.log_options, call_status, return_status, "HEkkPrimal::solve")
            -- Reset called_return_from_solve_ to be false, since it's
            -- called for this solve
            ekk_instance_.called_return_from_solve_ = false
            if return_status ~= HighsStatus.kOk then return ekk_instance_:returnFromSolve(return_status) end
            -- (HiGHS logs a warning if the clean up yields optimality with infeasibilities)
        end
    end
    if ekk_instance_:debugOkForSolve(SimplexAlgorithm.kDual, self.solve_phase) == HighsDebugStatus.kLogicalError then
        return ekk_instance_:returnFromSolve(HighsStatus.kError)
    end
    return ekk_instance_:returnFromSolve(HighsStatus.kOk)
end

function HEkkDual:initialiseInstance()
    -- Called in constructor for HEkkDual class
    -- Copy size, matrix and simplex NLA
    local ekk_instance_ = self.ekk_instance_

    self.solver_num_col = ekk_instance_.lp_.num_col_
    self.solver_num_row = ekk_instance_.lp_.num_row_
    self.solver_num_tot = self.solver_num_col + self.solver_num_row
    self.inv_solver_num_row = 1.0 / self.solver_num_row

    self.a_matrix = ekk_instance_.lp_.a_matrix_
    self.simplex_nla = ekk_instance_.simplex_nla_
    self.analysis = ekk_instance_.analysis_

    -- Copy pointers
    self.jMove = ekk_instance_.basis_.nonbasicMove_
    self.workDual = ekk_instance_.info_.workDual_
    self.workValue = ekk_instance_.info_.workValue_
    self.workRange = ekk_instance_.info_.workRange_
    self.baseLower = ekk_instance_.info_.baseLower_
    self.baseUpper = ekk_instance_.info_.baseUpper_
    self.baseValue = ekk_instance_.info_.baseValue_

    -- Setup local vectors
    local solver_num_row = self.solver_num_row
    self.col_DSE:setup(solver_num_row)
    self.col_BFRT:setup(solver_num_row)
    self.col_aq:setup(solver_num_row)
    self.row_ep:setup(solver_num_row)
    self.row_ap:setup(self.solver_num_col)

    self.dev_row_ep:setup(solver_num_row)
    self.dev_col_DSE:setup(solver_num_row)

    -- Setup other buffers
    self.dualRow:setup()
    self.dualRHS:setup()
end

function HEkkDual:initialiseInstanceParallel(simplex)
    local ekk_instance_ = self.ekk_instance_
    -- No need to call this with kSimplexStrategyDualPlain
    if ekk_instance_.info_.simplex_strategy == kSimplexStrategyDualPlain then return end

    -- Identify the (current) number of HiGHS tasks to be used
    local num_concurrency = ekk_instance_.info_.num_concurrency

    local pass_num_slice
    if ekk_instance_.info_.simplex_strategy == kSimplexStrategyDualTasks then
        -- Initialize for tasks
        pass_num_slice = num_concurrency - 2
        -- (HiGHS logs a warning if pass_num_slice <= 0)
    else
        -- Initialize for multi
        self.multi_num = num_concurrency
        if self.multi_num < 1 then self.multi_num = 1 end
        if self.multi_num > kSimplexConcurrencyLimit then self.multi_num = kSimplexConcurrencyLimit end
        for i = 0, self.multi_num - 1 do
            local choice = self.multi_choice[i]
            choice.row_out = -1
            choice.row_ep:setup(self.solver_num_row)
            choice.col_aq:setup(self.solver_num_row)
            choice.col_BFRT:setup(self.solver_num_row)
        end
        pass_num_slice = max(self.multi_num - 1, 1)
        -- (HiGHS logs a warning if pass_num_slice <= 0)
    end
    -- Create the multiple HEkkDualRow instances: one for each column
    -- slice
    for i = 0, pass_num_slice - 1 do vecPush(self.slice_dualRow, H.HEkkDualRow.new(simplex)) end
    -- Initialise the column slices
    self:initSlice(pass_num_slice)
    self.multi_iteration = 0
end

function HEkkDual:initSlice(initial_num_slice)
    local ekk_instance_ = self.ekk_instance_
    local solver_num_col = self.solver_num_col
    local slice_start = self.slice_start
    -- Number of slices
    self.slice_num = initial_num_slice
    if self.slice_num < 1 then self.slice_num = 1 end
    if self.slice_num > kHighsSlicedLimit then
        -- (HiGHS logs a warning)
        self.slice_num = kHighsSlicedLimit
    end

    -- Alias to the matrix
    local Astart = self.a_matrix.start_
    local AcountX = Astart[solver_num_col]

    -- Figure out partition weight
    local sliced_countX = AcountX / self.slice_num
    slice_start[0] = 0
    for i = 0, self.slice_num - 2 do
        local endColumn = slice_start[i] + 1 -- At least one column
        local endX = Astart[endColumn]
        local stopX = floor((i + 1) * sliced_countX)
        while endX < stopX do
            endColumn = endColumn + 1
            endX = Astart[endColumn]
        end
        slice_start[i + 1] = endColumn
        if endColumn >= solver_num_col then
            self.slice_num = i -- SHRINK
            break
        end
    end
    slice_start[self.slice_num] = solver_num_col

    -- Partition the matrix, row_ap and related packet
    local sliced_Astart = vec()
    for i = 0, self.slice_num - 1 do
        -- The matrix
        local from_col = slice_start[i]
        local to_col = slice_start[i + 1] - 1
        local slice_num_col = slice_start[i + 1] - from_col
        local from_el = Astart[from_col]
        vecResize(sliced_Astart, slice_num_col + 1)
        for k = 0, slice_num_col do sliced_Astart[k] = Astart[k + from_col] - from_el end
        self.slice_a_matrix[i]:createSlice(ekk_instance_.lp_.a_matrix_, from_col, to_col)
        self.slice_ar_matrix[i]:createRowwise(self.slice_a_matrix[i])

        -- The row_ap and its packages
        self.slice_row_ap[i]:setup(slice_num_col)
        self.slice_dualRow[i]:setupSlice(slice_num_col)
    end
end

function HEkkDual:initialiseSolve()
    local ekk_instance_ = self.ekk_instance_
    -- Copy values of simplex solver options to dual simplex options
    self.primal_feasibility_tolerance = ekk_instance_.options_.primal_feasibility_tolerance
    self.dual_feasibility_tolerance = ekk_instance_.options_.dual_feasibility_tolerance
    self.objective_bound = ekk_instance_.options_.objective_bound

    -- Copy tolerances
    -- ToDo: Eliminate these horribly-named unnecessary copies!
    self.Tp = self.primal_feasibility_tolerance
    self.Td = self.dual_feasibility_tolerance

    self.initial_basis_is_logical_ = true
    local basicIndex_ = ekk_instance_.basis_.basicIndex_
    for iRow = 0, self.solver_num_row - 1 do
        if basicIndex_[iRow] < self.solver_num_col then
            self.initial_basis_is_logical_ = false
            break
        end
    end

    self:interpretDualEdgeWeightStrategy(ekk_instance_.info_.dual_edge_weight_strategy)

    -- Initialise model and run status values
    ekk_instance_.model_status_ = HighsModelStatus.kNotset
    ekk_instance_.solve_bailout_ = false
    ekk_instance_.called_return_from_solve_ = false
    ekk_instance_.exit_algorithm_ = SimplexAlgorithm.kDual

    self.rebuild_reason = kRebuildReasonNo
end

-- One iteration of the inner loops of solvePhase1 and solvePhase2
local function iterateByStrategy(self, simplex_strategy)
    if simplex_strategy == kSimplexStrategyDualTasks then
        self:iterateTasks()
    elseif simplex_strategy == kSimplexStrategyDualMulti then
        self:iterateMulti()
    else
        -- default: kSimplexStrategyDualPlain
        self:iterate()
    end
end

function HEkkDual:solvePhase1()
    -- Performs dual phase 1 iterations. Returns solve_phase with value
    --
    -- kSolvePhaseError => Solver error
    --
    -- kSolvePhaseTabooBasis => Only basis change is taboo
    --
    -- kSolvePhaseExit => LP identified as dual infeasible
    --
    -- kSolvePhaseUnknown => Back-tracking due to singularity
    --
    -- kSolvePhase1 => Dual infeasibility suspected, but have to go out
    -- and back in to solvePhase1 to perform fresh rebuild. Also if
    -- bailing out due to reaching time/iteration limit.
    --
    -- kSolvePhase2 => Continue with dual phase 2 iterations
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local status = ekk_instance_.status_
    -- When starting a new phase the (updated) dual objective function
    -- value isn't known. Indicate this so that when the value computed
    -- from scratch in build() isn't checked against the updated
    -- value
    status.has_primal_objective_value = false
    status.has_dual_objective_value = false
    -- Set rebuild_reason so that it's assigned when first tested
    self.rebuild_reason = kRebuildReasonNo
    -- Use to set solve_phase = kSolvePhase1 and ekk_instance_.solve_bailout_ =
    -- false so they are set if solvePhase1() is called directly - but it never is
    if ekk_instance_:bailout() then return end
    -- Report the phase start
    -- Switch to dual phase 1 bounds
    ekk_instance_:initialiseBound(SimplexAlgorithm.kDual, self.solve_phase)
    ekk_instance_:initialiseNonbasicValueAndMove()
    -- Free variables are boxed in phase 1, so the list of free variables
    -- created at the start of any earlier phase 2 must not be used (#2300)
    self.dualRow.freeList:clear()

    -- If there's no backtracking basis, save the initial basis in case of
    -- backtracking
    if not info.valid_backtracking_basis_ then ekk_instance_:putBacktrackingBasis() end

    -- Main solving structure
    while true do
        self:rebuild()
        if self.solve_phase == kSolvePhaseError then
            ekk_instance_.model_status_ = HighsModelStatus.kSolveError
            return
        end
        if self.solve_phase == kSolvePhaseUnknown then
            -- If backtracking, may change phase, so drop out
            return
        end
        if ekk_instance_:bailout() then break end
        while true do
            if self:debugDualSimplex("Before iteration") == HighsDebugStatus.kLogicalError then
                self.solve_phase = kSolvePhaseError
                return
            end
            iterateByStrategy(self, info.simplex_strategy)
            if ekk_instance_:bailout() then break end
            if self.rebuild_reason ~= 0 then break end
        end
        if ekk_instance_.solve_bailout_ then break end
        -- If the data are fresh from rebuild(), possibly break out of the
        -- outer loop to see what's occurred
        --
        -- Deciding whether to rebuild is now more complicated if
        -- refactorization is being avoided, since
        -- status.has_fresh_rebuild being true may not imply that there is
        -- a fresh factorization
        --
        local finished = status.has_fresh_rebuild and not ekk_instance_:rebuildRefactor(self.rebuild_reason)
        if finished and ekk_instance_:tabooBadBasisChange() then
            -- A bad basis change has had to be made taboo without any other
            -- basis changes having been performed from a fresh rebuild. In
            -- other words, the only basis change that could be made is not
            -- permitted, so no definitive statement about the LP can be
            -- made.
            self.solve_phase = kSolvePhaseTabooBasis
            return
        end
        if finished then break end
    end
    -- Possibly return due to bailing out, having now stopped
    -- IterateClock
    if ekk_instance_.solve_bailout_ then return end

    -- If bailing out, should have done so already
    -- Assess outcome of dual phase 1
    if self.row_out == kNoRowChosen then
        -- Optimal in phase 1
        if info.dual_objective_value == 0 then
            -- Zero phase 1 objective so go to phase 2
            --
            -- This is the usual way to exit phase 1. Although the test
            -- looks ambitious, the dual objective is the sum of products of
            -- primal and dual values for nonbasic variables. For dual
            -- simplex phase 1, the primal bounds are set so that when the
            -- dual value is feasible, the primal value is set to
            -- zero. Otherwise the value is +1/-1 according to the required
            -- sign of the dual, except for free variables, where the bounds
            -- are [-1000, 1000].
            --
            -- OK if costs are perturbed, since they remain perturbed in phase 2 until
            -- the final clean-up
            self.solve_phase = kSolvePhase2
        else
            -- A nonzero dual objective value at an optimal solution of
            -- phase 1 means that there may be dual infeasibilities. If the
            -- objective value is very negative, then it's clear
            -- enough. However, if it's small in magnitude, it could be the
            -- sum of values, all of which are smaller than the dual
            -- feasibility tolerance. Plus there may be cost perturbations
            -- to remove before reliable conclusions on dual infeasibility
            -- of the (scaled) LP being solved can be drawn.
            --
            -- If assessPhase1Optimality() is happy that there are no dual
            -- infeasibilities, it will set solve_phase = kSolvePhase2;
            self:assessPhase1Optimality()
        end
    elseif self.rebuild_reason == H.kRebuildReasonChooseColumnFail or
        self.rebuild_reason == H.kRebuildReasonExcessivePrimalValue then
        -- chooseColumn has failed or excessive primal values have been
        -- created Behave as "Report strange issues" below
        self.solve_phase = kSolvePhaseError
        -- Solve error is opaque to users, so put in some logging
        if self.rebuild_reason == H.kRebuildReasonChooseColumnFail then
            H.highsLogUser(ekk_instance_.options_.log_options, H.HighsLogType.kError,
                "Dual simplex ratio test failed due to excessive dual values: " ..
                "consider scaling down the LP objective coefficients\n")
        else
            H.highsLogUser(ekk_instance_.options_.log_options, H.HighsLogType.kError,
                "Dual simplex detected excessive primal values: consider " ..
                "scaling down the LP bounds\n")
        end
        ekk_instance_.model_status_ = HighsModelStatus.kSolveError
    elseif self.variable_in == -1 then
        -- We got dual phase 1 unbounded - strange
        -- This use of costs_alt_perturbed is (unsurprisingly) not
        -- executed by ctest
        --
        -- assert(99==1);
        if ekk_instance_.info_.costs_perturbed then
            -- Clean up perturbation
            self:cleanup()
            if self.dualInfeasCount == 0 then
                -- No dual infeasibilities and (since unbounded) at least zero
                -- phase 1 objective so go to phase 2
                self.solve_phase = kSolvePhase2
            end
        else
            -- Report strange issues
            self.solve_phase = kSolvePhaseError
            ekk_instance_.model_status_ = HighsModelStatus.kSolveError
        end
    end

    -- Debug here since not all simplex data will be correct until after
    -- rebuild() when switching to Phase 2
    --
    -- Also have to avoid debug when the model status is not set and
    -- there are dual infeasibilities, since this happens legitimately
    -- when the LP is dual infeasible. However, the model status can't
    -- be set to dual infeasible until perturbations have been removed.
    --
    local no_debug = ekk_instance_.info_.num_dual_infeasibilities > 0 and
        ekk_instance_.model_status_ == HighsModelStatus.kNotset
    if not no_debug then
        if self:debugDualSimplex("End of solvePhase1") == HighsDebugStatus.kLogicalError then
            self.solve_phase = kSolvePhaseError
            return
        end
    end

    -- Can also get here with solve_phase = kSolvePhaseError
    -- (HiGHS logs if solve_phase is not kSolvePhase1, kSolvePhase2, kSolvePhaseExit or kSolvePhaseError)
    local solve_phase = self.solve_phase
    if solve_phase == kSolvePhase2 or solve_phase == kSolvePhaseExit or solve_phase == kSolvePhaseError then
        -- Moving to phase 2 or exiting, so make sure that the simplex
        -- bounds and nonbasic value/move correspond to the LP
        ekk_instance_:initialiseBound(SimplexAlgorithm.kDual, kSolvePhase2)
        ekk_instance_:initialiseNonbasicValueAndMove()
        if solve_phase == kSolvePhase2 then
            -- Moving to phase 2 so possibly reinstate cost perturbation
            if ekk_instance_.dual_simplex_phase1_cleanup_level_ <
                ekk_instance_.options_.max_dual_simplex_phase1_cleanup_level then
                -- Allow cost perturbation for now, but may have to prevent it
                -- to avoid cleanup-perturbation loops
                info.allow_cost_shifting = true
                info.allow_cost_perturbation = true
            end
            -- Comment if cost perturbation is not permitted
        end
    end
end

function HEkkDual:solvePhase2()
    -- Performs dual phase 2 iterations. Returns solve_phase with value
    --
    -- kSolvePhaseError => Solver error
    --
    -- kSolvePhaseTabooBasis => Only basis change is taboo
    --
    -- kSolvePhaseExit => LP identified as not having an optimal solution
    --
    -- kSolvePhaseUnknown => Back-tracking due to singularity
    --
    -- kSolvePhaseOptimal => Primal feasible and no dual infeasibilities =>
    -- Optimal
    --
    -- kSolvePhase1 => Primal feasible and dual infeasibilities.
    --
    -- kSolvePhase2 => Dual unboundedness suspected, but have to go out
    -- and back in to solvePhase2 to perform fresh rebuild. Also if
    -- bailing out due to reaching time/iteration limit or dual
    -- objective
    --
    -- kSolvePhaseOptimalCleanup => Continue with primal phase 2 iterations to
    -- clean up dual infeasibilities
    --
    -- Have to set multi_chooseAgain = 1 since it may come in set to 0
    -- from the end of Phase 1, implying that there is a set of
    -- attractive candidates to choose from in minorChooseRow() so
    -- majorChooseRow() is unnecessary. If there are no such candidates
    -- optimality may be declared in error. Previously, the forced
    -- reinversion in the rebuild at the start of phase 2 led to
    -- update_count == 0 causing multi_chooseAgain to be set to 1 in
    -- majorChooseRow!
    self.multi_chooseAgain = 1
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local status = ekk_instance_.status_
    -- When starting a new phase the (updated) dual objective function
    -- value isn't known. Indicate this so that when the value computed
    -- from scratch in build() isn't checked against the updated
    -- value
    status.has_primal_objective_value = false
    status.has_dual_objective_value = false
    -- Set rebuild_reason so that it's assigned when first tested
    self.rebuild_reason = kRebuildReasonNo
    -- Set solve_phase = kSolvePhase2 and ekk_instance_.solve_bailout_ = false so
    -- they are set if solvePhase2() is called directly
    self.solve_phase = kSolvePhase2
    ekk_instance_.solve_bailout_ = false
    if ekk_instance_:bailout() then return end
    -- Report the phase start
    -- Collect free variables
    self.dualRow:createFreelist()

    -- If there's no backtracking basis, save the initial basis in case
    -- of backtracking
    if not info.valid_backtracking_basis_ then ekk_instance_:putBacktrackingBasis() end

    -- Main solving structure
    while true do
        -- Outer loop of solvePhase2()
        -- Rebuild all values, reinverting B if updates have been performed
        self:rebuild()
        if self.solve_phase == kSolvePhaseError then
            ekk_instance_.model_status_ = HighsModelStatus.kSolveError
            return
        end
        if self.solve_phase == kSolvePhaseUnknown then
            -- If backtracking, may change phase, so drop out
            return
        end
        if ekk_instance_:bailout() then break end
        if self:bailoutOnDualObjective() then break end
        if self.dualInfeasCount > 0 then break end
        while true do
            -- Inner loop of solvePhase2()
            -- Performs one iteration in case kSimplexStrategyDualPlain:
            if self:debugDualSimplex("Before iteration") == HighsDebugStatus.kLogicalError then
                self.solve_phase = kSolvePhaseError
                return
            end
            iterateByStrategy(self, info.simplex_strategy)
            if ekk_instance_:bailout() then break end
            if self:bailoutOnDualObjective() then break end

            -- If possibly dual unbounded, assess whether this implies
            -- primal infeasibility.
            if self.rebuild_reason == H.kRebuildReasonPossiblyDualUnbounded then self:assessPossiblyDualUnbounded() end

            if self.rebuild_reason ~= 0 then break end
        end
        if ekk_instance_.solve_bailout_ then break end
        -- If the data are fresh from rebuild(), possibly break out of the
        -- outer loop to see what's occurred
        local finished = status.has_fresh_rebuild and not ekk_instance_:rebuildRefactor(self.rebuild_reason)
        -- ToDo: Handle the following more elegantly as the first case of
        -- "Assess outcome of dual phase 2"
        if finished and ekk_instance_:tabooBadBasisChange() then
            -- A bad basis change has had to be made taboo without any other
            -- basis changes having been performed from a fresh rebuild. In
            -- other words, the only basis change that could be made is not
            -- permitted, so no definitive statement about the LP can be
            -- made.
            self.solve_phase = kSolvePhaseTabooBasis
            return
        end
        if finished then break end
    end
    -- Possibly return due to bailing out, having now stopped
    -- IterateClock
    if ekk_instance_.solve_bailout_ then return end

    -- If bailing out, should have done so already
    -- Assess outcome of dual phase 2
    if self.dualInfeasCount > 0 then
        -- There are dual infeasibilities so possibly switch to Phase 1 and
        -- return. "Possibly" because, if dual infeasibility has already
        -- been shown, primal simplex is used to distinguish primal
        -- unboundedness from primal infeasibility
        self.solve_phase = kSolvePhase1
    elseif self.row_out == kNoRowChosen then
        -- There is no candidate in CHUZR, even after rebuild so probably optimal
        -- Remove any cost perturbations and see if basis is still dual feasible
        self:cleanup()
        if self.dualInfeasCount > 0 then
            -- There are dual infeasibilities, so consider performing primal
            -- simplex iterations to get dual feasibility
            self.solve_phase = kSolvePhaseOptimalCleanup
        else
            -- There are no dual infeasibilities so optimal!
            self.solve_phase = kSolvePhaseOptimal
            ekk_instance_.model_status_ = HighsModelStatus.kOptimal
        end
    elseif self.rebuild_reason == H.kRebuildReasonChooseColumnFail or
        self.rebuild_reason == H.kRebuildReasonExcessivePrimalValue then
        -- chooseColumn has failed or excessive primal values have been
        -- created Behave as "Report strange issues" below
        self.solve_phase = kSolvePhaseError
        -- Solve error is opaque to users, so put in some logging
        if self.rebuild_reason == H.kRebuildReasonChooseColumnFail then
            H.highsLogUser(ekk_instance_.options_.log_options, H.HighsLogType.kError,
                "Dual simplex ratio test failed due to excessive dual values: " ..
                "consider scaling down the LP objective coefficients\n")
        else
            H.highsLogUser(ekk_instance_.options_.log_options, H.HighsLogType.kError,
                "Dual simplex detected excessive primal values: consider " ..
                "scaling down the LP bounds\n")
        end
        ekk_instance_.model_status_ = HighsModelStatus.kSolveError
    else
        -- Can only be that primal infeasibility has been detected
    end
    -- Possibly debug unless before primal simplex clean-up (in which
    -- case there will be dual infeasibilities).
    if self.solve_phase ~= kSolvePhaseOptimalCleanup then
        if self:debugDualSimplex("End of solvePhase2") == HighsDebugStatus.kLogicalError then
            self.solve_phase = kSolvePhaseError
            return
        end
    end
end

function HEkkDual:rebuild()
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local status = ekk_instance_.status_
    -- Clear taboo flag from any bad basis changes
    ekk_instance_:clearBadBasisChangeTabooFlag()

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
    H.tick() -- (the port's yield point)

    local alt_debug_level = -1
    --  if (ekk_instance_.debug_solve_report_) alt_debug_level =
    --  kHighsDebugLevelExpensive;
    ekk_instance_:debugNlaCheckInvert("HEkkDual::rebuild", alt_debug_level)

    if not ekk_instance_.status_.has_ar_matrix then
        -- Don't have the row-wise matrix, so reinitialise it
        --
        -- Should only happen when backtracking
        ekk_instance_:initialisePartitionedRowwiseMatrix()
    end

    -- Record whether the update objective value should be tested. If
    -- the objective value is known, then the updated objective value
    -- should be correct - once the correction due to recomputing the
    -- dual values has been applied.
    --
    -- Note that computePrimalObjectiveValue sets
    -- has_primal_objective_value
    local check_updated_objective_value = status.has_dual_objective_value
    local previous_dual_objective_value = -kHighsInf
    if check_updated_objective_value then
        --    debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase,
        --    "Before computeDual");
        previous_dual_objective_value = info.updated_dual_objective_value
    else
        -- Reset the knowledge of previous objective values
        --    debugUpdatedObjectiveValue(ekk_instance_, algorithm, -1, "");
    end
    -- Recompute dual solution
    ekk_instance_:computeDual()
    H.tick() -- (the port's yield point)

    if info.backtracking_ then
        -- If backtracking, may change phase, so drop out
        self.solve_phase = kSolvePhaseUnknown
        return
    end
    self.dualInfeasCount = self:correctDualInfeasibilities(self.dualInfeasCount)
    H.tick() -- (the port's yield point)

    -- Recompute primal solution
    ekk_instance_:computePrimal()
    H.tick() -- (the port's yield point)

    -- Collect primal infeasible as a list
    self.dualRHS:createArrayOfPrimalInfeasibilities()
    self.dualRHS:createInfeasList(ekk_instance_.info_.col_aq_density)

    -- Dual objective section
    --
    ekk_instance_:computeDualObjectiveValue(self.solve_phase)

    if check_updated_objective_value then
        -- Apply the objective value correction due to computing duals
        -- from scratch.
        local dual_objective_value_correction = info.dual_objective_value - previous_dual_objective_value
        info.updated_dual_objective_value = info.updated_dual_objective_value + dual_objective_value_correction
        --    debugUpdatedObjectiveValue(ekk_instance_, algorithm);
    end
    -- Now that there's a new dual_objective_value, reset the updated
    -- value
    info.updated_dual_objective_value = info.dual_objective_value

    if not info.run_quiet then
        ekk_instance_:computeInfeasibilitiesForReporting(SimplexAlgorithm.kDual, self.solve_phase)
        self:reportRebuild(local_rebuild_reason)
    end

    -- Record the synthetic clock for INVERT, and zero it for UPDATE
    ekk_instance_:resetSyntheticClock()

    -- Dual simplex doesn't maintain the number of primal
    -- infeasibilities, so set it to an illegal value now
    ekk_instance_:invalidatePrimalInfeasibilityRecord()
    -- Although dual simplex should always be dual feasible,
    -- infeasibilities are only corrected in rebuild
    ekk_instance_:invalidateDualInfeasibilityRecord()

    -- Data are fresh from rebuild
    status.has_fresh_rebuild = true
end

function HEkkDual:cleanup()
    local ekk_instance_ = self.ekk_instance_
    if self.solve_phase == kSolvePhase1 then
        -- Take action to prevent infinite loop. Shouldn't get to this
        -- stage, since cost perturbation isn't permitted unless the dual
        -- simplex phase 1 cleanup level is less than the limit
        ekk_instance_.dual_simplex_phase1_cleanup_level_ = ekk_instance_.dual_simplex_phase1_cleanup_level_ + 1
        -- (HiGHS logs an error if the level exceeds max_dual_simplex_phase1_cleanup_level)
    end
    local info = ekk_instance_.info_
    -- Remove perturbation and don't permit further perturbation
    ekk_instance_:initialiseCost(SimplexAlgorithm.kDual, kSolvePhaseUnknown)
    info.allow_cost_perturbation = false
    -- No solve_phase term in initialiseBound is surely an omission -
    -- when cleanup called in phase 1
    ekk_instance_:initialiseBound(SimplexAlgorithm.kDual, self.solve_phase)
    -- Possibly take a copy of the original duals before recomputing them
    local original_workDual
    if ekk_instance_.options_.highs_debug_level > H.kHighsDebugLevelCheap then
        original_workDual = vecCopy(info.workDual_)
    end
    -- Compute the dual values
    ekk_instance_:computeDual()
    -- Possibly analyse the change in duals
    --  debugCleanup(ekk_instance_, original_workDual);
    -- Compute the dual infeasibilities
    ekk_instance_:computeSimplexDualInfeasible()
    self.dualInfeasCount = ekk_instance_.info_.num_dual_infeasibilities

    -- Compute the dual objective value
    ekk_instance_:computeDualObjectiveValue(self.solve_phase)
    -- Now that there's a new dual_objective_value, reset the updated
    -- value
    info.updated_dual_objective_value = info.dual_objective_value

    if not info.run_quiet then
        -- Report the primal infeasibilities
        ekk_instance_:computeSimplexPrimalInfeasible()
        -- In phase 1, report the simplex LP dual infeasibilities
        -- In phase 2, report the simplex dual infeasibilities (known)
        if self.solve_phase == kSolvePhase1 then ekk_instance_:computeSimplexLpDualInfeasible() end
        self:reportRebuild(H.kRebuildReasonCleanup)
    end
end

function HEkkDual:iterate()
    -- This is the main iteration loop for dual revised simplex. All the
    -- methods have as their first line if (rebuild_reason) return;, where
    -- rebuild_reason is, for example, set to 1 when CHUZR finds no
    -- candidate. This causes a break from the inner loop of
    -- solvePhase% and, hence, a call to rebuild()

    -- Reporting:
    -- Row-wise matrix after update in updateMatrix(variable_in, variable_out);
    local ekk_instance_ = self.ekk_instance_
    local from_check_iter = 0
    local to_check_iter = from_check_iter + 100
    if ekk_instance_.debug_solve_report_ then
        ekk_instance_.debug_iteration_report_ = ekk_instance_.iteration_count_ >= from_check_iter and
            ekk_instance_.iteration_count_ <= to_check_iter
        -- (HiGHS prints "HEkkDual::iterate Debug iteration" here)
    end

    self:chooseRow()
    H.tick() -- (the port's yield point)

    self:chooseColumn(self.row_ep)
    H.tick() -- (the port's yield point)

    if self:isBadBasisChange() then return end

    self:updateFtranBFRT()

    -- updateFtran(); computes the pivotal column in the data structure "column"
    self:updateFtran()

    -- updateFtranDSE performs the DSE FTRAN on pi_p
    if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then self:updateFtranDSE(self.row_ep) end
    H.tick() -- (the port's yield point)

    -- updateVerify() Checks row-wise pivot against column-wise pivot for
    -- numerical trouble
    self:updateVerify()

    -- updateDual() Updates the dual values
    self:updateDual()

    --  debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase, "Before
    --  updatePrimal");
    -- updatePrimal(&row_ep); Updates the primal values and the edge weights
    self:updatePrimal(self.row_ep)
    -- After primal update in dual simplex the primal objective value is not known
    ekk_instance_.status_.has_primal_objective_value = false
    --  debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase, "After
    --  updatePrimal");

    -- Update the records of chosen rows and pivots
    --  ekk_instance_.info_.pivot_.push_back(alpha_row);
    --  ekk_instance_.info_.index_chosen_.push_back(row_out);

    -- Update the basis representation
    self:updatePivots()

    if self.new_devex_framework then
        -- Initialise new Devex framework
        self:initialiseDevexFramework()
    end

    -- Analyse the iteration: possibly report; possibly switch strategy
    self:iterationAnalysis()
end

function HEkkDual:iterateTasks()
    self.slice_PRICE = 1

    -- Group 1
    self:chooseRow()

    -- Disable slice when too sparse
    if 1.0 * self.row_ep.count * self.inv_solver_num_row < 0.01 then self.slice_PRICE = 0 end

    -- HiGHS spawns two tasks here: FTRAN-DSE and, inside the second block, FTRAN-BFRT. On one
    -- thread, HiGHS's scheduler runs a spawned task at the sync() that follows it, so they
    -- run there, in that order.
    do
        -- highs::parallel::spawn([&]() { col_DSE.copy(&row_ep); updateFtranDSE(&col_DSE); });
        do
            if self.slice_PRICE ~= 0 then
                self:chooseColumnSlice(self.row_ep)
            else
                self:chooseColumn(self.row_ep)
            end
            -- highs::parallel::spawn([&]() { updateFtranBFRT(); });
            self:updateFtran()
            -- highs::parallel::sync();
            self:updateFtranBFRT()
        end
        -- highs::parallel::sync();
        self.col_DSE:copy(self.row_ep)
        self:updateFtranDSE(self.col_DSE)
    end

    self:updateVerify()
    self:updateDual()
    self:updatePrimal(self.col_DSE)
    self:updatePivots()
end

function HEkkDual:iterationAnalysisData()
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    local cost_scale_factor = 2.0 ^ (-ekk_instance_.options_.cost_scale_factor)
    local info = ekk_instance_.info_
    analysis.simplex_strategy = info.simplex_strategy
    analysis.edge_weight_mode = self.edge_weight_mode
    analysis.solve_phase = self.solve_phase
    analysis.simplex_iteration_count = ekk_instance_.iteration_count_
    analysis.devex_iteration_count = self.num_devex_iterations
    analysis.pivotal_row_index = self.row_out
    analysis.leaving_variable = self.variable_out
    analysis.entering_variable = self.variable_in
    analysis.rebuild_reason = self.rebuild_reason
    analysis.reduced_rhs_value = 0
    analysis.reduced_cost_value = 0
    analysis.edge_weight = 0
    analysis.primal_delta = self.delta_primal
    analysis.primal_step = self.theta_primal
    analysis.dual_step = self.theta_dual * cost_scale_factor
    analysis.pivot_value_from_column = self.alpha_col
    analysis.pivot_value_from_row = self.alpha_row
    analysis.factor_pivot_threshold = info.factor_pivot_threshold
    analysis.numerical_trouble = self.numericalTrouble
    analysis.edge_weight_error = ekk_instance_.edge_weight_error_
    analysis.objective_value = info.updated_dual_objective_value
    -- Since maximization is achieved by minimizing the LP with negated
    -- costs, in phase 2 the dual objective value is negated, so flip
    -- its sign according to the LP sense
    if self.solve_phase == kSolvePhase2 then
        analysis.objective_value = analysis.objective_value * ekk_instance_.lp_.sense_
    end
    analysis.num_primal_infeasibility = info.num_primal_infeasibilities
    analysis.sum_primal_infeasibility = info.sum_primal_infeasibilities
    if self.solve_phase == kSolvePhase1 then
        analysis.num_dual_infeasibility = analysis.num_dual_phase_1_lp_dual_infeasibility
        analysis.sum_dual_infeasibility = analysis.sum_dual_phase_1_lp_dual_infeasibility
    else
        analysis.num_dual_infeasibility = info.num_dual_infeasibilities
        analysis.sum_dual_infeasibility = info.sum_dual_infeasibilities
    end
    if self.edge_weight_mode == EdgeWeightMode.kDevex and self.num_devex_iterations == 0 then
        analysis.num_devex_framework = analysis.num_devex_framework + 1
    end
    analysis.col_aq_density = info.col_aq_density
    analysis.row_ep_density = info.row_ep_density
    analysis.row_ap_density = info.row_ap_density
    analysis.row_DSE_density = info.row_DSE_density
    analysis.col_basic_feasibility_change_density = info.col_basic_feasibility_change_density
    analysis.row_basic_feasibility_change_density = info.row_basic_feasibility_change_density
    analysis.col_BFRT_density = info.col_BFRT_density
    analysis.primal_col_density = info.primal_col_density
    analysis.dual_col_density = info.dual_col_density
    analysis.num_costly_DSE_iteration = info.num_costly_DSE_iteration
    analysis.costly_DSE_measure = info.costly_DSE_measure
    --  analysis-> = info.;
end

function HEkkDual:iterationAnalysis()
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    -- Compute the infeasibility data (expensive) if analysing run-time
    -- data and the log level is at least kIterationReportLogType
    -- (Verbose)
    local make_iteration_report = analysis.analyse_simplex_runtime_data and
        ekk_instance_.options_.log_dev_level >= H.kIterationReportLogType
    if make_iteration_report then
        ekk_instance_:computeInfeasibilitiesForReporting(SimplexAlgorithm.kDual, self.solve_phase)
    end
    -- Possibly report on the iteration
    self:iterationAnalysisData()
    analysis:iterationReport()

    -- Possibly switch from DSE to Devex
    if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
        local switch_to_devex = ekk_instance_:switchToDevex()
        if switch_to_devex then
            self.edge_weight_mode = EdgeWeightMode.kDevex
            self:initialiseDevexFramework()
        end
    end
    if analysis.analyse_simplex_summary_data then analysis:iterationRecord() end
end

function HEkkDual:reportRebuild(reason_for_rebuild)
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    self:iterationAnalysisData()
    analysis.rebuild_reason = reason_for_rebuild
    analysis.rebuild_reason_string = ekk_instance_:rebuildReason(reason_for_rebuild)
    if ekk_instance_.options_.output_flag then analysis:invertReport() end
end

function HEkkDual:chooseRow()
    -- Choose the index of a row to leave the basis (CHUZR)
    --
    -- If reinversion is needed then skip this method
    if self.rebuild_reason ~= 0 then return end
    local ekk_instance_ = self.ekk_instance_
    local dualRHS = self.dualRHS
    local row_ep = self.row_ep
    local analysis = self.analysis
    --  if (solve_phase == kSolvePhase2) dualRHS.assessOptimality();
    -- Zero the infeasibility of any taboo rows
    ekk_instance_:applyTabooRowOut(dualRHS.work_infeasibility, 0)
    -- Choose candidates repeatedly until candidate is OK or optimality is
    -- detected
    if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
        ekk_instance_:devDebugDualSteepestEdgeWeights("chooseRow")
    end
    local edge_weight = ekk_instance_.dual_edge_weight_
    while true do
        -- Choose the index of a good row to leave the basis
        self.row_out = dualRHS:chooseNormal()
        local row_out = self.row_out
        if row_out == kNoRowChosen then
            -- No index found so may be dual optimal.
            self.rebuild_reason = H.kRebuildReasonPossiblyOptimal
            return
        end
        -- Compute pi_p = B^{-T}e_p in row_ep
        -- Set up RHS for BTRAN
        row_ep:clear()
        row_ep.count = 1
        row_ep.index[0] = row_out
        row_ep.array[row_out] = 1
        row_ep.packFlag = true
        if analysis.analyse_simplex_summary_data then
            analysis:operationRecordBefore(H.kSimplexNlaBtranEp, row_ep, ekk_instance_.info_.row_ep_density)
        end
        -- Perform BTRAN
        self.simplex_nla:btran(row_ep, ekk_instance_.info_.row_ep_density, analysis.pointer_serial_factor_clocks)
        if analysis.analyse_simplex_summary_data then
            analysis:operationRecordAfter(H.kSimplexNlaBtranEp, row_ep)
        end
        -- Verify DSE weight
        if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
            -- For DSE, see how accurate the updated weight is
            -- Save the updated weight
            local updated_edge_weight = edge_weight[row_out]
            -- Compute the weight from row_ep and over-write the updated weight
            if ekk_instance_.simplex_in_scaled_space_ then
                edge_weight[row_out] = row_ep:norm2()
            else
                edge_weight[row_out] = self.simplex_nla:rowEp2NormInScaledSpace(row_out, row_ep)
            end
            self.computed_edge_weight = edge_weight[row_out]
            -- If the weight error is acceptable then break out of the
            -- loop. All we worry about is accepting rows with weights
            -- which are not too small, since this can make the row look
            -- unreasonably attractive
            if self:acceptDualSteepestEdgeWeight(updated_edge_weight) then break end
            -- Weight error is unacceptable so look for another
            -- candidate. Of course, it's possible that the same
            -- candidate is chosen, but the weight will be correct (so
            -- no infinite loop).
        else
            -- If not using DSE then accept the row by breaking out of
            -- the loop
            break
        end
    end
    -- Recover the infeasibility of any taboo rows
    ekk_instance_:unapplyTabooRowOut(dualRHS.work_infeasibility)

    -- Index of row to leave the basis has been found
    --
    -- Assign basic info:
    --
    -- Record the column (variable) associated with the leaving row
    local row_out = self.row_out
    self.variable_out = ekk_instance_.basis_.basicIndex_[row_out]
    -- Record the change in primal variable associated with the move to the bound
    -- being violated
    local baseValue, baseLower, baseUpper = self.baseValue, self.baseLower, self.baseUpper
    if baseValue[row_out] < baseLower[row_out] then
        -- Below the lower bound so set delta_primal = value - LB < 0
        self.delta_primal = baseValue[row_out] - baseLower[row_out]
    else
        -- Above the upper bound so set delta_primal = value - UB > 0
        self.delta_primal = baseValue[row_out] - baseUpper[row_out]
    end
    -- Set move_out to be -1 if delta_primal<0, otherwise +1 (since
    -- delta_primal>0)
    self.move_out = self.delta_primal < 0 and -1 or 1
    -- Update the record of average row_ep (pi_p) density. This ignores
    -- any BTRANs done for skipped candidates
    local local_row_ep_density = row_ep.count * self.inv_solver_num_row
    ekk_instance_.info_.row_ep_density = ekk_instance_:updateOperationResultDensity(local_row_ep_density,
        ekk_instance_.info_.row_ep_density)
end

function HEkkDual:acceptDualSteepestEdgeWeight(updated_edge_weight)
    -- Accept the updated weight if it is at least a quarter of the
    -- computed weight. Excessively large updated weights don't matter!
    local accept_weight = updated_edge_weight >= H.kAcceptDseWeightThreshold * self.computed_edge_weight
    --  if (analysis->analyse_simplex_summary_data)
    self.ekk_instance_:assessDSEWeightError(self.computed_edge_weight, updated_edge_weight)
    self.analysis:dualSteepestEdgeWeightError(self.computed_edge_weight, updated_edge_weight)
    return accept_weight
end

function HEkkDual:newDevexFramework(updated_edge_weight)
    -- Analyse the Devex weight to determine whether a new framework
    -- should be set up
    --
    -- There is a new Devex framework if either
    --
    -- 1) The weight inaccuracy ratio exceeds kMaxAllowedDevexWeightRatio
    --
    -- 2) There have been max(kMinAbsNumberDevexIterations,
    -- numRow/kMinRlvNumberDevexIterations) Devex iterations
    --
    local kMinAbsNumberDevexIterations = 25
    local kMinRlvNumberDevexIterations = 1e-2
    local kMaxAllowedDevexWeightRatio = 3.0

    local computed_edge_weight = self.computed_edge_weight
    local devex_ratio = stdmax(updated_edge_weight / computed_edge_weight, computed_edge_weight / updated_edge_weight)
    local i_te = floor(self.solver_num_row / kMinRlvNumberDevexIterations)
    i_te = max(kMinAbsNumberDevexIterations, i_te)
    -- Square kMaxAllowedDevexWeightRatio due to keeping squared
    -- weights
    local accept_ratio_threshold = kMaxAllowedDevexWeightRatio * kMaxAllowedDevexWeightRatio
    local accept_ratio = devex_ratio <= accept_ratio_threshold
    local accept_it = self.num_devex_iterations <= i_te
    local return_new_devex_framework
    return_new_devex_framework = not accept_ratio or not accept_it
    return return_new_devex_framework
end

function HEkkDual:chooseColumn(row_ep)
    -- Compute pivot row (PRICE) and choose the index of a column to enter the
    -- basis (CHUZC)
    --
    -- If reinversion is needed then skip this method
    if self.rebuild_reason ~= 0 then return end
    local ekk_instance_ = self.ekk_instance_
    local options = ekk_instance_.options_
    local dualRow = self.dualRow

    local debug_price_report = H.kDebugReportOff
    local debug_price_report_on = false
    local debug_small_pivot_issue_report_on = false
    local debug_small_pivot_issue_report = false
    local debug_rows_report = false
    if ekk_instance_.debug_iteration_report_ then
        if debug_price_report_on then debug_price_report = H.kDebugReportAll end
        debug_rows_report = debug_price_report_on
        debug_small_pivot_issue_report = debug_small_pivot_issue_report_on
        -- (HiGHS prints "HEkkDual::chooseColumn Check iter" here)
    end
    --
    -- PRICE
    --
    local quad_precision = false
    ekk_instance_:tableauRowPrice(quad_precision, row_ep, self.row_ap, debug_price_report)
    H.tick() -- (the port's yield point)
    -- (HiGHS reports the rows here if debug_rows_report)
    --
    -- CHUZC
    --
    -- Section 0: Clear data and call createFreemove to set a value of
    -- nonbasicMove for all free columns to prevent their dual values
    -- from being changed.
    dualRow:clear()
    dualRow.workDelta = self.delta_primal
    dualRow:createFreemove(row_ep)
    --
    -- Section 1: Pack row_ap and row_ep
    -- Pack row_ap into the packIndex/Value of HEkkDualRow
    dualRow:chooseMakepack(self.row_ap, 0)
    -- Pack row_ep into the packIndex/Value of HEkkDualRow
    dualRow:chooseMakepack(row_ep, self.solver_num_col)
    local row_ep_scale = ekk_instance_:getValueScale(dualRow.packCount, dualRow.packValue)
    -- Loop until an acceptable pivot is found. Each pass either finds a
    -- pivot, identifies possible unboundedness, or reduced the number
    -- of nonzeros in dualRow.pack_value
    local chuzc_pass = 0
    while true do
        --
        -- Section 2: Determine the possible variables - candidates for CHUZC
        dualRow:choosePossible()
        --
        -- Take action if the step to an expanded bound is not positive, or
        -- there are no candidates for CHUZC
        self.variable_in = -1
        if dualRow.workTheta <= 0 or dualRow.workCount == 0 then
            -- (HiGHS reports here if debug_small_pivot_issue_report or debug_rows_report)
            self.rebuild_reason = H.kRebuildReasonPossiblyDualUnbounded
            return
        end
        --
        -- Sections 3 and 4: Perform (bound-flipping) ratio test. This can
        -- fail if the dual values are excessively large
        local chooseColumnFail = dualRow:chooseFinal() ~= 0
        if chooseColumnFail then
            self.rebuild_reason = H.kRebuildReasonChooseColumnFail
            return
        end
        if dualRow.workPivot >= 0 then
            local growth_tolerance = options.dual_simplex_pivot_growth_tolerance -- kHighsMacheps; //
            -- A pivot has been chosen
            local alpha_row = dualRow.workAlpha
            local scaled_value = row_ep_scale * alpha_row
            if abs(scaled_value) <= growth_tolerance then
                -- (HiGHS reports the small pivot here if debug_small_pivot_issue_report)
                -- On the first pass, try to make the pivotal row more accurate
                if chuzc_pass == 0 then
                    ekk_instance_.analysis_.num_improve_choose_column_row_call =
                        ekk_instance_.analysis_.num_improve_choose_column_row_call + 1
                    self:improveChooseColumnRow(row_ep)
                else
                    -- Remove the pivot
                    ekk_instance_.analysis_.num_remove_pivot_from_pack =
                        ekk_instance_.analysis_.num_remove_pivot_from_pack + 1
                    local packIndex, packValue = dualRow.packIndex, dualRow.packValue
                    for i = 0, dualRow.packCount - 1 do
                        if packIndex[i] == dualRow.workPivot then
                            packIndex[i] = packIndex[dualRow.packCount - 1]
                            packValue[i] = packValue[dualRow.packCount - 1]
                            dualRow.packCount = dualRow.packCount - 1
                            break
                        end
                    end
                end
                -- Indicate that no pivot has been chosen
                dualRow.workPivot = -1
            end
        else
            -- No pivot has been chosen
            break
        end
        -- If a pivot has been chosen, or there are no more packed values
        -- then end CHUZC
        if dualRow.workPivot >= 0 or dualRow.packCount <= 0 then break end
        chuzc_pass = chuzc_pass + 1
    end
    --
    -- Section 5: Reset the nonbasicMove values for free columns
    dualRow:deleteFreemove()
    -- Record values for basis change, checking for numerical problems and update
    -- of dual variables
    self.variable_in = dualRow.workPivot -- Index of the column entering the basis
    self.alpha_row = dualRow.workAlpha -- Pivot value computed row-wise - used for
    -- numerical checking
    self.theta_dual = dualRow.workTheta -- Dual step length

    if self.edge_weight_mode == EdgeWeightMode.kDevex and not self.new_devex_framework then
        -- When using Devex, unless a new framework is to be used, get the
        -- exact weight for the pivotal row and, based on its accuracy,
        -- determine that a new framework is to be used. In serial
        -- new_devex_framework should only ever be false at this point in
        -- this method, but in PAMI, this method may be called multiple
        -- times in minor iterations and the new framework is set up in
        -- majorUpdate.
        -- Determine the exact Devex weight
        dualRow:computeDevexWeight()
        self.computed_edge_weight = dualRow.computed_edge_weight
        self.computed_edge_weight = stdmax(1.0, self.computed_edge_weight)
    end
end

function HEkkDual:improveChooseColumnRow(row_ep)
    local ekk_instance_ = self.ekk_instance_
    local dualRow = self.dualRow
    local debug_price_report_on = false
    local debug_price_report = H.kDebugReportOff
    local debug_rows_report = false
    if ekk_instance_.debug_iteration_report_ then
        if debug_price_report_on then debug_price_report = H.kDebugReportAll end
        debug_rows_report = debug_price_report_on
        -- (HiGHS prints "HEkkDual::chooseColumn Check iter" here)
    end

    dualRow:deleteFreemove()

    -- (HiGHS reports the row here if debug_rows_report)
    ekk_instance_:unitBtranIterativeRefinement(self.row_out, row_ep)
    -- (HiGHS reports the row here if debug_rows_report)

    local quad_precision = true
    ekk_instance_:tableauRowPrice(quad_precision, row_ep, self.row_ap, debug_price_report)
    -- (HiGHS reports the rows here if debug_rows_report)
    dualRow:clear()
    dualRow.workDelta = self.delta_primal
    dualRow:createFreemove(row_ep)
    --
    -- Section 1: Pack row_ap and row_ep
    -- Pack row_ap into the packIndex/Value of HEkkDualRow
    dualRow:chooseMakepack(self.row_ap, 0)
    -- Pack row_ep into the packIndex/Value of HEkkDualRow
    dualRow:chooseMakepack(row_ep, self.solver_num_col)
end

function HEkkDual:chooseColumnSlice(row_ep)
    -- Choose the index of a column to enter the basis (CHUZC) by
    -- exploiting slices of the pivotal row - for SIP and PAMI
    --
    -- If reinversion is needed then skip this method
    if self.rebuild_reason ~= 0 then return end
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    local dualRow = self.dualRow

    dualRow:clear()
    dualRow.workDelta = self.delta_primal
    dualRow:createFreemove(row_ep)

    --  const HighsInt solver_num_row = ekk_instance_.lp_.num_row_;
    local local_density = 1.0 * row_ep.count * self.inv_solver_num_row
    local info = ekk_instance_.info_
    local use_col_price, use_row_price_w_switch = ekk_instance_:choosePriceTechnique(info.price_strategy,
        local_density)

    if analysis.analyse_simplex_summary_data then
        local row_ep_count = row_ep.count
        if use_col_price then
            analysis:operationRecordBefore(H.kSimplexNlaPriceAp, row_ep_count, 0.0)
            analysis.num_col_price = analysis.num_col_price + 1
        elseif use_row_price_w_switch then
            analysis:operationRecordBefore(H.kSimplexNlaPriceAp, row_ep_count, ekk_instance_.info_.row_ep_density)
            analysis.num_row_price_with_switch = analysis.num_row_price_with_switch + 1
        else
            analysis:operationRecordBefore(H.kSimplexNlaPriceAp, row_ep_count, ekk_instance_.info_.row_ep_density)
            analysis.num_row_price = analysis.num_row_price + 1
        end
    end
    -- Row_ep:         PACK + CC1

    -- highs::parallel::spawn([&]() { dualRow.chooseMakepack(row_ep, solver_num_col);
    -- dualRow.choosePossible(); }): run at the sync() below, as HiGHS's scheduler does on one thread

    -- Row_ap: PRICE + PACK + CC1
    -- highs::parallel::for_each(0, slice_num, ...): a plain loop
    local quad_precision = false
    for i = 0, self.slice_num - 1 do
        local slice_row_ap = self.slice_row_ap[i]
        slice_row_ap:clear()

        if use_col_price then
            -- Perform column-wise PRICE
            self.slice_a_matrix[i]:priceByColumn(quad_precision, slice_row_ap, row_ep)
        elseif use_row_price_w_switch then
            -- Perform hyper-sparse row-wise PRICE, but switch if the density of
            -- row_ap becomes extreme
            self.slice_ar_matrix[i]:priceByRowWithSwitch(quad_precision, slice_row_ap, row_ep,
                ekk_instance_.info_.row_ap_density, 0, H.kHyperPriceDensity)
        else
            -- Perform hyper-sparse row-wise PRICE
            self.slice_ar_matrix[i]:priceByRow(quad_precision, slice_row_ap, row_ep)
        end

        local slice_dualRow = self.slice_dualRow[i]
        slice_dualRow:clear()
        slice_dualRow.workDelta = self.delta_primal
        slice_dualRow:chooseMakepack(slice_row_ap, self.slice_start[i])
        slice_dualRow:choosePossible()
    end

    -- highs::parallel::sync();
    dualRow:chooseMakepack(row_ep, self.solver_num_col)
    dualRow:choosePossible()

    if analysis.analyse_simplex_summary_data then
        -- Determine the nonzero count of the whole row
        local row_ap_count = 0
        for i = 0, self.slice_num - 1 do row_ap_count = row_ap_count + self.slice_row_ap[i].count end
        analysis:operationRecordAfter(H.kSimplexNlaPriceAp, row_ap_count)
    end

    -- Join CC1 results here
    for i = 0, self.slice_num - 1 do dualRow:chooseJoinpack(self.slice_dualRow[i]) end

    -- Infeasible we created before
    self.variable_in = -1
    if dualRow.workTheta <= 0 or dualRow.workCount == 0 then
        self.rebuild_reason = H.kRebuildReasonPossiblyDualUnbounded
        return
    end

    -- Choose column 2, This only happens if didn't go out
    local return_code = dualRow:chooseFinal()
    if return_code ~= 0 then
        -- Only returns -1, if not zero
        if return_code < 0 then
            self.rebuild_reason = H.kRebuildReasonChooseColumnFail
        else
            self.rebuild_reason = H.kRebuildReasonPossiblyDualUnbounded
        end
        return
    end

    if self.slice_num == 0 then
        -- This check is only done for serial code - since packIndex/Value
        -- is distributed
        local num_infeasibility = dualRow:debugChooseColumnInfeasibilities()
        if num_infeasibility ~= 0 then
            -- (HiGHS logs "chooseFinal would create %d dual infeasibilities")
            self.rebuild_reason = H.kRebuildReasonChooseColumnFail
            return
        end
    end

    dualRow:deleteFreemove()

    self.variable_in = dualRow.workPivot
    self.alpha_row = dualRow.workAlpha
    self.theta_dual = dualRow.workTheta

    if self.edge_weight_mode == EdgeWeightMode.kDevex and not self.new_devex_framework then
        -- When using Devex, unless a new framework is to be used, get the
        -- exact weight for the pivotal row and, based on its accuracy,
        -- determine that a new framework is to be used. In serial
        -- new_devex_framework should only ever be false at this point in
        -- this method, but in PAMI, this method may be called multiple
        -- times in minor iterations and the new framework is set up in
        -- majorUpdate.
        -- Determine the partial sums of the exact Devex weight
        -- First the partial sum for row_ep
        dualRow:computeDevexWeight()
        -- Second the partial sums for the slices of row_ap
        for i = 0, self.slice_num - 1 do self.slice_dualRow[i]:computeDevexWeight(i) end
        -- Accumulate the partial sums
        -- Initialise with the partial sum for row_ep
        self.computed_edge_weight = dualRow.computed_edge_weight
        -- Update with the partial sum for row_ep
        for i = 0, self.slice_num - 1 do
            self.computed_edge_weight = self.computed_edge_weight + self.slice_dualRow[i].computed_edge_weight
        end
        self.computed_edge_weight = stdmax(1.0, self.computed_edge_weight)
    end
end

function HEkkDual:updateFtran()
    -- Compute the pivotal column (FTRAN)
    --
    -- If reinversion is needed then skip this method
    if self.rebuild_reason ~= 0 then return end
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    local col_aq = self.col_aq
    -- Clear the pivotal column and indicate that its values should be packed
    col_aq:clear()
    col_aq.packFlag = true
    -- Get the constraint matrix column by combining just one column
    -- with unit multiplier
    self.a_matrix:collectAj(col_aq, self.variable_in, 1)
    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordBefore(H.kSimplexNlaFtran, col_aq, ekk_instance_.info_.col_aq_density)
    end
    -- Perform FTRAN
    self.simplex_nla:ftran(col_aq, ekk_instance_.info_.col_aq_density, analysis.pointer_serial_factor_clocks)
    if analysis.analyse_simplex_summary_data then analysis:operationRecordAfter(H.kSimplexNlaFtran, col_aq) end
    local local_col_aq_density = col_aq.count * self.inv_solver_num_row
    ekk_instance_.info_.col_aq_density = ekk_instance_:updateOperationResultDensity(local_col_aq_density,
        ekk_instance_.info_.col_aq_density)
    -- Save the pivot value computed column-wise - used for numerical checking
    self.alpha_col = col_aq.array[self.row_out]
end

function HEkkDual:updateFtranBFRT()
    -- Compute the RHS changes corresponding to the BFRT (FTRAN-BFRT)
    --
    -- If reinversion is needed then skip this method
    if self.rebuild_reason ~= 0 then return end
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    local col_BFRT = self.col_BFRT

    -- Only time updateFtranBFRT if dualRow.workCount > 0;
    -- If dualRow.workCount = 0 then dualRow.updateFlip(&col_BFRT)
    -- merely clears col_BFRT so no FTRAN is performed

    --  debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase, "Before
    --  update_flip");
    self.dualRow:updateFlip(col_BFRT)
    --  debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase, "After
    --  update_flip");

    if col_BFRT.count ~= 0 then
        if analysis.analyse_simplex_summary_data then
            analysis:operationRecordBefore(H.kSimplexNlaFtranBfrt, col_BFRT, ekk_instance_.info_.col_BFRT_density)
        end
        self.simplex_nla:ftran(col_BFRT, ekk_instance_.info_.col_BFRT_density, analysis.pointer_serial_factor_clocks)
        if analysis.analyse_simplex_summary_data then
            analysis:operationRecordAfter(H.kSimplexNlaFtranBfrt, col_BFRT)
        end
    end
    local local_col_BFRT_density = col_BFRT.count * self.inv_solver_num_row
    ekk_instance_.info_.col_BFRT_density = ekk_instance_:updateOperationResultDensity(local_col_BFRT_density,
        ekk_instance_.info_.col_BFRT_density)
end

function HEkkDual:updateFtranDSE(DSE_Vector)
    -- Compute the vector required to update DSE weights - being FTRAN
    -- applied to row_ep (FTRAN-DSE)
    --
    -- When solving the unscaled LP with scaled NLA, have computed
    --
    -- row_ep = R\bar{B}^{-T}C_B.e_p = cb.R\bar{B}^{-T}e_p
    --
    -- to get row_ep in the unscaled space.
    --
    -- To update DSE weights requires \bar{B}^{-1}\bar{B}^{-T}e_p, being
    --
    -- (1/cp).\bar{B}^{-1}R^{-1}(cb.R\bar{B}^{-T}e_p)
    --
    -- where cb.R\bar{B}^{-T}e_p is row_ep in the unscaled space.
    --
    -- Operation R^{-1} is performed here. Operation (1/cp) is performed
    -- when updating weights
    --
    -- If reinversion is needed then skip this method
    if self.rebuild_reason ~= 0 then return end
    local ekk_instance_ = self.ekk_instance_
    local analysis = self.analysis
    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordBefore(H.kSimplexNlaFtranDse, DSE_Vector, ekk_instance_.info_.row_DSE_density)
    end
    -- Apply R{-1}
    self.simplex_nla:unapplyBasisMatrixRowScale(DSE_Vector)

    -- Perform FTRAN DSE
    self.simplex_nla:ftranInScaledSpace(DSE_Vector, ekk_instance_.info_.row_DSE_density,
        analysis.pointer_serial_factor_clocks)
    if analysis.analyse_simplex_summary_data then
        analysis:operationRecordAfter(H.kSimplexNlaFtranDse, DSE_Vector)
    end
    local local_row_DSE_density = DSE_Vector.count * self.inv_solver_num_row
    ekk_instance_.info_.row_DSE_density = ekk_instance_:updateOperationResultDensity(local_row_DSE_density,
        ekk_instance_.info_.row_DSE_density)
end

function HEkkDual:updateVerify()
    -- Compare the pivot value computed row-wise and column-wise and
    -- determine whether reinversion is advisable
    --
    -- If reinversion is needed then skip this method
    if self.rebuild_reason ~= 0 then return end

    -- Use the two pivot values to identify numerical trouble
    local reinvert
    reinvert, self.numericalTrouble = self.ekk_instance_:reinvertOnNumericalTrouble("HEkkDual::updateVerify",
        self.alpha_col, self.alpha_row, H.kNumericalTroubleTolerance)
    if reinvert then self.rebuild_reason = H.kRebuildReasonPossiblySingularBasis end
end

function HEkkDual:updateDual()
    -- Update the dual values
    --
    -- If reinversion is needed then skip this method
    if self.rebuild_reason ~= 0 then return end
    local ekk_instance_ = self.ekk_instance_
    local workDual = self.workDual
    local variable_in, variable_out, theta_dual = self.variable_in, self.variable_out, self.theta_dual

    -- Update - dual (shift and back)
    if theta_dual == 0 then
        -- Little to do if theta_dual is zero
        --    debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase,
        --    "Before shift_cost");
        self:shiftCost(variable_in, -workDual[variable_in])
        --    debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase,
        --    "After shift_cost");
    else
        -- Update the whole vector of dual values
        --    debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase,
        --    "Before calling dualRow.updateDual");
        self.dualRow:updateDual(theta_dual)
        if ekk_instance_.info_.simplex_strategy ~= kSimplexStrategyDualPlain and self.slice_PRICE ~= 0 then
            -- Update the slice-by-slice copy of dual variables
            for i = 0, self.slice_num - 1 do self.slice_dualRow[i]:updateDual(theta_dual) end
        end
        --    debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase,
        --    "After calling dualRow.updateDual");
    end
    -- Identify the changes in the dual objective
    local dual_objective_value_change
    local variable_in_delta_dual = workDual[variable_in]
    local variable_in_value = self.workValue[variable_in]
    local variable_in_nonbasicFlag = ekk_instance_.basis_.nonbasicFlag_[variable_in]
    dual_objective_value_change = variable_in_nonbasicFlag * (-variable_in_value * variable_in_delta_dual)
    dual_objective_value_change = dual_objective_value_change * ekk_instance_.cost_scale_
    ekk_instance_.info_.updated_dual_objective_value = ekk_instance_.info_.updated_dual_objective_value +
        dual_objective_value_change
    -- Surely variable_out_nonbasicFlag is always 0 since it's basic - so there's
    -- no dual objective change
    local variable_out_nonbasicFlag = ekk_instance_.basis_.nonbasicFlag_[variable_out]
    if variable_out_nonbasicFlag ~= 0 then
        local variable_out_delta_dual = workDual[variable_out] - theta_dual
        local variable_out_value = self.workValue[variable_out]
        dual_objective_value_change = variable_out_nonbasicFlag * (-variable_out_value * variable_out_delta_dual)
        dual_objective_value_change = dual_objective_value_change * ekk_instance_.cost_scale_
        ekk_instance_.info_.updated_dual_objective_value = ekk_instance_.info_.updated_dual_objective_value +
            dual_objective_value_change
    end
    workDual[variable_in] = 0
    workDual[variable_out] = -theta_dual

    --  debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase, "Before
    --  shift_back");
    self:shiftBack(variable_out)
    --  debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase, "After
    --  shift_back");
end

function HEkkDual:updatePrimal(DSE_Vector)
    -- Update the primal values and any edge weights
    --
    -- If reinversion is needed then skip this method
    if self.rebuild_reason ~= 0 then return end
    local ekk_instance_ = self.ekk_instance_
    local dualRHS = self.dualRHS
    local col_aq, col_BFRT = self.col_aq, self.col_BFRT
    local row_out = self.row_out
    local edge_weight = ekk_instance_.dual_edge_weight_
    if self.edge_weight_mode == EdgeWeightMode.kDevex then
        local updated_edge_weight = edge_weight[row_out]
        edge_weight[row_out] = self.computed_edge_weight
        self.new_devex_framework = self:newDevexFramework(updated_edge_weight)
    end
    -- DSE_Vector is either col_DSE = B^{-1}B^{-T}e_p (if using dual
    -- steepest edge weights) or row_ep = B^{-T}e_p.
    --
    -- Update - primal and weight
    dualRHS:updatePrimal(col_BFRT, 1)
    dualRHS:updateInfeasList(col_BFRT)
    local x_out = self.baseValue[row_out]
    local l_out = self.baseLower[row_out]
    local u_out = self.baseUpper[row_out]
    self.theta_primal = (x_out - (self.delta_primal < 0 and l_out or u_out)) / self.alpha_col
    local ok_update_primal = dualRHS:updatePrimal(col_aq, self.theta_primal)
    if not ok_update_primal then
        self.rebuild_reason = H.kRebuildReasonExcessivePrimalValue
        return
    end
    ekk_instance_:updateBadBasisChange(col_aq, self.theta_primal)
    if self.edge_weight_mode == EdgeWeightMode.kSteepestEdge then
        local pivot_in_scaled_space = ekk_instance_.simplex_nla_:pivotInScaledSpace(col_aq, self.variable_in, row_out)
        local new_pivotal_edge_weight = edge_weight[row_out] / (pivot_in_scaled_space * pivot_in_scaled_space)
        local Kai = -2 / pivot_in_scaled_space
        ekk_instance_:updateDualSteepestEdgeWeights(row_out, self.variable_in, col_aq, new_pivotal_edge_weight, Kai,
            DSE_Vector.array)
        edge_weight[row_out] = new_pivotal_edge_weight
    elseif self.edge_weight_mode == EdgeWeightMode.kDevex then
        -- Pivotal row is for the current basis: weights are required for
        -- the next basis so have to divide the current (exact) weight by
        -- the pivotal value
        local new_pivotal_edge_weight = edge_weight[row_out] / (self.alpha_col * self.alpha_col)
        new_pivotal_edge_weight = stdmax(1.0, new_pivotal_edge_weight)
        -- nw_wt is max(use_edge_weight_[iRow], NewExactWeight*columnArray[iRow]^2);
        --
        -- But NewExactWeight is new_pivotal_edge_weight = max(1.0,
        -- edge_weight[row_out] / (alpha * alpha))
        --
        -- so nw_wt = max(use_edge_weight_[iRow],
        -- new_pivotal_edge_weight*columnArray[iRow]^2);
        --
        -- Update rest of weights
        ekk_instance_:updateDualDevexWeights(col_aq, new_pivotal_edge_weight)
        edge_weight[row_out] = new_pivotal_edge_weight
        self.num_devex_iterations = self.num_devex_iterations + 1
    end
    dualRHS:updateInfeasList(col_aq)

    -- Whether or not dual steepest edge weights are being used, have to
    -- add in DSE_Vector->synthetic_tick_ since this contains the
    -- contribution from forming row_ep = B^{-T}e_p.
    ekk_instance_.total_synthetic_tick_ = ekk_instance_.total_synthetic_tick_ + col_aq.synthetic_tick
    ekk_instance_.total_synthetic_tick_ = ekk_instance_.total_synthetic_tick_ + DSE_Vector.synthetic_tick
end

-- Record the shift in the cost of a particular column
function HEkkDual:shiftCost(iCol, amount)
    local info = self.ekk_instance_.info_
    local analysis = self.analysis
    info.costs_shifted = true
    if amount == 0 then return end
    local use_amount = amount
    info.workShift_[iCol] = use_amount
    -- Analysis
    local shift = abs(use_amount)
    analysis.net_num_single_cost_shift = analysis.net_num_single_cost_shift + 1
    analysis.num_single_cost_shift = analysis.num_single_cost_shift + 1
    analysis.sum_single_cost_shift = analysis.sum_single_cost_shift + shift
    analysis.max_single_cost_shift = stdmax(shift, analysis.max_single_cost_shift)
end

-- Undo the shift in the cost of a particular column
function HEkkDual:shiftBack(iCol)
    local info = self.ekk_instance_.info_
    if info.workShift_[iCol] == 0 then return end
    info.workDual_[iCol] = info.workDual_[iCol] - info.workShift_[iCol]
    info.workShift_[iCol] = 0
    -- Analysis
    self.analysis.net_num_single_cost_shift = self.analysis.net_num_single_cost_shift - 1
end

function HEkkDual:updatePivots()
    -- UPDATE
    --
    -- If reinversion is needed then skip this method
    if self.rebuild_reason ~= 0 then return end
    local ekk_instance_ = self.ekk_instance_
    -- Transform the vectors used in updateFactor if the simplex NLA involves
    -- scaling
    ekk_instance_:transformForUpdate(self.col_aq, self.row_ep, self.variable_in, self.row_out)
    --
    -- Update the sets of indices of basic and nonbasic variables
    --
    -- debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase, "Before
    -- update_pivots");
    ekk_instance_:updatePivots(self.variable_in, self.row_out, self.move_out)
    --  debugUpdatedObjectiveValue(ekk_instance_, algorithm, solve_phase, "After
    --  update_pivots");
    --
    ekk_instance_.iteration_count_ = ekk_instance_.iteration_count_ + 1
    --
    -- Update the invertible representation of the basis matrix
    self.rebuild_reason = ekk_instance_:updateFactor(self.col_aq, self.row_ep, self.row_out, self.rebuild_reason)
    --
    -- Update the row-wise representation of the nonbasic columns
    ekk_instance_:updateMatrix(self.variable_in, self.variable_out)
    --
    -- Delete Freelist entry for variable_in
    self.dualRow:deleteFreelist(self.variable_in)
    --
    -- Update the primal value for the row where the basis change has
    -- occurred, and set the corresponding primal infeasibility value in
    -- dualRHS.work_infeasibility
    self.dualRHS:updatePivots(self.row_out, ekk_instance_.info_.workValue_[self.variable_in] + self.theta_primal)

    --[[
    // Determine whether to reinvert based on the synthetic clock
    bool reinvert_syntheticClock = total_synthetic_tick >= build_synthetic_tick;
    const bool performed_min_updates =
        ekk_instance_.info_.update_count >=
        kSyntheticTickReinversionMinUpdateCount;
    if (reinvert_syntheticClock && performed_min_updates)
      rebuild_reason = kRebuildReasonSyntheticClockSaysInvert;
    --]]
end

function HEkkDual:initialiseDevexFramework()
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    -- Initialise the Devex framework: reference set is all basic
    -- variables
    -- Resize in case this is the first call
    vecResize(ekk_instance_.info_.devex_index_, self.solver_num_tot)
    local nonbasicFlag = ekk_instance_.basis_.nonbasicFlag_
    -- Initialise the devex framework. The devex reference set is
    -- initialise to be the current set of basic variables - and never
    -- changes until a new framework is set up. In a simplex iteration,
    -- to compute the exact Devex weight for the pivotal row requires
    -- summing the squares of the its entries over the indices in the
    -- reference set. This is achieved by summing over all indices, but
    -- multiplying the entry by the value in devex_index before
    -- equating. Thus devex_index contains 1 for indices in the
    -- reference set, and 0 otherwise. This is achieved by setting the
    -- values of devex_index to be 1-nonbasicFlag^2, ASSUMING
    -- |nonbasicFlag|=1 iff the corresponding variable is nonbasic
    local devex_index_ = info.devex_index_
    for vr_n = 0, self.solver_num_tot - 1 do
        devex_index_[vr_n] = 1 - nonbasicFlag[vr_n] * nonbasicFlag[vr_n]
    end
    -- Set all initial weights to 1, zero the count of iterations with
    -- this Devex framework, increment the number of Devex frameworks
    -- and indicate that there's no need for a new Devex framework
    vecAssign(ekk_instance_.dual_edge_weight_, self.solver_num_row, 1.0)
    self.num_devex_iterations = 0
    self.new_devex_framework = false
    self.minor_new_devex_framework = false
end

function HEkkDual:interpretDualEdgeWeightStrategy(dual_edge_weight_strategy)
    if dual_edge_weight_strategy == H.kSimplexEdgeWeightStrategyChoose then
        self.edge_weight_mode = EdgeWeightMode.kSteepestEdge
        self.allow_dual_steepest_edge_to_devex_switch = true
    elseif dual_edge_weight_strategy == H.kSimplexEdgeWeightStrategyDantzig then
        self.edge_weight_mode = EdgeWeightMode.kDantzig
    elseif dual_edge_weight_strategy == H.kSimplexEdgeWeightStrategyDevex then
        self.edge_weight_mode = EdgeWeightMode.kDevex
    elseif dual_edge_weight_strategy == H.kSimplexEdgeWeightStrategySteepestEdge then
        self.edge_weight_mode = EdgeWeightMode.kSteepestEdge
        self.allow_dual_steepest_edge_to_devex_switch = false
    else
        -- (HiGHS logs "unrecognised dual_edge_weight_strategy")
        self.edge_weight_mode = EdgeWeightMode.kSteepestEdge
        self.allow_dual_steepest_edge_to_devex_switch = true
    end
end

function HEkkDual:possiblyUseLiDualSteepestEdge()
    -- Decide whether to use LiDSE by not storing squared primal infeasibilities
    local ekk_instance_ = self.ekk_instance_
    local options = ekk_instance_.options_
    local info = ekk_instance_.info_
    info.store_squared_primal_infeasibility = true
    if options.less_infeasible_DSE_check then
        local isLessInfeasibleDSECandidate = H.isLessInfeasibleDSECandidate
        if not isLessInfeasibleDSECandidate then H.notPorted("isLessInfeasibleDSECandidate") end
        if isLessInfeasibleDSECandidate(options.log_options, ekk_instance_.lp_) then
            -- LP is a candidate for LiDSE
            if options.less_infeasible_DSE_choose_row then
                -- Use LiDSE
                info.store_squared_primal_infeasibility = false
            end
        end
    end
end

function HEkkDual:computeDualInfeasibilitiesWithFixedVariableFlips()
    -- Computes num/max/sum of dual infeasibilities, ignoring fixed
    -- variables whose infeasibilities can be corrected by flipping at
    -- the fixed value, so that decisions on the dual simplex phase can
    -- be taken. It is driven by the use of nonbasicMove to identify
    -- dual infeasibilities, using the bounds only to identify free
    -- variables. Fixed variables are assumed to have nonbasicMove=0 so
    -- that no dual infeasibility is counted for them. Indeed, when
    -- called from cleanup() at the end of dual phase 1, nonbasicMove
    -- relates to the phase 1 bounds, but workLower and workUpper will
    -- have been set to phase 2 values! Note that there can be no free
    -- variables in dual phase 1.
    local num_dual_infeasibility = 0
    local max_dual_infeasibility = 0
    local sum_dual_infeasibility = 0
    local ekk_instance_ = self.ekk_instance_
    local lp = ekk_instance_.lp_
    local basis = ekk_instance_.basis_
    local info = ekk_instance_.info_
    local options = ekk_instance_.options_
    local num_tot = lp.num_col_ + lp.num_row_
    local nonbasicFlag_, nonbasicMove_ = basis.nonbasicFlag_, basis.nonbasicMove_
    local workLower_, workUpper_, workDual_ = info.workLower_, info.workUpper_, info.workDual_
    local dual_feasibility_tolerance = options.dual_feasibility_tolerance
    -- Possibly verify that nonbasicMove is correct for fixed variables
    -- debugFixedNonbasicMove(ekk_instance_);
    for iVar = 0, num_tot - 1 do
        if nonbasicFlag_[iVar] ~= 0 then
            -- Nonbasic column
            local lower = workLower_[iVar]
            local upper = workUpper_[iVar]
            local dual = workDual_[iVar]
            local dual_infeasibility = 0
            if lower == -kHighsInf and upper == kHighsInf then
                dual_infeasibility = abs(dual)
            else
                dual_infeasibility = -nonbasicMove_[iVar] * dual
            end
            if dual_infeasibility > 0 then
                if dual_infeasibility >= dual_feasibility_tolerance then
                    num_dual_infeasibility = num_dual_infeasibility + 1
                end
                max_dual_infeasibility = stdmax(dual_infeasibility, max_dual_infeasibility)
                sum_dual_infeasibility = sum_dual_infeasibility + dual_infeasibility
            end
        end
    end
    info.num_dual_infeasibilities = num_dual_infeasibility
    info.max_dual_infeasibility = max_dual_infeasibility
    info.sum_dual_infeasibilities = sum_dual_infeasibility
end

-- free_infeasibility_count = dual:correctDualInfeasibilities(free_infeasibility_count)
function HEkkDual:correctDualInfeasibilities(free_infeasibility_count)
    -- Removes dual infeasibilities for all but free variables. For
    -- fixed variables, dual infeasibilities are removed by flipping at
    -- the bound. Otherwise, dual infeasibilities are removed by
    -- shifting costs.
    local ekk_instance_ = self.ekk_instance_
    local lp = ekk_instance_.lp_
    local basis = ekk_instance_.basis_
    local info = ekk_instance_.info_
    local analysis = ekk_instance_.analysis_
    local random = ekk_instance_.random_
    local options = ekk_instance_.options_

    free_infeasibility_count = 0
    local dual_feasibility_tolerance = options.dual_feasibility_tolerance
    local flip_dual_objective_value_change = 0
    local shift_dual_objective_value_change = 0
    local num_flip = 0
    local num_shift = 0
    local sum_flip = 0
    local sum_shift = 0
    local max_flip = 0
    local max_shift = 0
    local min_dual_infeasibility_for_flip = kHighsInf
    local max_dual_infeasibility_for_flip = 0
    local num_dual_infeasibilities_for_flip = 0
    local sum_dual_infeasibilities_for_flip = 0
    local num_dual_infeasibilities_for_shift = 0
    local max_dual_infeasibility_for_shift = 0
    local sum_dual_infeasibilities_for_shift = 0
    local num_tot = lp.num_col_ + lp.num_row_
    local nonbasicFlag_, nonbasicMove_ = basis.nonbasicFlag_, basis.nonbasicMove_
    local workLower_, workUpper_, workDual_ = info.workLower_, info.workUpper_, info.workDual_
    local workCost_, workValue_ = info.workCost_, info.workValue_
    local cost_scale_ = ekk_instance_.cost_scale_
    for iVar = 0, num_tot - 1 do
        repeat -- (a loop of one pass, so that `break` is the C++ `continue`)
            if nonbasicFlag_[iVar] == 0 then break end
            -- Nonbasic column
            local lower = workLower_[iVar]
            local upper = workUpper_[iVar]
            local current_dual = workDual_[iVar]
            local move = nonbasicMove_[iVar]
            local fixed = lower == upper
            local boxed = lower > -kHighsInf and upper < kHighsInf
            local free = lower == -kHighsInf and upper == kHighsInf
            local dual_infeasibility = 0
            if free then
                dual_infeasibility = abs(current_dual)
                if dual_infeasibility >= dual_feasibility_tolerance then
                    free_infeasibility_count = free_infeasibility_count + 1
                end
                break
            end
            dual_infeasibility = -move * current_dual
            if dual_infeasibility < dual_feasibility_tolerance then break end
            -- There is a dual infeasibility to remove
            --
            -- force_phase2 is set true to prevent flipping of non-fixed
            -- (boxed) variables when correcting infeasibilities in the first
            -- set of duals computed after cost perturbation
            if fixed or (boxed and not self.force_phase2) then
                -- Flip for fixed variables and boxed variables when not forcing phase 2
                ekk_instance_:flipBound(iVar)
                -- Negative dual at lower bound (move=1): flip to upper
                -- bound so objective contribution is change in value (flip)
                -- times dual, being move*flip*dual
                --
                -- Positive dual at upper bound (move=-1): flip to lower
                -- bound so objective contribution is change in value
                -- (-flip) times dual, being move*flip*dual
                local flip = upper - lower
                local local_dual_objective_change = move * flip * current_dual
                local_dual_objective_change = local_dual_objective_change * cost_scale_
                flip_dual_objective_value_change = flip_dual_objective_value_change + local_dual_objective_change
                num_flip = num_flip + 1
                max_flip = stdmax(abs(flip), max_flip)
                sum_flip = sum_flip + abs(flip)
                -- Flipping fixed variables is trivial, so only track the
                -- infeasibilities involved when flipping boxed variables
                if not fixed then
                    min_dual_infeasibility_for_flip = stdmin(dual_infeasibility, min_dual_infeasibility_for_flip)
                    if dual_infeasibility >= dual_feasibility_tolerance then
                        num_dual_infeasibilities_for_flip = num_dual_infeasibilities_for_flip + 1
                    end
                    sum_dual_infeasibilities_for_flip = sum_dual_infeasibilities_for_flip + dual_infeasibility
                    max_dual_infeasibility_for_flip = stdmax(dual_infeasibility, max_dual_infeasibility_for_flip)
                end
                break
            end
            -- Either boxed but not fixed, of one-sided, so shift
            --
            -- Cost shifting must always be possible
            -- Other variable = shift
            if dual_infeasibility >= dual_feasibility_tolerance then
                num_dual_infeasibilities_for_shift = num_dual_infeasibilities_for_shift + 1
            end
            sum_dual_infeasibilities_for_shift = sum_dual_infeasibilities_for_shift + dual_infeasibility
            max_dual_infeasibility_for_shift = stdmax(dual_infeasibility, max_dual_infeasibility_for_shift)
            info.costs_shifted = true
            local shift
            if move == kNonbasicMoveUp then
                local new_dual = (1 + random:fraction()) * dual_feasibility_tolerance
                shift = new_dual - current_dual
                workDual_[iVar] = new_dual
                workCost_[iVar] = workCost_[iVar] + shift
            else
                local new_dual = -(1 + random:fraction()) * dual_feasibility_tolerance
                shift = new_dual - current_dual
                workDual_[iVar] = new_dual
                workCost_[iVar] = workCost_[iVar] + shift
            end
            local local_dual_objective_change = shift * workValue_[iVar]
            local_dual_objective_change = local_dual_objective_change * cost_scale_
            shift_dual_objective_value_change = shift_dual_objective_value_change + local_dual_objective_change
            num_shift = num_shift + 1
            max_shift = stdmax(abs(shift), max_shift)
            sum_shift = sum_shift + abs(shift)
            -- (HiGHS logs the shift)
        until true
    end
    analysis.num_correct_dual_primal_flip = analysis.num_correct_dual_primal_flip + num_flip
    analysis.max_correct_dual_primal_flip = stdmax(max_flip, analysis.max_correct_dual_primal_flip)
    analysis.min_correct_dual_primal_flip_dual_infeasibility = stdmin(min_dual_infeasibility_for_flip,
        analysis.min_correct_dual_primal_flip_dual_infeasibility)
    -- (HiGHS logs the flips if num_flip and force_phase2)
    analysis.num_correct_dual_cost_shift = analysis.num_correct_dual_cost_shift + num_shift
    analysis.max_correct_dual_cost_shift = stdmax(max_shift, analysis.max_correct_dual_cost_shift)
    analysis.max_correct_dual_cost_shift_dual_infeasibility = stdmax(max_dual_infeasibility_for_shift,
        analysis.max_correct_dual_cost_shift_dual_infeasibility)
    -- (HiGHS logs the shifts if num_shift)
    self.force_phase2 = false
    return free_infeasibility_count
end

function HEkkDual:proofOfPrimalInfeasibility()
    return self.ekk_instance_:proofOfPrimalInfeasibility(self.row_ep, self.move_out, self.row_out)
end

function HEkkDual:saveDualRay()
    local ekk_instance_ = self.ekk_instance_
    ekk_instance_.dual_ray_record_:clear()
    ekk_instance_.dual_ray_record_.index = self.row_out
    ekk_instance_.dual_ray_record_.sign = self.move_out
end

function HEkkDual:assessPhase1Optimality()
    -- Should only be called when optimal in phase 1 (row_out == kNoRowChosen)
    -- with nonzero dual activity, and after a fresh rebuild - so
    -- "final" decisions can be made.
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    -- There are (possibly insignificant) LP dual infeasibilities that
    -- can't be removed by dual Phase 1, so clean up any perturbations
    -- before concluding dual infeasibility
    --
    -- Interesting for Devs to know if this method is called at all
    if info.costs_perturbed then
        -- Clean up perturbation
        self:cleanup()
        self:assessPhase1OptimalityUnperturbed()
    else
        self:assessPhase1OptimalityUnperturbed()
    end
    if self.dualInfeasCount > 0 then
        -- Must still be solve_phase = kSolvePhase1 since dual
        -- infeasibilities with respect to phase 1 bounds mean that primal
        -- values must change, so primal feasibility is unknown
    else
        -- Optimal in dual phase 1, so either dual feasible wrt Phase 2
        -- bounds and going to phase 2, or identified dual infeasibility and exiting
        if self.solve_phase == kSolvePhase2 then
            -- Reset the duals, if necessary shifting costs of free variables
            -- so that their duals are zero
            self:exitPhase1ResetDuals()
        end
    end
end

function HEkkDual:assessPhase1OptimalityUnperturbed()
    local ekk_instance_ = self.ekk_instance_
    local info = ekk_instance_.info_
    local dual_objective_value = info.dual_objective_value
    if self.dualInfeasCount == 0 then
        -- No dual infeasibilities with respect to phase 1 bounds.
        if dual_objective_value == 0 then
            -- No dual infeasibilities with respect to phase 2 bounds so
            -- go to phase 2
            self.solve_phase = kSolvePhase2
        else
            -- Nonzero dual objective value: could be insignificant dual
            -- infeasibilities
            ekk_instance_:computeSimplexLpDualInfeasible()
            local num_lp_dual_infeasibilities = ekk_instance_.analysis_.num_dual_phase_1_lp_dual_infeasibility
            if num_lp_dual_infeasibilities == 0 then
                self.solve_phase = kSolvePhase2
            else
                -- LP is dual infeasible if the dual objective is sufficiently
                -- negative, so no conclusions on the primal LP can be deduced
                -- - could be primal unbounded or primal infeasible.
                --
                -- Indicate the conclusion of dual infeasibility by setting
                -- the scaled model status
                self:reportOnPossibleLpDualInfeasibility()
                ekk_instance_.model_status_ = HighsModelStatus.kUnboundedOrInfeasible
                self.solve_phase = kSolvePhaseExit
            end
        end
    else
        -- (HiGHS logs that it returns to phase 1)
    end
end

function HEkkDual:exitPhase1ResetDuals()
    local ekk_instance_ = self.ekk_instance_
    local lp = ekk_instance_.lp_
    local basis = ekk_instance_.basis_
    local info = ekk_instance_.info_
    -- This use of costs_alt_perturbed is not executed by ctest
    --
    --  assert(99==2);
    if info.costs_perturbed then
        -- (HiGHS logs "Costs are already perturbed in exitPhase1ResetDuals")
    else
        ekk_instance_:initialiseCost(SimplexAlgorithm.kDual, kSolvePhase2, true)
        ekk_instance_:computeDual()
    end

    local numTot = lp.num_col_ + lp.num_row_
    local num_shift = 0
    local sum_shift = 0
    for iVar = 0, numTot - 1 do
        if basis.nonbasicFlag_[iVar] ~= 0 then
            local lp_lower
            local lp_upper
            if iVar < lp.num_col_ then
                lp_lower = lp.col_lower_[iVar]
                lp_upper = lp.col_upper_[iVar]
            else
                local iRow = iVar - lp.num_col_
                lp_lower = lp.row_lower_[iRow]
                lp_upper = lp.row_upper_[iRow]
            end
            if lp_lower <= -kHighsInf and lp_upper >= kHighsInf then
                local shift = -info.workDual_[iVar]
                info.workDual_[iVar] = 0
                info.workCost_[iVar] = info.workCost_[iVar] + shift
                num_shift = num_shift + 1
                sum_shift = sum_shift + abs(shift)
            end
        end
    end
    if num_shift ~= 0 then info.costs_shifted = true end
end

-- a report only
function HEkkDual:reportOnPossibleLpDualInfeasibility() end

function HEkkDual:dualInfoOk(lp)
    local lp_num_col = lp.num_col_
    local lp_num_row = lp.num_row_
    local dimensions_ok
    dimensions_ok = lp_num_col == self.solver_num_col and lp_num_row == self.solver_num_row
    if not dimensions_ok then
        -- (HiGHS logs "LP-Solver dimension incompatibility")
        return false
    end
    dimensions_ok = lp_num_col == self.simplex_nla.lp_.num_col_ and lp_num_row == self.simplex_nla.lp_.num_row_
    if not dimensions_ok then
        -- (HiGHS logs "LP-Factor dimension incompatibility")
        return false
    end
    return true
end

function HEkkDual:bailoutOnDualObjective()
    local ekk_instance_ = self.ekk_instance_
    if ekk_instance_.solve_bailout_ then
        -- Bailout has already been decided: check that it's for one of these
        -- reasons
    elseif ekk_instance_.lp_.sense_ == ObjSense.kMinimize and self.solve_phase == kSolvePhase2 then
        if ekk_instance_.info_.updated_dual_objective_value > ekk_instance_.options_.objective_bound then
            ekk_instance_.solve_bailout_ = self:reachedExactObjectiveBound()
        end
    end
    return ekk_instance_.solve_bailout_
end

function HEkkDual:reachedExactObjectiveBound()
    -- Solving a minimization in dual simplex phase 2, and dual
    -- objective exceeds the prescribed upper bound. However, costs
    -- will be perturbed, so need to check whether exact dual
    -- objective value exceeds the prescribed upper bound. This can be
    -- a relatively expensive calculation, so determine whether to do
    -- it according to the sparsity of the pivotal row
    local ekk_instance_ = self.ekk_instance_
    local reached_exact_objective_bound = false
    local use_row_ap_density = stdmin(stdmax(ekk_instance_.info_.row_ap_density, 0.01), 1.0)
    local check_frequency = floor(1.0 / use_row_ap_density)

    local check_exact_dual_objective_value = ekk_instance_.info_.update_count % check_frequency == 0

    if check_exact_dual_objective_value then
        local objective_bound = ekk_instance_.options_.objective_bound
        local perturbed_dual_objective_value = ekk_instance_.info_.updated_dual_objective_value
        local perturbed_value_residual = perturbed_dual_objective_value - objective_bound
        local dual_col = HVector.new()
        local dual_row = HVector.new()
        local exact_dual_objective_value = self:computeExactDualObjectiveValue(dual_col, dual_row)
        local exact_value_residual = exact_dual_objective_value - objective_bound
        local action
        if exact_dual_objective_value > objective_bound then
            action = "Have DualUB bailout"
            if ekk_instance_.info_.costs_perturbed or ekk_instance_.info_.costs_shifted then
                -- Remove cost perturbation/shifting
                ekk_instance_:initialiseCost(SimplexAlgorithm.kDual, kSolvePhase2)
            end

            -- Set the duals as computed in the computeExactDualObjective call
            local workDual_, workCost_ = ekk_instance_.info_.workDual_, ekk_instance_.info_.workCost_
            for i = 0, self.solver_num_col - 1 do workDual_[i] = workCost_[i] - dual_row.array[i] end
            for i = self.solver_num_col, self.solver_num_tot - 1 do
                workDual_[i] = -dual_col.array[i - self.solver_num_col]
            end

            -- Since the computeExactDualObjectiveValue() call succeeded, if there are
            -- any dual infeasibilities they can be removed by a bound flip
            self.force_phase2 = false
            self.dualInfeasCount = self:correctDualInfeasibilities(self.dualInfeasCount)

            -- no shifts should have occurred
            reached_exact_objective_bound = true
            ekk_instance_.model_status_ = HighsModelStatus.kObjectiveBound
        else
            action = "No   DualUB bailout"
        end
        -- (HiGHS logs the action, the density, the frequency and the residuals)
    end
    return reached_exact_objective_bound
end

function HEkkDual:computeExactDualObjectiveValue(dual_col, dual_row)
    local ekk_instance_ = self.ekk_instance_
    local lp = ekk_instance_.lp_
    local basis = ekk_instance_.basis_
    local info = ekk_instance_.info_
    -- Create a local buffer for the pi vector
    dual_col:setup(lp.num_row_)
    dual_col:clear()
    for iRow = 0, lp.num_row_ - 1 do
        local iVar = basis.basicIndex_[iRow]
        if iVar < lp.num_col_ then
            local value = lp.col_cost_[iVar]
            if value ~= 0 then
                dual_col.array[iRow] = value
                dual_col.index[dual_col.count] = iRow
                dual_col.count = dual_col.count + 1
            end
        end
    end
    -- Create a local buffer for the dual vector
    local numTot = lp.num_col_ + lp.num_row_
    dual_row:setup(lp.num_col_)
    dual_row:clear()
    if dual_col.count ~= 0 then
        local quad_precision = false
        local expected_density = 1
        self.simplex_nla:btran(dual_col, expected_density)
        lp.a_matrix_:priceByColumn(quad_precision, dual_row, dual_col)
    end
    -- Compute dual infeasibilities
    ekk_instance_:computeSimplexDualInfeasible()
    -- (HiGHS logs the dual infeasibilities if there are any)
    local dual_objective = HighsCDouble.new(lp.offset_)
    local norm_dual = 0
    local norm_delta_dual = 0
    local small_matrix_value = ekk_instance_.options_.small_matrix_value
    for iCol = 0, lp.num_col_ - 1 do
        if basis.nonbasicFlag_[iCol] ~= 0 then
            local exact_dual = lp.col_cost_[iCol] - dual_row.array[iCol]
            -- The active value must be decided based on the exact dual. For a nonbasic
            -- column the bound that must be used may flip due to cost perturbation
            -- flipping the sign of its dual and for a basic variable we may need to add
            -- to the dual objective using one of the bounds when its dual is not zero.
            local active_value
            if exact_dual > small_matrix_value then
                active_value = lp.col_lower_[iCol]
            elseif exact_dual < -small_matrix_value then
                active_value = lp.col_upper_[iCol]
            else
                active_value = info.workValue_[iCol]
            end

            -- when the active value is infinite the dual objective lower bound is
            -- -infinity
            if highs_isInfinity(abs(active_value)) then return -kHighsInf end

            local residual = abs(exact_dual - info.workDual_[iCol])
            norm_dual = norm_dual + abs(exact_dual)
            norm_delta_dual = norm_delta_dual + residual
            -- (HiGHS logs the residual if it exceeds 1e10)
            dual_objective:add(active_value * exact_dual)
        end
    end

    for iVar = lp.num_col_, numTot - 1 do
        if basis.nonbasicFlag_[iVar] ~= 0 then
            local iRow = iVar - lp.num_col_
            local exact_dual = dual_col.array[iRow]
            -- Similarly to the column case above the active value must be decided based
            -- on the exact dual. For a nonbasic row the bound that must be used
            -- may flip due to cost perturbation flipping the sign of its dual and for a
            -- basic variable we may need to add to the dual objective using one of the
            -- bounds when its dual is not zero.
            local active_value
            if exact_dual > small_matrix_value then
                active_value = lp.row_lower_[iRow]
            elseif exact_dual < -small_matrix_value then
                active_value = lp.row_upper_[iRow]
            else
                active_value = -info.workValue_[iVar]
            end

            -- when the active value is infinite the dual objective lower bound is
            -- -infinity
            if highs_isInfinity(abs(active_value)) then return -kHighsInf end

            local residual = abs(exact_dual + info.workDual_[iVar])
            norm_dual = norm_dual + abs(exact_dual)
            norm_delta_dual = norm_delta_dual + residual
            -- (HiGHS logs the residual if it exceeds 1e10)
            dual_objective:add(active_value * exact_dual)
        end
    end
    local relative_delta = norm_delta_dual / stdmax(norm_dual, 1.0)
    -- (HiGHS logs the norms if relative_delta > 1e-3)
    return dual_objective:double()
end

function HEkkDual:debugDualSimplex(message, initialise)
    if initialise == nil then initialise = false end
    local return_status = self.ekk_instance_:debugSimplex(message, self.algorithm, self.solve_phase, initialise)
    if return_status == HighsDebugStatus.kLogicalError then return return_status end
    if initialise then return return_status end
    return HighsDebugStatus.kOk
end

function HEkkDual:isBadBasisChange()
    return self.ekk_instance_:isBadBasisChange(SimplexAlgorithm.kDual, self.variable_in, self.row_out,
        self.rebuild_reason)
end

function HEkkDual:assessPossiblyDualUnbounded()
    local ekk_instance_ = self.ekk_instance_
    if self.solve_phase ~= kSolvePhase2 then return end
    if not ekk_instance_.status_.has_fresh_rebuild then return end
    -- Appears to be dual unbounded in phase 2 after fresh
    -- rebuild. Normally this implies primal infeasibility, but only
    -- allow this to be claimed if the proof of primal infeasibility
    -- is true.
    --
    local proof_of_infeasibility = self:proofOfPrimalInfeasibility()
    if proof_of_infeasibility then
        -- There is a proof of primal infeasibility
        self.solve_phase = kSolvePhaseExit
        -- Save dual ray information
        self:saveDualRay()
        -- Model status should be unset?
        ekk_instance_.model_status_ = HighsModelStatus.kInfeasible
    else
        -- No proof of primal infeasibility, so assume dual unbounded
        -- claim is spurious. Make row_out taboo, and prevent rebuild
        ekk_instance_:addBadBasisChange(self.row_out, self.variable_out, self.variable_in,
            BadBasisChangeReason.kFailedInfeasibilityProof, true)
        self.rebuild_reason = kRebuildReasonNo
    end
end
