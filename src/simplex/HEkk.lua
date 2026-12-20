-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HEkk.h and HEkk.cpp, HiGHS 1.16.0. MIT licence.
--
-- The class HEkk: the simplex LP, its basis, its work arrays and the numerical linear algebra, on
-- which the dual and the primal simplex solvers (simplex/HEkkDual, simplex/HEkkPrimal) iterate.
-- Its methods of HEkkControl.cpp, HEkkInterface.cpp and HEkkDebug.cpp are in the files of those
-- names. Also holds, as HEkk.cpp does, the methods of HighsSimplexStats (declared in
-- lp_data/HStruct.lua) and HighsRayRecord (simplex/SimplexStruct.lua).
--
-- How the port carries the C++ over:
--
--   * `local ekk = H.HEkk.new()`. Members keep their names (lp_, basis_, info_, status_,
--     simplex_nla_, analysis_, options_, dual_edge_weight_, ...). HEkkDual, HEkkPrimal, HEkkDualRow
--     and HEkkDualRHS are friends of the class in C++: nothing is private here.
--   * The members that are structs or vectors are tables that are never replaced, only changed in
--     place: lp_, basis_ (and its three vectors), info_ (and its vectors), status_, analysis_,
--     simplex_nla_, ar_matrix_, dual_edge_weight_, scattered_dual_edge_weight_, visited_basis_. So
--     a solver may keep `local workDual = ekk.info_.workDual_` for as long as the HEkk lives, as
--     the C++ keeps a pointer or a reference. The exception is as in C++: the vectors of the
--     matrix lp_.a_matrix_ are new ones after dualize() and undualize().
--   * The pointers callback_, options_ and timer_ are the tables, nil for a null pointer. A timer
--     is only read by bailout(), and only if there is one and the option time_limit is finite.
--   * moveLp(solver_object) takes a HighsLpSolverObject: a table with the fields lp_, callback_,
--     options_ and timer_ (solveLpSimplex, in simplex/HApp.lua, reads more of it). The move of the
--     LP hands the members of solver_object.lp_ to ekk.lp_, which stays the same table, and marks
--     the incumbent LP as moved; HighsLp:moveBackLpAndUnapplyScaling hands them back. Each move
--     (HighsLp:moveAssign) leaves the moved-from LP with empty members of its own, as std::move
--     does, so the two LPs never share a vector.
--   * basis_.hash, a uint64_t, is a table { hi = , lo = } (see util/HighsHash.lua), and
--     visited_basis_ a HighsHashTable keyed by such tables.
--   * Out-parameters are returned (PORTING.md):
--       hint = ekk:updateFactor(column, row_ep, iRow, hint)     iRow is a number, hint is in and out
--       ekk:transformForUpdate(column, row_ep, variable_in, row_out)   row_out is a number
--       use_col_price, use_row_price_w_switch = ekk:choosePriceTechnique(price_strategy, row_ep_density)
--       reinvert, numerical_trouble_measure =
--           ekk:reinvertOnNumericalTrouble(method_name, alpha_from_col, alpha_from_row, tolerance)
--       residual_norm = ekk:unitBtranResidual(row_out, row_ep, residual)
--       density = ekk:updateOperationResultDensity(local_density, density)   (HEkkControl)
--   * Overloads are told apart by their arguments: setBasis() / setBasis(highs_basis),
--     proofOfPrimalInfeasibility() / (row_ep, move_out, row_out), putBacktrackingBasis() /
--     (basicIndex_before_compute_factor), computeBasisCondition() / (lp, exact, report),
--     lpFactorRowCompatible() / (expectedNumRow).
--   * The engines are read from H when solve() needs one: H.HEkkDual.new(ekk):solve(force_phase2)
--     and H.HEkkPrimal.new(ekk):solve(force_phase2). While one is not ported, the call raises
--     "not ported: HEkkDual" (or HEkkPrimal).
--   * bailout() also calls H.tick(), which gives the frame back to the game when a solve is spread
--     over frames; if it says that the solve was cancelled, the model status is kInterrupt
--     (PORTING.md, "Cooperation").
--   * HiGHS's logging, timers and reports are dropped (PORTING.md, "No output"): the calls of
--     analysis_.simplexTimerStart / Stop are left out, and so are the debug reports that only print.
--     assert() is not carried over (HiGHS is built with NDEBUG).
local H = LibILP.highs

local HVector = H.HVector
local HighsCDouble = H.HighsCDouble
local HighsHashHelpers = H.HighsHashHelpers
local sparse_combine, sparse_inverse_combine = HighsHashHelpers.sparse_combine, HighsHashHelpers.sparse_inverse_combine
local hash_u64 = HighsHashHelpers.hash_u64
local vec, vecNew, vecResize, vecAssign, vecPush, vecClear, vecCopy =
    H.vec, H.vecNew, H.vecResize, H.vecAssign, H.vecPush, H.vecClear, H.vecCopy
local abs, max, min, floor, sqrt = math.abs, math.max, math.min, math.floor, math.sqrt
local stdmax, stdmin = H.stdmax, H.stdmin

local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsDebugStatus = H.HighsDebugStatus
local HighsBasisStatus = H.HighsBasisStatus
local MatrixFormat = H.MatrixFormat
local ObjSense = H.ObjSense
local SimplexAlgorithm = H.SimplexAlgorithm
local LpAction = H.LpAction
local BadBasisChangeReason = H.BadBasisChangeReason
local highs_isInfinity = H.highs_isInfinity

local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local kHighsTiny = H.kHighsTiny
local kHighsIllegalInfeasibilityCount = H.kHighsIllegalInfeasibilityCount
local kHighsIllegalInfeasibilityMeasure = H.kHighsIllegalInfeasibilityMeasure
local kNonbasicFlagTrue, kNonbasicFlagFalse = H.kNonbasicFlagTrue, H.kNonbasicFlagFalse
local kNonbasicMoveUp, kNonbasicMoveDn, kNonbasicMoveZe = H.kNonbasicMoveUp, H.kNonbasicMoveDn, H.kNonbasicMoveZe
local kIllegalFlagValue, kIllegalMoveValue = H.kIllegalFlagValue, H.kIllegalMoveValue
local kSolvePhase1, kSolvePhase2, kSolvePhaseUnknown = H.kSolvePhase1, H.kSolvePhase2, H.kSolvePhaseUnknown
local kSolutionStatusNone = H.kSolutionStatusNone
local kSolutionStatusFeasible, kSolutionStatusInfeasible = H.kSolutionStatusFeasible, H.kSolutionStatusInfeasible

local function vecSet(to, from)
    local n = from.n
    for i = 0, n - 1 do to[i] = from[i] end
    to.n = n
    return to
end

-- lp_.a_matrix_ = std::move(matrix): the matrix of the LP takes over the members of a temporary
local function moveMatrix(to, from)
    to.name_ = from.name_
    to.format_ = from.format_
    to.num_col_ = from.num_col_
    to.num_row_ = from.num_row_
    to.start_ = from.start_
    to.p_end_ = from.p_end_
    to.index_ = from.index_
    to.value_ = from.value_
end

-- refactor_info = other (the copy assignment)
local function copyRefactorInfo(to, from)
    to.use = from.use
    vecSet(to.pivot_row, from.pivot_row)
    vecSet(to.pivot_var, from.pivot_var)
    vecSet(to.pivot_type, from.pivot_type)
    to.build_synthetic_tick = from.build_synthetic_tick
end

-- The key of visited_basis_ is a uint64_t: a table { hi = , lo = }
local visited_basis_functions = {
    hash = function(key) return hash_u64(key.hi, key.lo) end,
    equal = function(a, b) return a.hi == b.hi and a.lo == b.lo end,
}

-- debugHighsBasisConsistent is in lp_data/HighsSolutionDebug.cpp, which belongs to the support of the
-- Highs class. It is read from H when it is called; until it is ported, these lines stand for it
-- (they are the function itself, without its message, with isBasisConsistent of HighsSolution.cpp).
local function debugHighsBasisConsistent(options, lp, basis)
    local ported = H.debugHighsBasisConsistent
    if ported then return ported(options, lp, basis) end
    -- Cheap analysis of a HiGHS basis, checking vector sizes, numbers
    -- of basic/nonbasic variables
    if options.highs_debug_level < H.kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    if not basis.valid then return return_status end
    local consistent
    if H.isBasisConsistent then
        consistent = H.isBasisConsistent(lp, basis)
    else
        consistent = basis.col_status.n == lp.num_col_ and basis.row_status.n == lp.num_row_
        if consistent then
            local num_basic_variables = 0
            for iCol = 0, lp.num_col_ - 1 do
                if basis.col_status[iCol] == HighsBasisStatus.kBasic then
                    num_basic_variables = num_basic_variables + 1
                end
            end
            for iRow = 0, lp.num_row_ - 1 do
                if basis.row_status[iRow] == HighsBasisStatus.kBasic then
                    num_basic_variables = num_basic_variables + 1
                end
            end
            consistent = num_basic_variables == lp.num_row_
        end
    end
    if not consistent then return_status = HighsDebugStatus.kLogicalError end
    return return_status
end

--
-- HighsSimplexStats (lp_data/HStruct.h) and HighsRayRecord (simplex/SimplexStruct.h)
--

local HighsSimplexStats = H.HighsSimplexStats

-- a report only
function HighsSimplexStats:report(file, message) end

function HighsSimplexStats:initialise(iteration_count_)
    if iteration_count_ == nil then iteration_count_ = 0 end
    self.valid = false
    self.iteration_count = -iteration_count_
    self.num_invert = 0
    self.last_invert_num_el = 0
    self.last_factored_basis_num_el = 0
    self.col_aq_density = 0
    self.row_ep_density = 0
    self.row_ap_density = 0
    self.row_DSE_density = 0
end

local HighsRayRecord = H.HighsRayRecord

function HighsRayRecord:getRayRecord()
    local record = HighsRayRecord.new()
    record.index = self.index
    record.sign = self.sign
    record.value = vecCopy(self.value)
    return record
end

function HighsRayRecord:setRayRecord(from_record)
    self.index = from_record.index
    self.sign = from_record.sign
    vecSet(self.value, from_record.value)
end

function HighsRayRecord:clear()
    self.index = H.kNoRayIndex
    self.sign = H.kNoRaySign
    vecClear(self.value)
end

--
-- HEkk
--

local HEkk = {}
HEkk.__index = HEkk
H.HEkk = HEkk

function HEkk.new()
    local self = setmetatable({
        -- Data members
        callback_ = nil,
        options_ = nil,
        timer_ = nil,
        analysis_ = H.HighsSimplexAnalysis.new(),

        lp_ = H.HighsLp.new(),
        lp_name_ = "",
        status_ = H.HighsSimplexStatus.new(),
        info_ = H.HighsSimplexInfo.new(),
        model_status_ = HighsModelStatus.kNotset,
        basis_ = H.SimplexBasis.new(),
        visited_basis_ = H.HighsHashTable.new(nil, visited_basis_functions),
        random_ = H.HighsRandom.new(),
        dual_edge_weight_ = vec(),
        scattered_dual_edge_weight_ = vec(),

        simplex_in_scaled_space_ = false,
        ar_matrix_ = H.HighsSparseMatrix.new(),
        scaled_a_matrix_ = H.HighsSparseMatrix.new(),
        simplex_nla_ = H.HSimplexNla.new(),

        -- Unused, but retained since there is a const reference to this in
        -- a deprecated method
        hot_start_ = H.HotStart.new(),

        cost_scale_ = 1.0,
        cost_perturbation_base_ = 0.0,
        cost_perturbation_max_abs_cost_ = 0.0,
        iteration_count_ = 0,
        dual_simplex_cleanup_level_ = 0,
        dual_simplex_phase1_cleanup_level_ = 0,

        previous_iteration_cycling_detected = -kHighsIInf,

        solve_bailout_ = false,
        called_return_from_solve_ = false,
        exit_algorithm_ = SimplexAlgorithm.kNone,
        return_primal_solution_status_ = 0,
        return_dual_solution_status_ = 0,

        -- Data to be retained after proving primal infeasibility
        proof_index_ = vec(),
        proof_value_ = vec(),

        -- Data to be retained after computing primal or dual ray
        dual_ray_record_ = HighsRayRecord.new(),
        primal_ray_record_ = HighsRayRecord.new(),

        -- Data to be retained when dualizing
        original_num_col_ = 0,
        original_num_row_ = 0,
        original_num_nz_ = 0,
        original_offset_ = 0.0,
        original_col_cost_ = vec(),
        original_col_lower_ = vec(),
        original_col_upper_ = vec(),
        original_row_lower_ = vec(),
        original_row_upper_ = vec(),
        --
        -- The upper_bound_col vector accumulates the indices of boxed
        -- variables, whose upper bounds are treated as additional
        -- constraints.
        --
        -- The upper_bound_row vector accumulates the indices of boxed
        -- constraints, whose upper bounds are treated as additional
        -- constraints.
        upper_bound_col_ = vec(),
        upper_bound_row_ = vec(),

        edge_weight_error_ = 0.0,

        build_synthetic_tick_ = 0.0,
        total_synthetic_tick_ = 0.0,
        debug_solve_call_num_ = 0,
        debug_basis_id_ = 0,
        time_report_ = false,
        debug_initial_build_synthetic_tick_ = 0,
        debug_solve_report_ = false,
        debug_iteration_report_ = false,
        debug_basis_report_ = false,
        debug_dual_feasible = false,
        debug_max_relative_dual_steepest_edge_weight_error = 0,

        bad_basis_change_ = vec(),
        primal_phase1_dual_ = vec(),

        simplex_stats_ = HighsSimplexStats.new(),
    }, HEkk)
    self.dual_ray_record_:clear()
    self.primal_ray_record_:clear()
    return self
end

function HEkk:clear()
    -- Clears Ekk entirely. Clears all associated pointers, data scalars
    -- and vectors, and the status values.
    self:clearEkkLp()
    self:clearEkkDualize()
    self:clearEkkData()
    self:clearEkkDualEdgeWeightData()
    self:clearEkkPointers()
    self.basis_:clear()
    self.simplex_nla_:clear()
    self:clearEkkAllStatus()
    self:clearRayRecords()
end

function HEkk:clearEkkAllStatus()
    -- Clears the Ekk status entirely. Functionally junks all
    -- information relating to the simplex solve, but doesn't clear the
    -- associated data scalars and vectors.
    local status = self.status_
    status.initialised_for_new_lp = false
    status.initialised_for_solve = false
    self:clearNlaStatus()
    self:clearEkkDataStatus()
end

function HEkk:clearEkkDataStatus()
    -- Just clears the Ekk status values associated with Ekk-specific
    -- data: doesn't clear "initialised_for_new_lp", "initialised_for_solve" or
    -- NLA status
    local status = self.status_
    status.has_ar_matrix = false
    status.has_dual_steepest_edge_weights = false
    status.has_fresh_rebuild = false
    status.has_dual_objective_value = false
    status.has_primal_objective_value = false
end

function HEkk:clearNlaStatus()
    -- Clears Ekk status values associated with NLA. Functionally junks
    -- NLA, but doesn't clear the associated data scalars and vectors
    local status = self.status_
    status.has_basis = false
    status.has_nla = false
    self:clearNlaInvertStatus()
end

function HEkk:clearNlaInvertStatus()
    self.status_.has_invert = false
    self.status_.has_fresh_invert = false
end

function HEkk:clearRayRecords()
    self.dual_ray_record_:clear()
    self.primal_ray_record_:clear()
end

function HEkk:clearEkkPointers()
    self.callback_ = nil
    self.options_ = nil
    self.timer_ = nil
end

function HEkk:clearEkkLp()
    self.lp_:clear()
    self.lp_name_ = ""
end

function HEkk:clearEkkDualize()
    vecClear(self.original_col_cost_)
    vecClear(self.original_col_lower_)
    vecClear(self.original_col_upper_)
    vecClear(self.original_row_lower_)
    vecClear(self.original_row_upper_)
    vecClear(self.upper_bound_col_)
    vecClear(self.upper_bound_row_)
end

function HEkk:clearEkkDualEdgeWeightData()
    vecClear(self.dual_edge_weight_)
    vecClear(self.scattered_dual_edge_weight_)
end

function HEkk:clearEkkData()
    -- Clears Ekk-specific data scalars and vectors. Doesn't clear
    -- status, as this is done elsewhere
    --
    -- Doesn't clear the LP, simplex NLA or simplex basis as part of
    -- clearing Ekk data, so that the simplex basis and HFactor instance
    -- are maintained
    --
    -- analysis_; No clear yet

    self:clearEkkDataInfo()
    self.model_status_ = HighsModelStatus.kNotset
    -- random_; Has no data

    self.simplex_in_scaled_space_ = false
    self.ar_matrix_:clear()
    self.scaled_a_matrix_:clear()

    self.cost_scale_ = 1
    self.iteration_count_ = 0
    self.dual_simplex_cleanup_level_ = 0
    self.dual_simplex_phase1_cleanup_level_ = 0

    self.previous_iteration_cycling_detected = -kHighsIInf

    self.solve_bailout_ = false
    self.called_return_from_solve_ = false
    self.exit_algorithm_ = SimplexAlgorithm.kNone
    self.return_primal_solution_status_ = 0
    self.return_dual_solution_status_ = 0

    vecClear(self.proof_index_)
    vecClear(self.proof_value_)

    self:clearRayRecords()

    self.build_synthetic_tick_ = 0.0
    self.total_synthetic_tick_ = 0.0

    -- Clear values used for debugging
    self.debug_solve_call_num_ = 0
    self.debug_basis_id_ = 0
    self.time_report_ = false
    self.debug_initial_build_synthetic_tick_ = 0
    self.debug_solve_report_ = false
    self.debug_iteration_report_ = false
    self.debug_basis_report_ = false
    self.debug_dual_feasible = false
    self.debug_max_relative_dual_steepest_edge_weight_error = 0

    self:clearBadBasisChange()

    vecClear(self.primal_phase1_dual_)
end

function HEkk:clearEkkDataInfo()
    local info = self.info_
    vecClear(info.workCost_)
    vecClear(info.workDual_)
    vecClear(info.workShift_)
    vecClear(info.workLower_)
    vecClear(info.workUpper_)
    vecClear(info.workRange_)
    vecClear(info.workValue_)
    vecClear(info.workLowerShift_)
    vecClear(info.workUpperShift_)
    vecClear(info.baseLower_)
    vecClear(info.baseUpper_)
    vecClear(info.baseValue_)
    vecClear(info.numTotRandomValue_)
    vecClear(info.numTotPermutation_)
    vecClear(info.numColPermutation_)
    vecClear(info.devex_index_)
    vecClear(info.pivot_)
    vecClear(info.index_chosen_)
    info.phase1_backtracking_test_done = false
    info.phase2_backtracking_test_done = false
    info.backtracking_ = false
    info.valid_backtracking_basis_ = false
    info.backtracking_basis_:clear()
    info.backtracking_basis_costs_shifted_ = false
    info.backtracking_basis_costs_perturbed_ = false
    info.backtracking_basis_bounds_shifted_ = false
    info.backtracking_basis_bounds_perturbed_ = false
    vecClear(info.backtracking_basis_workShift_)
    vecClear(info.backtracking_basis_workLowerShift_)
    vecClear(info.backtracking_basis_workUpperShift_)
    vecClear(info.backtracking_basis_edge_weight_)
    info.simplex_strategy = 0
    info.dual_edge_weight_strategy = 0
    info.primal_edge_weight_strategy = 0
    info.price_strategy = 0
    info.dual_simplex_cost_perturbation_multiplier = 1
    info.primal_simplex_phase1_cost_perturbation_multiplier = 1
    info.primal_simplex_bound_perturbation_multiplier = 1
    info.allow_dual_steepest_edge_to_devex_switch = false
    info.dual_steepest_edge_weight_log_error_threshold = 0
    info.run_quiet = false
    info.store_squared_primal_infeasibility = false
    info.report_simplex_inner_clock = false
    info.report_simplex_outer_clock = false
    info.report_simplex_phases_clock = false
    info.report_HFactor_clock = false
    info.analyse_lp = false
    info.analyse_iterations = false
    info.analyse_invert_form = false

    info.allow_cost_shifting = true
    info.allow_cost_perturbation = true
    info.allow_bound_perturbation = true
    info.costs_shifted = false
    info.costs_perturbed = false
    info.bounds_shifted = false
    info.bounds_perturbed = false

    info.num_primal_infeasibilities = kHighsIllegalInfeasibilityCount
    info.max_primal_infeasibility = kHighsIllegalInfeasibilityMeasure
    info.sum_primal_infeasibilities = kHighsIllegalInfeasibilityMeasure
    info.num_dual_infeasibilities = kHighsIllegalInfeasibilityCount
    info.max_dual_infeasibility = kHighsIllegalInfeasibilityMeasure
    info.sum_dual_infeasibilities = kHighsIllegalInfeasibilityMeasure
    info.dual_phase1_iteration_count = 0
    info.dual_phase2_iteration_count = 0
    info.primal_phase1_iteration_count = 0
    info.primal_phase2_iteration_count = 0
    info.primal_bound_swap = 0
    info.min_concurrency = 1
    info.num_concurrency = 1
    info.max_concurrency = H.kSimplexConcurrencyLimit
    info.multi_iteration = 0
    info.update_count = 0
    info.dual_objective_value = 0
    info.primal_objective_value = 0
    info.updated_dual_objective_value = 0
    info.updated_primal_objective_value = 0
    info.num_basic_logicals = 0
end

function HEkk:clearEkkControlInfo()
    local info = self.info_
    info.control_iteration_count0 = 0
    info.col_aq_density = 0.0
    info.row_ep_density = 0.0
    info.row_ap_density = 0.0
    info.row_DSE_density = 0.0
    info.col_steepest_edge_density = 0.0
    info.col_basic_feasibility_change_density = 0.0
    info.row_basic_feasibility_change_density = 0.0
    info.col_BFRT_density = 0.0
    info.primal_col_density = 0.0
    info.dual_col_density = 0.0
    info.costly_DSE_frequency = 0
    info.num_costly_DSE_iteration = 0
    info.costly_DSE_measure = 0
    info.average_log_low_DSE_weight_error = 0
    info.average_log_high_DSE_weight_error = 0
end

function HEkk:clearEkkNlaInfo()
    local info = self.info_
    info.factor_pivot_threshold = 0
    info.update_limit = 0
end

function HEkk:invalidate()
    self.status_.initialised_for_new_lp = false
    self.status_.initialised_for_solve = false
    self:invalidateBasisMatrix()
    self.simplex_stats_:initialise()
end

function HEkk:invalidateBasisMatrix()
    -- When the constraint matrix changes - dimensions or just (basic)
    -- values, the simplex NLA becomes invalid, the simplex basis is
    -- no longer valid, and
    self.status_.has_nla = false
    self:invalidateBasis()
end

function HEkk:invalidateBasis()
    -- Invalidate the basis of the simplex LP, and all its other
    -- basis-related properties
    self.status_.has_basis = false
    self:invalidateBasisArtifacts()
end

function HEkk:invalidateBasisArtifacts()
    -- Invalidate the artifacts of the basis of the simplex LP
    local status_ = self.status_
    status_.has_ar_matrix = false
    status_.has_dual_steepest_edge_weights = false
    status_.has_invert = false
    status_.has_fresh_invert = false
    status_.has_fresh_rebuild = false
    status_.has_dual_objective_value = false
    status_.has_primal_objective_value = false
    self:clearRayRecords()
end

function HEkk:updateStatus(action)
    local status_ = self.status_
    if action == LpAction.kScale then
        self:invalidateBasisMatrix()
    elseif action == LpAction.kNewCosts then
        status_.has_fresh_rebuild = false
        status_.has_dual_objective_value = false
        status_.has_primal_objective_value = false
    elseif action == LpAction.kNewBounds then
        status_.has_fresh_rebuild = false
        status_.has_dual_objective_value = false
        status_.has_primal_objective_value = false
    elseif action == LpAction.kNewBasis then
        self:invalidateBasis()
    elseif action == LpAction.kNewCols then
        self:clear()
    elseif action == LpAction.kNewRows then
        if H.kExtendInvertWhenAddingRows then
            -- Just clear Ekk data
            self:clearEkkData()
        else
            -- Clear everything
            self:clear()
        end
    elseif action == LpAction.kDelCols then
        self:clear()
    elseif action == LpAction.kDelNonbasicCols then
        self:clear()
    elseif action == LpAction.kDelRows then
        self:clear()
    elseif action == LpAction.kDelRowsBasisOk then
        -- (assert(1 == 0) in HiGHS)
    elseif action == LpAction.kScaledCol then
        self:invalidateBasisMatrix()
    elseif action == LpAction.kScaledRow then
        self:invalidateBasisMatrix()
    elseif action == LpAction.kBacktracking then
        status_.has_ar_matrix = false
        status_.has_fresh_rebuild = false
        status_.has_dual_objective_value = false
        status_.has_primal_objective_value = false
    end
end

function HEkk:setNlaPointersForLpAndScale(lp) self.simplex_nla_:setLpAndScalePointers(lp) end

function HEkk:setNlaPointersForTrans(lp)
    self.simplex_nla_:setLpAndScalePointers(lp)
    self.simplex_nla_.basic_index_ = self.basis_.basicIndex_
end

function HEkk:setNlaRefactorInfo()
    copyRefactorInfo(self.simplex_nla_.factor_.refactor_info_, self.hot_start_.refactor_info)
    self.simplex_nla_.factor_.refactor_info_.use = true
end

function HEkk:btran(rhs, expected_density) self.simplex_nla_:btran(rhs, expected_density) end

function HEkk:ftran(rhs, expected_density) self.simplex_nla_:ftran(rhs, expected_density) end

function HEkk:moveLp(solver_object)
    -- Move the incumbent LP to EKK
    local incumbent_lp = solver_object.lp_
    -- this->lp_ = std::move(incumbent_lp): the LP of the HEkk, which stays the same table, takes
    -- over the members, and the incumbent LP is left with empty ones of its own
    local lp_ = self.lp_
    lp_:moveAssign(incumbent_lp)
    incumbent_lp.is_moved_ = true
    --
    -- Invalidate the row-wise matrix
    self.status_.has_ar_matrix = false
    --
    -- The simplex algorithm runs in the same space as the LP that has
    -- just been moved in. This is a scaled space if the LP is scaled.
    self.simplex_in_scaled_space_ = lp_.is_scaled_
    --
    -- Update other EKK pointers. Currently just pointers to the
    -- HighsOptions and HighsTimer members of the Highs class that are
    -- communicated by reference via the HighsLpSolverObject instance.
    self:setPointers(solver_object.callback_, solver_object.options_, solver_object.timer_)
    -- Initialise Ekk if this has not been done. Ekk isn't initialised
    -- if moveLp hasn't been called for this instance of HiGHS, or if
    -- the Ekk instance is junked due to removing rows from the LP
    self:initialiseEkk()
end

function HEkk:setPointers(callback, options, timer)
    self.callback_ = callback
    self.options_ = options
    self.timer_ = timer
    self.analysis_.timer_ = self.timer_
end

function HEkk:getScaledAMatrixPointer()
    -- Return a pointer to either the constraint matrix or a scaled copy
    -- (that is a member of the HEkk class), with the latter returned if
    -- the LP has scaling factors but is unscaled.
    local lp_ = self.lp_
    local local_scaled_a_matrix = lp_.a_matrix_
    if lp_.scale_.has_scaling and not lp_.is_scaled_ then
        local scaled_a_matrix_ = self.scaled_a_matrix_
        scaled_a_matrix_:assign(lp_.a_matrix_)
        scaled_a_matrix_:applyScale(lp_.scale_)
        local_scaled_a_matrix = scaled_a_matrix_
    end
    return local_scaled_a_matrix
end

function HEkk:dualize()
    local lp_ = self.lp_
    local original_num_col_ = lp_.num_col_
    local original_num_row_ = lp_.num_row_
    local original_num_nz_ = lp_:numNz()
    self.original_num_col_ = original_num_col_
    self.original_num_row_ = original_num_row_
    self.original_num_nz_ = original_num_nz_
    self.original_offset_ = lp_.offset_
    local original_col_cost_ = vecSet(self.original_col_cost_, lp_.col_cost_)
    local original_col_lower_ = vecSet(self.original_col_lower_, lp_.col_lower_)
    local original_col_upper_ = vecSet(self.original_col_upper_, lp_.col_upper_)
    local original_row_lower_ = vecSet(self.original_row_lower_, lp_.row_lower_)
    local original_row_upper_ = vecSet(self.original_row_upper_, lp_.row_upper_)
    local upper_bound_col_, upper_bound_row_ = self.upper_bound_col_, self.upper_bound_row_
    -- Invalidate the original data
    vecClear(lp_.col_cost_)
    vecClear(lp_.col_lower_)
    vecClear(lp_.col_upper_)
    vecClear(lp_.row_lower_)
    vecClear(lp_.row_upper_)
    -- The bulk of the constraint matrix of the dual LP is the transpose
    -- of the primal constraint matrix. This is obtained row-wise by
    -- copying the matrix and flipping the dimensions
    local dual_matrix = lp_.a_matrix_:copy()
    dual_matrix.num_row_ = original_num_col_
    dual_matrix.num_col_ = original_num_row_
    dual_matrix.format_ = MatrixFormat.kRowwise
    -- The primal_bound_value vector accumulates the values of the
    -- finite bounds on variables - or zero for a free variable - used
    -- later to compute the offset and shift for the costs. Many of
    -- these components will be zero - all for the case x>=0 - so
    -- maintain a list of the nonzeros and corresponding indices. Don't
    -- reserve space since they may not be needed
    local primal_bound_value = vec()
    local primal_bound_index = vec()
    local inf = kHighsInf
    for iCol = 0, original_num_col_ - 1 do
        local cost = original_col_cost_[iCol]
        local lower = original_col_lower_[iCol]
        local upper = original_col_upper_[iCol]
        local primal_bound = inf
        local row_lower = inf
        local row_upper = -inf
        if lower == upper then
            -- Fixed
            primal_bound = lower
            -- Dual activity a^Ty is free, implying dual for primal column
            -- (slack for dual row) is free
            row_lower = -inf
            row_upper = inf
        elseif not highs_isInfinity(-lower) then
            -- Finite lower bound so boxed or lower
            if not highs_isInfinity(upper) then
                -- Finite upper bound so boxed
                --
                -- Treat as lower
                primal_bound = lower
                -- Dual activity a^Ty is bounded above by cost, implying dual
                -- for primal column (slack for dual row) is non-negative
                row_lower = -inf
                row_upper = cost
                -- Treat upper bound as additional constraint
                vecPush(upper_bound_col_, iCol)
            else
                -- Lower (since upper bound is infinite)
                primal_bound = lower
                -- Dual activity a^Ty is bounded above by cost, implying dual
                -- for primal column (slack for dual row) is non-negative
                row_lower = -inf
                row_upper = cost
            end
        elseif not highs_isInfinity(upper) then
            -- Upper
            primal_bound = upper
            -- Dual activity a^Ty is bounded below by cost, implying dual
            -- for primal column (slack for dual row) is non-positive
            row_lower = cost
            row_upper = inf
        else
            -- FREE
            --
            -- Dual activity a^Ty is fixed by cost, implying dual for primal
            -- column (slack for dual row) is fixed at zero
            primal_bound = 0
            row_lower = cost
            row_upper = cost
        end
        vecPush(lp_.row_lower_, row_lower)
        vecPush(lp_.row_upper_, row_upper)
        if primal_bound ~= 0 then
            vecPush(primal_bound_value, primal_bound)
            vecPush(primal_bound_index, iCol)
        end
    end
    for iRow = 0, original_num_row_ - 1 do
        local lower = original_row_lower_[iRow]
        local upper = original_row_upper_[iRow]
        local col_cost = inf
        local col_lower = inf
        local col_upper = -inf
        if lower == upper then
            -- Equality constraint
            --
            -- Dual variable has primal RHS as cost and is free
            col_cost = lower
            col_lower = -inf
            col_upper = inf
        elseif not highs_isInfinity(-lower) then
            -- Finite lower bound so boxed or lower
            if not highs_isInfinity(upper) then
                -- Finite upper bound so boxed
                --
                -- Treat as lower
                col_cost = lower
                col_lower = 0
                col_upper = inf
                -- Treat upper bound as additional constraint
                vecPush(upper_bound_row_, iRow)
            else
                -- Lower (since upper bound is infinite)
                col_cost = lower
                col_lower = 0
                col_upper = inf
            end
        elseif not highs_isInfinity(upper) then
            -- Upper
            col_cost = upper
            col_lower = -inf
            col_upper = 0
        else
            -- FREE
            -- Shouldn't get free rows, but handle them anyway
            col_cost = 0
            col_lower = 0
            col_upper = 0
        end
        vecPush(lp_.col_cost_, col_cost)
        vecPush(lp_.col_lower_, col_lower)
        vecPush(lp_.col_upper_, col_upper)
    end
    local start = lp_.a_matrix_.start_
    local index = lp_.a_matrix_.index_
    local value = lp_.a_matrix_.value_
    -- Boxed variables and constraints yield extra columns in the dual LP
    local extra_columns = H.HighsSparseMatrix.new()
    extra_columns:ensureColwise()
    extra_columns.num_row_ = original_num_col_
    local num_upper_bound_col = upper_bound_col_.n
    local num_upper_bound_row = upper_bound_row_.n
    local one = vec(1)
    for iX = 0, num_upper_bound_col - 1 do
        local iCol = upper_bound_col_[iX]
        local upper = original_col_upper_[iCol]
        extra_columns:addVec(1, vec(iCol), one)
        vecPush(lp_.col_cost_, upper)
        vecPush(lp_.col_lower_, -inf)
        vecPush(lp_.col_upper_, 0)
    end

    if num_upper_bound_row ~= 0 then
        -- Need to identify the submatrix of constraint matrix rows
        -- corresponding to those with a row index in
        -- upper_bound_row_. When identifying numbers of entries in each
        -- row of submatrix, use indirection to get corresponding row
        -- index, with a dummy row for rows not in the submatrix.
        local dummy_row = num_upper_bound_row
        local indirection = vecNew(original_num_row_, dummy_row)
        local count = vecNew(num_upper_bound_row + 1, 0)
        local extra_iRow = 0
        for iX = 0, num_upper_bound_row - 1 do
            local iRow = upper_bound_row_[iX]
            indirection[iRow] = extra_iRow
            extra_iRow = extra_iRow + 1
            local upper = original_row_upper_[iRow]
            vecPush(lp_.col_cost_, upper)
            vecPush(lp_.col_lower_, -inf)
            vecPush(lp_.col_upper_, 0)
        end
        for iEl = 0, original_num_nz_ - 1 do
            local iRow = indirection[index[iEl]]
            count[iRow] = count[iRow] + 1
        end
        local extra_start = extra_columns.start_
        vecResize(extra_start, num_upper_bound_col + num_upper_bound_row + 1)
        for iRow = 0, num_upper_bound_row - 1 do
            extra_start[num_upper_bound_col + iRow + 1] = extra_start[num_upper_bound_col + iRow] + count[iRow]
            count[iRow] = extra_start[num_upper_bound_col + iRow]
        end
        local extra_columns_num_nz = extra_start[num_upper_bound_col + num_upper_bound_row]
        vecResize(extra_columns.index_, extra_columns_num_nz)
        vecResize(extra_columns.value_, extra_columns_num_nz)
        for iCol = 0, original_num_col_ - 1 do
            for iEl = start[iCol], start[iCol + 1] - 1 do
                local iRow = indirection[index[iEl]]
                if iRow < num_upper_bound_row then
                    local extra_columns_iEl = count[iRow]
                    extra_columns.index_[extra_columns_iEl] = iCol
                    extra_columns.value_[extra_columns_iEl] = value[iEl]
                    count[iRow] = count[iRow] + 1
                end
            end
        end
        extra_columns.num_col_ = extra_columns.num_col_ + num_upper_bound_row
    end
    -- Incorporate the cost shift by subtracting A*primal_bound from the
    -- cost vector; compute the objective offset
    local delta_offset = 0
    for iX = 0, primal_bound_index.n - 1 do
        local iCol = primal_bound_index[iX]
        local multiplier = primal_bound_value[iX]
        delta_offset = delta_offset + multiplier * original_col_cost_[iCol]
        for iEl = start[iCol], start[iCol + 1] - 1 do
            lp_.col_cost_[index[iEl]] = lp_.col_cost_[index[iEl]] - multiplier * value[iEl]
        end
    end
    if extra_columns.num_col_ ~= 0 then
        -- Incorporate the cost shift by subtracting
        -- extra_columns*primal_bound from the cost vector for the extra
        -- dual variables
        --
        -- Have to scatter the packed primal bound values into a
        -- full-length vector
        local primal_bound = vecNew(original_num_col_, 0)
        for iX = 0, primal_bound_index.n - 1 do primal_bound[primal_bound_index[iX]] = primal_bound_value[iX] end

        for iCol = 0, extra_columns.num_col_ - 1 do
            local cost = lp_.col_cost_[original_num_row_ + iCol]
            for iEl = extra_columns.start_[iCol], extra_columns.start_[iCol + 1] - 1 do
                cost = cost - primal_bound[extra_columns.index_[iEl]] * extra_columns.value_[iEl]
            end
            lp_.col_cost_[original_num_row_ + iCol] = cost
        end
    end
    lp_.offset_ = lp_.offset_ + delta_offset
    -- Copy the row-wise dual LP constraint matrix and transpose it.
    moveMatrix(lp_.a_matrix_, dual_matrix:getColwise())

    -- Add the extra columns to the dual LP constraint matrix
    lp_.a_matrix_:addCols(extra_columns)

    local dual_num_col = original_num_row_ + num_upper_bound_col + num_upper_bound_row
    local dual_num_row = original_num_col_
    -- (the scale factors are ignored)
    -- Change optimization sense
    if lp_.sense_ == ObjSense.kMinimize then
        lp_.sense_ = ObjSense.kMaximize
    else
        lp_.sense_ = ObjSense.kMinimize
    end
    -- Flip LP dimensions
    lp_.num_col_ = dual_num_col
    lp_.num_row_ = dual_num_row
    local status_ = self.status_
    status_.is_dualized = true
    status_.has_basis = false
    status_.has_ar_matrix = false
    status_.has_nla = false
    return HighsStatus.kOk
end

function HEkk:undualize()
    local status_ = self.status_
    if not status_.is_dualized then return HighsStatus.kOk end
    local lp_ = self.lp_
    local basis_ = self.basis_
    local original_num_col_, original_num_row_ = self.original_num_col_, self.original_num_row_
    local original_num_nz_ = self.original_num_nz_
    local original_col_lower_, original_col_upper_ = self.original_col_lower_, self.original_col_upper_
    local original_row_lower_, original_row_upper_ = self.original_row_lower_, self.original_row_upper_
    local dual_num_col = lp_.num_col_
    local primal_num_tot = original_num_col_ + original_num_row_
    -- Take copies of the nonbasic information for the dual LP, since
    -- its values will be over-written in constructing the corresponding
    -- data for the primal problem
    local dual_nonbasic_flag = vecCopy(basis_.nonbasicFlag_)
    local primal_basic_index = basis_.basicIndex_
    local primal_nonbasic_flag = basis_.nonbasicFlag_
    local primal_nonbasic_move = basis_.nonbasicMove_
    vecAssign(basis_.nonbasicFlag_, primal_num_tot, kIllegalFlagValue)
    vecAssign(basis_.nonbasicMove_, primal_num_tot, kIllegalMoveValue)
    vecClear(basis_.basicIndex_)
    -- The number of dual rows is the number of primal columns, so all
    -- dual basic variables are nonbasic in the primal problem.
    --
    -- If there are extra dual columns due to upper bounds on boxed
    -- primal variables/constraints, there will be an excess of dual
    -- nonbasic variables for the required primal basic variables.
    --
    -- For each pair of dual variables associated with a boxed primal
    -- variable/constraint:
    --
    -- * If one is basic then it yields a nonbasic primal variable, at
    --   a bound given by the basic dual
    --
    -- * If both are nonbasic, then they yield a basic primal variable
    --
    -- Keep track of the dual column added to handle upper bounds on
    -- boxed variables/constraints
    local upper_bound_col = original_num_row_
    for iCol = 0, original_num_col_ - 1 do
        local lower = original_col_lower_[iCol]
        local upper = original_col_upper_[iCol]
        local move = kIllegalMoveValue
        local dual_variable = dual_num_col + iCol
        local dual_basic = dual_nonbasic_flag[dual_variable] == kNonbasicFlagFalse
        if lower == upper then
            -- Fixed
            if dual_basic then move = kNonbasicMoveZe end
        elseif not highs_isInfinity(-lower) then
            -- Finite lower bound so boxed or lower
            if not highs_isInfinity(upper) then
                -- Finite upper bound so boxed
                if dual_basic then
                    -- Primal variable is nonbasic at its lower bound
                    move = kNonbasicMoveUp
                else
                    -- Look at the corresponding dual variable for the upper bound
                    dual_variable = upper_bound_col
                    dual_basic = dual_nonbasic_flag[dual_variable] == kNonbasicFlagFalse
                    if dual_basic then
                        -- Primal variable is nonbasic at its upper bound
                        move = kNonbasicMoveDn
                    end
                end
                upper_bound_col = upper_bound_col + 1
            else
                -- Lower (since upper bound is infinite)
                if dual_basic then move = kNonbasicMoveUp end
            end
        elseif not highs_isInfinity(upper) then
            -- Upper
            if dual_basic then move = kNonbasicMoveDn end
        else
            -- FREE
            --
            -- Dual activity a^Ty is fixed by cost, implying dual for primal
            -- column (slack for dual row) is fixed at zero
            if dual_basic then move = kNonbasicMoveZe end
        end
        if dual_basic then
            -- Primal nonbasic column from basic dual row
            primal_nonbasic_flag[iCol] = kNonbasicFlagTrue
            primal_nonbasic_move[iCol] = move
        else
            -- Primal basic column from nonbasic dual row
            vecPush(primal_basic_index, iCol)
            primal_nonbasic_flag[iCol] = kNonbasicFlagFalse
            primal_nonbasic_move[iCol] = 0
        end
    end
    for iRow = 0, original_num_row_ - 1 do
        local lower = original_row_lower_[iRow]
        local upper = original_row_upper_[iRow]
        local move = kIllegalMoveValue
        local dual_variable = iRow
        local dual_basic = dual_nonbasic_flag[dual_variable] == kNonbasicFlagFalse
        if lower == upper then
            -- Equality constraint
            --
            -- Dual variable has primal RHS as cost and is free
            if dual_basic then move = kNonbasicMoveZe end
        elseif not highs_isInfinity(-lower) then
            -- Finite lower bound so boxed or lower
            if not highs_isInfinity(upper) then
                -- Finite upper bound so boxed
                if dual_basic then
                    -- Primal variable is nonbasic at its lower bound
                    move = kNonbasicMoveDn
                else
                    -- Look at the corresponding dual variable for the upper bound
                    dual_variable = upper_bound_col
                    dual_basic = dual_nonbasic_flag[dual_variable] == kNonbasicFlagFalse
                    if dual_basic then
                        -- Primal variable is nonbasic at its upper bound
                        move = kNonbasicMoveUp
                    end
                end
                upper_bound_col = upper_bound_col + 1
            else
                -- Lower (since upper bound is infinite)
                if dual_basic then move = kNonbasicMoveDn end
            end
        elseif not highs_isInfinity(upper) then
            -- Upper
            if dual_basic then move = kNonbasicMoveUp end
        else
            -- FREE
            if dual_basic then move = kNonbasicMoveZe end
            -- Shouldn't get free rows, but handle them anyway
        end
        if dual_basic then
            -- Primal nonbasic column from basic dual row
            primal_nonbasic_flag[original_num_col_ + iRow] = kNonbasicFlagTrue
            primal_nonbasic_move[original_num_col_ + iRow] = move
        else
            -- Primal basic column from nonbasic dual row
            vecPush(primal_basic_index, original_num_col_ + iRow)
            primal_nonbasic_flag[original_num_col_ + iRow] = kNonbasicFlagFalse
            primal_nonbasic_move[original_num_col_ + iRow] = 0
        end
    end
    -- (the scale factors are ignored)
    -- Change optimization sense
    if lp_.sense_ == ObjSense.kMinimize then
        lp_.sense_ = ObjSense.kMaximize
    else
        lp_.sense_ = ObjSense.kMinimize
    end
    -- Flip LP dimensions
    lp_.num_col_ = original_num_col_
    lp_.num_row_ = original_num_row_
    -- Restore the original offset
    lp_.offset_ = self.original_offset_
    -- Copy back the costs and bounds
    vecSet(lp_.col_cost_, self.original_col_cost_)
    vecSet(lp_.col_lower_, original_col_lower_)
    vecSet(lp_.col_upper_, original_col_upper_)
    vecSet(lp_.row_lower_, original_row_lower_)
    vecSet(lp_.row_upper_, original_row_upper_)
    -- The primal constraint matrix is available row-wise as the first
    -- original_num_row_ vectors of the dual constraint matrix
    local primal_matrix = H.HighsSparseMatrix.new()
    vecResize(primal_matrix.start_, original_num_row_ + 1)
    vecResize(primal_matrix.index_, original_num_nz_)
    vecResize(primal_matrix.value_, original_num_nz_)

    for iCol = 0, original_num_row_ do primal_matrix.start_[iCol] = lp_.a_matrix_.start_[iCol] end
    for iEl = 0, original_num_nz_ - 1 do
        primal_matrix.index_[iEl] = lp_.a_matrix_.index_[iEl]
        primal_matrix.value_[iEl] = lp_.a_matrix_.value_[iEl]
    end
    primal_matrix.num_col_ = original_num_col_
    primal_matrix.num_row_ = original_num_row_
    primal_matrix.format_ = MatrixFormat.kRowwise
    -- Copy the row-wise primal LP constraint matrix and transpose it.
    moveMatrix(lp_.a_matrix_, primal_matrix:getColwise())

    -- Clear the data retained when solving dual LP
    self:clearEkkDualize()
    status_.is_dualized = false
    -- Now solve with this basis. Should just be a case of reinverting
    -- and re-solving for optimal primal and dual values, but
    -- numerically marginal LPs will need clean-up
    status_.has_basis = true
    status_.has_ar_matrix = false
    status_.has_nla = false
    status_.has_invert = false
    local return_status = self:solve()
    return return_status
end

function HEkk:permute()
    -- (assert(1 == 0) in HiGHS: permuting the LP is not implemented)
    return HighsStatus.kError
end

function HEkk:unpermute()
    if not self.status_.is_permuted then return HighsStatus.kOk end
    return HighsStatus.kError
end

function HEkk:solve(force_phase2)
    if force_phase2 == nil then force_phase2 = false end
    self:debugInitialise()

    self:initialiseAnalysis()
    self:initialiseControl()

    self.dual_simplex_cleanup_level_ = 0
    self.dual_simplex_phase1_cleanup_level_ = 0

    self.previous_iteration_cycling_detected = -kHighsIInf

    self:initialiseForSolve()
    H.tick() -- (the port's yield point)

    local simplex_nla_status = self.simplex_nla_:debugCheckData("Before HEkk::solve()")
    local simplex_nla_ok = simplex_nla_status == HighsDebugStatus.kOk
    if not simplex_nla_ok then return self:returnFromEkkSolve(HighsStatus.kError) end

    if self.model_status_ == HighsModelStatus.kOptimal then return self:returnFromEkkSolve(HighsStatus.kOk) end

    local return_status = HighsStatus.kOk
    local call_status
    local options_, info_ = self.options_, self.info_

    -- Indicate that dual and primal rays are not known
    self:clearRayRecords()

    -- Allow primal and dual perturbations in case a block on them is
    -- hanging over from a previous call
    info_.allow_cost_shifting = true
    info_.allow_cost_perturbation = true
    info_.allow_bound_perturbation = true

    self:chooseSimplexStrategyThreads(options_, info_)
    local simplex_strategy = info_.simplex_strategy

    -- Initial solve according to strategy
    if simplex_strategy == H.kSimplexStrategyPrimal then
        H.highsLogUser(options_.log_options, H.HighsLogType.kInfo, "Using %s\n",
            self:simplexStrategyToString(H.kSimplexStrategyPrimal))
        local HEkkPrimal = H.HEkkPrimal
        if not HEkkPrimal then H.notPorted("HEkkPrimal") end
        local primal_solver = HEkkPrimal.new(self)
        call_status = primal_solver:solve(force_phase2)
        primal_solver:releaseVectors() -- (port: the C++ frees them with the solver)
        return_status = H.interpretCallStatus(options_.log_options, call_status, return_status, "HEkkPrimal::solve")
    else
        -- Solve, depending on the particular strategy
        local kInfo = H.HighsLogType.kInfo
        if simplex_strategy == H.kSimplexStrategyDualTasks then
            H.highsLogUser(options_.log_options, kInfo, "Using %s with concurrency of %d\n",
                self:simplexStrategyToString(H.kSimplexStrategyDualTasks), info_.num_concurrency)
        elseif simplex_strategy == H.kSimplexStrategyDualMulti then
            H.highsLogUser(options_.log_options, kInfo, "Using %s with concurrency of %d\n",
                self:simplexStrategyToString(H.kSimplexStrategyDualMulti), info_.num_concurrency)
        else
            local parallel_on = options_.parallel == H.kHighsOnString
            local ss = H.highsFormatToString("Choosing to use %s%s", parallel_on and "serial " or "",
                self:simplexStrategyToString(H.kSimplexStrategyDual))
            if parallel_on then
                ss = ss .. H.highsFormatToString(" despite setting parallel = on\n")
                ss = ss .. H.highsFormatToString(
                    "To force parallel dual simplex, set simplex_strategy to " ..
                    "kSimplexStrategyDualTasks = %d or (preferably) kSimplexStrategyDualMulti = %d\n",
                    H.kSimplexStrategyDualTasks, H.kSimplexStrategyDualMulti)
            end
            H.highsLogUser(options_.log_options, kInfo, "%s\n", ss)
            H.highsLogUser(options_.log_options, kInfo, "Using %s\n",
                self:simplexStrategyToString(H.kSimplexStrategyDual))
        end
        local HEkkDual = H.HEkkDual
        if not HEkkDual then H.notPorted("HEkkDual") end
        local dual_solver = HEkkDual.new(self)
        H.tick() -- (the port's yield point)
        call_status = dual_solver:solve(force_phase2)
        dual_solver:releaseVectors() -- (port: the C++ frees them with the solver)
        return_status = H.interpretCallStatus(options_.log_options, call_status, return_status, "HEkkDual::solve")

        -- Dual simplex solver may set model_status to be
        -- kUnboundedOrInfeasible, and Highs::run() may not allow that to
        -- be returned, so use primal simplex to distinguish
        if self.model_status_ == HighsModelStatus.kUnboundedOrInfeasible and
            not options_.allow_unbounded_or_infeasible then
            local HEkkPrimal = H.HEkkPrimal
            if not HEkkPrimal then H.notPorted("HEkkPrimal") end
            local primal_solver = HEkkPrimal.new(self)
            call_status = primal_solver:solve()
            primal_solver:releaseVectors() -- (port: the C++ frees them with the solver)
            return_status = H.interpretCallStatus(options_.log_options, call_status, return_status,
                "HEkkPrimal::solve")
        end
    end

    H.tick() -- (the port's yield point)
    if return_status == HighsStatus.kError then return self:returnFromEkkSolve(return_status) end
    return self:returnFromEkkSolve(return_status)
end

-- HighsStatus setBasis(): a logical basis
-- HighsStatus setBasis(const HighsBasis& highs_basis)
function HEkk:setBasis(highs_basis)
    local lp_, basis_ = self.lp_, self.basis_
    local num_col = lp_.num_col_
    local num_row = lp_.num_row_
    local hash = basis_.hash
    if highs_basis == nil then
        -- Set up nonbasicFlag and basicIndex for a logical basis
        basis_:setup(num_col, num_row)
        basis_.debug_origin_name = "HEkk::setBasis - logical"

        local nonbasicFlag_, nonbasicMove_, basicIndex_ = basis_.nonbasicFlag_, basis_.nonbasicMove_, basis_.basicIndex_
        for iCol = 0, num_col - 1 do
            nonbasicFlag_[iCol] = kNonbasicFlagTrue
            local lower = lp_.col_lower_[iCol]
            local upper = lp_.col_upper_[iCol]
            local move = kIllegalMoveValue
            if lower == upper then
                -- Fixed
                move = kNonbasicMoveZe
            elseif not highs_isInfinity(-lower) then
                -- Finite lower bound so boxed or lower
                if not highs_isInfinity(upper) then
                    -- Finite upper bound so boxed. Set to bound of LP that is closer to
                    -- zero
                    if move == kIllegalMoveValue then
                        if abs(lower) < abs(upper) then
                            move = kNonbasicMoveUp
                        else
                            move = kNonbasicMoveDn
                        end
                    end
                else
                    -- Lower (since upper bound is infinite)
                    move = kNonbasicMoveUp
                end
            elseif not highs_isInfinity(upper) then
                -- Upper
                move = kNonbasicMoveDn
            else
                -- FREE
                move = kNonbasicMoveZe
            end
            nonbasicMove_[iCol] = move
        end
        for iRow = 0, num_row - 1 do
            if iRow % 32 == 31 then H.tick() end -- (the port's yield point)
            local iVar = num_col + iRow
            nonbasicFlag_[iVar] = kNonbasicFlagFalse
            hash.hi, hash.lo = sparse_combine(hash.hi, hash.lo, iVar)
            basicIndex_[iRow] = iVar
        end
        self.info_.num_basic_logicals = num_row
        self.status_.has_basis = true
        return HighsStatus.kOk
    end
    -- Shouldn't have to check the incoming basis since this is an
    -- internal call, but it may be a basis that's set up internally
    -- with errors :-) ...
    --
    if H.kDebugMipNodeDualFeasible then
        -- The basis should be dual feasible unless it was alien
        self.debug_dual_feasible = not highs_basis.was_alien
    end
    if debugHighsBasisConsistent(self.options_, lp_, highs_basis) == HighsDebugStatus.kLogicalError then
        return HighsStatus.kError
    end
    -- Set up the basis in case it has not yet been done for this LP
    basis_:setup(num_col, num_row)
    basis_.debug_id = highs_basis.debug_id
    basis_.debug_update_count = highs_basis.debug_update_count
    basis_.debug_origin_name = highs_basis.debug_origin_name
    local nonbasicFlag_, nonbasicMove_, basicIndex_ = basis_.nonbasicFlag_, basis_.nonbasicMove_, basis_.basicIndex_
    local num_basic_variables = 0
    for iCol = 0, num_col - 1 do
        if iCol % 32 == 31 then H.tick() end -- (the port's yield point)
        local iVar = iCol
        local lower = lp_.col_lower_[iCol]
        local upper = lp_.col_upper_[iCol]
        if highs_basis.col_status[iCol] == HighsBasisStatus.kBasic then
            nonbasicFlag_[iVar] = kNonbasicFlagFalse
            nonbasicMove_[iVar] = 0
            basicIndex_[num_basic_variables] = iVar
            num_basic_variables = num_basic_variables + 1
            hash.hi, hash.lo = sparse_combine(hash.hi, hash.lo, iVar)
        else
            nonbasicFlag_[iVar] = kNonbasicFlagTrue
            if lower == upper then
                nonbasicMove_[iVar] = kNonbasicMoveZe
            elseif highs_basis.col_status[iCol] == HighsBasisStatus.kLower then
                nonbasicMove_[iVar] = kNonbasicMoveUp
            elseif highs_basis.col_status[iCol] == HighsBasisStatus.kUpper then
                nonbasicMove_[iVar] = kNonbasicMoveDn
            else
                nonbasicMove_[iVar] = kNonbasicMoveZe
            end
        end
    end
    for iRow = 0, num_row - 1 do
        if iRow % 32 == 31 then H.tick() end -- (the port's yield point)
        local iVar = num_col + iRow
        local lower = lp_.row_lower_[iRow]
        local upper = lp_.row_upper_[iRow]
        if highs_basis.row_status[iRow] == HighsBasisStatus.kBasic then
            nonbasicFlag_[iVar] = kNonbasicFlagFalse
            nonbasicMove_[iVar] = 0
            basicIndex_[num_basic_variables] = iVar
            num_basic_variables = num_basic_variables + 1
            hash.hi, hash.lo = sparse_combine(hash.hi, hash.lo, iVar)
        else
            nonbasicFlag_[iVar] = kNonbasicFlagTrue
            if lower == upper then
                nonbasicMove_[iVar] = kNonbasicMoveZe
            elseif highs_basis.row_status[iRow] == HighsBasisStatus.kLower then
                nonbasicMove_[iVar] = kNonbasicMoveDn
            elseif highs_basis.row_status[iRow] == HighsBasisStatus.kUpper then
                nonbasicMove_[iVar] = kNonbasicMoveUp
            else
                nonbasicMove_[iVar] = kNonbasicMoveZe
            end
        end
    end
    self.status_.has_basis = true
    return HighsStatus.kOk
end

function HEkk:addCols(lp, scaled_a_matrix)
    if self.status_.has_nla then self.simplex_nla_:addCols(lp) end
    self:updateStatus(LpAction.kNewCols)
end

function HEkk:addRows(lp, scaled_ar_matrix)
    if H.kExtendInvertWhenAddingRows and self.status_.has_nla then
        self.simplex_nla_:addRows(lp, self.basis_.basicIndex_, scaled_ar_matrix)
        self:setNlaPointersForTrans(lp)
        self:debugNlaCheckInvert("HEkk::addRows - on entry", H.kHighsDebugLevelExpensive + 1)
    end
    -- Update the number of rows in the simplex LP so that it's
    -- consistent with simplex basis information
    self.lp_.num_row_ = lp.num_row_
    self:updateStatus(LpAction.kNewRows)
end

function HEkk:deleteCols(index_collection) self:updateStatus(LpAction.kDelCols) end

function HEkk:deleteRows(index_collection) self:updateStatus(LpAction.kDelRows) end

function HEkk:unscaleSimplex(incumbent_lp)
    if not self.simplex_in_scaled_space_ then return end
    local num_col = incumbent_lp.num_col_
    local num_row = incumbent_lp.num_row_
    local col_scale = incumbent_lp.scale_.col
    local row_scale = incumbent_lp.scale_.row
    local info_ = self.info_
    local workCost_, workDual_, workShift_ = info_.workCost_, info_.workDual_, info_.workShift_
    local workLower_, workUpper_, workRange_ = info_.workLower_, info_.workUpper_, info_.workRange_
    local workValue_ = info_.workValue_
    local workLowerShift_, workUpperShift_ = info_.workLowerShift_, info_.workUpperShift_
    for iCol = 0, num_col - 1 do
        local iVar = iCol
        local factor = col_scale[iCol]
        workCost_[iVar] = workCost_[iVar] / factor
        workDual_[iVar] = workDual_[iVar] / factor
        workShift_[iVar] = workShift_[iVar] / factor
        workLower_[iVar] = workLower_[iVar] * factor
        workUpper_[iVar] = workUpper_[iVar] * factor
        workRange_[iVar] = workRange_[iVar] * factor
        workValue_[iVar] = workValue_[iVar] * factor
        workLowerShift_[iVar] = workLowerShift_[iVar] * factor
        workUpperShift_[iVar] = workUpperShift_[iVar] * factor
    end
    for iRow = 0, num_row - 1 do
        local iVar = num_col + iRow
        local factor = row_scale[iRow]
        workCost_[iVar] = workCost_[iVar] * factor
        workDual_[iVar] = workDual_[iVar] * factor
        workShift_[iVar] = workShift_[iVar] * factor
        workLower_[iVar] = workLower_[iVar] / factor
        workUpper_[iVar] = workUpper_[iVar] / factor
        workRange_[iVar] = workRange_[iVar] / factor
        workValue_[iVar] = workValue_[iVar] / factor
        workLowerShift_[iVar] = workLowerShift_[iVar] / factor
        workUpperShift_[iVar] = workUpperShift_[iVar] / factor
    end
    local basicIndex_ = self.basis_.basicIndex_
    for iRow = 0, num_row - 1 do
        local factor
        local iVar = basicIndex_[iRow]
        if iVar < num_col then
            factor = col_scale[iVar]
        else
            factor = 1.0 / row_scale[iVar - num_col]
        end
        info_.baseLower_[iRow] = info_.baseLower_[iRow] * factor
        info_.baseUpper_[iRow] = info_.baseUpper_[iRow] * factor
        info_.baseValue_[iRow] = info_.baseValue_[iRow] * factor
    end
    self.simplex_in_scaled_space_ = false
end

function HEkk:getSolution()
    local solution = H.HighsSolution.new()
    local lp_, info_ = self.lp_, self.info_
    local basicIndex_ = self.basis_.basicIndex_
    local num_col, num_row = lp_.num_col_, lp_.num_row_
    -- Scatter the basic primal values
    for iRow = 0, num_row - 1 do info_.workValue_[basicIndex_[iRow]] = info_.baseValue_[iRow] end
    -- Zero the basic dual values
    for iRow = 0, num_row - 1 do info_.workDual_[basicIndex_[iRow]] = 0 end

    -- Now we can get the solution
    vecResize(solution.col_value, num_col)
    vecResize(solution.col_dual, num_col)
    vecResize(solution.row_value, num_row)
    vecResize(solution.row_dual, num_row)

    for iCol = 0, num_col - 1 do
        solution.col_value[iCol] = info_.workValue_[iCol]
        solution.col_dual[iCol] = lp_.sense_ * info_.workDual_[iCol]
    end
    for iRow = 0, num_row - 1 do
        solution.row_value[iRow] = -info_.workValue_[num_col + iRow]
        -- @FlipRowDual negate RHS
        solution.row_dual[iRow] = -lp_.sense_ * info_.workDual_[num_col + iRow]
    end
    solution.value_valid = true
    solution.dual_valid = true
    return solution
end

function HEkk:getHighsBasis(use_lp)
    local num_col = use_lp.num_col_
    local num_row = use_lp.num_row_
    local highs_basis = H.HighsBasis.new()
    vecResize(highs_basis.col_status, num_col)
    vecResize(highs_basis.row_status, num_row)
    highs_basis.valid = false
    local basis_, info_, lp_ = self.basis_, self.info_, self.lp_
    local nonbasicFlag_, nonbasicMove_ = basis_.nonbasicFlag_, basis_.nonbasicMove_
    for iCol = 0, num_col - 1 do
        local iVar = iCol
        local lower = use_lp.col_lower_[iCol]
        local upper = use_lp.col_upper_[iCol]
        local basis_status = HighsBasisStatus.kNonbasic
        if nonbasicFlag_[iVar] == 0 then
            basis_status = HighsBasisStatus.kBasic
        elseif nonbasicMove_[iVar] == kNonbasicMoveUp then
            basis_status = HighsBasisStatus.kLower
        elseif nonbasicMove_[iVar] == kNonbasicMoveDn then
            basis_status = HighsBasisStatus.kUpper
        elseif nonbasicMove_[iVar] == kNonbasicMoveZe then
            if lower == upper then
                local dual = lp_.sense_ * info_.workDual_[iCol]
                basis_status = (dual >= 0) and HighsBasisStatus.kLower or HighsBasisStatus.kUpper
            else
                basis_status = HighsBasisStatus.kZero
            end
        end
        highs_basis.col_status[iCol] = basis_status
    end
    for iRow = 0, num_row - 1 do
        local iVar = num_col + iRow
        local lower = use_lp.row_lower_[iRow]
        local upper = use_lp.row_upper_[iRow]
        local basis_status = HighsBasisStatus.kNonbasic
        if nonbasicFlag_[iVar] == 0 then
            basis_status = HighsBasisStatus.kBasic
        elseif nonbasicMove_[iVar] == kNonbasicMoveUp then
            basis_status = HighsBasisStatus.kUpper
        elseif nonbasicMove_[iVar] == kNonbasicMoveDn then
            basis_status = HighsBasisStatus.kLower
        elseif nonbasicMove_[iVar] == kNonbasicMoveZe then
            if lower == upper then
                local dual = lp_.sense_ * info_.workDual_[iVar]
                basis_status = (dual >= 0) and HighsBasisStatus.kLower or HighsBasisStatus.kUpper
            else
                basis_status = HighsBasisStatus.kZero
            end
        end
        highs_basis.row_status[iRow] = basis_status
    end
    highs_basis.valid = true
    highs_basis.alien = false
    highs_basis.useful = true
    highs_basis.was_alien = false
    -- the cast to HighsInt truncates
    highs_basis.debug_id = floor(self.build_synthetic_tick_ + self.total_synthetic_tick_)
    highs_basis.debug_update_count = info_.update_count
    highs_basis.debug_origin_name = basis_.debug_origin_name
    return highs_basis
end

function HEkk:getSimplexBasis() return self.basis_ end

function HEkk:getSimplexStats() return self.simplex_stats_ end

function HEkk:initialiseSimplexStats() self.simplex_stats_:initialise(self.iteration_count_) end

function HEkk:reportSimplexStats(file, message) self.simplex_stats_:report(file, message) end

function HEkk:initialiseSimplexLpBasisAndFactor(only_from_known_basis)
    -- This is normally called only from HEkk::initialiseForSolve, with
    -- only_from_known_basis = false.
    --
    -- In this case, if there is no existing simplex basis then a
    -- logical basis is set up. Otherwise the existing simplex basis is
    -- factorized, with logicals introduced to handle rank deficiency.
    --
    -- It is also called from HighsSolution's
    -- formSimplexLpBasisAndFactor, with only_from_known_basis = true or
    -- false. In both cases a simplex basis is known.
    --
    -- Calls with only_from_known_basis = true originate from
    -- Highs::getBasicVariablesInterface, and are made when
    -- Highs::getBasicVariables has been called and there is no
    -- factorization of the current basis matrix. No rank deficiency
    -- handling is permitted so, if it occurs, an error must be
    -- returned.
    --
    -- Calls with only_from_known_basis = false originate from
    -- Highs::setBasis. The simplex basis should be non-singular since
    -- it's come from a HighsBasis that is either non-alien, or from an
    -- alien HighsBasis that's been checked/completed. However, it's
    -- conceivable that a singularity could occur, and it's fine to
    -- accommodate it.
    local status_ = self.status_
    -- If there is no simplex basis, set up a logical basis
    if not status_.has_basis then self:setBasis() end
    -- The simplex NLA operates in the scaled space if the LP has
    -- scaling factors. If they exist but haven't been applied, then the
    -- simplex NLA needs a separate, scaled constraint matrix. Thus
    -- getScaledAMatrixPointer() returns a pointer to either the
    -- constraint matrix or a scaled copy (that is a member of the HEkk
    -- class), with the latter returned if the LP has scaling factors
    -- but is unscaled.
    local local_scaled_a_matrix = self:getScaledAMatrixPointer()
    --
    -- If simplex NLA is set up, pass the pointers that it uses. It
    -- deduces any scaling factors that it must use by inspecting
    -- whether the LP has scaling factors, and whether it is scaled.
    if status_.has_nla then
        self.simplex_nla_:setPointers(self.lp_, local_scaled_a_matrix, self.basis_.basicIndex_, self.options_,
            self.timer_, self.analysis_)
    else
        self.simplex_nla_:setup(self.lp_, self.basis_.basicIndex_, self.options_, self.timer_, self.analysis_,
            local_scaled_a_matrix, self.info_.factor_pivot_threshold)
        status_.has_nla = true
    end

    if not status_.has_invert then
        local rank_deficiency = self:computeFactor()
        if rank_deficiency ~= 0 then
            -- Basis is rank deficient
            if only_from_known_basis then
                -- If only this basis should be used, then return error
                return HighsStatus.kError
            end
            -- Account for rank deficiency by correcting nonbasicFlag
            self:handleRankDeficiency()
            self:updateStatus(LpAction.kNewBasis)
            self:setNonbasicMove()
            status_.has_basis = true
            status_.has_invert = true
            status_.has_fresh_invert = true
        end
        -- Record the synthetic clock for INVERT, and zero it for UPDATE
        self:resetSyntheticClock()
    end
    return HighsStatus.kOk
end

function HEkk:handleRankDeficiency()
    local factor = self.simplex_nla_.factor_
    local rank_deficiency = factor.rank_deficiency
    local row_with_no_pivot = factor.row_with_no_pivot
    local var_with_no_pivot = factor.var_with_no_pivot
    local nonbasicFlag_ = self.basis_.nonbasicFlag_
    for k = 0, rank_deficiency - 1 do
        local row_in = row_with_no_pivot[k]
        local variable_in = self.lp_.num_col_ + row_in
        local variable_out = var_with_no_pivot[k]
        nonbasicFlag_[variable_in] = kNonbasicFlagFalse
        nonbasicFlag_[variable_out] = kNonbasicFlagTrue
        local row_out = row_with_no_pivot[k]
        -- NB Parameters row_out, variable_in, variable_out, since
        -- variable_in is the logical that must not come out to be
        -- replaced by the structural variable_out
        self:addBadBasisChange(row_out, variable_in, variable_out, BadBasisChangeReason.kSingular, true)
    end
    self.status_.has_ar_matrix = false
end

-- Private methods

function HEkk:initialiseEkk()
    if self.status_.initialised_for_new_lp then return end
    self:setSimplexOptions()
    self:initialiseControl()
    self:initialiseSimplexLpRandomVectors()
    self.simplex_nla_:clear()
    self:clearBadBasisChange()
    self.status_.initialised_for_new_lp = true
end

function HEkk:isUnconstrainedLp()
    local is_unconstrained_lp = self.lp_.num_row_ <= 0
    return is_unconstrained_lp
end

function HEkk:initialiseForSolve()
    self:initialiseSimplexLpBasisAndFactor()
    H.tick() -- (the port's yield point; also between the steps below)

    self:updateSimplexOptions()
    self:initialiseSimplexLpRandomVectors()
    H.tick()
    self:initialisePartitionedRowwiseMatrix() -- Timed
    H.tick()
    self:allocateWorkAndBaseArrays()
    self:initialiseCost(SimplexAlgorithm.kPrimal, kSolvePhaseUnknown, false)
    H.tick()
    self:initialiseBound(SimplexAlgorithm.kPrimal, kSolvePhaseUnknown, false)
    self:initialiseNonbasicValueAndMove()
    H.tick()
    self:computePrimal() -- Timed
    H.tick()
    self:computeDual() -- Timed
    H.tick()
    self:computeSimplexInfeasible() -- Timed
    self:computeDualObjectiveValue() -- Timed
    self:computePrimalObjectiveValue() -- Timed
    self.status_.initialised_for_solve = true

    local info_ = self.info_
    local primal_feasible = info_.num_primal_infeasibilities == 0
    local dual_feasible = info_.num_dual_infeasibilities == 0
    local hash = self.basis_.hash
    self.visited_basis_:clear()
    self.visited_basis_:insert({ hi = hash.hi, lo = hash.lo })
    self.model_status_ = HighsModelStatus.kNotset
    if primal_feasible and dual_feasible then self.model_status_ = HighsModelStatus.kOptimal end
end

function HEkk:setSimplexOptions()
    -- Copy values of HighsOptions for the simplex solver
    -- Currently most of these options are straight copies, but they
    -- will become valuable when "choose" becomes a HiGHS strategy value
    -- that will need converting into a specific simplex strategy value.
    --
    -- NB simplex_strategy is set by chooseSimplexStrategyThreads in each call
    local info_, options_ = self.info_, self.options_
    info_.dual_edge_weight_strategy = options_.simplex_dual_edge_weight_strategy
    info_.price_strategy = options_.simplex_price_strategy
    info_.dual_simplex_cost_perturbation_multiplier = options_.dual_simplex_cost_perturbation_multiplier
    info_.primal_simplex_bound_perturbation_multiplier = options_.primal_simplex_bound_perturbation_multiplier
    info_.factor_pivot_threshold = options_.factor_pivot_threshold
    info_.update_limit = options_.simplex_update_limit
    self.random_:initialise(options_.random_seed)

    -- Set values of internal options
    info_.store_squared_primal_infeasibility = true
end

function HEkk:updateSimplexOptions()
    -- Update some simplex option values from HighsOptions when
    -- (re-)solving an LP. Others aren't changed because better values
    -- may have been learned due to solving this LP (possibly with some
    -- modification) before.
    --
    -- NB simplex_strategy is set by chooseSimplexStrategyThreads in each call
    local info_, options_ = self.info_, self.options_
    info_.dual_simplex_cost_perturbation_multiplier = options_.dual_simplex_cost_perturbation_multiplier
    info_.primal_simplex_bound_perturbation_multiplier = options_.primal_simplex_bound_perturbation_multiplier
end

function HEkk:initialiseSimplexLpRandomVectors()
    local lp_, info_ = self.lp_, self.info_
    local num_col = lp_.num_col_
    local num_tot = lp_.num_col_ + lp_.num_row_
    if num_tot == 0 then return end
    -- Instantiate and (re-)initialise the random number generator
    local random = self.random_

    if num_col ~= 0 then
        -- Generate a random permutation of the column indices
        local numColPermutation = info_.numColPermutation_
        vecResize(numColPermutation, num_col)
        for i = 0, num_col - 1 do numColPermutation[i] = i end
        random:shuffle(numColPermutation, num_col)
    end

    -- Re-initialise the random number generator and generate the
    -- random vectors in the same order as hsol to maintain repeatable
    -- performance

    -- Generate a random permutation of all the indices
    local numTotPermutation = info_.numTotPermutation_
    vecResize(numTotPermutation, num_tot)
    for i = 0, num_tot - 1 do numTotPermutation[i] = i end
    random:shuffle(numTotPermutation, num_tot)

    -- Generate a vector of random reals
    local numTotRandomValue = info_.numTotRandomValue_
    vecResize(numTotRandomValue, num_tot)
    for i = 0, num_tot - 1 do
        if i % 128 == 127 then H.tick() end -- (the port's yield point)
        numTotRandomValue[i] = random:fraction()
    end
end

function HEkk:chooseSimplexStrategyThreads(options, info)
    -- Set the internal simplex strategy and number of threads for dual
    -- simplex
    -- By default, use the HighsOptions strategy. If this is
    -- kSimplexStrategyChoose, then the strategy used will depend on
    -- whether the current basis is primal feasible.
    local simplex_strategy = options.simplex_strategy
    if simplex_strategy == H.kSimplexStrategyChoose then
        -- HiGHS is left to choose the simplex strategy
        if info.num_primal_infeasibilities > 0 then
            -- Not primal feasible, so use dual simplex
            simplex_strategy = H.kSimplexStrategyDual
        else
            -- Primal feasible. so use primal simplex
            simplex_strategy = H.kSimplexStrategyPrimal
        end
    end
    info.simplex_strategy = simplex_strategy
    -- Set min/max_threads to correspond to serial code. They will be
    -- set to other values if parallel options are used.
    info.min_concurrency = 1
    info.max_concurrency = 1
    -- Record the min/max minimum concurrency in the options
    local simplex_min_concurrency = options.simplex_min_concurrency
    local simplex_max_concurrency = options.simplex_max_concurrency

    -- If parallel strategies are used, the minimum concurrency will be
    -- set to be at least the minimum required for the strategy
    --
    -- All this is independent of the number of threads available, since
    -- code with multiple concurrency can be run in serial.

    if simplex_strategy == H.kSimplexStrategyDualTasks then
        info.min_concurrency = max(H.kDualTasksMinConcurrency, simplex_min_concurrency)
        info.max_concurrency = max(info.min_concurrency, simplex_max_concurrency)
    elseif simplex_strategy == H.kSimplexStrategyDualMulti then
        info.min_concurrency = max(H.kDualMultiMinConcurrency, simplex_min_concurrency)
        info.max_concurrency = max(info.min_concurrency, simplex_max_concurrency)
    end

    -- Set the concurrency to be used to be the maximum number
    info.num_concurrency = info.max_concurrency
    -- (HiGHS warns here if the concurrency is outside the limits of the options, or more than the
    -- number of threads: the port runs on one thread, whatever the concurrency)
end

function HEkk:getNonsingularInverse(solve_phase)
    if solve_phase == nil then solve_phase = 0 end
    local lp_, info_, basis_ = self.lp_, self.info_, self.basis_
    local basicIndex = basis_.basicIndex_
    local dual_edge_weight_ = self.dual_edge_weight_
    local scattered_dual_edge_weight_ = self.scattered_dual_edge_weight_
    -- Take a copy of basicIndex from before INVERT to be used as the
    -- saved ordering of basic variables - so reinvert will run
    -- identically.
    local basicIndex_before_compute_factor = vecCopy(basicIndex)
    -- Save the number of updates performed in case it has to be used to determine
    -- a limit
    local simplex_update_count = info_.update_count
    -- Dual simplex edge weights are identified with rows, so must be
    -- permuted according to INVERT. Scatter the edge weights so that,
    -- after INVERT, they can be gathered according to the new
    -- permutation of basicIndex
    for i = 0, lp_.num_row_ - 1 do scattered_dual_edge_weight_[basicIndex[i]] = dual_edge_weight_[i] end

    -- Call computeFactor to perform INVERT
    local rank_deficiency = self:computeFactor()

    if rank_deficiency ~= 0 then
        -- Rank deficient basis, so backtrack to last full rank basis
        --
        -- Get the last nonsingular basis - so long as there is one
        local deficient_hash = { hi = basis_.hash.hi, lo = basis_.hash.lo }
        if not self:getBacktrackingBasis() then return false end
        -- Record that backtracking is taking place
        info_.backtracking_ = true
        self.visited_basis_:clear()
        self.visited_basis_:insert({ hi = basis_.hash.hi, lo = basis_.hash.lo })
        self.visited_basis_:insert(deficient_hash)
        self:updateStatus(LpAction.kBacktracking)
        local backtrack_rank_deficiency = self:computeFactor()
        -- This basis has previously been inverted successfully, so it shouldn't be
        -- singular
        if backtrack_rank_deficiency ~= 0 then return false end
        -- simplex update limit will be half of the number of updates
        -- performed, so make sure that at least one update was performed
        if simplex_update_count <= 1 then return false end
        local new_simplex_update_limit = floor(simplex_update_count / 2)
        info_.update_limit = new_simplex_update_limit
    else
        -- Current basis is full rank so save it
        self:putBacktrackingBasis(basicIndex_before_compute_factor)
        -- Indicate that backtracking is not taking place
        info_.backtracking_ = false
        -- Reset the update limit in case this is the first successful
        -- inversion after backtracking
        info_.update_limit = self.options_.simplex_update_limit
    end
    -- Gather the edge weights according to the permutation of
    -- basicIndex after INVERT
    for i = 0, lp_.num_row_ - 1 do dual_edge_weight_[i] = scattered_dual_edge_weight_[basicIndex[i]] end
    return true
end

-- (the flags of the backtracking basis are HighsInt in C++: a number or a boolean is taken here)
local function isSet(flag) return flag ~= 0 and flag ~= false end

function HEkk:getBacktrackingBasis()
    local info_ = self.info_
    if not info_.valid_backtracking_basis_ then return false end
    self.basis_:assign(info_.backtracking_basis_)
    info_.costs_shifted = isSet(info_.backtracking_basis_costs_shifted_)
    info_.costs_perturbed = isSet(info_.backtracking_basis_costs_perturbed_)
    info_.bounds_shifted = isSet(info_.backtracking_basis_bounds_shifted_)
    info_.bounds_perturbed = isSet(info_.backtracking_basis_bounds_perturbed_)
    vecSet(info_.workShift_, info_.backtracking_basis_workShift_)
    local num_tot = self.lp_.num_col_ + self.lp_.num_row_
    local scattered_dual_edge_weight_ = self.scattered_dual_edge_weight_
    local backtracking_basis_edge_weight_ = info_.backtracking_basis_edge_weight_
    for iVar = 0, num_tot - 1 do scattered_dual_edge_weight_[iVar] = backtracking_basis_edge_weight_[iVar] end
    return true
end

-- void putBacktrackingBasis()
-- void putBacktrackingBasis(const vector<HighsInt>& basicIndex_before_compute_factor)
function HEkk:putBacktrackingBasis(basicIndex_before_compute_factor)
    local info_, basis_ = self.info_, self.basis_
    local scattered_dual_edge_weight_ = self.scattered_dual_edge_weight_
    if basicIndex_before_compute_factor == nil then
        local basicIndex = basis_.basicIndex_
        local dual_edge_weight_ = self.dual_edge_weight_
        for i = 0, self.lp_.num_row_ - 1 do scattered_dual_edge_weight_[basicIndex[i]] = dual_edge_weight_[i] end
        basicIndex_before_compute_factor = basicIndex
    end
    info_.valid_backtracking_basis_ = true
    info_.backtracking_basis_:assign(basis_)
    vecSet(info_.backtracking_basis_.basicIndex_, basicIndex_before_compute_factor)
    info_.backtracking_basis_costs_shifted_ = info_.costs_shifted
    info_.backtracking_basis_costs_perturbed_ = info_.costs_perturbed
    info_.backtracking_basis_bounds_shifted_ = info_.bounds_shifted
    info_.backtracking_basis_bounds_perturbed_ = info_.bounds_perturbed
    vecSet(info_.backtracking_basis_workShift_, info_.workShift_)
    local num_tot = self.lp_.num_col_ + self.lp_.num_row_
    local backtracking_basis_edge_weight_ = info_.backtracking_basis_edge_weight_
    for iVar = 0, num_tot - 1 do backtracking_basis_edge_weight_[iVar] = scattered_dual_edge_weight_[iVar] end
end

function HEkk:computePrimalObjectiveValue()
    local lp_, info_, basis_ = self.lp_, self.info_, self.basis_
    local primal_objective_value = 0
    local num_col = lp_.num_col_
    local col_cost_ = lp_.col_cost_
    local basicIndex_, nonbasicFlag_ = basis_.basicIndex_, basis_.nonbasicFlag_
    local baseValue_, workValue_ = info_.baseValue_, info_.workValue_
    for iRow = 0, lp_.num_row_ - 1 do
        local iVar = basicIndex_[iRow]
        if iVar < num_col then primal_objective_value = primal_objective_value + baseValue_[iRow] * col_cost_[iVar] end
    end
    for iCol = 0, num_col - 1 do
        if nonbasicFlag_[iCol] ~= 0 then
            primal_objective_value = primal_objective_value + workValue_[iCol] * col_cost_[iCol]
        end
    end
    primal_objective_value = primal_objective_value * self.cost_scale_
    -- Objective value calculation is done using primal values and
    -- original costs so offset is vanilla
    primal_objective_value = primal_objective_value + lp_.offset_
    info_.primal_objective_value = primal_objective_value
    -- Now have primal objective value
    self.status_.has_primal_objective_value = true
end

function HEkk:computeDualObjectiveValue(phase)
    if phase == nil then phase = 2 end
    local lp_, info_ = self.lp_, self.info_
    local dual_objective_value = 0
    local num_tot = lp_.num_col_ + lp_.num_row_
    local nonbasicFlag_ = self.basis_.nonbasicFlag_
    local workValue_, workDual_ = info_.workValue_, info_.workDual_
    for iCol = 0, num_tot - 1 do
        if nonbasicFlag_[iCol] ~= 0 then
            dual_objective_value = dual_objective_value + workValue_[iCol] * workDual_[iCol]
        end
    end
    dual_objective_value = dual_objective_value * self.cost_scale_
    if phase ~= 1 then
        -- In phase 1 the dual objective has no objective
        -- shift. Otherwise, if minimizing the shift is added. If
        -- maximizing, workCost (and hence workDual) are negated, so the
        -- shift is subtracted. Hence the shift is added according to the
        -- sign implied by sense_
        dual_objective_value = dual_objective_value + lp_.sense_ * lp_.offset_
    end
    info_.dual_objective_value = dual_objective_value
    -- Now have dual objective value
    self.status_.has_dual_objective_value = true
end

function HEkk:rebuildRefactor(rebuild_reason)
    -- If no updates have been performed, then don't refactor!
    if self.info_.update_count == 0 then return false end
    -- Otherwise, refactor by default
    local refactor = true
    local options_ = self.options_
    if options_.no_unnecessary_rebuild_refactor then
        -- Consider whether not to refactor in rebuild
        --
        -- Must have an INVERT just to consider this!
        if rebuild_reason == H.kRebuildReasonNo or rebuild_reason == H.kRebuildReasonPossiblyOptimal or
            rebuild_reason == H.kRebuildReasonPossiblyPhase1Feasible or
            rebuild_reason == H.kRebuildReasonPossiblyPrimalUnbounded or
            rebuild_reason == H.kRebuildReasonPossiblyDualUnbounded or
            rebuild_reason == H.kRebuildReasonPrimalInfeasibleInPrimalSimplex then
            -- By default, don't refactor!
            refactor = false
            -- Possibly revise the decision based on accuracy when solving a
            -- test system
            local error_tolerance = options_.rebuild_refactor_solution_error_tolerance
            if error_tolerance > 0 then
                local solution_error = self:factorSolveError()
                refactor = solution_error > error_tolerance
            end
        end
    end
    return refactor
end

function HEkk:computeFactor()
    local status_ = self.status_
    if status_.has_fresh_invert then return 0 end
    -- Clear any bad basis changes
    self:clearBadBasisChange()
    H.highsAssert(self:lpFactorRowCompatible(), "HEkk::computeFactor: lpFactorRowCompatible")
    -- Perform INVERT
    local simplex_nla_ = self.simplex_nla_
    local rank_deficiency = simplex_nla_:invert()
    --
    -- Set up hot start information
    local hot_start_ = self.hot_start_
    copyRefactorInfo(hot_start_.refactor_info, simplex_nla_.factor_.refactor_info_)
    vecSet(hot_start_.nonbasicMove, self.basis_.nonbasicMove_)
    hot_start_.valid = true

    if self.analysis_.analyse_factor_data then self.analysis_:updateInvertFormData(simplex_nla_.factor_) end

    local alt_debug_level = -1
    if rank_deficiency ~= 0 then alt_debug_level = H.kHighsDebugLevelCostly end
    self:debugNlaCheckInvert("HEkk::computeFactor - original", alt_debug_level)

    if rank_deficiency ~= 0 then
        -- Have an invertible representation, but of B with column(s)
        -- replacements due to singularity. So no (fresh) representation of
        -- B^{-1}
        status_.has_invert = false
        status_.has_fresh_invert = false
    else
        -- Now have a representation of B^{-1}, and it is fresh!
        status_.has_invert = true
        status_.has_fresh_invert = true
    end
    -- Set the update count to zero since the corrected invertible
    -- representation may be used for an initial basis. In any case the
    -- number of updates shouldn't be positive
    self.info_.update_count = 0

    self.simplex_stats_.num_invert = self.simplex_stats_.num_invert + 1
    return rank_deficiency
end

function HEkk:computeDualSteepestEdgeWeights(initial)
    local num_row = self.lp_.num_row_
    local row_ep = HVector.new()
    row_ep:setup(num_row)
    local dual_edge_weight_ = self.dual_edge_weight_
    for iRow = 0, num_row - 1 do
        if iRow % 16 == 15 then H.tick() end -- (the port's yield point)
        dual_edge_weight_[iRow] = self:computeDualSteepestEdgeWeight(iRow, row_ep)
    end
end

function HEkk:computeDualSteepestEdgeWeight(iRow, row_ep)
    local info_ = self.info_
    row_ep:clear()
    row_ep.count = 1
    row_ep.index[0] = iRow
    row_ep.array[iRow] = 1
    row_ep.packFlag = false
    self.simplex_nla_:btranInScaledSpace(row_ep, info_.row_ep_density, self.analysis_.pointer_serial_factor_clocks)
    local local_row_ep_density = (1.0 * row_ep.count) / self.lp_.num_row_
    info_.row_ep_density = self:updateOperationResultDensity(local_row_ep_density, info_.row_ep_density)
    return row_ep:norm2()
end

-- Update the DSE weights
--
-- column is the pivotal column (an HVector), dual_steepest_edge_array the array of the DSE column
-- (`const double*` in C++: the vector HVector.array)
function HEkk:updateDualSteepestEdgeWeights(row_out, variable_in, column, new_pivotal_edge_weight, Kai,
                                            dual_steepest_edge_array)
    local simplex_nla_ = self.simplex_nla_
    local num_row = self.lp_.num_row_
    local column_count = column.count
    local variable_index = column.index
    local column_array = column.array

    local col_aq_scale = simplex_nla_:variableScaleFactor(variable_in)
    local col_ap_scale = simplex_nla_:basicColScaleFactor(row_out)
    local inv_col_ap_scale = 1.0 / col_ap_scale

    -- (the check of the DSE column that HiGHS has here is switched off in the source: DSE_check = false)
    local dual_edge_weight_ = self.dual_edge_weight_
    local kMinDualSteepestEdgeWeight = H.kMinDualSteepestEdgeWeight
    local use_row_indices, to_entry = simplex_nla_:sparseLoopStyle(column_count, num_row)
    local convert_to_scaled_space = not self.simplex_in_scaled_space_
    for iEntry = 0, to_entry - 1 do
        local iRow = use_row_indices and variable_index[iEntry] or iEntry
        local aa_iRow = column_array[iRow]
        if aa_iRow ~= 0 then
            local dual_steepest_edge_array_value = dual_steepest_edge_array[iRow]
            if convert_to_scaled_space then
                local basic_col_scale = simplex_nla_:basicColScaleFactor(iRow)
                aa_iRow = aa_iRow / basic_col_scale
                aa_iRow = aa_iRow * col_aq_scale
                dual_steepest_edge_array_value = dual_steepest_edge_array_value * inv_col_ap_scale
            end
            dual_edge_weight_[iRow] = dual_edge_weight_[iRow] +
                aa_iRow * (new_pivotal_edge_weight * aa_iRow + Kai * dual_steepest_edge_array_value)
            dual_edge_weight_[iRow] = stdmax(kMinDualSteepestEdgeWeight, dual_edge_weight_[iRow])
        end
    end
end

-- Update the Devex weights
function HEkk:updateDualDevexWeights(column, new_pivotal_edge_weight)
    local num_row = self.lp_.num_row_
    local column_count = column.count
    local variable_index = column.index
    local column_array = column.array

    local dual_edge_weight_ = self.dual_edge_weight_
    local use_row_indices, to_entry = self.simplex_nla_:sparseLoopStyle(column_count, num_row)
    for iEntry = 0, to_entry - 1 do
        local iRow = use_row_indices and variable_index[iEntry] or iEntry
        local aa_iRow = column_array[iRow]
        dual_edge_weight_[iRow] = stdmax(dual_edge_weight_[iRow], new_pivotal_edge_weight * aa_iRow * aa_iRow)
    end
end

function HEkk:resetSyntheticClock()
    self.build_synthetic_tick_ = self.simplex_nla_.build_synthetic_tick_
    self.total_synthetic_tick_ = 0
end

function HEkk:initialisePartitionedRowwiseMatrix()
    if self.status_.has_ar_matrix then return end
    self.ar_matrix_:createRowwisePartitioned(self.lp_.a_matrix_, self.basis_.nonbasicFlag_)
    self.ar_matrix_.name_ = "partitioned row-wise constraint"
    -- The partitioned row-wise matrix is generated from an accepted
    -- constraint matrix, so it is OK so long as it's been constructed
    -- correctly.
    self.status_.has_ar_matrix = true
end

-- bool lpFactorRowCompatible() const
-- bool lpFactorRowCompatible(const HighsInt expectedNumRow) const
function HEkk:lpFactorRowCompatible(expectedNumRow)
    if expectedNumRow == nil then expectedNumRow = self.lp_.num_row_ end
    -- Check for LP-HFactor row compatibility
    local consistent_num_row = self.simplex_nla_.factor_.num_row == expectedNumRow
    return consistent_num_row
end

function HEkk:simplexStrategyToString(simplex_strategy)
    if simplex_strategy == H.kSimplexStrategyChoose then return "choose simplex solver" end
    if simplex_strategy == H.kSimplexStrategyDual then return "dual simplex solver" end
    if simplex_strategy == H.kSimplexStrategyDualPlain then return "serial dual simplex solver" end
    if simplex_strategy == H.kSimplexStrategyDualTasks then return "parallel dual simplex solver - SIP" end
    if simplex_strategy == H.kSimplexStrategyDualMulti then return "parallel dual simplex solver - PAMI" end
    if simplex_strategy == H.kSimplexStrategyPrimal then return "primal simplex solver" end
    return "Unknown"
end

function HEkk:zeroBasicDuals()
    local workDual_, basicIndex_ = self.info_.workDual_, self.basis_.basicIndex_
    for iRow = 0, self.lp_.num_row_ - 1 do workDual_[basicIndex_[iRow]] = 0 end
end

function HEkk:setNonbasicMove()
    -- Don't have a simplex basis since nonbasicMove is not set up.

    -- Assign nonbasicMove using as much information as is available
    local lp_, basis_ = self.lp_, self.basis_
    local lower
    local upper
    local num_col = lp_.num_col_
    local num_tot = lp_.num_col_ + lp_.num_row_
    local nonbasicFlag_, nonbasicMove_ = basis_.nonbasicFlag_, basis_.nonbasicMove_
    vecResize(nonbasicMove_, num_tot)

    for iVar = 0, num_tot - 1 do
        if nonbasicFlag_[iVar] == 0 then
            -- Basic variable
            nonbasicMove_[iVar] = kNonbasicMoveZe
        else
            -- Nonbasic variable
            if iVar < num_col then
                lower = lp_.col_lower_[iVar]
                upper = lp_.col_upper_[iVar]
            else
                local iRow = iVar - num_col
                lower = -lp_.row_upper_[iRow]
                upper = -lp_.row_lower_[iRow]
            end
            local move = kIllegalMoveValue
            if lower == upper then
                -- Fixed
                move = kNonbasicMoveZe
            elseif not highs_isInfinity(-lower) then
                -- Finite lower bound so boxed or lower
                if not highs_isInfinity(upper) then
                    -- Finite upper bound so boxed
                    --
                    -- Determine the bound to set the value to according to, in order of
                    -- priority
                    --
                    -- 1. Any solution value (there is none: have_solution = false)
                    -- 2. Bound of original LP that is closer to zero
                    if move == kIllegalMoveValue then
                        if abs(lower) < abs(upper) then
                            move = kNonbasicMoveUp
                        else
                            move = kNonbasicMoveDn
                        end
                    end
                else
                    -- Lower (since upper bound is infinite)
                    move = kNonbasicMoveUp
                end
            elseif not highs_isInfinity(upper) then
                -- Upper
                move = kNonbasicMoveDn
            else
                -- FREE
                move = kNonbasicMoveZe
            end
            nonbasicMove_[iVar] = move
        end
    end
end

function HEkk:allocateWorkAndBaseArrays()
    local info_ = self.info_
    local num_row = self.lp_.num_row_
    local num_tot = self.lp_.num_col_ + num_row
    vecResize(info_.workCost_, num_tot)
    vecResize(info_.workDual_, num_tot)
    vecResize(info_.workShift_, num_tot)

    vecResize(info_.workLower_, num_tot)
    vecResize(info_.workUpper_, num_tot)
    vecResize(info_.workRange_, num_tot)
    vecResize(info_.workValue_, num_tot)
    vecResize(info_.workLowerShift_, num_tot)
    vecResize(info_.workUpperShift_, num_tot)

    -- Feel that it should be possible to resize this with in dual
    -- solver, and only if Devex is being used, but a pointer to it
    -- needs to be set up when constructing HDual
    vecResize(info_.devex_index_, num_tot)

    vecResize(info_.baseLower_, num_row)
    vecResize(info_.baseUpper_, num_row)
    vecResize(info_.baseValue_, num_row)
end

function HEkk:initialiseLpColBound()
    local lp_, info_ = self.lp_, self.info_
    local workLower_, workUpper_, workRange_ = info_.workLower_, info_.workUpper_, info_.workRange_
    for iCol = 0, lp_.num_col_ - 1 do
        workLower_[iCol] = lp_.col_lower_[iCol]
        workUpper_[iCol] = lp_.col_upper_[iCol]
        workRange_[iCol] = workUpper_[iCol] - workLower_[iCol]
        info_.workLowerShift_[iCol] = 0
        info_.workUpperShift_[iCol] = 0
    end
end

function HEkk:initialiseLpRowBound()
    local lp_, info_ = self.lp_, self.info_
    local workLower_, workUpper_, workRange_ = info_.workLower_, info_.workUpper_, info_.workRange_
    for iRow = 0, lp_.num_row_ - 1 do
        local iCol = lp_.num_col_ + iRow
        workLower_[iCol] = -lp_.row_upper_[iRow]
        workUpper_[iCol] = -lp_.row_lower_[iRow]
        workRange_[iCol] = workUpper_[iCol] - workLower_[iCol]
        info_.workLowerShift_[iCol] = 0
        info_.workUpperShift_[iCol] = 0
    end
end

function HEkk:initialiseCost(algorithm, solve_phase, perturb)
    local lp_, info_ = self.lp_, self.info_
    -- Copy the cost
    self:initialiseLpColCost()
    self:initialiseLpRowCost()
    info_.costs_shifted = false
    info_.costs_perturbed = false
    self.analysis_.net_num_single_cost_shift = 0
    -- Primal simplex costs are either from the LP or set specially in phase 1
    if algorithm == SimplexAlgorithm.kPrimal then return end
    -- Dual simplex costs are either from the LP or perturbed
    if not perturb or info_.dual_simplex_cost_perturbation_multiplier == 0 then return end
    -- Perturb the original costs, scale down if is too big
    local num_original_nonzero_cost = 0
    -- Of the following, min_abs_cost and sum_abs_cost are only used for
    -- logging; only max_abs_cost determines perturbation
    local max_abs_cost = 0
    local workCost_ = info_.workCost_
    local num_col = lp_.num_col_
    for i = 0, num_col - 1 do
        local abs_cost = abs(workCost_[i])
        if abs_cost ~= 0 then num_original_nonzero_cost = num_original_nonzero_cost + 1 end
        max_abs_cost = stdmax(max_abs_cost, abs_cost)
    end
    if num_original_nonzero_cost == 0 then max_abs_cost = 1.0 end

    if max_abs_cost > 100 then max_abs_cost = sqrt(sqrt(max_abs_cost)) end

    -- If there are few boxed variables, we will just use simple perturbation
    local boxedRate = 0
    local num_tot = lp_.num_col_ + lp_.num_row_
    local workRange_ = info_.workRange_
    for i = 0, num_tot - 1 do
        if workRange_[i] < 1e30 then boxedRate = boxedRate + 1 end
    end
    boxedRate = boxedRate / num_tot
    if boxedRate < 0.01 then max_abs_cost = stdmin(max_abs_cost, 1.0) end
    -- Determine the perturbation base
    self.cost_perturbation_max_abs_cost_ = max_abs_cost
    local cost_perturbation_base_ = info_.dual_simplex_cost_perturbation_multiplier * 5e-7 * max_abs_cost
    self.cost_perturbation_base_ = cost_perturbation_base_

    -- Now do the perturbation
    local numTotRandomValue_ = info_.numTotRandomValue_
    for i = 0, num_col - 1 do
        local lower = lp_.col_lower_[i]
        local upper = lp_.col_upper_[i]
        local xpert = (1 + numTotRandomValue_[i]) * (abs(workCost_[i]) + 1) * cost_perturbation_base_
        if lower <= -kHighsInf and upper >= kHighsInf then
            -- Free - no perturb
        elseif upper >= kHighsInf then -- Lower
            workCost_[i] = workCost_[i] + xpert
        elseif lower <= -kHighsInf then -- Upper
            workCost_[i] = workCost_[i] + -xpert
        elseif lower ~= upper then -- Boxed
            workCost_[i] = workCost_[i] + ((workCost_[i] >= 0) and xpert or -xpert)
        else
            -- Fixed - no perturb
        end
    end
    local row_cost_perturbation_base_ = info_.dual_simplex_cost_perturbation_multiplier * 1e-12
    for i = num_col, num_tot - 1 do
        local perturbation2 = (0.5 - numTotRandomValue_[i]) * row_cost_perturbation_base_
        workCost_[i] = workCost_[i] + perturbation2
    end
    info_.costs_perturbed = true
end

function HEkk:initialiseBound(algorithm, solve_phase, perturb)
    local lp_, info_, basis_ = self.lp_, self.info_, self.basis_
    self:initialiseLpColBound()
    self:initialiseLpRowBound()
    info_.bounds_shifted = false
    info_.bounds_perturbed = false
    local workLower_, workUpper_, workRange_ = info_.workLower_, info_.workUpper_, info_.workRange_
    -- Primal simplex bounds are either from the LP or perturbed
    if algorithm == SimplexAlgorithm.kPrimal then
        if not perturb or info_.primal_simplex_bound_perturbation_multiplier == 0 then return end
        -- Perturb the bounds
        local num_col = lp_.num_col_
        local num_row = lp_.num_row_
        local num_tot = num_col + num_row
        -- (the smallest and largest finite bounds that HiGHS finds here are only used in a report)
        local base = info_.primal_simplex_bound_perturbation_multiplier * 5e-7
        local nonbasicFlag_, nonbasicMove_ = basis_.nonbasicFlag_, basis_.nonbasicMove_
        for iVar = 0, num_tot - 1 do
            local lower = workLower_[iVar]
            local upper = workUpper_[iVar]
            local fixed = lower == upper
            -- Don't perturb bounds of nonbasic fixed variables as they stay nonbasic
            if not (nonbasicFlag_[iVar] == kNonbasicFlagTrue and fixed) then
                local random_value = info_.numTotRandomValue_[iVar]
                if lower > -kHighsInf then
                    if lower < -1 then
                        lower = lower - random_value * base * (-lower)
                    elseif lower < 1 then
                        lower = lower - random_value * base
                    else
                        lower = lower - random_value * base * lower
                    end
                    workLower_[iVar] = lower
                end
                if upper < kHighsInf then
                    if upper < -1 then
                        upper = upper + random_value * base * (-upper)
                    elseif upper < 1 then
                        upper = upper + random_value * base
                    else
                        upper = upper + random_value * base * upper
                    end
                    workUpper_[iVar] = upper
                end
                workRange_[iVar] = workUpper_[iVar] - workLower_[iVar]
                if nonbasicFlag_[iVar] ~= kNonbasicFlagFalse then
                    -- Set values of nonbasic variables
                    if nonbasicMove_[iVar] > 0 then
                        info_.workValue_[iVar] = lower
                    elseif nonbasicMove_[iVar] < 0 then
                        info_.workValue_[iVar] = upper
                    end
                end
            end
        end
        for iRow = 0, num_row - 1 do
            local iVar = basis_.basicIndex_[iRow]
            info_.baseLower_[iRow] = workLower_[iVar]
            info_.baseUpper_[iRow] = workUpper_[iVar]
        end
        info_.bounds_perturbed = true
        return
    end
    -- Dual simplex bounds are either from the LP or set to special values in
    -- phase
    -- 1
    if solve_phase == kSolvePhase2 then return end

    -- The dual objective is the sum of products of primal and dual
    -- values for nonbasic variables. For dual simplex phase 1, the
    -- primal bounds are set so that when the dual value is feasible, the
    -- primal value is set to zero. Otherwise the value is +1/-1
    -- according to the required sign of the dual, except for free
    -- variables, where the bounds are [-1000, 1000]. Hence the dual
    -- objective is the negation of the sum of infeasibilities, unless there are
    -- free In Phase 1: change to dual phase 1 bound.
    local inf = kHighsInf
    local num_tot = lp_.num_col_ + lp_.num_row_
    for iCol = 0, num_tot - 1 do
        if workLower_[iCol] == -inf and workUpper_[iCol] == inf then
            -- Phase 1 bounds were not modified for free rows in hsol. Why?
            -- To reduce the number of free variables on the assumption that
            -- free rows should never be nonbasic? This is normally true
            -- when starting from a logical basis or crash - unless
            -- singularity makes a free logical nonbasic - but what about an
            -- advanced basis start? It doesn't happen with the HiGHS MIP
            -- solver. However, SCIP cut handling can lead to a nonbasic row
            -- with nonzero dual being made free and, particularly if it's
            -- (then) the only dual infeasibility, phase 1 fails to remove
            -- it.
            workLower_[iCol] = -1000
            workUpper_[iCol] = 1000 -- FREE
        elseif workLower_[iCol] == -inf then
            workLower_[iCol] = -1
            workUpper_[iCol] = 0 -- UPPER
        elseif workUpper_[iCol] == inf then
            workLower_[iCol] = 0
            workUpper_[iCol] = 1 -- LOWER
        else
            workLower_[iCol] = 0
            workUpper_[iCol] = 0 -- BOXED or FIXED
        end
        workRange_[iCol] = workUpper_[iCol] - workLower_[iCol]
    end
end

function HEkk:initialiseLpColCost()
    local lp_, info_ = self.lp_, self.info_
    local cost_scale_factor = 2.0 ^ self.options_.cost_scale_factor
    local workCost_, workShift_ = info_.workCost_, info_.workShift_
    for iCol = 0, lp_.num_col_ - 1 do
        workCost_[iCol] = lp_.sense_ * cost_scale_factor * lp_.col_cost_[iCol]
        workShift_[iCol] = 0
    end
end

function HEkk:initialiseLpRowCost()
    local lp_, info_ = self.lp_, self.info_
    for iCol = lp_.num_col_, lp_.num_col_ + lp_.num_row_ - 1 do
        info_.workCost_[iCol] = 0
        info_.workShift_[iCol] = 0
    end
end

function HEkk:initialiseNonbasicValueAndMove()
    -- Initialise workValue and nonbasicMove from nonbasicFlag and
    -- bounds, except for boxed variables when nonbasicMove is used to
    -- set workValue=workLower/workUpper
    local info_, basis_ = self.info_, self.basis_
    local num_tot = self.lp_.num_col_ + self.lp_.num_row_
    local nonbasicFlag_, nonbasicMove_ = basis_.nonbasicFlag_, basis_.nonbasicMove_
    for iVar = 0, num_tot - 1 do
        if nonbasicFlag_[iVar] == 0 then
            -- Basic variable
            nonbasicMove_[iVar] = kNonbasicMoveZe
        else
            -- Nonbasic variable
            local lower = info_.workLower_[iVar]
            local upper = info_.workUpper_[iVar]
            local original_move = nonbasicMove_[iVar]
            local value
            local move = kIllegalMoveValue
            if lower == upper then
                -- Fixed
                value = lower
                move = kNonbasicMoveZe
            elseif not highs_isInfinity(-lower) then
                -- Finite lower bound so boxed or lower
                if not highs_isInfinity(upper) then
                    -- Finite upper bound so boxed
                    if original_move == kNonbasicMoveUp then
                        -- Set at lower
                        value = lower
                        move = kNonbasicMoveUp
                    elseif original_move == kNonbasicMoveDn then
                        -- Set at upper
                        value = upper
                        move = kNonbasicMoveDn
                    else
                        -- Invalid nonbasicMove: correct and set value at lower
                        value = lower
                        move = kNonbasicMoveUp
                    end
                else
                    -- Lower
                    value = lower
                    move = kNonbasicMoveUp
                end
            elseif not highs_isInfinity(upper) then
                -- Upper
                value = upper
                move = kNonbasicMoveDn
            else
                -- FREE
                value = 0
                move = kNonbasicMoveZe
            end
            nonbasicMove_[iVar] = move
            info_.workValue_[iVar] = value
        end
    end
end

function HEkk:pivotColumnFtran(iCol, col_aq)
    local info_, analysis_ = self.info_, self.analysis_
    col_aq:clear()
    col_aq.packFlag = true
    self.lp_.a_matrix_:collectAj(col_aq, iCol, 1)
    if analysis_.analyse_simplex_summary_data then
        analysis_:operationRecordBefore(H.kSimplexNlaFtran, col_aq, info_.col_aq_density)
    end
    self.simplex_nla_:ftran(col_aq, info_.col_aq_density, analysis_.pointer_serial_factor_clocks)
    if analysis_.analyse_simplex_summary_data then analysis_:operationRecordAfter(H.kSimplexNlaFtran, col_aq) end
    local num_row = self.lp_.num_row_
    local local_col_aq_density = col_aq.count / num_row
    info_.col_aq_density = self:updateOperationResultDensity(local_col_aq_density, info_.col_aq_density)
end

function HEkk:unitBtran(iRow, row_ep)
    local info_, analysis_ = self.info_, self.analysis_
    row_ep:clear()
    row_ep.count = 1
    row_ep.index[0] = iRow
    row_ep.array[iRow] = 1
    row_ep.packFlag = true
    if analysis_.analyse_simplex_summary_data then
        analysis_:operationRecordBefore(H.kSimplexNlaBtranEp, row_ep, info_.row_ep_density)
    end
    self.simplex_nla_:btran(row_ep, info_.row_ep_density, analysis_.pointer_serial_factor_clocks)
    if analysis_.analyse_simplex_summary_data then analysis_:operationRecordAfter(H.kSimplexNlaBtranEp, row_ep) end
    local num_row = self.lp_.num_row_
    local local_row_ep_density = row_ep.count / num_row
    info_.row_ep_density = self:updateOperationResultDensity(local_row_ep_density, info_.row_ep_density)
end

function HEkk:fullBtran(buffer)
    -- Performs BTRAN on the buffer supplied. Make sure that
    -- buffer.count is large (>lp_.num_row_ to be sure) rather
    -- than 0 if the indices of the RHS (and true value of buffer.count)
    -- isn't known.
    local info_, analysis_ = self.info_, self.analysis_
    if analysis_.analyse_simplex_summary_data then
        analysis_:operationRecordBefore(H.kSimplexNlaBtranFull, buffer, info_.dual_col_density)
    end
    self.simplex_nla_:btran(buffer, info_.dual_col_density, analysis_.pointer_serial_factor_clocks)
    if analysis_.analyse_simplex_summary_data then analysis_:operationRecordAfter(H.kSimplexNlaBtranFull, buffer) end
    local local_dual_col_density = buffer.count / self.lp_.num_row_
    info_.dual_col_density = self:updateOperationResultDensity(local_dual_col_density, info_.dual_col_density)
end

-- void choosePriceTechnique(price_strategy, row_ep_density, bool& use_col_price,
--                           bool& use_row_price_w_switch) const: the two flags are returned
function HEkk:choosePriceTechnique(price_strategy, row_ep_density)
    -- By default switch to column PRICE when pi_p has at least this
    -- density
    local density_for_column_price_switch = 0.75
    local use_col_price = (price_strategy == H.kSimplexPriceStrategyCol) or
        (price_strategy == H.kSimplexPriceStrategyRowSwitchColSwitch and
            row_ep_density > density_for_column_price_switch)
    local use_row_price_w_switch = price_strategy == H.kSimplexPriceStrategyRowSwitch or
        price_strategy == H.kSimplexPriceStrategyRowSwitchColSwitch
    return use_col_price, use_row_price_w_switch
end

function HEkk:tableauRowPrice(quad_precision, row_ep, row_ap, debug_report)
    if debug_report == nil then debug_report = H.kDebugReportOff end
    local lp_, info_, analysis_ = self.lp_, self.info_, self.analysis_
    local solver_num_row = lp_.num_row_
    local solver_num_col = lp_.num_col_
    local local_density = 1.0 * row_ep.count / solver_num_row
    local use_col_price, use_row_price_w_switch = self:choosePriceTechnique(info_.price_strategy, local_density)
    if analysis_.analyse_simplex_summary_data then
        if use_col_price then
            local expected_density = 1
            analysis_:operationRecordBefore(H.kSimplexNlaPriceAp, row_ep, expected_density)
            analysis_.num_col_price = analysis_.num_col_price + 1
        elseif use_row_price_w_switch then
            analysis_:operationRecordBefore(H.kSimplexNlaPriceAp, row_ep, info_.row_ep_density)
            analysis_.num_row_price_with_switch = analysis_.num_row_price_with_switch + 1
        else
            analysis_:operationRecordBefore(H.kSimplexNlaPriceAp, row_ep, info_.row_ep_density)
            analysis_.num_row_price = analysis_.num_row_price + 1
        end
    end
    row_ap:clear()
    if use_col_price then
        -- Perform column-wise PRICE
        lp_.a_matrix_:priceByColumn(quad_precision, row_ap, row_ep, debug_report)
    elseif use_row_price_w_switch then
        -- Perform hyper-sparse row-wise PRICE, but switch if the density of row_ap
        -- becomes extreme
        local switch_density = H.kHyperPriceDensity
        self.ar_matrix_:priceByRowWithSwitch(quad_precision, row_ap, row_ep, info_.row_ap_density, 0, switch_density,
            debug_report)
    else
        -- Perform hyper-sparse row-wise PRICE
        self.ar_matrix_:priceByRow(quad_precision, row_ap, row_ep, debug_report)
    end
    if use_col_price then
        -- Column-wise PRICE computes components corresponding to basic
        -- variables, so zero these by exploiting the fact that, for basic
        -- variables, nonbasicFlag[*]=0
        local nonbasicFlag = self.basis_.nonbasicFlag_
        local row_ap_array = row_ap.array
        for iCol = 0, solver_num_col - 1 do row_ap_array[iCol] = row_ap_array[iCol] * nonbasicFlag[iCol] end
    end
    -- Update the record of average row_ap density
    local local_row_ap_density = row_ap.count / solver_num_col
    info_.row_ap_density = self:updateOperationResultDensity(local_row_ap_density, info_.row_ap_density)
    if analysis_.analyse_simplex_summary_data then analysis_:operationRecordAfter(H.kSimplexNlaPriceAp, row_ap) end
end

function HEkk:fullPrice(full_col, full_row)
    local analysis_ = self.analysis_
    full_row:clear()
    if analysis_.analyse_simplex_summary_data then
        local expected_density = 1
        analysis_:operationRecordBefore(H.kSimplexNlaPriceFull, full_col, expected_density)
    end
    local quad_precision = false
    self.lp_.a_matrix_:priceByColumn(quad_precision, full_row, full_col)
    if analysis_.analyse_simplex_summary_data then analysis_:operationRecordAfter(H.kSimplexNlaPriceFull, full_row) end
end

-- (port) Scratch storage for the local vectors that computePrimal,
-- computeDual and factorSolveError make on every call. Each call site keeps
-- its vector here, by HEkk (weak keys, nothing is stored on the HEkk
-- itself), and gets it back in the state a new one would have: a new
-- HVector set up to the same size, or a new vecNew(n, fill). A size that
-- differs from the last one at that site gets a new vector, as before. The
-- vectors never leave the function that uses them.
local scratchByEkk = setmetatable({}, { __mode = "k" })

-- HVector.new() followed by v:setup(size). setup() itself assigns array,
-- cwork and iwork in full and resets the scalars; index, packIndex and
-- packValue, which setup() only resizes (a new vector's entries are 0), are
-- zeroed here. Nothing writes those six tables past the lengths setup()
-- gives them, so a vector set up again to the same size holds what a new
-- one holds.
local function scratchHVector(self, site, size)
    local scratch = scratchByEkk[self]
    if scratch == nil then
        scratch = {}
        scratchByEkk[self] = scratch
    end
    local v = scratch[site]
    if v == nil or v.size ~= size then
        v = HVector.new()
        scratch[site] = v
        v:setup(size)
        return v
    end
    v:setup(size)
    vecAssign(v.index, size, 0)
    vecAssign(v.packIndex, size, 0)
    vecAssign(v.packValue, size, 0)
    return v
end

-- vecNew(n, fill), in the same way
local function scratchVecNew(self, site, n, fill)
    local scratch = scratchByEkk[self]
    if scratch == nil then
        scratch = {}
        scratchByEkk[self] = scratch
    end
    local v = scratch[site]
    if v == nil or v.n ~= n then
        v = vecNew(n, fill)
        scratch[site] = v
        return v
    end
    return vecAssign(v, n, fill)
end

function HEkk:computePrimal()
    local lp_, info_, basis_ = self.lp_, self.info_, self.basis_
    local num_row = lp_.num_row_
    local num_col = lp_.num_col_
    -- Setup a local buffer for the values of basic variables
    local primal_col = scratchHVector(self, "primal_col", num_row)
    primal_col:clear()
    local nonbasicFlag_, workValue_ = basis_.nonbasicFlag_, info_.workValue_
    local a_matrix_ = lp_.a_matrix_
    for i = 0, num_col + num_row - 1 do
        if nonbasicFlag_[i] ~= 0 and workValue_[i] ~= 0 then a_matrix_:collectAj(primal_col, i, workValue_[i]) end
    end
    -- It's possible that the buffer has no nonzeros, so performing
    -- FTRAN is unnecessary. Not much of a saving, but the zero density
    -- looks odd in the analysis!
    if primal_col.count ~= 0 then
        self.simplex_nla_:ftran(primal_col, info_.primal_col_density, self.analysis_.pointer_serial_factor_clocks)
        local local_primal_col_density = primal_col.count / num_row
        info_.primal_col_density = self:updateOperationResultDensity(local_primal_col_density,
            info_.primal_col_density)
    end
    local primal_col_array = primal_col.array
    local basicIndex_ = basis_.basicIndex_
    for i = 0, num_row - 1 do
        local iCol = basicIndex_[i]
        info_.baseValue_[i] = -primal_col_array[i]
        info_.baseLower_[i] = info_.workLower_[iCol]
        info_.baseUpper_[i] = info_.workUpper_[iCol]
    end
    -- Indicate that the primal infeasibility information isn't known
    info_.num_primal_infeasibilities = kHighsIllegalInfeasibilityCount
    info_.max_primal_infeasibility = kHighsIllegalInfeasibilityMeasure
    info_.sum_primal_infeasibilities = kHighsIllegalInfeasibilityMeasure
end

function HEkk:computeDual()
    local lp_, info_, basis_ = self.lp_, self.info_, self.basis_
    local num_row, num_col = lp_.num_row_, lp_.num_col_
    -- Create a local buffer for the pi vector
    local dual_col = scratchHVector(self, "dual_col", num_row)
    dual_col:clear()
    local workCost_, workShift_, workDual_ = info_.workCost_, info_.workShift_, info_.workDual_
    local basicIndex_ = basis_.basicIndex_
    for iRow = 0, num_row - 1 do
        local value = workCost_[basicIndex_[iRow]] + workShift_[basicIndex_[iRow]]
        if value ~= 0 then
            dual_col.index[dual_col.count] = iRow
            dual_col.count = dual_col.count + 1
            dual_col.array[iRow] = value
        end
    end
    -- Copy the costs in case the basic costs are all zero
    local num_tot = num_col + num_row
    for i = 0, num_tot - 1 do workDual_[i] = workCost_[i] + workShift_[i] end

    if dual_col.count ~= 0 then
        self:fullBtran(dual_col)
        -- Create a local buffer for the values of reduced costs
        local dual_row = scratchHVector(self, "dual_row", num_col)
        self:fullPrice(dual_col, dual_row)
        local dual_row_array, dual_col_array = dual_row.array, dual_col.array
        for i = 0, num_col - 1 do workDual_[i] = workDual_[i] - dual_row_array[i] end
        for i = num_col, num_tot - 1 do workDual_[i] = workDual_[i] - dual_col_array[i - num_col] end
    end
    -- Indicate that the dual infeasibility information isn't known
    info_.num_dual_infeasibilities = kHighsIllegalInfeasibilityCount
    info_.max_dual_infeasibility = kHighsIllegalInfeasibilityMeasure
    info_.sum_dual_infeasibilities = kHighsIllegalInfeasibilityMeasure
end

function HEkk:computeDualForTableauColumn(iVar, tableau_column)
    local workCost = self.info_.workCost_
    local basicIndex = self.basis_.basicIndex_

    local dual = workCost[iVar]
    local tableau_column_index, tableau_column_array = tableau_column.index, tableau_column.array
    for i = 0, tableau_column.count - 1 do
        local iRow = tableau_column_index[i]
        dual = dual - tableau_column_array[iRow] * workCost[basicIndex[iRow]]
    end
    return dual
end

-- bool reinvertOnNumericalTrouble(method_name, double& numerical_trouble_measure, alpha_from_col,
--                                 alpha_from_row, numerical_trouble_tolerance):
-- the measure is returned after the declared result
function HEkk:reinvertOnNumericalTrouble(method_name, alpha_from_col, alpha_from_row, numerical_trouble_tolerance)
    local info_ = self.info_
    local abs_alpha_from_col = abs(alpha_from_col)
    local abs_alpha_from_row = abs(alpha_from_row)
    local min_abs_alpha = stdmin(abs_alpha_from_col, abs_alpha_from_row)
    local abs_alpha_diff = abs(abs_alpha_from_col - abs_alpha_from_row)
    local numerical_trouble_measure = abs_alpha_diff / min_abs_alpha
    local update_count = info_.update_count
    -- Reinvert if the relative difference is large enough, and updates have been
    -- performed
    local numerical_trouble = numerical_trouble_measure > numerical_trouble_tolerance
    local reinvert = numerical_trouble and update_count > 0
    self:debugReportReinvertOnNumericalTrouble(method_name, numerical_trouble_measure, alpha_from_col,
        alpha_from_row, numerical_trouble_tolerance, reinvert)
    if reinvert then
        -- Consider increasing the Markowitz multiplier
        local current_pivot_threshold = info_.factor_pivot_threshold
        local new_pivot_threshold = 0
        if current_pivot_threshold < H.kDefaultPivotThreshold then
            -- Threshold is below default value, so increase it
            new_pivot_threshold = stdmin(current_pivot_threshold * H.kPivotThresholdChangeFactor,
                H.kDefaultPivotThreshold)
        elseif current_pivot_threshold < H.kMaxPivotThreshold then
            -- Threshold is below max value, so increase it if few updates have been
            -- performed
            if update_count < 10 then
                new_pivot_threshold = stdmin(current_pivot_threshold * H.kPivotThresholdChangeFactor,
                    H.kMaxPivotThreshold)
            end
        end
        if new_pivot_threshold ~= 0 then
            info_.factor_pivot_threshold = new_pivot_threshold
            self.simplex_nla_:setPivotThreshold(new_pivot_threshold)
        end
    end
    return reinvert, numerical_trouble_measure
end

-- The major model updates. Factor calls factor_.update; Matrix
-- calls matrix_.update; updatePivots does everything---and is
-- called from the likes of HDual::updatePivots
--
-- (`HighsInt* row_out` is the row as a number)
function HEkk:transformForUpdate(column, row_ep, variable_in, row_out)
    self.simplex_nla_:transformForUpdate(column, row_ep, variable_in, row_out)
end

function HEkk:flipBound(iCol)
    local nonbasicMove_ = self.basis_.nonbasicMove_
    local move = -nonbasicMove_[iCol]
    nonbasicMove_[iCol] = move
    self.info_.workValue_[iCol] = (move == 1) and self.info_.workLower_[iCol] or self.info_.workUpper_[iCol]
end

-- void updateFactor(HVector* column, HVector* row_ep, HighsInt* iRow, HighsInt* hint): iRow is the
-- row as a number, and hint is passed in and returned
function HEkk:updateFactor(column, row_ep, iRow, hint)
    local info_ = self.info_
    hint = self.simplex_nla_:update(column, row_ep, iRow, hint)
    -- Now have a representation of B^{-1}, but it is not fresh
    self.status_.has_invert = true
    if info_.update_count >= info_.update_limit then hint = H.kRebuildReasonUpdateLimitReached end

    -- Determine whether to reinvert based on the synthetic clock
    local reinvert_syntheticClock = self.total_synthetic_tick_ >= self.build_synthetic_tick_
    local performed_min_updates = info_.update_count >= H.kSyntheticTickReinversionMinUpdateCount
    if reinvert_syntheticClock and performed_min_updates then hint = H.kRebuildReasonSyntheticClockSaysInvert end
    -- Use the next level down for the debug level, since the cost of
    -- checking the INVERT every iteration is an order more expensive
    -- than checking after factorization.
    local alt_debug_level = self.options_.highs_debug_level - 1
    local debug_status = self:debugNlaCheckInvert("HEkk::updateFactor", alt_debug_level)
    if debug_status == HighsDebugStatus.kError then hint = H.kRebuildReasonPossiblySingularBasis end
    return hint
end

function HEkk:updatePivots(variable_in, row_out, move_out)
    local lp_, info_, basis_, status_ = self.lp_, self.info_, self.basis_, self.status_
    local variable_out = basis_.basicIndex_[row_out]

    -- update hash value of basis
    local hash = basis_.hash
    hash.hi, hash.lo = sparse_inverse_combine(hash.hi, hash.lo, variable_out)
    hash.hi, hash.lo = sparse_combine(hash.hi, hash.lo, variable_in)
    self.visited_basis_:insert({ hi = hash.hi, lo = hash.lo })

    -- Incoming variable
    basis_.basicIndex_[row_out] = variable_in
    basis_.nonbasicFlag_[variable_in] = 0
    basis_.nonbasicMove_[variable_in] = 0
    info_.baseLower_[row_out] = info_.workLower_[variable_in]
    info_.baseUpper_[row_out] = info_.workUpper_[variable_in]

    -- Outgoing variable
    basis_.nonbasicFlag_[variable_out] = 1
    if info_.workLower_[variable_out] == info_.workUpper_[variable_out] then
        info_.workValue_[variable_out] = info_.workLower_[variable_out]
        basis_.nonbasicMove_[variable_out] = 0
    elseif move_out == -1 then
        info_.workValue_[variable_out] = info_.workLower_[variable_out]
        basis_.nonbasicMove_[variable_out] = 1
    else
        info_.workValue_[variable_out] = info_.workUpper_[variable_out]
        basis_.nonbasicMove_[variable_out] = -1
    end
    -- Update the dual objective value
    local nwValue = info_.workValue_[variable_out]
    local vrDual = info_.workDual_[variable_out]
    local dl_dual_objective_value = nwValue * vrDual
    info_.updated_dual_objective_value = info_.updated_dual_objective_value + dl_dual_objective_value
    info_.update_count = info_.update_count + 1
    -- Update the number of basic logicals
    if variable_out < lp_.num_col_ then info_.num_basic_logicals = info_.num_basic_logicals + 1 end
    if variable_in < lp_.num_col_ then info_.num_basic_logicals = info_.num_basic_logicals - 1 end
    -- No longer have a representation of B^{-1}, and certainly not
    -- fresh!
    status_.has_invert = false
    status_.has_fresh_invert = false
    -- Data are no longer fresh from rebuild
    status_.has_fresh_rebuild = false
end

function HEkk:isBadBasisChange(algorithm, variable_in, row_out, rebuild_reason)
    if rebuild_reason ~= 0 then return false end
    if variable_in == -1 or row_out == -1 then return false end
    local basis_ = self.basis_
    local currhash_hi, currhash_lo = basis_.hash.hi, basis_.hash.lo
    local variable_out = basis_.basicIndex_[row_out]

    currhash_hi, currhash_lo = sparse_inverse_combine(currhash_hi, currhash_lo, variable_out)
    currhash_hi, currhash_lo = sparse_combine(currhash_hi, currhash_lo, variable_in)

    local cycling_detected = false
    local posible_cycling = self.visited_basis_:find({ hi = currhash_hi, lo = currhash_lo }) ~= nil
    if posible_cycling then
        if self.iteration_count_ == self.previous_iteration_cycling_detected + 1 then
            -- Cycling detected on successive iterations suggests infinite cycling
            cycling_detected = true
        else
            self.previous_iteration_cycling_detected = self.iteration_count_
        end
    end
    if cycling_detected then
        local analysis_ = self.analysis_
        if algorithm == SimplexAlgorithm.kDual then
            analysis_.num_dual_cycling_detections = analysis_.num_dual_cycling_detections + 1
        else
            analysis_.num_primal_cycling_detections = analysis_.num_primal_cycling_detections + 1
        end
        self:addBadBasisChange(row_out, variable_out, variable_in, BadBasisChangeReason.kCycling, true)
        return true
    else
        -- Look to see whether this basis change is in the list of bad
        -- ones
        local bad_basis_change_ = self.bad_basis_change_
        for iX = 0, bad_basis_change_.n - 1 do
            local change = bad_basis_change_[iX]
            if change.variable_out == variable_out and change.variable_in == variable_in and
                change.row_out == row_out then
                change.taboo = true
                return true
            end
        end
    end

    return false
end

function HEkk:updateMatrix(variable_in, variable_out)
    self.ar_matrix_:update(variable_in, variable_out, self.lp_.a_matrix_)
end

function HEkk:computeInfeasibilitiesForReporting(algorithm, solve_phase)
    if solve_phase == nil then solve_phase = kSolvePhase2 end
    if algorithm == SimplexAlgorithm.kPrimal then
        -- Report the primal and dual infeasibilities
        self:computeSimplexInfeasible()
    else
        -- Report the primal infeasibilities
        self:computeSimplexPrimalInfeasible()
        if solve_phase == kSolvePhase1 then
            -- In phase 1, report the simplex LP dual infeasibilities
            self:computeSimplexLpDualInfeasible()
        else
            -- In phase 2, report the simplex dual infeasibilities
            self:computeSimplexDualInfeasible()
        end
    end
end

function HEkk:computeSimplexInfeasible()
    self:computeSimplexPrimalInfeasible()
    self:computeSimplexDualInfeasible()
end

function HEkk:computeSimplexPrimalInfeasible()
    -- Computes num/max/sum of primal infeasibilities according to the
    -- simplex bounds. This is used to determine optimality in dual
    -- phase 1 and dual phase 2, albeit using different bounds in
    -- workLower/Upper.
    local lp_, info_ = self.lp_, self.info_
    local scaled_primal_feasibility_tolerance = self.options_.primal_feasibility_tolerance
    local num_primal_infeasibility = 0
    local max_primal_infeasibility = 0
    local sum_primal_infeasibility = 0

    local nonbasicFlag_ = self.basis_.nonbasicFlag_
    local workValue_, workLower_, workUpper_ = info_.workValue_, info_.workLower_, info_.workUpper_
    for i = 0, lp_.num_col_ + lp_.num_row_ - 1 do
        if nonbasicFlag_[i] ~= 0 then
            -- Nonbasic column
            local value = workValue_[i]
            local lower = workLower_[i]
            local upper = workUpper_[i]
            -- @primal_infeasibility calculation
            local primal_infeasibility = 0
            if value < lower - scaled_primal_feasibility_tolerance then
                primal_infeasibility = lower - value
            elseif value > upper + scaled_primal_feasibility_tolerance then
                primal_infeasibility = value - upper
            end
            if primal_infeasibility > 0 then
                if primal_infeasibility > scaled_primal_feasibility_tolerance then
                    num_primal_infeasibility = num_primal_infeasibility + 1
                end
                max_primal_infeasibility = stdmax(primal_infeasibility, max_primal_infeasibility)
                sum_primal_infeasibility = sum_primal_infeasibility + primal_infeasibility
            end
        end
    end
    local baseValue_, baseLower_, baseUpper_ = info_.baseValue_, info_.baseLower_, info_.baseUpper_
    for i = 0, lp_.num_row_ - 1 do
        -- Basic variable
        local value = baseValue_[i]
        local lower = baseLower_[i]
        local upper = baseUpper_[i]
        -- @primal_infeasibility calculation
        local primal_infeasibility = 0
        if value < lower - scaled_primal_feasibility_tolerance then
            primal_infeasibility = lower - value
        elseif value > upper + scaled_primal_feasibility_tolerance then
            primal_infeasibility = value - upper
        end
        if primal_infeasibility > 0 then
            if primal_infeasibility > scaled_primal_feasibility_tolerance then
                num_primal_infeasibility = num_primal_infeasibility + 1
            end
            max_primal_infeasibility = stdmax(primal_infeasibility, max_primal_infeasibility)
            sum_primal_infeasibility = sum_primal_infeasibility + primal_infeasibility
        end
    end
    info_.num_primal_infeasibilities = num_primal_infeasibility
    info_.max_primal_infeasibility = max_primal_infeasibility
    info_.sum_primal_infeasibilities = sum_primal_infeasibility
end

function HEkk:computeSimplexDualInfeasible()
    -- Computes num/max/sum of dual infeasibilities in phase 1 and phase
    -- 2 according to nonbasicMove. The bounds are only used to identify
    -- free variables. Fixed variables are assumed to have
    -- nonbasicMove=0 so that no dual infeasibility is counted for them.
    local lp_, info_, basis_ = self.lp_, self.info_, self.basis_
    local scaled_dual_feasibility_tolerance = self.options_.dual_feasibility_tolerance
    local num_dual_infeasibility = 0
    local max_dual_infeasibility = 0
    local sum_dual_infeasibility = 0

    local nonbasicFlag_, nonbasicMove_ = basis_.nonbasicFlag_, basis_.nonbasicMove_
    local workDual_, workLower_, workUpper_ = info_.workDual_, info_.workLower_, info_.workUpper_
    for iCol = 0, lp_.num_col_ + lp_.num_row_ - 1 do
        if nonbasicFlag_[iCol] ~= 0 then
            -- Nonbasic column
            local dual = workDual_[iCol]
            local lower = workLower_[iCol]
            local upper = workUpper_[iCol]
            local dual_infeasibility = 0
            if highs_isInfinity(-lower) and highs_isInfinity(upper) then
                -- Free: any nonzero dual value is infeasible
                dual_infeasibility = abs(dual)
            else
                -- Not free: any dual infeasibility is given by the dual value
                -- signed by nonbasicMove
                dual_infeasibility = -nonbasicMove_[iCol] * dual
            end
            if dual_infeasibility > 0 then
                if dual_infeasibility >= scaled_dual_feasibility_tolerance then
                    num_dual_infeasibility = num_dual_infeasibility + 1
                end
                max_dual_infeasibility = stdmax(dual_infeasibility, max_dual_infeasibility)
                sum_dual_infeasibility = sum_dual_infeasibility + dual_infeasibility
            end
        end
    end
    info_.num_dual_infeasibilities = num_dual_infeasibility
    info_.max_dual_infeasibility = max_dual_infeasibility
    info_.sum_dual_infeasibilities = sum_dual_infeasibility
end

function HEkk:computeSimplexLpDualInfeasible()
    -- Compute num/max/sum of dual infeasibilities according to the
    -- bounds of the simplex LP. Assumes that boxed variables have
    -- primal variable at the bound corresponding to the sign of the
    -- dual so should only be used in dual phase 1 - where it's only
    -- used for reporting after rebuilds.
    local lp_, info_ = self.lp_, self.info_
    local scaled_dual_feasibility_tolerance = self.options_.dual_feasibility_tolerance
    local num_dual_infeasibility = 0
    local max_dual_infeasibility = 0
    local sum_dual_infeasibility = 0

    local nonbasicFlag_ = self.basis_.nonbasicFlag_
    local workDual_ = info_.workDual_
    for iCol = 0, lp_.num_col_ - 1 do
        local iVar = iCol
        if nonbasicFlag_[iVar] ~= 0 then
            -- Nonbasic column
            local dual = workDual_[iVar]
            local lower = lp_.col_lower_[iCol]
            local upper = lp_.col_upper_[iCol]
            local dual_infeasibility = 0
            if highs_isInfinity(upper) then
                if highs_isInfinity(-lower) then
                    -- Free: any nonzero dual value is infeasible
                    dual_infeasibility = abs(dual)
                else
                    -- Only lower bounded: a negative dual is infeasible
                    dual_infeasibility = -dual
                end
            else
                if highs_isInfinity(-lower) then
                    -- Only upper bounded: a positive dual is infeasible
                    dual_infeasibility = dual
                else
                    -- Boxed or fixed: any dual value is feasible
                    dual_infeasibility = 0
                end
            end
            if dual_infeasibility > 0 then
                if dual_infeasibility >= scaled_dual_feasibility_tolerance then
                    num_dual_infeasibility = num_dual_infeasibility + 1
                end
                max_dual_infeasibility = stdmax(dual_infeasibility, max_dual_infeasibility)
                sum_dual_infeasibility = sum_dual_infeasibility + dual_infeasibility
            end
        end
    end
    for iRow = 0, lp_.num_row_ - 1 do
        local iVar = lp_.num_col_ + iRow
        if nonbasicFlag_[iVar] ~= 0 then
            -- Nonbasic row
            local dual = -workDual_[iVar]
            local lower = lp_.row_lower_[iRow]
            local upper = lp_.row_upper_[iRow]
            local dual_infeasibility = 0
            if highs_isInfinity(upper) then
                if highs_isInfinity(-lower) then
                    -- Free: any nonzero dual value is infeasible
                    dual_infeasibility = abs(dual)
                else
                    -- Only lower bounded: a negative dual is infeasible
                    dual_infeasibility = -dual
                end
            else
                if highs_isInfinity(-lower) then
                    -- Only upper bounded: a positive dual is infeasible
                    dual_infeasibility = dual
                else
                    -- Boxed or fixed: any dual value is feasible
                    dual_infeasibility = 0
                end
            end
            if dual_infeasibility > 0 then
                if dual_infeasibility >= scaled_dual_feasibility_tolerance then
                    num_dual_infeasibility = num_dual_infeasibility + 1
                end
                max_dual_infeasibility = stdmax(dual_infeasibility, max_dual_infeasibility)
                sum_dual_infeasibility = sum_dual_infeasibility + dual_infeasibility
            end
        end
    end
    local analysis_ = self.analysis_
    analysis_.num_dual_phase_1_lp_dual_infeasibility = num_dual_infeasibility
    analysis_.max_dual_phase_1_lp_dual_infeasibility = max_dual_infeasibility
    analysis_.sum_dual_phase_1_lp_dual_infeasibility = sum_dual_infeasibility
end

function HEkk:invalidatePrimalMaxSumInfeasibilityRecord()
    self.info_.max_primal_infeasibility = kHighsIllegalInfeasibilityMeasure
    self.info_.sum_primal_infeasibilities = kHighsIllegalInfeasibilityMeasure
end

function HEkk:invalidatePrimalInfeasibilityRecord()
    self.info_.num_primal_infeasibilities = kHighsIllegalInfeasibilityCount
    self:invalidatePrimalMaxSumInfeasibilityRecord()
end

function HEkk:invalidateDualMaxSumInfeasibilityRecord()
    self.info_.max_dual_infeasibility = kHighsIllegalInfeasibilityMeasure
    self.info_.sum_dual_infeasibilities = kHighsIllegalInfeasibilityMeasure
end

function HEkk:invalidateDualInfeasibilityRecord()
    self.info_.num_dual_infeasibilities = kHighsIllegalInfeasibilityCount
    self:invalidateDualMaxSumInfeasibilityRecord()
end

function HEkk:bailout()
    local options_, callback_, timer_ = self.options_, self.callback_, self.timer_
    if self.solve_bailout_ then
        -- Bailout has already been decided: check that it's for one of these
        -- reasons
    elseif options_.time_limit < kHighsInf and timer_ and timer_:read() > options_.time_limit then
        self.solve_bailout_ = true
        self.model_status_ = HighsModelStatus.kTimeLimit
    elseif self.iteration_count_ >= options_.simplex_iteration_limit then
        self.solve_bailout_ = true
        self.model_status_ = HighsModelStatus.kIterationLimit
    elseif callback_ and callback_.user_callback and callback_.active[H.kCallbackSimplexInterrupt] then
        callback_:clearHighsCallbackOutput()
        callback_.data_out.simplex_iteration_count = self.iteration_count_
        if callback_:callbackAction(H.kCallbackSimplexInterrupt, "Simplex interrupt") then
            self.solve_bailout_ = true
            self.model_status_ = HighsModelStatus.kInterrupt
        end
    end
    -- Not in HiGHS: this is where the game gets the frame back, and where a cancelled solve stops
    if not self.solve_bailout_ and H.tick() then
        self.solve_bailout_ = true
        self.model_status_ = HighsModelStatus.kInterrupt
    end
    return self.solve_bailout_
end

function HEkk:returnFromEkkSolve(return_status)
    -- Restore any modified development or timing settings and analyse
    -- solver timing
    if self.debug_solve_report_ then self:debugReporting(1) end
    if self.time_report_ then self:timeReporting(1) end
    local simplex_stats_, analysis_ = self.simplex_stats_, self.analysis_
    simplex_stats_.valid = true
    -- Since HEkk::iteration_count_ includes iteration on presolved LP,
    -- simplex_stats_.iteration_count is initialised to -
    -- HEkk::iteration_count_
    simplex_stats_.iteration_count = simplex_stats_.iteration_count + self.iteration_count_
    --  simplex_stats_.num_invert is incremented internally
    simplex_stats_.last_invert_num_el = self.simplex_nla_.factor_.invert_num_el
    simplex_stats_.last_factored_basis_num_el = self.simplex_nla_.factor_.basis_matrix_num_el
    simplex_stats_.col_aq_density = analysis_.col_aq_density
    simplex_stats_.row_ep_density = analysis_.row_ep_density
    simplex_stats_.row_ap_density = analysis_.row_ap_density
    simplex_stats_.row_DSE_density = analysis_.row_DSE_density
    return return_status
end

function HEkk:returnFromSolve(return_status)
    -- Always called before returning from HEkkPrimal/Dual::solve()
    local info_ = self.info_
    -- Check that returnFromSolve has not already been called: it should
    -- be called exactly once per solve
    self.called_return_from_solve_ = true
    info_.valid_backtracking_basis_ = false

    -- Initialise the status of the primal and dual solutions
    self.return_primal_solution_status_ = kSolutionStatusNone
    self.return_dual_solution_status_ = kSolutionStatusNone
    -- Nothing more is known about the solve after an error return
    if return_status == HighsStatus.kError then return return_status end

    -- Determine a primal and dual solution, removing the effects of
    -- perturbations and shifts
    --
    -- Unless the solution is optimal, invalidate the infeasibility data
    local model_status_ = self.model_status_
    if model_status_ ~= HighsModelStatus.kOptimal then
        self:invalidatePrimalInfeasibilityRecord()
        self:invalidateDualInfeasibilityRecord()
    end
    -- The simplex algorithm used on exit should be set
    if model_status_ == HighsModelStatus.kOptimal then
        if info_.num_primal_infeasibilities ~= 0 then
            -- Optimal - but not to desired primal feasibility tolerance
            self.return_primal_solution_status_ = kSolutionStatusInfeasible
        else
            self.return_primal_solution_status_ = kSolutionStatusFeasible
        end
        if info_.num_dual_infeasibilities ~= 0 then
            -- Optimal - but not to desired dual feasibility tolerance
            self.return_dual_solution_status_ = kSolutionStatusInfeasible
        else
            self.return_dual_solution_status_ = kSolutionStatusFeasible
        end
    elseif model_status_ == HighsModelStatus.kInfeasible then
        -- Primal infeasibility has been identified in primal phase 1,
        -- or proved in dual phase 2. There should be no primal
        -- perturbations or shifts
        if self.exit_algorithm_ == SimplexAlgorithm.kPrimal then
            -- Reset the simplex costs and recompute duals after primal
            -- phase 1
            self:initialiseCost(SimplexAlgorithm.kDual, kSolvePhase2)
            self:computeDual()
        end
        self:computeSimplexInfeasible()
        -- Primal solution shouldn't be feasible
    elseif model_status_ == HighsModelStatus.kUnboundedOrInfeasible then
        -- Dual simplex has identified dual infeasibility in phase
        -- 1. There should be no dual perturbations
        -- Reset the simplex bounds and recompute primals
        self:initialiseBound(SimplexAlgorithm.kDual, kSolvePhase2)
        self:computePrimal()
        self:computeSimplexInfeasible()
        -- Dual solution shouldn't be feasible
    elseif model_status_ == HighsModelStatus.kUnbounded then
        -- Primal simplex has identified unboundedness in phase 2. There
        -- should be no primal or dual perturbations
        self:computeSimplexInfeasible()
        -- Primal solution should be feasible
    elseif model_status_ == HighsModelStatus.kObjectiveBound or model_status_ == HighsModelStatus.kObjectiveTarget or
        model_status_ == HighsModelStatus.kTimeLimit or model_status_ == HighsModelStatus.kIterationLimit or
        model_status_ == HighsModelStatus.kInterrupt or model_status_ == HighsModelStatus.kUnknown then
        -- Simplex has failed to conclude a model property. Either it
        -- has bailed out due to reaching the objective bound, target,
        -- time, iteration limit or user interrupt, or it has not been
        -- set (cycling is the only reason). Could happen anywhere.
        --
        -- Reset the simplex bounds and recompute primals
        self:initialiseBound(SimplexAlgorithm.kDual, kSolvePhase2)
        self:initialiseNonbasicValueAndMove()
        self:computePrimal()
        -- Reset the simplex costs and recompute duals
        self:initialiseCost(SimplexAlgorithm.kDual, kSolvePhase2)
        self:computeDual()
        self:computeSimplexInfeasible()
    else
        return HighsStatus.kError
    end
    self:zeroBasicDuals()
    if info_.num_primal_infeasibilities == 0 then
        self.return_primal_solution_status_ = kSolutionStatusFeasible
    else
        self.return_primal_solution_status_ = kSolutionStatusInfeasible
    end
    if info_.num_dual_infeasibilities == 0 then
        self.return_dual_solution_status_ = kSolutionStatusFeasible
    else
        self.return_dual_solution_status_ = kSolutionStatusInfeasible
    end
    self:computePrimalObjectiveValue()
    if self.options_.log_dev_level == 0 then
        local force = true
        self.analysis_:userInvertReport(force)
    end
    return return_status
end

-- double computeBasisCondition(const HighsLp& lp, const bool exact = false, const bool report = false) const
-- double computeBasisCondition() const: for the LP of the HEkk
function HEkk:computeBasisCondition(lp, exact, report)
    if lp == nil then lp = self.lp_ end
    local simplex_nla_ = self.simplex_nla_
    local solver_num_row = lp.num_row_
    local solver_num_col = lp.num_col_
    local row_ep = HVector.new()
    row_ep:setup(solver_num_row)
    local row_ep_index, row_ep_array = row_ep.index, row_ep.array

    local Astart = lp.a_matrix_.start_
    local Avalue = lp.a_matrix_.value_
    local exact_norm_Binv = 0
    if exact then
        -- Compute the exact norm of B^{-1}
        for r_n = 0, solver_num_row - 1 do
            row_ep:clear()
            row_ep_index[row_ep.count] = r_n
            row_ep_array[r_n] = 1.0
            row_ep.count = row_ep.count + 1
            row_ep.packFlag = false
            simplex_nla_:ftran(row_ep, 0.1)
            local c_norm = 0.0
            for iX = 0, row_ep.count - 1 do c_norm = c_norm + abs(row_ep_array[row_ep_index[iX]]) end
            exact_norm_Binv = stdmax(c_norm, exact_norm_Binv)
        end
    end
    -- Compute the Hager condition number estimate for the basis matrix
    local expected_density = 1
    local bs_cond_x = vecNew(solver_num_row, 0)
    local bs_cond_y = vecNew(solver_num_row, 0)
    local bs_cond_z = vecNew(solver_num_row, 0)
    local bs_cond_w = vecNew(solver_num_row, 0)
    -- x = ones(n,1)/n;
    -- y = A\x;
    local mu = 1.0 / solver_num_row
    local norm_Binv = 0
    for r_n = 0, solver_num_row - 1 do bs_cond_x[r_n] = mu end
    row_ep:clear()
    for r_n = 0, solver_num_row - 1 do
        local value = bs_cond_x[r_n]
        if value ~= 0 then
            row_ep_index[row_ep.count] = r_n
            row_ep_array[r_n] = value
            row_ep.count = row_ep.count + 1
        end
    end
    for ps_n = 1, 5 do
        row_ep.packFlag = false
        simplex_nla_:ftran(row_ep, expected_density)

        -- zeta = sign(y);
        for r_n = 0, solver_num_row - 1 do
            bs_cond_y[r_n] = row_ep_array[r_n]
            if bs_cond_y[r_n] > 0 then
                bs_cond_w[r_n] = 1.0
            elseif bs_cond_y[r_n] < 0 then
                bs_cond_w[r_n] = -1.0
            else
                bs_cond_w[r_n] = 0.0
            end
        end
        -- z=A'\zeta;
        row_ep:clear()
        for r_n = 0, solver_num_row - 1 do
            local value = bs_cond_w[r_n]
            if value ~= 0 then
                row_ep_index[row_ep.count] = r_n
                row_ep_array[r_n] = value
                row_ep.count = row_ep.count + 1
            end
        end
        row_ep.packFlag = false
        simplex_nla_:btran(row_ep, expected_density)
        local norm_z = 0.0
        local ztx = 0.0
        norm_Binv = 0.0
        local argmax_z = -1
        for r_n = 0, solver_num_row - 1 do
            bs_cond_z[r_n] = row_ep_array[r_n]
            local abs_z_v = abs(bs_cond_z[r_n])
            if abs_z_v > norm_z then
                norm_z = abs_z_v
                argmax_z = r_n
            end
            ztx = ztx + bs_cond_z[r_n] * bs_cond_x[r_n]
            norm_Binv = norm_Binv + abs(bs_cond_y[r_n])
        end
        if norm_z <= ztx then break end
        -- x = zeros(n,1);
        -- x(fd_i) = 1;
        for r_n = 0, solver_num_row - 1 do bs_cond_x[r_n] = 0.0 end
        row_ep:clear()
        row_ep.count = 1
        row_ep_index[0] = argmax_z
        row_ep_array[argmax_z] = 1.0
        bs_cond_x[argmax_z] = 1.0
    end
    local norm_B = 0.0
    local basicIndex_ = self.basis_.basicIndex_
    for r_n = 0, solver_num_row - 1 do
        local vr_n = basicIndex_[r_n]
        local c_norm = 0.0
        if vr_n < solver_num_col then
            for el_n = Astart[vr_n], Astart[vr_n + 1] - 1 do c_norm = c_norm + abs(Avalue[el_n]) end
        else
            c_norm = c_norm + 1.0
        end
        norm_B = stdmax(c_norm, norm_B)
    end
    local cond_B = norm_Binv * norm_B
    local exact_cond_B = exact_norm_Binv * norm_B
    if exact then return exact_cond_B end
    return cond_B
end

function HEkk:initialiseAnalysis()
    self.analysis_:setup(self.lp_name_, self.lp_, self.options_, self.iteration_count_)
end

function HEkk:rebuildReason(rebuild_reason)
    local rebuild_reason_string
    if rebuild_reason == H.kRebuildReasonCleanup then
        rebuild_reason_string = "Perturbation cleanup"
    elseif rebuild_reason == H.kRebuildReasonNo then
        rebuild_reason_string = "No reason"
    elseif rebuild_reason == H.kRebuildReasonUpdateLimitReached then
        rebuild_reason_string = "Update limit reached"
    elseif rebuild_reason == H.kRebuildReasonSyntheticClockSaysInvert then
        rebuild_reason_string = "Synthetic clock"
    elseif rebuild_reason == H.kRebuildReasonPossiblyOptimal then
        rebuild_reason_string = "Possibly optimal"
    elseif rebuild_reason == H.kRebuildReasonPossiblyPhase1Feasible then
        rebuild_reason_string = "Possibly phase 1 feasible"
    elseif rebuild_reason == H.kRebuildReasonPossiblyPrimalUnbounded then
        rebuild_reason_string = "Possibly primal unbounded"
    elseif rebuild_reason == H.kRebuildReasonPossiblyDualUnbounded then
        rebuild_reason_string = "Possibly dual unbounded"
    elseif rebuild_reason == H.kRebuildReasonPossiblySingularBasis then
        rebuild_reason_string = "Possibly singular basis"
    elseif rebuild_reason == H.kRebuildReasonPrimalInfeasibleInPrimalSimplex then
        rebuild_reason_string = "Primal infeasible in primal simplex"
    elseif rebuild_reason == H.kRebuildReasonChooseColumnFail then
        rebuild_reason_string = "Choose column failure"
    elseif rebuild_reason == H.kRebuildReasonExcessivePrimalValue then
        rebuild_reason_string = "Excessive primal value"
    else
        rebuild_reason_string = "Unidentified"
    end
    return rebuild_reason_string
end

function HEkk:putIterate()
    local iterate = self.simplex_nla_.simplex_iterate_
    self.simplex_nla_:putInvert()
    iterate.basis_:assign(self.basis_)
    if self.status_.has_dual_steepest_edge_weights then
        -- Copy the dual edge weights
        vecSet(iterate.dual_edge_weight_, self.dual_edge_weight_)
    else
        -- Clear to indicate no weights
        vecClear(iterate.dual_edge_weight_)
    end
end

function HEkk:getIterate()
    local iterate = self.simplex_nla_.simplex_iterate_
    if not iterate.valid_ then return HighsStatus.kError end
    self.simplex_nla_:getInvert()
    self.basis_:assign(iterate.basis_)
    if iterate.dual_edge_weight_.n ~= 0 then
        vecSet(self.dual_edge_weight_, iterate.dual_edge_weight_)
    else
        self.status_.has_dual_steepest_edge_weights = false
    end
    self.status_.has_invert = true
    return HighsStatus.kOk
end

function HEkk:factorSolveError()
    -- Cheap assessment of factor accuracy.
    --
    -- Forms a random solution with at most 50 nonzeros, solves for
    -- the corresponding RHS, and then checks the 50 solution values.
    local lp_ = self.lp_
    local num_col = lp_.num_col_
    local num_row = lp_.num_row_
    local a_matrix = lp_.a_matrix_
    local basic_index = self.basis_.basicIndex_
    local ar_matrix = self.ar_matrix_
    local btran_rhs = scratchHVector(self, "btran_rhs", num_row)
    local ftran_rhs = scratchHVector(self, "ftran_rhs", num_row)

    -- Solve for a random solution
    local random = H.HighsRandom.new(1)

    ftran_rhs:clear()
    local ideal_solution_num_nz = 50
    local solution_num_nz = min(ideal_solution_num_nz, floor((num_row + 1) / 2))
    local solution_value = vec()
    local solution_index = vec()
    local solution_nonzero = scratchVecNew(self, "solution_nonzero", num_row, 0)
    while true do
        local iRow = random:integer(num_row)
        if solution_nonzero[iRow] == 0 then
            local value = random:fraction()
            vecPush(solution_value, value)
            vecPush(solution_index, iRow)
            solution_nonzero[iRow] = 1
            local iCol = basic_index[iRow]
            a_matrix:collectAj(ftran_rhs, iCol, value)
            if solution_value.n == solution_num_nz then break end
        end
    end

    btran_rhs:clear()
    local btran_solution = scratchVecNew(self, "btran_solution", num_row, 0)
    for iX = 0, solution_value.n - 1 do btran_solution[solution_index[iX]] = solution_value[iX] end
    local btran_scattered_rhs = scratchVecNew(self, "btran_scattered_rhs", num_col + num_row, 0)
    local nonbasicFlag_ = self.basis_.nonbasicFlag_
    for iX = 0, solution_value.n - 1 do
        local iRow = solution_index[iX]
        for iEl = ar_matrix.p_end_[iRow], ar_matrix.start_[iRow + 1] - 1 do
            local iCol = ar_matrix.index_[iEl]
            btran_scattered_rhs[iCol] = btran_scattered_rhs[iCol] + ar_matrix.value_[iEl] * solution_value[iX]
        end
        local iCol = num_col + iRow
        if nonbasicFlag_[iCol] == 0 then btran_scattered_rhs[iCol] = solution_value[iX] end
    end
    for iRow = 0, num_row - 1 do
        local iCol = basic_index[iRow]
        if btran_scattered_rhs[iCol] ~= 0 then
            btran_rhs.array[iRow] = btran_scattered_rhs[iCol]
            btran_rhs.index[btran_rhs.count] = iRow
            btran_rhs.count = btran_rhs.count + 1
        end
    end

    local expected_density = solution_num_nz * self.info_.col_aq_density
    self:ftran(ftran_rhs, expected_density)
    self:btran(btran_rhs, expected_density)

    local ftran_solution_error = 0
    for iX = 0, solution_value.n - 1 do
        ftran_solution_error = stdmax(abs(ftran_rhs.array[solution_index[iX]] - solution_value[iX]),
            ftran_solution_error)
    end
    local btran_solution_error = 0
    for iX = 0, solution_value.n - 1 do
        btran_solution_error = stdmax(abs(btran_rhs.array[solution_index[iX]] - solution_value[iX]),
            btran_solution_error)
    end
    local solution_error = stdmax(ftran_solution_error, btran_solution_error)
    return solution_error
end

-- bad_basis_change_.erase(std::remove_if(...)): the records for which `remove` is true are taken out
local function removeBadBasisChangeIf(bad_basis_change_, remove)
    local kept = 0
    local count = bad_basis_change_.n
    for iX = 0, count - 1 do
        local record = bad_basis_change_[iX]
        if not remove(record) then
            bad_basis_change_[kept] = record
            kept = kept + 1
        end
    end
    for iX = kept, count - 1 do bad_basis_change_[iX] = nil end
    bad_basis_change_.n = kept
end

function HEkk:clearBadBasisChange(reason)
    if reason == nil then reason = BadBasisChangeReason.kAll end
    local bad_basis_change_ = self.bad_basis_change_
    if reason == BadBasisChangeReason.kAll then
        for iX = 0, bad_basis_change_.n - 1 do bad_basis_change_[iX] = nil end
        bad_basis_change_.n = 0
    else
        removeBadBasisChangeIf(bad_basis_change_, function(record) return record.reason == reason end)
    end
end

function HEkk:updateBadBasisChange(col_aq, theta_primal)
    local bad_basis_change_ = self.bad_basis_change_
    if bad_basis_change_.n ~= 0 then
        local col_aq_array = col_aq.array
        local primal_feasibility_tolerance = self.options_.primal_feasibility_tolerance
        removeBadBasisChangeIf(bad_basis_change_, function(record)
            return abs(col_aq_array[record.row_out] * theta_primal) >= primal_feasibility_tolerance
        end)
    end
end

function HEkk:addBadBasisChange(row_out, variable_out, variable_in, reason, taboo)
    if taboo == nil then taboo = false end
    local bad_basis_change_ = self.bad_basis_change_
    -- Check that this is not already on the list
    local num_bad_basis_change = bad_basis_change_.n
    local bad_basis_change_num = -1
    for Ix = 0, num_bad_basis_change - 1 do
        local record = bad_basis_change_[Ix]
        if record.row_out == row_out and record.variable_out == variable_out and
            record.variable_in == variable_in and record.reason == reason then
            bad_basis_change_num = Ix
            break
        end
    end
    if bad_basis_change_num < 0 then
        -- Not on the list so create record
        local record = H.HighsSimplexBadBasisChangeRecord.new()
        record.taboo = taboo
        record.row_out = row_out
        record.variable_out = variable_out
        record.variable_in = variable_in
        record.reason = reason
        vecPush(bad_basis_change_, record)
        bad_basis_change_num = bad_basis_change_.n - 1
    else
        -- On the list so just update whether it is taboo
        bad_basis_change_[bad_basis_change_num].taboo = taboo
    end
    return bad_basis_change_num
end

function HEkk:clearBadBasisChangeTabooFlag()
    local bad_basis_change_ = self.bad_basis_change_
    for iX = 0, bad_basis_change_.n - 1 do bad_basis_change_[iX].taboo = false end
end

function HEkk:tabooBadBasisChange()
    local bad_basis_change_ = self.bad_basis_change_
    for iX = 0, bad_basis_change_.n - 1 do
        if bad_basis_change_[iX].taboo then return true end
    end
    return false
end

function HEkk:applyTabooRowOut(values, overwrite_with)
    local bad_basis_change_ = self.bad_basis_change_
    for iX = 0, bad_basis_change_.n - 1 do
        local change = bad_basis_change_[iX]
        if change.taboo then
            local iRow = change.row_out
            change.save_value = values[iRow]
            values[iRow] = overwrite_with
        end
    end
end

function HEkk:unapplyTabooRowOut(values)
    -- Unapply taboo rows in opposite order in case the row appears
    -- twice in the list. This way the first saved value for the row is
    -- what remains, not overwrite_with
    local bad_basis_change_ = self.bad_basis_change_
    for iX = bad_basis_change_.n - 1, 0, -1 do
        if bad_basis_change_[iX].taboo then values[bad_basis_change_[iX].row_out] = bad_basis_change_[iX].save_value end
    end
end

function HEkk:applyTabooVariableIn(values, overwrite_with)
    local bad_basis_change_ = self.bad_basis_change_
    for iX = 0, bad_basis_change_.n - 1 do
        local change = bad_basis_change_[iX]
        if change.taboo then
            local iCol = change.variable_in
            change.save_value = values[iCol]
            values[iCol] = overwrite_with
        end
    end
end

function HEkk:unapplyTabooVariableIn(values)
    -- Unapply taboo variables in opposite order in case the row appears
    -- twice in the list. This way the first saved value for the
    -- variable is what remains, not overwrite_with
    local bad_basis_change_ = self.bad_basis_change_
    for iX = bad_basis_change_.n - 1, 0, -1 do
        if bad_basis_change_[iX].taboo then
            values[bad_basis_change_[iX].variable_in] = bad_basis_change_[iX].save_value
        end
    end
end

function HEkk:logicalBasis()
    local basicIndex_ = self.basis_.basicIndex_
    local num_col = self.lp_.num_col_
    for iRow = 0, self.lp_.num_row_ - 1 do
        if basicIndex_[iRow] < num_col then return false end
    end
    return true
end

-- bool proofOfPrimalInfeasibility(): to be called from outside HEkk when row_ep is not known
-- bool proofOfPrimalInfeasibility(HVector& row_ep, const HighsInt move_out, const HighsInt row_out):
-- to be called from inside HEkkDual
function HEkk:proofOfPrimalInfeasibility(row_ep, move_out, row_out)
    local lp = self.lp_
    if row_ep == nil then
        move_out = self.dual_ray_record_.sign
        row_out = self.dual_ray_record_.index
        -- Compute the basis inverse row
        row_ep = HVector.new()
        row_ep:setup(lp.num_row_)
        self:unitBtran(row_out, row_ep)
    end
    local options_ = self.options_

    local debug_product_report = H.kDebugReportOff

    local use_row_wise_matrix = self.status_.has_ar_matrix
    -- (the iterative refinement of row_ep is switched off in the source)

    -- Refine row_ep by removing relatively small values
    -- Determine the maximum absolute value in row_ep
    local proof_lower = HighsCDouble.new(0.0)
    local row_ep_index, row_ep_array = row_ep.index, row_ep.array
    for iX = 0, row_ep.count - 1 do
        local iRow = row_ep_index[iX]
        -- Give row_ep the sign of the leaving row - as is done in
        -- getDualRayInterface.
        local row_ep_value = row_ep_array[iRow]
        if abs(row_ep_value * self:getMaxAbsRowValue(iRow)) <= options_.small_matrix_value then
            row_ep_array[iRow] = 0.0
        else
            row_ep_array[iRow] = row_ep_array[iRow] * move_out

            -- make sure infinite sides are not used
            local rowBound
            local use = true
            if row_ep_array[iRow] > 0 then
                rowBound = lp.row_lower_[iRow]
                if highs_isInfinity(-rowBound) then
                    -- row lower bound is infinite
                    row_ep_array[iRow] = 0.0
                    use = false
                end
            else
                rowBound = lp.row_upper_[iRow]
                if highs_isInfinity(rowBound) then
                    -- row upper bound is infinite
                    row_ep_array[iRow] = 0.0
                    use = false
                end
            end
            -- add up lower bound of proof constraint
            if use then proof_lower:add(row_ep_array[iRow] * rowBound) end
        end
    end
    -- Form the proof constraint coefficients
    local proof_value = self.proof_value_
    local proof_index = self.proof_index_
    vecClear(proof_value)
    vecClear(proof_index)
    if use_row_wise_matrix then
        self.ar_matrix_:productTransposeQuad(proof_value, proof_index, row_ep, debug_product_report)
    else
        lp.a_matrix_:productTransposeQuad(proof_value, proof_index, row_ep, debug_product_report)
    end

    local proof_num_nz = proof_index.n
    local implied_upper = HighsCDouble.new(0.0)
    local sumInf = HighsCDouble.new(0.0)
    for i = 0, proof_num_nz - 1 do
        local iCol = proof_index[i]
        local value = proof_value[i]
        if value > 0 then
            if highs_isInfinity(lp.col_upper_[iCol]) then
                sumInf:add(value)
                if sumInf:gt(options_.small_matrix_value) then break end
            else
                implied_upper:add(value * lp.col_upper_[iCol])
            end
        else
            if highs_isInfinity(-lp.col_lower_[iCol]) then
                sumInf:add(-value)
                if sumInf:gt(options_.small_matrix_value) then break end
            else
                implied_upper:add(value * lp.col_lower_[iCol])
            end
        end
    end
    local infinite_implied_upper = sumInf:gt(options_.small_matrix_value)
    local gap = (proof_lower - implied_upper):double()
    local gap_ok = gap > options_.primal_feasibility_tolerance
    local proof_of_primal_infeasibility = not infinite_implied_upper and gap_ok
    return proof_of_primal_infeasibility
end

function HEkk:getValueScale(count, value)
    if count <= 0 then return 1 end
    local max_abs_value = 0
    for iX = 0, count - 1 do max_abs_value = stdmax(abs(value[iX]), max_abs_value) end
    return H.nearestPowerOfTwoScale(max_abs_value)
end

function HEkk:getMaxAbsRowValue(row)
    if not self.status_.has_ar_matrix then self:initialisePartitionedRowwiseMatrix() end

    local ar_matrix_ = self.ar_matrix_
    local val = -1.0
    local value_ = ar_matrix_.value_
    for i = ar_matrix_.start_[row], ar_matrix_.start_[row + 1] - 1 do val = stdmax(val, abs(value_[i])) end

    return val
end

function HEkk:unitBtranIterativeRefinement(row_out, row_ep)
    -- Perform an iteration of refinement
    local lp = self.lp_
    local residual = HVector.new()
    local expected_density = 1
    residual:setup(lp.num_row_)
    local residual_norm = self:unitBtranResidual(row_out, row_ep, residual)
    if residual_norm == 0 then return end
    -- Normalise using nearest power of 2 to ||correction_rhs|| so kHighsTiny
    -- isn't used adversely
    local residual_scale = H.nearestPowerOfTwoScale(residual_norm)
    local residual_array, residual_index = residual.array, residual.index
    for iEl = 0, residual.count - 1 do
        residual_array[residual_index[iEl]] = residual_array[residual_index[iEl]] * residual_scale
    end
    self:btran(residual, expected_density)
    row_ep.count = 0
    local row_ep_array, row_ep_index = row_ep.array, row_ep.index
    -- Adding two (possibly sparse) vectors, so have to loop over all rows
    for iRow = 0, lp.num_row_ - 1 do
        if residual_array[iRow] ~= 0 then
            local correction_value = residual_array[iRow] / residual_scale
            row_ep_array[iRow] = row_ep_array[iRow] - correction_value
        end
        if abs(row_ep_array[iRow]) < kHighsTiny then
            row_ep_array[iRow] = 0
        else
            row_ep_index[row_ep.count] = iRow
            row_ep.count = row_ep.count + 1
        end
    end
end

-- void unitBtranResidual(row_out, row_ep, HVector& residual, double& residual_norm): the norm is returned
function HEkk:unitBtranResidual(row_out, row_ep, residual)
    local lp = self.lp_
    local num_row, num_col = lp.num_row_, lp.num_col_
    local basicIndex_ = self.basis_.basicIndex_
    local a_start, a_index, a_value = lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_
    local row_ep_array = row_ep.array
    local quad_residual = {}
    for iRow = 0, num_row - 1 do
        local iVar = basicIndex_[iRow]
        local value = HighsCDouble.new((iRow == row_out) and -1.0 or 0.0)
        if iVar < num_col then
            for iEl = a_start[iVar], a_start[iVar + 1] - 1 do value:add(a_value[iEl] * row_ep_array[a_index[iEl]]) end
        else
            value:add(row_ep_array[iVar - num_col])
        end
        quad_residual[iRow] = value
    end
    residual:clear()
    residual.packFlag = false
    local residual_norm = 0
    local residual_array, residual_index = residual.array, residual.index
    for iRow = 0, num_row - 1 do
        local value = quad_residual[iRow]:double()
        if value ~= 0 then
            residual_array[iRow] = value
            residual_index[residual.count] = iRow
            residual.count = residual.count + 1
        end
        residual_norm = stdmax(abs(residual_array[iRow]), residual_norm)
    end
    return residual_norm
end
