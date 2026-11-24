-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/SimplexStruct.h, HiGHS 1.16.0. MIT licence.
--
-- Structs for HiGHS simplex solvers. Each is a class table in H with new():
-- H.SimplexBasis.new(). The fields have HiGHS's names and defaults; a field
-- the C++ leaves uninitialised starts at 0, false or an empty vector. The
-- methods that the header only declares are defined, as in HiGHS, by the file
-- that holds their C++ definition:
--
--   SimplexBasis: clear, setup          simplex/HSimplex
--   HighsRayRecord: all three           simplex/HEkk
--
-- What the port adds:
--
--   * SimplexBasis.hash is a uint64_t in C++. Here it is a table { hi = , lo = }
--     of the two halves (see util/HighsHash.lua), used only by simplex/HEkk.
--   * basis:copy() is the copy constructor (a new, deep copy) and
--     basis:assign(other) the copy assignment. The assignment copies into the
--     vectors that the basis has: the factor and the simplex solvers hold
--     basicIndex_, nonbasicFlag_ and nonbasicMove_ where the C++ holds pointers
--     to their data, so these three tables are never replaced.
local H = LibILP.highs

local vec = H.vec

local function struct(name, init)
    local class = {}
    class.__index = class
    H[name] = class
    function class.new()
        local self = setmetatable({}, class)
        init(self)
        return self
    end
    return class
end

local function vecSet(to, from)
    local n = from.n
    for i = 0, n - 1 do to[i] = from[i] end
    to.n = n
    return to
end

local SimplexBasis = struct("SimplexBasis", function(self)
    -- The basis for the simplex method consists of basicIndex,
    -- nonbasicFlag and nonbasicMove. If HighsSimplexStatus has_basis
    -- is true then it is assumed that basicIndex_ and nonbasicFlag_ are
    -- self-consistent and correspond to the dimensions of an associated
    -- HighsLp, but the basis matrix B is not necessarily nonsingular.
    self.basicIndex_ = vec()
    self.nonbasicFlag_ = vec()
    self.nonbasicMove_ = vec()
    self.hash = { hi = 0, lo = 0 }
    self.debug_id = -1
    self.debug_update_count = -1
    self.debug_origin_name = ""
end)

-- SimplexBasis& operator=(const SimplexBasis&)
function SimplexBasis:assign(basis)
    vecSet(self.basicIndex_, basis.basicIndex_)
    vecSet(self.nonbasicFlag_, basis.nonbasicFlag_)
    vecSet(self.nonbasicMove_, basis.nonbasicMove_)
    self.hash.hi = basis.hash.hi
    self.hash.lo = basis.hash.lo
    self.debug_id = basis.debug_id
    self.debug_update_count = basis.debug_update_count
    self.debug_origin_name = basis.debug_origin_name
    return self
end

-- SimplexBasis(const SimplexBasis&)
function SimplexBasis:copy() return SimplexBasis.new():assign(self) end

struct("HighsSimplexStatus", function(self)
    -- Status of LP solved by the simplex method and its data
    self.initialised_for_new_lp = false
    self.is_dualized = false
    self.is_permuted = false
    self.initialised_for_solve = false
    self.has_basis = false -- The simplex LP has a valid simplex basis
    self.has_ar_matrix = false -- HEkk has the row-wise matrix
    self.has_nla = false -- SimplexNla is set up
    self.has_dual_steepest_edge_weights = false -- The DSE weights are known
    self.has_invert = false -- The representation of B^{-1} corresponds to the current basis
    self.has_fresh_invert = false -- The representation of B^{-1} corresponds to the current basis and is fresh
    self.has_fresh_rebuild = false -- The data are fresh from rebuild
    self.has_dual_objective_value = false -- The dual objective function value is known
    self.has_primal_objective_value = false -- The dual objective function value is known
end)

struct("HighsSimplexInfo", function(self)
    -- Simplex information regarding primal solution, dual solution and
    -- objective for this Highs Model Object. This is information which
    -- should be retained from one run to the next in order to provide
    -- hot starts.
    --
    -- Part of working model which are assigned and populated as much as
    -- possible when a model is being defined

    -- workCost: Originally just costs from the model but, in solve(), may
    -- be perturbed or set to alternative values in Phase I??
    --
    -- workDual: Values of the dual variables corresponding to
    -- workCost. Latter not known until solve() is called since B^{-1}
    -- is required to compute them.
    --
    -- workShift: Values added to workCost in order that workDual
    -- remains feasible, thereby remaining dual feasible in phase 2
    self.workCost_ = vec()
    self.workDual_ = vec()
    self.workShift_ = vec()

    -- workLower/workUpper: Originally just lower (upper) bounds from
    -- the model but, in solve(), may be perturbed or set to
    -- alternative values in Phase I??
    --
    -- workRange: Distance between lower and upper bounds
    --
    -- workValue: Values of the nonbasic variables corresponding to
    -- workLower/workUpper and the basis. Always known.
    self.workLower_ = vec()
    self.workUpper_ = vec()
    self.workRange_ = vec()
    self.workValue_ = vec()
    self.workLowerShift_ = vec()
    self.workUpperShift_ = vec()

    -- baseLower/baseUpper/baseValue: Lower and upper bounds on the
    -- basic variables and their values. Latter not known until solve()
    -- is called since B^{-1} is required to compute them.
    self.baseLower_ = vec()
    self.baseUpper_ = vec()
    self.baseValue_ = vec()

    -- Vectors of random reals for column cost perturbation, a random
    -- permutation of all indices for CHUZR and a random permutation of
    -- column indices for permuting the columns
    self.numTotRandomValue_ = vec()
    self.numTotPermutation_ = vec()
    self.numColPermutation_ = vec()

    self.devex_index_ = vec()

    -- Records of the row chosen by dual simplex or column chosen by
    -- primal simplex, plus the pivot values - since last revinversion
    self.index_chosen_ = vec()
    self.pivot_ = vec()

    -- Data for backtracking in the event of a singular basis
    self.phase1_backtracking_test_done = false
    self.phase2_backtracking_test_done = false
    self.backtracking_ = false
    self.valid_backtracking_basis_ = false
    self.backtracking_basis_ = SimplexBasis.new()
    -- (HighsInt in C++, set from and compared as booleans: booleans here)
    self.backtracking_basis_costs_shifted_ = false
    self.backtracking_basis_costs_perturbed_ = false
    self.backtracking_basis_bounds_shifted_ = false
    self.backtracking_basis_bounds_perturbed_ = false
    self.backtracking_basis_workShift_ = vec()
    self.backtracking_basis_workLowerShift_ = vec()
    self.backtracking_basis_workUpperShift_ = vec()
    self.backtracking_basis_edge_weight_ = vec()

    -- Options from HighsOptions for the simplex solver
    self.simplex_strategy = 0
    self.dual_edge_weight_strategy = 0
    self.primal_edge_weight_strategy = 0
    self.price_strategy = 0

    self.dual_simplex_cost_perturbation_multiplier = 0
    self.primal_simplex_phase1_cost_perturbation_multiplier = 1
    self.primal_simplex_bound_perturbation_multiplier = 0
    self.factor_pivot_threshold = 0
    self.update_limit = 0

    -- Simplex control parameters from HSA
    self.control_iteration_count0 = 0
    self.col_aq_density = 0
    self.row_ep_density = 0
    self.row_ap_density = 0
    self.row_DSE_density = 0
    self.col_steepest_edge_density = 0
    self.col_basic_feasibility_change_density = 0
    self.row_basic_feasibility_change_density = 0
    self.col_BFRT_density = 0
    self.primal_col_density = 0
    self.dual_col_density = 0
    -- For control of switch from DSE to Devex in dual simplex
    self.allow_dual_steepest_edge_to_devex_switch = false
    self.dual_steepest_edge_weight_log_error_threshold = 0
    self.costly_DSE_frequency = 0
    self.num_costly_DSE_iteration = 0
    self.costly_DSE_measure = 0

    self.average_log_low_DSE_weight_error = 0
    self.average_log_high_DSE_weight_error = 0
    -- Needed globally??

    -- Internal options - can't be changed externally
    self.run_quiet = false
    self.store_squared_primal_infeasibility = false

    -- Options for reporting timing
    self.report_simplex_inner_clock = false
    self.report_simplex_outer_clock = false
    self.report_simplex_phases_clock = false
    self.report_HFactor_clock = false
    -- Option for analysing the LP simplex iterations, INVERT time and rebuild
    -- time
    self.analyse_lp = false
    self.analyse_iterations = false
    self.analyse_invert_form = false

    -- Simplex runtime information
    self.allow_cost_shifting = true
    self.allow_cost_perturbation = true
    self.allow_bound_perturbation = true
    self.costs_shifted = false
    self.costs_perturbed = false
    self.bounds_shifted = false
    self.bounds_perturbed = false

    self.num_primal_infeasibilities = -1
    self.max_primal_infeasibility = 0
    self.sum_primal_infeasibilities = 0
    self.num_dual_infeasibilities = -1
    self.max_dual_infeasibility = 0
    self.sum_dual_infeasibilities = 0

    -- Records of cumulative iteration counts - updated at the end of a phase
    self.dual_phase1_iteration_count = 0
    self.dual_phase2_iteration_count = 0
    self.primal_phase1_iteration_count = 0
    self.primal_phase2_iteration_count = 0
    self.primal_bound_swap = 0

    -- Starting values for use in reportSimplexPhaseIterations
    self.iteration_count0 = 0
    self.dual_phase1_iteration_count0 = 0
    self.dual_phase2_iteration_count0 = 0
    self.primal_phase1_iteration_count0 = 0
    self.primal_phase2_iteration_count0 = 0
    self.primal_bound_swap0 = 0

    self.min_concurrency = 1
    self.num_concurrency = 1
    self.max_concurrency = H.kSimplexConcurrencyLimit

    -- Info on PAMI iterations
    self.multi_iteration = 0

    -- Number of UPDATE operations performed - should be zeroed when INVERT is
    -- performed
    self.update_count = 0
    -- Value of dual objective - only set when computed from scratch in dual
    -- rebuild()
    self.dual_objective_value = 0
    -- Value of primal objective - only set when computed from scratch in primal
    -- rebuild()
    self.primal_objective_value = 0

    -- Value of dual objective that is updated in dual simplex solver
    self.updated_dual_objective_value = 0
    -- Value of primal objective that is updated in primal simplex solver
    self.updated_primal_objective_value = 0
    -- Number of logical variables in the basis
    self.num_basic_logicals = 0
end)

struct("HighsSimplexBadBasisChangeRecord", function(self)
    self.taboo = false
    self.row_out = 0
    self.variable_out = 0
    self.variable_in = 0
    self.reason = 0
    self.save_value = 0.0
end)

struct("HighsRayRecord", function(self)
    self.index = 0
    self.sign = 0
    self.value = vec()
end)
