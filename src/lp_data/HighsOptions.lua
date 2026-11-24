-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsOptions.cpp and HighsOptions.h, HiGHS 1.16.0. MIT licence.
--
-- Also holds loadOptionsFromFile and HighsLoadOptionsStatus of highs/io/LoadOptions.{h,cpp},
-- which no other file of the port has a place for.
--
-- Calling conventions of this file:
--
--   An option's value is a field of the HighsOptions table (options.presolve), as in HiGHS. An
--   option record points to it: where the C++ record holds `bool* value` (and so on), the Lua record
--   holds the table the value is in (`owner`) and the name of the field (`value`); record:get() is
--   `*option.value`, record:assignvalue(x) writes it. So a record follows its options when the
--   options are copied with options:copy(), and also when a test copies the table field by field.
--
--   options:copy()                 HighsOptions(const HighsOptions&)
--   options:assign(other)          operator=
--
--   status, index = getOptionIndex(report_log_options, name, option_records)
--
--   setLocalOptionValue: one function for the overloads, told apart by the arguments:
--     setLocalOptionValue(report_log_options, name, option_records, value)
--         value a boolean; or a number: a whole number or an infinity is the HighsInt overload
--         (which, as in HiGHS, sets a double option too), any other number the double one
--     setLocalOptionValue(report_log_options, name, log_options, option_records, value)
--         value a string
--     setLocalOptionValue(option, value)                         OptionRecordBool& option
--     setLocalOptionValue(report_log_options, option, value)     OptionRecordInt&, Double&, String&
--
--   checkOption(report_log_options, option) and checkOptionValue(report_log_options, option, value)
--   take the record of any type they have an overload for.
--
--   getLocalOptionValues(report_log_options, name, option_records [, type]) returns, by the type of
--   the option,
--     bool:      status, current_value, default_value
--     HighsInt:  status, current_value, min_value, max_value, default_value
--     double:    status, current_value, min_value, max_value, default_value
--     string:    status, current_value, default_value
--   `type` (a HighsOptionType) names the overload the C++ caller would have chosen by the type of
--   its pointers: if the option is of another type, the status is kIllegalValue, as in HiGHS.
--   status, type = getLocalOptionType(report_log_options, name, option_records)
--   ok, bool_value = boolFromString(value)
--   value = possibleLowerCaseOptionValue(name, value)      (std::string& value is returned)
--
--   writeOptionsToFile(file, ...), reportOptions(file, ...), reportOption(file, ...): `file` is a
--   FILE* as io/HighsIO.lua describes it. reportOption takes the record of any type.
--
--   loadOptionsFromFile(report_log_options, options, filename) reads the file through
--   H.readFile(filename).
--
-- This file does not need io/HighsIO to be loaded before it: what it uses of it (HighsLogOptions,
-- HighsFileType, the string helpers) is read from H when called.
--
-- Read from other packages when an options object is made, with HiGHS's value as the fallback if
-- their file is not loaded: the constants of simplex/SimplexConst.h (package 4) and
-- util/HFactorConst.h (package 3) that are bounds and defaults of options. Read when called:
-- H.HighsExternalApi.isAvailable(H.HighsExtras.hipo) (the "hipo" solver is only a legal value where
-- HiPO is there; without H.HighsExternalApi it is not).
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsOptionType = H.HighsOptionType
local kHighsInf = H.kHighsInf
local kHighsOffString, kHighsChooseString, kHighsOnString = H.kHighsOffString, H.kHighsChooseString, H.kHighsOnString
local vec, vecPush = H.vec, H.vecPush
local setmetatable, type, tonumber, math_floor = setmetatable, type, tonumber, math.floor
local string_format, string_lower, string_sub, string_find = string.format, string.lower, string.sub, string.find

H.OptionStatus = { kOk = 0, kUnknownOption = 1, kIllegalValue = 2 }
local OptionStatus = H.OptionStatus

H.kAdvancedInDocumentation = false
local kAdvancedInDocumentation = H.kAdvancedInDocumentation

local OptionRecord = {}
OptionRecord.__index = OptionRecord
H.OptionRecord = OptionRecord

function OptionRecord.new(Xtype, Xname, Xdescription, Xadvanced)
    return setmetatable({ type = Xtype, name = Xname, description = Xdescription, advanced = Xadvanced }, OptionRecord)
end

-- `*option.value`
function OptionRecord:get() return self.owner[self.value] end

function OptionRecord:assignvalue(Xvalue) self.owner[self.value] = Xvalue end

-- The four record classes: Xvalue_pointer is the pair (Xowner, Xfield)
local function recordClass(name)
    local class = setmetatable({}, { __index = OptionRecord })
    class.__index = class
    H[name] = class
    return class
end

local OptionRecordBool = recordClass("OptionRecordBool")

function OptionRecordBool.new(Xname, Xdescription, Xadvanced, Xowner, Xfield, Xdefault_value)
    local self = setmetatable(OptionRecord.new(HighsOptionType.kBool, Xname, Xdescription, Xadvanced), OptionRecordBool)
    self.owner = Xowner
    self.value = Xfield
    self.default_value = Xdefault_value
    self.owner[self.value] = self.default_value
    return self
end

local OptionRecordInt = recordClass("OptionRecordInt")

function OptionRecordInt.new(Xname, Xdescription, Xadvanced, Xowner, Xfield, Xlower_bound, Xdefault_value,
                             Xupper_bound)
    local self = setmetatable(OptionRecord.new(HighsOptionType.kInt, Xname, Xdescription, Xadvanced), OptionRecordInt)
    self.owner = Xowner
    self.value = Xfield
    self.lower_bound = Xlower_bound
    self.default_value = Xdefault_value
    self.upper_bound = Xupper_bound
    self.owner[self.value] = self.default_value
    return self
end

local OptionRecordDouble = recordClass("OptionRecordDouble")

function OptionRecordDouble.new(Xname, Xdescription, Xadvanced, Xowner, Xfield, Xlower_bound, Xdefault_value,
                                Xupper_bound)
    local self = setmetatable(OptionRecord.new(HighsOptionType.kDouble, Xname, Xdescription, Xadvanced),
        OptionRecordDouble)
    self.owner = Xowner
    self.value = Xfield
    self.lower_bound = Xlower_bound
    self.default_value = Xdefault_value
    self.upper_bound = Xupper_bound
    self.owner[self.value] = self.default_value
    return self
end

local OptionRecordString = recordClass("OptionRecordString")

function OptionRecordString.new(Xname, Xdescription, Xadvanced, Xowner, Xfield, Xdefault_value)
    local self = setmetatable(OptionRecord.new(HighsOptionType.kString, Xname, Xdescription, Xadvanced),
        OptionRecordString)
    self.owner = Xowner
    self.value = Xfield
    self.default_value = Xdefault_value
    self.owner[self.value] = self.default_value
    return self
end

H.kHighsRunLogFile = "Highs.log"
H.kSimplexString = "simplex"
H.kIpmString = "ipm"
H.kHipoString = "hipo"
H.kIpxString = "ipx"
H.kPdlpString = "pdlp"
H.kQpAsmString = "qpasm"
H.kHiPdlpString = "hipdlp"

H.kKeepNRowsDeleteRows = -1
H.kKeepNRowsDeleteEntries = 0
H.kKeepNRowsKeepRows = 1

-- Strings for command line options
H.kModelFileString = "model_file"
H.kReadBasisFileString = "read_basis_file"
H.kWriteBasisFileString = "write_basis_file"
H.kPresolveString = "presolve"
H.kSolverString = "solver"
H.kParallelString = "parallel"
H.kThreadsString = "threads"
H.kRunCrossoverString = "run_crossover"
H.kTimeLimitString = "time_limit"
H.kOptionsFileString = "options_file"
H.kRandomSeedString = "random_seed"
H.kWriteSolutionFileString = "solution_file"
H.kRangingString = "ranging"
H.kVersionString = "version"
H.kWriteModelFileString = "write_model_file"
H.kWritePresolvedModelFileString = "write_presolved_model_file"
H.kWriteIisModelFileString = "write_iis_model_file"
H.kReadSolutionFileString = "read_solution_file"

-- String for HiGHS log file option
H.kLogFileString = "log_file"

-- String for other file names (HIGHS_DEBUGSOL is not defined: no kMipDebugSolutionFileString)
H.kMipImprovingSolutionFileString = "mip_improving_solution_file"

-- Strings for HiPO system option
H.kHipoSystemString = "hipo_system"
H.kHipoAugmentedString = "augmented"
H.kHipoNormalEqString = "normaleq"

-- Strings for MIP LP/IPM options
H.kMipLpSolverString = "mip_lp_solver"
H.kMipIpmSolverString = "mip_ipm_solver"

-- Strings for HiPO parallel method
H.kHipoParallelString = "hipo_parallel_type"
H.kHipoTreeString = "tree"
H.kHipoNodeString = "node"
H.kHipoBothString = "both"

-- Strings for HiPO matrix reordering
H.kHipoOrderingString = "hipo_ordering"
H.kHipoMetisString = "metis"
H.kHipoAmdString = "amd"
H.kHipoRcmString = "rcm"

H.kHipoFactorString = "hipo_factor"
H.kHipoFactorMultifrontal = "multifrontal"
H.kHipoFactorUplooking = "uplooking"

local kHighsRunLogFile = H.kHighsRunLogFile
local kSimplexString, kIpmString, kHipoString, kIpxString = H.kSimplexString, H.kIpmString, H.kHipoString, H.kIpxString
local kPdlpString, kQpAsmString, kHiPdlpString = H.kPdlpString, H.kQpAsmString, H.kHiPdlpString
local kModelFileString, kLogFileString, kOptionsFileString = H.kModelFileString, H.kLogFileString, H.kOptionsFileString
local kPresolveString, kSolverString, kParallelString = H.kPresolveString, H.kSolverString, H.kParallelString
local kRunCrossoverString, kRangingString = H.kRunCrossoverString, H.kRangingString
local kMipLpSolverString, kMipIpmSolverString = H.kMipLpSolverString, H.kMipIpmSolverString
local kHipoParallelString, kHipoSystemString = H.kHipoParallelString, H.kHipoSystemString
local kHipoOrderingString, kHipoFactorString = H.kHipoOrderingString, H.kHipoFactorString

-- The constants the option records use. Those of HConst.h, io/HighsIO.h and this file are in H.
-- Those of simplex/SimplexConst.h and util/HFactorConst.h belong to other packages, whose files may
-- be loaded after this one: they are taken from H if they are there when an options object is made,
-- and have HiGHS's value otherwise.
local kOtherPackages = {
    -- simplex/SimplexConst.h
    kSimplexStrategyMin = 0,
    kSimplexStrategyDual = 1,
    kSimplexStrategyMax = 4,
    kSimplexUnscaledSolutionStrategyMin = 0,
    kSimplexUnscaledSolutionStrategyRefine = 1,
    kSimplexUnscaledSolutionStrategyMax = 2,
    kSimplexCrashStrategyMin = 0,
    kSimplexCrashStrategyOff = 0,
    kSimplexCrashStrategyMax = 9,
    kSimplexEdgeWeightStrategyMin = -1,
    kSimplexEdgeWeightStrategyChoose = -1,
    kSimplexEdgeWeightStrategyMax = 2,
    kSimplexPriceStrategyMin = 0,
    kSimplexPriceStrategyRowSwitchColSwitch = 3,
    kSimplexPriceStrategyMax = 3,
    -- util/HFactorConst.h
    kMinPivotThreshold = 8e-4,
    kDefaultPivotThreshold = 0.1,
    kMaxPivotThreshold = 0.5,
    kMinPivotTolerance = 0,
    kDefaultPivotTolerance = 1e-10,
    kMaxPivotTolerance = 1.0,
}
local K = setmetatable({}, {
    __index = function(_, name)
        local value = H[name]
        if value == nil then value = kOtherPackages[name] end
        return value
    end,
})

local HighsOptions = {}
HighsOptions.__index = HighsOptions
H.HighsOptions = HighsOptions

-- HighsOptionsStruct()
local function HighsOptionsStruct(self)
    self.presolve = ""
    self.solver = ""
    self.parallel = ""
    self.threads = 0
    self.run_crossover = ""
    self.time_limit = 0.0
    self.read_solution_file = ""
    self.read_basis_file = ""
    self.write_model_file = ""
    self.solution_file = ""
    self.write_basis_file = ""
    self.random_seed = 0
    self.ranging = ""
    self.infinite_cost = 0.0
    self.infinite_bound = 0.0
    self.small_matrix_value = 0.0
    self.large_matrix_value = 0.0
    self.kkt_tolerance = 0.0
    self.primal_feasibility_tolerance = 0.0
    self.dual_feasibility_tolerance = 0.0
    self.primal_residual_tolerance = 0.0
    self.dual_residual_tolerance = 0.0
    self.optimality_tolerance = 0.0
    self.objective_bound = 0.0
    self.objective_target = 0.0
    self.user_objective_scale = 0
    self.user_bound_scale = 0
    self.highs_debug_level = 0
    self.highs_analysis_level = 0
    self.simplex_strategy = 0
    self.simplex_scale_strategy = 0
    self.simplex_crash_strategy = 0
    self.simplex_dual_edge_weight_strategy = 0
    self.simplex_primal_edge_weight_strategy = 0
    self.simplex_iteration_limit = 0
    self.simplex_update_limit = 0
    self.simplex_min_concurrency = 0
    self.simplex_max_concurrency = 0
    self.log_file = ""
    self.write_model_to_file = false
    self.write_presolved_model_to_file = false
    self.write_solution_to_file = false
    self.write_solution_style = 0
    self.glpsol_cost_row_location = 0
    self.write_presolved_model_file = ""
    self.write_iis_model_file = ""
    self.output_flag = false
    self.log_to_console = false
    self.timeless_log = false
    self.ipm_optimality_tolerance = 0.0
    self.ipm_iteration_limit = 0
    self.hipo_system = ""
    self.hipo_parallel_type = ""
    self.hipo_ordering = ""
    self.hipo_factor = ""
    self.hipo_block_size = 0
    self.hipo_parallel_force = 0
    self.hipo_parallel_forbid = 0
    self.hipo_serial_blas = true
    self.pdlp_features_off = 0
    self.pdlp_iteration_limit = 0
    self.pdlp_scaling_mode = 0
    self.pdlp_ruiz_iterations = 0
    self.pdlp_restart_strategy = 0
    self.pdlp_cupdlpc_restart_method = 0
    self.pdlp_step_size_strategy = 0
    self.pdlp_optimality_tolerance = 0.0
    self.test_qp_oracle = false
    self.qp_allow_hot_start = false
    self.qp_iteration_limit = 0
    self.qp_nullspace_limit = 0
    self.qp_regularization_value = 0
    self.iis_strategy = 0
    self.iis_time_limit = 0.0
    self.blend_multi_objectives = false
    self.log_dev_level = 0
    self.log_githash = false
    self.solve_relaxation = false
    self.allow_unbounded_or_infeasible = false
    self.use_implied_bounds_from_presolve = false
    self.lp_presolve_requires_basis_postsolve = false
    self.mps_parser_type_free = false
    self.use_warm_start = true
    self.write_matrix_image = false
    self.write_hessian_image = false
    self.keep_n_rows = 0
    self.cost_scale_factor = 0
    self.allowed_matrix_scale_factor = 0
    self.allowed_cost_scale_factor = 0
    self.ipx_dualize_strategy = 0
    self.simplex_dualize_strategy = 0
    self.simplex_permute_strategy = 0
    self.max_dual_simplex_cleanup_level = 0
    self.max_dual_simplex_phase1_cleanup_level = 0
    self.simplex_price_strategy = 0
    self.simplex_unscaled_solution_strategy = 0
    self.presolve_mode = 0
    self.presolve_reduction_limit = 0
    self.restart_presolve_reduction_limit = 0
    self.presolve_substitution_maxfillin = 0
    self.presolve_rule_off = 0
    self.presolve_rule_test = 0
    self.presolve_rule_logging = false
    self.presolve_remove_slacks = false
    self.presolve_fm_obj_reformulation = false
    self.no_unnecessary_rebuild_refactor = false
    self.rebuild_refactor_solution_error_tolerance = 0.0
    self.dual_steepest_edge_weight_error_tolerance = 0.0
    self.dual_steepest_edge_weight_log_error_threshold = 0.0
    self.dual_simplex_cost_perturbation_multiplier = 0.0
    self.primal_simplex_bound_perturbation_multiplier = 0.0
    self.dual_simplex_pivot_growth_tolerance = 0.0
    self.presolve_pivot_threshold = 0.0
    self.factor_pivot_threshold = 0.0
    self.factor_pivot_tolerance = 0.0
    self.start_crossover_tolerance = 0.0
    self.less_infeasible_DSE_check = false
    self.less_infeasible_DSE_choose_row = false
    self.use_original_HFactor_logic = false
    self.run_centring = false
    self.max_centring_steps = 0
    self.centring_ratio_tolerance = 0.0
    self.icrash = false
    self.icrash_dualize = false
    self.icrash_strategy = ""
    self.icrash_starting_weight = 0.0
    self.icrash_iterations = 0
    self.icrash_approx_iter = 0
    self.icrash_exact = false
    self.icrash_breakpoints = false
    self.mip_detect_symmetry = false
    self.mip_allow_restart = false
    self.mip_max_nodes = 0
    self.mip_max_stall_nodes = 0
    self.mip_max_start_nodes = 0
    self.mip_max_leaves = 0
    self.mip_max_improving_sols = 0
    self.mip_lp_age_limit = 0
    self.mip_pool_age_limit = 0
    self.mip_pool_soft_limit = 0
    self.mip_pscost_minreliable = 0
    self.mip_min_cliquetable_entries_for_parallelism = 0
    self.mip_report_level = 0
    self.mip_feasibility_tolerance = 0.0
    self.mip_rel_gap = 0.0
    self.mip_abs_gap = 0.0
    self.mip_heuristic_effort = 0.0
    self.mip_heuristic_run_feasibility_jump = false
    self.mip_heuristic_run_rins = false
    self.mip_heuristic_run_rens = false
    self.mip_heuristic_run_root_reduced_cost = false
    self.mip_heuristic_run_zi_round = false
    self.mip_heuristic_run_shifting = false
    self.mip_min_logging_interval = 0.0
    self.mip_lp_solver = ""
    self.mip_ipm_solver = ""
    self.mip_improving_solution_save = false
    self.mip_improving_solution_report_sparse = false
    self.mip_improving_solution_file = ""
    self.mip_root_presolve_only = false
    self.mip_lifting_for_probing = -1
    self.mip_search_simulate_concurrency = false
    self.mip_allow_cut_separation_at_nodes = true
    -- Logging callback identifiers
    self.log_options = H.HighsLogOptions.new()
end

-- For now, but later change so HiGHS properties are string based so that new
-- options (for debug and testing too) can be added easily. The options below
-- are just what has been used to parse options from argv.
-- todo: when creating the new options don't forget underscores for class
-- variables but no underscores for struct
local function initRecords(self)
    local records = self.records
    local record_bool
    local record_int
    local record_double
    local record_string
    local advanced = false
    local now_advanced = true
    -- Options read from the command line
    record_string = OptionRecordString.new(K.kPresolveString, "Presolve: \"off\", \"choose\" or \"on\"", advanced,
        self, "presolve", K.kHighsChooseString)
    vecPush(records, record_string)

    record_string = OptionRecordString.new(K.kSolverString,
        "LP/QP solver: \"choose\", \"simplex\", \"ipm\", \"ipx\", \"hipo\", \"pdlp\", \"qpasm\" or " ..
        "\"hipdlp\", ",
        advanced, self, "solver", K.kHighsChooseString)
    vecPush(records, record_string)

    record_string = OptionRecordString.new(K.kParallelString, "Parallel: \"off\", \"choose\" or \"on\"", advanced,
        self, "parallel", K.kHighsChooseString)
    vecPush(records, record_string)

    record_int = OptionRecordInt.new(K.kThreadsString, "Maximum number of threads used by HiGHS (0: automatic)",
        advanced, self, "threads", 0, 0, K.kHighsIInf)
    vecPush(records, record_int)

    record_string = OptionRecordString.new(K.kRunCrossoverString,
        "Run IPM crossover: \"off\", \"choose\" or \"on\"", advanced, self, "run_crossover", K.kHighsOnString)
    vecPush(records, record_string)

    record_double = OptionRecordDouble.new(K.kTimeLimitString, "Time limit (seconds)", advanced, self, "time_limit",
        0, K.kHighsInf, K.kHighsInf)
    vecPush(records, record_double)

    record_string = OptionRecordString.new(K.kRangingString,
        "Compute cost, bound, RHS and basic solution ranging: \"off\" or \"on\"", advanced, self, "ranging",
        K.kHighsOffString)
    vecPush(records, record_string)
    --
    -- Options read from the file
    record_double = OptionRecordDouble.new("infinite_cost",
        "Limit on |cost coefficient|: values greater than or equal to this will be treated as infinite", advanced,
        self, "infinite_cost", 1e15, 1e20, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("infinite_bound",
        "Limit on |variable/constraint bound|: values greater than or equal to this will be treated as " ..
        "infinite",
        advanced, self, "infinite_bound", 1e15, 1e20, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("small_matrix_value",
        "Lower limit on |matrix entries|: values less than or equal to this will be treated as zero", advanced,
        self, "small_matrix_value", 1e-12, 1e-9, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("large_matrix_value",
        "Upper limit on |matrix entries|: values greater than or equal to this will be treated as " ..
        "infinite",
        advanced, self, "large_matrix_value", 1e0, 1e15, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("kkt_tolerance",
        "If changed from its default value, this tolerance is used for all feasibility and optimality " ..
        "(KKT) measures",
        advanced, self, "kkt_tolerance", K.kMinimumKktTolerance, K.kDefaultKktTolerance, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("primal_feasibility_tolerance", "Primal feasibility tolerance", advanced,
        self, "primal_feasibility_tolerance", K.kMinimumKktTolerance, K.kDefaultKktTolerance, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("dual_feasibility_tolerance", "Dual feasibility tolerance", advanced,
        self, "dual_feasibility_tolerance", K.kMinimumKktTolerance, K.kDefaultKktTolerance, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("primal_residual_tolerance", "Primal residual tolerance", advanced,
        self, "primal_residual_tolerance", K.kMinimumKktTolerance, K.kDefaultKktTolerance, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("dual_residual_tolerance", "Dual residual tolerance", advanced,
        self, "dual_residual_tolerance", K.kMinimumKktTolerance, K.kDefaultKktTolerance, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("optimality_tolerance", "Optimality tolerance", advanced,
        self, "optimality_tolerance", K.kMinimumKktTolerance, K.kDefaultKktTolerance, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("objective_bound",
        "Objective bound for termination of the dual simplex solver", advanced, self, "objective_bound",
        -K.kHighsInf, K.kHighsInf, K.kHighsInf)
    vecPush(records, record_double)

    --"primal simplex and "
    record_double = OptionRecordDouble.new("objective_target", "Objective target for termination of the MIP solver",
        advanced, self, "objective_target", -K.kHighsInf, -K.kHighsInf, K.kHighsInf)
    vecPush(records, record_double)

    record_int = OptionRecordInt.new(K.kRandomSeedString, "Random seed used in HiGHS", advanced,
        self, "random_seed", 0, 0, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("user_objective_scale", "Exponent of power-of-two objective scaling for model",
        advanced, self, "user_objective_scale", -K.kHighsIInf, 0, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("user_bound_scale", "Exponent of power-of-two bound scaling for model",
        advanced, self, "user_bound_scale", -K.kHighsIInf, 0, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("highs_debug_level", "Debugging level in HiGHS", now_advanced,
        self, "highs_debug_level", K.kHighsDebugLevelMin, K.kHighsDebugLevelMin, K.kHighsDebugLevelMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("highs_analysis_level", "Analysis level in HiGHS", now_advanced,
        self, "highs_analysis_level", K.kHighsAnalysisLevelMin, K.kHighsAnalysisLevelMin, K.kHighsAnalysisLevelMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_strategy",
        "Strategy for simplex solver 0 => Choose; 1 => Dual (serial); 2 => Dual (SIP); 3 => Dual (PAMI); " ..
        "4 => Primal",
        advanced, self, "simplex_strategy", K.kSimplexStrategyMin, K.kSimplexStrategyDual, K.kSimplexStrategyMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_scale_strategy",
        "Simplex scaling strategy: off / choose / equilibration (default) / forced equilibration / max " ..
        "value (0/1/2/3/4)",
        advanced, self, "simplex_scale_strategy", K.kSimplexScaleStrategyMin, K.kSimplexScaleStrategyEquilibration,
        K.kSimplexScaleStrategyMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_crash_strategy",
        "Strategy for simplex crash: off / LTSSF / Bixby (0/1/2)", now_advanced, self, "simplex_crash_strategy",
        K.kSimplexCrashStrategyMin, K.kSimplexCrashStrategyOff, K.kSimplexCrashStrategyMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_dual_edge_weight_strategy",
        "Strategy for simplex dual edge weights: Choose / Dantzig / Devex / Steepest Edge (-1/0/1/2)", advanced,
        self, "simplex_dual_edge_weight_strategy", K.kSimplexEdgeWeightStrategyMin,
        K.kSimplexEdgeWeightStrategyChoose, K.kSimplexEdgeWeightStrategyMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_primal_edge_weight_strategy",
        "Strategy for simplex primal edge weights: Choose / Dantzig / Devex / Steepest Edge (-1/0/1/2)", advanced,
        self, "simplex_primal_edge_weight_strategy", K.kSimplexEdgeWeightStrategyMin,
        K.kSimplexEdgeWeightStrategyChoose, K.kSimplexEdgeWeightStrategyMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_iteration_limit",
        "Iteration limit for simplex solver when solving LPs, but not subproblems in the MIP solver", advanced,
        self, "simplex_iteration_limit", 0, K.kHighsIInf, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_update_limit", "Limit on the number of simplex UPDATE operations",
        advanced, self, "simplex_update_limit", 0, 5000, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_min_concurrency", "Minimum level of concurrency in parallel simplex",
        now_advanced, self, "simplex_min_concurrency", 1, 1, K.kSimplexConcurrencyLimit)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_max_concurrency", "Maximum level of concurrency in parallel simplex",
        advanced, self, "simplex_max_concurrency", 1, K.kSimplexConcurrencyLimit, K.kSimplexConcurrencyLimit)
    vecPush(records, record_int)

    record_bool = OptionRecordBool.new("output_flag", "Enables or disables solver output", advanced,
        self, "output_flag", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("log_to_console", "Enables or disables console logging", advanced,
        self, "log_to_console", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("timeless_log", "Suppression of time-based data in logging", true,
        self, "timeless_log", false)
    vecPush(records, record_bool)

    record_string = OptionRecordString.new(K.kLogFileString, "Log file", advanced, self, "log_file", "")
    vecPush(records, record_string)

    record_bool = OptionRecordBool.new("write_model_to_file", "Write the model to a file", advanced,
        self, "write_model_to_file", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("write_presolved_model_to_file", "Write the presolved model to a file",
        advanced, self, "write_presolved_model_to_file", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("write_solution_to_file", "Write the primal and dual solution to a file",
        advanced, self, "write_solution_to_file", false)
    vecPush(records, record_bool)

    record_int = OptionRecordInt.new("write_solution_style",
        "Style of solution file (raw = computer-readable, pretty = human-readable): -1 => HiGHS old raw " ..
        "(deprecated); 0 => HiGHS raw; 1 => HiGHS pretty; 2 => Glpsol raw; 3 => Glpsol pretty; 4 => " ..
        "HiGHS sparse raw; 5 => HiGHS partial raw",
        advanced, self, "write_solution_style", K.kSolutionStyleMin, K.kSolutionStyleRaw, K.kSolutionStyleMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("glpsol_cost_row_location",
        "Location of cost row for Glpsol file: -2 => Last; -1 => None; 0 => None if empty, otherwise " ..
        "data file location; 1 <= n <= num_row => Location n; n > num_row => Last",
        advanced, self, "glpsol_cost_row_location", K.kGlpsolCostRowLocationMin, 0, K.kHighsIInf)
    vecPush(records, record_int)

    record_bool = OptionRecordBool.new("icrash", "Run iCrash", now_advanced, self, "icrash", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("icrash_dualize", "Dualize strategy for iCrash", now_advanced,
        self, "icrash_dualize", false)
    vecPush(records, record_bool)

    record_string = OptionRecordString.new("icrash_strategy", "Strategy for iCrash", now_advanced,
        self, "icrash_strategy", "ICA")
    vecPush(records, record_string)

    record_double = OptionRecordDouble.new("icrash_starting_weight", "iCrash starting weight", now_advanced,
        self, "icrash_starting_weight", 1e-10, 1e-3, 1e50)
    vecPush(records, record_double)

    record_int = OptionRecordInt.new("icrash_iterations", "iCrash iterations", now_advanced,
        self, "icrash_iterations", 0, 30, 200)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("icrash_approx_iter", "iCrash approximate minimization iterations",
        now_advanced, self, "icrash_approx_iter", 0, 50, 100)
    vecPush(records, record_int)

    record_bool = OptionRecordBool.new("icrash_exact", "Exact subproblem solution for iCrash", now_advanced,
        self, "icrash_exact", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("icrash_breakpoints", "Exact subproblem solution for iCrash", now_advanced,
        self, "icrash_breakpoints", false)
    vecPush(records, record_bool)

    record_string = OptionRecordString.new(K.kReadSolutionFileString, "Read solution file", advanced,
        self, "read_solution_file", K.kHighsFilenameDefault)
    vecPush(records, record_string)

    record_string = OptionRecordString.new(K.kReadBasisFileString, "Read basis file", advanced,
        self, "read_basis_file", K.kHighsFilenameDefault)
    vecPush(records, record_string)

    record_string = OptionRecordString.new(K.kWriteModelFileString, "Write model file", advanced,
        self, "write_model_file", K.kHighsFilenameDefault)
    vecPush(records, record_string)

    record_string = OptionRecordString.new(K.kWriteSolutionFileString, "Write solution file", advanced,
        self, "solution_file", K.kHighsFilenameDefault)
    vecPush(records, record_string)

    record_string = OptionRecordString.new(K.kWriteBasisFileString, "Write basis file", advanced,
        self, "write_basis_file", K.kHighsFilenameDefault)
    vecPush(records, record_string)

    record_string = OptionRecordString.new(K.kWritePresolvedModelFileString, "Write presolved model file", advanced,
        self, "write_presolved_model_file", K.kHighsFilenameDefault)
    vecPush(records, record_string)

    record_string = OptionRecordString.new(K.kWriteIisModelFileString, "Write IIS model file", advanced,
        self, "write_iis_model_file", K.kHighsFilenameDefault)
    vecPush(records, record_string)

    record_int = OptionRecordInt.new("presolve_mode",
        "Presolve mode 0 => default; 1 => initial sweep; 2 => light; 3 => full", advanced, self, "presolve_mode",
        K.kPresolveModeMin, K.kPresolveModeDefault, K.kPresolveModeMax)
    vecPush(records, record_int)

    record_bool = OptionRecordBool.new("mip_detect_symmetry", "Whether MIP symmetry should be detected", advanced,
        self, "mip_detect_symmetry", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("mip_allow_restart", "Whether MIP restart is permitted", advanced,
        self, "mip_allow_restart", true)
    vecPush(records, record_bool)

    record_int = OptionRecordInt.new("mip_max_nodes", "MIP solver max number of nodes", advanced,
        self, "mip_max_nodes", 0, K.kHighsIInf, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("mip_max_stall_nodes",
        "MIP solver max number of nodes where estimate is above cutoff bound", advanced,
        self, "mip_max_stall_nodes", 0, K.kHighsIInf, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("mip_max_start_nodes",
        "MIP solver max number of nodes when completing a partial MIP start", advanced, self, "mip_max_start_nodes",
        0, 500, K.kHighsIInf)
    vecPush(records, record_int)


    record_bool = OptionRecordBool.new("mip_improving_solution_save",
        "Whether improving MIP solutions should be saved", advanced, self, "mip_improving_solution_save", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("mip_improving_solution_report_sparse",
        "Whether improving MIP solutions should be reported in sparse format", advanced,
        self, "mip_improving_solution_report_sparse", false)
    vecPush(records, record_bool)

    record_string = OptionRecordString.new(K.kMipImprovingSolutionFileString,
        "File for reporting improving MIP solutions: not reported for an empty string \\\"\\\"", advanced,
        self, "mip_improving_solution_file", K.kHighsFilenameDefault)
    vecPush(records, record_string)

    record_bool = OptionRecordBool.new("mip_root_presolve_only",
        "Whether MIP presolve is only applied at the root node", advanced, self, "mip_root_presolve_only", false)
    vecPush(records, record_bool)

    record_int = OptionRecordInt.new("mip_lifting_for_probing", "Level of lifting for probing that is used",
        advanced, self, "mip_lifting_for_probing", -1, -1, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("mip_max_leaves", "MIP solver max number of leaf nodes", advanced,
        self, "mip_max_leaves", 0, K.kHighsIInf, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("mip_max_improving_sols",
        "Limit on the number of improving solutions found to stop the MIP solver prematurely", advanced,
        self, "mip_max_improving_sols", 1, K.kHighsIInf, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("mip_lp_age_limit",
        "Maximal age of dynamic LP rows before they are removed from the LP relaxation in the MIP solver", advanced,
        self, "mip_lp_age_limit", 0, 10, 32767 --[[ (std::numeric_limits<int16_t>::max)() ]])
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("mip_pool_age_limit",
        "Maximal age of rows in the MIP solver cutpool before they are deleted", advanced,
        self, "mip_pool_age_limit", 0, 30, 1000)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("mip_pool_soft_limit",
        "Soft limit on the number of rows in the MIP solver cutpool for dynamic age adjustment", advanced,
        self, "mip_pool_soft_limit", 1, 10000, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("mip_pscost_minreliable",
        "Minimal number of observations before MIP solver pseudo costs are considered reliable", advanced,
        self, "mip_pscost_minreliable", 0, 8, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("mip_min_cliquetable_entries_for_parallelism",
        "Minimal number of entries in the MIP solver cliquetable before neighbourhood queries of the " ..
        "conflict graph use parallel processing",
        advanced, self, "mip_min_cliquetable_entries_for_parallelism", 0, 100000, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("mip_report_level", "MIP solver reporting level", now_advanced,
        self, "mip_report_level", 0, 1, 2)
    vecPush(records, record_int)

    record_double = OptionRecordDouble.new("mip_feasibility_tolerance", "MIP integrality tolerance", advanced,
        self, "mip_feasibility_tolerance", K.kMinimumMipTolerance, K.kDefaultMipTolerance, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("mip_heuristic_effort", "Effort spent for MIP heuristics", advanced,
        self, "mip_heuristic_effort", 0.0, 0.05, 1.0)
    vecPush(records, record_double)

    record_bool = OptionRecordBool.new("mip_heuristic_run_feasibility_jump", "Use the feasibility jump heuristic",
        advanced, self, "mip_heuristic_run_feasibility_jump", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("mip_heuristic_run_rins", "Use the RINS heuristic", advanced,
        self, "mip_heuristic_run_rins", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("mip_heuristic_run_rens", "Use the RENS heuristic", advanced,
        self, "mip_heuristic_run_rens", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("mip_heuristic_run_root_reduced_cost", "Use the rootReducedCost heuristic",
        advanced, self, "mip_heuristic_run_root_reduced_cost", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("mip_heuristic_run_zi_round", "Use the ZI Round heuristic", advanced,
        self, "mip_heuristic_run_zi_round", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("mip_heuristic_run_shifting", "Use the Shifting heuristic", advanced,
        self, "mip_heuristic_run_shifting", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("mip_allow_cut_separation_at_nodes",
        "Whether cut separation at nodes other than the root node is permitted", advanced,
        self, "mip_allow_cut_separation_at_nodes", true)
    vecPush(records, record_bool)

    record_double = OptionRecordDouble.new("mip_rel_gap",
        "Tolerance on relative gap, |ub-lb|/|ub|, to determine whether optimality has been reached for a " ..
        "MIP instance",
        advanced, self, "mip_rel_gap", 0.0, 1e-4, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("mip_abs_gap",
        "Tolerance on absolute gap of MIP, |ub-lb|, to determine whether optimality has been reached for " ..
        "a MIP instance",
        advanced, self, "mip_abs_gap", 0.0, 1e-6, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("mip_min_logging_interval", "MIP minimum logging interval", advanced,
        self, "mip_min_logging_interval", 0, 5, K.kHighsInf)
    vecPush(records, record_double)

    record_string = OptionRecordString.new(K.kMipLpSolverString,
        "MIP LP solver: \"choose\", \"simplex\", \"ipm\", \"ipx\" or \"hipo\"", advanced, self, "mip_lp_solver",
        K.kHighsChooseString)
    vecPush(records, record_string)

    record_string = OptionRecordString.new(K.kMipIpmSolverString, "MIP IPM solver: \"choose\", \"ipx\" or \"hipo\"",
        advanced, self, "mip_ipm_solver", K.kHighsChooseString)
    vecPush(records, record_string)

    record_double = OptionRecordDouble.new("ipm_optimality_tolerance", "IPM optimality tolerance", advanced,
        self, "ipm_optimality_tolerance", K.kMinimumIpmTolerance, K.kDefaultIpmTolerance, K.kHighsInf)
    vecPush(records, record_double)

    record_bool = OptionRecordBool.new("mip_search_simulate_concurrency",
        "Simulate MIP search concurrency on a single thread", advanced, self, "mip_search_simulate_concurrency",
        false)
    vecPush(records, record_bool)

    record_int = OptionRecordInt.new("ipm_iteration_limit", "Iteration limit for IPM solver", advanced,
        self, "ipm_iteration_limit", 0, K.kHighsIInf, K.kHighsIInf)
    vecPush(records, record_int)

    record_string = OptionRecordString.new(K.kHipoSystemString,
        "HiPO Newton system: \"choose\", \"augmented\" or \"normaleq\"", advanced, self, "hipo_system",
        K.kHighsChooseString)
    vecPush(records, record_string)

    record_string = OptionRecordString.new(K.kHipoParallelString,
        "HiPO parallelism: \"tree\", \"node\", \"both\" or \"choose\"", advanced, self, "hipo_parallel_type",
        K.kHighsChooseString)
    vecPush(records, record_string)

    record_int = OptionRecordInt.new("hipo_parallel_force", "Bit mask to force parallel techniques in HiPO",
        advanced, self, "hipo_parallel_force", 0, 0, H.hipo.ParallelTechnique.kMaxSum)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("hipo_parallel_forbid", "Bit mask to forbid parallel techniques in HiPO",
        advanced, self, "hipo_parallel_forbid", 0, 0, H.hipo.ParallelTechnique.kMaxSum)
    vecPush(records, record_int)

    record_string = OptionRecordString.new(K.kHipoOrderingString,
        "HiPO matrix reordering: \"choose\", \"metis\", \"amd\" or \"rcm\"", advanced, self, "hipo_ordering",
        K.kHighsChooseString)
    vecPush(records, record_string)

    record_string = OptionRecordString.new(K.kHipoFactorString,
        "HiPO matrix factorisation: \"choose\", \"multifrontal\" or \"uplooking\"", advanced, self, "hipo_factor",
        K.kHighsChooseString)
    vecPush(records, record_string)

    record_int = OptionRecordInt.new("hipo_block_size", "Block size for dense linear algebra within HiPO", advanced,
        self, "hipo_block_size", 0, 128, K.kHighsIInf)
    vecPush(records, record_int)

    record_bool = OptionRecordBool.new("hipo_serial_blas",
        "Force OpenBLAS to run in serial when used by HiPO. This setting is process-wide, so affects any " ..
        "other use of OpenBLAS",
        advanced, self, "hipo_serial_blas", true)
    vecPush(records, record_bool)

    record_int = OptionRecordInt.new("pdlp_iteration_limit", "Iteration limit for PDLP solver", advanced,
        self, "pdlp_iteration_limit", 0, K.kHighsIInf, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("pdlp_scaling_mode",
        "Scaling mode for PDLP solver (default = 5): 1 => Ruiz; 2 => L2; 4 => PC", advanced,
        self, "pdlp_scaling_mode", K.kPdlpScalingMin, K.kPdlpScalingRuiz + K.kPdlpScalingPC, K.kPdlpScalingMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("pdlp_ruiz_iterations", "Number of Ruiz scaling iteraitons for PDLP solver",
        advanced, self, "pdlp_ruiz_iterations", 0, 10, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("pdlp_restart_strategy",
        "Restart strategy for PDLP solver: 0 => off; 1 => fixed; 2 => adaptive; 3 => Halpern", advanced,
        self, "pdlp_restart_strategy", K.kPdlpRestartStrategyMin, K.kPdlpRestartStrategyAdaptive,
        K.kPdlpRestartStrategyMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("pdlp_cupdlpc_restart_method",
        "Restart mode for cuPDLP-C solver: 0 => none; 1 => GPU (default); 2 => CPU ", advanced,
        self, "pdlp_cupdlpc_restart_method", 0, 1, 2)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("pdlp_step_size_strategy",
        "Step size strategy for PDLP solver: 0 => fixed; 1 => adaptive; 2 => Malitsky-Pock; 3 => PID", advanced,
        self, "pdlp_step_size_strategy", K.kPdlpStepSizeStrategyMin, K.kPdlpStepSizeStrategyAdaptive,
        K.kPdlpStepSizeStrategyMax)
    vecPush(records, record_int)

    record_double = OptionRecordDouble.new("pdlp_optimality_tolerance", "PDLP optimality tolerance", advanced,
        self, "pdlp_optimality_tolerance", K.kMinimumKktTolerance, K.kDefaultKktTolerance, K.kHighsInf)
    vecPush(records, record_double)

    record_bool = OptionRecordBool.new("test_qp_oracle", "Use an oracle for the QP Hessian", advanced,
        self, "test_qp_oracle", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("qp_allow_hot_start", "Allow the active set QP solver to hot start",
        advanced, self, "qp_allow_hot_start", false)
    vecPush(records, record_bool)

    record_int = OptionRecordInt.new("qp_iteration_limit", "Iteration limit for the active set QP solver", advanced,
        self, "qp_iteration_limit", 0, K.kHighsIInf, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("qp_nullspace_limit", "Nullspace limit for the active set QP solver", advanced,
        self, "qp_nullspace_limit", 0, 4000, K.kHighsIInf)
    vecPush(records, record_int)

    record_double = OptionRecordDouble.new("qp_regularization_value",
        "Regularization value added to the Hessian in the active set QP solver", advanced,
        self, "qp_regularization_value", 0, K.kHessianRegularizationValue, K.kHighsInf)
    vecPush(records, record_double)

    record_int = OptionRecordInt.new("iis_strategy",
        "Strategy for IIS calculation: 0 => Light test; 1 => Try dual ray; 2 => Try elastic LP; 4 => " ..
        "Find true IIS; 8 => Prioritise columns; 16 => Find relaxation IIS for MIP",
        advanced, self, "iis_strategy", K.kIisStrategyMin, K.kIisStrategyDefault, K.kIisStrategyMax)
    vecPush(records, record_int)

    record_double = OptionRecordDouble.new("iis_time_limit", "Time limit for computing IIS (seconds)", advanced,
        self, "iis_time_limit", 0, K.kHighsInf, K.kHighsInf)
    vecPush(records, record_double)

    record_bool = OptionRecordBool.new("blend_multi_objectives",
        "Blend multiple objectives or apply lexicographically", advanced, self, "blend_multi_objectives", true)
    vecPush(records, record_bool)

    -- Fix the number of user settable options
    self.num_user_settable_options_ = records.n

    -- Advanced options
    advanced = true

    record_int = OptionRecordInt.new("log_dev_level",
        "Output development messages: 0 => none; 1 => info; 2 => detailed; 3 => verbose", advanced,
        self, "log_dev_level", K.kHighsLogDevLevelMin, K.kHighsLogDevLevelNone, K.kHighsLogDevLevelMax)
    vecPush(records, record_int)

    record_bool = OptionRecordBool.new("log_githash", "Log the githash", advanced, self, "log_githash", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("solve_relaxation", "Solve the relaxation of discrete model components",
        advanced, self, "solve_relaxation", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("allow_unbounded_or_infeasible", "Allow ModelStatus::kUnboundedOrInfeasible",
        advanced, self, "allow_unbounded_or_infeasible", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("use_implied_bounds_from_presolve",
        "Use relaxed implied bounds from presolve: redundant option!", advanced,
        self, "use_implied_bounds_from_presolve", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("lp_presolve_requires_basis_postsolve",
        "Prevents LP presolve steps for which postsolve cannot maintain a basis: redundant option!", advanced,
        self, "lp_presolve_requires_basis_postsolve", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("mps_parser_type_free", "Use the free format MPS file reader", advanced,
        self, "mps_parser_type_free", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("use_warm_start", "Use any warm start that is available", advanced,
        self, "use_warm_start", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("write_matrix_image", "Write an image of the constraint matrix to a file",
        advanced, self, "write_matrix_image", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("write_hessian_image", "Write an image of the Hessian to a file", advanced,
        self, "write_hessian_image", false)
    vecPush(records, record_bool)

    record_int = OptionRecordInt.new("keep_n_rows",
        "For multiple N-rows in MPS files: delete rows / delete entries / keep rows (-1/0/1)", advanced,
        self, "keep_n_rows", K.kKeepNRowsDeleteRows, K.kKeepNRowsDeleteRows, K.kKeepNRowsKeepRows)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("cost_scale_factor", "Scaling factor for costs", advanced,
        self, "cost_scale_factor", -20, 0, 20)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("allowed_matrix_scale_factor",
        "Largest power-of-two factor permitted when scaling the constraint matrix", advanced,
        self, "allowed_matrix_scale_factor", 0, K.kDefaultAllowedMatrixPow2Scale, K.kMaxAllowedMatrixPow2Scale)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("allowed_cost_scale_factor",
        "Largest power-of-two factor permitted when scaling the costs", advanced, self, "allowed_cost_scale_factor",
        0, 0, 20)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("ipx_dualize_strategy", "Strategy for dualizing before IPX", advanced,
        self, "ipx_dualize_strategy", K.kIpxDualizeStrategyMin, K.kIpxDualizeStrategyLukas,
        K.kIpxDualizeStrategyMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_dualize_strategy", "Strategy for dualizing before simplex", advanced,
        self, "simplex_dualize_strategy", K.kHighsOptionOff, K.kHighsOptionOff, K.kHighsOptionOn)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_permute_strategy", "Strategy for permuting before simplex", advanced,
        self, "simplex_permute_strategy", K.kHighsOptionOff, K.kHighsOptionOff, K.kHighsOptionOn)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("max_dual_simplex_cleanup_level", "Max level of dual simplex cleanup",
        advanced, self, "max_dual_simplex_cleanup_level", 0, 1, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("max_dual_simplex_phase1_cleanup_level",
        "Max level of dual simplex phase 1 cleanup", advanced, self, "max_dual_simplex_phase1_cleanup_level", 0, 2,
        K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_price_strategy", "Strategy for PRICE in simplex", advanced,
        self, "simplex_price_strategy", K.kSimplexPriceStrategyMin, K.kSimplexPriceStrategyRowSwitchColSwitch,
        K.kSimplexPriceStrategyMax)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("simplex_unscaled_solution_strategy",
        "Strategy for solving unscaled LP in simplex", advanced, self, "simplex_unscaled_solution_strategy",
        K.kSimplexUnscaledSolutionStrategyMin, K.kSimplexUnscaledSolutionStrategyRefine,
        K.kSimplexUnscaledSolutionStrategyMax)
    vecPush(records, record_int)

    record_bool = OptionRecordBool.new("no_unnecessary_rebuild_refactor",
        "No unnecessary refactorization on simplex rebuild", advanced, self, "no_unnecessary_rebuild_refactor",
        true)
    vecPush(records, record_bool)

    record_double = OptionRecordDouble.new("rebuild_refactor_solution_error_tolerance",
        "Tolerance on solution error when considering refactorization on simplex rebuild", advanced,
        self, "rebuild_refactor_solution_error_tolerance", -K.kHighsInf, 1e-8, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("dual_steepest_edge_weight_error_tolerance",
        "Tolerance on dual steepest edge weight errors", advanced,
        self, "dual_steepest_edge_weight_error_tolerance", 0.0, K.kHighsInf, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("dual_steepest_edge_weight_log_error_threshold",
        "Threshold on dual steepest edge weight errors for Devex switch", advanced,
        self, "dual_steepest_edge_weight_log_error_threshold", 1.0, 1e1, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("dual_simplex_cost_perturbation_multiplier",
        "Dual simplex cost perturbation multiplier: 0 => no perturbation", advanced,
        self, "dual_simplex_cost_perturbation_multiplier", 0.0, 1.0, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("primal_simplex_bound_perturbation_multiplier",
        "Primal simplex bound perturbation multiplier: 0 => no perturbation", advanced,
        self, "primal_simplex_bound_perturbation_multiplier", 0.0, 1.0, K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("dual_simplex_pivot_growth_tolerance",
        "Dual simplex pivot growth tolerance", advanced, self, "dual_simplex_pivot_growth_tolerance", 1e-12, 1e-9,
        K.kHighsInf)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("presolve_pivot_threshold",
        "Matrix factorization pivot threshold for substitutions in presolve", advanced,
        self, "presolve_pivot_threshold", K.kMinPivotThreshold, 0.01, K.kMaxPivotThreshold)
    vecPush(records, record_double)

    record_int = OptionRecordInt.new("presolve_reduction_limit",
        "Limit on number of presolve reductions -1 => no limit", advanced, self, "presolve_reduction_limit", -1, -1,
        K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("restart_presolve_reduction_limit",
        "Limit on number of further presolve reductions on restart in MIP solver -1 => no limit, " ..
        "otherwise, must be positive",
        advanced, self, "restart_presolve_reduction_limit", -1, -1, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("presolve_rule_off", "Bit mask of presolve rules that are not allowed",
        advanced, self, "presolve_rule_off", 0, 0, K.kHighsIInf)
    vecPush(records, record_int)

    record_int = OptionRecordInt.new("presolve_rule_test", "Presolve rule to test - DEV only!", advanced,
        self, "presolve_rule_test", 0, 0, K.kPresolveRuleMax)
    vecPush(records, record_int)

    record_bool = OptionRecordBool.new("presolve_rule_logging", "Log effectiveness of presolve rules for LP",
        advanced, self, "presolve_rule_logging", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("presolve_remove_slacks", "Remove slacks after presolve: redundant option!",
        advanced, self, "presolve_remove_slacks", false)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("presolve_fm_obj_reformulation", "Fourier-Motzkin objective reformulation",
        advanced, self, "presolve_fm_obj_reformulation", false)
    vecPush(records, record_bool)

    record_int = OptionRecordInt.new("presolve_substitution_maxfillin",
        "Maximal fillin allowed for substitutions in presolve", advanced, self, "presolve_substitution_maxfillin",
        0, 10, K.kHighsIInf)
    vecPush(records, record_int)

    record_double = OptionRecordDouble.new("factor_pivot_threshold", "Matrix factorization pivot threshold",
        advanced, self, "factor_pivot_threshold", K.kMinPivotThreshold, K.kDefaultPivotThreshold,
        K.kMaxPivotThreshold)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("factor_pivot_tolerance", "Matrix factorization pivot tolerance",
        advanced, self, "factor_pivot_tolerance", K.kMinPivotTolerance, K.kDefaultPivotTolerance,
        K.kMaxPivotTolerance)
    vecPush(records, record_double)

    record_double = OptionRecordDouble.new("start_crossover_tolerance",
        "Tolerance to be satisfied before IPM crossover will start", advanced, self, "start_crossover_tolerance",
        K.kMinimumIpmTolerance, K.kDefaultIpmTolerance, K.kHighsInf)
    vecPush(records, record_double)

    record_bool = OptionRecordBool.new("use_original_HFactor_logic",
        "Use original HFactor logic for sparse vs hyper-sparse TRANs", advanced, self, "use_original_HFactor_logic",
        true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("less_infeasible_DSE_check", "Check whether LP is candidate for LiDSE",
        advanced, self, "less_infeasible_DSE_check", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("less_infeasible_DSE_choose_row", "Use LiDSE if LP has right properties",
        advanced, self, "less_infeasible_DSE_choose_row", true)
    vecPush(records, record_bool)

    record_bool = OptionRecordBool.new("run_centring", "Perform centring steps or not", advanced,
        self, "run_centring", false)
    vecPush(records, record_bool)



    record_int = OptionRecordInt.new("max_centring_steps",
        "Maximum number of steps to use (default = 5) when computing the analytic centre", advanced,
        self, "max_centring_steps", 0, 5, K.kHighsIInf)
    vecPush(records, record_int)

    record_double = OptionRecordDouble.new("centring_ratio_tolerance",
        "Centring stops when the ratio max(x_j*s_j) / min(x_j*s_j) is below this tolerance (default = " ..
        "100)",
        advanced, self, "centring_ratio_tolerance", 0, 100, K.kHighsInf)
    vecPush(records, record_double)

    -- Set up the log_options aliases
    self.log_options:clear()
    -- log_options.log_stream = log_file.empty() ? nullptr : fopen(log_file.c_str(), "w");
    self.log_options.log_stream = nil
    if self.log_file ~= "" then self.log_options.log_stream = H.fopen(self.log_file, "w") end
    -- log_options.output_flag = &output_flag; log_options.log_to_console = &log_to_console;
    -- log_options.log_dev_level = &log_dev_level;
    self:setLogOptions()
end

function HighsOptions.new()
    local self = setmetatable({ records = vec(), num_user_settable_options_ = 0 }, HighsOptions)
    HighsOptionsStruct(self)
    initRecords(self)
    self:setLogOptions()
    return self
end

-- HighsOptionsStruct::operator=: the values of the options and the log options
local function assignStruct(self, options)
    local records = self.records
    for index = 0, records.n - 1 do
        local field = records[index].value
        self[field] = options[field]
    end
    local log_options, other = self.log_options, options.log_options
    log_options.log_stream = other.log_stream
    log_options.user_log_callback = other.user_log_callback
    log_options.user_log_callback_data = other.user_log_callback_data
    log_options.user_callback = other.user_callback
    log_options.user_callback_data = other.user_callback_data
    log_options.user_callback_active = other.user_callback_active
end

-- HighsOptions(const HighsOptions& options)
function HighsOptions:copy()
    local options = setmetatable({ records = vec(), num_user_settable_options_ = 0 }, HighsOptions)
    HighsOptionsStruct(options)
    initRecords(options)
    assignStruct(options, self)
    options:setLogOptions()
    return options
end

-- const HighsOptions& operator=(const HighsOptions& other)
function HighsOptions:assign(other)
    if other ~= self then
        if self.records.n == 0 then initRecords(self) end
        assignStruct(self, other)
        self.log_options.log_stream = other.log_options.log_stream
        self:setLogOptions()
    end
    return self
end

-- there is deliberately no move constructor or move assignment operator.
-- each option record holds a pointer to the member of the object that
-- created it, so records cannot be taken over from another object.

function HighsOptions:getMipPrimalFeasibilityTolerance() return self.mip_feasibility_tolerance end

function HighsOptions:getMipDualFeasibilityTolerance() return self.mip_feasibility_tolerance * 0.1 end

-- util/stringutil.h: the characters an integer and a double may be written with
local kLegalIntegerCharacters = "^[%+%-0123456789eE]*$"
local kLegalDoubleCharacters = "^[%.%+%-0123456789eE]*$"

-- util/stringutil: trim(str, chars), for chars " " and for the set of loadOptionsFromFile
local function trimSpaces(str) return (str:gsub("^ +", ""):gsub(" +$", "")) end

local function trimNonChars(str) return (str:gsub("^[\t\n\v\f\r\"' ]+", ""):gsub("[\t\n\v\f\r\"' ]+$", "")) end

-- atof: the value of the longest start of the string that is a number, 0 if there is none
local function atof(str)
    local mantissa = str:match("^[%+%-]?%d+%.?%d*") or str:match("^[%+%-]?%.%d+")
    if not mantissa then return 0 end
    local exponent = string_sub(str, #mantissa + 1):match("^[eE][%+%-]?%d+") or ""
    return tonumber(mantissa .. exponent)
end

-- HighsExternalApi::isAvailable<HighsExtras::hipo>()
local function hipoAvailable()
    local HighsExternalApi = H.HighsExternalApi
    if HighsExternalApi == nil or H.HighsExtras == nil then return false end
    return HighsExternalApi.isAvailable(H.HighsExtras.hipo) and true or false
end

-- void highsOpenLogFile(HighsLogOptions& log_options, std::vector<OptionRecord*>& option_records,
--                       const std::string& log_file);
-- With two arguments it is the overload of io/HighsIO: highsOpenLogFile(options, log_file). Both are
-- served by this one function, whichever of the two files is loaded first.
function H.highsOpenLogFile(log_options, option_records, log_file)
    if log_file == nil then
        local options
        options, log_file = log_options, option_records
        return H.highsOpenLogFile(options.log_options, options.records, log_file)
    end
    local status, index = H.getOptionIndex(log_options, "log_file", option_records)
    if log_options.log_stream ~= nil then
        -- Current log file stream is not null, so flush and close it
        local log_stream = log_options.log_stream
        if log_stream.flush then log_stream:flush() end
        if log_stream.close then log_stream:close() end
        -- Set the stream to null to give a test whether it has been
        -- closed (and avoid trying to close it again which causes an
        -- error)
        log_options.log_stream = nil
    end
    -- If new log file name is not empty, open it, appending if possible
    --
    -- If fopen fails then it returns nullptr, so log_file is open for
    -- writing or nullptr
    if log_file ~= "" then log_options.log_stream = H.fopen(log_file, "a") end
    local option = option_records[index]
    option:assignvalue(log_file)
end

local function optionEntryTypeToString(type)
    if type == HighsOptionType.kBool then
        return "bool"
    elseif type == HighsOptionType.kInt then
        return "HighsInt"
    elseif type == HighsOptionType.kDouble then
        return "double"
    else
        return "string"
    end
end

function H.optionOffChooseOnOk(report_log_options, name, value)
    if value == kHighsOffString or value == kHighsChooseString or value == kHighsOnString then return true end
    return false
end

function H.optionOffOnOk(report_log_options, name, value)
    if value == kHighsOffString or value == kHighsOnString then return true end
    return false
end

local function optionSolverValueOk(report_log_options, value, valid_solvers, option_name, option_description,
                                   log_type)
    for index = 1, #valid_solvers do
        if value == valid_solvers[index] then return true end
    end
    if value == kHipoString and not hipoAvailable() then return false end
    return false
end

function H.optionSolverOk(report_log_options, value)
    local valid = { kHighsChooseString, kSimplexString, kIpmString, kIpxString, kPdlpString, kHiPdlpString,
        kQpAsmString }
    if hipoAvailable() then table.insert(valid, 4, kHipoString) end
    return optionSolverValueOk(report_log_options, value, valid, kSolverString, "LP/QP solver", H.HighsLogType.kError)
end

function H.optionMipLpSolverOk(report_log_options, value)
    local valid = { kHighsChooseString, kSimplexString, kIpmString, kIpxString }
    if hipoAvailable() then table.insert(valid, 4, kHipoString) end
    return optionSolverValueOk(report_log_options, value, valid, kMipLpSolverString, "MIP LP solver",
        H.HighsLogType.kError)
end

function H.optionMipIpmSolverOk(report_log_options, value)
    local valid = { kHighsChooseString, kIpmString, kIpxString }
    if hipoAvailable() then table.insert(valid, 3, kHipoString) end
    return optionSolverValueOk(report_log_options, value, valid, kMipIpmSolverString, "MIP IPM solver",
        H.HighsLogType.kError)
end

function H.optionHipoParallelTypeOk(report_log_options, value)
    if value == H.kHipoNodeString or value == H.kHipoTreeString or value == H.kHipoBothString or
        value == kHighsChooseString then
        return true
    end
    return false
end

function H.optionHipoSystemOk(report_log_options, value)
    if value == H.kHipoNormalEqString or value == H.kHipoAugmentedString or value == kHighsChooseString then
        return true
    end
    return false
end

function H.optionHipoOrderingOk(report_log_options, value)
    if value == H.kHipoAmdString or value == H.kHipoMetisString or value == H.kHipoRcmString or
        value == kHighsChooseString then
        return true
    end
    return false
end

function H.optionHipoFactorOk(report_log_options, value)
    if value == H.kHipoFactorMultifrontal or value == H.kHipoFactorUplooking or value == kHighsChooseString then
        return true
    end
    return false
end

-- bool boolFromString(std::string value, bool& bool_value): returns ok, bool_value
function H.boolFromString(value)
    local bool_value
    value = string_lower(value)
    if value == "t" or value == "true" or value == "1" or value == kHighsOnString then
        bool_value = true
    elseif value == "f" or value == "false" or value == "0" or value == kHighsOffString then
        bool_value = false
    else
        return false
    end
    return true, bool_value
end

-- OptionStatus getOptionIndex(report_log_options, name, option_records, HighsInt& index): returns status, index
function H.getOptionIndex(report_log_options, name, option_records)
    local num_options = option_records.n
    for index = 0, num_options - 1 do
        if option_records[index].name == name then return OptionStatus.kOk, index end
    end
    return OptionStatus.kUnknownOption, num_options
end
local getOptionIndex = H.getOptionIndex

-- Two records have the same value pointer if they write the same field of the same table
local function hasDuplicateValuePointers(report_log_options, option_records, index)
    local option = option_records[index]
    for check_index = 0, option_records.n - 1 do
        if check_index ~= index and option_records[check_index].type == option.type then
            local check_option = option_records[check_index]
            if check_option.value == option.value and check_option.owner == option.owner then return true end
        end
    end
    return false
end

function H.checkOptions(report_log_options, option_records)
    local error_found = false
    local num_options = option_records.n
    for index = 0, num_options - 1 do
        local name = option_records[index].name
        local type = option_records[index].type
        -- Check that there are no other options with the same name
        for check_index = 0, num_options - 1 do
            if check_index ~= index then
                local check_name = option_records[check_index].name
                if check_name == name then error_found = true end
            end
        end
        if type == HighsOptionType.kBool then
            -- Check bool option
            if hasDuplicateValuePointers(report_log_options, option_records, index) then error_found = true end
        elseif type == HighsOptionType.kInt then
            -- Check HighsInt option
            local option = option_records[index]
            if H.checkOption(report_log_options, option) ~= OptionStatus.kOk then error_found = true end
            if hasDuplicateValuePointers(report_log_options, option_records, index) then error_found = true end
        elseif type == HighsOptionType.kDouble then
            -- Check double option
            local option = option_records[index]
            if H.checkOption(report_log_options, option) ~= OptionStatus.kOk then error_found = true end
            if hasDuplicateValuePointers(report_log_options, option_records, index) then error_found = true end
        elseif type == HighsOptionType.kString then
            -- Check string option
            if hasDuplicateValuePointers(report_log_options, option_records, index) then error_found = true end
        end
    end
    if error_found then return OptionStatus.kIllegalValue end
    return OptionStatus.kOk
end

-- OptionStatus checkOption(report_log_options, const OptionRecordInt& option);
-- OptionStatus checkOption(report_log_options, const OptionRecordDouble& option);
-- (the two only differ in what they log)
function H.checkOption(report_log_options, option)
    if option.lower_bound > option.upper_bound then return OptionStatus.kIllegalValue end
    if option.default_value < option.lower_bound or option.default_value > option.upper_bound then
        return OptionStatus.kIllegalValue
    end
    local value = option:get()
    if value < option.lower_bound or value > option.upper_bound then return OptionStatus.kIllegalValue end
    return OptionStatus.kOk
end

local function checkOptionValueString(report_log_options, option, value)
    -- Setting a string option. For some options only particular values
    -- are permitted, so check them
    if option.name == kPresolveString then
        if not H.optionOffChooseOnOk(report_log_options, option.name, value) and value ~= "mip" then
            return OptionStatus.kIllegalValue
        end
    elseif option.name == kSolverString then
        if not H.optionSolverOk(report_log_options, value) then return OptionStatus.kIllegalValue end
    elseif option.name == kMipLpSolverString then
        if not H.optionMipLpSolverOk(report_log_options, value) then return OptionStatus.kIllegalValue end
    elseif option.name == kMipIpmSolverString then
        if not H.optionMipIpmSolverOk(report_log_options, value) then return OptionStatus.kIllegalValue end
    elseif option.name == kParallelString then
        if not H.optionOffChooseOnOk(report_log_options, option.name, value) then return OptionStatus.kIllegalValue end
    elseif option.name == kRunCrossoverString then
        if not H.optionOffChooseOnOk(report_log_options, option.name, value) then return OptionStatus.kIllegalValue end
    elseif option.name == kRangingString then
        if not H.optionOffOnOk(report_log_options, option.name, value) then return OptionStatus.kIllegalValue end
    elseif option.name == kHipoParallelString then
        if not H.optionHipoParallelTypeOk(report_log_options, value) then return OptionStatus.kIllegalValue end
    elseif option.name == kHipoSystemString then
        if not H.optionHipoSystemOk(report_log_options, value) then return OptionStatus.kIllegalValue end
    elseif option.name == kHipoOrderingString then
        if not H.optionHipoOrderingOk(report_log_options, value) then return OptionStatus.kIllegalValue end
    elseif option.name == kHipoFactorString then
        if not H.optionHipoFactorOk(report_log_options, value) then return OptionStatus.kIllegalValue end
    end
    return OptionStatus.kOk
end

-- OptionStatus checkOptionValue(report_log_options, OptionRecordInt& option, const HighsInt value);
-- OptionStatus checkOptionValue(report_log_options, OptionRecordDouble& option, const double value);
-- OptionStatus checkOptionValue(report_log_options, OptionRecordString& option, const std::string& value);
function H.checkOptionValue(report_log_options, option, value)
    if option.type == HighsOptionType.kString then return checkOptionValueString(report_log_options, option, value) end
    if value < option.lower_bound then
        return OptionStatus.kIllegalValue
    elseif value > option.upper_bound then
        return OptionStatus.kIllegalValue
    end
    return OptionStatus.kOk
end
local checkOptionValue = H.checkOptionValue

-- OptionStatus setLocalOptionValue(OptionRecordBool& option, const bool value);
local function setLocalOptionValueBoolRecord(option, value)
    option:assignvalue(value)
    return OptionStatus.kOk
end

-- OptionStatus setLocalOptionValue(report_log_options, OptionRecordInt& option, const HighsInt value);
-- OptionStatus setLocalOptionValue(report_log_options, OptionRecordDouble& option, const double value);
local function setLocalOptionValueNumberRecord(report_log_options, option, value)
    local return_status = checkOptionValue(report_log_options, option, value)
    if return_status ~= OptionStatus.kOk then return return_status end
    option:assignvalue(value)
    return OptionStatus.kOk
end

-- void possibleLowerCaseOptionValue(const std::string& name, std::string& value): returns value
function H.possibleLowerCaseOptionValue(name, value)
    -- Don't convert values for file name options to lower case
    if name == kModelFileString or name == H.kReadBasisFileString or name == H.kWriteBasisFileString or
        name == kOptionsFileString or name == H.kWriteSolutionFileString or name == H.kWriteModelFileString or
        name == H.kWritePresolvedModelFileString or name == H.kWriteIisModelFileString or
        name == H.kReadSolutionFileString or name == kLogFileString or name == H.kMipImprovingSolutionFileString then
        return value
    end
    -- Transform other options to lower case
    return string_lower(value)
end

-- OptionStatus setLocalOptionValue(report_log_options, OptionRecordString& option, const std::string& value);
local function setLocalOptionValueStringRecord(report_log_options, option, value)
    local possible_lower_case_value = value
    -- Trim any leading and trailing spaces
    possible_lower_case_value = trimSpaces(possible_lower_case_value)
    -- Possibly convert to lower case - not done for file names
    possible_lower_case_value = H.possibleLowerCaseOptionValue(option.name, possible_lower_case_value)
    local return_status = checkOptionValue(report_log_options, option, possible_lower_case_value)
    if return_status ~= OptionStatus.kOk then return return_status end
    option:assignvalue(possible_lower_case_value)
    return OptionStatus.kOk
end

-- OptionStatus setLocalOptionValue(report_log_options, name, option_records, const bool value);
local function setLocalOptionValueBool(report_log_options, name, option_records, value)
    local status, index = getOptionIndex(report_log_options, name, option_records)
    if status ~= OptionStatus.kOk then return status end
    local type = option_records[index].type
    if type ~= HighsOptionType.kBool then return OptionStatus.kIllegalValue end
    return setLocalOptionValueBoolRecord(option_records[index], value)
end

-- OptionStatus setLocalOptionValue(report_log_options, name, option_records, const HighsInt value);
local function setLocalOptionValueInt(report_log_options, name, option_records, value)
    local status, index = getOptionIndex(report_log_options, name, option_records)
    if status ~= OptionStatus.kOk then return status end
    local type = option_records[index].type
    if type ~= HighsOptionType.kInt then
        if type == HighsOptionType.kDouble then
            -- Interpret integer as double
            local use_value = value
            return setLocalOptionValueNumberRecord(report_log_options, option_records[index], use_value)
        end
        return OptionStatus.kIllegalValue
    end
    return setLocalOptionValueNumberRecord(report_log_options, option_records[index], value)
end

-- OptionStatus setLocalOptionValue(report_log_options, name, option_records, const double value);
local function setLocalOptionValueDouble(report_log_options, name, option_records, value)
    local status, index = getOptionIndex(report_log_options, name, option_records)
    if status ~= OptionStatus.kOk then return status end
    local type = option_records[index].type
    if type ~= HighsOptionType.kDouble then return OptionStatus.kIllegalValue end
    return setLocalOptionValueNumberRecord(report_log_options, option_records[index], value)
end

-- OptionStatus setLocalOptionValue(report_log_options, name, HighsLogOptions& log_options, option_records,
--                                  const std::string& value);
local function setLocalOptionValueString(report_log_options, name, log_options, option_records, value_passed)
    -- Trim any leading and trailing spaces
    local value_trim = value_passed
    value_trim = trimSpaces(value_trim)
    local status, index = getOptionIndex(report_log_options, name, option_records)
    if status ~= OptionStatus.kOk then return status end
    local type = option_records[index].type
    if type == HighsOptionType.kBool then
        local return_status, value_bool = H.boolFromString(value_trim)
        if not return_status then return OptionStatus.kIllegalValue end
        return setLocalOptionValueBoolRecord(option_records[index], value_bool)
    elseif type == HighsOptionType.kInt then
        -- Check that the string only contains legitimate characters
        if not string_find(value_trim, kLegalIntegerCharacters) then return OptionStatus.kIllegalValue end
        -- sscanf(value_char, "%d%n", &value_int, &scanned_num_char): all the
        -- characters must have been scanned as an integer
        local converted_ok = string_find(value_trim, "^[%+%-]?%d+$") ~= nil
        if not converted_ok then return OptionStatus.kIllegalValue end
        local value_int = tonumber(value_trim)
        return setLocalOptionValueNumberRecord(report_log_options, option_records[index], value_int)
    elseif type == HighsOptionType.kDouble then
        -- Check that the string only contains legitimate characters -
        -- after handling +/- inf
        local value_double = 0
        value_trim = string_lower(value_trim)
        if value_trim == "inf" or value_trim == "+inf" then
            value_double = kHighsInf
        elseif value_trim == "-inf" then
            value_double = -kHighsInf
        else
            if not string_find(value_trim, kLegalDoubleCharacters) then return OptionStatus.kIllegalValue end
            value_double = atof(value_trim)
        end
        return setLocalOptionValueNumberRecord(report_log_options, option_records[index], value_double)
    else
        -- Setting a string option value
        if name == kLogFileString then
            local option = option_records[index]
            local original_log_file = option:get()
            if value_passed ~= original_log_file then
                -- Changing the name of the log file
                H.highsOpenLogFile(log_options, option_records, value_passed)
            end
        end
        if name == kModelFileString then
            -- Don't allow model filename to be changed - it's only an
            -- option so that reading of run-time options works
            return OptionStatus.kUnknownOption
        else
            return setLocalOptionValueStringRecord(report_log_options, option_records[index], value_passed)
        end
    end
end

-- The overloads of setLocalOptionValue (see the head of this file)
function H.setLocalOptionValue(report_log_options, name, a, b, c)
    if type(name) ~= "string" then
        if type(name) == "table" then
            -- (report_log_options, option, value)
            local option, value = name, a
            if option.type == HighsOptionType.kBool then return setLocalOptionValueBoolRecord(option, value) end
            if option.type == HighsOptionType.kString then
                return setLocalOptionValueStringRecord(report_log_options, option, value)
            end
            return setLocalOptionValueNumberRecord(report_log_options, option, value)
        end
        -- (OptionRecordBool& option, const bool value)
        return setLocalOptionValueBoolRecord(report_log_options, name)
    end
    if c ~= nil then return setLocalOptionValueString(report_log_options, name, a, b, c) end
    local option_records, value = a, b
    local value_type = type(value)
    if value_type == "boolean" then
        return setLocalOptionValueBool(report_log_options, name, option_records, value)
    elseif value_type == "number" then
        -- a whole number or an infinity is a HighsInt, any other number a double
        if value == math_floor(value) then
            return setLocalOptionValueInt(report_log_options, name, option_records, value)
        end
        return setLocalOptionValueDouble(report_log_options, name, option_records, value)
    end
    -- a string without the log options: as the overload for strings, with those of the report
    return setLocalOptionValueString(report_log_options, name, report_log_options, option_records, value)
end

function H.passLocalOptions(report_log_options, from_options, to_options)
    -- (Attempt to) set option value from the HighsOptions passed in
    local return_status
    local num_options = to_options.records.n
    -- Check all the option values before setting any of them - in case
    -- to_options are the main Highs options. Checks are only needed for
    -- HighsInt, double and string since bool values can't be illegal
    for index = 0, num_options - 1 do
        local type = to_options.records[index].type
        if type == HighsOptionType.kInt or type == HighsOptionType.kDouble or type == HighsOptionType.kString then
            local value = from_options.records[index]:get()
            return_status = checkOptionValue(report_log_options, to_options.records[index], value)
            if return_status ~= OptionStatus.kOk then return return_status end
        end
    end
    -- Checked from_options and found it to be OK, so set all the values
    for index = 0, num_options - 1 do
        local type = to_options.records[index].type
        local value = from_options.records[index]:get()
        if type == HighsOptionType.kBool then
            return_status = setLocalOptionValueBoolRecord(to_options.records[index], value)
            if return_status ~= OptionStatus.kOk then return return_status end
        elseif type == HighsOptionType.kInt or type == HighsOptionType.kDouble then
            return_status = setLocalOptionValueNumberRecord(report_log_options, to_options.records[index], value)
            if return_status ~= OptionStatus.kOk then return return_status end
        else
            return_status = setLocalOptionValueStringRecord(report_log_options, to_options.records[index], value)
            if return_status ~= OptionStatus.kOk then return return_status end
        end
    end
    return OptionStatus.kOk
end

-- The four overloads of getLocalOptionValues (see the head of this file)
function H.getLocalOptionValues(report_log_options, option, option_records, wanted_type)
    local status, index = getOptionIndex(report_log_options, option, option_records)
    if status ~= OptionStatus.kOk then return status end
    local type = option_records[index].type
    if wanted_type ~= nil and type ~= wanted_type then return OptionStatus.kIllegalValue end
    local option_record = option_records[index]
    if type == HighsOptionType.kBool or type == HighsOptionType.kString then
        return OptionStatus.kOk, option_record:get(), option_record.default_value
    end
    return OptionStatus.kOk, option_record:get(), option_record.lower_bound, option_record.upper_bound,
        option_record.default_value
end

-- OptionStatus getLocalOptionType(report_log_options, option, option_records, HighsOptionType* type):
-- returns status, type
function H.getLocalOptionType(report_log_options, option, option_records)
    local status, index = getOptionIndex(report_log_options, option, option_records)
    if status ~= OptionStatus.kOk then return status end
    return OptionStatus.kOk, option_records[index].type
end

function H.resetLocalOptions(option_records)
    local num_options = option_records.n
    for index = 0, num_options - 1 do
        local option = option_records[index]
        option:assignvalue(option.default_value)
    end
end

function H.writeOptionsToFile(file, log_options, option_records, report_only_deviations, file_type)
    if report_only_deviations == nil then report_only_deviations = false end
    if file_type == nil then file_type = H.HighsFileType.kFull end
    H.reportOptions(file, log_options, option_records, report_only_deviations, file_type)
    return HighsStatus.kOk
end

function H.reportOptions(file, log_options, option_records, report_only_deviations, file_type)
    if report_only_deviations == nil then report_only_deviations = false end
    if file_type == nil then file_type = H.HighsFileType.kFull end
    local num_options = option_records.n
    local not_md_or_full = file_type ~= H.HighsFileType.kMd and file_type ~= H.HighsFileType.kFull
    if file_type == H.HighsFileType.kMd then file:write("# [List of options](@id option-definitions)\n\n") end
    for index = 0, num_options - 1 do
        local skip = false
        if not_md_or_full then
            if option_records[index].name == kLogFileString then
                -- Default HiGHS log file name is "" so that deviations from it
                -- trigger opening the log file. However, it's unnecessary to
                -- report the deviation to kLogFileString, which is the default
                -- non-empty log file name in HighsRun.cpp
                if option_records[index]:get() == kHighsRunLogFile then skip = true end
            end
        end
        -- Only report non-advanced options
        if option_records[index].advanced then
            -- Possibly skip the advanced options when creating Md file
            if not kAdvancedInDocumentation then skip = true end
        end
        if not skip then H.reportOption(file, log_options, option_records[index], report_only_deviations, file_type) end
    end
end

local function reportLine(file, log_options, line)
    if file == H.stdout then
        H.highsLogUser(log_options, H.HighsLogType.kInfo, "%s", line)
    else
        file:write(line)
    end
end

-- void reportOption(FILE* file, const HighsLogOptions& log_options, const OptionRecordBool& option,
--                   const bool report_only_deviations, const HighsFileType file_type);
-- and the overloads for OptionRecordInt, OptionRecordDouble and OptionRecordString
function H.reportOption(file, log_options, option, report_only_deviations, file_type)
    local highsInsertMdEscapes, highsInsertMdId, highsBoolToString = H.highsInsertMdEscapes, H.highsInsertMdId,
        H.highsBoolToString
    local type = option.type
    local value = option:get()
    if type == HighsOptionType.kBool then
        if not report_only_deviations or option.default_value ~= value then
            if file_type == H.HighsFileType.kMd then
                file:write(string_format("## [%s](@id option-%s)\n- %s\n- Type: boolean\n- Default: \"%s\"\n\n",
                    highsInsertMdEscapes(option.name), highsInsertMdId(option.name),
                    highsInsertMdEscapes(option.description), highsBoolToString(option.default_value)))
            elseif file_type == H.HighsFileType.kFull then
                file:write(string_format("\n# %s\n", option.description))
                file:write(string_format("# [type: bool, advanced: %s, range: {false, true}, default: %s]\n",
                    highsBoolToString(option.advanced), highsBoolToString(option.default_value)))
                file:write(string_format("%s = %s\n", option.name, highsBoolToString(value)))
            else
                local line = H.highsFormatToString("Set option %s to %s\n", option.name, highsBoolToString(value))
                reportLine(file, log_options, line)
            end
        end
    elseif type == HighsOptionType.kInt then
        if not report_only_deviations or option.default_value ~= value then
            if file_type == H.HighsFileType.kMd then
                file:write(string_format(
                    "## [%s](@id option-%s)\n- %s\n- Type: integer\n- Range: {%d, %d}\n- Default: %d\n\n",
                    highsInsertMdEscapes(option.name), highsInsertMdId(option.name),
                    highsInsertMdEscapes(option.description), option.lower_bound, option.upper_bound,
                    option.default_value))
            elseif file_type == H.HighsFileType.kFull then
                file:write(string_format("\n# %s\n", option.description))
                file:write(string_format("# [type: integer, advanced: %s, range: {%d, %d}, default: %d]\n",
                    highsBoolToString(option.advanced), option.lower_bound, option.upper_bound, option.default_value))
                file:write(string_format("%s = %d\n", option.name, value))
            else
                local line = H.highsFormatToString("Set option %s to %d\n", option.name, value)
                reportLine(file, log_options, line)
            end
        end
    elseif type == HighsOptionType.kDouble then
        if not report_only_deviations or option.default_value ~= value then
            if file_type == H.HighsFileType.kMd then
                file:write(string_format(
                    "## [%s](@id option-%s)\n- %s\n- Type: double\n- Range: [%g, %g]\n- Default: %g\n\n",
                    highsInsertMdEscapes(option.name), highsInsertMdId(option.name),
                    highsInsertMdEscapes(option.description), option.lower_bound, option.upper_bound,
                    option.default_value))
            elseif file_type == H.HighsFileType.kFull then
                file:write(string_format("\n# %s\n", option.description))
                file:write(string_format("# [type: double, advanced: %s, range: [%g, %g], default: %g]\n",
                    highsBoolToString(option.advanced), option.lower_bound, option.upper_bound, option.default_value))
                file:write(string_format("%s = %g\n", option.name, value))
            else
                local line = H.highsFormatToString("Set option %s to %g\n", option.name, value)
                reportLine(file, log_options, line)
            end
        end
    else
        -- Don't report for the options file if writing to an options file
        -- Don't report options that can only be passed via the command line
        if option.name == kOptionsFileString then return end
        -- ToDo: are there others?
        if not report_only_deviations or option.default_value ~= value then
            if file_type == H.HighsFileType.kMd then
                file:write(string_format("## [%s](@id option-%s)\n- %s\n- Type: string\n- Default: \"%s\"\n\n",
                    highsInsertMdEscapes(option.name), highsInsertMdId(option.name),
                    highsInsertMdEscapes(option.description), option.default_value))
            elseif file_type == H.HighsFileType.kFull then
                file:write(string_format("\n# %s\n", option.description))
                file:write(string_format("# [type: string, advanced: %s, default: \"%s\"]\n",
                    highsBoolToString(option.advanced), option.default_value))
                file:write(string_format("%s = %s\n", option.name, value))
            else
                local line = H.highsFormatToString("Set option %s to \"%s\"\n", option.name, value)
                reportLine(file, log_options, line)
            end
        end
    end
end

function HighsOptions:setLogOptions()
    -- log_options.output_flag = &this->output_flag, and so on: the fields are read from these options
    local log_options = self.log_options
    log_options.options_ = self
    log_options.output_flag = nil
    log_options.log_to_console = nil
    log_options.log_dev_level = nil
end

-- (the warning is all it does)
function H.warnSolverInvalid(options, problem_type) end

function H.solverValidForLp(solver)
    return solver == kHighsChooseString or solver == kSimplexString or solver == kIpmString or solver == kIpxString or
        solver == kHipoString or solver == kPdlpString or solver == kHiPdlpString
end

function H.solverValidForMip(solver) return solver == kHighsChooseString end

function H.solverValidForQp(solver)
    return solver == kHighsChooseString or solver == kQpAsmString or solver == kIpmString or solver == kHipoString
end

function H.useIpm(solver) return solver == kIpmString or solver == kHipoString or solver == kIpxString end

function H.usePdlp(solver) return solver == kPdlpString or solver == kHiPdlpString end

function H.mayRequireDualPostsolve(options)
    if H.usePdlp(options.solver) then return true end
    if H.useIpm(options.solver) then
        if options.run_crossover == kHighsOffString then return true end
        if options.run_crossover == kHighsChooseString then return true end
        -- Currently if run_crossover is on, and crossover fails, then
        -- simplex is started, so basis postsolve will be used. If this
        -- policy changes and a primal-dual solution is found, then the
        -- following will be required
        --
        --    if (options->run_crossover == kHighsOnString) return true;
    end
    return false
end

function H.mayRequireBasisPostsolve(options)
    if H.usePdlp(options.solver) then return false end
    if H.useIpm(options.solver) and options.run_crossover == kHighsOffString then return false end
    return true
end

-- From highs/io/LoadOptions.{h,cpp}

H.HighsLoadOptionsStatus = { kError = -1, kOk = 0, kEmpty = 1 }
local HighsLoadOptionsStatus = H.HighsLoadOptionsStatus

-- For extended options to be parsed from a file. Assuming options file is
-- specified.
function H.loadOptionsFromFile(report_log_options, options, filename)
    if #filename == 0 then return HighsLoadOptionsStatus.kEmpty end
    local line, option, value
    local line_count = 0
    -- loadOptionsFromFile needs its own non-chars string since the
    -- default setting in io/stringutil.h excludes \" and \' that can
    -- appear in an MPS name - the only other place where trim() is used
    -- (trimNonChars: "\t\n\v\f\r\"\' ")
    local text = H.readFile and H.readFile(filename)
    if text then
        -- while (file.good()) getline(file, line): the lines between the
        -- newlines, and what follows the last newline (often nothing)
        local position = 1
        local length = #text
        while position <= length + 1 do
            local newline = string_find(text, "\n", position, true)
            if newline then
                line = string_sub(text, position, newline - 1)
                position = newline + 1
            else
                line = string_sub(text, position)
                position = length + 2
            end
            line_count = line_count + 1
            local non_space = string_find(line, "[^ ]")
            if not (#line == 0 or string_sub(line, 1, 1) == "#" or non_space == nil) then
                local equals = string_find(line, "=", 1, true)
                -- (equals is one more than the C++ position)
                if equals == nil or equals >= #line then return HighsLoadOptionsStatus.kError end
                option = string_sub(line, 1, equals - 1)
                value = string_sub(line, equals + 1)
                option = trimNonChars(option)
                value = trimNonChars(value)
                if setLocalOptionValueString(report_log_options, option, options.log_options, options.records, value) ~=
                    OptionStatus.kOk then
                    return HighsLoadOptionsStatus.kError
                end
            end
        end
    else
        return HighsLoadOptionsStatus.kError
    end
    return HighsLoadOptionsStatus.kOk
end
