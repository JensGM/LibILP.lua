-- NOT FROM HiGHS. Checks written for the port of package 5a: the support code of the `Highs` class
-- (lp_data/HighsOptions, HighsInfo, HighsLpUtils, HighsSolution, HighsModelUtils, HighsCallback,
-- HighsCallbackStruct, HighsRunData, HighsDebug, model/HighsHessianUtils, util/HighsSparseVectorSum,
-- io/HighsIO). HiGHS's own tests of this code (TestOptions, TestInfo, TestLpValidation,
-- TestCheckSolution, TestRunData, TestCallbacks) drive it through the `Highs` class, which comes in
-- the second half of package 5: these cases call the same functions directly, and compare with
-- values worked out by hand, taken from the HiGHS source, or given by the reference solver
-- (highspy 1.16.0: the option defaults and types, the solution of the small LP).
--
-- This file also loads the package's source files. Two ported files only wait for names this
-- package sets and do not load its files themselves: TestHighsHessian (H.assessHessian,
-- H.okHessianDiagonal, H.extractTriangularHessian, H.HighsOptions) and the log-callback case of
-- TestIO (H.HighsLogOptions, H.highsLogUser, H.highsLogDev). Their names are spelled out here so
-- that `luajit tests/ported.lua TestHighsHessian` (or TestIO) loads this file too.
local H = dofile("tests/load.lua")("lp_data/HConst", "lp_data/HighsStatus", "lp_data/HStruct", "util/HighsCDouble",
    "util/HighsHash", "util/HighsHashTree", "util/HighsRandom", "util/HighsIntegers", "util/HighsSort", "util/HSet",
    "util/HighsRbTree", "util/HighsUtils", "util/HighsMatrixUtils", "util/HighsSparseMatrix", "lp_data/HighsLp",
    "model/HighsHessian", "model/HighsModel",
    -- the factorisation (package 3), which accommodateAlienBasis of lp_data/HighsSolution uses
    "util/HVector", "util/HFactor",
    -- package 5a, in its load order
    "lp_data/HighsCallbackStruct", "lp_data/HighsCallback", "io/HighsIO", "lp_data/HighsOptions",
    "lp_data/HighsInfo", "lp_data/HighsRunData", "model/HighsHessianUtils", "util/HighsSparseVectorSum",
    "lp_data/HighsLpUtils", "lp_data/HighsSolution", "lp_data/HighsModelUtils", "lp_data/HighsDebug")

-- C's stdout, for the port (the game has none): what HiGHS prints to the console goes here.
H.stdout = io.stdout

local vec, vecNew, vecCopy, vecEqual, vecPush = H.vec, H.vecNew, H.vecCopy, H.vecEqual, H.vecPush
local HighsStatus, MatrixFormat, ObjSense = H.HighsStatus, H.MatrixFormat, H.ObjSense
local HighsVarType, HighsBasisStatus = H.HighsVarType, H.HighsBasisStatus
local HighsOptionType, HighsInfoType = H.HighsOptionType, H.HighsInfoType
local HighsLogType = H.HighsLogType
local OptionStatus = H.OptionStatus
local kHighsInf = H.kHighsInf
local inf = math.huge

--------------------------------------------------------------------------
-- helpers
--------------------------------------------------------------------------

-- A C++ copy of a struct, as the ported tests make it: a deep copy, metatables kept.
local function copy(value, seen)
    if type(value) ~= "table" then return value end
    seen = seen or {}
    if seen[value] then return seen[value] end
    local result = {}
    seen[value] = result
    for k, v in pairs(value) do result[k] = copy(v, seen) end
    return setmetatable(result, getmetatable(value))
end

-- Runs fn with H.readFile answering `text` for `path` (the port reads files through H.readFile).
local function withFile(path, text, fn)
    local readFile = H.readFile
    H.readFile = function(asked) if asked == path then return text end return nil end
    local ok, problem = pcall(fn)
    H.readFile = readFile
    if not ok then error(problem, 0) end
end

local function near(a, b, tolerance) return math.abs(a - b) <= (tolerance or 1e-9) end

--------------------------------------------------------------------------
-- io/HighsIO
--------------------------------------------------------------------------

TEST_CASE("5a-io-strings", "[package5a][highs_io]", function()
    -- highsDoubleToString: the number of significant digits follows the tolerance
    REQUIRE(H.highsDoubleToString(0, 1e-13) == "0")
    REQUIRE(H.highsDoubleToString(1.5, 1e-13) == "1.5")
    REQUIRE(H.highsDoubleToString(-2, 1e-13) == "-2")
    REQUIRE(H.highsDoubleToString(1 / 3, 1e-13) == "0.3333333333333")
    REQUIRE(H.highsDoubleToString(1e-14, 1e-13) == "0")
    REQUIRE(H.highsDoubleToString(123456.75, 1e-13) == "123456.75")
    REQUIRE(H.highsDoubleToString(kHighsInf, 1e-13) == "inf")
    REQUIRE(H.highsDoubleToString(-kHighsInf, 1e-13) == "-inf")
    REQUIRE(H.highsDoubleToString(0.1, 1e-15) == "0.1")
    REQUIRE(H.highsDoubleToString(1 / 3, 1e-15) == "0.333333333333333")
    -- highsGapToString: a gap of 12.345% to the tolerance max(min(1e-2, 1e-1 gap), 1e-6)
    REQUIRE(H.highsGapToString(0.12345) == "12.35")
    REQUIRE(H.highsGapToString(0) == "0")

    REQUIRE(H.highsBoolToString(true) == "true")
    REQUIRE(H.highsBoolToString(false) == "false")
    REQUIRE(H.highsBoolToString(true, 1) == "T")
    REQUIRE(H.highsBoolToString(false, 1) == "F")
    REQUIRE(H.highsBoolToString(true, 5) == " true")
    REQUIRE(H.highsBoolToString(true, -5) == "true ")
    REQUIRE(H.highsBoolToString(false, 5) == "false")
    REQUIRE(H.highsIntToPlural(1) == "" and H.highsIntToPlural(2) == "s")
    REQUIRE(H.highsIntToPlural(1, true) == "y" and H.highsIntToPlural(0, true) == "ies")
    REQUIRE(H.highsIntToBe(1) == "is" and H.highsIntToBe(3) == "are")
    REQUIRE(H.highsInsertMdEscapes("mip_rel_gap") == "mip\\_rel\\_gap")
    REQUIRE(H.highsInsertMdId("mip_rel_gap") == "mip-rel-gap")
    REQUIRE(H.highsFormatToString("%s has %d entries (%g)\n", "x", 3, 0.5) == "x has 3 entries (0.5)\n")
    REQUIRE(#H.highsFormatToString(string.rep("x", 3000)) == H.kIoBufferSize - 1)
    REQUIRE(H.getFilenameExt("model.mps") == "mps")
    REQUIRE(H.getFilenameExt("a.b/model.sol.gz") == "gz")
    REQUIRE(H.getFilenameExt("model") == "")
    REQUIRE(H.kIoBufferSize == 1024)
    REQUIRE(H.HighsFileType.kMinimal == 0 and H.HighsFileType.kFull == 1 and H.HighsFileType.kMps == 2 and
        H.HighsFileType.kLp == 3 and H.HighsFileType.kMd == 4)
    REQUIRE(H.kHighsLogDevLevelNone == 0 and H.kHighsLogDevLevelInfo == 1 and H.kHighsLogDevLevelDetailed == 2 and
        H.kHighsLogDevLevelVerbose == 3 and H.kHighsLogDevLevelMin == 0 and H.kHighsLogDevLevelMax == 3)
end)

TEST_CASE("5a-io-log-options", "[package5a][highs_io]", function()
    local log_options = H.HighsLogOptions.new()
    REQUIRE(log_options.log_stream == nil)
    REQUIRE(log_options.output_flag == nil)
    REQUIRE(log_options.log_to_console == nil)
    REQUIRE(log_options.log_dev_level == nil)
    REQUIRE(log_options.user_log_callback == nil)
    REQUIRE(log_options.user_callback == nil)
    REQUIRE(log_options.user_callback_active == false)

    local got = {}
    log_options.output_flag = true
    log_options.log_to_console = false
    log_options.log_dev_level = H.kHighsLogDevLevelNone
    log_options.user_log_callback = function(log_type, message, data) got[#got + 1] = { log_type, message, data } end
    log_options.user_log_callback_data = 42

    H.highsLogUser(log_options, HighsLogType.kInfo, "%d rows and %s\n", 3, "cols")
    REQUIRE(#got == 1)
    REQUIRE(got[1][1] == HighsLogType.kInfo and got[1][2] == "3 rows and cols\n" and got[1][3] == 42)
    -- warnings and errors are prefixed
    H.highsLogUser(log_options, HighsLogType.kWarning, "careful\n")
    REQUIRE(got[2][2] == "WARNING: careful\n")
    H.highsLogUser(log_options, HighsLogType.kError, "bad\n")
    REQUIRE(got[3][2] == "ERROR:   bad\n")
    -- nothing for development messages at level 0
    H.highsLogDev(log_options, HighsLogType.kInfo, "dev\n")
    REQUIRE(#got == 3)
    log_options.log_dev_level = H.kHighsLogDevLevelInfo
    H.highsLogDev(log_options, HighsLogType.kInfo, "dev\n")
    REQUIRE(#got == 4 and got[4][2] == "dev\n")
    H.highsLogDev(log_options, HighsLogType.kDetailed, "detail\n")
    H.highsLogDev(log_options, HighsLogType.kVerbose, "verbose\n")
    REQUIRE(#got == 4)
    log_options.log_dev_level = H.kHighsLogDevLevelDetailed
    H.highsLogDev(log_options, HighsLogType.kDetailed, "detail\n")
    H.highsLogDev(log_options, HighsLogType.kVerbose, "verbose\n")
    REQUIRE(#got == 5)
    -- a long message is cut to the buffer
    H.highsLogUser(log_options, HighsLogType.kInfo, string.rep("H", 5000))
    REQUIRE(#got[6][2] == H.kIoBufferSize - 1)
    -- nothing at all without output_flag
    log_options.output_flag = false
    H.highsLogUser(log_options, HighsLogType.kInfo, "quiet\n")
    H.highsLogDev(log_options, HighsLogType.kInfo, "quiet\n")
    REQUIRE(#got == 6)

    -- the callback of the Highs class: called with kCallbackLogging and the type in data_out
    local seen = {}
    local other = H.HighsLogOptions.new()
    other.output_flag = true
    other.log_to_console = false
    other.log_dev_level = 0
    other.user_callback = function(callback_type, message, data_out, data_in, user_data)
        seen[#seen + 1] = { callback_type, message, data_out.log_type, data_in, user_data }
    end
    other.user_callback_data = "mine"
    -- not active: nowhere to log to
    H.highsLogUser(other, HighsLogType.kInfo, "one\n")
    REQUIRE(#seen == 0)
    other.user_callback_active = true
    H.highsLogUser(other, HighsLogType.kWarning, "two\n")
    REQUIRE(#seen == 1)
    REQUIRE(seen[1][1] == H.kCallbackLogging and seen[1][2] == "WARNING: two\n" and
        seen[1][3] == HighsLogType.kWarning and seen[1][4] == nil and seen[1][5] == "mine")

    -- a log stream is written to (anything with write); the console is H.stdout
    local written = {}
    local stream = { write = function(_, text) written[#written + 1] = text end }
    local third = H.HighsLogOptions.new()
    third.output_flag = true
    third.log_to_console = false
    third.log_dev_level = 0
    third.log_stream = stream
    H.highsLogUser(third, HighsLogType.kError, "to %s\n", "file")
    REQUIRE(table.concat(written) == "ERROR:   to file\n")
    written = {}
    H.highsFprintfString(stream, third, "direct\n")
    REQUIRE(table.concat(written) == "direct\n")
    H.highsFprintfString(nil, third, "nowhere\n")

    log_options:clear()
    REQUIRE(log_options.output_flag == nil and log_options.user_log_callback == nil and
        log_options.user_log_callback_data == nil and log_options.user_callback_active == false)
end)

TEST_CASE("5a-io-fopen", "[package5a][highs_io]", function()
    -- H.fopen is the port's fopen for writing: a stream that ends in H.writeFile
    local files = {}
    local readFile, writeFile = H.readFile, H.writeFile
    H.readFile = function(path) return files[path] end
    H.writeFile = function(path, text) files[path] = text return true end
    local ok, problem = pcall(function()
        local file = H.fopen("a.txt", "w")
        REQUIRE(file ~= nil)
        REQUIRE(files["a.txt"] == "")
        file:write("one\n")
        file:write("two", "\n")
        file:close()
        REQUIRE(files["a.txt"] == "one\ntwo\n")
        file = H.fopen("a.txt", "a")
        file:write("three\n")
        file:flush()
        REQUIRE(files["a.txt"] == "one\ntwo\nthree\n")
        file:close()
        file = H.fopen("a.txt", "w")
        file:close()
        REQUIRE(files["a.txt"] == "")
        H.writeFile = function() return false end
        REQUIRE(H.fopen("b.txt", "w") == nil)
        H.writeFile = nil
        REQUIRE(H.fopen("b.txt", "w") == nil)
    end)
    H.readFile, H.writeFile = readFile, writeFile
    if not ok then error(problem, 0) end
end)

--------------------------------------------------------------------------
-- lp_data/HighsOptions
--------------------------------------------------------------------------

-- Every option of HiGHS 1.16.0: name, type, advanced, default and, for the numbers, lower and upper
-- bound, in the order of HighsOptions.h. The types and the defaults are those the reference solver
-- reports (highspy: getOptionType, getOptionValue); "advanced" and the bounds are read off
-- HighsOptions.h (initRecords), with the constants replaced by their values.
local T = H.HighsOptionType
local expected_options = {
    { "presolve", T.kString, false, "choose" },
    { "solver", T.kString, false, "choose" },
    { "parallel", T.kString, false, "choose" },
    { "threads", T.kInt, false, 0, 0, 2147483647 },
    { "run_crossover", T.kString, false, "on" },
    { "time_limit", T.kDouble, false, inf, 0, inf },
    { "ranging", T.kString, false, "off" },
    { "infinite_cost", T.kDouble, false, 1e+20, 1000000000000000.0, inf },
    { "infinite_bound", T.kDouble, false, 1e+20, 1000000000000000.0, inf },
    { "small_matrix_value", T.kDouble, false, 1e-09, 1e-12, inf },
    { "large_matrix_value", T.kDouble, false, 1000000000000000.0, 1.0, inf },
    { "kkt_tolerance", T.kDouble, false, 1e-07, 1e-10, inf },
    { "primal_feasibility_tolerance", T.kDouble, false, 1e-07, 1e-10, inf },
    { "dual_feasibility_tolerance", T.kDouble, false, 1e-07, 1e-10, inf },
    { "primal_residual_tolerance", T.kDouble, false, 1e-07, 1e-10, inf },
    { "dual_residual_tolerance", T.kDouble, false, 1e-07, 1e-10, inf },
    { "optimality_tolerance", T.kDouble, false, 1e-07, 1e-10, inf },
    { "objective_bound", T.kDouble, false, inf, -inf, inf },
    { "objective_target", T.kDouble, false, -inf, -inf, inf },
    { "random_seed", T.kInt, false, 0, 0, 2147483647 },
    { "user_objective_scale", T.kInt, false, 0, -2147483647, 2147483647 },
    { "user_bound_scale", T.kInt, false, 0, -2147483647, 2147483647 },
    { "highs_debug_level", T.kInt, true, 0, 0, 3 },
    { "highs_analysis_level", T.kInt, true, 0, 0, 511 },
    { "simplex_strategy", T.kInt, false, 1, 0, 4 },
    { "simplex_scale_strategy", T.kInt, false, 2, 0, 4 },
    { "simplex_crash_strategy", T.kInt, true, 0, 0, 9 },
    { "simplex_dual_edge_weight_strategy", T.kInt, false, -1, -1, 2 },
    { "simplex_primal_edge_weight_strategy", T.kInt, false, -1, -1, 2 },
    { "simplex_iteration_limit", T.kInt, false, 2147483647, 0, 2147483647 },
    { "simplex_update_limit", T.kInt, false, 5000, 0, 2147483647 },
    { "simplex_min_concurrency", T.kInt, true, 1, 1, 8 },
    { "simplex_max_concurrency", T.kInt, false, 8, 1, 8 },
    { "output_flag", T.kBool, false, true },
    { "log_to_console", T.kBool, false, true },
    { "timeless_log", T.kBool, true, false },
    { "log_file", T.kString, false, "" },
    { "write_model_to_file", T.kBool, false, false },
    { "write_presolved_model_to_file", T.kBool, false, false },
    { "write_solution_to_file", T.kBool, false, false },
    { "write_solution_style", T.kInt, false, 0, -1, 5 },
    { "glpsol_cost_row_location", T.kInt, false, 0, -2, 2147483647 },
    { "icrash", T.kBool, true, false },
    { "icrash_dualize", T.kBool, true, false },
    { "icrash_strategy", T.kString, true, "ICA" },
    { "icrash_starting_weight", T.kDouble, true, 0.001, 1e-10, 1e+50 },
    { "icrash_iterations", T.kInt, true, 30, 0, 200 },
    { "icrash_approx_iter", T.kInt, true, 50, 0, 100 },
    { "icrash_exact", T.kBool, true, false },
    { "icrash_breakpoints", T.kBool, true, false },
    { "read_solution_file", T.kString, false, "" },
    { "read_basis_file", T.kString, false, "" },
    { "write_model_file", T.kString, false, "" },
    { "solution_file", T.kString, false, "" },
    { "write_basis_file", T.kString, false, "" },
    { "write_presolved_model_file", T.kString, false, "" },
    { "write_iis_model_file", T.kString, false, "" },
    { "presolve_mode", T.kInt, false, 0, 0, 3 },
    { "mip_detect_symmetry", T.kBool, false, true },
    { "mip_allow_restart", T.kBool, false, true },
    { "mip_max_nodes", T.kInt, false, 2147483647, 0, 2147483647 },
    { "mip_max_stall_nodes", T.kInt, false, 2147483647, 0, 2147483647 },
    { "mip_max_start_nodes", T.kInt, false, 500, 0, 2147483647 },
    { "mip_improving_solution_save", T.kBool, false, false },
    { "mip_improving_solution_report_sparse", T.kBool, false, false },
    { "mip_improving_solution_file", T.kString, false, "" },
    { "mip_root_presolve_only", T.kBool, false, false },
    { "mip_lifting_for_probing", T.kInt, false, -1, -1, 2147483647 },
    { "mip_max_leaves", T.kInt, false, 2147483647, 0, 2147483647 },
    { "mip_max_improving_sols", T.kInt, false, 2147483647, 1, 2147483647 },
    { "mip_lp_age_limit", T.kInt, false, 10, 0, 32767 },
    { "mip_pool_age_limit", T.kInt, false, 30, 0, 1000 },
    { "mip_pool_soft_limit", T.kInt, false, 10000, 1, 2147483647 },
    { "mip_pscost_minreliable", T.kInt, false, 8, 0, 2147483647 },
    { "mip_min_cliquetable_entries_for_parallelism", T.kInt, false, 100000, 0, 2147483647 },
    { "mip_report_level", T.kInt, true, 1, 0, 2 },
    { "mip_feasibility_tolerance", T.kDouble, false, 1e-06, 1e-10, inf },
    { "mip_heuristic_effort", T.kDouble, false, 0.05, 0.0, 1.0 },
    { "mip_heuristic_run_feasibility_jump", T.kBool, false, true },
    { "mip_heuristic_run_rins", T.kBool, false, true },
    { "mip_heuristic_run_rens", T.kBool, false, true },
    { "mip_heuristic_run_root_reduced_cost", T.kBool, false, true },
    { "mip_heuristic_run_zi_round", T.kBool, false, false },
    { "mip_heuristic_run_shifting", T.kBool, false, false },
    { "mip_allow_cut_separation_at_nodes", T.kBool, false, true },
    { "mip_rel_gap", T.kDouble, false, 0.0001, 0.0, inf },
    { "mip_abs_gap", T.kDouble, false, 1e-06, 0.0, inf },
    { "mip_min_logging_interval", T.kDouble, false, 5.0, 0, inf },
    { "mip_lp_solver", T.kString, false, "choose" },
    { "mip_ipm_solver", T.kString, false, "choose" },
    { "ipm_optimality_tolerance", T.kDouble, false, 1e-08, 1e-12, inf },
    { "mip_search_simulate_concurrency", T.kBool, false, false },
    { "ipm_iteration_limit", T.kInt, false, 2147483647, 0, 2147483647 },
    { "hipo_system", T.kString, false, "choose" },
    { "hipo_parallel_type", T.kString, false, "choose" },
    { "hipo_parallel_force", T.kInt, false, 0, 0, 1023 },
    { "hipo_parallel_forbid", T.kInt, false, 0, 0, 1023 },
    { "hipo_ordering", T.kString, false, "choose" },
    { "hipo_factor", T.kString, false, "choose" },
    { "hipo_block_size", T.kInt, false, 128, 0, 2147483647 },
    { "hipo_serial_blas", T.kBool, false, true },
    { "pdlp_iteration_limit", T.kInt, false, 2147483647, 0, 2147483647 },
    { "pdlp_scaling_mode", T.kInt, false, 5, 0, 7 },
    { "pdlp_ruiz_iterations", T.kInt, false, 10, 0, 2147483647 },
    { "pdlp_restart_strategy", T.kInt, false, 2, 0, 3 },
    { "pdlp_cupdlpc_restart_method", T.kInt, false, 1, 0, 2 },
    { "pdlp_step_size_strategy", T.kInt, false, 1, 0, 3 },
    { "pdlp_optimality_tolerance", T.kDouble, false, 1e-07, 1e-10, inf },
    { "test_qp_oracle", T.kBool, false, false },
    { "qp_allow_hot_start", T.kBool, false, false },
    { "qp_iteration_limit", T.kInt, false, 2147483647, 0, 2147483647 },
    { "qp_nullspace_limit", T.kInt, false, 4000, 0, 2147483647 },
    { "qp_regularization_value", T.kDouble, false, 1e-07, 0, inf },
    { "iis_strategy", T.kInt, false, 0, 0, 31 },
    { "iis_time_limit", T.kDouble, false, inf, 0, inf },
    { "blend_multi_objectives", T.kBool, false, true },
    { "log_dev_level", T.kInt, true, 0, 0, 3 },
    { "log_githash", T.kBool, true, true },
    { "solve_relaxation", T.kBool, true, false },
    { "allow_unbounded_or_infeasible", T.kBool, true, false },
    { "use_implied_bounds_from_presolve", T.kBool, true, false },
    { "lp_presolve_requires_basis_postsolve", T.kBool, true, true },
    { "mps_parser_type_free", T.kBool, true, true },
    { "use_warm_start", T.kBool, true, true },
    { "write_matrix_image", T.kBool, true, false },
    { "write_hessian_image", T.kBool, true, false },
    { "keep_n_rows", T.kInt, true, -1, -1, 1 },
    { "cost_scale_factor", T.kInt, true, 0, -20, 20 },
    { "allowed_matrix_scale_factor", T.kInt, true, 20, 0, 30 },
    { "allowed_cost_scale_factor", T.kInt, true, 0, 0, 20 },
    { "ipx_dualize_strategy", T.kInt, true, 2, -1, 3 },
    { "simplex_dualize_strategy", T.kInt, true, -1, -1, 1 },
    { "simplex_permute_strategy", T.kInt, true, -1, -1, 1 },
    { "max_dual_simplex_cleanup_level", T.kInt, true, 1, 0, 2147483647 },
    { "max_dual_simplex_phase1_cleanup_level", T.kInt, true, 2, 0, 2147483647 },
    { "simplex_price_strategy", T.kInt, true, 3, 0, 3 },
    { "simplex_unscaled_solution_strategy", T.kInt, true, 1, 0, 2 },
    { "no_unnecessary_rebuild_refactor", T.kBool, true, true },
    { "rebuild_refactor_solution_error_tolerance", T.kDouble, true, 1e-08, -inf, inf },
    { "dual_steepest_edge_weight_error_tolerance", T.kDouble, true, inf, 0.0, inf },
    { "dual_steepest_edge_weight_log_error_threshold", T.kDouble, true, 10.0, 1.0, inf },
    { "dual_simplex_cost_perturbation_multiplier", T.kDouble, true, 1.0, 0.0, inf },
    { "primal_simplex_bound_perturbation_multiplier", T.kDouble, true, 1.0, 0.0, inf },
    { "dual_simplex_pivot_growth_tolerance", T.kDouble, true, 1e-09, 1e-12, inf },
    { "presolve_pivot_threshold", T.kDouble, true, 0.01, 0.0008, 0.5 },
    { "presolve_reduction_limit", T.kInt, true, -1, -1, 2147483647 },
    { "restart_presolve_reduction_limit", T.kInt, true, -1, -1, 2147483647 },
    { "presolve_rule_off", T.kInt, true, 0, 0, 2147483647 },
    { "presolve_rule_test", T.kInt, true, 0, 0, 23 },
    { "presolve_rule_logging", T.kBool, true, false },
    { "presolve_remove_slacks", T.kBool, true, false },
    { "presolve_fm_obj_reformulation", T.kBool, true, false },
    { "presolve_substitution_maxfillin", T.kInt, true, 10, 0, 2147483647 },
    { "factor_pivot_threshold", T.kDouble, true, 0.1, 0.0008, 0.5 },
    { "factor_pivot_tolerance", T.kDouble, true, 1e-10, 0, 1.0 },
    { "start_crossover_tolerance", T.kDouble, true, 1e-08, 1e-12, inf },
    { "use_original_HFactor_logic", T.kBool, true, true },
    { "less_infeasible_DSE_check", T.kBool, true, true },
    { "less_infeasible_DSE_choose_row", T.kBool, true, true },
    { "run_centring", T.kBool, true, false },
    { "max_centring_steps", T.kInt, true, 5, 0, 2147483647 },
    { "centring_ratio_tolerance", T.kDouble, true, 100.0, 0, inf },
}

TEST_CASE("5a-options-records", "[package5a][highs_options]", function()
    local options = H.HighsOptions.new()
    local records = options.records
    REQUIRE(records.n == #expected_options)
    REQUIRE(records.n == 162)
    local first_advanced
    for index, expected in ipairs(expected_options) do
        local name, option_type, advanced, default, lower, upper = unpack(expected, 1, 6)
        local record = records[index - 1]
        REQUIRE(record.name == name, name)
        REQUIRE(record.type == option_type, name)
        REQUIRE(record.advanced == advanced, name)
        REQUIRE(type(record.description) == "string" and #record.description > 0, name)
        if advanced and name == "log_dev_level" then first_advanced = index - 1 end
        -- the value is a field of the options
        REQUIRE(options[name] == default or near(options[name], default, 1e-15 * math.abs(default)), name)
        local status, found = H.getOptionIndex(options.log_options, name, records)
        REQUIRE(status == OptionStatus.kOk and found == index - 1, name)
        local got_type
        status, got_type = H.getLocalOptionType(options.log_options, name, records)
        REQUIRE(status == OptionStatus.kOk and got_type == option_type, name)
        if option_type == T.kBool or option_type == T.kString then
            local current, default_value
            status, current, default_value = H.getLocalOptionValues(options.log_options, name, records)
            REQUIRE(status == OptionStatus.kOk, name)
            REQUIRE(current == default and default_value == default, name)
            REQUIRE(type(current) == (option_type == T.kBool and "boolean" or "string"), name)
        else
            local current, min_value, max_value, default_value
            status, current, min_value, max_value, default_value =
                H.getLocalOptionValues(options.log_options, name, records)
            REQUIRE(status == OptionStatus.kOk, name)
            REQUIRE(current == default_value, name)
            REQUIRE(near(default_value, default, 1e-15 * math.abs(default)) or default_value == default, name)
            REQUIRE(min_value == lower or near(min_value, lower, 1e-15 * math.abs(lower)), name)
            REQUIRE(max_value == upper, name)
            if option_type == T.kInt then
                REQUIRE(current == math.floor(current), name)
            end
        end
    end
    -- the options a user sets are those before the advanced ones
    REQUIRE(options.num_user_settable_options_ == first_advanced)
    REQUIRE(options.num_user_settable_options_ == 116)
    REQUIRE(H.checkOptions(options.log_options, records) == OptionStatus.kOk)

    -- a few defaults, straight from the reference solver
    REQUIRE(options.primal_feasibility_tolerance == 1e-7)
    REQUIRE(options.dual_feasibility_tolerance == 1e-7)
    REQUIRE(options.mip_feasibility_tolerance == 1e-6)
    REQUIRE(options.mip_rel_gap == 1e-4)
    REQUIRE(options.mip_abs_gap == 1e-6)
    REQUIRE(options.infinite_bound == 1e20 and options.infinite_cost == 1e20)
    REQUIRE(options.small_matrix_value == 1e-9 and options.large_matrix_value == 1e15)
    REQUIRE(options.time_limit == kHighsInf)
    REQUIRE(options.objective_bound == kHighsInf and options.objective_target == -kHighsInf)
    REQUIRE(options.presolve == "choose" and options.solver == "choose" and options.parallel == "choose")
    REQUIRE(options.run_crossover == "on" and options.ranging == "off")
    REQUIRE(options.simplex_strategy == 1 and options.simplex_scale_strategy == 2)
    REQUIRE(options.output_flag == true and options.log_to_console == true and options.log_dev_level == 0)
    REQUIRE(options.mip_max_nodes == H.kHighsIInf and options.simplex_iteration_limit == H.kHighsIInf)
    REQUIRE(options.threads == 0 and options.random_seed == 0)

    -- derived values
    REQUIRE(options:getMipPrimalFeasibilityTolerance() == 1e-6)
    REQUIRE(near(options:getMipDualFeasibilityTolerance(), 1e-7, 1e-20))

    -- the log options see the three options they point to in HiGHS
    REQUIRE(options.log_options.output_flag == true)
    REQUIRE(options.log_options.log_to_console == true)
    REQUIRE(options.log_options.log_dev_level == 0)
    options.output_flag = false
    options.log_dev_level = 2
    REQUIRE(options.log_options.output_flag == false)
    REQUIRE(options.log_options.log_dev_level == 2)

    -- the names HiGHS has constants for
    REQUIRE(H.kPresolveString == "presolve" and H.kSolverString == "solver" and H.kParallelString == "parallel")
    REQUIRE(H.kRunCrossoverString == "run_crossover" and H.kTimeLimitString == "time_limit")
    REQUIRE(H.kModelFileString == "model_file" and H.kOptionsFileString == "options_file")
    REQUIRE(H.kLogFileString == "log_file" and H.kRangingString == "ranging")
    REQUIRE(H.kSimplexString == "simplex" and H.kIpmString == "ipm" and H.kHipoString == "hipo")
    REQUIRE(H.kIpxString == "ipx" and H.kPdlpString == "pdlp" and H.kQpAsmString == "qpasm")
    REQUIRE(H.kHiPdlpString == "hipdlp")
    REQUIRE(H.kMipLpSolverString == "mip_lp_solver" and H.kMipIpmSolverString == "mip_ipm_solver")
    REQUIRE(H.kHipoSystemString == "hipo_system" and H.kHipoParallelString == "hipo_parallel_type")
    REQUIRE(H.kHipoOrderingString == "hipo_ordering" and H.kHipoFactorString == "hipo_factor")
    REQUIRE(H.kKeepNRowsDeleteRows == -1 and H.kKeepNRowsDeleteEntries == 0 and H.kKeepNRowsKeepRows == 1)
    REQUIRE(OptionStatus.kOk == 0 and OptionStatus.kUnknownOption == 1 and OptionStatus.kIllegalValue == 2)
end)

TEST_CASE("5a-options-set-get", "[package5a][highs_options]", function()
    local options = H.HighsOptions.new()
    options.output_flag = false
    local log, records = options.log_options, options.records
    local set, get = H.setLocalOptionValue, H.getLocalOptionValues
    local status, value

    -- bool
    REQUIRE(set(log, "mps_parser_type_free", records, true) == OptionStatus.kOk)
    REQUIRE(options.mps_parser_type_free == true)
    status, value = get(log, "mps_parser_type_free", records)
    REQUIRE(status == OptionStatus.kOk and value == true)
    REQUIRE(set(log, "mps_parser_type_free", records, false) == OptionStatus.kOk)
    REQUIRE(options.mps_parser_type_free == false)
    -- a bool from a string: t/true/1/on and f/false/0/off, in any case, with spaces around
    for _, text in ipairs({ "t", "T", "true", "True", "TRUE ", " 1", "on", "On" }) do
        options.mps_parser_type_free = false
        REQUIRE(set(log, "mps_parser_type_free", log, records, text) == OptionStatus.kOk, text)
        REQUIRE(options.mps_parser_type_free == true, text)
    end
    for _, text in ipairs({ "f", "F", "false", "FaLsE", " false", "0", "off", "OFF" }) do
        options.mps_parser_type_free = true
        REQUIRE(set(log, "mps_parser_type_free", log, records, text) == OptionStatus.kOk, text)
        REQUIRE(options.mps_parser_type_free == false, text)
    end
    for _, text in ipairs({ "fixed", "10true", "yes", "", "2" }) do
        REQUIRE(set(log, "mps_parser_type_free", log, records, text) == OptionStatus.kIllegalValue, text)
    end
    -- a bool option takes no number, a number option no bool
    REQUIRE(set(log, "mps_parser_type_free", records, 1) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "mps_parser_type_free", records, 0.5) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "simplex_iteration_limit", records, true) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "time_limit", records, true) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "presolve", records, true) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "presolve", records, 1) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "presolve", records, 1.5) == OptionStatus.kIllegalValue)

    -- unknown names
    REQUIRE(set(log, "mps_parser_type", records, true) == OptionStatus.kUnknownOption)
    REQUIRE(set(log, "no_such_option", records, 1) == OptionStatus.kUnknownOption)
    REQUIRE(set(log, "no_such_option", records, 1.5) == OptionStatus.kUnknownOption)
    REQUIRE(set(log, "no_such_option", log, records, "x") == OptionStatus.kUnknownOption)
    REQUIRE(get(log, "no_such_option", records) == OptionStatus.kUnknownOption)
    REQUIRE(H.getLocalOptionType(log, "no_such_option", records) == OptionStatus.kUnknownOption)
    status, value = H.getOptionIndex(log, "Presolve", records)
    REQUIRE(status == OptionStatus.kUnknownOption)
    -- the model file is no option that can be set
    REQUIRE(set(log, H.kModelFileString, log, records, "ml.mps") == OptionStatus.kUnknownOption)

    -- HighsInt
    REQUIRE(set(log, "allowed_matrix_scale_factor", records, 12) == OptionStatus.kOk)
    REQUIRE(options.allowed_matrix_scale_factor == 12)
    status, value = get(log, "allowed_matrix_scale_factor", records)
    REQUIRE(status == OptionStatus.kOk and value == 12)
    REQUIRE(set(log, "allowed_matrix_scale_factor", records, 0) == OptionStatus.kOk)
    REQUIRE(set(log, "allowed_matrix_scale_factor", records, H.kMaxAllowedMatrixPow2Scale) == OptionStatus.kOk)
    REQUIRE(set(log, "allowed_matrix_scale_factor", records, -1) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "allowed_matrix_scale_factor", records, H.kMaxAllowedMatrixPow2Scale + 1) ==
        OptionStatus.kIllegalValue)
    REQUIRE(set(log, "allowed_matrix_scale_factor", records, kHighsInf) == OptionStatus.kIllegalValue)
    -- a number that is not whole is a double: not for an integer option
    REQUIRE(set(log, "allowed_matrix_scale_factor", records, 1e-7) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "allowed_matrix_scale_factor", records, 12.5) == OptionStatus.kIllegalValue)
    REQUIRE(options.allowed_matrix_scale_factor == H.kMaxAllowedMatrixPow2Scale)
    -- from a string: digits only, all of them scanned
    REQUIRE(set(log, "simplex_iteration_limit", log, records, " 10") == OptionStatus.kOk)
    REQUIRE(options.simplex_iteration_limit == 10)
    REQUIRE(set(log, "simplex_iteration_limit", log, records, "11 ") == OptionStatus.kOk)
    REQUIRE(options.simplex_iteration_limit == 11)
    REQUIRE(set(log, "simplex_iteration_limit", log, records, "+12") == OptionStatus.kOk)
    REQUIRE(options.simplex_iteration_limit == 12)
    REQUIRE(set(log, "glpsol_cost_row_location", log, records, "-2") == OptionStatus.kOk)
    REQUIRE(options.glpsol_cost_row_location == -2)
    for _, text in ipairs({ "1 0", "10.", "10hi", "10.2hi", "1e-7", "3.14159", "1e2", "ten", "-", "inf" }) do
        REQUIRE(set(log, "simplex_iteration_limit", log, records, text) == OptionStatus.kIllegalValue, text)
    end
    REQUIRE(options.simplex_iteration_limit == 12)
    REQUIRE(set(log, "allowed_matrix_scale_factor", log, records, "31") == OptionStatus.kIllegalValue)

    -- double
    REQUIRE(set(log, "small_matrix_value", records, 1e-7) == OptionStatus.kOk)
    REQUIRE(options.small_matrix_value == 1e-7)
    status, value = get(log, "small_matrix_value", records)
    REQUIRE(status == OptionStatus.kOk and value == 1e-7)
    REQUIRE(set(log, "small_matrix_value", records, -1) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "small_matrix_value", records, 1e-13) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "large_matrix_value", records, -1) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "large_matrix_value", records, 0.5) == OptionStatus.kIllegalValue)
    -- a whole number for a double option is taken as a double
    REQUIRE(set(log, "large_matrix_value", records, 1) == OptionStatus.kOk)
    REQUIRE(options.large_matrix_value == 1)
    REQUIRE(set(log, "time_limit", records, 1) == OptionStatus.kOk)
    REQUIRE(options.time_limit == 1)
    REQUIRE(set(log, "time_limit", records, kHighsInf) == OptionStatus.kOk)
    REQUIRE(options.time_limit == kHighsInf)
    REQUIRE(set(log, "time_limit", records, -1) == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "objective_bound", records, -kHighsInf) == OptionStatus.kOk)
    REQUIRE(options.objective_bound == -kHighsInf)
    -- from a string
    REQUIRE(set(log, "large_matrix_value", log, records, "1") == OptionStatus.kOk)
    REQUIRE(set(log, "small_matrix_value", log, records, "1e-6") == OptionStatus.kOk)
    REQUIRE(options.small_matrix_value == 1e-6)
    local doubles = {
        ["1E2"] = 100, ["1.1E2"] = 110, ["1E+2"] = 100, ["1.1E+2"] = 110, ["1E-2"] = 0.01, ["1.1E-2"] = 0.011,
        ["-1E2"] = -100, ["-1.1E2"] = -110, ["-1E+2"] = -100, ["-1.1E+2"] = -110, ["-1E-2"] = -0.01,
        ["-1.1E-2"] = -0.011, ["e12"] = 0, ["1e2"] = 100, ["12e"] = 12, ["1.1e2"] = 110, [" 2.5 "] = 2.5,
        ["inf"] = kHighsInf, ["+inf"] = kHighsInf, ["-inf"] = -kHighsInf, ["Inf"] = kHighsInf, ["-INF"] = -kHighsInf,
        [".5"] = 0.5, ["5."] = 5,
    }
    for text, number in pairs(doubles) do
        REQUIRE(set(log, "objective_bound", log, records, text) == OptionStatus.kOk, text)
        REQUIRE(near(options.objective_bound, number, 1e-15) or options.objective_bound == number, text)
    end
    for _, text in ipairs({ "10hi", "1d2", "1.1d2", "1D2", "1.1D2", "hi", "infinity", "1,5" }) do
        REQUIRE(set(log, "objective_bound", log, records, text) == OptionStatus.kIllegalValue, text)
    end
    REQUIRE(set(log, "time_limit", log, records, "hi") == OptionStatus.kIllegalValue)
    REQUIRE(set(log, "time_limit", log, records, "-inf") == OptionStatus.kIllegalValue)

    -- strings: only some values for some options, lower case unless a file name
    REQUIRE(set(log, H.kPresolveString, log, records, "ml.mps") == OptionStatus.kIllegalValue)
    REQUIRE(set(log, H.kPresolveString, log, records, "off") == OptionStatus.kOk)
    REQUIRE(options.presolve == "off")
    REQUIRE(set(log, H.kPresolveString, log, records, " Choose ") == OptionStatus.kOk)
    REQUIRE(options.presolve == "choose")
    REQUIRE(set(log, H.kPresolveString, log, records, "mip") == OptionStatus.kOk)
    REQUIRE(set(log, H.kParallelString, log, records, "On") == OptionStatus.kOk)
    REQUIRE(options.parallel == "on")
    REQUIRE(set(log, H.kParallelString, log, records, "mip") == OptionStatus.kIllegalValue)
    REQUIRE(set(log, H.kRunCrossoverString, log, records, "choose") == OptionStatus.kOk)
    REQUIRE(set(log, H.kRunCrossoverString, log, records, "maybe") == OptionStatus.kIllegalValue)
    REQUIRE(set(log, H.kRangingString, log, records, "on") == OptionStatus.kOk)
    REQUIRE(set(log, H.kRangingString, log, records, "choose") == OptionStatus.kIllegalValue)
    for _, solver in ipairs({ "choose", "simplex", " IPM", "ipx", "PDLP ", "hipdlp", "qpasm" }) do
        REQUIRE(set(log, H.kSolverString, log, records, solver) == OptionStatus.kOk, solver)
    end
    REQUIRE(options.solver == "qpasm")
    REQUIRE(set(log, H.kSolverString, log, records, "ASM") == OptionStatus.kIllegalValue)
    REQUIRE(options.solver == "qpasm")
    REQUIRE(set(log, H.kMipLpSolverString, log, records, "ipx") == OptionStatus.kOk)
    REQUIRE(set(log, H.kMipLpSolverString, log, records, "pdlp") == OptionStatus.kIllegalValue)
    REQUIRE(set(log, H.kMipIpmSolverString, log, records, "ipm") == OptionStatus.kOk)
    REQUIRE(set(log, H.kMipIpmSolverString, log, records, "simplex") == OptionStatus.kIllegalValue)
    -- "hipo" only where HiPO is there
    local hipo = H.HighsExternalApi ~= nil and H.HighsExternalApi.isAvailable(H.HighsExtras.hipo)
    REQUIRE(set(log, H.kSolverString, log, records, "hipo") == (hipo and OptionStatus.kOk or OptionStatus.kIllegalValue))
    REQUIRE(set(log, H.kHipoOrderingString, log, records, "Metis") == OptionStatus.kOk)
    REQUIRE(options.hipo_ordering == "metis")
    REQUIRE(set(log, H.kHipoOrderingString, log, records, "nd") == OptionStatus.kIllegalValue)
    REQUIRE(set(log, H.kHipoParallelString, log, records, "Tree") == OptionStatus.kOk)
    REQUIRE(set(log, H.kHipoParallelString, log, records, "leaf") == OptionStatus.kIllegalValue)
    REQUIRE(set(log, H.kHipoSystemString, log, records, "NormalEQ") == OptionStatus.kOk)
    REQUIRE(set(log, H.kHipoSystemString, log, records, "kkt") == OptionStatus.kIllegalValue)
    REQUIRE(set(log, H.kHipoFactorString, log, records, "uplooking") == OptionStatus.kOk)
    REQUIRE(set(log, H.kHipoFactorString, log, records, "downlooking") == OptionStatus.kIllegalValue)
    -- file names keep their case; other strings are free
    REQUIRE(set(log, "solution_file", log, records, "My.Sol") == OptionStatus.kOk)
    REQUIRE(options.solution_file == "My.Sol")
    REQUIRE(set(log, "write_model_file", log, records, "Out.MPS") == OptionStatus.kOk)
    REQUIRE(options.write_model_file == "Out.MPS")
    REQUIRE(set(log, "icrash_strategy", log, records, "ADMM") == OptionStatus.kOk)
    REQUIRE(options.icrash_strategy == "admm")
    status, value = get(log, "solution_file", records)
    REQUIRE(status == OptionStatus.kOk and value == "My.Sol")

    -- a getter asked for a type the option does not have
    REQUIRE(get(log, "presolve", records, T.kBool) == OptionStatus.kIllegalValue)
    REQUIRE(get(log, "time_limit", records, T.kInt) == OptionStatus.kIllegalValue)
    REQUIRE(get(log, "threads", records, T.kDouble) == OptionStatus.kIllegalValue)
    REQUIRE(get(log, "threads", records, T.kString) == OptionStatus.kIllegalValue)
    REQUIRE(get(log, "threads", records, T.kInt) == OptionStatus.kOk)

    REQUIRE(H.checkOptions(log, records) == OptionStatus.kOk)
    -- checkOptions sees a value put out of range behind its back
    options.allowed_matrix_scale_factor = 99
    REQUIRE(H.checkOptions(log, records) == OptionStatus.kIllegalValue)
    options.allowed_matrix_scale_factor = 20
    options.small_matrix_value = 0
    REQUIRE(H.checkOptions(log, records) == OptionStatus.kIllegalValue)

    -- back to the defaults
    H.resetLocalOptions(records)
    local fresh = H.HighsOptions.new()
    for index = 0, records.n - 1 do
        local name = records[index].name
        REQUIRE(options[name] == fresh[name], name)
    end
end)

TEST_CASE("5a-options-file", "[package5a][highs_options]", function()
    local Load = H.HighsLoadOptionsStatus
    REQUIRE(Load.kError == -1 and Load.kOk == 0 and Load.kEmpty == 1)
    local options = H.HighsOptions.new()
    options.output_flag = false
    local log = options.log_options

    -- the file HiGHS's own test reads
    REQUIRE(H.loadOptionsFromFile(log, options, "tests/instances/sample_options_file") == Load.kOk)
    REQUIRE(options.presolve == H.kHighsOnString)
    REQUIRE(options.small_matrix_value == 0.001)
    REQUIRE(options.mps_parser_type_free == true)
    REQUIRE(H.loadOptionsFromFile(log, options, "tests/instances/WithInf.set") == Load.kOk)
    REQUIRE(options.time_limit == kHighsInf)
    REQUIRE(options.objective_bound == -kHighsInf)
    REQUIRE(options.objective_target == kHighsInf)

    REQUIRE(H.loadOptionsFromFile(log, options, "") == Load.kEmpty)
    REQUIRE(H.loadOptionsFromFile(log, options, "tests/instances/no_such_options_file") == Load.kError)

    -- from text
    local function load(text)
        local status
        withFile("options.set", text, function() status = H.loadOptionsFromFile(log, options, "options.set") end)
        return status
    end
    options = H.HighsOptions.new()
    log = options.log_options
    REQUIRE(load("# a comment\n\npresolve = off\n \n   \nsolver=simplex\n" ..
        "time_limit =  12.5  \nthreads= 4\noutput_flag = false\nsolution_file = \"My File.sol\"\n" ..
        "mip_rel_gap\t=\t1e-3\r\n") == Load.kOk)
    REQUIRE(options.presolve == "off")
    REQUIRE(options.solver == "simplex")
    REQUIRE(options.time_limit == 12.5)
    REQUIRE(options.threads == 4)
    REQUIRE(options.output_flag == false)
    REQUIRE(options.solution_file == "My File.sol")
    REQUIRE(options.mip_rel_gap == 1e-3)
    -- no newline at the end, and an incomplete last line that is blank
    REQUIRE(load("presolve = on") == Load.kOk)
    REQUIRE(options.presolve == "on")
    REQUIRE(load("presolve = off\n \n") == Load.kOk)
    REQUIRE(options.presolve == "off")
    REQUIRE(load("") == Load.kOk)
    -- errors: an unknown option, a wrong type, a value out of range, a line without "=" or value
    REQUIRE(load("no_such_option = 1\n") == Load.kError)
    REQUIRE(load("threads = many\n") == Load.kError)
    REQUIRE(load("threads = 1.5\n") == Load.kError)
    REQUIRE(load("mps_parser_type_free = fixed\n") == Load.kError)
    REQUIRE(load("small_matrix_value = 0\n") == Load.kError)
    REQUIRE(load("presolve = sometimes\n") == Load.kError)
    REQUIRE(load("presolve\n") == Load.kError)
    REQUIRE(load("presolve =") == Load.kError)
    REQUIRE(load("model_file = ml.mps\n") == Load.kError)
    -- the lines before the bad one have been applied
    options.threads = 0
    REQUIRE(load("threads = 3\nthreads = x\nthreads = 5\n") == Load.kError)
    REQUIRE(options.threads == 3)
end)

TEST_CASE("5a-options-copy-pass", "[package5a][highs_options]", function()
    local source = H.HighsOptions.new()
    source.output_flag = false
    source.simplex_strategy = 4
    source.presolve = "off"
    source.time_limit = 10
    -- the copy has its own records
    local options = source:copy()
    REQUIRE(getmetatable(options) == H.HighsOptions)
    REQUIRE(options.simplex_strategy == 4 and options.presolve == "off" and options.time_limit == 10)
    REQUIRE(options.records ~= source.records and options.records.n == source.records.n)
    REQUIRE(H.setLocalOptionValue(options.log_options, "simplex_strategy", options.records, 1) == OptionStatus.kOk)
    REQUIRE(options.simplex_strategy == 1 and source.simplex_strategy == 4)
    REQUIRE(options.log_options ~= source.log_options)
    REQUIRE(options.log_options.output_flag == false)
    options.output_flag = true
    REQUIRE(options.log_options.output_flag == true and source.log_options.output_flag == false)
    -- so has the generic deep copy the ported tests use
    local deep = copy(source)
    REQUIRE(H.setLocalOptionValue(deep.log_options, "simplex_strategy", deep.records, 2) == OptionStatus.kOk)
    REQUIRE(deep.simplex_strategy == 2 and source.simplex_strategy == 4)
    deep.output_flag = true
    REQUIRE(deep.log_options.output_flag == true and source.log_options.output_flag == false)
    -- assignment keeps the table and its records
    local target = H.HighsOptions.new()
    local target_records, target_log_options = target.records, target.log_options
    REQUIRE(target:assign(source) == target)
    REQUIRE(target.records == target_records and target.log_options == target_log_options)
    REQUIRE(target.simplex_strategy == 4 and target.presolve == "off" and target.time_limit == 10)
    REQUIRE(target.log_options.output_flag == false)

    -- passLocalOptions: all checked, then all set
    local to = H.HighsOptions.new()
    REQUIRE(H.passLocalOptions(to.log_options, source, to) == OptionStatus.kOk)
    for index = 0, to.records.n - 1 do
        local name = to.records[index].name
        -- (a string that is no file name is passed on in lower case, as in HiGHS: "ICA" becomes "ica")
        if name == "icrash_strategy" then
            REQUIRE(to[name] == "ica")
        else
            REQUIRE(to[name] == source[name], name)
        end
    end
    local bad = H.HighsOptions.new()
    bad.output_flag = false
    bad.threads = 7
    bad.solver = "fred"
    to = H.HighsOptions.new()
    to.output_flag = false
    REQUIRE(H.passLocalOptions(to.log_options, bad, to) == OptionStatus.kIllegalValue)
    -- nothing was set
    REQUIRE(to.threads == 0 and to.solver == "choose")
    bad.solver = "choose"
    bad.small_matrix_value = 0
    REQUIRE(H.passLocalOptions(to.log_options, bad, to) == OptionStatus.kIllegalValue)
    bad.small_matrix_value = 1e-9
    bad.simplex_strategy = 17
    REQUIRE(H.passLocalOptions(to.log_options, bad, to) == OptionStatus.kIllegalValue)
    REQUIRE(to.threads == 0)
    bad.simplex_strategy = 1
    REQUIRE(H.passLocalOptions(to.log_options, bad, to) == OptionStatus.kOk)
    REQUIRE(to.threads == 7)
end)

TEST_CASE("5a-options-report", "[package5a][highs_options]", function()
    local options = H.HighsOptions.new()
    local parts = {}
    local file = { write = function(_, ...) for i = 1, select("#", ...) do parts[#parts + 1] = (select(i, ...)) end end }
    local function text() local t = table.concat(parts) parts = {} return t end

    -- only the deviations, in the minimal style
    H.reportOptions(file, options.log_options, options.records, true, H.HighsFileType.kMinimal)
    REQUIRE(text() == "")
    options.presolve = "off"
    options.threads = 4
    options.time_limit = 12.5
    options.output_flag = false
    options.log_dev_level = 2 -- advanced: never reported
    H.reportOptions(file, options.log_options, options.records, true, H.HighsFileType.kMinimal)
    REQUIRE(text() == 'Set option presolve to "off"\nSet option threads to 4\nSet option time_limit to 12.5\n' ..
        "Set option output_flag to false\n")

    -- the full style, as written to an options file
    REQUIRE(H.writeOptionsToFile(file, options.log_options, options.records, true) == HighsStatus.kOk)
    REQUIRE(text() == '\n# Presolve: "off", "choose" or "on"\n' ..
        '# [type: string, advanced: false, default: "choose"]\npresolve = off\n' ..
        "\n# Maximum number of threads used by HiGHS (0: automatic)\n" ..
        "# [type: integer, advanced: false, range: {0, 2147483647}, default: 0]\nthreads = 4\n" ..
        "\n# Time limit (seconds)\n# [type: double, advanced: false, range: [0, inf], default: inf]\ntime_limit = 12.5\n" ..
        "\n# Enables or disables solver output\n" ..
        "# [type: bool, advanced: false, range: {false, true}, default: true]\noutput_flag = false\n")

    -- everything: one entry for each option that is not advanced, and it reads back
    H.reportOptions(file, options.log_options, options.records)
    local full = text()
    local count = 0
    for _ in full:gmatch("\n# %[type: ") do count = count + 1 end
    local not_advanced = 0
    for _, expected in ipairs(expected_options) do
        if not expected[3] then not_advanced = not_advanced + 1 end
    end
    REQUIRE(count == not_advanced)
    REQUIRE(count == 102)
    REQUIRE(not full:find("log_dev_level", 1, true))
    local back = H.HighsOptions.new()
    local status
    withFile("full.set", full, function()
        status = H.loadOptionsFromFile(back.log_options, back, "full.set")
    end)
    REQUIRE(status == H.HighsLoadOptionsStatus.kOk)
    REQUIRE(back.presolve == "off" and back.threads == 4 and back.time_limit == 12.5 and back.output_flag == false)

    -- the documentation style
    H.reportOptions(file, options.log_options, options.records, false, H.HighsFileType.kMd)
    local md = text()
    REQUIRE(md:sub(1, 46) == "# [List of options](@id option-definitions)\n\n#")
    REQUIRE(md:find('## [time\\_limit](@id option-time-limit)\n- Time limit (seconds)\n- Type: double\n' ..
        "- Range: [0, inf]\n- Default: inf\n\n", 1, true) ~= nil)
    REQUIRE(md:find('## [presolve](@id option-presolve)\n- Presolve: "off", "choose" or "on"\n- Type: string\n' ..
        '- Default: "choose"\n\n', 1, true) ~= nil)
    REQUIRE(md:find("## [threads](@id option-threads)\n- Maximum number of threads used by HiGHS (0: automatic)\n" ..
        "- Type: integer\n- Range: {0, 2147483647}\n- Default: 0\n\n", 1, true) ~= nil)
    REQUIRE(md:find("## [output\\_flag](@id option-output-flag)\n- Enables or disables solver output\n" ..
        '- Type: boolean\n- Default: "true"\n\n', 1, true) ~= nil)
end)

TEST_CASE("5a-options-solver-choice", "[package5a][highs_options]", function()
    REQUIRE(H.solverValidForLp("choose") and H.solverValidForLp("simplex") and H.solverValidForLp("ipm"))
    REQUIRE(H.solverValidForLp("ipx") and H.solverValidForLp("hipo") and H.solverValidForLp("pdlp"))
    REQUIRE(H.solverValidForLp("hipdlp") and not H.solverValidForLp("qpasm"))
    REQUIRE(H.solverValidForMip("choose") and not H.solverValidForMip("simplex"))
    REQUIRE(H.solverValidForQp("choose") and H.solverValidForQp("qpasm") and H.solverValidForQp("ipm"))
    REQUIRE(H.solverValidForQp("hipo") and not H.solverValidForQp("simplex") and not H.solverValidForQp("ipx"))
    REQUIRE(H.useIpm("ipm") and H.useIpm("hipo") and H.useIpm("ipx") and not H.useIpm("simplex"))
    REQUIRE(H.usePdlp("pdlp") and H.usePdlp("hipdlp") and not H.usePdlp("ipm"))
    local options = H.HighsOptions.new()
    REQUIRE(not H.mayRequireDualPostsolve(options) and H.mayRequireBasisPostsolve(options))
    options.solver = "pdlp"
    REQUIRE(H.mayRequireDualPostsolve(options) and not H.mayRequireBasisPostsolve(options))
    options.solver = "ipm"
    REQUIRE(not H.mayRequireDualPostsolve(options) and H.mayRequireBasisPostsolve(options))
    options.run_crossover = "choose"
    REQUIRE(H.mayRequireDualPostsolve(options) and H.mayRequireBasisPostsolve(options))
    options.run_crossover = "off"
    REQUIRE(H.mayRequireDualPostsolve(options) and not H.mayRequireBasisPostsolve(options))
    local value
    local ok
    ok, value = H.boolFromString("ON")
    REQUIRE(ok and value == true)
    ok, value = H.boolFromString("0")
    REQUIRE(ok and value == false)
    REQUIRE(H.boolFromString("maybe") == false)
    REQUIRE(H.optionOffChooseOnOk(options.log_options, "presolve", "choose"))
    REQUIRE(not H.optionOffChooseOnOk(options.log_options, "presolve", "Choose"))
    REQUIRE(H.optionOffOnOk(options.log_options, "ranging", "on"))
    REQUIRE(not H.optionOffOnOk(options.log_options, "ranging", "choose"))
end)

--------------------------------------------------------------------------
-- lp_data/HighsInfo
--------------------------------------------------------------------------

-- Every info value of HiGHS 1.16.0: name, type and default, in the order of HighsInfo.h
local I = H.HighsInfoType
local expected_info = {
    { "simplex_iteration_count", I.kInt, 0 },
    { "ipm_iteration_count", I.kInt, 0 },
    { "crossover_iteration_count", I.kInt, 0 },
    { "pdlp_iteration_count", I.kInt, 0 },
    { "qp_iteration_count", I.kInt, 0 },
    { "primal_solution_status", I.kInt, 0 },
    { "dual_solution_status", I.kInt, 0 },
    { "basis_validity", I.kInt, 0 },
    { "centring_status", I.kInt, 0 },
    { "objective_function_value", I.kDouble, 0 },
    { "mip_node_count", I.kInt64, 0 },
    { "mip_dual_bound", I.kDouble, 0 },
    { "mip_gap", I.kDouble, 0 },
    { "max_integrality_violation", I.kDouble, 0 },
    { "num_primal_infeasibilities", I.kInt, -1 },
    { "max_primal_infeasibility", I.kDouble, 0 },
    { "sum_primal_infeasibilities", I.kDouble, 0 },
    { "num_semi_infeasibilities", I.kInt, -1 },
    { "max_semi_infeasibility", I.kDouble, 0 },
    { "sum_semi_infeasibilities", I.kDouble, 0 },
    { "num_dual_infeasibilities", I.kInt, -1 },
    { "max_dual_infeasibility", I.kDouble, 0 },
    { "sum_dual_infeasibilities", I.kDouble, 0 },
    { "num_relative_primal_infeasibilities", I.kInt, -1 },
    { "max_relative_primal_infeasibility", I.kDouble, 0 },
    { "num_relative_dual_infeasibilities", I.kInt, -1 },
    { "max_relative_dual_infeasibility", I.kDouble, 0 },
    { "num_primal_residual_errors", I.kInt, -1 },
    { "max_primal_residual_error", I.kDouble, 0 },
    { "num_dual_residual_errors", I.kInt, -1 },
    { "max_dual_residual_error", I.kDouble, 0 },
    { "num_relative_primal_residual_errors", I.kInt, -1 },
    { "max_relative_primal_residual_error", I.kDouble, 0 },
    { "num_relative_dual_residual_errors", I.kInt, -1 },
    { "max_relative_dual_residual_error", I.kDouble, 0 },
    { "num_complementarity_violations", I.kInt, -1 },
    { "max_complementarity_violation", I.kDouble, 0 },
    { "primal_dual_objective_error", I.kDouble, 0 },
    { "primal_dual_integral", I.kDouble, 0 },
    { "active_cost_norm", I.kDouble, 0 },
    { "active_bound_norm", I.kDouble, 0 },
}

TEST_CASE("5a-info", "[package5a][highs_info]", function()
    local InfoStatus = H.InfoStatus
    REQUIRE(InfoStatus.kOk == 0 and InfoStatus.kUnknownInfo == 1 and InfoStatus.kIllegalValue == 2 and
        InfoStatus.kUnavailable == 3)
    local log = H.HighsLogOptions.new()
    local info = H.HighsInfo.new()
    local records = info.records
    REQUIRE(info.valid == false)
    REQUIRE(records.n == #expected_info)
    for index, expected in ipairs(expected_info) do
        local name, info_type, default = expected[1], expected[2], expected[3]
        local record = records[index - 1]
        REQUIRE(record.name == name, name)
        REQUIRE(record.type == info_type, name)
        REQUIRE(record.default_value == default, name)
        REQUIRE(#record.description > 0, name)
        REQUIRE(info[name] == default, name)
        local status, found = H.getInfoIndex(log, name, records)
        REQUIRE(status == InfoStatus.kOk and found == index - 1, name)
        local got_type
        status, got_type = H.getLocalInfoType(log, name, records)
        REQUIRE(status == InfoStatus.kOk and got_type == info_type, name)
        -- not available while the info is not valid
        local value
        status, value = H.getLocalInfoValue(log, name, false, records)
        REQUIRE(status == InfoStatus.kUnavailable, name)
        status, value = H.getLocalInfoValue(log, name, true, records)
        REQUIRE(status == InfoStatus.kOk and value == default, name)
    end
    REQUIRE(H.checkInfo(log, records) == InfoStatus.kOk)

    -- the names HiGHS's test asks for
    local status, value = H.getLocalInfoType(log, "objective_value", records)
    REQUIRE(status == InfoStatus.kUnknownInfo)
    REQUIRE(H.getLocalInfoType(log, "iteration_count", records) == InfoStatus.kUnknownInfo)
    REQUIRE(H.getLocalInfoType(log, "mip_count", records) == InfoStatus.kUnknownInfo)
    status, value = H.getLocalInfoType(log, "objective_function_value", records)
    REQUIRE(status == InfoStatus.kOk and value == I.kDouble)
    status, value = H.getLocalInfoType(log, "simplex_iteration_count", records)
    REQUIRE(status == InfoStatus.kOk and value == I.kInt)
    status, value = H.getLocalInfoType(log, "mip_node_count", records)
    REQUIRE(status == InfoStatus.kOk and value == I.kInt64)
    -- an unknown name is unknown whether or not the info is valid
    REQUIRE(H.getLocalInfoValue(log, "objective_value", false, records) == InfoStatus.kUnknownInfo)
    REQUIRE(H.getLocalInfoValue(log, "objective_value", true, records) == InfoStatus.kUnknownInfo)
    -- a value asked for in a type it does not have
    REQUIRE(H.getLocalInfoValue(log, "objective_function_value", true, records, I.kInt) == InfoStatus.kIllegalValue)
    REQUIRE(H.getLocalInfoValue(log, "simplex_iteration_count", true, records, I.kDouble) == InfoStatus.kIllegalValue)
    REQUIRE(H.getLocalInfoValue(log, "mip_node_count", true, records, I.kInt) == InfoStatus.kIllegalValue)
    REQUIRE(H.getLocalInfoValue(log, "mip_node_count", true, records, I.kInt64) == InfoStatus.kOk)

    -- values are fields; the records read them
    info.objective_function_value = 12.5
    info.simplex_iteration_count = 7
    info.mip_node_count = 3
    info.valid = true
    status, value = H.getLocalInfoValue(log, "objective_function_value", info.valid, records)
    REQUIRE(status == InfoStatus.kOk and value == 12.5)
    status, value = H.getLocalInfoValue(log, "simplex_iteration_count", info.valid, records)
    REQUIRE(status == InfoStatus.kOk and value == 7)

    -- copies have their own records and compare equal
    local other = info:copy()
    REQUIRE(getmetatable(other) == H.HighsInfo and other.records ~= records)
    REQUIRE(other.valid == true and other.objective_function_value == 12.5 and other.simplex_iteration_count == 7)
    REQUIRE(other:equal(info) and info:equal(other))
    other.simplex_iteration_count = 8
    REQUIRE(not other:equal(info))
    REQUIRE(info.simplex_iteration_count == 7)
    status, value = H.getLocalInfoValue(log, "simplex_iteration_count", true, other.records)
    REQUIRE(value == 8)
    local third = H.HighsInfo.new()
    local third_records = third.records
    REQUIRE(third:assign(info) == third and third.records == third_records)
    REQUIRE(third:equal(info))
    local deep = copy(info)
    deep.mip_node_count = 99
    status, value = H.getLocalInfoValue(log, "mip_node_count", true, deep.records)
    REQUIRE(value == 99 and info.mip_node_count == 3)

    -- writing: nothing unless valid, except the documentation
    local parts = {}
    local file = { write = function(_, text) parts[#parts + 1] = text end }
    local function text() local t = table.concat(parts) parts = {} return t end
    info.valid = false
    REQUIRE(H.writeInfoToFile(file, info.valid, info) == HighsStatus.kWarning)
    REQUIRE(text() == "")
    REQUIRE(H.writeInfoToFile(file, info.valid, info, H.HighsFileType.kMd) == HighsStatus.kOk)
    local md = text()
    REQUIRE(md:sub(1, 83) == "## simplex\\_iteration\\_count\n- Iteration count for simplex solver\n- Type: integer\n\n")
    REQUIRE(md:find("## objective\\_function\\_value\n- Objective function value\n- Type: double\n\n", 1, true) ~= nil)
    REQUIRE(md:find("## mip\\_node\\_count\n- MIP solver node count\n- Type: long integer\n\n", 1, true) ~= nil)
    info.valid = true
    REQUIRE(H.writeInfoToFile(file, info.valid, info.records) == HighsStatus.kOk)
    local full = text()
    REQUIRE(full:sub(1, 85) == "\n# Iteration count for simplex solver\n# [type: HighsInt]\nsimplex_iteration_count = 7\n")
    REQUIRE(full:find("\n# Objective function value\n# [type: double]\nobjective_function_value = 12.5\n", 1, true) ~= nil)
    REQUIRE(full:find("\n# MIP solver node count\n# [type: int64_t]\nmip_node_count = 3\n", 1, true) ~= nil)
    H.reportInfo(file, info.records, H.HighsFileType.kMinimal)
    local minimal = text()
    REQUIRE(minimal:sub(1, 35) == "simplex_iteration_count        = 7\n")
    REQUIRE(minimal:find("objective_function_value       = 12.5\n", 1, true) ~= nil)
    H.reportInfo(file, info.records[9])
    REQUIRE(text() == "\n# Objective function value\n# [type: double]\nobjective_function_value = 12.5\n")

    -- invalidate
    info:invalidate()
    REQUIRE(info.valid == false)
    REQUIRE(info.mip_node_count == -1 and info.simplex_iteration_count == -1 and info.ipm_iteration_count == -1)
    REQUIRE(info.crossover_iteration_count == -1 and info.pdlp_iteration_count == -1 and info.qp_iteration_count == -1)
    REQUIRE(info.basis_validity == H.kBasisValidityInvalid and info.centring_status == H.kCentringStatusNone)
    REQUIRE(info.objective_function_value == 0 and info.mip_dual_bound == 0 and info.mip_gap == kHighsInf)
    REQUIRE(info.max_integrality_violation == kHighsInf)
    REQUIRE(info.primal_solution_status == H.kSolutionStatusNone and info.dual_solution_status == H.kSolutionStatusNone)
    REQUIRE(info.num_primal_infeasibilities == -1 and info.max_primal_infeasibility == kHighsInf and
        info.sum_primal_infeasibilities == kHighsInf)
    REQUIRE(info.num_dual_infeasibilities == -1 and info.max_dual_infeasibility == kHighsInf and
        info.sum_dual_infeasibilities == kHighsInf)
    REQUIRE(info.num_semi_infeasibilities == -1 and info.max_semi_infeasibility == kHighsInf)
    REQUIRE(info.num_relative_primal_infeasibilities == -1 and info.max_relative_dual_infeasibility == kHighsInf)
    REQUIRE(info.num_primal_residual_errors == -1 and info.max_dual_residual_error == kHighsInf)
    REQUIRE(info.num_complementarity_violations == -1 and info.max_complementarity_violation == kHighsInf)
    REQUIRE(info.primal_dual_objective_error == kHighsInf and info.primal_dual_integral == -kHighsInf)
    REQUIRE(info.active_cost_norm == -kHighsInf and info.active_bound_norm == -kHighsInf)
    -- the primal part alone
    info.primal_solution_status = 2
    info.dual_solution_status = 2
    info.num_primal_infeasibilities = 0
    info.num_dual_infeasibilities = 0
    info:invalidatePrimalKkt()
    REQUIRE(info.primal_solution_status == 0 and info.num_primal_infeasibilities == -1)
    REQUIRE(info.dual_solution_status == 2 and info.num_dual_infeasibilities == 0)
    info:invalidateKkt()
    REQUIRE(info.dual_solution_status == 0 and info.num_dual_infeasibilities == -1)
end)

--------------------------------------------------------------------------
-- lp_data/HighsRunData
--------------------------------------------------------------------------

TEST_CASE("5a-run-data", "[package5a][highs_run_data]", function()
    local RunDataStatus = H.RunDataStatus
    local R = H.HighsRunDataType
    REQUIRE(RunDataStatus.kOk == 0 and RunDataStatus.kUnknownRunData == 1 and RunDataStatus.kIllegalValue == 2 and
        RunDataStatus.kUnavailable == 3)
    local log = H.HighsLogOptions.new()
    local run_data = H.HighsRunData.new()
    local records = run_data.records
    local expected = {
        { "presolved_model_num_col", R.kInt }, { "presolved_model_num_row", R.kInt },
        { "presolved_model_num_nz", R.kInt }, { "num_simplex_iterations_after_postsolve", R.kInt },
        { "presolve_time", R.kDouble }, { "solve_time", R.kDouble }, { "postsolve_time", R.kDouble },
    }
    REQUIRE(records.n == #expected)
    local status, value
    for index, entry in ipairs(expected) do
        local record = records[index - 1]
        REQUIRE(record.name == entry[1] and record.type == entry[2] and record.default_value == 0, entry[1])
        REQUIRE(run_data[entry[1]] == 0, entry[1])
        status, value = H.getRunDataIndex(log, entry[1], records)
        REQUIRE(status == RunDataStatus.kOk and value == index - 1)
        status, value = H.getLocalRunDataType(log, entry[1], records)
        REQUIRE(status == RunDataStatus.kOk and value == entry[2])
        REQUIRE(H.getLocalRunDataValue(log, entry[1], false, records) == RunDataStatus.kUnavailable)
        status, value = H.getLocalRunDataValue(log, entry[1], true, records)
        REQUIRE(status == RunDataStatus.kOk and value == 0)
    end
    -- the names HiGHS's test asks for
    REQUIRE(H.getLocalRunDataType(log, "presolved_num_col", records) == RunDataStatus.kUnknownRunData)
    REQUIRE(H.getLocalRunDataType(log, "presolving_time", records) == RunDataStatus.kUnknownRunData)
    REQUIRE(H.getLocalRunDataValue(log, "presolved_num_col", true, records) == RunDataStatus.kUnknownRunData)
    REQUIRE(H.getLocalRunDataValue(log, "presolve_time", true, records, R.kInt) == RunDataStatus.kIllegalValue)
    REQUIRE(H.getLocalRunDataValue(log, "presolved_model_num_col", true, records, R.kDouble) ==
        RunDataStatus.kIllegalValue)
    REQUIRE(H.getLocalRunDataValue(log, "presolved_model_num_col", true, records, R.kInt64) ==
        RunDataStatus.kIllegalValue)

    run_data:invalidate()
    REQUIRE(run_data.valid == false)
    REQUIRE(run_data.presolved_model_num_col == H.kHighsIllegalIntMeasure)
    REQUIRE(run_data.presolved_model_num_row == H.kHighsIllegalIntMeasure)
    REQUIRE(run_data.presolved_model_num_nz == H.kHighsIllegalIntMeasure)
    REQUIRE(run_data.num_simplex_iterations_after_postsolve == H.kHighsIllegalIntMeasure)
    REQUIRE(run_data.presolve_time == H.kHighsIllegalDoubleMeasure)
    REQUIRE(run_data.solve_time == H.kHighsIllegalDoubleMeasure)
    REQUIRE(run_data.postsolve_time == H.kHighsIllegalDoubleMeasure)

    run_data.valid = true
    run_data.presolved_model_num_col = 5
    run_data.solve_time = 0.25
    local other = run_data:copy()
    REQUIRE(other:equal(run_data) and other.records ~= records)
    other.solve_time = 0.5
    REQUIRE(not other:equal(run_data) and run_data.solve_time == 0.25)
    status, value = H.getLocalRunDataValue(log, "solve_time", true, other.records)
    REQUIRE(status == RunDataStatus.kOk and value == 0.5)
    local third = H.HighsRunData.new()
    REQUIRE(third:assign(run_data) == third and third:equal(run_data))

    local parts = {}
    local file = { write = function(_, text) parts[#parts + 1] = text end }
    local function text() local t = table.concat(parts) parts = {} return t end
    REQUIRE(H.writeRunDataToFile(file, false, run_data) == HighsStatus.kWarning)
    REQUIRE(text() == "")
    REQUIRE(H.writeRunDataToFile(file, false, run_data, H.HighsFileType.kMd) == HighsStatus.kOk)
    REQUIRE(text() == "## presolved\\_model\\_num\\_col\n- Number of columns in presolved model\n- Type: integer\n\n" ..
        "## presolved\\_model\\_num\\_row\n- Number of rows in presolved model\n- Type: integer\n\n" ..
        "## presolved\\_model\\_num\\_nz\n- Number of nonzeros in presolved model\n- Type: integer\n\n" ..
        "## num\\_simplex\\_iterations\\_after\\_postsolve\n- Number of simplex iterations after postsolve\n" ..
        "- Type: integer\n\n" ..
        "## presolve\\_time\n- Presolve time\n- Type: double\n\n" ..
        "## solve\\_time\n- Solve time\n- Type: double\n\n" ..
        "## postsolve\\_time\n- Postsolve time\n- Type: double\n\n")
    REQUIRE(H.writeRunDataToFile(file, true, run_data.records) == HighsStatus.kOk)
    local full = text()
    REQUIRE(full:sub(1, 87) ==
        "\n# Number of columns in presolved model\n# [type: HighsInt]\npresolved_model_num_col = 5\n")
    REQUIRE(full:find("\n# Solve time\n# [type: double]\nsolve_time = 0.25\n", 1, true) ~= nil)
    H.reportRunData(file, run_data.records, H.HighsFileType.kMinimal)
    REQUIRE(text():find("solve_time                     = 0.25\n", 1, true) ~= nil)
end)

--------------------------------------------------------------------------
-- model/HighsHessianUtils
--------------------------------------------------------------------------

local function hessianOf(dim, format, start, index, value)
    local hessian = H.HighsHessian.new()
    hessian.dim_ = dim
    hessian.format_ = format
    hessian.start_ = H.vecFrom(start)
    hessian.index_ = H.vecFrom(index)
    hessian.value_ = H.vecFrom(value)
    return hessian
end

-- the dense symmetric matrix of a triangular Hessian
local function denseOfTriangular(hessian)
    local d = {}
    for i = 0, hessian.dim_ - 1 do
        d[i] = {}
        for j = 0, hessian.dim_ - 1 do d[i][j] = 0 end
    end
    for iCol = 0, hessian.dim_ - 1 do
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            local iRow = hessian.index_[iEl]
            d[iRow][iCol] = d[iRow][iCol] + hessian.value_[iEl]
            if iRow ~= iCol then d[iCol][iRow] = d[iCol][iRow] + hessian.value_[iEl] end
        end
    end
    return d
end

TEST_CASE("5a-hessian-utils", "[package5a][highs_hessian]", function()
    local options = H.HighsOptions.new()
    options.output_flag = false
    local kTriangular, kSquare = H.HessianFormat.kTriangular, H.HessianFormat.kSquare

    -- .  0  1  2
    -- 0  2
    -- 1     0
    -- 2  1     4      (no diagonal entry in column 1)
    local hessian = hessianOf(3, kTriangular, { 0, 2, 2, 3 }, { 0, 2, 2 }, { 2, 1, 4 })
    H.completeHessianDiagonal(options, hessian)
    REQUIRE(vecEqual(hessian.start_, vec(0, 2, 3, 4)))
    REQUIRE(vecEqual(hessian.index_, vec(0, 2, 1, 2)))
    REQUIRE(vecEqual(hessian.value_, vec(2, 1, 0, 4)))
    -- nothing to do the second time
    H.completeHessianDiagonal(options, hessian)
    REQUIRE(vecEqual(hessian.start_, vec(0, 2, 3, 4)) and hessian.index_.n == 4)
    -- a first entry that is not the diagonal, and an empty last column
    hessian = hessianOf(3, kTriangular, { 0, 1, 2, 2 }, { 1, 1 }, { 5, 6 })
    H.completeHessianDiagonal(options, hessian)
    REQUIRE(vecEqual(hessian.start_, vec(0, 2, 3, 4)))
    REQUIRE(vecEqual(hessian.index_, vec(0, 1, 1, 2)))
    REQUIRE(vecEqual(hessian.value_, vec(0, 5, 6, 0)))

    -- okHessianDiagonal
    hessian = hessianOf(2, kTriangular, { 0, 2, 3 }, { 0, 1, 1 }, { 2, 1, 3 })
    REQUIRE(H.okHessianDiagonal(options, hessian))
    REQUIRE(H.okHessianDiagonal(options, hessian, ObjSense.kMinimize))
    REQUIRE(not H.okHessianDiagonal(options, hessian, ObjSense.kMaximize))
    hessian.value_[2] = -3
    REQUIRE(not H.okHessianDiagonal(options, hessian, ObjSense.kMinimize))
    REQUIRE(not H.okHessianDiagonal(options, hessian, ObjSense.kMaximize))
    hessian.value_[0] = 0
    REQUIRE(H.okHessianDiagonal(options, hessian, ObjSense.kMaximize))

    -- extractTriangularHessian: the strict upper triangle of a square Hessian is dropped, and the
    -- diagonal entry of each column comes first
    -- .  0  1  2
    -- 0  5  1  2
    -- 1  1  4
    -- 2  2     3
    hessian = hessianOf(3, kSquare, { 0, 3, 5, 7 }, { 0, 1, 2, 0, 1, 0, 2 }, { 5, 1, 2, 1, 4, 2, 3 })
    REQUIRE(H.extractTriangularHessian(options, hessian) == HighsStatus.kOk)
    REQUIRE(hessian.format_ == kTriangular)
    REQUIRE(hessian.start_[0] == 0 and hessian.start_[1] == 3 and hessian.start_[2] == 4 and hessian.start_[3] == 5)
    REQUIRE(hessian.index_[0] == 0 and hessian.value_[0] == 5)
    REQUIRE(hessian.index_[1] == 1 and hessian.value_[1] == 1)
    REQUIRE(hessian.index_[2] == 2 and hessian.value_[2] == 2)
    REQUIRE(hessian.index_[3] == 1 and hessian.value_[3] == 4)
    REQUIRE(hessian.index_[4] == 2 and hessian.value_[4] == 3)
    -- a diagonal entry that is not the first of its column is swapped to the front
    -- .  0  1
    -- 0  5  7
    -- 1  1  4      (column 1 given as rows 0, 1; column 0 as rows 1, 0 after a dropped entry)
    hessian = hessianOf(3, kSquare, { 0, 1, 4, 5 }, { 0, 0, 2, 1, 2 }, { 5, 7, 6, 4, 3 })
    REQUIRE(H.extractTriangularHessian(options, hessian) == HighsStatus.kOk)
    REQUIRE(hessian.start_[1] == 1 and hessian.start_[2] == 3 and hessian.start_[3] == 4)
    REQUIRE(hessian.index_[1] == 1 and hessian.value_[1] == 4)
    REQUIRE(hessian.index_[2] == 2 and hessian.value_[2] == 6)
    REQUIRE(hessian.index_[3] == 2 and hessian.value_[3] == 3)
    -- a triangular Hessian with an entry in the other triangle: ignored, with a warning
    hessian = hessianOf(2, kTriangular, { 0, 2, 4 }, { 0, 1, 0, 1 }, { 2, 1, 7, 3 })
    REQUIRE(H.extractTriangularHessian(options, hessian) == HighsStatus.kWarning)
    REQUIRE(hessian.start_[2] == 3)
    REQUIRE(hessian.index_[2] == 1 and hessian.value_[2] == 3)

    -- triangularToSquareHessian: both triangles, rows in order in each column
    hessian = hessianOf(3, kTriangular, { 0, 3, 4, 5 }, { 0, 1, 2, 1, 2 }, { 5, 1, 2, 4, 3 })
    local start, index, value = vec(), vec(), vec()
    H.triangularToSquareHessian(hessian, start, index, value)
    REQUIRE(vecEqual(start, vec(0, 3, 5, 7)))
    REQUIRE(vecEqual(index, vec(0, 1, 2, 0, 1, 0, 2)))
    REQUIRE(vecEqual(value, vec(5, 1, 2, 1, 4, 2, 3)))
    local empty = H.HighsHessian.new()
    H.triangularToSquareHessian(empty, start, index, value)
    REQUIRE(start.n == 1 and start[0] == 0)

    -- normaliseHessian: a square symmetric Hessian becomes its lower triangle
    hessian = hessianOf(3, kSquare, { 0, 3, 5, 7 }, { 0, 1, 2, 0, 1, 0, 2 }, { 5, 1, 2, 1, 4, 2, 3 })
    REQUIRE(H.normaliseHessian(options, hessian) == HighsStatus.kOk)
    REQUIRE(hessian.format_ == kTriangular)
    REQUIRE(vecEqual(hessian.start_, vec(0, 3, 4, 5)))
    REQUIRE(vecEqual(hessian.index_, vec(0, 1, 2, 1, 2)))
    REQUIRE(vecEqual(hessian.value_, vec(5, 1, 2, 4, 3)))
    -- different numbers of entries in the triangles: not symmetric
    hessian = hessianOf(2, kSquare, { 0, 2, 3 }, { 0, 1, 1 }, { 2, 1, 3 })
    REQUIRE(H.normaliseHessian(options, hessian) == HighsStatus.kError)
    -- the same pattern but values further apart than the tolerance
    hessian = hessianOf(2, kSquare, { 0, 2, 4 }, { 0, 1, 0, 1 }, { 2, 1, 1.5, 3 })
    REQUIRE(H.normaliseHessian(options, hessian) == HighsStatus.kError)
    -- within the tolerance: the two values are averaged
    hessian = hessianOf(2, kSquare, { 0, 2, 4 }, { 0, 1, 0, 1 }, { 2, 1, 1 + 2e-11, 3 })
    REQUIRE(H.normaliseHessian(options, hessian) == HighsStatus.kOk)
    REQUIRE(vecEqual(hessian.index_, vec(0, 1, 1)))
    REQUIRE(near(hessian.value_[1], 1 + 1e-11, 1e-15) and hessian.value_[1] ~= 1)
    -- a triangular Hessian with entries above the diagonal: added to the lower triangle, with a warning
    hessian = hessianOf(2, kTriangular, { 0, 2, 4 }, { 0, 1, 0, 1 }, { 2, 1, 0.5, 3 })
    REQUIRE(H.normaliseHessian(options, hessian) == HighsStatus.kWarning)
    REQUIRE(vecEqual(hessian.start_, vec(0, 2, 3)))
    REQUIRE(vecEqual(hessian.index_, vec(0, 1, 1)))
    REQUIRE(vecEqual(hessian.value_, vec(2, 1.5, 3)))
    -- already a lower triangle: untouched
    hessian = hessianOf(2, kTriangular, { 0, 2, 3 }, { 0, 1, 1 }, { 2, 1, 3 })
    REQUIRE(H.normaliseHessian(options, hessian) == HighsStatus.kOk)
    REQUIRE(vecEqual(hessian.value_, vec(2, 1, 3)))

    -- assessHessian on random symmetric matrices given in square form: the same matrix comes back
    -- as a lower triangle with the diagonal first
    local random = H.HighsRandom.new()
    for trial = 1, 20 do
        local dim = random:integer(1, 8)
        local d = {}
        for i = 0, dim - 1 do d[i] = {} end
        for i = 0, dim - 1 do
            for j = 0, i do
                local v = 0
                if random:fraction() < 0.5 then v = random:integer(-5, 6) end
                if i == j and v == 0 then v = 1 end
                d[i][j] = v
                d[j][i] = v
            end
        end
        local start, idx, val = { 0 }, {}, {}
        for j = 0, dim - 1 do
            for i = 0, dim - 1 do
                if d[i][j] ~= 0 then
                    idx[#idx + 1] = i
                    val[#val + 1] = d[i][j]
                end
            end
            start[#start + 1] = #idx
        end
        local square = hessianOf(dim, kSquare, start, idx, val)
        REQUIRE(H.assessHessian(square, options) == HighsStatus.kOk)
        REQUIRE(square.format_ == kTriangular)
        local back = denseOfTriangular(square)
        for j = 0, dim - 1 do
            REQUIRE(square.index_[square.start_[j]] == j)
            for iEl = square.start_[j], square.start_[j + 1] - 1 do REQUIRE(square.index_[iEl] >= j) end
            for i = 0, dim - 1 do REQUIRE(back[i][j] == d[i][j]) end
        end
        REQUIRE(square.index_.n == square.start_[dim] and square.value_.n == square.start_[dim])
    end

    -- assessHessian: errors and clean-ups
    hessian = hessianOf(2, kTriangular, { 1, 2, 3 }, { 0, 1, 1 }, { 2, 1, 3 })
    REQUIRE(H.assessHessian(hessian, options) == HighsStatus.kError) -- start of column 0 not zero
    hessian = hessianOf(2, kTriangular, { 0, 2, 3 }, { 0, 2, 1 }, { 2, 1, 3 })
    REQUIRE(H.assessHessian(hessian, options) == HighsStatus.kError) -- index out of range
    hessian = hessianOf(2, kTriangular, { 0, 2 }, { 0, 1, 1 }, { 2, 1, 3 })
    REQUIRE(H.assessHessian(hessian, options) == HighsStatus.kError) -- start too short
    hessian = hessianOf(2, kTriangular, { 0, 2, 3 }, { 0, 1, 1 }, { 2, 1e20, 3 })
    REQUIRE(H.assessHessian(hessian, options) == HighsStatus.kError) -- a large value
    hessian = hessianOf(2, kTriangular, { 0, 2, 3 }, { 0, 1, 1 }, { 2, 1e-12, 3 })
    REQUIRE(H.assessHessian(hessian, options) == HighsStatus.kWarning) -- a small value is dropped
    REQUIRE(vecEqual(hessian.start_, vec(0, 1, 2)) and vecEqual(hessian.index_, vec(0, 1)) and
        vecEqual(hessian.value_, vec(2, 3)))
    hessian = hessianOf(2, kTriangular, { 0, 3, 4 }, { 0, 1, 1, 1 }, { 2, 1, 1, 3 })
    REQUIRE(H.assessHessian(hessian, options) == HighsStatus.kOk) -- duplicates are summed, silently
    REQUIRE(vecEqual(hessian.index_, vec(0, 1, 1)) and vecEqual(hessian.value_, vec(2, 2, 3)))
    -- no columns: cleared
    hessian = hessianOf(0, kSquare, { 0 }, {}, {})
    REQUIRE(H.assessHessian(hessian, options) == HighsStatus.kOk)
    REQUIRE(hessian.dim_ == 0 and hessian.format_ == kTriangular)
    -- all zeros: no nonzeros left, and no diagonal is made up
    hessian = hessianOf(2, kTriangular, { 0, 1, 2 }, { 0, 1 }, { 0, 0 })
    REQUIRE(H.assessHessian(hessian, options) == HighsStatus.kOk)
    REQUIRE(hessian:numNz() == 0 and hessian.index_.n == 0)
    -- the method of the class goes the same way
    hessian = hessianOf(3, kTriangular, { 0, 2, 2, 3 }, { 0, 2, 2 }, { 2, 1, 4 })
    REQUIRE(hessian:assess(options) == HighsStatus.kOk)
    REQUIRE(hessian:numNz() == 4)

    -- completeHessian: zero diagonal entries up to the number of columns of the model
    hessian = hessianOf(2, kTriangular, { 0, 2, 3 }, { 0, 1, 1 }, { 2, 1, 3 })
    H.completeHessian(4, hessian)
    REQUIRE(hessian.dim_ == 4)
    REQUIRE(vecEqual(hessian.start_, vec(0, 2, 3, 4, 5)))
    REQUIRE(vecEqual(hessian.index_, vec(0, 1, 1, 2, 3)))
    REQUIRE(vecEqual(hessian.value_, vec(2, 1, 3, 0, 0)))
    H.completeHessian(4, hessian)
    REQUIRE(hessian.dim_ == 4 and hessian.index_.n == 5)

    -- userScaleHessian: values times 2^objective_scale / 2^bound_scale
    hessian = hessianOf(2, kTriangular, { 0, 2, 3 }, { 0, 1, 1 }, { 2, 1, 3 })
    local data = H.HighsUserScaleData.new()
    data.infinite_cost = 1e20
    H.userScaleHessian(hessian, data)
    REQUIRE(vecEqual(hessian.value_, vec(2, 1, 3)) and data.num_infinite_hessian_values == 0)
    data.user_objective_scale = 3
    data.user_bound_scale = 1
    H.userScaleHessian(hessian, data, false)
    REQUIRE(vecEqual(hessian.value_, vec(2, 1, 3)))
    H.userScaleHessian(hessian, data)
    REQUIRE(vecEqual(hessian.value_, vec(8, 4, 12)))
    data.infinite_cost = 10
    H.userScaleHessian(hessian, data, false)
    REQUIRE(data.num_infinite_hessian_values == 3)
    REQUIRE(vecEqual(hessian.value_, vec(8, 4, 12)))
end)

--------------------------------------------------------------------------
-- util/HighsSparseVectorSum
--------------------------------------------------------------------------

TEST_CASE("5a-sparse-vector-sum", "[package5a]", function()
    local HighsSparseVectorSum = H.HighsSparseVectorSum
    local HighsCDouble = H.HighsCDouble
    local kDoubleMin = 2.2250738585072014e-308 -- std::numeric_limits<double>::min()

    local sum = HighsSparseVectorSum.new(6)
    REQUIRE(sum.values.n == 6 and sum.nonzeroinds.n == 0)
    REQUIRE(sum:getValue(3) == 0)
    sum:add(3, 1.5)
    sum:add(1, -2)
    sum:add(3, 0.25)
    REQUIRE(vecEqual(sum:getNonzeros(), vec(3, 1)))
    REQUIRE(sum:getValue(3) == 1.75 and sum:getValue(1) == -2 and sum:getValue(0) == 0)
    -- a sum that cancels stays in the list of nonzeros, with the smallest normal double as its value
    sum:add(1, 2)
    REQUIRE(sum:getValue(1) == kDoubleMin)
    REQUIRE(vecEqual(sum:getNonzeros(), vec(3, 1)))
    -- an added zero is recorded, too
    sum:add(5, 0)
    REQUIRE(sum:getValue(5) == kDoubleMin and vecEqual(sum:getNonzeros(), vec(3, 1, 5)))
    -- adding to it again does not list it twice
    sum:add(5, 4)
    REQUIRE(sum:getValue(5) == 4 + kDoubleMin and sum.nonzeroinds.n == 3)

    -- compensated: 1e16 + 1 - 1e16 is 1, not 0
    sum:add(0, 1e16)
    sum:add(0, 1)
    sum:add(0, -1e16)
    REQUIRE(sum:getValue(0) == 1)
    -- a HighsCDouble is added with its low part
    sum:add(2, HighsCDouble.new(1e16, 1))
    sum:add(2, HighsCDouble.new(-1e16, 0.5))
    REQUIRE(sum:getValue(2) == 1.5)
    local quad = sum:getValueCDouble(2)
    REQUIRE(getmetatable(quad) == HighsCDouble and quad:double() == 1.5)
    -- (a copy: changing it does not change the sum)
    quad:add(1)
    REQUIRE(sum:getValue(2) == 1.5)
    REQUIRE(vecEqual(sum:getNonzeros(), vec(3, 1, 5, 0, 2)))

    -- partition: as std::partition, those that satisfy the predicate first; returns how many
    local count = sum:partition(function(index) return index >= 2 end)
    REQUIRE(count == 3)
    REQUIRE(vecEqual(sum:getNonzeros(), vec(3, 2, 5, 0, 1)))
    REQUIRE(sum:partition(function() return true end) == 5)
    REQUIRE(sum:partition(function() return false end) == 0)
    REQUIRE(vecEqual(sum:getNonzeros(), vec(3, 2, 5, 0, 1)))

    -- cleanup: drops what the predicate calls zero, from the back, swapping the last one in
    local seen = {}
    sum:cleanup(function(pos, val)
        seen[#seen + 1] = pos
        return math.abs(val) <= 1e-9
    end)
    REQUIRE(table.concat(seen, " ") == "1 0 5 2 3")
    REQUIRE(vecEqual(sum:getNonzeros(), vec(3, 2, 5, 0)))
    REQUIRE(sum:getValue(1) == 0)
    sum:cleanup(function(pos) return pos == 2 end)
    REQUIRE(vecEqual(sum:getNonzeros(), vec(3, 0, 5)))
    REQUIRE(sum:getValue(2) == 0 and sum:getValue(0) == 1)

    -- clear: both ways (few nonzeros, many nonzeros)
    sum:clear()
    REQUIRE(sum.nonzeroinds.n == 0 and sum.values.n == 6)
    for index = 0, 5 do REQUIRE(sum:getValue(index) == 0) end
    sum:add(4, 1)
    sum:clear()
    REQUIRE(sum:getValue(4) == 0 and sum.nonzeroinds.n == 0)
    sum:add(4, 2)
    REQUIRE(sum:getValue(4) == 2 and vecEqual(sum:getNonzeros(), vec(4)))

    -- the default constructor, and setDimension
    local other = HighsSparseVectorSum.new()
    REQUIRE(other.values.n == 0)
    other:setDimension(3)
    REQUIRE(other.values.n == 3)
    other:add(2, 7)
    REQUIRE(other:getValue(2) == 7)
    -- against a dense sum
    local random = H.HighsRandom.new()
    local big = HighsSparseVectorSum.new(40)
    local dense = {}
    for index = 0, 39 do dense[index] = 0 end
    for _ = 1, 300 do
        local index = random:integer(0, 40)
        local value = random:integer(-8, 9) / 4
        big:add(index, value)
        dense[index] = dense[index] + value
    end
    local listed = {}
    for k = 0, big.nonzeroinds.n - 1 do
        REQUIRE(not listed[big.nonzeroinds[k]])
        listed[big.nonzeroinds[k]] = true
    end
    for index = 0, 39 do
        REQUIRE(near(big:getValue(index), dense[index], 1e-12))
        if dense[index] ~= 0 then REQUIRE(listed[index]) end
    end
end)

--------------------------------------------------------------------------
-- lp_data/HighsLpUtils
--------------------------------------------------------------------------

-- A column-wise LP from plain lists
local function makeLp(cost, col_lower, col_upper, row_lower, row_upper, start, index, value)
    local lp = H.HighsLp.new()
    lp.num_col_ = #cost
    lp.num_row_ = #row_lower
    lp.col_cost_ = H.vecFrom(cost)
    lp.col_lower_ = H.vecFrom(col_lower)
    lp.col_upper_ = H.vecFrom(col_upper)
    lp.row_lower_ = H.vecFrom(row_lower)
    lp.row_upper_ = H.vecFrom(row_upper)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.start_ = H.vecFrom(start)
    lp.a_matrix_.index_ = H.vecFrom(index)
    lp.a_matrix_.value_ = H.vecFrom(value)
    return lp
end

-- The LP used in most cases below, with a known optimum (checked with highspy 1.16.0):
--
--   min  -x0 - 2 x1 + 0.5 x2 + 3        (the 3 is the offset)
--   s.t.        x0 +   x1 + x2 <= 10    row 0
--          2 <= x0 -   x1      <=  8    row 1
--               x0 + 3 x1      == 12    row 2
--        0 <= x0 <= 6, 0 <= x1, -1 <= x2 <= 4
--
-- optimum: x = (6, 2, -1), objective -7.5, row activities (7, 4, 12),
-- column duals (-1/3, 0, 0.5), row duals (0, 0, -2/3), basis: x0 at upper, x1 basic, x2 at lower,
-- rows 0 and 1 basic, row 2 nonbasic (an equation: at lower).
local function smallLp()
    local lp = makeLp({ -1, -2, 0.5 }, { 0, 0, -1 }, { 6, inf, 4 }, { -inf, 2, 12 }, { 10, 8, 12 },
        { 0, 3, 6, 7 }, { 0, 1, 2, 0, 1, 2, 0 }, { 1, 1, 1, 1, -1, 3, 1 })
    lp.offset_ = 3
    return lp
end

local function interval(dimension, from, to)
    local index_collection = H.HighsIndexCollection.new()
    REQUIRE(H.create(index_collection, from, to, dimension) == H.kIndexCollectionCreateOk)
    return index_collection
end

local function set(dimension, entries)
    local index_collection = H.HighsIndexCollection.new()
    REQUIRE(H.create(index_collection, #entries, H.vecFrom(entries), dimension) == H.kIndexCollectionCreateOk)
    return index_collection
end

local function mask(dimension, entries)
    local index_collection = H.HighsIndexCollection.new()
    REQUIRE(H.create(index_collection, H.vecFrom(entries), dimension) == H.kIndexCollectionCreateOk)
    return index_collection
end

local function quietOptions()
    local options = H.HighsOptions.new()
    options.output_flag = false
    return options
end

TEST_CASE("5a-lp-assess", "[package5a][highs_data]", function()
    local options = quietOptions()

    -- an empty LP and a good LP
    REQUIRE(H.assessLp(H.HighsLp.new(), options) == HighsStatus.kOk)
    local lp = smallLp()
    local before = lp:copy()
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    REQUIRE(lp == before)
    REQUIRE(lp:assess(options) == HighsStatus.kOk)

    -- vectors of the wrong size
    lp = smallLp()
    H.vecResize(lp.col_cost_, 2)
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    H.vecResize(lp.row_upper_, 2)
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.num_col_ = -1
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    -- too long: trimmed, with a warning
    lp = smallLp()
    H.vecPush(lp.col_cost_, 99)
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kWarning)
    REQUIRE(lp.col_cost_.n == 3)

    -- bounds that cross are left for the solver to find (no error, no warning)
    lp = smallLp()
    lp.col_lower_[0], lp.col_upper_[0] = 7, 6
    lp.row_lower_[1], lp.row_upper_[1] = 9, 8
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    REQUIRE(lp.col_lower_[0] == 7 and lp.col_upper_[0] == 6)
    -- a lower bound of +infinity or an upper bound of -infinity is an error
    lp = smallLp()
    lp.col_lower_[1] = inf
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.col_upper_[1] = -inf
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.row_lower_[0] = 1e20
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.row_upper_[0] = -1e20
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    -- finite bounds beyond infinite_bound become infinite
    lp = smallLp()
    lp.col_lower_[2] = -1e20
    lp.col_upper_[2] = 1e25
    lp.row_lower_[1] = -3e20
    lp.row_upper_[1] = 1e20
    lp.col_upper_[0] = 9.9e19
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    REQUIRE(lp.col_lower_[2] == -inf and lp.col_upper_[2] == inf)
    REQUIRE(lp.row_lower_[1] == -inf and lp.row_upper_[1] == inf)
    REQUIRE(lp.col_upper_[0] == 9.9e19)
    -- with a smaller infinite_bound
    options.infinite_bound = 1e15
    lp = smallLp()
    lp.col_upper_[0] = 1e15
    lp.row_lower_[0] = -2e15
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    REQUIRE(lp.col_upper_[0] == inf and lp.row_lower_[0] == -inf)
    options.infinite_bound = 1e20

    -- costs beyond infinite_cost become infinite and are flagged
    lp = smallLp()
    REQUIRE(lp.has_infinite_cost_ == false)
    lp.col_cost_[0] = 1e20
    lp.col_cost_[2] = -3e21
    lp.col_cost_[1] = 9e19
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    REQUIRE(lp.col_cost_[0] == inf and lp.col_cost_[2] == -inf and lp.col_cost_[1] == 9e19)
    REQUIRE(lp.has_infinite_cost_ == true)

    -- the matrix: indices out of range and duplicates are errors
    lp = smallLp()
    lp.a_matrix_.index_[2] = 3
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.a_matrix_.index_[2] = -1
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.a_matrix_.index_[1] = 0
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.a_matrix_.start_[1] = 4
    lp.a_matrix_.start_[2] = 3
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.a_matrix_.start_[0] = 1
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    -- a large value is an error
    lp = smallLp()
    lp.a_matrix_.value_[4] = 1e15
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.a_matrix_.value_[4] = -9e14
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    -- small values are taken out, with a warning; explicit zeros without one
    lp = smallLp()
    lp.a_matrix_.value_[1] = 1e-10
    lp.a_matrix_.value_[5] = -1e-9
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kWarning)
    REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 2, 4, 5)))
    REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 2, 0, 1, 0)))
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 1, 1, -1, 1)))
    lp = smallLp()
    lp.a_matrix_.value_[6] = 0
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 3, 6, 6)) and lp.a_matrix_.index_.n == 6)
    -- with other limits
    options.small_matrix_value = 0.5
    options.large_matrix_value = 2.5
    lp = smallLp()
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError) -- the 3
    lp = smallLp()
    lp.a_matrix_.value_[5] = 2.5
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError) -- a value equal to the limit is large, too
    lp = smallLp()
    lp.a_matrix_.value_[5] = 2
    lp.a_matrix_.value_[0] = 0.5
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kWarning) -- and one equal to the small limit is small
    REQUIRE(lp.a_matrix_.index_.n == 6 and lp.a_matrix_.value_[0] == 1 and lp.a_matrix_.index_[0] == 1)
    options = quietOptions()

    -- no rows: the matrix is still assessed
    lp = makeLp({ 1, 2 }, { 0, 0 }, { 1, 1 }, {}, {}, { 0, 0, 0 }, {}, {})
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    -- no columns: only the row bounds
    lp = makeLp({}, {}, {}, { 0, 1 }, { 1, 2 }, { 0 }, {}, {})
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    lp.row_lower_[0] = inf
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)

    -- a row-wise matrix is assessed as it stands
    lp = smallLp()
    lp:ensureRowwise()
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    REQUIRE(lp:isRowwise())
    lp.a_matrix_.index_[0] = 5
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
end)

TEST_CASE("5a-lp-assess-nan", "[package5a][highs_data]", function()
    -- HiGHS has no test for NaN in assessLp: what happens is what its comparisons give. A NaN bound
    -- fails the test that the bound is not infinite the wrong way, so it is an error; a NaN cost or
    -- matrix value passes every comparison and is left for the caller (the Highs class) to find.
    local options = quietOptions()
    local nan = 0 / 0
    local lp = smallLp()
    lp.col_lower_[1] = nan
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.col_upper_[1] = nan
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.row_lower_[0] = nan
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.row_upper_[2] = nan
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kError)
    lp = smallLp()
    lp.col_cost_[0] = nan
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    REQUIRE(lp.col_cost_[0] ~= lp.col_cost_[0] and lp.has_infinite_cost_ == false)
    lp = smallLp()
    lp.a_matrix_.value_[3] = nan
    REQUIRE(H.assessLp(lp, options) == HighsStatus.kOk)
    REQUIRE(lp.a_matrix_.index_.n == 7 and lp.a_matrix_.value_[3] ~= lp.a_matrix_.value_[3])
end)

TEST_CASE("5a-lp-assess-costs-bounds", "[package5a][highs_data]", function()
    local options = quietOptions()
    local status, has_infinite_cost

    -- assessCosts over an interval, a set and a mask: the data is by the entries of the collection
    local cost = vec(1, 1e20, -1e21, 5)
    status, has_infinite_cost = H.assessCosts(options, 0, interval(4, 0, 3), cost, false, 1e20)
    REQUIRE(status == HighsStatus.kOk and has_infinite_cost == true)
    REQUIRE(vecEqual(cost, vec(1, inf, -inf, 5)))
    cost = vec(1, 2, 3)
    status, has_infinite_cost = H.assessCosts(options, 0, interval(3, 0, 2), cost, false, 1e20)
    REQUIRE(status == HighsStatus.kOk and has_infinite_cost == false)
    -- (the flag is only ever set)
    status, has_infinite_cost = H.assessCosts(options, 0, interval(3, 0, 2), cost, true, 1e20)
    REQUIRE(has_infinite_cost == true)
    -- an interval inside the model: the data starts at entry 0
    cost = vec(4, 1e30)
    status, has_infinite_cost = H.assessCosts(options, 0, interval(10, 5, 6), cost, false, 1e20)
    REQUIRE(has_infinite_cost and vecEqual(cost, vec(4, inf)))
    -- an empty interval
    cost = vec(1e30)
    status, has_infinite_cost = H.assessCosts(options, 0, interval(10, 5, 4), cost, false, 1e20)
    REQUIRE(status == HighsStatus.kOk and has_infinite_cost == false and cost[0] == 1e30)
    -- a set: entry k of the data is for column set[k]
    cost = vec(1e25, 2, -1e25)
    status, has_infinite_cost = H.assessCosts(options, 0, set(10, { 1, 4, 7 }), cost, false, 1e20)
    REQUIRE(has_infinite_cost and vecEqual(cost, vec(inf, 2, -inf)))
    -- a mask: the data is over all columns, only the masked ones are looked at
    cost = vec(1e25, 2, -1e25, 1e25)
    status, has_infinite_cost = H.assessCosts(options, 0, mask(4, { 0, 1, 1, 1 }), cost, false, 1e20)
    REQUIRE(has_infinite_cost and vecEqual(cost, vec(1e25, 2, -inf, inf)))
    -- another limit
    cost = vec(10, -10, 9)
    status, has_infinite_cost = H.assessCosts(options, 0, interval(3, 0, 2), cost, false, 10)
    REQUIRE(has_infinite_cost and vecEqual(cost, vec(inf, -inf, 9)))

    -- assessBounds
    local lower, upper = vec(0, -1e20, 3, -inf), vec(1, 1e20, 2, inf)
    REQUIRE(H.assessBounds(options, "Col", 0, interval(4, 0, 3), lower, upper, 1e20, nil) == HighsStatus.kOk)
    REQUIRE(vecEqual(lower, vec(0, -inf, 3, -inf)) and vecEqual(upper, vec(1, inf, 2, inf)))
    lower, upper = vec(1e20), vec(inf)
    REQUIRE(H.assessBounds(options, "Row", 0, interval(1, 0, 0), lower, upper, 1e20, nil) == HighsStatus.kError)
    lower, upper = vec(-inf), vec(-1e20)
    REQUIRE(H.assessBounds(options, "Row", 0, interval(1, 0, 0), lower, upper, 1e20, nil) == HighsStatus.kError)
    lower, upper = vec(inf), vec(inf)
    REQUIRE(H.assessBounds(options, "Row", 0, interval(1, 0, 0), lower, upper, 1e20, nil) == HighsStatus.kError)
    -- set and mask, with names (only used in messages)
    lower, upper = vec(0, -5e20), vec(2e20, 7)
    REQUIRE(H.assessBounds(options, "Col", 0, set(9, { 2, 5 }), lower, upper, 1e20, nil, vec("a", "b", "c", "d",
        "e", "f", "g", "h", "i")) == HighsStatus.kOk)
    REQUIRE(vecEqual(lower, vec(0, -inf)) and vecEqual(upper, vec(inf, 7)))
    lower, upper = vec(1e20, -5e20, 0), vec(2e20, 7, -1e20)
    REQUIRE(H.assessBounds(options, "Col", 0, mask(3, { 0, 1, 0 }), lower, upper, 1e20, nil) == HighsStatus.kOk)
    REQUIRE(vecEqual(lower, vec(1e20, -inf, 0)) and vecEqual(upper, vec(2e20, 7, -1e20)))
    -- crossing bounds: fine, and so they are for a semi-variable
    lower, upper = vec(5, 5), vec(1, 1)
    REQUIRE(H.assessBounds(options, "Col", 0, interval(2, 0, 1), lower, upper, 1e20,
        vec(HighsVarType.kContinuous, HighsVarType.kSemiContinuous)) == HighsStatus.kOk)
    REQUIRE(vecEqual(lower, vec(5, 5)) and vecEqual(upper, vec(1, 1)))

    -- cleanBounds: tiny inconsistencies are resolved to the middle, larger ones are an error
    local lp = smallLp()
    REQUIRE(H.cleanBounds(options, lp) == HighsStatus.kOk)
    lp.col_lower_[0], lp.col_upper_[0] = 1 + 1e-9, 1
    lp.row_lower_[2], lp.row_upper_[2] = 12 + 4e-8, 12
    REQUIRE(H.cleanBounds(options, lp) == HighsStatus.kWarning)
    REQUIRE(lp.col_lower_[0] == lp.col_upper_[0] and near(lp.col_lower_[0], 1 + 5e-10, 1e-15))
    REQUIRE(lp.row_lower_[2] == lp.row_upper_[2] and near(lp.row_lower_[2], 12 + 2e-8, 1e-13))
    REQUIRE(H.cleanBounds(options, lp) == HighsStatus.kOk)
    lp.col_lower_[1], lp.col_upper_[1] = 2, 1
    REQUIRE(H.cleanBounds(options, lp) == HighsStatus.kError)
    lp = smallLp()
    lp.row_lower_[0], lp.row_upper_[0] = 11, 10
    REQUIRE(H.cleanBounds(options, lp) == HighsStatus.kError)
end)

TEST_CASE("5a-lp-semi-variables", "[package5a][highs_data]", function()
    local options = quietOptions()
    local kSC, kSI, kC, kI = HighsVarType.kSemiContinuous, HighsVarType.kSemiInteger, HighsVarType.kContinuous,
        HighsVarType.kInteger
    local status, mods

    -- no integrality: nothing
    local lp = smallLp()
    status, mods = H.assessSemiVariables(lp, options)
    REQUIRE(status == HighsStatus.kOk and mods == false)
    REQUIRE(H.relaxSemiVariables(lp) == false)

    -- a proper semi-continuous and an integer variable: nothing to change
    lp = smallLp()
    lp.integrality_ = vec(kSC, kI, kC)
    lp.col_lower_[0] = 1
    status, mods = H.assessSemiVariables(lp, options)
    REQUIRE(status == HighsStatus.kOk and mods == false and lp.mods_:isClear())

    -- only continuous variables although there is an integrality: a warning
    lp = smallLp()
    lp.integrality_ = vec(kC, kC, kC)
    status, mods = H.assessSemiVariables(lp, options)
    REQUIRE(status == HighsStatus.kWarning and mods == false)

    -- zero lower bound: not semi; inconsistent bounds: fixed at zero; a huge upper bound: tightened
    lp = makeLp({ 1, 1, 1, 1, 1 }, { 0, 0, 5, 2, 1 }, { 6, 7, 4, 1e6, inf }, {}, {}, { 0, 0, 0, 0, 0, 0 }, {}, {})
    lp.integrality_ = vec(kSC, kSI, kSI, kSC, kSI)
    status, mods = H.assessSemiVariables(lp, options)
    REQUIRE(status == HighsStatus.kWarning and mods == true)
    REQUIRE(vecEqual(lp.integrality_, vec(kC, kI, kC, kSC, kSI)))
    REQUIRE(lp.col_lower_[2] == 0 and lp.col_upper_[2] == 0)
    REQUIRE(lp.col_upper_[3] == H.kMaxSemiVariableUpper and lp.col_upper_[4] == H.kMaxSemiVariableUpper)
    local m = lp.mods_
    REQUIRE(vecEqual(m.save_non_semi_variable_index, vec(0, 1)))
    REQUIRE(vecEqual(m.save_inconsistent_semi_variable_index, vec(2)))
    REQUIRE(vecEqual(m.save_inconsistent_semi_variable_lower_bound_value, vec(5)))
    REQUIRE(vecEqual(m.save_inconsistent_semi_variable_upper_bound_value, vec(4)))
    REQUIRE(vecEqual(m.save_inconsistent_semi_variable_type, vec(kSI)))
    REQUIRE(vecEqual(m.save_tightened_semi_variable_upper_bound_index, vec(3, 4)))
    REQUIRE(vecEqual(m.save_tightened_semi_variable_upper_bound_value, vec(1e6, inf)))
    -- are the tightened upper bounds active?
    REQUIRE(H.activeModifiedUpperBounds(options, lp, vec(0, 0, 0, 10, 20)) == false)
    REQUIRE(H.activeModifiedUpperBounds(options, lp, vec(0, 0, 0, 10, 1e5)) == true)
    REQUIRE(H.activeModifiedUpperBounds(options, lp, vec(0, 0, 0, 1e5 - 1e-8, 20)) == true)
    -- HighsLp::unapplyMods puts the LP back
    lp:unapplyMods()
    REQUIRE(vecEqual(lp.integrality_, vec(kSC, kSI, kSI, kSC, kSI)))
    REQUIRE(vecEqual(lp.col_lower_, vec(0, 0, 5, 2, 1)) and vecEqual(lp.col_upper_, vec(6, 7, 4, 1e6, inf)))

    -- a negative lower bound, or a lower bound too large for the upper bound to be tightened: errors,
    -- and then nothing is changed
    lp = makeLp({ 1, 1, 1, 1 }, { -1, 0, 5, 2 }, { 6, 7, 4, 1e6 }, {}, {}, { 0, 0, 0, 0, 0 }, {}, {})
    lp.integrality_ = vec(kSC, kSI, kSI, kSC)
    status, mods = H.assessSemiVariables(lp, options)
    -- (as in HiGHS, the flag still says that there are variables that are not semi, although their
    -- types are left alone)
    REQUIRE(status == HighsStatus.kError and mods == true)
    REQUIRE(vecEqual(lp.integrality_, vec(kSC, kSI, kSI, kSC)))
    REQUIRE(vecEqual(lp.col_upper_, vec(6, 7, 4, 1e6)) and vecEqual(lp.col_lower_, vec(-1, 0, 5, 2)))
    REQUIRE(lp.mods_:isClear())
    lp = makeLp({ 1 }, { 2e4 }, { 1e6 }, {}, {}, { 0, 0 }, {}, {})
    lp.integrality_ = vec(kSC)
    status, mods = H.assessSemiVariables(lp, options)
    REQUIRE(status == HighsStatus.kError and mods == false and lp.col_upper_[0] == 1e6)
    -- at the limit: 10 * lower == kMaxSemiVariableUpper can still be tightened
    lp = makeLp({ 1 }, { 1e4 }, { 1e6 }, {}, {}, { 0, 0 }, {}, {})
    lp.integrality_ = vec(kSC)
    status, mods = H.assessSemiVariables(lp, options)
    REQUIRE(status == HighsStatus.kWarning and mods == true and lp.col_upper_[0] == 1e5)

    -- relaxSemiVariables: lower bounds of semi-variables to zero, the old ones saved
    lp = makeLp({ 1, 1, 1 }, { 1, 2, 3 }, { 6, 7, 8 }, {}, {}, { 0, 0, 0, 0 }, {}, {})
    lp.integrality_ = vec(kSC, kI, kSI)
    REQUIRE(H.relaxSemiVariables(lp) == true)
    REQUIRE(vecEqual(lp.col_lower_, vec(0, 2, 0)))
    REQUIRE(vecEqual(lp.mods_.save_relaxed_semi_variable_lower_bound_index, vec(0, 2)))
    REQUIRE(vecEqual(lp.mods_.save_relaxed_semi_variable_lower_bound_value, vec(1, 3)))
    lp:unapplyMods()
    REQUIRE(vecEqual(lp.col_lower_, vec(1, 2, 3)))
    lp.integrality_ = vec(kC, kI, kI)
    REQUIRE(H.relaxSemiVariables(lp) == false)
end)

TEST_CASE("5a-lp-user-scale", "[package5a][highs_data]", function()
    local options = quietOptions()
    local data = H.HighsUserScaleData.new()
    H.initialiseUserScaleData(options, data)
    REQUIRE(data.user_objective_scale == 0 and data.user_bound_scale == 0)
    REQUIRE(data.infinite_cost == 1e20 and data.infinite_bound == 1e20)
    REQUIRE(data.small_matrix_value == 1e-9 and data.large_matrix_value == 1e15)
    REQUIRE(data.applied == false)

    -- no scaling: nothing changes
    local lp = smallLp()
    lp.integrality_ = vec(HighsVarType.kContinuous, HighsVarType.kInteger, HighsVarType.kContinuous)
    local before = lp:copy()
    REQUIRE(H.userScaleLp(lp, data, options.log_options) == HighsStatus.kOk)
    REQUIRE(lp == before)

    -- bounds by 2^2 and costs by 2^1. A continuous column has its bounds scaled; an integer column
    -- keeps its bounds and has its cost and its matrix column scaled instead.
    options.user_bound_scale = 2
    options.user_objective_scale = 1
    H.initialiseUserScaleData(options, data)
    -- a dry run changes nothing but counts
    H.userScaleLp(lp, data, false)
    REQUIRE(lp == before)
    REQUIRE(data.num_infinite_costs == 0 and data.num_infinite_col_bounds == 0 and data.num_infinite_row_bounds == 0)
    REQUIRE(H.userScaleLp(lp, data, options.log_options) == HighsStatus.kOk)
    REQUIRE(vecEqual(lp.col_cost_, vec(-2, -16, 1)))
    REQUIRE(lp.offset_ == 24)
    REQUIRE(vecEqual(lp.col_lower_, vec(0, 0, -4)) and vecEqual(lp.col_upper_, vec(24, inf, 16)))
    REQUIRE(vecEqual(lp.row_lower_, vec(-inf, 8, 48)) and vecEqual(lp.row_upper_, vec(40, 32, 48)))
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 1, 1, 4, -4, 12, 1)))
    -- the same on a row-wise matrix
    local rowwise = before:copy()
    rowwise:ensureRowwise()
    H.userScaleLp(rowwise, data)
    rowwise:ensureColwise()
    REQUIRE(vecEqual(rowwise.a_matrix_.value_, vec(1, 1, 1, 4, -4, 12, 1)))
    -- without integrality all columns are continuous: costs by 2 only, the matrix untouched
    lp = smallLp()
    H.userScaleLp(lp, data)
    REQUIRE(vecEqual(lp.col_cost_, vec(-2, -4, 1)) and lp.offset_ == 24)
    REQUIRE(vecEqual(lp.col_lower_, vec(0, 0, -4)) and vecEqual(lp.col_upper_, vec(24, inf, 16)))
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 1, 1, 1, -1, 3, 1)))

    -- the parts
    local cost = vec(3, 5)
    local offset = H.userScaleCosts(vec(), 1.5, cost, data, true)
    REQUIRE(offset == 12 and vecEqual(cost, vec(6, 10)))
    offset = H.userScaleCosts(vec(), 1.5, cost, data, false)
    REQUIRE(offset == 1.5 and vecEqual(cost, vec(6, 10)))

    -- scaling that makes values infinite is an error, and then nothing is applied
    options.user_bound_scale = 0
    options.user_objective_scale = 10
    options.infinite_cost = 1000
    H.initialiseUserScaleData(options, data)
    lp = smallLp()
    before = lp:copy()
    REQUIRE(H.userScaleLp(lp, data, options.log_options) == HighsStatus.kError)
    REQUIRE(lp == before)
    REQUIRE(data.num_infinite_costs == 2)
    local is_error, message = data:scaleError()
    REQUIRE(is_error and message == "User scaling of 2**(10) for costs yields 2 infinite costs\n")
    REQUIRE(H.userScaleStatus(options.log_options, data) == HighsStatus.kError)

    options = quietOptions()
    options.user_bound_scale = 3
    options.infinite_bound = 50
    options.large_matrix_value = 20
    options.small_matrix_value = 8
    H.initialiseUserScaleData(options, data)
    lp = smallLp()
    lp.integrality_ = vec(HighsVarType.kContinuous, HighsVarType.kInteger, HighsVarType.kContinuous)
    REQUIRE(H.userScaleLp(lp, data, options.log_options) == HighsStatus.kError)
    -- column bounds: 6 * 8 = 48 is fine; no column bound is over 50. Row bounds: 80, 64 and 96 twice
    REQUIRE(data.num_infinite_col_bounds == 0)
    REQUIRE(data.num_infinite_row_bounds == 4)
    -- the integer column: 8 and -8 are small (<= 8), 24 is large (>= 20)
    REQUIRE(data.num_small_matrix_values == 2 and data.num_large_matrix_values == 1)
    is_error, message = data:scaleError()
    REQUIRE(is_error and message ==
        "User scaling of 2**(3) for bounds yields 4 infinite row bounds, and 1 large matrix value\n")
    local is_warning
    is_warning, message = data:scaleWarning()
    REQUIRE(is_warning and message == "User scaling of 2**(3) for bounds yields 2 small matrix values\n")
    -- only small values: a warning, and the scaling is applied
    options.infinite_bound = 1e20
    options.large_matrix_value = 1e15
    H.initialiseUserScaleData(options, data)
    REQUIRE(H.userScaleLp(lp, data, options.log_options) == HighsStatus.kWarning)
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 1, 1, 8, -8, 24, 1)))
    REQUIRE(data:scaleError() == false)
    -- all the parts of the error message
    data.user_objective_scale = -2
    data.num_infinite_costs = 1
    data.num_infinite_hessian_values = 2
    data.num_infinite_col_bounds = 1
    data.num_infinite_row_bounds = 1
    data.num_large_matrix_values = 0
    is_error, message = data:scaleError()
    REQUIRE(message == "User scaling of 2**(-2) for costs and 2**(3) for bounds yields 1 infinite cost," ..
        " 2 infinite Hessian valuess, 1 infinite column bound and 1 infinite row bound\n")

    REQUIRE(H.highsVarTypeToString(HighsVarType.kContinuous) == "continuous")
    REQUIRE(H.highsVarTypeToString(HighsVarType.kInteger) == "integer")
    REQUIRE(H.highsVarTypeToString(HighsVarType.kSemiContinuous) == "semi continuous")
    REQUIRE(H.highsVarTypeToString(HighsVarType.kSemiInteger) == "semi integer")
    REQUIRE(H.highsVarTypeToString(HighsVarType.kImplicitInteger) == "implicit integer")
    REQUIRE(H.highsVarTypeToString(5) == "unknown" and H.highsVarTypeToString(-1) == "unknown")
end)

TEST_CASE("5a-lp-scale", "[package5a][highs_data]", function()
    local options = quietOptions()

    -- values within [0.2, 5]: no scaling
    local lp = smallLp()
    local before = lp:copy()
    REQUIRE(H.considerScaling(options, lp) == false)
    REQUIRE(lp.is_scaled_ == false and lp.scale_.has_scaling == false)
    REQUIRE(lp.scale_.strategy == H.kSimplexScaleStrategyEquilibration)
    REQUIRE(lp:equalButForScalingAndNames(before))

    -- max-value scaling, by hand:
    --      c0    c1          row maxima 8 and 16: row factors 1/8 and 1/16, giving
    -- r0    4     8             0.5      1
    -- r1    0.5  16             0.03125  1
    -- column maxima 0.5 and 1: column factors 2 and 1, giving  1 1 / 0.0625 1
    local function unscaled()
        return makeLp({ 3, 5 }, { 0, -2 }, { 4, 6 }, { 1, -inf }, { 8, 32 }, { 0, 2, 4 }, { 0, 1, 0, 1 }, { 4, 0.5, 8, 16 })
    end
    lp = unscaled()
    options.simplex_scale_strategy = H.kSimplexScaleStrategyMaxValue
    REQUIRE(H.considerScaling(options, lp) == true)
    REQUIRE(lp.is_scaled_ == true and lp.scale_.has_scaling == true)
    REQUIRE(lp.scale_.strategy == H.kSimplexScaleStrategyMaxValue)
    REQUIRE(lp.scale_.num_col == 2 and lp.scale_.num_row == 2 and lp.scale_.cost == 1)
    REQUIRE(vecEqual(lp.scale_.row, vec(1 / 8, 1 / 16)) and vecEqual(lp.scale_.col, vec(2, 1)))
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 0.0625, 1, 1)))
    REQUIRE(vecEqual(lp.col_cost_, vec(6, 5)))
    REQUIRE(vecEqual(lp.col_lower_, vec(0, -2)) and vecEqual(lp.col_upper_, vec(2, 6)))
    REQUIRE(vecEqual(lp.row_lower_, vec(1 / 8, -inf)) and vecEqual(lp.row_upper_, vec(1, 2)))
    -- nothing new the second time
    REQUIRE(H.considerScaling(options, lp) == false)
    REQUIRE(lp.is_scaled_ == true)
    -- HighsLp::unapplyScale gives the LP back, and considerScaling applies the known factors again
    lp:unapplyScale()
    REQUIRE(lp.is_scaled_ == false and lp:equalButForScalingAndNames(unscaled()))
    REQUIRE(H.considerScaling(options, lp) == false)
    REQUIRE(lp.is_scaled_ == true and vecEqual(lp.a_matrix_.value_, vec(1, 0.0625, 1, 1)))
    -- a solution of the scaled LP in terms of the unscaled one
    local solution = H.HighsSolution.new()
    solution.col_value = vec(1, 3)
    solution.col_dual = vec(4, 5)
    solution.row_value = vec(0.5, 2)
    solution.row_dual = vec(8, 16)
    H.unscaleSolution(solution, lp.scale_)
    REQUIRE(vecEqual(solution.col_value, vec(2, 3)) and vecEqual(solution.col_dual, vec(2, 5)))
    REQUIRE(vecEqual(solution.row_value, vec(4, 32)) and vecEqual(solution.row_dual, vec(1, 1)))
    -- scaling switched off: the factors are cleared (the LP is expected to be unscaled by then, as it
    -- is when the Highs class has taken it back from the simplex solver)
    options.simplex_scale_strategy = H.kSimplexScaleStrategyOff
    lp:unapplyScale()
    REQUIRE(H.considerScaling(options, lp) == true)
    REQUIRE(lp.is_scaled_ == false and lp.scale_.has_scaling == false)
    REQUIRE(lp:equalButForScalingAndNames(unscaled()))
    REQUIRE(H.considerScaling(options, lp) == false)
    -- the limit on the factors: 2^allowed_matrix_scale_factor
    options.simplex_scale_strategy = H.kSimplexScaleStrategyMaxValue
    options.allowed_matrix_scale_factor = 2
    lp = unscaled()
    REQUIRE(H.considerScaling(options, lp) == true)
    REQUIRE(vecEqual(lp.scale_.row, vec(1 / 4, 1 / 4)) and vecEqual(lp.scale_.col, vec(1, 1 / 4)))
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 0.125, 0.5, 1)))
    options.allowed_matrix_scale_factor = 20
    -- max-value scaling that does not improve the ratio of the values is abandoned
    lp = makeLp({ 1, 1 }, { 0, 0 }, { 1, 1 }, { 0, 0 }, { 1, 1 }, { 0, 2, 4 }, { 0, 1, 0, 1 }, { 16, 16, 16, 16 })
    before = lp:copy()
    REQUIRE(H.considerScaling(options, lp) == false)
    REQUIRE(lp.is_scaled_ == false and lp:equalButForScalingAndNames(before))
    REQUIRE(lp.scale_.strategy == H.kSimplexScaleStrategyMaxValue)

    -- equilibration: the factors are powers of two, the scaled matrix is the original times them,
    -- and the range of the values shrinks
    for _, strategy in ipairs({ H.kSimplexScaleStrategyEquilibration, H.kSimplexScaleStrategyForcedEquilibration,
        H.kSimplexScaleStrategyChoose }) do
        options.simplex_scale_strategy = strategy
        lp = makeLp({ 1, 0.01, 200 }, { 0, 0, 0 }, { 10, 10, 10 }, { 1, 2 }, { 100, 200 }, { 0, 2, 4, 5 },
            { 0, 1, 0, 1, 1 }, { 1000, 2, 0.5, 0.001, 64 })
        before = lp:copy()
        REQUIRE(H.considerScaling(options, lp) == true)
        REQUIRE(lp.is_scaled_ == true)
        local expected_strategy = strategy == H.kSimplexScaleStrategyChoose and
            H.kSimplexScaleStrategyForcedEquilibration or strategy
        REQUIRE(lp.scale_.strategy == expected_strategy)
        local min_value, max_value = inf, 0
        for iCol = 0, 2 do
            local col_scale = lp.scale_.col[iCol]
            local _, exponent = math.frexp(col_scale)
            REQUIRE(col_scale == math.ldexp(0.5, exponent))
            REQUIRE(col_scale >= 2 ^ -20 and col_scale <= 2 ^ 20)
            REQUIRE(lp.col_cost_[iCol] == before.col_cost_[iCol] * col_scale)
            REQUIRE(lp.col_upper_[iCol] == before.col_upper_[iCol] / col_scale)
            for iEl = lp.a_matrix_.start_[iCol], lp.a_matrix_.start_[iCol + 1] - 1 do
                local iRow = lp.a_matrix_.index_[iEl]
                REQUIRE(lp.a_matrix_.value_[iEl] == before.a_matrix_.value_[iEl] * col_scale * lp.scale_.row[iRow])
                min_value = math.min(min_value, math.abs(lp.a_matrix_.value_[iEl]))
                max_value = math.max(max_value, math.abs(lp.a_matrix_.value_[iEl]))
            end
        end
        for iRow = 0, 1 do
            REQUIRE(lp.row_lower_[iRow] == before.row_lower_[iRow] * lp.scale_.row[iRow])
            REQUIRE(lp.row_upper_[iRow] == before.row_upper_[iRow] * lp.scale_.row[iRow])
        end
        REQUIRE(max_value / min_value < 1000 / 0.001)
        lp:unapplyScale()
        REQUIRE(lp:equalButForScalingAndNames(before))
    end
    -- forced scaling of a matrix that would otherwise be left alone
    options.simplex_scale_strategy = H.kSimplexScaleStrategyMaxValue
    lp = makeLp({ 1, 1 }, { 0, 0 }, { 1, 1 }, { 0, 0 }, { 1, 1 }, { 0, 2, 4 }, { 0, 1, 0, 1 }, { 4, 1, 1, 0.25 })
    H.scaleLp(options, lp)
    REQUIRE(lp.is_scaled_ == false)
    H.scaleLp(options, lp, true)
    REQUIRE(lp.is_scaled_ == true)
    REQUIRE(vecEqual(lp.scale_.row, vec(0.25, 1)) and vecEqual(lp.scale_.col, vec(1, 4)))
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 1, 1, 1)))

    -- applyScalingToLpCol and applyScalingToLpRow
    lp = smallLp()
    REQUIRE(H.applyScalingToLpCol(lp, -1, 2) == HighsStatus.kError)
    REQUIRE(H.applyScalingToLpCol(lp, 3, 2) == HighsStatus.kError)
    REQUIRE(H.applyScalingToLpCol(lp, 0, 0) == HighsStatus.kError)
    REQUIRE(H.applyScalingToLpCol(lp, 0, 2) == HighsStatus.kOk)
    REQUIRE(lp.col_cost_[0] == -2 and lp.col_lower_[0] == 0 and lp.col_upper_[0] == 3)
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(2, 2, 2, 1, -1, 3, 1)))
    -- a negative factor swaps the bounds
    REQUIRE(H.applyScalingToLpCol(lp, 2, -2) == HighsStatus.kOk)
    REQUIRE(lp.col_cost_[2] == -1 and lp.col_lower_[2] == -2 and lp.col_upper_[2] == 0.5)
    REQUIRE(lp.a_matrix_.value_[6] == -2)
    REQUIRE(H.applyScalingToLpRow(lp, -1, 2) == HighsStatus.kError)
    REQUIRE(H.applyScalingToLpRow(lp, 3, 2) == HighsStatus.kError)
    REQUIRE(H.applyScalingToLpRow(lp, 1, 0) == HighsStatus.kError)
    REQUIRE(H.applyScalingToLpRow(lp, 1, 0.5) == HighsStatus.kOk)
    REQUIRE(lp.row_lower_[1] == 1 and lp.row_upper_[1] == 4)
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(2, 1, 2, 1, -0.5, 3, -2)))
    REQUIRE(H.applyScalingToLpRow(lp, 0, -1) == HighsStatus.kOk)
    REQUIRE(lp.row_lower_[0] == -10 and lp.row_upper_[0] == inf)
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(-2, 1, 2, -1, -0.5, 3, 2)))
end)

TEST_CASE("5a-lp-modify", "[package5a][highs_data]", function()
    local options = quietOptions()
    local kC, kI = HighsVarType.kContinuous, HighsVarType.kInteger

    -- appendColsToLpVectors / appendRowsToLpVectors: only the vectors (the matrix and the dimensions
    -- are the caller's business)
    local lp = smallLp()
    H.appendColsToLpVectors(lp, 0, vec(), vec(), vec())
    REQUIRE(lp.col_cost_.n == 3)
    H.appendColsToLpVectors(lp, 2, vec(7, 8), vec(-1, -2), vec(1, 2))
    REQUIRE(vecEqual(lp.col_cost_, vec(-1, -2, 0.5, 7, 8)))
    REQUIRE(vecEqual(lp.col_lower_, vec(0, 0, -1, -1, -2)) and vecEqual(lp.col_upper_, vec(6, inf, 4, 1, 2)))
    REQUIRE(lp.num_col_ == 3 and lp.integrality_.n == 0 and lp.col_names_.n == 0)
    H.appendRowsToLpVectors(lp, 0, vec(), vec())
    H.appendRowsToLpVectors(lp, 1, vec(-5), vec(5))
    REQUIRE(vecEqual(lp.row_lower_, vec(-inf, 2, 12, -5)) and vecEqual(lp.row_upper_, vec(10, 8, 12, 5)))
    REQUIRE(lp.num_row_ == 3 and lp.row_names_.n == 0)
    -- with integrality and names: new columns are continuous, new names blank
    lp = smallLp()
    lp.integrality_ = vec(kC, kI, kC)
    lp.col_names_ = vec("x0", "x1", "x2")
    lp.row_names_ = vec("r0", "r1", "r2")
    H.appendColsToLpVectors(lp, 1, vec(7), vec(-1), vec(1))
    REQUIRE(vecEqual(lp.integrality_, vec(kC, kI, kC, kC)))
    REQUIRE(vecEqual(lp.col_names_, vec("x0", "x1", "x2", "")))
    H.appendRowsToLpVectors(lp, 2, vec(1, 2), vec(3, 4))
    REQUIRE(vecEqual(lp.row_names_, vec("r0", "r1", "r2", "", "")))

    -- deleteScale: the scale factors of the deleted columns go, the others move up (the vector keeps
    -- its length: the caller resizes)
    local scale = vec(1, 2, 3, 4, 5, 6)
    H.deleteScale(scale, interval(6, 1, 2))
    REQUIRE(scale[0] == 1 and scale[1] == 4 and scale[2] == 5 and scale[3] == 6)
    scale = vec(1, 2, 3, 4, 5, 6)
    H.deleteScale(scale, set(6, { 0, 3, 4 }))
    REQUIRE(scale[0] == 2 and scale[1] == 3 and scale[2] == 6)
    scale = vec(1, 2, 3, 4, 5, 6)
    H.deleteScale(scale, mask(6, { 0, 1, 0, 0, 1, 1 }))
    REQUIRE(scale[0] == 1 and scale[1] == 3 and scale[2] == 4)
    scale = vec(1, 2, 3)
    H.deleteScale(scale, interval(3, 2, 1))
    REQUIRE(vecEqual(scale, vec(1, 2, 3)))
    scale = vec(1, 2, 3)
    H.deleteScale(scale, interval(3, 0, 2))
    REQUIRE(scale.n == 3)

    -- the same deletions on the LP itself, with HighsLp::deleteCols and deleteRows
    lp = smallLp()
    lp:deleteCols(interval(3, 1, 1))
    REQUIRE(lp.num_col_ == 2 and vecEqual(lp.col_cost_, vec(-1, 0.5)))
    REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 3, 4)) and vecEqual(lp.a_matrix_.index_, vec(0, 1, 2, 0)))
    lp:deleteRows(set(3, { 0, 2 }))
    REQUIRE(lp.num_row_ == 1 and vecEqual(lp.row_lower_, vec(2)) and vecEqual(lp.row_upper_, vec(8)))
    REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 1, 1)) and lp.a_matrix_.index_[0] == 0 and lp.a_matrix_.value_[0] == 1)
    lp = smallLp()
    lp:deleteCols(mask(3, { 1, 0, 1 }))
    REQUIRE(lp.num_col_ == 1 and vecEqual(lp.col_cost_, vec(-2)) and vecEqual(lp.a_matrix_.value_, vec(1, -1, 3)))

    -- changeLpMatrixCoeff
    lp = smallLp()
    local log = options.log_options
    -- an existing entry
    REQUIRE(H.changeLpMatrixCoeff(log, lp, 1, 1, -5, 1e-9) == HighsStatus.kOk)
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 1, 1, 1, -5, 3, 1)))
    REQUIRE(H.getLpMatrixCoefficient(lp, 1, 1) == -5)
    -- a new entry goes to the end of its column
    REQUIRE(H.getLpMatrixCoefficient(lp, 1, 2) == 0)
    REQUIRE(H.changeLpMatrixCoeff(log, lp, 1, 2, 9, 1e-9) == HighsStatus.kOk)
    REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 3, 6, 8)))
    REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 1, 2, 0, 1, 2, 0, 1)))
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 1, 1, 1, -5, 3, 1, 9)))
    lp = smallLp()
    REQUIRE(H.changeLpMatrixCoeff(log, lp, 2, 2, 9, 1e-9) == HighsStatus.kOk)
    REQUIRE(H.changeLpMatrixCoeff(log, lp, 1, 2, 8, 1e-9) == HighsStatus.kOk)
    REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 1, 2, 0, 1, 2, 0, 2, 1)))
    REQUIRE(H.getLpMatrixCoefficient(lp, 2, 2) == 9 and H.getLpMatrixCoefficient(lp, 1, 2) == 8)
    -- a new entry in the first column moves all the others
    lp = makeLp({ 1, 1 }, { 0, 0 }, { 1, 1 }, { 0, 0 }, { 1, 1 }, { 0, 0, 2 }, { 0, 1 }, { 5, 6 })
    REQUIRE(H.changeLpMatrixCoeff(log, lp, 1, 0, 7, 1e-9) == HighsStatus.kOk)
    REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 1, 3)))
    REQUIRE(vecEqual(lp.a_matrix_.index_, vec(1, 0, 1)) and vecEqual(lp.a_matrix_.value_, vec(7, 5, 6)))
    -- zero removes an entry
    lp = smallLp()
    REQUIRE(H.changeLpMatrixCoeff(log, lp, 1, 0, 0, 1e-9) == HighsStatus.kOk)
    REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 2, 5, 6)))
    REQUIRE(vecEqual(lp.a_matrix_.index_, vec(0, 2, 0, 1, 2, 0)))
    REQUIRE(vecEqual(lp.a_matrix_.value_, vec(1, 1, 1, -1, 3, 1)))
    -- a small value removes it with a warning
    REQUIRE(H.changeLpMatrixCoeff(log, lp, 2, 1, 1e-10, 1e-9) == HighsStatus.kWarning)
    REQUIRE(vecEqual(lp.a_matrix_.start_, vec(0, 2, 4, 5)) and vecEqual(lp.a_matrix_.value_, vec(1, 1, 1, -1, 1)))
    -- and where there is no entry it is ignored with a warning
    REQUIRE(H.changeLpMatrixCoeff(log, lp, 2, 1, 1e-10, 1e-9) == HighsStatus.kWarning)
    REQUIRE(H.changeLpMatrixCoeff(log, lp, 2, 1, 0, 1e-9) == HighsStatus.kWarning)
    REQUIRE(lp.a_matrix_.index_.n == 5)

    -- changeLpIntegrality
    lp = smallLp()
    -- all continuous for an LP: no integrality vector is made
    REQUIRE(H.changeLpIntegrality(lp, interval(3, 0, 2), vec(kC, kC, kC), options) == HighsStatus.kOk)
    REQUIRE(lp.integrality_.n == 0)
    REQUIRE(H.changeLpIntegrality(lp, interval(3, 1, 2), vec(kI, kC), options) == HighsStatus.kOk)
    REQUIRE(vecEqual(lp.integrality_, vec(kC, kI, kC)) and H.getNumInt(lp) == 1)
    REQUIRE(H.changeLpIntegrality(lp, set(3, { 0, 2 }), vec(kI, HighsVarType.kSemiContinuous), options) ==
        HighsStatus.kOk)
    REQUIRE(vecEqual(lp.integrality_, vec(kI, kI, HighsVarType.kSemiContinuous)) and H.getNumInt(lp) == 2)
    REQUIRE(H.changeLpIntegrality(lp, mask(3, { 1, 0, 1 }), vec(kC, kC, kC), options) == HighsStatus.kOk)
    REQUIRE(vecEqual(lp.integrality_, vec(kC, kI, kC)))
    -- back to all continuous: the vector is cleared
    REQUIRE(H.changeLpIntegrality(lp, interval(3, 1, 1), vec(kC), options) == HighsStatus.kOk)
    REQUIRE(lp.integrality_.n == 0 and H.getNumInt(lp) == 0)
    REQUIRE(H.changeLpIntegrality(lp, interval(3, 2, 1), vec(), options) == HighsStatus.kOk)

    -- changeLpCosts
    lp = smallLp()
    H.changeLpCosts(lp, interval(3, 1, 2), vec(10, 20), 1e20)
    REQUIRE(vecEqual(lp.col_cost_, vec(-1, 10, 20)))
    H.changeLpCosts(lp, set(3, { 0, 2 }), vec(30, 40), 1e20)
    REQUIRE(vecEqual(lp.col_cost_, vec(30, 10, 40)))
    H.changeLpCosts(lp, mask(3, { 0, 1, 0 }), vec(7, 8, 9), 1e20)
    REQUIRE(vecEqual(lp.col_cost_, vec(30, 8, 40)))
    -- the flag for infinite costs is looked at again when it was set
    lp.col_cost_[0] = inf
    lp.has_infinite_cost_ = true
    H.changeLpCosts(lp, interval(3, 1, 1), vec(1), 1e20)
    REQUIRE(lp.has_infinite_cost_ == true)
    H.changeLpCosts(lp, interval(3, 0, 0), vec(1), 1e20)
    REQUIRE(lp.has_infinite_cost_ == false)

    -- changeLpColBounds, changeLpRowBounds, changeBounds
    lp = smallLp()
    H.changeLpColBounds(lp, interval(3, 0, 1), vec(-1, -2), vec(1, 2))
    REQUIRE(vecEqual(lp.col_lower_, vec(-1, -2, -1)) and vecEqual(lp.col_upper_, vec(1, 2, 4)))
    H.changeLpColBounds(lp, set(3, { 1, 2 }), vec(-3, -4), vec(3, 4))
    REQUIRE(vecEqual(lp.col_lower_, vec(-1, -3, -4)) and vecEqual(lp.col_upper_, vec(1, 3, 4)))
    H.changeLpRowBounds(lp, mask(3, { 1, 0, 1 }), vec(-7, -8, -9), vec(7, 8, 9))
    REQUIRE(vecEqual(lp.row_lower_, vec(-7, 2, -9)) and vecEqual(lp.row_upper_, vec(7, 8, 9)))
    local lower, upper = vec(0, 0, 0, 0), vec(1, 1, 1, 1)
    H.changeBounds(lower, upper, interval(4, 2, 3), vec(5, 6), vec(7, 8))
    REQUIRE(vecEqual(lower, vec(0, 0, 5, 6)) and vecEqual(upper, vec(1, 1, 7, 8)))
    H.changeBounds(lower, upper, interval(4, 2, 1), vec(), vec())
    REQUIRE(vecEqual(lower, vec(0, 0, 5, 6)))

    -- the getters fill the tables they are given, from entry 0
    lp = smallLp()
    local cost = {}
    H.getLpCosts(lp, 1, 2, cost)
    REQUIRE(cost[0] == -2 and cost[1] == 0.5 and cost[2] == nil)
    lower, upper = {}, {}
    H.getLpColBounds(lp, 0, 1, lower, upper)
    REQUIRE(lower[0] == 0 and lower[1] == 0 and upper[0] == 6 and upper[1] == inf)
    lower = {}
    H.getLpColBounds(lp, 2, 2, lower, nil)
    REQUIRE(lower[0] == -1)
    lower, upper = {}, {}
    H.getLpRowBounds(lp, 1, 2, lower, upper)
    REQUIRE(lower[0] == 2 and lower[1] == 12 and upper[0] == 8 and upper[1] == 12)
    upper = {}
    H.getLpRowBounds(lp, 0, 0, nil, upper)
    REQUIRE(upper[0] == 10)
    H.getLpCosts(lp, 2, 1, cost)
    REQUIRE(cost[0] == -2)
    REQUIRE(H.getLpMatrixCoefficient(lp, 2, 1) == 3 and H.getLpMatrixCoefficient(lp, 2, 2) == 0)
end)

-- The optimum of smallLp(), as the reference solver gives it (highspy 1.16.0)
local function smallSolution()
    local solution = H.HighsSolution.new()
    solution.value_valid = true
    solution.dual_valid = true
    solution.col_value = vec(6, 2, -1)
    -- (the duals to the last bit, as the reference solver has them)
    solution.col_dual = vec(-0.33333333333333337, 0, 0.5)
    solution.row_value = vec(7, 4, 12)
    solution.row_dual = vec(0, 0, -0.6666666666666666)
    return solution
end

local function smallBasis()
    local basis = H.HighsBasis.new()
    basis.valid = true
    basis.alien = false
    basis.useful = true
    basis.col_status = vec(HighsBasisStatus.kUpper, HighsBasisStatus.kBasic, HighsBasisStatus.kLower)
    basis.row_status = vec(HighsBasisStatus.kBasic, HighsBasisStatus.kBasic, HighsBasisStatus.kLower)
    return basis
end

local function namedSmallLp()
    local lp = smallLp()
    lp.model_name_ = "small"
    lp.col_names_ = vec("x0", "x1", "x2")
    lp.row_names_ = vec("cap", "diff", "eq")
    return lp
end

-- What the reference solver writes for the small LP (highspy 1.16.0: writeBasis and writeSolution
-- in style 0, with and without names; without names HiGHS names the columns c0.. and the rows r0..)
local function basisFileText(names)
    local c, r = { "c0", "c1", "c2" }, { "r0", "r1", "r2" }
    if names then c, r = { "x0", "x1", "x2" }, { "cap", "diff", "eq" } end
    return ("HiGHS_basis_file v2\nValid\n# Columns 3\n%s 2\n%s 1\n%s 0\n# Rows 3\n%s 1\n%s 1\n%s 0\n"):format(c[1], c[2],
        c[3], r[1], r[2], r[3])
end

local function rawSolutionFileText(names)
    local c, r = { "c0", "c1", "c2" }, { "r0", "r1", "r2" }
    if names then c, r = { "x0", "x1", "x2" }, { "cap", "diff", "eq" } end
    return ("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective -7.5\n" ..
        "# Columns 3\n%s 6\n%s 2\n%s -1\n# Rows 3\n%s 7\n%s 4\n%s 12\n\n" ..
        "# Dual solution values\nFeasible\n# Columns 3\n%s -0.3333333333333\n%s 0\n%s 0.5\n" ..
        "# Rows 3\n%s 0\n%s 0\n%s -0.6666666666667\n\n# Basis\n"):format(c[1], c[2], c[3], r[1], r[2], r[3], c[1],
        c[2], c[3], r[1], r[2], r[3]) .. basisFileText(names)
end

local function sparseSolutionFileText(names, qualifier)
    local c = names and { "x0", "x1", "x2" } or { "c0", "c1", "c2" }
    return ("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective -7.5\n" ..
        "# Columns -3 %s\n%s 6 0\n%s 2 1\n%s -1 2\n"):format(qualifier, c[1], c[2], c[3])
end

-- A stand-in for a FILE*: collects what is written
local function memoryFile()
    local parts = {}
    local file = {}
    function file:write(...)
        for i = 1, select("#", ...) do parts[#parts + 1] = tostring((select(i, ...))) end
    end
    function file:text() return table.concat(parts) end
    return file
end

TEST_CASE("5a-lp-primal-solution", "[package5a][highs_data]", function()
    local options = quietOptions()
    local kC, kI = HighsVarType.kContinuous, HighsVarType.kInteger
    local kSC, kSI = HighsVarType.kSemiContinuous, HighsVarType.kSemiInteger
    local col_infeasibility, integer_infeasibility

    -- one column: within its bounds, and outside by more than the tolerance
    col_infeasibility, integer_infeasibility = H.assessColPrimalSolution(false, options, 1.5, 0, 2, kI)
    REQUIRE(col_infeasibility == 0 and integer_infeasibility == 0)
    col_infeasibility, integer_infeasibility = H.assessColPrimalSolution(false, options, 2.5, 0, 2, kC)
    REQUIRE(col_infeasibility == 0.5 and integer_infeasibility == 0)
    col_infeasibility = H.assessColPrimalSolution(false, options, -0.25, 0, 2, kC)
    REQUIRE(col_infeasibility == 0.25)
    col_infeasibility = H.assessColPrimalSolution(false, options, 2 + 5e-8, 0, 2, kC)
    REQUIRE(col_infeasibility == 0)
    -- as a MIP the tolerance is the MIP's (1e-6) and integers are checked
    col_infeasibility = H.assessColPrimalSolution(false, options, 2 + 5e-7, 0, 2, kC)
    REQUIRE(col_infeasibility > 0)
    col_infeasibility = H.assessColPrimalSolution(true, options, 2 + 5e-7, 0, 2, kC)
    REQUIRE(col_infeasibility == 0)
    col_infeasibility, integer_infeasibility = H.assessColPrimalSolution(true, options, 1.25, 0, 2, kI)
    REQUIRE(col_infeasibility == 0 and integer_infeasibility == 0.25)
    col_infeasibility, integer_infeasibility = H.assessColPrimalSolution(true, options, 1.25, 0, 2, kC)
    REQUIRE(integer_infeasibility == 0)
    col_infeasibility, integer_infeasibility = H.assessColPrimalSolution(true, options, 1 + 5e-7, 0, 2, kI)
    REQUIRE(integer_infeasibility == 0)
    col_infeasibility, integer_infeasibility = H.assessColPrimalSolution(true, options, 1.75, 0, 2, kSI)
    REQUIRE(integer_infeasibility == 0.25)
    -- a semi-variable at zero is feasible although below its lower bound
    col_infeasibility, integer_infeasibility = H.assessColPrimalSolution(true, options, 0, 1, 2, kSC)
    REQUIRE(col_infeasibility == 0 and integer_infeasibility == 0)
    -- between zero and its lower bound it is not, and that is an integer infeasibility
    col_infeasibility, integer_infeasibility = H.assessColPrimalSolution(true, options, 0.25, 1, 2, kSC)
    REQUIRE(col_infeasibility == 0.75 and integer_infeasibility == 0.75)
    -- above its upper bound it is only a column infeasibility
    col_infeasibility, integer_infeasibility = H.assessColPrimalSolution(true, options, 3, 1, 2, kSC)
    REQUIRE(col_infeasibility == 1 and integer_infeasibility == 0)

    -- row activities and column duals in compensated arithmetic
    local lp = smallLp()
    local row_value = vec()
    REQUIRE(H.calculateRowValuesQuad(lp, vec(6, 2, -1), row_value) == HighsStatus.kOk)
    REQUIRE(vecEqual(row_value, vec(7, 4, 12)))
    local solution = H.HighsSolution.new()
    solution.col_value = vec(1, 1, 1)
    REQUIRE(H.calculateRowValuesQuad(lp, solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(solution.row_value, vec(3, 0, 4)))
    REQUIRE(H.calculateRowValuesQuad(lp, vec(6, 2), row_value) == HighsStatus.kError)
    -- cancellation that plain doubles lose
    local wide = makeLp({ 0, 0, 0 }, { 0, 0, 0 }, { 1, 1, 1 }, { 0 }, { 1 }, { 0, 1, 2, 3 }, { 0, 0, 0 }, { 1e16, 1, -1e16 })
    REQUIRE(H.calculateRowValuesQuad(wide, vec(1, 1, 1), row_value) == HighsStatus.kOk)
    REQUIRE(row_value[0] == 1)
    -- column duals: cost plus the column's product with the row duals
    solution.row_dual = vec(0, 0, -2 / 3)
    REQUIRE(H.calculateColDualsQuad(lp, solution) == HighsStatus.kOk)
    REQUIRE(near(solution.col_dual[0], -5 / 3, 1e-15) and near(solution.col_dual[1], -4, 1e-15) and
        solution.col_dual[2] == 0.5)
    solution.row_dual = vec(0, 0)
    REQUIRE(H.calculateColDualsQuad(lp, solution) == HighsStatus.kError)
    -- both need a column-wise matrix
    local rowwise = smallLp()
    rowwise:ensureRowwise()
    REQUIRE(H.calculateRowValuesQuad(rowwise, vec(6, 2, -1), row_value) == HighsStatus.kError)

    -- assessLpPrimalSolution
    local status, valid, integral, feasible
    solution = smallSolution()
    status, valid, integral, feasible = H.assessLpPrimalSolution("", options, lp, solution)
    REQUIRE(status == HighsStatus.kOk and valid and integral and feasible)
    -- no values
    solution.value_valid = false
    status, valid, integral, feasible = H.assessLpPrimalSolution("", options, lp, solution)
    REQUIRE(status == HighsStatus.kError and not valid and not integral and not feasible)
    -- a column outside its bounds: valid (the row values match) but not feasible
    solution = smallSolution()
    solution.col_value[2] = -2
    solution.row_value[0] = 6
    status, valid, integral, feasible = H.assessLpPrimalSolution("", options, lp, solution)
    REQUIRE(status == HighsStatus.kWarning and valid and integral and not feasible)
    -- a row outside its bounds
    solution = smallSolution()
    solution.col_value = vec(6, 2, 4)
    solution.row_value = vec(12, 4, 12)
    status, valid, integral, feasible = H.assessLpPrimalSolution("", options, lp, solution)
    REQUIRE(status == HighsStatus.kWarning and valid and integral and not feasible)
    -- row values that are not those of the column values: not valid
    solution = smallSolution()
    solution.row_value[1] = 5
    status, valid, integral, feasible = H.assessLpPrimalSolution("", options, lp, solution)
    REQUIRE(status == HighsStatus.kWarning and not valid and not integral and not feasible)
    -- as a MIP: a fractional value of an integer column
    lp.integrality_ = vec(kC, kI, kC)
    solution = smallSolution()
    status, valid, integral, feasible = H.assessLpPrimalSolution("", options, lp, solution)
    REQUIRE(status == HighsStatus.kOk and valid and integral and feasible)
    solution.col_value = vec(4.5, 2.5, -1)
    solution.row_value = vec(6, 2, 12)
    status, valid, integral, feasible = H.assessLpPrimalSolution("", options, lp, solution)
    REQUIRE(status == HighsStatus.kWarning and valid and not integral and not feasible)
    -- the relaxation does not mind
    options.solve_relaxation = true
    status, valid, integral, feasible = H.assessLpPrimalSolution("", options, lp, solution)
    REQUIRE(status == HighsStatus.kOk and valid and integral and feasible)
end)

TEST_CASE("5a-lp-basis-file", "[package5a][highs_data]", function()
    local options = quietOptions()
    local log = options.log_options
    local lp = namedSmallLp()

    -- writing: the text the reference solver writes
    local file = memoryFile()
    H.writeBasisFile(file, options, lp, smallBasis())
    REQUIRE(file:text() == basisFileText(true))
    file = memoryFile()
    local invalid = H.HighsBasis.new()
    H.writeBasisFile(file, options, lp, invalid)
    REQUIRE(file:text() == "HiGHS_basis_file v2\nNone\n")

    -- getIndexFromName
    local status, index
    lp.col_hash_:form(lp.col_names_)
    status, index = H.getIndexFromName(log, "test", true, "x1", lp.col_hash_, lp.col_names_)
    REQUIRE(status == HighsStatus.kOk and index == 1)
    REQUIRE(H.getIndexFromName(log, "test", true, "x7", lp.col_hash_, lp.col_names_) == HighsStatus.kError)
    local duplicated = vec("a", "b", "a")
    local hash = H.HighsNameHash.new()
    hash:form(duplicated)
    REQUIRE(H.getIndexFromName(log, "test", false, "a", hash, duplicated) == HighsStatus.kError)
    status, index = H.getIndexFromName(log, "test", false, "b", hash, duplicated)
    REQUIRE(status == HighsStatus.kOk and index == 1)
    -- a hash that is out of date is formed again
    local stale = H.HighsNameHash.new()
    stale.name2index = { x0 = 2, x1 = 0, x2 = 1 }
    status, index = H.getIndexFromName(log, "test", true, "x0", stale, lp.col_names_)
    REQUIRE(status == HighsStatus.kOk and index == 0 and stale.name2index.x1 == 1)

    -- reading: by name, whatever the order in the file
    local function read(text, the_lp, basis)
        local read_status
        withFile("small.bas", text, function() read_status = H.readBasisFile(log, the_lp, basis, "small.bas") end)
        return read_status
    end
    local function emptyBasis()
        local basis = H.HighsBasis.new()
        basis.col_status = vecNew(3, HighsBasisStatus.kNonbasic)
        basis.row_status = vecNew(3, HighsBasisStatus.kNonbasic)
        return basis
    end
    local basis = emptyBasis()
    REQUIRE(read(basisFileText(true), lp, basis) == HighsStatus.kOk)
    REQUIRE(vecEqual(basis.col_status, vec(2, 1, 0)) and vecEqual(basis.row_status, vec(1, 1, 0)))
    basis = emptyBasis()
    REQUIRE(read("HiGHS_basis_file v2\nValid\n# Columns 3\nx2 0\nx0 2\nx1 1\n# Rows 3\neq 0\ncap 1\ndiff 1\n", lp,
        basis) == HighsStatus.kOk)
    REQUIRE(vecEqual(basis.col_status, vec(2, 1, 0)) and vecEqual(basis.row_status, vec(1, 1, 0)))
    -- a name the model does not have
    basis = emptyBasis()
    REQUIRE(read("HiGHS_basis_file v2\nValid\n# Columns 3\nx0 2\nx9 1\nx2 0\n# Rows 3\ncap 1\ndiff 1\neq 0\n", lp,
        basis) == HighsStatus.kError)
    -- without names in the model: by position
    local plain = smallLp()
    basis = emptyBasis()
    REQUIRE(read(basisFileText(false), plain, basis) == HighsStatus.kOk)
    REQUIRE(vecEqual(basis.col_status, vec(2, 1, 0)) and vecEqual(basis.row_status, vec(1, 1, 0)))
    -- no basis in the file
    basis = emptyBasis()
    basis.valid = true
    REQUIRE(read("HiGHS_basis_file v2\nNone\n", plain, basis) == HighsStatus.kOk)
    REQUIRE(basis.valid == false)
    -- the old format: statuses only, with a warning
    basis = emptyBasis()
    REQUIRE(read("HiGHS v1\nValid\n# Columns 3\n2 1 0 \n# Rows 3\n1 1 0 \n", plain, basis) == HighsStatus.kWarning)
    REQUIRE(vecEqual(basis.col_status, vec(2, 1, 0)) and vecEqual(basis.row_status, vec(1, 1, 0)))
    -- errors: another version, the wrong numbers of columns or rows, no file
    REQUIRE(read("HiGHS_basis_file v3\nValid\n", plain, emptyBasis()) == HighsStatus.kError)
    REQUIRE(read("HiGHS_basis_file v2\nValid\n# Columns 2\nc0 2\nc1 1\n# Rows 3\nr0 1\nr1 1\nr2 0\n", plain,
        emptyBasis()) == HighsStatus.kError)
    REQUIRE(read("HiGHS_basis_file v2\nValid\n# Columns 3\nc0 2\nc1 1\nc2 0\n# Rows 2\nr0 1\nr1 1\n", plain,
        emptyBasis()) == HighsStatus.kError)
    REQUIRE(read("", plain, emptyBasis()) == HighsStatus.kError)
    REQUIRE(H.readBasisFile(log, plain, emptyBasis(), "tests/tmp/no_such_file.bas") == HighsStatus.kError)
end)

TEST_CASE("5a-lp-solution-file-read", "[package5a][highs_data]", function()
    local options = quietOptions()
    local function read(text, lp, basis, solution, style)
        local status
        withFile("small.sol", text, function()
            status = H.readSolutionFile("small.sol", options, lp, basis, solution, style or H.kSolutionStyleRaw)
        end)
        return status
    end
    local function fresh() return H.HighsBasis.new(), H.HighsSolution.new() end

    -- the raw style, by name and by position
    for _, names in ipairs({ true, false }) do
        local lp = names and namedSmallLp() or smallLp()
        local basis, solution = fresh()
        REQUIRE(read(rawSolutionFileText(names), lp, basis, solution) == HighsStatus.kOk)
        REQUIRE(solution.value_valid == true)
        REQUIRE(vecEqual(solution.col_value, vec(6, 2, -1)) and vecEqual(solution.row_value, vec(7, 4, 12)))
        REQUIRE(near(solution.col_dual[0], -1 / 3, 1e-12) and solution.col_dual[1] == 0 and solution.col_dual[2] == 0.5)
        REQUIRE(solution.row_dual[0] == 0 and solution.row_dual[1] == 0 and near(solution.row_dual[2], -2 / 3, 1e-12))
        REQUIRE(vecEqual(basis.col_status, vec(2, 1, 0)) and vecEqual(basis.row_status, vec(1, 1, 0)))
    end
    -- names in another order than the model's
    local lp = namedSmallLp()
    local basis, solution = fresh()
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective -7.5\n" ..
        "# Columns 3\nx2 -1\nx0 6\nx1 2\n# Rows 3\neq 12\ncap 7\ndiff 4\n", lp, basis, solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(solution.col_value, vec(6, 2, -1)) and vecEqual(solution.row_value, vec(7, 4, 12)))
    -- only column values: the row values are computed
    basis, solution = fresh()
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective -7.5\n" ..
        "# Columns 3\nx0 6\nx1 2\nx2 -1\n", lp, basis, solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(solution.col_value, vec(6, 2, -1)) and vecEqual(solution.row_value, vec(7, 4, 12)))
    -- a MIP's file has two more lines before the columns
    basis, solution = fresh()
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective -7.5\n" ..
        "Objective_bound -7.5\nMIP_rel_gap 0\n# Columns 3\nx0 6\nx1 2\nx2 -1\n", lp, basis, solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(solution.col_value, vec(6, 2, -1)))
    -- another number of rows: the row values are ignored and computed
    basis, solution = fresh()
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective -7.5\n" ..
        "# Columns 3\nx0 6\nx1 2\nx2 -1\n# Rows 2\ncap 70\ndiff 40\n", lp, basis, solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(solution.row_value, vec(7, 4, 12)))
    -- no primal values: a warning, and what was passed in is left alone
    basis, solution = fresh()
    solution.col_value = vec(1, 2, 3)
    REQUIRE(read("Model status\nNotset\n\n# Primal solution values\nNone\n", lp, basis, solution) == HighsStatus.kWarning)
    REQUIRE(vecEqual(solution.col_value, vec(1, 2, 3)) and solution.value_valid == false)

    -- sparse and partial: the columns named (or indexed), the others zero or undefined
    for _, names in ipairs({ true, false }) do
        local the_lp = names and namedSmallLp() or smallLp()
        basis, solution = fresh()
        REQUIRE(read(sparseSolutionFileText(names, "sparse"), the_lp, basis, solution, H.kSolutionStyleSparse) ==
            HighsStatus.kOk)
        REQUIRE(vecEqual(solution.col_value, vec(6, 2, -1)) and vecEqual(solution.row_value, vec(7, 4, 12)))
    end
    basis, solution = fresh()
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective 0\n" ..
        "# Columns -1 sparse\nx1 2 1\n", lp, basis, solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(solution.col_value, vec(0, 2, 0)) and vecEqual(solution.row_value, vec(2, -2, 6)))
    basis, solution = fresh()
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective 0\n" ..
        "# Columns -2 partial\nx2 1 2\nx0 3 0\n", lp, basis, solution, H.kSolutionStylePartial) == HighsStatus.kOk)
    REQUIRE(solution.col_value[0] == 3 and solution.col_value[1] == H.kHighsUndefined and solution.col_value[2] == 1)
    -- without names in the model the index in the file is used; without either it is an error
    local plain = smallLp()
    basis, solution = fresh()
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective 0\n" ..
        "# Columns -1 sparse\nanything 2 1\n", plain, basis, solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(solution.col_value, vec(0, 2, 0)))
    basis, solution = fresh()
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective 0\n" ..
        "# Columns -1 sparse\nanything 2\n", plain, basis, solution) == HighsStatus.kError)

    -- a MIPLIB solution file: "=obj=" and then names with values
    basis, solution = fresh()
    REQUIRE(read("=obj= -7.5\nx1 2\nx0 6\n", lp, basis, solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(solution.col_value, vec(6, 2, 0)) and vecEqual(solution.row_value, vec(8, 4, 12)))
    basis, solution = fresh()
    REQUIRE(read("=obj= -7.5\nx1 2\nx0 6\n", plain, basis, solution) == HighsStatus.kError)
    basis, solution = fresh()
    REQUIRE(read("=obj= -7.5\nx1 2\nx9 6\n", lp, basis, solution) == HighsStatus.kError)

    -- errors
    basis, solution = fresh()
    REQUIRE(read(rawSolutionFileText(true), lp, basis, solution, H.kSolutionStylePretty) == HighsStatus.kError)
    REQUIRE(H.readSolutionFile("tests/tmp/no_such_file.sol", options, lp, basis, solution, H.kSolutionStyleRaw) ==
        HighsStatus.kError)
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective -7.5\n" ..
        "# Columns 2\nx0 6\nx1 2\n", lp, basis, solution) == HighsStatus.kError)
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective -7.5\n", lp, basis,
        solution) == HighsStatus.kError)
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective -7.5\n" ..
        "# Columns 3\nx0 6\nx7 2\nx2 -1\n", lp, basis, solution) == HighsStatus.kError)
    REQUIRE(read("Model status\nOptimal\n\n# Primal solution values\nFeasible\nObjective -7.5\n" ..
        "# Columns three\n", lp, basis, solution) == HighsStatus.kError)
end)

TEST_CASE("5a-lp-sub-vectors-and-reformulations", "[package5a][highs_data]", function()
    local options = quietOptions()
    local log = options.log_options

    -- null data
    REQUIRE(H.isColDataNull(log, vec(), vec(), vec()) == false)
    REQUIRE(H.isColDataNull(log, nil, vec(), vec()) == true)
    REQUIRE(H.isColDataNull(log, vec(), vec(), nil) == true)
    REQUIRE(H.isRowDataNull(log, vec(), vec()) == false and H.isRowDataNull(log, vec(), nil) == true)
    REQUIRE(H.isMatrixDataNull(log, vec(), vec(), vec()) == false)
    REQUIRE(H.isMatrixDataNull(log, vec(), nil, vec()) == true)

    -- getSubVectors: columns of a column-wise matrix, with their data
    local lp = smallLp()
    local num, num_nz
    local d0, d1, d2, start, index, value = {}, {}, {}, {}, {}, {}
    num, num_nz = H.getSubVectors(interval(3, 1, 2), 3, lp.col_cost_, lp.col_lower_, lp.col_upper_, lp.a_matrix_,
        d0, d1, d2, start, index, value)
    REQUIRE(num == 2 and num_nz == 4)
    REQUIRE(d0[0] == -2 and d0[1] == 0.5 and d1[0] == 0 and d1[1] == -1 and d2[0] == inf and d2[1] == 4)
    REQUIRE(start[0] == 0 and start[1] == 3)
    REQUIRE(index[0] == 0 and index[1] == 1 and index[2] == 2 and index[3] == 0)
    REQUIRE(value[0] == 1 and value[1] == -1 and value[2] == 3 and value[3] == 1)
    d0, start, index, value = {}, {}, {}, {}
    num, num_nz = H.getSubVectors(set(3, { 0, 2 }), 3, lp.col_cost_, nil, nil, lp.a_matrix_, d0, nil, nil, start,
        index, value)
    REQUIRE(num == 2 and num_nz == 4 and d0[0] == -1 and d0[1] == 0.5)
    REQUIRE(start[0] == 0 and start[1] == 3 and index[3] == 0 and value[2] == 1 and value[3] == 1)
    -- only the counts
    num, num_nz = H.getSubVectors(mask(3, { 0, 1, 0 }), 3, nil, nil, nil, lp.a_matrix_, nil, nil, nil, nil, nil, nil)
    REQUIRE(num == 1 and num_nz == 3)
    num, num_nz = H.getSubVectors(mask(3, { 1, 0, 1 }), 3, lp.col_cost_, nil, nil, lp.a_matrix_, nil, nil, nil, nil,
        nil, nil)
    REQUIRE(num == 2 and num_nz == 4)
    num, num_nz = H.getSubVectors(interval(3, 0, 2), 3, nil, nil, nil, lp.a_matrix_, nil, nil, nil, nil, nil, nil)
    REQUIRE(num == 3 and num_nz == 7)

    -- getSubVectorsTranspose: rows of the same column-wise matrix
    d0, d1, start, index, value = {}, {}, {}, {}, {}
    num, num_nz = H.getSubVectorsTranspose(interval(3, 1, 2), 3, lp.row_lower_, lp.row_upper_, nil, lp.a_matrix_,
        d0, d1, nil, start, index, value)
    REQUIRE(num == 2 and num_nz == 4)
    REQUIRE(d0[0] == 2 and d0[1] == 12 and d1[0] == 8 and d1[1] == 12)
    REQUIRE(start[0] == 0 and start[1] == 2)
    REQUIRE(index[0] == 0 and index[1] == 1 and index[2] == 0 and index[3] == 1)
    REQUIRE(value[0] == 1 and value[1] == -1 and value[2] == 1 and value[3] == 3)
    start, index, value = {}, {}, {}
    num, num_nz = H.getSubVectorsTranspose(set(3, { 0, 2 }), 3, nil, nil, nil, lp.a_matrix_, nil, nil, nil, start,
        index, value)
    REQUIRE(num == 2 and num_nz == 5 and start[0] == 0 and start[1] == 3)
    REQUIRE(index[0] == 0 and index[1] == 1 and index[2] == 2 and index[3] == 0 and index[4] == 1)
    REQUIRE(value[3] == 1 and value[4] == 3)
    start, index, value = {}, {}, {}
    num, num_nz = H.getSubVectorsTranspose(mask(3, { 0, 1, 0 }), 3, nil, nil, nil, lp.a_matrix_, nil, nil, nil,
        start, index, value)
    REQUIRE(num == 1 and num_nz == 2 and start[0] == 0 and index[1] == 1 and value[1] == -1)
    -- only the number of nonzeros
    num, num_nz = H.getSubVectorsTranspose(set(3, { 0, 1 }), 3, nil, nil, nil, lp.a_matrix_, nil, nil, nil, nil, nil,
        nil)
    REQUIRE(num == 2 and num_nz == 5)
    -- the starts without indices and values
    start = {}
    num, num_nz = H.getSubVectorsTranspose(interval(3, 0, 2), 3, nil, nil, nil, lp.a_matrix_, nil, nil, nil, start,
        nil, nil)
    REQUIRE(num == 3 and num_nz == 7 and start[0] == 0 and start[1] == 3 and start[2] == 5)
    num, num_nz = H.getSubVectorsTranspose(mask(3, { 0, 0, 0 }), 3, nil, nil, nil, lp.a_matrix_, nil, nil, nil, nil,
        nil, nil)
    REQUIRE(num == 0 and num_nz == 0)

    -- isLessInfeasibleDSECandidate: all entries +-1 and short columns
    local unit = makeLp({ 1, 1 }, { 0, 0 }, { 1, 1 }, { 0, 0 }, { 1, 1 }, { 0, 2, 3 }, { 0, 1, 1 }, { 1, -1, 1 })
    REQUIRE(H.isLessInfeasibleDSECandidate(log, unit) == true)
    unit.a_matrix_.value_[1] = 2
    REQUIRE(H.isLessInfeasibleDSECandidate(log, unit) == false)
    REQUIRE(H.isLessInfeasibleDSECandidate(log, smallLp()) == false)
    -- a column of more than 24 entries, and an average of more than 6
    local function dense(num_row, num_col)
        local start, idx, val, rl, ru, c, l, u = { 0 }, {}, {}, {}, {}, {}, {}, {}
        for i = 1, num_row do rl[i], ru[i] = 0, 1 end
        for j = 1, num_col do
            c[j], l[j], u[j] = 1, 0, 1
            for i = 0, num_row - 1 do
                idx[#idx + 1] = i
                val[#val + 1] = (i + j) % 2 == 0 and 1 or -1
            end
            start[#start + 1] = #idx
        end
        return makeLp(c, l, u, rl, ru, start, idx, val)
    end
    REQUIRE(H.isLessInfeasibleDSECandidate(log, dense(6, 3)) == true)
    REQUIRE(H.isLessInfeasibleDSECandidate(log, dense(7, 3)) == false)
    REQUIRE(H.isLessInfeasibleDSECandidate(log, dense(25, 1)) == false)

    -- withoutSemiVariables: x1 semi-continuous in [2, 5] becomes x1 in [0, 5] with a binary y and
    -- the rows x1 - 2 y >= 0 and x1 - 5 y <= 0
    local semi = makeLp({ 1, 3 }, { 0, 2 }, { 9, 5 }, { -inf }, { 10 }, { 0, 1, 2 }, { 0, 0 }, { 1, 1 })
    semi.integrality_ = vec(HighsVarType.kContinuous, HighsVarType.kSemiContinuous)
    semi.col_names_ = vec("x0", "x1")
    semi.row_names_ = vec("cap")
    semi.mods_.save_non_semi_variable_index = vec(7)
    local solution = H.HighsSolution.new()
    local without = H.withoutSemiVariables(semi, solution, 1e-6)
    REQUIRE(semi.num_col_ == 2 and semi.num_row_ == 1 and semi.a_matrix_.index_.n == 2) -- a copy is changed
    REQUIRE(without.num_col_ == 3 and without.num_row_ == 3)
    REQUIRE(without.a_matrix_.num_col_ == 3 and without.a_matrix_.num_row_ == 3)
    REQUIRE(vecEqual(without.col_cost_, vec(1, 3, 0)))
    REQUIRE(vecEqual(without.col_lower_, vec(0, 0, 0)) and vecEqual(without.col_upper_, vec(9, 5, 1)))
    REQUIRE(vecEqual(without.integrality_, vec(HighsVarType.kContinuous, HighsVarType.kContinuous,
        HighsVarType.kInteger)))
    REQUIRE(vecEqual(without.row_lower_, vec(-inf, 0, -inf)) and vecEqual(without.row_upper_, vec(10, inf, 0)))
    REQUIRE(vecEqual(without.a_matrix_.start_, vec(0, 1, 4, 6)))
    REQUIRE(vecEqual(without.a_matrix_.index_, vec(0, 0, 1, 2, 1, 2)))
    REQUIRE(vecEqual(without.a_matrix_.value_, vec(1, 1, 1, 1, -2, -5)))
    REQUIRE(vecEqual(without.col_names_, vec("x0", "x1", "semi_binary_0")))
    REQUIRE(vecEqual(without.row_names_, vec("cap", "semi_lb_0", "semi_ub_0")))
    REQUIRE(without.mods_:isClear())
    REQUIRE(solution.col_value.n == 0)
    -- a semi-integer becomes an integer, and a solution is carried over
    semi.integrality_[1] = HighsVarType.kSemiInteger
    solution.value_valid = true
    solution.col_value = vec(3, 4)
    solution.row_value = vec(7)
    without = H.withoutSemiVariables(semi, solution, 1e-6)
    REQUIRE(without.integrality_[1] == HighsVarType.kInteger and without.integrality_[2] == HighsVarType.kInteger)
    REQUIRE(vecEqual(solution.col_value, vec(3, 4, 1)) and vecEqual(solution.row_value, vec(7, 2, -1)))
    -- at zero the binary is zero
    solution.col_value = vec(3, 0)
    solution.row_value = vec(3)
    H.withoutSemiVariables(semi, solution, 1e-6)
    REQUIRE(vecEqual(solution.col_value, vec(3, 0, 0)) and vecEqual(solution.row_value, vec(3, 0, 0)))
    -- between zero and the lower bound it is moved to the lower bound, and the rows follow
    solution.col_value = vec(3, 1)
    solution.row_value = vec(4)
    H.withoutSemiVariables(semi, solution, 1e-6)
    REQUIRE(vecEqual(solution.col_value, vec(3, 2, 1)) and vecEqual(solution.row_value, vec(5, 0, -3)))

    -- removeRowsOfCountOne: a row with one entry becomes bounds on its column
    --   row 0:  2 x0        in [2, 8]      ->  x0 in [1, 4]
    --   row 1:    x0 + x1   <= 5
    --   row 2:       - x1   >= -3          ->  x1 <= 3
    local singles = makeLp({ 1, 1 }, { 0, 0 }, { 9, 9 }, { 2, -inf, -3 }, { 8, 5, inf }, { 0, 2, 4 }, { 0, 1, 1, 2 },
        { 2, 1, 1, -1 })
    singles.row_names_ = vec("a", "b", "c")
    H.removeRowsOfCountOne(log, singles)
    REQUIRE(singles.num_row_ == 1)
    REQUIRE(vecEqual(singles.col_lower_, vec(1, 0)) and vecEqual(singles.col_upper_, vec(4, 3)))
    REQUIRE(vecEqual(singles.row_lower_, vec(-inf)) and vecEqual(singles.row_upper_, vec(5)))
    REQUIRE(vecEqual(singles.row_names_, vec("b")))
    REQUIRE(vecEqual(singles.a_matrix_.start_, vec(0, 1, 2)))
    REQUIRE(vecEqual(singles.a_matrix_.index_, vec(0, 0)) and vecEqual(singles.a_matrix_.value_, vec(1, 1)))
    -- bounds that are already tighter stay, and a negative entry swaps the bounds
    singles = makeLp({ 1 }, { 2, }, { 3 }, { -8 }, { -2 }, { 0, 1 }, { 0 }, { -2 })
    H.removeRowsOfCountOne(log, singles)
    REQUIRE(singles.num_row_ == 0 and singles.col_lower_[0] == 2 and singles.col_upper_[0] == 3)
    singles = makeLp({ 1 }, { 0, }, { 9 }, { -8 }, { -2 }, { 0, 1 }, { 0 }, { -2 })
    H.removeRowsOfCountOne(log, singles)
    REQUIRE(singles.col_lower_[0] == 1 and singles.col_upper_[0] == 4 and singles.a_matrix_.index_.n == 0)
    -- nothing to remove
    lp = smallLp()
    local before = lp:copy()
    H.removeRowsOfCountOne(log, lp)
    REQUIRE(lp == before)
end)

--------------------------------------------------------------------------
-- lp_data/HighsSolution
--------------------------------------------------------------------------

TEST_CASE("5a-solution-structs", "[package5a][highs_solution]", function()
    -- HighsSolution
    local solution = smallSolution()
    REQUIRE(solution:hasUndefined() == false)
    solution.col_value[1] = H.kHighsUndefined
    REQUIRE(solution:hasUndefined() == true)
    local other = solution:copy()
    REQUIRE(getmetatable(other) == H.HighsSolution and other.col_value ~= solution.col_value)
    REQUIRE(vecEqual(other.col_value, solution.col_value) and other.value_valid and other.dual_valid)
    solution:invalidate()
    REQUIRE(solution.value_valid == false and solution.dual_valid == false and solution.col_value.n == 3)
    REQUIRE(other.value_valid == true)
    solution:clear()
    REQUIRE(solution.col_value.n == 0 and solution.row_value.n == 0 and solution.col_dual.n == 0 and
        solution.row_dual.n == 0)
    local col_value = solution.col_value
    REQUIRE(solution:assign(other) == solution)
    REQUIRE(solution.col_value == col_value and vecEqual(solution.row_dual, other.row_dual) and solution.value_valid)

    -- HighsBasis
    local basis = smallBasis()
    local copy_of_basis = basis:copy()
    REQUIRE(vecEqual(copy_of_basis.col_status, basis.col_status) and copy_of_basis.col_status ~= basis.col_status)
    REQUIRE(copy_of_basis.valid == true and copy_of_basis.alien == false and copy_of_basis.useful == true)
    basis.debug_id = 5
    basis.debug_update_count = 2
    basis.debug_origin_name = "test"
    basis.was_alien = false
    basis:invalidate()
    REQUIRE(basis.valid == false and basis.alien == true and basis.useful == false and basis.was_alien == true)
    REQUIRE(basis.debug_id == -1 and basis.debug_update_count == -1 and basis.debug_origin_name == "None")
    REQUIRE(basis.col_status.n == 3)
    basis:clear()
    REQUIRE(basis.col_status.n == 0 and basis.row_status.n == 0)
    REQUIRE(basis:assign(copy_of_basis) == basis and basis.valid == true and vecEqual(basis.row_status, vec(1, 1, 0)))

    local objective_solution = H.HighsObjectiveSolution.new()
    objective_solution.col_value = vec(1, 2)
    objective_solution:clear()
    REQUIRE(objective_solution.col_value.n == 0)

    -- HighsError
    local highs_error = H.HighsError.new()
    highs_error.absolute_value = 3
    highs_error:reset()
    REQUIRE(highs_error.absolute_value == 0 and highs_error.absolute_index == 0 and highs_error.relative_value == 0 and
        highs_error.relative_index == 0)
    highs_error:invalidate()
    REQUIRE(highs_error.absolute_value == inf and highs_error.absolute_index == -1 and
        highs_error.relative_value == inf and highs_error.relative_index == -1)

    -- sizes
    local lp = smallLp()
    solution = smallSolution()
    basis = smallBasis()
    REQUIRE(H.isColPrimalSolutionRightSize(lp, solution) and H.isRowPrimalSolutionRightSize(lp, solution))
    REQUIRE(H.isPrimalSolutionRightSize(lp, solution) and H.isColDualSolutionRightSize(lp, solution))
    REQUIRE(H.isRowDualSolutionRightSize(lp, solution) and H.isDualSolutionRightSize(lp, solution))
    REQUIRE(H.isSolutionRightSize(lp, solution) and H.isBasisRightSize(lp, basis))
    REQUIRE(H.isBasisConsistent(lp, basis))
    basis.row_status[2] = HighsBasisStatus.kBasic
    REQUIRE(not H.isBasisConsistent(lp, basis))
    H.vecPush(basis.row_status, HighsBasisStatus.kBasic)
    REQUIRE(not H.isBasisRightSize(lp, basis) and not H.isBasisConsistent(lp, basis))
    H.vecPop(solution.row_dual)
    REQUIRE(not H.isRowDualSolutionRightSize(lp, solution) and not H.isDualSolutionRightSize(lp, solution))
    REQUIRE(not H.isSolutionRightSize(lp, solution) and H.isPrimalSolutionRightSize(lp, solution))
    H.vecPush(solution.col_value, 0)
    REQUIRE(not H.isColPrimalSolutionRightSize(lp, solution) and not H.isPrimalSolutionRightSize(lp, solution))

    -- refineBasis: "nonbasic" becomes a bound, by the bounds and the solution
    lp = makeLp({ 0, 0, 0, 0, 0, 0 }, { 1, 0, 0, -inf, -inf, -4 }, { 1, 10, inf, 5, inf, 2 }, { 0, -inf, 3 },
        { 10, inf, 3 }, { 0, 0, 0, 0, 0, 0, 0 }, {}, {})
    basis = H.HighsBasis.new()
    basis.useful = true
    basis.col_status = vecNew(6, HighsBasisStatus.kNonbasic)
    basis.row_status = vec(HighsBasisStatus.kNonbasic, HighsBasisStatus.kNonbasic, HighsBasisStatus.kBasic)
    solution = H.HighsSolution.new()
    H.refineBasis(lp, solution, basis)
    -- fixed: lower; boxed without a solution: the bound nearer to zero; lower only; upper only; free: zero
    REQUIRE(vecEqual(basis.col_status, vec(HighsBasisStatus.kLower, HighsBasisStatus.kLower, HighsBasisStatus.kLower,
        HighsBasisStatus.kUpper, HighsBasisStatus.kZero, HighsBasisStatus.kUpper)))
    REQUIRE(vecEqual(basis.row_status, vec(HighsBasisStatus.kLower, HighsBasisStatus.kZero, HighsBasisStatus.kBasic)))
    -- with a solution: the bound nearer to the value
    basis.col_status = vecNew(6, HighsBasisStatus.kNonbasic)
    basis.row_status = vec(HighsBasisStatus.kNonbasic, HighsBasisStatus.kBasic, HighsBasisStatus.kNonbasic)
    solution.value_valid = true
    solution.col_value = vec(1, 9, 0, 0, 0, -3.5)
    solution.row_value = vec(8, 0, 3)
    H.refineBasis(lp, solution, basis)
    REQUIRE(basis.col_status[1] == HighsBasisStatus.kUpper and basis.col_status[5] == HighsBasisStatus.kLower)
    REQUIRE(vecEqual(basis.row_status, vec(HighsBasisStatus.kUpper, HighsBasisStatus.kBasic, HighsBasisStatus.kLower)))

    -- user column values
    local options = quietOptions()
    lp = smallLp()
    REQUIRE(H.assessUserColValues(lp, options, 3, nil, vec(6, 2, -1)) == HighsStatus.kOk)
    REQUIRE(H.assessUserColValues(lp, options, 2, nil, vec(6, 2)) == HighsStatus.kError)
    REQUIRE(H.assessUserColValues(lp, options, 3, nil, vec(7, 2, -1)) == HighsStatus.kWarning)
    REQUIRE(H.assessUserColValues(lp, options, 3, nil, vec(7, 2, -1), false) == HighsStatus.kOk)
    REQUIRE(H.assessUserColValues(lp, options, 3, nil, vec(H.kHighsUndefined, 2, -1)) == HighsStatus.kOk)
    REQUIRE(H.assessUserColValues(lp, options, 2, vec(2, 0), vec(-1, 6)) == HighsStatus.kOk)
    REQUIRE(H.assessUserColValues(lp, options, -1, vec(2, 0), vec(-1, 6)) == HighsStatus.kError)
    REQUIRE(H.assessUserColValues(lp, options, 0, vec(), vec()) == HighsStatus.kWarning)
    REQUIRE(H.assessUserColValues(lp, options, 2, vec(2, 3), vec(-1, 6)) == HighsStatus.kError)
    REQUIRE(H.assessUserColValues(lp, options, 2, vec(-1, 0), vec(-1, 6)) == HighsStatus.kError)
    REQUIRE(H.assessUserColValues(lp, options, 2, vec(1, 1), vec(1, 2)) == HighsStatus.kWarning) -- a duplicate
    lp.integrality_ = vec(HighsVarType.kContinuous, HighsVarType.kInteger, HighsVarType.kContinuous)
    REQUIRE(H.assessUserColValues(lp, options, 1, vec(1), vec(2.5)) == HighsStatus.kWarning)
    REQUIRE(H.assessUserColValues(lp, options, 1, vec(1), vec(2)) == HighsStatus.kOk)
    local values = vec(9, 9)
    H.assignUserColValues(3, values, 3, nil, vec(6, 2, -1))
    REQUIRE(vecEqual(values, vec(6, 2, -1)))
    H.assignUserColValues(4, values, 2, vec(3, 1), vec(7, 8))
    REQUIRE(vecEqual(values, vec(H.kHighsUndefined, 8, H.kHighsUndefined, 7)))
    -- the callback's own setter goes the same way
    local callback = H.HighsCallback.new(nil)
    callback.data_in.highs = { getLp = function() return smallLp() end, getOptions = function() return options end,
        getNumCol = function() return 3 end }
    callback.highs = callback.data_in.highs
    callback:clearHighsCallbackInput()
    REQUIRE(callback.data_in.user_solution.n == 3 and callback.data_in.user_solution[0] == H.kHighsUndefined)
    REQUIRE(callback.data_in:setSolution(3, vec(6, 2, -1)) == HighsStatus.kOk)
    REQUIRE(callback.data_in.user_has_solution and vecEqual(callback.data_in.user_solution, vec(6, 2, -1)))
    REQUIRE(callback.data_in:setSolution(1, vec(2), vec(3)) == HighsStatus.kOk)
    REQUIRE(vecEqual(callback.data_in.user_solution, vec(H.kHighsUndefined, H.kHighsUndefined, 3)))
    REQUIRE(callback.data_in:setSolution(2, vec(6, 2)) == HighsStatus.kError)
    callback:clearHighsCallbackInput()
    REQUIRE(callback.data_in.user_has_solution == false and callback.data_in.user_solution[2] == H.kHighsUndefined)
end)

TEST_CASE("5a-solution-kkt", "[package5a][highs_solution]", function()
    local options = quietOptions()
    local kNo, kLo, kUp = H.kHighsSolutionNo, H.kHighsSolutionLo, H.kHighsSolutionUp
    local kC = HighsVarType.kContinuous

    -- one variable: primal_infeasibility, dual_infeasibility, semi_infeasibility, at_status, mid_status
    local function variable(lower, upper, value, dual, integrality)
        return H.getVariableKktFailures(1e-7, 1e-7, 1e-6, lower, upper, value, dual, integrality or kC)
    end
    local p, d, s, at, mid = variable(0, 10, 0, 0.5)
    REQUIRE(p == 0 and d == 0 and s == 0 and at == kLo and mid == kLo)
    p, d, s, at, mid = variable(0, 10, 0, -0.5) -- at its lower bound with a negative dual
    REQUIRE(p == 0 and d == 0.5 and at == kLo and mid == kLo)
    p, d, s, at, mid = variable(0, 10, 10, -0.5)
    REQUIRE(p == 0 and d == 0 and at == kUp and mid == kUp)
    p, d, s, at, mid = variable(0, 10, 10, 0.5)
    REQUIRE(d == 0.5 and at == kUp and mid == kUp)
    p, d, s, at, mid = variable(0, 10, 4, 0.25) -- between the bounds, nearer to the lower one
    REQUIRE(p == 0 and d == 0 and at == kNo and mid == kLo)
    p, d, s, at, mid = variable(0, 10, 12, 0)
    REQUIRE(p == 2 and at == kNo and mid == kUp)
    p, d, s, at, mid = variable(0, 10, -3, 0)
    REQUIRE(p == 3 and at == kNo and mid == kLo)
    -- inside the tolerance: the residual, capped by the tolerance
    p = variable(0, 10, -5e-8, 0)
    REQUIRE(near(p, 5e-8, 1e-20))
    -- free: any dual is an infeasibility
    p, d, s, at, mid = variable(-inf, inf, 3, -0.5)
    REQUIRE(p == 0 and d == 0.5 and at == kNo and mid == kNo)
    -- fixed: no dual infeasibility
    p, d, s, at, mid = variable(2, 2, 2, -7)
    REQUIRE(p == 0 and d == 0 and at == kLo and mid == kNo)
    -- one-sided
    p, d, s, at, mid = variable(0, inf, 5, -1)
    REQUIRE(d == 1 and mid == kLo)
    p, d, s, at, mid = variable(-inf, 0, -5, 1)
    REQUIRE(d == 1 and mid == kUp)
    -- semi-variables: zero is fine, between zero and the lower bound is not
    p, d, s = variable(2, 5, 0, 0, HighsVarType.kSemiContinuous)
    REQUIRE(p == 0 and s == 0)
    p, d, s = variable(2, 5, 0.5, 0, HighsVarType.kSemiContinuous)
    REQUIRE(p == 0 and s == 0.5)
    p, d, s = variable(2, 5, 1.5, 0, HighsVarType.kSemiInteger)
    REQUIRE(p == 0 and s == 0.5)
    p, d, s = variable(2, 5, 6, 0, HighsVarType.kSemiContinuous)
    REQUIRE(p == 0 and s == 1)
    p, d, s = variable(2, 5, 3, 0, HighsVarType.kSemiContinuous)
    REQUIRE(p == 0 and s == 0)

    -- effective costs: those of the LP, unless the objective is a free column defined by an equation
    local lp = smallLp()
    REQUIRE(vecEqual(H.getEffectiveCosts(lp, options), lp.col_cost_))
    --   min z   with   z - 2 x0 + 3 x1 = 0,  x0 + x1 <= 4:   the costs are (2, -3)
    local z = makeLp({ 0, 0, 1 }, { 0, 0, -inf }, { 5, 5, inf }, { 0, -inf }, { 0, 4 }, { 0, 2, 4, 5 },
        { 0, 1, 0, 1, 0 }, { -2, 1, 3, 1, 1 })
    REQUIRE(vecEqual(H.getEffectiveCosts(z, options), vec(2, -3, 0)))
    -- not an equation: nothing is substituted
    z.row_upper_[0] = 1
    REQUIRE(vecEqual(H.getEffectiveCosts(z, options), vec(0, 0, 1)))

    -- the optimum of the small LP: the KKT measures of the reference solver (highspy 1.16.0, getInfo)
    local solution, basis = smallSolution(), smallBasis()
    local info = H.HighsInfo.new()
    info.objective_function_value = -7.5
    H.getLpKktFailures(options, lp, solution, basis, info)
    REQUIRE(info.num_primal_infeasibilities == 0 and info.max_primal_infeasibility == 0 and
        info.sum_primal_infeasibilities == 0)
    REQUIRE(info.num_dual_infeasibilities == 0 and info.max_dual_infeasibility == 0 and
        info.sum_dual_infeasibilities == 0)
    REQUIRE(info.num_semi_infeasibilities == 0 and info.max_semi_infeasibility == 0)
    REQUIRE(info.num_relative_primal_infeasibilities == 0 and info.max_relative_primal_infeasibility == 0)
    REQUIRE(info.num_relative_dual_infeasibilities == 0 and info.max_relative_dual_infeasibility == 0)
    REQUIRE(info.primal_solution_status == H.kSolutionStatusFeasible)
    REQUIRE(info.dual_solution_status == H.kSolutionStatusFeasible)
    REQUIRE(info.num_complementarity_violations == 0 and info.max_complementarity_violation == 0)
    REQUIRE(near(info.primal_dual_objective_error, 0, 1e-15))
    REQUIRE(info.active_cost_norm == 2 and info.active_bound_norm == 12)
    -- residuals are only computed when asked for
    REQUIRE(info.num_primal_residual_errors == -1 and info.max_primal_residual_error == inf)
    REQUIRE(info.num_dual_residual_errors == -1 and info.max_dual_residual_error == inf)
    H.getLpKktFailures(options, lp, solution, basis, info, nil, true)
    REQUIRE(info.num_primal_residual_errors == 0 and info.max_primal_residual_error == 0)
    REQUIRE(info.num_dual_residual_errors == 0 and info.max_dual_residual_error < 1e-15)
    REQUIRE(info.num_relative_primal_residual_errors == 0 and info.num_relative_dual_residual_errors == 0)
    -- through the model, and with the errors for the solution report
    local model = H.HighsModel.new()
    model.lp_ = lp
    local errors = H.HighsPrimalDualErrors.new()
    local other_info = H.HighsInfo.new()
    other_info.objective_function_value = -7.5
    H.getKktFailures(options, model, solution, basis, other_info, errors)
    REQUIRE(other_info.num_primal_infeasibilities == 0 and other_info.active_bound_norm == 12)
    REQUIRE(errors.num_nonzero_basic_duals == 0 and errors.max_nonzero_basic_dual == 0)
    REQUIRE(errors.num_off_bound_nonbasic == 0 and errors.max_off_bound_nonbasic == 0)
    REQUIRE(errors.glpsol_max_primal_infeasibility.absolute_value == 0)
    REQUIRE(errors.glpsol_max_dual_infeasibility.absolute_value == 0)
    REQUIRE(errors.glpsol_max_dual_infeasibility.relative_value == 0)
    REQUIRE(errors.glpsol_num_primal_residual_errors == 0 and errors.glpsol_num_dual_residual_errors == 0)

    -- objective values
    REQUIRE(H.computeObjectiveValue(lp, solution) == -7.5)
    local ok, dual_objective = H.computeDualObjectiveValue(nil, lp, solution)
    REQUIRE(ok and near(dual_objective, -7.5, 1e-14))
    ok, dual_objective = H.computeDualObjectiveValue(model, solution)
    REQUIRE(ok and near(dual_objective, -7.5, 1e-14))
    local no_duals = smallSolution()
    no_duals.dual_valid = false
    ok, dual_objective = H.computeDualObjectiveValue(nil, lp, no_duals)
    REQUIRE(ok == false and dual_objective == 0)
    local count, largest
    ok, count, largest = H.getComplementarityViolations(lp, solution, 1e-7)
    REQUIRE(ok and count == 0 and largest == 0)
    ok, count, largest = H.getComplementarityViolations(lp, no_duals, 1e-7)
    REQUIRE(ok == false and count == -1 and largest == inf)

    -- without a dual solution only the primal measures are there
    info = H.HighsInfo.new()
    H.getLpKktFailures(options, lp, no_duals, basis, info)
    REQUIRE(info.num_primal_infeasibilities == 0 and info.primal_solution_status == H.kSolutionStatusFeasible)
    REQUIRE(info.num_dual_infeasibilities == -1 and info.dual_solution_status == H.kSolutionStatusNone)
    REQUIRE(info.num_complementarity_violations == -1)
    -- without a primal solution there is nothing
    local nothing = H.HighsSolution.new()
    H.getLpKktFailures(options, lp, nothing, basis, info)
    REQUIRE(info.num_primal_infeasibilities == -1 and info.primal_solution_status == H.kSolutionStatusNone)

    -- a primal infeasibility: x2 = -2 is 1 below its bound (and row 0 follows)
    local bad = smallSolution()
    bad.col_value[2] = -2
    bad.row_value[0] = 6
    info = H.HighsInfo.new()
    info.objective_function_value = lp:objectiveValue(bad.col_value)
    H.getLpKktFailures(options, lp, bad, basis, info)
    REQUIRE(info.num_primal_infeasibilities == 1 and info.max_primal_infeasibility == 1 and
        info.sum_primal_infeasibilities == 1)
    REQUIRE(info.primal_solution_status == H.kSolutionStatusInfeasible)
    REQUIRE(info.dual_solution_status == H.kSolutionStatusFeasible)
    -- relative to the largest active bound (12), or to the bound it misses if that is larger
    REQUIRE(info.num_relative_primal_infeasibilities == 1 and near(info.max_relative_primal_infeasibility, 1 / 13, 1e-15))
    REQUIRE(info.num_complementarity_violations == 1 and near(info.max_complementarity_violation, 0.5, 1e-15))
    -- a row infeasibility
    bad = smallSolution()
    bad.col_value[2] = 4
    bad.row_value[0] = 12
    info = H.HighsInfo.new()
    H.getLpKktFailures(options, lp, bad, basis, info)
    REQUIRE(info.num_primal_infeasibilities == 1 and info.max_primal_infeasibility == 2)
    -- a dual infeasibility: x2 at its lower bound with a negative dual
    bad = smallSolution()
    bad.col_dual[2] = -0.5
    info = H.HighsInfo.new()
    H.getLpKktFailures(options, lp, bad, basis, info)
    REQUIRE(info.num_primal_infeasibilities == 0)
    REQUIRE(info.num_dual_infeasibilities == 1 and info.max_dual_infeasibility == 0.5 and
        info.sum_dual_infeasibilities == 0.5)
    REQUIRE(info.dual_solution_status == H.kSolutionStatusInfeasible)
    REQUIRE(info.num_relative_dual_infeasibilities == 1 and near(info.max_relative_dual_infeasibility, 0.5 / 3, 1e-15))
    -- for a maximisation the duals have the other sign
    local max_lp = smallLp()
    max_lp.sense_ = ObjSense.kMaximize
    for iCol = 0, 2 do max_lp.col_cost_[iCol] = -max_lp.col_cost_[iCol] end
    local max_solution = smallSolution()
    for i = 0, 2 do
        max_solution.col_dual[i] = -max_solution.col_dual[i]
        max_solution.row_dual[i] = -max_solution.row_dual[i]
    end
    info = H.HighsInfo.new()
    H.getLpKktFailures(options, max_lp, max_solution, basis, info)
    REQUIRE(info.num_dual_infeasibilities == 0 and info.num_primal_infeasibilities == 0)
    -- a wrong row value shows as a residual error
    bad = smallSolution()
    bad.row_value[1] = 5
    info = H.HighsInfo.new()
    H.getLpKktFailures(options, lp, bad, basis, info, nil, true)
    REQUIRE(info.num_primal_residual_errors == 1 and info.max_primal_residual_error == 1)
    REQUIRE(info.num_relative_primal_residual_errors == 1 and near(info.max_relative_primal_residual_error, 1 / 13, 1e-15))
    -- kkt_tolerance, when set, is the tolerance for everything
    bad = smallSolution()
    bad.col_value[2] = -1 - 1e-5
    bad.row_value[0] = 7 - 1e-5
    info = H.HighsInfo.new()
    H.getLpKktFailures(options, lp, bad, basis, info)
    REQUIRE(info.num_primal_infeasibilities == 1)
    options.kkt_tolerance = 1e-4
    H.getLpKktFailures(options, lp, bad, basis, info)
    REQUIRE(info.num_primal_infeasibilities == 0 and near(info.max_primal_infeasibility, 1e-5, 1e-12))
    options.kkt_tolerance = H.kDefaultKktTolerance

    -- the errors of the basis: a basic variable with a dual, a nonbasic one off its bound
    bad = smallSolution()
    bad.col_dual[1] = 0.25
    bad.col_value[2] = 0
    errors = H.HighsPrimalDualErrors.new()
    H.getPrimalDualBasisErrors(options, lp, bad, basis, errors)
    REQUIRE(errors.num_nonzero_basic_duals == 1 and errors.max_nonzero_basic_dual == 0.25 and
        errors.sum_nonzero_basic_duals == 0.25)
    REQUIRE(errors.num_off_bound_nonbasic == 1 and errors.max_off_bound_nonbasic == 1 and
        errors.sum_off_bound_nonbasic == 1)
    H.getPrimalDualBasisErrors(options, lp, bad, H.HighsBasis.new(), errors)
    REQUIRE(errors.num_nonzero_basic_duals == -1 and errors.max_off_bound_nonbasic == inf)
    bad = smallSolution()
    bad.col_value[2] = -3
    bad.col_dual[1] = -0.25
    H.getPrimalDualGlpsolErrors(options, lp, lp.col_cost_, bad, errors)
    REQUIRE(errors.glpsol_max_primal_infeasibility.absolute_value == 2 and
        errors.glpsol_max_primal_infeasibility.absolute_index == 2)
    REQUIRE(errors.glpsol_max_primal_infeasibility.relative_value == 1 and
        errors.glpsol_max_primal_infeasibility.relative_index == 2)
    REQUIRE(errors.glpsol_max_dual_infeasibility.absolute_value == 0.25 and
        errors.glpsol_max_dual_infeasibility.absolute_index == 1)
    REQUIRE(errors.glpsol_max_dual_infeasibility.relative_value == 0.25 and
        errors.glpsol_max_dual_infeasibility.relative_index == 1)
    H.getPrimalDualGlpsolErrors(options, lp, lp.col_cost_, H.HighsSolution.new(), errors)
    REQUIRE(errors.glpsol_num_primal_residual_errors == -1 and errors.glpsol_max_primal_residual.absolute_value == inf)
    REQUIRE(errors.glpsol_max_primal_infeasibility.absolute_index == -1)

    -- reportKktFailures: are there any?
    info = H.HighsInfo.new()
    info.objective_function_value = -7.5
    H.getLpKktFailures(options, lp, solution, basis, info)
    REQUIRE(H.reportKktFailures(lp, options, info) == false)
    info.num_dual_infeasibilities = 2
    REQUIRE(H.reportKktFailures(lp, options, info, "test") == true)
    info.num_dual_infeasibilities = 0
    info.primal_dual_objective_error = 1e-3
    REQUIRE(H.reportKktFailures(lp, options, info) == true)

    -- a QP: min x0^2 + x1^2 - 2 x0 - 4 x1 with x0 + x1 <= 2, optimum (0.5, 1.5), the row's dual -1
    -- (gradient (-1, -1), which the row's dual accounts for)
    local qp = H.HighsModel.new()
    qp.lp_ = makeLp({ -2, -4 }, { 0, 0 }, { 10, 10 }, { -inf }, { 2 }, { 0, 1, 2 }, { 0, 0 }, { 1, 1 })
    qp.hessian_ = hessianOf(2, H.HessianFormat.kTriangular, { 0, 1, 2 }, { 0, 1 }, { 2, 2 })
    local qp_solution = H.HighsSolution.new()
    qp_solution.value_valid, qp_solution.dual_valid = true, true
    qp_solution.col_value = vec(0.5, 1.5)
    qp_solution.col_dual = vec(0, 0)
    qp_solution.row_value = vec(2)
    qp_solution.row_dual = vec(-1)
    info = H.HighsInfo.new()
    info.objective_function_value = qp:objectiveValue(qp_solution.col_value)
    REQUIRE(info.objective_function_value == -4.5)
    H.getKktFailures(options, qp, qp_solution, H.HighsBasis.new(), info)
    REQUIRE(info.num_primal_infeasibilities == 0 and info.num_dual_infeasibilities == 0)
    REQUIRE(info.num_complementarity_violations == 0)
    REQUIRE(near(info.primal_dual_objective_error, 0, 1e-15))
    ok, dual_objective = H.computeDualObjectiveValue(qp, qp_solution)
    REQUIRE(ok and near(dual_objective, -4.5, 1e-14))
end)

TEST_CASE("5a-solution-lp-kkt-check", "[package5a][highs_solution]", function()
    local options = quietOptions()
    local Status = H.HighsModelStatus
    local lp = smallLp()
    local solution, basis = smallSolution(), smallBasis()
    local info = H.HighsInfo.new()

    -- the optimum stays optimal, with a basis and without
    local model_status = H.lpKktCheck(Status.kOptimal, info, lp, solution, basis, options, "")
    REQUIRE(model_status == Status.kOptimal)
    REQUIRE(info.objective_function_value == -7.5)
    REQUIRE(info.primal_solution_status == H.kSolutionStatusFeasible)
    REQUIRE(info.dual_solution_status == H.kSolutionStatusFeasible)
    REQUIRE(info.num_primal_residual_errors == -1) -- not computed with a valid basis
    info = H.HighsInfo.new()
    model_status = H.lpNoBasisKktCheck(Status.kOptimal, info, lp, solution, options, "")
    REQUIRE(model_status == Status.kOptimal)
    REQUIRE(info.num_primal_residual_errors == 0 and info.num_dual_residual_errors == 0)
    REQUIRE(info.primal_solution_status == H.kSolutionStatusFeasible)
    REQUIRE(info.dual_solution_status == H.kSolutionStatusFeasible)
    -- "unknown" becomes optimal when the solution is
    model_status = H.lpKktCheck(Status.kUnknown, info, lp, solution, basis, options, "")
    REQUIRE(model_status == Status.kOptimal)
    model_status = H.lpNoBasisKktCheck(Status.kUnknown, info, lp, solution, options, "")
    REQUIRE(model_status == Status.kOptimal)
    -- other statuses are left alone
    model_status = H.lpKktCheck(Status.kTimeLimit, info, lp, solution, basis, options, "")
    REQUIRE(model_status == Status.kTimeLimit)
    -- nothing without a primal solution
    info = H.HighsInfo.new()
    model_status = H.lpKktCheck(Status.kOptimal, info, lp, H.HighsSolution.new(), basis, options, "")
    REQUIRE(model_status == Status.kOptimal and info.objective_function_value == 0)

    -- a solution that is far from feasible is not optimal
    local bad = smallSolution()
    bad.col_value[2] = -2
    bad.row_value[0] = 6
    info = H.HighsInfo.new()
    model_status = H.lpKktCheck(Status.kOptimal, info, lp, bad, basis, options, "")
    REQUIRE(model_status == Status.kUnknown)
    REQUIRE(info.primal_solution_status == H.kSolutionStatusInfeasible)
    info = H.HighsInfo.new()
    model_status = H.lpNoBasisKktCheck(Status.kOptimal, info, lp, bad, options, "")
    REQUIRE(model_status == Status.kUnknown)
    REQUIRE(info.primal_solution_status == H.kSolutionStatusInfeasible)
    model_status = H.lpKktCheck(Status.kUnknown, info, lp, bad, basis, options, "")
    REQUIRE(model_status == Status.kUnknown)
    -- a violation of less than a hundred times the tolerance is tolerated
    bad = smallSolution()
    bad.col_value[2] = -1 - 5e-6
    bad.row_value[0] = 7 - 5e-6
    info = H.HighsInfo.new()
    model_status = H.lpKktCheck(Status.kOptimal, info, lp, bad, basis, options, "")
    REQUIRE(model_status == Status.kOptimal and info.num_primal_infeasibilities == 1)
    REQUIRE(info.primal_solution_status == H.kSolutionStatusInfeasible)
    bad.col_value[2] = -1 - 5e-5
    bad.row_value[0] = 7 - 5e-5
    model_status = H.lpKktCheck(Status.kOptimal, info, lp, bad, basis, options, "")
    REQUIRE(model_status == Status.kUnknown)
    -- dual infeasible
    bad = smallSolution()
    bad.col_dual[2] = -0.5
    info = H.HighsInfo.new()
    model_status = H.lpKktCheck(Status.kOptimal, info, lp, bad, basis, options, "")
    REQUIRE(model_status == Status.kUnknown and info.dual_solution_status == H.kSolutionStatusInfeasible)

    -- "unbounded or infeasible" with a feasible point is unbounded
    info = H.HighsInfo.new()
    model_status = H.lpKktCheck(Status.kUnboundedOrInfeasible, info, lp, solution, basis, options, "")
    REQUIRE(model_status == Status.kUnbounded)
    bad = smallSolution()
    bad.col_value[2] = -2
    bad.row_value[0] = 6
    model_status = H.lpKktCheck(Status.kUnboundedOrInfeasible, info, lp, bad, basis, options, "")
    REQUIRE(model_status == Status.kUnboundedOrInfeasible)

    -- resetModelStatusAndHighsInfo
    info = H.HighsInfo.new()
    H.getLpKktFailures(options, lp, solution, basis, info)
    info.objective_function_value = 5
    model_status = H.resetModelStatusAndHighsInfo(Status.kOptimal, info)
    REQUIRE(model_status == Status.kNotset and info.objective_function_value == 0)
    REQUIRE(info.primal_solution_status == H.kSolutionStatusNone and info.num_primal_infeasibilities == -1)
    local solver_object = { model_status_ = Status.kOptimal, highs_info_ = info }
    info.objective_function_value = 5
    H.resetModelStatusAndHighsInfo(solver_object)
    REQUIRE(solver_object.model_status_ == Status.kNotset and info.objective_function_value == 0)
end)

TEST_CASE("5a-solution-ipx", "[package5a][highs_solution]", function()
    local options = quietOptions()
    -- The small LP as IPX has it: row 0 "<" with right-hand side 10, row 1 (boxed) "=" 0 with a
    -- slack column in [2, 8], row 2 "=" 12. Its optimum: x = (6, 2, -1), slack 4; the row slacks
    -- (rhs - activity) are 3, 0, 0; y = (0, 0, -2/3); z = zl - zu.
    local lp = smallLp()
    local rhs = vec(10, 0, 12)
    local constraint_type = vec("<", "=", "=")
    local solution = H.HighsSolution.new()
    REQUIRE(H.ipxSolutionToHighsSolution(options, lp, rhs, constraint_type, 4, 3, vec(6, 2, -1, 4), vec(3, 0, 0),
        vec(0, 0, -2 / 3), vec(0, 0, 0.5, 0), vec(1 / 3, 0, 0, 0), solution) == HighsStatus.kOk)
    REQUIRE(solution.value_valid and solution.dual_valid)
    REQUIRE(vecEqual(solution.col_value, vec(6, 2, -1)) and vecEqual(solution.col_dual, vec(-1 / 3, 0, 0.5)))
    REQUIRE(vecEqual(solution.row_value, vec(7, 4, 12)) and vecEqual(solution.row_dual, vec(0, 0, -2 / 3)))
    -- a maximisation: the duals change sign
    lp.sense_ = ObjSense.kMaximize
    REQUIRE(H.ipxSolutionToHighsSolution(options, lp, rhs, constraint_type, 4, 3, vec(6, 2, -1, 4), vec(3, 0, 0),
        vec(0, 0, -2 / 3), vec(0, 0, 0.5, 0), vec(1 / 3, 0, 0, 0), solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(solution.col_dual, vec(1 / 3, 0, -0.5)) and vecEqual(solution.row_dual, vec(0, 0, 2 / 3)))
    -- a free row is not in IPX's model: its value is its activity
    lp = smallLp()
    lp.row_upper_[0] = inf
    REQUIRE(H.ipxSolutionToHighsSolution(options, lp, vec(0, 12), vec("=", "="), 4, 2, vec(6, 2, -1, 4), vec(0, 0),
        vec(0, -2 / 3), vec(0, 0, 0.5, 0), vec(1 / 3, 0, 0, 0), solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(solution.row_value, vec(7, 4, 12)) and vecEqual(solution.row_dual, vec(0, 0, -2 / 3)))

    -- the basic solution: statuses 0 basic, -1 at lower bound, -2 at upper bound, -3 superbasic
    lp = smallLp()
    local ipx_solution = {
        num_col = 4,
        num_row = 3,
        ipx_col_value = vec(6, 2, -1, 4),
        ipx_row_value = vec(3, 0, 0),
        ipx_col_dual = vec(-1 / 3, 0, 0.5, 0),
        ipx_row_dual = vec(0, 0, -2 / 3),
        ipx_col_status = vec(-2, 0, -1, 0),
        ipx_row_status = vec(0, -1, -1),
    }
    local basis = H.HighsBasis.new()
    solution = H.HighsSolution.new()
    REQUIRE(H.ipxBasicSolutionToHighsBasicSolution(options.log_options, lp, rhs, constraint_type, ipx_solution,
        basis, solution) == HighsStatus.kOk)
    REQUIRE(basis.valid and basis.useful and solution.value_valid and solution.dual_valid)
    REQUIRE(vecEqual(basis.col_status, vec(HighsBasisStatus.kUpper, HighsBasisStatus.kBasic, HighsBasisStatus.kLower)))
    -- (an equation with a negative dual is "at upper", as HiGHS has it from IPX)
    REQUIRE(vecEqual(basis.row_status, vec(HighsBasisStatus.kBasic, HighsBasisStatus.kBasic, HighsBasisStatus.kUpper)))
    REQUIRE(vecEqual(solution.col_value, vec(6, 2, -1)) and vecEqual(solution.col_dual, vec(-1 / 3, 0, 0.5)))
    REQUIRE(vecEqual(solution.row_value, vec(7, 4, 12)) and vecEqual(solution.row_dual, vec(0, 0, -2 / 3)))
    REQUIRE(H.isBasisConsistent(lp, basis))
    -- a boxed row whose slack is at a bound, and a superbasic column
    ipx_solution.ipx_col_status = vec(-2, -3, -1, -1)
    ipx_solution.ipx_col_dual = vec(-1 / 3, 0, 0.5, 0.25)
    ipx_solution.ipx_col_value = vec(6, 2, -1, 2)
    REQUIRE(H.ipxBasicSolutionToHighsBasicSolution(options.log_options, lp, rhs, constraint_type, ipx_solution,
        basis, solution) == HighsStatus.kOk)
    REQUIRE(basis.col_status[1] == HighsBasisStatus.kZero)
    REQUIRE(basis.row_status[1] == HighsBasisStatus.kLower and solution.row_value[1] == 2 and solution.row_dual[1] == 0.25)
    ipx_solution.ipx_col_status = vec(-2, 0, -1, -2)
    REQUIRE(H.ipxBasicSolutionToHighsBasicSolution(options.log_options, lp, rhs, constraint_type, ipx_solution,
        basis, solution) == HighsStatus.kOk)
    REQUIRE(basis.row_status[1] == HighsBasisStatus.kUpper)
    -- inequality rows that are not basic are at the bound their type names
    local two = makeLp({ 1, 1 }, { 0, 0 }, { 5, 5 }, { 1, -inf }, { inf, 4 }, { 0, 2, 4 }, { 0, 1, 0, 1 }, { 1, 1, 1, 1 })
    local two_ipx = {
        num_col = 2, num_row = 2,
        ipx_col_value = vec(1, 0), ipx_row_value = vec(0, 3),
        ipx_col_dual = vec(0, 0), ipx_row_dual = vec(1, 0),
        ipx_col_status = vec(0, -1), ipx_row_status = vec(-1, 0),
    }
    REQUIRE(H.ipxBasicSolutionToHighsBasicSolution(options.log_options, two, vec(1, 4), vec(">", "<"), two_ipx, basis,
        solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(basis.row_status, vec(HighsBasisStatus.kLower, HighsBasisStatus.kBasic)))
    REQUIRE(vecEqual(solution.row_value, vec(1, 1)) and vecEqual(solution.row_dual, vec(1, 0)))
    two_ipx.ipx_row_status = vec(0, -1)
    two_ipx.ipx_col_status = vec(-1, 0)
    REQUIRE(H.ipxBasicSolutionToHighsBasicSolution(options.log_options, two, vec(1, 4), vec(">", "<"), two_ipx, basis,
        solution) == HighsStatus.kOk)
    REQUIRE(vecEqual(basis.row_status, vec(HighsBasisStatus.kBasic, HighsBasisStatus.kUpper)))
    -- a status IPX does not have
    two_ipx.ipx_col_status = vec(-7, 0)
    REQUIRE(H.ipxBasicSolutionToHighsBasicSolution(options.log_options, two, vec(1, 4), vec(">", "<"), two_ipx, basis,
        solution) == HighsStatus.kError)
    two_ipx.ipx_col_status = vec(-1, 0)
    REQUIRE(H.ipxBasicSolutionToHighsBasicSolution(options.log_options, two, vec(1, 4), vec(">", "?"), two_ipx, basis,
        solution) == HighsStatus.kError)
end)

TEST_CASE("5a-solution-alien-basis", "[package5a][highs_solution]", function()
    if not (H.HFactor and H.HFactor.setupGeneral and H.HFactor.build) then
        SKIP("pending: the factorisation (package 3)")
    end
    local options = quietOptions()
    local kBasic, kLower, kNonbasic = HighsBasisStatus.kBasic, HighsBasisStatus.kLower, HighsBasisStatus.kNonbasic
    local function countBasic(basis)
        local count = 0
        for i = 0, basis.col_status.n - 1 do if basis.col_status[i] == kBasic then count = count + 1 end end
        for i = 0, basis.row_status.n - 1 do if basis.row_status[i] == kBasic then count = count + 1 end end
        return count
    end
    local function alien(col_status, row_status)
        local basis = H.HighsBasis.new()
        basis.alien = true
        basis.useful = true
        basis.col_status = H.vecFrom(col_status)
        basis.row_status = H.vecFrom(row_status)
        return basis
    end

    -- a nonsingular square basis is kept (what is not basic is just "nonbasic")
    local lp = smallLp()
    local basis = alien({ kBasic, kBasic, kBasic }, { kLower, kLower, kLower })
    H.accommodateAlienBasis({ lp_ = lp, basis_ = basis, options_ = options })
    REQUIRE(vecEqual(basis.col_status, vec(kBasic, kBasic, kBasic)))
    REQUIRE(vecEqual(basis.row_status, vec(kLower, kLower, kLower)))
    -- too few basic variables: completed with rows
    basis = alien({ kBasic, kLower, kLower }, { kLower, kLower, kLower })
    H.accommodateAlienBasis({ lp_ = lp, basis_ = basis, options_ = options })
    REQUIRE(basis.col_status[0] == kBasic and countBasic(basis) == 3 and H.isBasisConsistent(lp, basis))
    REQUIRE(basis.col_status[1] == kLower and basis.col_status[2] == kLower)
    -- none at all: the rows
    basis = alien({ kLower, kLower, kLower }, { kLower, kLower, kLower })
    H.accommodateAlienBasis({ lp_ = lp, basis_ = basis, options_ = options })
    REQUIRE(vecEqual(basis.row_status, vec(kBasic, kBasic, kBasic)))
    -- too many: three are kept
    basis = alien({ kBasic, kBasic, kBasic }, { kBasic, kBasic, kLower })
    H.accommodateAlienBasis({ lp_ = lp, basis_ = basis, options_ = options })
    REQUIRE(countBasic(basis) == 3 and H.isBasisConsistent(lp, basis))
    -- singular: two columns that are multiples of each other; one of them gives way to a row
    local singular = makeLp({ 1, 1 }, { 0, 0 }, { 1, 1 }, { 0, 0 }, { 1, 1 }, { 0, 2, 4 }, { 0, 1, 0, 1 }, { 1, 2, 2, 4 })
    basis = alien({ kBasic, kBasic }, { kLower, kLower })
    H.accommodateAlienBasis({ lp_ = singular, basis_ = basis, options_ = options })
    REQUIRE(countBasic(basis) == 2 and H.isBasisConsistent(singular, basis))
    local basic_cols = (basis.col_status[0] == kBasic and 1 or 0) + (basis.col_status[1] == kBasic and 1 or 0)
    REQUIRE(basic_cols == 1)
    REQUIRE(basis.col_status[0] == kBasic or basis.col_status[0] == kNonbasic)

    -- formSimplexLpBasisAndFactor with an alien basis: checked and completed, no simplex needed
    lp = smallLp()
    basis = alien({ kBasic, kLower, kLower }, { kLower, kLower, kLower })
    local solver_object = { lp_ = lp, basis_ = basis, options_ = options, ekk_instance_ = { lp_ = H.HighsLp.new() } }
    REQUIRE(H.formSimplexLpBasisAndFactor(solver_object) == HighsStatus.kOk)
    REQUIRE(basis.alien == false and H.isBasisConsistent(lp, basis))
    REQUIRE(lp.is_scaled_ == false and lp:equalButForScalingAndNames(smallLp()))

    -- with a basis that is known: the LP goes to the simplex, which gets the basis and factorises;
    -- here a stand-in for HEkk records what it is asked
    local function standIn(set_basis_status, factor_status)
        local calls = {}
        local ekk = { lp_ = H.HighsLp.new(), status_ = { has_basis = false }, calls = calls }
        function ekk:moveLp(object)
            calls[#calls + 1] = "moveLp"
            -- as HEkk::moveLp: the LP is taken, and marked as moved
            self.lp_ = object.lp_:copy()
            object.lp_.is_moved_ = true
        end
        function ekk:setBasis(the_basis)
            calls[#calls + 1] = "setBasis"
            self.status_.has_basis = true
            return set_basis_status
        end
        function ekk:initialiseSimplexLpBasisAndFactor(only_from_known_basis)
            calls[#calls + 1] = "factor " .. tostring(only_from_known_basis)
            return factor_status
        end
        return ekk
    end
    for _, case in ipairs({
        { HighsStatus.kOk, HighsStatus.kOk, HighsStatus.kOk, "moveLp setBasis factor false" },
        { HighsStatus.kOk, HighsStatus.kError, HighsStatus.kError, "moveLp setBasis factor false" },
        { HighsStatus.kOk, HighsStatus.kWarning, HighsStatus.kError, "moveLp setBasis factor false" },
        { HighsStatus.kError, HighsStatus.kOk, HighsStatus.kError, "moveLp setBasis" },
    }) do
        lp = smallLp()
        basis = smallBasis()
        local ekk = standIn(case[1], case[2])
        solver_object = { lp_ = lp, basis_ = basis, options_ = options, ekk_instance_ = ekk }
        REQUIRE(H.formSimplexLpBasisAndFactor(solver_object) == case[3])
        REQUIRE(table.concat(ekk.calls, " ") == case[4])
        -- the LP is back, unscaled
        REQUIRE(lp.is_moved_ == false and lp.is_scaled_ == false)
    end
    lp = smallLp()
    local ekk = standIn(HighsStatus.kOk, HighsStatus.kOk)
    ekk.status_.has_basis = true
    solver_object = { lp_ = lp, basis_ = smallBasis(), options_ = options, ekk_instance_ = ekk }
    REQUIRE(H.formSimplexLpBasisAndFactor(solver_object, true) == HighsStatus.kOk)
    REQUIRE(table.concat(ekk.calls, " ") == "moveLp factor true")
end)

--------------------------------------------------------------------------
-- lp_data/HighsModelUtils
--------------------------------------------------------------------------

TEST_CASE("5a-model-utils-strings", "[package5a][highs_model_utils]", function()
    local B, V, M = HighsBasisStatus, HighsVarType, H.HighsModelStatus
    REQUIRE(H.statusToString(B.kLower, 0, 1) == "LB" and H.statusToString(B.kLower, 1, 1) == "FX")
    REQUIRE(H.statusToString(B.kUpper, 0, 1) == "UB" and H.statusToString(B.kUpper, 1, 1) == "FX")
    REQUIRE(H.statusToString(B.kBasic, 0, 1) == "BS" and H.statusToString(B.kZero, 0, 1) == "FR")
    REQUIRE(H.statusToString(B.kNonbasic, 0, 1) == "NB" and H.statusToString(9, 0, 1) == "")
    REQUIRE(H.typeToString(V.kContinuous) == "Continuous" and H.typeToString(V.kInteger) == "Integer   ")
    REQUIRE(H.typeToString(V.kSemiContinuous) == "Semi-conts" and H.typeToString(V.kSemiInteger) == "Semi-int  ")
    REQUIRE(H.typeToString(V.kImplicitInteger) == "ImpliedInt" and H.typeToString(9) == "")

    REQUIRE(H.utilSolutionStatusToString(H.kSolutionStatusNone) == "None")
    REQUIRE(H.utilSolutionStatusToString(H.kSolutionStatusInfeasible) == "Infeasible")
    REQUIRE(H.utilSolutionStatusToString(H.kSolutionStatusFeasible) == "Feasible")
    REQUIRE(H.utilSolutionStatusToString(7) == "Unrecognised solution status")
    local status = H.utilBasisStatusToString(B.kLower)
    REQUIRE(status.full_ == "At lower/fixed bound" and status.s2_ == "LO")
    status = H.utilBasisStatusToString(B.kBasic)
    REQUIRE(status.full_ == "Basic" and status.s2_ == "BS")
    status = H.utilBasisStatusToString(B.kUpper)
    REQUIRE(status.full_ == "At upper bound" and status.s2_ == "UP")
    status = H.utilBasisStatusToString(B.kZero)
    REQUIRE(status.full_ == "Free at zero" and status.s2_ == "ZE")
    status = H.utilBasisStatusToString(B.kNonbasic)
    REQUIRE(status.full_ == "Nonbasic" and status.s2_ == "NB")
    REQUIRE(H.utilBasisValidityToString(H.kBasisValidityValid) == "Valid")
    REQUIRE(H.utilBasisValidityToString(H.kBasisValidityInvalid) == "Not valid")

    -- every model status: its name (as highspy's modelStatusToString gives it) and the HighsStatus it
    -- stands for
    local expected = {
        { M.kNotset, "Not Set", HighsStatus.kError },
        { M.kLoadError, "Load error", HighsStatus.kError },
        { M.kModelError, "Model error", HighsStatus.kError },
        { M.kPresolveError, "Presolve error", HighsStatus.kError },
        { M.kSolveError, "Solve error", HighsStatus.kError },
        { M.kPostsolveError, "Postsolve error", HighsStatus.kError },
        { M.kModelEmpty, "Empty", HighsStatus.kOk },
        { M.kOptimal, "Optimal", HighsStatus.kOk },
        { M.kInfeasible, "Infeasible", HighsStatus.kOk },
        { M.kUnboundedOrInfeasible, "Primal infeasible or unbounded", HighsStatus.kOk },
        { M.kUnbounded, "Unbounded", HighsStatus.kOk },
        { M.kObjectiveBound, "Bound on objective reached", HighsStatus.kOk },
        { M.kObjectiveTarget, "Target for objective reached", HighsStatus.kOk },
        { M.kTimeLimit, "Time limit reached", HighsStatus.kWarning },
        { M.kIterationLimit, "Iteration limit reached", HighsStatus.kWarning },
        { M.kUnknown, "Unknown", HighsStatus.kWarning },
        { M.kSolutionLimit, "Solution limit reached", HighsStatus.kWarning },
        { M.kInterrupt, "Interrupted by user", HighsStatus.kWarning },
        { M.kMemoryLimit, "Memory limit reached", HighsStatus.kError },
        { M.kHighsInterrupt, "Interrupted by HiGHS", HighsStatus.kWarning },
    }
    REQUIRE(#expected == M.kMax + 1)
    for index, entry in ipairs(expected) do
        REQUIRE(entry[1] == index - 1)
        REQUIRE(H.utilModelStatusToString(entry[1]) == entry[2], entry[2])
        REQUIRE(H.highsStatusFromHighsModelStatus(entry[1]) == entry[3], entry[2])
    end
    REQUIRE(H.utilModelStatusToString(99) == "Unrecognised HiGHS model status")
    REQUIRE(H.highsStatusFromHighsModelStatus(99) == HighsStatus.kError)

    local rules = { "Empty row", "Singleton row", "Redundant row", "Empty column", "Fixed column", "Dominated column",
        "Forcing row", "Forcing column", "Free column substitution", "Doubleton equation", "Dependent equations",
        "Dependent free columns", "Aggregator", "Parallel rows and columns", "Sparsify", "Probing", "Enumeration",
        "Dual fixing", "Zero cost singleton", "Column stuffing", "Dual-fixing probing", "Initial sweep",
        "Fourier-Motzkin", "Weakly dominated column" }
    REQUIRE(#rules == H.kPresolveRuleCount)
    for index, name in ipairs(rules) do REQUIRE(H.utilPresolveRuleTypeToString(index - 1) == name, name) end
    REQUIRE(H.utilPresolveRuleTypeToString(-1) == "????")
    local P = H.HighsPostsolveStatus
    REQUIRE(H.utilPostsolveStatusToString(P.kNotPresolved) == "Not presolved")
    REQUIRE(H.utilPostsolveStatusToString(P.kNoPrimalSolutionError) == "Primal solution error")
    REQUIRE(H.utilPostsolveStatusToString(P.kSolutionRecovered) == "Solution recovered")
    REQUIRE(H.utilPostsolveStatusToString(P.kBasisError) == "Basis error")
    REQUIRE(H.utilPostsolveStatusToString(9) == "Unrecognised HiGHS postsolve status")

    -- the nonbasic status a variable can have
    REQUIRE(H.checkedVarHighsNonbasicStatus(B.kLower, 0, 1) == B.kLower)
    REQUIRE(H.checkedVarHighsNonbasicStatus(B.kLower, -inf, 1) == B.kUpper)
    REQUIRE(H.checkedVarHighsNonbasicStatus(B.kLower, -inf, inf) == B.kZero)
    REQUIRE(H.checkedVarHighsNonbasicStatus(B.kZero, 0, inf) == B.kLower)
    REQUIRE(H.checkedVarHighsNonbasicStatus(B.kUpper, 0, 1) == B.kUpper)
    REQUIRE(H.checkedVarHighsNonbasicStatus(B.kUpper, 0, inf) == B.kLower)
    REQUIRE(H.checkedVarHighsNonbasicStatus(B.kUpper, -inf, inf) == B.kZero)

    REQUIRE(H.getFileType("model.mps") == H.HighsFileType.kMps and H.getFileType("dir/model.MPS") == H.HighsFileType.kMps)
    REQUIRE(H.getFileType("model.lp") == H.HighsFileType.kLp and H.getFileType("model.Lp") == H.HighsFileType.kLp)
    REQUIRE(H.getFileType("model.sol") == H.HighsFileType.kMinimal and H.getFileType("model") == H.HighsFileType.kMinimal)
end)

TEST_CASE("5a-model-utils-names", "[package5a][highs_model_utils]", function()
    local log = H.HighsLogOptions.new()
    local found, name = H.replaceSpacesByUnderscores("a b  c ")
    REQUIRE(found == true and name == "a_b__c_")
    found, name = H.replaceSpacesByUnderscores("abc")
    REQUIRE(found == false and name == "abc")

    REQUIRE(H.hasNamesWithSpaces(log, true, vec("a", "b c")) == true)
    REQUIRE(H.hasNamesWithSpaces(log, false, vec("a", "bc")) == false)
    local lp = namedSmallLp()
    REQUIRE(H.hasNamesWithSpaces(log, lp) == false)
    lp.row_names_[1] = "di ff"
    REQUIRE(H.hasNamesWithSpaces(log, lp) == true)
    REQUIRE(H.maxNameLength(vec("a", "abcd", "ab")) == 4 and H.maxNameLength(vec()) == 0)
    REQUIRE(H.maxNameLength(lp) == 5)

    -- names an LP file can hold: letters, digits and some punctuation; no spaces, operators or colons
    REQUIRE(H.hasIllegalNameForLpFile(vec("x1", "y.2", "_a", "a(1,2)", "b{c}", "d~e", "A#$%&", "1x")) == false)
    REQUIRE(H.hasIllegalNameForLpFile(vec("x1", "a b")) == true)
    REQUIRE(H.hasIllegalNameForLpFile(vec("a+b")) == true)
    REQUIRE(H.hasIllegalNameForLpFile(vec("a:b")) == true)
    REQUIRE(H.hasIllegalNameForLpFile(vec("a<b")) == true)
    REQUIRE(H.hasIllegalNameForLpFile(vec("a[1]")) == true)
    REQUIRE(H.hasIllegalNameForLpFile(vec("")) == false)
    REQUIRE(H.hasIllegalNameForLpFile(vec()) == false)

    -- normaliseNames: good names stay
    local hash = H.HighsNameHash.new()
    local status, prefix, suffix
    local names = vec("x0", "x1", "x2")
    status, prefix, suffix = H.normaliseNames(log, true, 3, "", 0, names, hash)
    REQUIRE(status == HighsStatus.kOk and prefix == "" and suffix == 0 and vecEqual(names, vec("x0", "x1", "x2")))
    REQUIRE(hash:size() == 0)
    -- none required
    status = H.normaliseNames(log, true, 0, "", 0, vec(), hash)
    REQUIRE(status == HighsStatus.kOk)
    -- no names at all: c0.. for columns, r0.. for rows
    names = vec()
    status, prefix, suffix = H.normaliseNames(log, true, 3, "", 0, names, hash)
    REQUIRE(status == HighsStatus.kWarning and prefix == "c" and suffix == 3 and vecEqual(names, vec("c0", "c1", "c2")))
    names = vec()
    status, prefix, suffix = H.normaliseNames(log, false, 2, "", 5, names, hash)
    REQUIRE(status == HighsStatus.kWarning and prefix == "r" and suffix == 2 and vecEqual(names, vec("r0", "r1")))
    -- blank names get the unique prefix and the running suffix
    names = vec("x0", "", "x2", "")
    status, prefix, suffix = H.normaliseNames(log, true, 4, "", 7, names, hash)
    REQUIRE(status == HighsStatus.kWarning and prefix == "c_ekk" and suffix == 9)
    REQUIRE(vecEqual(names, vec("x0", "c_ekk7", "x2", "c_ekk8")))
    names = vec("r", "")
    status, prefix, suffix = H.normaliseNames(log, false, 2, "", 0, names, hash)
    REQUIRE(prefix == "r_ekk" and vecEqual(names, vec("r", "r_ekk0")))
    -- too few names: the missing ones are blank
    names = vec("a")
    status, prefix, suffix = H.normaliseNames(log, true, 3, "", 0, names, hash)
    REQUIRE(status == HighsStatus.kWarning and vecEqual(names, vec("a", "c_ekk0", "c_ekk1")))
    -- spaces become underscores for an MPS file, and are left for others
    names = vec("a b", "c")
    status = H.normaliseNames(log, true, 2, "", 0, names, hash, H.HighsFileType.kMps)
    REQUIRE(status == HighsStatus.kWarning and vecEqual(names, vec("a_b", "c")))
    names = vec("a b", "c")
    status = H.normaliseNames(log, true, 2, "", 0, names, hash, H.HighsFileType.kFull)
    REQUIRE(status == HighsStatus.kOk and vecEqual(names, vec("a b", "c")))
    -- for an LP file a name with illegal characters makes all names invalid
    names = vec("a b", "c")
    status, prefix, suffix = H.normaliseNames(log, true, 2, "", 0, names, hash, H.HighsFileType.kLp)
    REQUIRE(status == HighsStatus.kWarning and prefix == "c" and vecEqual(names, vec("c0", "c1")))
    -- duplicates, also those that only come about by the underscores
    names = vec("a", "b", "a")
    status = H.normaliseNames(log, true, 3, "", 0, names, hash)
    REQUIRE(status == HighsStatus.kWarning and vecEqual(names, vec("c0", "c1", "c2")))
    names = vec("a b", "a_b")
    status = H.normaliseNames(log, false, 2, "", 0, names, hash)
    REQUIRE(status == HighsStatus.kWarning and vecEqual(names, vec("r0", "r1")))
    -- on an LP: both, and the prefixes and suffixes are kept in it
    lp = smallLp()
    REQUIRE(H.normaliseNames(log, lp) == HighsStatus.kWarning)
    REQUIRE(vecEqual(lp.col_names_, vec("c0", "c1", "c2")) and vecEqual(lp.row_names_, vec("r0", "r1", "r2")))
    REQUIRE(lp.col_name_prefix_ == "c" and lp.col_name_suffix_ == 3 and lp.row_name_prefix_ == "r" and
        lp.row_name_suffix_ == 3)
    REQUIRE(H.normaliseNames(log, lp) == HighsStatus.kOk)
    lp = namedSmallLp()
    lp.row_names_[1] = ""
    REQUIRE(H.normaliseNames(log, lp) == HighsStatus.kWarning)
    REQUIRE(vecEqual(lp.col_names_, vec("x0", "x1", "x2")) and vecEqual(lp.row_names_, vec("cap", "r_ekk0", "eq")))
    REQUIRE(lp.row_name_suffix_ == 1)
    lp = namedSmallLp()
    lp.col_names_[0] = "x 0"
    REQUIRE(H.normaliseNames(log, lp, H.HighsFileType.kLp) == HighsStatus.kWarning)
    REQUIRE(vecEqual(lp.col_names_, vec("c0", "c1", "c2")) and vecEqual(lp.row_names_, vec("cap", "diff", "eq")))

    -- the name of the objective
    lp = smallLp()
    REQUIRE(H.findModelObjectiveName(lp) == "Obj")
    lp.objective_name_ = "cost"
    REQUIRE(H.findModelObjectiveName(lp) == "cost")
    lp.objective_name_ = ""
    lp.col_cost_ = vec(0, 0, 0)
    REQUIRE(H.findModelObjectiveName(lp) == "NoObj")
    local hessian = hessianOf(3, H.HessianFormat.kTriangular, { 0, 1, 2, 3 }, { 0, 1, 2 }, { 1, 1, 1 })
    REQUIRE(H.findModelObjectiveName(lp, hessian) == "Obj")
    REQUIRE(H.findModelObjectiveName(lp, H.HighsHessian.new()) == "NoObj")
    -- it must not be the name of a row
    lp.row_names_ = vec("NoObj", " NoObj1 ", "r")
    REQUIRE(H.findModelObjectiveName(lp) == "NoObj2")
    lp.row_names_ = vec("a", "b", "c")
    REQUIRE(H.findModelObjectiveName(lp) == "NoObj")
end)

-- What the reference solver writes for the small LP with names (highspy 1.16.0, Highs.writeSolution in
-- each style), and for the same model with x1 an integer column ("mip"). Style 0 ends with the basis,
-- which the Highs class adds after writeSolutionFile.
local reference_solution_file = {
    lp_old_raw =
        "3 3 : Number of columns and rows for primal or dual solution or basis\n" ..
        "T Primal solution\n" ..
        "T Dual solution\n" ..
        "T Basis\n" ..
        "Columns\n" ..
        "6 -0.333333333333333 2\n" ..
        "2 0 1\n" ..
        "-1 0.5 0\n" ..
        "Rows\n" ..
        "7 -0 1\n" ..
        "4 -0 1\n" ..
        "12 -0.666666666666667 0\n",
    lp_raw =
        "Model status\n" ..
        "Optimal\n" ..
        "\n" ..
        "# Primal solution values\n" ..
        "Feasible\n" ..
        "Objective -7.5\n" ..
        "# Columns 3\n" ..
        "x0 6\n" ..
        "x1 2\n" ..
        "x2 -1\n" ..
        "# Rows 3\n" ..
        "cap 7\n" ..
        "diff 4\n" ..
        "eq 12\n" ..
        "\n" ..
        "# Dual solution values\n" ..
        "Feasible\n" ..
        "# Columns 3\n" ..
        "x0 -0.3333333333333\n" ..
        "x1 0\n" ..
        "x2 0.5\n" ..
        "# Rows 3\n" ..
        "cap 0\n" ..
        "diff 0\n" ..
        "eq -0.6666666666667\n" ..
        "\n" ..
        "# Basis\n" ..
        "HiGHS_basis_file v2\n" ..
        "Valid\n" ..
        "# Columns 3\n" ..
        "x0 2\n" ..
        "x1 1\n" ..
        "x2 0\n" ..
        "# Rows 3\n" ..
        "cap 1\n" ..
        "diff 1\n" ..
        "eq 0\n",
    lp_pretty =
        "Columns\n" ..
        "    Index Status        Lower        Upper       Primal         Dual  Name\n" ..
        "        0     UB            0            6            6    -0.333333  x0\n" ..
        "        1     BS            0          inf            2            0  x1\n" ..
        "        2     LB           -1            4           -1          0.5  x2\n" ..
        "Rows\n" ..
        "    Index Status        Lower        Upper       Primal         Dual  Name\n" ..
        "        0     BS         -inf           10            7           -0  cap\n" ..
        "        1     BS            2            8            4           -0  diff\n" ..
        "        2     FX           12           12           12    -0.666667  eq\n" ..
        "\n" ..
        "Model status: Optimal\n" ..
        "\n" ..
        "Objective value: -7.5\n",
    lp_glpsol_raw =
        "c Problem:    small\n" ..
        "c Rows:       4\n" ..
        "c Columns:    3\n" ..
        "c Non-zeros:  10\n" ..
        "c Status:     OPTIMAL\n" ..
        "c Objective:  -7.5 (MINimum)\n" ..
        "c\n" ..
        "s bas 4 3 f f -7.5\n" ..
        "i 1 b 7 0\n" ..
        "i 2 b 4 0\n" ..
        "i 3 s 12 -0.6666666666667\n" ..
        "i 4 b -7.5 0\n" ..
        "j 1 u 6 -0.3333333333333\n" ..
        "j 2 b 2 0\n" ..
        "j 3 l -1 0.5\n" ..
        "e o f\n",
    lp_glpsol_pretty =
        "Problem:    small\n" ..
        "Rows:       4\n" ..
        "Columns:    3\n" ..
        "Non-zeros:  10\n" ..
        "Status:     OPTIMAL\n" ..
        "Objective:  -7.5 (MINimum)\n" ..
        "\n" ..
        "   No.   Row name   St   Activity     Lower bound   Upper bound    Marginal\n" ..
        "------ ------------ -- ------------- ------------- ------------- -------------\n" ..
        "     1 cap          B              7                          10 \n" ..
        "     2 diff         B              4             2             8 \n" ..
        "     3 eq           NS            12            12             =     -0.666667 \n" ..
        "     4              B           -7.5                             \n" ..
        "\n" ..
        "   No. Column name  St   Activity     Lower bound   Upper bound    Marginal\n" ..
        "------ ------------ -- ------------- ------------- ------------- -------------\n" ..
        "     1 x0           NU             6             0             6     -0.333333 \n" ..
        "     2 x1           B              2             0               \n" ..
        "     3 x2           NL            -1            -1             4           0.5 \n" ..
        "\n" ..
        "Karush-Kuhn-Tucker optimality conditions:\n" ..
        "\n" ..
        "KKT.PE: max.abs.err = 0.00e+00 on row 0\n" ..
        "        max.rel.err = 0.00e+00 on row 0\n" ..
        "        High quality\n" ..
        "\n" ..
        "KKT.PB: max.abs.err = 0.00e+00 on row 0\n" ..
        "        max.rel.err = 0.00e+00 on row 0\n" ..
        "        High quality\n" ..
        "\n" ..
        "KKT.DE: max.abs.err = 0.00e+00 on column 0\n" ..
        "        max.rel.err = 0.00e+00 on column 0\n" ..
        "        High quality\n" ..
        "\n" ..
        "KKT.DB: max.abs.err = 0.00e+00 on row 0\n" ..
        "        max.rel.err = 0.00e+00 on row 0\n" ..
        "        High quality\n" ..
        "\n" ..
        "End of output\n",
    lp_sparse =
        "Model status\n" ..
        "Optimal\n" ..
        "\n" ..
        "# Primal solution values\n" ..
        "Feasible\n" ..
        "Objective -7.5\n" ..
        "# Columns -3 sparse\n" ..
        "x0 6 0\n" ..
        "x1 2 1\n" ..
        "x2 -1 2\n",
    lp_partial =
        "Model status\n" ..
        "Optimal\n" ..
        "\n" ..
        "# Primal solution values\n" ..
        "Feasible\n" ..
        "Objective -7.5\n" ..
        "# Columns -3 partial\n" ..
        "x0 6 0\n" ..
        "x1 2 1\n" ..
        "x2 -1 2\n",
    mip_raw =
        "Model status\n" ..
        "Optimal\n" ..
        "\n" ..
        "# Primal solution values\n" ..
        "Feasible\n" ..
        "Objective -7.5\n" ..
        "Objective_bound -7.5\n" ..
        "MIP_rel_gap 0\n" ..
        "# Columns 3\n" ..
        "x0 6\n" ..
        "x1 2\n" ..
        "x2 -1\n" ..
        "# Rows 3\n" ..
        "cap 7\n" ..
        "diff 4\n" ..
        "eq 12\n" ..
        "\n" ..
        "# Dual solution values\n" ..
        "None\n" ..
        "\n" ..
        "# Basis\n" ..
        "HiGHS_basis_file v2\n" ..
        "None\n",
    mip_pretty =
        "Columns\n" ..
        "    Index Status        Lower        Upper       Primal         Dual  Type        Name\n" ..
        "        0                   0            6            6               Continuous  x0\n" ..
        "        1                   0          inf            2               Integer     x1\n" ..
        "        2                  -1            4           -1               Continuous  x2\n" ..
        "Rows\n" ..
        "    Index Status        Lower        Upper       Primal         Dual  Name\n" ..
        "        0                -inf           10            7               cap\n" ..
        "        1                   2            8            4               diff\n" ..
        "        2                  12           12           12               eq\n" ..
        "\n" ..
        "Model status: Optimal\n" ..
        "\n" ..
        "Objective value: -7.5\n" ..
        "Objective bound: -7.5\n" ..
        "MIP rel gap: 0%\n",
    mip_glpsol_raw =
        "c Problem:    small\n" ..
        "c Rows:       4\n" ..
        "c Columns:    3\n" ..
        "c Non-zeros:  10\n" ..
        "c Status:     INTEGER OPTIMAL\n" ..
        "c Objective:  -7.5 (MINimum)\n" ..
        "c\n" ..
        "s mip 4 3 o -7.5\n" ..
        "i 1 7\n" ..
        "i 2 4\n" ..
        "i 3 12\n" ..
        "i 4 -7.5\n" ..
        "j 1 6\n" ..
        "j 2 2\n" ..
        "j 3 -1\n" ..
        "e o f\n",
    mip_glpsol_pretty =
        "Problem:    small\n" ..
        "Rows:       4\n" ..
        "Columns:    3 (1 integer, 0 binary)\n" ..
        "Non-zeros:  10\n" ..
        "Status:     INTEGER OPTIMAL\n" ..
        "Objective:  -7.5 (MINimum)\n" ..
        "\n" ..
        "   No.   Row name        Activity     Lower bound   Upper bound\n" ..
        "------ ------------    ------------- ------------- -------------\n" ..
        "     1 cap                         7                          10 \n" ..
        "     2 diff                        4             2             8 \n" ..
        "     3 eq                         12            12             = \n" ..
        "     4                          -7.5                             \n" ..
        "\n" ..
        "   No. Column name       Activity     Lower bound   Upper bound\n" ..
        "------ ------------    ------------- ------------- -------------\n" ..
        "     1 x0                          6             0             6 \n" ..
        "     2 x1           *              2             0               \n" ..
        "     3 x2                         -1            -1             4 \n" ..
        "\n" ..
        "Integer feasibility conditions:\n" ..
        "\n" ..
        "KKT.PE: max.abs.err = 0.00e+00 on row 0\n" ..
        "        max.rel.err = 0.00e+00 on row 0\n" ..
        "        High quality\n" ..
        "\n" ..
        "KKT.PB: max.abs.err = 0.00e+00 on row 0\n" ..
        "        max.rel.err = 0.00e+00 on row 0\n" ..
        "        High quality\n" ..
        "\n" ..
        "End of output\n",
}

TEST_CASE("5a-model-utils-solution-file", "[package5a][highs_model_utils]", function()
    local options = quietOptions()
    local log = options.log_options
    local Status = H.HighsModelStatus
    local negative_zero = -1 / inf

    -- the model, the solution, the basis and the info the reference solver has after its run (it has
    -- the duals of the basic rows as -0)
    local model = H.HighsModel.new()
    model.lp_ = namedSmallLp()
    local solution, basis = smallSolution(), smallBasis()
    solution.row_dual[0], solution.row_dual[1] = negative_zero, negative_zero
    local info = H.HighsInfo.new()
    info:invalidate()
    info.valid = true
    info.objective_function_value = -7.5
    H.getKktFailures(options, model, solution, basis, info)
    info.basis_validity = H.kBasisValidityValid
    REQUIRE(info.primal_solution_status == H.kSolutionStatusFeasible)
    REQUIRE(info.dual_solution_status == H.kSolutionStatusFeasible)

    local function written(style, the_model, the_solution, the_basis, the_info, model_status)
        local file = memoryFile()
        H.writeSolutionFile(file, options, the_model or model, the_basis or basis, the_solution or solution,
            the_info or info, model_status or Status.kOptimal, style)
        return file:text()
    end
    local function basisText(the_basis)
        local file = memoryFile()
        H.writeBasisFile(file, options, model.lp_, the_basis)
        return file:text()
    end

    -- every style, to the byte
    REQUIRE(written(H.kSolutionStyleRaw) .. "\n# Basis\n" .. basisText(basis) == reference_solution_file.lp_raw)
    REQUIRE(reference_solution_file.lp_raw == rawSolutionFileText(true))
    REQUIRE(written(H.kSolutionStyleSparse) == reference_solution_file.lp_sparse)
    REQUIRE(reference_solution_file.lp_sparse == sparseSolutionFileText(true, "sparse"))
    REQUIRE(written(H.kSolutionStylePartial) == reference_solution_file.lp_partial)
    REQUIRE(written(H.kSolutionStylePretty) == reference_solution_file.lp_pretty)
    REQUIRE(written(H.kSolutionStyleOldRaw) == reference_solution_file.lp_old_raw)
    REQUIRE(written(H.kSolutionStyleGlpsolRaw) == reference_solution_file.lp_glpsol_raw)
    REQUIRE(written(H.kSolutionStyleGlpsolPretty) == reference_solution_file.lp_glpsol_pretty)

    -- the same model as a MIP: no duals, no basis, and the bound and the gap
    local mip = H.HighsModel.new()
    mip.lp_ = namedSmallLp()
    mip.lp_.integrality_ = vec(HighsVarType.kContinuous, HighsVarType.kInteger, HighsVarType.kContinuous)
    local mip_solution = smallSolution()
    mip_solution.dual_valid = false
    local mip_basis = H.HighsBasis.new()
    local mip_info = H.HighsInfo.new()
    mip_info:invalidate()
    mip_info.valid = true
    mip_info.objective_function_value = -7.5
    mip_info.primal_solution_status = H.kSolutionStatusFeasible
    mip_info.mip_dual_bound = -7.5
    mip_info.mip_gap = 0
    REQUIRE(written(H.kSolutionStyleRaw, mip, mip_solution, mip_basis, mip_info) .. "\n# Basis\n" ..
        basisText(mip_basis) == reference_solution_file.mip_raw)
    REQUIRE(written(H.kSolutionStylePretty, mip, mip_solution, mip_basis, mip_info) ==
        reference_solution_file.mip_pretty)
    REQUIRE(written(H.kSolutionStyleGlpsolRaw, mip, mip_solution, mip_basis, mip_info) ==
        reference_solution_file.mip_glpsol_raw)
    REQUIRE(written(H.kSolutionStyleGlpsolPretty, mip, mip_solution, mip_basis, mip_info) ==
        reference_solution_file.mip_glpsol_pretty)

    -- what is written reads back
    local read_basis, read_solution = H.HighsBasis.new(), H.HighsSolution.new()
    local status
    withFile("back.sol", written(H.kSolutionStyleRaw) .. "\n# Basis\n" .. basisText(basis), function()
        status = H.readSolutionFile("back.sol", options, model.lp_, read_basis, read_solution, H.kSolutionStyleRaw)
    end)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(vecEqual(read_solution.col_value, solution.col_value) and vecEqual(read_solution.row_value, solution.row_value))
    REQUIRE(vecEqual(read_basis.col_status, basis.col_status) and vecEqual(read_basis.row_status, basis.row_status))

    -- no solution: only the status
    local none = H.HighsSolution.new()
    local no_info = H.HighsInfo.new()
    no_info:invalidate()
    REQUIRE(written(H.kSolutionStyleRaw, model, none, H.HighsBasis.new(), no_info, Status.kNotset) ==
        "Model status\nNot Set\n\n# Primal solution values\nNone\n\n# Dual solution values\nNone\n")
    REQUIRE(written(H.kSolutionStyleOldRaw, model, none, H.HighsBasis.new(), no_info, Status.kNotset) == "")
    -- an infeasible point
    local infeasible_info = H.HighsInfo.new()
    infeasible_info:invalidate()
    infeasible_info.primal_solution_status = H.kSolutionStatusInfeasible
    infeasible_info.dual_solution_status = H.kSolutionStatusInfeasible
    local text = written(H.kSolutionStyleRaw, model, solution, basis, infeasible_info, Status.kUnknown)
    REQUIRE(text:sub(1, 72) == "Model status\nUnknown\n\n# Primal solution values\nInfeasible\nObjective -7.5")
    REQUIRE(text:find("\n# Dual solution values\nInfeasible\n# Columns 3\n", 1, true) ~= nil)
    -- a QP cannot be written for Glpsol
    local qp = H.HighsModel.new()
    qp.lp_ = namedSmallLp()
    qp.hessian_ = hessianOf(3, H.HessianFormat.kTriangular, { 0, 1, 2, 3 }, { 0, 1, 2 }, { 1, 1, 1 })
    REQUIRE(written(H.kSolutionStyleGlpsolRaw, qp) == "")
    -- its objective has the quadratic term: -7.5 + (36 + 4 + 1) / 2
    REQUIRE(written(H.kSolutionStyleRaw, qp):find("\nFeasible\nObjective 13\n", 1, true) ~= nil)

    -- the parts
    local file = memoryFile()
    H.writeObjectiveValue(file, log, 1 / 3)
    H.writeLpObjective(file, log, model.lp_, solution.col_value)
    H.writeModelObjective(file, log, qp, solution.col_value)
    H.writeMipBoundGap(file, log, -7.25, 0.125)
    REQUIRE(file:text() == "Objective 0.3333333333333\nObjective -7.5\nObjective 13\nObjective_bound -7.25\nMIP_rel_gap 0.125\n")
    -- without names in the model the columns are "NoName" (as for the MIP solver's improving solutions)
    file = memoryFile()
    H.writePrimalSolution(file, log, smallLp(), vec(6, 0, -1), true)
    REQUIRE(file:text() == "# Columns -2 sparse\nNoName 6 0\nNoName -1 2\n")
    file = memoryFile()
    H.writePrimalSolution(file, log, smallLp(), vec(6, 0, -1), false, true)
    REQUIRE(file:text() == "# Columns -2 partial\nNoName 6 0\nNoName -1 2\n")
    file = memoryFile()
    H.writePrimalSolution(file, log, smallLp(), vec(6, 0, -1), false)
    REQUIRE(file:text() == "# Columns 3\nNoName 6\nNoName 0\nNoName -1\n")

    -- Glpsol: the cost row where the option puts it, a long name, a maximisation, no objective
    local glpsol = H.HighsModel.new()
    glpsol.lp_ = namedSmallLp()
    glpsol.lp_.objective_name_ = "a_very_long_objective_name"
    glpsol.lp_.row_names_[1] = "a_very_long_row_name"
    glpsol.lp_.col_names_[2] = "a_very_long_column_name"
    options.glpsol_cost_row_location = 2
    text = written(H.kSolutionStyleGlpsolPretty, glpsol)
    REQUIRE(text:find("Objective:  a_very_long_objective_name = -7.5 (MINimum)\n", 1, true) ~= nil)
    REQUIRE(text:find("     1 cap          B              7                          10 \n" ..
        "     2 a_very_long_objective_name\n" .. (" "):rep(20) .. "B           -7.5                             \n" ..
        "     3 a_very_long_row_name\n" .. (" "):rep(20) .. "B              4             2             8 \n" ..
        "     4 eq           NS            12            12             =     -0.666667 \n\n", 1, true) ~= nil)
    REQUIRE(text:find("     3 a_very_long_column_name\n" .. (" "):rep(20) ..
        "NL            -1            -1             4           0.5 \n", 1, true) ~= nil)
    text = written(H.kSolutionStyleGlpsolRaw, glpsol)
    REQUIRE(text:find("s bas 4 3 f f -7.5\ni 1 b 7 0\ni 2 b -7.5 0\ni 3 b 4 0\ni 4 s 12 -0.6666666666667\nj 1 ", 1, true) ~= nil)
    -- no cost row
    options.glpsol_cost_row_location = H.kGlpsolCostRowLocationNone
    text = written(H.kSolutionStyleGlpsolRaw, glpsol)
    REQUIRE(text:find("c Rows:       3\nc Columns:    3\nc Non-zeros:  7\n", 1, true) ~= nil)
    REQUIRE(text:find("s bas 3 3 f f -7.5\ni 1 b 7 0\ni 2 b 4 0\ni 3 s 12 -0.6666666666667\nj 1 ", 1, true) ~= nil)
    -- where the MPS file had it
    options.glpsol_cost_row_location = H.kGlpsolCostRowLocationNoneIfEmpty
    glpsol.lp_.cost_row_location_ = 0
    text = written(H.kSolutionStyleGlpsolRaw, glpsol)
    REQUIRE(text:find("s bas 4 3 f f -7.5\ni 1 b -7.5 0\ni 2 b 7 0\n", 1, true) ~= nil)
    -- an artificial, empty cost row is left out
    glpsol.lp_.objective_name_ = "R0000000"
    glpsol.lp_.col_cost_ = vec(0, 0, 0)
    text = written(H.kSolutionStyleGlpsolRaw, glpsol)
    REQUIRE(text:find("c Rows:       3\n", 1, true) ~= nil)
    REQUIRE(text:find("c Objective:  0 (MINimum)\n", 1, true) ~= nil)
    -- a maximisation, other statuses, and nothing more when the info is not valid
    options.glpsol_cost_row_location = H.kGlpsolCostRowLocationLast
    glpsol.lp_ = namedSmallLp()
    glpsol.lp_.sense_ = ObjSense.kMaximize
    text = written(H.kSolutionStyleGlpsolRaw, glpsol, solution, basis, info, Status.kInfeasible)
    REQUIRE(text:find("c Status:     INFEASIBLE (FINAL)\nc Objective:  -7.5 (MAXimum)\nc\n", 1, true) ~= nil)
    text = written(H.kSolutionStyleGlpsolRaw, glpsol, solution, basis, info, Status.kUnbounded)
    REQUIRE(text:find("c Status:     UNBOUNDED\n", 1, true) ~= nil)
    text = written(H.kSolutionStyleGlpsolRaw, glpsol, solution, basis, info, Status.kTimeLimit)
    REQUIRE(text:find("c Status:     FEASIBLE\n", 1, true) ~= nil)
    text = written(H.kSolutionStyleGlpsolRaw, glpsol, solution, basis, infeasible_info, Status.kTimeLimit)
    REQUIRE(text == "c Problem:    small\nc Rows:       4\nc Columns:    3\nc Non-zeros:  10\nc Status:     UNDEFINED\n")
    text = written(H.kSolutionStyleGlpsolRaw, mip, mip_solution, mip_basis, mip_info, Status.kTimeLimit)
    REQUIRE(text:find("c Status:     INTEGER NON-OPTIMAL\n", 1, true) ~= nil and text:find("\ns mip 4 3 f -7.5\n", 1, true) ~= nil)
    text = written(H.kSolutionStyleGlpsolRaw, mip, mip_solution, mip_basis, mip_info, Status.kInfeasible)
    REQUIRE(text:find("c Status:     INTEGER EMPTY\n", 1, true) ~= nil and text:find("\ns mip 4 3 n -7.5\n", 1, true) ~= nil)
    -- without a primal solution the lines of rows and columns are left out
    text = written(H.kSolutionStyleGlpsolRaw, model, none, H.HighsBasis.new(), info, Status.kOptimal)
    REQUIRE(text:sub(-19) == "s bas 4 3 f f -7.5\n")

    -- the pretty style without a basis or duals, and through writeModelBoundSolution itself
    file = memoryFile()
    H.writeModelBoundSolution(file, log, true, 2, vec(0, -inf), vec(1, inf), vec("a", "b"), true, vec(0.5, 2), false,
        vec(), false, vec())
    REQUIRE(file:text() == "Columns\n    Index Status        Lower        Upper       Primal         Dual  Name\n" ..
        "        0                   0            1          0.5               a\n" ..
        "        1                -inf          inf            2               b\n")
    file = memoryFile()
    H.writeModelBoundSolution(file, log, false, 1, vec(3), vec(3), vec("r"), false, vec(), true, vec(-1.5), true,
        vec(HighsBasisStatus.kLower), vec(HighsVarType.kSemiInteger))
    REQUIRE(file:text() ==
        "Rows\n    Index Status        Lower        Upper       Primal         Dual  Type        Name\n" ..
        "        0     FX            3            3                      -1.5  Semi-int    r\n")
end)

--------------------------------------------------------------------------
-- lp_data/HighsCallback and HighsCallbackStruct
--------------------------------------------------------------------------

TEST_CASE("5a-callback", "[package5a][highs_callback]", function()
    REQUIRE(H.kExternalMipSolutionQueryOriginAfterSetup == 0 and H.kExternalMipSolutionQueryOriginBeforeDive == 1)
    REQUIRE(H.kExternalMipSolutionQueryOriginEvaluateRootNode0 == 2 and
        H.kExternalMipSolutionQueryOriginEvaluateRootNode4 == 6)

    -- a stand-in for the Highs object: only what the callback code asks of it
    local num_col = 3
    local highs = { getNumCol = function() return num_col end }
    local callback = H.HighsCallback.new(highs)
    REQUIRE(callback.highs == highs and callback.data_out.highs == highs and callback.data_in.highs == highs)
    REQUIRE(callback.user_callback == nil and callback.user_callback_data == nil and callback.c_callback == nil)
    REQUIRE(callback.active.n == H.kNumCallbackType)
    for callback_type = 0, H.kNumCallbackType - 1 do REQUIRE(callback.active[callback_type] == false) end
    -- the cleared output
    local data_out = callback.data_out
    REQUIRE(data_out.log_type == HighsLogType.kInfo and data_out.running_time == -1)
    REQUIRE(data_out.simplex_iteration_count == -1 and data_out.ipm_iteration_count == -1 and
        data_out.pdlp_iteration_count == -1 and data_out.qpasm_iteration_count == -1)
    REQUIRE(data_out.objective_function_value == -inf and data_out.mip_node_count == -1)
    REQUIRE(data_out.mip_primal_bound == inf and data_out.mip_dual_bound == -inf and data_out.mip_gap == -1)
    REQUIRE(data_out.mip_solution.n == 0 and data_out.cutpool_start.n == 0 and data_out.qp_solution.n == 0)
    REQUIRE(data_out.external_solution_query_origin == H.kExternalMipSolutionQueryOriginAfterSetup)
    -- the cleared input: a buffer of undefined values, one for each column
    local data_in = callback.data_in
    REQUIRE(data_in.user_interrupt == false and data_in.user_has_solution == false)
    REQUIRE(data_in.user_solution.n == 3 and data_in.user_solution[2] == H.kHighsUndefined)
    -- without a Highs object there are no columns
    REQUIRE(H.HighsCallback.new(nil).data_in.user_solution.n == 0)

    -- no callback function: nothing is active
    callback.active[H.kCallbackLogging] = true
    REQUIRE(callback:callbackActive(H.kCallbackLogging) == false)
    REQUIRE(callback:callbackAction(H.kCallbackLogging, "x") == false)
    -- a callback is called for the types that are active, with the message, the data and the user's data
    local calls = {}
    callback.user_callback = function(callback_type, message, out, in_, user_data)
        calls[#calls + 1] = { callback_type, message, out, in_, user_data }
        if callback_type == H.kCallbackSimplexInterrupt then in_.user_interrupt = out.simplex_iteration_count > 10 end
    end
    callback.user_callback_data = "data"
    REQUIRE(callback:callbackActive(H.kCallbackLogging) == true)
    REQUIRE(callback:callbackActive(H.kCallbackMipLogging) == false)
    REQUIRE(callback:callbackActive(-1) == false and callback:callbackActive(H.kCallbackMax + 1) == false)
    REQUIRE(callback:callbackAction(H.kCallbackLogging, "hello") == false)
    REQUIRE(#calls == 1 and calls[1][1] == H.kCallbackLogging and calls[1][2] == "hello" and
        calls[1][3] == callback.data_out and calls[1][4] == callback.data_in and calls[1][5] == "data")
    REQUIRE(callback:callbackAction(H.kCallbackMipLogging, "not active") == false)
    REQUIRE(#calls == 1)
    -- the default message is empty
    callback:callbackAction(H.kCallbackLogging)
    REQUIRE(calls[2][2] == "")
    -- the action is the user's interrupt
    callback.active[H.kCallbackSimplexInterrupt] = true
    callback.data_out.simplex_iteration_count = 5
    REQUIRE(callback:callbackAction(H.kCallbackSimplexInterrupt, "") == false)
    callback.data_out.simplex_iteration_count = 11
    REQUIRE(callback:callbackAction(H.kCallbackSimplexInterrupt, "") == true)

    -- the input buffer is reset when it was used, or when the number of columns has changed
    data_in.user_solution[0] = 4
    data_in.user_has_solution = true
    callback:clearHighsCallbackInput()
    REQUIRE(data_in.user_solution[0] == H.kHighsUndefined and data_in.user_has_solution == false and
        data_in.user_interrupt == false)
    num_col = 5
    callback:clearHighsCallbackInput()
    REQUIRE(data_in.user_solution.n == 5 and data_in.user_solution[4] == H.kHighsUndefined)

    -- the C structs
    data_out.simplex_iteration_count = 12
    data_out.objective_function_value = 3.5
    data_out.mip_solution = vec(1, 2)
    data_out.cutpool_num_col = 4
    data_out.cutpool_start = vec(0, 2)
    data_out.cutpool_index = vec(0, 3)
    data_out.cutpool_value = vec(1.5, 2.5)
    data_out.cutpool_lower = vec(-inf)
    data_out.cutpool_upper = vec(7)
    data_out.external_solution_query_origin = H.kExternalMipSolutionQueryOriginBeforeDive
    local c_out = data_out:HighsCallbackDataOut()
    REQUIRE(getmetatable(c_out) == H.HighsCallbackDataOut and c_out.cbdata == data_out)
    REQUIRE(c_out.log_type == HighsLogType.kInfo and c_out.simplex_iteration_count == 12)
    REQUIRE(c_out.objective_function_value == 3.5 and c_out.mip_gap == -1)
    REQUIRE(c_out.mip_solution == data_out.mip_solution and c_out.mip_solution_size == 2)
    REQUIRE(c_out.cutpool_num_col == 4 and c_out.cutpool_num_cut == 1 and c_out.cutpool_num_nz == 2)
    REQUIRE(c_out.cutpool_start == data_out.cutpool_start and c_out.cutpool_value == data_out.cutpool_value)
    REQUIRE(c_out.qp_solution == nil and c_out.qp_solution_size == 0)
    REQUIRE(c_out.external_solution_query_origin == 1)
    data_in.user_interrupt = true
    local c_in = data_in:HighsCallbackDataIn()
    REQUIRE(getmetatable(c_in) == H.HighsCallbackDataIn and c_in.cbdata == data_in)
    REQUIRE(c_in.user_interrupt == 1 and c_in.user_has_solution == 0)
    REQUIRE(c_in.user_solution == data_in.user_solution and c_in.user_solution_size == 5)
    c_in.user_interrupt = 0
    c_in.user_has_solution = 1
    REQUIRE(data_in:assign(c_in) == data_in)
    REQUIRE(data_in.user_interrupt == false and data_in.user_has_solution == true)

    -- repairSolution: errors that need no solver
    data_in.user_has_solution = false
    REQUIRE(data_in:repairSolution() == HighsStatus.kError)
    data_in.user_has_solution = true
    num_col = 4
    REQUIRE(data_in:repairSolution() == HighsStatus.kError)

    -- clear: no function, no data, nothing active
    callback:clear()
    REQUIRE(callback.user_callback == nil and callback.user_callback_data == nil)
    REQUIRE(callback.active[H.kCallbackLogging] == false and callback.data_out.simplex_iteration_count == -1)
    REQUIRE(callback.data_out.mip_solution.n == 0 and callback.data_in.user_solution.n == 4)
end)

--------------------------------------------------------------------------
-- lp_data/HighsDebug
--------------------------------------------------------------------------

TEST_CASE("5a-debug", "[package5a][highs_debug]", function()
    local D = H.HighsDebugStatus
    REQUIRE(H.debugDebugToHighsStatus(D.kNotChecked) == HighsStatus.kOk)
    REQUIRE(H.debugDebugToHighsStatus(D.kOk) == HighsStatus.kOk)
    REQUIRE(H.debugDebugToHighsStatus(D.kSmallError) == HighsStatus.kOk)
    REQUIRE(H.debugDebugToHighsStatus(D.kWarning) == HighsStatus.kWarning)
    REQUIRE(H.debugDebugToHighsStatus(D.kLargeError) == HighsStatus.kWarning)
    REQUIRE(H.debugDebugToHighsStatus(D.kError) == HighsStatus.kError)
    REQUIRE(H.debugDebugToHighsStatus(D.kExcessiveError) == HighsStatus.kError)
    REQUIRE(H.debugDebugToHighsStatus(D.kLogicalError) == HighsStatus.kError)
    REQUIRE(H.debugDebugToHighsStatus(42) == HighsStatus.kOk)
    REQUIRE(H.debugWorseStatus(D.kOk, D.kWarning) == D.kWarning)
    REQUIRE(H.debugWorseStatus(D.kLogicalError, D.kWarning) == D.kLogicalError)
    REQUIRE(H.debugWorseStatus(D.kNotChecked, D.kOk) == D.kOk)
    REQUIRE(H.debugWorseStatus(D.kNotChecked, D.kNotChecked) == D.kNotChecked)
    REQUIRE(H.debugVectorRightSize(vec(1, 2, 3), 3) == true)
    REQUIRE(H.debugVectorRightSize(vec(1, 2, 3), 2) == false)
    REQUIRE(H.debugVectorRightSize(vec(), 0) == true)
end)

--------------------------------------------------------------------------
-- The info of a solve, against the reference solver
--------------------------------------------------------------------------

-- What the reference solver writes with Highs.writeInfo after solving the small LP (highspy 1.16.0)
local reference_info_file =
        "\n" ..
        "# Iteration count for simplex solver\n" ..
        "# [type: HighsInt]\n" ..
        "simplex_iteration_count = 0\n" ..
        "\n" ..
        "# Iteration count for IPM solver\n" ..
        "# [type: HighsInt]\n" ..
        "ipm_iteration_count = 0\n" ..
        "\n" ..
        "# Iteration count for crossover\n" ..
        "# [type: HighsInt]\n" ..
        "crossover_iteration_count = 0\n" ..
        "\n" ..
        "# Iteration count for PDLP solver\n" ..
        "# [type: HighsInt]\n" ..
        "pdlp_iteration_count = 0\n" ..
        "\n" ..
        "# Iteration count for QP solver\n" ..
        "# [type: HighsInt]\n" ..
        "qp_iteration_count = 0\n" ..
        "\n" ..
        "# Model primal solution status: 0 => No solution; 1 => Infeasible point; 2 => Feasible point\n" ..
        "# [type: HighsInt]\n" ..
        "primal_solution_status = 2\n" ..
        "\n" ..
        "# Model dual solution status: 0 => No solution; 1 => Infeasible point; 2 => Feasible point\n" ..
        "# [type: HighsInt]\n" ..
        "dual_solution_status = 2\n" ..
        "\n" ..
        "# Model basis validity: 0 => Invalid; 1 => Valid\n" ..
        "# [type: HighsInt]\n" ..
        "basis_validity = 1\n" ..
        "\n" ..
        "# IPM centring status: 0 => None; 1 => Failed; 2 => Success\n" ..
        "# [type: HighsInt]\n" ..
        "centring_status = 0\n" ..
        "\n" ..
        "# Objective function value\n" ..
        "# [type: double]\n" ..
        "objective_function_value = -7.5\n" ..
        "\n" ..
        "# MIP solver node count\n" ..
        "# [type: int64_t]\n" ..
        "mip_node_count = -1\n" ..
        "\n" ..
        "# MIP solver dual bound\n" ..
        "# [type: double]\n" ..
        "mip_dual_bound = 0\n" ..
        "\n" ..
        "# MIP solver gap (%)\n" ..
        "# [type: double]\n" ..
        "mip_gap = inf\n" ..
        "\n" ..
        "# Max integrality violation\n" ..
        "# [type: double]\n" ..
        "max_integrality_violation = inf\n" ..
        "\n" ..
        "# Number of primal infeasibilities\n" ..
        "# [type: HighsInt]\n" ..
        "num_primal_infeasibilities = 0\n" ..
        "\n" ..
        "# Maximum primal infeasibility\n" ..
        "# [type: double]\n" ..
        "max_primal_infeasibility = 0\n" ..
        "\n" ..
        "# Sum of primal infeasibilities\n" ..
        "# [type: double]\n" ..
        "sum_primal_infeasibilities = 0\n" ..
        "\n" ..
        "# Number of semi infeasibilities\n" ..
        "# [type: HighsInt]\n" ..
        "num_semi_infeasibilities = 0\n" ..
        "\n" ..
        "# Maximum semi infeasibility\n" ..
        "# [type: double]\n" ..
        "max_semi_infeasibility = 0\n" ..
        "\n" ..
        "# Sum of semi infeasibilities\n" ..
        "# [type: double]\n" ..
        "sum_semi_infeasibilities = 0\n" ..
        "\n" ..
        "# Number of dual infeasibilities\n" ..
        "# [type: HighsInt]\n" ..
        "num_dual_infeasibilities = 0\n" ..
        "\n" ..
        "# Maximum dual infeasibility\n" ..
        "# [type: double]\n" ..
        "max_dual_infeasibility = 0\n" ..
        "\n" ..
        "# Sum of dual infeasibilities\n" ..
        "# [type: double]\n" ..
        "sum_dual_infeasibilities = 0\n" ..
        "\n" ..
        "# Number of relative primal infeasibilities\n" ..
        "# [type: HighsInt]\n" ..
        "num_relative_primal_infeasibilities = 0\n" ..
        "\n" ..
        "# Maximum relative primal infeasibility\n" ..
        "# [type: double]\n" ..
        "max_relative_primal_infeasibility = 0\n" ..
        "\n" ..
        "# Number of relative dual infeasibilities\n" ..
        "# [type: HighsInt]\n" ..
        "num_relative_dual_infeasibilities = 0\n" ..
        "\n" ..
        "# Maximum relative dual infeasibility\n" ..
        "# [type: double]\n" ..
        "max_relative_dual_infeasibility = 0\n" ..
        "\n" ..
        "# Number of primal residual errors\n" ..
        "# [type: HighsInt]\n" ..
        "num_primal_residual_errors = -1\n" ..
        "\n" ..
        "# Maximum primal residual error\n" ..
        "# [type: double]\n" ..
        "max_primal_residual_error = inf\n" ..
        "\n" ..
        "# Number of dual residual errors\n" ..
        "# [type: HighsInt]\n" ..
        "num_dual_residual_errors = -1\n" ..
        "\n" ..
        "# Maximum dual residual error\n" ..
        "# [type: double]\n" ..
        "max_dual_residual_error = inf\n" ..
        "\n" ..
        "# Number of relative primal residual errors\n" ..
        "# [type: HighsInt]\n" ..
        "num_relative_primal_residual_errors = -1\n" ..
        "\n" ..
        "# Maximum relative primal residual error\n" ..
        "# [type: double]\n" ..
        "max_relative_primal_residual_error = inf\n" ..
        "\n" ..
        "# Number of relative dual residual errors\n" ..
        "# [type: HighsInt]\n" ..
        "num_relative_dual_residual_errors = -1\n" ..
        "\n" ..
        "# Maximum relative dual residual error\n" ..
        "# [type: double]\n" ..
        "max_relative_dual_residual_error = inf\n" ..
        "\n" ..
        "# Number of complementarity violations\n" ..
        "# [type: HighsInt]\n" ..
        "num_complementarity_violations = 0\n" ..
        "\n" ..
        "# Max complementarity violation\n" ..
        "# [type: double]\n" ..
        "max_complementarity_violation = 0\n" ..
        "\n" ..
        "# Primal-dual objective error\n" ..
        "# [type: double]\n" ..
        "primal_dual_objective_error = 0\n" ..
        "\n" ..
        "# Primal-dual integral\n" ..
        "# [type: double]\n" ..
        "primal_dual_integral = -inf\n" ..
        "\n" ..
        "# Active cost norm\n" ..
        "# [type: double]\n" ..
        "active_cost_norm = 2\n" ..
        "\n" ..
        "# Active bound norm\n" ..
        "# [type: double]\n" ..
        "active_bound_norm = 12\n"

TEST_CASE("5a-info-file-reference", "[package5a][highs_info]", function()
    -- From the solver's solution and basis, lpKktCheck fills in the info record as the solver has it
    -- after its run, and writeInfoToFile writes the same file: all 41 values, to the byte.
    local options = quietOptions()
    local lp = smallLp()
    local solution, basis = smallSolution(), smallBasis()
    local negative_zero = -1 / inf
    solution.row_dual[0], solution.row_dual[1] = negative_zero, negative_zero
    local info = H.HighsInfo.new()
    info:invalidate()
    info.valid = true
    -- (the iteration counts of a run that needed no iterations)
    info.simplex_iteration_count = 0
    info.ipm_iteration_count = 0
    info.crossover_iteration_count = 0
    info.pdlp_iteration_count = 0
    info.qp_iteration_count = 0
    REQUIRE(H.lpKktCheck(H.HighsModelStatus.kOptimal, info, lp, solution, basis, options, "") ==
        H.HighsModelStatus.kOptimal)
    info.basis_validity = H.kBasisValidityValid
    local file = memoryFile()
    REQUIRE(H.writeInfoToFile(file, info.valid, info) == HighsStatus.kOk)
    REQUIRE(file:text() == reference_info_file)
    REQUIRE(info.objective_function_value == -7.5 and info.primal_dual_objective_error == 0)
end)

--------------------------------------------------------------------------
-- The options file, against the reference solver
--------------------------------------------------------------------------

-- What the reference solver writes with Highs.writeOptions for its default options (highspy 1.16.0):
-- every option a user sets, with its description, type, range and default
local reference_options_file = table.concat({
    "\n",
    "# Presolve: \"off\", \"choose\" or \"on\"\n",
    "# [type: string, advanced: false, default: \"choose\"]\n",
    "presolve = choose\n",
    "\n",
    "# LP/QP solver: \"choose\", \"simplex\", \"ipm\", \"ipx\", \"hipo\", \"pdlp\", \"qpasm\" or \"hipdlp\", \n",
    "# [type: string, advanced: false, default: \"choose\"]\n",
    "solver = choose\n",
    "\n",
    "# Parallel: \"off\", \"choose\" or \"on\"\n",
    "# [type: string, advanced: false, default: \"choose\"]\n",
    "parallel = choose\n",
    "\n",
    "# Maximum number of threads used by HiGHS (0: automatic)\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 0]\n",
    "threads = 0\n",
    "\n",
    "# Run IPM crossover: \"off\", \"choose\" or \"on\"\n",
    "# [type: string, advanced: false, default: \"on\"]\n",
    "run_crossover = on\n",
    "\n",
    "# Time limit (seconds)\n",
    "# [type: double, advanced: false, range: [0, inf], default: inf]\n",
    "time_limit = inf\n",
    "\n",
    "# Compute cost, bound, RHS and basic solution ranging: \"off\" or \"on\"\n",
    "# [type: string, advanced: false, default: \"off\"]\n",
    "ranging = off\n",
    "\n",
    "# Limit on |cost coefficient|: values greater than or equal to this will be treated as infinite\n",
    "# [type: double, advanced: false, range: [1e+15, inf], default: 1e+20]\n",
    "infinite_cost = 1e+20\n",
    "\n",
    "# Limit on |variable/constraint bound|: values greater than or equal to this will be treated as infinite\n",
    "# [type: double, advanced: false, range: [1e+15, inf], default: 1e+20]\n",
    "infinite_bound = 1e+20\n",
    "\n",
    "# Lower limit on |matrix entries|: values less than or equal to this will be treated as zero\n",
    "# [type: double, advanced: false, range: [1e-12, inf], default: 1e-09]\n",
    "small_matrix_value = 1e-09\n",
    "\n",
    "# Upper limit on |matrix entries|: values greater than or equal to this will be treated as infinite\n",
    "# [type: double, advanced: false, range: [1, inf], default: 1e+15]\n",
    "large_matrix_value = 1e+15\n",
    "\n",
    "# If changed from its default value, this tolerance is used for all feasibility and optimality (KKT) measures\n",
    "# [type: double, advanced: false, range: [1e-10, inf], default: 1e-07]\n",
    "kkt_tolerance = 1e-07\n",
    "\n",
    "# Primal feasibility tolerance\n",
    "# [type: double, advanced: false, range: [1e-10, inf], default: 1e-07]\n",
    "primal_feasibility_tolerance = 1e-07\n",
    "\n",
    "# Dual feasibility tolerance\n",
    "# [type: double, advanced: false, range: [1e-10, inf], default: 1e-07]\n",
    "dual_feasibility_tolerance = 1e-07\n",
    "\n",
    "# Primal residual tolerance\n",
    "# [type: double, advanced: false, range: [1e-10, inf], default: 1e-07]\n",
    "primal_residual_tolerance = 1e-07\n",
    "\n",
    "# Dual residual tolerance\n",
    "# [type: double, advanced: false, range: [1e-10, inf], default: 1e-07]\n",
    "dual_residual_tolerance = 1e-07\n",
    "\n",
    "# Optimality tolerance\n",
    "# [type: double, advanced: false, range: [1e-10, inf], default: 1e-07]\n",
    "optimality_tolerance = 1e-07\n",
    "\n",
    "# Objective bound for termination of the dual simplex solver\n",
    "# [type: double, advanced: false, range: [-inf, inf], default: inf]\n",
    "objective_bound = inf\n",
    "\n",
    "# Objective target for termination of the MIP solver\n",
    "# [type: double, advanced: false, range: [-inf, inf], default: -inf]\n",
    "objective_target = -inf\n",
    "\n",
    "# Random seed used in HiGHS\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 0]\n",
    "random_seed = 0\n",
    "\n",
    "# Exponent of power-of-two objective scaling for model\n",
    "# [type: integer, advanced: false, range: {-2147483647, 2147483647}, default: 0]\n",
    "user_objective_scale = 0\n",
    "\n",
    "# Exponent of power-of-two bound scaling for model\n",
    "# [type: integer, advanced: false, range: {-2147483647, 2147483647}, default: 0]\n",
    "user_bound_scale = 0\n",
    "\n",
    "# Strategy for simplex solver 0 => Choose; 1 => Dual (serial); 2 => Dual (SIP); 3 => Dual (PAMI); 4 => Primal\n",
    "# [type: integer, advanced: false, range: {0, 4}, default: 1]\n",
    "simplex_strategy = 1\n",
    "\n",
    "# Simplex scaling strategy: off / choose / equilibration (default) / forced equilibration / max value (0/1/2/3/4)\n",
    "# [type: integer, advanced: false, range: {0, 4}, default: 2]\n",
    "simplex_scale_strategy = 2\n",
    "\n",
    "# Strategy for simplex dual edge weights: Choose / Dantzig / Devex / Steepest Edge (-1/0/1/2)\n",
    "# [type: integer, advanced: false, range: {-1, 2}, default: -1]\n",
    "simplex_dual_edge_weight_strategy = -1\n",
    "\n",
    "# Strategy for simplex primal edge weights: Choose / Dantzig / Devex / Steepest Edge (-1/0/1/2)\n",
    "# [type: integer, advanced: false, range: {-1, 2}, default: -1]\n",
    "simplex_primal_edge_weight_strategy = -1\n",
    "\n",
    "# Iteration limit for simplex solver when solving LPs, but not subproblems in the MIP solver\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 2147483647]\n",
    "simplex_iteration_limit = 2147483647\n",
    "\n",
    "# Limit on the number of simplex UPDATE operations\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 5000]\n",
    "simplex_update_limit = 5000\n",
    "\n",
    "# Maximum level of concurrency in parallel simplex\n",
    "# [type: integer, advanced: false, range: {1, 8}, default: 8]\n",
    "simplex_max_concurrency = 8\n",
    "\n",
    "# Enables or disables solver output\n",
    "# [type: bool, advanced: false, range: {false, true}, default: true]\n",
    "output_flag = true\n",
    "\n",
    "# Enables or disables console logging\n",
    "# [type: bool, advanced: false, range: {false, true}, default: true]\n",
    "log_to_console = true\n",
    "\n",
    "# Log file\n",
    "# [type: string, advanced: false, default: \"\"]\n",
    "log_file = \n",
    "\n",
    "# Write the model to a file\n",
    "# [type: bool, advanced: false, range: {false, true}, default: false]\n",
    "write_model_to_file = false\n",
    "\n",
    "# Write the presolved model to a file\n",
    "# [type: bool, advanced: false, range: {false, true}, default: false]\n",
    "write_presolved_model_to_file = false\n",
    "\n",
    "# Write the primal and dual solution to a file\n",
    "# [type: bool, advanced: false, range: {false, true}, default: false]\n",
    "write_solution_to_file = false\n",
    "\n",
    "# Style of solution file (raw = computer-readable, pretty = human-readable): -1 => HiGHS old raw (deprecated); 0 => HiGHS raw; 1 => HiGHS pretty; 2 => Glpsol raw; 3 => Glpsol pretty; 4 => HiGHS sparse raw; 5 => HiGHS partial raw\n",
    "# [type: integer, advanced: false, range: {-1, 5}, default: 0]\n",
    "write_solution_style = 0\n",
    "\n",
    "# Location of cost row for Glpsol file: -2 => Last; -1 => None; 0 => None if empty, otherwise data file location; 1 <= n <= num_row => Location n; n > num_row => Last\n",
    "# [type: integer, advanced: false, range: {-2, 2147483647}, default: 0]\n",
    "glpsol_cost_row_location = 0\n",
    "\n",
    "# Read solution file\n",
    "# [type: string, advanced: false, default: \"\"]\n",
    "read_solution_file = \n",
    "\n",
    "# Read basis file\n",
    "# [type: string, advanced: false, default: \"\"]\n",
    "read_basis_file = \n",
    "\n",
    "# Write model file\n",
    "# [type: string, advanced: false, default: \"\"]\n",
    "write_model_file = \n",
    "\n",
    "# Write solution file\n",
    "# [type: string, advanced: false, default: \"\"]\n",
    "solution_file = \n",
    "\n",
    "# Write basis file\n",
    "# [type: string, advanced: false, default: \"\"]\n",
    "write_basis_file = \n",
    "\n",
    "# Write presolved model file\n",
    "# [type: string, advanced: false, default: \"\"]\n",
    "write_presolved_model_file = \n",
    "\n",
    "# Write IIS model file\n",
    "# [type: string, advanced: false, default: \"\"]\n",
    "write_iis_model_file = \n",
    "\n",
    "# Presolve mode 0 => default; 1 => initial sweep; 2 => light; 3 => full\n",
    "# [type: integer, advanced: false, range: {0, 3}, default: 0]\n",
    "presolve_mode = 0\n",
    "\n",
    "# Whether MIP symmetry should be detected\n",
    "# [type: bool, advanced: false, range: {false, true}, default: true]\n",
    "mip_detect_symmetry = true\n",
    "\n",
    "# Whether MIP restart is permitted\n",
    "# [type: bool, advanced: false, range: {false, true}, default: true]\n",
    "mip_allow_restart = true\n",
    "\n",
    "# MIP solver max number of nodes\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 2147483647]\n",
    "mip_max_nodes = 2147483647\n",
    "\n",
    "# MIP solver max number of nodes where estimate is above cutoff bound\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 2147483647]\n",
    "mip_max_stall_nodes = 2147483647\n",
    "\n",
    "# MIP solver max number of nodes when completing a partial MIP start\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 500]\n",
    "mip_max_start_nodes = 500\n",
    "\n",
    "# Whether improving MIP solutions should be saved\n",
    "# [type: bool, advanced: false, range: {false, true}, default: false]\n",
    "mip_improving_solution_save = false\n",
    "\n",
    "# Whether improving MIP solutions should be reported in sparse format\n",
    "# [type: bool, advanced: false, range: {false, true}, default: false]\n",
    "mip_improving_solution_report_sparse = false\n",
    "\n",
    "# File for reporting improving MIP solutions: not reported for an empty string \\\"\\\"\n",
    "# [type: string, advanced: false, default: \"\"]\n",
    "mip_improving_solution_file = \n",
    "\n",
    "# Whether MIP presolve is only applied at the root node\n",
    "# [type: bool, advanced: false, range: {false, true}, default: false]\n",
    "mip_root_presolve_only = false\n",
    "\n",
    "# Level of lifting for probing that is used\n",
    "# [type: integer, advanced: false, range: {-1, 2147483647}, default: -1]\n",
    "mip_lifting_for_probing = -1\n",
    "\n",
    "# MIP solver max number of leaf nodes\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 2147483647]\n",
    "mip_max_leaves = 2147483647\n",
    "\n",
    "# Limit on the number of improving solutions found to stop the MIP solver prematurely\n",
    "# [type: integer, advanced: false, range: {1, 2147483647}, default: 2147483647]\n",
    "mip_max_improving_sols = 2147483647\n",
    "\n",
    "# Maximal age of dynamic LP rows before they are removed from the LP relaxation in the MIP solver\n",
    "# [type: integer, advanced: false, range: {0, 32767}, default: 10]\n",
    "mip_lp_age_limit = 10\n",
    "\n",
    "# Maximal age of rows in the MIP solver cutpool before they are deleted\n",
    "# [type: integer, advanced: false, range: {0, 1000}, default: 30]\n",
    "mip_pool_age_limit = 30\n",
    "\n",
    "# Soft limit on the number of rows in the MIP solver cutpool for dynamic age adjustment\n",
    "# [type: integer, advanced: false, range: {1, 2147483647}, default: 10000]\n",
    "mip_pool_soft_limit = 10000\n",
    "\n",
    "# Minimal number of observations before MIP solver pseudo costs are considered reliable\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 8]\n",
    "mip_pscost_minreliable = 8\n",
    "\n",
    "# Minimal number of entries in the MIP solver cliquetable before neighbourhood queries of the conflict graph use parallel processing\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 100000]\n",
    "mip_min_cliquetable_entries_for_parallelism = 100000\n",
    "\n",
    "# MIP integrality tolerance\n",
    "# [type: double, advanced: false, range: [1e-10, inf], default: 1e-06]\n",
    "mip_feasibility_tolerance = 1e-06\n",
    "\n",
    "# Effort spent for MIP heuristics\n",
    "# [type: double, advanced: false, range: [0, 1], default: 0.05]\n",
    "mip_heuristic_effort = 0.05\n",
    "\n",
    "# Use the feasibility jump heuristic\n",
    "# [type: bool, advanced: false, range: {false, true}, default: true]\n",
    "mip_heuristic_run_feasibility_jump = true\n",
    "\n",
    "# Use the RINS heuristic\n",
    "# [type: bool, advanced: false, range: {false, true}, default: true]\n",
    "mip_heuristic_run_rins = true\n",
    "\n",
    "# Use the RENS heuristic\n",
    "# [type: bool, advanced: false, range: {false, true}, default: true]\n",
    "mip_heuristic_run_rens = true\n",
    "\n",
    "# Use the rootReducedCost heuristic\n",
    "# [type: bool, advanced: false, range: {false, true}, default: true]\n",
    "mip_heuristic_run_root_reduced_cost = true\n",
    "\n",
    "# Use the ZI Round heuristic\n",
    "# [type: bool, advanced: false, range: {false, true}, default: false]\n",
    "mip_heuristic_run_zi_round = false\n",
    "\n",
    "# Use the Shifting heuristic\n",
    "# [type: bool, advanced: false, range: {false, true}, default: false]\n",
    "mip_heuristic_run_shifting = false\n",
    "\n",
    "# Whether cut separation at nodes other than the root node is permitted\n",
    "# [type: bool, advanced: false, range: {false, true}, default: true]\n",
    "mip_allow_cut_separation_at_nodes = true\n",
    "\n",
    "# Tolerance on relative gap, |ub-lb|/|ub|, to determine whether optimality has been reached for a MIP instance\n",
    "# [type: double, advanced: false, range: [0, inf], default: 0.0001]\n",
    "mip_rel_gap = 0.0001\n",
    "\n",
    "# Tolerance on absolute gap of MIP, |ub-lb|, to determine whether optimality has been reached for a MIP instance\n",
    "# [type: double, advanced: false, range: [0, inf], default: 1e-06]\n",
    "mip_abs_gap = 1e-06\n",
    "\n",
    "# MIP minimum logging interval\n",
    "# [type: double, advanced: false, range: [0, inf], default: 5]\n",
    "mip_min_logging_interval = 5\n",
    "\n",
    "# MIP LP solver: \"choose\", \"simplex\", \"ipm\", \"ipx\" or \"hipo\"\n",
    "# [type: string, advanced: false, default: \"choose\"]\n",
    "mip_lp_solver = choose\n",
    "\n",
    "# MIP IPM solver: \"choose\", \"ipx\" or \"hipo\"\n",
    "# [type: string, advanced: false, default: \"choose\"]\n",
    "mip_ipm_solver = choose\n",
    "\n",
    "# IPM optimality tolerance\n",
    "# [type: double, advanced: false, range: [1e-12, inf], default: 1e-08]\n",
    "ipm_optimality_tolerance = 1e-08\n",
    "\n",
    "# Simulate MIP search concurrency on a single thread\n",
    "# [type: bool, advanced: false, range: {false, true}, default: false]\n",
    "mip_search_simulate_concurrency = false\n",
    "\n",
    "# Iteration limit for IPM solver\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 2147483647]\n",
    "ipm_iteration_limit = 2147483647\n",
    "\n",
    "# HiPO Newton system: \"choose\", \"augmented\" or \"normaleq\"\n",
    "# [type: string, advanced: false, default: \"choose\"]\n",
    "hipo_system = choose\n",
    "\n",
    "# HiPO parallelism: \"tree\", \"node\", \"both\" or \"choose\"\n",
    "# [type: string, advanced: false, default: \"choose\"]\n",
    "hipo_parallel_type = choose\n",
    "\n",
    "# Bit mask to force parallel techniques in HiPO\n",
    "# [type: integer, advanced: false, range: {0, 1023}, default: 0]\n",
    "hipo_parallel_force = 0\n",
    "\n",
    "# Bit mask to forbid parallel techniques in HiPO\n",
    "# [type: integer, advanced: false, range: {0, 1023}, default: 0]\n",
    "hipo_parallel_forbid = 0\n",
    "\n",
    "# HiPO matrix reordering: \"choose\", \"metis\", \"amd\" or \"rcm\"\n",
    "# [type: string, advanced: false, default: \"choose\"]\n",
    "hipo_ordering = choose\n",
    "\n",
    "# HiPO matrix factorisation: \"choose\", \"multifrontal\" or \"uplooking\"\n",
    "# [type: string, advanced: false, default: \"choose\"]\n",
    "hipo_factor = choose\n",
    "\n",
    "# Block size for dense linear algebra within HiPO\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 128]\n",
    "hipo_block_size = 128\n",
    "\n",
    "# Force OpenBLAS to run in serial when used by HiPO. This setting is process-wide, so affects any other use of OpenBLAS\n",
    "# [type: bool, advanced: false, range: {false, true}, default: true]\n",
    "hipo_serial_blas = true\n",
    "\n",
    "# Iteration limit for PDLP solver\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 2147483647]\n",
    "pdlp_iteration_limit = 2147483647\n",
    "\n",
    "# Scaling mode for PDLP solver (default = 5): 1 => Ruiz; 2 => L2; 4 => PC\n",
    "# [type: integer, advanced: false, range: {0, 7}, default: 5]\n",
    "pdlp_scaling_mode = 5\n",
    "\n",
    "# Number of Ruiz scaling iteraitons for PDLP solver\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 10]\n",
    "pdlp_ruiz_iterations = 10\n",
    "\n",
    "# Restart strategy for PDLP solver: 0 => off; 1 => fixed; 2 => adaptive; 3 => Halpern\n",
    "# [type: integer, advanced: false, range: {0, 3}, default: 2]\n",
    "pdlp_restart_strategy = 2\n",
    "\n",
    "# Restart mode for cuPDLP-C solver: 0 => none; 1 => GPU (default); 2 => CPU \n",
    "# [type: integer, advanced: false, range: {0, 2}, default: 1]\n",
    "pdlp_cupdlpc_restart_method = 1\n",
    "\n",
    "# Step size strategy for PDLP solver: 0 => fixed; 1 => adaptive; 2 => Malitsky-Pock; 3 => PID\n",
    "# [type: integer, advanced: false, range: {0, 3}, default: 1]\n",
    "pdlp_step_size_strategy = 1\n",
    "\n",
    "# PDLP optimality tolerance\n",
    "# [type: double, advanced: false, range: [1e-10, inf], default: 1e-07]\n",
    "pdlp_optimality_tolerance = 1e-07\n",
    "\n",
    "# Use an oracle for the QP Hessian\n",
    "# [type: bool, advanced: false, range: {false, true}, default: false]\n",
    "test_qp_oracle = false\n",
    "\n",
    "# Allow the active set QP solver to hot start\n",
    "# [type: bool, advanced: false, range: {false, true}, default: false]\n",
    "qp_allow_hot_start = false\n",
    "\n",
    "# Iteration limit for the active set QP solver\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 2147483647]\n",
    "qp_iteration_limit = 2147483647\n",
    "\n",
    "# Nullspace limit for the active set QP solver\n",
    "# [type: integer, advanced: false, range: {0, 2147483647}, default: 4000]\n",
    "qp_nullspace_limit = 4000\n",
    "\n",
    "# Regularization value added to the Hessian in the active set QP solver\n",
    "# [type: double, advanced: false, range: [0, inf], default: 1e-07]\n",
    "qp_regularization_value = 1e-07\n",
    "\n",
    "# Strategy for IIS calculation: 0 => Light test; 1 => Try dual ray; 2 => Try elastic LP; 4 => Find true IIS; 8 => Prioritise columns; 16 => Find relaxation IIS for MIP\n",
    "# [type: integer, advanced: false, range: {0, 31}, default: 0]\n",
    "iis_strategy = 0\n",
    "\n",
    "# Time limit for computing IIS (seconds)\n",
    "# [type: double, advanced: false, range: [0, inf], default: inf]\n",
    "iis_time_limit = inf\n",
    "\n",
    "# Blend multiple objectives or apply lexicographically\n",
    "# [type: bool, advanced: false, range: {false, true}, default: true]\n",
    "blend_multi_objectives = true\n",
})

TEST_CASE("5a-options-file-reference", "[package5a][highs_options]", function()
    local options = H.HighsOptions.new()
    local file = memoryFile()
    REQUIRE(H.writeOptionsToFile(file, options.log_options, options.records) == HighsStatus.kOk)
    REQUIRE(file:text() == reference_options_file)
    -- and reading it gives the defaults again
    local back = H.HighsOptions.new()
    back.threads = 3
    back.presolve = "off"
    local status
    withFile("default.set", reference_options_file, function()
        status = H.loadOptionsFromFile(back.log_options, back, "default.set")
    end)
    REQUIRE(status == H.HighsLoadOptionsStatus.kOk)
    for index = 0, options.records.n - 1 do
        local name = options.records[index].name
        REQUIRE(back[name] == options[name], name)
    end
end)
