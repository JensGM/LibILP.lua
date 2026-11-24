-- Ported from check/TestLpSolvers.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf

-- A C++ copy of a struct (`HighsLp lp = highs.getLp();`): a deep copy, metatables kept.
local function copy(value, seen)
    if type(value) ~= "table" then return value end
    seen = seen or {}
    if seen[value] then return seen[value] end
    local result = {}
    seen[value] = result
    for k, v in pairs(value) do result[k] = copy(v, seen) end
    return setmetatable(result, getmetatable(value))
end

local dev_run = false

local function testDualObjective(model)
    local return_status

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local model_file = "tests/instances/" .. model .. ".mps"
    highs:readModel(model_file)
    return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)
    local dual_objective
    return_status, dual_objective = highs:getDualObjectiveValue()
    REQUIRE(return_status == HighsStatus.kOk)
    local primal_objective = highs:getInfo().objective_function_value
    local relative_primal_dual_gap =
        math.abs(primal_objective - dual_objective) /
        math.max(1.0, math.abs(primal_objective))
    REQUIRE(relative_primal_dual_gap < 1e-12)

    Highs.resetThreadScheduler(true)
end

TEST_CASE("mip-with-lp-solver", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- When solving the relaxation of a MIP. Exposed #1406
    local status
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local filename = "tests/instances/small_mip.mps"
    status = highs:readModel(filename)
    REQUIRE(status == HighsStatus.kOk)
    highs:setOptionValue("solver", H.kIpmString)
    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("dual-objective-upper-bound", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename
    local status
    local model_status
    local bool_status
    local min_objective_function_value = -11.6389290663705
    local max_objective_function_value = 111.650960689315
    local smaller_min_objective_bound = -110.0
    local larger_min_objective_bound = -45.876
    local use_max_objective_bound = 150.0
    local save_objective_bound
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local info = highs:getInfo()

    local error
    filename = "tests/instances/e226.mps"
    status = highs:readModel(filename)
    REQUIRE(status == HighsStatus.kOk)

    -- Solve vanilla
    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kOptimal)

    error = math.abs((info.objective_function_value - min_objective_function_value) /
        min_objective_function_value)
    REQUIRE(error < 1e-14)

    -- Set dual objective value upper bound after saving the default value
    status, save_objective_bound = highs:getOptionValue("objective_bound")
    REQUIRE(status == HighsStatus.kOk)

    status = highs:setOptionValue("objective_bound", larger_min_objective_bound)
    REQUIRE(status == HighsStatus.kOk)

    -- Solve again
    status = highs:setBasis()
    REQUIRE(status == HighsStatus.kOk)

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)

    -- Switch off presolve
    status = highs:setOptionValue("presolve", "off")
    REQUIRE(status == HighsStatus.kOk)

    -- Solve again
    -- This larger dual objective value upper bound is satisfied during phase 2
    status = highs:clearSolver()
    REQUIRE(status == HighsStatus.kOk)

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kObjectiveBound)

    -- Solve again
    -- This smaller dual objective value upper bound is satisfied at the start of
    -- phase 2
    status = highs:setOptionValue("objective_bound", smaller_min_objective_bound)
    REQUIRE(status == HighsStatus.kOk)

    status = highs:setBasis()
    REQUIRE(status == HighsStatus.kOk)

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kObjectiveBound)

    -- Solve as maximization and ensure that the dual objective value upper bound
    -- isn't used
    bool_status =
        highs:changeObjectiveSense(ObjSense.kMaximize) == HighsStatus.kOk
    REQUIRE(bool_status)

    status = highs:setOptionValue("objective_bound", use_max_objective_bound)
    REQUIRE(status == HighsStatus.kOk)

    -- Solve again
    status = highs:setBasis()
    REQUIRE(status == HighsStatus.kOk)

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kOptimal)

    error = math.abs((info.objective_function_value - max_objective_function_value) /
        max_objective_function_value)
    REQUIRE(error < 1e-10)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("blending-lp-ipm", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-8, -10)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(80, 120)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 2, 4)
    highs:passModel(lp)
    highs:setOptionValue("solver", H.kIpmString)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:run()
    local info = copy(highs:getInfo())
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("dual-objective-max", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.sense_ = ObjSense.kMaximize
    lp.offset_ = 10
    lp.col_cost_ = H.vec(8, 10)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(80, 120)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 2, 4)
    highs:passModel(lp)
    highs:run()
    local return_status, dual_objective = highs:getDualObjectiveValue()
    REQUIRE(return_status == HighsStatus.kOk)
    local primal_objective = highs:getInfo().objective_function_value
    local relative_primal_dual_gap =
        math.abs(primal_objective - dual_objective) /
        math.max(1.0, math.abs(primal_objective))
    REQUIRE(relative_primal_dual_gap < 1e-12)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("dual-objective", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    testDualObjective("avgas")
    testDualObjective("adlittle")
    testDualObjective("etamacro")
    testDualObjective("stair")
end)

local function testStandardForm(lp)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local sense = lp.sense_
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    --  highs:writeSolution("", H.kSolutionStylePretty)
    local required_objective_function_value =
        highs:getInfo().objective_function_value

    local status
    local num_col
    local num_row
    local num_nz
    local offset
    status, num_col, num_row, num_nz, offset = highs:getStandardFormLp()
    REQUIRE(status == HighsStatus.kOk)

    local cost = H.vecNew(num_col)
    local rhs = H.vecNew(num_row)
    local start = H.vecNew(num_col + 1)
    local index = H.vecNew(num_nz)
    local value = H.vecNew(num_nz)
    status, num_col, num_row, num_nz, offset =
        highs:getStandardFormLp(cost, rhs, start, index, value)
    REQUIRE(status == HighsStatus.kOk)

    local standard_form_lp = H.HighsLp.new()
    standard_form_lp.num_col_ = num_col
    standard_form_lp.num_row_ = num_row
    standard_form_lp.offset_ = offset
    standard_form_lp.col_cost_ = H.vecCopy(cost)
    H.vecAssign(standard_form_lp.col_lower_, num_col, 0)
    H.vecAssign(standard_form_lp.col_upper_, num_col, kHighsInf)
    standard_form_lp.row_lower_ = H.vecCopy(rhs)
    standard_form_lp.row_upper_ = H.vecCopy(rhs)
    standard_form_lp.a_matrix_.start_ = H.vecCopy(start)
    standard_form_lp.a_matrix_.index_ = H.vecCopy(index)
    standard_form_lp.a_matrix_.value_ = H.vecCopy(value)
    REQUIRE(highs:passModel(standard_form_lp) == HighsStatus.kOk)
    -- highs:writeModel("")
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    highs:writeSolution("", H.kSolutionStylePretty)
    local objective_function_value =
        sense * highs:getInfo().objective_function_value
    local objective_difference =
        math.abs(objective_function_value - required_objective_function_value) /
        math.max(1.0, math.abs(required_objective_function_value))
    REQUIRE(objective_difference < 1e-10)
    local look_at_presolved_lp = false
    if look_at_presolved_lp then
        -- Strange that presolve doesn't convert the constraints
        --
        -- Ax-s = b; s >= 0 into Ax >= b
        REQUIRE(highs:passModel(standard_form_lp) == HighsStatus.kOk)
        REQUIRE(highs:presolve() == HighsStatus.kOk)
        local presolved_lp = copy(highs:getPresolvedLp())
        REQUIRE(highs:passModel(presolved_lp) == HighsStatus.kOk)
        highs:writeModel("")
    end

    Highs.resetThreadScheduler(true)
end

local function testStandardFormModel(model)
    local model_file = "tests/instances/" .. model .. ".mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)
    local lp = copy(highs:getLp())
    testStandardForm(lp)

    Highs.resetThreadScheduler(true)
end

TEST_CASE("standard-form-mps", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    testStandardFormModel("avgas")
    testStandardFormModel("afiro")
end)

TEST_CASE("standard-form-lp", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local lp = H.HighsLp.new()
    lp.offset_ = -0.5
    lp.num_col_ = 4
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(1, 1, 1, -1)
    lp.col_lower_ = H.vec(1, -kHighsInf, -kHighsInf, -1)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, 2, 3)
    lp.row_lower_ = H.vec(0, 1, -kHighsInf)
    lp.row_upper_ = H.vec(4, kHighsInf, 4)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6, 8)
    lp.a_matrix_.index_ = H.vec(0, 2, 0, 1, 1, 2, 0, 2)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, 1, 1, 1, 1)

    testStandardForm(lp)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    local index = H.vec()
    local value = H.vec()
    -- Add a fixed column and a fixed row, and maximize
    highs:passModel(lp)
    index = H.vec(0, 1, 2)
    value = H.vec(-1, 1, -1)
    REQUIRE(highs:addCol(-2.0, 1.0, 1.0, 3, index, value) ==
        HighsStatus.kOk)
    index = H.vec(0, 1, 2, 3)
    value = H.vec(-2, -1, 1, 3)
    REQUIRE(highs:addRow(1.0, 1.0, 4, index, value) ==
        HighsStatus.kOk)
    REQUIRE(highs:changeObjectiveSense(ObjSense.kMaximize) == HighsStatus.kOk)
    testStandardForm(highs:getLp())

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("standard-form-empty-lp", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Exposed that standard_form_valid_ was not initialised if a model
    -- had not been loaded - ie empty or built
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    local status
    local num_col
    local num_row
    local num_nz
    local offset
    status, num_col, num_row, num_nz, offset = h:getStandardFormLp()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(num_col == 0)
    REQUIRE(num_row == 0)
    REQUIRE(num_nz == 0)
end)

TEST_CASE("simplex-stats", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local h = Highs.new()
    local simplex_stats = h:getSimplexStats()
    h:setOptionValue("output_flag", dev_run)
    local model_file = "tests/instances/adlittle.mps"
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(simplex_stats.valid)
    REQUIRE(simplex_stats.iteration_count == 0)
    REQUIRE(simplex_stats.num_invert == 1)
    REQUIRE(simplex_stats.last_invert_num_el > 0)
    REQUIRE(simplex_stats.last_factored_basis_num_el > 0)
    REQUIRE(simplex_stats.col_aq_density == 0)
    REQUIRE(simplex_stats.row_ep_density == 0)
    REQUIRE(simplex_stats.row_ap_density == 0)
    REQUIRE(simplex_stats.row_DSE_density == 0)
    if dev_run then h:reportSimplexStats(io.stdout) end

    h:clearSolver()
    h:setOptionValue("presolve", H.kHighsOffString)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(simplex_stats.valid)
    REQUIRE(simplex_stats.iteration_count > 0)
    REQUIRE(simplex_stats.num_invert > 0)
    REQUIRE(simplex_stats.last_invert_num_el > 0)
    REQUIRE(simplex_stats.last_factored_basis_num_el > 0)
    REQUIRE(simplex_stats.col_aq_density > 0)
    REQUIRE(simplex_stats.row_ep_density > 0)
    REQUIRE(simplex_stats.row_ap_density > 0)
    REQUIRE(simplex_stats.row_DSE_density > 0)
    if dev_run then h:reportSimplexStats(io.stdout) end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("use_warm_start", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local model_file = "tests/instances/avgas.mps"
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)

    h:run()
    local required_iteration_count = h:getInfo().simplex_iteration_count
    h:setOptionValue("use_warm_start", false)
    h:run()
    local iteration_count = h:getInfo().simplex_iteration_count
    REQUIRE(iteration_count == required_iteration_count)

    Highs.resetThreadScheduler(true)
end)

local function fileExists(file_name)
    local infile = io.open(file_name)
    if not infile then return false end
    infile:close()
    return true
end

TEST_CASE("highs-files-lp", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "highs-files-lp"
    os.execute("mkdir -p tests/tmp")
    local write_solution_file = "tests/tmp/" .. test_name .. ".sol"
    local write_basis_file = "tests/tmp/" .. test_name .. ".bas"
    local write_model_file = "tests/tmp/" .. test_name .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local model_file = "tests/instances/avgas.mps"
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)

    h:setOptionValue("solution_file", write_solution_file)
    h:setOptionValue("write_basis_file", write_basis_file)
    h:setOptionValue("write_model_file", write_model_file)

    h:run()

    REQUIRE(fileExists(write_model_file))
    REQUIRE(fileExists(write_solution_file))
    REQUIRE(fileExists(write_basis_file))

    h:setOptionValue("solution_file", "")
    h:setOptionValue("write_basis_file", "")
    h:setOptionValue("write_model_file", "")

    h:setOptionValue("read_basis_file", write_basis_file)

    REQUIRE(h:readModel(write_model_file) == HighsStatus.kOk)

    h:run()

    REQUIRE(h:getInfo().simplex_iteration_count == 0)

    os.remove(write_model_file)
    os.remove(write_solution_file)
    os.remove(write_basis_file)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-files-mip", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local test_name = "highs-files-mip"
    os.execute("mkdir -p tests/tmp")
    local write_solution_file = "tests/tmp/" .. test_name .. ".sol"
    local write_basis_file = "tests/tmp/" .. test_name .. ".bas"
    local write_model_file = "tests/tmp/" .. test_name .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local model_file = "tests/instances/flugpl.mps"
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)

    h:setOptionValue("solution_file", write_solution_file)
    h:setOptionValue("write_model_file", write_model_file)

    h:run()

    REQUIRE(fileExists(write_model_file))
    REQUIRE(fileExists(write_solution_file))

    h:setOptionValue("solution_file", "")
    h:setOptionValue("write_model_file", "")

    REQUIRE(h:readModel(write_model_file) == HighsStatus.kOk)
    h:setOptionValue("read_solution_file", write_solution_file)
    local run_status = h:run()

    REQUIRE(run_status == HighsStatus.kOk)

    os.remove(write_model_file)
    os.remove(write_solution_file)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("solver-string", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:setOptionValue(H.kSolverString, "fred") == HighsStatus.kError)
    REQUIRE(h:setOptionValue(H.kSolverString, H.kHighsChooseString) ==
        HighsStatus.kOk)
    REQUIRE(h:setOptionValue(H.kSolverString, H.kSimplexString) == HighsStatus.kOk)
    REQUIRE(h:setOptionValue(H.kSolverString, H.kIpmString) == HighsStatus.kOk)

    -- #ifdef HIPO in the original: the build macro is the value H.HIPO
    if H.HIPO then
        REQUIRE(h:setOptionValue(H.kSolverString, H.kHipoString) == HighsStatus.kOk)
    else
        REQUIRE(h:setOptionValue(H.kSolverString, H.kHipoString) == HighsStatus.kError)
    end
    REQUIRE(h:setOptionValue(H.kSolverString, H.kIpxString) == HighsStatus.kOk)
    REQUIRE(h:setOptionValue(H.kSolverString, H.kPdlpString) == HighsStatus.kOk)
end)

TEST_CASE("choose-lp-solver", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local model_file = "tests/instances/avgas.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)

    REQUIRE(h:setOptionValue(H.kSolverString, H.kPdlpString) == HighsStatus.kOk)
    h:run()
    REQUIRE(h:getInfo().pdlp_iteration_count > 0)

    REQUIRE(h:setOptionValue(H.kSolverString, H.kIpmString) == HighsStatus.kOk)
    -- h:setOptionValue("output_flag", true)
    h:run()
    REQUIRE(h:getInfo().ipm_iteration_count > 0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("releaseMemory", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local model_file = "tests/instances/avgas.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    -- First solve
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    local first_objective = h:getInfo().objective_function_value

    -- Release memory and verify we can solve again
    REQUIRE(h:releaseMemory() == HighsStatus.kOk)

    -- Second solve on a different model
    local model_file2 = "tests/instances/adlittle.mps"
    REQUIRE(h:readModel(model_file2) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    local second_objective = h:getInfo().objective_function_value

    -- Verify objectives are different (different problems)
    REQUIRE(first_objective ~= second_objective)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-2300", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- After presolve, the only dual infeasibility at the start is that
    -- of a free nonbasic variable. Dual phase 2 is forced, hands over to
    -- dual phase 1 without iterating, and phase 1 must not then use the
    -- list of free variables that phase 2 created
    local model_file = "tests/instances/issue-2300.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    if dev_run then h:setOptionValue("log_dev_level", 1) end
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    local optimal_objective = 4.0735475989e-04
    REQUIRE(math.abs(h:getInfo().objective_function_value - optimal_objective) <
        1e-12)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3564", "[highs_lp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "issue-3564"
    os.execute("mkdir -p tests/tmp")
    local model_file = "tests/tmp/" .. test_name .. ".lp"
    local file = io.open(model_file, "w")
    file:write(
        "min\n obj: +230.9345703125 x12 \nst\n r0: +0.34375 x1 +0.03125 x3 " ..
        ">= -849.4453125\n r4: +0.015625 x0 +224 x6 = +76.37109375\n r9: " ..
        "+2.75 x1 +84 x3 -0.0283203125 x6 +72 x12 = -1445.8564453125\n " ..
        "r17lo: -0.0390625 x0 +452 x3 >= -6094.146484375\n r17up: -0.0390625 " ..
        "x0 +452 x3 <= -6058.146484375\nbounds\n -2 <= x0\n -inf <= x1 <= " ..
        "9\n x3 free\n x6 free\n -inf <= x12 <= 39\nend\n")
    file:close()
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("log_dev_level", 1)
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kUnbounded)

    os.remove(model_file)

    Highs.resetThreadScheduler(true)
end)
