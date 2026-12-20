-- Ported from check/TestPdlp.cpp, HiGHS 1.16.0. MIT licence.
--
-- The original has "pdlp-distillation-lp" twice, one for each build of cuPDLP
-- (#ifdef CUPDLP_CPU ... #else ... #endif). The port is the CPU one; the GPU
-- one is kept as a case that cannot apply.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf

local dev_run = false
local double_equal_tolerance = 1e-3
local kkt_tolerance = 1e-4
local inf = kHighsInf -- const double inf = kHighsInf; in SpecialLps.h

-- C++ copies a struct on assignment; Lua does not.
local function copy(value)
    if type(value) ~= "table" then return value end
    local result = {}
    for key, item in pairs(value) do result[key] = copy(item) end
    return setmetatable(result, getmetatable(value))
end

-- #ifdef CUPDLP_CPU
TEST_CASE("pdlp-distillation-lp", "[pdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local SpecialLps = dofile("tests/ported/SpecialLps.lua")
    local special_lps = SpecialLps.new()
    local lp = HighsLp.new()

    local require_model_status, optimal_objective = special_lps:distillationLp(lp)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local info = highs:getInfo()
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    highs:setOptionValue("solver", H.kPdlpString)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setOptionValue("kkt_tolerance", kkt_tolerance)
    local run_status = HighsStatus.kOk
    local optimal = true

    local pdlp_iteration_count_optimal = 160
    run_status = highs:run()
    REQUIRE(math.abs(info.objective_function_value - optimal_objective) <
        double_equal_tolerance)
    if optimal then
        REQUIRE(run_status == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    else
        REQUIRE(run_status == HighsStatus.kWarning)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnknown)
    end

    local pdlp_iteration_count = highs:getInfo().pdlp_iteration_count
    REQUIRE(pdlp_iteration_count > 0)
    REQUIRE(pdlp_iteration_count == pdlp_iteration_count_optimal)

    -- Now run with half the iteration count as the limit to test
    -- iteration limit termination
    --
    -- Now that PDLP hot starts, have to clear the solution
    --
    highs:clearSolver()

    highs:setOptionValue("pdlp_iteration_limit",
        math.floor(pdlp_iteration_count_optimal / 2))
    run_status = highs:run()

    REQUIRE(run_status == HighsStatus.kWarning)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kIterationLimit)
    pdlp_iteration_count = highs:getInfo().pdlp_iteration_count
    REQUIRE(pdlp_iteration_count > 0)
    REQUIRE(pdlp_iteration_count == math.floor(pdlp_iteration_count_optimal / 2) - 1)

    highs:resetThreadScheduler(true)
end)
-- #else
-- CUPDLP_GPU
TEST_CASE("pdlp-distillation-lp", "[pdlp]", function()
    SKIP("the GPU build of cuPDLP (the #else of CUPDLP_CPU): does not exist in Lua")
end)
-- #endif

TEST_CASE("pdlp-3d-lp", "[pdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local SpecialLps = dofile("tests/ported/SpecialLps.lua")
    local special_lps = SpecialLps.new()
    local lp = HighsLp.new()

    local require_model_status, optimal_objective = special_lps:ThreeDLp(lp)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local info = highs:getInfo()
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    highs:setOptionValue("solver", H.kPdlpString)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setOptionValue("kkt_tolerance", kkt_tolerance)
    local run_status = highs:run()
    REQUIRE(math.abs(info.objective_function_value - optimal_objective) <
        double_equal_tolerance)
    local optimal = true
    if optimal then
        REQUIRE(run_status == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    else
        REQUIRE(run_status == HighsStatus.kWarning)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnknown)
    end

    highs:resetThreadScheduler(true)
end)

TEST_CASE("pdlp-boxed-row-lp", "[pdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-1, -2)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, 6)
    lp.row_lower_ = H.vec(3, -4)
    lp.row_upper_ = H.vec(10, 2)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, -1)
    local optimal_objective = -16
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local info = highs:getInfo()
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    highs:setOptionValue("solver", H.kPdlpString)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setOptionValue("kkt_tolerance", kkt_tolerance)
    local run_status = highs:run()
    REQUIRE(math.abs(info.objective_function_value - optimal_objective) <
        double_equal_tolerance)
    local optimal = true
    if optimal then
        REQUIRE(run_status == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    else
        REQUIRE(run_status == HighsStatus.kWarning)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnknown)
    end

    highs:resetThreadScheduler(true)
end)

TEST_CASE("pdlp-infeasible-lp", "[pdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-1, -2)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf)
    lp.row_upper_ = H.vec(-1)
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1, 1)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    highs:setOptionValue("solver", H.kPdlpString)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setOptionValue("kkt_tolerance", kkt_tolerance)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnboundedOrInfeasible)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("pdlp-unbounded-lp", "[pdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-1, -2)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(1)
    lp.row_upper_ = H.vec(inf)
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1, 1)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    highs:setOptionValue("solver", H.kPdlpString)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setOptionValue("kkt_tolerance", kkt_tolerance)
    REQUIRE(highs:run() == HighsStatus.kOk)
    local not_unbounded = false
    if not_unbounded then
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnboundedOrInfeasible)
    else
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnbounded)
    end

    highs:resetThreadScheduler(true)
end)

local function pdlpRestart(model)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local model_file = "tests/instances/" .. model .. ".mps"
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
    h:setOptionValue("solver", H.kPdlpString)
    h:setOptionValue("kkt_tolerance", kkt_tolerance)
    h:run()
    h:setOptionValue("presolve", H.kHighsOffString)
    h:run()
end

TEST_CASE("pdlp-restart", "[pdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    pdlpRestart("adlittle")
    --  pdlpRestart("shell")
    --  pdlpRestart("25fv47")
end)

TEST_CASE("pdlp-restart-lp", "[pdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    -- LP with examples of, respectively, LB, EQ, BX and UB constraints
    -- to test conversion of the incumbent solution into the cuPDLP-C
    -- problem space
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 4
    lp.col_cost_ = H.vec(1, 3, 5)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(1, 3, 2, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, 3, 10, 5)
    lp.sense_ = ObjSense.kMaximize
    lp.a_matrix_.start_ = H.vec(0, 4, 8, 12)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, 2, 1, 2, 2, 4, 3, 2, 3)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:setOptionValue("solver", H.kPdlpString)
    h:setOptionValue("kkt_tolerance", kkt_tolerance)
    h:run()
    h:setOptionValue("presolve", H.kHighsOffString)
    h:run()
end)

TEST_CASE("pdlp-restart-add-row", "[pdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local SpecialLps = dofile("tests/ported/SpecialLps.lua")
    local special_lps = SpecialLps.new()
    local lp = HighsLp.new()

    local require_model_status, optimal_objective = special_lps:ThreeDLp(lp)

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local info = h:getInfo()
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:setOptionValue("solver", H.kPdlpString)
    h:setOptionValue("presolve", H.kHighsOffString)
    h:setOptionValue("kkt_tolerance", kkt_tolerance)
    local run_status = h:run()
    REQUIRE(math.abs(info.objective_function_value - optimal_objective) <
        double_equal_tolerance)
    local optimal = true
    if optimal then
        REQUIRE(run_status == HighsStatus.kOk)
        REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    else
        REQUIRE(run_status == HighsStatus.kWarning)
        REQUIRE(h:getModelStatus() == HighsModelStatus.kUnknown)
    end

    local solution = copy(h:getSolution())

    local index = H.vec(0, 1, 2)
    local value = H.vec(1, 1, 1)
    h:addRow(-kHighsInf, 2, 3, index, value)

    H.vecPush(solution.row_dual, 0)

    h:setSolution(solution)
    run_status = h:run()
    h:resetThreadScheduler(true)
end)
