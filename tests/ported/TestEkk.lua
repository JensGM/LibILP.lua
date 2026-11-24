-- Ported from check/TestEkk.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local SpecialLps = dofile("tests/ported/SpecialLps.lua")
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local kHighsInf = H.kHighsInf

local dev_run = false

local function ekk_solve(highs, presolve, require_model_status, require_optimal_objective)
    if require_optimal_objective == nil then require_optimal_objective = 0 end
    local special_lps = SpecialLps.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local info = highs:getInfo()

    REQUIRE(highs:setOptionValue("simplex_strategy", H.kSimplexStrategyDual) ==
        HighsStatus.kOk)

    REQUIRE(highs:setOptionValue("presolve", presolve) == HighsStatus.kOk)

    REQUIRE(highs:setBasis() == HighsStatus.kOk)

    REQUIRE(highs:run() == HighsStatus.kOk)

    REQUIRE(highs:getModelStatus() == require_model_status)

    if require_model_status == HighsModelStatus.kOptimal then
        REQUIRE(special_lps:objectiveOk(info.objective_function_value,
            require_optimal_objective, dev_run))
    end

    REQUIRE(highs:resetOptions() == HighsStatus.kOk)
    highs:setOptionValue("output_flag", dev_run)

    Highs.resetThreadScheduler(true)
end

local function ekk_distillation(highs)
    local special_lps = SpecialLps.new()
    special_lps:reportLpName("distillation", dev_run)
    local lp = H.HighsLp.new()
    local require_model_status
    local optimal_objective
    require_model_status, optimal_objective = special_lps:distillationLp(lp)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    ekk_solve(highs, "on", require_model_status, optimal_objective)
end

local function ekk_blending(highs)
    local special_lps = SpecialLps.new()
    special_lps:reportLpName("blending", dev_run)
    local lp = H.HighsLp.new()
    local require_model_status
    local optimal_objective
    require_model_status, optimal_objective = special_lps:blendingLp(lp)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    ekk_solve(highs, "on", require_model_status, optimal_objective)
end

-- Not called in the original either (its call in "Ekk" is commented out)
local function ekk_scipLpi3(highs)
    local special_lps = SpecialLps.new()
    special_lps:reportLpName("scipLpi3", dev_run)
    local lp = H.HighsLp.new()
    local require_model_status
    require_model_status = special_lps:scipLpi3Lp(lp)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    ekk_solve(highs, "off", require_model_status)
end

TEST_CASE("Ekk", "[highs_test_ekk]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local lp = H.HighsLp.new()
    local from_file = true
    if from_file then
        local model_file = "tests/instances/25fv47.mps"
        -- "tests/instances/adlittle.mps"
        REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)

        REQUIRE(highs:setOptionValue("simplex_strategy", H.kSimplexStrategyDual) ==
            HighsStatus.kOk)
        if dev_run then
            highs:setOptionValue("log_dev_level", H.kHighsLogDevLevelDetailed)
        end
        REQUIRE(highs:run() == HighsStatus.kOk)
    else
        --    ekk_distillation(highs)
        ekk_blending(highs)
        --    ekk_scipLpi3(highs)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("EkkPrimal-all", "[highs_test_ekk]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    ekk_distillation(highs)
    ekk_blending(highs)
end)

TEST_CASE("Ekk-excessive-primal-value", "[highs_test_ekk]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local log = ""
    local highs = Highs.new()
    REQUIRE(highs:setOptionValue("log_to_console", dev_run) == HighsStatus.kOk)
    REQUIRE(highs:setOptionValue("log_dev_level", H.kHighsLogDevLevelInfo) ==
        HighsStatus.kOk)
    REQUIRE(highs:setOptionValue("presolve", "off") == HighsStatus.kOk)
    REQUIRE(highs:setCallback(
        function(callback_type, message, data_out, data_in, user_callback_data)
            if callback_type == H.kCallbackLogging then log = log .. message end
        end) == HighsStatus.kOk)
    REQUIRE(highs:startCallback(H.kCallbackLogging) == HighsStatus.kOk)

    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(0, 0)
    lp.col_lower_ = H.vec(-kHighsInf, -kHighsInf)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(0, 0, -1e16)
    lp.a_matrix_.start_ = H.vec(0, 2, 5)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(1e-6, -1e6, -2, -1, 1)
    lp.a_matrix_.format_ = H.MatrixFormat.kColwise
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kError)
    REQUIRE(log:find("Excessive primal value", 1, true) ~= nil)

    Highs.resetThreadScheduler(true)
end)
