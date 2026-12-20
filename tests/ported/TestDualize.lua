-- Ported from check/TestDualize.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local MatrixFormat = H.MatrixFormat

local inf = H.kHighsInf -- const double inf = kHighsInf;
local dev_run = false
local double_equal_tolerance = 1e-5

-- The original declares its helper functions ahead of the case and defines
-- them after; here they are defined first, in the original's order.

local function dualizeTest(highs)
    local info = highs:getInfo()
    highs:setOptionValue("presolve", "off")
    highs:setOptionValue("simplex_dualize_strategy", H.kHighsOptionOff)
    highs:setBasis()
    highs:run()
    local primal_objective = info.objective_function_value
    highs:setOptionValue("simplex_dualize_strategy", H.kHighsOptionOn)
    highs:setBasis()
    highs:run()
    local dual_objective = info.objective_function_value
    local dl = math.abs(primal_objective - dual_objective)
    REQUIRE(dl < double_equal_tolerance)
end

local function distillationLp()
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(8, 10)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(7, 12, 6)
    lp.row_upper_ = H.vec(inf, inf, inf)
    lp.a_matrix_.start_ = H.vec(0, 3, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(2, 3, 2, 2, 4, 1)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    return lp
end

local function detailedOutput(highs)
    if not dev_run then return end
    highs:setOptionValue("output_flag", true)
    highs:setOptionValue("log_dev_level", 1)
    highs:setOptionValue("highs_debug_level", 2)
end

local function simpleTest(highs)
    local model = H.HighsModel.new()
    local lp = model.lp_
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(2, 1)
    lp.col_lower_ = H.vec(1, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(2)
    lp.row_upper_ = H.vec(inf)
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1, 1)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    highs:passModel(model)
    dualizeTest(highs)
    highs:clear()
end

local function distillationTest(highs)
    local model = H.HighsModel.new()
    model.lp_ = distillationLp()
    highs:passModel(model)
    dualizeTest(highs)

    local x0_lower = 3
    highs:changeColBounds(0, x0_lower, inf)
    dualizeTest(highs)

    local x1_upper = 0.5
    highs:changeColBounds(1, -inf, x1_upper)
    dualizeTest(highs)

    highs:clear()
end

local function freeColumnTest(highs)
    local model = H.HighsModel.new()
    -- `HighsLp& lp = model.lp_; lp = distillationLp();` assigns to model.lp_
    -- through the reference
    model.lp_ = distillationLp()
    local lp = model.lp_
    lp.col_lower_[1] = -inf
    highs:passModel(model)
    dualizeTest(highs)
    highs:clear()
end

local function fixedColumnTest(highs)
    local model = H.HighsModel.new()
    -- `HighsLp& lp = model.lp_; lp = distillationLp();` assigns to model.lp_
    -- through the reference
    model.lp_ = distillationLp()
    local lp = model.lp_
    local x0_fixed = 1
    lp.col_lower_[0] = x0_fixed
    lp.col_upper_[0] = x0_fixed
    highs:passModel(model)
    dualizeTest(highs)
    highs:clear()
end

local function colUpperBoundTest(highs)
    local model = H.HighsModel.new()
    -- `HighsLp& lp = model.lp_; lp = distillationLp();` assigns to model.lp_
    -- through the reference
    model.lp_ = distillationLp()
    local lp = model.lp_
    local col1_upper = 1
    lp.col_upper_[1] = col1_upper
    -- Needs reduced lower bound for feasiblilty
    --  double col2_lower = 5.7; lp.col_lower_[2] = col2_lower;
    highs:passModel(model)
    dualizeTest(highs)
end

local function rowUpperBoundTest(highs)
    local model = H.HighsModel.new()
    -- `HighsLp& lp = model.lp_; lp = distillationLp();` assigns to model.lp_
    -- through the reference
    model.lp_ = distillationLp()
    local lp = model.lp_
    local row0_upper = 7.1
    lp.row_upper_[0] = row0_upper
    -- Needs reduced lower bound for feasiblilty
    local row2_lower = 5.7
    lp.row_lower_[2] = row2_lower
    highs:passModel(model)
    dualizeTest(highs)
end

local function instanceTest(highs, model_name)
    local model_file = "tests/instances/" .. model_name .. ".mps"
    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    dualizeTest(highs)
end

TEST_CASE("Dualize", "[highs_test_dualize]", function()
    if not H.Highs then SKIP("pending: the Highs class with simplex dualization (package 9)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    -- simpleTest(highs)
    -- distillationTest(highs)
    -- freeColumnTest(highs)
    -- fixedColumnTest(highs)
    --  colUpperBoundTest(highs)
    --  rowUpperBoundTest(highs)
    --  instanceTest(highs, "avgas")
    --  instanceTest(highs, "afiro")
    --  instanceTest(highs, "adlittle")
    instanceTest(highs, "25fv47")
    Highs.resetThreadScheduler(true)
end)
