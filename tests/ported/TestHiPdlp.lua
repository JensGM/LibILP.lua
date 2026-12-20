-- Ported from check/TestHiPdlp.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local ObjSense = H.ObjSense
local MatrixFormat = H.MatrixFormat
local kHighsInf = H.kHighsInf

local dev_run = false
local kkt_tolerance = 1e-4

-- C++ copies a struct on assignment; Lua does not.
local function copy(value)
    if type(value) ~= "table" then return value end
    local result = {}
    for key, item in pairs(value) do result[key] = copy(item) end
    return setmetatable(result, getmetatable(value))
end

TEST_CASE("hi-pdlp", "[hipdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local model = "afiro"
    local model_file = "tests/instances/" .. model .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(model_file) ~= HighsStatus.kError)
    h:setOptionValue("solver", H.kHiPdlpString)
    h:setOptionValue("kkt_tolerance", kkt_tolerance)
    local run_status = h:run()
    REQUIRE(run_status == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

    local cupdlp_test = true
    if cupdlp_test then
        h:clearSolver()
        h:setOptionValue("solver", H.kPdlpString)
        run_status = h:run()
        REQUIRE(run_status == HighsStatus.kOk)
        REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    end
    h:resetThreadScheduler(true)
end)

TEST_CASE("hi-pdlp-maximize", "[hipdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local model_file = "tests/instances/3459.mps"

    -- Reference: minimize with simplex
    local ref = Highs.new()
    ref:setOptionValue("output_flag", dev_run)
    REQUIRE(ref:readModel(model_file) ~= HighsStatus.kError)
    ref:setOptionValue("solver", H.kSimplexString)
    ref:setOptionValue("presolve", H.kHighsOffString)
    REQUIRE(ref:run() == HighsStatus.kOk)
    local min_objective = ref:getInfo().objective_function_value

    -- Negate all costs and maximize: the optimal objective is -min_objective
    local lp = copy(ref:getLp())
    for iCol = 0, lp.col_cost_.n - 1 do lp.col_cost_[iCol] = -lp.col_cost_[iCol] end
    lp.sense_ = ObjSense.kMaximize

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:setOptionValue("solver", H.kHiPdlpString)
    h:setOptionValue("presolve", H.kHighsOffString)
    h:setOptionValue("kkt_tolerance", kkt_tolerance)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(math.abs(h:getInfo().objective_function_value + min_objective) <
        1e-3 * (1.0 + math.abs(min_objective)))

    -- The objective offset must also be reported on the original (maximize)
    -- scale
    local offset = 5.0
    lp.offset_ = offset
    h:clearSolver()
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(math.abs(h:getInfo().objective_function_value -
        (-min_objective + offset)) <
        1e-3 * (1.0 + math.abs(min_objective)))

    h:resetThreadScheduler(true)
end)

TEST_CASE("hi-pdlp-free-rows", "[hipdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    -- min x0 + 2 x1 + 3 x2
    -- row 0:  x0 + x1       >= 1
    -- row 1:  free (x0 - x2)
    -- row 2:  x1 + x2       >= 2
    -- row 3:  x0 + x1 + x2  =  4
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 4
    lp.col_cost_ = H.vec(1.0, 2.0, 3.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(1.0, -kHighsInf, 2.0, 4.0)
    lp.row_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf, 4.0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 3, 6, 9)
    lp.a_matrix_.index_ = H.vec(0, 1, 3, 0, 2, 3, 1, 2, 3)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, 1, 1, -1, 1, 1)

    local senses = H.vec(ObjSense.kMinimize, ObjSense.kMaximize)
    for iSense = 0, senses.n - 1 do
        local sense = senses[iSense]
        lp.sense_ = sense

        local ref = Highs.new()
        ref:setOptionValue("output_flag", dev_run)
        REQUIRE(ref:passModel(lp) == HighsStatus.kOk)
        ref:setOptionValue("solver", H.kSimplexString)
        ref:setOptionValue("presolve", H.kHighsOffString)
        REQUIRE(ref:run() == HighsStatus.kOk)
        local ref_objective = ref:getInfo().objective_function_value

        local h = Highs.new()
        h:setOptionValue("output_flag", dev_run)
        REQUIRE(h:passModel(lp) == HighsStatus.kOk)
        h:setOptionValue("solver", H.kHiPdlpString)
        h:setOptionValue("presolve", H.kHighsOffString)
        h:setOptionValue("kkt_tolerance", kkt_tolerance)
        REQUIRE(h:run() == HighsStatus.kOk)
        REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
        REQUIRE(math.abs(h:getInfo().objective_function_value - ref_objective) <
            1e-3 * (1.0 + math.abs(ref_objective)))

        local solution = h:getSolution()
        REQUIRE(solution.row_dual.n == 4)
        REQUIRE(solution.row_value.n == 4)
        REQUIRE(solution.row_dual[1] == 0.0) -- free row
        h:resetThreadScheduler(true)
    end
end)

TEST_CASE("hi-pdlp-all-free-rows", "[hipdlp]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    -- min x0 + 2 x1
    -- 0 <= x0 <= 3, 1 <= x1 <= 2
    -- two free rows, so there are no constraints left after they are removed:
    -- the optimum is x = (0, 1), objective 2
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(1.0, 2.0)
    lp.col_lower_ = H.vec(0.0, 1.0)
    lp.col_upper_ = H.vec(3.0, 2.0)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1.0, 1.0, 1.0, -1.0)

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:setOptionValue("solver", H.kHiPdlpString)
    h:setOptionValue("presolve", H.kHighsOffString)
    h:setOptionValue("kkt_tolerance", kkt_tolerance)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(math.abs(h:getInfo().objective_function_value - 2.0) < 1e-3)

    local solution = h:getSolution()
    REQUIRE(solution.row_dual.n == 2)
    REQUIRE(solution.row_dual[0] == 0.0)
    REQUIRE(solution.row_dual[1] == 0.0)

    h:resetThreadScheduler(true)
end)
