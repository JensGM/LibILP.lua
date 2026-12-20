-- Ported from check/TestIpm.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local ObjSense = H.ObjSense
local MatrixFormat = H.MatrixFormat
local kHighsInf = H.kHighsInf

-- I use dev_run to switch on/off printing and logging used for
-- development of the unit test
local dev_run = false
local inf = kHighsInf

-- C++ copies a struct on assignment; Lua does not.
local function copy(value)
    if type(value) ~= "table" then return value end
    local result = {}
    for key, item in pairs(value) do result[key] = copy(item) end
    return setmetatable(result, getmetatable(value))
end

TEST_CASE("test-analytic-centre", "[highs_ipm]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    --  local model = "greenbea.mps"
    --  local model = "adlittle.mps"
    local model = "afiro.mps"
    local filename = "tests/instances/" .. model
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(filename)
    local lp = copy(highs:getLp())
    H.vecAssign(lp.col_cost_, lp.num_col_, 0)
    highs:passModel(lp)
    highs:setOptionValue("run_centring", true)
    highs:setOptionValue("ipm_optimality_tolerance", 1e-2)
    local run_status = highs:run()
    REQUIRE(run_status == HighsStatus.kOk)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("test-analytic-centre-infeasible", "[highs_ipm]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    H.vecAssign(lp.col_cost_, lp.num_col_, 0)
    H.vecAssign(lp.col_lower_, lp.num_col_, 0)
    H.vecAssign(lp.col_upper_, lp.num_col_, inf)
    lp.row_lower_ = H.vec(-inf)
    lp.row_upper_ = H.vec(-1)
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1, 1)
    highs:passModel(lp)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setOptionValue("run_centring", true)
    highs:setOptionValue("ipm_optimality_tolerance", 1e-2)
    local run_status = highs:run()
    REQUIRE(run_status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("test-analytic-centre-box", "[highs_ipm]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local dim = 4
    local lp = HighsLp.new()
    lp.num_col_ = dim
    H.vecAssign(lp.col_cost_, dim, 0)
    H.vecAssign(lp.col_lower_, dim, -1)
    H.vecAssign(lp.col_upper_, dim, 1)
    highs:passModel(lp)

    local index = H.vec(0, 1)
    local value = H.vec(1, 1)

    local root2 = math.sqrt(2.0)
    highs:addRow(-root2, root2, 2, index, value)
    value[1] = -1
    highs:addRow(-root2, root2, 2, index, value)
    highs:setOptionValue("run_centring", true)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setOptionValue("ipm_optimality_tolerance", 1e-2)
    highs:run()
    local solution = highs:getSolution()
    local solution_norm = 0
    for ix = 0, dim - 1 do
        solution_norm = solution_norm + math.abs(solution.col_value[ix])
    end
    REQUIRE(solution_norm < 1e-6)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("test-1966", "[highs_ipm]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    -- This is the primal-dual infeasible instance
    -- ("PrimalAndDualInfeasible") from OR-Tools that exposed the need
    -- for primal_solution_status and dual_solution_status not to be set
    -- to kSolutionStatusFeasible when there are no primal/dual
    -- infeasiblities, but meaningful primal/dual residual errors
    --
    -- Takehome: make sure HiGHS unit tests include what failed in unit
    -- tests elsewhere!
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local info = highs:getInfo()
    local lp = HighsLp.new()
    lp.sense_ = ObjSense.kMaximize
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(2, -1)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(-kHighsInf, 2)
    lp.row_upper_ = H.vec(1, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, -1, 1, -1)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    highs:passModel(lp)
    highs:setOptionValue("presolve", H.kHighsOffString)
    local require_model_status = HighsModelStatus.kNotset
    local to_k = 2
    -- (the original leaves to_k at 2 with HIPO defined, too)
    for k = 0, to_k - 1 do
        if k == 0 then
            highs:setOptionValue("solver", H.kPdlpString)
            require_model_status = HighsModelStatus.kUnboundedOrInfeasible
        elseif k == 1 then
            highs:setOptionValue("solver", H.kIpxString)
            require_model_status = HighsModelStatus.kInfeasible
        else
            highs:setOptionValue("solver", H.kHipoString)
            require_model_status = HighsModelStatus.kInfeasible
        end
        highs:run()
        REQUIRE(info.primal_solution_status ~= H.kSolutionStatusFeasible)
        REQUIRE(info.dual_solution_status ~= H.kSolutionStatusFeasible)
        REQUIRE(highs:getModelStatus() == require_model_status)
        highs:clearSolver()
    end
    highs:resetThreadScheduler(true)
end)

TEST_CASE("test-2087", "[highs_ipm]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    -- Make sure that presolve is performed when re-solving using IPM,
    -- since optimal basis cannot be used, and ensure that the offset is
    -- used in IPX
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    -- Use shell since it yields an offset after presolve
    local model = "shell.mps"
    local filename = "tests/instances/" .. model
    h:readModel(filename)

    h:setOptionValue("solver", H.kIpmString)
    h:run()
    local first_ipm_iteration_count = h:getInfo().ipm_iteration_count

    h:run()
    REQUIRE(first_ipm_iteration_count == h:getInfo().ipm_iteration_count)

    h:resetThreadScheduler(true)
end)

TEST_CASE("test-2527", "[highs_ipm]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    local filename = "tests/instances/primal1.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(filename) == HighsStatus.kOk)
    local lp = copy(h:getLp())
    H.vecAssign(lp.col_cost_, lp.num_col_, 0)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:setOptionValue("solver", H.kIpmString)
    h:setOptionValue("presolve", H.kHighsOffString)
    REQUIRE(h:run() == HighsStatus.kOk)

    h:resetThreadScheduler(true)
end)

TEST_CASE("test-3397", "[highs_ipm]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    -- min x + y s.t. y - x >= 3; x, y free is unbounded
    do
        local lp = HighsLp.new()
        lp.num_col_ = 2
        lp.num_row_ = 1
        lp.col_cost_ = H.vec(1, 1)
        lp.col_lower_ = H.vec(-inf, -inf)
        lp.col_upper_ = H.vec(inf, inf)
        lp.row_lower_ = H.vec(3)
        lp.row_upper_ = H.vec(inf)
        lp.a_matrix_.start_ = H.vec(0, 1, 2)
        lp.a_matrix_.index_ = H.vec(0, 0)
        lp.a_matrix_.value_ = H.vec(-1, 1)
        local h = Highs.new()
        h:setOptionValue("output_flag", dev_run)
        h:setOptionValue("solver", H.kIpxString)
        h:setOptionValue("presolve", H.kHighsOffString)
        h:setOptionValue("time_limit", 10)
        REQUIRE(h:passModel(lp) == HighsStatus.kOk)
        h:run()
        REQUIRE(h:getModelStatus() == HighsModelStatus.kUnbounded)

        h:resetThreadScheduler(true)
    end

    -- LP with optimal objective -185.875
    do
        local lp = HighsLp.new()
        lp.num_col_ = 6
        lp.num_row_ = 8
        lp.col_cost_ = H.vec(-5, 0, 8, 0, -4, -7)
        lp.col_lower_ = H.vec(3, -inf, -5, -inf, -5, -5)
        lp.col_upper_ = H.vec(inf, inf, -1, inf, -4, inf)
        lp.row_lower_ = H.vec(4, 11, -16.875, -inf, -inf, -34, 1.5, -inf)
        lp.row_upper_ = H.vec(inf, 11, -16.875, 16, 0, -33.5, 1.5, -2)
        lp.a_matrix_.start_ = H.vec(0, 3, 6, 6, 10, 12, 14)
        lp.a_matrix_.index_ = H.vec(0, 3, 5, 1, 3, 6, 2, 4, 5, 7, 5, 6, 2, 4)
        lp.a_matrix_.value_ = H.vec(5, -1, 1, 2, 5, 1, -1, 5, 7, 1, 4, 1, 5, -1)
        local h = Highs.new()
        h:setOptionValue("output_flag", dev_run)
        h:setOptionValue("solver", H.kIpxString)
        h:setOptionValue("presolve", H.kHighsOffString)
        h:setOptionValue("time_limit", 10)
        REQUIRE(h:passModel(lp) == HighsStatus.kOk)
        h:clearSolver()
        h:run()
        REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
        REQUIRE(math.abs(h:getInfo().objective_function_value + 185.875) < 1e-6)

        h:resetThreadScheduler(true)
    end
end)

TEST_CASE("test-3512", "[highs_ipm]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    -- (the original returns at once under the thread sanitizer)
    local models = H.vec("3512-feasible", "3512-solve-error", "3512-dual-cancellation")
    local objectives = H.vec(-24, -499999991, -33)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("solver", H.kIpxString)
    local num_models = models.n
    for iModel = 0, num_models - 1 do
        local filename = "tests/instances/" .. models[iModel] .. ".lp"
        REQUIRE(h:readModel(filename) == HighsStatus.kOk)
        REQUIRE(h:run() == HighsStatus.kOk)
        REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
        local objective = h:getObjectiveValue()
        local objective_error = math.abs(objective - objectives[iModel]) / (1 + math.abs(objective))
        REQUIRE(objective_error < 1e-8)
    end

    h:resetThreadScheduler(true)
end)
