-- Ported from check/TestMipSolver.cpp, HiGHS 1.16.0. MIT licence.
--
-- Notes on the translation:
--   * `solve` has three overloads in the original; here it is one function
--     that tells them apart by the types of its arguments (see there).
--   * A std::pair is a table { first = , second = } (as in src/util/HighsHash.lua).
--   * An in-out scalar (`HighsInt& numReductions` of
--     HighsImplications::runProbing) is passed in and its new value returned
--     after the declared return value.
--   * Catch::getResultCapture().getCurrentTestName() is the name of the case,
--     written out, under tests/tmp/.
local H = dofile("tests/load.lua")()
-- package 7 is not in LibILP.toc yet: its files are loaded by name
dofile("tests/load.lua")("mip/HighsDomainChange", "mip/HighsDynamicRowMatrix", "mip/HighsCutPool",
    "mip/HighsConflictPool", "mip/HighsObjectiveFunction", "mip/HighsDomain")

local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsPresolveStatus = H.HighsPresolveStatus
local HighsVarType = H.HighsVarType
local HighsBoundType = H.HighsBoundType
local ObjSense = H.ObjSense
local MatrixFormat = H.MatrixFormat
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

local inf = kHighsInf -- const double inf = kHighsInf; (SpecialLps.h)
local dev_run = false
local double_equal_tolerance = 1e-5

-- (the helpers below are declared before the cases and defined after
-- "IP-with-fract-bounds-no-presolve" in the original)

local function objectiveOk(optimal_objective, require_optimal_objective, dev_run)
    local error = math.abs(optimal_objective - require_optimal_objective) /
        math.max(1.0, math.abs(require_optimal_objective))
    local error_ok = error < 1e-10
    return error_ok
end

local function solutionOk(optimal_solution, require_optimal_solution, feasibility_tolerance)
    if optimal_solution.n ~= require_optimal_solution.n then return false end
    local num_col = optimal_solution.n
    for iCol = 0, num_col - 1 do
        if math.abs(require_optimal_solution[iCol] - optimal_solution[iCol]) >
            feasibility_tolerance then
            return false
        end
    end
    return true
end

-- Three overloads in the original, told apart here by the types of the arguments:
--
--   solve(highs, require_model_status, presolve)
--   solve(highs, presolve, require_model_status [, require_optimal_objective = 0 [, require_iteration_count = -1]])
--   solve(highs, presolve, require_model_status, require_optimal_solution)
--
-- (presolve is a string, require_model_status a number, require_optimal_solution a vector)
local function solve(highs, a, b, c, d)
    if type(a) ~= "string" then
        -- void solve(Highs& highs, const HighsModelStatus require_model_status, std::string presolve)
        local require_model_status, presolve = a, b
        REQUIRE(highs:setOptionValue(H.kPresolveString, presolve) == HighsStatus.kOk)

        -- start from scratch, so that a solution of a previous solve isn't used as a
        -- start solution, and the solver data remain available after the solve
        REQUIRE(highs:clearSolver() == HighsStatus.kOk)

        REQUIRE(highs:run() == (require_model_status == HighsModelStatus.kSolveError
            and HighsStatus.kError
            or HighsStatus.kOk))

        REQUIRE(highs:getModelStatus() == require_model_status)

        REQUIRE(highs:resetOptions() == HighsStatus.kOk)

        Highs.resetThreadScheduler(true)
        return
    end
    local presolve, require_model_status = a, b
    if type(c) == "table" then
        -- void solve(Highs& highs, std::string presolve, const HighsModelStatus require_model_status,
        --            const std::vector<double> require_optimal_solution)
        local require_optimal_solution = c
        -- get the tolerance before solve() resets the options
        local mip_feasibility_tolerance =
            highs:getOptions().mip_feasibility_tolerance
        solve(highs, require_model_status, presolve)
        if require_model_status == HighsModelStatus.kOptimal then
            REQUIRE(solutionOk(highs:getSolution().col_value, require_optimal_solution,
                mip_feasibility_tolerance))
        end
        return
    end
    -- void solve(Highs& highs, std::string presolve, const HighsModelStatus require_model_status,
    --            const double require_optimal_objective = 0, const double require_iteration_count = -1)
    local require_optimal_objective = c
    if require_optimal_objective == nil then require_optimal_objective = 0 end
    local require_iteration_count = d
    if require_iteration_count == nil then require_iteration_count = -1 end
    solve(highs, require_model_status, presolve)
    if require_model_status == HighsModelStatus.kOptimal then
        REQUIRE(objectiveOk(highs:getInfo().objective_function_value,
            require_optimal_objective, dev_run))
    end
end

local function distillationMIP(highs)
    local SpecialLps = dofile("tests/ported/SpecialLps.lua")
    local special_lps = SpecialLps.new()
    local lp = HighsLp.new()
    local require_model_status
    local optimal_objective
    require_model_status, optimal_objective = special_lps:distillationMip(lp)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    -- Presolve doesn't reduce the LP
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end

local function rowlessMIP(highs)
    local lp = HighsLp.new()
    local require_model_status
    local optimal_objective
    lp.num_col_ = 2
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(1, -1)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(1, 1)
    lp.a_matrix_.start_ = H.vec(0, 0, 0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.sense_ = ObjSense.kMinimize
    lp.offset_ = 0
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    require_model_status = HighsModelStatus.kOptimal
    optimal_objective = -1.0
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    -- Presolve reduces the LP to empty
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
    solve(highs, H.kHighsOffString, require_model_status, optimal_objective)
end

local function rowlessMIP1(highs)
    local lp = HighsLp.new()
    local require_model_status
    local optimal_objective
    lp.num_col_ = 2
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(1, -1)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(1, 1)
    lp.a_matrix_.start_ = H.vec(0, 0, 0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.sense_ = ObjSense.kMinimize
    lp.offset_ = 0
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    require_model_status = HighsModelStatus.kOptimal
    optimal_objective = -1.0
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    -- Presolve reduces the LP to empty
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
    -- solve(highs, H.kHighsOffString, require_model_status, optimal_objective)
end

local function rowlessMIP2(highs)
    local lp = HighsLp.new()
    local require_model_status
    local optimal_objective
    lp.num_col_ = 2
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(1, -1)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(1, 1)
    lp.a_matrix_.start_ = H.vec(0, 0, 0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.sense_ = ObjSense.kMinimize
    lp.offset_ = 0
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    require_model_status = HighsModelStatus.kOptimal
    optimal_objective = -1.0
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    -- Presolve reduces the LP to empty
    -- solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
    solve(highs, H.kHighsOffString, require_model_status, optimal_objective)
end

TEST_CASE("MIP-distillation", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    distillationMIP(highs)

    Highs.resetThreadScheduler(true)
end)

-- Fails but the cases work separately in
-- MIP-rowless-1 and
-- MIP-rowless-2 below
-- TEST_CASE("MIP-rowless", "[highs_test_mip_solver]", function()
--     local highs = Highs.new()
--     if not dev_run then highs:setOptionValue("output_flag", false) end
--     rowlessMIP(highs)
-- end)

TEST_CASE("MIP-rowless-1", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    rowlessMIP1(highs)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-rowless-2", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    rowlessMIP2(highs)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-solution-limit", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename
    filename = "tests/instances/rgn.mps"

    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:readModel(filename)

    highs:setOptionValue("presolve", H.kHighsOffString)
    if dev_run then highs:setOptionValue("log_dev_level", 1) end

    -- Test for kSolutionLimit with mip_max_nodes
    highs:setOptionValue("mip_max_nodes", 0)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kSolutionLimit)
    highs:setOptionValue("mip_max_nodes", H.kHighsIInf)
    highs:clearSolver()

    -- Test for kSolutionLimit with mip_max_leaves
    highs:setOptionValue("mip_max_leaves", 0)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kSolutionLimit)
    highs:setOptionValue("mip_max_leaves", H.kHighsIInf)
    highs:clearSolver()

    -- Test for kSolutionLimit with mip_max_improving_sols
    highs:setOptionValue("mip_max_improving_sols", 1)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kSolutionLimit)
    highs:setOptionValue("mip_max_improving_sols", H.kHighsIInf)
    highs:clearSolver()

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-integrality", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename
    filename = "tests/instances/avgas.mps"

    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:readModel(filename)
    highs:run()
    highs:readModel(filename)
    local lp = highs:getLp()
    local info = highs:getInfo()
    local integrality = H.vec()
    H.vecResize(integrality, lp.num_col_, HighsVarType.kContinuous)
    local from_col0 = 0
    local to_col0 = 2
    local from_col1 = 5
    local to_col1 = 7
    local num_set_entries = 6
    local set = H.vec()
    H.vecPush(set, 0)
    H.vecPush(set, 7)
    H.vecPush(set, 1)
    H.vecPush(set, 5)
    H.vecPush(set, 2)
    H.vecPush(set, 6)
    local mask = H.vec()
    H.vecAssign(mask, lp.num_col_, 0)
    for ix = 0, num_set_entries - 1 do
        local iCol = set[ix]
        mask[iCol] = 1
        integrality[ix] = HighsVarType.kInteger
    end
    REQUIRE(highs:changeColsIntegrality(from_col0, to_col0, integrality) ==
        HighsStatus.kOk)
    REQUIRE(highs:changeColsIntegrality(from_col1, to_col1, integrality) ==
        HighsStatus.kOk)
    if dev_run then
        highs:setOptionValue("log_dev_level", 3)
    else
        highs:setOptionValue("output_flag", false)
    end
    if dev_run then highs:writeModel("") end
    highs:run()
    if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end
    local optimal_objective = info.objective_function_value

    -- mip_node_count is always int64_t, so the following should be an
    -- error depending on whether HIGHSINT64 is set
    --
    -- Not translated, as it cannot exist in Lua: the original asks for
    -- "mip_node_count" into a HighsInt (an error unless HIGHSINT64 is set)
    -- and for "mip_gap" into an int64_t (an error). The Lua getter is not
    -- given a variable to fill: it returns the value in its own type
    -- (PORTING.md), so there is no type to get wrong.
    --
    --   HighsInt mip_node_count_int;
    --   HighsStatus required_return_status = HighsStatus::kError;
    --   #ifdef HIGHSINT64
    --   required_return_status = HighsStatus::kOk;
    --   #endif
    --   REQUIRE(highs.getInfoValue("mip_node_count", mip_node_count_int) ==
    --           required_return_status);
    --   int64_t mip_node_count;
    --   REQUIRE(highs.getInfoValue("mip_gap", mip_node_count) == HighsStatus::kError);
    local return_status, mip_node_count = highs:getInfoValue("mip_node_count")
    REQUIRE(return_status ==
        HighsStatus.kOk)
    REQUIRE(mip_node_count == 1)

    highs:clearModel()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:readModel(filename)
    REQUIRE(highs:changeColsIntegrality(num_set_entries, set,
        integrality) == HighsStatus.kOk)
    if dev_run then highs:writeModel("") end
    highs:run()
    if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end
    REQUIRE(info.objective_function_value == optimal_objective)

    H.vecAssign(integrality, lp.num_col_, HighsVarType.kContinuous)
    for ix = 0, num_set_entries - 1 do
        local iCol = set[ix]
        integrality[iCol] = HighsVarType.kInteger
    end

    highs:clearModel()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:readModel(filename)
    REQUIRE(highs:changeColsIntegrality(mask, integrality) ==
        HighsStatus.kOk)
    if dev_run then highs:writeModel("") end
    highs:run()
    if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end
    if dev_run then highs:writeSolution("", H.kSolutionStyleRaw) end
    REQUIRE(info.objective_function_value == optimal_objective)

    REQUIRE(info.mip_node_count == 1)
    REQUIRE(math.abs(info.mip_dual_bound + 6) < double_equal_tolerance)
    REQUIRE(math.abs(info.mip_gap) < 1e-12)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-clear-integrality", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local SpecialLps = dofile("tests/ported/SpecialLps.lua")
    local special_lps = SpecialLps.new()
    local lp = HighsLp.new()
    local require_model_status
    local optimal_objective
    require_model_status, optimal_objective = special_lps:distillationMip(lp)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)
    REQUIRE(highs:getLp().integrality_.n > 0)
    highs:clearIntegrality()
    REQUIRE(highs:getLp().integrality_.n == 0)
end)

TEST_CASE("MIP-nmck", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-3, -2, -1)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(inf, inf, 1)
    lp.row_lower_ = H.vec(-inf, 12)
    lp.row_upper_ = H.vec(7, 12)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 4, 1, 2, 1, 1)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kContinuous,
        HighsVarType.kInteger)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    highs:setOptionValue("highs_debug_level", H.kHighsDebugLevelCheap)
    if dev_run then highs:setOptionValue("log_dev_level", 2) end
    local return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)
    if dev_run then highs:writeInfo("") end
    local info = highs:getInfo()
    REQUIRE(info.num_primal_infeasibilities == 0)
    REQUIRE(info.max_primal_infeasibility == 0)
    REQUIRE(info.sum_primal_infeasibilities == 0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-maximize", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local SpecialLps = dofile("tests/ported/SpecialLps.lua")
    local special_lps = SpecialLps.new()
    local lp = HighsLp.new()
    local require_model_status
    local optimal_objective
    require_model_status, optimal_objective = special_lps:distillationMip(lp)
    -- Add an offset to make sure this is handled correctly
    local offset = -20
    lp.offset_ = offset
    optimal_objective = optimal_objective + offset
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local info = highs:getInfo()
    local options = highs:getOptions()
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(math.abs(info.objective_function_value - optimal_objective) <
        double_equal_tolerance)
    REQUIRE(math.abs(info.objective_function_value - info.mip_dual_bound) <=
        options.mip_abs_gap)
    REQUIRE(math.abs(info.mip_gap) <= options.mip_rel_gap)

    -- Turn the problem into a maximization
    for iCol = 0, lp.num_col_ - 1 do lp.col_cost_[iCol] = lp.col_cost_[iCol] * -1 end
    lp.offset_ = lp.offset_ * -1
    optimal_objective = optimal_objective * -1
    lp.sense_ = ObjSense.kMaximize
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(math.abs(info.objective_function_value - optimal_objective) <
        double_equal_tolerance)
    REQUIRE(math.abs(info.objective_function_value - info.mip_dual_bound) <=
        options.mip_abs_gap)
    REQUIRE(math.abs(info.mip_gap) <= options.mip_rel_gap)

    highs:setOptionValue("solve_relaxation", true)
    optimal_objective = -11.2
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(math.abs(info.objective_function_value - optimal_objective) <
        double_equal_tolerance)
    highs:setOptionValue("solve_relaxation", false)

    -- Now test with a larger problem
    local use_avgas = true
    local model = use_avgas and "avgas" or "dcmulti"
    local filename =
        "tests/instances/" .. model .. ".mps"
    highs:readModel(filename)
    optimal_objective = use_avgas and -6.0 or 188182
    offset = 0 -- 5;
    optimal_objective = optimal_objective + offset
    lp = copy(highs:getLp())
    lp.offset_ = offset
    -- Turn the model into a maximization MIP
    for iCol = 0, lp.num_col_ - 1 do
        lp.col_cost_[iCol] = lp.col_cost_[iCol] * -1
        if use_avgas then H.vecPush(lp.integrality_, HighsVarType.kInteger) end
    end
    lp.offset_ = lp.offset_ * -1
    optimal_objective = optimal_objective * -1
    lp.sense_ = ObjSense.kMaximize
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setOptionValue("mip_rel_gap", 0.0)

    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(math.abs(info.objective_function_value - optimal_objective) <
        double_equal_tolerance)
    REQUIRE(math.abs(info.objective_function_value - info.mip_dual_bound) <=
        options.mip_abs_gap)
    REQUIRE(math.abs(info.mip_gap) <= options.mip_rel_gap)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-unbounded", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local lp = HighsLp.new()
    local return_status
    local model_status
    -- One-variable unbounded MIP from SciPy HiGHS MIP wrapper #28
    lp.num_col_ = 1
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(-1)
    lp.col_lower_ = H.vec(0)
    lp.col_upper_ = H.vec(inf)
    lp.integrality_ = H.vec(HighsVarType.kInteger)

    local use_presolve = false
    local require_model_status
    for k = 0, 1 do
        if use_presolve then
            -- With use_presolve = true, MIP solver returns
            -- HighsModelStatus::kUnboundedOrInfeasible from presolve
            highs:setOptionValue("presolve", H.kHighsOnString)
            require_model_status = HighsModelStatus.kUnboundedOrInfeasible
        else
            -- With use_presolve = false, MIP solver returns
            -- HighsModelStatus::kUnbounded, because the all-zeros trivial
            -- heuristic finds a feasible point
            --
            -- Feasibility jump appears to find one before the all-zeros
            -- trivial heuristic
            highs:setOptionValue("presolve", H.kHighsOffString)
            require_model_status = HighsModelStatus.kUnbounded
        end
        return_status = highs:passModel(lp)
        REQUIRE(return_status == HighsStatus.kOk)

        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        model_status = highs:getModelStatus()
        REQUIRE(model_status == require_model_status)

        -- Second time through loop is with presolve
        use_presolve = true
    end
    -- Two-variable problem that is also primal unbounded as an LP, but
    -- primal infeasible as a MIP.
    --
    -- min -x subject to x+2y>=1, x>=0; 1/4 <= y <= 3/4; y\in{0,1}
    --
    -- First the LP - unbounded
    lp:clear()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-1, 0)
    lp.col_lower_ = H.vec(0, 0.25)
    lp.col_upper_ = H.vec(inf, 0.75)
    lp.row_lower_ = H.vec(1)
    lp.row_upper_ = H.vec(inf)
    lp.a_matrix_.start_ = H.vec(0, 2)
    lp.a_matrix_.index_ = H.vec(0, 1)
    lp.a_matrix_.value_ = H.vec(1, 2)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise

    use_presolve = false
    for k = 0, 1 do
        if use_presolve then
            -- With use_presolve = true, LP solver returns
            -- HighsModelStatus::kUnbounded because it solves the LP after
            -- presolve has returned
            highs:setOptionValue("presolve", H.kHighsOnString)
            require_model_status = HighsModelStatus.kUnbounded
        else
            -- With use_presolve = false, LP solver returns
            -- HighsModelStatus::kUnbounded
            highs:setOptionValue("presolve", H.kHighsOffString)
            require_model_status = HighsModelStatus.kUnbounded
        end

        return_status = highs:passModel(lp)
        REQUIRE(return_status == HighsStatus.kOk)

        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        model_status = highs:getModelStatus()
        REQUIRE(model_status == require_model_status)

        -- Second time through loop is with presolve
        use_presolve = true
    end

    -- Now as a MIP - infeasible
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kInteger)
    -- With(out) presolve, Highs::processedBoundsFindsInfeasibility()
    -- performs inward integer rounding of [0.25, 0.75] to [1, 0] so
    -- identifes infeasiblility. Hence MIP solver returns
    -- HighsModelStatus::kInfeasible

    return_status = highs:passModel(lp)
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kInfeasible)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-od", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local lp = HighsLp.new()
    lp.num_col_ = 1
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(-2)
    lp.col_lower_ = H.vec(-inf)
    lp.col_upper_ = H.vec(1.5)
    lp.integrality_ = H.vec(HighsVarType.kInteger)
    local required_objective_value = -2
    local required_x0_value = 1

    local info = highs:getInfo()
    local solution = highs:getSolution()

    local return_status = highs:passModel(lp)
    REQUIRE(return_status == HighsStatus.kOk)

    if dev_run then
        highs:writeModel("")
    end

    return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)

    local style = H.kSolutionStylePretty
    if dev_run then
        highs:writeSolution("", style)
    end

    local model_status = highs:getModelStatus()

    REQUIRE(model_status == HighsModelStatus.kOptimal)
    REQUIRE(math.abs(info.objective_function_value - required_objective_value) <
        double_equal_tolerance)
    REQUIRE(math.abs(solution.col_value[0] - required_x0_value) <
        double_equal_tolerance)

    highs:changeColBounds(0, -2, 2)

    if dev_run then
        highs:writeModel("")
    end

    return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)

    model_status = highs:getModelStatus()

    if dev_run then
        highs:writeSolution("", style)
    end

    required_objective_value = -4
    required_x0_value = 2
    REQUIRE(model_status == HighsModelStatus.kOptimal)
    REQUIRE(math.abs(info.objective_function_value - required_objective_value) <
        double_equal_tolerance)
    REQUIRE(math.abs(solution.col_value[0] - required_x0_value) <
        double_equal_tolerance)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-infeasible-start", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local sol = H.HighsSolution.new()
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    -- const HighsModelStatus& model_status = highs.getModelStatus(); in the
    -- original: a reference to a number, which Lua does not have, so the
    -- status is read again where the original reads through the reference
    local model_status = highs:getModelStatus()
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, 0)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(1.5, 1.5)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    local rhs = 4.0
    local delta = 0.99
    lp.row_lower_ = H.vec(rhs - delta, rhs + delta)
    lp.row_upper_ = H.vec(rhs - delta, rhs + delta)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 2, 2, 1)

    highs:passModel(lp)

    sol.col_value = H.vec(1, 1)
    highs:setSolution(sol)
    --  REQUIRE(highs:setOptionValue("presolve", H.kHighsOffString) ==
    --  HighsStatus.kOk)
    highs:run()
    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kInfeasible)

    -- Stefan's example
    local filename
    filename = "tests/instances/infeasible-mip1.mps"

    highs:readModel(filename)
    sol.col_value = H.vec(75, 0, 275, 300, 300, 0, 0, 0, 50, 0, 0,
        1, 0, 1, 1, 1, 0, 0, 0, 1, 0, 0)
    highs:setSolution(sol)
    REQUIRE(highs:setOptionValue("presolve", H.kHighsOffString) ==
        HighsStatus.kOk)
    highs:run()
    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kInfeasible)

    Highs.resetThreadScheduler(true)
end)

-- (an empty case in the original)
TEST_CASE("get-integrality", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
end)

TEST_CASE("MIP-bounds", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/MIP-bounds"
    local test_mps = test_name .. ".mps"
    -- Introduced due to #1325 observing that LI and UI are needed
    local lp = HighsLp.new()
    lp.num_col_ = 6
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(1, 1, 1, 2, 2, 2)
    lp.col_lower_ = H.vec(0, 0, 0, 0, 0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf,
        kHighsInf, kHighsInf, kHighsInf)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kContinuous,
        HighsVarType.kContinuous, HighsVarType.kContinuous)
    local rhs = 10.99
    lp.row_lower_ = H.vec(rhs, rhs, rhs)
    lp.row_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 3, 4, 5, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, 1, 1)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)
    highs:run()
    local obj0 = highs:getObjectiveValue()
    -- now write out to MPS and load again
    highs:writeModel(test_mps)
    highs:readModel(test_mps)
    highs:run()
    local obj1 = highs:getObjectiveValue()
    REQUIRE(obj0 == obj1)
    os.remove(test_mps)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-get-saved-solutions", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/MIP-get-saved-solutions"
    local solution_file = test_name .. ".sol"
    local model = "flugpl"
    local model_file =
        "tests/instances/" .. model .. ".mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setOptionValue("mip_improving_solution_save", true)
    highs:setOptionValue("mip_improving_solution_report_sparse", true)
    highs:setOptionValue("mip_improving_solution_file", solution_file)
    highs:readModel(model_file)
    highs:run()
    local saved_objective_and_solution =
        copy(highs:getSavedMipSolutions())
    local num_saved_solution = saved_objective_and_solution.n
    REQUIRE(num_saved_solution > 0)
    local last_saved_solution = num_saved_solution - 1
    REQUIRE(saved_objective_and_solution[last_saved_solution].objective ==
        highs:getInfo().objective_function_value)
    for iCol = 0, highs:getLp().num_col_ - 1 do
        REQUIRE(saved_objective_and_solution[last_saved_solution].col_value[iCol] ==
            highs:getSolution().col_value[iCol])
    end
    os.remove(solution_file)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-objective-target", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local egout_optimal_objective = 568.1007
    local egout_objective_target = 610
    local filename = "tests/instances/egout.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setOptionValue("objective_target", egout_objective_target)
    highs:readModel(filename)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kObjectiveTarget)
    REQUIRE(highs:getInfo().objective_function_value > egout_optimal_objective)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-max-offset-test", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename = "tests/instances/egout.mps"
    local offset = 100
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(filename)
    highs:run()
    local og_optimal_objective = highs:getInfo().objective_function_value
    local lp = copy(highs:getLp())
    lp.offset_ = offset
    highs:passModel(lp)
    highs:run()
    local offset_optimal_objective =
        highs:getInfo().objective_function_value
    REQUIRE(objectiveOk(offset + og_optimal_objective, offset_optimal_objective,
        dev_run))

    for iCol = 0, lp.num_col_ - 1 do lp.col_cost_[iCol] = lp.col_cost_[iCol] * -1 end
    lp.offset_ = lp.offset_ * -1
    lp.sense_ = ObjSense.kMaximize
    highs:passModel(lp)
    highs:run()
    local max_offset_optimal_objective =
        highs:getInfo().objective_function_value
    REQUIRE(objectiveOk(max_offset_optimal_objective, -offset_optimal_objective,
        dev_run))

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-get-saved-solutions-presolve", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/MIP-get-saved-solutions-presolve"
    local solution_file = test_name .. ".sol"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_improving_solution_save", true)
    highs:setOptionValue("mip_improving_solution_report_sparse", true)
    highs:setOptionValue("mip_improving_solution_file", solution_file)
    -- #1724: Add row to the example so that solution is non-zero
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(1, 1)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(1, 1)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(1)
    lp.row_upper_ = H.vec(kHighsInf)
    lp.a_matrix_.num_col_ = 2
    lp.a_matrix_.num_row_ = 1
    lp.a_matrix_.start_ = H.vec(0, 1, 1)
    lp.a_matrix_.index_ = H.vec(0)
    lp.a_matrix_.value_ = H.vec(1)
    highs:passModel(lp)
    highs:run()
    local saved_objective_and_solution =
        copy(highs:getSavedMipSolutions())
    local num_saved_solution = saved_objective_and_solution.n
    REQUIRE(num_saved_solution == 1)
    local last_saved_solution = num_saved_solution - 1
    REQUIRE(saved_objective_and_solution[last_saved_solution].objective ==
        highs:getInfo().objective_function_value)
    for iCol = 0, highs:getLp().num_col_ - 1 do
        REQUIRE(saved_objective_and_solution[last_saved_solution].col_value[iCol] ==
            highs:getSolution().col_value[iCol])
    end
    os.remove(solution_file)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("IP-infeasible-unbounded", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local delta = 0.2
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(-1, 0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    highs:setOptionValue("presolve", H.kHighsOffString)
    for k = 0, 1 do
        for l = 0, 1 do
            if l == 0 then
                -- Infeasible
                lp.col_lower_ = H.vec(0, delta)
                lp.col_upper_ = H.vec(kHighsInf, 1 - delta)
            else
                -- Unbounded
                lp.col_lower_ = H.vec(0, -delta)
                lp.col_upper_ = H.vec(kHighsInf, 1 + delta)
            end
            -- Solve
            highs:passModel(lp)
            highs:run()
            local required_model_status
            if k == 0 then
                -- Presolve off
                if l == 0 then
                    -- MIP solver proves infeasiblilty
                    required_model_status = HighsModelStatus.kInfeasible
                else
                    -- Relaxation is unbounded, but origin is feasible
                    required_model_status = HighsModelStatus.kUnbounded
                end
            else
                -- Presolve on
                if l == 0 then
                    -- Inward integer rounding proves infeasiblilty
                    required_model_status = HighsModelStatus.kInfeasible
                else
                    -- Presolve identifies primal infeasible or unbounded
                    required_model_status = HighsModelStatus.kUnboundedOrInfeasible
                end
            end
            REQUIRE(highs:getModelStatus() == required_model_status)
        end
        highs:setOptionValue("presolve", H.kHighsOnString)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("IP-with-fract-bounds-no-presolve", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    -- No presolve
    highs:setOptionValue("presolve", H.kHighsOffString)

    -- IP without constraints and fractional bounds on variables
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(1, -2, 3)
    lp.col_lower_ = H.vec(2.5, 2.5, 2.5)
    lp.col_upper_ = H.vec(6.5, 5.5, 7.5)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger)

    -- Solve
    highs:passModel(lp)
    highs:run()

    -- Check status and optimal objective value
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(objectiveOk(highs:getInfo().objective_function_value, 2.0, dev_run))

    -- Fix an integer variable to a fractional value
    lp.col_upper_[0] = 2.5

    -- Solve again
    highs:passModel(lp)
    highs:run()

    -- Infeasible
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)

    Highs.resetThreadScheduler(true)
end)

--[==[
TEST_CASE("MIP-2084", "[highs_test_mip_solver]", function()
    -- To be used to debug #2084
    local h = Highs.new()
    -- No presolve
    h:setOptionValue("output_flag", dev_run)

    -- Minimize
    --   3x + y
    -- Subject to
    --   47x + 19y = 10000000002226
    --   23x + 57y = 10000000013254
    -- General
    --   x y
    -- End

    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(3, 1)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(10000000002226, 10000000013254)
    lp.row_upper_ = H.vec(10000000002226, 10000000013254)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(47, 23, 19, 57)

    -- Solve
    h:passModel(lp)
    h:setOptionValue("presolve", H.kHighsOffString)
    h:run()
    local require_model_status = h:getModelStatus()

    h:clearSolver()

    h:setOptionValue("presolve", "on")
    h:run()
    local model_status = h:getModelStatus()
    REQUIRE(model_status == require_model_status)
end)
]==]

-- (objectiveOk, solutionOk, solve, distillationMIP, rowlessMIP, rowlessMIP1
-- and rowlessMIP2 are defined here in the original: see the top of the file)

TEST_CASE("issue-2122", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename = "tests/instances/2122.lp"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    highs:setOptionValue("mip_abs_gap", 0)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = -187612.944194
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("issue-2171", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename = "tests/instances/2171.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    highs:setOptionValue("mip_abs_gap", 0)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = -22375.7585461
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("issue-2204", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename =
        "tests/instances/issue-2204.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    highs:setOptionValue("mip_abs_gap", 0)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = 6.0
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("zi-round-and-shifting-heuristics", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local model_file = "tests/instances/rgn.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    -- Enable both heuristics
    highs:setOptionValue("mip_heuristic_run_zi_round", true)
    highs:setOptionValue("mip_heuristic_run_shifting", true)
    highs:readModel(model_file)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = 82.19999924
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("issue-2290", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename =
        "tests/instances/issue-2290.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    highs:setOptionValue("mip_abs_gap", 0)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = -1.6666666666
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("issue-2409", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-1, 1)
    lp.col_lower_ = H.vec(-kHighsInf, -kHighsInf)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(0.1, 0.1)
    lp.row_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(-1, 1, 1, 1)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kInteger)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = 0.1
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    -- Testing that presolve reduces the problem to empty
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() ==
        HighsPresolveStatus.kReducedToEmpty)

    -- Testing that with presolve the correct optimal objective is found
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
    highs:clearSolver()
    highs:setOptionValue("output_flag", dev_run)
    -- Testing that without presolve the correct optimal objective is found
    solve(highs, H.kHighsOffString, require_model_status, optimal_objective)
end)

TEST_CASE("issue-2432", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(-93, 25, 17)
    lp.col_lower_ = H.vec(-100, -100, -100)
    lp.col_upper_ = H.vec(120, 10, 0)
    lp.row_lower_ = H.vec(3994.5, -4878.3, -4930)
    lp.row_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 3, 6, 9)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(-89, -0.1, -8.6, -40.7, 77.2, -6.5, -12, -23.7, 72.78)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kContinuous,
        HighsVarType.kInteger)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = -3777.57124352
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    -- Testing that presolve reduces the problem
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kReduced)

    -- Testing that with presolve the correct optimal objective is found
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
    highs:clearSolver()
    highs:setOptionValue("output_flag", dev_run)
    -- Testing that without presolve the correct optimal objective is found
    solve(highs, H.kHighsOffString, require_model_status, optimal_objective)
end)

TEST_CASE("mip-lp-solver-string", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:setOptionValue(H.kMipLpSolverString, "fred") == HighsStatus.kError)
    REQUIRE(h:setOptionValue(H.kMipLpSolverString, H.kHighsChooseString) ==
        HighsStatus.kOk)
    REQUIRE(h:setOptionValue(H.kMipLpSolverString, H.kSimplexString) ==
        HighsStatus.kOk)
    REQUIRE(h:setOptionValue(H.kMipLpSolverString, H.kIpmString) == HighsStatus.kOk)

    -- #ifdef HIPO in the original: the build macro is the value H.HIPO
    if H.HIPO then
        REQUIRE(h:setOptionValue(H.kMipLpSolverString, H.kHipoString) ==
            HighsStatus.kOk)
    else
        REQUIRE(h:setOptionValue(H.kMipLpSolverString, H.kHipoString) ==
            HighsStatus.kError)
    end

    REQUIRE(h:setOptionValue(H.kMipLpSolverString, H.kIpxString) == HighsStatus.kOk)
    REQUIRE(h:setOptionValue(H.kMipLpSolverString, H.kPdlpString) ==
        HighsStatus.kError)

    REQUIRE(h:setOptionValue(H.kMipIpmSolverString, "fred") == HighsStatus.kError)
    REQUIRE(h:setOptionValue(H.kMipIpmSolverString, H.kHighsChooseString) ==
        HighsStatus.kOk)
    REQUIRE(h:setOptionValue(H.kMipIpmSolverString, H.kSimplexString) ==
        HighsStatus.kError)
    REQUIRE(h:setOptionValue(H.kMipIpmSolverString, H.kIpmString) ==
        HighsStatus.kOk)

    -- #ifdef HIPO in the original: the build macro is the value H.HIPO
    if H.HIPO then
        REQUIRE(h:setOptionValue(H.kMipIpmSolverString, H.kHipoString) ==
            HighsStatus.kOk)
    else
        REQUIRE(h:setOptionValue(H.kMipIpmSolverString, H.kHipoString) ==
            HighsStatus.kError)
    end

    REQUIRE(h:setOptionValue(H.kMipIpmSolverString, H.kIpxString) ==
        HighsStatus.kOk)
    REQUIRE(h:setOptionValue(H.kMipIpmSolverString, H.kPdlpString) ==
        HighsStatus.kError)
end)

TEST_CASE("mip-lp-solver", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    local model_file =
        "tests/instances/flugpl.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local just_hipo_test = false
    if not just_hipo_test then
        REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
        REQUIRE(h:run() == HighsStatus.kOk)
        REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

        REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
        REQUIRE(h:setOptionValue(H.kMipLpSolverString, H.kIpxString) ==
            HighsStatus.kOk)
        REQUIRE(h:setOptionValue(H.kMipIpmSolverString, H.kIpxString) ==
            HighsStatus.kOk)
        REQUIRE(h:run() == HighsStatus.kOk)
        REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    end
    -- #ifdef HIPO in the original: the build macro is the value H.HIPO
    if H.HIPO then
        REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
        REQUIRE(h:setOptionValue(H.kMipLpSolverString, H.kHipoString) ==
            HighsStatus.kOk)
        REQUIRE(h:setOptionValue(H.kMipIpmSolverString, H.kHipoString) ==
            HighsStatus.kOk)
        REQUIRE(h:run() == HighsStatus.kOk)
        REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    end
end)

--[==[
TEST_CASE("mip-sub-solver-time", "[highs_test_mip_solver]", function()
    local model = "flugpl" -- "rgn"; --
    local model_file =
        "tests/instances/" .. model .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("highs_analysis_level", H.kHighsAnalysisLevelMipTime)
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
end)
]==]

TEST_CASE("get-fixed-lp", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local model = "avgas"
    local model_file =
        "tests/instances/" .. model .. ".mps"
    local fixed_lp = HighsLp.new()
    local status -- not in the original: receives the status of getFixedLp, which returns the LP after it
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
    status, fixed_lp = h:getFixedLp()
    REQUIRE(status == HighsStatus.kError)

    model = "flugpl"
    model_file = "tests/instances/" .. model .. ".mps"
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
    status, fixed_lp = h:getFixedLp()
    REQUIRE(status == HighsStatus.kError)

    REQUIRE(h:run() == HighsStatus.kOk)
    local mip_optimal_objective = h:getInfo().objective_function_value
    local solution = copy(h:getSolution())

    -- Transform the incumbent MIP into the fixed LP
    local mip = copy(h:getLp())
    local col_set = H.vec()
    local fixed_value = H.vec()
    for iCol = 0, mip.num_col_ - 1 do
        if mip.integrality_[iCol] == HighsVarType.kInteger then
            H.vecPush(col_set, iCol)
            H.vecPush(fixed_value, solution.col_value[iCol])
        end
    end
    h:clearIntegrality()
    local num_set_entries = col_set.n
    h:changeColsBounds(num_set_entries, col_set, fixed_value,
        fixed_value)
    h:setOptionValue(H.kPresolveString, H.kHighsOffString)
    REQUIRE(h:run() == HighsStatus.kOk)

    REQUIRE(math.abs(h:getInfo().objective_function_value -
        mip_optimal_objective) < double_equal_tolerance)
    -- In calling changeColsBounds, the incumbent solution was always
    -- cleared, so there was no information from which to construct an
    -- advanced basis. Hence simplex starts from a logical basis and
    -- requires a positive number of iterations (#2556)
    --
    -- Before code to retain solution if changing the bounds and
    -- solution remains feasible
    --
    --  REQUIRE(h:getInfo().simplex_iteration_count > 0)
    REQUIRE(h:getInfo().simplex_iteration_count == 0)

    -- Now, passing the MIP solution, there is information from which to
    -- construct an advanced basis. In the case of flugpl, this is
    -- optimal, so no simplex iterations are required
    h:clearSolver()
    h:setSolution(solution)
    REQUIRE(h:run() == HighsStatus.kOk)

    REQUIRE(math.abs(h:getInfo().objective_function_value -
        mip_optimal_objective) < double_equal_tolerance)
    REQUIRE(h:getInfo().simplex_iteration_count == 0)

    -- Now re-load the MIP, re-solve, and get the fixed LP
    REQUIRE(h:passModel(mip) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)

    -- REQUIRE(h:getInfo().objective_function_value == mip_optimal_objective)
    REQUIRE(objectiveOk(mip_optimal_objective,
        h:getInfo().objective_function_value, dev_run))

    status, fixed_lp = h:getFixedLp()
    REQUIRE(status == HighsStatus.kOk)

    REQUIRE(h:passModel(fixed_lp) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)

    REQUIRE(math.abs(h:getInfo().objective_function_value -
        mip_optimal_objective) < double_equal_tolerance)

    -- Now run from saved solution (without presolve)
    h:clearSolver()
    h:setSolution(solution)
    REQUIRE(h:run() == HighsStatus.kOk)

    REQUIRE(math.abs(h:getInfo().objective_function_value -
        mip_optimal_objective) < double_equal_tolerance)
    REQUIRE(h:getInfo().simplex_iteration_count == 0)

    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
    -- Perturb one of the integer variables for code coverage of
    -- warning: makes fixed LP of flugpl infeasible
    local integrality = H.vecCopy(h:getLp().integrality_)
    for iCol = 0, fixed_lp.num_col_ - 1 do
        if integrality[iCol] ~= HighsVarType.kContinuous then
            solution.col_value[iCol] = solution.col_value[iCol] - 0.01
            break
        end
    end

    REQUIRE(h:run() == HighsStatus.kOk)
    h:setSolution(solution)

    status, fixed_lp = h:getFixedLp()
    REQUIRE(status == HighsStatus.kWarning)

    REQUIRE(h:passModel(fixed_lp) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)

    REQUIRE(h:getModelStatus() == HighsModelStatus.kInfeasible)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("get-presolved-mip", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(1, 1, 1)
    lp.col_lower_ = H.vec(0, -kHighsInf, -kHighsInf)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kInteger,
        HighsVarType.kInteger)
    lp.row_lower_ = H.vec(2, 6, 8)
    lp.row_upper_ = H.vec(2, kHighsInf, kHighsInf)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 3, 6, 9)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, -1, 2, 1, 3, -1)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    -- Code coverage of highsVarTypeToString for all cases
    -- (the original copies the log options; they are only read here)
    local log_options = h:getOptions().log_options
    for iVarType = -1, HighsVarType.kImplicitInteger + 1 do
        H.highsLogUser(log_options, H.HighsLogType.kInfo, "Variable type %2d is %s\n",
            iVarType, H.highsVarTypeToString(iVarType))
    end
    h:passModel(lp)
    h:presolve()
    -- Presolved MIP has an implied integer, so this tests passing such
    local presolved_lp = copy(h:getPresolvedModel().lp_)
    h:run()
    local lp_objective_value = h:getObjectiveValue()
    h:passModel(presolved_lp)
    h:run()
    local presolved_lp_objective_value = h:getObjectiveValue()
    REQUIRE(presolved_lp_objective_value == lp_objective_value)
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("get-fixed-lp-semi", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(1, 3, 1, 2)
    lp.col_lower_ = H.vec(0, 0, 1, 1)
    lp.col_upper_ = H.vec(1, 1, 3, 5)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kInteger,
        HighsVarType.kSemiContinuous, HighsVarType.kSemiInteger)
    lp.row_lower_ = H.vec(4, 10)
    lp.row_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6, 8)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 0, 1, 0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 2, 1, 3, 1, 4, 5, 1)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue(H.kPresolveString, H.kHighsOffString)
    -- Code coverage of highsVarTypeToString for four main types
    for iCol = 0, lp.num_col_ - 1 do
        H.highsLogUser(h:getOptions().log_options, H.HighsLogType.kInfo,
            "Column %d is of type %s\n", iCol,
            H.highsVarTypeToString(lp.integrality_[iCol]))
    end
    h:passModel(lp)
    h:run()
    local mip_optimal_objective = h:getInfo().objective_function_value
    local solution = copy(h:getSolution())
    local fixed_lp = HighsLp.new()
    local status -- not in the original: receives the status of getFixedLp, which returns the LP after it
    status, fixed_lp = h:getFixedLp()
    REQUIRE(status == HighsStatus.kOk)

    REQUIRE(h:passModel(fixed_lp) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)

    REQUIRE(h:getInfo().objective_function_value == mip_optimal_objective)
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("row-fixed-lp", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local model = "flugpl"
    local model_file =
        "tests/instances/" .. model .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    local mip_optimal_objective = h:getInfo().objective_function_value
    local solution = copy(h:getSolution())

    local lp = copy(h:getLp())
    h:clearIntegrality()
    h:changeRowsBounds(0, lp.num_row_ - 1, solution.row_value,
        solution.row_value)
    h:setOptionValue(H.kPresolveString, H.kHighsOffString)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getInfo().objective_function_value <=
        mip_optimal_objective + double_equal_tolerance)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-2585", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename =
        "tests/instances/issue-2585.lp"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    highs:setOptionValue("mip_abs_gap", 0)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = -175.91
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("issue-2173", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename =
        "tests/instances/issue-2173.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    highs:setOptionValue("mip_abs_gap", 0)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = -26770.8075489
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("parallel-mip-determinism", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename = "tests/instances/bell5.mps"
    local num_runs = 6
    local lp_iters = H.vecNew(num_runs)
    for i = 0, num_runs - 1 do
        local highs = Highs.new()
        highs:setOptionValue("output_flag", dev_run)
        highs:setOptionValue("mip_rel_gap", 0)
        highs:setOptionValue("threads", 2)
        highs:setOptionValue("parallel", H.kHighsOnString)
        if i % 2 == 0 then highs:setOptionValue("mip_search_simulate_concurrency", 1) end
        highs:readModel(filename)
        local require_model_status = HighsModelStatus.kOptimal
        local optimal_objective = 8966406.491519
        solve(highs, H.kHighsOffString, require_model_status, optimal_objective)
        lp_iters[i] = highs:getInfo().simplex_iteration_count
        if i > 0 then
            REQUIRE(lp_iters[i] == lp_iters[0])
        end
    end
end)

TEST_CASE("issue-2957", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(1, 2)
    lp.col_lower_ = H.vec(0, 8)
    lp.col_upper_ = H.vec(20, 20)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kContinuous)
    lp.row_lower_ = H.vec(20.1)
    lp.row_upper_ = H.vec(kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1, 1)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    highs:setOptionValue("mip_abs_gap", 0)
    highs:passModel(lp)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = 28.2
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("issue-2975", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    --   min  2*b + 99999*y
    --   s.t. a + b = 10
    --        a - 100*y <= 0
    --        a, b >= 0;  y binary
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local a = 0
    local b = 1
    local y = 2
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, 1)
    lp.col_cost_ = H.vec(0, 2, 99999)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kContinuous,
        HighsVarType.kInteger)
    lp.row_lower_ = H.vec(10, -kHighsInf)
    lp.row_upper_ = H.vec(10, 0)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(a, b, a, y)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, -100)
    highs:passModel(lp)
    highs:run()
    REQUIRE(highs:getInfo().objective_function_value == 20)
    REQUIRE(highs:getSolution().col_value[y] == 0.0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3118", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local M = 1e10
    --   min    x +   y
    --   s.t.   x + M*y = 1
    --        M*x +   y = 1
    --          x, y binary
    --   Initial "solution" x = y = 1/M
    --
    -- This problem is found infeasible in presolve, but the point x = y
    -- = 1/M is integer feasible to within the tolerances, so is
    -- acccepted as an optimal solution to the problem
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    local x = 0
    local y = 1
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_lower_ = H.vec(0., 0.)
    lp.col_upper_ = H.vec(1., 1.)
    lp.col_cost_ = H.vec(1., 1.)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(1., 1.)
    lp.row_upper_ = H.vec(1., 1.)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(x, y, x, y)
    lp.a_matrix_.value_ = H.vec(1., M, M, 1)
    highs:passModel(lp)

    local solution_values = H.vecNew(lp.num_col_, 1 / M)
    highs:setSolution(2, nil, solution_values)

    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(math.abs(2 / M - highs:getInfo().objective_function_value) < 1e-9)
    if dev_run then highs:writeSolution("", 1) end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3118a", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local M = 1e10
    --   max f = x
    --   s.t.    x - M*y  = -1
    --           x       <=  b
    --           x, y integer in [0, 2]x[0, 1]
    --
    -- The MIP is not feasible over the integers for any b
    --
    -- With initial "solution" x = 0; y = 1/M
    --
    -- For b = 0: (0, 1/M) with f = 0 is the only feasible solution of
    -- the relaxation, and it's also feasible for the MIP, so claiming
    -- it is optimal when presolve identifies infeasibility is clearly
    -- justified
    --
    -- For b = 1: (1, 2/M) with f = 1 is the optimal solution of the
    -- relaxation, and it's also feasible for the MIP. However, claiming
    -- that the initial "solution" (0, 1/M) with f = 0 is optimal when
    -- presolve identifies infeasibility is still justified, because
    -- it's a point that is feasible for a MIP that is deemed infeasible
    -- by presolve
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    local x = 0
    local y = 1
    local lp = HighsLp.new()
    lp.sense_ = ObjSense.kMaximize
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(2, 1)
    lp.col_cost_ = H.vec(1, 0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-1, -kHighsInf)
    lp.row_upper_ = H.vec(-1, 0)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2, 3)
    lp.a_matrix_.index_ = H.vec(x, y, x)
    lp.a_matrix_.value_ = H.vec(1., -M, 1)

    for k = 0, 1 do
        local b = k == 0 and 0 or 1
        lp.row_upper_[1] = b

        highs:passModel(lp)

        -- Solve as MIP
        highs:setOptionValue("solve_relaxation", false)
        local solution_values = H.vec(0, 1 / M)
        highs:setSolution(2, nil, solution_values)

        highs:run()
        if dev_run then highs:writeSolution("", 1) end
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)

        -- Solve as LP
        highs:setOptionValue("solve_relaxation", true)
        highs:clearSolver()
        highs:run()
        highs:writeSolution("", 1)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
        local lp_objective_value = highs:getInfo().objective_function_value

        solution_values = H.vecCopy(highs:getSolution().col_value)
        highs:setSolution(2, nil, solution_values)

        local return_status -- not in the original: receives the status of assessPrimalSolution
        local valid, integral, feasible
        return_status, valid, integral, feasible = highs:assessPrimalSolution()
        REQUIRE(return_status ==
            HighsStatus.kOk)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-equality-clique-fixing", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Regression test: when an equality clique has all but one variable fixed,
    -- the last active variable must be fixed before the clique is removed.
    local ncols = 5
    local lp = HighsLp.new()
    lp.num_col_ = ncols
    lp.num_row_ = 0
    H.vecAssign(lp.col_cost_, ncols, 0.0)
    H.vecAssign(lp.col_lower_, ncols, 0.0)
    H.vecAssign(lp.col_upper_, ncols, 1.0)
    H.vecAssign(lp.integrality_, ncols, HighsVarType.kInteger)
    H.vecAssign(lp.a_matrix_.start_, ncols + 1, 0)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_.feastol = 1e-6
    mipsolver.mipdata_:setupDomainPropagation()

    local cliquetable = mipsolver.mipdata_.cliquetable
    local domain = mipsolver.mipdata_:getDomain()

    -- Add equality clique: x0 + x1 + x2 + x3 + x4 = 1
    local CliqueVar = H.HighsCliqueTable.CliqueVar
    local clique = H.vec(
        CliqueVar.new(0, 1), CliqueVar.new(1, 1), CliqueVar.new(2, 1), CliqueVar.new(3, 1), CliqueVar.new(4, 1))
    cliquetable:doAddClique(clique, 5, true)

    -- Fix x0..x3 = 0 via vertexInfeasible (simulates what cleanupFixed does)
    for i = 0, 3 do
        domain:fixCol(i, 0.0)
        cliquetable:vertexInfeasible(domain, i, 1)
    end

    -- The last variable x4 must now be fixed to 1
    REQUIRE(domain:isFixed(4))
    REQUIRE(domain.col_lower_[4] == 1.0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-equality-clique-fixing-to-zero", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Same as above but with val=0 clique entries: the active value is 0.
    -- Fixing all but one variable to 1 (inactive) should fix the last to 0.
    local ncols = 5
    local lp = HighsLp.new()
    lp.num_col_ = ncols
    lp.num_row_ = 0
    H.vecAssign(lp.col_cost_, ncols, 0.0)
    H.vecAssign(lp.col_lower_, ncols, 0.0)
    H.vecAssign(lp.col_upper_, ncols, 1.0)
    H.vecAssign(lp.integrality_, ncols, HighsVarType.kInteger)
    H.vecAssign(lp.a_matrix_.start_, ncols + 1, 0)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_.feastol = 1e-6
    mipsolver.mipdata_:setupDomainPropagation()

    local cliquetable = mipsolver.mipdata_.cliquetable
    local domain = mipsolver.mipdata_:getDomain()

    -- Add equality clique with val=0: (1-x0) + (1-x1) + ... + (1-x4) = 1
    local CliqueVar = H.HighsCliqueTable.CliqueVar
    local clique = H.vec(
        CliqueVar.new(0, 0), CliqueVar.new(1, 0), CliqueVar.new(2, 0), CliqueVar.new(3, 0), CliqueVar.new(4, 0))
    cliquetable:doAddClique(clique, 5, true)

    -- Fix x0..x3 = 1 via vertexInfeasible (makes their val=0 entry infeasible)
    for i = 0, 3 do
        domain:fixCol(i, 1.0)
        cliquetable:vertexInfeasible(domain, i, 0)
    end

    -- The last variable x4 must now be fixed to 0
    REQUIRE(domain:isFixed(4))
    REQUIRE(domain.col_upper_[4] == 0.0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("MIP-clique-table-duplicate-size-two-cliques",
    "[highs_test_mip_solver]", function()
    -- (the case uses the clique table alone, not the Highs class or the MIP solver)
    if not H.HighsCliqueTable then SKIP("pending: HighsCliqueTable (package 7)") end
    -- the clique table may contain several size-two cliques on the same edge;
    -- removing one of them must not hide the edge of the others
    local CliqueVar = H.HighsCliqueTable.CliqueVar
    local edge = H.vec(CliqueVar.new(0, 1), CliqueVar.new(1, 1))
    local otherEdge = H.vec(CliqueVar.new(0, 1), CliqueVar.new(2, 1))

    -- remove the clique added last
    do
        local cliquetable = H.HighsCliqueTable.new(3)
        cliquetable:doAddClique(edge, 2)
        cliquetable:doAddClique(edge, 2)
        REQUIRE(cliquetable:numCliques() == 2)
        cliquetable:removeClique(1)
        REQUIRE(cliquetable:haveCommonClique(edge[0], edge[1]))
        cliquetable:removeClique(0)
        REQUIRE(not cliquetable:haveCommonClique(edge[0], edge[1]))
    end

    -- remove the clique added first
    do
        local cliquetable = H.HighsCliqueTable.new(3)
        cliquetable:doAddClique(edge, 2)
        cliquetable:doAddClique(otherEdge, 2)
        cliquetable:doAddClique(edge, 2)
        cliquetable:removeClique(0)
        REQUIRE(cliquetable:haveCommonClique(edge[0], edge[1]))
        REQUIRE(cliquetable:haveCommonClique(otherEdge[0], otherEdge[1]))
        cliquetable:removeClique(2)
        REQUIRE(not cliquetable:haveCommonClique(edge[0], edge[1]))
        REQUIRE(cliquetable:haveCommonClique(otherEdge[0], otherEdge[1]))
    end
end)

TEST_CASE("issue-3170", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename =
        "tests/instances/issue-3170.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    highs:setOptionValue("mip_abs_gap", 0)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = -21446579.3647
    solve(highs, H.kHighsOffString, require_model_status, optimal_objective)
    highs:setOptionValue("output_flag", dev_run)
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("issue-3171", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename =
        "tests/instances/issue-3171.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = 42215.5250005
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("issue-3262", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    local lp = HighsLp.new()
    lp.sense_ = ObjSense.kMinimize
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_lower_ = H.vec(-kHighsInf, -kHighsInf)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.col_cost_ = H.vec(0., 0.)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kContinuous)
    lp.row_lower_ = H.vec(1., -kHighsInf, 1.)
    lp.row_upper_ = H.vec(kHighsInf, 307., kHighsInf)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 2, 5)
    lp.a_matrix_.index_ = H.vec(1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(-100., 1., -1., 1., -1.)

    highs:passModel(lp)
    highs:setOptionValue(H.kPresolveString, H.kHighsOffString)

    -- REQUIRE_NOTHROW(highs.run()); a C++ exception is a Lua error
    REQUIRE(pcall(function() highs:run() end))

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-2900", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename =
        "tests/instances/issue-2900.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = 294856559.369
    solve(highs, H.kHighsOffString, require_model_status, optimal_objective)
    highs:setOptionValue("output_flag", dev_run)
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("redcost-fixing-large-bounds", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Regression: addRootRedcost must not stall when an integer variable
    -- has a finite bound exceeding kHighsIInf (e.g. 1e19 > 9.2e18), and must
    -- not cast bounds outside the range of HighsInt (undefined behaviour)
    --
    -- (a lambda in the original; it returns a
    -- std::vector<std::pair<double, HighsDomainChange>>: a vector of tables
    -- { first = , second = })
    local function getLurkingBounds(lower, upper, redcost)
        local lp = HighsLp.new()
        lp.num_col_ = 1
        lp.num_row_ = 0
        lp.sense_ = ObjSense.kMinimize
        lp.offset_ = 0
        lp.col_cost_ = H.vec(redcost)
        lp.col_lower_ = H.vec(lower)
        lp.col_upper_ = H.vec(upper)
        lp.integrality_ = H.vec(HighsVarType.kInteger)
        lp.a_matrix_.format_ = MatrixFormat.kColwise
        lp.a_matrix_.start_ = H.vec(0, 0)

        local highs = Highs.new()
        highs:setOptionValue("output_flag", false)
        highs:passModel(lp)

        local callback = H.HighsCallback.new(highs)
        local options = highs:getOptions()
        local solution = H.HighsSolution.new()
        local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
        mipsolver.mipdata_ =
            H.HighsMipSolverData.new(mipsolver)
        mipsolver.mipdata_.feastol = 1e-6
        mipsolver.mipdata_.lower_bound = 0.0
        mipsolver.mipdata_:setupDomainPropagation()
        H.vecPush(mipsolver.mipdata_.integral_cols, 0)

        local lpredcost = H.vec(redcost)
        local lpobjective = 0.0

        mipsolver.mipdata_.redcostfixing:addRootRedcost(mipsolver, lpredcost,
            lpobjective)

        return mipsolver.mipdata_.redcostfixing:getLurkingBounds(
            mipsolver, mipsolver.mipdata_:getDomain())
    end

    -- 1. finite bounds: lurking bounds lie between the bounds
    local lurkingBounds = getLurkingBounds(0.0, 10.0, 1.0)
    REQUIRE(not (lurkingBounds.n == 0))
    for i = 0, lurkingBounds.n - 1 do
        local lurkingBound = lurkingBounds[i]
        REQUIRE(lurkingBound.second.boundtype == HighsBoundType.kUpper)
        REQUIRE(lurkingBound.second.boundval >= 0.0)
        REQUIRE(lurkingBound.second.boundval <= 9.0)
    end
    lurkingBounds = getLurkingBounds(-10.0, 0.0, -1.0)
    REQUIRE(not (lurkingBounds.n == 0))
    for i = 0, lurkingBounds.n - 1 do
        local lurkingBound = lurkingBounds[i]
        REQUIRE(lurkingBound.second.boundtype == HighsBoundType.kLower)
        REQUIRE(lurkingBound.second.boundval >= -9.0)
        REQUIRE(lurkingBound.second.boundval <= 0.0)
    end

    -- 2. other bound exceeding kHighsIInf: treated as infinite
    REQUIRE(not (getLurkingBounds(0.0, 1e19, 1.0).n == 0))
    REQUIRE(not (getLurkingBounds(-1e19, 0.0, -1.0).n == 0))

    -- 3. bound that cannot be handled (too large for HighsInt or for the
    -- integer arithmetic, or infinite): no lurking bounds
    REQUIRE(getLurkingBounds(1e16, 1e19, 1.0).n == 0)
    REQUIRE(getLurkingBounds(-1e19, -1e16, -1.0).n == 0)
    REQUIRE(getLurkingBounds(-kHighsInf, 0.0, 1.0).n == 0)
    REQUIRE(getLurkingBounds(0.0, kHighsInf, -1.0).n == 0)

    -- 4. bound close to kHighsIInf and other bound treated as infinite:
    -- lurking bounds stay in the range of HighsInt (none for 64-bit HighsInt,
    -- since the bound is too large)
    lurkingBounds = getLurkingBounds(H.kHighsIInf - 10, 1e19, 1.0)
    for i = 0, lurkingBounds.n - 1 do
        local lurkingBound = lurkingBounds[i]
        REQUIRE(lurkingBound.second.boundval <= H.kHighsIInf)
    end
    lurkingBounds = getLurkingBounds(-1e19, -(H.kHighsIInf - 10), -1.0)
    for i = 0, lurkingBounds.n - 1 do
        local lurkingBound = lurkingBounds[i]
        REQUIRE(lurkingBound.second.boundval >= -H.kHighsIInf)
    end
end)

TEST_CASE("pr-3261", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.sense_ = ObjSense.kMaximize
    lp.col_cost_ = H.vec(2, 2)
    lp.col_lower_ = H.vec(0, 2)
    lp.col_upper_ = H.vec(1, 3)
    lp.row_lower_ = H.vec(0)
    lp.row_upper_ = H.vec(7)
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(2, 2)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kSemiContinuous)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = 7.0
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("pr-3260", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, 0, 0)
    lp.col_lower_ = H.vec(0, 0, -3)
    lp.col_upper_ = H.vec(0, 1, 0)
    lp.row_lower_ = H.vec(-1, -1)
    lp.row_upper_ = H.vec(-1, -1)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, 1, 1)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kContinuous)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = 0.0
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("dual-fix-probing-nonzero-cost", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Probing x=1 makes rows 0,1 redundant, removing all lower locks on y.
    -- Since y has positive cost, dual fix probing fixes y=0 during x=1 probe.
    -- Probing x=0 propagates y=2 from rows 0,1,2.  Merging gives y=2-2x
    -- substitution, incrementing numReductions.
    --
    -- Rows:  x + y >= 1    (lower lock on y)
    --       2x + y >= 2    (lower lock on y)
    --      -2x + y <= 2    (upper lock on y)
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(0.0, 1.0)
    lp.col_lower_ = H.vec(0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 10.0)
    lp.row_lower_ = H.vec(1.0, 2.0, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, kHighsInf, 2.0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kContinuous)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 2
    lp.a_matrix_.num_row_ = 3
    lp.a_matrix_.start_ = H.vec(0, 3, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(1.0, 2.0, -2.0, 1.0, 1.0, 1.0)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_.feastol = 1e-6
    mipsolver.mipdata_:setupDomainPropagation()

    local domain = mipsolver.mipdata_:getDomain()
    local implications = mipsolver.mipdata_.implications

    domain:getDualFixProbingPropagation():recomputeLocks()
    domain:setDualFixProbingActive(true)

    local numBoundChgs = 0
    local _ -- the bool that runProbing returns, unused in the original
    _, numBoundChgs = implications:runProbing(0, numBoundChgs)

    domain:setDualFixProbingActive(false)
    domain:propagate()

    REQUIRE(not domain:infeasible())
    -- Merging up/down implications yields substitution y = 2 - 2x
    REQUIRE(numBoundChgs > 0)
    REQUIRE(implications.substitutions.n == 1)
    REQUIRE(implications.substitutions[0].substcol == 1)
    REQUIRE(implications.substitutions[0].staycol == 0)
    REQUIRE(implications.substitutions[0].offset == 2.0)
    REQUIRE(implications.substitutions[0].scale == -2.0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("dual-fix-probing-tentative-global-fix", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Probing x in either direction forces k=0 via propagation.
    -- The tentative clique mechanism should detect this and globally fix k=0.
    --
    -- Rows:  x + k + z <= 1   (x=1 forces k+z <= 0 => k=0)
    --       -x + k + z <= 0   (x=0 forces k+z <= 0 => k=0)
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(0.0, 0.0, 0.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0, 1.0)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(1.0, 0.0)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kContinuous)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 3
    lp.a_matrix_.num_row_ = 2
    -- col 0 (x): row 0 coeff 1, row 1 coeff -1
    -- col 1 (k): row 0 coeff 1, row 1 coeff 1
    -- col 2 (z): row 0 coeff 1, row 1 coeff 1
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1.0, -1.0, 1.0, 1.0, 1.0, 1.0)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_.feastol = 1e-6
    mipsolver.mipdata_:setupDomainPropagation()

    local domain = mipsolver.mipdata_:getDomain()
    local implications = mipsolver.mipdata_.implications

    domain:getDualFixProbingPropagation():recomputeLocks()
    domain:setDualFixProbingActive(true)

    local numBoundChgs = 0
    local _ -- the bool that runProbing returns, unused in the original
    _, numBoundChgs = implications:runProbing(0, numBoundChgs)

    domain:setDualFixProbingActive(false)
    domain:propagate()

    REQUIRE(not domain:infeasible())
    -- k (col 1) globally fixed to 0 by tentative clique mechanism
    REQUIRE(domain:isFixed(1))
    REQUIRE(domain.col_lower_[1] == 0.0)
    REQUIRE(domain.col_upper_[1] == 0.0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("dual-fix-probing-tentative-clique-complement",
    "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Complement case: x=1 fixes k=0 via propagation (safe implication),
    -- x=0 fixes k=1 via zero-cost lock removal (unsafe, only tentative).
    -- The tentative clique mechanism discovers x + k = 1.
    --
    -- Cols: x binary (0), k binary (1, cost 0), y continuous [0,10] (2)
    -- Rows: x + k <= 1        (upper lock on k; propagation: x=1 => k=0)
    --       k + y >= 0.5      (lower lock on k; not redundant before zero-cost
    --       fix)
    --
    -- x=1: propagation from R0 fixes k=0 (safe).
    -- x=0: R0 max activity = 0+1 = 1 <= 1 => RHS redundant, upper lock removed.
    --      All upper locks gone, cost=0 => zero-cost fix k=1 (unsafe).
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(0.0, 0.0, 0.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0, 10.0)
    lp.row_lower_ = H.vec(-kHighsInf, 0.5)
    lp.row_upper_ = H.vec(1.0, kHighsInf)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kContinuous)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 3
    lp.a_matrix_.num_row_ = 2
    -- col 0 (x): row 0 coeff 1
    -- col 1 (k): row 0 coeff 1, row 1 coeff 1
    -- col 2 (y): row 1 coeff 1
    lp.a_matrix_.start_ = H.vec(0, 1, 3, 4)
    lp.a_matrix_.index_ = H.vec(0, 0, 1, 1)
    lp.a_matrix_.value_ = H.vec(1.0, 1.0, 1.0, 1.0)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_.feastol = 1e-6
    mipsolver.mipdata_:setupDomainPropagation()

    local domain = mipsolver.mipdata_:getDomain()
    local implications = mipsolver.mipdata_.implications
    local cliquetable = mipsolver.mipdata_.cliquetable

    domain:getDualFixProbingPropagation():recomputeLocks()
    domain:setDualFixProbingActive(true)

    local numBoundChgs = 0
    local _ -- the bool that runProbing returns, unused in the original
    _, numBoundChgs = implications:runProbing(0, numBoundChgs)

    domain:setDualFixProbingActive(false)
    domain:propagate()

    REQUIRE(not domain:infeasible())
    -- k (col 1) substituted by complement of x: k = 1 - x
    local subst = cliquetable:getSubstitution(1)
    REQUIRE(subst ~= nil)
    REQUIRE(subst.substcol == 1)
    REQUIRE(subst.replace.col == 0)
    REQUIRE(subst.replace.val == 0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("dual-fix-probing-tentative-clique-equivalence",
    "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Equivalence case: x=1 fixes k=1 via propagation (safe implication),
    -- x=0 fixes k=0 via zero-cost lock removal (unsafe, only tentative).
    -- The tentative clique mechanism discovers x = k.
    --
    -- Cols: x binary (0), k binary (1, cost 0), y continuous [0,10] (2)
    -- Rows: -x + k >= 0       (lower lock on k; propagation: x=1 => k>=1 => k=1)
    --        k + y <= 10.5    (upper lock on k; not redundant before zero-cost
    --        fix)
    --
    -- x=1: propagation from R0 fixes k=1 (safe).
    -- x=0: R0 min activity = 0+0 = 0 >= 0 => LHS redundant, lower lock removed.
    --      All lower locks gone, cost=0 => zero-cost fix k=0 (unsafe).
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(0.0, 0.0, 0.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(1.0, 1.0, 10.0)
    lp.row_lower_ = H.vec(0.0, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, 10.5)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kContinuous)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 3
    lp.a_matrix_.num_row_ = 2
    -- col 0 (x): row 0 coeff -1
    -- col 1 (k): row 0 coeff 1, row 1 coeff 1
    -- col 2 (y): row 1 coeff 1
    lp.a_matrix_.start_ = H.vec(0, 1, 3, 4)
    lp.a_matrix_.index_ = H.vec(0, 0, 1, 1)
    lp.a_matrix_.value_ = H.vec(-1.0, 1.0, 1.0, 1.0)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)

    local callback = H.HighsCallback.new(highs)
    local options = highs:getOptions()
    local solution = H.HighsSolution.new()
    local mipsolver = H.HighsMipSolver.new(callback, options, lp, solution)
    mipsolver.mipdata_ =
        H.HighsMipSolverData.new(mipsolver)
    mipsolver.mipdata_.feastol = 1e-6
    mipsolver.mipdata_:setupDomainPropagation()

    local domain = mipsolver.mipdata_:getDomain()
    local implications = mipsolver.mipdata_.implications
    local cliquetable = mipsolver.mipdata_.cliquetable

    domain:getDualFixProbingPropagation():recomputeLocks()
    domain:setDualFixProbingActive(true)

    local numBoundChgs = 0
    local _ -- the bool that runProbing returns, unused in the original
    _, numBoundChgs = implications:runProbing(0, numBoundChgs)

    domain:setDualFixProbingActive(false)
    domain:propagate()

    REQUIRE(not domain:infeasible())
    -- k (col 1) substituted by x: k = x
    local subst = cliquetable:getSubstitution(1)
    REQUIRE(subst ~= nil)
    REQUIRE(subst.substcol == 1)
    REQUIRE(subst.replace.col == 0)
    REQUIRE(subst.replace.val == 1)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("presolve-free-integer-column", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 6
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-50, 0, 0, -3, 5, 0)
    lp.col_lower_ = H.vec(-kHighsInf, -kHighsInf, -kHighsInf, 0, 0, -3)
    lp.col_upper_ = H.vec(9, kHighsInf, kHighsInf, 6, 1, 6)
    lp.row_lower_ = H.vec(-kHighsInf, -2)
    lp.row_upper_ = H.vec(-6, -2)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 1, 3, 4, 5, 6, 7)
    lp.a_matrix_.index_ = H.vec(1, 0, 1, 1, 1, 1, 0)
    lp.a_matrix_.value_ = H.vec(-1, -1, -1, -3, 1, 4, -1)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kContinuous,
        HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kInteger)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = -468
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
end)

TEST_CASE("issue-3274-1", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(0, 1, 0, 0)
    lp.col_lower_ = H.vec(-kHighsInf, -kHighsInf, 0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(0, 0, -12)
    lp.row_upper_ = H.vec(kHighsInf, 0, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 5, 7)
    lp.a_matrix_.index_ = H.vec(1, 0, 0, 1, 2, 1, 2)
    lp.a_matrix_.value_ = H.vec(1, 1, -1, 1, -68, -1, -1)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kContinuous, HighsVarType.kInteger)

    local presolves = H.vec(H.kHighsOnString, H.kHighsOffString)
    for iPresolve = 0, presolves.n - 1 do
        local presolve = presolves[iPresolve]
        local highs = Highs.new()
        highs:setOptionValue("output_flag", dev_run)
        REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
        solve(highs, presolve, HighsModelStatus.kOptimal, 0.0)
    end
end)

TEST_CASE("issue-3274-2", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(1, 0, 0)
    lp.col_lower_ = H.vec(1, -kHighsInf, -kHighsInf)
    lp.col_upper_ = H.vec(3, 1, kHighsInf)
    lp.row_lower_ = H.vec(13, 0)
    lp.row_upper_ = H.vec(kHighsInf, 0)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 5)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 1)
    lp.a_matrix_.value_ = H.vec(9, 1, 7, -1, -1)
    lp.integrality_ = H.vec(HighsVarType.kSemiContinuous, HighsVarType.kInteger,
        HighsVarType.kInteger)

    local presolves = H.vec(H.kHighsOnString, H.kHighsOffString)
    for iPresolve = 0, presolves.n - 1 do
        local presolve = presolves[iPresolve]
        local highs = Highs.new()
        highs:setOptionValue("output_flag", dev_run)
        REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
        solve(highs, presolve, HighsModelStatus.kOptimal, 1.0)
    end
end)

TEST_CASE("pr-3268", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 5
    lp.num_row_ = 3
    lp.sense_ = ObjSense.kMaximize
    lp.col_cost_ = H.vec(0, 0, 0, 0, 0)
    lp.col_lower_ = H.vec(-1, -1, -2, 0, 1)
    lp.col_upper_ = H.vec(kHighsInf, 0, 0, 1, 2)
    lp.row_lower_ = H.vec(-kHighsInf, -4, 2)
    lp.row_upper_ = H.vec(-5, -4, 2)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6, 8, 10)
    lp.a_matrix_.index_ = H.vec(1, 2, 0, 1, 0, 1, 0, 2, 1, 2)
    lp.a_matrix_.value_ = H.vec(2, -2, 1, -6, 3, 2, -1, 1, -2, 1)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kSemiInteger)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    solve(highs, H.kHighsOnString, HighsModelStatus.kInfeasible)
end)

TEST_CASE("issue-3271", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- LP is
    --
    -- min 3z subject to -15.5 <= x; x <= 4.5, y free z = 0; x, y, z all integer
    --
    -- During row pass of HPresolve::initialRowAndColPresolve, singleton
    -- row -15.5 <= x is removed, giving x \in [-15.5, 4.5] and, since
    -- the colunn is empty, x is fixed to 4.5 - unless bound on x is
    -- rounded to 4 first.
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.sense_ = ObjSense.kMinimize
    lp.col_cost_ = H.vec(0, 0, 3)
    lp.col_lower_ = H.vec(-kHighsInf, -kHighsInf, 0)
    lp.col_upper_ = H.vec(4.5, kHighsInf, 0)
    lp.row_lower_ = H.vec(-15.5)
    lp.row_upper_ = H.vec(kHighsInf)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 1)
    lp.a_matrix_.index_ = H.vec(0)
    lp.a_matrix_.value_ = H.vec(1)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    solve(highs, H.kHighsOnString, HighsModelStatus.kOptimal)
end)

TEST_CASE("issue-3273", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 3
    lp.sense_ = ObjSense.kMaximize
    lp.col_cost_ = H.vec(1, 1, 0, 0)
    lp.col_lower_ = H.vec(0, 0, -kHighsInf, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, 1, 1)
    lp.row_lower_ = H.vec(0, 0, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, kHighsInf, 12)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 1, 3, 4, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(-1, -1, 1, 1, 1000, 1)
    lp.integrality_ = H.vec(HighsVarType.kContinuous, HighsVarType.kContinuous,
        HighsVarType.kContinuous, HighsVarType.kInteger)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_solution = H.vec(1, 11, 1, 1)
    solve(highs, H.kHighsOffString, require_model_status, optimal_solution)
    highs:setOptionValue("output_flag", dev_run)
    solve(highs, H.kHighsOnString, require_model_status, optimal_solution)
    highs:setOptionValue("output_flag", dev_run)

    -- "Ultimate" optimal solution is
    --
    -- (1+2*epsilon, 11+epsilon, 1+epsilon, 1)
    --
    -- which has objective 12 + 3*epsilon
    --
    -- Have to use epsilon = mip_feasibility_tolerance/2 due to rounding
    -- in computing 1 + 2 * epsilon
    local epsilon = 0.5 * highs:getOptions().mip_feasibility_tolerance
    local solution = H.HighsSolution.new()
    solution.col_value = H.vec(1 + 2 * epsilon, 11 + epsilon, 1 + epsilon, 1)
    highs:setSolution(solution)
    highs:setOptionValue(H.kPresolveString, H.kHighsOffString)
    REQUIRE(highs:run() == HighsStatus.kOk)

    REQUIRE(highs:getModelStatus() == require_model_status)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("dominated-column-double-fixing", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 12
    lp.num_row_ = 10
    lp.col_names_ = H.vec("c0", "c1", "c3", "c4", "c5", "c6",
        "c7", "c8", "c10", "c11", "c9", "c2")
    lp.col_cost_ = H.vec(-6, -4, 4, 8, 1, 5, -3, -3, -10, 4, 0, 0)
    H.vecAssign(lp.col_lower_, lp.num_col_, 0)
    H.vecAssign(lp.col_upper_, lp.num_col_, 1)
    H.vecAssign(lp.integrality_, lp.num_col_, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf,
        -2, -kHighsInf, -kHighsInf, -1, -kHighsInf)
    lp.row_upper_ = H.vec(3, -2, 3, 1, 4, -2, -1, 4, -1, 1)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 2, 8, 11, 13, 14, 17, 20, 23, 27, 30, 33, 38)
    lp.a_matrix_.index_ = H.vec(5, 9, 1, 3, 4, 5, 6, 8, 1, 4, 5, 5, 8,
        2, 1, 6, 7, 2, 7, 8, 1, 4, 8, 1, 3, 4,
        9, 4, 5, 6, 1, 8, 9, 4, 6, 7, 8, 9)
    lp.a_matrix_.value_ = H.vec(-4, 1, -1, -4, -3, 1, -1, 3, 4, 1, -4, -1, 1,
        -1, -2, 1, -1, -2, -1, -4, -1, -4, -2, -3, 1, -1,
        -1, 4, 4, -1, 1, 4, -1, -2, -1, 1, 3, 1)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    solve(highs, H.kHighsOffString, HighsModelStatus.kInfeasible)
    highs:setOptionValue("output_flag", dev_run)
    solve(highs, H.kHighsOnString, HighsModelStatus.kInfeasible)
end)

TEST_CASE("implied-integer-bound-rounding", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 6
    lp.num_row_ = 6
    lp.sense_ = ObjSense.kMinimize
    lp.offset_ = -4
    lp.col_cost_ = H.vec(5, 0, 0, 0, 0, -2.5)
    lp.col_lower_ = H.vec(-kHighsInf, -kHighsInf, 0, -kHighsInf, -kHighsInf, -10)
    lp.col_upper_ = H.vec(6, 4.5, 1, 6.25, 10, kHighsInf)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf, 40, -30, -kHighsInf, -28.5)
    lp.row_upper_ = H.vec(kHighsInf, 2, 40, -30, 0.5, kHighsInf)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kContinuous,
        HighsVarType.kInteger, HighsVarType.kContinuous,
        HighsVarType.kContinuous, HighsVarType.kContinuous)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 3, 7, 10, 13, 15, 19)
    lp.a_matrix_.index_ = H.vec(0, 2, 3, 1, 2, 3, 5, 1, 2, 3,
        2, 3, 5, 1, 3, 1, 2, 3, 5)
    lp.a_matrix_.value_ = H.vec(1.5, 7, 1, -1, -1.0 / 3, 2, 0.5, -1.0 / 3, 1, -5,
        -1, -9, 3, 1, 1, 1, -1, -1, -20)

    local optimal_objective = -48401.0 / 1614.0
    local presolves = H.vec(H.kHighsOnString, H.kHighsOffString)
    for iPresolve = 0, presolves.n - 1 do
        local presolve = presolves[iPresolve]
        local highs = Highs.new()
        highs:setOptionValue("output_flag", dev_run)
        REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
        solve(highs, presolve, HighsModelStatus.kOptimal, optimal_objective)
    end
end)

TEST_CASE("implied-row-dual-bound-invalidation", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 6
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, 0, 0, 0, 4, -2)
    lp.col_lower_ = H.vec(-kHighsInf, -5, 0, -5, 0, 0)
    lp.col_upper_ = H.vec(-10, kHighsInf, kHighsInf, 5, 7, 2)
    lp.row_lower_ = H.vec(-13, 11)
    lp.row_upper_ = H.vec(kHighsInf, 11)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kContinuous,
        HighsVarType.kInteger, HighsVarType.kInteger)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 5, 6, 8, 10)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 1, 1, 0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(-3, 1, -1, -1, -2, -1, -8, 1, -1, 10)

    local presolves = H.vec(H.kHighsOnString, H.kHighsOffString)
    for iPresolve = 0, presolves.n - 1 do
        local presolve = presolves[iPresolve]
        local highs = Highs.new()
        highs:setOptionValue("output_flag", dev_run)
        REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
        solve(highs, presolve, HighsModelStatus.kOptimal, -4.0)
    end
end)

--[==[
TEST_CASE("unresolved-infeasible-or-unbounded", "[highs_test_mip_solver]", function()
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    H.vecAssign(lp.col_cost_, lp.num_col_, 0)
    H.vecAssign(lp.col_lower_, lp.num_col_, -kHighsInf)
    H.vecAssign(lp.col_upper_, lp.num_col_, kHighsInf)
    lp.row_lower_ = H.vec(0, -19)
    lp.row_upper_ = H.vecCopy(lp.row_lower_)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(1, 2, 0, 2)
    lp.a_matrix_.value_ = H.vec(4, -1, 8, 1)

    local presolves = H.vec(H.kHighsOnString, H.kHighsOffString)
    for iPresolve = 0, presolves.n - 1 do
        local presolve = presolves[iPresolve]
        local highs = Highs.new()
        --    highs:setOptionValue("output_flag", dev_run)
        REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
        solve(highs, presolve, HighsModelStatus.kInfeasible)
    end
end)
]==]

TEST_CASE("implied-equation-unbounded", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- the MIP is unbounded, since x2 can be decreased and x1 increased without
    -- bound. with MIP presolve off, the root LP relaxation is still presolved,
    -- and the implied bounds on the row duals then point towards infinite row
    -- bounds. such rows must not be identified as implied equations
    local lp = HighsLp.new()
    lp.num_col_ = 8
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-4, -1, 0, 0, 0, 0, -3, -4)
    lp.col_lower_ = H.vec(-kHighsInf, 0, -kHighsInf, 0, 4, 0, 0, -10)
    lp.col_upper_ = H.vec(5, kHighsInf, 3, 1, 9, 4, 1, 10)
    lp.row_lower_ = H.vec(-19, -1)
    lp.row_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kSemiContinuous, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kContinuous)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 3, 4, 6, 8, 9, 11)
    lp.a_matrix_.index_ = H.vec(0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 1)
    lp.a_matrix_.value_ = H.vec(7, -9, -1, -3, -1, -3, -3, 1, 1, 2, -8)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    local presolves = H.vec(H.kHighsOffString, H.kHighsOnString)
    for iPresolve = 0, presolves.n - 1 do
        local presolve = presolves[iPresolve]
        highs:clearSolver()
        REQUIRE(highs:setOptionValue(H.kPresolveString, presolve) ==
            HighsStatus.kOk)
        REQUIRE(highs:run() == HighsStatus.kOk)
        local model_status = highs:getModelStatus()
        REQUIRE((model_status == HighsModelStatus.kUnbounded or
            model_status == HighsModelStatus.kUnboundedOrInfeasible))
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3389", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- tol and coeff are powers of 2, so all data below is exact. with y = 1, the
    -- rows give 1 <= x <= 2 - 1 / coeff = 2 - tol / 2, and x = 2 - tol / 2 is
    -- integral within the MIP feasibility tolerance
    local tol = 1.0 / 2 ^ 20 -- 1.0 / (1 << 20)
    local coeff = 2 / tol
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 4
    lp.sense_ = ObjSense.kMaximize
    lp.col_cost_ = H.vec(1, 0)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(3, 3)
    lp.row_lower_ = H.vec(-0.5 * coeff, -kHighsInf, 1, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, 0.5 * coeff - 1, kHighsInf, 1)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 2, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 2, 3)
    lp.a_matrix_.value_ = H.vec(-coeff, -coeff, 1.5 * coeff - 1,
        1.5 * coeff - 1, 1, 1)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:setOptionValue("mip_feasibility_tolerance", tol) ==
        HighsStatus.kOk)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    local presolves = H.vec(H.kHighsOffString, H.kHighsOnString)
    for iPresolve = 0, presolves.n - 1 do
        local presolve = presolves[iPresolve]
        highs:clearSolver()
        REQUIRE(highs:setOptionValue(H.kPresolveString, presolve) ==
            HighsStatus.kOk)
        REQUIRE(highs:run() == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
        local objective = highs:getInfo().objective_function_value
        REQUIRE((math.abs(objective - 1) < 1e-8 or
            math.abs(objective - (2 - 0.5 * tol)) < 1e-8))
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3389-binding-row", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- tol and coeff are powers of 2, so all data below is exact. with y = 1,
    -- row 0 gives x <= 2 - tol / 2 and row 1 gives x <= 2 - tol / 8. the
    -- smallest worst-case bound on x comes from row 0 (coefficient 1), but row 1
    -- (coefficient coeff) is the binding row: each row's bound has to be rounded
    -- with its own tolerance. x = 2 - tol / 2 is integral within the MIP
    -- feasibility tolerance
    local tol = 1.0 / 2 ^ 20 -- 1.0 / (1 << 20)
    local coeff = 2 / tol
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 4
    lp.sense_ = ObjSense.kMaximize
    lp.col_cost_ = H.vec(1, 0)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(3, 3)
    lp.row_lower_ = H.vec(-(1 - 0.5 * tol), -coeff * (1 - 0.125 * tol), 1, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf, 1)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 2, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 2, 3)
    lp.a_matrix_.value_ = H.vec(-1, -coeff, 1, coeff, 1, 1)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:setOptionValue("mip_feasibility_tolerance", tol) ==
        HighsStatus.kOk)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    local presolves = H.vec(H.kHighsOffString, H.kHighsOnString)
    for iPresolve = 0, presolves.n - 1 do
        local presolve = presolves[iPresolve]
        highs:clearSolver()
        REQUIRE(highs:setOptionValue(H.kPresolveString, presolve) ==
            HighsStatus.kOk)
        REQUIRE(highs:run() == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
        local objective = highs:getInfo().objective_function_value
        REQUIRE((math.abs(objective - 1) < 1e-8 or
            math.abs(objective - (2 - 0.5 * tol)) < 1e-8))
    end
    Highs.resetThreadScheduler(true)
end)

-- unstable: with 64-bit HighsInt, the efficacy check in
-- cmirCutGenerationHeuristic fails in debug builds, since flipping the
-- complementation of integer variables with large bounds does not restore their
-- solution values exactly
-- TEST_CASE("large-int-bounds", "[highs_test_mip_solver]", function()
--     local filename =
--         "tests/instances/large-int-bounds.lp"
--     local highs = Highs.new()
--     highs:setOptionValue("output_flag", dev_run)
--     highs:setOptionValue("mip_rel_gap", 0)
--     highs:setOptionValue("mip_abs_gap", 0)
--     highs:readModel(filename)
--     local require_model_status = HighsModelStatus.kOptimal
--     local optimal_objective = 9
--     solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
--     Highs.resetThreadScheduler(true)
-- end)

TEST_CASE("issue-3433", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- conflict analysis used to keep the weaker of two relaxed bounds for the
    -- same domain change, which led to a wrong optimal objective for some seeds
    local filename =
        "tests/instances/issue-3433.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = 19
    local seeds = H.vec(11, 15, 124, 127, 267)
    for iSeed = 0, seeds.n - 1 do
        local seed = seeds[iSeed]
        -- solve resets the options
        highs:setOptionValue("output_flag", dev_run)
        highs:setOptionValue("random_seed", seed)
        highs:setOptionValue("parallel", H.kHighsOffString)
        highs:setOptionValue("mip_rel_gap", 0)
        -- the mip solver would otherwise start from the previous solution
        highs:clearSolver()
        solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3451", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- reduced version of the model in issue 3451. IPX stops with "no progress"
    -- before centring when computing the analytic centre, but the KKT check
    -- reports the solution as optimal. Fixing columns at bounds of this
    -- uncentred point used to make the feasible model infeasible. The same
    -- cause led to a wrong optimal objective in issue 3452
    local filename =
        "tests/instances/issue-3451.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = -135.865250363
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3461", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- model in issue 3461. A row has a coefficient 1.0000010735453797 among
    -- coefficients 1. strengthenInequalities removed residual terms with small
    -- reduced cost from the cover search without accounting for their maximum
    -- contribution, and derived an invalid coefficient, giving the wrong optimal
    -- objective 23138
    local filename =
        "tests/instances/issue-3461.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    highs:setOptionValue("mip_abs_gap", 0)
    highs:readModel(filename)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = 21166
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3478", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- model tolls.lp in issue 3478. HighsLpAggregator dropped coefficients with
    -- |val| <= small_matrix_value without accounting for their contribution
    -- |val| * bound to the aggregated row, which led to invalid cuts and the
    -- wrong optimal objective -6016.354106
    local filename =
        "tests/instances/issue-3478.lp"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    REQUIRE(highs:readModel(filename) == HighsStatus.kOk)
    local require_model_status = HighsModelStatus.kOptimal
    local optimal_objective = -6254.734457
    solve(highs, H.kHighsOnString, require_model_status, optimal_objective)
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("conflict-pool-sync-empty-conflict", "[highs_test_mip_solver]", function()
    -- (the case uses the conflict pool alone, not the Highs class or the MIP solver)
    if not H.HighsConflictPool then SKIP("pending: HighsConflictPool (package 7)") end
    -- an empty conflict, which can be derived when a proof is violated by the
    -- global bounds alone, is stored at the end of the conflict entries and
    -- used to be accessed out of range when synchronising the conflict pools of
    -- the parallel mip solver
    local workerPool = H.HighsConflictPool.new(10, 100)
    local globalPool = H.HighsConflictPool.new(10, 100)
    -- HighsDomainChange domchg{1.0, 0, HighsBoundType::kLower};
    local domchg = H.HighsDomainChange.new()
    domchg.boundval = 1.0
    domchg.column = 0
    domchg.boundtype = HighsBoundType.kLower
    -- (&domchg, 1): a pointer and a count are a vector and the count
    workerPool:addConflictFromOtherPool(H.vec(domchg), 1)
    workerPool:addConflictFromOtherPool(nil, 0)
    REQUIRE(workerPool:getNumConflicts() == 2)

    workerPool:syncConflictPool(globalPool)
    REQUIRE(workerPool:getNumConflicts() == 0)
    REQUIRE(globalPool:getNumConflicts() == 2)

    local ranges = globalPool:getConflictRanges()
    REQUIRE(ranges[0].second - ranges[0].first == 1)
    REQUIRE(ranges[1].second - ranges[1].first == 0)
end)

TEST_CASE("issue-3510", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 6
    lp.num_row_ = 5
    lp.col_cost_ = H.vec(0, 0, 0, 0, 0, 1e6)
    lp.col_lower_ = H.vec(0, 0, 0, -0.003, -0.003, 0)
    lp.col_upper_ = H.vec(1, 1, 1, 0, 0, inf)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger, HighsVarType.kContinuous,
        HighsVarType.kContinuous, HighsVarType.kContinuous)
    lp.row_lower_ = H.vec(0, -inf, -inf, 0, 0.04)
    lp.row_upper_ = H.vec(inf, 0.003, 0.0003, inf, inf)
    lp.a_matrix_.start_ = H.vec(0, 4, 8, 9, 11, 15, 16)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 4, 1, 2, 3, 4, 4, 1, 4, 0, 2, 3, 4, 4)
    lp.a_matrix_.value_ = H.vec(0.000303,
        0.00265844244777602,
        0.0003,
        0.035,
        0.00265844244777602,
        0.0003,
        0.0003,
        0.007,
        0.08,
        1.0,
        2.0,
        1.0,
        1.0,
        1.0,
        -0.04,
        1.0)
    lp.col_names_ = H.vec("c0", "c1", "c2", "c3", "c4", "c5")
    lp.row_names_ = H.vec("r0", "r1", "r2", "r3", "r4")
    local start_index = H.vec(0, 1, 2)
    local start_value = H.vec(1, 1, 0)

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    -- Fourier-Motzkin off was necessaary to expose the bug
    REQUIRE(
        h:setOptionValue("presolve_rule_off", 2 ^ H.kPresolveRuleFourierMotzkin) == -- 1 << kPresolveRuleFourierMotzkin
        HighsStatus.kOk)
    -- First pass uses large coefficient for c5, yielding a large
    -- objective in the original space, thus stressing its irrelevance
    -- to the reduced problem
    for k = 0, 1 do
        REQUIRE(h:passModel(lp) == HighsStatus.kOk)
        REQUIRE(h:setSolution(3, start_index, start_value) ==
            HighsStatus.kOk)
        REQUIRE(h:run() == HighsStatus.kOk)
        REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
        REQUIRE(h:getObjectiveValue() == 0)
        lp.col_cost_[5] = 1.0
    end

    Highs.resetGlobalScheduler(true)
end)

TEST_CASE("issue-3573", "[highs_test_mip_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue(H.kPresolveString, H.kHighsOffString)
    local epsilon = 0.5 * h:getOptions().mip_feasibility_tolerance
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(1, 1)
    lp.col_lower_ = H.vec(2 + epsilon, 0)
    lp.col_upper_ = H.vec(3, 3)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
    lp.row_lower_ = H.vec(3)
    lp.row_upper_ = H.vec(kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1, 1)

    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

    lp.col_lower_[0] = 2
    lp.col_upper_[0] = 3 - epsilon
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

    lp.col_lower_[0] = 2 + 3 * epsilon
    lp.col_upper_[0] = 3 - 3 * epsilon
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kInfeasible)

    Highs.resetThreadScheduler(true)
end)
