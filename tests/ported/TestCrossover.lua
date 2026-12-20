-- Ported from check/TestCrossover.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local kHighsInf = H.kHighsInf

local dev_run = false
local inf = H.kHighsInf -- const double inf = kHighsInf;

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

-- The original declares test_crossover and report ahead of the cases and
-- defines them after the first one; here they are defined first.

-- The original prints the solution if dev_run; the printing is dropped.
local function report(message, lp, solution, basis)
    if not dev_run then return end
    local objective = lp.offset_
    for iCol = 0, lp.num_col_ - 1 do
        local value = solution.col_value[iCol]
        local status = basis.valid and H.utilBasisStatusToString(basis.col_status[iCol]).full_ or ""
        objective = objective + value * lp.col_cost_[iCol]
    end
end

local function test_crossover(highs, lp)
    local return_status
    highs:clear()
    highs:setOptionValue("output_flag", dev_run)
    return_status = highs:passModel(lp)
    REQUIRE(return_status == HighsStatus.kOk)
    highs:run()
    local from_primal_value = H.vec(2, 1)
    local model_status = highs:getModelStatus()
    local info = highs:getInfo()
    local require_optimal_objective = info.objective_function_value

    highs:clearSolver()
    -- Set solution to interior of optimal face
    local solution = H.HighsSolution.new()
    solution.col_value = H.vecCopy(from_primal_value)
    local basis = H.HighsBasis.new()
    report("Before crossover", lp, solution, basis)
    return_status = highs:crossover(solution)
    if model_status == HighsModelStatus.kOptimal then
        REQUIRE(return_status == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == model_status)
        REQUIRE(require_optimal_objective == info.objective_function_value)
    elseif model_status == HighsModelStatus.kInfeasible then
        -- Crossover returns "imprecise" => HighsStatus::kWarning and
        -- HighsModelStatus::kUnknown
        REQUIRE(return_status == HighsStatus.kWarning)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnknown)
    elseif model_status == HighsModelStatus.kUnbounded then
        -- Crossover returns "imprecise" => HighsStatus::kWarning and
        -- HighsModelStatus::kUnknown
        REQUIRE(return_status == HighsStatus.kWarning)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnknown)
    else
        assert(1 == 0)
    end
    report("After crossover", lp, solution, basis)
    report("From Highs", lp, highs:getSolution(), highs:getBasis())

    Highs.resetThreadScheduler(true)
end

-- No commas in test case name.
TEST_CASE("test-crossover", "[highs_crossover]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.crossover then SKIP("pending: Highs:crossover (package 9)") end
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.sense_ = H.ObjSense.kMaximize
    lp.col_cost_ = H.vec(1, 2)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf)
    lp.row_upper_ = H.vec(4)
    lp.a_matrix_.format_ = H.MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2)
    lp.a_matrix_.index_ = H.vec(0, 1)
    lp.a_matrix_.value_ = H.vec(1, 2)
    local df_lp = copy(lp)

    local highs = Highs.new()
    -- From feasible non-vertex for feasible LP
    test_crossover(highs, lp)

    lp = copy(df_lp)
    lp.col_lower_[0] = 4
    test_crossover(highs, lp)

    lp = copy(df_lp)
    lp.col_lower_ = H.vec(4, 2)
    test_crossover(highs, lp)

    lp = copy(df_lp)
    lp.row_lower_ = H.vec(4)
    lp.row_upper_ = H.vec(inf)
    test_crossover(highs, lp)
end)

local solvers = H.vec(H.kPdlpString, H.kHiPdlpString, H.kIpxString)
-- #ifdef HIPO in the original: the build macro is the value H.HIPO
if H.HIPO then H.vecPush(solvers, H.kHipoString) end

TEST_CASE("issue-3459", "[highs_crossover]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.crossover then SKIP("pending: Highs:crossover (package 9)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local objective_value
    local free_row0
    local free_row1

    for k = 0, 1 do
        if k == 0 then
            local model_file = "tests/instances/3459.mps"
            h:readModel(model_file)
            objective_value = 17.555148585
            free_row0 = 10
            free_row1 = 14
        else
            -- This LP has optimal solution
            --
            -- Columns
            -- Ix St  Lo  Up    Pr  Du  Name
            --  0 UB  20  30    30  -4  Tables
            --  1 LB   5   7     5   2  Seats
            --  2 BS  20  40    25   0  Sets_of_chairs
            --
            -- Rows
            -- Ix St  Lo  Up     Pr Du  Name
            --  0 BS  70  90  86.25  0  Assembly
            --  1 BS 100 120 116.25  0  Redundant
            --  2 UB 125 145 145    -6  Finishing
            --
            -- So, in setting up for crossover there are boxed variables at
            -- both lower and upper bounds, and boxed constraints testing
            -- the addition of explicit slacks. Also, row 0 and row 1 can be
            -- made free, so testing the handling of free rows - which are
            -- omitted from IPX
            local lp = H.HighsLp.new()
            lp.sense_ = H.ObjSense.kMaximize
            lp.num_col_ = 3
            lp.num_row_ = 3
            lp.col_cost_ = H.vec(-10, -16, -24)
            lp.col_lower_ = H.vec(20, 5, 20)
            lp.col_upper_ = H.vec(30, 7, 40)
            lp.row_lower_ = H.vec(70, 100, 125)
            lp.row_upper_ = H.vec(90, 120, 145)
            lp.a_matrix_.start_ = H.vec(0, 3, 6, 9)
            lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2, 0, 1, 2)
            lp.a_matrix_.value_ = H.vec(1, 1, 1, 1.25, 2.25, 3, 2, 3, 4)
            lp.col_names_ = H.vec("Tables", "Seats", "Sets_of_chairs")
            lp.row_names_ = H.vec("Assembly", "Redundant", "Finishing")
            objective_value = -980
            if lp.sense_ == H.ObjSense.kMaximize then
                for iCol = 0, lp.num_col_ - 1 do
                    lp.col_cost_[iCol] = lp.col_cost_[iCol] * -1
                end
                objective_value = objective_value * -1
            end
            h:passModel(lp)
            free_row0 = 0
            free_row1 = 1
        end

        local return_status
        local solution = H.HighsSolution.new()
        h:setOptionValue(H.kPresolveString, H.kHighsOffString)
        h:setOptionValue("run_crossover", H.kHighsOffString)

        local function objectiveError()
            return math.abs(h:getObjectiveValue() - objective_value) /
                (1.0 + math.abs(objective_value))
        end

        local function testSolvers(type_)
            for iSolver = 0, solvers.n - 1 do
                local solver = solvers[iSolver]
                h:setOptionValue(H.kSolverString, solver)
                return_status = h:run()
                REQUIRE(return_status == HighsStatus.kOk)
                REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
                REQUIRE(objectiveError() < 1e-6)
                solution = copy(h:getSolution())
                return_status = h:crossover(solution)
                REQUIRE(return_status == HighsStatus.kOk)
                REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
                REQUIRE(objectiveError() < 1e-6)
            end
        end

        testSolvers("original")

        -- Now free two of the rows to test the ability to handle them in
        -- Highs::crossover
        REQUIRE(math.abs(h:getSolution().row_dual[free_row0]) <
            h:getOptions().dual_feasibility_tolerance)
        REQUIRE(math.abs(h:getSolution().row_dual[free_row1]) <
            h:getOptions().dual_feasibility_tolerance)

        REQUIRE(h:changeRowBounds(free_row0, -kHighsInf, kHighsInf) == HighsStatus.kOk)
        REQUIRE(h:changeRowBounds(free_row1, -kHighsInf, kHighsInf) == HighsStatus.kOk)

        testSolvers("with free row")
    end

    Highs.resetThreadScheduler(true)
end)
