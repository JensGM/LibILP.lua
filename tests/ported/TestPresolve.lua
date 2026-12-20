-- Ported from check/TestPresolve.cpp, HiGHS 1.16.0. MIT licence.
--
-- presolve::HPresolve and presolve::HighsPostsolveStack of the original are
-- H.HPresolve and H.HighsPostsolveStack here. The two overloads of
-- Highs::postsolve are told apart by the number of arguments, those of
-- HPresolve::addToMatrix by the type of the row bounds (a number, or a vector
-- of them). Highs::getPresolveOrigColsIndex() returns the vector that the
-- original hands out as a pointer. `1 << kPresolveRuleX` is `2 ^ H.kPresolveRuleX`.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsPresolveStatus = H.HighsPresolveStatus
local HighsVarType = H.HighsVarType
local MatrixFormat = H.MatrixFormat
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

-- const double inf = kHighsInf; (from SpecialLps.h in the original)
local inf = kHighsInf

local dev_run = false

local solvers = H.vec(H.kHighsChooseString, H.kPdlpString,
    H.kHiPdlpString, H.kIpxString)
-- #ifdef HIPO in the original: the build macro is the value H.HIPO
if H.HIPO then H.vecPush(solvers, H.kHipoString) end

local function testAllLpSolversCrossoverOption(
    highs, require_model_status,
    run_crossover, write_solution)
    if write_solution == nil then write_solution = false end
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        -- if (dev_run) highsPrintStringAsHeading(text): dropped
        highs:clearSolver()
        highs:setOptionValue(H.kSolverString, solver)
        highs:setOptionValue("run_crossover", run_crossover)
        local status = highs:run()
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == require_model_status)
        if dev_run and write_solution then highs:writeSolution("", 1) end
    end
end

local function testAllLpSolversCrossoverOn(highs,
                                           require_model_status,
                                           write_solution)
    if write_solution == nil then write_solution = false end
    testAllLpSolversCrossoverOption(highs, require_model_status, H.kHighsOnString)
end

local function testAllLpSolversCrossoverChoose(
    highs, require_model_status,
    write_solution)
    if write_solution == nil then write_solution = false end
    testAllLpSolversCrossoverOption(highs, require_model_status,
        H.kHighsChooseString)
end

local function hasBasisPostsolve(solver)
    if solver == H.kPdlpString or solver == H.kHiPdlpString then return false end
    return true
end

local function doubleEqual(v0, v1)
    return math.abs(v0 - v1) < 1e-8
end

-- void presolveSolvePostsolve(const std::string& model_file,
--                             const bool solve_relaxation = false);
local presolveSolvePostsolve

-- void debugPrimalDualPresolve(const HighsLp& lp, const bool reduces_to_empty,
--                              HighsOptions& options);
local debugPrimalDualPresolve

TEST_CASE("presolve-solve-postsolve-lp", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    local model_file =
        "tests/instances/25fv47.mps"
    presolveSolvePostsolve(model_file)
end)

TEST_CASE("postsolve-no-basis", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local model_file =
        "tests/instances/afiro.mps"
    highs:readModel(model_file)
    highs:run()
    local objective_function_value =
        highs:getInfo().objective_function_value
    highs:clearSolver()
    highs:presolve()
    local presolved_lp = copy(highs:getPresolvedLp())
    local highs1 = Highs.new()
    highs1:setOptionValue("output_flag", dev_run)
    H.vecClear(presolved_lp.integrality_)
    highs1:setOptionValue("presolve", H.kHighsOffString)
    highs1:passModel(presolved_lp)
    highs1:run()
    local solution = copy(highs1:getSolution())
    local status
    for k = 0, 1 do
        status = highs:postsolve(solution)
        if k == 0 then
            -- With dual values, optimality can be identified
            REQUIRE(status == HighsStatus.kOk)
            REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
        else
            -- Without dual values, optimality can't be identified
            REQUIRE(status == HighsStatus.kWarning)
            REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnknown)
        end
        REQUIRE(math.abs(highs:getInfo().objective_function_value -
                objective_function_value) <=
            1e-8 * math.max(1.0, math.abs(objective_function_value)))
        -- Compare the primal solution for the reduced and original problem
        local postsolve_solution = copy(highs:getSolution())
        local original_col_indices = highs:getPresolveOrigColsIndex()
        --    const HighsInt* original_row_indices =
        --    highs.getPresolveOrigRowsIndex();
        for iCol = 0, presolved_lp.num_col_ - 1 do
            local original_iCol = original_col_indices[iCol]
            -- Skip columns added by presolve (e.g. FME objective reformulation)
            -- (`continue` in the original)
            if original_iCol < highs:getNumCol() then
                REQUIRE(doubleEqual(solution.col_value[iCol],
                    postsolve_solution.col_value[original_iCol]))
            end
        end
        solution.dual_valid = false
        H.vecClear(solution.col_dual)
        H.vecClear(solution.row_dual)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("presolve-solve-postsolve-mip", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local model_file =
        "tests/instances/flugpl.mps"
    presolveSolvePostsolve(model_file)
end)

TEST_CASE("presolve-solve-postsolve-relaxation", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    local model_file =
        "tests/instances/flugpl.mps"
    presolveSolvePostsolve(model_file, true)
end)

TEST_CASE("presolve", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local SpecialLps = dofile("tests/ported/SpecialLps.lua")
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    -- Make sure that an empty LP returns kNotReduced
    local presolved_model = highs:getPresolvedModel()
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kNotReduced)

    local model_file
    model_file = "tests/instances/adlittle.mps"
    highs:readModel(model_file)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kReduced)
    REQUIRE(not presolved_model:isEmpty())

    model_file = "tests/instances/gas11.mps"
    highs:readModel(model_file)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() ==
        HighsPresolveStatus.kUnboundedOrInfeasible)
    REQUIRE(presolved_model:isEmpty())

    local lp = HighsLp.new()
    local require_model_status
    local optimal_objective
    local special_lps = SpecialLps.new()

    require_model_status = special_lps:scipLpi3Lp(lp)
    highs:passModel(lp)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kInfeasible)
    REQUIRE(highs:getModelStatus() == require_model_status)
    REQUIRE(presolved_model:isEmpty())

    require_model_status, optimal_objective = special_lps:distillationLp(lp)
    -- Have to set matrix dimensions to match presolved_model.lp_
    lp:setMatrixDimensions()
    highs:passModel(lp)
    -- Disable Fourier-Motzkin so this LP is not reduced
    highs:setOptionValue("presolve_rule_off", 2 ^ H.kPresolveRuleFourierMotzkin) -- 1 << kPresolveRuleFourierMotzkin
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(lp:equalButForNames(presolved_model.lp_))
    REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kNotReduced)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kNotset)
    REQUIRE(not presolved_model:isEmpty())
    highs:setOptionValue("presolve_rule_off", 0)

    require_model_status = special_lps:primalDualInfeasible1Lp(lp)
    highs:passModel(lp)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kInfeasible)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
    REQUIRE(presolved_model:isEmpty())
end)

TEST_CASE("empty-row", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-7.0, -6.0, -5.0)
    lp.col_lower_ = H.vec(-73.0, -83.0, -94.0)
    lp.col_upper_ = H.vec(62.0, 96.0, 62.0)
    lp.row_lower_ = H.vec(-19.0)
    lp.row_upper_ = H.vec(11.0)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 0)
    -- LP has empty constraint matrix so doesn't need to be presolved,
    -- and shouldn't be since this would cause vacuous null pointer
    -- operation in util/HighsMatrixSlice.h (see #1531)
    highs:passModel(lp)
    highs:run()
    local solution = highs:getSolution()
    local basis = highs:getBasis()
    REQUIRE(solution.row_value.n == lp.num_row_)
    REQUIRE(basis.row_status.n == lp.num_row_)

    Highs.resetThreadScheduler(true)
end)

function presolveSolvePostsolve(model_file,
                                solve_relaxation)
    if solve_relaxation == nil then solve_relaxation = false end
    local highs0 = Highs.new()
    local highs1 = Highs.new()
    highs0:setOptionValue("output_flag", dev_run)
    highs1:setOptionValue("output_flag", dev_run)
    local return_status
    highs0:readModel(model_file)
    highs0:setOptionValue("solve_relaxation", solve_relaxation)
    return_status = highs0:presolve()
    REQUIRE(return_status == HighsStatus.kOk)
    local model_presolve_status = highs0:getModelPresolveStatus()
    if model_presolve_status == HighsPresolveStatus.kTimeout then
        -- if (dev_run) printf: dropped
    end
    REQUIRE(model_presolve_status ~= HighsPresolveStatus.kUnboundedOrInfeasible)
    local lp = copy(highs0:getPresolvedLp())
    local use_mip_solver = lp:isMip() and not solve_relaxation
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        -- This tests basis postsolve, so ensure that we skip solvers that
        -- don't have crossover
        -- (`if (!hasBasisPostsolve(solver)) continue;` in the original)
        if hasBasisPostsolve(solver) then
            highs1:passModel(lp)
            highs1:setOptionValue("solve_relaxation", solve_relaxation)
            highs1:setOptionValue("presolve", H.kHighsOffString)
            if not use_mip_solver then highs1:setOptionValue(H.kSolverString, solver) end
            highs1:run()
            REQUIRE(highs1:getModelStatus() == HighsModelStatus.kOptimal)
            local solution = copy(highs1:getSolution())
            local objective_value = highs1:getInfo().objective_function_value
            if use_mip_solver then
                return_status = highs0:postsolve(solution)
                REQUIRE(return_status == HighsStatus.kWarning)
                local model_status = highs0:getModelStatus()
                REQUIRE(model_status == HighsModelStatus.kUnknown)
                local dl_objective_value = math.abs(
                    highs0:getInfo().objective_function_value - objective_value)
                REQUIRE(dl_objective_value < 1e-9)
                REQUIRE(highs0:getInfo().primal_solution_status ==
                    H.kSolutionStatusFeasible)
                local _, mip_feasibility_tolerance =
                    highs0:getOptionValue("mip_feasibility_tolerance")
                REQUIRE(highs0:getInfo().max_integrality_violation <=
                    mip_feasibility_tolerance)
                break
            else
                local basis = copy(highs1:getBasis())
                REQUIRE(basis.valid)
                return_status = highs0:postsolve(solution, basis)
                REQUIRE(return_status == HighsStatus.kOk)
                local model_status = highs0:getModelStatus()
                REQUIRE(model_status == HighsModelStatus.kOptimal)
                REQUIRE(highs0:getInfo().simplex_iteration_count <= 0)
            end
        end
    end

    Highs.resetThreadScheduler(true)
end

local function zeroCostColSing()
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1

    --  H.vecPush(lp.a_matrix_.start_, 0) -- NB Initial HighsLp::a_matrix has
    --  start_[0]=0;
    H.vecPush(lp.a_matrix_.start_, 1)
    H.vecPush(lp.a_matrix_.start_, 2)

    H.vecPush(lp.a_matrix_.index_, 0)
    H.vecPush(lp.a_matrix_.value_, 0.5)

    H.vecPush(lp.a_matrix_.index_, 0)
    H.vecPush(lp.a_matrix_.value_, 0.5)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.row_lower_, 0.1)
    H.vecPush(lp.row_upper_, 0.9)

    H.vecPush(lp.col_cost_, 0)
    H.vecPush(lp.col_cost_, 1)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local status = highs:passModel(lp)
    assert(status == HighsStatus.kOk)

    status = highs:run()

    Highs.resetThreadScheduler(true)

    return status
end

-- handled by doubleton equality
local function colSingDoubletonEquality()
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 2

    --  H.vecPush(lp.a_matrix_.start_, 0) -- NB Initial HighsLp::a_matrix has
    --  start_[0]=0;
    H.vecPush(lp.a_matrix_.start_, 2)
    H.vecPush(lp.a_matrix_.start_, 3)
    H.vecPush(lp.a_matrix_.start_, 4)
    H.vecPush(lp.a_matrix_.start_, 5)

    H.vecPush(lp.a_matrix_.index_, 0)
    H.vecPush(lp.a_matrix_.index_, 1)
    H.vecPush(lp.a_matrix_.index_, 0)
    H.vecPush(lp.a_matrix_.index_, 1)
    H.vecPush(lp.a_matrix_.index_, 1)

    H.vecPush(lp.a_matrix_.value_, 0.5)
    H.vecPush(lp.a_matrix_.value_, 0.5)
    H.vecPush(lp.a_matrix_.value_, 1)
    H.vecPush(lp.a_matrix_.value_, 1)
    H.vecPush(lp.a_matrix_.value_, 1)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.row_lower_, 1)
    H.vecPush(lp.row_upper_, 1)

    H.vecPush(lp.row_lower_, 0)
    H.vecPush(lp.row_upper_, 1)

    H.vecPush(lp.col_cost_, 1)
    H.vecPush(lp.col_cost_, 2)
    H.vecPush(lp.col_cost_, 1)
    H.vecPush(lp.col_cost_, 1)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local status = highs:passModel(lp)
    assert(status == HighsStatus.kOk)

    status = highs:run()

    Highs.resetThreadScheduler(true)

    return status
end

local function colSingDoubletonInequality()
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 2

    --  H.vecPush(lp.a_matrix_.start_, 0) -- NB Initial HighsLp::a_matrix has
    --  start_[0]=0;
    H.vecPush(lp.a_matrix_.start_, 2)
    H.vecPush(lp.a_matrix_.start_, 3)
    H.vecPush(lp.a_matrix_.start_, 4)
    H.vecPush(lp.a_matrix_.start_, 5)

    H.vecPush(lp.a_matrix_.index_, 0)
    H.vecPush(lp.a_matrix_.index_, 1)
    H.vecPush(lp.a_matrix_.index_, 0)
    H.vecPush(lp.a_matrix_.index_, 1)
    H.vecPush(lp.a_matrix_.index_, 1)

    H.vecPush(lp.a_matrix_.value_, 0.5)
    H.vecPush(lp.a_matrix_.value_, 0.5)
    H.vecPush(lp.a_matrix_.value_, 1)
    H.vecPush(lp.a_matrix_.value_, 1)
    H.vecPush(lp.a_matrix_.value_, 1)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.row_lower_, 0)
    H.vecPush(lp.row_upper_, 1)

    H.vecPush(lp.row_lower_, 0)
    H.vecPush(lp.row_upper_, 1)

    H.vecPush(lp.col_cost_, 1)
    H.vecPush(lp.col_cost_, 2)
    H.vecPush(lp.col_cost_, 1)
    H.vecPush(lp.col_cost_, 1)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local status = highs:passModel(lp)
    assert(status == HighsStatus.kOk)

    status = highs:run()

    Highs.resetThreadScheduler(true)

    return status
end

-- handled by doubleton equality
local function twoColSingDoubletonEquality()
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1

    --  H.vecPush(lp.a_matrix_.start_, 0) -- NB Initial HighsLp::a_matrix has
    --  start_[0]=0;
    H.vecPush(lp.a_matrix_.start_, 1)
    H.vecPush(lp.a_matrix_.start_, 2)

    H.vecPush(lp.a_matrix_.index_, 0)
    H.vecPush(lp.a_matrix_.index_, 0)

    H.vecPush(lp.a_matrix_.value_, 1)
    H.vecPush(lp.a_matrix_.value_, 1)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.row_lower_, 1)
    H.vecPush(lp.row_upper_, 1)

    H.vecPush(lp.col_cost_, 1)
    H.vecPush(lp.col_cost_, 2)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local status = highs:passModel(lp)
    assert(status == HighsStatus.kOk)

    status = highs:run()

    Highs.resetThreadScheduler(true)

    return status
end

-- handled by special case.
local function twoColSingDoubletonInequality()
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1

    --  H.vecPush(lp.a_matrix_.start_, 0) -- NB Initial HighsLp::a_matrix has
    --  start_[0]=0;
    H.vecPush(lp.a_matrix_.start_, 1)
    H.vecPush(lp.a_matrix_.start_, 2)

    H.vecPush(lp.a_matrix_.index_, 0)
    H.vecPush(lp.a_matrix_.index_, 0)

    H.vecPush(lp.a_matrix_.value_, 1)
    H.vecPush(lp.a_matrix_.value_, 1)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.col_lower_, 0)
    H.vecPush(lp.col_upper_, 1)

    H.vecPush(lp.row_lower_, 0)
    H.vecPush(lp.row_upper_, 1)

    H.vecPush(lp.col_cost_, 1)
    H.vecPush(lp.col_cost_, 2)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local status = highs:passModel(lp)
    assert(status == HighsStatus.kOk)

    highs:run()
    status = highs:run()

    Highs.resetThreadScheduler(true)

    return status
end

-- No commas in test case name.
TEST_CASE("zero-cost", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local status = zeroCostColSing()
    local str = H.highsStatusToString(status)
    CHECK(str == "OK")
end)

TEST_CASE("col-sing-doubleton-eq", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local status = colSingDoubletonEquality()
    local str = H.highsStatusToString(status)
    CHECK(str == "OK")
end)

TEST_CASE("col-sing-doubleton-ineq", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local status = colSingDoubletonInequality()
    local str = H.highsStatusToString(status)
    CHECK(str == "OK")
end)

TEST_CASE("two-col-sing-doubleton-eq", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local status = twoColSingDoubletonEquality()
    local str = H.highsStatusToString(status)
    CHECK(str == "OK")
end)

TEST_CASE("two-col-sing-doubleton-ineq", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local status = twoColSingDoubletonInequality()
    local str = H.highsStatusToString(status)
    REQUIRE(str == "OK")
end)

TEST_CASE("presolve-issue-425", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    -- Infeasible LP
    local lp = HighsLp.new()
    lp.num_col_ = 4
    lp.num_row_ = 4

    --  H.vecPush(lp.a_matrix_.start_, 0)  -- NB Initial HighsLp::a_matrix has
    --  start_[0]=0;
    H.vecPush(lp.a_matrix_.start_, 3)
    H.vecPush(lp.a_matrix_.start_, 5)
    H.vecPush(lp.a_matrix_.start_, 6)
    H.vecPush(lp.a_matrix_.start_, 7)

    H.vecPush(lp.a_matrix_.index_, 0)
    H.vecPush(lp.a_matrix_.value_, 1)
    H.vecPush(lp.a_matrix_.index_, 2)
    H.vecPush(lp.a_matrix_.value_, 1)
    H.vecPush(lp.a_matrix_.index_, 3)
    H.vecPush(lp.a_matrix_.value_, 1)

    H.vecPush(lp.a_matrix_.index_, 1)
    H.vecPush(lp.a_matrix_.value_, 2)
    H.vecPush(lp.a_matrix_.index_, 3)
    H.vecPush(lp.a_matrix_.value_, 1)

    H.vecPush(lp.a_matrix_.index_, 3)
    H.vecPush(lp.a_matrix_.value_, 1)

    H.vecPush(lp.a_matrix_.index_, 3)
    H.vecPush(lp.a_matrix_.value_, 1)

    H.vecAssign(lp.col_lower_, lp.num_col_, 0)
    H.vecAssign(lp.col_upper_, lp.num_col_, kHighsInf)

    local b = H.vec(1, 2, 2, 4)
    lp.row_lower_ = H.vecCopy(b)
    lp.row_upper_ = H.vecCopy(b)

    H.vecPush(lp.col_cost_, 1)
    H.vecPush(lp.col_cost_, 1)
    H.vecPush(lp.col_cost_, 1)
    H.vecPush(lp.col_cost_, 2)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local status = highs:passModel(lp)
    REQUIRE(status == HighsStatus.kOk)

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("postsolve-reduced-to-empty", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    -- Read MIP model "egout"
    local model_file =
        "tests/instances/egout.mps"
    highs:readModel(model_file)

    -- Turn into LP
    local vars = H.vecNew(highs:getNumCol(), 1)
    local integral = H.vecNew(highs:getNumCol(),
        HighsVarType.kContinuous)
    -- (the overload by mask: a mask and the integrality of every column)
    highs:changeColsIntegrality(vars, integral)

    -- Presolve
    local presolveStatus = highs:presolve()
    REQUIRE(presolveStatus == HighsStatus.kOk)

    -- Presolve reduced the problem to empty
    REQUIRE(highs:getModelPresolveStatus() ==
        HighsPresolveStatus.kReducedToEmpty)

    -- Set up empty solution
    local hsol = H.HighsSolution.new()
    hsol.value_valid = true
    hsol.dual_valid = true

    -- Postsolve solution
    local postsolveStatus = highs:postsolve(hsol)
    REQUIRE(postsolveStatus == HighsStatus.kOk)

    -- Postsolved solution should be feasible / optimal
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(highs:getInfo().num_primal_infeasibilities == 0)
    REQUIRE(highs:getInfo().num_dual_infeasibilities == 0)
end)

TEST_CASE("write-presolved-model", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/write-presolved-model"
    local presolved_model_file = test_name .. ".mps"
    local model_file =
        "tests/instances/afiro.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    highs:presolve()
    highs:writePresolvedModel(presolved_model_file)
    -- Read and solve the presolved model using a new Highs instance
    local highs1 = Highs.new()
    highs1:setOptionValue("output_flag", dev_run)
    highs1:readModel(presolved_model_file)
    highs1:run()
    -- Extract the optimal solution and basis
    local solution = copy(highs1:getSolution())
    local basis = copy(highs1:getBasis())
    -- Perform postsolve using the optimal solution and basis for the
    -- presolved model
    highs:postsolve(solution, basis)
    -- The solution should be optimal, so no solver is run, and
    -- simplex_iteration_count is -1
    REQUIRE(highs:getInfo().simplex_iteration_count == -1)
    os.remove(presolved_model_file)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("presolve-issue-2095", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Exposed a segfault in presolve
    local model_file =
        "tests/instances/issue-2095.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kReduced)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("presolve-only-at-root", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local model_file = "tests/instances/rgn.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    -- Allow only presolve at root node
    highs:setOptionValue("mip_root_presolve_only", true)
    highs:readModel(model_file)
    REQUIRE(highs:run() == HighsStatus.kOk)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("lifting-for-probing", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local model_file =
        "tests/instances/gesa2.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    -- Enable lifting for probing
    highs:setOptionValue("mip_lifting_for_probing", 1)
    highs:readModel(model_file)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
end)

TEST_CASE("presolve-issue-2388", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Exposed incorrectly declaring infeasibility in MIP presolve
    local model_file =
        "tests/instances/issue-2388.lp"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() ==
        HighsPresolveStatus.kReducedToEmpty)
end)

TEST_CASE("presolve-issue-2402", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Exposed incorrectly declaring optimal when infeasible due to bug
    -- in MIP presolve
    local model_file =
        "tests/instances/issue-2402.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kInfeasible)
end)

TEST_CASE("presolve-issue-2446", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- Exposed incorrectly declaring infeasibility in MIP presolve
    local model_file =
        "tests/instances/issue-2446.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kReduced)
end)

TEST_CASE("presolve-solve-postsolve-no-col-dual", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local model_file =
        "tests/instances/afiro.mps"
    highs:readModel(model_file)
    highs:presolve()
    local presolved_lp = copy(highs:getPresolvedLp())
    local highs1 = Highs.new()
    highs1:setOptionValue("output_flag", dev_run)
    highs1:setOptionValue("presolve", H.kHighsOffString)
    highs1:passModel(presolved_lp)
    highs1:run()
    local solution = copy(highs1:getSolution())

    -- Perform postsolve using the optimal solution and basis for the
    -- presolved model
    REQUIRE(highs:postsolve(solution) == HighsStatus.kOk)

    -- If row duals are supplied, then column duals must also be suppplied
    H.vecClear(solution.col_dual)
    REQUIRE(highs:postsolve(solution) == HighsStatus.kError)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("presolve-egout-ac", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    -- Tests the case where, for this model when run_crossover is off,
    -- sparsify is used to reduce the LP to empty. However, when
    -- starting from an empty LP, basis postsolve is always used
    --
    -- Since no longer reducing egout-ac.mps to empty, this test is of
    -- no value
    local model_file =
        "tests/instances/egout-ac.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:setOptionValue("presolve_rule_logging", true) == HighsStatus.kOk)
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
    -- Firstly check that pure presolve reduces the LP to empty
    REQUIRE(h:presolve() == HighsStatus.kOk)
    -- Ensure that sparsify isn't called
    REQUIRE(h:getPresolveLog().rule[H.kPresolveRuleSparsify].call == 0)

    local presolved_lp = h:getPresolvedLp()
    REQUIRE(presolved_lp.num_col_ == 0)
    REQUIRE(presolved_lp.num_row_ == 0)

    local solution = H.HighsSolution.new()
    local basis = H.HighsBasis.new()
    basis.useful = true
    solution.value_valid = true
    solution.dual_valid = true
    -- Check that postsolve with the empty solution and basis runs OK -
    -- ie doesn't trigger assert due to sparsify having been used
    REQUIRE(h:postsolve(solution, basis) == HighsStatus.kOk)

    -- Check that when using IPM with crossover presolve reduces the LP
    -- to empty without using sparsify (since basis postsolve may have
    -- been required) and postsolve is OK
    REQUIRE(h:setOptionValue("solver", H.kIpmString) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getPresolveLog().rule[H.kPresolveRuleSparsify].call == 0)
    REQUIRE(h:getRunData().presolved_model_num_col == 0)
    REQUIRE(h:getRunData().presolved_model_num_row == 0)
    REQUIRE(h:getRunData().presolved_model_num_nz == 0)

    -- Check that pure presolve reduces the LP to empty without using
    -- sparsify (since options settings are for IPM with crossover) and
    -- basis postsolve may have been required
    REQUIRE(h:presolve() == HighsStatus.kOk)
    REQUIRE(h:getPresolveLog().rule[H.kPresolveRuleSparsify].call == 0)
    REQUIRE(h:getRunData().presolved_model_num_col == 0)
    REQUIRE(h:getRunData().presolved_model_num_row == 0)
    REQUIRE(h:getRunData().presolved_model_num_nz == 0)

    REQUIRE(h:postsolve(solution, basis) == HighsStatus.kOk)
    REQUIRE(h:clearSolver() == HighsStatus.kOk)

    -- Now, with crossover off, check that presolve uses sparsify and
    -- postsolve is correct
    REQUIRE(h:setOptionValue("run_crossover", H.kHighsOffString) ==
        HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getPresolveLog().rule[H.kPresolveRuleSparsify].call > 0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("dual-bound-tightening", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- MIP
    local model_file =
        "tests/instances/gesa2.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)

    -- complement variables to get code coverage
    local lp = copy(highs:getLp())
    -- (std::transform with [](double v) { return -v; } in the original)
    for iEl = 0, lp.a_matrix_.value_.n - 1 do lp.a_matrix_.value_[iEl] = -lp.a_matrix_.value_[iEl] end
    for iCol = 0, lp.col_cost_.n - 1 do lp.col_cost_[iCol] = -lp.col_cost_[iCol] end
    for iCol = 0, lp.col_upper_.n - 1 do lp.col_upper_[iCol] = -lp.col_upper_[iCol] end
    for iCol = 0, lp.col_lower_.n - 1 do lp.col_lower_[iCol] = -lp.col_lower_[iCol] end
    lp.col_lower_, lp.col_upper_ = lp.col_upper_, lp.col_lower_ -- std::swap

    highs:passModel(lp)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
end)

TEST_CASE("presolve-rule-off", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local model = "afiro"
    local model_file =
        "tests/instances/" .. model .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:readModel(model_file)
    h:setOptionValue("log_dev_level", 1)
    h:setOptionValue("presolve_rule_logging", true)
    local full_presolve_num_col, full_presolve_num_row
    -- Run presolve with and without aggregator
    for k = 0, 1 do
        h:presolve()
        if k == 0 then
            full_presolve_num_col = h:getPresolvedLp().num_col_
            full_presolve_num_row = h:getPresolvedLp().num_row_
            local presolve_log = copy(h:getPresolveLog())
            REQUIRE(presolve_log.rule[H.kPresolveRuleAggregator].col_removed > 0)
            local presolve_rule_off = 2 ^ H.kPresolveRuleAggregator -- 1 << kPresolveRuleAggregator
            h:setOptionValue("presolve_rule_off", presolve_rule_off)
        elseif k > 0 then
            local presolve_num_col = h:getPresolvedLp().num_col_
            local presolve_num_row = h:getPresolvedLp().num_row_
            REQUIRE(presolve_num_col > full_presolve_num_col)
            REQUIRE(presolve_num_row > full_presolve_num_row)
        end
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("presolve-issue-2874", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- MIP triggered a crash
    local model_file =
        "tests/instances/issue-2874-3.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kInfeasible)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("presolve-light", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local model_file =
        "tests/instances/afiro.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)
    local presolved_num_col
    local presolved_num_row
    local presolved_num_nz
    for k = 0, 1 do
        REQUIRE(highs:presolve() == HighsStatus.kOk)
        REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kReduced)
        local presolved_lp = highs:getPresolvedLp()
        if k == 1 then
            REQUIRE(presolved_lp.num_col_ > presolved_num_col)
            REQUIRE(presolved_lp.num_row_ > presolved_num_row)
            REQUIRE(presolved_lp:numNz() > presolved_num_nz)
        end
        presolved_num_col = presolved_lp.num_col_
        presolved_num_row = presolved_lp.num_row_
        presolved_num_nz = presolved_lp:numNz()

        highs:setOptionValue("presolve_mode", H.kPresolveModeLight)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("presolve-initial-sweep-postsolve", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    if dev_run then
        highs:setOptionValue("log_dev_level", 1)
        highs:setOptionValue("presolve_rule_logging", true)
    end
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(0, 1, 2)
    lp.col_lower_ = H.vec(1, 2, 0)
    lp.col_upper_ = H.vec(1, kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(-kHighsInf)
    lp.row_upper_ = H.vec(5)
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 3)
    lp.a_matrix_.index_ = H.vec(0, 0, 0)
    lp.a_matrix_.value_ = H.vec(3, 2, -1)
    highs:passModel(lp)
    -- Presolved to empty, so no simplex iterations if postsolve is correct
    highs:run()
    REQUIRE(highs:getRunData().presolved_model_num_col == 0)
    REQUIRE(highs:getRunData().presolved_model_num_row == 0)
    REQUIRE(highs:getInfo().simplex_iteration_count == 0)
    if dev_run then highs:writeSolution("", 1) end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("presolve-initial-sweep", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    if dev_run then
        highs:setOptionValue("log_dev_level", 1)
        highs:setOptionValue("presolve_rule_logging", true)
    end
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-1, 1)
    lp.col_lower_ = H.vec(1, 0)
    lp.col_upper_ = H.vec(1, kHighsInf)
    lp.row_lower_ = H.vec(-kHighsInf)
    lp.row_upper_ = H.vec(5)
    lp.a_matrix_.start_ = H.vec(0, 1, 1)
    lp.a_matrix_.index_ = H.vec(0)
    lp.a_matrix_.value_ = H.vec(3)
    local pass_model_status = HighsStatus.kOk
    for k = 0, 1 do
        REQUIRE(highs:passModel(lp) == pass_model_status)
        highs:run()
        REQUIRE(highs:getRunData().presolved_model_num_col == 0)
        REQUIRE(highs:getRunData().presolved_model_num_row == 0)
        if k == 0 then
            -- Remove the empty column
            lp.num_col_ = 1
            lp.col_cost_ = H.vec(-1)
            lp.col_lower_ = H.vec(1)
            lp.col_upper_ = H.vec(1)
            lp.a_matrix_.start_ = H.vec(0, 1)
        elseif k == 1 then
            REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
        end
        if dev_run then highs:writeSolution("", 1) end
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("presolve-initial-sweep-all", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    -- Tests all cases in initial sweep
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve_mode", H.kPresolveModeLight)
    if dev_run then highs:setOptionValue("presolve_rule_logging", true) end
    local lp = HighsLp.new()
    lp.num_col_ = 7
    lp.num_row_ = 4
    lp.col_cost_ = H.vec(1, 1, 1, 1, 1, 1, 1)
    lp.col_lower_ = H.vec(0, 1, 0, 1, 1, -kHighsInf, 0)
    lp.col_upper_ = H.vec(1, 1, kHighsInf, 3, 1, 1, 1)
    lp.row_lower_ = H.vec(2, 8, 10, 13)
    lp.row_upper_ = H.vec(4, 9, 16, 26)
    lp.a_matrix_.start_ = H.vec(0, 1, 5, 6, 6, 10, 12, 13)
    lp.a_matrix_.index_ = H.vec(2, 0, 1, 2, 3, 0, 0, 1, 2, 3, 2, 3, 2)
    lp.a_matrix_.value_ = H.vec(6, 1, 4, 7, 11, 2, 3, 5, 8, 12, 9, 13, 10)
    -- Cols 1 and 4 fixed at 1; col 3 empty (fixed at LB = 1) then
    --
    -- Rows 0 and 3 singletons; row 1 empty
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)

    testAllLpSolversCrossoverChoose(highs, HighsModelStatus.kOptimal)
    if dev_run then highs:writeSolution("", 1) end

    -- Add a redundant row
    local index = H.vec(0, 5, 6)
    local value = H.vec(1, 1, 1)
    highs:addRow(-kHighsInf, 4, 3, index, value)

    testAllLpSolversCrossoverChoose(highs, HighsModelStatus.kOptimal)
    if dev_run then highs:writeSolution("", 1) end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("bound_implied", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- MIP
    local model_file =
        "tests/instances/bound_implied.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-2962", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    -- Model that exposes the case where zeroCostSingleton in postsolve
    -- requires the column to inherit the basic status of the row
    local model_file =
        "tests/instances/p0548.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("solve_relaxation", true)
    h:setOptionValue("presolve_rule_logging", true)

    h:readModel(model_file)
    testAllLpSolversCrossoverChoose(h, HighsModelStatus.kOptimal)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("add-to-matrix", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    -- Build a simple LP: min x0 + x1 s.t. x0 + x1 >= 2, 0 <= x0,x1 <= 3
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(1, 1)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(3, 3)
    lp.row_lower_ = H.vec(2)
    lp.row_upper_ = H.vec(kHighsInf)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1, 1)

    local options = H.HighsOptions.new()
    options.output_flag = dev_run
    local postsolve_stack = H.HighsPostsolveStack.new()
    postsolve_stack:initializeIndexMaps(lp.num_row_, lp.num_col_)

    local hpresolve = H.HPresolve.new()
    hpresolve:setInput(lp, options, 0)
    REQUIRE(hpresolve:okSetupPresolveDataStructures())

    -- Add a single redundant row: x0 + x1 <= 10
    local indices = H.vec(0, 1)
    local values = H.vec(1.0, 1.0)
    REQUIRE(hpresolve:addToMatrix(postsolve_stack, -kHighsInf, 10.0, indices,
        values))
    REQUIRE(lp.num_row_ == 2)

    -- Add multiple redundant rows: x0 <= 5, x1 <= 5
    local multi_indices = H.vec(H.vec(0), H.vec(1))
    local multi_values = H.vec(H.vec(1.0), H.vec(1.0))
    local lower = H.vec(-kHighsInf, -kHighsInf)
    local upper = H.vec(5, 5)
    REQUIRE(hpresolve:addToMatrix(postsolve_stack, lower, upper, multi_indices,
        multi_values))
    REQUIRE(lp.num_row_ == 4)

    -- Rebuild a_matrix_ from internal triplet structure
    hpresolve:shrinkProblem(postsolve_stack)

    -- Solve the augmented LP with presolve on and off to verify correctness
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("presolve", "off")
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:run()
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getInfo().objective_function_value == 2.0)

    h:setOptionValue("presolve", "on")
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:run()
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getInfo().objective_function_value == 2.0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("max-lp-dual-postsolve", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    -- Start with blending problem
    local lp = HighsLp.new()
    lp.model_name_ = "blending"
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(8, 10)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(120, 210)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(0.3, 0.7, 0.5, 0.5)
    lp.sense_ = ObjSense.kMaximize
    lp.offset_ = 0
    h:passModel(lp)

    REQUIRE(h:setOptionValue("solver", H.kIpxString) == HighsStatus.kOk)
    REQUIRE(h:setOptionValue("run_crossover", H.kHighsOffString) ==
        HighsStatus.kOk)

    h:run()
    if dev_run then h:writeSolution("", H.kSolutionStylePretty) end
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

    local optimal_objective = h:getObjectiveValue()
    local solution = copy(h:getSolution())

    -- Add a redundant constraint that's removed in presolve so that
    -- postsolve must be performed
    local index = H.vec(0, 1)
    local value = H.vec(1, 1)
    REQUIRE(h:addRow(-inf, 1000, 2, index, value) ==
        HighsStatus.kOk)
    h:clearSolver()

    h:run()
    if dev_run then h:writeSolution("", H.kSolutionStylePretty) end
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

    REQUIRE(doubleEqual(optimal_objective, h:getObjectiveValue()))
    -- Check that the dual values are unchanged for the original problem
    for iCol = 0, lp.num_col_ - 1 do
        REQUIRE(
            doubleEqual(solution.col_dual[iCol], h:getSolution().col_dual[iCol]))
    end
    for iRow = 0, lp.num_row_ - 1 do
        REQUIRE(
            doubleEqual(solution.row_dual[iRow], h:getSolution().row_dual[iRow]))
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3140", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    if dev_run then
        highs:setOptionValue("log_dev_level", 1)
        highs:setOptionValue("presolve_rule_logging", true)
    end
    local lp = HighsLp.new()
    lp.num_col_ = 9
    lp.num_row_ = 5
    lp.col_cost_ = H.vec(4, 0, 0, -3, -1, 4, -4, 1, -4)
    lp.col_lower_ = H.vec(0, 1, 0, 0, 0, 0, 0, 0, 0)
    lp.col_upper_ = H.vec(10, 9, 0, 8, 9, 6, 5, 7, 7)
    lp.row_lower_ = H.vec(8, -kHighsInf, -1, 1, -kHighsInf)
    lp.row_upper_ = H.vec(8, -3, -1, kHighsInf, 3)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 2, 3, 3, 5, 7, 9, 11, 13, 15)
    lp.a_matrix_.index_ = H.vec(1, 2, 0, 0, 3, 3, 4, 0, 3, 2, 3, 2, 4, 0, 1)
    lp.a_matrix_.value_ = H.vec(-3, -2, 1, 2, 1, -3, 2, 1, -3, -1, 1, 1, 3, -3, -2)

    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    REQUIRE(highs:presolve() == HighsStatus.kOk)
    REQUIRE(highs:getModelPresolveStatus() == HighsPresolveStatus.kReduced)
    -- No longer reduced to empty with dominated column rule off (#3342)
    --
    -- HighsPresolveStatus::kReducedToEmpty);

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("dual-bound-relaxation-unbounded", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    -- LP: Primal infeasible or unbounded in presolve leads to solving
    -- the original LP with primal simplex to determine infeasible or
    -- unbounded
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, -5, 0)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, 1)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(0, 1)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, -1, -1, 1, -1, 1)

    -- The feasible ray x0 = x1 = t, x2 = 0 has objective -5*t.
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnbounded)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("presolve-light-no-crossover", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local source = "instances" -- "miplib2017";
    local model = "adlittle"   -- "germanrr";  //"neos-2746589-doon";//
    local type = "mps"
    local filename =
        (source == "instances" and "tests/instances"
            or "/srv/" .. source) ..
        "/" .. model .. "." .. type .. (source == "instances" and "" or ".gz")

    REQUIRE(h:readModel(filename) == HighsStatus.kOk)

    REQUIRE(h:setOptionValue("presolve_mode", H.kPresolveModeLight) ==
        HighsStatus.kOk)
    REQUIRE(h:setOptionValue("solve_relaxation", true) == HighsStatus.kOk)
    testAllLpSolversCrossoverChoose(h, HighsModelStatus.kOptimal)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-non-stop-initial-sweep", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    -- Exposed error if initial sweep is interrupted
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(0, 0, 0)
    lp.col_lower_ = H.vec(-kHighsInf, -1, -kHighsInf)
    lp.col_upper_ = H.vec(kHighsInf, -1, kHighsInf)
    lp.row_lower_ = H.vec(0)
    lp.row_upper_ = H.vec(0)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2)
    lp.a_matrix_.index_ = H.vec(0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1)

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    REQUIRE(h:passModel(lp) == HighsStatus.kOk)

    h:setOptionValue("presolve_reduction_limit", 0)
    h:setOptionValue(H.kSolverString, H.kIpxString)
    h:setOptionValue("run_crossover", H.kHighsOffString)

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-sparsify-primal-dual-postsolve", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    -- LP has an empty first row so, after its removal, the original
    -- index of the other two rows is one less than their index in the
    -- presolved problem when sparsify takes place. Before #3324, the
    -- row indices used in equalityRowAdditions were in the presolved
    -- space, rather than the original space, leading to an error in
    -- dual postsolve because multiples of the wrong dual were added to
    -- the dual of the equation used to sparsify
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(0, 0, 1)
    lp.col_lower_ = H.vec(-kHighsInf, -kHighsInf, -kHighsInf)
    lp.col_upper_ = H.vec(1, 1, 1)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6)
    lp.a_matrix_.index_ = H.vec(1, 2, 1, 2, 1, 2)
    lp.a_matrix_.value_ = H.vec(8, -1, 1, -1, 1, -1)
    lp.row_lower_ = H.vec(0, -kHighsInf, 0)
    lp.row_upper_ = H.vec(0, 0, 0)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    REQUIRE(h:passModel(lp) == HighsStatus.kOk)

    if dev_run then
        h:setOptionValue("log_dev_level", 1)
        h:setOptionValue("presolve_rule_logging", true)
    end
    testAllLpSolversCrossoverChoose(h, HighsModelStatus.kOptimal)

    h:setOptionValue(H.kSolverString, H.kIpxString)
    h:setOptionValue("run_crossover", H.kHighsOffString)

    local status = h:run()
    if dev_run then h:writeSolution("", 1) end
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-duplicate-row-postsolve", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(2, -1, 1)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(kHighsInf, 2, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 0, 1)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("presolve_rule_logging", true)
    h:setOptionValue(H.kSolverString, H.kIpxString)

    lp.row_lower_ = H.vec(-kHighsInf, -4)
    lp.row_upper_ = H.vec(0, 0)
    for bound_flip = 0, 1 do
        lp.a_matrix_.value_ = H.vec(1, -4, -1, 4, 3, -12)
        for lhs_flip = 0, 1 do
            -- Base model has parallel rows
            --
            -- r0:         x -  y +  3z <= 0
            -- r1: -4 <= -4x + 4y - 12z <= 0
            --
            -- After x is fixed at 0 (dominated column) these parallel rows
            -- are deduced to be the doubleton equation
            --
            -- -y + 3z = 0
            --
            -- with r1 being removed - presumably because the elimination
            -- multiplier (-0.25) is then less than 1 in magnitude.
            --
            -- This allows z to be substituted and y is then fixed at 2,
            -- reducing the problem to empty
            --
            -- In substitution, the row dual for the equation is 1/3
            --
            -- * r0 is made basic because its lower bound was tightened, and
            -- the sign of the dual means that it can't be nonbasic so it
            -- can't be nonbasic
            --
            -- * r1 is made nonbasic and the dual is now correctly scaled by
            -- _multiplying_ by (-0.25) - since the row values are larger,
            -- the dual must be reduced in magnitude - and should be viewed
            -- as being at its upper bound
            --
            -- However, in DuplicateRow::undo, computeRowDualAndStatus was
            -- previously only passed "tightened", and no indication of
            -- whether that was at its lower or upper bound. Hence it made
            -- r1 nonbasic at its lower bound when it tightens the lower
            -- bound of r0, due to the negative sign of the scale factor.
            --
            -- However, it's the upper bound on r1 that tightens the lower
            -- bound on r0. By passing the direction sign -1 (+1) if r0 is
            -- tightened at its lower (upper) bound, r1 is now set to be
            -- nonbasic at the correct bound.
            --
            -- The spurious lower bound on r1 is necessary to expose the
            -- consequences of the error since the simplex solver only needs
            -- the basic/nonbasic status to set values of variables to
            -- bound, unless they are ranged, in which case the
            -- HighsBasisStatus being lower or upper is used.
            --
            -- The multiple passes ensure code coverage in
            -- DuplicateRow::undo - all four cases are passed to
            -- computeRowDualAndStatus - and test the correctness of both
            -- primal-dual and basis postsolve.
            --
            REQUIRE(h:passModel(lp) == HighsStatus.kOk)
            testAllLpSolversCrossoverOn(h, HighsModelStatus.kOptimal)
            testAllLpSolversCrossoverChoose(h, HighsModelStatus.kOptimal)
            lp.a_matrix_.value_ = H.vec(-1, 4, 1, -4, -3, 12)
        end
        lp.row_lower_ = H.vec(0, 0)
        lp.row_upper_ = H.vec(kHighsInf, 4)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-weakly-dominated-column-primal-dual-postsolve",
    "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(1, -1, 1)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(1, kHighsInf, 6)
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 3)
    lp.a_matrix_.index_ = H.vec(0, 0, 0)
    lp.a_matrix_.value_ = H.vecCopy(lp.col_cost_)
    lp.row_lower_ = H.vec(6)
    lp.row_upper_ = H.vec(kHighsInf)
    -- LP is
    --
    -- min x-y-z; 6 <= x-y+z; x\in [0, 1]; y >=0; z\in [0, 6]
    --
    -- Solution var(pr; du) without presolve is
    --
    -- x(1; 0), y(0; 0), z(5; 0), r0(6; 1)
    --
    -- With presolve
    --
    -- 0. kPresolveRuleWeaklyDominatedCol fixes y at 0
    --
    -- 1. kPresolveRuleWeaklyDominatedCol fixes z at 6
    --
    -- 2. Problem is min x ; 0 <= x; x \in [0, 1]. When considering
    -- singleton row, col bounds not tightened, so row removed as
    -- redundant
    --
    -- 3. Problem is min x ; x \in [0, 1] so fix x at 0 => EMPTY
    --
    -- After undoing 3, solution is x(0; 1)
    --
    -- After undoing 2, solution is x(0; 1); r0(0; 0) because undoing
    -- redundant row just sets dual to 0
    --
    -- Undoing 1, gives z at 6 with uniquely-defined dual of 1 - which
    -- is infeasible. Only recovery is a dual step by changing row dual
    -- from 0 to 1, so dual of x is 1->0; and z has dual -1 - which is
    -- feasible. However, row is not known for this step.
    --
    -- With presolve and no weakly dominated column rule
    --
    -- 0. ImpliedEquation x-y+z = 6, leads to x = 6 + y - z having
    -- implied lower bound of 0, so col_lower[0] is set to -inf
    --
    -- 1. y is duplicate of x, so fix y to 0
    --
    -- 2. z is duplicate of x, so fix z to 6
    --
    -- 3. Problem is min x ; x = 0; x \in (-inf,1]. When considering
    -- singleton row, col bounds tightened, so row removed as singleton
    --
    -- 4. Problem is min x ; x \in [0, 1] so fix x at 0
    --
    -- After undoing 4, solution is x(0; 1)
    --
    -- After undoing 3, solution is x(0; 0); r0(0; 1) because undoing
    -- singleton row considers tightening and sets dual to 1
    --
    -- Undoing 2 gives z at 6 with uniquely-defined dual of 0, and
    -- undoing 1 gives y at y with uniquely-defined dual of 0
    --
    -- Hence difference without weakly dominated column rule is just
    -- that the problem after removing y and z is different, so the
    -- constraint is removed as a singleton row, rather than a redundant
    -- row. Hence, the row dual is set to 1, rather than 0 in
    -- postsolve. This suggests that kPresolveRuleWeaklyDominatedCol may
    -- be OK, and that using redundant row rather than singleton row is
    -- the issue, as the latter links the row to a column

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    REQUIRE(h:passModel(lp) == HighsStatus.kOk)

    h:setOptionValue("presolve_rule_logging", true)
    testAllLpSolversCrossoverChoose(h, HighsModelStatus.kOptimal)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-dual-fixing-primal-dual-postsolve", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local lp = HighsLp.new()
    lp.num_col_ = 5
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(0, -8, 0, 0, 1)
    lp.col_lower_ = H.vec(-kHighsInf, -kHighsInf, 0, -kHighsInf, 0)
    lp.col_upper_ = H.vec(kHighsInf, 7, 9, 3, 1)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 5, 7, 8)
    lp.a_matrix_.index_ = H.vec(0, 2, 1, 2, 1, 0, 1, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, -1, -1, -2, -1, -1)
    lp.row_lower_ = H.vec(-kHighsInf, -5, 0)
    lp.row_upper_ = H.vec(8, -5, kHighsInf)
    -- LP is
    --
    -- min -8w +z;
    --
    -- v-2z <=8; w-x-y-z = -5; 0 <= v-w;
    --
    -- v free, w <= 7, x \in [0, 9], y <= 3, z \in [0, 1]
    --
    -- Solution var(pr; du) without presolve is
    --
    -- Cols: v(7; 0), w(7; -8), x(9; 0), y(3; 0), z(0; 1)
    --
    -- Rows: r0(1; 0), r1(-5; 0), r2(0; 0)
    --
    -- With presolve
    --
    -- 0. Dual fixing gives z = 0
    --
    -- 1. Zero objective singleton continuous column removes x and gives
    --
    -- min -8w; v-2y<=8 -5 <= w-y <= 4; 0 <= v-w
    --
    -- v free, w <= 7, y <= 3
    --
    -- 2. Free column substitution v = 8 + 2y gives
    --
    -- min -8w; -5 <= w-y <= 4; 0 <= v-w; w <= 7, y <= 3
    --
    -- With crossover, solution is
    --
    -- w(7; -8; UB), y(3; 0; UB), r0(4; 0; BS), r1(-1; 0; BS)
    --
    -- Without crossover, solution is
    --
    -- w(7; -4.8), y(3; -3.2), r0(4; -3.2), r1(-1; 0)
    --
    -- After undoing 2, solution is
    --
    -- v(14; 0), w(7; -4.8), y(3; -3.2)
    --
    -- r0(8; 0), r1(4; -3.2), r2(7; 0)
    --
    -- After undoing 1, solution is
    --
    -- v(14; 0), w(7; -4.8), x(9; -3.2), y(3; -3.2)
    --
    -- r0(8; 0), r1(-5; -3.2), r2(7; 0)
    --
    -- After undoing 0, solution is
    --
    -- v(14; 0), w(7; -4.8), x(9; -3.2), y(3; -3.2), z(0; -2.2)
    --
    -- r0(8; 0), r1(-5; -3.2), r2(7; 0)
    --
    -- Hence z is at LB with dual of -2.2, so not feasible
    --
    -- Getting a dual feasible solution would require the dual of r1 to
    -- be increased to at least -1, giving solution
    --
    -- v(14; 0), w(7; -7), x(9; -1), y(3; -1), z(0; 0)
    --
    -- r0(8; 0), r1(-5; 0), r2(7; -1)

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    REQUIRE(h:passModel(lp) == HighsStatus.kOk)

    h:setOptionValue("presolve_rule_logging", true)
    testAllLpSolversCrossoverChoose(h, HighsModelStatus.kOptimal)

    Highs.resetThreadScheduler(true)
end)
--[==[
TEST_CASE("test-fuzzing", "[highs_test_presolve]", function()
    local h = Highs.new()
    --  h:setOptionValue("output_flag", dev_run)
    --  if dev_run then
    print("\n====================\nWithout presolve\n====================")

    local model = "issue-007"
    local reduces_to_empty = true
    local model_file = "reference/HiGHS/build/OscarFuzzing/" ..
        model .. "/" .. model .. ".mps"

    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)

    h:setOptionValue(H.kPresolveString, H.kHighsOffString)

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    h:writeModel("")
    h:writeSolution("", 1)
    --  end
    h:clearSolver()

    h:setOptionValue(H.kPresolveString, H.kHighsOnString)

    local options_file =
        "reference/HiGHS/build/OscarFuzzing/" .. model .. "/options.txt"
    REQUIRE(h:readOptions(options_file) == HighsStatus.kOk)
    local presolve_rule_off = 0
    --presolve_rule_off = presolve_rule_off + 2 ^ H.kPresolveRuleZeroCostSingleton
    --  presolve_rule_off = presolve_rule_off + 2 ^ H.kPresolveRuleAggregator
    -- presolve_rule_off = presolve_rule_off + 2 ^ H.kPresolveRuleDualFixing
    REQUIRE(h:setOptionValue("presolve_rule_off", presolve_rule_off) ==
        HighsStatus.kOk)

    local options = copy(h:getOptions())

    if not reduces_to_empty then
        print("\n====================\nPresolved LP\n====================")

        h:presolve()

        local lp = copy(h:getPresolvedLp())

        h:clear()
        h:passModel(lp)
        h:writeModel("")

        h:setOptionValue(H.kPresolveString, H.kHighsOffString)

        h:run()
        h:writeSolution("", 1)
        h:clear()
    end

    print(
        "\n====================\nPresolve no crossover\n====================")
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
    h:passOptions(options)

    h:writeOptions("", true)

    h:run()
    h:writeSolution("", 1)

    print(
        "\n====================\nPresolve with crossover\n====================")
    REQUIRE(h:readModel(model_file) ==
        HighsStatus.kOk)
    options.run_crossover = H.kHighsOnString
    h:passOptions(options)

    h:writeOptions("", true)

    h:run()
    h:writeSolution("", 1)

    Highs.resetThreadScheduler(true)
end)
]==]

TEST_CASE("presolve-rules-off", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    if not H.Pdlp then SKIP("pending: PDLP (package 12)") end
    local lp = HighsLp.new()
    lp.num_col_ = 7
    lp.num_row_ = 5
    lp.col_cost_ = H.vec(1, 1, 1, 1, 1, 1, 1)
    lp.col_lower_ = H.vec(0, 1, 0, 1, 1, -kHighsInf, 0)
    lp.col_upper_ = H.vec(1, 1, kHighsInf, 3, 1, 1, 1)
    lp.row_lower_ = H.vec(2, 8, 10, 13, -kHighsInf)
    lp.row_upper_ = H.vec(4, 9, 16, 26, 4)
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.start_ = H.vec(0, 2, 6, 7, 7, 11, 14, 16)
    lp.a_matrix_.index_ = H.vec(2, 4, 0, 1, 2, 3, 0, 0, 1, 2, 3, 2, 3, 4, 2, 4)
    lp.a_matrix_.value_ = H.vec(6, 1, 1, 4, 7, 11, 2, 3, 5, 8, 12, 9, 13, 1, 10, 1)
    -- Cols 1 and 4 fixed at 1; col 3 empty (fixed at LB = 1) then
    --
    -- Rows 0 and 3 singletons; row 1 empty, row 4 redundant
    --
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    if dev_run then
        REQUIRE(h:setOptionValue("log_dev_level", 1) == HighsStatus.kOk)
        REQUIRE(h:setOptionValue("presolve_rule_logging", true) ==
            HighsStatus.kOk)
    end
    -- Only allow initial sweep
    REQUIRE(h:setOptionValue("presolve_reduction_limit", 0) == HighsStatus.kOk)

    local presolve_rule_off = 0
    local run_data = h:getRunData()
    -- Loop six times, with all five reductions allowed, reducing to 0
    for k = 0, 5 do
        REQUIRE(h:setOptionValue("presolve_rule_off", presolve_rule_off) ==
            HighsStatus.kOk)

        REQUIRE(h:passModel(lp) == HighsStatus.kOk)
        testAllLpSolversCrossoverChoose(h, HighsModelStatus.kOptimal)

        -- (`1 << kPresolveRuleX` in the original is `2 ^ H.kPresolveRuleX`)
        if k == 0 then
            REQUIRE(run_data.presolved_model_num_row == 1)
            REQUIRE(run_data.presolved_model_num_col == 4)
            REQUIRE(run_data.presolved_model_num_nz == 3)
            presolve_rule_off = presolve_rule_off + 2 ^ H.kPresolveRuleRedundantRow
        elseif k == 1 then
            REQUIRE(run_data.presolved_model_num_row == 2)
            REQUIRE(run_data.presolved_model_num_col == 4)
            REQUIRE(run_data.presolved_model_num_nz == 6)
            presolve_rule_off = presolve_rule_off + 2 ^ H.kPresolveRuleSingletonRow
        elseif k == 2 then
            REQUIRE(run_data.presolved_model_num_row == 4)
            REQUIRE(run_data.presolved_model_num_col == 4)
            REQUIRE(run_data.presolved_model_num_nz == 8)
            presolve_rule_off = presolve_rule_off + 2 ^ H.kPresolveRuleEmptyRow
        elseif k == 3 then
            REQUIRE(run_data.presolved_model_num_row == 5)
            REQUIRE(run_data.presolved_model_num_col == 4)
            REQUIRE(run_data.presolved_model_num_nz == 8)
            presolve_rule_off = presolve_rule_off + 2 ^ H.kPresolveRuleFixedCol
        elseif k == 4 then
            REQUIRE(run_data.presolved_model_num_row == 5)
            REQUIRE(run_data.presolved_model_num_col == 6)
            REQUIRE(run_data.presolved_model_num_nz == 16)
            presolve_rule_off = presolve_rule_off + 2 ^ H.kPresolveRuleEmptyCol
        else
            REQUIRE(run_data.presolved_model_num_row == lp.num_row_)
            REQUIRE(run_data.presolved_model_num_col == lp.num_col_)
            REQUIRE(run_data.presolved_model_num_nz == lp.a_matrix_:numNz())
        end
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3342", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    local lp = HighsLp.new()
    lp.model_name_ = "issue-3342"
    lp.num_col_ = 4
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-6, 2, -1, 2)
    lp.col_lower_ = H.vec(-6, -4, -kHighsInf, -kHighsInf)
    lp.col_upper_ = H.vec(2, kHighsInf, 2, 1)
    lp.row_lower_ = H.vec(3, -4)
    lp.row_upper_ = H.vec(kHighsInf, 0)
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 3, 5)
    lp.a_matrix_.index_ = H.vec(1, 0, 0, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 2, 2, -2, -2)
    --
    -- LP is
    --
    -- min -6w + 2x - y + 2z;
    --
    -- 3 <= 2x + 2y - 2z;
    --
    -- -4 <= w - 2z <= 0
    --
    -- w \in [-6, 2]; -4 <= x; y <= 2; z <= 1
    --
    -- Solution vr(Pr; Du; St) without presolve or after 1 simplex
    -- iteration after basis postsolve
    --
    -- Cols: w(2; -4; UB), x(1/2; 0; BS), y(2; -3; UB), z(1; 0; BS)
    --
    -- Rows: r0(3; 1; LB), r1(0; -2; UB)
    --
    -- With presolve and dominated column rule allowed
    --
    -- 0. Dominated column fixes y at UB
    --
    -- 1. Dominated column fixes z at UB
    --
    -- 2. Singleton row -2 <= w <= 2 tightens bounds on w to [-2, 2]
    --
    -- 3. Empty column fixes w at UB
    --
    -- 4. Singleton row 1 <= 2x tightens bounds on x to [1/2, inf)
    --
    -- 5. Empty column fixes x at LB: EMPTY
    --
    -- Basis and primal-dual postsolve give
    --
    -- After undoing 5, solution is
    --
    -- x(1/2; 2; LB)
    --
    -- After undoing 4, solution is
    --
    -- x(1/2; 0; BS), r0(1; 1; LB)
    --
    -- After undoing 3, solution is
    --
    -- w(2; -6; UB), x(1/2; 0; BS), r0(1; 1; LB)
    --
    -- After undoing 2, solution is
    --
    -- w(2; -6; UB), x(1/2; 0; BS), r0(1; 1; LB), r1(2; 0; BS)
    --
    -- After undoing 1, solution is
    --
    -- Cols: w(2; -6; UB), x(1/2; 0; BS), z(1; 4; UB)
    --
    -- Rows: r0(-1; 1; LB), r1(0; 0; BS)
    --
    -- Hence dual for z is infeasible!
    --
    -- Correction is to change dual on r1 to -2, making it UB. This
    -- gives zero dual for z, so it can be BS in solution
    --
    -- Cols: w(2; -4; UB), x(1/2; 0; BS), z(1; 0; BS)
    --
    -- Rows: r0(-1; 1; LB), r1(0; -2; UB)
    --
    -- Then, after undoing 1, solution is (as above)
    --
    -- Cols: w(2; -4; UB), x(1/2; 0; BS), y(2; -3; UB), z(1; 0; BS)
    --
    -- Rows: r0(-1; 1; LB), r1(0; -2; UB)
    --
    local reduces_to_empty = true

    local options = H.HighsOptions.new()
    options.solver = H.kIpmString
    options.threads = 1

    debugPrimalDualPresolve(lp, reduces_to_empty, options)
end)

TEST_CASE("issue-3359", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local model = "3359"
    local model_file =
        "tests/instances/" .. model .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3391", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    local lp = HighsLp.new()
    lp.model_name_ = "issue-3391"
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, 1, 0)
    H.vecAssign(lp.col_lower_, lp.num_col_, -kHighsInf)
    H.vecAssign(lp.col_upper_, lp.num_col_, kHighsInf)
    H.vecAssign(lp.row_lower_, lp.num_row_, -kHighsInf)
    H.vecAssign(lp.row_upper_, lp.num_row_, 0)
    lp.a_matrix_.start_ = H.vec(0, 2, 3, 5)
    lp.a_matrix_.index_ = H.vec(0, 1, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(-1, -1, 1, -1, -2)
    -- Second variable is free column singleton with cost 1 in the first
    -- row, so dual for the column must be 1-mu = 0, where mu is the
    -- dual for the first row. Hence mu = 1. However, the first row has
    -- no lower bound, so cannot have a positive dual. Hence the problem
    -- is dual infeasible. It is trivially unbounded since the second
    -- variable can be arbitrarily negative
    --
    -- IPM without crossover is used, since this switches off dual
    -- fixing, which may well lead to correct presolve

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    h:setOptionValue(H.kSolverString, H.kIpmString)
    h:setOptionValue("run_crossover", H.kHighsOffString)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kUnbounded)

    Highs.resetThreadScheduler(true)
end)

function debugPrimalDualPresolve(lp, reduces_to_empty,
                                 options)
    local debugging = dev_run -- true;  //
    local strict_test = true
    local h = Highs.new()
    options.output_flag = debugging or dev_run

    options.run_crossover = H.kHighsOffString
    options.presolve = H.kHighsOnString
    options.presolve_rule_logging = true
    REQUIRE(h:passOptions(options) == HighsStatus.kOk)

    -- if (debugging) highsPrintStringAsHeading("Without presolve"): dropped

    REQUIRE(h:passModel(lp) == HighsStatus.kOk)

    REQUIRE(h:setOptionValue(H.kSolverString, H.kSimplexString) == HighsStatus.kOk)
    REQUIRE(h:setOptionValue(H.kPresolveString, H.kHighsOffString) ==
        HighsStatus.kOk)

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    if debugging then
        h:writeModel("")
        h:writeSolution("", 1)
    end

    if not reduces_to_empty then
        -- if (debugging) highsPrintStringAsHeading("Presolved LP"): dropped

        REQUIRE(h:passOptions(options) == HighsStatus.kOk)
        REQUIRE(h:setOptionValue(H.kSolverString, H.kIpxString) == HighsStatus.kOk)

        h:presolve()

        local presolved_lp = copy(h:getPresolvedLp())

        h:passModel(presolved_lp)
        if debugging then h:writeModel("") end

        REQUIRE(h:setOptionValue(H.kPresolveString, H.kHighsOffString) ==
            HighsStatus.kOk)

        h:run()
        if debugging then h:writeSolution("", 1) end
    end

    -- if (debugging) highsPrintStringAsHeading("Presolve no crossover"): dropped

    h:passModel(lp)
    REQUIRE(h:passOptions(options) == HighsStatus.kOk)

    if debugging then h:writeOptions("", true) end

    local status = h:run()
    local model_status = h:getModelStatus()

    if debugging then h:writeSolution("", 1) end

    if strict_test then
        REQUIRE(model_status == HighsModelStatus.kOptimal)
        REQUIRE(status == HighsStatus.kOk)
    end

    -- if (debugging) highsPrintStringAsHeading("Presolve with crossover"): dropped

    h:passModel(lp)
    REQUIRE(h:passOptions(options) == HighsStatus.kOk)

    h:setOptionValue("run_crossover", H.kHighsOnString)

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

    if debugging then h:writeSolution("", 1) end

    if strict_test then
        REQUIRE(h:getRunData().num_simplex_iterations_after_postsolve == 0)
    end

    Highs.resetThreadScheduler(true)
end

TEST_CASE("initial-sweep-empty-fixed-col", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    -- with the empty column rule switched off, the fixed column rule removes
    -- the last column, which is fixed and empty, so that its matrix entries
    -- start at the end of the matrix, which used to be accessed out of range
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(1, 3)
    lp.col_lower_ = H.vec(0, 2)
    lp.col_upper_ = H.vec(10, 2)
    lp.row_lower_ = H.vec(1)
    lp.row_upper_ = H.vec(kHighsInf)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 1, 1)
    lp.a_matrix_.index_ = H.vec(0)
    lp.a_matrix_.value_ = H.vec(1)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:setOptionValue("presolve_rule_off", 2 ^ H.kPresolveRuleEmptyCol) == -- 1 << kPresolveRuleEmptyCol
        HighsStatus.kOk)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getInfo().objective_function_value == 7)
    REQUIRE(h:getSolution().col_value[1] == 2)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("dominated-cols-container-overflow", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- fixing a column while checking a row for dominated columns led to
    -- storeRow being called on a modified row, shrinking the stored row
    -- positions that were still being iterated over
    local model = "dominated-cols-container-overflow"
    local model_file =
        "tests/instances/" .. model .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getInfo().objective_function_value == 2)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("doubleton-equations-reinserted-row", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- model in issue 3557. with the rules for forcing rows and doubleton
    -- equations switched off, removeDoubletonEquations calls rowPresolve on the
    -- equation, which fixes a column and re-keys the equation in the set of
    -- equations, so the iterator was incremented after its entry was erased
    --
    -- min -8 x1 + 10 x2
    -- s.t. 2 x0 - 5 x1 + 5 x2 = -16
    --      -1 <= x0 <= 2, 0 <= x1 <= 3, -1 <= x2 <= 0, x0, x1, x2 integer
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(0, -8, 10)
    lp.col_lower_ = H.vec(-1, 0, -1)
    lp.col_upper_ = H.vec(2, 3, 0)
    lp.row_lower_ = H.vec(-16)
    lp.row_upper_ = H.vec(-16)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 3)
    lp.a_matrix_.index_ = H.vec(0, 0, 0)
    lp.a_matrix_.value_ = H.vec(2, -5, 5)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kInteger)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    -- (1 << kPresolveRuleForcingRow) | (1 << kPresolveRuleDoubletonEquation):
    -- two different bits, so their sum
    h:setOptionValue(
        "presolve_rule_off",
        2 ^ H.kPresolveRuleForcingRow + 2 ^ H.kPresolveRuleDoubletonEquation)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getInfo().objective_function_value == -34)

    Highs.resetThreadScheduler(true)
end)

-- #ifdef HIPO in the original: the case is there when HiGHS is built with
-- HiPO. The port has HiPO (package 11), so the case is always registered and
-- is pending until then.
TEST_CASE("hipo-ipx-pdlp-no-crossover", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    if not H.Ipx then SKIP("pending: IPX (package 11)") end
    if not H.Hipo then SKIP("pending: HiPO (package 11)") end
    local function setPresolveRuleOff()
        -- Allows more than one presolve rule to be switched off easily
        local presolve_rule_off = 0
        --    presolve_rule_off = presolve_rule_off + 2 ^ H.kPresolveRuleFreeColSubstitution
        --    presolve_rule_off = presolve_rule_off + 2 ^ H.kPresolveRuleAggregator
        return presolve_rule_off
    end
    local model = "bandm" -- "avgas";//
    local model_file =
        "tests/instances/" .. model .. ".mps"
    local h = Highs.new()
    local logging = false -- true;  //
    if not logging then h:setOptionValue("output_flag", dev_run) end
    REQUIRE(h:setOptionValue("log_dev_level", 1) == HighsStatus.kOk)
    REQUIRE(h:setOptionValue("presolve_rule_logging", true) == HighsStatus.kOk)
    -- Solver must be specified before calling pure presolve so that
    -- rules are switched off appropriately
    REQUIRE(h:setOptionValue(H.kSolverString, H.kIpmString) == HighsStatus.kOk)
    REQUIRE(h:setOptionValue("run_crossover", H.kHighsChooseString) ==
        HighsStatus.kOk)
    REQUIRE(h:setOptionValue("presolve_rule_off", setPresolveRuleOff()) ==
        HighsStatus.kOk)
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)
    h:presolve()
    local lp = h:getLp()
    local presolved_lp = h:getPresolvedLp()

    local use_pdlp = H.kPdlpString
    local compare_pdlp = false

    local h1 = Highs.new()
    if not logging then h1:setOptionValue("output_flag", dev_run) end
    h1:passModel(presolved_lp)
    REQUIRE(h1:setOptionValue(H.kPresolveString, H.kHighsOffString) ==
        HighsStatus.kOk)
    REQUIRE(h1:setOptionValue("run_crossover", H.kHighsChooseString) ==
        HighsStatus.kOk)

    REQUIRE(h1:setOptionValue(H.kSolverString, H.kIpxString) == HighsStatus.kOk)
    REQUIRE(h1:run() == HighsStatus.kOk)
    local ipx_model_status = h1:getModelStatus()
    local ipx_info = copy(h1:getInfo())
    local ipx_solution = copy(h1:getSolution())

    h1:clearSolver()
    REQUIRE(h1:setOptionValue(H.kSolverString, H.kHipoString) == HighsStatus.kOk)
    REQUIRE(h1:run() == HighsStatus.kOk)
    local hipo_model_status = h1:getModelStatus()
    local hipo_info = copy(h1:getInfo())
    local hipo_solution = copy(h1:getSolution())

    local pdlp_model_status
    local pdlp_info = H.HighsInfo.new()
    local pdlp_solution = H.HighsSolution.new()
    if compare_pdlp then
        h1:clearSolver()
        REQUIRE(h1:setOptionValue(H.kSolverString, use_pdlp) == HighsStatus.kOk)
        REQUIRE(h1:run() == HighsStatus.kOk)
        pdlp_model_status = h1:getModelStatus()
        pdlp_info = copy(h1:getInfo())
        pdlp_solution = copy(h1:getSolution())
    end

    local function logIntegerInfo(name, ipx,
                                  hipo)
        if not logging then return end
        if (ipx == 0 and hipo == 0) or ipx == hipo then return end
        -- printf: dropped
    end

    local function logDoubleInfo(name, ipx,
                                 hipo)
        if not logging then return end
        if (ipx == 0 and hipo == 0) or ipx == hipo then return end
        -- printf: dropped
    end

    local function compareSolverInfo(solver0,
                                     solver1,
                                     model_status0,
                                     model_status1,
                                     info0, info1)
        if not logging then return end
        -- printf of the model statuses (h.modelStatusToString) and of the
        -- heading: dropped
        logIntegerInfo("simplex_iteration_count", info0.simplex_iteration_count,
            info1.simplex_iteration_count)
        logIntegerInfo("ipm_iteration_count", info0.ipm_iteration_count,
            info1.ipm_iteration_count)
        logIntegerInfo("pdlp_iteration_count", info0.pdlp_iteration_count,
            info1.pdlp_iteration_count)
        logIntegerInfo("crossover_iteration_count", info0.crossover_iteration_count,
            info1.crossover_iteration_count)
        logIntegerInfo("primal_solution_status", info0.primal_solution_status,
            info1.primal_solution_status)
        logIntegerInfo("dual_solution_status", info0.dual_solution_status,
            info1.dual_solution_status)
        logIntegerInfo("centring_status", info0.centring_status,
            info1.centring_status)
        logDoubleInfo("objective_function_value", info0.objective_function_value,
            info1.objective_function_value)
        logIntegerInfo("num_primal_infeasibilities",
            info0.num_primal_infeasibilities,
            info1.num_primal_infeasibilities)
        logDoubleInfo("max_primal_infeasibility", info0.max_primal_infeasibility,
            info1.max_primal_infeasibility)
        logDoubleInfo("sum_primal_infeasibilities",
            info0.sum_primal_infeasibilities,
            info1.sum_primal_infeasibilities)
        logIntegerInfo("num_dual_infeasibilities", info0.num_dual_infeasibilities,
            info1.num_dual_infeasibilities)
        logDoubleInfo("max_dual_infeasibility", info0.max_dual_infeasibility,
            info1.max_dual_infeasibility)
        logDoubleInfo("sum_dual_infeasibilities", info0.sum_dual_infeasibilities,
            info1.sum_dual_infeasibilities)
        logIntegerInfo("num_relative_primal_infeasibilities",
            info0.num_relative_primal_infeasibilities,
            info1.num_relative_primal_infeasibilities)
        logDoubleInfo("max_relative_primal_infeasibility",
            info0.max_relative_primal_infeasibility,
            info1.max_relative_primal_infeasibility)
        logIntegerInfo("num_relative_dual_infeasibilities",
            info0.num_relative_dual_infeasibilities,
            info1.num_relative_dual_infeasibilities)
        logDoubleInfo("max_relative_dual_infeasibility",
            info0.max_relative_dual_infeasibility,
            info1.max_relative_dual_infeasibility)
        logIntegerInfo("num_primal_residual_errors",
            info0.num_primal_residual_errors,
            info1.num_primal_residual_errors)
        logDoubleInfo("max_primal_residual_error", info0.max_primal_residual_error,
            info1.max_primal_residual_error)
        logIntegerInfo("num_dual_residual_errors", info0.num_dual_residual_errors,
            info1.num_dual_residual_errors)
        logDoubleInfo("max_dual_residual_error", info0.max_dual_residual_error,
            info1.max_dual_residual_error)
        logIntegerInfo("num_relative_primal_residual_errors",
            info0.num_relative_primal_residual_errors,
            info1.num_relative_primal_residual_errors)
        logDoubleInfo("max_relative_primal_residual_error",
            info0.max_relative_primal_residual_error,
            info1.max_relative_primal_residual_error)
        logIntegerInfo("num_relative_dual_residual_errors",
            info0.num_relative_dual_residual_errors,
            info1.num_relative_dual_residual_errors)
        logDoubleInfo("max_relative_dual_residual_error",
            info0.max_relative_dual_residual_error,
            info1.max_relative_dual_residual_error)
        logIntegerInfo("num_complementarity_violations",
            info0.num_complementarity_violations,
            info1.num_complementarity_violations)
        logDoubleInfo("max_complementarity_violation",
            info0.max_complementarity_violation,
            info1.max_complementarity_violation)
        logDoubleInfo("primal_dual_objective_error",
            info0.primal_dual_objective_error,
            info1.primal_dual_objective_error)
        REQUIRE(info0.active_cost_norm == info1.active_cost_norm)
        REQUIRE(info0.active_bound_norm == info1.active_bound_norm)
        -- printf of active_cost_norm and active_bound_norm: dropped
    end

    local function compareSolverSolution(
        lp, solver0,
        solver1, solution0,
        solution1)
        if not logging then return end
        local col_value_dl = 0
        local col_dual_dl = 0
        local row_value_dl = 0
        local row_dual_dl = 0
        for iCol = 0, lp.num_col_ - 1 do
            col_value_dl = col_value_dl +
                math.abs(solution0.col_value[iCol] - solution1.col_value[iCol])
            col_dual_dl = col_dual_dl +
                math.abs(solution0.col_dual[iCol] - solution1.col_dual[iCol])
        end
        for iRow = 0, lp.num_row_ - 1 do
            row_value_dl = row_value_dl +
                math.abs(solution0.row_value[iRow] - solution1.row_value[iRow])
            row_dual_dl = row_dual_dl +
                math.abs(solution0.row_dual[iRow] - solution1.row_dual[iRow])
        end
        -- printf of the four differences: dropped
    end

    compareSolverInfo(H.kIpxString, H.kHipoString, ipx_model_status,
        hipo_model_status, ipx_info, hipo_info)
    compareSolverSolution(presolved_lp, H.kIpxString, H.kHipoString, ipx_solution,
        hipo_solution)

    if compare_pdlp then
        compareSolverInfo(H.kIpxString, use_pdlp, ipx_model_status, pdlp_model_status,
            ipx_info, pdlp_info)
        compareSolverSolution(presolved_lp, H.kIpxString, use_pdlp, ipx_solution,
            pdlp_solution)
    end

    -- if (logging) highsPrintStringAsHeading("After postsolve"): dropped

    --  h:clearSolver()
    h:postsolve(ipx_solution)
    ipx_model_status = h:getModelStatus()
    ipx_info = copy(h:getInfo())
    ipx_solution = copy(h:getSolution())
    --  h:writeSolution("", 1)

    --  h:clearSolver()
    h:postsolve(hipo_solution)
    hipo_model_status = h:getModelStatus()
    hipo_info = copy(h:getInfo())
    hipo_solution = copy(h:getSolution())

    if compare_pdlp then
        --    h:clearSolver()
        h:postsolve(pdlp_solution)
        pdlp_model_status = h:getModelStatus()
        pdlp_info = copy(h:getInfo())
        pdlp_solution = copy(h:getSolution())
    end

    compareSolverInfo(H.kIpxString, H.kHipoString, ipx_model_status,
        hipo_model_status, ipx_info, hipo_info)

    if compare_pdlp then
        compareSolverInfo(H.kIpxString, use_pdlp, ipx_model_status, pdlp_model_status,
            ipx_info, pdlp_info)
    end

    -- if (logging) printf of the presolve reductions (rows, columns and
    -- nonzeros of presolved_lp against lp): dropped

    Highs.resetThreadScheduler(true)
end)

-- #endif

TEST_CASE("presolve-mode", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local model_file =
        "tests/instances/egout-ac.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:setOptionValue("presolve_rule_logging", true) == HighsStatus.kOk)
    REQUIRE(h:readModel(model_file) == HighsStatus.kOk)

    local presolve_modes = H.vec("default", "initial sweep",
        "light", "full")
    h:setOptionValue("", dev_run)

    local initial_sweep_num_row = 0
    local initial_sweep_num_col = 0
    local initial_sweep_num_nz = 0
    local presolved_lp = h:getPresolvedLp()
    for iMode = H.kPresolveModeMin, H.kPresolveModeMax do
        -- if (dev_run) highsPrintStringAsHeading(text): dropped
        REQUIRE(h:setOptionValue("presolve_mode", iMode) == HighsStatus.kOk)
        REQUIRE(h:presolve() == HighsStatus.kOk)
        if iMode == H.kPresolveModeDefault or iMode == H.kPresolveModeFull then
            REQUIRE(presolved_lp.num_row_ == 0)
            REQUIRE(presolved_lp.num_col_ == 0)
            REQUIRE(presolved_lp:numNz() == 0)
        elseif iMode == H.kPresolveModeInitialSweep then
            initial_sweep_num_row = presolved_lp.num_row_
            initial_sweep_num_col = presolved_lp.num_col_
            initial_sweep_num_nz = presolved_lp:numNz()
        else
            REQUIRE(initial_sweep_num_row > presolved_lp.num_row_)
            REQUIRE(initial_sweep_num_col > presolved_lp.num_col_)
            REQUIRE(initial_sweep_num_nz > presolved_lp:numNz())
        end
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3545", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(1, 1, 3)
    lp.col_lower_ = H.vec(0, 0, 2)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf, 5)
    lp.row_lower_ = H.vec(1, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, 0.5)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, -1)
    local z = 2
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)

    -- Get the optimal objective value
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    local optimal_objective_value = h:getObjectiveValue()
    REQUIRE(h:clearSolver() == HighsStatus.kOk)

    REQUIRE(h:setOptionValue("presolve_mode", H.kPresolveModeInitialSweep) ==
        HighsStatus.kOk)

    REQUIRE(h:presolve() == HighsStatus.kOk)
    -- Presolve with just initial sweep fixes the empty column (z) at
    -- its lower bound, so the presolved LP should have an offset of 6 =
    -- cost(z)*lower(z)
    local presolved_lp = copy(h:getPresolvedLp())
    REQUIRE(presolved_lp.offset_ == lp.col_cost_[z] * lp.col_lower_[z])
    REQUIRE(h:passModel(presolved_lp) == HighsStatus.kOk)
    -- The absence of the offset leads to an incorrect optimal objective
    -- if the presolved LP is solved
    REQUIRE(h:setOptionValue(H.kPresolveString, H.kHighsOffString) ==
        HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(h:getObjectiveValue() == optimal_objective_value)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3565", "[highs_test_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HPresolve then SKIP("pending: presolve (package 6)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/issue-3565"
    local lp_file = test_name .. ".lp"
    local file = io.open(lp_file, "w")
    file:write(
        "min\n obj: -28 x - y - 2.8 z \nst\n r0:     x + y + 0.1 z = " ..
        "1\nbounds\n -inf <= x <= 1\n -1 <= y\n 1 <= z\nend\n")
    file:close()
    -- Problem is
    --
    -- min -28x - y + 2.8 z; x + y + 0.1 z = 1; x <= 1, y >= -1, z >= 1
    --
    -- Presolve reductions
    --
    -- 0. x and z are parallel columns: z is deleted and x becomes free
    --
    -- min -28x - y; x + y = 1; x <= 1, y >= -1
    --
    -- 1. x + y = 1 is a doubleton equation. Substitute y = 1 - x
    --
    -- min -27 x; x <= 2
    --
    -- 2. Fix x at upper bound of 2
    --
    -- LP is reduced to empty
    --
    -- Postsolve
    --
    -- 2. Restore x = 2 @UB with dual -27
    --
    -- 1. Fix y = -1 @LB with dual 27 => x = 2 @BS; row = 1 @NB with dual -28
    --
    -- 0. Restore z = 20 @BS => x = 0 @ZE with dual 0 (still y = -1 @LB
    -- with dual 27 ; row = 1 @NB with dual -28)
    --
    -- Hence x = 0 @ZE with upper bound of 1
    --
    -- Why not the following?
    --
    -- 0. Restore z = 10 @BS => x = 1 @ZE with dual 0
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(lp_file) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

    os.remove(lp_file)

    Highs.resetThreadScheduler(true)
end)
