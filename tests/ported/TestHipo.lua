-- Ported from check/TestHipo.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local MatrixFormat = H.MatrixFormat
local kHighsInf = H.kHighsInf

local dev_run = false

-- C++ copies a struct on assignment; Lua does not.
local function copy(value)
    if type(value) ~= "table" then return value end
    local result = {}
    for key, item in pairs(value) do result[key] = copy(item) end
    return setmetatable(result, getmetatable(value))
end

-- expected_model_status defaults to HighsModelStatus::kOptimal and presolve to
-- kHighsOnString, as in the original.
local function runHipoTest(highs, model, expected_obj, expected_model_status, presolve)
    if expected_model_status == nil then expected_model_status = H.HighsModelStatus.kOptimal end
    if presolve == nil then presolve = H.kHighsOnString end
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("solver", H.kHipoString)
    highs:setOptionValue("timeless_log", H.kHighsOnString)
    highs:setOptionValue("presolve", presolve)

    local filename = "tests/instances/" .. model
    highs:readModel(filename)

    local status = highs:run()
    REQUIRE(status == H.HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == expected_model_status)

    if expected_model_status == H.HighsModelStatus.kOptimal then
        local actual_obj = highs:getObjectiveValue()
        REQUIRE(math.abs(actual_obj - expected_obj) / math.abs(expected_obj) <
            1e-4)
    end
end

TEST_CASE("test-hipo-afiro", "[highs_hipo]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Hipo then SKIP("pending: HiPO (package 11)") end
    local highs = Highs.new()
    runHipoTest(highs, "afiro.mps", -464.753)
    highs:resetThreadScheduler(true)
end)

TEST_CASE("test-hipo-deterministic", "[highs_hipo]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Hipo then SKIP("pending: HiPO (package 11)") end
    -- Test that hipo finds the exact same solution if run twice

    local model = "80bau3b.mps"
    local expected_obj = 9.8722e5

    local iter_1, iter_2
    local solution_1, solution_2

    local highs = Highs.new()
    highs:setOptionValue(H.kRunCrossoverString, H.kHighsOffString)

    runHipoTest(highs, model, expected_obj)
    solution_1 = copy(highs:getSolution())
    iter_1 = highs:getInfo().ipm_iteration_count

    runHipoTest(highs, model, expected_obj)
    solution_2 = copy(highs:getSolution())
    iter_2 = highs:getInfo().ipm_iteration_count

    REQUIRE(iter_1 == iter_2)
    REQUIRE(solution_1.value_valid == solution_2.value_valid)
    REQUIRE(solution_1.dual_valid == solution_2.dual_valid)
    REQUIRE(H.vecEqual(solution_1.col_value, solution_2.col_value))
    REQUIRE(H.vecEqual(solution_1.row_value, solution_2.row_value))
    REQUIRE(H.vecEqual(solution_1.col_dual, solution_2.col_dual))
    REQUIRE(H.vecEqual(solution_1.row_dual, solution_2.row_dual))
end)

TEST_CASE("test-hipo-options", "[highs_hipo]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Hipo then SKIP("pending: HiPO (package 11)") end
    -- test all combinations of options for hipo

    local model = "adlittle.mps"
    local expected_obj = 2.2549e5
    local highs = Highs.new()

    local orders = H.vec(H.kHighsChooseString, H.kHipoMetisString,
        H.kHipoAmdString, H.kHipoRcmString)
    local systems = H.vec(H.kHighsChooseString, H.kHipoNormalEqString,
        H.kHipoAugmentedString)
    local parallels = H.vec(H.kHighsOnString, H.kHighsOffString,
        H.kHighsChooseString)
    local partypes = H.vec(H.kHipoTreeString, H.kHipoNodeString,
        H.kHipoBothString)

    for iOrder = 0, orders.n - 1 do
        local order = orders[iOrder]
        highs:setOptionValue(H.kHipoOrderingString, order)
        for iSystem = 0, systems.n - 1 do
            local system = systems[iSystem]
            highs:setOptionValue(H.kHipoSystemString, system)
            for iParallel = 0, parallels.n - 1 do
                local parallel = parallels[iParallel]
                highs:setOptionValue(H.kParallelString, parallel)
                for iPartype = 0, partypes.n - 1 do
                    local partype = partypes[iPartype]
                    highs:setOptionValue(H.kHipoParallelString, partype)
                    runHipoTest(highs, model, expected_obj)
                end
            end
        end
    end

    highs:resetThreadScheduler(true)
end)

TEST_CASE("test-hipo-qp", "[highs_hipo]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Hipo then SKIP("pending: HiPO (package 11)") end
    local highs = Highs.new()
    runHipoTest(highs, "qptestnw.lp", -6.4500)
    runHipoTest(highs, "qjh.lp", -5.2500)
    runHipoTest(highs, "primal1.mps", -3.501296e-2)
    highs:resetThreadScheduler(true)
end)

TEST_CASE("test-hipo-infeas", "[highs_hipo]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Hipo then SKIP("pending: HiPO (package 11)") end
    local expected_status = HighsModelStatus.kInfeasible
    local highs = Highs.new()
    runHipoTest(highs, "bgetam.mps", 0, expected_status, "off")
    runHipoTest(highs, "forest6.mps", 0, expected_status, "off")
    runHipoTest(highs, "klein1.mps", 0, expected_status, "off")
    highs:resetThreadScheduler(true)
end)

TEST_CASE("test-hipo-freevar", "[highs_hipo]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Hipo then SKIP("pending: HiPO (package 11)") end
    local expected_status = HighsModelStatus.kOptimal
    local highs = Highs.new()
    runHipoTest(highs, "perold.mps", -9.381e3, expected_status, "on")
    runHipoTest(highs, "perold.mps", -9.381e3, expected_status, "off")
    highs:resetThreadScheduler(true)
end)

TEST_CASE("issue-3369", "[highs_hipo]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Hipo then SKIP("pending: HiPO (package 11)") end
    -- min   x
    -- s.t.  x >= 1
    --       . <= 5 (empty row)

    local lp = HighsLp.new()
    lp.num_col_ = 1
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(1)
    lp.col_lower_ = H.vec(-kHighsInf)
    lp.col_upper_ = H.vec(kHighsInf)
    lp.row_lower_ = H.vec(1, -kHighsInf)
    lp.row_upper_ = H.vec(kHighsInf, 5)
    lp.a_matrix_.start_ = H.vec(0, 1)
    lp.a_matrix_.index_ = H.vec(0)
    lp.a_matrix_.value_ = H.vec(1)
    lp.a_matrix_.format_ = MatrixFormat.kColwise

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:setOptionValue("solver", "hipo")
    h:setOptionValue("run_crossover", "off")
    h:setOptionValue("presolve", "off")
    local status = h:run()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)

    -- hipo used to fail after many iterations and restart with ipx because the
    -- slack of the empty row was set incorrectly in the post-processing.
    REQUIRE(h:getInfo().ipm_iteration_count < 10)
end)

TEST_CASE("test-hipo-linear-solver", "[highs_hipo]", function()
    if not H.Hipo then SKIP("pending: HiPO (package 11)") end
    -- The functions of ipm/hipo/factorhighs/FactorHighs_c_api.h are fields of H
    -- under their own names; the handles (void* in the original) are whatever
    -- the create functions return.

    -- problem size
    local n = 5
    local nz = 10

    -- define the lower triangle in CSC format, with 0-based indexing
    local ptr = H.vec(0, 3, 5, 8, 9, 10)
    local rows = H.vec(0, 2, 3, 1, 2, 2, 3, 4, 3, 4)
    local vals = H.vec(5, 3, 4, 3, 2, 9, -1, 1, 8, 1)

    -- matrix is spd, so expect all pivots to be positive
    local signs = H.vec(1, 1, 1, 1, 1)

    -- rhs and expected solution
    local rhs = H.vec(1, 2, 3, 4, 5)
    local lhs = H.vec(0.457627118644068, 1.118644067796610,
        -0.677966101694915, 0.186440677966102,
        5.677966101694915)

    -- initialise with default number of threads
    local num_threads = 0
    local initialise_status = H.FactorHighs_initialise(num_threads)
    if initialise_status ~= 0 then return end

    local S = H.FactorHighs_symbolic_create()
    local FH = H.FactorHighs_create()

    -- set options
    local logging_on = dev_run and 1 or 0
    H.FactorHighs_setLogging(FH, logging_on)

    local block_size = 64
    H.FactorHighs_setBlockSize(FH, block_size)

    local pivoting_off = 0
    H.FactorHighs_setPivoting(FH, pivoting_off)

    H.FactorHighs_setRegularisation(FH, 0.0, 0.0)

    -- compute ordering with metis
    local perm = H.vecNew(n, 0)
    local metis_status = H.FactorHighs_reorderMetis(FH, n, nz, rows, ptr, perm)
    REQUIRE(metis_status == 0)

    -- perform analyse phase
    local analyse_status =
        H.FactorHighs_analyse(FH, S, n, nz, rows, ptr, signs, perm)
    REQUIRE(analyse_status == 0)

    -- print extended statistics of symbolic factorisation
    local verbose = 1
    H.FactorHighs_symbolic_print(FH, S, verbose)

    -- factorise the matrix
    local factorise_status = H.FactorHighs_factorise(FH, S, n, nz, rows, ptr, vals)
    REQUIRE(factorise_status == 0)

    -- compute the inertia of the factorisation
    local zero_tolerance = 1e-16
    local pos, neg, zero = H.FactorHighs_inertia(FH, zero_tolerance)

    -- triangular solve
    local solve_status = H.FactorHighs_solve(FH, rhs, 1)
    REQUIRE(solve_status == 0)

    -- compute error
    local error = 0.0
    for i = 0, n - 1 do error = error + math.abs(rhs[i] - lhs[i]) end
    REQUIRE(error < 1e-12)

    -- terminate
    H.FactorHighs_symbolic_destroy(S)
    H.FactorHighs_destroy(FH)
    H.FactorHighs_terminate()
end)

TEST_CASE("test-hipo-serial-blas", "[highs_hipo]", function()
    -- Test that HiPO forces OpenBLAS to run in serial, unless
    -- hipo_serial_blas is false. The original leaves at once unless OpenBLAS
    -- is loaded as an external library, and all it checks is the number of
    -- threads OpenBLAS runs on.
    SKIP("OpenBLAS threads: an external native library, which does not exist in Lua")
end)
