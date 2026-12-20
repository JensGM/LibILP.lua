-- Ported from check/TestRunData.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsRunDataType = H.HighsRunDataType
local kHighsInf = H.kHighsInf

local dev_run = false -- true;//

local solvers = H.vec(
    --    kHighsChooseString
    H.kSimplexString,
    --  kIpxString,
    H.kHipoString
    --    kQpAsmString
    --    kHiPdlpString
)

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

-- The original declares this ahead of the cases and defines it after them;
-- here it is defined before its first use.
local function testRunData(h, irreducible, reduces_to_empty, run_data_file)
    assert(not (irreducible and reduces_to_empty))
    local run_data = h:getRunData()
    local lp = h:getLp()

    local option_status, presolve = h:getOptionValue(H.kPresolveString)
    local run_presolve = presolve ~= H.kHighsOffString

    -- Cannot write run_data since not valid before run()
    local return_status = h:writeRunData("")
    REQUIRE(return_status == HighsStatus.kWarning)

    local run_data_type
    return_status, run_data_type = h:getRunDataType("presolved_num_col")
    REQUIRE(return_status == HighsStatus.kError)
    return_status, run_data_type = h:getRunDataType("presolved_model_num_col")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(run_data_type == HighsRunDataType.kInt)

    return_status, run_data_type = h:getRunDataType("presolving_time")
    REQUIRE(return_status == HighsStatus.kError)
    return_status, run_data_type = h:getRunDataType("presolve_time")
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(run_data_type == HighsRunDataType.kDouble)

    -- Run data not valid before run()
    local presolved_model_num_col
    return_status, presolved_model_num_col = h:getRunDataValue("presolved_model_num_col")
    REQUIRE(return_status == HighsStatus.kWarning)

    return_status = h:run()
    REQUIRE(return_status == HighsStatus.kOk)

    if dev_run then
        return_status = h:writeRunData("")
        REQUIRE(return_status == HighsStatus.kOk)
    end

    return_status = h:writeRunData(run_data_file)
    REQUIRE(return_status == HighsStatus.kOk)

    -- Wrong name for objective
    return_status, presolved_model_num_col = h:getRunDataValue("presolved_num_col")
    REQUIRE(return_status == HighsStatus.kError)

    -- Right name for objective
    return_status, presolved_model_num_col = h:getRunDataValue("presolved_model_num_col")
    REQUIRE(return_status == HighsStatus.kOk)

    local presolve_time
    -- Wrong name for presolve_time
    return_status, presolve_time = h:getRunDataValue("presolving_time")
    REQUIRE(return_status == HighsStatus.kError)

    -- Right name for presolve time
    return_status, presolve_time = h:getRunDataValue("presolve_time")
    REQUIRE(return_status == HighsStatus.kOk)

    local model_status = h:getModelStatus()
    if run_presolve then
        REQUIRE(run_data.presolve_time >= 0)
        REQUIRE(run_data.presolve_time < kHighsInf)
        REQUIRE(run_data.presolved_model_num_col >= 0)
        REQUIRE(run_data.presolved_model_num_row >= 0)
        REQUIRE(run_data.presolved_model_num_nz >= 0)
        if not irreducible then
            REQUIRE(run_data.presolved_model_num_col < lp.num_col_)
            REQUIRE(run_data.presolved_model_num_row < lp.num_row_)
            REQUIRE(run_data.presolved_model_num_nz < lp.a_matrix_:numNz())
        end
        if reduces_to_empty then
            REQUIRE(run_data.presolved_model_num_col == 0)
            REQUIRE(run_data.presolved_model_num_row == 0)
            REQUIRE(run_data.presolved_model_num_nz == 0)
        end
        REQUIRE(run_data.postsolve_time >= 0)
        REQUIRE(run_data.postsolve_time < kHighsInf)
        if not h:getLp():isMip() then
            REQUIRE(run_data.num_simplex_iterations_after_postsolve == 0)
        end
    else
        REQUIRE(run_data.presolve_time == H.kHighsIllegalDoubleMeasure)
        REQUIRE(run_data.presolved_model_num_col == H.kHighsIllegalIntMeasure)
        REQUIRE(run_data.presolved_model_num_row == H.kHighsIllegalIntMeasure)
        REQUIRE(run_data.presolved_model_num_nz == H.kHighsIllegalIntMeasure)
        REQUIRE(run_data.postsolve_time == H.kHighsIllegalDoubleMeasure)
        REQUIRE(run_data.num_simplex_iterations_after_postsolve == H.kHighsIllegalIntMeasure)
    end
    REQUIRE(run_data.solve_time >= 0)
    REQUIRE(run_data.solve_time < kHighsInf)
    h:clearSolver()
end

TEST_CASE("run-data-md", "[highs_run_data]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    -- Use this name so that it can be copied to docs and provides code
    -- coverage
    os.execute("mkdir -p tests/tmp")
    local run_data_file = "tests/tmp/HighsRunData.md"
    REQUIRE(h:writeRunData(run_data_file) == HighsStatus.kOk)
    if not dev_run then os.remove(run_data_file) end
end)

TEST_CASE("highs-run-data", "[highs_run_data]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Doesn't work for MIPs yet, but wait until profiling is merged in
    -- to avoid conflicts
    local models = H.vec(
        "adlittle", "egout-ac"
        --    "flugpl"
    )
    local test_name = "highs-run-data"
    os.execute("mkdir -p tests/tmp")
    local run_data_file = "tests/tmp/" .. test_name .. ".run_data"

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local irreducible = false
    for iModel = 0, models.n - 1 do
        local model = models[iModel]
        local filename = "tests/instances/" .. model .. ".mps"
        REQUIRE(h:readModel(filename) == HighsStatus.kOk)
        local return_status = h:readModel(filename)
        REQUIRE(return_status == HighsStatus.kOk)
        local reduces_to_empty = model == "egout-ac" and true or false

        for iSolver = 0, solvers.n - 1 do
            local solver = solvers[iSolver]
            testRunData(h, irreducible, reduces_to_empty, run_data_file)
        end
    end
    if not dev_run then os.remove(run_data_file) end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-run-data-presolve", "[highs_run_data]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local models = H.vec("adlittle", "flugpl")
    local test_name = "highs-run-data-presolve"
    os.execute("mkdir -p tests/tmp")
    local run_data_file = "tests/tmp/" .. test_name .. ".run_data"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local run_data = h:getRunData()
    local lp = h:getLp()
    for iModel = 0, models.n - 1 do
        local model = models[iModel]
        local filename = "tests/instances/" .. model .. ".mps"
        REQUIRE(h:readModel(filename) == HighsStatus.kOk)
        local irreducible = true
        local reduces_to_empty = false
        for iSolver = 0, solvers.n - 1 do
            local solver = solvers[iSolver]
            h:setOptionValue("solver", solver)

            REQUIRE(h:presolve() == HighsStatus.kOk)
            local presolved_lp = copy(h:getPresolvedLp())

            h:passModel(presolved_lp)
            h:setOptionValue("solve_relaxation", true)
            h:setOptionValue(H.kPresolveString, H.kHighsOffString)
            testRunData(h, irreducible, reduces_to_empty, run_data_file)
        end
    end
    os.remove(run_data_file)

    Highs.resetThreadScheduler(true)
end)
