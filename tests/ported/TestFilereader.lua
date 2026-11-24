-- Ported from check/TestFilereader.cpp, HiGHS 1.16.0. MIT licence.
--
-- The original has two more cases that are commented out ("filereader-nan" and
-- "filereader-comment"); they are kept here the same way, as comments.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsModel = H.HighsModel
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsVarType = H.HighsVarType
local kHighsInf = H.kHighsInf

local dev_run = false
local inf = kHighsInf

-- C++ copies a struct on assignment; Lua does not.
local function copy(value)
    if type(value) ~= "table" then return value end
    local result = {}
    for key, item in pairs(value) do result[key] = copy(item) end
    return setmetatable(result, getmetatable(value))
end

-- The original writes these files with fopen/fprintf/fclose.
local function writeTextFile(path, text)
    local file = io.open(path, "w")
    file:write(text)
    file:close()
end

-- &v[from] with a count, a pointer into the middle of a vector in the
-- original: the count entries from there, as a vector of their own.
local function slice(v, from, count)
    local part = H.vecNew(count, 0)
    for index = 0, count - 1 do part[index] = v[from + index] end
    return part
end

TEST_CASE("filereader-edge-cases", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local model = ""
    local model_file
    local run_status
    local return_status
    local read_status

    -- Switching off for debugging
    local run_first_tests = true

    local test_garbage_mps = true
    local test_garbage_lp = true

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local info = highs:getInfo()

    if run_first_tests then
        -- Try to run HiGHS with default options. No model loaded so OK
        run_status = highs:run()
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kModelEmpty)
        REQUIRE(run_status == HighsStatus.kOk)

        -- Load a non-existent MPS file and try to run HiGHS
        model = ""
        model_file = "tests/instances/" .. model .. ".mps"
        return_status = highs:readModel(model_file)
        REQUIRE(return_status == HighsStatus.kError)
        run_status = highs:run()
        REQUIRE(run_status == HighsStatus.kOk)

        -- Load a non-existent LP file and try to run HiGHS
        model = ""
        model_file = "tests/instances/" .. model .. ".lp"
        return_status = highs:readModel(model_file)
        REQUIRE(return_status == HighsStatus.kError)
        run_status = highs:run()
        REQUIRE(run_status == HighsStatus.kOk)

        -- Load a non-supported file type and try to run HiGHS
        model = "model"
        model_file = "tests/instances/" .. model .. ".xyz"
        return_status = highs:readModel(model_file)
        REQUIRE(return_status == HighsStatus.kError)
        run_status = highs:run()
        REQUIRE(run_status == HighsStatus.kOk)

        -- Load an LP file that does not end with a newline
        model = "no-newline-eof"
        model_file = "tests/instances/" .. model .. ".lp"
        return_status = highs:readModel(model_file)
        REQUIRE(return_status == HighsStatus.kOk)

        run_status = highs:run()
        REQUIRE(run_status == HighsStatus.kOk)

        -- Load an existing MPS file and run HiGHS
        model = "adlittle"
        model_file = "tests/instances/" .. model .. ".mps"
        return_status = highs:readModel(model_file)
        REQUIRE(return_status == HighsStatus.kOk)

        run_status = highs:run()
        REQUIRE(run_status == HighsStatus.kOk)
        REQUIRE(info.simplex_iteration_count == 87)

        model = "garbage"
        if test_garbage_mps then
            model_file =
                "tests/instances/" .. model .. ".mps"
            read_status = highs:readModel(model_file)
            REQUIRE(read_status == HighsStatus.kError)
        end

        if test_garbage_lp then
            -- The absence of an objective is not an error (#2316), but the
            -- LP file reader fails due to the requirement that a LP format
            -- file must begin with a keyword.
            model_file = "tests/instances/" .. model .. ".lp"
            read_status = highs:readModel(model_file)
            REQUIRE(read_status == HighsStatus.kError)
        end
    end

    -- blah blah not a good file
    model = "1448"
    model_file = "tests/instances/" .. model .. ".lp"
    read_status = highs:readModel(model_file)
    REQUIRE(read_status == HighsStatus.kError)

    -- Gurobi cannot read
    --
    -- Minimize a subject to a >= 1 bounds a <= 0
    model = "1449a"
    model_file = "tests/instances/" .. model .. ".lp"
    read_status = highs:readModel(model_file)
    REQUIRE(read_status == HighsStatus.kError)

    -- Gurobi can read
    --
    -- Minimize a subject to a >= 1
    --
    -- However, requiring "end" checks for file corruption
    model = "1449b"
    model_file = "tests/instances/" .. model .. ".lp"
    read_status = highs:readModel(model_file)
    REQUIRE(read_status == HighsStatus.kError)

    model = "1451"
    -- Vanilla .lp file, but for a constraint named "end" which tests
    -- code to permit keywords as constraint names, and 10 (other)
    -- constraints with constant in LHS that is viewed as a numeric
    -- variable name and ignored as illegal. The 11 instances
    model_file = "tests/instances/" .. model .. ".lp"
    read_status = highs:readModel(model_file)
    REQUIRE(read_status == HighsStatus.kWarning)
    run_status = highs:run()
    REQUIRE(run_status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(highs:getInfo().objective_function_value == 9)

    highs:resetThreadScheduler(true)
end)

local function freeFixedModelTest(model_name)
    local filename
    filename = "tests/instances/" .. model_name .. ".mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:readModel(filename) == HighsStatus.kOk)

    local model_free = copy(highs:getModel())

    REQUIRE(highs:setOptionValue("mps_parser_type_free", false) ==
        HighsStatus.kOk)

    REQUIRE(highs:readModel(filename) == HighsStatus.kWarning)

    local model_fixed = copy(highs:getModel())

    local are_the_same = model_free == model_fixed -- operator== of the struct: its __eq
    REQUIRE(are_the_same)
end

TEST_CASE("filereader-free-format-parser-qp", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    freeFixedModelTest("qjh")
    freeFixedModelTest("qjh_quadobj")
    -- This test can't be used since fixed format reader can't handle
    -- QMATRIX section
    --
    --  freeFixedModelTest("qjh_qmatrix")
end)

TEST_CASE("filereader-free-format-parser-lp", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename
    filename = "tests/instances/adlittle.mps"
    local status

    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    status = highs:readModel(filename)
    REQUIRE(status == HighsStatus.kOk)

    local lp_free = copy(highs:getLp())

    status = highs:setOptionValue("mps_parser_type_free", false)
    REQUIRE(status == HighsStatus.kOk)

    status = highs:readModel(filename)
    REQUIRE(status == HighsStatus.kOk)

    local lp_fixed = copy(highs:getLp())

    local are_the_same = lp_free == lp_fixed -- operator== of the struct: its __eq
    REQUIRE(are_the_same)
end)

-- No commas in test case name.
TEST_CASE("filereader-read-mps-lp", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/filereader-read-mps-lp"
    local filename
    filename = "tests/instances/adlittle.mps"

    local status

    -- Read mps
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    status = highs:readModel(filename)
    REQUIRE(status == HighsStatus.kOk)
    local lp_mps = copy(highs:getLp())

    -- Write lp
    local filename_lp = test_name .. ".lp"
    status = highs:writeModel(filename_lp)
    REQUIRE(status == HighsStatus.kOk)

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)

    local info = highs:getInfo()
    local mps_objective_function_value = info.objective_function_value

    -- Read lp and compare objective with mps
    status = highs:readModel(filename_lp)
    REQUIRE(status == HighsStatus.kOk)

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)

    local delta =
        math.abs(mps_objective_function_value - info.objective_function_value)
    REQUIRE(delta < 1e-8)

    os.remove(filename_lp)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("filereader-integrality-constraints", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename
    filename = "tests/instances/small_mip.mps"

    -- integer variables are COL03,COL04 so x[2], x[3].
    local kIntegers = H.vec(
        HighsVarType.kContinuous, HighsVarType.kContinuous,
        HighsVarType.kInteger, HighsVarType.kInteger,
        HighsVarType.kContinuous, HighsVarType.kContinuous,
        HighsVarType.kContinuous, HighsVarType.kContinuous)

    local status

    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    status = highs:readModel(filename)
    REQUIRE(status == HighsStatus.kOk)

    local lp_free = copy(highs:getLp())

    REQUIRE(lp_free.integrality_.n == lp_free.num_col_)
    REQUIRE(H.vecEqual(lp_free.integrality_, kIntegers))

    -- Read mps with fixed format parser.
    status = highs:setOptionValue("mps_parser_type_free", false)
    REQUIRE(status == HighsStatus.kOk)

    status = highs:readModel(filename)
    REQUIRE(status == HighsStatus.kOk)

    local lp_fixed = copy(highs:getLp())

    REQUIRE(lp_fixed.integrality_.n == lp_fixed.num_col_)
    REQUIRE(H.vecEqual(lp_fixed.integrality_, kIntegers))

    local are_the_same = lp_free == lp_fixed -- operator== of the struct: its __eq
    REQUIRE(are_the_same)
end)

--[[
TEST_CASE("filereader-nan", "[highs_filereader]", function()
    -- Check that if
    local model_file
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    model_file = "tests/instances/nan0.mps"
    REQUIRE(highs:readModel(model_file) == HighsStatus.kError)
    model_file = "tests/instances/nan1.mps"
    REQUIRE(highs:readModel(model_file) == HighsStatus.kError)
    model_file = "tests/instances/nan2.mps"
    REQUIRE(highs:readModel(model_file) == HighsStatus.kError)
end)
]]

TEST_CASE("filereader-fixed-integer", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local objective_value
    local optimal_objective_value = 0
    local model_file = "tests/instances/fixed-binary.lp"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    objective_value = highs:getInfo().objective_function_value
    REQUIRE(objective_value == optimal_objective_value)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("filereader-dD2e", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- dD2e.mps is min -x1 - 2x2 with upper bounds 1.0D3 and 1.0d3
    --
    -- If read correctly, the optimal objective value is -3000
    local objective_value
    local optimal_objective_value = -3000
    local model_file = "tests/instances/dD2e.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    objective_value = highs:getInfo().objective_function_value
    REQUIRE(objective_value == optimal_objective_value)

    highs:resetThreadScheduler(true)
end)

-- TEST_CASE("filereader-comment", "[highs_filereader]", function()
--     -- Check that comments - either whole line with * in first column,
--     -- or rest of line following */$ are handled correctly
--     local optimal_objective_value = -4
--     local model_file = "tests/instances/comment.mps"
--     local highs = Highs.new()
--     highs:setOptionValue("output_flag", dev_run)
--     REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
--     REQUIRE(highs:run() == HighsStatus.kOk)
--     local objective_value = highs:getInfo().objective_function_value
--     REQUIRE(objective_value == optimal_objective_value)
-- end)

TEST_CASE("writeLocalModel", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/writeLocalModel"
    local write_model_file = test_name .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local model = HighsModel.new()
    local lp = model.lp_

    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(8, 10)
    lp.row_lower_ = H.vec(7, 12, 6)
    lp.row_upper_ = H.vec(inf, inf, inf)
    lp.a_matrix_.start_ = H.vec(0, 3, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(2, 3, 2, 2, 4, 1)

    -- Model with no column lower or upper bounds
    REQUIRE(h:writeLocalModel(model, write_model_file) == HighsStatus.kError)
    lp.col_lower_ = H.vec(0, 0)

    -- Model with no column upper bounds
    REQUIRE(h:writeLocalModel(model, write_model_file) == HighsStatus.kError)
    lp.col_upper_ = H.vec(inf, inf)

    -- Model has no dimensions for a_matrix_, but these are set in
    -- writeLocalModel.
    -- Model with no column or row names
    REQUIRE(h:writeLocalModel(model, write_model_file) == HighsStatus.kOk)
    lp.col_names_ = H.vec("C0", "C1")
    lp.row_names_ = H.vec("R0", "R1", "R2")

    -- Model with column and row names
    REQUIRE(h:writeLocalModel(model, write_model_file) == HighsStatus.kOk)

    -- Introduce illegal start
    -- Model with start entry > num_nz
    lp.a_matrix_.start_ = H.vec(0, 7, 6)
    REQUIRE(h:writeLocalModel(model, write_model_file) == HighsStatus.kError)

    -- Introduce illegal start
    -- Model with start entry -1
    lp.a_matrix_.start_ = H.vec(0, -1, 6)
    REQUIRE(h:writeLocalModel(model, write_model_file) == HighsStatus.kError)
    lp.a_matrix_.start_ = H.vec(0, 3, 6)

    -- Introduce illegal index
    -- Model with index entry -1
    lp.a_matrix_.index_ = H.vec(0, -1, 2, 0, 1, 2)
    REQUIRE(h:writeLocalModel(model, write_model_file) == HighsStatus.kError)

    -- Introduce illegal index
    -- Model with index entry 3 >= num_row
    lp.a_matrix_.index_ = H.vec(0, 1, 3, 0, 1, 2)
    REQUIRE(h:writeLocalModel(model, write_model_file) == HighsStatus.kError)

    os.remove(write_model_file)
end)

TEST_CASE("write-MI-bound-model", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/write-MI-bound-model"
    local write_model_file = test_name .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:addCol(1, -kHighsInf, 1, 0, nil, nil)
    h:changeColIntegrality(0, HighsVarType.kInteger)
    h:passColName(0, "x")
    local index = H.vec(0)
    local value = H.vec(1)
    h:addRow(-10, kHighsInf, 1, index, value)
    h:passRowName(0, "r")
    h:run()
    local required_objective_value = h:getInfo().objective_function_value
    -- writeModel must ensure that there is a line
    --
    -- MI BOUND x
    h:writeModel(write_model_file)
    h:readModel(write_model_file)
    h:run()
    REQUIRE(required_objective_value == h:getInfo().objective_function_value)
    os.remove(write_model_file)

    h:resetThreadScheduler(true)
end)

TEST_CASE("mps-warnings", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local model_file = "tests/instances/warnings.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local return_status = h:readModel(model_file)
    REQUIRE(return_status == HighsStatus.kWarning)
end)

TEST_CASE("mps-silly-names", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local model_file = "tests/instances/silly-names.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local return_status = h:readModel(model_file)
    REQUIRE(return_status == HighsStatus.kOk)
end)

TEST_CASE("handle-blank-space-names", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(8, 10)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(7, 12)
    lp.row_upper_ = H.vec(inf, inf)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 2, 2, 4)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:run()
    -- Names will be created when writing the solution
    REQUIRE(h:writeSolution("", 1) == HighsStatus.kWarning)
    REQUIRE(h:writeModel("") == HighsStatus.kOk)

    lp.col_names_ = H.vec("Column", "Column")
    lp.row_names_ = H.vec("Row0", "Row1")
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    REQUIRE(h:writeModel("") == HighsStatus.kWarning)

    lp.col_names_ = H.vec("Column0", "")
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:run()
    REQUIRE(h:writeSolution("", H.kSolutionStyleOldRaw) == HighsStatus.kWarning)
    REQUIRE(h:writeModel("") == HighsStatus.kOk)

    local index = H.vec(0, 1)
    local value = H.vec(2, 3)
    REQUIRE(h:addRow(5, inf, 2, index, value) == HighsStatus.kOk)
    h:run()
    REQUIRE(h:writeBasis("") == HighsStatus.kWarning)
    REQUIRE(h:writeSolution("", H.kSolutionStylePretty) == HighsStatus.kOk)
    REQUIRE(h:writeModel("") == HighsStatus.kOk)

    lp.row_names_[1] = "Row 1"
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    h:run()
    REQUIRE(h:writeSolution("", 1) == HighsStatus.kWarning)
    REQUIRE(h:writeModel("") == HighsStatus.kOk)

    h:resetThreadScheduler(true)
end)

TEST_CASE("read-highs-lp-file0", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Identified when fixing #2463 that LP file reader cannot handle
    -- case where row names are numeric constants
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/read-highs-lp-file0"
    local model_file_name0 = test_name .. "-0.lp"
    local model_file_name1 = test_name .. "-1.lp"
    local lp = HighsLp.new()
    lp.num_col_ = 1
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(8)
    lp.col_lower_ = H.vec(0)
    lp.col_upper_ = H.vec(inf)
    lp.row_lower_ = H.vec(-21, 31, 43)
    lp.row_upper_ = H.vec(inf, inf, inf)
    lp.a_matrix_.start_ = H.vec(0, 3)
    lp.a_matrix_.index_ = H.vec(0, 1, 2)
    lp.a_matrix_.value_ = H.vec(2, -3, 7)
    lp.col_names_ = H.vec("col")
    lp.row_names_ = H.vec("row", "55", "9.9")
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    -- Create a .lp file for this model - that has numeric constants as
    -- row names
    REQUIRE(h:writeModel(model_file_name0) == HighsStatus.kOk)
    -- Make sure that the .lp file for this model can be read OK
    REQUIRE(h:readModel(model_file_name0) == HighsStatus.kOk)
    REQUIRE(h:writeModel(model_file_name1) == HighsStatus.kOk)

    os.remove(model_file_name0)
    os.remove(model_file_name1)

    h:resetThreadScheduler(true)
end)

TEST_CASE("read-highs-lp-file1", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/read-highs-lp-file1"
    local filename
    filename = "tests/instances/rgn.mps"
    local model_file_name = test_name .. ".lp"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(filename) == HighsStatus.kOk)
    REQUIRE(h:writeModel(model_file_name) == HighsStatus.kOk)
    REQUIRE(h:readModel(model_file_name) == HighsStatus.kOk)

    os.remove(model_file_name)

    h:resetThreadScheduler(true)
end)

TEST_CASE("lp-duplicate-variable", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/lp-duplicate-variable"
    local lp_file = test_name .. ".lp"
    local file_content =
        "Minimize\n obj: 2 x + y + z\nSubject To\nr0: 2 x + y - x + 0 z >= " ..
        "2\nr1: y + x - y >= 1\nEnd\n"
    writeTextFile(lp_file, file_content)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(lp_file) == HighsStatus.kWarning)

    os.remove(lp_file)
end)

local function getWallTime()
    return os.clock()
end

TEST_CASE("efficient-add-row", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename
    filename = "tests/instances/adlittle.mps"
    --    "/srv/mps_da/neos.mps.gz"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(filename) == HighsStatus.kOk)
    local lp = copy(h:getLp())
    h:passModel(lp.num_col_, 0, 0, 0, 0, 0, 0, 0.0, lp.col_cost_,
        lp.col_lower_, lp.col_upper_, nil, nil,
        nil, nil, nil, nil, nil, nil, nil)
    lp.a_matrix_:ensureRowwise()
    local tt = 0
    if dev_run then tt = -getWallTime() end
    for iRow = 0, lp.num_row_ - 1 do
        local iEl = lp.a_matrix_.start_[iRow]
        local count = lp.a_matrix_.start_[iRow + 1] - iEl
        h:addRow(lp.row_lower_[iRow], lp.row_upper_[iRow],
            count, slice(lp.a_matrix_.index_, iEl, count),
            slice(lp.a_matrix_.value_, iEl, count))
    end
    if dev_run then
        tt = tt + getWallTime()
    end

    REQUIRE(h:deleteRows(0, lp.num_row_ - 1) == HighsStatus.kOk)
    REQUIRE(h:getLp().num_row_ == 0)

    if dev_run then tt = -getWallTime() end
    h:addRows(lp.num_row_, lp.row_lower_, lp.row_upper_,
        lp.a_matrix_.start_[lp.num_row_], lp.a_matrix_.start_,
        lp.a_matrix_.index_, lp.a_matrix_.value_)
    if dev_run then
        tt = tt + getWallTime()
    end
end)

TEST_CASE("matrix-hessian-image", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/matrix-hessian-image"
    local filename
    filename = "tests/instances/primal1.mps"

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("write_matrix_image", true)
    h:setOptionValue("write_hessian_image", true)
    REQUIRE(h:readModel(filename) == HighsStatus.kOk)

    local matrix_image_filename = test_name .. "_matrix"
    local hessian_image_filename = test_name .. "_hessian"

    REQUIRE(h:matrixImage(matrix_image_filename, hessian_image_filename) ==
        HighsStatus.kOk)

    local matrix_image_filename_and_extension =
        matrix_image_filename .. ".pbm"
    local hessian_image_filename_and_extension =
        hessian_image_filename .. ".pbm"
    os.remove(matrix_image_filename_and_extension)
    os.remove(hessian_image_filename_and_extension)
    os.remove("LpMatrix.pbm")
    os.remove("Hessian.pbm")
end)

TEST_CASE("lp-file-format-corrupt-files", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local filename = "tests/tmp/lp-file-format-corrupt-files.lp"
    local bad_models = H.vec(
        -- Terms after the first in an expression must be separated by a sign
        "min\n obj: x y\nst\n c: x + y >= 1\nend\n",
        "min\n obj: x + y\nst\n c: x + y >= 1 + 1\nend\n",
        "min\n obj: x + y\nst\n c: x y >= 1\nend\n",
        "min\n obj: 2 3 x\nst\n c: x >= 1\nend\n",
        "min\n obj: x 3\nst\n c: x >= 1\nend\n",
        "min\n obj: x [ x^2 ] / 2\nst\n c: x >= 1\nend\n",
        "min\n obj: x + [ x^2 y^2 ] / 2\nst\n c: x + y >= 1\nend\n",
        "min\n obj: x + [ x^2 2 x * y ] / 2\nst\n c: x + y >= 1\nend\n",
        -- Tokens before the first section keyword
        "x + y\nmin\n obj: x + y\nst\n c: x + y >= 1\nend\n",
        "comment\nmin\nend"
    )
    for iModel = 0, bad_models.n - 1 do
        local model = bad_models[iModel]
        writeTextFile(filename, model)
        local highs = Highs.new()
        highs:setOptionValue("output_flag", dev_run)
        REQUIRE(highs:readModel(filename) == HighsStatus.kError)
    end
    local good_models = H.vec(
        "min\n obj: x + y\nst\n c: x + y >= 1\nend\n",
        "min\n obj: - x - 2 y + 3\nst\n c: x\n + y >= 1\nend\n",
        "min\n obj: 2 + 3 x\nst\n c: x >= 1\nend\n",
        "min\n obj: x + [ x^2 + 2 x * y + y^2 ] / 2\nst\n c: x + y >= 1\nend\n",
        "min\n obj: [ x^2 ] / 2 + x\nst\n c: x >= 1\n x + y >= 2\nend\n",
        "\\ comment\nmin\n obj: x + y\nst\n c: x + y >= 1\nend\n",
        "\\ comment"
    )
    for iModel = 0, good_models.n - 1 do
        local model = good_models[iModel]
        writeTextFile(filename, model)
        local highs = Highs.new()
        highs:setOptionValue("output_flag", dev_run)
        REQUIRE(highs:readModel(filename) == HighsStatus.kOk)
    end
    os.remove(filename)
end)

TEST_CASE("filereader-lp-cannot-open-file", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local filename
    filename = "tests/NONEXISTENT/FILEPATH/model.lp"
    local status = highs:writeModel(filename)
    REQUIRE(status == HighsStatus.kError)
end)

TEST_CASE("filereader-mps-cannot-open-file", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local filename
    filename = "tests/NONEXISTENT/FILEPATH/model.mps"
    local status = highs:writeModel(filename)
    REQUIRE(status == HighsStatus.kError)
end)

TEST_CASE("write-semicontinuous-variable", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/write-semicontinuous-variable"
    local filename = test_name .. ".lp"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local model = HighsModel.new()
    local lp = model.lp_
    lp.num_col_ = 1
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(1)
    lp.col_lower_ = H.vec(3)
    lp.col_upper_ = H.vec(5)
    lp.integrality_ = H.vec(HighsVarType.kSemiContinuous)
    lp.col_names_ = H.vec("x")
    highs:passModel(model)
    highs:writeModel(filename)
    local highs2 = Highs.new()
    highs2:setOptionValue("output_flag", dev_run)
    REQUIRE(highs2:readModel(filename) == HighsStatus.kOk)
    local model2 = copy(highs2:getModel())
    REQUIRE(model2.lp_.col_lower_[0] == 3)
    REQUIRE(model2.lp_.col_upper_[0] == 5)
    REQUIRE(model2.lp_.integrality_[0] == HighsVarType.kSemiContinuous)
    os.remove(filename)
end)

TEST_CASE("write-semiinteger-variable", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/write-semiinteger-variable"
    local filename = test_name .. ".lp"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local model = HighsModel.new()
    local lp = model.lp_
    lp.num_col_ = 1
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(1)
    lp.col_lower_ = H.vec(3)
    lp.col_upper_ = H.vec(5)
    lp.integrality_ = H.vec(HighsVarType.kSemiInteger)
    lp.col_names_ = H.vec("x")
    highs:passModel(model)
    highs:writeModel(filename)
    local highs2 = Highs.new()
    highs2:setOptionValue("output_flag", dev_run)
    REQUIRE(highs2:readModel(filename) == HighsStatus.kOk)
    local model2 = copy(highs2:getModel())
    REQUIRE(model2.lp_.col_lower_[0] == 3)
    REQUIRE(model2.lp_.col_upper_[0] == 5)
    REQUIRE(model2.lp_.integrality_[0] == HighsVarType.kSemiInteger)
    os.remove(filename)
end)

TEST_CASE("issue-3457", "[highs_filereader]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/issue-3457"
    local filename = test_name .. ".lp"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    lp.num_col_ = 1
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(1)
    lp.col_lower_ = H.vec(2)
    lp.col_upper_ = H.vec(2)
    lp.col_names_ = H.vec("x")
    lp.integrality_ = H.vec(HighsVarType.kInteger)
    highs:passModel(lp)
    -- Row names are trivially absent, but not needed, so make sure that
    -- an unnecessary warning isn't issued
    REQUIRE(highs:writeModel(filename) == HighsStatus.kOk)
    os.remove(filename)
end)
