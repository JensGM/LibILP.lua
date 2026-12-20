-- Ported from check/TestBasis.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsBasisStatus = H.HighsBasisStatus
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

local dev_run = false
-- HighsBasis basis_data; (a default-constructed global in the original: made here once the struct exists)
local basis_data = H.HighsBasis and H.HighsBasis.new()

-- The two helpers are declared before the cases and defined after "Basis-singular" in the original.

-- No commas in test case name.
local function testBasisReloadModel(highs, basis_file, from_file)
    -- Checks that no simplex iterations are required if a saved optimal
    -- basis is used for the original LP after solving a different LP
    local return_status
    local model0_file = "tests/instances/adlittle.mps"
    local model1_file = "tests/instances/avgas.mps"
    -- Clear the current model
    highs:clearModel()

    -- Cannot load non-trivial basis for empty model
    if from_file then
        return_status = highs:readBasis(basis_file)
    else
        return_status = highs:setBasis(basis_data)
    end
    REQUIRE(return_status == HighsStatus.kError)

    -- Read and solve a different model
    highs:readModel(model1_file)
    highs:run()

    -- Cannot load basis for model of different size
    if from_file then
        return_status = highs:readBasis(basis_file)
    else
        return_status = highs:setBasis(basis_data)
    end
    REQUIRE(return_status == HighsStatus.kError)

    -- Clear and load original model and basis
    highs:clearModel()
    highs:readModel(model0_file)
    if from_file then
        return_status = highs:readBasis(basis_file)
    else
        return_status = highs:setBasis(basis_data)
    end
    REQUIRE(return_status == HighsStatus.kOk)

    -- Ensure that no simplex iterations are required when solved from
    -- the optimal basis
    highs:run()
    REQUIRE(highs:getInfo().simplex_iteration_count == 0)
end

local function testBasisRestart(highs, basis_file, from_file)
    -- Checks that no simplex iterations are required if a saved optimal
    -- basis is used for the original LP after changing a bound, solving
    -- - so that the internal basis changes - and then restoring the
    -- original LP
    local return_status
    -- Change a bound and resolve

    local lp = highs:getLp()
    local basis = highs:getBasis()
    local solution = highs:getSolution()
    local info = highs:getInfo()
    -- Find the first basic variable
    local iCol = 0
    while iCol < lp.num_col_ do
        if basis.col_status[iCol] == HighsBasisStatus.kBasic then break end
        iCol = iCol + 1
    end
    assert(iCol < lp.num_col_)
    local changeCol = iCol
    local old_lower_bound = lp.col_lower_[changeCol]
    local old_upper_bound = lp.col_upper_[changeCol]
    local new_lower_bound = solution.col_value[changeCol] + 0.1
    highs:changeColBounds(changeCol, new_lower_bound, old_upper_bound)

    return_status = highs:run()

    -- Make sure that the test requires iterations
    assert(info.simplex_iteration_count > 0)

    -- Recover bound, load optimal basis and resolve

    highs:changeColBounds(changeCol, old_lower_bound, old_upper_bound)

    if from_file then
        return_status = highs:readBasis(basis_file)
    else
        return_status = highs:setBasis(basis_data)
    end
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)

    REQUIRE(info.simplex_iteration_count == 0)
end

-- No commas in test case name.
TEST_CASE("Basis-file", "[highs_basis_file]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "Basis-file"
    os.execute("mkdir -p tests/tmp")
    local basis_file = "tests/tmp/" .. test_name .. ".bas"
    local invalid_basis_file = "tests/tmp/" .. test_name .. "-Invalid.bas"

    local return_status
    local model0_file = "tests/instances/adlittle.mps"
    local model1_file = "tests/instances/avgas.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    assert(model0_file ~= model1_file)

    return_status = highs:readModel(model0_file)
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:writeBasis(basis_file)
    REQUIRE(return_status == HighsStatus.kOk)

    -- (a file that is not there, as in the original)
    return_status = highs:readBasis("Nobasis.bas")
    REQUIRE(return_status == HighsStatus.kError)

    -- Check error return for some invalid basis files
    local f
    -- Write and read a file for unsupported HiGHS version
    f = io.open(invalid_basis_file, "w")
    f:write("HiGHS v0", "\n")
    f:close()
    return_status = highs:readBasis(invalid_basis_file)
    REQUIRE(return_status == HighsStatus.kError)

    -- Write and read a file for an invalid basis
    f = io.open(invalid_basis_file, "w")
    f:write("HiGHS v1", "\n")
    f:write("None", "\n")
    f:close()
    -- HiGHS v1 basis file is deprecated, but read, so warning is
    -- returned
    REQUIRE(highs:readBasis(invalid_basis_file) == HighsStatus.kWarning)

    -- Write and read a file for an invalid basis
    f = io.open(invalid_basis_file, "w")
    f:write("HiGHS_basis_file v2", "\n")
    f:write("None", "\n")
    f:close()
    REQUIRE(highs:readBasis(invalid_basis_file) == HighsStatus.kOk)

    -- Write and read a file for incompatible number of columns
    f = io.open(invalid_basis_file, "w")
    f:write("HiGHS v1", "\n")
    f:write("Valid", "\n")
    f:write("# Columns ", ("%d"):format(highs:getNumCol() - 1), "\n")
    f:close()
    return_status = highs:readBasis(invalid_basis_file)
    REQUIRE(return_status == HighsStatus.kError)

    testBasisRestart(highs, basis_file, true)
    testBasisReloadModel(highs, basis_file, true)

    os.remove(basis_file)
    os.remove(invalid_basis_file)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("Basis-data", "[highs_basis_data]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "Basis-data"
    -- (the name is only handed on: with from_file false nothing is written or read)
    local basis_file = "tests/tmp/" .. test_name .. "adlittle.bas"
    local return_status
    local model0_file = "tests/instances/adlittle.mps"
    local model1_file = "tests/instances/avgas.mps"

    local highs = Highs.new()
    if not dev_run then
        highs:setOptionValue("output_flag", false)
    end
    assert(model0_file ~= model1_file)

    return_status = highs:readModel(model0_file)
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)

    basis_data = copy(highs:getBasis())
    REQUIRE(return_status == HighsStatus.kOk)

    testBasisRestart(highs, basis_file, false)
    testBasisReloadModel(highs, basis_file, false)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("set-pathological-basis", "[highs_basis_data]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local basis = H.HighsBasis.new()

    basis:clear()
    highs:clearSolver()
    highs:addCol(1.0, 0, 1, 0, nil, nil)
    -- HighsInt index = 0; double value = 1.0; passed as &index, &value: arrays of one entry
    local index = H.vec(0)
    local value = H.vec(1.0)
    highs:addRow(0, 1, 1, index, value)
    -- Set up a basis with everything nonbasic. This will lead to
    -- basic_index being empty when passed to
    -- HFactor::setupGeneral. Previously this led to the creation of
    -- pointer &basic_index[0] that caused Windows failure referenced in
    -- #1129, and reported in #1166. However, now that
    -- basic_index.data() is used to create the pointer, there is no
    -- Windows failure. Within HFactor::setupGeneral and
    -- HFactor::build(), the empty list of basic variables is handled
    -- correctly - with a basis of logicals being created
    H.vecPush(basis.col_status, HighsBasisStatus.kLower)
    H.vecPush(basis.row_status, HighsBasisStatus.kLower)
    highs:setBasis(basis)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)

    basis:clear()
    highs:clearModel()
    highs:addCol(1.0, -kHighsInf, kHighsInf, 0, nil, nil)
    H.vecPush(basis.col_status, HighsBasisStatus.kBasic)
    highs:setBasis(basis)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnbounded)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("Basis-no-basic", "[highs_basis_data]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:addCol(1.0, 0, 1, 0, nil, nil)
    highs:addCol(-1.0, 0, 1, 0, nil, nil)
    local index = H.vec(0, 1)
    local value = H.vec(1.0, 2.0)
    highs:addRow(0, 1, 2, index, value)
    value[0] = -1.0
    highs:addRow(0, 1, 2, index, value)
    -- Make all variables basic. This is a 2-row version of
    -- set-pathological-basis
    local basis = H.HighsBasis.new()
    H.vecPush(basis.col_status, HighsBasisStatus.kLower)
    H.vecPush(basis.col_status, HighsBasisStatus.kLower)
    H.vecPush(basis.row_status, HighsBasisStatus.kLower)
    H.vecPush(basis.row_status, HighsBasisStatus.kLower)
    REQUIRE(highs:setBasis(basis) == HighsStatus.kOk)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end
    REQUIRE(highs:getInfo().objective_function_value == -0.5)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("Basis-singular", "[highs_basis_data]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(1, 1)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(1, 1)
    lp.row_lower_ = H.vec(1, 1)
    lp.row_upper_ = H.vec(2, 2)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 2, 2, 4)
    highs:passModel(lp)
    local basis = H.HighsBasis.new()
    REQUIRE(highs:setBasis(basis) == HighsStatus.kError)
    basis.col_status = H.vec(HighsBasisStatus.kBasic, HighsBasisStatus.kBasic)
    basis.row_status = H.vec(HighsBasisStatus.kLower, HighsBasisStatus.kLower)
    REQUIRE(highs:setBasis(basis) == HighsStatus.kOk)
end)

TEST_CASE("Basis-read", "[highs_basis_data]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Duplicates test_read_basis in test_highspy.py
    local test_name = "Basis-read"

    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, 1)
    H.vecAssign(lp.col_lower_, lp.num_col_, -kHighsInf)
    H.vecAssign(lp.col_upper_, lp.num_col_, kHighsInf)
    lp.row_lower_ = H.vec(2, 0)
    H.vecAssign(lp.row_upper_, lp.num_row_, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(-1, 1, 1, 1)

    local status_before = HighsBasisStatus.kNonbasic
    local status_after = HighsBasisStatus.kBasic
    local h1 = Highs.new()
    h1:setOptionValue("output_flag", dev_run)
    local basis1 = h1:getBasis()
    h1:passModel(lp)
    REQUIRE(basis1.col_status[0] == status_before)
    h1:run()
    REQUIRE(basis1.col_status[0] == status_after)

    local h2 = Highs.new()
    h2:setOptionValue("output_flag", dev_run)
    local basis2 = h2:getBasis()
    h2:passModel(lp)
    REQUIRE(basis2.col_status[0] == status_before)

    os.execute("mkdir -p tests/tmp")
    local basis_file = "tests/tmp/" .. test_name .. ".bas"
    h1:writeBasis(basis_file)
    h2:readBasis(basis_file)
    REQUIRE(basis2.col_status[0] == status_after)

    os.remove(basis_file)
    Highs.resetThreadScheduler(true)
    Highs.resetThreadScheduler(true)
end)
