-- Ported from check/TestNames.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local kHighsInf = H.kHighsInf

local dev_run = false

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

TEST_CASE("highs-names", "[model_names]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "highs-names"
    os.execute("mkdir -p tests/tmp")
    local solution_file = "tests/tmp/" .. test_name .. ".sol"
    local name
    local model = "avgas"
    local model_file = "tests/instances/" .. model .. ".mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(model_file)
    local lp = highs:getLp()

    local iCol, iRow
    local status
    -- For the status of a call that the original makes inside REQUIRE(...) and
    -- that has an output
    local call_status

    local ck_iCol
    for iCol = 0, lp.num_col_ - 1 do
        status, name = highs:getColName(iCol)
        REQUIRE(status == HighsStatus.kOk)
        status, ck_iCol = highs:getColByName(name)
        REQUIRE(ck_iCol == iCol)
    end
    local ck_iRow
    for iRow = 0, lp.num_row_ - 1 do
        status, name = highs:getRowName(iRow)
        REQUIRE(status == HighsStatus.kOk)
        status, ck_iRow = highs:getRowByName(name)
        REQUIRE(ck_iRow == iRow)
    end

    -- Change all names to distinct new names
    REQUIRE(highs:passColName(-1, "FRED") == HighsStatus.kError)
    REQUIRE(highs:passColName(lp.num_col_, "FRED") == HighsStatus.kError)
    REQUIRE(highs:passColName(0, "") == HighsStatus.kError)
    local col0_name
    for iCol = 0, lp.num_col_ - 1 do
        -- The original builds the name with a std::stringstream
        local name = model .. "_col_" .. iCol
        if iCol == 0 then col0_name = name end
        REQUIRE(highs:passColName(iCol, name) == HighsStatus.kOk)
    end
    REQUIRE(highs:passRowName(-1, "FRED") == HighsStatus.kError)
    REQUIRE(highs:passRowName(lp.num_row_, "FRED") == HighsStatus.kError)
    REQUIRE(highs:passRowName(0, "") == HighsStatus.kError)
    local row0_name
    for iRow = 0, lp.num_row_ - 1 do
        local name = model .. "_row_" .. iRow
        if iRow == 0 then row0_name = name end
        REQUIRE(highs:passRowName(iRow, name) == HighsStatus.kOk)
    end
    highs:run()
    REQUIRE(highs:writeModel("") == HighsStatus.kOk)
    if dev_run then highs:writeSolution("", 1) end

    status, iCol = highs:getColByName(col0_name)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(iCol == 0)
    status, iRow = highs:getRowByName(row0_name)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(iRow == 0)

    -- Change name of column num_col/2 to be the same as column 0
    call_status, name = highs:getColName(0)
    REQUIRE(call_status == HighsStatus.kOk)
    REQUIRE(name == col0_name)
    iCol = math.floor(lp.num_col_ / 2)
    local iCol_name
    call_status, iCol_name = highs:getColName(iCol)
    REQUIRE(call_status == HighsStatus.kOk)
    REQUIRE(highs:passColName(iCol, col0_name) == HighsStatus.kWarning)

    -- column num_col/2 is no longer called iCol_name
    --
    -- The two calls that follow fail, which in the original leaves iCol as it
    -- was (it is used again below): so their index is received in a temporary
    local failed_iCol
    status, failed_iCol = highs:getColByName(iCol_name)
    REQUIRE(status == HighsStatus.kError)

    status, failed_iCol = highs:getColByName(col0_name)
    REQUIRE(status == HighsStatus.kError)

    -- Model can (since duplicates lead to generic names in fix-2887) be
    -- written
    REQUIRE(highs:writeModel("") == HighsStatus.kWarning)
    if dev_run then highs:writeSolution("", 1) end

    -- Reinstate name and model writes OK
    REQUIRE(highs:passColName(iCol, iCol_name) == HighsStatus.kOk)
    REQUIRE(highs:writeModel("") == HighsStatus.kOk)

    -- Change name of row num_row/2 to be the same as row 0
    call_status, name = highs:getRowName(0)
    REQUIRE(call_status == HighsStatus.kOk)
    REQUIRE(name == row0_name)
    iRow = math.floor(lp.num_row_ / 2)
    REQUIRE(highs:passRowName(iRow, row0_name) == HighsStatus.kWarning)
    -- Model can (since duplicates lead to generic names in fix-2887) be
    -- written
    REQUIRE(highs:writeModel("") == HighsStatus.kWarning)
    if dev_run then highs:writeSolution("", 1) end

    -- Now work with a name-less model
    local local_lp = copy(lp)
    H.vecClear(local_lp.col_names_)
    H.vecClear(local_lp.row_names_)
    highs:passModel(local_lp)
    REQUIRE(highs:writeSolution(solution_file, 1) == HighsStatus.kWarning)

    os.remove(solution_file)
end)

TEST_CASE("highs-model-name", "[model_names]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = highs:getLp()

    local name = lp.model_name_
    REQUIRE(name == "")

    highs:passModelName("new_name")
    name = lp.model_name_
    REQUIRE(name == "new_name")
end)

TEST_CASE("highs-illegal-col-row-name", "[model_names]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "highs-illegal-col-row-name"
    os.execute("mkdir -p tests/tmp")
    local lp_file = "tests/tmp/" .. test_name .. ".lp"
    local mps_file = "tests/tmp/" .. test_name .. ".mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(1, 2)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(1, 1)
    lp.row_lower_ = H.vec(-kHighsInf)
    lp.row_upper_ = H.vec(5)
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1, 1)

    local mps_write_return = HighsStatus.kWarning
    local lp_write_return = HighsStatus.kWarning
    local status = HighsStatus.kOk
    for k = 0, 2 do
        if k == 0 then
            -- Repacing space with "_" is OK, but "^" is illegal for LP
            lp.col_names_ = H.vec("Col 0", "Col^1")
            lp.row_names_ = H.vec("Row 0")
        elseif k == 1 then
            -- Replacing blank with "c_ekk0" is OK, but "^" is illegal for
            -- LP
            lp.col_names_ = H.vec("", "Col^1")
            lp.row_names_ = H.vec("Row 0")
        else
            -- Repacing space yields duplicate, and "^" is illegal for
            -- LP
            lp.col_names_ = H.vec("Col 0", "Col_0")
            lp.row_names_ = H.vec("Row^0")
        end
        status = h:passModel(lp)
        REQUIRE(status ~= HighsStatus.kError)

        status = h:writeModel(mps_file)
        REQUIRE(status == mps_write_return)

        status = h:writeModel(lp_file)
        REQUIRE(status == lp_write_return)
    end
    status = h:readModel(mps_file)
    REQUIRE(status == HighsStatus.kOk)

    status = h:readModel(lp_file)
    REQUIRE(status == HighsStatus.kOk)

    os.remove(mps_file)
    os.remove(lp_file)
end)

TEST_CASE("test-3316", "[model_names]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local lp = H.HighsLp.new()
    local dim = 10
    lp.num_col_ = dim
    lp.num_row_ = 1
    H.vecAssign(lp.col_cost_, dim, 0)
    H.vecAssign(lp.col_lower_, dim, 0)
    H.vecAssign(lp.col_upper_, dim, 1)
    lp.row_lower_ = H.vec(-kHighsInf)
    lp.row_upper_ = H.vec(5)
    H.vecAssign(lp.a_matrix_.start_, dim + 1, 0)
    H.vecAssign(lp.a_matrix_.index_, dim, 0)
    H.vecAssign(lp.a_matrix_.value_, dim, 1)
    for iCol = 0, dim - 1 do
        -- -iCol in the original, in integers: written so that column 0 gets 0
        -- and not the -0 of a double
        lp.col_cost_[iCol] = 0 - iCol
        lp.a_matrix_.start_[iCol] = iCol
    end
    lp.a_matrix_.start_[dim] = dim
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    REQUIRE(h:passColName(0, "C3") == HighsStatus.kOk)
    -- Names are now [C3], so passing (1, "C1") is OK
    REQUIRE(h:passColName(1, "C1") == HighsStatus.kOk)
    -- Names are now [C3, C1], so passing (2, "C3") yields duplicate
    REQUIRE(h:passColName(2, "C3") == HighsStatus.kWarning)
    -- Names are now [C3, C1, C3], so passing (2, "C2") is OK, and C3 is
    -- no longer duplicate
    REQUIRE(h:passColName(2, "C2") == HighsStatus.kOk)
    -- Names are now [C3, C1, C2], so passing (3, "C3") yields duplicate
    REQUIRE(h:passColName(3, "C3") == HighsStatus.kWarning)
    -- Names are now [C3, C1, C2, C3], so passing (0, "C0") is OK, and C3 is
    -- no longer duplicate
    REQUIRE(h:passColName(0, "C0") == HighsStatus.kOk)
    -- Names are now [C0, C1, C2, C3], and the name hash has records
    --
    -- [("C0", 0), ("C2", 2), ("C1", 1), ("C3", 0), ("", -5)]

    local status
    local col
    status, col = h:getColByName("C0")
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(col == 0)
    status, col = h:getColByName("C1")
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(col == 1)
    status, col = h:getColByName("C2")
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(col == 2)
    -- The name hash index associated with "C3" is not 3, but its
    -- duplicate count reduced to zero. As a result, there is a failure
    -- in getIndexFromName, which is rectified by reforming the name
    -- hash
    status, col = h:getColByName("C3")
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(col == 3)
    -- There are six blank names, so the following fails
    status = h:getColByName("")
    REQUIRE(status == HighsStatus.kError)
end)
