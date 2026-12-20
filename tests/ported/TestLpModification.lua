-- Ported from check/TestLpModification.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Avgas = dofile("tests/ported/Avgas.lua")
local SpecialLps = dofile("tests/ported/SpecialLps.lua")
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsBasisStatus = H.HighsBasisStatus
local HighsVarType = H.HighsVarType
local MatrixFormat = H.MatrixFormat
local kHighsInf = H.kHighsInf
local avgas_num_col = Avgas.avgas_num_col
local avgas_num_row = Avgas.avgas_num_row

local dev_run = false
local inf = math.huge -- const double inf = kHighsInf; (from SpecialLps.h)
local double_equal_tolerance = 1e-5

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

-- The static helper functions of the original are declared at its top and
-- defined after the "LP-delete-ip-var" case: here they are defined before use.

local function HighsStatusReport(log_options, message, status)
    if not dev_run then return end
    -- highsLogUser(log_options, HighsLogType::kInfo, ...): printing, dropped
end

local function callRun(highs, log_options, message, require_return_status)
    local return_status = highs:run()
    HighsStatusReport(log_options, message, return_status)
    REQUIRE(return_status == require_return_status)
end

local function areLpColEqual(num_col0, colCost0, colLower0, colUpper0, num_nz0, Astart0, Aindex0, Avalue0,
                             num_col1, colCost1, colLower1, colUpper1, num_nz1, Astart1, Aindex1, Avalue1,
                             infinite_bound)
    if num_col0 ~= num_col1 then
        return false
    end
    if num_col0 == 0 then return true end
    local num_col = num_col0
    for col = 0, num_col - 1 do
        if colCost0[col] ~= colCost1[col] then
            return false
        end
    end
    for col = 0, num_col - 1 do
        -- The original leaves the loop body with `continue` where the `if`s are false here
        if not (colLower0[col] <= -infinite_bound and colLower1[col] <= -infinite_bound) then
            if colLower0[col] ~= colLower1[col] then
                return false
            end
            if not (colUpper0[col] >= infinite_bound and colUpper1[col] >= infinite_bound) then
                if colUpper0[col] ~= colUpper1[col] then
                    return false
                end
            end
        end
    end
    if num_nz0 ~= num_nz1 then
        return false
    end
    if num_nz0 == 0 then return true end
    for col = 0, num_col - 1 do
        if Astart0[col] ~= Astart1[col] then
            return false
        end
    end
    local num_nz = num_nz0
    for nz = 0, num_nz - 1 do
        if Aindex0[nz] ~= Aindex1[nz] then
            return false
        end
        if Avalue0[nz] ~= Avalue1[nz] then
            return false
        end
    end
    return true
end

local function areLpRowEqual(num_row0, rowLower0, rowUpper0, num_nz0, ARstart0, ARindex0, ARvalue0,
                             num_row1, rowLower1, rowUpper1, num_nz1, ARstart1, ARindex1, ARvalue1,
                             infinite_bound)
    if num_row0 ~= num_row1 then
        return false
    end
    if num_row0 == 0 then return true end
    local num_row = num_row0
    for row = 0, num_row - 1 do
        -- The original leaves the loop body with `continue` where the `if`s are false here
        if not (rowLower0[row] <= -infinite_bound and rowLower1[row] <= -infinite_bound) then
            if rowLower0[row] ~= rowLower1[row] then
                return false
            end
            if not (rowUpper0[row] >= infinite_bound and rowUpper1[row] >= infinite_bound) then
                if rowUpper0[row] ~= rowUpper1[row] then
                    return false
                end
            end
        end
    end
    if num_nz0 ~= num_nz1 then
        return false
    end
    if num_nz0 == 0 then return true end
    for row = 0, num_row - 1 do
        if ARstart0[row] ~= ARstart1[row] then
            return false
        end
    end
    local num_nz = num_nz0
    for nz = 0, num_nz - 1 do
        if ARindex0[nz] ~= ARindex1[nz] then
            return false
        end
        if ARvalue0[nz] ~= ARvalue1[nz] then
            return false
        end
    end
    return true
end

-- The original takes the two LPs by value; they are only read, so no copy is made here.
local function areLpEqual(lp0, lp1, infinite_bound)
    local return_bool
    if lp0.a_matrix_.format_ ~= lp1.a_matrix_.format_ then return false end
    if lp0.num_col_ > 0 and lp1.num_col_ > 0 then
        local lp0_num_nz = lp0.a_matrix_.start_[lp0.num_col_]
        local lp1_num_nz = lp1.a_matrix_.start_[lp1.num_col_]
        return_bool = areLpColEqual(
            lp0.num_col_, lp0.col_cost_, lp0.col_lower_,
            lp0.col_upper_, lp0_num_nz, lp0.a_matrix_.start_,
            lp0.a_matrix_.index_, lp0.a_matrix_.value_, lp1.num_col_,
            lp1.col_cost_, lp1.col_lower_, lp1.col_upper_,
            lp1_num_nz, lp1.a_matrix_.start_, lp1.a_matrix_.index_,
            lp1.a_matrix_.value_, infinite_bound)
        if not return_bool then return return_bool end
    end
    if lp0.num_row_ > 0 and lp1.num_row_ > 0 then
        local lp0_num_nz = 0
        local lp1_num_nz = 0
        return_bool = areLpRowEqual(
            lp0.num_row_, lp0.row_lower_, lp0.row_upper_, lp0_num_nz,
            nil, nil, nil, lp1.num_row_, lp1.row_lower_,
            lp1.row_upper_, lp1_num_nz, nil, nil, nil, infinite_bound)
    end
    return return_bool
end

local function testDeleteKeep(index_collection)
    local delete_from_index
    local delete_to_index
    local keep_from_index
    local keep_to_index
    local current_set_entry
    local set = index_collection.set_
    local mask = index_collection.mask_
    local dimension = index_collection.dimension_
    -- if (dev_run) { printf of the index collection }: dropped

    keep_from_index = 0
    if index_collection.is_interval_ then
        keep_to_index = index_collection.from_ - 1
    elseif index_collection.is_set_ then
        current_set_entry = 0
        keep_to_index = set[0] - 1
    else
        keep_to_index = dimension
        for index = 0, dimension - 1 do
            if mask[index] ~= 0 then
                keep_to_index = index - 1
                break
            end
        end
    end
    if keep_to_index >= dimension - 1 then return end
    for k = 0, dimension - 1 do
        -- void updateOutInIndex(const HighsIndexCollection&, HighsInt& out_from_ix, HighsInt& out_to_ix,
        -- HighsInt& in_from_ix, HighsInt& in_to_ix, HighsInt& current_set_entry): two of the five are
        -- read as well as written, so the parameter list is kept whole and all five come back in
        -- parameter order (PORTING.md, "An in-out scalar").
        delete_from_index, delete_to_index, keep_from_index, keep_to_index, current_set_entry =
            H.updateOutInIndex(index_collection, delete_from_index, delete_to_index, keep_from_index, keep_to_index,
                current_set_entry)
        if delete_to_index >= dimension - 1 or keep_to_index >= dimension - 1 then
            break
        end
    end
end

local function testAllDeleteKeep(num_row)
    -- Test the extraction of intervals from index collections
    local set = H.vec(1, 4, 5, 8)
    local mask = H.vec(0, 1, 0, 0, 1, 1, 0, 0, 1, 0)

    local index_collection = H.HighsIndexCollection.new()
    index_collection.dimension_ = num_row
    index_collection.is_interval_ = false
    index_collection.from_ = 3
    index_collection.to_ = 6
    index_collection.is_set_ = false
    index_collection.set_num_entries_ = 4
    -- The original assigns the vectors, which copies them: the changes made
    -- to set and mask below do not reach the index collection
    index_collection.set_ = H.vecCopy(set)
    index_collection.is_mask_ = false
    index_collection.mask_ = H.vecCopy(mask)

    local save_from = index_collection.from_
    local save_set_0 = set[0]
    local save_mask_0 = mask[0]

    local to_pass = 2 -- 2
    for pass = 0, to_pass do
        if pass == 1 then
            -- Mods to test LH limit behaviour
            index_collection.from_ = 0
            set[0] = 0
            mask[0] = 1
        elseif pass == 2 then
            -- Mods to test RH limit behaviour
            index_collection.from_ = save_from
            index_collection.to_ = 9
            set[0] = save_set_0
            set[3] = 9
            mask[0] = save_mask_0
            mask[9] = 1
        end

        index_collection.is_interval_ = true
        testDeleteKeep(index_collection)
        index_collection.is_interval_ = false

        index_collection.is_set_ = true
        testDeleteKeep(index_collection)
        index_collection.is_set_ = false

        index_collection.is_mask_ = true
        testDeleteKeep(index_collection)
    end
    return true
end

-- The original sets up log options with output_flag = dev_run and calls
-- highsLogDev and reportLp: printing only, dropped.
local function messageReportLp(message, lp)
end

-- The original sets up log options and calls highsLogDev and reportMatrix:
-- printing only, dropped. (It is not called by any case.)
local function messageReportMatrix(message, num_col, num_nz, start, index, value)
end

TEST_CASE("LP-717-od", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    REQUIRE(highs:addCol(0.0, -inf, inf, 0, nil, nil) ==
        HighsStatus.kOk)
    local index = H.vec(0)
    local value = H.vec(1.0)
    REQUIRE(highs:addRow(2.0, inf, 1, index, value) ==
        HighsStatus.kOk)
    REQUIRE(highs:addCol(0.0, -inf, inf, 0, nil, nil) ==
        HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-717-full0", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Add columns to an LP with a small matrix held row-wise so that
    -- the orientation is flipped
    local row_block_num_col = 2
    local row_block_num_row = 3
    local col_block_num_col = 3

    local lp = H.HighsLp.new()
    lp.num_col_ = row_block_num_col + col_block_num_col
    lp.num_row_ = row_block_num_row
    lp.col_cost_ = H.vec(-2, -1, -2, -3, -3)
    lp.col_lower_ = H.vec(0, 0, 0, 0, 0)
    lp.col_upper_ = H.vec(1, 1, 1, 1, 1)
    lp.row_lower_ = H.vec(-inf, -inf, -inf)
    lp.row_upper_ = H.vec(-2, 2, 1)
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.start_ = H.vec(0, 3, 8, 10)
    lp.a_matrix_.index_ = H.vec(0, 2, 4, 0, 1, 2, 3, 4, 1, 3)
    lp.a_matrix_.value_ = H.vec(1, -1, -3, 1, 1, 1, -2, 3, 1, 2)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local highs_lp = highs:getLp()
    highs:passModel(lp)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end
    local info0 = copy(highs:getInfo())
    local solution0 = copy(highs:getSolution())
    highs:clear()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local row_block_col_cost = H.vec()
    local row_block_col_lower = H.vec()
    local row_block_col_upper = H.vec()
    local row_block_row_lower = H.vec()
    local row_block_row_upper = H.vec()

    local col_block_col_cost = H.vec()
    local col_block_col_lower = H.vec()
    local col_block_col_upper = H.vec()
    local col_block_row_lower = H.vec()
    local col_block_row_upper = H.vec()

    for iCol = 0, lp.num_col_ - 1 do
        if iCol < row_block_num_col then
            H.vecPush(row_block_col_cost, lp.col_cost_[iCol])
            H.vecPush(row_block_col_lower, lp.col_lower_[iCol])
            H.vecPush(row_block_col_upper, lp.col_upper_[iCol])
        else
            H.vecPush(col_block_col_cost, lp.col_cost_[iCol])
            H.vecPush(col_block_col_lower, lp.col_lower_[iCol])
            H.vecPush(col_block_col_upper, lp.col_upper_[iCol])
        end
    end
    row_block_row_lower = H.vecCopy(lp.row_lower_)
    row_block_row_upper = H.vecCopy(lp.row_upper_)

    local row_block_num_nz
    local row_block_start = H.vec()
    local row_block_index = H.vec()
    local row_block_value = H.vec()

    for iRow = 0, row_block_num_row - 1 do
        H.vecPush(row_block_start, row_block_index.n)
        for iEl = lp.a_matrix_.start_[iRow], lp.a_matrix_.start_[iRow + 1] - 1 do
            local iCol = lp.a_matrix_.index_[iEl]
            if iCol < row_block_num_col then
                H.vecPush(row_block_index, iCol)
                H.vecPush(row_block_value, lp.a_matrix_.value_[iEl])
            end
        end
    end
    row_block_num_nz = row_block_index.n

    REQUIRE(highs:addCols(row_block_num_col, row_block_col_cost,
        row_block_col_lower, row_block_col_upper,
        0, nil, nil, nil) == HighsStatus.kOk)

    REQUIRE(highs:addRows(row_block_num_row, row_block_row_lower,
        row_block_row_upper, row_block_num_nz,
        row_block_start, row_block_index,
        row_block_value) == HighsStatus.kOk)

    -- Column block
    local col_block_num_nz = 6
    local col_block_start = H.vec(0, 2, 4)
    local col_block_index = H.vec(0, 1, 1, 2, 0, 1)
    local col_block_value = H.vec(-1, 1, -2, 2, -3, 3)
    REQUIRE(highs:addCols(col_block_num_col, col_block_col_cost,
        col_block_col_lower, col_block_col_upper,
        col_block_num_nz, col_block_start,
        col_block_index,
        col_block_value) == HighsStatus.kOk)

    highs:run()
    if dev_run then highs:writeSolution("", 1) end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-717-full1", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Add columns to an LP with a larger matrix held row-wise so that
    -- the orientation is not flipped
    local row_block_num_col = 5
    local row_block_num_row = 3
    local col_block_num_col = 3

    local lp = H.HighsLp.new()
    lp.num_col_ = row_block_num_col + col_block_num_col
    lp.num_row_ = row_block_num_row
    lp.col_cost_ = H.vec(-1, -1, -1, -1, -2, -2, -3, -3)
    lp.col_lower_ = H.vec(0, 0, 0, 0, 0, 0, 0, 0)
    lp.col_upper_ = H.vec(1, 1, 1, 1, 1, 1, 1, 1)
    lp.row_lower_ = H.vec(-inf, -inf, -inf)
    lp.row_upper_ = H.vec(-5, 5, 1)
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.start_ = H.vec(0, 5, 13, 16)
    lp.a_matrix_.index_ = H.vec(0, 2, 4, 5, 7, 0, 1, 2, 3, 4, 5, 6, 7, 1, 3, 6)
    lp.a_matrix_.value_ = H.vec(1, -1, 1, -1, -3, 1, 1, 1, 1, 1, 1, -2, 3, 1, -1, 2)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local highs_lp = highs:getLp()
    highs:passModel(lp)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end
    local info0 = copy(highs:getInfo())
    local solution0 = copy(highs:getSolution())
    highs:clear()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local row_block_col_cost = H.vec()
    local row_block_col_lower = H.vec()
    local row_block_col_upper = H.vec()
    local row_block_row_lower = H.vec()
    local row_block_row_upper = H.vec()

    local col_block_col_cost = H.vec()
    local col_block_col_lower = H.vec()
    local col_block_col_upper = H.vec()
    local col_block_row_lower = H.vec()
    local col_block_row_upper = H.vec()

    for iCol = 0, lp.num_col_ - 1 do
        if iCol < row_block_num_col then
            H.vecPush(row_block_col_cost, lp.col_cost_[iCol])
            H.vecPush(row_block_col_lower, lp.col_lower_[iCol])
            H.vecPush(row_block_col_upper, lp.col_upper_[iCol])
        else
            H.vecPush(col_block_col_cost, lp.col_cost_[iCol])
            H.vecPush(col_block_col_lower, lp.col_lower_[iCol])
            H.vecPush(col_block_col_upper, lp.col_upper_[iCol])
        end
    end
    row_block_row_lower = H.vecCopy(lp.row_lower_)
    row_block_row_upper = H.vecCopy(lp.row_upper_)

    local row_block_num_nz
    local row_block_start = H.vec()
    local row_block_index = H.vec()
    local row_block_value = H.vec()

    for iRow = 0, row_block_num_row - 1 do
        H.vecPush(row_block_start, row_block_index.n)
        for iEl = lp.a_matrix_.start_[iRow], lp.a_matrix_.start_[iRow + 1] - 1 do
            local iCol = lp.a_matrix_.index_[iEl]
            if iCol < row_block_num_col then
                H.vecPush(row_block_index, iCol)
                H.vecPush(row_block_value, lp.a_matrix_.value_[iEl])
            end
        end
    end
    row_block_num_nz = row_block_index.n

    REQUIRE(highs:addCols(row_block_num_col, row_block_col_cost,
        row_block_col_lower, row_block_col_upper,
        0, nil, nil, nil) == HighsStatus.kOk)

    REQUIRE(highs:addRows(row_block_num_row, row_block_row_lower,
        row_block_row_upper, row_block_num_nz,
        row_block_start, row_block_index,
        row_block_value) == HighsStatus.kOk)

    -- Column block
    local col_block_num_nz = 6
    local col_block_start = H.vec(0, 2, 4)
    local col_block_index = H.vec(0, 1, 1, 2, 0, 1)
    local col_block_value = H.vec(-1, 1, -2, 2, -3, 3)
    REQUIRE(highs:addCols(col_block_num_col, col_block_col_cost,
        col_block_col_lower, col_block_col_upper,
        col_block_num_nz, col_block_start,
        col_block_index,
        col_block_value) == HighsStatus.kOk)

    local equal_lp = lp == highs_lp
    REQUIRE(equal_lp)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-717-full2", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Add columns and then rows to an LP with a larger matrix held
    -- row-wise so that the orientation is not flipped
    local row_block_num_col = 5
    local row_block_num_row = 3
    local col_block_num_col = 3

    local lp = H.HighsLp.new()
    lp.num_col_ = row_block_num_col + col_block_num_col
    lp.num_row_ = 2 * row_block_num_row
    lp.col_cost_ = H.vec(-1, -1, -1, -1, -2, -2, -3, -3)
    lp.col_lower_ = H.vec(0, 0, 0, 0, 0, 0, 0, 0)
    lp.col_upper_ = H.vec(1, 1, 1, 1, 1, 1, 1, 1)
    lp.row_lower_ = H.vec(-inf, -inf, -inf)
    lp.row_upper_ = H.vec(-1, 6, 2)
    for iRow = 0, row_block_num_row - 1 do
        H.vecPush(lp.row_lower_, lp.row_lower_[iRow])
        H.vecPush(lp.row_upper_, lp.row_upper_[iRow])
    end
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.start_ = H.vec(0, 5, 13, 16, 19, 24, 26)
    lp.a_matrix_.index_ = H.vec(0, 2, 4, 5, 7, 0, 1, 2, 3, 4, 5, 6, 7,
        1, 3, 6, 0, 2, 4, 0, 1, 2, 3, 4, 1, 3)
    lp.a_matrix_.value_ = H.vec(1, -1, 1, -1, -3, 1, 1, 1, 1, 1, 1, -2, 3,
        1, -1, 2, 1, -1, 1, 1, 1, 1, 1, 1, 1, -1)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local highs_lp = highs:getLp()
    highs:passModel(lp)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end
    local info0 = copy(highs:getInfo())
    local solution0 = copy(highs:getSolution())
    highs:clear()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local row_block_col_cost = H.vec()
    local row_block_col_lower = H.vec()
    local row_block_col_upper = H.vec()
    local row_block_row_lower = H.vec()
    local row_block_row_upper = H.vec()

    local col_block_col_cost = H.vec()
    local col_block_col_lower = H.vec()
    local col_block_col_upper = H.vec()
    local col_block_row_lower = H.vec()
    local col_block_row_upper = H.vec()

    for iCol = 0, lp.num_col_ - 1 do
        if iCol < row_block_num_col then
            H.vecPush(row_block_col_cost, lp.col_cost_[iCol])
            H.vecPush(row_block_col_lower, lp.col_lower_[iCol])
            H.vecPush(row_block_col_upper, lp.col_upper_[iCol])
        else
            H.vecPush(col_block_col_cost, lp.col_cost_[iCol])
            H.vecPush(col_block_col_lower, lp.col_lower_[iCol])
            H.vecPush(col_block_col_upper, lp.col_upper_[iCol])
        end
    end
    row_block_row_lower = H.vecCopy(lp.row_lower_)
    row_block_row_upper = H.vecCopy(lp.row_upper_)

    local row_block_num_nz
    local row_block_start = H.vec()
    local row_block_index = H.vec()
    local row_block_value = H.vec()

    for iRow = 0, row_block_num_row - 1 do
        H.vecPush(row_block_start, row_block_index.n)
        for iEl = lp.a_matrix_.start_[iRow], lp.a_matrix_.start_[iRow + 1] - 1 do
            local iCol = lp.a_matrix_.index_[iEl]
            if iCol < row_block_num_col then
                H.vecPush(row_block_index, iCol)
                H.vecPush(row_block_value, lp.a_matrix_.value_[iEl])
            end
        end
    end
    row_block_num_nz = row_block_index.n

    REQUIRE(highs:addCols(row_block_num_col, row_block_col_cost,
        row_block_col_lower, row_block_col_upper,
        0, nil, nil, nil) == HighsStatus.kOk)

    REQUIRE(highs:addRows(row_block_num_row, row_block_row_lower,
        row_block_row_upper, row_block_num_nz,
        row_block_start, row_block_index,
        row_block_value) == HighsStatus.kOk)

    -- Column block
    local col_block_num_nz = 6
    local col_block_start = H.vec(0, 2, 4)
    local col_block_index = H.vec(0, 1, 1, 2, 0, 1)
    local col_block_value = H.vec(-1, 1, -2, 2, -3, 3)
    REQUIRE(highs:addCols(col_block_num_col, col_block_col_cost,
        col_block_col_lower, col_block_col_upper,
        col_block_num_nz, col_block_start,
        col_block_index,
        col_block_value) == HighsStatus.kOk)

    REQUIRE(highs:addRows(row_block_num_row, row_block_row_lower,
        row_block_row_upper, row_block_num_nz,
        row_block_start, row_block_index,
        row_block_value) == HighsStatus.kOk)

    local equal_lp = lp == highs_lp
    REQUIRE(equal_lp)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-modification", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    testAllDeleteKeep(10)

    local options = H.HighsOptions.new()
    --  options.log_dev_level = kHighsLogDevLevelVerbose;

    local avgas = Avgas.new()
    local num_row = 0
    local num_row_nz = 0
    local rowLower = H.vec()
    local rowUpper = H.vec()
    local ARstart = H.vec()
    local ARindex = H.vec()
    local ARvalue = H.vec()

    for row = 0, avgas_num_row - 1 do
        num_row, num_row_nz = avgas:addRow(row, num_row, num_row_nz, rowLower, rowUpper, ARstart, ARindex,
            ARvalue)
    end

    local num_col = 0
    local num_col_nz = 0
    local colCost = H.vec()
    local colLower = H.vec()
    local colUpper = H.vec()
    local Astart = H.vec()
    local Aindex = H.vec()
    local Avalue = H.vec()
    for col = 0, avgas_num_col - 1 do
        num_col, num_col_nz = avgas:addCol(col, num_col, num_col_nz, colCost, colLower, colUpper, Astart,
            Aindex, Avalue)
    end

    local return_status
    local model_status
    -- Receives the status of a call that the original tests inside a
    -- REQUIRE while it also writes to output parameters
    local status

    -- Create two empty LPs: one to be initialised as AVGAS by adding
    -- all the columns and rows separately, the other to be built by
    -- adding piecemeal.
    local avgas_lp = H.HighsLp.new()
    local lp = H.HighsLp.new()

    local avgas_highs = Highs.new()
    avgas_highs:passOptions(options)
    if not dev_run then avgas_highs:setOptionValue("output_flag", false) end
    return_status = avgas_highs:passModel(avgas_lp)
    HighsStatusReport(options.log_options, "avgas_highs.passModel(avgas_lp)",
        return_status)
    REQUIRE(return_status == HighsStatus.kOk)

    REQUIRE(avgas_highs:addCols(num_col, colCost, colLower,
        colUpper, 0, nil, nil,
        nil) == HighsStatus.kOk)
    REQUIRE(avgas_highs:addRows(num_row, rowLower, rowUpper,
        num_row_nz, ARstart, ARindex,
        ARvalue) == HighsStatus.kOk)

    --  return_status = avgas_highs.writeModel("");

    local highs = Highs.new()
    highs:passOptions(options)
    if not dev_run then highs:setOptionValue("output_flag", false) end
    return_status = highs:setOptionValue("highs_debug_level", 3)
    REQUIRE(return_status == HighsStatus.kOk)

    lp.model_name_ = "Building avgas"
    return_status = highs:passModel(lp)
    REQUIRE(return_status == HighsStatus.kOk)

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kNotset)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kModelEmpty)

    -- Adding column vectors and matrix to model with no rows returns an error
    REQUIRE(highs:addCols(num_col, colCost, colLower,
        colUpper, num_col_nz, Astart,
        Aindex, Avalue) == HighsStatus.kError)

    -- Adding column vectors to model with no rows returns OK
    REQUIRE(highs:addCols(num_col, colCost, colLower,
        colUpper, 0, nil, nil,
        nil) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    --  return_status = highs.writeModel("");

    -- Adding row vectors and matrix to model with columns returns OK
    REQUIRE(highs:addRows(num_row, rowLower, rowUpper, num_row_nz,
        ARstart, ARindex,
        ARvalue) == HighsStatus.kOk)

    --  return_status = highs.writeModel("");

    REQUIRE(
        areLpEqual(highs:getLp(), avgas_highs:getLp(), options.infinite_bound))

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kOptimal)

    local avgas_optimal_objective_value
    avgas_optimal_objective_value = select(2, highs:getInfoValue("objective_function_value"))
    local optimal_objective_value

    -- Getting columns from the LP is OK
    local col1357_col_mask = H.vec(0, 1, 0, 1, 0, 1, 0, 1)
    local col1357_col_set = H.vec(1, 3, 5, 7)
    local col1357_illegal_col_set = H.vec(3, 7, 1, 5)
    local col1357_num_ix = 4
    local col1357_num_col
    local col1357_num_nz
    -- The original allocates these arrays with malloc: vectors of that size here
    local col1357_cost = H.vecNew(col1357_num_ix, 0)
    local col1357_lower = H.vecNew(col1357_num_ix, 0)
    local col1357_upper = H.vecNew(col1357_num_ix, 0)
    local col1357_start = H.vecNew(col1357_num_ix, 0)
    local col1357_index = H.vecNew(num_col_nz, 0)
    local col1357_value = H.vecNew(num_col_nz, 0)

    status, col1357_num_col, col1357_num_nz = highs:getCols(3, 6, col1357_cost, col1357_lower,
        col1357_upper, col1357_start,
        col1357_index, col1357_value)
    REQUIRE(status == HighsStatus.kOk)

    -- The call fails: only its status is received
    REQUIRE(highs:getCols(col1357_num_ix, col1357_illegal_col_set,
        col1357_cost, col1357_lower,
        col1357_upper, col1357_start,
        col1357_index, col1357_value) == HighsStatus.kError)

    status, col1357_num_col, col1357_num_nz = highs:getCols(col1357_num_ix, col1357_col_set,
        col1357_cost, col1357_lower, col1357_upper,
        col1357_start, col1357_index,
        col1357_value)
    REQUIRE(status == HighsStatus.kOk)

    status, col1357_num_col, col1357_num_nz = highs:getCols(col1357_col_mask, col1357_cost,
        col1357_lower, col1357_upper,
        col1357_start, col1357_index,
        col1357_value)
    REQUIRE(status == HighsStatus.kOk)

    -- Try to delete an empty range of cols: OK
    REQUIRE(highs:deleteCols(0, -1) == HighsStatus.kOk)

    -- Try to delete more cols than there are: ERROR
    REQUIRE(highs:deleteCols(0, num_col + 1) == HighsStatus.kError)

    REQUIRE(highs:deleteCols(col1357_num_ix, col1357_col_set) ==
        HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:addCols(col1357_num_col, col1357_cost, col1357_lower,
        col1357_upper, col1357_num_nz, col1357_start,
        col1357_index, col1357_value) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kOptimal)

    optimal_objective_value = select(2, highs:getInfoValue("objective_function_value"))
    REQUIRE(optimal_objective_value == avgas_optimal_objective_value)

    -- Delete all the columns: OK
    REQUIRE(highs:deleteCols(0, num_col - 1) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Delete all the rows: OK
    REQUIRE(highs:deleteRows(0, num_row - 1) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Adding column vectors to model with no rows returns OK
    REQUIRE(highs:addCols(num_col, colCost, colLower,
        colUpper, 0, nil, nil,
        nil) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Adding row vectors and matrix to model with columns returns OK
    REQUIRE(highs:addRows(num_row, rowLower, rowUpper, num_row_nz,
        ARstart, ARindex,
        ARvalue) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Getting rows from the LP is OK
    local from_row_ix = 0
    local to_row_ix = 3
    local row0135789_row_set = H.vec(0, 1, 3, 5, 7, 8, 9)
    local row0135789_row_mask = H.vec(1, 1, 0, 1, 0, 1, 0, 1, 1, 1)
    local row0135789_num_ix = 7
    local row0135789_num_row
    local row0135789_num_nz
    local row0135789_lower = H.vecNew(row0135789_num_ix, 0)
    local row0135789_upper = H.vecNew(row0135789_num_ix, 0)
    local row0135789_start = H.vecNew(row0135789_num_ix, 0)
    local row0135789_index = H.vecNew(num_row_nz, 0)
    local row0135789_value = H.vecNew(num_row_nz, 0)

    status, row0135789_num_row, row0135789_num_nz = highs:getRows(from_row_ix, to_row_ix,
        row0135789_lower, row0135789_upper,
        row0135789_start, row0135789_index,
        row0135789_value)
    REQUIRE(status == HighsStatus.kOk)

    status, row0135789_num_row, row0135789_num_nz = highs:getRows(row0135789_num_ix, row0135789_row_set,
        row0135789_lower, row0135789_upper,
        row0135789_start, row0135789_index,
        row0135789_value)
    REQUIRE(status == HighsStatus.kOk)

    status, row0135789_num_row, row0135789_num_nz = highs:getRows(row0135789_row_mask,
        row0135789_lower, row0135789_upper,
        row0135789_start, row0135789_index,
        row0135789_value)
    REQUIRE(status == HighsStatus.kOk)

    status, row0135789_num_row, row0135789_num_nz = highs:getRows(row0135789_num_ix, row0135789_row_set,
        row0135789_lower, row0135789_upper,
        row0135789_start, row0135789_index,
        row0135789_value)
    REQUIRE(status == HighsStatus.kOk)

    REQUIRE(highs:deleteRows(row0135789_num_ix, row0135789_row_set) ==
        HighsStatus.kOk)

    local row012_row_set = H.vec(0, 1, 2)
    local row012_row_mask = H.vec(1, 1, 1)
    local row012_num_ix = 3
    local row012_num_row
    local row012_num_nz
    local row012_lower = H.vecNew(row012_num_ix, 0)
    local row012_upper = H.vecNew(row012_num_ix, 0)
    local row012_start = H.vecNew(row012_num_ix, 0)
    local row012_index = H.vecNew(num_row_nz, 0)
    local row012_value = H.vecNew(num_row_nz, 0)

    status, row012_num_row, row012_num_nz = highs:getRows(row012_num_ix, row012_row_set,
        row012_lower, row012_upper, row012_start,
        row012_index, row012_value)
    REQUIRE(status == HighsStatus.kOk)

    REQUIRE(highs:deleteRows(row012_row_mask) == HighsStatus.kOk)

    -- Delete all the columns: OK
    REQUIRE(highs:deleteCols(0, num_col - 1) == HighsStatus.kOk)

    messageReportLp("After deleting all columns", highs:getLp())

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Can't add rows with no columns
    REQUIRE(highs:addRows(row0135789_num_row, row0135789_lower, row0135789_upper,
        row0135789_num_nz, row0135789_start, row0135789_index,
        row0135789_value) == HighsStatus.kError)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Adding column vectors to model with no rows returns OK
    REQUIRE(highs:addCols(num_col, colCost, colLower,
        colUpper, 0, nil, nil,
        nil) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:addRows(row0135789_num_row, row0135789_lower, row0135789_upper,
        row0135789_num_nz, row0135789_start, row0135789_index,
        row0135789_value) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    --  highs.setOptionValue("log_dev_level", 2);
    --  highs.setOptionValue("highs_debug_level", 3);
    --  highs.setOptionValue("output_flag", true);
    REQUIRE(highs:addRows(row012_num_row, row012_lower, row012_upper,
        row012_num_nz, row012_start, row012_index,
        row012_value) == HighsStatus.kOk)

    --  messageReportLp("After restoring all rows", highs.getLp());

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    --  highs.setOptionValue("log_dev_level", 0);
    --  highs.setOptionValue("highs_debug_level", 0);
    --  highs.setOptionValue("output_flag", false);

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kOptimal)

    optimal_objective_value = select(2, highs:getInfoValue("objective_function_value"))
    REQUIRE(math.abs(optimal_objective_value - avgas_optimal_objective_value) <
        double_equal_tolerance)

    -- Try to delete an empty range of rows: OK
    REQUIRE(highs:deleteRows(0, -1) == HighsStatus.kOk)

    -- Try to delete more rows than there are: ERROR
    REQUIRE(highs:deleteRows(0, num_row) == HighsStatus.kError)

    status, col1357_num_col, col1357_num_nz = highs:getCols(col1357_col_mask, col1357_cost,
        col1357_lower, col1357_upper,
        col1357_start, col1357_index,
        col1357_value)
    REQUIRE(status == HighsStatus.kOk)

    REQUIRE(highs:deleteCols(col1357_num_ix, col1357_col_set) ==
        HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    local col0123_col_mask = H.vec(1, 1, 1, 1)
    --  HighsInt col0123_col_set[] = {0, 1, 2, 3};
    local col0123_num_ix = 4
    local col0123_num_col
    local col0123_num_nz
    local col0123_cost = H.vecNew(col0123_num_ix, 0)
    local col0123_lower = H.vecNew(col0123_num_ix, 0)
    local col0123_upper = H.vecNew(col0123_num_ix, 0)
    local col0123_start = H.vecNew(col0123_num_ix, 0)
    local col0123_index = H.vecNew(num_col_nz, 0)
    local col0123_value = H.vecNew(num_col_nz, 0)

    status, col0123_num_col, col0123_num_nz = highs:getCols(col0123_col_mask, col0123_cost,
        col0123_lower, col0123_upper,
        col0123_start, col0123_index,
        col0123_value)
    REQUIRE(status == HighsStatus.kOk)
    --  messageReportMatrix("Get col1357 by mask\nRow   ", col1357_num_col,
    --  col1357_num_nz, col1357_start, col1357_index, col1357_value);
    --  messageReportMatrix("Get col0123 by mask\nRow   ", col0123_num_col,
    --  col0123_num_nz, col0123_start, col0123_index, col0123_value);

    REQUIRE(highs:deleteRows(0, num_row - 1) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:deleteCols(col0123_col_mask) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Adding row vectors to model with no columns returns OK
    REQUIRE(highs:addRows(row0135789_num_row, row0135789_lower, row0135789_upper,
        0, nil, nil, nil) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:addRows(row012_num_row, row012_lower, row012_upper, 0,
        row012_start, row012_index,
        row012_value) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:addCols(col1357_num_col, col1357_cost, col1357_lower,
        col1357_upper, col1357_num_nz, col1357_start,
        col1357_index, col1357_value) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kOptimal)

    REQUIRE(highs:addCols(col0123_num_col, col0123_cost, col0123_lower,
        col0123_upper, col0123_num_nz, col0123_start,
        col0123_index, col0123_value) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kOptimal)

    optimal_objective_value = select(2, highs:getInfoValue("objective_function_value"))
    REQUIRE(optimal_objective_value - avgas_optimal_objective_value < 1e-10)

    -- Fix columns 1, 3, 5, 7 to check resetting of their nonbasic status
    col1357_lower[0] = 0
    col1357_lower[1] = 0
    col1357_lower[2] = 0
    col1357_lower[3] = 0
    col1357_upper[0] = 0
    col1357_upper[1] = 0
    col1357_upper[2] = 0
    col1357_upper[3] = 0

    REQUIRE(highs:changeColsBounds(col1357_num_ix, col1357_col_set, col1357_lower,
        col1357_upper) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Now restore the upper bounds to check resetting of their nonbasic status
    col1357_upper[0] = 1
    col1357_upper[1] = 1
    col1357_upper[2] = 1
    col1357_upper[3] = 1

    REQUIRE(highs:changeColsBounds(col1357_num_ix, col1357_col_set, col1357_lower,
        col1357_upper) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    optimal_objective_value = select(2, highs:getInfoValue("objective_function_value"))
    REQUIRE(optimal_objective_value - avgas_optimal_objective_value < 1e-10)

    local local_lp = highs:getLp()
    row0135789_lower[0] = local_lp.row_lower_[0]
    row0135789_lower[1] = local_lp.row_lower_[1]
    row0135789_lower[2] = local_lp.row_lower_[3]
    row0135789_lower[3] = local_lp.row_lower_[5]
    row0135789_lower[4] = local_lp.row_lower_[7]
    row0135789_lower[5] = local_lp.row_lower_[8]
    row0135789_lower[6] = local_lp.row_lower_[9]
    row0135789_upper[0] = local_lp.row_lower_[0]
    row0135789_upper[1] = local_lp.row_lower_[1]
    row0135789_upper[2] = local_lp.row_lower_[3]
    row0135789_upper[3] = local_lp.row_lower_[5]
    row0135789_upper[4] = local_lp.row_lower_[7]
    row0135789_upper[5] = local_lp.row_lower_[8]
    row0135789_upper[6] = local_lp.row_lower_[9]

    REQUIRE(highs:changeRowsBounds(row0135789_num_ix, row0135789_row_set,
        row0135789_lower,
        row0135789_upper) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    row0135789_upper[0] = local_lp.row_upper_[0]
    row0135789_upper[1] = local_lp.row_upper_[1]
    row0135789_upper[2] = local_lp.row_upper_[3]
    row0135789_upper[3] = local_lp.row_upper_[5]
    row0135789_upper[4] = local_lp.row_upper_[7]
    row0135789_upper[5] = local_lp.row_upper_[8]
    row0135789_upper[6] = local_lp.row_upper_[9]

    REQUIRE(highs:changeRowsBounds(row0135789_num_ix, row0135789_row_set,
        row0135789_lower,
        row0135789_upper) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:deleteRows(0, num_row - 1) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:deleteCols(0, num_col - 1) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Adding column vectors to model with no rows returns OK
    REQUIRE(highs:addCols(num_col, colCost, colLower,
        colUpper, 0, nil, nil,
        nil) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Adding row vectors and matrix to model with columns returns OK
    REQUIRE(highs:addRows(num_row, rowLower, rowUpper, num_row_nz,
        ARstart, ARindex,
        ARvalue) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    col1357_cost[0] = 2.01
    col1357_cost[1] = 2.31
    col1357_cost[2] = 2.51
    col1357_cost[3] = 2.71
    col1357_lower[0] = 0.01
    col1357_lower[1] = 0.31
    col1357_lower[2] = 0.51
    col1357_lower[3] = 0.71
    col1357_upper[0] = 1.01
    col1357_upper[1] = 1.31
    col1357_upper[2] = 1.51
    col1357_upper[3] = 1.71

    row0135789_lower[0] = -0.01
    row0135789_lower[1] = -0.11
    row0135789_lower[2] = -0.31
    row0135789_lower[3] = -0.51
    row0135789_lower[4] = -0.71
    row0135789_lower[5] = -0.81
    row0135789_lower[6] = -0.91
    row0135789_upper[0] = 3.01
    row0135789_upper[1] = 3.11
    row0135789_upper[2] = 3.31
    row0135789_upper[3] = 3.51
    row0135789_upper[4] = 3.71
    row0135789_upper[5] = 3.81
    row0135789_upper[6] = 3.91

    -- Attempting to set a cost to infinity may return error
    return_status = highs:changeColCost(7, kHighsInf)
    REQUIRE(return_status == HighsStatus.kOk)

    -- Attempting to set a cost to a finite value returns OK
    REQUIRE(highs:changeColCost(7, 77) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:changeColsCost(col1357_num_ix, col1357_col_set, col1357_cost) ==
        HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Attempting to set row bounds with infinite lower bound returns error
    REQUIRE(highs:changeRowBounds(2, kHighsInf, 3.21) == HighsStatus.kError)

    REQUIRE(highs:changeRowBounds(2, -kHighsInf, 3.21) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- Attempting to set col bounds with -infinite upper bound returns error
    REQUIRE(highs:changeColBounds(2, 0.21, -kHighsInf) == HighsStatus.kError)

    REQUIRE(highs:changeColBounds(2, 0.21, kHighsInf) == HighsStatus.kOk)

    REQUIRE(highs:changeRowsBounds(row0135789_num_ix, row0135789_row_set,
        row0135789_lower,
        row0135789_upper) == HighsStatus.kOk)

    REQUIRE(highs:changeColsBounds(col1357_num_ix, col1357_col_set, col1357_lower,
        col1357_upper) == HighsStatus.kOk)

    -- Return the LP to its original state with a mask
    REQUIRE(highs:changeColsCost(col1357_col_mask, colCost) ==
        HighsStatus.kOk)

    REQUIRE(highs:changeColBounds(2, colLower[2], colUpper[2]) ==
        HighsStatus.kOk)

    REQUIRE(highs:changeColsBounds(col1357_col_mask, colLower,
        colUpper) == HighsStatus.kOk)

    REQUIRE(highs:changeRowsBounds(row0135789_row_mask, rowLower,
        rowUpper) == HighsStatus.kOk)

    REQUIRE(highs:changeRowBounds(2, rowLower[2], rowUpper[2]) ==
        HighsStatus.kOk)

    avgas_highs:setMatrixFormat(MatrixFormat.kColwise)
    REQUIRE(
        areLpEqual(avgas_highs:getLp(), highs:getLp(), options.infinite_bound))

    local before_num_col
    local after_num_col
    local rm_col
    local before_num_row
    local after_num_row
    local rm_row

    before_num_col = highs:getNumCol()
    rm_col = 0
    REQUIRE(highs:deleteCols(rm_col, rm_col) == HighsStatus.kOk)
    after_num_col = highs:getNumCol()
    REQUIRE(after_num_col == before_num_col - 1)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    before_num_row = highs:getNumRow()
    rm_row = 0
    REQUIRE(highs:deleteRows(rm_row, rm_row) == HighsStatus.kOk)
    after_num_row = highs:getNumRow()
    REQUIRE(after_num_row == before_num_row - 1)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    before_num_col = highs:getNumCol()
    rm_col = before_num_col - 1
    REQUIRE(highs:deleteCols(rm_col, rm_col) == HighsStatus.kOk)
    after_num_col = highs:getNumCol()
    REQUIRE(after_num_col == before_num_col - 1)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    before_num_row = highs:getNumRow()
    rm_row = before_num_row - 1
    REQUIRE(highs:deleteRows(rm_row, rm_row) == HighsStatus.kOk)
    after_num_row = highs:getNumRow()
    REQUIRE(after_num_row == before_num_row - 1)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:scaleCol(-1, 2.0) == HighsStatus.kError)

    REQUIRE(highs:scaleCol(highs:getNumCol(), 2.0) == HighsStatus.kError)

    REQUIRE(highs:scaleCol(0, 0) == HighsStatus.kError)

    REQUIRE(highs:scaleCol(highs:getNumCol() - 1, 2.0) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:scaleCol(0, -2.0) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:scaleRow(-1, 2.0) == HighsStatus.kError)

    REQUIRE(highs:scaleRow(highs:getNumRow(), 2.0) == HighsStatus.kError)

    REQUIRE(highs:scaleRow(0, 0) == HighsStatus.kError)

    REQUIRE(highs:scaleRow(0, 2.0) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    REQUIRE(highs:scaleRow(highs:getNumRow() - 1, -2.0) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    -- free(...) of the malloc'ed arrays: nothing to do

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-getcols", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:addCol(-1.0, 0.0, 1.0, 0, nil, nil)
    highs:addCol(-1.0, 0.0, 1.0, 0, nil, nil)
    local aindex = H.vec(0, 1)
    local avalue = H.vec(1.0, -1.0)
    highs:addRow(0.0, 0.0, 2, aindex, avalue)
    local num_cols
    local num_nz
    local matrix_start = H.vec(-1, -1)
    local _
    _, num_cols, num_nz = highs:getCols(0, 1, nil, nil, nil, matrix_start, nil,
        nil)
    REQUIRE(num_cols == 2)
    REQUIRE(num_nz == 2)
    REQUIRE(matrix_start[0] == 0)
    REQUIRE(matrix_start[1] == 1)
    local matrix_indices = H.vec(-1, -1)
    local matrix_values = H.vec(0.0, 0.0)
    _, num_cols, num_nz = highs:getCols(0, 1, nil, nil, nil, matrix_start,
        matrix_indices, matrix_values)
    REQUIRE(matrix_indices[0] == 0)
    REQUIRE(matrix_indices[1] == 0)
    REQUIRE(matrix_values[0] == 1.0)
    REQUIRE(matrix_values[1] == -1.0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-getrows", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:addCol(-1.0, 0.0, 1.0, 0, nil, nil)
    highs:addCol(-1.0, 0.0, 1.0, 0, nil, nil)
    -- The original passes pointers to two scalars (&aindex, &avalue) as arrays
    -- of one entry: they are vectors of one entry here
    local aindex = H.vec(0)
    local avalue = H.vec(1.0)
    highs:addRow(0.0, 0.0, 1, aindex, avalue)
    aindex[0] = 1
    avalue[0] = -2.0
    highs:addRow(0.0, 0.0, 1, aindex, avalue)
    local num_rows
    local num_nz
    local matrix_start = H.vec(-1, -1)
    local _
    _, num_rows, num_nz = highs:getRows(0, 1, nil, nil, matrix_start, nil, nil)
    REQUIRE(num_rows == 2)
    REQUIRE(num_nz == 2)
    REQUIRE(matrix_start[0] == 0)
    REQUIRE(matrix_start[1] == 1)
    local matrix_indices = H.vec(-1, -1)
    local matrix_values = H.vec(0.0, 0.0)
    _, num_rows, num_nz = highs:getRows(0, 1, nil, nil, matrix_start,
        matrix_indices, matrix_values)
    REQUIRE(matrix_indices[0] == 0)
    REQUIRE(matrix_indices[1] == 1)
    REQUIRE(matrix_values[0] == 1.0)
    REQUIRE(matrix_values[1] == -2.0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-interval-changes", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local options = highs:getOptions()
    local info = highs:getInfo()

    if dev_run then
        highs:setOptionValue("log_to_console", true)
        highs:setOptionValue("log_dev_level", H.kHighsLogDevLevelVerbose)
    end

    local model_file =
        "tests/instances/avgas.mps"
    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)

    local lp = highs:getLp()

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    local avgas_optimal_objective_function_value = info.objective_function_value

    REQUIRE(info.objective_function_value ==
        avgas_optimal_objective_function_value)
    --  messageReportLp("LP-interval-changes", lp);

    -- Receives the status of a call that the original tests inside a
    -- REQUIRE while it also writes to output parameters
    local status

    -- Change an interval of column costs
    local from_col = 2
    local to_col = 5
    local set_num_col = to_col - from_col + 1
    local get_num_col
    local get_num_nz
    local og_col2345_cost = H.vec()
    local set_col2345_cost = H.vec()
    local get_col2345_cost = H.vec()
    H.vecResize(og_col2345_cost, lp.num_col_)
    H.vecResize(set_col2345_cost, set_num_col)
    H.vecResize(get_col2345_cost, lp.num_col_)
    set_col2345_cost[0] = 2.0
    set_col2345_cost[1] = 3.0
    set_col2345_cost[2] = 4.0
    set_col2345_cost[3] = 5.0
    status, get_num_col, get_num_nz = highs:getCols(from_col, to_col, og_col2345_cost,
        nil, nil, nil, nil,
        nil)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:changeColsCost(from_col, to_col, set_col2345_cost) ==
        HighsStatus.kOk)
    status, get_num_col, get_num_nz = highs:getCols(from_col, to_col, get_col2345_cost,
        nil, nil, nil, nil,
        nil)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(get_num_col == set_num_col)
    for usr_col = 0, get_num_col - 1 do
        REQUIRE(get_col2345_cost[usr_col] == set_col2345_cost[usr_col])
    end
    REQUIRE(highs:changeColsCost(from_col, to_col, og_col2345_cost) ==
        HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    local optimal_objective_function_value
    optimal_objective_function_value = select(2, highs:getInfoValue("objective_function_value"))
    REQUIRE(optimal_objective_function_value ==
        avgas_optimal_objective_function_value)

    from_col = 0
    to_col = 4
    set_num_col = to_col - from_col + 1
    local og_col01234_lower = H.vec()
    local og_col01234_upper = H.vec()
    local set_col01234_lower = H.vec()
    local get_col01234_lower = H.vec()
    H.vecResize(og_col01234_lower, lp.num_col_)
    H.vecResize(og_col01234_upper, lp.num_col_)
    H.vecResize(set_col01234_lower, set_num_col)
    H.vecResize(get_col01234_lower, lp.num_col_)
    set_col01234_lower[0] = 0.0
    set_col01234_lower[1] = 1.0
    set_col01234_lower[2] = 2.0
    set_col01234_lower[3] = 3.0
    set_col01234_lower[4] = 4.0
    status, get_num_col, get_num_nz = highs:getCols(from_col, to_col, nil,
        og_col01234_lower, og_col01234_upper,
        nil, nil, nil)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:changeColsBounds(from_col, to_col, set_col01234_lower,
        og_col01234_upper) == HighsStatus.kOk)
    status, get_num_col, get_num_nz = highs:getCols(from_col, to_col, nil,
        get_col01234_lower, og_col01234_upper,
        nil, nil, nil)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(get_num_col == set_num_col)
    for usr_col = 0, get_num_col - 1 do
        REQUIRE(get_col01234_lower[usr_col] == set_col01234_lower[usr_col])
    end
    REQUIRE(highs:changeColsBounds(from_col, to_col, og_col01234_lower,
        og_col01234_upper) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    optimal_objective_function_value = select(2, highs:getInfoValue("objective_function_value"))
    REQUIRE(optimal_objective_function_value ==
        avgas_optimal_objective_function_value)

    local from_row = 5
    local to_row = 9
    local set_num_row = to_row - from_row + 1
    local get_num_row
    local og_row56789_lower = H.vec()
    local og_row56789_upper = H.vec()
    local set_row56789_lower = H.vec()
    local get_row56789_lower = H.vec()
    H.vecResize(og_row56789_lower, lp.num_row_)
    H.vecResize(og_row56789_upper, lp.num_row_)
    H.vecResize(set_row56789_lower, set_num_row)
    H.vecResize(get_row56789_lower, lp.num_row_)
    set_row56789_lower[0] = 5.0
    set_row56789_lower[1] = 6.0
    set_row56789_lower[2] = 7.0
    set_row56789_lower[3] = 8.0
    set_row56789_lower[4] = 9.0
    status, get_num_row, get_num_nz = highs:getRows(from_row, to_row, og_row56789_lower,
        og_row56789_upper, nil, nil,
        nil)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:changeRowsBounds(from_row, to_row, set_row56789_lower,
        og_row56789_upper) == HighsStatus.kOk)
    status, get_num_row, get_num_nz = highs:getRows(from_row, to_row,
        get_row56789_lower, og_row56789_upper,
        nil, nil, nil)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(get_num_row == set_num_row)
    for usr_row = 0, get_num_row - 1 do
        REQUIRE(get_row56789_lower[usr_row] == set_row56789_lower[usr_row])
    end
    REQUIRE(highs:changeRowsBounds(from_row, to_row, og_row56789_lower,
        og_row56789_upper) == HighsStatus.kOk)

    callRun(highs, options.log_options, "highs.run()", HighsStatus.kOk)

    optimal_objective_function_value = select(2, highs:getInfoValue("objective_function_value"))
    REQUIRE(optimal_objective_function_value ==
        avgas_optimal_objective_function_value)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-delete", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Rather better testing of deleteCols() and deleteRows()
    local highs = Highs.new()
    local options = H.HighsOptions.new()
    local log_options = options.log_options

    if not dev_run then
        highs:setOptionValue("output_flag", false)
        options.output_flag = false
    end

    local model_file =
        "tests/instances/adlittle.mps"
    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)

    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)

    local lp = highs:getLp()

    callRun(highs, log_options, "highs.run()", HighsStatus.kOk)

    local adlittle_objective_function_value
    adlittle_objective_function_value = select(2, highs:getInfoValue("objective_function_value"))

    local random = H.HighsRandom.new(0)
    local objective_function_value
    local num_nz = lp.a_matrix_:numNz()
    local mask = H.vec()
    local mask_check = H.vec()
    local get_num_nz
    local get_start = H.vec()
    local get_index = H.vec()
    local get_cost = H.vec()
    local get_lower = H.vec()
    local get_upper = H.vec()
    local get_value = H.vec()
    -- Receives the status of a call that the original tests inside a
    -- REQUIRE while it also writes to output parameters
    local status

    -- Test deleteCols
    local num_col = lp.num_col_
    local rm_num_col = math.floor(num_col / 5)
    assert(rm_num_col >= 10)
    H.vecAssign(mask, num_col, 0)
    H.vecAssign(mask_check, num_col, 0)
    local num_col_k = 0
    -- for (;;) with `continue` where the column is already in the mask
    while true do
        local iCol = random:integer(num_col)
        if mask[iCol] == 0 then
            mask[iCol] = 1
            num_col_k = num_col_k + 1
            if num_col_k >= rm_num_col then break end
        end
    end
    local new_col_index = 0
    for iCol = 0, num_col - 1 do
        if mask[iCol] == 0 then
            mask_check[iCol] = new_col_index
            new_col_index = new_col_index + 1
        else
            mask_check[iCol] = -1
        end
    end
    local get_num_col
    H.vecResize(get_cost, rm_num_col)
    H.vecResize(get_lower, rm_num_col)
    H.vecResize(get_upper, rm_num_col)
    H.vecResize(get_start, rm_num_col)
    H.vecResize(get_index, num_nz)
    H.vecResize(get_value, num_nz)

    -- Get the set of cols to be removed - so that they can be reintroduced
    status, get_num_col, get_num_nz = highs:getCols(mask, get_cost,
        get_lower, get_upper,
        get_start, get_index,
        get_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(get_num_col == rm_num_col)
    H.vecResize(get_index, get_num_nz)
    H.vecResize(get_value, get_num_nz)

    -- Remove the set of cols
    REQUIRE(highs:deleteCols(mask) == HighsStatus.kOk)
    REQUIRE(H.vecEqual(mask, mask_check))
    REQUIRE(lp.num_col_ == num_col - rm_num_col)

    -- Replace the set of cols
    REQUIRE(highs:addCols(get_num_col, get_cost, get_lower,
        get_upper, get_num_nz, get_start,
        get_index,
        get_value) == HighsStatus.kOk)
    REQUIRE(lp.num_col_ == num_col)

    callRun(highs, log_options, "highs.run()", HighsStatus.kOk)

    objective_function_value = select(2, highs:getInfoValue("objective_function_value"))

    REQUIRE(
        math.abs(objective_function_value - adlittle_objective_function_value) <
        double_equal_tolerance)

    -- Test deleteRows
    local num_row = lp.num_row_
    local rm_num_row = math.floor(num_row / 5)
    assert(rm_num_row >= 10)
    H.vecAssign(mask, num_row, 0)
    H.vecAssign(mask_check, num_row, 0)
    local num_row_k = 0
    -- for (;;) with `continue` where the row is already in the mask
    while true do
        local iRow = random:integer(num_row)
        if mask[iRow] == 0 then
            mask[iRow] = 1
            num_row_k = num_row_k + 1
            if num_row_k >= rm_num_row then break end
        end
    end
    local new_row_index = 0
    for iRow = 0, num_row - 1 do
        if mask[iRow] == 0 then
            mask_check[iRow] = new_row_index
            new_row_index = new_row_index + 1
        else
            mask_check[iRow] = -1
        end
    end
    local get_num_row
    H.vecResize(get_lower, rm_num_row)
    H.vecResize(get_upper, rm_num_row)
    H.vecResize(get_start, rm_num_row)
    H.vecResize(get_index, num_nz)
    H.vecResize(get_value, num_nz)

    -- Get the set of rows to be removed - so that they can be reintroduced
    status, get_num_row, get_num_nz = highs:getRows(mask, get_lower,
        get_upper, get_start,
        get_index,
        get_value)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(get_num_row == rm_num_row)
    H.vecResize(get_index, get_num_nz)
    H.vecResize(get_value, get_num_nz)

    -- Remove the set of rows
    REQUIRE(highs:deleteRows(mask) == HighsStatus.kOk)
    REQUIRE(H.vecEqual(mask, mask_check))
    REQUIRE(lp.num_row_ == num_row - rm_num_row)

    -- Replace the set of rows
    REQUIRE(highs:addRows(get_num_row, get_lower, get_upper,
        get_num_nz, get_start, get_index,
        get_value) == HighsStatus.kOk)
    REQUIRE(lp.num_row_ == num_row)

    callRun(highs, log_options, "highs.run()", HighsStatus.kOk)

    objective_function_value = select(2, highs:getInfoValue("objective_function_value"))

    REQUIRE(
        math.abs(objective_function_value - adlittle_objective_function_value) <
        double_equal_tolerance)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-free-row", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-1, -2)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(1, 1)
    lp.row_lower_ = H.vec(-inf)
    lp.row_upper_ = H.vec(1)
    lp.a_matrix_.start_ = H.vec(0, 2)
    lp.a_matrix_.index_ = H.vec(0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve", H.kHighsOffString)

    highs:passModel(lp)
    highs:run()
    REQUIRE(highs:getInfo().objective_function_value == -2)
    -- Row is nonbasic at its lower bound with negative dual
    REQUIRE(highs:getBasis().row_status[0] == HighsBasisStatus.kUpper)
    REQUIRE(highs:getSolution().row_dual[0] < -.5)
    -- Make row free and re-solve from current basis. Analogous
    -- situation exposed error in HEkk::initialiseBound when solving
    -- bell5 with SCIP
    highs:changeRowBounds(0, -inf, inf)
    highs:run()
    REQUIRE(highs:getInfo().objective_function_value == -3)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-delete-ip-var", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local num_var = 5
    local lower = H.vec(1, 2, 3, 4, 5)
    local upper = H.vec(1, 2, 3, 4, 5)
    highs:addVars(num_var, lower, upper)
    local og_ip_var = 3
    local og_ip_var_set = H.vec(og_ip_var)
    local og_ip_var_integrality = H.vec(
        HighsVarType.kInteger)
    local delete_var = 2
    local delete_var_set = H.vec(delete_var)
    local later_ip_var = 2
    highs:changeColsIntegrality(1, og_ip_var_set,
        og_ip_var_integrality)

    for iCol = 0, num_var - 1 do
        if iCol == og_ip_var then
            REQUIRE(highs:getLp().integrality_[iCol] == HighsVarType.kInteger)
        else
            REQUIRE(highs:getLp().integrality_[iCol] == HighsVarType.kContinuous)
        end
    end
    highs:deleteVars(1, delete_var_set)
    -- Now that #1386 is fixed, the integrality should be correct
    num_var = num_var - 1
    for iCol = 0, num_var - 1 do
        if iCol == later_ip_var then
            REQUIRE(highs:getLp().integrality_[iCol] == HighsVarType.kInteger)
        else
            REQUIRE(highs:getLp().integrality_[iCol] == HighsVarType.kContinuous)
        end
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("mod-duplicate-indices", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local filename =
        "tests/instances/avgas.mps"
    highs:readModel(filename)
    local lower = H.vec(0, 0, 0, 0)
    local set0 = H.vec(5, 2, 7, 3)
    local lower0 = H.vec(1, 1, 1, 1)
    local upper0 = H.vec(1, 1, 1, 1)
    local set1 = H.vec(5, 2, 7, 3, 2)
    local lower1 = H.vec(0, 0, 0, 0, 0)
    local upper1 = H.vec(1, 1, 1, 1, 1)
    REQUIRE(highs:changeColsBounds(set0.n, set0,
        lower0,
        upper0) == HighsStatus.kOk)
    highs:run()
    local objective1 = highs:getInfo().objective_function_value
    -- Reverting the change with duplicate index should fail
    REQUIRE(highs:changeColsBounds(set1.n, set1,
        lower1,
        upper1) == HighsStatus.kError)
    -- Reverting the change without duplicate index should be OK
    REQUIRE(highs:changeColsBounds(set0.n, set0,
        lower,
        upper0) == HighsStatus.kOk)
    highs:run()
    local objective0 = highs:getInfo().objective_function_value
    REQUIRE(objective0 < objective1)
    REQUIRE(objective0 == -7.75)

    Highs.resetThreadScheduler(true)
end)

local function equalSparseVectors(dim, num_nz0, index0, value0, num_nz1, index1, value1)
    if num_nz0 ~= num_nz1 then
        return false
    end
    local full_vector = H.vec()
    H.vecAssign(full_vector, dim, 0)
    for iEl = 0, num_nz0 - 1 do
        full_vector[index0[iEl]] = value0[iEl]
    end
    for iEl = 0, num_nz1 - 1 do
        local iRow = index1[iEl]
        if full_vector[iRow] ~= value1[iEl] then
            return false
        end

        full_vector[iRow] = 0
    end
    for iRow = 0, dim - 1 do
        if full_vector[iRow] ~= 0 then
            return false
        end
    end
    return true
end

TEST_CASE("resize-integrality", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local special_lps = SpecialLps.new()
    local lp = H.HighsLp.new()
    local require_model_status
    local optimal_objective
    require_model_status, optimal_objective = special_lps:distillationLp(lp)
    local original_num_col = lp.num_col_
    for k = 0, 3 do
        -- k = 0: Add continuous column to LP, so final integrality.size() should be
        -- 0
        --
        -- k = 1: Add continuous column to IP, so final integrality.size() should be
        -- full
        --
        -- k = 2: Add integer column to LP, so final integrality.size() should be
        -- full
        --
        -- k = 3: Add integer column to IP, so final integrality.size() should be
        -- full
        if k == 1 or k == 3 then
            H.vecAssign(lp.integrality_, original_num_col, HighsVarType.kInteger)
        else
            H.vecClear(lp.integrality_)
        end
        REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
        REQUIRE(highs:getNumCol() == original_num_col)
        -- The original passes pointers to three scalars (&cost, &lower, &upper)
        -- as arrays of one entry: they are vectors of one entry here
        local cost = H.vec(0.0)
        local lower = H.vec(0.0)
        local upper = H.vec(1.0)
        highs:addCols(1, cost, lower, upper, 0, nil, nil, nil)
        -- A reference to the vector in the original: the same table here
        local integrality = highs:getLp().integrality_
        if k == 0 or k == 2 then
            -- Model is LP
            REQUIRE(integrality.n == 0)
        else
            -- Model is MIP
            REQUIRE(integrality.n == original_num_col + 1)
        end
        if k >= 2 then
            REQUIRE(highs:changeColIntegrality(2, HighsVarType.kInteger) ==
                HighsStatus.kOk)
        end
        if k == 0 then
            -- Model is LP
            REQUIRE(integrality.n == 0)
        else
            -- Model is MIP
            REQUIRE(integrality.n == original_num_col + 1)
        end
    end
end)

TEST_CASE("modify-empty-model", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:changeColIntegrality(0, HighsVarType.kInteger) ==
        HighsStatus.kError)
    REQUIRE(highs:changeColCost(0, 1) == HighsStatus.kError)
    REQUIRE(highs:changeColBounds(0, 1, 1) == HighsStatus.kError)
    REQUIRE(highs:changeRowBounds(0, 1, 1) == HighsStatus.kError)
end)

TEST_CASE("zero-matrix-entries", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(0, 0)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(1, 1)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(5, 8)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 0, 0, 1)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
end)

-- `&v[k]` (a pointer into a vector, used below as an array) has no Lua form:
-- this builds the sub-vector of the `count` entries of `v` from entry `from`.
local function subVector(v, from, count)
    local sub = H.vec()
    for iEl = 0, count - 1 do H.vecPush(sub, v[from + iEl]) end
    return sub
end

local function testAvgasGetRow(h)
    local avgas = Avgas.new()
    local lower
    local upper
    local index = H.vec()
    local value = H.vec()
    local get_num
    local lp_nnz
    local lp_cost = H.vecNew(1, 0)
    local lp_lower = H.vecNew(1, 0)
    local lp_upper = H.vecNew(1, 0)
    local lp_start = H.vecNew(1, 0)
    local lp_index = H.vecNew(avgas_num_col, 0)
    local lp_value = H.vecNew(avgas_num_col, 0)
    local set = H.vecNew(1, 0)
    local mask = H.vecNew(avgas_num_row, 0)
    local _
    for row = 0, avgas_num_row - 1 do
        lower, upper = avgas:getRow(row, index, value)
        local avgas_nnz = index.n
        _, get_num, lp_nnz = h:getRows(row, row, lp_lower, lp_upper,
            lp_start, lp_index, lp_value)
        REQUIRE(lp_lower[0] == lower)
        REQUIRE(lp_upper[0] == upper)
        REQUIRE(equalSparseVectors(avgas_num_col, avgas_nnz, index,
            value, lp_nnz, lp_index,
            lp_value))
    end
    local from_row = 2
    local to_row = 5
    local num_row = to_row - from_row + 1
    H.vecResize(lp_lower, num_row)
    H.vecResize(lp_upper, num_row)
    H.vecResize(lp_start, num_row)
    H.vecResize(lp_index, num_row * avgas_num_col)
    H.vecResize(lp_value, num_row * avgas_num_col)
    _, get_num, lp_nnz = h:getRows(from_row, to_row, lp_lower, lp_upper,
        lp_start, lp_index, lp_value)
    REQUIRE(get_num == num_row)
    for row = 0, num_row - 1 do
        local avgas_row = from_row + row
        lower, upper = avgas:getRow(avgas_row, index, value)
        local avgas_nnz = index.n
        REQUIRE(lp_lower[row] == lower)
        REQUIRE(lp_upper[row] == upper)
        local from_el = lp_start[row]
        local lp_col_nnz
        if row < num_row - 1 then
            lp_col_nnz = lp_start[row + 1] - from_el
        else
            lp_col_nnz = lp_nnz - from_el
        end
        -- &lp_index[from_el], &lp_value[from_el]: the sub-vectors are built
        REQUIRE(equalSparseVectors(avgas_num_col, avgas_nnz, index,
            value, lp_col_nnz, subVector(lp_index, from_el, lp_col_nnz),
            subVector(lp_value, from_el, lp_col_nnz)))
    end
    set = H.vec(1, 2, 3, 6, 7)
    num_row = set.n
    H.vecResize(lp_lower, num_row)
    H.vecResize(lp_upper, num_row)
    H.vecResize(lp_start, num_row)
    H.vecResize(lp_index, num_row * avgas_num_col)
    H.vecResize(lp_value, num_row * avgas_num_col)
    _, get_num, lp_nnz = h:getRows(num_row, set, lp_lower, lp_upper,
        lp_start, lp_index, lp_value)
    REQUIRE(get_num == num_row)
    for row = 0, num_row - 1 do
        local avgas_row = set[row]
        lower, upper = avgas:getRow(avgas_row, index, value)
        local avgas_nnz = index.n
        REQUIRE(lp_lower[row] == lower)
        REQUIRE(lp_upper[row] == upper)
        local from_el = lp_start[row]
        local lp_col_nnz
        if row < num_row - 1 then
            lp_col_nnz = lp_start[row + 1] - from_el
        else
            lp_col_nnz = lp_nnz - from_el
        end
        -- &lp_index[from_el], &lp_value[from_el]: the sub-vectors are built
        REQUIRE(equalSparseVectors(avgas_num_col, avgas_nnz, index,
            value, lp_col_nnz, subVector(lp_index, from_el, lp_col_nnz),
            subVector(lp_value, from_el, lp_col_nnz)))
    end
    mask[0] = 1
    mask[1] = 1
    mask[4] = 1
    mask[6] = 1
    mask[7] = 1
    num_row = 5
    H.vecResize(lp_lower, num_row)
    H.vecResize(lp_upper, num_row)
    H.vecResize(lp_start, num_row)
    H.vecResize(lp_index, num_row * avgas_num_col)
    H.vecResize(lp_value, num_row * avgas_num_col)
    _, get_num, lp_nnz = h:getRows(mask, lp_lower, lp_upper,
        lp_start, lp_index, lp_value)
    REQUIRE(get_num == num_row)
    local row = 0
    for iRow = 0, avgas_num_row - 1 do
        -- if (!mask[iRow]) continue;
        if mask[iRow] ~= 0 then
            local avgas_row = iRow
            lower, upper = avgas:getRow(avgas_row, index, value)
            local avgas_nnz = index.n
            REQUIRE(lp_lower[row] == lower)
            REQUIRE(lp_upper[row] == upper)
            local from_el = lp_start[row]
            local lp_col_nnz
            if row < num_row - 1 then
                lp_col_nnz = lp_start[row + 1] - from_el
            else
                lp_col_nnz = lp_nnz - from_el
            end
            -- &lp_index[from_el], &lp_value[from_el]: the sub-vectors are built
            REQUIRE(equalSparseVectors(avgas_num_col, avgas_nnz, index,
                value, lp_col_nnz, subVector(lp_index, from_el, lp_col_nnz),
                subVector(lp_value, from_el, lp_col_nnz)))
            row = row + 1
        end
    end
end

local function testAvgasGetCol(h)
    local avgas = Avgas.new()
    local cost
    local lower
    local upper
    local index = H.vec()
    local value = H.vec()
    local get_num
    local lp_nnz
    local lp_cost = H.vecNew(1, 0)
    local lp_lower = H.vecNew(1, 0)
    local lp_upper = H.vecNew(1, 0)
    local lp_start = H.vecNew(1, 0)
    local lp_index = H.vecNew(avgas_num_row, 0)
    local lp_value = H.vecNew(avgas_num_row, 0)
    local set = H.vecNew(1, 0)
    local mask = H.vecNew(avgas_num_col, 0)
    H.vecAssign(mask, avgas_num_col, 0)
    local _
    for col = 0, avgas_num_col - 1 do
        cost, lower, upper = avgas:getCol(col, index, value)
        local avgas_nnz = index.n
        _, get_num, lp_nnz = h:getCols(col, col, lp_cost, lp_lower,
            lp_upper, lp_start, lp_index,
            lp_value)
        REQUIRE(lp_cost[0] == cost)
        REQUIRE(lp_lower[0] == lower)
        REQUIRE(lp_upper[0] == upper)
        REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index,
            value, lp_nnz, lp_index,
            lp_value))
        set[0] = col
        _, get_num, lp_nnz = h:getCols(1, set, lp_cost, lp_lower,
            lp_upper, lp_start, lp_index,
            lp_value)
        REQUIRE(lp_cost[0] == cost)
        REQUIRE(lp_lower[0] == lower)
        REQUIRE(lp_upper[0] == upper)
        REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index,
            value, lp_nnz, lp_index,
            lp_value))
        mask[col] = 1
        _, get_num, lp_nnz = h:getCols(mask, lp_cost, lp_lower,
            lp_upper, lp_start, lp_index,
            lp_value)
        REQUIRE(lp_cost[0] == cost)
        REQUIRE(lp_lower[0] == lower)
        REQUIRE(lp_upper[0] == upper)
        REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index,
            value, lp_nnz, lp_index,
            lp_value))
        mask[col] = 0
    end
    local from_col = 2
    local to_col = 5
    local num_col = to_col - from_col + 1
    H.vecResize(lp_cost, num_col)
    H.vecResize(lp_lower, num_col)
    H.vecResize(lp_upper, num_col)
    H.vecResize(lp_start, num_col)
    H.vecResize(lp_index, num_col * avgas_num_row)
    H.vecResize(lp_value, num_col * avgas_num_row)
    _, get_num, lp_nnz = h:getCols(from_col, to_col, lp_cost, lp_lower,
        lp_upper, lp_start, lp_index,
        lp_value)
    REQUIRE(get_num == num_col)
    for col = 0, num_col - 1 do
        local avgas_col = from_col + col
        cost, lower, upper = avgas:getCol(avgas_col, index, value)
        local avgas_nnz = index.n
        REQUIRE(lp_cost[col] == cost)
        REQUIRE(lp_lower[col] == lower)
        REQUIRE(lp_upper[col] == upper)
        local from_el = lp_start[col]
        local lp_row_nnz
        if col < num_col - 1 then
            lp_row_nnz = lp_start[col + 1] - from_el
        else
            lp_row_nnz = lp_nnz - from_el
        end
        -- &lp_index[from_el], &lp_value[from_el]: the sub-vectors are built
        REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index,
            value, lp_row_nnz, subVector(lp_index, from_el, lp_row_nnz),
            subVector(lp_value, from_el, lp_row_nnz)))
    end
    set = H.vec(1, 2, 3, 6, 7)
    num_col = set.n
    H.vecResize(lp_cost, num_col)
    H.vecResize(lp_lower, num_col)
    H.vecResize(lp_upper, num_col)
    H.vecResize(lp_start, num_col)
    H.vecResize(lp_index, num_col * avgas_num_row)
    H.vecResize(lp_value, num_col * avgas_num_row)
    _, get_num, lp_nnz = h:getCols(num_col, set, lp_cost, lp_lower,
        lp_upper, lp_start, lp_index,
        lp_value)
    REQUIRE(get_num == num_col)
    for col = 0, num_col - 1 do
        local avgas_col = set[col]
        cost, lower, upper = avgas:getCol(avgas_col, index, value)
        local avgas_nnz = index.n
        REQUIRE(lp_cost[col] == cost)
        REQUIRE(lp_lower[col] == lower)
        REQUIRE(lp_upper[col] == upper)
        local from_el = lp_start[col]
        local lp_row_nnz
        if col < num_col - 1 then
            lp_row_nnz = lp_start[col + 1] - from_el
        else
            lp_row_nnz = lp_nnz - from_el
        end
        -- &lp_index[from_el], &lp_value[from_el]: the sub-vectors are built
        REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index,
            value, lp_row_nnz, subVector(lp_index, from_el, lp_row_nnz),
            subVector(lp_value, from_el, lp_row_nnz)))
    end
    mask[0] = 1
    mask[1] = 1
    mask[4] = 1
    mask[6] = 1
    mask[7] = 1
    num_col = 5
    H.vecResize(lp_cost, num_col)
    H.vecResize(lp_lower, num_col)
    H.vecResize(lp_upper, num_col)
    H.vecResize(lp_start, num_col)
    H.vecResize(lp_index, num_col * avgas_num_row)
    H.vecResize(lp_value, num_col * avgas_num_row)
    _, get_num, lp_nnz = h:getCols(mask, lp_cost, lp_lower,
        lp_upper, lp_start, lp_index,
        lp_value)
    REQUIRE(get_num == num_col)
    local col = 0
    for iCol = 0, avgas_num_col - 1 do
        -- if (!mask[iCol]) continue;
        if mask[iCol] ~= 0 then
            local avgas_col = iCol
            cost, lower, upper = avgas:getCol(avgas_col, index, value)
            local avgas_nnz = index.n
            REQUIRE(lp_cost[col] == cost)
            REQUIRE(lp_lower[col] == lower)
            REQUIRE(lp_upper[col] == upper)
            local from_el = lp_start[col]
            local lp_row_nnz
            if col < num_col - 1 then
                lp_row_nnz = lp_start[col + 1] - from_el
            else
                lp_row_nnz = lp_nnz - from_el
            end
            -- &lp_index[from_el], &lp_value[from_el]: the sub-vectors are built
            REQUIRE(equalSparseVectors(avgas_num_row, avgas_nnz, index,
                value, lp_row_nnz, subVector(lp_index, from_el, lp_row_nnz),
                subVector(lp_value, from_el, lp_row_nnz)))
            col = col + 1
        end
    end
end

TEST_CASE("row-wise-get-row-avgas", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local avgas = Avgas.new()
    local avgas_num_col = 8
    local avgas_num_row = 10

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local cost
    local lower
    local upper
    local index = H.vec()
    local value = H.vec()

    for col = 0, avgas_num_col - 1 do
        cost, lower, upper = avgas:getCol(col, index, value)
        REQUIRE(h:addCol(cost, lower, upper, 0, nil, nil) ==
            HighsStatus.kOk)
    end
    for row = 0, avgas_num_row - 1 do
        lower, upper = avgas:getRow(row, index, value)
        local avgas_nnz = index.n
        REQUIRE(h:addRow(lower, upper, avgas_nnz, index, value) ==
            HighsStatus.kOk)
    end

    -- Test extraction of rows and columns, with rowwise and colwise
    -- internal storage
    h:ensureRowwise()
    testAvgasGetRow(h)
    testAvgasGetCol(h)

    h:ensureColwise()
    testAvgasGetRow(h)
    testAvgasGetCol(h)
end)

TEST_CASE("hot-start-after-delete", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local lp = h:getLp()
    local info = h:getInfo()
    local basis = h:getBasis()
    local solution = h:getSolution()
    local model = "avgas"
    local model_file =
        "tests/instances/" .. model .. ".mps"
    h:readModel(model_file)
    h:run()
    local ieration_count0 = info.simplex_iteration_count

    local max_dim = math.max(lp.num_col_, lp.num_row_)
    local cost = H.vecNew(1, 0)
    local lower = H.vecNew(1, 0)
    local upper = H.vecNew(1, 0)
    local nnz
    local start = H.vecNew(1, 0)
    local index = H.vecNew(max_dim, 0)
    local value = H.vecNew(max_dim, 0)
    local get_num
    local use_col, use_row
    local _
    for k = 0, 1 do
        if k == 0 then
            use_col = 1 -- Nonbasic
        else
            use_col = 4 -- Basic
        end

        _, get_num, nnz = h:getCols(use_col, use_col, cost, lower,
            upper, start, index, value)

        h:deleteCols(use_col, use_col)
        if dev_run then basis:printScalars() end

        h:addCol(cost[0], lower[0], upper[0], nnz, index, value)

        h:run()
        REQUIRE(info.simplex_iteration_count < ieration_count0)
    end

    for k = 0, 1 do
        if k == 0 then
            use_row = 1 -- Nonbasic
        else
            use_row = 8 -- Basic
        end

        _, get_num, nnz = h:getRows(use_row, use_row, lower, upper,
            start, index, value)

        h:deleteRows(use_row, use_row)
        if dev_run then basis:printScalars() end

        h:addRow(lower[0], upper[0], nnz, index, value)

        h:run()
        REQUIRE(info.simplex_iteration_count < ieration_count0)
    end
    local set = H.vec(1, 3, 4)
    local num_set_en = set.n
    H.vecResize(cost, num_set_en)
    H.vecResize(lower, num_set_en)
    H.vecResize(upper, num_set_en)
    H.vecResize(start, num_set_en)
    H.vecResize(index, num_set_en * max_dim)
    H.vecResize(value, num_set_en * max_dim)

    _, get_num, nnz = h:getCols(num_set_en, set, cost, lower,
        upper, start, index, value)

    h:deleteCols(num_set_en, set)
    if dev_run then basis:printScalars() end

    h:addCols(get_num, cost, lower, upper, nnz, start,
        index, value)

    h:run()
    --  REQUIRE(info.simplex_iteration_count < ieration_count0);

    _, get_num, nnz = h:getRows(num_set_en, set, lower, upper,
        start, index, value)

    h:deleteRows(num_set_en, set)
    if dev_run then basis:printScalars() end

    h:addRows(get_num, lower, upper, nnz, start,
        index, value)

    h:run()
    --  REQUIRE(info.simplex_iteration_count < ieration_count0);
    local mask = H.vec()
    H.vecAssign(mask, max_dim, 0)
    mask[1] = 1
    mask[4] = 1
    mask[5] = 1

    _, get_num, nnz = h:getCols(mask, cost, lower, upper,
        start, index, value)

    h:deleteCols(mask)
    if dev_run then basis:printScalars() end

    h:addCols(get_num, cost, lower, upper, nnz, start,
        index, value)

    h:run()
    --  REQUIRE(info.simplex_iteration_count < ieration_count0);

    H.vecAssign(mask, max_dim, 0)
    mask[1] = 1
    mask[4] = 1
    mask[5] = 1
    mask[8] = 1
    mask[9] = 1
    local num_mask_en = mask.n
    H.vecResize(cost, num_mask_en)
    H.vecResize(lower, num_mask_en)
    H.vecResize(upper, num_mask_en)
    H.vecResize(start, num_mask_en)
    H.vecResize(index, num_mask_en * max_dim)
    H.vecResize(value, num_mask_en * max_dim)

    _, get_num, nnz = h:getRows(mask, lower, upper, start,
        index, value)

    h:deleteRows(mask)
    if dev_run then basis:printScalars() end

    h:addRows(get_num, lower, upper, nnz, start,
        index, value)

    h:run()
    --  REQUIRE(info.simplex_iteration_count < ieration_count0);

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("no-modification-on-error", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local cost = -1
    local col_lb = 0
    local col_ub = 1
    local row0_lb = 0
    local row0_ub = inf
    local col_name = "C"
    local row0_name = "R0"
    local row1_name = "R1"
    local col_integrality = HighsVarType.kInteger
    local lp = H.HighsLp.new()
    lp.num_col_ = 1
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(cost)
    lp.col_lower_ = H.vec(col_lb)
    lp.col_upper_ = H.vec(col_ub)
    lp.row_lower_ = H.vec(row0_lb, 0)
    lp.row_upper_ = H.vec(row0_ub, inf)
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = lp.num_row_
    lp.a_matrix_.start_ = H.vec(0, 2)
    lp.a_matrix_.index_ = H.vec(0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1)
    lp.integrality_ = H.vec(col_integrality)
    lp.col_names_ = H.vec(col_name)
    lp.row_names_ = H.vec(row0_name, row1_name)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)

    local highs_lp = h:getLp()

    -- Not possible to change a cost to an illegal value
    REQUIRE(h:changeColCost(-1, inf) == HighsStatus.kError)
    REQUIRE((lp == highs_lp))
    REQUIRE(h:changeColCost(0, inf) == HighsStatus.kOk)
    REQUIRE(h:changeColCost(0, cost) == HighsStatus.kOk)
    REQUIRE((lp == highs_lp))

    REQUIRE(h:changeColBounds(-1, inf, -inf) == HighsStatus.kError)
    REQUIRE((lp == highs_lp))
    REQUIRE(h:changeColBounds(0, -inf, -inf) == HighsStatus.kError)
    REQUIRE((lp == highs_lp))
    REQUIRE(h:changeColBounds(0, 1, -1) == HighsStatus.kOk)
    REQUIRE(h:changeColBounds(0, col_lb, col_ub) == HighsStatus.kOk)
    REQUIRE((lp == highs_lp))

    REQUIRE(h:changeRowBounds(-1, inf, -inf) == HighsStatus.kError)
    REQUIRE((lp == highs_lp))
    REQUIRE(h:changeRowBounds(0, -inf, -inf) == HighsStatus.kError)
    REQUIRE((lp == highs_lp))
    REQUIRE(h:changeRowBounds(0, 1, -1) == HighsStatus.kOk)
    REQUIRE(h:changeRowBounds(0, row0_lb, row0_ub) == HighsStatus.kOk)
    REQUIRE((lp == highs_lp))

    -- Not possible to change to an illegal integrality
    REQUIRE(h:changeColIntegrality(-1, HighsVarType.kContinuous) ==
        HighsStatus.kError)
    REQUIRE((lp == highs_lp))
    REQUIRE(h:changeColIntegrality(0, HighsVarType.kContinuous) ==
        HighsStatus.kOk)
    REQUIRE(h:changeColIntegrality(0, col_integrality) == HighsStatus.kOk)
    REQUIRE((lp == highs_lp))

    local index = H.vec(0)
    local value = H.vec(1)

    REQUIRE(index.n == value.n)
    local num_new_index = index.n
    -- Try to add a column with illegal row index
    index[0] = highs_lp.num_row_
    REQUIRE(h:addCol(1.0, 0, kHighsInf, num_new_index, index,
        value) == HighsStatus.kError)

    REQUIRE((lp == highs_lp))

    -- Try to add a row with illegal column index
    index[0] = highs_lp.num_col_
    REQUIRE(h:addRow(0, kHighsInf, num_new_index, index, value) ==
        HighsStatus.kError)

    REQUIRE((lp == highs_lp))
end)

TEST_CASE("add-extreme-values", "[highs_test_lp_modification]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local large_value = 1e1 * h:getOptions().large_matrix_value
    local ok_value = 8
    local small_value = 1e-1 * h:getOptions().small_matrix_value
    local index = H.vec(0, 1)
    local one_large_value = H.vec(1, large_value)
    local one_small_value = H.vec(1, small_value)
    local two_ok_value = H.vec(1, ok_value)
    -- Pointers to the data of the vectors in the original: the vectors themselves here
    local p_index = index
    local p_one_large_value = one_large_value
    local p_one_small_value = one_small_value
    local p_two_ok_value = two_ok_value

    local num_col = 0
    local num_row = 0
    local num_nz = 0

    -- A lambda capturing by reference in the original
    local checkDimensions = function()
        REQUIRE(h:getLp().num_col_ == num_col)
        REQUIRE(h:getLp().num_row_ == num_row)
        REQUIRE(h:getLp():numNz() == num_nz)
    end

    REQUIRE(h:addCol(0, 0, 1, 0, nil, nil) == HighsStatus.kOk)
    REQUIRE(h:addCol(0, 0, 1, 0, nil, nil) == HighsStatus.kOk)
    num_col = num_col + 2

    -- Illegal row isn't added
    REQUIRE(h:addRow(0, 1, 2, p_index, p_one_large_value) == HighsStatus.kError)
    checkDimensions()

    -- Legal row with small value adds one nonzero
    REQUIRE(h:addRow(0, 1, 2, p_index, p_one_small_value) ==
        HighsStatus.kWarning)
    num_row = num_row + 1
    num_nz = num_nz + 1
    checkDimensions()

    -- Legal row with illegal bounds isn't added
    REQUIRE(h:addRow(inf, inf, 2, p_index, p_two_ok_value) ==
        HighsStatus.kError)
    checkDimensions()

    -- Legal row with inconsistent bounds is added without warning
    REQUIRE(h:addRow(1, 0, 2, p_index, p_two_ok_value) == HighsStatus.kOk)
    num_row = num_row + 1
    num_nz = num_nz + 2
    checkDimensions()

    -- Legal row with ok value adds two nonzeros
    REQUIRE(h:addRow(0, 1, 2, p_index, p_two_ok_value) == HighsStatus.kOk)
    num_row = num_row + 1
    num_nz = num_nz + 2
    checkDimensions()

    -- Illegal col isn't added
    REQUIRE(h:addCol(0, 0, 1, 2, p_index, p_one_large_value) ==
        HighsStatus.kError)
    checkDimensions()

    -- Legal col with small value adds one nonzero
    REQUIRE(h:addCol(0, 0, 1, 2, p_index, p_one_small_value) ==
        HighsStatus.kWarning)
    num_col = num_col + 1
    num_nz = num_nz + 1
    checkDimensions()

    -- Legal col with illegal bounds isn't added
    REQUIRE(h:addCol(0, inf, inf, 2, p_index, p_two_ok_value) ==
        HighsStatus.kError)
    checkDimensions()

    -- Legal col with inconsistent bounds is added without warning
    REQUIRE(h:addCol(0, 1, 0, 2, p_index, p_two_ok_value) == HighsStatus.kOk)
    num_col = num_col + 1
    num_nz = num_nz + 2
    checkDimensions()

    -- Legal col with ok value adds two nonzeros
    REQUIRE(h:addCol(0, 0, 1, 2, p_index, p_two_ok_value) == HighsStatus.kOk)
    num_col = num_col + 1
    num_nz = num_nz + 2
    checkDimensions()

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(h:getModelStatus() == HighsModelStatus.kInfeasible)

    Highs.resetGlobalScheduler(true)
end)

-- The case "issue-3476" ("[highs_data]") is commented out in the original (a
-- timing loop of addVar and changeColIntegrality calls with growing numbers
-- of columns, printing the times taken; it has no REQUIREs). It stays
-- commented out here:
--[[
TEST_CASE("issue-3476", "[highs_data]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local h = Highs.new()
    --  h.setOptionValue("output_flag", dev_run);
    local num_col = 10
    local prev_tt0 = 1.0
    local prev_tt1 = 1.0
    while true do
        local tt0 = -os.clock()
        for iCol = 0, num_col - 1 do h:addVar() end
        tt0 = tt0 + os.clock()

        local tt1 = -os.clock()
        for iCol = 0, num_col - 1 do
            h:changeColIntegrality(iCol, HighsVarType.kContinuous)
        end
        tt1 = tt1 + os.clock()
        num_col = num_col * 4
        prev_tt0 = tt0
        prev_tt1 = tt1
        if num_col > 20000000 then break end
    end
end)
--]]
