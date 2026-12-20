-- Ported from check/TestLpOrientation.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Avgas = dofile("tests/ported/Avgas.lua")
local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsStatus = H.HighsStatus
local MatrixFormat = H.MatrixFormat

local avgas_num_col = Avgas.avgas_num_col
local avgas_num_row = Avgas.avgas_num_row

local dev_run = false

-- No commas in test case name.
TEST_CASE("LP-orientation", "[lp_orientation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local avgas = Avgas.new()
    local num_row = 0
    local num_row_nz = 0
    local rowLower = H.vec()
    local rowUpper = H.vec()
    local ARstart = H.vec()
    local ARindex = H.vec()
    local ARvalue = H.vec()

    for row = 0, avgas_num_row - 1 do
        num_row, num_row_nz = avgas:addRow(row, num_row, num_row_nz, rowLower, rowUpper, ARstart, ARindex, ARvalue)
    end

    H.vecPush(ARstart, num_row_nz)

    local num_col = 0
    local num_col_nz = 0
    local colCost = H.vec()
    local colLower = H.vec()
    local colUpper = H.vec()
    local Astart = H.vec()
    local Aindex = H.vec()
    local Avalue = H.vec()
    for col = 0, avgas_num_col - 1 do
        num_col, num_col_nz = avgas:addCol(col, num_col, num_col_nz, colCost, colLower, colUpper, Astart, Aindex, Avalue)
    end
    H.vecPush(Astart, num_col_nz)

    assert(num_col_nz == num_row_nz)

    local optimal_objective_function_value = -7.75
    local highs = Highs.new()
    if not dev_run then
        highs:setOptionValue("output_flag", false)
    else
        highs:setOptionValue("log_dev_level", H.kHighsLogDevLevelVerbose)
    end
    local highs_lp = highs:getLp()
    local info = highs:getInfo()

    REQUIRE(highs_lp.a_matrix_.format_ == MatrixFormat.kColwise)

    -- Set up the LP externally
    local lp = HighsLp.new()
    lp.num_col_ = num_col
    lp.num_row_ = num_row
    lp.col_cost_ = H.vecCopy(colCost)
    lp.col_lower_ = H.vecCopy(colLower)
    lp.col_upper_ = H.vecCopy(colUpper)
    lp.row_lower_ = H.vecCopy(rowLower)
    lp.row_upper_ = H.vecCopy(rowUpper)
    lp.a_matrix_.start_ = H.vecCopy(Astart)
    lp.a_matrix_.index_ = H.vecCopy(Aindex)
    lp.a_matrix_.value_ = H.vecCopy(Avalue)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    -- Have to set the matrix dimension so that setFormat can be used
    lp.a_matrix_.num_col_ = num_col
    lp.a_matrix_.num_row_ = num_row
    -- Pass the LP
    highs:passModel(lp)
    highs:run()
    REQUIRE(info.objective_function_value == optimal_objective_function_value)

    -- Make the external LP row-wise then pass and solve it
    lp:ensureRowwise()
    highs:passModel(lp)
    highs:run()
    REQUIRE(info.objective_function_value == optimal_objective_function_value)

    -- Make the external LP col-wise then pass and solve it
    lp:ensureColwise()
    highs:passModel(lp)
    highs:run()
    REQUIRE(info.objective_function_value == optimal_objective_function_value)

    -- Clear the internal LP
    highs:clearModel()
    REQUIRE(highs:addCols(num_col, colCost, colLower, colUpper, 0, nil, nil, nil) == HighsStatus.kOk)
    REQUIRE(highs:addRows(num_row, rowLower, rowUpper, num_row_nz, ARstart, ARindex, ARvalue) == HighsStatus.kOk)
    highs:run()
    REQUIRE(info.objective_function_value == optimal_objective_function_value)

    -- Clear the internal LP
    highs:clearModel()
    highs:addCols(num_col, colCost, colLower, colUpper, 0, nil, nil, nil)
    local one_row_lower
    local one_row_upper
    local one_row_index = H.vec()
    local one_row_value = H.vec()
    local one_row_num_nz
    for row = 0, avgas_num_row - 1 do
        one_row_lower, one_row_upper = avgas:getRow(row, one_row_index, one_row_value)
        one_row_num_nz = one_row_index.n
        REQUIRE(highs:addRow(one_row_lower, one_row_upper, one_row_num_nz, one_row_index, one_row_value) == HighsStatus.kOk)
    end
    highs:run()
    REQUIRE(info.objective_function_value == optimal_objective_function_value)

    --  return_status = highs.writeModel("");

    Highs.resetThreadScheduler(true)
end)
