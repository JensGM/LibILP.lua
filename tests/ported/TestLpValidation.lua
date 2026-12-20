-- Ported from check/TestLpValidation.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Avgas = dofile("tests/ported/Avgas.lua")
local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsModel = H.HighsModel
local HighsHessian = H.HighsHessian
local HighsOptions = H.HighsOptions
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsVarType = H.HighsVarType
local MatrixFormat = H.MatrixFormat
local ObjSense = H.ObjSense

local dev_run = false
local inf = H.kHighsInf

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

-- No commas in test case name.
TEST_CASE("LP-dimension-validation", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Create an LP with lots of illegal values
    local true_num_col = 2
    local true_num_row = 3
    local lp = HighsLp.new()
    lp.num_col_ = -1
    lp.num_row_ = -1
    H.vecResize(lp.col_cost_, 1)
    H.vecResize(lp.col_lower_, 1)
    H.vecResize(lp.col_upper_, 1)
    lp.integrality_ = H.vec(HighsVarType.kInteger)
    lp.a_matrix_.format_ = MatrixFormat.kRowwisePartitioned
    lp.a_matrix_.num_col_ = 1
    lp.a_matrix_.num_row_ = 1
    H.vecResize(lp.a_matrix_.start_, 2)
    lp.a_matrix_.start_[0] = -1
    lp.a_matrix_.start_[1] = 2
    H.vecResize(lp.a_matrix_.index_, 2)
    lp.a_matrix_.index_[0] = -1
    lp.a_matrix_.index_[1] = 0
    H.vecResize(lp.a_matrix_.value_, 2)
    H.vecResize(lp.row_lower_, 1)
    H.vecResize(lp.row_upper_, 1)
    lp.col_names_ = H.vec("C0")
    lp.row_names_ = H.vec("R0")
    -- Set up invalid scale data once scaling can be imported
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end

    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid number of columns
    lp.num_col_ = true_num_col
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid number of rows
    lp.num_row_ = true_num_row
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid col_cost.size()
    H.vecResize(lp.col_cost_, true_num_col)
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid col_lower.size()
    H.vecResize(lp.col_lower_, true_num_col)
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid col_upper.size()
    H.vecResize(lp.col_upper_, true_num_col)
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid col_names.size()
    -- (a vector of strings: the new entries are empty strings)
    H.vecResize(lp.col_names_, true_num_col, "")
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid integrality.size()
    -- (a vector of HighsVarType: the new entries are the enumerator with value 0)
    H.vecResize(lp.integrality_, true_num_col, HighsVarType.kContinuous)
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid a_matrix_.format_
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid a_matrix_.start.size()
    H.vecResize(lp.a_matrix_.start_, true_num_row + 1)
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid row_lower.size()
    H.vecResize(lp.row_lower_, true_num_row)
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid row_upper.size()
    H.vecResize(lp.row_upper_, true_num_row)
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid row_names.size()
    H.vecResize(lp.row_names_, true_num_row, "")
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid a_matrix_.start_[0]
    lp.a_matrix_.start_[0] = 0
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid a_matrix_.start_[2] and a_matrix_.start_[3]
    lp.a_matrix_.start_[2] = 2
    lp.a_matrix_.start_[3] = 2
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid a_matrix_.index_[0]
    -- Yields duplicate index, but values are still zero, so both are
    -- discarded
    lp.a_matrix_.index_[0] = 0
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)

    -- Give nonzero a_matrix_.value_[0] and a_matrix_.value_[1]
    -- Yields duplicate index, and an error is returned
    lp.a_matrix_.value_[0] = 1
    lp.a_matrix_.value_[1] = 1
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)

    -- Give valid a_matrix_.index_[1]
    lp.a_matrix_.index_[1] = 1
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
end)

TEST_CASE("LP-validation", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Create an empty LP
    local lp = HighsLp.new()
    local options = HighsOptions.new()
    local return_status
    options.log_dev_level = H.kHighsLogDevLevelVerbose
    options.output_flag = dev_run

    local avgas = Avgas.new()
    local avgas_num_col = 8
    local avgas_num_row = 10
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

    return_status = H.assessLp(lp, options)
    REQUIRE(return_status == HighsStatus.kOk)
    --  reportLp(lp, HighsLogType::kVerbose);

    local my_infinity = 1e30
    local highs = Highs.new()
    highs:passOptions(options)

    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    return_status = highs:addRows(num_row, rowLower, rowUpper, 0, nil, nil, nil)
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:addCols(num_col, colCost, colLower, colUpper, num_col_nz, Astart, Aindex, Avalue)
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(not highs:getLp().has_infinite_cost_)

    -- Create an empty column
    local XnumNewCol = 1
    local XnumNewNZ = 0
    local XcolCost = H.vec()
    H.vecResize(XcolCost, XnumNewCol)
    XcolCost[0] = 1
    local XcolLower = H.vec()
    H.vecResize(XcolLower, XnumNewCol)
    XcolLower[0] = 0
    local XcolUpper = H.vec()
    H.vecResize(XcolUpper, XnumNewCol)
    XcolUpper[0] = 1e25
    local XAstart = H.vec()
    H.vecResize(XAstart, XnumNewCol)
    local XAindex = H.vec()
    local XAvalue = H.vec()
    -- Add an empty column
    return_status = highs:addCols(XnumNewCol, XcolCost, XcolLower, XcolUpper, XnumNewNZ, XAstart, nil, nil)
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(not highs:getLp().has_infinite_cost_)

    XcolUpper[0] = my_infinity
    --  reportLp(lp, HighsLogType::kVerbose);

    -- Try to add a column with infinite cost
    XcolCost[0] = my_infinity
    return_status = highs:addCols(XnumNewCol, XcolCost, XcolLower, XcolUpper, XnumNewNZ, XAstart, nil, nil)
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(highs:getLp().has_infinite_cost_)

    XcolCost[0] = -my_infinity
    return_status = highs:addCols(XnumNewCol, XcolCost, XcolLower, XcolUpper, XnumNewNZ, XAstart, nil, nil)
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(highs:getLp().has_infinite_cost_)

    -- Reset to a legitimate cost
    XcolCost[0] = 1

    -- Add a column with bound inconsistency due to upper
    XcolLower[0] = 0
    XcolUpper[0] = -1
    return_status = highs:addCols(XnumNewCol, XcolCost, XcolLower, XcolUpper, XnumNewNZ, XAstart, nil, nil)
    REQUIRE(return_status == HighsStatus.kOk)

    -- Add a column with bound inconsistency due to lower
    XcolLower[0] = 1
    XcolUpper[0] = 0
    return_status = highs:addCols(XnumNewCol, XcolCost, XcolLower, XcolUpper, XnumNewNZ, XAstart, nil, nil)
    REQUIRE(return_status == HighsStatus.kOk)

    -- Add a column with illegal bound due to lower
    XcolLower[0] = my_infinity
    XcolUpper[0] = 0
    return_status = highs:addCols(XnumNewCol, XcolCost, XcolLower, XcolUpper, XnumNewNZ, XAstart, nil, nil)
    REQUIRE(return_status == HighsStatus.kError)

    -- Add a column with illegal bound due to upper
    XcolLower[0] = 0
    XcolUpper[0] = -my_infinity
    return_status = highs:addCols(XnumNewCol, XcolCost, XcolLower, XcolUpper, XnumNewNZ, XAstart, nil, nil)
    REQUIRE(return_status == HighsStatus.kError)

    -- Add a legitimate column
    XcolLower[0] = 0
    XcolUpper[0] = 0
    return_status = highs:addCols(XnumNewCol, XcolCost, XcolLower, XcolUpper, XnumNewNZ, XAstart, nil, nil)
    REQUIRE(return_status == HighsStatus.kOk)

    --  reportLp(lp, HighsLogType::kVerbose);

    -- Add a couple of non-empty columns with some small and large values
    XnumNewCol = 2
    XnumNewNZ = 7
    H.vecResize(XcolCost, XnumNewCol)
    XcolCost[0] = 1
    XcolCost[1] = 2
    H.vecResize(XcolLower, XnumNewCol)
    XcolLower[0] = 0
    XcolLower[1] = 0
    H.vecResize(XcolUpper, XnumNewCol)
    XcolUpper[0] = 1
    XcolUpper[1] = 1
    H.vecResize(XAstart, XnumNewCol + 1)
    H.vecResize(XAindex, XnumNewNZ)
    XAstart[1] = 4
    XAstart[2] = XnumNewNZ
    XAindex[0] = 0
    XAindex[1] = 2
    XAindex[2] = 3
    XAindex[3] = 9
    XAindex[4] = 1
    XAindex[5] = 3
    XAindex[6] = 8
    H.vecResize(XAvalue, XnumNewNZ)
    XAvalue[0] = 1
    XAvalue[1] = 1e-12
    XAvalue[2] = -1e-20
    XAvalue[3] = -1
    XAvalue[4] = -1e60
    XAvalue[5] = 1e100
    XAvalue[6] = -1
    return_status = highs:addCols(XnumNewCol, XcolCost, XcolLower, XcolUpper, XnumNewNZ, XAstart, XAindex, XAvalue)
    REQUIRE(return_status == HighsStatus.kError)

    -- Legitimise large matrix entries. Small entries now cause warning
    XAvalue[4] = -1
    XAvalue[5] = 1
    return_status = highs:addCols(XnumNewCol, XcolCost, XcolLower, XcolUpper, XnumNewNZ, XAstart, XAindex, XAvalue)
    REQUIRE(return_status == HighsStatus.kWarning)

    if not dev_run then highs:setOptionValue("output_flag", false) end

    local internal_lp = highs:getLp()
    local check_value
    -- (getCoeff returns status, value: in these four the value is dropped, as
    -- the C++ leaves check_value untouched when the call fails)
    REQUIRE(highs:getCoeff(-1, 0) == HighsStatus.kError)
    REQUIRE(highs:getCoeff(0, -1) == HighsStatus.kError)
    REQUIRE(highs:getCoeff(internal_lp.num_row_, 0) == HighsStatus.kError)
    REQUIRE(highs:getCoeff(0, internal_lp.num_col_) == HighsStatus.kError)

    local check_col = 4
    local check_row = 7
    local coeff_status
    coeff_status, check_value = highs:getCoeff(check_col, check_row)
    REQUIRE(coeff_status == HighsStatus.kOk)
    REQUIRE(check_value == 0)

    local value = -3
    coeff_status, check_value = highs:getCoeff(check_row, check_col)
    REQUIRE(coeff_status == HighsStatus.kOk)
    REQUIRE(check_value == value)

    -- This is a highly anomalous LP. It has two pairs of inconsistent
    -- bounds (cols 11 and 12) but also has costs of 1e+30 and -1e+30
    -- for columns 9 and 10.

    -- LP is found to be unbounded by presolve, but is primal
    -- infeasible. With processedBoundsFindsInfeasibility check in
    -- Highs::calledOptimizeModel(), infeasiblility is identified before
    -- reaching a solver, so presolve isn't called
    local run_status
    local model_status
    run_status = highs:run()
    -- LP has free variable with infinite costs so cannot be solved
    REQUIRE(run_status == HighsStatus.kError)
    model_status = highs:getModelStatus()
    REQUIRE(model_status == HighsModelStatus.kUnknown)

    REQUIRE(highs:changeCoeff(-1, 0, check_value) == HighsStatus.kError)
    REQUIRE(highs:changeCoeff(0, -1, check_value) == HighsStatus.kError)
    REQUIRE(highs:changeCoeff(internal_lp.num_row_, 0, check_value) == HighsStatus.kError)
    REQUIRE(highs:changeCoeff(0, internal_lp.num_col_, check_value) == HighsStatus.kError)

    local to_value = 99
    REQUIRE(highs:changeCoeff(check_row, check_col, to_value) == HighsStatus.kOk)
    coeff_status, check_value = highs:getCoeff(check_row, check_col)
    REQUIRE(coeff_status == HighsStatus.kOk)
    REQUIRE(check_value == to_value)
    REQUIRE(highs:ensureRowwise() == HighsStatus.kOk)
    coeff_status, check_value = highs:getCoeff(check_row, check_col)
    REQUIRE(coeff_status == HighsStatus.kOk)
    REQUIRE(check_value == to_value)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-row-index-duplication", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local num_col = 10
    for iCol = 0, num_col - 1 do highs:addVar(0, 1) end
    local start = H.vec(0, 6, 8)
    local index = H.vec(0, 1, 4, 5, 6, 7, 0, 1, 0, 1, 4, 5, 6, 7, 4)
    local value = H.vec(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1)
    local lower = H.vec(0, 0, 0)
    local upper = H.vec(inf, inf, inf)
    local num_nz = index.n
    REQUIRE(highs:addRows(3, lower, upper, num_nz, start, index, value) == HighsStatus.kError)
end)

TEST_CASE("LP-extreme-coefficient", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local return_status
    local filename
    local highs = Highs.new()
    local lp = HighsLp.new()
    lp.num_col_ = 1
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(1)
    lp.col_lower_ = H.vec(0)
    lp.col_upper_ = H.vec(1)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.num_col_ = 1
    lp.a_matrix_.num_row_ = 1
    lp.a_matrix_.start_ = H.vec(0, 1)
    lp.a_matrix_.index_ = H.vec(0)
    lp.a_matrix_.value_ = H.vec(1e300)
    lp.row_lower_ = H.vec(1)
    lp.row_upper_ = H.vec(inf)
    highs:setOptionValue("output_flag", dev_run)
    -- Reading a model with a large value results in HighsStatus::kError
    return_status = highs:passModel(lp)
    REQUIRE(return_status == HighsStatus.kError)
    -- Check that an illegal model is not loaded
    local empty_model = HighsModel.new()
    REQUIRE((highs:getModel() == empty_model))
    lp.a_matrix_.value_[0] = 1e-300
    return_status = highs:passModel(lp)
    REQUIRE(return_status == HighsStatus.kWarning)
    -- Solving a model with a small value results in HighsStatus::kOk
    return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-duplicate-small-value", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- a column with two entries in the same row is only illegal if both
    -- entries are retained: an entry that is ignored because its value is
    -- small is not identified as a duplicate. this must not depend on the
    -- order of the entries
    local lp = HighsLp.new()
    lp.num_col_ = 1
    lp.num_row_ = 3
    H.vecAssign(lp.col_cost_, 1, 1)
    H.vecAssign(lp.col_lower_, 1, 0)
    H.vecAssign(lp.col_upper_, 1, 1)
    H.vecAssign(lp.row_lower_, 3, -inf)
    H.vecAssign(lp.row_upper_, 3, 1)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 2)
    lp.a_matrix_.index_ = H.vec(2, 2)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    lp.a_matrix_.value_ = H.vec(3, 1e-12)
    REQUIRE(highs:passModel(lp) == HighsStatus.kWarning)
    REQUIRE(highs:getLp().a_matrix_:numNz() == 1)
    lp.a_matrix_.value_ = H.vec(1e-12, 3)
    REQUIRE(highs:passModel(lp) == HighsStatus.kWarning)
    REQUIRE(highs:getLp().a_matrix_:numNz() == 1)
    lp.a_matrix_.value_ = H.vec(1e-12, 1e-12)
    REQUIRE(highs:passModel(lp) == HighsStatus.kWarning)
    REQUIRE(highs:getLp().a_matrix_:numNz() == 0)
    lp.a_matrix_.value_ = H.vec(3, 3)
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-inf-cost", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    local my_infinite_bound = 1e30
    local my_infinite_cost = H.kHighsInf
    local my_large_cost = 1e20
    highs:setOptionValue("infinite_cost", my_infinite_cost)
    lp.num_col_ = 3
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-3, -2, -my_infinite_cost)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(my_infinite_bound, my_infinite_bound, 1)
    lp.row_lower_ = H.vec(-my_infinite_bound, 12)
    lp.row_upper_ = H.vec(7.0, 12.0)
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1.0, 4.0, 1.0, 2.0, 1, 1.0)

    -- (a vector of HighsVarType: the new entries are the enumerator with value 0)
    H.vecResize(lp.integrality_, lp.num_col_, HighsVarType.kContinuous)
    lp.integrality_[0] = HighsVarType.kContinuous
    lp.integrality_[0] = HighsVarType.kContinuous
    lp.integrality_[0] = HighsVarType.kInteger

    local status = highs:passModel(lp)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getLp().has_infinite_cost_)

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)

    -- Now just make the cost large
    status = highs:changeColCost(2, -my_large_cost)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(not highs:getLp().has_infinite_cost_)

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)

    -- Now transform to LP and make cost infinite
    status = highs:changeColCost(2, -my_infinite_cost)
    status = highs:changeColIntegrality(2, HighsVarType.kContinuous)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getLp().has_infinite_cost_)

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    highs:clearModel()

    -- Formulate min -inf x s.t. x <= 2; 1 <= x <= 3
    --
    -- Fixing x at 3 is infeasible, so kUnknown status should be
    -- returned with kWarning
    lp.num_col_ = 1
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-my_infinite_cost)
    lp.col_lower_ = H.vec(1)
    lp.col_upper_ = H.vec(3)
    lp.row_lower_ = H.vec(-my_infinite_bound)
    lp.row_upper_ = H.vec(2)
    lp.a_matrix_.start_ = H.vec(0, 1)
    lp.a_matrix_.index_ = H.vec(0)
    lp.a_matrix_.value_ = H.vec(1)

    H.vecClear(lp.integrality_)

    status = highs:passModel(lp)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getLp().has_infinite_cost_)

    status = highs:run()
    REQUIRE(status == HighsStatus.kWarning)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnknown)

    highs:changeObjectiveSense(ObjSense.kMaximize)
    -- Switching to maximization, fixing x at 1 is feasible, so kOk
    -- status should be returned with kOptimal and objective = -inf

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(highs:getInfo().objective_function_value == -my_infinite_cost)

    -- Formulate min -inf x s.t. x <= 2; 0.5 <= x <= 3.5; x integer
    --
    -- Fixing x at 3 is infeasible, so kUnknown status should be
    -- returned with kWarning

    highs:clearModel()

    lp.num_col_ = 1
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-my_infinite_cost)
    lp.col_lower_ = H.vec(0.5)
    lp.col_upper_ = H.vec(3.5)
    lp.row_lower_ = H.vec(-my_infinite_bound)
    lp.row_upper_ = H.vec(2)
    lp.a_matrix_.start_ = H.vec(0, 1)
    lp.a_matrix_.index_ = H.vec(0)
    lp.a_matrix_.value_ = H.vec(1)
    lp.integrality_ = H.vec(HighsVarType.kInteger)
    status = highs:passModel(lp)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getLp().has_infinite_cost_)

    status = highs:run()
    REQUIRE(status == HighsStatus.kWarning)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kUnknown)

    highs:changeObjectiveSense(ObjSense.kMaximize)
    -- Switching to maximization, fixing x at 1 is feasible, so kOk
    -- status should be returned with kOptimal and objective = -inf

    status = highs:run()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(highs:getInfo().objective_function_value == -my_infinite_cost)
    -- Check that x was fixed at 1, not 0.5
    REQUIRE(highs:getSolution().col_value[0] == 1)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-change-coefficient0", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename
    filename = "tests/instances/avgas.mps"
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:readModel(filename)
    local change_coefficient_col = 4
    local zero_coefficient_row = 4
    local add_coefficient_row = 5
    local zero_coefficient_value = 1e-10
    local add_coefficient_value = -3
    local required_objective_value
    local delta_objective_value
    local original_value
    local coeff_status
    coeff_status, original_value = highs:getCoeff(zero_coefficient_row, change_coefficient_col)
    REQUIRE(coeff_status == HighsStatus.kOk)
    REQUIRE(original_value == -1)
    -- Change coefficient (4, 4) from -1 to a small value - zeroing it
    REQUIRE(highs:changeCoeff(zero_coefficient_row, change_coefficient_col, zero_coefficient_value) == HighsStatus.kWarning)
    required_objective_value = -8.6666666667
    highs:run()
    delta_objective_value = math.abs(required_objective_value - highs:getInfo().objective_function_value)
    REQUIRE(delta_objective_value < 1e-8)

    -- Restore coefficient (4, 4)
    REQUIRE(highs:changeCoeff(zero_coefficient_row, change_coefficient_col, original_value) == HighsStatus.kOk)
    required_objective_value = -7.75
    highs:run()
    delta_objective_value = math.abs(required_objective_value - highs:getInfo().objective_function_value)
    REQUIRE(delta_objective_value < 1e-8)

    -- Change coefficient (5, 4) to -3
    REQUIRE(highs:changeCoeff(add_coefficient_row, change_coefficient_col, add_coefficient_value) == HighsStatus.kOk)
    required_objective_value = -7.5
    highs:run()
    delta_objective_value = math.abs(required_objective_value - highs:getInfo().objective_function_value)
    REQUIRE(delta_objective_value < 1e-8)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-change-coefficient1", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local nonzero_entry_row = 1
    local nonzero_entry_col = 1
    local nonzero_entry = 5
    local lp = HighsLp.new()
    lp.num_col_ = 3
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(1, 2, 3)
    lp.col_lower_ = H.vec(0, 0, 0)
    lp.col_upper_ = H.vec(1, 1, 1)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 3, 6, 8)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, nonzero_entry_row, 2, 0, 2)
    lp.a_matrix_.value_ = H.vec(1, 2, 3, 4, nonzero_entry, 6, 7, 9)
    lp.row_lower_ = H.vec(1, 1, 1)
    lp.row_upper_ = H.vec(inf, inf, inf)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    local original_size = h:getLp():numNz()

    local large_value = 1e1 * h:getOptions().large_matrix_value
    local ok_value = 8
    local small_value = 1e-1 * h:getOptions().small_matrix_value
    local zero_entry_row = 1
    local zero_entry_col = 2
    local zero_entry
    local coeff_status
    coeff_status, zero_entry = h:getCoeff(zero_entry_row, zero_entry_col)
    REQUIRE(coeff_status == HighsStatus.kOk)
    REQUIRE(zero_entry == 0)
    local check_nonzero_entry
    coeff_status, check_nonzero_entry = h:getCoeff(nonzero_entry_row, nonzero_entry_col)
    REQUIRE(coeff_status == HighsStatus.kOk)
    REQUIRE(check_nonzero_entry == nonzero_entry)

    local function checkEntry(row, col, value)
        local status, entry = h:getCoeff(row, col)
        REQUIRE(status == HighsStatus.kOk)
        REQUIRE(entry == value)
    end

    local function revertEntry(row, col, value)
        REQUIRE(h:changeCoeff(row, col, value) == HighsStatus.kOk)
        checkEntry(row, col, value)
    end

    -- (`change` is a size_t in the original: -1 wraps, and the sum wraps back)
    local function checkSize(change)
        local size = original_size + change
        REQUIRE(h:getLp():numNz() == size)

        REQUIRE(h:getLp().a_matrix_.index_.n == size)
        REQUIRE(h:getLp().a_matrix_.value_.n == size)
    end

    -- Changing a zero entry yields a warning if the new value is zero
    -- or small, since it has no effect
    REQUIRE(h:changeCoeff(zero_entry_row, zero_entry_col, 0) == HighsStatus.kWarning)
    checkEntry(zero_entry_row, zero_entry_col, 0)
    checkSize(0)

    REQUIRE(h:changeCoeff(zero_entry_row, zero_entry_col, small_value) == HighsStatus.kWarning)
    checkEntry(zero_entry_row, zero_entry_col, 0)
    checkSize(0)

    REQUIRE(h:changeCoeff(zero_entry_row, zero_entry_col, large_value) == HighsStatus.kError)
    checkEntry(zero_entry_row, zero_entry_col, 0)
    checkSize(0)

    REQUIRE(h:changeCoeff(zero_entry_row, zero_entry_col, ok_value) == HighsStatus.kOk)
    checkEntry(zero_entry_row, zero_entry_col, ok_value)
    checkSize(1)
    revertEntry(zero_entry_row, zero_entry_col, 0)
    checkSize(0)

    -- Changing a nonzero entry yields a warning if the new value is small, since
    -- it is treated as zero
    REQUIRE(h:changeCoeff(nonzero_entry_row, nonzero_entry_col, 0) == HighsStatus.kOk)
    checkEntry(nonzero_entry_row, nonzero_entry_col, 0)
    checkSize(-1)
    revertEntry(nonzero_entry_row, nonzero_entry_col, nonzero_entry)
    checkSize(0)

    REQUIRE(h:changeCoeff(nonzero_entry_row, nonzero_entry_col, small_value) == HighsStatus.kWarning)
    checkEntry(nonzero_entry_row, nonzero_entry_col, 0)
    checkSize(-1)
    revertEntry(nonzero_entry_row, nonzero_entry_col, nonzero_entry)
    checkSize(0)

    REQUIRE(h:changeCoeff(nonzero_entry_row, nonzero_entry_col, large_value) == HighsStatus.kError)
    checkSize(0)
    checkEntry(nonzero_entry_row, nonzero_entry_col, nonzero_entry)
    checkSize(0)

    REQUIRE(h:changeCoeff(nonzero_entry_row, nonzero_entry_col, ok_value) == HighsStatus.kOk)
    checkSize(0)
    revertEntry(nonzero_entry_row, nonzero_entry_col, nonzero_entry)
    checkSize(0)
end)

TEST_CASE("LP-illegal-start", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    lp.num_col_ = 0
    lp.num_row_ = 1
    lp.row_lower_ = H.vec(-inf)
    lp.row_upper_ = H.vec(1)
    -- If the LP has no columns or no rows, then the user matrix is ignored
    lp.a_matrix_.start_ = H.vec(1)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    REQUIRE(highs:getLp().a_matrix_.start_[0] == 0)
    REQUIRE(highs:getLp().a_matrix_.start_.n == 1)
    REQUIRE(highs:getLp().a_matrix_.index_.n == 0)
    REQUIRE(highs:getLp().a_matrix_.value_.n == 0)
    lp.num_col_ = 1
    lp.col_cost_ = H.vec(0)
    lp.col_lower_ = H.vec(0)
    lp.col_upper_ = H.vec(inf)
    lp.a_matrix_.start_ = H.vec(1)
    -- LP: Illegal start_.size()
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)
    lp.a_matrix_.start_ = H.vec(1, -1)
    -- Illegal start_[1]
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)
    lp.a_matrix_.start_ = H.vec(1, 1)
    -- Illegal index size
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)
    lp.a_matrix_.index_ = H.vec(0, 1)
    -- Illegal value size
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)
    lp.a_matrix_.value_ = H.vec(1, 2)
    -- Illegal start_[0]
    REQUIRE(highs:passModel(lp) == HighsStatus.kError)
    lp.a_matrix_.start_ = H.vec(0, 1)
    -- Need to trim index
    REQUIRE(highs:passModel(lp) == HighsStatus.kWarning)
    lp.a_matrix_.index_ = H.vec(0)
    -- Need to trim value
    REQUIRE(highs:passModel(lp) == HighsStatus.kWarning)
    lp.a_matrix_.value_ = H.vec(1)
    -- OK!
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)

    local hessian = HighsHessian.new()
    hessian.dim_ = lp.num_col_
    hessian.start_ = H.vec(1)
    -- Hessian: Illegal start_.size()
    REQUIRE(highs:passHessian(hessian) == HighsStatus.kError)
    hessian.start_ = H.vec(1, -1)
    -- Illegal start_[1]
    REQUIRE(highs:passHessian(hessian) == HighsStatus.kError)
    hessian.start_ = H.vec(1, 1)

    -- Illegal index size
    REQUIRE(highs:passHessian(hessian) == HighsStatus.kError)
    hessian.index_ = H.vec(0, 1)
    -- Illegal value size
    REQUIRE(highs:passHessian(hessian) == HighsStatus.kError)
    hessian.value_ = H.vec(1, 2)
    -- Illegal start_[0]
    REQUIRE(highs:passHessian(hessian) == HighsStatus.kError)
    hessian.start_ = H.vec(0, 1)
    -- Need to trim index
    REQUIRE(highs:passHessian(hessian) == HighsStatus.kWarning)
    hessian.index_ = H.vec(0)
    -- Need to trim value
    REQUIRE(highs:passHessian(hessian) == HighsStatus.kWarning)
    hessian.value_ = H.vec(1)
    -- OK!
    REQUIRE(highs:passHessian(hessian) == HighsStatus.kOk)
end)

TEST_CASE("LP-row-wise", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    lp.sense_ = ObjSense.kMaximize
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(10, 25)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 2, 1, 4)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(80, 120)
    highs:passModel(lp)
    highs:run()

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("LP-infeasible-bounds", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    local epsilon = 1e-10
    highs:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    lp.sense_ = ObjSense.kMaximize
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(10, 25)
    lp.col_lower_ = H.vec(1, 2.5 + epsilon)
    lp.col_upper_ = H.vec(1 - epsilon, 2.5 - 2 * epsilon)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 2, 1, 4)
    lp.row_lower_ = H.vec(6, -inf)
    lp.row_upper_ = H.vec(6 - epsilon, 11 - epsilon)
    lp.col_names_ = H.vec("C0", "C1")
    lp.row_names_ = H.vec("R0", "R1")
    highs:passModel(lp)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    if dev_run then highs:writeSolution("", 1) end

    highs:changeColBounds(0, 0, -1)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3366", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- (the model has an integer column, so Highs::presolve goes through HighsMipSolver::runMipPresolve)
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- In HPresolve::shrinkProblem
    --
    -- assert(model->col_names_.size() == static_cast<size_t>(oldNumCol));
    --
    -- is triggered if models have excessive numbers of column names -
    -- and the same for row names, so trim (with warning logging) any
    -- excessive HighsLp vectors
    --
    -- In HighsLp::isMip()
    --
    -- assert(static_cast<HighsInt>(integrality_size) == this->num_col_)
    --
    -- is triggered if models have excessive integrality values
    --
    -- LP is blending with an empty row so that shrinkProblem is called,
    -- plus spurious entries in each vector
    local lp = HighsLp.new()
    lp.sense_ = ObjSense.kMaximize
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(10, 25, 1)
    lp.col_lower_ = H.vec(0, 0, 2)
    lp.col_upper_ = H.vec(100, 100, 3)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2, 4, 4, 5)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1, 6)
    lp.a_matrix_.value_ = H.vec(1, 2, 1, 4, 7)
    lp.row_lower_ = H.vec(-inf, -inf, -1, 8)
    lp.row_upper_ = H.vec(80, 120, 1, 9, 10)
    lp.col_names_ = H.vec("C0", "C1", "CX")
    lp.row_names_ = H.vec("R0", "R1", "R2", "RX")
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kContinuous, HighsVarType.kContinuous)
    local true_nnz = 4

    -- Have to switch off initial sweep, as it resizes the presolved
    -- model, and there will also be no further reductions, so
    -- shrinkProblem isn't called.
    local options = HighsOptions.new()
    options.presolve_rule_off = bit.lshift(1, H.kPresolveRuleInitialSweep)
    options.output_flag = dev_run

    -- Test out the class-specific assess methods - that users may run
    -- before passing a HighsLp or HighsSparseMatrix., motivating the
    -- addition of a call to HighsLp::setMatrixDimensions() in
    -- HighsLp::assess()

    -- For matrix_copy.assess
    local matrix_copy = copy(lp.a_matrix_)
    matrix_copy.name_ = "LP matrix A"
    REQUIRE(matrix_copy:assess(options) == HighsStatus.kError)
    matrix_copy.num_col_ = lp.num_col_
    matrix_copy.num_row_ = lp.num_row_
    REQUIRE(matrix_copy:assess(options) == HighsStatus.kWarning)

    -- For lp.assess
    local lp_copy = copy(lp)
    lp_copy.a_matrix_.name_ = "LP matrix B"
    REQUIRE(lp_copy:assess(options) == HighsStatus.kWarning)

    local h = Highs.new()
    h:passOptions(options)
    lp.a_matrix_.name_ = "LP matrix C"
    -- For h.passModel(lp)
    REQUIRE(h:passModel(lp) == HighsStatus.kWarning)
    h:presolve()

    local highs_lp = copy(h:getLp())
    highs_lp:ensureRowwise()
    REQUIRE(highs_lp.col_cost_.n == lp.num_col_)
    REQUIRE(highs_lp.col_lower_.n == lp.num_col_)
    REQUIRE(highs_lp.col_upper_.n == lp.num_col_)
    REQUIRE(highs_lp.row_lower_.n == lp.num_row_)
    REQUIRE(highs_lp.row_upper_.n == lp.num_row_)
    REQUIRE(highs_lp.a_matrix_.start_.n == lp.num_row_ + 1)
    REQUIRE(highs_lp.a_matrix_.index_.n == true_nnz)
    REQUIRE(highs_lp.a_matrix_.value_.n == true_nnz)
    REQUIRE(highs_lp.col_names_.n == lp.num_col_)
    REQUIRE(highs_lp.row_names_.n == lp.num_row_)
    REQUIRE(highs_lp.integrality_.n == lp.num_col_)

    --  lp.integrality_.clear();
    local hessian = HighsHessian.new()
    hessian.dim_ = lp.num_col_
    hessian.start_ = H.vec(0, 1, 2, 3)
    hessian.index_ = H.vec(0, 1, 4, 5)
    hessian.value_ = H.vec(1, 1, 6, 7)

    REQUIRE(h:passHessian(hessian) == HighsStatus.kWarning)
    local model = copy(h:getModel())
    REQUIRE(model.hessian_.start_.n == hessian.dim_ + 1)

    Highs.resetGlobalScheduler(true)
end)

TEST_CASE("clear-illegal-model", "[highs_test_lp_validation]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Ensures that an illegal model is cleared
    local illegal_model = HighsModel.new()
    local zero_vector = H.vecNew(1, 0)
    illegal_model.lp_.num_col_ = 1
    illegal_model.lp_.num_row_ = 1
    illegal_model.lp_.col_cost_ = H.vecCopy(zero_vector)
    illegal_model.lp_.col_lower_ = H.vecCopy(zero_vector)
    illegal_model.lp_.col_upper_ = H.vecCopy(zero_vector)
    illegal_model.lp_.row_lower_ = H.vecCopy(zero_vector)
    illegal_model.lp_.row_upper_ = H.vecCopy(zero_vector)
    illegal_model.lp_.a_matrix_.start_ = H.vec(-1, 0)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:passModel(illegal_model) == HighsStatus.kError)
    -- Create an empty model, and sure that it's equal to the incumbent
    -- model - implying that the illegal model has not been loaded, so
    -- the incumbent model is empty
    local legal_model = HighsModel.new()
    REQUIRE((h:getModel() == legal_model))

    Highs.resetGlobalScheduler(true)
end)
