-- Ported from check/TestQpOracle.cpp, HiGHS 1.16.0. MIT licence.
--
-- The Hessian oracle (HighsHessianFunctionType) is a Lua function with the
-- parameter list of the original less hessian_x_num_entries, a scalar that the
-- original only writes through a pointer and that is therefore returned
-- (PORTING.md; the convention of src/model/HighsHessian.lua):
--
--   function(call_type, x_num_entries, x_index, x_value,
--            hessian_x_index, hessian_x_value, hessian_p)
--       return status, hessian_x_num_entries
--   end
--
-- x_num_entries is a number or nil (a null pointer in the original); x_index,
-- x_value, hessian_x_index and hessian_x_value are vectors or nil, the last two
-- filled in place; hessian_x_num_entries is returned after the status (for a
-- column call); hessian_p is the value given to passHessian (the HighsHessian
-- itself, where the original passes its address).
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsModel = H.HighsModel
local HighsHessian = H.HighsHessian
local HighsStatus = H.HighsStatus
local HessianFormat = H.HessianFormat
local ObjSense = H.ObjSense
local MatrixFormat = H.MatrixFormat
local kHighsInf = H.kHighsInf

local dev_run = false -- true
local inf = kHighsInf
local double_equal_tolerance = 1e-5

-- C++ copies a struct on assignment; Lua does not.
local function copy(value)
    if type(value) ~= "table" then return value end
    local result = {}
    for key, item in pairs(value) do result[key] = copy(item) end
    return setmetatable(result, getmetatable(value))
end

-- const std::vector<std::string> solvers{kQpAsmString, and kHipoString #ifdef HIPO}:
-- here HiPO is there if H.Hipo is. Made when a case runs, not when the file loads.
local function getSolvers()
    local solvers = H.vec(H.kQpAsmString)
    if H.Hipo then H.vecPush(solvers, H.kHipoString) end
    return solvers
end

-- User-supplied Hessian oracle is called with one of three value for call_type:
--
-- kHessianOracleCallTypeEntry
--
-- Set *hessian_x_value as Hessian entry (*x_index, *hessian_x_index)
--
-- Return 0 if the Hessian entry is available, otherwise, return a nonzero value
--
-- kHessianOracleCallTypeColumn
--
-- Set *hessian_x_num_entries, *hessian_x_index and *hessian_x_value as Hessian
-- column *x_index, where *hessian_x_index contains the *hessian_x_num_entries
-- indices of the column nonzeros, and their values are assumed to be scattered
-- in *hessian_x_value
--
-- Return 0 if the Hessian column is available, otherwise, return a nonzero
-- value
--
-- kHessianOracleCallTypeProduct
--
-- Set *hessian_x_value as the values of the product between the Hessian and
-- vector which is either
--
-- * a full vector *x_value (if x_index is nullptr)
--
-- * a scattered vector *x_value with *x_num_entries of nonzeros in *x_index
--
-- Return 0 if the Hessian product is available, otherwise, return a
-- nonzero value - in which case the oracle is not valid
--
local function oracleCallSquareHessian(call_type, x_num_entries,
                                       x_index, x_value,
                                       hessian_x_index,
                                       hessian_x_value, hessian_p)
    -- HighsInt* hessian_x_num_entries: written by the column call, returned
    local hessian_x_num_entries
    assert(H.kHessianOracleCallTypeMin <= call_type and
        call_type <= H.kHessianOracleCallTypeMax)

    local hessian = hessian_p
    assert(hessian.format_ == H.HessianFormat.kSquare)

    -- Lambda for adding multiple of Hessian column into hessian_x_value
    local function addScaledQcol(iCol, x_value)
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            local iRow = hessian.index_[iEl]
            hessian_x_value[iRow] = hessian_x_value[iRow] + hessian.value_[iEl] * x_value
        end
    end

    if call_type == H.kHessianOracleCallTypeEntry then
        assert(x_num_entries == nil)
        assert(x_value == nil)
        assert(x_index ~= nil)
        -- (the original also asserts hessian_x_num_entries == nullptr)
        assert(hessian_x_index ~= nil)
        assert(hessian_x_value ~= nil)
        local iCol = x_index[0]
        local iRow = hessian_x_index[0]
        -- Zero Qx value in case the Hessian entry requested is zero
        hessian_x_value[0] = 0
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            if hessian.index_[iEl] == iRow then
                hessian_x_value[0] = hessian.value_[iEl]
                return 0
            end
        end
    elseif call_type == H.kHessianOracleCallTypeColumn then
        -- Get the entries in column iCol
        assert(x_num_entries == nil)
        assert(x_value == nil)
        assert(x_index ~= nil)
        -- (the original also asserts hessian_x_num_entries != nullptr)
        assert(hessian_x_index ~= nil)
        assert(hessian_x_value ~= nil)
        hessian_x_num_entries = 0
        local iCol = x_index[0]
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            hessian_x_index[hessian_x_num_entries] = hessian.index_[iEl]
            hessian_x_value[hessian_x_num_entries] = hessian.value_[iEl]
            hessian_x_num_entries = hessian_x_num_entries + 1
        end
    else
        assert(x_index == nil or x_num_entries >= 0)
        assert(hessian_x_index == nil)
        assert(hessian_x_value ~= nil)
        if x_index == nil then
            -- Simple product with full vector x, full vector q_x
            for iCol = 0, hessian.dim_ - 1 do
                addScaledQcol(iCol, x_value[iCol])
            end
        else
            -- x is scattered with x_num_entries entries in rows x_index
            for iX = 0, x_num_entries - 1 do
                local iCol = x_index[iX]
                addScaledQcol(iCol, x_value[iCol])
            end
        end
    end
    return 0, hessian_x_num_entries
end

-- (the helpers below are defined after the cases in the original)

local function getHessianDiagonal4()
    local hessian = HighsHessian.new()
    hessian.dim_ = 4
    hessian.format_ = HessianFormat.kTriangular
    hessian.start_ = H.vec(0, 1, 2, 3, 4)
    hessian.index_ = H.vec(0, 1, 2, 3)
    hessian.value_ = H.vec(1, 2, 3, 4)
    return hessian
end

local function getHessianDiagonalWithZero4()
    local hessian = HighsHessian.new()
    hessian.dim_ = 4
    hessian.format_ = HessianFormat.kTriangular
    hessian.start_ = H.vec(0, 1, 2, 3, 4)
    hessian.index_ = H.vec(0, 1, 2, 3)
    hessian.value_ = H.vec(1, 2, 0, 4)
    return hessian
end

local function getHessian5()
    -- Row|    0    1    2    3    4
    --------------------------------
    --   0|    5    1        -1    2
    --   1|    1    4              1
    --   2|             10   -1
    --   3|   -1        -1    3   -2
    --   4|    2    1        -2    2
    local hessian = HighsHessian.new()
    hessian.dim_ = 5
    hessian.format_ = HessianFormat.kTriangular
    hessian.start_ = H.vec(0, 4, 6, 8, 10, 11)
    hessian.index_ = H.vec(0, 1, 3, 4, 1, 4, 2, 3, 3, 4, 4)
    hessian.value_ = H.vec(5, 1, -1, 2, 4, 1, 10, -1, 3, -2, 2)
    return hessian
end

local function getQpQjh()
    local model = HighsModel.new()
    local lp = model.lp_
    local hessian = model.hessian_

    lp.model_name_ = "qjh"
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(0.0, -1.0, -3.0)
    lp.col_lower_ = H.vec(0.0, 0.0, 0.0)
    lp.col_upper_ = H.vec(inf, inf, inf)
    lp.sense_ = ObjSense.kMinimize
    lp.offset_ = 0
    lp.row_lower_ = H.vec(-inf)
    lp.row_upper_ = H.vec(2)
    lp.a_matrix_.start_ = H.vec(0, 1, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1.0, 1.0)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    hessian.dim_ = lp.num_col_
    hessian.format_ = HessianFormat.kTriangular
    hessian.start_ = H.vec(0, 2, 3, 4)
    hessian.index_ = H.vec(0, 2, 1, 2)
    hessian.value_ = H.vec(2.0, -1.0, 0.2, 2.0)

    return model
end

local function addVars(model)
    local lp = model.lp_
    lp.num_col_ = model.hessian_.dim_
    lp.num_row_ = 0
    H.vecAssign(lp.col_cost_, lp.num_col_, 0)
    H.vecAssign(lp.col_lower_, lp.num_col_, 0)
    H.vecAssign(lp.col_upper_, lp.num_col_, kHighsInf)
end

local function valuesRelEqual(v0, v1)
    return math.abs(v0 - v1) / (1.0 + math.abs(v0) + math.abs(v1)) <
        double_equal_tolerance
end

local function vectorsRelEqual(dim, v0, v1)
    for iCol = 0, dim - 1 do
        if not valuesRelEqual(v0[iCol], v1[iCol]) then return false end
    end
    return true
end

local function testOracleSolve(model)
    local lp = model.lp_
    local local_hessian = copy(model.hessian_)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("solver", H.kQpAsmString)
    local info = h:getInfo()
    -- const double& objective_function_value = info.objective_function_value;
    -- a reference in the original: read from info where it is used
    local required_objective_function_value = 0
    local required_solution = H.vecNew(lp.num_col_, 0)
    -- Four passes:
    --
    -- 0: with triangular Hessian
    --
    -- 1: with triangular Hessian and internal test_oracle
    --
    -- 2: with triangular Hessian oracle
    --
    -- 3: with square Hessian oracle

    for k = 0, 2 do
        local internal_test_oracle = k == 1
        if k == 0 then
            REQUIRE(h:passModel(model) == HighsStatus.kOk)
        else
            REQUIRE(h:passModel(lp) == HighsStatus.kOk)
            if internal_test_oracle then
                REQUIRE(h:passHessian(local_hessian) == HighsStatus.kOk)
                REQUIRE(h:setOptionValue("test_qp_oracle", true) == HighsStatus.kOk)
            else
                local oracle_data = local_hessian
                local return_status
                REQUIRE(local_hessian.format_ == HessianFormat.kSquare)
                return_status =
                    h:passHessian(lp.num_col_, oracleCallSquareHessian, oracle_data)
            end
        end
        REQUIRE(h:run() == HighsStatus.kOk)

        if k == 0 then
            required_objective_function_value = info.objective_function_value
            required_solution = H.vecCopy(h:getSolution().col_value)
        else
            REQUIRE(valuesRelEqual(info.objective_function_value,
                required_objective_function_value))
            REQUIRE(vectorsRelEqual(lp.num_col_, h:getSolution().col_value,
                required_solution))
        end
        if internal_test_oracle then
            REQUIRE(h:setOptionValue("test_qp_oracle", false) == HighsStatus.kOk)
        end
        if local_hessian.format_ == HessianFormat.kSquare then break end
        if k == 1 then local_hessian = local_hessian:toSquare() end
    end

    h:resetThreadScheduler(true)
end

local function testUnconConOracleSolve(hessian)
    local model = HighsModel.new()
    local lp = model.lp_
    model.hessian_ = copy(hessian)
    addVars(model)
    -- Set up the solution
    local solution = H.vecNew(lp.num_col_, 0)
    -- First use a solution with a zero component
    for iCol = 0, lp.num_col_ - 1 do
        solution[iCol] = iCol
    end
    -- Set up the costs
    H.vecResize(lp.col_cost_, lp.num_col_)
    hessian:product(solution, lp.col_cost_)
    for iCol = 0, lp.num_col_ - 1 do lp.col_cost_[iCol] = lp.col_cost_[iCol] * -1 end

    testOracleSolve(model)

    -- Now set up a solution without a zero component, and a constraint
    -- that lies on it but cuts off the unconstrained minimizer
    local a_vector = H.vecNew(lp.num_col_, 1)
    local rhs = 0
    for iCol = 0, lp.num_col_ - 1 do
        solution[iCol] = iCol + 1
        rhs = rhs + solution[iCol] * a_vector[iCol]
    end
    lp.num_row_ = 1
    lp.a_matrix_.num_col_ = lp.num_col_
    lp.a_matrix_.num_row_ = 1
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, lp.num_col_)
    H.vecClear(lp.a_matrix_.index_)
    for iCol = 0, lp.num_col_ - 1 do
        H.vecPush(lp.a_matrix_.index_, iCol)
    end
    lp.a_matrix_.value_ = H.vecCopy(a_vector)
    lp.row_lower_ = H.vec(rhs)
    lp.row_upper_ = H.vec(kHighsInf)
    local row_dual = 1
    hessian:product(solution, lp.col_cost_)
    for iCol = 0, lp.num_col_ - 1 do
        lp.col_cost_[iCol] = -lp.col_cost_[iCol] + row_dual * a_vector[iCol]
    end

    testOracleSolve(model)
end

TEST_CASE("hessian-oracle-check", "[qp-oracle]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    local model = HighsModel.new()
    model.hessian_ = getHessian5()
    -- Add an LP so that the Hessian can be passed
    addVars(model)
    local lp = model.lp_
    local hessian = model.hessian_

    local zero_diagonal_el
    local zero_diagonal_col = 2
    zero_diagonal_el = 6
    REQUIRE(hessian.index_[zero_diagonal_el] == zero_diagonal_col)
    local zero_diagonal_original_value = hessian.value_[zero_diagonal_el]
    REQUIRE(zero_diagonal_original_value ~= 0)

    h:passModel(model)
    h:setOptionValue("qp_regularization_value", 0)
    h:run()
    h:writeSolution("", 1)

    hessian.value_[zero_diagonal_el] = 0.0

    local square_hessian = hessian:toSquare()

    -- Now define the triangular instance without the explicit diagonal
    -- zero or diagonal entry first in each packed column (cf col
    -- 1). Can't do this from the outset, because HighsHessian::toSquare
    -- assumes that the Hessian is triangular with the first entry in
    -- each packed column being the diagonal entry
    hessian.start_ = H.vec(0, 4, 6, 7, 9, 10)
    hessian.index_ = H.vec(0, 1, 3, 4, 4, 1, 3, 3, 4, 4)
    hessian.value_ = H.vec(5, 1, -1, 2, 1, 4, -1, 3, -2, 2)

    local return_status = h:passModel(lp)
    REQUIRE(return_status == HighsStatus.kOk)

    -- No oracle defined returns error
    REQUIRE(h:checkHessianOracle() == HighsStatus.kError)

    REQUIRE(h:passHessian(lp.num_col_, oracleCallSquareHessian,
        square_hessian) == HighsStatus.kOk)

    -- Check the method to extract Hessian entries from the oracle
    --
    -- This is used to form the Hessian as a matrix in
    -- Highs::checkHessianOracle(), so has to be tested externally
    local oracle = h:getModel().hessian_.oracle_
    local column = H.vec()
    for iCol = 0, lp.num_col_ - 1 do
        H.vecAssign(column, lp.num_col_, 0)
        for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
            column[hessian.index_[iEl]] = hessian.value_[iEl]
        end
        REQUIRE(oracle:diagonal(iCol) == column[iCol])
        for iRow = iCol + 1, lp.num_col_ - 1 do
            REQUIRE(oracle:entry(iRow, iCol) == column[iRow])
            REQUIRE(oracle:entry(iCol, iRow) == column[iRow])
        end
    end
    -- Test the asymmetry check:
    --
    -- By replacing the zero (2, 4) entry with a nonzero
    local zero_el = square_hessian:numNz()
    local zero_entry_row = 2
    local zero_entry_col = 4
    REQUIRE(oracle:entry(zero_entry_row, zero_entry_col) == 0)

    -- Replacing the zero (2, 4) entry with a nonzero
    square_hessian.start_[zero_entry_col + 1] = square_hessian.start_[zero_entry_col + 1] + 1
    H.vecPush(square_hessian.index_, zero_entry_row)
    H.vecPush(square_hessian.value_, 1.0)
    -- Asymmetry yields error
    REQUIRE(h:checkHessianOracle(true) == HighsStatus.kError)

    -- Remove the nonzero from the (2, 4) entry
    square_hessian.start_[zero_entry_col + 1] = square_hessian.start_[zero_entry_col + 1] - 1
    H.vecResize(square_hessian.index_, zero_el)
    H.vecResize(square_hessian.value_, zero_el)

    -- By perturbing the (0, 3) entry by less than the asymmetry
    -- tolerance
    local nonzero_entry_row = 0
    local nonzero_entry_col = 3
    local nonzero_el = -1
    for iEl = square_hessian.start_[nonzero_entry_col], square_hessian.start_[nonzero_entry_col + 1] - 1 do
        if square_hessian.index_[iEl] == nonzero_entry_row then
            nonzero_el = iEl
            break
        end
    end
    REQUIRE(nonzero_el >= 0)
    local nonzero_value = oracle:entry(nonzero_entry_row, nonzero_entry_col)
    REQUIRE(nonzero_value ~= 0)
    REQUIRE(square_hessian.index_[nonzero_el] == nonzero_entry_row)
    REQUIRE(square_hessian.value_[nonzero_el] == nonzero_value)

    square_hessian.value_[nonzero_el] = square_hessian.value_[nonzero_el] + 0.5 * H.kSquareHessianAsymmetryTolerance
    -- Perturbed nonzero yields warning
    REQUIRE(h:checkHessianOracle() == HighsStatus.kWarning)
    -- Restore the nonzero value
    square_hessian.value_[nonzero_el] = nonzero_value

    -- Oracle should be OK
    local status = h:checkHessianOracle()
    REQUIRE(status == HighsStatus.kOk)

    -- Define a customisable oracle to test recovery from absence of
    -- entry or column calls, error handling and code coveage

    local no_entry_call = false
    local no_column_call = false
    local no_product_call = false
    local column_error = false
    local product_error = false

    local function oracleCallSquareHessianCustomised(call_type, x_num_entries,
                                                     x_index, x_value,
                                                     hessian_x_index,
                                                     hessian_x_value, hessian_p)
        -- HighsInt* hessian_x_num_entries: written by the column call, returned
        local hessian_x_num_entries
        assert(H.kHessianOracleCallTypeMin <= call_type and
            call_type <= H.kHessianOracleCallTypeMax)

        local hessian = hessian_p
        assert(hessian.format_ == HessianFormat.kSquare)

        -- Lambda for adding multiple of Hessian column into hessian_x_value
        local function addScaledQcol(iCol, x_value)
            for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
                local iRow = hessian.index_[iEl]
                hessian_x_value[iRow] = hessian_x_value[iRow] + hessian.value_[iEl] * x_value
            end
        end

        if call_type == H.kHessianOracleCallTypeEntry then
            assert(x_num_entries == nil)
            assert(x_value == nil)
            assert(x_index ~= nil)
            -- (the original also asserts hessian_x_num_entries == nullptr)
            assert(hessian_x_index ~= nil)
            assert(hessian_x_value ~= nil)
            if no_entry_call then
                hessian_x_value[0] = 0
                return -1
            end
            local iCol = x_index[0]
            local iRow = hessian_x_index[0]
            -- Zero Qx value in case the Hessian entry requested is zero
            hessian_x_value[0] = 0
            for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
                if hessian.index_[iEl] == iRow then
                    hessian_x_value[0] = hessian.value_[iEl]
                    return 0
                end
            end
        elseif call_type == H.kHessianOracleCallTypeColumn then
            -- Get the entries in column iCol
            assert(x_num_entries == nil)
            assert(x_value == nil)
            assert(x_index ~= nil)
            -- (the original also asserts hessian_x_num_entries != nullptr)
            assert(hessian_x_index ~= nil)
            assert(hessian_x_value ~= nil)
            if no_column_call then return -1 end
            hessian_x_num_entries = 0
            local iCol = x_index[0]
            if column_error and iCol == 1 then return 0, hessian_x_num_entries end
            for iEl = hessian.start_[iCol], hessian.start_[iCol + 1] - 1 do
                hessian_x_index[hessian_x_num_entries] = hessian.index_[iEl]
                hessian_x_value[hessian_x_num_entries] = hessian.value_[iEl]
                hessian_x_num_entries = hessian_x_num_entries + 1
            end
        else
            assert(x_index == nil or x_num_entries >= 0)
            assert(hessian_x_index == nil)
            assert(hessian_x_value ~= nil)
            if no_product_call then return -1 end
            if product_error and x_num_entries and x_num_entries == 4 then return 0 end
            if x_index == nil then
                -- Simple product with full vector x, full vector q_x
                for iCol = 0, hessian.dim_ - 1 do
                    addScaledQcol(iCol, x_value[iCol])
                end
            else
                -- x is scattered with x_num_entries entries in rows x_index
                for iX = 0, x_num_entries - 1 do
                    local iCol = x_index[iX]
                    addScaledQcol(iCol, x_value[iCol])
                end
            end
        end
        return 0, hessian_x_num_entries
    end

    REQUIRE(h:passHessian(lp.num_col_, oracleCallSquareHessianCustomised,
        square_hessian) == HighsStatus.kOk)

    -- (only prints, under dev_run, in the original)
    local function checkLog(insert) end
    -- Default oracle should be OK
    status = h:checkHessianOracle()
    checkLog("")
    REQUIRE(status == HighsStatus.kOk)

    -- With a column error
    column_error = true
    status = h:checkHessianOracle()
    checkLog("with column error ")
    REQUIRE(status == HighsStatus.kError)
    column_error = false

    -- With a product error
    product_error = true
    status = h:checkHessianOracle()
    checkLog("with product error ")
    REQUIRE(status == HighsStatus.kError)
    product_error = false

    -- With no entry call or column call, the Hessian oracle is valid

    -- With no entry call
    no_entry_call = true
    status = h:checkHessianOracle()
    checkLog("with no entry call ")
    REQUIRE(status == HighsStatus.kOk)
    no_entry_call = false

    -- With no column call
    no_column_call = true
    status = h:checkHessianOracle()
    checkLog("with no column call ")
    REQUIRE(status == HighsStatus.kOk)
    no_column_call = false

    -- With no entry call and column call
    no_entry_call = true
    no_column_call = true
    status = h:checkHessianOracle()
    checkLog("with no entry or column call ")
    REQUIRE(status == HighsStatus.kOk)
    no_entry_call = false
    no_column_call = false

    -- With no product call, the Hessian oracle is not valid
    no_product_call = true
    status = h:checkHessianOracle()
    checkLog("with no product call ")
    REQUIRE(status == HighsStatus.kError)

    -- Code coverage of code testing for passing an invalid Hessian oracle
    status = h:passHessian(0, oracleCallSquareHessianCustomised, square_hessian)
    REQUIRE(status == HighsStatus.kWarning)

    status = h:passHessian(lp.num_col_, oracleCallSquareHessianCustomised,
        square_hessian)
    REQUIRE(status == HighsStatus.kError)
end)

TEST_CASE("hessian-oracle-solve", "[qp-oracle]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local hessian
    -- (only prints, under dev_run, in the original)
    local function header(k, message) end
    local from_k = 0
    for k = from_k, 3 do
        if k == 0 then
            header(k, "Hessian - diagonal of dimension 4")
            hessian = getHessianDiagonal4()
            testUnconConOracleSolve(hessian)
        elseif k == 1 then
            header(k, "Hessian - diagonal of dimension 4 with zero entry")
            hessian = getHessianDiagonalWithZero4()
            testUnconConOracleSolve(hessian)
        elseif k == 2 then
            header(k, "Hessian - of dimension 5")
            hessian = getHessian5()
            testUnconConOracleSolve(hessian)
        else
            header(k, "QpQjh")
            local model = getQpQjh()
            testOracleSolve(model)
        end
    end
end)

TEST_CASE("hessian-oracle-primal1", "[qp-oracle]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/hessian-oracle-primal1"
    local write_model_filename = test_name .. ".mps"
    local filename = "tests/instances/primal1.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:readModel(filename) == HighsStatus.kOk)
    local lp = copy(h:getModel().lp_)
    local square_hessian = h:getModel().hessian_:toSquare()
    REQUIRE(h:passModel(lp) == HighsStatus.kOk)
    REQUIRE(h:passHessian(lp.num_col_, oracleCallSquareHessian,
        square_hessian) == HighsStatus.kOk)
    local optimal_obective_value = kHighsInf
    local solution = H.vec()
    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        h:setOptionValue("solver", solver)
        h:run()
        if solver == H.kQpAsmString then
            REQUIRE(h:writeModel(write_model_filename) == HighsStatus.kError)
            optimal_obective_value = h:getObjectiveValue()
            solution = H.vecCopy(h:getSolution().col_value)
        else
            REQUIRE(valuesRelEqual(h:getObjectiveValue(), optimal_obective_value))
            REQUIRE(vectorsRelEqual(lp.num_col_, h:getSolution().col_value,
                solution))
        end
    end
    os.remove(write_model_filename)

    h:resetThreadScheduler(true)
end)
