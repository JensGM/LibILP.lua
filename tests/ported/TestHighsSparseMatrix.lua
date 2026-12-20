-- Ported from check/TestHighsSparseMatrix.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsRandom = H.HighsRandom
local HVector = H.HVector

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

local function infNormDiffOk(x0, x1)
    assert(x1.n >= x0.n)
    local norm_diff = 0
    for ix = 0, x0.n - 1 do
        norm_diff = math.max(math.abs(x0[ix] - x1[ix]), norm_diff)
    end
    return norm_diff < 1e-12
end

-- No commas in test case name.
TEST_CASE("Sparse-matrix-products", "[highs_sparse_matrix]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    local random = HighsRandom.new()
    for k = 0, 1 do
        local filename
        if k == 0 then
            filename = "tests/instances/avgas.mps"
        else
            filename = "tests/instances/adlittle.mps"
        end
        if not dev_run then highs:setOptionValue("output_flag", false) end
        highs:readModel(filename)
        local matrix = copy(highs:getLp().a_matrix_)
        REQUIRE(matrix:isColwise())
        if k == 0 then
            REQUIRE(matrix.num_row_ > matrix.num_col_)
        else
            REQUIRE(matrix.num_col_ > matrix.num_row_)
        end
        -- Set up x and y for computing Ax and A^Ty
        local x = H.vec()
        local y = H.vec()
        for ix = 0, matrix.num_col_ - 1 do
            H.vecPush(x, random:fraction())
        end
        for ix = 0, matrix.num_row_ - 1 do
            H.vecPush(y, random:fraction())
        end
        local at_y = H.vec()
        local a_x = H.vec()
        -- Form Ax
        local exact_a_x = H.vec()
        matrix:product(exact_a_x, x)
        -- Form A^Ty
        local exact_at_y = H.vec()
        matrix:productTranspose(exact_at_y, y)
        -- Now repeat with matrix rowwise
        matrix:ensureRowwise()

        matrix:product(a_x, x)
        REQUIRE(infNormDiffOk(a_x, exact_a_x))

        matrix:productTranspose(at_y, y)
        REQUIRE(infNormDiffOk(at_y, exact_at_y))

        -- Now test the quad precision products
        matrix:ensureColwise()

        matrix:productQuad(a_x, x)
        REQUIRE(infNormDiffOk(a_x, exact_a_x))

        local at_y_index = H.vec()
        local at_y_value = H.vec()
        local y_HVector = HVector.new()
        y_HVector:setup(matrix.num_row_)
        y_HVector.array = H.vecCopy(y)
        matrix:productTransposeQuad(at_y_value, at_y_index, y_HVector)
        H.vecAssign(at_y, matrix.num_col_, 0)
        for ix = 0, at_y_index.n - 1 do
            at_y[at_y_index[ix]] = at_y_value[ix]
        end
        REQUIRE(infNormDiffOk(at_y, exact_at_y))

        -- Now repeat with matrix rowwise
        matrix:ensureRowwise()
        matrix:productQuad(a_x, x)
        REQUIRE(infNormDiffOk(a_x, exact_a_x))

        H.vecClear(at_y_index)
        H.vecClear(at_y_value)
        matrix:productTransposeQuad(at_y_value, at_y_index, y_HVector)
        H.vecAssign(at_y, matrix.num_col_, 0)
        for ix = 0, at_y_index.n - 1 do
            at_y[at_y_index[ix]] = at_y_value[ix]
        end
        REQUIRE(infNormDiffOk(at_y, exact_at_y))

        -- Now test y := y + alpha Ax and x := x + alphaA^Ty
        --
        -- Test y := y + alpha Ax
        local alpha = random:fraction()

        -- First column-wise
        matrix:ensureColwise()
        for orientation = 0, 1 do
            local initial_y = H.vec()
            for ix = 0, matrix.num_row_ - 1 do H.vecPush(initial_y, 1) end
            local exact_result = H.vec()
            for ix = 0, matrix.num_row_ - 1 do
                H.vecPush(exact_result, initial_y[ix] + alpha * exact_a_x[ix])
            end

            local result = H.vecCopy(initial_y)
            matrix:alphaProductPlusY(alpha, x, result)
            REQUIRE(infNormDiffOk(result, exact_result))

            -- Test x := x + alphaA^Ty
            local initial_x = H.vec()
            for ix = 0, matrix.num_col_ - 1 do H.vecPush(initial_x, 1) end
            H.vecClear(exact_result)
            for ix = 0, matrix.num_col_ - 1 do
                H.vecPush(exact_result, initial_x[ix] + alpha * exact_at_y[ix])
            end

            result = H.vecCopy(initial_x)
            matrix:alphaProductPlusY(alpha, y, result, true)
            REQUIRE(infNormDiffOk(result, exact_result))

            -- Switch to row-wise for second pass
            matrix:ensureRowwise()
        end

        highs:clear()
    end
end)

TEST_CASE("Sparse-matrix-change-format", "[highs_sparse_matrix]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename = "tests/instances/adlittle.mps"

    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:readModel(filename)
    local matrix_cw = copy(highs:getLp().a_matrix_)
    REQUIRE(matrix_cw:isColwise())

    local matrix_rw = copy(matrix_cw)
    matrix_rw:ensureRowwise()

    local matrix_cw_T = matrix_cw:oppositeFormat()
    local matrix_rw_T = matrix_rw:oppositeFormat()
    local matrix_cw_T_T = matrix_cw_T:oppositeFormat()
    local matrix_rw_T_T = matrix_rw_T:oppositeFormat()

    REQUIRE(matrix_rw == matrix_cw_T)
    REQUIRE(matrix_rw == matrix_rw_T_T)
    REQUIRE(matrix_cw == matrix_rw_T)
    REQUIRE(matrix_cw == matrix_cw_T_T)

    local matrix_get_cw_from_cw = matrix_cw:getColwise()
    local matrix_get_cw_from_rw = matrix_rw:getColwise()
    local matrix_get_rw_from_cw = matrix_cw:getRowwise()
    local matrix_get_rw_from_rw = matrix_rw:getRowwise()

    REQUIRE(matrix_cw == matrix_get_cw_from_cw)
    REQUIRE(matrix_cw == matrix_get_cw_from_rw)
    REQUIRE(matrix_rw == matrix_get_rw_from_cw)
    REQUIRE(matrix_rw == matrix_get_rw_from_rw)
end)
