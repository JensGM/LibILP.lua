-- Ported from check/TestAlienBasis.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsBasisStatus = H.HighsBasisStatus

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

local inf = math.huge -- const double inf = kHighsInf;
local dev_run = false
local double_equal_tolerance = 1e-5

-- The four helpers are declared here and defined after the cases that use them in the original.

local function getDependentCols(matrix, col_set, dependent_col_set, required_rank_deficiency)
    local factor = H.HFactor.new()
    factor:setup(matrix, col_set)
    local rank_deficiency = factor:build()
    REQUIRE(rank_deficiency == required_rank_deficiency)
    H.vecClear(dependent_col_set)
    for k = 0, rank_deficiency - 1 do
        H.vecPush(dependent_col_set, factor.var_with_no_pivot[k])
    end
end

-- Prints the dependent column(s) in col_set in the original: printing is dropped
local function reportDependentCols(dependent_col_set)
end

-- Prints the message and col_set in the original: printing is dropped
local function reportColSet(message, col_set)
end

local function testAlienBasis(avgas, seed)
    local filename
    local model
    if avgas then
        model = "avgas"
    else
        model = "israel"
    end

    filename = "tests/instances/" .. model .. ".mps"
    -- (std::stringstream ss: the names it builds are built with `..` below)

    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end

    local read_status = highs:readModel(filename)
    assert(read_status == HighsStatus.kOk)

    local lp = copy(highs:getLp())
    local num_col = lp.num_col_
    local num_row = lp.num_row_
    -- Assumes that the test LP has fewer columns than rows
    -- (portrait). Lansdcape test is performed on its dual.
    assert(num_col < num_row)
    local num_var = num_col + num_row
    local basis = H.HighsBasis.new()
    H.vecResize(basis.col_status, num_col)
    H.vecResize(basis.row_status, num_row)
    local run_square_test = true
    if run_square_test and seed == 0 then
        basis.debug_origin_name = "AlienBasis: " .. model .. " square"
        -- Create a full-dimension basis using struturals and then enough logicals
        local status = HighsBasisStatus.kBasic
        for iCol = 0, num_col - 1 do
            if iCol >= num_row then status = HighsBasisStatus.kNonbasic end
            basis.col_status[iCol] = status
        end
        for iRow = 0, num_row - 1 do
            if num_col + iRow >= num_row then status = HighsBasisStatus.kNonbasic end
            basis.row_status[iRow] = status
        end
        REQUIRE(highs:setBasis(basis) == HighsStatus.kOk)
        highs:run()
    end
    local run_square_random_test = true
    if run_square_random_test then
        basis.debug_origin_name = "AlienBasis: " .. model .. " random-" .. seed .. " square"
        -- Create a full-dimension basis using random selection of num_col variables
        H.vecAssign(basis.col_status, num_col, HighsBasisStatus.kNonbasic)
        H.vecAssign(basis.row_status, num_row, HighsBasisStatus.kNonbasic)
        local random = H.HighsRandom.new(seed)
        local num_basic = 0
        while true do
            local iVar = random:integer(num_var)
            if iVar < num_col then
                if basis.col_status[iVar] == HighsBasisStatus.kNonbasic then
                    basis.col_status[iVar] = HighsBasisStatus.kBasic
                    num_basic = num_basic + 1
                end
            else
                if basis.row_status[iVar - num_col] == HighsBasisStatus.kNonbasic then
                    basis.row_status[iVar - num_col] = HighsBasisStatus.kBasic
                    num_basic = num_basic + 1
                end
            end
            if num_basic == num_row then break end
        end
        REQUIRE(highs:setBasis(basis) == HighsStatus.kOk)
        highs:run()
    end

    local profile = num_col < num_row and "portrait" or "landscape"
    local run_primal_test = true
    if run_primal_test and seed == 0 then
        -- Create a rectangular basis using just struturals
        basis.debug_origin_name = "AlienBasis: " .. model .. " primal " .. profile
        for iCol = 0, num_col - 1 do
            basis.col_status[iCol] = HighsBasisStatus.kBasic
        end
        for iRow = 0, num_row - 1 do
            basis.row_status[iRow] = HighsBasisStatus.kNonbasic
        end
        REQUIRE(highs:setBasis(basis) == HighsStatus.kOk)
        highs:run()
    end
    local run_primal_random_test = true
    if run_primal_random_test then
        -- Create a rectangular basis using random selection of num_col variables
        H.vecAssign(basis.col_status, num_col, HighsBasisStatus.kNonbasic)
        H.vecAssign(basis.row_status, num_row, HighsBasisStatus.kNonbasic)
        basis.debug_origin_name = "AlienBasis: " .. model .. " primal random-" .. seed .. " " .. profile
        local random = H.HighsRandom.new(seed)
        for iCol = 0, num_col - 1 do
            local iVar = random:integer(num_var)
            if iVar < num_col then
                basis.col_status[iVar] = HighsBasisStatus.kBasic
            else
                basis.row_status[iVar - num_col] = HighsBasisStatus.kBasic
            end
        end
        REQUIRE(highs:setBasis(basis) == HighsStatus.kOk)
        highs:run()
    end

    -- Test opposite profile using dual LP.
    --
    -- Primal must be either
    --
    -- min c^Tx s.t. Ax >= b; x >= 0 (avgas-primal)
    --
    -- min -b^Ty s.t. A^Ty <= c; y >= 0 (avgas-dual)
    --
    -- Or
    --
    -- min c^Tx s.t. Ax <= b; x >= 0 (israel-primal)
    --
    -- min b^Ty s.t. A^Ty >= -c; y >= 0 (israel-dual)
    --

    local dual_lp = H.HighsLp.new()
    dual_lp.num_col_ = lp.num_row_
    dual_lp.num_row_ = lp.num_col_
    dual_lp.sense_ = H.ObjSense.kMinimize
    H.vecAssign(dual_lp.col_lower_, dual_lp.num_col_, 0)
    H.vecAssign(dual_lp.col_upper_, dual_lp.num_col_, inf)
    if lp.row_lower_[0] > -inf then
        -- avgas
        for iCol = 0, dual_lp.num_col_ - 1 do
            H.vecPush(dual_lp.col_cost_, -lp.row_lower_[iCol])
        end
        H.vecAssign(dual_lp.row_lower_, dual_lp.num_row_, -inf)
        dual_lp.row_upper_ = H.vecCopy(lp.col_cost_)
    else
        -- israel
        dual_lp.col_cost_ = H.vecCopy(lp.row_upper_)
        for iRow = 0, dual_lp.num_row_ - 1 do
            H.vecPush(dual_lp.row_lower_, -lp.col_cost_[iRow])
        end
        H.vecAssign(dual_lp.row_upper_, dual_lp.num_row_, inf)
    end
    dual_lp.a_matrix_ = copy(lp.a_matrix_)
    dual_lp.a_matrix_.num_col_ = dual_lp.num_col_
    dual_lp.a_matrix_.num_row_ = dual_lp.num_row_
    dual_lp.a_matrix_.format_ = H.MatrixFormat.kRowwise
    dual_lp.a_matrix_:ensureColwise()
    highs:passModel(dual_lp)

    num_col = dual_lp.num_col_
    num_row = dual_lp.num_row_
    H.vecResize(basis.col_status, num_col)
    H.vecResize(basis.row_status, num_row)
    profile = num_col < num_row and "portrait" or "landscape"
    local run_dual_test = true
    if run_dual_test and seed == 0 then
        -- Create a rectangular basis using just struturals
        basis.debug_origin_name = "AlienBasis: " .. model .. " dual " .. profile
        for iCol = 0, num_col - 1 do
            basis.col_status[iCol] = HighsBasisStatus.kBasic
        end
        for iRow = 0, num_row - 1 do
            basis.row_status[iRow] = HighsBasisStatus.kNonbasic
        end
        REQUIRE(highs:setBasis(basis) == HighsStatus.kOk)
        highs:run()
    end
    local run_dual_random_test = true
    if run_dual_random_test then
        -- Create a rectangular basis using random selection of num_col variables
        H.vecAssign(basis.col_status, num_col, HighsBasisStatus.kNonbasic)
        H.vecAssign(basis.row_status, num_row, HighsBasisStatus.kNonbasic)
        basis.debug_origin_name = "AlienBasis: " .. model .. " dual random " .. profile
        basis.debug_origin_name = "AlienBasis: " .. model .. " dual random-" .. seed .. " " .. profile
        local random = H.HighsRandom.new(seed)
        for iCol = 0, num_col - 1 do
            local iVar = random:integer(num_var)
            if iVar < num_col then
                basis.col_status[iVar] = HighsBasisStatus.kBasic
            else
                basis.row_status[iVar - num_col] = HighsBasisStatus.kBasic
            end
        end
        REQUIRE(highs:setBasis(basis) == HighsStatus.kOk)
        highs:run()
    end

    Highs.resetThreadScheduler(true)
end

-- Generally HFactor is initialised with a rectangular constraint
-- matrix, and a subset of basic columns defined by
-- basic_index.
--
-- In these examples, an instance of HighsSparseMatrix is used to
-- define the coefficient matrix, and col_set is used to generalise
-- the name of the identifier basic_index, where col_set.size()
-- defines the number of entries in the set.
--
-- The examples use
--
-- factor.setup(matrix, col_set);
--
-- HighsInt rank_deficiency = factor.build();
--
-- However, the traditional pointer-based HFactor::setup is still
-- available for a rectangular constraint matrix, and a subset of
-- basic columns defined by basic_index.
--
--  void setup(const HighsInt num_col,
--             const HighsInt num_row,
--             const HighsInt* a_start,
--             const HighsInt* a_index,
--             const double* a_value,
--             HighsInt* basic_index);
--
-- Also, for rank-detection of rectangular matrices, and completion of
-- tall rectangular matrices into an LU factorization, there is
--
--  void setupGeneral(const HighsInt num_col,
--                    const HighsInt num_row,
--                    const HighsInt num_basic,
--                    const HighsInt* a_start,
--                    const HighsInt* a_index,
--                    const double* a_value,
--                    HighsInt* basic_index);
--

TEST_CASE("Hessian-rank-detection", "[highs_test_alien_basis]", function()
    if not H.HFactor then SKIP("pending: HFactor (package 3)") end
    if not H.HighsSparseMatrix then SKIP("pending: HighsSparseMatrix (package 1)") end
    -- To find the rank and corresponding rows/columns in a square
    -- symmetric matrix
    --
    -- [1     2      ]
    -- [  0          ]
    -- [    1       1]
    -- [2     4      ]
    -- [        1   2]
    -- [          0  ]
    -- [    1   2   8]
    --
    -- NB HFactor has no facility to handle symmetric matrices
    -- efficiently
    --
    -- The matrix must not contain explicit zero values, and there is no
    -- check in HFactor::setup
    --
    local matrix = H.HighsSparseMatrix.new()
    matrix.num_col_ = 7
    matrix.num_row_ = 7
    matrix.start_ = H.vec(0, 2, 2, 4, 6, 8, 8, 11)
    matrix.index_ = H.vec(0, 3, 2, 6, 0, 3, 4, 6, 2, 4, 6)
    matrix.value_ = H.vec(1, 2, 1, 1, 2, 4, 1, 2, 1, 2, 8)
    local col_set = H.vec(0, 1, 2, 3, 4, 5, 6)
    local dependent_col_set = H.vec()
    local required_rank_deficiency = 3
    if dev_run then reportColSet("\nOriginal", col_set) end
    getDependentCols(matrix, col_set, dependent_col_set, required_rank_deficiency)
    if dev_run then reportColSet("Returned", col_set) end
    if dev_run then reportDependentCols(dependent_col_set) end
end)

TEST_CASE("AlienBasis-rank-detection", "[highs_test_alien_basis]", function()
    if not H.HFactor then SKIP("pending: HFactor (package 3)") end
    if not H.HighsSparseMatrix then SKIP("pending: HighsSparseMatrix (package 1)") end
    -- To find the dependent rows in
    --
    -- [1 1  ]
    -- [2 2  ]
    -- [1   1]
    -- [2   2]
    -- [6 3 3]
    --
    -- Define the transpose of the matrix column-wise
    local matrix = H.HighsSparseMatrix.new()
    matrix.num_col_ = 5
    matrix.num_row_ = 3
    matrix.start_ = H.vec(0, 2, 4, 6, 8, 11)
    matrix.index_ = H.vec(0, 1, 0, 1, 0, 2, 0, 2, 0, 1, 2)
    matrix.value_ = H.vec(1, 1, 2, 2, 1, 1, 2, 2, 6, 3, 3)
    local col_set = H.vec()
    local dependent_col_set = H.vec()
    local required_rank_deficiency
    -- getDependentCols uses HFactor::build() to determine col_set as
    -- the maximal linearly independent subset of columns defined by the
    -- original col_set, together with the indices of logical columns so
    -- that the returned col_set is of full rank.
    --
    -- For the transpose of the matrix above, here are the 5 columns and logical
    -- columns
    --
    -- 0 1 2 3 4 | 5 6 7
    -- ----------+------
    -- 1 2 1 2 6 | 1
    -- 1 2     3 |   1
    --     1 2 3 |     1
    --
    -- Data about the linearly dependent columns defined by the original
    -- col_set is available in the following data members of HFactor,
    -- that have size rank_deficiency
    --
    --   row_with_no_pivot: Rows in which no pivot was found when
    --   factorizing the matrix
    --
    --   col_with_no_pivot: Positions in col_set corresponding to
    --   columns in which no pivot was found when factorizing the matrix
    --
    --   var_with_no_pivot: Entries in col_set for which no pivot was
    --   found when factorizing the matrix
    --
    -- The terms "var" and "col" relate to the set of basic variables
    -- and columns of the basis matrix.
    --
    -- Case 1
    -- ======
    --
    -- With all columns in the set, the distinction between "var" and
    -- "col" is not demonstrated, but its still a case worth documenting
    --
    -- The matrix defined by col_set has rank 2, so the rank deficiency is 3
    --
    col_set = H.vec(0, 1, 2, 3, 4)
    required_rank_deficiency = 3
    if dev_run then reportColSet("\nOriginal", col_set) end
    getDependentCols(matrix, col_set, dependent_col_set, required_rank_deficiency)
    if dev_run then reportColSet("Returned", col_set) end
    if dev_run then reportDependentCols(dependent_col_set) end
    --
    -- The entries in the returned column set correspond to the matrix
    --
    -- 4 6 3 | 8 9
    -- ------+----
    -- 6   2 |
    -- 3 1   |
    -- 3   2 |
    --       | 1
    --       |   1
    --
    -- The last two entries can be ignored. They are fictitious logical
    -- columns 8 and 9 so that the whole set of size 5 is a non-singular
    -- 5x5 matrix
    --
    -- Case 2
    -- ======
    --
    -- With a subset of columns in the set, particularly if the indices
    -- are not ordered, the distinction between "var" and "col" in the
    -- data produced by HFactor::build() is demonstrated
    --
    -- The matrix defined by col_set has rank 2, so the rank deficiency is 2
    --
    col_set = H.vec(2, 0, 1, 3)
    required_rank_deficiency = 2
    if dev_run then reportColSet("\nOriginal", col_set) end
    getDependentCols(matrix, col_set, dependent_col_set, required_rank_deficiency)
    if dev_run then reportColSet("Returned", col_set) end
    if dev_run then reportDependentCols(dependent_col_set) end
    --
    -- The entries in the returned column set correspond to the
    -- matrix
    --
    -- 1 6 3 | 8
    -- ------+--
    -- 1   2 |
    -- 1 1   |
    --     2 |
    --       | 1
    --
    -- The last entry can be ignored. It is a fictitious logical column
    -- 8 (num_col is still 5!), so that the whole set of size 4 is a
    -- non-singular 4x4 matrix
    --
end)

TEST_CASE("AlienBasis-rectangular-completion", "[highs_test_alien_basis]", function()
    if not H.HFactor then SKIP("pending: HFactor (package 3)") end
    if not H.HighsSparseMatrix then SKIP("pending: HighsSparseMatrix (package 1)") end
    if not H.HighsRandom then SKIP("pending: HighsRandom (package 1)") end
    -- Test the use of HFactor to complete a rectangular matrix in order
    -- to form a nonsingular square matrix
    --
    -- Set up a matrix with 5 columns, 6 rows and a rank deficiency of 1
    local matrix = H.HighsSparseMatrix.new()
    matrix.num_col_ = 5
    matrix.num_row_ = 6
    matrix.start_ = H.vec(0, 4, 6, 12, 17, 20)
    matrix.index_ = H.vec(0, 2, 4, 5, 0, 3, 0, 1, 2, 3, 4, 5, 0, 1, 2, 4, 5, 1, 4, 5)
    matrix.value_ = H.vec(1, 1, 2, 1, 2, 1, 1, 1, 1, 1,
        1, 1, -1, 2, -1, 2, 1, 1, 2, 1)
    local num_row = matrix.num_row_
    local num_col = matrix.num_col_
    local num_basic_col = num_col - 1
    local rank_deficiency
    local required_rank_deficiency
    required_rank_deficiency = 1
    -- The column set is all matrix columns except 2
    local col_set = H.vec(0, 1, 3, 4)
    local factor = H.HFactor.new()
    factor:setup(matrix, col_set)
    rank_deficiency = factor:build()
    REQUIRE(rank_deficiency == required_rank_deficiency)
    if dev_run then reportColSet("Returned", col_set) end
    -- Note that col_set already has the index 4 = num_col+0 to replace
    -- the deficient column 2 with the logical 0.
    -- (Under dev_run the original reports here, for each k below rank_deficiency,
    -- the row with no pivot, index of the deficient entry
    -- in col_set, and entry itself.)
    -- Now illustrate how col_set can be extended with two more logicals
    for k = rank_deficiency, num_row - num_basic_col + 1 - 1 do
        -- Identify the index of the logical that is required
        local introduce_logical = factor.row_with_no_pivot[k]
        local introduce_column = num_col + introduce_logical
        H.vecPush(col_set, introduce_column)
    end
    -- Need to call HFactor::setup again as the dimension of col_set has
    -- changed
    factor:setup(matrix, col_set)
    required_rank_deficiency = 0
    rank_deficiency = factor:build()
    REQUIRE(rank_deficiency == required_rank_deficiency)
    -- Demonstrate the existence of a factorizaion
    local random = H.HighsRandom.new()
    local solution = H.vec()
    local rhs = H.HVector.new()
    rhs:setup(num_row)
    rhs:clear()
    for iRow = 0, num_row - 1 do
        local iVar = col_set[iRow]
        local solution_value = random:fraction()
        H.vecPush(solution, solution_value)
        if iVar < num_col then
            for iEl = matrix.start_[iVar], matrix.start_[iVar + 1] - 1 do
                rhs.array[matrix.index_[iEl]] = rhs.array[matrix.index_[iEl]] + solution_value * matrix.value_[iEl]
            end
        else
            rhs.array[iVar - num_col] = rhs.array[iVar - num_col] + solution_value
        end
    end
    -- std::iota(rhs.index.begin(), rhs.index.end(), 0);
    for i = 0, rhs.index.n - 1 do rhs.index[i] = i end
    rhs.count = rhs.count + 1
    factor:ftranCall(rhs, 1)
    local solution_error = 0
    for iRow = 0, num_row - 1 do
        solution_error = solution_error + math.abs(rhs.array[iRow] - solution[iRow])
    end

    REQUIRE(solution_error < 1e-8)
end)

TEST_CASE("AlienBasis-delay-singularity0", "[highs_test_alien_basis]", function()
    if not H.HFactor then SKIP("pending: HFactor (package 3)") end
    if not H.HighsSparseMatrix then SKIP("pending: HighsSparseMatrix (package 1)") end
    -- Test the use of HFactor to complete a rectangular matrix when
    -- (near) cancellation yields a (near-)zero row or column, to form a
    -- nonsingular square matrix.
    --
    -- Set up a matrix with 6 columns, 5 rows and a column rank deficiency of 2
    --
    -- Generates a singleton column with pivot 1e-12, then a singleton
    -- row with pivot 1e-12
    local matrix = H.HighsSparseMatrix.new()
    matrix.num_col_ = 6
    matrix.num_row_ = 5
    matrix.start_ = H.vec(0, 2, 4, 9, 12, 15, 18)
    matrix.index_ = H.vec(0, 1, 0, 1, 0, 1, 2, 3, 4, 2, 3, 4, 2, 3, 4, 2, 3, 4)
    matrix.value_ = H.vec(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 4, 1, 2, 3, 1, -1, -1)
    local perturbed_entry = 3
    local perturbation = -1e-12
    matrix.value_[perturbed_entry] = matrix.value_[perturbed_entry] + perturbation
    local rank_deficiency
    local required_rank_deficiency
    required_rank_deficiency = 2
    -- The column set is all matrix columns except 2
    local col_set = H.vec(0, 1, 2, 3, 4, 5)

    if dev_run then reportColSet("\nOriginal", col_set) end
    local factor = H.HFactor.new()
    factor:setup(matrix, col_set)
    rank_deficiency = factor:build()
    REQUIRE(rank_deficiency == required_rank_deficiency)
end)

TEST_CASE("AlienBasis-delay-singularity1", "[highs_test_alien_basis]", function()
    if not H.HFactor then SKIP("pending: HFactor (package 3)") end
    if not H.HighsSparseMatrix then SKIP("pending: HighsSparseMatrix (package 1)") end
    -- Test the use of HFactor to complete a rectangular matrix when
    -- (near) cancellation yields a (near-)zero row or column, to form a
    -- nonsingular square matrix
    --
    -- Set up a matrix with 5 columns, 5 rows and a column rank deficiency of 1
    local matrix = H.HighsSparseMatrix.new()
    matrix.num_col_ = 5
    matrix.num_row_ = 5
    matrix.start_ = H.vec(0, 5, 10, 14, 17, 20)
    matrix.index_ = H.vec(0, 1, 2, 3, 4, 0, 1, 2, 3, 4, 1, 2, 3, 4, 2, 3, 4, 2, 3, 4)
    matrix.value_ = H.vec(1, 1, 2, -1, 3, 1, 1, 2, -1, 3,
        1, 1, 2, 4, 1, 1, 1, 1, 2, 3)
    local perturbed_from_entry = 6
    local perturbed_to_entry = 10
    local perturbation_multiplier = 1 + 1e-12
    for iEl = perturbed_from_entry, perturbed_to_entry - 1 do
        matrix.value_[iEl] = matrix.value_[iEl] * perturbation_multiplier
    end
    local rank_deficiency
    local required_rank_deficiency
    required_rank_deficiency = 1
    -- The column set is all matrix columns except 2
    local col_set = H.vec(0, 1, 2, 3, 4)

    if dev_run then reportColSet("\nOriginal", col_set) end
    local factor = H.HFactor.new()
    factor:setup(matrix, col_set)
    rank_deficiency = factor:build()
    REQUIRE(rank_deficiency == required_rank_deficiency)
end)

TEST_CASE("AlienBasis-qap10", "[highs_test_alien_basis]", function()
    if not H.HFactor then SKIP("pending: HFactor (package 3)") end
    if not H.HighsSparseMatrix then SKIP("pending: HighsSparseMatrix (package 1)") end
    -- Alien basis example derived from sub-MIP when solving qap10
    --
    -- Has logical in col_set that duplicates structural column
    local matrix = H.HighsSparseMatrix.new()
    matrix.num_col_ = 15
    matrix.num_row_ = 3
    matrix.start_ = H.vec(0, 3, 5, 6, 8, 9, 10, 12, 14, 17, 20, 23, 26, 29, 31, 32)
    matrix.index_ = H.vec(2, 0, 1, 2, 0, 0, 2, 0, 0, 0, 0, 2, 0, 2, 2, 0,
        1, 1, 0, 2, 0, 1, 2, 2, 1, 0, 2, 1, 0, 2, 0, 1)
    matrix.value_ = H.vec(1, 0.5, 0.5, 0.75, 1, 1, 0.5, 1, 1, 1, 2,
        0.5, 1, -1, 1, 1, 1, 1, 1, -1, 0.5, 0.5,
        1.125, 1.5, 1, 1, -0.5, 2, 2, -0.5, 1, 1)

    local col_set = H.vec(0, 1, 2, 3, 6, 7, 8, 9, 10, 11, 12, 13, 15)
    local required_rank_deficiency = 10

    if dev_run then reportColSet("\nOriginal", col_set) end
    local factor = H.HFactor.new()
    factor:setup(matrix, col_set)
    local rank_deficiency = factor:build()
    REQUIRE(rank_deficiency == required_rank_deficiency)
end)

TEST_CASE("AlienBasis-LP", "[highs_test_alien_basis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local num_seed = 10
    local avgas = true
    for seed = 0, num_seed - 1 do testAlienBasis(avgas, seed) end
    avgas = false
    for seed = 0, num_seed - 1 do testAlienBasis(avgas, seed) end
end)

TEST_CASE("AlienBasis-reuse-basis", "[highs_test_alien_basis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(400, 650)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf, -inf)
    lp.row_upper_ = H.vec(140, 14, 85)
    lp.a_matrix_.start_ = H.vec(0, 3, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(15, 2, 10, 25, 3, 20)
    lp.sense_ = H.ObjSense.kMaximize
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:passModel(lp)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end
    local basis = copy(highs:getBasis())
    -- Add another variable
    local new_index = H.vec(0, 1, 2)
    local new_value = H.vec(50, 4, 30)
    highs:addCol(850, 0, inf, 3, new_index, new_value)
    -- Add a new constraint
    new_value[0] = 15
    new_value[1] = 24
    new_value[2] = 30
    highs:addRow(-inf, 108, 3, new_index, new_value)
    local singlar_also = true
    if singlar_also then
        local from_col = 0
        local to_col = 0
        local get_num_col
        -- double get_cost, get_lower, get_upper, passed as &get_cost, &get_lower, &get_upper:
        -- arrays of one entry
        local get_cost = H.vecNew(1, 0)
        local get_lower = H.vecNew(1, 0)
        local get_upper = H.vecNew(1, 0)
        local get_num_nz
        local _
        _, get_num_col, get_num_nz = highs:getCols(from_col, to_col, get_cost, get_lower, get_upper,
            nil, nil, nil)
        local get_start = H.vecNew(get_num_col + 1, 0)
        local get_index = H.vecNew(get_num_nz, 0)
        local get_value = H.vecNew(get_num_nz, 0)
        _, get_num_col, get_num_nz = highs:getCols(from_col, to_col, get_cost, get_lower, get_upper,
            get_start, get_index, get_value)

        -- Make the first two columns parallel, so that the saved basis is
        -- singular, as well as having too few basic variables
        REQUIRE(highs:changeCoeff(0, 1, 30) == HighsStatus.kOk)
        REQUIRE(highs:changeCoeff(1, 1, 4) == HighsStatus.kOk)
        REQUIRE(highs:changeCoeff(2, 1, 20) == HighsStatus.kOk)
        REQUIRE(highs:changeCoeff(3, 1, 30) == HighsStatus.kOk)
    end

    if dev_run then highs:setOptionValue("log_dev_level", 3) end
    highs:setOptionValue("simplex_scale_strategy", 0)
    -- Make the basis status for new row and column nonbasic
    H.vecPush(basis.col_status, HighsBasisStatus.kNonbasic)
    H.vecPush(basis.row_status, HighsBasisStatus.kNonbasic)
    basis.alien = true
    REQUIRE(highs:setBasis(basis) == HighsStatus.kOk)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("AlienBasis-singular-basis", "[highs_test_alien_basis]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local return_status
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(-1, -1)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(3, 2)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 2, 3, 1)
    lp.sense_ = H.ObjSense.kMinimize
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    if dev_run then highs:setOptionValue("log_dev_level", 3) end
    highs:passModel(lp)
    highs:run()
    if dev_run then highs:writeSolution("", 1) end
    local basis = copy(highs:getBasis())
    -- Change the second constraint so that it's a copy of the first
    highs:changeCoeff(1, 0, 1)
    highs:changeCoeff(1, 1, 3)
    highs:changeRowBounds(1, -inf, 3)
    -- Pass the basis - circumventing the internal setting of
    -- basis_.alien - and try to get the corresponding internal basic
    -- variables. INVERT will fail due to singularity, with no provision
    -- for basis changes to achieve non-singularity, so an error is
    -- returned.
    highs:setBasis(basis)
    local basic_variables = H.vec()
    H.vecResize(basic_variables, lp.num_row_)
    return_status = highs:getBasicVariables(basic_variables)
    REQUIRE(return_status == HighsStatus.kError)

    Highs.resetThreadScheduler(true)
end)
