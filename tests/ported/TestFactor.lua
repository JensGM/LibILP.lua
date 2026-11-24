-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from check/TestFactor.cpp, HiGHS 1.16.0. MIT licence.
--
-- All but the last case drive HFactor through the Highs class (reading a model, solving it), so
-- they are pending until that class exists; tests/ported/TestFactorDirect.lua makes the same checks
-- on HFactor directly until then. The last case, study-factor, needs no Highs class: only
-- HighsSparseMatrix and HighsRandom (package 1), and is pending on those.
--
-- Translation notes:
--   * The C++ file keeps its working data in globals shared by the cases; they are the locals below,
--     with the values C++ gives a global that is not initialised (0).
--   * `basic_set = get_basic_set` and the like copy INTO the vector the factor holds a pointer to, so
--     here they copy entry by entry into the same table.
--   * HFactor::update(aq, ep, &row, &hint): the row is passed as a number and the hint, which is in
--     and out, is passed and returned: hint = factor:update(aq, ep, row, hint).
--   * Only the files of the factorisation are loaded here. The other classes a case needs are
--     there when the whole suite runs (study-factor passes then); alone, the case is pending.
local H = dofile("tests/load.lua")("util/HVector", "util/HFactor")

local dev_run = false

local rhs = H.HVector.new()
local col_aq = H.HVector.new()
local row_ep = H.HVector.new()
local basic_set = H.vec()
local solution = H.vec()
local lp
local num_col = 0
local num_row = 0
local basis_change = 0
local factor = H.HFactor.new()
local rowOut, iterate, testSolve, testSolveDense

-- A C++ copy of a struct (`lp = highs.getLp();`): a deep copy, metatables kept.
local function copy(value, seen)
    if type(value) ~= "table" then return value end
    seen = seen or {}
    if seen[value] then return seen[value] end
    local result = {}
    seen[value] = result
    for k, v in pairs(value) do result[k] = copy(v, seen) end
    return setmetatable(result, getmetatable(value))
end

-- round() of C: halves away from zero
local function round(value)
    if value >= 0 then return math.floor(value + 0.5) end
    return math.ceil(value - 0.5)
end

TEST_CASE("Factor-dense-tran", "[highs_test_factor]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local avgas = false -- true
    local model = avgas and "avgas" or "adlittle"
    local filename = "tests/instances/" .. model .. ".mps"
    local highs = H.Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:readModel(filename)
    lp = copy(highs:getLp())
    num_row = lp.num_row_
    highs:run()
    H.vecResize(basic_set, num_row)
    -- Get the optimal set of basic variables
    highs:getBasicVariables(basic_set)
    for iRow = 0, num_row - 1 do
        if basic_set[iRow] < 0 then basic_set[iRow] = num_col - basic_set[iRow] + 1 end
    end
    factor:setup(lp.a_matrix_, basic_set)
    factor:build()
    H.vecResize(solution, num_row)
    local random = H.HighsRandom.new()
    for iRow = 0, num_row - 1 do solution[iRow] = random:fraction() end
    rhs:setup(num_row)
    REQUIRE(testSolveDense())

    H.Highs.resetThreadScheduler(true)
end)

TEST_CASE("Factor-put-get-iterate", "[highs_test_factor]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local avgas = false -- true
    local model = avgas and "avgas" or "adlittle"
    local filename = "tests/instances/" .. model .. ".mps"
    local highs = H.Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:readModel(filename)
    -- Switch off presolve so that recovery of DSE weights can be
    -- assessed
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:run()
    -- Copies in the C++ (HighsSolution solution = ...; HighsBasis basis = ...): what the loop reads
    -- is the solution and basis of this first run. The LP is a reference there, too.
    local solution = copy(highs:getSolution())
    local basis = copy(highs:getBasis())
    local lp = highs:getLp()
    local value
    local integer_value
    local lower
    local upper
    local save_lower
    local save_upper
    local num_test = 0
    local max_num_test = 10
    local put_iterate = false
    if dev_run then
        highs:setOptionValue("highs_debug_level", 2)
        highs:setOptionValue("log_dev_level", 2)
    end
    for iCol = 0, lp.num_col_ - 1 do
        value = solution.col_value[iCol]
        integer_value = round(value)
        if not (math.abs(value - integer_value) < 1e-1) then
            assert(basis.col_status[iCol] == H.HighsBasisStatus.kBasic)
            save_lower = lp.col_lower_[iCol]
            save_upper = lp.col_upper_[iCol]
            if value < integer_value then
                lower = integer_value
                upper = lp.col_upper_[iCol]
            else
                lower = integer_value + 1
                upper = lp.col_upper_[iCol]
            end
            if not (lower > upper) then
                if dev_run then
                    print(("\nChanging bounds on column %d (value %g) from [%g, %g] to [%g, %g]"):format(
                        iCol, value, save_lower, save_upper, lower, upper))
                end
                highs:changeColBounds(iCol, lower, upper)
                if not put_iterate then
                    REQUIRE(highs:putIterate() == H.HighsStatus.kOk)
                else
                    REQUIRE(highs:getIterate() == H.HighsStatus.kOk)
                end
                num_test = num_test + 1
                highs:run()
                if num_test == max_num_test then break end
                highs:changeColBounds(iCol, save_lower, save_upper)
            end
        end
    end

    H.Highs.resetThreadScheduler(true)
end)

TEST_CASE("Factor-get-set-invert", "[highs_test_factor]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local avgas = false -- true
    local model = avgas and "avgas" or "adlittle"
    local filename = "tests/instances/" .. model .. ".mps"

    local highs = H.Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:readModel(filename)
    lp = copy(highs:getLp())
    num_col = lp.num_col_
    num_row = lp.num_row_
    local variable_out
    local variable_in
    if avgas then
        variable_out = H.vec(16, 9, 15, 12, 8, 14)
        variable_in = H.vec(5, 2, 0, 4, 3, 6)
    else
        variable_out = H.vec(97, 151, 124, 101, 138, 130, 102, 143, 146, 140, 142,
            116, 48, 1, 126, 134, 144, 117, 69, 3, 110, 101,
            31, 30, 56, 100, 139, 129, 128, 127, 53, 150, 114,
            131, 113, 111, 108, 136, 63, 120, 106, 112, 123, 59,
            45, 71, 141, 132, 135, 121, 4, 144, 26, 145, 137,
            98, 52, 6, 125, 134, 105, 27, 55, 147, 90, 103,
            64, 3, 99, 50, 58, 80, 117, 119)
        variable_in = H.vec(1, 69, 76, 95, 75, 71, 48, 56, 3, 77, 80, 6, 50,
            55, 30, 31, 64, 53, 72, 101, 3, 134, 90, 51, 0, 2,
            61, 60, 59, 117, 52, 47, 63, 35, 38, 26, 41, 4, 144,
            25, 44, 29, 45, 32, 24, 5, 68, 66, 56, 94, 67, 91,
            27, 7, 58, 18, 69, 92, 31, 63, 12, 14, 6, 74, 30,
            11, 49, 79, 53, 81, 42, 82, 58, 1)
    end
    local random = H.HighsRandom.new()
    H.vecResize(solution, num_row)
    H.vecClear(basic_set)
    for iRow = 0, num_row - 1 do
        solution[iRow] = random:fraction()
        H.vecPush(basic_set, num_col + iRow)
    end
    rhs:setup(num_row)
    col_aq:setup(num_row)
    row_ep:setup(num_row)
    factor:setup(lp.a_matrix_, basic_set)
    factor:build()
    local from_basis_change = 0
    local to_basis_change = avgas and 3 or 65
    basis_change = from_basis_change
    while basis_change < to_basis_change do
        if basis_change == 50 then factor:build() end
        REQUIRE(iterate(variable_out[basis_change], variable_in[basis_change]))
        basis_change = basis_change + 1
    end

    local get_basic_set = H.vecCopy(basic_set)
    local invert = factor:getInvert()
    local invert_set = {}
    from_basis_change = to_basis_change
    to_basis_change = variable_out.n
    basis_change = from_basis_change
    while basis_change < to_basis_change do
        REQUIRE(iterate(variable_out[basis_change], variable_in[basis_change]))
        invert_set[#invert_set + 1] = factor:getInvert()
        basis_change = basis_change + 1
    end
    basis_change = -1
    -- basic_set = get_basic_set, into the vector the factor points to
    for iRow = 0, get_basic_set.n - 1 do basic_set[iRow] = get_basic_set[iRow] end
    basic_set.n = get_basic_set.n
    factor:setInvert(invert)
    REQUIRE(testSolve())

    basis_change = from_basis_change
    while basis_change < to_basis_change do
        REQUIRE(iterate(variable_out[basis_change], variable_in[basis_change]))
        basis_change = basis_change + 1
    end
end)

TEST_CASE("Factor-zero-col-pivot-tolerance", "[highs_test_factor]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local kHighsInf = H.kHighsInf
    local highs = H.Highs.new()
    REQUIRE(highs:setOptionValue("output_flag", dev_run) == H.HighsStatus.kOk)
    REQUIRE(highs:setOptionValue("presolve", "off") == H.HighsStatus.kOk)

    -- Near-dependent columns used to select a pivot below the absolute
    -- tolerance, then discard a larger entry in that column.
    local model = H.HighsLp.new()
    model.num_col_ = 4
    model.num_row_ = 5
    model.col_cost_ = H.vec(0, 0, 0, 0)
    model.col_lower_ = H.vec(0, 0, 0, -kHighsInf)
    model.col_upper_ = H.vec(kHighsInf, kHighsInf, kHighsInf, kHighsInf)
    model.row_lower_ = H.vec(-kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf)
    model.row_upper_ = H.vec(0, 0, 0, 0, -1)
    model.a_matrix_.format_ = H.MatrixFormat.kColwise
    model.a_matrix_.start_ = H.vec(0, 4, 8, 11, 14)
    model.a_matrix_.index_ = H.vec(0, 2, 3, 4, 0, 2, 3, 4, 0, 1, 4, 1, 2, 4)
    model.a_matrix_.value_ = H.vec(2, -1, 3e6, -1, -1e13, 1, -3000001,
        1, 1, 1, -2, 1e7, -1e7, 1)
    REQUIRE(highs:passModel(model) == H.HighsStatus.kOk)
    REQUIRE(highs:run() == H.HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == H.HighsModelStatus.kOptimal)

    H.Highs.resetThreadScheduler(true)
end)

function rowOut(variable_out)
    for iRow = 0, num_row - 1 do
        if basic_set[iRow] == variable_out then return iRow end
    end
    return -1
end

function iterate(variable_out, variable_in)
    local row_out = rowOut(variable_out)
    if row_out < 0 then return false end
    row_ep:clear()
    row_ep.count = 1
    row_ep.index[0] = row_out
    row_ep.array[row_out] = 1
    row_ep.packFlag = true
    factor:btranCall(row_ep, 1)

    col_aq:clear()
    col_aq.packFlag = true
    lp.a_matrix_:collectAj(col_aq, variable_in, 1)
    factor:ftranCall(col_aq, 1)

    basic_set[row_out] = variable_in
    local rebuild_reason = 0
    local lc_row_out = row_out
    rebuild_reason = factor:update(col_aq, row_ep, lc_row_out, rebuild_reason)
    if rebuild_reason ~= 0 then return false end

    return testSolve()
end

function testSolve()
    local test_all = true
    local test_sparse_ftran = test_all
    local test_sparse_btran = test_all
    local test_dense_ftran = test_all
    local test_dense_btran = test_all
    local check_basis_change = -66
    local debug_report = basis_change == check_basis_change
    if debug_report then print(("basis_change = %d"):format(basis_change)) end
    factor:setDebugReport(debug_report)
    local error_norm
    local iCol
    -- HighsRandom random(basis_change): the seed is unsigned, so -1 is 2^32 - 1
    local random = H.HighsRandom.new(basis_change % 4294967296)
    iCol = random:integer(num_row)
    if test_sparse_ftran then
        -- Sparse FTRAN
        rhs:clear()
        lp.a_matrix_:collectAj(rhs, basic_set[iCol], 1)
        factor:ftranCall(rhs, 1)
        error_norm = 0
        for iRow = 0, num_row - 1 do
            if iRow == iCol then
                error_norm = math.max(math.abs(1 - rhs.array[iRow]), error_norm)
            else
                error_norm = math.max(math.abs(rhs.array[iRow]), error_norm)
            end
        end
        if debug_report then print(("Sparse FTRAN %2d: %g"):format(basis_change, error_norm)) end
        if error_norm > 1e-4 then return false end
    end

    iCol = random:integer(num_row)
    if test_sparse_btran then
        -- Sparse BTRAN
        local unit = H.vecNew(num_row, 0)
        unit[iCol] = 1.0
        rhs:clear()
        for jCol = 0, num_row - 1 do
            rhs.array[jCol] = lp.a_matrix_:computeDot(unit, basic_set[jCol])
            if rhs.array[jCol] ~= 0 then
                rhs.index[rhs.count] = jCol
                rhs.count = rhs.count + 1
            end
        end
        factor:btranCall(rhs, 1)
        error_norm = 0
        for iRow = 0, num_row - 1 do
            if iRow == iCol then
                error_norm = math.max(math.abs(1 - rhs.array[iRow]), error_norm)
            else
                error_norm = math.max(math.abs(rhs.array[iRow]), error_norm)
            end
        end
        if debug_report then print(("Sparse BTRAN %2d: %g"):format(basis_change, error_norm)) end
        if error_norm > 1e-4 then return false end
    end

    if test_dense_ftran then
        -- FTRAN
        rhs:clear()
        for jCol = 0, num_row - 1 do
            lp.a_matrix_:collectAj(rhs, basic_set[jCol], solution[jCol])
        end
        factor:ftranCall(rhs, 1)
        error_norm = 0
        for iRow = 0, num_row - 1 do
            error_norm = math.max(math.abs(solution[iRow] - rhs.array[iRow]), error_norm)
        end
        if debug_report then print(("Dense  FTRAN %2d: %g"):format(basis_change, error_norm)) end
        if error_norm > 1e-4 then return false end
    end

    if test_dense_btran then
        -- BTRAN
        rhs:clear()
        for jCol = 0, num_row - 1 do
            rhs.array[jCol] = lp.a_matrix_:computeDot(solution, basic_set[jCol])
            if rhs.array[jCol] ~= 0 then
                rhs.index[rhs.count] = jCol
                rhs.count = rhs.count + 1
            end
        end
        factor:btranCall(rhs, 1)
        error_norm = 0
        for iRow = 0, num_row - 1 do
            error_norm = math.max(math.abs(solution[iRow] - rhs.array[iRow]), error_norm)
        end
        if debug_report then print(("Dense  BTRAN %2d: %g"):format(basis_change, error_norm)) end
        if error_norm > 1e-4 then return false end
    end
    factor:setDebugReport(false)
    return true
end

function testSolveDense()
    local test_all = true
    local test_sparse_ftran = test_all
    local test_sparse_btran = test_all
    local test_dense_ftran = test_all
    local test_dense_btran = test_all
    local rhs_dense = H.vec()
    local error_norm = 0
    local iCol
    if test_sparse_ftran then
        local random = H.HighsRandom.new()
        iCol = random:integer(num_row)
        rhs:clear()
        lp.a_matrix_:collectAj(rhs, basic_set[iCol], 1)
        rhs_dense = H.vecCopy(rhs.array)
        factor:ftranCall(rhs_dense)
        error_norm = 0
        for iRow = 0, num_row - 1 do
            if iRow == iCol then
                error_norm = math.max(math.abs(1 - rhs_dense[iRow]), error_norm)
            else
                error_norm = math.max(math.abs(rhs_dense[iRow]), error_norm)
            end
        end
        if dev_run then print(("Sparse  FTRAN: %g"):format(error_norm)) end
        if error_norm > 1e-4 then return false end
    end

    if test_dense_ftran then
        rhs:clear()
        for jCol = 0, num_row - 1 do
            lp.a_matrix_:collectAj(rhs, basic_set[jCol], solution[jCol])
        end
        rhs_dense = H.vecCopy(rhs.array)
        factor:ftranCall(rhs_dense)
        error_norm = 0
        for iRow = 0, num_row - 1 do
            error_norm = math.max(math.abs(solution[iRow] - rhs_dense[iRow]), error_norm)
        end
        if dev_run then print(("Dense   FTRAN: %g"):format(error_norm)) end
        if error_norm > 1e-4 then return false end
    end

    if test_sparse_btran then
        -- Sparse BTRAN
        local unit = H.vecNew(num_row, 0)
        unit[iCol] = 1.0
        H.vecClear(rhs_dense)
        for jCol = 0, num_row - 1 do
            H.vecPush(rhs_dense, lp.a_matrix_:computeDot(unit, basic_set[jCol]))
        end
        factor:btranCall(rhs_dense)
        error_norm = 0
        for iRow = 0, num_row - 1 do
            if iRow == iCol then
                error_norm = math.max(math.abs(1 - rhs_dense[iRow]), error_norm)
            else
                error_norm = math.max(math.abs(rhs_dense[iRow]), error_norm)
            end
        end
        if dev_run then print(("Sparse  BTRAN: %g"):format(error_norm)) end
        if error_norm > 1e-4 then return false end
    end

    if test_dense_btran then
        -- Dense BTRAN
        H.vecClear(rhs_dense)
        for jCol = 0, num_row - 1 do
            H.vecPush(rhs_dense, lp.a_matrix_:computeDot(solution, basic_set[jCol]))
        end
        factor:btranCall(rhs_dense)
        error_norm = 0
        for iRow = 0, num_row - 1 do
            error_norm = math.max(math.abs(solution[iRow] - rhs_dense[iRow]), error_norm)
        end
        if dev_run then print(("Sparse  BTRAN: %g"):format(error_norm)) end
        if error_norm > 1e-4 then return false end
    end

    return true
end

TEST_CASE("study-factor", "[highs_test_factor]", function()
    -- This case builds its matrix by hand and never touches the Highs class.
    if not (H.HighsSparseMatrix and H.HighsRandom) then
        SKIP("pending: HighsSparseMatrix and HighsRandom (package 1)")
    end
    local dim = 3
    local random = H.HighsRandom.new()
    local epsilon = 1e-9
    local kPivotTolerance = 1e-8
    local kNumericalTroubleTolerance = 1e-7

    local matrix = H.HighsSparseMatrix.new()
    matrix.num_col_ = 6
    matrix.num_row_ = dim
    matrix.start_ = H.vec(0, 2, 4, 6, 8, 10, 12)
    matrix.index_ = H.vec(0, 1, 1, 2, 0, 2, 0, 2, 0, 2, 0, 2)
    local almost_parallel_0 = 1 + epsilon * random:fraction()
    local almost_parallel_1 = 1 + epsilon * random:fraction()
    matrix.value_ = H.vec(1, 1, 1, 1, 1, 1, 1, 1, almost_parallel_0, almost_parallel_1, 1, -1)
    local kParallelTo2 = dim
    local kAlmostParallelTo2 = kParallelTo2 + 1
    local kOrthogonalTo2 = kAlmostParallelTo2 + 1
    local hat_a_q, pi_p, rhs = H.HVector.new(), H.HVector.new(), H.HVector.new()
    hat_a_q:setup(dim)
    pi_p:setup(dim)
    rhs:setup(dim)
    local basis = H.vec(0, 1, 2)
    local factor = H.HFactor.new()
    factor:setup(matrix, basis)

    local update_count
    -- The synthetic clocks for INVERT and the operations in FTRAN and
    -- BTRAN associated with UPDATE are doubles - because they can get
    -- big!
    --
    -- For INVERT the value is HFactor::build_synthetic_tick;
    --
    -- For the operations in FTRAN and BTRAN associated with UPDATE, the
    -- values HVector::synthetic_tick that are calculated for each
    -- individual FTRAN and BTRAN (they are zeroed by calling
    -- HVector::clear) have to be accumulated outside HFactor
    local update_solve_synthetic_tick
    local invert_synthetic_tick
    local illegal_hint = -H.kHighsIInf
    local hint = illegal_hint

    local logging = dev_run -- true

    local function testInvert()
        local solution = H.vec()
        rhs:clear()
        for iCol = 0, dim - 1 do
            local value = random:fraction()
            H.vecPush(solution, value)
            local iVar = basis[iCol]
            if iVar < matrix.num_col_ then
                for iEl = matrix.start_[iVar], matrix.start_[iVar + 1] - 1 do
                    rhs.array[matrix.index_[iEl]] = rhs.array[matrix.index_[iEl]] + matrix.value_[iEl] * value
                end
            else
                rhs.array[iVar - matrix.num_col_] = rhs.array[iVar - matrix.num_col_] + value
            end
        end
        rhs.count = dim
        factor:ftranCall(rhs, 1)
        local error = 0
        for iCol = 0, dim - 1 do
            error = error + math.abs(rhs.array[iCol] - solution[iCol])
        end
        return error
    end

    local function analyseFactor()
        local error = testInvert()
        if logging then
            print(("After update %3d: INVERT error = %1.1e; Ticks: INVERT = %9d; UPDATE solve = %9d"):format(
                update_count, error, invert_synthetic_tick, update_solve_synthetic_tick))
        end
        return error < 1e-10
    end

    local function printBasis(when)
        if not logging then return end
        local entries = {}
        for iRow = 0, dim - 1 do entries[#entries + 1] = tostring(basis[iRow]) end
        print(("%s, basis is [%s]"):format(when, table.concat(entries, ", ")))
    end

    local function invert()
        printBasis("\nBefore INVERT")
        local rank_deficiency = factor:build()
        update_count = 0
        update_solve_synthetic_tick = 0
        invert_synthetic_tick = factor.build_synthetic_tick
        -- If the basis matrix is singular, then the simplex solver
        -- back-tracks to the basis half way through the previous sequence
        -- of updates, and refactors. For now the QP ASM solver should log
        -- an error and fail cleanly
        if rank_deficiency ~= 0 and logging then
            print(("Basis matrix has rank deficiency of %d"):format(rank_deficiency))
        end
        printBasis("After  INVERT")
        if logging then print(("INVERT error = %g\n"):format(testInvert())) end
    end

    local function updateOk(entering_column, leaving_row)
        hat_a_q:clear()
        matrix:collectAj(hat_a_q, entering_column, 1)
        hat_a_q.packFlag = true
        factor:ftranCall(hat_a_q, 1)
        update_solve_synthetic_tick = update_solve_synthetic_tick + hat_a_q.synthetic_tick

        pi_p:clear()
        pi_p.count = 1
        pi_p.index[0] = leaving_row
        pi_p.array[leaving_row] = 1
        pi_p.packFlag = true
        factor:btranCall(pi_p, 1)
        update_solve_synthetic_tick = update_solve_synthetic_tick + pi_p.synthetic_tick

        -- The pivot is e_p^T.B^{-1}.a_q, which can be computed as either
        --
        -- pivot0 = e_p^T.(B^{-1}.a_q) = e_p^T.hat_a_q
        --
        -- pivot1 = (e_p^T.B^{-1}).a_q = pi_p^T.a_q
        local pivot0 = hat_a_q.array[leaving_row]
        local pivot1
        if entering_column < matrix.num_col_ then
            pivot1 = 0
            for iEl = matrix.start_[entering_column], matrix.start_[entering_column + 1] - 1 do
                pivot1 = pivot1 + matrix.value_[iEl] * pi_p.array[matrix.index_[iEl]]
            end
        else
            pivot1 = pi_p.array[entering_column - matrix.num_col_]
        end

        local numerical_trouble = math.abs(pivot0 - pivot1) / math.min(math.abs(pivot0), math.abs(pivot1))
        local bad_pivot = math.abs(pivot0) < kPivotTolerance
        local bad_numerics = bad_pivot or numerical_trouble > kNumericalTroubleTolerance
        if (bad_pivot or bad_numerics) and logging then
            print(("%4s pivot; %4s numerics: pivot0 = %g; pivot1 = %g => numerical_trouble = %g"):format(
                bad_pivot and "Bad " or "Good", bad_numerics and "Bad " or "Good", pivot0, pivot1, numerical_trouble))
        end

        -- Bad pivots should be avoided by tolerances in the ratio test,
        -- but bad numerics can evolve - maybe as a consequence of a
        -- sequence of poor (but not bad) pivots
        --
        -- I'd hoped that by bringing in a near-parallel column I'd be able to
        -- illustrate the bad numerics
        --
        -- If bad numerics are detected after at least one update has
        -- been performed, the simplex solver rejects the basis change
        -- and reinverts the basis in the hope that the numerical
        -- clean-up leads to better behaviour
        update_count = update_count + 1
        -- Because leaving_row is not const in HFactor::update
        local pass_leaving_row = leaving_row
        hint = factor:update(hat_a_q, pi_p, pass_leaving_row, hint)
        -- hint is no longer used in HiGHS, since it no longer uses Qi's
        -- experimental simplex update schemes that forced inversion
        -- from within HFactor::update
        --
        -- In the simplex solvers, decisions to refactor on numerical or
        -- efficiency grounds are taken in the simplex solver based on
        -- tests that are illustrated above in updateOk
        assert(hint == illegal_hint)
        basis[leaving_row] = entering_column
        return analyseFactor()
    end

    local function replaceStructurals()
        -- Have to introduce logicals in this order to avoid singularity
        for iRow = dim - 1, 0, -1 do
            REQUIRE(updateOk(matrix.num_col_ + iRow, iRow))
        end
    end

    local function replaceLogicals()
        for iRow = 0, dim - 1 do REQUIRE(updateOk(iRow, iRow)) end
    end

    local function heading(text)
        if logging then
            local rule = ("="):rep(#text + 2)
            print(("\n%s\n %s\n%s"):format(rule, text, rule))
        end
    end
    invert()

    replaceStructurals()
    replaceLogicals()
    replaceStructurals()
    replaceLogicals()

    if update_solve_synthetic_tick > invert_synthetic_tick then invert() end

    local ok_basis = H.vecCopy(basis)
    -- Column kParallelTo2 is the same as column 2, so replacing column
    -- 0 (or 1) - basis entry 2 (or 1) by kParallelTo2 yields a singular
    -- matrix
    local text = "Introducing an exactly parallel column so the basis matrix is exactly singular"
    local pivot_row = 2
    assert(basis[pivot_row] ~= 2)
    heading(text)
    REQUIRE(not updateOk(kParallelTo2, pivot_row))

    -- Note that the zero pivot doesn't cause a NaN since the it
    -- corresponds to a RHS entry of 0 (due to the basis matrix having
    -- no entries in row 2) hence the zero pivot is skipped. There's a
    -- meaningful INVERT error because the singular system has a
    -- non-unique solution.
    --
    -- Factor the singular basis
    invert()
    -- After INVERT, basis is [3, 1, 8], where the 8 is the identity
    -- column variable replacing column 2 to ensure non-singularity
    --
    -- Recover the non-singular basis [2, 1, 0]
    -- (basis = ok_basis, into the vector the factor points to)
    for iRow = 0, ok_basis.n - 1 do basis[iRow] = ok_basis[iRow] end
    invert()
    -- After INVERT the basis is [0, 1, 2]

    -- Column kAlmostParallelTo2 is almost the same as column 2, so
    -- replacing column 0 (or 1) - basis entry 0 (or 1) by kAlmostParallelTo2
    -- yields an ill-conditioned matrix
    text = "Introducing a near-parallel column so the basis matrix is near singular"
    pivot_row = 0
    assert(basis[pivot_row] ~= 2)
    heading(text)
    REQUIRE(not updateOk(kAlmostParallelTo2, pivot_row))

    -- Column kOrthogonalTo2 is orthogonal to column 2 of the matrix, so
    -- using it to replace kAlmostParallelTo2 makes the basis matrix
    -- well-conditioned again. This is usually reflected in the updated
    -- invertible representaiton, since the Forrest-Tomlin update in
    -- HiGHS is numerically stable: well, not numerically unstable...
    text = "Introducing a orthogonal column so the basis matrix is well conditioned"
    heading(text)
    REQUIRE(updateOk(kOrthogonalTo2, pivot_row))
end)
