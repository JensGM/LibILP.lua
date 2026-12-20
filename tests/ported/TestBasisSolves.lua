-- Ported from check/TestBasisSolves.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus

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

-- solution_num_nz is a HighsInt* in the original: here the number itself, nil for NULL
local function GetBasisSolvesSolutionNzOk(numRow, pass_solution_vector, solution_num_nz, solution_indices)
    if solution_num_nz == nil then return true end
    local solution_vector = H.vec()
    H.vecResize(solution_vector, numRow)
    local solution_nz_ok = true
    for row = 0, numRow - 1 do
        solution_vector[row] = pass_solution_vector[row]
    end
    -- Check that the indexed entries are nonzero
    for ix = 0, solution_num_nz - 1 do
        local row = solution_indices[ix]
        if solution_vector[row] == 0 then
            solution_nz_ok = false
        else
            solution_vector[row] = 0
        end
    end
    -- Solution should now be zero
    for row = 0, numRow - 1 do
        if solution_vector[row] ~= 0 then
            solution_nz_ok = false
        end
    end
    return solution_nz_ok
end

-- transpose = false by default in the original
local function GetBasisSolvesCheckSolution(lp, basic_variables, rhs, solution, transpose)
    local residual_tolerance = 1e-8
    local residual_norm = 0
    if transpose then
        for k = 0, lp.num_row_ - 1 do
            local residual = 0
            local var = basic_variables[k]
            if var < 0 then
                local row = -(1 + var)
                residual = math.abs(rhs[k] - solution[row])
                -- (a residual above residual_tolerance is reported here under dev_run)
            else
                local col = var
                for el = lp.a_matrix_.start_[col], lp.a_matrix_.start_[col + 1] - 1 do
                    local row = lp.a_matrix_.index_[el]
                    residual = residual + lp.a_matrix_.value_[el] * solution[row]
                end
                residual = math.abs(rhs[k] - residual)
                -- (a residual above residual_tolerance is reported here under dev_run)
            end
            residual_norm = residual_norm + residual
        end
    else
        local basis_matrix_times_solution = H.vec()
        H.vecAssign(basis_matrix_times_solution, lp.num_row_, 0)
        for k = 0, lp.num_row_ - 1 do
            local var = basic_variables[k]
            if var < 0 then
                local row = -(1 + var)
                basis_matrix_times_solution[row] = basis_matrix_times_solution[row] + solution[k]
            else
                local col = var
                for el = lp.a_matrix_.start_[col], lp.a_matrix_.start_[col + 1] - 1 do
                    local row = lp.a_matrix_.index_[el]
                    basis_matrix_times_solution[row] = basis_matrix_times_solution[row] +
                        lp.a_matrix_.value_[el] * solution[k]
                end
            end
        end
        for k = 0, lp.num_row_ - 1 do
            local residual = math.abs(rhs[k] - basis_matrix_times_solution[k])
            -- (a residual above residual_tolerance is reported here under dev_run)
            residual_norm = residual_norm + residual
        end
    end
    return residual_norm
end

-- transpose = false by default in the original
local function GetBasisSolvesFormRHS(lp, basic_variables, solution, rhs, transpose)
    if transpose then
        for k = 0, lp.num_row_ - 1 do
            rhs[k] = 0
            local var = basic_variables[k]
            if var < 0 then
                local row = -(1 + var)
                rhs[k] = solution[row]
            else
                local col = var
                for el = lp.a_matrix_.start_[col], lp.a_matrix_.start_[col + 1] - 1 do
                    local row = lp.a_matrix_.index_[el]
                    rhs[k] = rhs[k] + lp.a_matrix_.value_[el] * solution[row]
                end
            end
        end
    else
        for k = 0, lp.num_row_ - 1 do rhs[k] = 0 end
        for k = 0, lp.num_row_ - 1 do
            local var = basic_variables[k]
            if var < 0 then
                local row = -(1 + var)
                rhs[row] = rhs[row] + solution[k]
            else
                local col = var
                for el = lp.a_matrix_.start_[col], lp.a_matrix_.start_[col + 1] - 1 do
                    local row = lp.a_matrix_.index_[el]
                    rhs[row] = rhs[row] + lp.a_matrix_.value_[el] * solution[k]
                end
            end
        end
    end
end

local function testBasisSolve(highs)
    local highs_status

    local basic_variables, solution_row_indices, solution_col_indices = H.vec(), H.vec(), H.vec()
    local rhs, known_solution, solution_row, solution_col = H.vec(), H.vec(), H.vec(), H.vec()

    local lp = copy(highs:getLp())
    local numRow = lp.num_row_
    local numCol = lp.num_col_
    H.vecResize(basic_variables, numRow)
    H.vecResize(known_solution, numRow)
    H.vecResize(rhs, numRow)
    H.vecResize(solution_row, numCol)
    H.vecResize(solution_col, numRow)
    H.vecResize(solution_row_indices, numCol)
    H.vecResize(solution_col_indices, numRow)

    local solution_num_nz

    local check_row = 0
    local check_col = 0

    local residual_norm
    local residual_norm_tolerance = 1e-8
    local solution_error_tolerance = 1e-8
    local random = H.HighsRandom.new()

    local basic_col

    highs_status = highs:getBasicVariables(basic_variables)
    REQUIRE(highs_status == HighsStatus.kOk)

    for ix = 0, numRow - 1 do known_solution[ix] = 0 end
    local transpose = true
    local num_ix = 3
    local col
    col = 6
    basic_col = basic_variables[col]
    known_solution[col] = random:fraction()

    if num_ix > 1 then
        col = 15
        basic_col = basic_variables[col]
        known_solution[col] = random:fraction()
    end

    if num_ix > 2 then
        col = 12
        basic_col = basic_variables[col]
        known_solution[col] = random:fraction()
    end

    GetBasisSolvesFormRHS(lp, basic_variables, known_solution, rhs, transpose)
    if transpose then
        highs_status = highs:getBasisTransposeSolve(rhs, solution_col)
    else
        highs_status = highs:getBasisSolve(rhs, solution_col)
    end
    REQUIRE(highs_status == HighsStatus.kOk)
    residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs, solution_col, transpose)
    REQUIRE(math.abs(residual_norm) < residual_norm_tolerance)
    local solution_error_norm = 0
    for ix = 0, numRow - 1 do
        local solution_error = math.abs(known_solution[ix] - solution_col[ix])
        if solution_error > solution_error_tolerance then
            solution_error_norm = solution_error_norm + solution_error
        end
    end

    local max_residual_norm
    local max_k = math.min(numRow, 9)
    local k

    k = 0
    max_residual_norm = 0
    for row = 0, numRow - 1 do
        local var = basic_variables[row]
        if var >= 0 then
            basic_col = var
            for ix = 0, numRow - 1 do rhs[ix] = 0 end
            for el = lp.a_matrix_.start_[basic_col], lp.a_matrix_.start_[basic_col + 1] - 1 do
                rhs[lp.a_matrix_.index_[el]] = lp.a_matrix_.value_[el]
            end

            highs_status, solution_num_nz = highs:getBasisSolve(rhs, solution_col, solution_col_indices)
            REQUIRE(highs_status == HighsStatus.kOk)
            local solution_nz_ok = GetBasisSolvesSolutionNzOk(numRow, solution_col, solution_num_nz,
                solution_col_indices)
            REQUIRE(solution_nz_ok == true)
            residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs, solution_col, false)
            max_residual_norm = math.max(residual_norm, max_residual_norm)
            REQUIRE(math.abs(residual_norm) < residual_norm_tolerance)
            if k < max_k then
                k = k + 1
            else
                k = k * 2
            end
        end
        if k >= numRow then break end
    end

    k = 0
    max_residual_norm = 0
    while true do
        check_row = k
        -- Determine row check_row of B^{-1}
        highs_status, solution_num_nz = highs:getBasisInverseRow(check_row, solution_col, solution_col_indices)
        REQUIRE(highs_status == HighsStatus.kOk)
        local solution_nz_ok = GetBasisSolvesSolutionNzOk(numRow, solution_col, solution_num_nz,
            solution_col_indices)
        REQUIRE(solution_nz_ok == true)
        -- Check solution
        -- Set up RHS as e_{check_row}
        for row = 0, numRow - 1 do rhs[row] = 0 end
        rhs[check_row] = 1
        residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs, solution_col, true)
        max_residual_norm = math.max(residual_norm, max_residual_norm)
        REQUIRE(math.abs(residual_norm) < residual_norm_tolerance)
        if k < max_k then
            k = k + 1
        else
            k = k * 2
        end
        if k >= numRow then break end
    end

    k = 0
    max_residual_norm = 0
    while true do
        check_col = k
        -- Determine col check_col of B^{-1}
        highs_status, solution_num_nz = highs:getBasisInverseCol(check_col, solution_col, solution_col_indices)
        REQUIRE(highs_status == HighsStatus.kOk)
        local solution_nz_ok = GetBasisSolvesSolutionNzOk(numRow, solution_col, solution_num_nz,
            solution_col_indices)
        REQUIRE(solution_nz_ok == true)
        -- Check solution
        -- Set up RHS as e_{check_col}
        for row = 0, numRow - 1 do rhs[row] = 0 end
        rhs[check_col] = 1
        residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs, solution_col, false)
        max_residual_norm = math.max(residual_norm, max_residual_norm)
        REQUIRE(math.abs(residual_norm) < residual_norm_tolerance)
        if k < max_k then
            k = k + 1
        else
            k = k * 2
        end
        if k >= numRow then break end
    end

    k = 0
    max_residual_norm = 0
    while true do
        for row = 0, numRow - 1 do rhs[row] = random:fraction() end
        highs_status = highs:getBasisSolve(rhs, solution_col)
        REQUIRE(highs_status == HighsStatus.kOk)
        -- Check solution
        residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs, solution_col, false)
        max_residual_norm = math.max(residual_norm, max_residual_norm)
        REQUIRE(math.abs(residual_norm) < residual_norm_tolerance)
        if k < max_k then
            k = k + 1
        else
            k = k * 2
        end
        if k >= numRow then break end
    end

    k = 0
    max_residual_norm = 0
    while true do
        for row = 0, numRow - 1 do rhs[row] = random:fraction() end
        highs_status = highs:getBasisTransposeSolve(rhs, solution_col)
        REQUIRE(highs_status == HighsStatus.kOk)
        -- Check solution
        residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs, solution_col, true)
        max_residual_norm = math.max(residual_norm, max_residual_norm)
        REQUIRE(math.abs(residual_norm) < residual_norm_tolerance)
        if k < max_k then
            k = k + 1
        else
            k = k * 2
        end
        if k >= numRow then break end
    end

    k = 0
    max_residual_norm = 0
    max_k = math.min(numRow, 9)
    while true do
        check_row = k
        highs_status, solution_num_nz = highs:getReducedRow(check_row, solution_row, solution_row_indices)
        REQUIRE(highs_status == HighsStatus.kOk)
        local solution_nz_ok = GetBasisSolvesSolutionNzOk(numCol, solution_row, solution_num_nz,
            solution_row_indices)
        REQUIRE(solution_nz_ok == true)
        if k < max_k then
            k = k + 1
        else
            k = k * 2
        end
        if k >= numRow then break end
    end

    k = 0
    max_residual_norm = 0
    max_k = math.min(numCol, 9)
    while true do
        check_col = k
        highs_status, solution_num_nz = highs:getReducedColumn(check_col, solution_col, solution_col_indices)
        REQUIRE(highs_status == HighsStatus.kOk)
        -- Check solution
        for row = 0, numRow - 1 do rhs[row] = 0 end
        for el = lp.a_matrix_.start_[check_col], lp.a_matrix_.start_[check_col + 1] - 1 do
            rhs[lp.a_matrix_.index_[el]] = lp.a_matrix_.value_[el]
        end
        residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs, solution_col, false)
        max_residual_norm = math.max(residual_norm, max_residual_norm)
        REQUIRE(math.abs(residual_norm) < residual_norm_tolerance)
        if k < max_k then
            k = k + 1
        else
            k = k * 2
        end
        if k >= numCol then break end
    end
end

-- No commas in test case name.
TEST_CASE("Basis-solves", "[highs_basis_solves]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename
    filename = "tests/instances/chip.mps"
    filename = "tests/instances/avgas.mps"
    filename = "tests/instances/adlittle.mps"
    --  filename = "tests/instances/25fv47.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    local basic_variables = H.vec()
    local rhs, solution_row, solution_col = H.vec(), H.vec(), H.vec()
    H.vecResize(basic_variables, 1)
    H.vecResize(rhs, 1)
    H.vecResize(solution_row, 1)
    H.vecResize(solution_col, 1)

    local highs_status

    -- Read the LP given by filename
    highs_status = highs:readModel(filename)
    REQUIRE(highs_status == HighsStatus.kOk)

    highs_status = highs:writeModel("")
    REQUIRE(highs_status == HighsStatus.kOk)

    local numRow = highs:getNumRow()
    local numCol = highs:getNumCol()
    H.vecResize(basic_variables, numRow)
    H.vecResize(rhs, numRow)
    H.vecResize(solution_row, numCol)
    H.vecResize(solution_col, numRow)

    -- Check the NULL pointer trap for RHS
    highs_status = highs:getBasisSolve(nil, solution_col)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getBasisSolve(nil, solution_col)
    REQUIRE(highs_status == HighsStatus.kError)

    -- Check the NULL pointer trap for the basic variables
    highs_status = highs:getBasicVariables(nil)
    REQUIRE(highs_status == HighsStatus.kError)

    -- Check the NULL pointer trap for the solution vector
    highs_status = highs:getBasisInverseRow(0, nil)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getBasisInverseCol(0, nil)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getBasisSolve(rhs, nil)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getBasisTransposeSolve(rhs, nil)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getReducedRow(0, nil)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getReducedColumn(0, nil)
    REQUIRE(highs_status == HighsStatus.kError)

    -- Check the indexing traps
    highs_status = highs:getBasisInverseRow(-1, solution_col)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getBasisInverseRow(numRow, solution_col)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getBasisInverseCol(-1, solution_col)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getBasisInverseCol(numCol, solution_col)
    REQUIRE(highs_status == HighsStatus.kError)

    -- Check the no INVERSE traps - these should all work, as the first should
    -- force inversion!!!
    highs_status = highs:getBasicVariables(basic_variables)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getBasisInverseRow(0, solution_col)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getBasisInverseCol(0, solution_col)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getBasisSolve(rhs, solution_col)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getBasisTransposeSolve(rhs, solution_col)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getReducedRow(0, solution_row)
    REQUIRE(highs_status == HighsStatus.kError)

    highs_status = highs:getReducedColumn(0, solution_col)
    REQUIRE(highs_status == HighsStatus.kError)

    -- Solve and perform numerical tests
    highs_status = highs:run()
    REQUIRE(highs_status == HighsStatus.kOk)

    testBasisSolve(highs)

    -- Save the optimal basis and clear the model
    local basis = copy(highs:getBasis())

    highs:clearModel()

    -- Read the LP given by filename
    highs:readModel(filename)

    -- Load the optimal basis
    highs_status = highs:setBasis(basis)
    REQUIRE(highs_status == HighsStatus.kOk)

    testBasisSolve(highs)

    -- Solve
    highs:run()
    REQUIRE(highs:getInfo().simplex_iteration_count == 0)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("Kappa", "[highs_basis_solves]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- chip optimal basis matrix is B=[1, 2; 1, 4] with
    --
    -- ||B||_1=6; ||B^{-1}||_1=5/2 so kappa_1 = 15
    --
    -- ||B||_2=4.56; ||B^{-1}||_inf=2.355 so kappa_inf = 10.9
    --
    -- ||B||_inf=6; ||B^{-1}||_inf=5/2 so kappa_inf = 15
    --
    local chip_kappa = 15

    local model
    model = "chip"
    -- model = "avgas"
    -- model = "adlittle"
    local filename = "tests/instances/" .. model .. ".mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    -- Read the LP given by filename
    highs:readModel(filename)

    -- getKappa(double& kappa, exact = false, report = false): kappa is the second return value
    local kappa
    local kappa_status
    kappa_status, kappa = highs:getKappa()
    REQUIRE(kappa_status == HighsStatus.kError)

    highs:run()

    kappa_status, kappa = highs:getKappa()
    REQUIRE(kappa_status == HighsStatus.kOk)

    if model == "chip" then REQUIRE(math.abs(kappa - chip_kappa) < 1e-4) end

    highs:clearModel()

    local test_mip = true
    if test_mip then
        model = "flugpl"
        filename = "tests/instances/" .. model .. ".mps"
        highs:readModel(filename)
        highs:run()
        kappa_status, kappa = highs:getKappa()
        REQUIRE(kappa_status == HighsStatus.kError)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("2913", "[highs_basis_solves]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "2913"
    os.execute("mkdir -p tests/tmp")
    local basis_file = "tests/tmp/" .. test_name .. ".bas"

    local return_status
    local model_file = "tests/instances/adlittle.mps"

    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    h:readModel(model_file)
    h:setOptionValue("solver", H.kIpmString)
    h:setOptionValue("run_crossover", H.kHighsOffString)
    h:run()
    local basis = h:getBasis()
    REQUIRE(not basis.valid)
    REQUIRE(h:writeBasis(basis_file) == HighsStatus.kWarning)

    h:setOptionValue("solver", H.kSimplexString)
    h:setOptionValue("simplex_strategy", 1)
    h:run()
    REQUIRE(basis.valid)
    REQUIRE(h:writeBasis(basis_file) == HighsStatus.kOk)

    local simplex_iteration_count0 = h:getInfo().simplex_iteration_count

    -- Change constraint 1 to force simplex iteration(s) when starting
    -- from saved basis
    local row1_value = h:getSolution().row_value[1]
    local row1_lower = h:getLp().row_lower_[1]
    local row1_upper = h:getLp().row_upper_[1]
    REQUIRE(row1_value == 52.6)
    REQUIRE(row1_upper == 52.6)
    h:changeRowBounds(1, row1_lower - 1, row1_upper - 1)

    for simplex_strategy = H.kSimplexStrategyMin, H.kSimplexStrategyMax do
        h:setOptionValue("simplex_strategy", simplex_strategy)
        h:clearSolver()
        REQUIRE(h:readBasis(basis_file) == HighsStatus.kOk)
        h:run()
        REQUIRE(h:getInfo().simplex_iteration_count < simplex_iteration_count0)
    end

    os.remove(basis_file)
    Highs.resetThreadScheduler(true)
end)
