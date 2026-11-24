-- Ported from check/TestSemiVariables.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsModel = H.HighsModel
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsVarType = H.HighsVarType
local ObjSense = H.ObjSense
local MatrixFormat = H.MatrixFormat
local kHighsInf = H.kHighsInf

local inf = kHighsInf
local dev_run = false
local double_equal_tolerance = 1e-5
-- (nil until HighsVarType is ported: the cases are skipped until then)
local continuous = HighsVarType and HighsVarType.kContinuous
local semi_continuous = HighsVarType and HighsVarType.kSemiContinuous
local semi_integer = HighsVarType and HighsVarType.kSemiInteger

-- (defined after the cases that use it in the original)
local function semiModel0(lp)
    lp.num_col_ = 4
    lp.num_row_ = 4
    lp.col_cost_ = H.vec(1, 2, -1, -3)
    lp.col_lower_ = H.vec(0, 0, 1.1, 0)
    lp.col_upper_ = H.vec(inf, inf, inf, inf)
    lp.row_lower_ = H.vec(-inf, 0, 0, 0.5)
    lp.row_upper_ = H.vec(5, inf, inf, inf)
    lp.a_matrix_.start_ = H.vec(0, 3, 6, 7, 8)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2, 3, 3)
    lp.a_matrix_.value_ = H.vec(1, 2, -1, 1, -1, 3, 1, 1)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.sense_ = ObjSense.kMaximize
    lp.integrality_ = H.vec(continuous, continuous, semi_continuous, continuous)
end

TEST_CASE("semi-variable-model", "[highs_test_semi_variables]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    local info = highs:getInfo()
    local return_status
    local optimal_objective_function_value
    highs:setOptionValue("output_flag", dev_run)
    local model = HighsModel.new()
    local lp = model.lp_
    semiModel0(lp)
    local semi_col = 2
    local semi_col_cost = -4.0
    local semi_col_lower = lp.col_lower_[semi_col]
    local semi_col_upper = lp.col_upper_[semi_col]
    lp.col_cost_[semi_col] = semi_col_cost
    lp.model_name_ = "semi-variable-model"
    optimal_objective_function_value = 6.83333
    -- Legal to have infinite upper bounds on semi-variables
    lp.col_upper_[semi_col] = inf
    return_status = highs:passModel(model)
    REQUIRE(return_status == HighsStatus.kOk)

    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(not highs:getLp():hasMods())
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)

    -- Remove the semi-condition and resolve - not the same as relaxation
    highs:changeColIntegrality(semi_col, continuous)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(not highs:getLp():hasMods())
    optimal_objective_function_value = 3.93333
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)

    -- Restore the semi-condition, change the cost and resolve
    highs:changeColIntegrality(semi_col, semi_continuous)
    highs:changeColCost(semi_col, -0.1)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(not highs:getLp():hasMods())
    optimal_objective_function_value = 8.22333
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)

    -- Fix the variable at zero and resolve
    highs:changeColBounds(semi_col, 0, 0)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(not highs:getLp():hasMods())
    optimal_objective_function_value = 6.83333
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)

    -- Change to semi-integer, restore the bounds and resolve
    highs:changeColIntegrality(semi_col, semi_integer)
    highs:changeColBounds(semi_col, semi_col_lower, semi_col_upper)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(not highs:getLp():hasMods())
    optimal_objective_function_value = 8.13333
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)

    -- Ensure that a user solution is handled properly
    local sol = H.HighsSolution.new()
    sol.col_value = H.vec(0, 0, 0.5, 0)
    highs:setSolution(sol)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(not highs:getLp():hasMods())
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("semi-variable-lower-bound", "[highs_test_semi_variables]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local optimal_relaxation_objective_function_value = 7.83333
    local optimal_semi_continuous_objective_function_value = 7.23333
    local optimal_objective_function_value
    local highs = Highs.new()
    local info = highs:getInfo()
    highs:setOptionValue("output_flag", dev_run)
    local lp = HighsLp.new()
    semiModel0(lp)
    local semi_col = 2
    local semi_col_cost = -1.0
    local semi_col_lower = lp.col_lower_[semi_col]
    lp.col_cost_[semi_col] = semi_col_cost
    -- Force relaxation directly
    lp.col_lower_[semi_col] = 0
    lp.integrality_[semi_col] = continuous
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)

    REQUIRE(highs:run() == HighsStatus.kOk)

    optimal_objective_function_value =
        optimal_relaxation_objective_function_value
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)

    -- Restore the semi-continuous variable
    lp.col_lower_[semi_col] = semi_col_lower
    lp.integrality_[semi_col] = semi_continuous
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)

    REQUIRE(highs:run() == HighsStatus.kOk)
    optimal_objective_function_value =
        optimal_semi_continuous_objective_function_value
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)

    -- Now solve the relaxation
    highs:setOptionValue("solve_relaxation", true)
    REQUIRE(highs:run() == HighsStatus.kOk)
    optimal_objective_function_value =
        optimal_relaxation_objective_function_value
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)
    -- Check that the lower bound of the semi-variable has been restored
    REQUIRE(highs:getLp().col_lower_[semi_col] == semi_col_lower)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("semi-variable-upper-bound", "[highs_test_semi_variables]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(1, 2)
    lp.col_lower_ = H.vec(1, 0)
    lp.col_upper_ = H.vec(inf, 1)
    lp.sense_ = ObjSense.kMaximize
    lp.integrality_ = H.vec(HighsVarType.kSemiContinuous, HighsVarType.kContinuous)

    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)

    -- Problem is unbounded due to infinite upper bound on x0, so
    -- modified upper bound is active in solution, and run returns error
    REQUIRE(highs:run() == HighsStatus.kError)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kSolveError)

    local lower = H.kMaxSemiVariableUpper
    local upper = inf
    REQUIRE(highs:changeColBounds(0, lower, upper) == HighsStatus.kOk)
    -- Problem is still unbounded due to infinite upper bound on x0, but
    -- lower bound is too large to set modified upper bound, so run
    -- returns error
    REQUIRE(highs:run() == HighsStatus.kError)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kSolveError)

    lower = 1
    upper = inf
    REQUIRE(highs:changeColBounds(0, lower, upper) == HighsStatus.kOk)
    local coeff = 1e6
    local index = H.vec(0, 1)
    local value = H.vec(-1, coeff)
    REQUIRE(highs:addRow(0, 0, 2, index, value) ==
        HighsStatus.kOk)
    -- Problem is no longer unbounded due to equation linking the
    -- semi-variable to the continuous variable. However, optimal value
    -- of semi-variable should be 1e6, so it is active at the modified upper
    -- bound.
    REQUIRE(highs:run() == HighsStatus.kError)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kSolveError)

    local iRow = 0
    local iCol = 1
    coeff = coeff / 20
    highs:changeCoeff(iRow, iCol, coeff)
    -- Problem is no longer unbounded due to equation linking the
    -- semi-variable to the continuous variable. However, modified coefficient
    -- means that the optimal value of semi-variable is 1e4, so
    -- problem is solved OK
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("semi-variable-file", "[highs_test_semi_variables]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    local info = highs:getInfo()
    local optimal_objective_function_value
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local model = ""
    local model_file
    -- Solve the same semi-continuous model from MPS and .lp files
    model = "semi-continuous"
    optimal_objective_function_value = 8.22333
    model_file = "tests/instances/" .. model .. ".mps"
    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)
    model_file = "tests/instances/" .. model .. ".lp"
    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)
    -- Solve the same semi-integer model from MPS and .lp files
    model = "semi-integer"
    optimal_objective_function_value = 8.13333
    model_file = "tests/instances/" .. model .. ".mps"
    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)
    model_file = "tests/instances/" .. model .. ".lp"
    REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    REQUIRE(highs:run() == HighsStatus.kOk)
    REQUIRE(math.abs(info.objective_function_value -
        optimal_objective_function_value) < double_equal_tolerance)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("semi-variable-inconsistent-bounds", "[highs_test_semi_variables]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 1
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(1)
    lp.col_lower_ = H.vec(1)
    lp.col_upper_ = H.vec(-1)
    lp.a_matrix_.start_ = H.vec(0, 0)
    lp.integrality_ = H.vec(semi_continuous)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:passModel(lp)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(highs:getSolution().col_value[0] == 0)
    -- Ensure that inconsistent bounds with negative lower are still
    -- accepted
    lp.col_lower_[0] = -1
    lp.col_upper_[0] = -2
    highs:passModel(lp)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
    REQUIRE(highs:getSolution().col_value[0] == 0)
    -- Ensure that continuous variables with inconsistent bounds yield
    -- infeasibility
    highs:setOptionValue("solve_relaxation", true)
    highs:passModel(lp)
    highs:run()
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("semi-variable-inf-upper", "[highs_test_semi_variables]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/semi-variable-inf-upper"
    local test_mps = test_name .. ".mps"
    -- Introduced due to a semi-variable possibly having an infinite
    -- upper bound that needs to be written to MPS in order to define
    -- variable type
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local model = HighsModel.new()
    local lp = model.lp_
    semiModel0(lp)
    highs:passModel(lp)
    highs:run()
    local obj0 = highs:getObjectiveValue()

    -- now write out to MPS and load again
    highs:writeModel(test_mps)
    highs:readModel(test_mps)
    highs:run()
    local obj1 = highs:getObjectiveValue()
    REQUIRE(obj0 == obj1)
    os.remove(test_mps)

    highs:resetThreadScheduler(true)
end)

TEST_CASE("semi-variable-fixed-write", "[highs_test_semi_variables]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- A semi-variable with equal lower and upper bounds was written to
    -- MPS as FX, so the zero value was lost when the file was read back
    os.execute("mkdir -p tests/tmp")
    local test_name = "tests/tmp/semi-variable-fixed-write"
    local extensions = H.vec(".mps", ".lp")
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(1, 1)
    lp.col_lower_ = H.vec(2, 3)
    lp.col_upper_ = H.vec(2, 3)
    lp.row_lower_ = H.vec(-inf)
    lp.row_upper_ = H.vec(10)
    lp.a_matrix_.start_ = H.vec(0, 1, 2)
    lp.a_matrix_.index_ = H.vec(0, 0)
    lp.a_matrix_.value_ = H.vec(1, 1)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.integrality_ = H.vec(semi_continuous, semi_integer)
    lp.col_names_ = H.vec("sc", "si")
    lp.row_names_ = H.vec("r")
    for iExtension = 0, extensions.n - 1 do
        local extension = extensions[iExtension]
        local test_file = test_name .. extension
        local highs = Highs.new()
        highs:setOptionValue("output_flag", dev_run)
        REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
        REQUIRE(highs:run() == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
        REQUIRE(highs:getObjectiveValue() == 0)

        REQUIRE(highs:writeModel(test_file) == HighsStatus.kOk)
        REQUIRE(highs:readModel(test_file) == HighsStatus.kOk)
        local read_lp = highs:getLp()
        REQUIRE(H.vecEqual(read_lp.integrality_, lp.integrality_))
        REQUIRE(H.vecEqual(read_lp.col_lower_, lp.col_lower_))
        REQUIRE(H.vecEqual(read_lp.col_upper_, lp.col_upper_))
        REQUIRE(highs:run() == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
        REQUIRE(highs:getObjectiveValue() == 0)
        os.remove(test_file)

        highs:resetThreadScheduler(true)
    end
end)

TEST_CASE("3015", "[highs_test_semi_variables]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename
    filename = "tests/instances/3015.mps"
    local optimal_objective_value = -1407973.679417
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    -- Disable Fourier-Motzkin presolve so that the semi-variable
    -- infeasibility is still triggered with default mip_feasibility_tolerance
    highs:setOptionValue("presolve_rule_off", 2 ^ H.kPresolveRuleFourierMotzkin) -- 1 << kPresolveRuleFourierMotzkin
    highs:readModel(filename)
    local status = highs:run()
    REQUIRE(status == HighsStatus.kError)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kSolveError)

    REQUIRE(highs:setOptionValue("mip_feasibility_tolerance", 7e-08) ==
        HighsStatus.kOk)
    status = highs:run()
    local objective_value = highs:getObjectiveValue()
    local abs_gap = math.abs(objective_value - optimal_objective_value)
    local rel_gap = abs_gap / math.abs(optimal_objective_value)
    REQUIRE(rel_gap < 1e-4)
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)

    highs:resetThreadScheduler(true)
end)
