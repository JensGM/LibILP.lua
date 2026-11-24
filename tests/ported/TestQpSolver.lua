-- Ported from check/TestQpSolver.cpp, HiGHS 1.16.0. MIT licence.
--
-- The original has one case that is commented out ("issue-2894"); it is kept
-- here the same way, as a comment.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsModel = H.HighsModel
local HighsLp = H.HighsLp
local HighsHessian = H.HighsHessian
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsVarType = H.HighsVarType
local HessianFormat = H.HessianFormat
local MatrixFormat = H.MatrixFormat
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf

local dev_run = false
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

local function unboundedStatus(solver)
    return solver == H.kQpAsmString and HighsModelStatus.kUnbounded
        or HighsModelStatus.kUnboundedOrInfeasible
end

local function okValueDifference(v_test, v_true)
    local difference = math.abs(v_test - v_true) / math.max(1.0, math.abs(v_true))
    return difference < double_equal_tolerance
end

local function testPrimalDualObjective(h, required_objective_function_value)
    local info = h:getInfo()
    local objective_function_value = info.objective_function_value
    local solution = h:getSolution()
    local alt_objective_function_value =
        h:getModel():objectiveValue(solution.col_value)
    local return_status, dual_objective_function_value = h:getDualObjectiveValue()
    REQUIRE(return_status ==
        HighsStatus.kOk)
    local alt_objective_function_value_error =
        math.abs(objective_function_value - alt_objective_function_value)
    REQUIRE(okValueDifference(objective_function_value,
        required_objective_function_value))
    REQUIRE(okValueDifference(dual_objective_function_value,
        required_objective_function_value))
    REQUIRE(okValueDifference(alt_objective_function_value,
        required_objective_function_value))
    local _, optimality_tolerance = h:getOptionValue("optimality_tolerance")
    REQUIRE(math.abs(info.primal_dual_objective_error) < optimality_tolerance)
end

TEST_CASE("qp-unbounded", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local filename
    filename = "tests/instances/qpunbounded.lp"
    -- Maximize
    --  obj: x2 + [ - x1^2 ]/2
    -- Bounds
    --  0 <= x1 <= 40
    -- End
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:readModel(filename) == HighsStatus.kOk)

    local solvers = getSolvers()
    for k = 0, 1 do
        for iSolver = 0, solvers.n - 1 do
            local solver = solvers[iSolver]
            highs:setOptionValue("solver", solver)
            REQUIRE(highs:run() == HighsStatus.kOk)
            REQUIRE(highs:getModelStatus() == unboundedStatus(solver))
            -- Test the oracle Hessian
            highs:setOptionValue("test_qp_oracle", true)
            REQUIRE(highs:run() == HighsStatus.kOk)
            REQUIRE(highs:getModelStatus() == unboundedStatus(solver))
            highs:setOptionValue("test_qp_oracle", false)
        end
        -- Now flip the cost and bounds of x2 (which has index 0 since it
        -- appears first in LP file objective) for code coverage
        REQUIRE(highs:changeColCost(0, -highs:getLp().col_cost_[0]) ==
            HighsStatus.kOk)
        REQUIRE(highs:changeColBounds(0, -highs:getLp().col_upper_[0],
            -highs:getLp().col_lower_[0]) ==
            HighsStatus.kOk)
        highs:clearSolver()
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("qp-infeasible", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local filename
    filename = "tests/instances/qpinfeasible.lp"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:readModel(filename) == HighsStatus.kOk)

    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        highs:setOptionValue("solver", solver)
        REQUIRE(highs:run() == HighsStatus.kOk)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kInfeasible)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("qpsolver", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    os.execute("mkdir -p tests/tmp")
    local test_name = "qpsolver"
    local required_objective_function_value
    local required_x0
    local required_x1
    local required_x2
    local filename

    local required_col_dual0 = 0
    local required_col_dual1 = 0
    local required_row_dual0 = 0.8
    local required_row_dual1 = 0

    -- At the optimal solution g-Qx = [0.8, -1.6] with only constraint 0
    -- active. It has normal [1, -2], so dual of 0.8 is correct

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        highs:setOptionValue("solver", solver)
        local info = highs:getInfo()
        local solution = highs:getSolution()
        -- (const double& objective_function_value = info.objective_function_value
        -- in the original: only printed, under dev_run)

        filename = "tests/instances/qptestnw.lp"
        required_objective_function_value = -6.45
        required_x0 = 1.4
        required_x1 = 1.7

        local return_status = highs:readModel(filename)
        REQUIRE(return_status == HighsStatus.kOk)

        -- Zero the QP regularization so "true" solution is obtained
        REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
            HighsStatus.kOk)

        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        testPrimalDualObjective(highs, required_objective_function_value)

        REQUIRE(math.abs(solution.col_value[0] - required_x0) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_value[1] - required_x1) < double_equal_tolerance)

        REQUIRE(math.abs(solution.col_dual[0] - required_col_dual0) <
            double_equal_tolerance)
        REQUIRE(math.abs(solution.col_dual[1] - required_col_dual1) <
            double_equal_tolerance)
        REQUIRE(math.abs(solution.row_dual[0] - required_row_dual0) <
            double_equal_tolerance)
        REQUIRE(math.abs(solution.row_dual[1] - required_row_dual1) <
            double_equal_tolerance)
        REQUIRE(math.abs(solution.row_dual[1] - required_row_dual1) <
            double_equal_tolerance)

        if dev_run then highs:writeSolution("", 1) end

        -- Check with qjh.mps
        filename = "tests/instances/qjh.mps"
        required_objective_function_value = -5.25
        required_x0 = 0.5
        required_x1 = 5.0
        required_x2 = 1.5

        return_status = highs:readModel(filename)
        REQUIRE(return_status == HighsStatus.kOk)

        -- Zero the QP regularization so "true" solution is obtained
        REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
            HighsStatus.kOk)

        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        testPrimalDualObjective(highs, required_objective_function_value)

        REQUIRE(math.abs(solution.col_value[0] - required_x0) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_value[1] - required_x1) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_value[2] - required_x2) < double_equal_tolerance)
        REQUIRE(return_status == HighsStatus.kOk)

        -- Test writeModel by writing out qjh.mps...
        filename = "tests/tmp/" .. test_name .. ".mps"
        highs:writeModel(filename)

        -- ... and reading it in again
        return_status = highs:readModel(filename)
        REQUIRE(return_status == HighsStatus.kOk)

        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        testPrimalDualObjective(highs, required_objective_function_value)

        REQUIRE(math.abs(solution.col_value[0] - required_x0) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_value[1] - required_x1) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_value[2] - required_x2) < double_equal_tolerance)
        os.remove(filename)

        -- Test that attempting to solve MIQP yields error
        highs:setOptionValue("solve_relaxation", false)
        local num_col = highs:getNumCol()
        local integrality = H.vec()
        H.vecAssign(integrality, num_col, HighsVarType.kInteger)
        REQUIRE(highs:changeColsIntegrality(0, num_col - 1, integrality) ==
            HighsStatus.kOk)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kError)

        -- Test that attempting to solve MIQP relaxation is OK
        highs:setOptionValue("solve_relaxation", true)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-qod", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local return_status
    local model_status
    local required_objective_function_value
    local required_x0
    local required_x1

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        local local_model = HighsModel.new()
        local lp = local_model.lp_
        local hessian = local_model.hessian_

        -- Oscar's edge case
        --
        -- min 1/4 + x^2 + x = 1/4 + x(x + 1)
        --
        -- x* = -1/2; f* = 0

        lp.model_name_ = "qod"
        lp.num_col_ = 1
        lp.num_row_ = 0
        lp.col_cost_ = H.vec(1.0)
        lp.col_lower_ = H.vec(-inf)
        lp.col_upper_ = H.vec(inf)
        lp.sense_ = ObjSense.kMinimize
        lp.offset_ = 0.25
        hessian.dim_ = lp.num_col_
        hessian.start_ = H.vec(0, 1)
        hessian.index_ = H.vec(0)
        hessian.value_ = H.vec(2.0)

        local info = highs:getInfo()
        local solution = highs:getSolution()
        -- const double& objective_function_value = info.objective_function_value
        -- in the original: a reference, so it is read as
        -- info.objective_function_value below

        return_status = highs:passModel(local_model)
        REQUIRE(return_status == HighsStatus.kOk)
        if dev_run then highs:writeModel("") end
        -- Zero the QP regularization so "true" solution is obtained
        REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
            HighsStatus.kOk)

        highs:setOptionValue("solver", solver)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        if dev_run then
            highs:writeSolution("", H.kSolutionStylePretty)
        end

        required_objective_function_value = 0
        required_x0 = -0.5

        testPrimalDualObjective(highs, required_objective_function_value)

        REQUIRE(math.abs(solution.col_value[0] - required_x0) < double_equal_tolerance)

        -- Add a variable x1 with objective x1^2 - x1
        --
        -- Add the variable
        highs:addCol(-1, -inf, inf, 0, nil, nil)
        if dev_run then highs:writeModel("") end

        -- Can solve the model before the Hessian has been replaced
        -- Reinstate the QP regularization since the Hessian is only semi-definite
        REQUIRE(highs:setOptionValue("qp_regularization_value",
            H.kHessianRegularizationValue) ==
            HighsStatus.kOk)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        model_status = highs:getModelStatus()
        REQUIRE(model_status == unboundedStatus(solver))

        -- Pass the new Hessian
        hessian.dim_ = 2
        hessian.start_ = H.vec(0, 1, 2)
        hessian.index_ = H.vec(0, 1)
        hessian.value_ = H.vec(2.0, 2.0)
        return_status = highs:passHessian(hessian)
        REQUIRE(return_status == HighsStatus.kOk)

        -- Zero the QP regularization so "true" solution is obtained
        REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
            HighsStatus.kOk)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        if dev_run then
            highs:writeSolution("", H.kSolutionStylePretty)
        end

        required_objective_function_value = -0.25
        required_x1 = 0.5

        testPrimalDualObjective(highs, required_objective_function_value)

        REQUIRE(math.abs(solution.col_value[0] - required_x0) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_value[1] - required_x1) < double_equal_tolerance)

        -- Illustrate methods for getting and changing the offset by getting
        -- the current offset, shifting it by the current objective and
        -- checking that the objective value is changed accordingly

        local offset
        return_status, offset = highs:getObjectiveOffset()
        REQUIRE(return_status == HighsStatus.kOk)
        local dl_offset = -info.objective_function_value
        offset = offset + dl_offset
        return_status = highs:changeObjectiveOffset(offset)
        required_objective_function_value = required_objective_function_value + dl_offset
        REQUIRE(math.abs(info.objective_function_value - required_objective_function_value) <
            double_equal_tolerance)

        -- Add the constraint 0.5 <= x0 + x1
        lp.a_matrix_.index_ = H.vec(0, 1)
        lp.a_matrix_.value_ = H.vec(1, 1)
        highs:addRow(0.5, inf, 2, lp.a_matrix_.index_,
            lp.a_matrix_.value_)
        if dev_run then highs:writeModel("") end
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        if dev_run then
            highs:writeSolution("", H.kSolutionStylePretty)
        end

        required_objective_function_value = 0.125
        required_x0 = -0.25
        required_x1 = 0.75

        testPrimalDualObjective(highs, required_objective_function_value)

        REQUIRE(math.abs(solution.col_value[0] - required_x0) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_value[1] - required_x1) < double_equal_tolerance)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-qjh", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    -- Test passing/reading and solving the problem qjh
    --
    -- minimize -x_2 - 3x_3 + (1/2)(2x_1^2 - 2x_1x_3 + 0.2x_2^2 + 2x_3^2)
    --
    -- subject to x_1 + x_3 <= 2; x>=0
    local return_status
    local model_status
    local required_objective_function_value

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        local local_model = HighsModel.new()
        local lp = local_model.lp_
        local hessian = local_model.hessian_
        -- Start with an unconstrained QP
        lp.model_name_ = "qjh"
        lp.num_col_ = 3
        lp.num_row_ = 0
        lp.col_cost_ = H.vec(0.0, -1.0, -3.0)
        lp.col_lower_ = H.vec(-inf, -inf, -inf)
        lp.col_upper_ = H.vec(inf, inf, inf)
        lp.sense_ = ObjSense.kMinimize
        lp.offset_ = 0
        hessian.dim_ = lp.num_col_

        --  hessian.format_ = HessianFormat::kSquare;
        --  hessian.start_ = {0, 2, 3, 5};
        --  hessian.index_ = {0, 2, 1, 0, 2};
        --  hessian.value_ = {2.0, -1.0, 0.2, -1.0, 2.0};

        hessian.format_ = HessianFormat.kTriangular
        hessian.start_ = H.vec(0, 2, 3, 4)
        hessian.index_ = H.vec(0, 2, 1, 2)
        hessian.value_ = H.vec(2.0, -1.0, 0.2, 2.0)

        highs:setOptionValue("solver", solver)
        local info = highs:getInfo()
        -- (const double& objective_function_value = info.objective_function_value
        -- in the original: only printed, under dev_run)
        return_status = highs:passModel(local_model)
        REQUIRE(return_status == HighsStatus.kOk)
        if dev_run then highs:writeModel("") end
        -- Test the logging and error return from highs.presolve()
        REQUIRE(highs:presolve() == HighsStatus.kError)
        -- Zero the QP regularization so "true" solution is obtained
        REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
            HighsStatus.kOk)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        required_objective_function_value = -5.50
        testPrimalDualObjective(highs, required_objective_function_value)

        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end

        -- Now with a constraint
        lp.num_row_ = 1
        lp.col_lower_ = H.vec(0.0, 0.0, 0.0)
        lp.row_lower_ = H.vec(-inf)
        lp.row_upper_ = H.vec(2)
        lp.a_matrix_.start_ = H.vec(0, 1, 1, 2)
        lp.a_matrix_.index_ = H.vec(0, 0)
        lp.a_matrix_.value_ = H.vec(1.0, 1.0)
        lp.a_matrix_.format_ = MatrixFormat.kColwise
        return_status = highs:passModel(local_model)
        REQUIRE(return_status == HighsStatus.kOk)
        if dev_run then highs:writeModel("") end
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        required_objective_function_value = -5.25
        testPrimalDualObjective(highs, required_objective_function_value)

        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end

        -- Make the problem infeasible
        return_status = highs:changeColBounds(0, 3, inf)
        REQUIRE(return_status == HighsStatus.kOk)
        return_status = highs:changeColBounds(2, 3, inf)
        REQUIRE(return_status == HighsStatus.kOk)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end
        model_status = highs:getModelStatus()
        REQUIRE(model_status == HighsModelStatus.kInfeasible)

        return_status = highs:clearModel()

        local filename
        for test_k = 0, 3 do
            if test_k == 0 then
                filename = "tests/instances/qjh.mps"
            elseif test_k == 1 then
                filename = "tests/instances/qjh_quadobj.mps"
            elseif test_k == 2 then
                filename = "tests/instances/qjh_qmatrix.mps"
            else
                -- This instance has both quadobj and qmatrix sections, and
                -- both correspond to identical Hessians. They are added so
                -- objective changes
                filename =
                    "tests/instances/qjh_quadobj_qmatrix.mps"
                required_objective_function_value = -2.75
            end

            return_status = highs:readModel(filename)
            REQUIRE(return_status == HighsStatus.kOk)
            return_status = highs:run()
            REQUIRE(return_status == HighsStatus.kOk)

            testPrimalDualObjective(highs, required_objective_function_value)

            return_status = highs:clearModel()
        end
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-min-negative-definite", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local model = HighsModel.new()
    model.lp_.model_name_ = "min-negative-definite"
    model.lp_.num_col_ = 1
    model.lp_.num_row_ = 0
    model.lp_.col_cost_ = H.vec(0)
    model.lp_.col_lower_ = H.vec(0)
    model.lp_.col_upper_ = H.vec(inf)
    model.hessian_.dim_ = model.lp_.num_col_
    model.hessian_.start_ = H.vec(0, 1)
    model.hessian_.index_ = H.vec(0)
    model.hessian_.value_ = H.vec(-0.5)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    -- Should load OK
    REQUIRE(highs:passModel(model) == HighsStatus.kOk)

    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        -- Run should fail since objective is non-convex
        REQUIRE(highs:run() == HighsStatus.kError)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-max-negative-definite", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local lp = HighsLp.new()
    local hessian = HighsHessian.new()
    -- Construct a QP with negative definite Hessian
    local col_lower = 0
    local col_upper = inf -- 10.0;

    lp.model_name_ = "max-negative-definite"
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.offset_ = -1.0
    lp.col_cost_ = H.vec(1.0, 1.0, 2.0)
    lp.col_lower_ = H.vec(col_lower, col_lower, col_lower)
    lp.col_upper_ = H.vec(col_upper, col_upper, col_upper)
    lp.row_lower_ = H.vec(4)
    lp.row_upper_ = H.vec(inf)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 3)
    lp.a_matrix_.index_ = H.vec(0, 1, 2)
    lp.a_matrix_.value_ = H.vec(1.0, 1.0, 1.0)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    hessian.dim_ = lp.num_col_
    hessian.start_ = H.vec(0, 2, 3, 4)
    hessian.index_ = H.vec(0, 2, 1, 2)
    hessian.value_ = H.vec(-2.0, -1, -1.0, -1)
    if dev_run then
        hessian:print()
    end
    -- Should load OK
    REQUIRE(highs:passHessian(hessian) == HighsStatus.kOk)
    -- Make the problem a maximization
    REQUIRE(highs:changeObjectiveSense(ObjSense.kMaximize) == HighsStatus.kOk)
    -- Zero the QP regularization so "true" solution is obtained
    REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
        HighsStatus.kOk)

    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        highs:setOptionValue("solver", solver)
        REQUIRE(highs:run() == HighsStatus.kOk)
        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end

        local required_objective_function_value = 1.25

        testPrimalDualObjective(highs, required_objective_function_value)

        local solution = highs:getSolution()
        REQUIRE(math.abs(solution.col_value[0] - 0.0) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_value[1] - 1.5) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_value[2] - 2.5) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_dual[0] + 1.0) < double_equal_tolerance)
        REQUIRE(math.abs(solution.row_dual[0] + 0.5) < double_equal_tolerance)
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-semi-definite0", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local return_status

    local local_model = HighsModel.new()
    local lp = local_model.lp_
    local hessian = local_model.hessian_
    -- Construct a QP with positive semi-definite Hessian
    local col_lower = 0
    local col_upper = inf -- 10.0;

    lp.model_name_ = "semi-definite"
    lp.num_col_ = 3
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(1.0, 1.0, 2.0)
    lp.col_lower_ = H.vec(col_lower, col_lower, col_lower)
    lp.col_upper_ = H.vec(col_upper, col_upper, col_upper)
    lp.row_lower_ = H.vec(2)
    lp.row_upper_ = H.vec(inf)
    lp.a_matrix_.format_ = MatrixFormat.kColwise
    lp.a_matrix_.start_ = H.vec(0, 1, 2, 3)
    lp.a_matrix_.index_ = H.vec(0, 0, 0)
    lp.a_matrix_.value_ = H.vec(1.0, 1.0, 1.0)
    hessian.dim_ = lp.num_col_
    hessian.start_ = H.vec(0, 2, 2, 3)
    hessian.index_ = H.vec(0, 2, 2)
    hessian.value_ = H.vec(2.0, -1.0, 1.0)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    return_status = highs:passModel(local_model)
    REQUIRE(return_status == HighsStatus.kOk)

    --  highs.writeModel("semi-definite.mps");

    -- Zero the QP regularization so "true" solution is obtained
    REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
        HighsStatus.kOk)

    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        highs:setOptionValue("solver", solver)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)
        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-semi-definite1", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local lp = HighsLp.new()
    local hessian = HighsHessian.new()

    lp.model_name_ = "semi-definite"
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-2.0, 0.0)
    lp.col_lower_ = H.vec(-inf, -inf)
    lp.col_upper_ = H.vec(inf, inf)
    lp.sense_ = ObjSense.kMinimize
    lp.offset_ = 0
    lp.row_lower_ = H.vec(1)
    lp.row_upper_ = H.vec(1)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2)
    lp.a_matrix_.index_ = H.vec(0, 1)
    lp.a_matrix_.value_ = H.vec(1.0, 1.0)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)

    hessian.dim_ = lp.num_col_
    hessian.start_ = H.vec(0, 2, 3)
    hessian.index_ = H.vec(0, 1, 1)
    hessian.value_ = H.vec(1.0, -1.0, 1.0)
    REQUIRE(highs:passHessian(hessian) == HighsStatus.kOk)

    -- Zero the QP regularization so "true" solution is obtained
    REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
        HighsStatus.kOk)

    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        highs:setOptionValue("solver", solver)
        REQUIRE(highs:run() == HighsStatus.kOk)
        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end

        local required_objective_function_value = -1.5

        testPrimalDualObjective(highs, required_objective_function_value)

        local solution = highs:getSolution()
        REQUIRE(math.abs(solution.col_value[0] - 1) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_value[1]) < double_equal_tolerance)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-semi-definite2", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local lp = HighsLp.new()
    local hessian = HighsHessian.new()

    lp.model_name_ = "semi-definite"
    lp.num_col_ = 2
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(0.0, -1.0)
    lp.col_lower_ = H.vec(-inf, -inf)
    lp.col_upper_ = H.vec(inf, inf)
    lp.sense_ = ObjSense.kMinimize
    lp.offset_ = 0
    lp.row_lower_ = H.vec(-inf)
    lp.row_upper_ = H.vec(1)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 2)
    lp.a_matrix_.index_ = H.vec(0, 1)
    lp.a_matrix_.value_ = H.vec(1.0, 1.0)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    REQUIRE(highs:passModel(lp) == HighsStatus.kOk)
    -- Illustrates how final entries of 0 on the diagonal are handled
    hessian.dim_ = lp.num_col_
    hessian.start_ = H.vec(0, 1, 1)
    hessian.index_ = H.vec(0)
    hessian.value_ = H.vec(1.0)
    REQUIRE(highs:passHessian(hessian) == HighsStatus.kOk)

    -- Zero the QP regularization so "true" solution is obtained
    REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
        HighsStatus.kOk)

    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        highs:setOptionValue("solver", solver)
        REQUIRE(highs:run() == HighsStatus.kOk)
        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end

        local required_objective_function_value = -1.5

        testPrimalDualObjective(highs, required_objective_function_value)

        local solution = highs:getSolution()
        REQUIRE(math.abs(solution.col_value[0] + 1) < double_equal_tolerance)
        REQUIRE(math.abs(solution.col_value[1] - 2) < double_equal_tolerance)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-qp-modification", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    --  HighsStatus return_status;
    --  HighsModelStatus model_status;
    --  double required_objective_function_value;

    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        local model = HighsModel.new()

        local lp = model.lp_
        local hessian = model.hessian_

        lp.num_col_ = 2
        lp.num_row_ = 1
        lp.col_cost_ = H.vec(1.0, -1.0)
        lp.col_lower_ = H.vec(-inf, -inf)
        lp.col_upper_ = H.vec(inf, inf)
        lp.sense_ = ObjSense.kMinimize
        lp.offset_ = 0
        lp.row_lower_ = H.vec(-inf)
        lp.row_upper_ = H.vec(1)
        lp.a_matrix_.format_ = MatrixFormat.kRowwise
        lp.a_matrix_.start_ = H.vec(0, 2)
        lp.a_matrix_.index_ = H.vec(0, 1)
        lp.a_matrix_.value_ = H.vec(1.0, 1.0)
        hessian.dim_ = 1
        hessian.start_ = H.vec(0, 1)
        hessian.value_ = H.vec(1.0)

        local highs = Highs.new()
        highs:setOptionValue("output_flag", dev_run)
        highs:setOptionValue("solver", solver)
        local incumbent_model = highs:getModel()
        -- Cannot have Hessian with index exceeding hessian.dim_-1
        hessian.index_ = H.vec(1)
        REQUIRE(highs:passModel(model) == HighsStatus.kError)

        -- Correct the Hessian index
        hessian.index_[0] = 0
        REQUIRE(highs:passModel(model) == HighsStatus.kOk)
        if dev_run then
            incumbent_model.hessian_:print()
        end
        -- Zero the QP regularization so "true" solution is obtained
        REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
            HighsStatus.kOk)

        highs:run()
        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end
        -- Add a new variables and ensure that the Hessian dimension is correct
        local index = H.vec(0)
        local value = H.vec(1)
        REQUIRE(highs:addCol(-1, 0, 1, 1, index, value) ==
            HighsStatus.kOk)
        REQUIRE((incumbent_model.hessian_.dim_ == 0 or
            incumbent_model.hessian_.dim_ == incumbent_model.lp_.num_col_))
        if dev_run then
            incumbent_model.hessian_:print()
        end
        highs:run()
        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end

        local dim = incumbent_model.lp_.num_col_
        local arg0 = H.vec()
        local arg1 = H.vec()
        local result0 = H.vec()
        local result1 = H.vec()
        H.vecResize(arg0, dim)
        local random = H.HighsRandom.new()
        for iCol = 0, dim - 1 do arg0[iCol] = random:fraction() end
        local hessian0 = copy(incumbent_model.hessian_)
        arg1 = H.vecCopy(arg0)

        -- Deleting column 1 removes no nonzeros from the Hessian
        local delete_col = 1
        REQUIRE(highs:deleteCols(delete_col, delete_col) == HighsStatus.kOk)
        REQUIRE((incumbent_model.hessian_.dim_ == 0 or
            incumbent_model.hessian_.dim_ == incumbent_model.lp_.num_col_))
        if dev_run then
            incumbent_model.hessian_:print()
        end
        highs:run()
        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end

        dim = dim - 1
        for iCol = delete_col, dim - 1 do
            arg1[iCol] = arg1[iCol + 1]
        end
        arg0[delete_col] = 0
        hessian0:product(arg0, result0)
        for iCol = delete_col, dim - 1 do
            result0[iCol] = result0[iCol + 1]
        end

        H.vecResize(arg1, dim)
        incumbent_model.hessian_:product(arg1, result1)
        for iCol = 0, dim - 1 do
            REQUIRE(result0[iCol] == result1[iCol])
        end

        -- Deleting column 0 removes only nonzero from the Hessian, so problem is an
        -- LP
        delete_col = 0
        REQUIRE(highs:deleteCols(delete_col, delete_col) == HighsStatus.kOk)
        REQUIRE((incumbent_model.hessian_.dim_ == 0 or
            incumbent_model.hessian_.dim_ == incumbent_model.lp_.num_col_))
        if dev_run then
            incumbent_model.hessian_:print()
        end
        highs:run()
        if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end

        Highs.resetThreadScheduler(true)
    end
end)

TEST_CASE("test-qp-delete-col", "[qpsolver]", function()
    -- (no solve in this case: it passes a QP and deletes columns)
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local model = HighsModel.new()
    local lp = model.lp_
    local hessian = model.hessian_

    lp.num_col_ = 5
    lp.num_row_ = 1
    lp.col_cost_ = H.vec(-2, -1, 0, 1, 2)
    lp.col_lower_ = H.vec(0, 0, 0, 0, 0)
    lp.col_upper_ = H.vec(inf, inf, inf, inf, inf)
    lp.sense_ = ObjSense.kMinimize
    lp.offset_ = 0
    lp.row_lower_ = H.vec(-inf)
    lp.row_upper_ = H.vec(1)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise
    lp.a_matrix_.start_ = H.vec(0, 5)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 3, 4)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, 1, 1)
    hessian.dim_ = 5
    hessian.start_ = H.vec(0, 4, 7, 10, 11, 12)
    hessian.index_ = H.vec(0, 1, 3, 4, 1, 2, 4, 2, 3, 4, 3, 4)
    hessian.value_ = H.vec(11, 21, 41, 51, 22, 32, 52, 33, 43, 53, 44, 55)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local incumbent_model = highs:getModel()
    REQUIRE(highs:passModel(model) == HighsStatus.kOk)
    if dev_run then incumbent_model.hessian_:print() end

    local dim = incumbent_model.lp_.num_col_
    local arg0 = H.vec()
    local arg1 = H.vec()
    local result0 = H.vec()
    local result1 = H.vec()
    H.vecResize(arg0, dim)
    local random = H.HighsRandom.new()
    for iCol = 0, dim - 1 do arg0[iCol] = random:fraction() end
    local hessian0 = copy(incumbent_model.hessian_)
    arg1 = H.vecCopy(arg0)

    local set = H.vec(1, 3)
    REQUIRE(highs:deleteCols(2, set) == HighsStatus.kOk)
    if dev_run then incumbent_model.hessian_:print() end

    arg1[1] = arg1[2]
    arg1[2] = arg1[4]
    arg0[1] = 0
    arg0[3] = 0
    hessian0:product(arg0, result0)
    result0[1] = result0[2]
    result0[2] = result0[4]

    dim = 3
    H.vecResize(arg1, dim)
    incumbent_model.hessian_:product(arg1, result1)
    for iCol = 0, dim - 1 do
        REQUIRE(result0[iCol] == result1[iCol])
    end

    dim = 100
    lp:clear()
    lp.num_col_ = dim
    lp.num_row_ = 1

    H.vecResize(lp.col_cost_, dim)
    H.vecResize(lp.col_lower_, dim)
    H.vecResize(lp.col_upper_, dim)
    H.vecResize(lp.a_matrix_.index_, dim)
    H.vecResize(lp.a_matrix_.value_, dim)

    for iCol = 0, dim - 1 do
        lp.col_cost_[iCol] = iCol
        lp.col_lower_[iCol] = 0
        lp.col_upper_[iCol] = inf
        lp.a_matrix_.index_[iCol] = iCol
        lp.a_matrix_.value_[iCol] = 1
    end
    H.vecPush(lp.a_matrix_.start_, dim)

    lp.sense_ = ObjSense.kMinimize
    lp.offset_ = 0
    lp.row_lower_ = H.vec(-inf)
    lp.row_upper_ = H.vec(1)
    lp.a_matrix_.format_ = MatrixFormat.kRowwise

    hessian:clear()
    hessian.dim_ = dim
    local hessian_col = H.vecNew(dim, 0)
    for iCol = 0, dim - 1 do
        H.vecAssign(hessian_col, dim, 0)
        local kmax = math.max(1, math.floor((dim - iCol) / 3))
        hessian_col[iCol] = dim * iCol + iCol
        if iCol < dim - 1 then
            for k = 0, kmax - 1 do
                local iRow = iCol + 1 + random:integer(dim - iCol - 1)
                assert(iRow >= 0)
                assert(iRow < dim)
                hessian_col[iRow] = dim * iCol + iRow
            end
        end
        for iRow = iCol, dim - 1 do
            if hessian_col[iRow] ~= 0 then
                H.vecPush(hessian.index_, iRow)
                H.vecPush(hessian.value_, hessian_col[iRow])
            end
        end
        H.vecPush(hessian.start_, hessian.index_.n)
    end

    REQUIRE(highs:passModel(model) == HighsStatus.kOk)
    if dev_run and dim < 20 then incumbent_model.hessian_:print() end

    H.vecResize(arg0, dim)
    for iCol = 0, dim - 1 do arg0[iCol] = random:fraction() end
    hessian0 = copy(incumbent_model.hessian_)
    arg1 = H.vecCopy(arg0)

    local mask = H.vec()
    H.vecAssign(mask, dim, 0)

    local kmax = math.max(1, math.floor(dim / 3))
    for k = 0, kmax - 1 do
        local iRow = random:integer(dim)
        assert(iRow >= 0)
        assert(iRow < dim)
        mask[iRow] = 1
    end
    highs:deleteCols(mask)
    if dev_run and dim < 20 then incumbent_model.hessian_:print() end

    for iCol = 0, dim - 1 do
        local iRow = mask[iCol]
        if iRow < 0 then
            arg0[iCol] = 0
        else
            arg1[iRow] = arg1[iCol]
        end
    end
    hessian0:product(arg0, result0)
    for iCol = 0, dim - 1 do
        local iRow = mask[iCol]
        if iRow >= 0 then result0[iRow] = result0[iCol] end
    end
    dim = incumbent_model.hessian_.dim_
    H.vecResize(arg1, dim)
    incumbent_model.hessian_:product(arg1, result1)

    for iCol = 0, dim - 1 do
        REQUIRE(math.abs(result0[iCol] - result1[iCol]) < 1e-8)
    end
end)

TEST_CASE("test-qp-hot-start", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    -- Test hot start
    local return_status
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("qp_allow_hot_start", true)
    local info = highs:getInfo()

    local required_objective_function_value = 0
    for k = 0, 1 do
        if k == 1 then
            local filename =
                "tests/instances/primal1.mps"
            REQUIRE(highs:readModel(filename) == HighsStatus.kOk)
            required_objective_function_value = -0.035012965733477348
        elseif k == 2 then
            -- Not currently tested
            local filename =
                "tests/instances/qptestnw.lp"
            REQUIRE(highs:readModel(filename) == HighsStatus.kOk)
        else
            local model = HighsModel.new()
            model.lp_.num_col_ = 2
            model.lp_.num_row_ = 1
            model.lp_.col_cost_ = H.vec(-2, -2)
            model.lp_.col_lower_ = H.vec(-inf, -inf)
            model.lp_.col_upper_ = H.vec(inf, inf)
            model.lp_.row_lower_ = H.vec(1)
            model.lp_.row_upper_ = H.vec(inf)
            model.lp_.a_matrix_.format_ = MatrixFormat.kRowwise
            model.lp_.a_matrix_.start_ = H.vec(0, 2)
            model.lp_.a_matrix_.index_ = H.vec(0, 1)
            model.lp_.a_matrix_.value_ = H.vec(1, 1)
            model.hessian_.dim_ = 2
            model.hessian_.start_ = H.vec(0, 1, 2)
            model.hessian_.index_ = H.vec(0, 1)
            model.hessian_.value_ = H.vec(2, 2)
            REQUIRE(highs:passModel(model) == HighsStatus.kOk)
            required_objective_function_value = -2
        end
        -- Zero the QP regularization so "true" solution is obtained
        REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
            HighsStatus.kOk)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)

        testPrimalDualObjective(highs, required_objective_function_value)

        if dev_run then highs:writeSolution("", 1) end

        local basis = copy(highs:getBasis())
        local solution = copy(highs:getSolution())

        -- Hot start re-run
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)
        REQUIRE(info.qp_iteration_count == 0)

        -- Hot start using saved basis
        highs:setBasis(basis)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)
        REQUIRE(info.qp_iteration_count == 0)

        -- QP Hot start needs a saved solution as well as a basis after
        -- clearSolver()
        --
        -- Hot start using saved basis and solution after clearing solver
        highs:clearSolver()
        highs:setSolution(solution)
        highs:setBasis(basis)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)
        REQUIRE(info.qp_iteration_count == 0)
        --[[
            if dev_run then
        printf("=================================================\n"
               "Hot start using saved basis after clearing solver\n"
               "=================================================\n")
        highs:clearSolver()
        highs:setBasis(basis)
        return_status = highs:run()
        REQUIRE(return_status == HighsStatus.kOk)
        REQUIRE(info.qp_iteration_count == 0)
        ]]
        -- QP Hot start needs a saved solution as well as a basis after
        -- clearSolver()
        --
        -- Hot start using alien basis and solution after clearing solver
        highs:clearSolver()
        highs:setSolution(solution)
        basis.alien = true
        highs:setBasis(basis)
        REQUIRE(highs:run() == HighsStatus.kOk)
        REQUIRE(info.qp_iteration_count == 0)
        if k == 0 then
            -- Modify the constraint so that the solution and basis are not
            -- feasible and one iteration is needed
            REQUIRE(highs:changeCoeff(0, 1, 2.0) == HighsStatus.kOk)
            REQUIRE(highs:changeRowBounds(0, 4.0, kHighsInf) == HighsStatus.kOk)
            highs:clearSolver()
            basis.alien = false
            highs:setBasis(basis)
            highs:setSolution(solution)
            return_status = highs:run()
            REQUIRE(info.qp_iteration_count == 1)
        end
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-qp-terminations", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local filename =
        "tests/instances/qptestnw.lp"
    REQUIRE(highs:readModel(filename) == HighsStatus.kOk)

    highs:setOptionValue("solver", H.kQpAsmString)

    highs:setOptionValue("qp_iteration_limit", 1)
    REQUIRE(highs:run() == HighsStatus.kWarning)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kIterationLimit)
    highs:clearSolver()
    highs:setOptionValue("qp_iteration_limit", H.kHighsIInf)

    highs:setOptionValue("time_limit", 0)
    REQUIRE(highs:run() == HighsStatus.kWarning)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kTimeLimit)
    highs:setOptionValue("time_limit", kHighsInf)

    filename = "tests/instances/primal1.mps"
    REQUIRE(highs:readModel(filename) == HighsStatus.kOk)

    highs:setOptionValue("qp_nullspace_limit", 1)
    REQUIRE(highs:run() == HighsStatus.kError)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kSolveError)
    highs:setOptionValue("qp_nullspace_limit", 4000)

    -- #ifdef HIPO in the original: as for the solvers, HiPO is there if H.Hipo is
    if H.Hipo then
        highs:setOptionValue("solver", H.kHipoString)

        highs:setOptionValue("ipm_iteration_limit", 1)
        REQUIRE(highs:run() == HighsStatus.kWarning)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kIterationLimit)
        highs:clearSolver()
        highs:setOptionValue("ipm_iteration_limit", H.kHighsIInf)

        highs:setOptionValue("time_limit", 0)
        REQUIRE(highs:run() == HighsStatus.kWarning)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kTimeLimit)
        highs:setOptionValue("time_limit", kHighsInf)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("rowless-qp", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local model = HighsModel.new()
    local lp = model.lp_
    local hessian = model.hessian_

    lp.num_col_ = 2
    lp.num_row_ = 0
    lp.col_cost_ = H.vec(0, -3)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.sense_ = ObjSense.kMinimize
    lp.offset_ = 0
    hessian.dim_ = 2
    hessian.start_ = H.vec(0, 2, 3)
    hessian.index_ = H.vec(0, 1, 1)
    hessian.value_ = H.vec(2, 1, 2)

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)

    REQUIRE(highs:passModel(model) == HighsStatus.kOk)
    -- Zero the QP regularization so "true" solution is obtained
    REQUIRE(highs:setOptionValue("qp_regularization_value", 0) ==
        HighsStatus.kOk)

    local require_write_solution_status = HighsStatus.kWarning
    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        highs:setOptionValue("solver", solver)
        REQUIRE(highs:run() == HighsStatus.kOk)
        REQUIRE(highs:writeSolution("", H.kSolutionStylePretty) ==
            require_write_solution_status)

        local required_objective_function_value = -2.25

        testPrimalDualObjective(highs, required_objective_function_value)

        local col_value = highs:getSolution().col_value
        local dl_solution = math.abs(col_value[0])
        REQUIRE(dl_solution < 1e-6)
        dl_solution = math.abs(col_value[1] - 1.5)
        REQUIRE(dl_solution < 1e-6)
        -- If there is more than one solver, writeSolution returns
        -- HighsStatus::kOk, since column names exist for the model and
        -- the absence of row names no longer yields a warning
        require_write_solution_status = HighsStatus.kOk
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-2489", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    -- This QP is
    --
    -- Min, x^2/2 + x
    --
    -- 0*x + 0*y <= 1
    --
    -- -10 <= (x, y) <= 10
    --
    -- Hence it has a constraint, but its coefficients are zero
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    REQUIRE(h:setOptionValue("log_dev_level", 3) == HighsStatus.kOk)
    REQUIRE(h:setOptionValue("time_limit", 3) == HighsStatus.kOk)
    REQUIRE(h:setOptionValue("qp_iteration_limit", 10) == HighsStatus.kOk)
    REQUIRE(h:addCol(1.0, -10.0, 10.0, 0, nil, nil) == HighsStatus.kOk)
    REQUIRE(h:addCol(0.0, -10.0, 10.0, 0, nil, nil) == HighsStatus.kOk)
    REQUIRE(h:addRow(0.0, 0.0, 0, nil, nil) == HighsStatus.kOk)
    local hessian = HighsHessian.new()
    hessian.dim_ = 1
    hessian.format_ = HessianFormat.kTriangular
    hessian.start_ = H.vec(0, 1)
    hessian.index_ = H.vec(0)
    hessian.value_ = H.vec(1.0)
    REQUIRE(h:passHessian(hessian) == HighsStatus.kOk)

    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        h:setOptionValue("solver", solver)
        local run_status = h:run()

        -- test fails using asm, but succeeds using hipo
        local expected_status =
            (solver == H.kQpAsmString and HighsStatus.kWarning or HighsStatus.kOk)
        REQUIRE(run_status == expected_status)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-2821", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local info = h:getInfo()
    local dirname = "tests/instances/"
    local filename, model
    local optimal_objective_value = -6.0
    local read_status
    -- Warnings are not returned by readModel
    local read_warning_status = HighsStatus.kOk
    for k = 0, 5 do
        if k == 0 then
            -- QUADOBJ with two upper triangular entries
            model = "2821"
            read_status = read_warning_status
        elseif k == 1 then
            -- QUADOBJ with two upper triangular entries, and not in
            -- conventional order
            model = "2821-quadobj"
            read_status = read_warning_status
        elseif k == 2 then
            -- QMATRIX with entries not in conventional order
            model = "2821-qmatrix"
            read_status = HighsStatus.kOk
        elseif k == 3 then
            -- QUADOBJ with duplicate entries summed, and two upper
            -- triangular entries
            model = "2821-duplicate"
            read_status = read_warning_status
        elseif k == 4 then
            -- QUADOBJ with two upper triangular entries, one leading to
            -- summation
            model = "2821-summation"
            read_status = read_warning_status
        else
            -- QMATRIX with pair of asymmetric entries
            model = "2821-asymmetric"
            read_status = HighsStatus.kError
        end
        filename = dirname .. model .. ".mps"
        REQUIRE(h:readModel(filename) == read_status)
        if read_status == HighsStatus.kOk or
            read_status == HighsStatus.kWarning then
            REQUIRE(h:run() == HighsStatus.kOk)
            REQUIRE(okValueDifference(info.objective_function_value,
                optimal_objective_value))
        end
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("pass-square-hessian", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local info = h:getInfo()
    -- Set up the same constraints as 2821, but use a Hessian with more
    -- entries and varied values
    local model = HighsModel.new()
    local lp = model.lp_
    local hessian = model.hessian_
    lp.num_col_ = 5
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(0, -4, -4, -2, -2)
    lp.col_lower_ = H.vec(0, 0, 0, 0, 0)
    lp.col_upper_ = H.vec(inf, inf, inf, inf, inf)
    lp.row_lower_ = H.vec(4, 0, 0)
    lp.row_upper_ = H.vec(4, 0, 0)
    lp.a_matrix_.start_ = H.vec(0, 1, 3, 4, 5, 7)
    lp.a_matrix_.index_ = H.vec(0, 0, 2, 1, 1, 1, 2)
    lp.a_matrix_.value_ = H.vec(1, 3, 1, 1, 1, -2, -1)
    hessian.dim_ = lp.num_col_
    hessian.start_ = H.vec(0, 3, 6, 9, 11, 12)
    hessian.index_ = H.vec(0, 1, 3, 1, 2, 3, 2, 3, 4, 3, 4, 4)
    hessian.value_ = H.vec(4, -1, 1, 8, -2, 3, 9, -3, 2, 6, -4, 5)
    local optimal_objective_value = -1.9875776398e-01
    REQUIRE(h:passModel(model) == HighsStatus.kOk)

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(okValueDifference(info.objective_function_value,
        optimal_objective_value))
    local square_hessian = h:getModel().hessian_:toSquare()
    REQUIRE(h:passHessian(square_hessian) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(okValueDifference(info.objective_function_value,
        optimal_objective_value))
    model.hessian_ = copy(square_hessian)
    REQUIRE(h:passModel(model) == HighsStatus.kOk)

    REQUIRE(h:run() == HighsStatus.kOk)
    REQUIRE(okValueDifference(info.objective_function_value,
        optimal_objective_value))

    Highs.resetThreadScheduler(true)
end)

--[[
-- This case causes a segfault with the meson build, but not with
-- cmake. Might be indicative of the bug causing the degeneracy
-- failure. Hence, for now, the unite test is commented out
--
TEST_CASE("issue-2894", "[qpsolver]", function()
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local dirname = "tests/instances/"
    local model = "2894"
    local filename = dirname .. model .. ".mps"
    REQUIRE(h:readModel(filename) == HighsStatus.kOk)
    local solvers = getSolvers()
    for iSolver = 0, solvers.n - 1 do
        local solver = solvers[iSolver]
        REQUIRE(h:setOptionValue("solver", solver) == HighsStatus.kOk)
        if solver == H.kQpAsmString then
            REQUIRE(h:run() == HighsStatus.kError)
            REQUIRE(h:getModelStatus() == HighsModelStatus.kSolveError)
        else
            REQUIRE(h:run() == HighsStatus.kOk)
            REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
        end
    end
    Highs.resetThreadScheduler(true)
end)
]]

TEST_CASE("issue-3322", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    -- Convex QP: a maximization whose only quadratic term is a negative
    -- multiple of the square of a free column. The active set solver
    -- declared it non-convex, because the new diagonal entry of the
    -- Cholesky factor of the reduced Hessian was computed as the
    -- difference of two nearly equal numbers
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    local filename =
        "tests/instances/3322.mps"
    REQUIRE(h:readModel(filename) == HighsStatus.kOk)
    REQUIRE(h:setOptionValue("solver", H.kQpAsmString) == HighsStatus.kOk)
    local required_objective_function_value = -1.5339266953e-02
    for _, regularization in ipairs({ 1e-7, 0.0 }) do
        REQUIRE(h:setOptionValue("qp_regularization_value", regularization) ==
            HighsStatus.kOk)
        REQUIRE(h:run() == HighsStatus.kOk)
        REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
        REQUIRE(okValueDifference(h:getInfo().objective_function_value,
            required_objective_function_value))
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3045", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    -- Nonconvex QP
    --
    -- min f = x^2 + 4xy + y^2; x + y = 1
    --
    -- Elimination gives f = -2x^2 + 2x + 1
    --
    -- Hence x = 1/2 (=> y= 1/2) is a maximizer, with objective
    -- unbounded below for large |x|
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    -- Zero the QP regularization so "true" solution is obtained
    REQUIRE(h:setOptionValue("qp_regularization_value", 0) == HighsStatus.kOk)
    local test0 = true
    local test1 = true
    local test2 = true
    local model = HighsModel.new()
    model.lp_.num_col_ = 2
    model.lp_.num_row_ = 1
    model.lp_.col_cost_ = H.vec(0, 0)
    model.lp_.col_lower_ = H.vec(-kHighsInf, -kHighsInf)
    model.lp_.col_upper_ = H.vec(kHighsInf, kHighsInf)
    model.lp_.row_lower_ = H.vec(4)
    model.lp_.row_upper_ = H.vec(4)
    model.lp_.a_matrix_.start_ = H.vec(0, 1, 2)
    model.lp_.a_matrix_.index_ = H.vec(0, 0)
    model.lp_.a_matrix_.value_ = H.vec(1, 1)
    model.hessian_.dim_ = 2
    model.hessian_.start_ = H.vec(0, 2, 3)
    model.hessian_.index_ = H.vec(0, 1, 1)
    model.hessian_.value_ = H.vec(2, 4, 2)
    local solvers = getSolvers()
    if test0 then
        REQUIRE(h:passModel(model) == HighsStatus.kOk)
        for iSolver = 0, solvers.n - 1 do
            local solver = solvers[iSolver]
            h:setOptionValue("solver", solver)
            h:run()
            REQUIRE(h:run() ==
                (solver == H.kHipoString and HighsStatus.kOk or HighsStatus.kError))
        end
    end
    if test1 then
        -- Change the constraint so that curvature is positive along
        -- it. Hence, although the Hessian is indefinite, the problem is
        -- convex. Substituting y=x-4 gives f=6x^2-24x+16 so x^*=2, y^2=-2
        -- and f^*=-8
        model.lp_.a_matrix_.value_ = H.vec(1, -1)

        REQUIRE(h:passModel(model) == HighsStatus.kOk)

        for iSolver = 0, solvers.n - 1 do
            local solver = solvers[iSolver]
            -- Exposed horrible inefficiency in active set QP solver when
            -- equation is relaxed when its dual is negative - because it's
            -- "active at lower". Presumably the zero step in the subsequent
            -- search direction leads to it being "active at upper". However,
            -- for this QP, there is negative curvature when the equation is
            -- relaxed, so non-convexity is claimed.
            --
            h:setOptionValue("solver", solver)
            h:run()
            h:writeSolution("", 1)
            REQUIRE(h:run() == HighsStatus.kOk)
            REQUIRE(h:getModelStatus() == HighsModelStatus.kOptimal)
        end
    end

    if test2 then
        -- Change the constraints so that curvature is positive along the
        -- first constraint - which is active at the initial feasible
        -- point. The minimizer can't be reached due to the second
        -- constraint, so it also becomes active. The first constraint is
        -- then removed from the active set, allowing a search along the
        -- second constraint, where the objective has negative curvature
        --
        model.lp_.num_row_ = 2
        model.lp_.row_lower_ = H.vec(-kHighsInf, 2)
        model.lp_.row_upper_ = H.vec(-4, kHighsInf)
        model.lp_.a_matrix_.start_ = H.vec(0, 2, 4)
        model.lp_.a_matrix_.index_ = H.vec(0, 1, 0, 1)
        model.lp_.a_matrix_.value_ = H.vec(1, 1, -1, 1)
        REQUIRE(h:passModel(model) == HighsStatus.kOk)

        -- Asserts with HiPO
        --
        --    for (auto& solver : solvers) {
        local solver = H.kQpAsmString
        h:setOptionValue("solver", solver)
        h:run()
        h:writeSolution("", 1)
        REQUIRE(h:run() ==
            (solver == H.kHipoString and HighsStatus.kOk or HighsStatus.kError))
        --    }
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-qp-atwood", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    -- This instance (cf #2521) exposes the error in QP hot start, so
    -- don't allow hot start
    h:setOptionValue("qp_allow_hot_start", false)
    local filename =
        "tests/instances/atwood0.mps"
    REQUIRE(h:readModel(filename) == HighsStatus.kOk)

    local primal_feasibility_tolerance =
        h:getOptions().primal_feasibility_tolerance

    local required_objective0 = 4.16347077e-02
    local required_objective1 = 2.91530651e-02
    local status

    local model = h:getModel()
    local basis_ = h:getBasis()
    REQUIRE(model.lp_.row_lower_[1] == 0.26)

    -- After solving QP0, the lower bound on the second constraint is
    -- reduced to give QP1, so the optimal solution of QP0 is feasible
    -- for QP1. It should be possible to hot start QP1 using the optimal
    -- basis of QP0, but that basis has a null space dimension of 1, and
    -- the QP solver currently only hot starts from a vertex
    -- solution. This has a null space dimension of 0, although any free
    -- variables are considered as a special case (see primal1.mps),
    -- leading to a positive initial null space.
    --
    -- Previously, this test case exposed a bug in hot start of the ASM
    -- solver, so it's a useful test case as/when hot start is improved.

    local hot_start = true
    for k = 0, 1 do
        REQUIRE(h:run() == HighsStatus.kOk)
        local solution = copy(h:getSolution())
        local basis = copy(basis_)

        local num_basic = 0
        local num_non_basic = 0
        local lp = model.lp_
        --[[
        printf("\nColumns\n")
        for iCol = 0, lp.num_col_ - 1 do
            local lower = lp.col_lower_[iCol]
            local upper = lp.col_upper_[iCol]
            local value = solution.col_value[iCol]
            local rsdu = math.min(value - lower, upper - value)
            local status = basis_.col_status[iCol]
            printf("%2d [%11.4g, %11.4g, %11.4g] %11.4g %s\n",
                iCol, lower, value, upper, rsdu,
                h:basisStatusToString(status))
            if status == H.HighsBasisStatus.kBasic then
                num_basic = num_basic + 1
            elseif status == H.HighsBasisStatus.kNonbasic then
                num_non_basic = num_non_basic + 1
            else
                REQUIRE(rsdu <= primal_feasibility_tolerance)
            end
        end
        printf("Rows\n")
        for iRow = 0, lp.num_row_ - 1 do
            local lower = lp.row_lower_[iRow]
            local upper = lp.row_upper_[iRow]
            local value = solution.row_value[iRow]
            local rsdu = math.min(value - lower, upper - value)
            local status = basis_.row_status[iRow]
            printf("%2d [%11.4g, %11.4g, %11.4g] %11.4g %s\n",
                iRow, lower, value, upper, rsdu,
                h:basisStatusToString(status))
            if status == H.HighsBasisStatus.kBasic then
                num_basic = num_basic + 1
            elseif status == H.HighsBasisStatus.kNonbasic then
                num_non_basic = num_non_basic + 1
            else
                REQUIRE(rsdu <= primal_feasibility_tolerance)
            end
        end
        printf("QP has %d basic and %d nonbasic variables\n", num_basic,
            num_non_basic)
        ]]
        if k == 0 then
            local objective0 = h:getInfo().objective_function_value
            REQUIRE(math.abs(objective0 - required_objective0) < 1e-4)
        else
            local objective1 = h:getInfo().objective_function_value
            REQUIRE(math.abs(objective1 - required_objective1) < 1e-4)
        end

        local lower = 0.25
        local upper = kHighsInf
        h:changeRowBounds(1, lower, upper)

        if hot_start then
            status = h:setSolution(solution)
            assert(status == HighsStatus.kOk)
            status = h:setBasis(basis)
            assert(status == HighsStatus.kOk)
            assert(basis_.valid)
        end
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("test-assess-model", "[qpsolver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Quass then SKIP("pending: the QP solver (package 10)") end
    local model = HighsModel.new()
    model.lp_.num_col_ = 1
    model.lp_.num_row_ = 0
    model.lp_.col_cost_ = H.vec(0)
    model.lp_.col_lower_ = H.vec(1)
    model.lp_.col_upper_ = H.vec(2)
    model.lp_.a_matrix_.num_col_ = 1
    model.lp_.a_matrix_.num_row_ = 0
    model.lp_.a_matrix_.start_ = H.vec(0, 0)
    model.hessian_.dim_ = 2
    model.hessian_.start_ = H.vec(0, 1, 1)
    model.hessian_.index_ = H.vec(0)
    model.hessian_.value_ = H.vec(1)
    local options = H.HighsOptions.new()
    options.output_flag = dev_run
    options:setLogOptions()
    -- LP and Hessian are valid individually, but Hessian dimension
    -- cannot exceed the LP dimension
    REQUIRE(model.lp_:assess(options) == HighsStatus.kOk)
    REQUIRE(model.hessian_:assess(options) == HighsStatus.kOk)
    REQUIRE(model:assess(options) == HighsStatus.kError)

    local h = Highs.new()
    h:passOptions(options)
    local empty_hessian = HighsHessian.new()
    local empty_model = HighsModel.new()
    REQUIRE(h:passModel(model) == HighsStatus.kError)
    REQUIRE((h:getModel() == empty_model))

    -- Passing the Hessian without an LP yields an error
    REQUIRE(h:passHessian(model.hessian_) == HighsStatus.kError)
    REQUIRE((h:getModel() == empty_model))

    -- Passing the LP and then the Hessian yields an error
    REQUIRE(h:passModel(model.lp_) == HighsStatus.kOk)
    REQUIRE(h:passHessian(model.hessian_) == HighsStatus.kError)
    -- Hence the model Hessian is empty
    REQUIRE((h:getModel().hessian_ == empty_hessian))
    h:clearModel()

    -- Add a couple of columns so that the LP dimension exceeds the
    -- Hessian dimension
    model.lp_.num_col_ = 3
    model.lp_.col_cost_ = H.vec(0, 1, 1)
    model.lp_.col_lower_ = H.vec(1, -1, -2)
    model.lp_.col_upper_ = H.vec(2, 1, 1)
    model.lp_.a_matrix_.num_col_ = 3
    model.lp_.a_matrix_.num_row_ = 0
    model.lp_.a_matrix_.start_ = H.vec(0, 0, 0, 0)

    local function CheckSolutionAndObjective()
        REQUIRE(math.abs(h:getSolution().col_value[0] - 1.0) < 1e-8)
        REQUIRE(math.abs(h:getSolution().col_value[1] + 1.0) < 1e-8)
        REQUIRE(math.abs(h:getSolution().col_value[2] + 2.0) < 1e-8)
        REQUIRE(math.abs(h:getObjectiveValue() + 2.5) < 1e-8)
    end

    -- LP and Hessian are valid individually, and LP dimension
    -- can exceed the Hessian dimension
    REQUIRE(model.lp_:assess(options) == HighsStatus.kOk)
    REQUIRE(model.hessian_:assess(options) == HighsStatus.kOk)
    REQUIRE(model:assess(options) == HighsStatus.kOk)

    -- Passing the LP and then the Hessian is OK
    REQUIRE(h:passModel(model.lp_) == HighsStatus.kOk)
    REQUIRE(h:passHessian(model.hessian_) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    CheckSolutionAndObjective()

    REQUIRE(h:passModel(model) == HighsStatus.kOk)
    REQUIRE(h:run() == HighsStatus.kOk)
    CheckSolutionAndObjective()

    Highs.resetGlobalScheduler(true)
end)
