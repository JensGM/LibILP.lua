-- Ported from check/TestUserScale.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsVarType = H.HighsVarType
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf

local dev_run = false
local inf = kHighsInf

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

local function doubleEqual0(v0, v1)
    local rel_difference = math.abs(v0 - v1) / math.max(1.0, math.abs(v0))
    local ok = rel_difference < 1e-12
    -- (the original prints both values and their relative difference if not ok)
    return ok
end

TEST_CASE("user-scale-after-run", "[highs_user_scale]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local mip_model = "flugpl" --"rgn";//
    local model = "avgas"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    --    REQUIRE(highs.setOptionValue("presolve", kHighsOffString) ==
    --    HighsStatus::kOk);
    local num_k = 2
    if num_k == 1 then model = mip_model end
    for k = 0, num_k - 1 do
        local filename = "tests/instances/" .. model .. ".mps"
        highs:readModel(filename)
        local unscaled_lp = copy(highs:getLp())

        highs:run()
        local unscaled_objective = highs:getInfo().objective_function_value

        local user_bound_scale = 1
        REQUIRE(highs:setOptionValue("user_bound_scale", user_bound_scale) == HighsStatus.kOk)

        local user_objective_scale = 4
        REQUIRE(highs:setOptionValue("user_objective_scale", user_objective_scale) == HighsStatus.kOk)

        highs:run()

        REQUIRE(highs:getModelStatus() == HighsModelStatus.kOptimal)
        REQUIRE(doubleEqual0(highs:getInfo().objective_function_value, unscaled_objective))

        model = mip_model
        REQUIRE(highs:setOptionValue("user_bound_scale", 0) == HighsStatus.kOk)
        REQUIRE(highs:setOptionValue("user_objective_scale", 0) == HighsStatus.kOk)
    end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("chip-user-bound-scale", "[highs_user_scale]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    local solution = highs:getSolution()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve", H.kHighsOffString)
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(10, 25)
    lp.sense_ = ObjSense.kMaximize
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(82, 125)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 2, 4)
    local chip_solution0 = 39
    local chip_solution1 = 21.5

    -- Pass twice: once for LP; once for MIP
    for k = 0, 1 do
        highs:passModel(lp)

        highs:run()

        REQUIRE(solution.col_value[0] == chip_solution0)
        REQUIRE(solution.col_value[1] == chip_solution1)

        REQUIRE(highs:setOptionValue("user_bound_scale", 3) == HighsStatus.kOk)

        highs:clearSolver()
        highs:run()
        REQUIRE(solution.col_value[0] == chip_solution0)
        REQUIRE(solution.col_value[1] == chip_solution1)

        REQUIRE(highs:setOptionValue("user_bound_scale", -3) == HighsStatus.kOk)

        highs:clearSolver()
        highs:run()
        REQUIRE(solution.col_value[0] == chip_solution0)
        REQUIRE(solution.col_value[1] == chip_solution1)

        -- Add integrality, and change the solution
        lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
        chip_solution0 = 40
        chip_solution1 = 21
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("user-small-cost-scale", "[highs_user_scale]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local highs = Highs.new()
    local solution = highs:getSolution()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve", H.kHighsOffString)
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(10, 25)
    lp.sense_ = ObjSense.kMaximize
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(inf, inf)
    lp.row_lower_ = H.vec(-inf, -inf)
    lp.row_upper_ = H.vec(80, 120)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 2, 4)

    local status -- not in the original: receives the status of getObjectiveBoundScaling
    local suggested_objective_scale
    local suggested_bound_scale
    status, suggested_objective_scale, suggested_bound_scale = highs:getObjectiveBoundScaling()

    highs:passModel(lp)

    status, suggested_objective_scale, suggested_bound_scale = highs:getObjectiveBoundScaling()

    highs:run()
    REQUIRE(solution.col_value[0] == 40)
    REQUIRE(solution.col_value[1] == 20)

    REQUIRE(highs:setOptionValue("user_objective_scale", -30) == HighsStatus.kOk)
    highs:clearSolver()
    highs:run()
    if dev_run then highs:writeSolution("", 1) end
    REQUIRE(solution.col_value[0] == 0)
    REQUIRE(solution.col_value[1] == 0)

    REQUIRE(highs:setOptionValue("user_objective_scale", 0) == HighsStatus.kOk)

    highs:run()
    REQUIRE(solution.col_value[0] == 40)
    REQUIRE(solution.col_value[1] == 20)

    local model = "flugpl"
    local filename = "tests/instances/" .. model .. ".mps"
    highs:readModel(filename)

    REQUIRE(highs:setOptionValue("user_objective_scale", -30) == HighsStatus.kOk)

    highs:run()

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("build-get-objective-bound-scaling", "[highs_user_scale]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local large_cost = 1.0e+10           -- Algebraically C
    local small_cost = 1 / large_cost    -- Algebraically c
    local large_bound = 2.0e+10          -- Algebraically B
    local small_bound = 1 / large_bound  -- Algebraically b
    REQUIRE(highs:addCol(large_cost, -inf, inf, 0, nil, nil) == HighsStatus.kOk)
    local index = H.vec(0)
    local value = H.vec(1.0)
    REQUIRE(highs:addRow(2.0, inf, 1, index, value) == HighsStatus.kOk)
    REQUIRE(highs:addCol(0.0, -inf, inf, 0, nil, nil) == HighsStatus.kOk)
    -- LP is
    -- min Cx, st 2 <= x; x, y free
    --
    -- After building row-wise, Highs::model_.lp_.a_matrix_ is row-wise
    -- so this checks that it's converted to col-wise when calling
    -- getObjectiveBoundScaling
    local status -- not in the original: receives the status of getObjectiveBoundScaling
    local suggested_objective_scale
    local suggested_bound_scale
    status, suggested_objective_scale, suggested_bound_scale = highs:getObjectiveBoundScaling()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(suggested_objective_scale == -14)
    REQUIRE(suggested_bound_scale == 0)

    -- Now change the bound on y to something excessive for code coverage
    REQUIRE(highs:changeColBounds(1, large_bound, inf) == HighsStatus.kOk)

    status, suggested_objective_scale, suggested_bound_scale = highs:getObjectiveBoundScaling()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(suggested_objective_scale == -14)
    REQUIRE(suggested_bound_scale == -15)

    -- Now test small cost logging
    REQUIRE(highs:changeColCost(0, small_cost) == HighsStatus.kOk)
    status, suggested_objective_scale, suggested_bound_scale = highs:getObjectiveBoundScaling()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(suggested_objective_scale == 20)
    REQUIRE(suggested_bound_scale == -15)

    -- Revert to the large cost
    REQUIRE(highs:changeColCost(0, large_cost) == HighsStatus.kOk)

    -- Now make the row an equation, so x=2 can be substituted into the
    -- objective, giving LP
    --
    -- min 2, st x = 2, x free, y >= B
    --
    -- This means that the large cost isn't important, since it's
    -- eliminated by the substitution
    REQUIRE(highs:changeRowBounds(0, 2.0, 2.0) == HighsStatus.kOk)
    status, suggested_objective_scale, suggested_bound_scale = highs:getObjectiveBoundScaling()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(suggested_objective_scale == 0)
    REQUIRE(suggested_bound_scale == -15)

    -- Now make the large cost small, so x=2 can be substituted into the
    -- objective, giving LP
    --
    -- min 2, st x = 2, x free, y >= B
    --
    -- This means that the small cost isn't important, since it's
    -- eliminated by the substitution
    REQUIRE(highs:changeColCost(0, small_cost) == HighsStatus.kOk)
    status, suggested_objective_scale, suggested_bound_scale = highs:getObjectiveBoundScaling()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(suggested_objective_scale == 0)
    REQUIRE(suggested_bound_scale == -15)

    -- Now make the large bound small
    REQUIRE(highs:changeColBounds(1, small_bound, inf) == HighsStatus.kOk)
    status, suggested_objective_scale, suggested_bound_scale = highs:getObjectiveBoundScaling()
    REQUIRE(status == HighsStatus.kOk)
    REQUIRE(suggested_objective_scale == 0)
    REQUIRE(suggested_bound_scale == 0)

    Highs.resetThreadScheduler(true)
end)

local function lp0(cost, bound)
    -- This LP is unbounded and causes assert in presolve!
    local lp = H.HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.col_cost_ = H.vec(cost, -2 * cost)
    lp.col_lower_ = H.vec(0, 1e-8)
    lp.col_upper_ = H.vec(bound, bound)
    lp.row_lower_ = H.vec(-kHighsInf, bound)
    lp.row_upper_ = H.vec(bound, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, -1)
    return lp
end

local function mip0(cost, bound)
    local lp = lp0(cost, bound)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kContinuous)
    return lp
end

local function lp1(cost, col_lower, bound)
    local lp = H.HighsLp.new()
    -- Set up the LP
    --
    -- min -4C x -7C y
    --
    -- st x + y <= 6B; -2B <= x-y
    --
    -- b <= [x, y] <= 10*B
    --
    -- Optimal minimizer is [2B, 4B] so, if this should scale with B and
    -- test the scaling bounds down scenario
    --
    -- Optimal maximizer is [b, b] so, if b and B are small (but bigger
    -- than B) this should test the "all small bounds" scaled up
    -- scenario
    lp.num_col_ = 2
    lp.num_row_ = 2
    lp.offset_ = 1e-4
    lp.col_cost_ = H.vec(-4 * cost, -7 * cost)
    lp.col_lower_ = H.vec(col_lower, col_lower)
    lp.col_upper_ = H.vec(10 * bound, 10 * bound)
    lp.row_lower_ = H.vec(-kHighsInf, -2 * bound)
    lp.row_upper_ = H.vec(6 * bound, kHighsInf)
    lp.a_matrix_.start_ = H.vec(0, 2, 4)
    lp.a_matrix_.index_ = H.vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = H.vec(1, 1, 1, -1)
    return lp
end

local function mip1(cost, col_lower, bound)
    local lp = lp1(cost, col_lower, bound)
    lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kContinuous)
    lp.col_lower_[0] = 0
    return lp
end

local function hessian(value)
    -- Together with lp1:
    --
    -- Optimal minimizer is [3B, 3B] so, if this should scale with B and
    -- test the scaling bounds down scenario
    --
    -- Optimal maximizer is [b, b] so, if b and B are small (but bigger
    -- than B) this should test the "all small bounds" scaled up
    -- scenario
    local hessian = H.HighsHessian.new()
    hessian.dim_ = 2
    hessian.start_ = H.vec(0, 1, 2)
    hessian.index_ = H.vec(0, 1)
    hessian.value_ = H.vec(value, 2 * value)
    return hessian
end

local function testUserScale(h)
    h:setOptionValue("user_objective_scale", 0)
    h:setOptionValue("user_bound_scale", 0)
    h:writeModel("")
    h:run()
    h:writeSolution("", 1)
    local unscaled_objective_value = h:getInfo().objective_function_value
    local status -- not in the original: receives the status of getObjectiveBoundScaling
    local suggested_objective_scale
    local suggested_bound_scale
    status, suggested_objective_scale, suggested_bound_scale = h:getObjectiveBoundScaling()
    local has_suggested_scaling = suggested_objective_scale ~= 0 or suggested_bound_scale ~= 0
    if not has_suggested_scaling then
        suggested_objective_scale = 2
        suggested_bound_scale = 1
    end

    h:setOptionValue("user_objective_scale", suggested_objective_scale)
    h:setOptionValue("user_bound_scale", suggested_bound_scale)
    h:clearSolver()
    h:run()
    h:writeSolution("", 1)
    REQUIRE(doubleEqual0(unscaled_objective_value, h:getInfo().objective_function_value))
end

local function testLp(h, cost, col_lower, bound)
    local lp = lp1(cost, col_lower, bound)
    h:passModel(lp)
    testUserScale(h)
    lp.sense_ = ObjSense.kMaximize
    h:passModel(lp)
    testUserScale(h)
end

local function testMip(h, cost, col_lower, bound)
    local mip = mip1(cost, col_lower, bound)
    h:passModel(mip)
    testUserScale(h)
    mip.sense_ = ObjSense.kMaximize
    h:passModel(mip)
    testUserScale(h)
end

local function testQp(h, cost, value, col_lower, bound)
    local qp = H.HighsModel.new()
    qp.lp_ = lp1(cost, col_lower, bound)
    qp.hessian_ = hessian(value)
    h:passModel(qp)
    testUserScale(h)
    qp.lp_.sense_ = ObjSense.kMaximize
    for iEl = 0, qp.hessian_.start_[qp.hessian_.dim_] - 1 do
        qp.hessian_.value_[iEl] = qp.hessian_.value_[iEl] * -1
    end
    h:passModel(qp)
    testUserScale(h)
end

TEST_CASE("ill-scaled-model", "[highs_user_scale]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:setOptionValue("qp_regularization_value", 0)
    h:setOptionValue("presolve", H.kHighsOffString)
    -- Presolve on triggers assert
    local expose_presolve_bug = false
    if expose_presolve_bug then
        h:setOptionValue("presolve", H.kHighsOffString)
        h:setOptionValue("presolve_reductions", 0)
        local lp = mip0(1.0, kHighsInf)
        h:passModel(lp)
        h:run()
    end

    local all_test = true -- false;//
    local lp_test = all_test or true
    local mip_test = all_test or false
    local qp_test = all_test or false

    local ok_test = all_test or false
    local ok_cost = 1.0
    local ok_hessian = 1.0
    local ok_col_lower = 0.0
    local ok_bound = 1.0

    -- If the costs are too small, it becomes a feasibility problem,
    -- so don't get the same objective value in testUserScale
    local small_cost_test = all_test or false
    local small_cost = 0.5e-4
    local small_col_lower = 1e-8
    local large_cost = 1e8
    local large_hessian = 1e4
    local large_bound = 1e8
    if lp_test then
        if ok_test then
            testLp(h, ok_cost, ok_col_lower, ok_bound)
        end
        if small_cost_test then
            testLp(h, small_cost, small_col_lower, ok_bound)
        end
        testLp(h, large_cost, small_col_lower, ok_bound)
        testLp(h, ok_cost, small_col_lower, large_bound)
        testLp(h, large_cost, small_col_lower, large_bound)
    end

    if mip_test then
        if ok_test then
            testMip(h, ok_cost, ok_col_lower, ok_bound)
        end

        if small_cost_test then
            testMip(h, small_cost, small_col_lower, ok_bound)
        end
        testMip(h, large_cost, small_col_lower, ok_bound)
        testMip(h, ok_cost, small_col_lower, large_bound)
        testMip(h, large_cost, small_col_lower, large_bound)
    end

    if qp_test then
        if ok_test then
            testQp(h, ok_cost, ok_hessian, ok_col_lower, ok_bound)
        end
        -- QP solver can't handle small costs and Hessian
        testQp(h, large_cost, ok_hessian, ok_col_lower, ok_bound)
        testQp(h, ok_cost, ok_hessian, small_col_lower, large_bound)
        testQp(h, large_cost, large_hessian, small_col_lower, large_bound)
    end

    Highs.resetThreadScheduler(true)
end)
