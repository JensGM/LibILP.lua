-- Ported from check/TestRanging.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local SpecialLps = dofile("tests/ported/SpecialLps.lua")
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsBasisStatus = H.HighsBasisStatus
local kHighsInf = H.kHighsInf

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

-- The original declares its helper functions ahead of the cases and defines
-- them after; here they are defined first, in the original's order.

local function quietRun(highs)
    highs:setOptionValue("output_flag", false)
    local call_status = highs:run()
    if dev_run then highs:setOptionValue("output_flag", true) end
    do return call_status end

    -- (not reached in the original either: it follows the return)
    Highs.resetThreadScheduler(true)
end

-- The original prints a column header if dev_run; the printing is dropped.
local function colCostColumnHeader() end

-- The original prints a column header if dev_run; the printing is dropped.
local function colBoundcolumnHeader() end

-- The original prints a column header if dev_run; the printing is dropped.
local function rowBoundColumnHeader() end

-- `void assessNewBounds(double& lower, double& upper)`: the two in-out
-- scalars are passed in and their new values returned.
local function assessNewBounds(lower, upper)
    local difference = lower - upper
    if difference > 0 then
        if difference > 1e-10 then assert(lower < upper) end
        local average = (lower + upper) * 0.5
        lower = average
        upper = average
    end
    return lower, upper
end

local function modelStatusOk(highs)
    if highs:getModelStatus() == HighsModelStatus.kOptimal then return true end
    return false
end

local function testRanging(highs)
    local lp = H.HighsLp.new()
    local optimal_objective

    REQUIRE(highs:setBasis() == HighsStatus.kOk)
    highs:run()

    REQUIRE(modelStatusOk(highs))
    optimal_objective = highs:getObjectiveValue()

    local status, ranging = highs:getRanging()
    REQUIRE(status == HighsStatus.kOk)
    local basis = copy(highs:getBasis())
    assert(basis.valid)
    local solution = copy(highs:getSolution())

    local col_status = basis.col_status
    local row_status = basis.row_status
    local col_value = solution.col_value
    local col_dual = solution.col_dual
    local row_value = solution.row_value
    local row_dual = solution.row_dual

    lp = copy(highs:getLp())
    local numRow = lp.num_row_
    local numCol = lp.num_col_

    local relative_error_tolerance = 1e-10
    local relative_error_denominator = math.max(1.0, math.abs(optimal_objective))
    local initial_error_report_threshold = relative_error_tolerance / 1e6
    local error_report_threshold
    local num_relative_error = 0
    local sum_relative_error = 0
    local max_relative_error = 0
    local num_lines_printed

    local max_col_cost_relative_error = 0
    local max_col_cost_relative_error_col = -1
    local max_col_bound_relative_error = 0
    local max_col_bound_relative_error_col = -1
    local max_row_bound_relative_error = 0
    local max_row_bound_relative_error_row = -1
    local small_dim = 10

    local small_numCol = numCol < small_dim
    error_report_threshold = initial_error_report_threshold
    num_lines_printed = 0
    local test_all = true
    local test_all_col_cost = test_all
    local test_all_col_bound = test_all
    local test_all_row_bound = test_all
    local test_col_cost = math.min(0, numCol - 1)
    local test_col_bound = math.min(0, numCol - 1)
    local test_row_bound = math.min(0, numRow - 1)
    local from_i
    local to_i
    if test_all_col_cost then
        from_i = 0
        to_i = numCol
    else
        from_i = test_col_cost
        to_i = from_i + 1
    end
    for i = from_i, to_i - 1 do
        local col_cost_up_value = ranging.col_cost_up.value_[i]
        local col_cost_up_objective = ranging.col_cost_up.objective_[i]
        local col_cost_dn_value = ranging.col_cost_dn.value_[i]
        local col_cost_dn_objective = ranging.col_cost_dn.objective_[i]
        local cost = lp.col_cost_[i]
        local solved_up = 0
        local solved_dn = 0
        local error
        -- Col cost up ranging
        if col_cost_up_value < kHighsInf then
            highs:changeColCost(i, col_cost_up_value)
            highs:setBasis(basis)
            if test_all_col_cost then
                quietRun(highs)
            else
                highs:run()
            end
            REQUIRE(modelStatusOk(highs))
            solved_up = highs:getObjectiveValue()
            highs:changeColCost(i, cost)
            error = math.abs(solved_up - col_cost_up_objective)
        else
            solved_up = col_cost_up_objective
            error = 0
        end
        local relative_up_error = error / relative_error_denominator
        if relative_up_error >= relative_error_tolerance then
            num_relative_error = num_relative_error + 1
            if dev_run then REQUIRE(relative_up_error < relative_error_tolerance) end
        end
        max_relative_error = math.max(max_relative_error, relative_up_error)
        sum_relative_error = sum_relative_error + relative_up_error
        -- Col cost down ranging
        if col_cost_dn_value > -kHighsInf then
            highs:changeColCost(i, col_cost_dn_value)
            highs:setBasis(basis)
            if test_all_col_cost then
                quietRun(highs)
            else
                highs:run()
            end
            REQUIRE(modelStatusOk(highs))
            solved_dn = highs:getObjectiveValue()
            highs:changeColCost(i, cost)
            error = math.abs(solved_dn - col_cost_dn_objective)
        else
            solved_dn = col_cost_dn_objective
            error = 0
        end
        local relative_dn_error = error / relative_error_denominator
        if relative_dn_error >= relative_error_tolerance then
            num_relative_error = num_relative_error + 1
            if dev_run then REQUIRE(relative_up_error < relative_error_tolerance) end
        end
        max_relative_error = math.max(max_relative_error, relative_dn_error)
        sum_relative_error = sum_relative_error + relative_dn_error
        local relative_error = math.max(relative_up_error, relative_dn_error)
        if relative_error > max_col_cost_relative_error then
            max_col_cost_relative_error = relative_error
            max_col_cost_relative_error_col = i
        end
        if small_numCol or relative_error > error_report_threshold then
            if num_lines_printed % 50 == 0 then colCostColumnHeader() end
            error_report_threshold = 10 * error_report_threshold
            num_lines_printed = num_lines_printed + 1
        end
    end

    error_report_threshold = initial_error_report_threshold
    num_lines_printed = 0
    if test_all_col_bound then
        from_i = 0
        to_i = numCol
    else
        from_i = test_col_bound
        to_i = from_i + 1
    end
    for i = from_i, to_i - 1 do
        local col_bound_up_value = ranging.col_bound_up.value_[i]
        local col_bound_up_objective = ranging.col_bound_up.objective_[i]
        local col_bound_dn_value = ranging.col_bound_dn.value_[i]
        local col_bound_dn_objective = ranging.col_bound_dn.objective_[i]
        local lower = lp.col_lower_[i]
        local upper = lp.col_upper_[i]
        local new_lower
        local new_upper
        local solved_up = 0
        local solved_dn = 0
        local error
        -- Col bound up ranging
        if col_bound_up_value < kHighsInf then
            -- Free cols should not have a finite col_bound_up_value
            assert(col_status[i] ~= HighsBasisStatus.kZero)
            new_lower = lower
            new_upper = upper
            if col_status[i] ~= HighsBasisStatus.kBasic then
                -- Nonbasic
                if lower == upper then
                    new_lower = col_bound_up_value
                    new_upper = col_bound_up_value
                elseif col_status[i] == HighsBasisStatus.kLower then
                    new_lower = col_bound_up_value
                else
                    new_upper = col_bound_up_value
                end
            else
                new_lower = col_bound_up_value
            end
            new_lower, new_upper = assessNewBounds(new_lower, new_upper)
            highs:changeColBounds(i, new_lower, new_upper)
            highs:setBasis(basis)
            if test_all_col_bound then
                quietRun(highs)
            else
                highs:run()
            end
            REQUIRE(modelStatusOk(highs))
            solved_up = highs:getObjectiveValue()
            highs:changeColBounds(i, lower, upper)
            error = math.abs(solved_up - col_bound_up_objective)
        else
            solved_up = col_bound_up_objective
            error = 0
        end
        local relative_up_error = error / relative_error_denominator
        if relative_up_error >= relative_error_tolerance then
            num_relative_error = num_relative_error + 1
            if dev_run then REQUIRE(relative_up_error < relative_error_tolerance) end
        end
        max_relative_error = math.max(max_relative_error, relative_up_error)
        sum_relative_error = sum_relative_error + relative_up_error
        -- Col bound down ranging
        if col_bound_dn_value > -kHighsInf then
            -- Free cols should not have a finite col_bound_dn_value
            assert(col_status[i] ~= HighsBasisStatus.kZero)
            new_lower = lower
            new_upper = upper
            if col_status[i] ~= HighsBasisStatus.kBasic then
                -- Nonbasic
                if lower == upper then
                    new_lower = col_bound_dn_value
                    new_upper = col_bound_dn_value
                elseif col_status[i] == HighsBasisStatus.kLower then
                    new_lower = col_bound_dn_value
                else
                    new_upper = col_bound_dn_value
                end
            else
                new_upper = col_bound_dn_value
            end
            new_lower, new_upper = assessNewBounds(new_lower, new_upper)
            highs:changeColBounds(i, new_lower, new_upper)
            highs:setBasis(basis)
            if test_all_col_bound then
                quietRun(highs)
            else
                highs:run()
            end
            REQUIRE(modelStatusOk(highs))
            solved_dn = highs:getObjectiveValue()
            highs:changeColBounds(i, lower, upper)
            error = math.abs(solved_dn - col_bound_dn_objective)
        else
            solved_dn = col_bound_dn_objective
            error = 0
        end
        local relative_dn_error = error / relative_error_denominator
        if relative_dn_error >= relative_error_tolerance then
            num_relative_error = num_relative_error + 1
            if dev_run then REQUIRE(relative_up_error < relative_error_tolerance) end
        end
        max_relative_error = math.max(max_relative_error, relative_dn_error)
        sum_relative_error = sum_relative_error + relative_dn_error
        local relative_error = math.max(relative_up_error, relative_dn_error)
        if relative_error > max_col_bound_relative_error then
            max_col_bound_relative_error = relative_error
            max_col_bound_relative_error_col = i
        end
        if small_numCol or relative_error > error_report_threshold then
            if num_lines_printed % 50 == 0 then colBoundcolumnHeader() end
            error_report_threshold = 10 * error_report_threshold
            num_lines_printed = num_lines_printed + 1
        end
    end
    local small_numRow = numRow < small_dim
    error_report_threshold = initial_error_report_threshold
    num_lines_printed = 0
    if test_all_row_bound then
        from_i = 0
        to_i = numRow
    else
        from_i = test_row_bound
        to_i = from_i + 1
    end
    for i = from_i, to_i - 1 do
        local row_bound_up_value = ranging.row_bound_up.value_[i]
        local row_bound_up_objective = ranging.row_bound_up.objective_[i]
        local row_bound_dn_value = ranging.row_bound_dn.value_[i]
        local row_bound_dn_objective = ranging.row_bound_dn.objective_[i]
        local lower = lp.row_lower_[i]
        local upper = lp.row_upper_[i]
        local new_lower = lower
        local new_upper = upper
        local solved_up = 0
        local solved_dn = 0
        local error
        -- Row bound up ranging
        if row_bound_up_value < kHighsInf then
            -- Free rows should not have a finite row_bound_up_value
            assert(row_status[i] ~= HighsBasisStatus.kZero)
            new_lower = lower
            new_upper = upper
            if row_status[i] ~= HighsBasisStatus.kBasic then
                -- Nonbasic
                if lower == upper then
                    new_lower = row_bound_up_value
                    new_upper = row_bound_up_value
                elseif row_status[i] == HighsBasisStatus.kLower then
                    new_lower = row_bound_up_value
                else
                    new_upper = row_bound_up_value
                end
            else
                new_lower = row_bound_up_value
            end
            new_lower, new_upper = assessNewBounds(new_lower, new_upper)
            highs:changeRowBounds(i, new_lower, new_upper)
            highs:setBasis(basis)
            if test_all_row_bound then
                quietRun(highs)
            else
                highs:run()
            end
            REQUIRE(modelStatusOk(highs))
            solved_up = highs:getObjectiveValue()
            highs:changeRowBounds(i, lower, upper)
            error = math.abs(solved_up - row_bound_up_objective)
        else
            solved_up = row_bound_up_objective
            error = 0
        end
        local relative_up_error = error / relative_error_denominator
        if relative_up_error >= relative_error_tolerance then
            num_relative_error = num_relative_error + 1
            if dev_run then REQUIRE(relative_up_error < relative_error_tolerance) end
        end
        max_relative_error = math.max(max_relative_error, relative_up_error)
        sum_relative_error = sum_relative_error + relative_up_error
        -- Row bound down ranging
        if row_bound_dn_value > -kHighsInf then
            -- Free rows should not have a finite row_bound_dn_value
            assert(row_status[i] ~= HighsBasisStatus.kZero)
            new_lower = lower
            new_upper = upper
            if row_status[i] ~= HighsBasisStatus.kBasic then
                -- Nonbasic
                if lower == upper then
                    new_lower = row_bound_dn_value
                    new_upper = row_bound_dn_value
                elseif row_status[i] == HighsBasisStatus.kLower then
                    new_lower = row_bound_dn_value
                else
                    new_upper = row_bound_dn_value
                end
            else
                new_upper = row_bound_dn_value
            end
            new_lower, new_upper = assessNewBounds(new_lower, new_upper)
            highs:changeRowBounds(i, new_lower, new_upper)
            highs:setBasis(basis)
            if test_all_row_bound then
                quietRun(highs)
            else
                highs:run()
            end
            REQUIRE(modelStatusOk(highs))
            solved_dn = highs:getObjectiveValue()
            highs:changeRowBounds(i, lower, upper)
            error = math.abs(solved_dn - row_bound_dn_objective)
        else
            solved_dn = row_bound_dn_objective
            error = 0
        end
        local relative_dn_error = error / relative_error_denominator
        if relative_dn_error >= relative_error_tolerance then
            num_relative_error = num_relative_error + 1
            if dev_run then REQUIRE(relative_up_error < relative_error_tolerance) end
        end
        max_relative_error = math.max(max_relative_error, relative_dn_error)
        sum_relative_error = sum_relative_error + relative_dn_error
        local relative_error = math.max(relative_up_error, relative_dn_error)
        if relative_error > max_row_bound_relative_error then
            max_row_bound_relative_error = relative_error
            max_row_bound_relative_error_row = i
        end
        if small_numRow or relative_error > error_report_threshold then
            if num_lines_printed % 50 == 0 then rowBoundColumnHeader() end
            error_report_threshold = 10 * error_report_threshold
            num_lines_printed = num_lines_printed + 1
        end
    end
    REQUIRE(num_relative_error < 10)
    REQUIRE(max_relative_error < relative_error_tolerance)

    Highs.resetThreadScheduler(true)
end

TEST_CASE("Ranging-min", "[highs_test_ranging]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getRanging then SKIP("pending: Highs:getRanging (package 9)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local lp = H.HighsLp.new()
    local require_model_status
    local optimal_objective

    local from_file = true
    if from_file then
        local model_file = "tests/instances/adlittle.mps"
        REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
    else
        local special_lps = SpecialLps.new()
        require_model_status, optimal_objective = special_lps:blendingLp(lp)
        highs:passModel(lp)
    end
    testRanging(highs)
end)

TEST_CASE("Ranging-max", "[highs_test_ranging]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getRanging then SKIP("pending: Highs:getRanging (package 9)") end
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    local lp = H.HighsLp.new()
    local require_model_status
    local optimal_objective

    local from_file = true
    if from_file then
        local model_file = "tests/instances/afiro.mps"
        REQUIRE(highs:readModel(model_file) == HighsStatus.kOk)
        REQUIRE(highs:changeObjectiveSense(H.ObjSense.kMaximize) == HighsStatus.kOk)
    else
        local special_lps = SpecialLps.new()
        require_model_status, optimal_objective = special_lps:blendingMaxLp(lp)
        highs:passModel(lp)
    end
    testRanging(highs)
end)
