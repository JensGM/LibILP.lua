-- Ported from check/TestMultiObjective.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()

local Highs = H.Highs
local HighsLp = H.HighsLp
local HighsStatus = H.HighsStatus
local HighsVarType = H.HighsVarType
local kHighsInf = H.kHighsInf

local dev_run = false

-- C++ copies a struct on assignment; Lua does not.
local function copy(value)
    if type(value) ~= "table" then return value end
    local result = {}
    for key, item in pairs(value) do result[key] = copy(item) end
    return setmetatable(result, getmetatable(value))
end

local function smallDoubleDifference(v0, v1)
    local difference = math.abs(v0 - v1)
    return difference < 1e-4
end

TEST_CASE("multi-objective", "[util]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local lp = HighsLp.new()
    lp.num_col_ = 2
    lp.num_row_ = 3
    lp.col_cost_ = H.vec(0, 0)
    lp.col_lower_ = H.vec(0, 0)
    lp.col_upper_ = H.vec(kHighsInf, kHighsInf)
    lp.row_lower_ = H.vec(-kHighsInf, -kHighsInf, -kHighsInf)
    lp.row_upper_ = H.vec(18, 8, 14)
    lp.a_matrix_.start_ = H.vec(0, 3, 6)
    lp.a_matrix_.index_ = H.vec(0, 1, 2, 0, 1, 2)
    lp.a_matrix_.value_ = H.vec(3, 1, 1, 1, 1, 2)
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)

    for k = 0, 1 do
        -- Pass 0 is continuous; pass 1 integer
        for l = 0, 1 do
            -- Pass 0 is with unsigned weights and coefficients
            local obj_mu = l == 0 and 1 or -1

            if k == 0 then
                H.vecClear(lp.integrality_)
            elseif k == 1 then
                lp.integrality_ = H.vec(HighsVarType.kInteger, HighsVarType.kInteger)
            end
            h:passModel(lp)

            h:setOptionValue("blend_multi_objectives", true)

            local linear_objective = H.HighsLinearObjective.new()
            local linear_objectives = H.vec()
            REQUIRE(h:clearLinearObjectives() == HighsStatus.kOk)

            -- Begin with an illegal linear objective
            linear_objective.weight = -obj_mu
            linear_objective.offset = -obj_mu
            linear_objective.coefficients = H.vec(obj_mu * 1, obj_mu * 1, obj_mu * 0)
            linear_objective.abs_tolerance = 0.0
            linear_objective.rel_tolerance = 0.0
            REQUIRE(h:addLinearObjective(linear_objective) == HighsStatus.kError)
            -- Now legalise the linear objective so LP has nonunique optimal
            -- solutions on the line joining (2, 6) and (5, 3)
            linear_objective.coefficients = H.vec(obj_mu * 1, obj_mu * 1)
            REQUIRE(h:addLinearObjective(linear_objective) == HighsStatus.kOk)

            REQUIRE(h:run() == HighsStatus.kOk)
            h:writeSolution("", H.kSolutionStylePretty)
            REQUIRE(smallDoubleDifference(h:getInfo().objective_function_value, -7))
            -- Save the linear objective for the next
            H.vecPush(linear_objectives, copy(linear_objective))

            -- Add a second linear objective with a very small minimization
            -- weight that should push the optimal solution to (2, 6)
            linear_objective.weight = obj_mu * 1e-4
            linear_objective.offset = 0
            linear_objective.coefficients = H.vec(obj_mu * 1, obj_mu * 0)
            REQUIRE(h:addLinearObjective(linear_objective) == HighsStatus.kOk)

            REQUIRE(h:run() == HighsStatus.kOk)
            h:writeSolution("", H.kSolutionStylePretty)
            REQUIRE(smallDoubleDifference(h:getSolution().col_value[0], 2))
            REQUIRE(smallDoubleDifference(h:getSolution().col_value[1], 6))
            H.vecPush(linear_objectives, copy(linear_objective))

            REQUIRE(h:clearLinearObjectives() == HighsStatus.kOk)
            REQUIRE(h:passLinearObjectives(2, linear_objectives) ==
                HighsStatus.kOk)
            REQUIRE(h:run() == HighsStatus.kOk)
            h:writeSolution("", H.kSolutionStylePretty)
            REQUIRE(smallDoubleDifference(h:getSolution().col_value[0], 2))
            REQUIRE(smallDoubleDifference(h:getSolution().col_value[1], 6))

            -- Set illegal priorities - that can be passed OK since
            -- blend_multi_objectives = true
            linear_objectives[0].priority = 0
            linear_objectives[1].priority = 0
            REQUIRE(h:passLinearObjectives(2, linear_objectives) ==
                HighsStatus.kOk)

            -- Now test lexicographic optimization
            h:setOptionValue("blend_multi_objectives", false)

            REQUIRE(h:run() == HighsStatus.kError)

            REQUIRE(h:passLinearObjectives(2, linear_objectives) ==
                HighsStatus.kError)

            linear_objectives[0].priority = 10
            REQUIRE(h:passLinearObjectives(2, linear_objectives) ==
                HighsStatus.kOk)

            REQUIRE(h:run() == HighsStatus.kOk)
            h:writeSolution("", H.kSolutionStylePretty)
            REQUIRE(smallDoubleDifference(h:getSolution().col_value[0], 2))
            REQUIRE(smallDoubleDifference(h:getSolution().col_value[1], 6))

            -- Back to blending
            h:setOptionValue("blend_multi_objectives", true)
            --  h:setOptionValue("output_flag", true)
            REQUIRE(h:clearLinearObjectives() == HighsStatus.kOk)
            linear_objectives[0].coefficients = H.vec(obj_mu * 1.0001, obj_mu * 1)
            linear_objectives[0].abs_tolerance = 1e-5
            linear_objectives[0].rel_tolerance = 0.05
            linear_objectives[1].weight = obj_mu * 1e-3
            REQUIRE(h:passLinearObjectives(1, linear_objectives) ==
                HighsStatus.kOk)

            REQUIRE(h:run() == HighsStatus.kOk)
            h:writeSolution("", H.kSolutionStylePretty)

            REQUIRE(h:passLinearObjectives(2, linear_objectives) ==
                HighsStatus.kOk)

            REQUIRE(h:run() == HighsStatus.kOk)
            h:writeSolution("", H.kSolutionStylePretty)

            -- Back to lexicographic optimization
            h:setOptionValue("blend_multi_objectives", false)

            REQUIRE(h:run() == HighsStatus.kOk)
            h:writeSolution("", H.kSolutionStylePretty)

            if k == 0 then
                REQUIRE(smallDoubleDifference(h:getSolution().col_value[0], 4.9))
                REQUIRE(smallDoubleDifference(h:getSolution().col_value[1], 3.1))
            else
                REQUIRE(smallDoubleDifference(h:getSolution().col_value[0], 5))
                REQUIRE(smallDoubleDifference(h:getSolution().col_value[1], 3))
            end

            linear_objectives[0].abs_tolerance = kHighsInf

            REQUIRE(h:passLinearObjectives(2, linear_objectives) ==
                HighsStatus.kOk)

            REQUIRE(h:run() == HighsStatus.kOk)
            h:writeSolution("", H.kSolutionStylePretty)

            if k == 0 then
                REQUIRE(smallDoubleDifference(h:getSolution().col_value[0], 1.30069))
                REQUIRE(smallDoubleDifference(h:getSolution().col_value[1], 6.34966))
            else
                REQUIRE(smallDoubleDifference(h:getSolution().col_value[0], 2))
                REQUIRE(smallDoubleDifference(h:getSolution().col_value[1], 6))
            end
        end
    end

    h:resetThreadScheduler(true)
end)
