-- Ported from check/TestCallbacks.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local kHighsInf = H.kHighsInf

local dev_run = false -- true;--

local egout_optimal_objective = 568.1007
local egout_objective_target = 610
local adlittle_ipm_iteration_limit = 5
local adlittle_simplex_iteration_limit = 30

local primal1_qp_iteration_limit = 5

local kLogBufferSize = H.kIoBufferSize
local kUserCallbackNoData = -1
local kUserCallbackData = 99

-- `char printed_log[kLogBufferSize];` in the original: the C string is a Lua
-- string here
local printed_log = ""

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

-- The structs of the original are plain tables:
--
--   MipData:          num_col, integrality
--   UserMipSolution:  optimal_objective_value, optimal_solution,
--                     require_external_solution_query_origin
--
-- Where the original passes a pointer to a double as user_callback_data
-- (read and written by the callback as `*(double*)user_callback_data`), the
-- port passes a vector of one entry, read and written as
-- `user_callback_data[0]`. Where it passes an int cast to a pointer, the port
-- passes the number itself.

-- Callback that saves message for comparison
local function myLogCallback(callback_type, message, data_out, data_in, user_callback_data)
    printed_log = message
end

local function userMipSolutionCallback(callback_type, message, data_out, data_in, user_callback_data)
    if dev_run then
        -- (the original prints the objective, the bounds and, if there are
        -- fewer than 50 of them, the values of the integer variables)
        local callback_data = copy(user_callback_data)
        local num_col = callback_data.num_col
        local integrality = callback_data.integrality
        local num_integer = 0
        for iCol = 0, num_col - 1 do
            if integrality[iCol] == H.HighsVarType.kInteger then num_integer = num_integer + 1 end
        end
    end
end

local function userInterruptCallback(callback_type, message, data_out, data_in, user_callback_data)
    -- Extract local_callback_data from user_callback_data unless it
    -- is nullptr
    if callback_type == H.kCallbackMipImprovingSolution then
        -- Use local_callback_data to maintain the objective value from
        -- the previous callback
        assert(user_callback_data ~= nil)
        -- Extract the double value pointed to from void* user_callback_data
        local local_callback_data = user_callback_data[0]
        REQUIRE(local_callback_data >= data_out.objective_function_value)
        -- Update the double value pointed to from void* user_callback_data
        user_callback_data[0] = data_out.objective_function_value
    else
        local local_callback_data = kUserCallbackNoData
        if user_callback_data ~= nil then local_callback_data = user_callback_data end
        if user_callback_data ~= nil then
            REQUIRE(local_callback_data == kUserCallbackData)
        else
            REQUIRE(local_callback_data == kUserCallbackNoData)
        end
        if callback_type == H.kCallbackLogging then
            -- (the original prints the message)
        elseif callback_type == H.kCallbackSimplexInterrupt then
            data_in.user_interrupt = data_out.simplex_iteration_count >
                adlittle_simplex_iteration_limit
        elseif callback_type == H.kCallbackIpmInterrupt then
            data_in.user_interrupt =
                data_out.ipm_iteration_count > adlittle_ipm_iteration_limit
        elseif callback_type == H.kCallbackMipInterrupt then
            data_in.user_interrupt =
                data_out.objective_function_value < egout_objective_target
        end
    end
end

local function userMipCutPoolCallback(callback_type, message, data_out, data_in, user_callback_data)
    -- (the original only prints the cut pool, and only if dev_run)
end

local function userkMipUserSolution(callback_type, message, data_out, data_in, user_callback_data)
    local callback_data = copy(user_callback_data)
    if data_out.external_solution_query_origin ==
        callback_data.require_external_solution_query_origin then
        if data_out.mip_primal_bound >
            callback_data.optimal_objective_value then
            -- If current objective value is not optimal, pass the
            -- optimal solution as a user solution
            data_in.user_has_solution = true
            data_in.user_solution = H.vecCopy(callback_data.optimal_solution)
        end
    end
end

local function userkMipUserSetSolution(callback_type, message, data_out, data_in, user_callback_data)
    local callback_data = user_callback_data
    if data_out.external_solution_query_origin ==
        callback_data.require_external_solution_query_origin then
        data_in:setSolution(callback_data.optimal_solution.n,
            callback_data.optimal_solution)
    end
end

local function userkMipUserSetPartialSolution(callback_type, message, data_out, data_in, user_callback_data)
    local callback_data = user_callback_data
    if data_out.external_solution_query_origin ==
        callback_data.require_external_solution_query_origin then
        -- get every other index
        local index = H.vec()
        local value = H.vec()

        for i = 0, callback_data.optimal_solution.n - 1 do
            if i % 2 == 0 then
                H.vecPush(index, i)
                H.vecPush(value, callback_data.optimal_solution[i])
            end
        end

        data_in:setSolution(index.n, index, value)
        data_in:repairSolution()
    end
end

local function userQpCallback(callback_type, message, data_out, data_in, user_callback_data)
    -- Extract local_callback_data from user_callback_data unless it
    -- is nullptr
    if callback_type == H.kCallbackQpFirstFeasiblePoint then
        if dev_run then
            local num_solution_nz = 0
            for iCol = 0, data_out.qp_solution.n - 1 do
                if data_out.qp_solution[iCol] ~= 0 then num_solution_nz = num_solution_nz + 1 end
            end
        end
    elseif callback_type == H.kCallbackQpInterrupt then
        data_in.user_interrupt =
            data_out.qpasm_iteration_count > primal1_qp_iteration_limit
    end
end

local function userDataCallback(callback_type, message, data_out, data_in, user_callback_data)
    assert(callback_type == H.kCallbackMipInterrupt or
        callback_type == H.kCallbackMipLogging or
        callback_type == H.kCallbackMipImprovingSolution)
end

TEST_CASE("my-callback-logging", "[highs_callback]", function()
    if not H.HighsLogOptions then SKIP("pending: HighsLogOptions (package 2)") end
    local output_flag = true -- Still runs quietly
    local log_to_console = false
    local log_dev_level = H.kHighsLogDevLevelInfo
    local log_options = H.HighsLogOptions.new()
    log_options:clear()
    log_options.log_stream = io.stdout
    -- Pointers to the three locals in the original: the values themselves here
    log_options.output_flag = output_flag
    log_options.log_to_console = log_to_console
    log_options.log_dev_level = log_dev_level
    log_options.user_callback = myLogCallback
    log_options.user_callback_active = true

    H.highsLogDev(log_options, H.HighsLogType.kInfo, "Hi %s!", "HiGHS")
    REQUIRE(printed_log == "Hi HiGHS!")

    -- Check that nothing is printed if the type is VERBOSE when
    -- log_dev_level is kHighsLogDevLevelInfo;
    printed_log = ""
    H.highsLogDev(log_options, H.HighsLogType.kVerbose, "Hi %s!", "HiGHS")
    REQUIRE(printed_log == "")

    do
        -- A buffer of the size of printed_log filled with 'H', with the
        -- terminating zero in its last entry but one: a C string of
        -- kLogBufferSize - 2 characters
        local long_message = string.rep("H", kLogBufferSize - 2)
        H.highsLogDev(log_options, H.HighsLogType.kInfo, long_message)
        REQUIRE(printed_log:sub(1, 4) == "HHHH")
        REQUIRE(#printed_log <= kLogBufferSize)
    end

    H.highsLogUser(log_options, H.HighsLogType.kInfo, "Hello %s!\n", "HiGHS")
    REQUIRE(#printed_log > 9)
    REQUIRE(printed_log == "Hello HiGHS!\n")

    do
        local long_message = string.rep("H", kLogBufferSize - 2)
        H.highsLogUser(log_options, H.HighsLogType.kWarning, long_message)
        REQUIRE(printed_log:find("HHHH", 1, true) ~= nil)
        REQUIRE(#printed_log <= kLogBufferSize)
    end
end)

TEST_CASE("highs-callback-logging", "[highs_callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Uses userInterruptCallback to start logging lines with
    -- "userInterruptCallback(kUserCallbackData): " since
    -- Highs::setCallback has second argument p_user_callback_data
    local filename = "tests/instances/avgas.mps"
    local user_callback_data = kUserCallbackData
    local p_user_callback_data = user_callback_data
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setCallback(userInterruptCallback, p_user_callback_data)
    highs:startCallback(H.kCallbackLogging)
    highs:readModel(filename)
    highs:run()

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-callback-solution-basis-logging", "[highs_callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename = "tests/instances/avgas.mps"
    local user_callback_data = kUserCallbackData
    local p_user_callback_data = user_callback_data
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(filename)
    highs:run()
    highs:setCallback(userInterruptCallback, p_user_callback_data)
    highs:startCallback(H.kCallbackLogging)
    if dev_run then highs:writeSolution("", H.kSolutionStylePretty) end
    if dev_run then highs:writeBasis("") end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-callback-simplex-interrupt", "[highs_callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename = "tests/instances/adlittle.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setCallback(userInterruptCallback)
    highs:startCallback(H.kCallbackSimplexInterrupt)
    highs:readModel(filename)
    local status = highs:run()
    REQUIRE(status == HighsStatus.kWarning)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInterrupt)
    REQUIRE(highs:getInfo().simplex_iteration_count >
        adlittle_simplex_iteration_limit)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-callback-ipm-interrupt", "[highs_callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename = "tests/instances/adlittle.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setCallback(userInterruptCallback)
    highs:startCallback(H.kCallbackIpmInterrupt)
    highs:readModel(filename)
    highs:setOptionValue("solver", H.kIpxString)
    REQUIRE(highs:run() == HighsStatus.kWarning)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInterrupt)
    REQUIRE(highs:getInfo().ipm_iteration_count ==
        adlittle_ipm_iteration_limit + 1)

    highs:readModel(filename)

    -- `HighsExternalApi::isAvailable<HighsExtras::hipo>()` in the original;
    -- without H.HighsExternalApi HiPO is not available, as in
    -- lp_data/HighsSolve.lua and HighsOptions.lua
    if H.HighsExternalApi and H.HighsExternalApi.isAvailable(H.HighsExtras.hipo) then
        REQUIRE(highs:setOptionValue("solver", H.kHipoString) == HighsStatus.kOk)
        REQUIRE(highs:run() == HighsStatus.kWarning)
        REQUIRE(highs:getModelStatus() == HighsModelStatus.kInterrupt)
        REQUIRE(highs:getInfo().ipm_iteration_count ==
            adlittle_ipm_iteration_limit + 1)
    end
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-callback-mip-interrupt", "[highs_callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename = "tests/instances/egout.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setCallback(userInterruptCallback)
    highs:startCallback(H.kCallbackMipInterrupt)
    highs:readModel(filename)
    local status = highs:run()
    REQUIRE(status == HighsStatus.kWarning)
    REQUIRE(highs:getModelStatus() == HighsModelStatus.kInterrupt)
    REQUIRE(highs:getInfo().objective_function_value > egout_optimal_objective)

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-callback-mip-improving", "[highs_callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename = "tests/instances/egout.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve", H.kHighsOffString)
    -- A double and a pointer to it in the original: a vector of one entry
    local user_callback_data = H.vec(kHighsInf)
    local p_user_callback_data = user_callback_data
    highs:setCallback(userInterruptCallback, p_user_callback_data)
    highs:startCallback(H.kCallbackMipImprovingSolution)
    highs:readModel(filename)
    highs:run()

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-callback-mip-data", "[highs_callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename = "tests/instances/egout.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:setCallback(userDataCallback)
    highs:startCallback(H.kCallbackMipImprovingSolution)
    highs:startCallback(H.kCallbackMipLogging)
    highs:readModel(filename)
    highs:run()

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-callback-mip-solution", "[highs_callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename = "tests/instances/egout.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:readModel(filename)
    -- To print the values of the integer variables in the callback,
    -- need the number of columns and the integrality. Set this up in a
    -- struct to be passed via user_callback_data
    local lp = copy(highs:getLp())
    local user_callback_data = {}
    user_callback_data.num_col = lp.num_col_
    user_callback_data.integrality = lp.integrality_
    local p_user_callback_data = user_callback_data

    highs:setCallback(userMipSolutionCallback, p_user_callback_data)
    highs:startCallback(H.kCallbackMipSolution)
    highs:run()

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-callback-mip-cut-pool", "[highs_callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename = "tests/instances/flugpl.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(filename)
    highs:setCallback(userMipCutPoolCallback)
    highs:startCallback(H.kCallbackMipGetCutPool)
    highs:run()

    Highs.resetThreadScheduler(true)
end)

local function runMipUserSolutionTest(callback_function)
    local model = H.vec("p0548", "flugpl", "gt2", "egout",
        "sp150x300d")
    local require_origin = H.vec(0, 1, 2, 3, 4) --, 4, 5, 6};
    assert(model.n == require_origin.n)
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_rel_gap", 0)
    local from_model = 0
    local to_model = model.n
    for iModel = from_model, to_model - 1 do
        local filename = "tests/instances/" .. model[iModel] .. ".mps"
        highs:readModel(filename)
        highs:run()
        local optimal_solution = H.vecCopy(highs:getSolution().col_value)
        local objective_function_value0 = highs:getInfo().objective_function_value
        highs:clearSolver()

        local user_callback_data = {}
        user_callback_data.optimal_objective_value = objective_function_value0
        user_callback_data.optimal_solution = H.vecCopy(optimal_solution)
        user_callback_data.require_external_solution_query_origin =
            require_origin[iModel]
        local p_user_callback_data = user_callback_data

        highs:setCallback(callback_function, p_user_callback_data)
        highs:startCallback(H.kCallbackMipUserSolution)
        highs:run()
        highs:stopCallback(H.kCallbackMipUserSolution)
        local objective_function_value1 = highs:getInfo().objective_function_value
        local objective_diff =
            math.abs(objective_function_value1 - objective_function_value0) /
            math.max(1.0, math.abs(objective_function_value0))
        REQUIRE(objective_diff < 1e-12)
    end
    Highs.resetThreadScheduler(true)
end

TEST_CASE("highs-callback-mip-user-solution", "[highs-callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    runMipUserSolutionTest(userkMipUserSolution)
end)

TEST_CASE("highs-callback-mip-user-set-solution", "[highs-callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    runMipUserSolutionTest(userkMipUserSetSolution)
end)

TEST_CASE("highs-callback-mip-user-set-partial-solution", "[highs-callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    runMipUserSolutionTest(userkMipUserSetPartialSolution)
end)

-- HighsCCallbackType
local function cstyle_userCallback(callback_type, message, data_out, data_in, user_callback_data)
    local cbType = callback_type
    local cbOut = data_out.cbdata

    assert(user_callback_data ~= nil)
    local local_callback_data = user_callback_data[0]

    -- (if dev_run, the original prints a line that depends on cbType)

    if cbType == H.HighsCallbackType.kCallbackMipLogging or
        cbType == H.HighsCallbackType.kCallbackMipInterrupt then
        data_in.user_interrupt = true
    end
end

-- test that the c callback also works in c++
TEST_CASE("highs-callback-mip-user-solution-c", "[highs-callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename = "tests/instances/egout.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("presolve", H.kHighsOffString)
    highs:readModel(filename)

    -- A double and a pointer to it in the original: a vector of one entry
    local my_callback_data = H.vec(5.5)
    highs:setCallbackC(cstyle_userCallback, my_callback_data)
    highs:startCallback(H.kCallbackMipSolution)

    highs:run()
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("highs-callback-qpasm", "[highs_callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local filename = "tests/instances/primal1.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(filename)
    local p_user_callback_data = nil

    highs:setCallback(userQpCallback, p_user_callback_data)
    highs:startCallback(H.kCallbackQpFirstFeasiblePoint)
    highs:startCallback(H.kCallbackQpInterrupt)
    highs:run()
    REQUIRE(highs:getInfo().qp_iteration_count == 6)
    Highs.resetThreadScheduler(true)
end)

TEST_CASE("issue-3340", "[highs_callback]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    -- struct Offer { solution, primal_bound_at_query } in the original: a
    -- plain table

    local n = 40
    local cost, lower, upper = H.vecNew(n + 1, 0), H.vecNew(n + 1, 0), H.vecNew(n + 1, 1)
    local index = H.vecNew(n, 0)
    local weight = H.vecNew(n, 0)
    for i = 0, n - 1 do
        cost[i] = -(10 + (i * 37) % 23)
        index[i] = i
        weight[i] = 5 + (i * 53) % 19
    end
    -- column n is fixed at 1: presolve moves its cost into the offset
    cost[n] = 1e6
    lower[n] = 1
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:setOptionValue("mip_heuristic_effort", 0.0)
    highs:setOptionValue("mip_heuristic_run_feasibility_jump", false)
    highs:addCols(n + 1, cost, lower, upper, 0, nil,
        nil, nil)
    local integrality = H.vecNew(n, H.HighsVarType.kInteger)
    highs:changeColsIntegrality(0, n - 1, integrality)
    highs:addRow(-kHighsInf, 97, n, index, weight)

    highs:run()
    local offer = { solution = H.vec(), primal_bound_at_query = H.vec() }
    offer.solution = H.vecCopy(highs:getSolution().col_value)
    local optimum = highs:getInfo().objective_function_value
    highs:clearSolver()

    -- Start from a poor solution: item 0 only.
    local start = H.HighsSolution.new()
    H.vecAssign(start.col_value, n + 1, 0)
    start.col_value[0] = 1
    start.col_value[n] = 1
    highs:setSolution(start)

    -- Offer the optimum at the first user-solution query; record the primal
    -- bound at each query.
    highs:setCallback(
        function(callback_type, message, data_out, data_in, user_data)
            local offer = user_data
            if offer.primal_bound_at_query.n == 0 then
                data_in.user_has_solution = true
                data_in.user_solution = H.vecCopy(offer.solution)
            end
            H.vecPush(offer.primal_bound_at_query, data_out.mip_primal_bound)
        end,
        offer)
    highs:startCallback(H.kCallbackMipUserSolution)
    highs:run()

    for q = 0, offer.primal_bound_at_query.n - 1 do
        if q > 0 then REQUIRE(offer.primal_bound_at_query[q] == optimum) end
    end

    Highs.resetThreadScheduler(true)
end)
