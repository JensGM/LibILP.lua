-- Ported from check/TestICrash.cpp, HiGHS 1.16.0. MIT licence.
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
local kOptimalQap04 = 32

-- No commas in test case name.
TEST_CASE("icrash-qap04", "[highs_presolve]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.Highs.getICrashInfo then SKIP("pending: Highs:getICrashInfo (package 9)") end
    local filename = "tests/instances/qap04.mps"

    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    local highs_status = highs:readModel(filename)
    REQUIRE(highs_status == HighsStatus.kOk)

    local options = H.HighsOptions.new()

    options.icrash = true
    options.icrash_starting_weight = 10
    options.icrash_approx_iter = 100
    options.simplex_strategy = H.kSimplexStrategyPrimal
    options.output_flag = dev_run

    highs_status = highs:passOptions(options)
    REQUIRE(highs_status == HighsStatus.kOk)

    local run_status = highs:run()
    REQUIRE(run_status == HighsStatus.kOk)

    local info = copy(highs:getICrashInfo())

    -- assert objective is close enough to the optimal one
    -- c'x
    REQUIRE(math.abs(info.final_lp_objective - kOptimalQap04) < 0.18)

    -- assert residual is below threshold
    REQUIRE(info.final_residual_norm_2 >= -1e08)
    REQUIRE(info.final_residual_norm_2 < 1e08)

    Highs.resetThreadScheduler(true)
end)
