-- Ported from check/TestTspSolver.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()

local Highs = H.Highs

local dev_run = false
local double_equal_tolerance = 1e-5

TEST_CASE("tsp-p01", "[highs_test_tsp_solver]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    if not H.HighsMipSolver then SKIP("pending: the MIP solver (package 8)") end
    local filename
    filename = "tests/instances/p01.mps"
    local optimal_obective_value = 263
    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    highs:readModel(filename)
    highs:run()
    REQUIRE(highs:getObjectiveValue() == optimal_obective_value)

    highs:resetThreadScheduler(true)
end)
