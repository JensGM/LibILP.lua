-- Ported from check/TestSetup.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local HighsStatus = H.HighsStatus

local dev_run = false

-- No commas in test case name.
TEST_CASE("correct-print-status", "[highs_test_setup]", function()
    if not H.highsStatusToString then SKIP("pending: highsStatusToString (package 1)") end
    local str = H.highsStatusToString(HighsStatus.kOk)
    REQUIRE(str == "OK")
    str = H.highsStatusToString(HighsStatus.kWarning)
    REQUIRE(str == "Warning")
    str = H.highsStatusToString(HighsStatus.kError)
    REQUIRE(str == "Error")
end)
