-- Ported from check/TestLogging.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsStatus = H.HighsStatus

local dev_run = false

TEST_CASE("logging", "[highs_logging]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "logging"
    os.execute("mkdir -p tests/tmp")
    local log_file = "tests/tmp/" .. test_name .. ".log"
    local model
    local model_file
    local return_status

    model = "avgas"
    model_file = "tests/instances/" .. model .. ".mps"

    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    -- By default, initial output is just to to console
    return_status = highs:readModel(model_file)
    REQUIRE(return_status == HighsStatus.kOk)

    -- Setting log_file to a non-empty string opens the file
    highs:setOptionValue(H.kLogFileString, log_file)

    return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)

    -- Setting log_file to an empty string closes the file and prevents
    -- further logging to file
    highs:setOptionValue(H.kLogFileString, "")

    -- Setting log_to_console false suppresses logging to console
    highs:setOptionValue("log_to_console", false)
    -- Writing out the the info should puroduce no output to console or file
    highs:run()

    -- Setting log_to_console true restores logging to console
    highs:setOptionValue("log_to_console", true)
    -- Writing out the the info should puroduce output to console
    highs:run()

    if not dev_run then os.remove(log_file) end

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("no-logging", "[highs_logging]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local model
    local model_file
    local log_file
    local return_status

    model = "adlittle"
    model_file = "tests/instances/" .. model .. ".mps"

    local highs = Highs.new()
    if not dev_run then highs:setOptionValue("output_flag", false) end
    return_status = highs:readModel(model_file)
    REQUIRE(return_status == HighsStatus.kOk)

    return_status = highs:run()
    REQUIRE(return_status == HighsStatus.kOk)

    Highs.resetThreadScheduler(true)
end)
