-- Ported from check/TestIO.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs
local HighsLogType = H.HighsLogType

local dev_run = false

local kLogBufferSize = H.kIoBufferSize
local kLogUserCallbackNoData = -1
local kLogUserCallbackData = 99

-- char alt_printed_log[kLogBufferSize] in the original: here a Lua string
local alt_printed_log = ""

-- Callback that saves message for comparison
local function myLogCallback(type, message, user_log_callback_data)
    alt_printed_log = message
end

TEST_CASE("run-callback", "[highs_io]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    -- Uses userLogCallback to start logging lines with
    -- "userLogCallback(kLogUserCallbackNoData): " since
    -- Highs::setLogCallback has no second argument so
    -- user_log_callback_data will be nullptr
    local filename = "tests/instances/avgas.mps"
    local highs = Highs.new()
    highs:setOptionValue("output_flag", dev_run)
    highs:readModel(filename)
    highs:run()

    Highs.resetThreadScheduler(true)
end)

TEST_CASE("log-callback", "[highs_io]", function()
    if not H.HighsLogOptions then SKIP("pending: HighsLogOptions (package 2)") end
    local output_flag = true
    local log_to_console = false
    local log_dev_level = H.kHighsLogDevLevelInfo
    local log_options = H.HighsLogOptions.new()
    log_options.log_stream = io.stdout
    -- The original stores pointers to the three locals (&output_flag, ...): here
    -- the fields hold the values
    log_options.output_flag = output_flag
    log_options.log_to_console = log_to_console
    log_options.log_dev_level = log_dev_level
    log_options.user_log_callback = myLogCallback

    H.highsLogDev(log_options, HighsLogType.kInfo, "Hi %s!", "HiGHS")
    REQUIRE(alt_printed_log == "Hi HiGHS!")

    -- Check that nothing is printed if the type is VERBOSE when
    -- log_dev_level is kHighsLogDevLevelInfo;
    alt_printed_log = ""
    H.highsLogDev(log_options, HighsLogType.kVerbose, "Hi %s!", "HiGHS")
    REQUIRE(alt_printed_log == "")

    do
        -- The original fills a char array of sizeof(alt_printed_log) with 'H' and
        -- puts '\0' in its last entry but one (and '\n' in its last): as a C
        -- string, that is kLogBufferSize - 2 times 'H'
        local long_message = string.rep("H", kLogBufferSize - 2)
        H.highsLogDev(log_options, HighsLogType.kInfo, long_message)
        REQUIRE(alt_printed_log:sub(1, 4) == "HHHH")
        REQUIRE(#alt_printed_log <= kLogBufferSize)
    end

    H.highsLogUser(log_options, HighsLogType.kInfo, "Hello %s!\n", "HiGHS")
    REQUIRE(#alt_printed_log > 9)
    REQUIRE(alt_printed_log == "Hello HiGHS!\n")

    do
        -- As above: kLogBufferSize - 2 times 'H'
        local long_message = string.rep("H", kLogBufferSize - 2)
        H.highsLogUser(log_options, HighsLogType.kWarning, long_message)
        REQUIRE(alt_printed_log:find("HHHH", 1, true) ~= nil)
        REQUIRE(#alt_printed_log <= kLogBufferSize)
    end
end)

-- user_callback_data is the open file (a FILE* in the original)
local userLoggingCallback = function(callback_type, message, data_out, data_in, user_callback_data)
    user_callback_data:write(message)
end

TEST_CASE("console-file-callback-log", "[highs_io]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local test_name = "console-file-callback-log"
    os.execute("mkdir -p tests/tmp")
    local test_highs_log = "tests/tmp/" .. test_name .. ".log"
    local test_user_log = "tests/tmp/" .. test_name .. "user.log"
    local filename = "tests/instances/avgas.mps"
    local h = Highs.new()
    h:setOptionValue("output_flag", dev_run)
    h:readModel(filename)
    local file
    -- Run through all 8 possibilities of console/file/callback logging
    -- on/off
    --
    -- Console logging appearing appropriately can only be tested by eye
    -- in debug, the others are tested by the log/callback file existing
    h:setOptionValue("output_flag", true)
    for k = 0, 7 do
        local callback_log = bit.band(k, 1) ~= 0
        local file_log = bit.band(k, 2) ~= 0
        local console_log = bit.band(k, 4) ~= 0 and dev_run
        h:setOptionValue("log_to_console", console_log)
        if file_log then h:openLogFile(test_highs_log) end
        if callback_log then
            file = io.open(test_user_log, "w")
            h:setCallback(userLoggingCallback, file)
            h:startCallback(H.kCallbackLogging)
        end
        h:run()
        if file_log then
            h:closeLogFile()
            local fin = io.open(test_highs_log, "r")
            local exists = fin ~= nil
            REQUIRE(exists)
            fin:close()
            os.remove(test_highs_log)
            h:openLogFile("")
        else
            local fin = io.open(test_highs_log, "r")
            local exists = fin ~= nil
            REQUIRE(not exists)
        end
        if callback_log then
            file:close()
            h:stopCallback(H.kCallbackLogging)
            local fin = io.open(test_user_log, "r")
            local exists = fin ~= nil
            REQUIRE(exists)
            fin:close()
            os.remove(test_user_log)
        else
            local fin = io.open(test_user_log, "r")
            local exists = fin ~= nil
            REQUIRE(not exists)
        end
    end

    os.remove(test_highs_log)
    os.remove(test_user_log)
    Highs.resetThreadScheduler(true)
end)
