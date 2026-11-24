-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/io/HighsIO.cpp and HighsIO.h, HiGHS 1.16.0. MIT licence.
--
-- IO methods for HiGHS. The port does not log (PORTING.md, "No output"): the
-- ported code does not call highsLogUser and highsLogDev. The functions
-- themselves are here, as in HiGHS, because a user's logging callback is
-- served by them and tests call them directly.
--
-- Calling conventions of this file:
--
--   FILE*      Anything with a method write(self, ...): the stream H.fopen
--              gives, H.stdout, or a Lua file handle. nil is a null pointer.
--   stdout     H.stdout. The game has no console: by default H.stdout
--              swallows what is written to it. The test support sets it to
--              io.stdout.
--   H.fopen(filename, mode)
--              The port's fopen for the modes "w" and "a": a stream whose
--              text goes to H.writeFile(filename, text) when it is flushed
--              or closed ("a" starts from H.readFile(filename)). nil if the
--              file cannot be written (in the game: always).
--   bool* output_flag, bool* log_to_console, HighsInt* log_dev_level
--              The three pointers of HighsLogOptions are plain fields
--              holding the value, nil for a null pointer. The log options of
--              a HighsOptions point into those options: there the fields are
--              read from the options (log_options.options_), so that
--              `options.output_flag = false` is seen at once, as in HiGHS.
--   highsLogUser(log_options, type, format, ...), highsLogDev(...),
--   highsFormatToString(format, ...)
--              printf formats, as string.format takes them.
--   user_log_callback(type, message, user_log_callback_data)
--   highsDoubleToString, highsGapToString return a Lua string (std::array<char, 32>).
--
-- Read from other packages when called: H.HIGHS_VERSION_MAJOR, _MINOR,
-- _PATCH and H.HIGHS_GITHASH (the `Highs` class) by highsLogHeader.
local H = LibILP.highs

local HighsLogType = H.HighsLogType
local kHighsInf = H.kHighsInf
local math_abs, math_floor, math_log10 = math.abs, math.floor, math.log10
local string_format, string_rep, string_sub = string.format, string.rep, string.sub
local setmetatable, rawget, tostring, select, table_concat = setmetatable, rawget, tostring, select, table.concat

local function enum(name, values)
    H[name] = values
    for key, value in pairs(values) do H[key] = value end
end

H.kIoBufferSize = 1024 -- 65536;
local kIoBufferSize = H.kIoBufferSize
-- The name HiGHS's tests give it (check/TestIO.cpp, TestCallbacks.cpp: kLogBufferSize = kIoBufferSize)
H.kLogBufferSize = H.kIoBufferSize

H.HighsFileType = { kMinimal = 0, kFull = 1, kMps = 2, kLp = 3, kMd = 4 }

-- const char* const HighsLogTypeTag[], indexed by HighsLogType
H.HighsLogTypeTag = { [0] = "", "", "", "", "WARNING: ", "ERROR:   " }
local HighsLogTypeTag = H.HighsLogTypeTag

enum("LogDevLevel", {
    kHighsLogDevLevelMin = 0,
    kHighsLogDevLevelNone = 0,
    kHighsLogDevLevelInfo = 1,
    kHighsLogDevLevelDetailed = 2,
    kHighsLogDevLevelVerbose = 3,
    kHighsLogDevLevelMax = 3,
})

-- C's stdout, for the port
H.stdout = H.stdout or { write = function() end, flush = function() end }

-- The port's fopen(filename, "w" or "a")
local Stream = {}
Stream.__index = Stream

function Stream:write(...)
    local parts = self.parts
    for index = 1, select("#", ...) do parts[#parts + 1] = tostring((select(index, ...))) end
    return self
end

function Stream:flush()
    local text = table_concat(self.parts)
    self.parts = { text }
    if H.writeFile then H.writeFile(self.filename, text) end
end

function Stream:close() self:flush() end

function H.fopen(filename, mode)
    if not H.writeFile then return nil end
    local text = ""
    if mode == "a" then text = (H.readFile and H.readFile(filename)) or "" end
    -- as fopen, the file is there (and, for "w", empty) once it is open
    if not H.writeFile(filename, text) then return nil end
    return setmetatable({ filename = filename, parts = { text } }, Stream)
end

local function fflush(file)
    if file.flush then file:flush() end
end

local HighsLogOptions = {}
H.HighsLogOptions = HighsLogOptions

-- The three fields that are pointers in HiGHS
local pointer_field = { output_flag = true, log_to_console = true, log_dev_level = true }

HighsLogOptions.__index = function(self, key)
    local method = HighsLogOptions[key]
    if method ~= nil then return method end
    if pointer_field[key] then
        -- &options.output_flag and so on, set by HighsOptions:setLogOptions()
        local options_ = rawget(self, "options_")
        if options_ ~= nil then return options_[key] end
    end
    return nil
end

function HighsLogOptions.new()
    return setmetatable({
        log_stream = nil,
        output_flag = nil,
        log_to_console = nil,
        log_dev_level = nil,
        user_log_callback = nil,
        user_log_callback_data = nil,
        user_callback = nil,
        user_callback_data = nil,
        user_callback_active = false,
        options_ = nil,
    }, HighsLogOptions)
end

-- HighsLogOptions other = log_options; (the pointers keep pointing where they did)
function HighsLogOptions:copy()
    local other = HighsLogOptions.new()
    for key, value in pairs(self) do other[key] = value end
    return other
end

-- Write the HiGHS version and copyright statement
function H.highsLogHeader(log_options, log_githash)
    local githash_string = H.HIGHS_GITHASH or ""
    local githash_text = log_githash and (" (git hash: " .. githash_string .. ")") or ""
    H.highsLogUser(log_options, HighsLogType.kInfo, "Running HiGHS %d.%d.%d%s: %s\n", H.HIGHS_VERSION_MAJOR or 1,
        H.HIGHS_VERSION_MINOR or 16, H.HIGHS_VERSION_PATCH or 0, githash_text, H.kHighsCopyrightStatement)
    -- (the notice of third-party software and the BLAS in use: the port has neither)
end

-- Convert a double number to a string using given tolerance
function H.highsDoubleToString(val, tolerance)
    local l = math_abs(val) == kHighsInf and 1.0 or
        (1.0 - tolerance + math_log10(H.stdmax(tolerance, math_abs(val)) / (tolerance)))
    -- int(l): truncation (l is not negative, but for a NaN, which C++ leaves undefined)
    l = l >= 0 and math_floor(l) or -math_floor(-l)
    if l == 0 then
        return "0"
    elseif l >= 1 and l <= 15 then
        return string_format("%." .. l .. "g", val)
    else
        return string_format("%.16g", val)
    end
end

-- Convert a MIP relative gap number to a string
function H.highsGapToString(gap)
    return H.highsDoubleToString(100.0 * gap, H.stdmax(H.stdmin(1e-2, 1e-1 * gap), 1e-6))
end

-- vsnprintf into a buffer of `size` characters: at most size - 1 of them
local function snprintf(size, format, ...)
    local text = string_format(format, ...)
    if #text > size - 1 then text = string_sub(text, 1, size - 1) end
    return text
end

-- For _single-line_ user logging with message type notification
--
-- Printing format: must contain exactly one "\n" at end of format
function H.highsLogUser(log_options_, type, format, ...)
    if not log_options_.output_flag then return end
    -- Log to a file if log_stream is not NULL or stdout, and to console
    -- if log_to_console is true
    local log_to_file = log_options_.log_stream ~= nil and log_options_.log_stream ~= H.stdout
    local log_to_console = log_options_.log_to_console
    local log_to_callback = log_options_.user_log_callback or
        (log_options_.user_callback and log_options_.user_callback_active)
    if not log_to_file and not log_to_console and not log_to_callback then return end
    -- highsLogUser should not be passed HighsLogType::kDetailed or
    -- HighsLogType::kVerbose
    local prefix = type == HighsLogType.kWarning or type == HighsLogType.kError
    local flush_streams = true
    -- Possibly write to log file
    if log_to_file then
        local log_stream = log_options_.log_stream
        if prefix then log_stream:write(string_format("%-9s", HighsLogTypeTag[type])) end
        log_stream:write(string_format(format, ...))
        if flush_streams then fflush(log_stream) end
    end
    -- Possibly write to console
    if log_to_console then
        local stdout = H.stdout
        if prefix then stdout:write(string_format("%-9s", HighsLogTypeTag[type])) end
        stdout:write(string_format(format, ...))
        if flush_streams then fflush(stdout) end
    end
    -- Possibly write to callback
    if log_to_callback then
        local msgbuffer = ""
        if prefix then msgbuffer = snprintf(kIoBufferSize, "%-9s", HighsLogTypeTag[type]) end
        if #msgbuffer < kIoBufferSize then
            msgbuffer = msgbuffer .. snprintf(kIoBufferSize - #msgbuffer, format, ...)
        end
        if log_options_.user_log_callback then
            log_options_.user_log_callback(type, msgbuffer, log_options_.user_log_callback_data)
        end
        if log_options_.user_callback_active then
            local data_out = H.HighsCallbackOutput.new()
            data_out.log_type = type
            log_options_.user_callback(H.kCallbackLogging, msgbuffer, data_out, nil, log_options_.user_callback_data)
        end
    end
end

-- For development logging
function H.highsLogDev(log_options_, type, format, ...)
    local log_dev_level = log_options_.log_dev_level
    if not log_options_.output_flag or not log_dev_level or log_dev_level == 0 then return end
    -- Log to a file if log_stream is not NULL or stdout, and to console
    -- if log_to_console is true
    local log_to_file = log_options_.log_stream ~= nil and log_options_.log_stream ~= H.stdout
    local log_to_console = log_options_.log_to_console
    local log_to_callback = log_options_.user_log_callback or
        (log_options_.user_callback and log_options_.user_callback_active)
    if not log_to_file and not log_to_console and not log_to_callback then return end
    -- Always report HighsLogType::kInfo, HighsLogType::kWarning or
    -- HighsLogType::kError
    --
    -- Report HighsLogType::kDetailed if *log_options_.log_dev_level >=
    -- kHighsLogDevLevelDetailed
    --
    -- Report HighsLogType::kVerbose if *log_options_.log_dev_level >=
    -- kHighsLogDevLevelVerbose
    if type == HighsLogType.kDetailed and log_dev_level < H.kHighsLogDevLevelDetailed then return end
    if type == HighsLogType.kVerbose and log_dev_level < H.kHighsLogDevLevelVerbose then return end
    local flush_streams = true
    -- Possibly write to log file
    if log_to_file then
        local log_stream = log_options_.log_stream
        log_stream:write(string_format(format, ...))
        if flush_streams then fflush(log_stream) end
    end
    -- Possibly write to console
    if log_to_console then
        local stdout = H.stdout
        stdout:write(string_format(format, ...))
        if flush_streams then fflush(stdout) end
    end
    -- Possibly write to callback
    if log_to_callback then
        local msgbuffer = snprintf(kIoBufferSize, format, ...)
        if log_options_.user_log_callback then
            log_options_.user_log_callback(type, msgbuffer, log_options_.user_log_callback_data)
        elseif log_options_.user_callback_active then
            local data_out = H.HighsCallbackOutput.new()
            data_out.log_type = type
            log_options_.user_callback(H.kCallbackLogging, msgbuffer, data_out, nil, log_options_.user_callback_data)
        end
    end
end

-- Replaces fprintf(file,... so that when file=stdout highsLogUser is used
--
-- Printing format: must contain exactly one "\n" at end of format
function H.highsFprintfString(file, log_options_, s)
    if file == nil then return end
    if file == H.stdout then
        H.highsLogUser(log_options_, HighsLogType.kInfo, "%s", s)
    else
        file:write(s)
    end
end

-- Gets filename extension
function H.getFilenameExt(filename)
    local name = filename
    local found = name:match("^.*()%.")
    if found then
        name = string_sub(name, found + 1)
    else
        name = ""
    end
    return name
end

-- For development logging when true log_options may not be available -
-- indicated by null pointer
function H.highsReportDevInfo(log_options, line)
    if log_options then
        H.highsLogDev(log_options, HighsLogType.kInfo, "%s", line)
    else
        H.stdout:write(line)
    end
end

-- void highsOpenLogFile(HighsOptions& options, const std::string& log_file);
-- lp_data/HighsOptions has, as in HiGHS, the overload on (log_options, option_records, log_file), and
-- defines one function that serves both: this definition only stands until that file is loaded.
H.highsOpenLogFile = H.highsOpenLogFile or function(options, log_file)
    H.notPorted("highsOpenLogFile (lp_data/HighsOptions is not loaded)")
end

function H.highsReportLogOptions(log_options_)
    local stdout = H.stdout
    stdout:write("\nHighs log options\n")
    if log_options_.log_stream == nil then
        stdout:write("   log_stream = NULL\n")
    else
        stdout:write("   log_stream = Not NULL\n")
    end
    stdout:write(string_format("   output_flag = %s\n", H.highsBoolToString(log_options_.output_flag)))
    stdout:write(string_format("   log_to_console = %s\n", H.highsBoolToString(log_options_.log_to_console)))
    stdout:write(string_format("   log_dev_level = %d\n\n", log_options_.log_dev_level))
end

function H.highsPrintStringAsHeading(text)
    H.stdout:write(string_format("\n%s\n %s\n%s\n", string_rep("=", #text + 2), text, string_rep("=", #text + 2)))
end

function H.highsFormatToString(format, ...) return snprintf(kIoBufferSize, format, ...) end

function H.highsBoolToString(b, field_width)
    if field_width == nil then field_width = 2 end
    local abs_field_width = math_abs(field_width)
    if abs_field_width <= 1 then return b and "T" or "F" end
    if abs_field_width <= 2 then return b and "true" or "false" end
    if field_width < 0 then return b and "true " or "false" end
    return b and " true" or "false"
end

function H.highsIntToPlural(i, y)
    if y then return i == 1 and "y" or "ies" end
    return i == 1 and "" or "s"
end

function H.highsIntToBe(i) return (i == 1 and "is" or "are") end

-- std::to_string(static_cast<int>(time)), as in a release build of HiGHS
function H.highsTimeToString(time)
    return string_format("%d", time >= 0 and math_floor(time) or -math_floor(-time))
end

function H.highsTimeSecondToString(time) return H.highsTimeToString(time) .. "s" end

function H.highsInsertMdEscapes(from_string)
    local to_string = (from_string:gsub("_", "\\_"))
    return to_string
end

function H.highsInsertMdId(from_string)
    local to_string = (from_string:gsub("_", "-"))
    return to_string
end

function HighsLogOptions:clear()
    self.log_stream = nil
    self.output_flag = nil
    self.log_to_console = nil
    self.log_dev_level = nil
    self.user_log_callback = nil
    self.user_log_callback_data = nil
    self.user_callback = nil
    self.user_callback_data = nil
    self.user_callback_active = false
    self.options_ = nil
end
