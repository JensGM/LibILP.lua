-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/auxiliary/Logger.cpp and Logger.h, HiGHS 1.16.0. MIT licence.
--
-- Logger.new(use_printf), logger:setOptions(log_options), logger:debug(level),
-- logger:print(format, ...) and the other print functions, with C formats.
-- print, printw and printe go to H.highsLogUser when log options are set;
-- printInfo, printDetailed and printVerbose (highsLogDev in HiGHS) are dropped,
-- as are all highsLogDev calls of the port. With use_printf and no log options,
-- the text goes to H.stdout (which discards it unless the test support sets it).
--
-- format(d, width, prec, floatfield): floatfield is "scientific" or "fixed"
-- (std::ios_base::scientific, std::ios_base::fixed), also as
-- Hipo.ios_base.scientific and Hipo.ios_base.fixed.
local H = LibILP.highs
local Hipo = H.Hipo

local string_format, tostring = string.format, tostring

function Hipo.logger_printf(format, ...)
    if H.stdout and H.stdout.write then H.stdout:write(string_format(format, ...)) end
end
local logger_printf = Hipo.logger_printf

local Logger = {}
Logger.__index = Logger
Hipo.Logger = Logger

function Logger.new(use_printf)
    return setmetatable({ log_options_ = nil, use_printf_ = use_printf and true or false }, Logger)
end

function Logger:setOptions(log_options)
    self.log_options_ = log_options
end

function Logger:debug(level)
    -- Return true if level agrees with log_dev_level

    local log_options_ = self.log_options_
    if log_options_ and log_options_.log_dev_level then
        local log_dev_level = log_options_.log_dev_level
        if log_dev_level == H.kHighsLogDevLevelInfo then
            return level == 1
        end

        if log_dev_level == H.kHighsLogDevLevelDetailed then
            return level == 1 or level == 2
        end

        if log_dev_level == H.kHighsLogDevLevelVerbose then
            return level == 1 or level == 2 or level == 3
        end
    end
    return false
end

local function userLog(self, type, format, ...)
    if self.log_options_ then
        H.highsLogUser(self.log_options_, type, format, ...)
    elseif self.use_printf_ then
        logger_printf(format, ...)
    end
end

function Logger:print(format, ...) userLog(self, H.HighsLogType.kInfo, format, ...) end
function Logger:printw(format, ...) userLog(self, H.HighsLogType.kWarning, format, ...) end
function Logger:printe(format, ...) userLog(self, H.HighsLogType.kError, format, ...) end

-- highsLogDev in HiGHS: dropped when there are log options
local function devLog(self, format, ...)
    if not self.log_options_ and self.use_printf_ then logger_printf(format, ...) end
end

function Logger:printInfo(format, ...) devLog(self, format, ...) end
function Logger:printDetailed(format, ...) devLog(self, format, ...) end
function Logger:printVerbose(format, ...) devLog(self, format, ...) end

-- Functions to print using streams, taken from IPX.
Hipo.ios_base = { scientific = "scientific", fixed = "fixed" }

function Hipo.format(d, width, prec, floatfield)
    local conversion = floatfield == "fixed" and "f" or "e"
    return string_format("%" .. width .. "." .. prec .. conversion, d)
end

function Hipo.integer(i, width)
    return string_format("%" .. (width or 0) .. "d", i)
end

function Hipo.sci(d, width, prec) return Hipo.format(d, width, prec, "scientific") end
function Hipo.fix(d, width, prec) return Hipo.format(d, width, prec, "fixed") end

function Hipo.textline(text)
    return string_format("%-32s", tostring(text))
end
