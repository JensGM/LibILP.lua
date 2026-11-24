-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/hipdlp/logger.cc and logger.hpp, HiGHS 1.16.0. MIT licence.
--
-- The logger of HiPDLP. The port writes nothing (PORTING.md: no output), so
-- info, detailed, verbose, debug, printHeader, printParams,
-- printIterationHeader, printIterationStats and printSummary do nothing; the
-- state they keep is kept. format, integer, sci and fix are the string
-- helpers of the original, in Lua string.format.
local H = LibILP.highs

H.LogLevel = { kNone = 0, kInfo = 1, kDetailed = 2, kVerbose = 3, kDebug = 4 }
local LogLevel = H.LogLevel

local Logger = {}
Logger.__index = Logger
H.Logger = Logger

function Logger.new()
    return setmetatable({
        console_level_ = LogLevel.kInfo,
        log_options_ = nil,
        highs_timer_p_ = nil,
        iteration_stats_count_ = 0,
        iteration_stats_time_ = 0,
        kHipdlpIterationStatsHeaderFrequency = 50,
        kHipdlpIterationStatsFrequency = 5.0,
    }, Logger)
end

function Logger:initialise(log_dev_level, log_options, highs_timer_p)
    if log_dev_level == H.kHighsLogDevLevelVerbose then
        self.console_level_ = LogLevel.kDebug
    elseif log_dev_level == H.kHighsLogDevLevelDetailed then
        self.console_level_ = LogLevel.kVerbose
    elseif log_dev_level == H.kHighsLogDevLevelInfo then
        self.console_level_ = LogLevel.kDetailed
    else
        self.console_level_ = LogLevel.kInfo -- None;
    end
    self.log_options_ = log_options
    self.highs_timer_p_ = highs_timer_p
    self.iteration_stats_count_ = H.kHighsIInf
    self.iteration_stats_time_ = -H.kHighsInf
end

function Logger:getLogLevel() return self.console_level_ end

function Logger:setLogOptions(log_options) self.log_options_ = log_options end

function Logger:log(level, message) end

function Logger:info(message) end

function Logger:detailed(message) end

function Logger:verbose(message) end

function Logger:debug(message) end

function Logger:printHeader() end

function Logger:printParams(params) end

function Logger:printIterationHeader()
    self.iteration_stats_count_ = 0
end

-- The original reads the timer and logs; only the counters of the original are kept
function Logger:printIterationStats(iter, current_results, current_eta, forced)
    if self.iteration_stats_count_ > self.kHipdlpIterationStatsHeaderFrequency then self:printIterationHeader() end
    local iteration_log = self.console_level_ >= LogLevel.kDetailed or forced
    local time_now = self.highs_timer_p_ and self.highs_timer_p_:read() or 0
    iteration_log = iteration_log or time_now > self.iteration_stats_time_ + self.kHipdlpIterationStatsFrequency
    if not iteration_log then return end
    self.iteration_stats_time_ = time_now
    self.iteration_stats_count_ = self.iteration_stats_count_ + 1
end

function Logger:printSummary(results, total_iter, total_time) end

-- std::string format(const double d, HighsInt width, HighsInt prec, std::ios_base::fmtflags floatfield)
-- floatfield is "scientific" or "fixed". HiPO (ipm/hipo) has the same
-- helpers under the same names, taken from IPX: whichever file loads first
-- defines them.
H.format = H.format or function(d, width, prec, floatfield)
    local conversion = floatfield == "scientific" and "e" or "f"
    return string.format("%" .. width .. "." .. prec .. conversion, d)
end

H.integer = H.integer or function(i, width)
    return string.format("%" .. (width or 0) .. "d", i)
end

H.sci = H.sci or function(d, width, prec) return H.format(d, width, prec, "scientific") end

H.fix = H.fix or function(d, width, prec) return H.format(d, width, prec, "fixed") end
