-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsAnalysis.h, HiGHS 1.16.0. MIT licence.
--
-- struct HighsTimerClock: a timer and the indices, in that timer, of a set of
-- clocks (filled by initialiseFactorClocks, initialiseSimplexClocks,
-- initialiseMipClocks and the like). timer_pointer_ is the HighsTimer table
-- (nil for nullptr).
local H = LibILP.highs

local HighsTimerClock = {}
HighsTimerClock.__index = HighsTimerClock
H.HighsTimerClock = HighsTimerClock

function HighsTimerClock.new()
    return setmetatable({
        timer_pointer_ = nil,
        clock_ = H.vec(),
    }, HighsTimerClock)
end
