-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/timer.cc and timer.h, HiGHS 1.16.0. MIT licence.
--
-- The clock is H.getWallTime() if it is there (seconds), otherwise it reads
-- 0 and every Elapsed() is 0: there is no clock in src/ without it.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local setmetatable = setmetatable

local Timer = {}
Timer.__index = Timer
H.Ipx.Timer = Timer

local function read()
    local getWallTime = H.getWallTime
    return getWallTime and getWallTime() or 0
end

local function toc(start) return read() - start end

function Timer.new(offset)
    local self = setmetatable({ t0_ = 0, offset_ = offset or 0 }, Timer)
    self:Reset(true)
    return self
end

function Timer:Elapsed() return toc(self.t0_) end

function Timer:Reset(first)
    if not first then self.offset_ = self.offset_ - self.t0_ end
    self.t0_ = read()
    if not first then self.offset_ = self.offset_ + self.t0_ end
end
