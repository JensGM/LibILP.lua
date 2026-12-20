-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/FactorTimer.h, HiGHS 1.16.0. MIT licence.
--
-- Indices of the factor clocks (the plain enum iClockFactor: H.FactorInvert
-- and H.iClockFactor.FactorInvert) and the class FactorTimer, which starts,
-- stops and reads them through a HighsTimerClock (lp_data/HighsAnalysis).
-- A factor_timer_clock_pointer of nil (NULL) does nothing and reads 0, which
-- is what the port's HFactor is always given (simplex/HighsSimplexAnalysis has
-- no clocks). The reports call HighsTimer:reportOnTolerance, which prints
-- nothing.
local H = LibILP.highs

local vec, vecResize = H.vec, H.vecResize

-- Clocks for profiling the dual simplex solver
local iClockFactor = {}
H.iClockFactor = iClockFactor
local names = {
    "FactorInvert",        --!< INVERT
    "FactorInvertSimple",      --!< INVERT simple
    "FactorInvertKernel",      --!< INVERT kernel
    "FactorInvertDeficient",   --!< INVERT deficient
    "FactorInvertFinish",      --!< INVERT finish
    "FactorFtran",             --!< FTRAN
    "FactorFtranLower",        --!< FTRAN Lower part
    "FactorFtranLowerAPF",     --!< FTRAN Lower part APF
    "FactorFtranLowerDse",     --!< FTRAN Lower part dense
    "FactorFtranLowerSps",     --!< FTRAN Lower part sparse
    "FactorFtranLowerHyper",   --!< FTRAN Lower part hyper-sparse
    "FactorFtranUpper",        --!< FTRAN Upper part
    "FactorFtranUpperFT",      --!< FTRAN Upper part FT
    "FactorFtranUpperMPF",     --!< FTRAN Upper part MPF
    "FactorFtranUpperDse",     --!< FTRAN Upper part dense
    "FactorFtranUpperSps0",    --!< FTRAN Upper part sparse
    "FactorFtranUpperSps1",    --!< FTRAN Upper part sparse
    "FactorFtranUpperSps2",    --!< FTRAN Upper part sparse
    "FactorFtranUpperHyper0",  --!< FTRAN Upper part hyper-sparse
    "FactorFtranUpperHyper1",  --!< FTRAN Upper part hyper-sparse
    "FactorFtranUpperHyper2",  --!< FTRAN Upper part hyper-sparse
    "FactorFtranUpperHyper3",  --!< FTRAN Upper part hyper-sparse
    "FactorFtranUpperHyper4",  --!< FTRAN Upper part hyper-sparse
    "FactorFtranUpperHyper5",  --!< FTRAN Upper part hyper-sparse
    "FactorFtranUpperPF",      --!< FTRAN Upper part PF
    "FactorBtran",             --!< BTRAN
    "FactorBtranLower",        --!< BTRAN Lower part
    "FactorBtranLowerDse",     --!< BTRAN Lower part dense
    "FactorBtranLowerSps",     --!< BTRAN Lower part sparse
    "FactorBtranLowerHyper",   --!< BTRAN Lower part hyper-sparse
    "FactorBtranLowerAPF",     --!< BTRAN Lower part APF
    "FactorBtranUpper",        --!< BTRAN Upper part
    "FactorBtranUpperPF",      --!< BTRAN Upper part PF
    "FactorBtranUpperDse",     --!< BTRAN Upper part dense
    "FactorBtranUpperSps",     --!< BTRAN Upper part sparse
    "FactorBtranUpperHyper",   --!< BTRAN Upper part hyper-sparse
    "FactorBtranUpperFT",      --!< BTRAN Upper part FT
    "FactorBtranUpperMPF",     --!< BTRAN Upper part MPF
    "FactorReinvert",          --!< INVERT using refactorization information
    "FactorNumClock",          --!< Number of factor clocks
}
for index, name in ipairs(names) do
    iClockFactor[name] = index - 1
    H[name] = index - 1
end
local E = iClockFactor

local FactorTimer = {}
FactorTimer.__index = FactorTimer
H.FactorTimer = FactorTimer

function FactorTimer.new() return setmetatable({}, FactorTimer) end

function FactorTimer:start(factor_clock, factor_timer_clock_pointer)
    if factor_timer_clock_pointer ~= nil then
        factor_timer_clock_pointer.timer_pointer_:start(factor_timer_clock_pointer.clock_[factor_clock])
    end
end

function FactorTimer:stop(factor_clock, factor_timer_clock_pointer)
    if factor_timer_clock_pointer ~= nil then
        factor_timer_clock_pointer.timer_pointer_:stop(factor_timer_clock_pointer.clock_[factor_clock])
    end
end

function FactorTimer:read(factor_clock, factor_timer_clock_pointer)
    local argument = 0
    if factor_timer_clock_pointer ~= nil then
        argument = factor_timer_clock_pointer.timer_pointer_:read(factor_timer_clock_pointer.clock_[factor_clock])
    end
    return argument
end

-- The clocks in the order in which HiGHS defines them, with their names
local clock_defs = {
    { E.FactorInvert, "INVERT" },
    { E.FactorInvertSimple, "INVERT Simple" },
    { E.FactorInvertKernel, "INVERT Kernel" },
    { E.FactorInvertDeficient, "INVERT Deficient" },
    { E.FactorInvertFinish, "INVERT Finish" },
    { E.FactorFtran, "FTRAN" },
    { E.FactorFtranLower, "FTRAN Lower" },
    { E.FactorFtranLowerAPF, "FTRAN Lower APF" },
    { E.FactorFtranLowerDse, "FTRAN Lower Dse" },
    { E.FactorFtranLowerSps, "FTRAN Lower Sps" },
    { E.FactorFtranLowerHyper, "FTRAN Lower Hyper" },
    { E.FactorFtranUpper, "FTRAN Upper" },
    { E.FactorFtranUpperFT, "FTRAN Upper FT" },
    { E.FactorFtranUpperMPF, "FTRAN Upper MPF" },
    { E.FactorFtranUpperDse, "FTRAN Upper Dse" },
    { E.FactorFtranUpperSps0, "FTRAN Upper Sps0" },
    { E.FactorFtranUpperSps1, "FTRAN Upper Sps1" },
    { E.FactorFtranUpperSps2, "FTRAN Upper Sps2" },
    { E.FactorFtranUpperHyper0, "FTRAN Upper Hyper0" },
    { E.FactorFtranUpperHyper1, "FTRAN Upper Hyper1" },
    { E.FactorFtranUpperHyper2, "FTRAN Upper Hyper2" },
    { E.FactorFtranUpperHyper3, "FTRAN Upper Hyper3" },
    { E.FactorFtranUpperHyper4, "FTRAN Upper Hyper4" },
    { E.FactorFtranUpperHyper5, "FTRAN Upper Hyper5" },
    { E.FactorFtranUpperPF, "FTRAN Upper PF" },
    { E.FactorBtran, "BTRAN" },
    { E.FactorBtranLower, "BTRAN Lower" },
    { E.FactorBtranLowerDse, "BTRAN Lower Dse" },
    { E.FactorBtranLowerSps, "BTRAN Lower Sps" },
    { E.FactorBtranLowerHyper, "BTRAN Lower Hyper" },
    { E.FactorBtranLowerAPF, "BTRAN Lower APF" },
    { E.FactorBtranUpper, "BTRAN Upper" },
    { E.FactorBtranUpperPF, "BTRAN Upper PF" },
    { E.FactorBtranUpperDse, "BTRAN Upper Dse" },
    { E.FactorBtranUpperSps, "BTRAN Upper Sps" },
    { E.FactorBtranUpperHyper, "BTRAN Upper Hyper" },
    { E.FactorBtranUpperFT, "BTRAN Upper FT" },
    { E.FactorBtranUpperMPF, "BTRAN Upper MPS" }, -- (sic)
    { E.FactorReinvert, "ReINVERT" },
}

function FactorTimer:initialiseFactorClocks(factor_timer_clock)
    local timer_pointer = factor_timer_clock.timer_pointer_
    local clock = factor_timer_clock.clock_
    vecResize(clock, E.FactorNumClock)
    for k = 1, #clock_defs do
        local def = clock_defs[k]
        clock[def[1]] = timer_pointer:clock_def(def[2])
    end
end

function FactorTimer:reportFactorClockList(grepStamp, factor_timer_clock, factor_clock_list)
    local timer_pointer = factor_timer_clock.timer_pointer_
    local clock = factor_timer_clock.clock_
    local factor_clock_list_size = factor_clock_list.n
    local clockList = vec()
    vecResize(clockList, factor_clock_list_size)
    for en = 0, factor_clock_list_size - 1 do
        clockList[en] = clock[factor_clock_list[en]]
    end
    local ideal_sum_time = 0
    ideal_sum_time = ideal_sum_time + timer_pointer:read(clock[E.FactorInvert])
    ideal_sum_time = ideal_sum_time + timer_pointer:read(clock[E.FactorFtran])
    ideal_sum_time = ideal_sum_time + timer_pointer:read(clock[E.FactorBtran])
    timer_pointer:reportOnTolerance(grepStamp, clockList, ideal_sum_time, 1e-8)
end

function FactorTimer:reportFactorLevel0Clock(factor_timer_clock)
    local factor_clock_list = vec(E.FactorInvert, E.FactorReinvert, E.FactorFtran, E.FactorBtran)
    self:reportFactorClockList("FactorLevel0", factor_timer_clock, factor_clock_list)
end

function FactorTimer:reportFactorLevel1Clock(factor_timer_clock)
    local factor_clock_list = vec(
        E.FactorInvertSimple, E.FactorInvertKernel, E.FactorInvertDeficient,
        E.FactorInvertFinish, E.FactorFtranLower, E.FactorFtranUpper,
        E.FactorBtranLower, E.FactorBtranUpper)
    self:reportFactorClockList("FactorLevel1", factor_timer_clock, factor_clock_list)
end

function FactorTimer:reportFactorLevel2Clock(factor_timer_clock)
    local factor_clock_list = vec(
        E.FactorInvertSimple, E.FactorInvertKernel, E.FactorInvertDeficient,
        E.FactorInvertFinish, E.FactorFtranLowerAPF, E.FactorFtranLowerDse,
        E.FactorFtranLowerSps, E.FactorFtranLowerHyper, E.FactorFtranUpperFT,
        E.FactorFtranUpperMPF, E.FactorFtranUpperDse, E.FactorFtranUpperSps0,
        E.FactorFtranUpperSps1, E.FactorFtranUpperSps2, E.FactorFtranUpperHyper0,
        E.FactorFtranUpperHyper1, E.FactorFtranUpperHyper2, E.FactorFtranUpperHyper3,
        E.FactorFtranUpperHyper4, E.FactorFtranUpperHyper5, E.FactorFtranUpperPF,
        E.FactorBtranLowerDse, E.FactorBtranLowerSps, E.FactorBtranLowerHyper,
        E.FactorBtranLowerAPF, E.FactorBtranUpperPF, E.FactorBtranUpperDse,
        E.FactorBtranUpperSps, E.FactorBtranUpperHyper, E.FactorBtranUpperFT,
        E.FactorBtranUpperMPF)
    self:reportFactorClockList("FactorLevel2", factor_timer_clock, factor_clock_list)
end

function FactorTimer:reportFactorClock(factor_timer_clock)
    self:reportFactorLevel0Clock(factor_timer_clock)
    self:reportFactorLevel1Clock(factor_timer_clock)
    self:reportFactorLevel2Clock(factor_timer_clock)
end
