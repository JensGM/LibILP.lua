-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsSeparator.cpp and HighsSeparator.h, HiGHS 1.16.0. MIT licence.
--
-- Base class for separators. A separator class derives from it as
--   local S = setmetatable({}, { __index = H.HighsSeparator }); S.__index = S
-- and its constructor calls HighsSeparator.new(mipsolver, name) and sets its
-- own metatable on the result. separateLpSolution is pure virtual.
--
-- The profiling clock that run() starts and stops around separateLpSolution
-- (mipsolver.profiling_) is dropped: the port has no timers.
local H = LibILP.highs

local setmetatable = setmetatable

H.kImplboundSepaString = "Separation: Implied bounds"
H.kCliqueSepaString = "Separation: Clique"
H.kTableauSepaString = "Separation: Tableau"
H.kPathAggrSepaString = "Separation: Path aggregation"
H.kModKSepaString = "Separation: Mod-k"
H.kMachineSchedSepaString = "Separation: Single Machine Scheduling"

-- Helper class to compute single-row relaxations from the current LP
-- relaxation by substituting bounds and aggregating rows
local HighsSeparator = {}
HighsSeparator.__index = HighsSeparator
H.HighsSeparator = HighsSeparator

-- HighsSeparator(const HighsMipSolver& mipsolver, const std::string& name)
function HighsSeparator.new(mipsolver, name)
    local self = setmetatable({ numCutsFound = 0, numCalls = 0, clockIndex = 0 }, HighsSeparator)
    -- (getting the clock index from mipsolver.analysis_ is commented out in HiGHS)
    self.clockIndex = 999
    return self
end

-- virtual void separateLpSolution(HighsLpRelaxation& lpRelaxation,
--                                 HighsLpAggregator& lpAggregator,
--                                 HighsTransformedLp& transLp,
--                                 HighsCutPool& cutpool) = 0;
function HighsSeparator:separateLpSolution(lpRelaxation, lpAggregator, transLp, cutpool)
    error("HighsSeparator::separateLpSolution is pure virtual", 2)
end

function HighsSeparator:run(lpRelaxation, lpAggregator, transLp, cutpool)
    self.numCalls = self.numCalls + 1
    local currNumCuts = cutpool:getNumCuts()

    -- (profiling_->start(clockIndex) unless parallelLockActive(): dropped)
    self:separateLpSolution(lpRelaxation, lpAggregator, transLp, cutpool)
    -- (profiling_->stop(clockIndex): dropped)

    self.numCutsFound = self.numCutsFound + cutpool:getNumCuts() - currNumCuts
end

function HighsSeparator:getNumCutsFound() return self.numCutsFound end

function HighsSeparator:getNumCalls() return self.numCalls end

function HighsSeparator:getClockIndex() return self.clockIndex end
