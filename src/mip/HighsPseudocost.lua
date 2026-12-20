-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsPseudocost.cpp and HighsPseudocost.h, HiGHS 1.16.0. MIT licence.
--
-- Pseudocosts, inference counts, cutoff counts and conflict scores of the
-- columns, for the choice of the branching variable.
--
-- Calling conventions of this file:
--   H.HighsPseudocost.new()            HighsPseudocost() = default (empty vectors, zero counts)
--   H.HighsPseudocost.new(mipsolver)   HighsPseudocost(const HighsMipSolver& mipsolver)
--   ps:copy(), ps:assign(other)        the copy constructor and the copy assignment
--   getPseudocostUp(col, frac [, offset]), getPseudocostDown(col, frac [, offset]):
--       the overload with the offset when it is given
--   getScore(col, upcost, downcost), getScore(col, frac): told apart by the number of arguments
--   H.HighsPseudocostInitialization.new(pscost, maxCount [, postsolveStack])
--   H.HighsPseudocostDelta.new()
-- The int64_t counters are numbers. The private members keep their names.
local H = LibILP.highs

local vec, vecNew, vecPush, vecClear, vecCopy = H.vec, H.vecNew, H.vecPush, H.vecClear, H.vecCopy
local math_min, math_ceil, math_floor = math.min, math.ceil, math.floor
local stdmax = H.stdmax
local setmetatable = setmetatable

-- constexpr double minThreshold = 1e-6;
local minThreshold = 1e-6
H.minThreshold = minThreshold

--------------------------------------------------------------------------
-- struct HighsPseudocostDelta
--------------------------------------------------------------------------
local HighsPseudocostDelta = {}
HighsPseudocostDelta.__index = HighsPseudocostDelta
H.HighsPseudocostDelta = HighsPseudocostDelta

function HighsPseudocostDelta.new()
    return setmetatable({
        col = -1,
        nsamplesup = 0,
        nsamplesdown = 0,
        ninferencesup = 0,
        ninferencesdown = 0,
        ncutoffsup = 0,
        ncutoffsdown = 0,
        pseudocostup_sum = 0.0,
        pseudocostdown_sum = 0.0,
        inferencesup_sum = 0.0,
        inferencesdown_sum = 0.0,
        conflictscoreup_sum = 0.0,
        conflictscoredown_sum = 0.0,
    }, HighsPseudocostDelta)
end

function HighsPseudocostDelta:copy()
    local other = HighsPseudocostDelta.new()
    for k, v in pairs(self) do other[k] = v end
    return other
end

--------------------------------------------------------------------------
-- class HighsPseudocost
--------------------------------------------------------------------------
local HighsPseudocost = {}
HighsPseudocost.__index = HighsPseudocost
H.HighsPseudocost = HighsPseudocost

local function newEmpty()
    return setmetatable({
        pseudocostup = vec(),
        pseudocostdown = vec(),
        nsamplesup = vec(),
        nsamplesdown = vec(),
        inferencesup = vec(),
        inferencesdown = vec(),
        ninferencesup = vec(),
        ninferencesdown = vec(),
        ncutoffsup = vec(),
        ncutoffsdown = vec(),
        conflictscoreup = vec(),
        conflictscoredown = vec(),
        changedpos = vec(),
        deltas = vec(),

        -- uninitialised in C++ for the default constructor
        conflict_weight = 0.0,
        conflict_avg_score = 0.0,
        cost_total = 0.0,
        inferences_total = 0.0,
        delta_cost_sum = 0.0,
        delta_inferences_sum = 0.0,
        nsamplestotal = 0,
        ninferencestotal = 0,
        ncutoffstotal = 0,
        delta_nsamplestotal = 0,
        delta_ninferencestotal = 0,
        minreliable = 0,
        degeneracyFactor = 1.0,
    }, HighsPseudocost)
end

-- HighsPseudocost() = default; HighsPseudocost(const HighsMipSolver& mipsolver)
function HighsPseudocost.new(mipsolver)
    local self = newEmpty()
    if mipsolver == nil then return self end

    local numCol = mipsolver:numCol()
    self.pseudocostup = vecNew(numCol, 0.0)
    self.pseudocostdown = vecNew(numCol, 0.0)
    self.nsamplesup = vecNew(numCol, 0)
    self.nsamplesdown = vecNew(numCol, 0)
    self.inferencesup = vecNew(numCol, 0.0)
    self.inferencesdown = vecNew(numCol, 0.0)
    self.ninferencesup = vecNew(numCol, 0)
    self.ninferencesdown = vecNew(numCol, 0)
    self.ncutoffsup = vecNew(numCol, 0)
    self.ncutoffsdown = vecNew(numCol, 0)
    self.conflictscoreup = vecNew(numCol, 0.0)
    self.conflictscoredown = vecNew(numCol, 0.0)
    self.changedpos = vecNew(numCol, -1)
    self.conflict_weight = 1.0
    self.conflict_avg_score = 0.0
    self.cost_total = 0
    self.inferences_total = 0
    self.delta_cost_sum = 0.0
    self.delta_inferences_sum = 0.0
    self.nsamplestotal = 0
    self.ninferencestotal = 0
    self.ncutoffstotal = 0
    self.delta_nsamplestotal = 0
    self.delta_ninferencestotal = 0
    self.minreliable = mipsolver.options_mip_.mip_pscost_minreliable
    self.degeneracyFactor = 1.0

    -- deltas.reserve(std::min(HighsInt{256}, mipsolver.numCol())): nothing to do
    local pscostinit = mipsolver.pscostinit
    if pscostinit ~= nil then
        self.cost_total = pscostinit.cost_total
        self.inferences_total = pscostinit.inferences_total
        self.nsamplestotal = pscostinit.nsamplestotal
        self.ninferencestotal = pscostinit.ninferencestotal

        self.conflict_avg_score = pscostinit.conflict_avg_score * numCol

        local postSolveStack = mipsolver.mipdata_.postSolveStack
        local origCols = postSolveStack:getOrigCols()
        for k = 0, origCols.n - 1 do
            local i = origCols[k]
            local origCol = postSolveStack:getOrigColIndex(i)

            self.pseudocostup[i] = pscostinit.pseudocostup[origCol]
            self.nsamplesup[i] = pscostinit.nsamplesup[origCol]
            self.pseudocostdown[i] = pscostinit.pseudocostdown[origCol]
            self.nsamplesdown[i] = pscostinit.nsamplesdown[origCol]
            self.inferencesup[i] = pscostinit.inferencesup[origCol]
            self.ninferencesup[i] = pscostinit.ninferencesup[origCol]
            self.inferencesdown[i] = pscostinit.inferencesdown[origCol]
            self.ninferencesdown[i] = pscostinit.ninferencesdown[origCol]
            self.conflictscoreup[i] = pscostinit.conflictscoreup[origCol]
            self.conflictscoredown[i] = pscostinit.conflictscoredown[origCol]
        end
    end
    return self
end

local vectorFields = {
    "pseudocostup", "pseudocostdown", "nsamplesup", "nsamplesdown", "inferencesup", "inferencesdown",
    "ninferencesup", "ninferencesdown", "ncutoffsup", "ncutoffsdown", "conflictscoreup", "conflictscoredown",
    "changedpos",
}
local scalarFields = {
    "conflict_weight", "conflict_avg_score", "cost_total", "inferences_total", "delta_cost_sum",
    "delta_inferences_sum", "nsamplestotal", "ninferencestotal", "ncutoffstotal", "delta_nsamplestotal",
    "delta_ninferencestotal", "minreliable", "degeneracyFactor",
}

-- the (implicit) copy assignment
function HighsPseudocost:assign(other)
    for _, name in ipairs(vectorFields) do self[name] = vecCopy(other[name]) end
    local deltas = vec()
    for i = 0, other.deltas.n - 1 do vecPush(deltas, other.deltas[i]:copy()) end
    self.deltas = deltas
    for _, name in ipairs(scalarFields) do self[name] = other[name] end
    return self
end

-- the (implicit) copy constructor
function HighsPseudocost:copy() return newEmpty():assign(self) end

-- HighsPseudocostDelta& markChanged(HighsInt col): the delta itself
function HighsPseudocost:markChanged(col)
    local changedpos = self.changedpos
    if changedpos[col] == -1 then
        local deltas = self.deltas
        changedpos[col] = deltas.n
        vecPush(deltas, HighsPseudocostDelta.new())
        deltas[deltas.n - 1].col = col
    end
    return self.deltas[changedpos[col]]
end

-- template <typename CountType> static void addDeltaAverage(double& avg, CountType& count,
--     double delta_sum, CountType delta_count): returns avg, count
local function addDeltaAverage(avg, count, delta_sum, delta_count)
    if delta_count <= 0 then return avg, count end
    avg = (avg * count + delta_sum) / (count + delta_count)
    count = count + delta_count
    return avg, count
end
HighsPseudocost.addDeltaAverage = addDeltaAverage

function HighsPseudocost:increaseConflictWeight()
    self.conflict_weight = self.conflict_weight * 1.02

    if self.conflict_weight > 1000.0 then
        local scale = 1.0 / self.conflict_weight
        self.conflict_weight = 1.0
        self.conflict_avg_score = self.conflict_avg_score * scale

        local conflictscoreup, conflictscoredown = self.conflictscoreup, self.conflictscoredown
        for i = 0, conflictscoreup.n - 1 do
            conflictscoreup[i] = conflictscoreup[i] * scale
            conflictscoredown[i] = conflictscoredown[i] * scale
        end
        local deltas = self.deltas
        for i = 0, deltas.n - 1 do
            local delta = deltas[i]
            delta.conflictscoreup_sum = delta.conflictscoreup_sum * scale
            delta.conflictscoredown_sum = delta.conflictscoredown_sum * scale
        end
    end
end

function HighsPseudocost:setDegeneracyFactor(degeneracyFactor)
    self.degeneracyFactor = degeneracyFactor
end

function HighsPseudocost:increaseConflictScoreUp(col)
    local delta = self:markChanged(col)
    self.conflictscoreup[col] = self.conflictscoreup[col] + self.conflict_weight
    self.conflict_avg_score = self.conflict_avg_score + self.conflict_weight
    delta.conflictscoreup_sum = delta.conflictscoreup_sum + self.conflict_weight
end

function HighsPseudocost:increaseConflictScoreDown(col)
    local delta = self:markChanged(col)
    self.conflictscoredown[col] = self.conflictscoredown[col] + self.conflict_weight
    self.conflict_avg_score = self.conflict_avg_score + self.conflict_weight
    delta.conflictscoredown_sum = delta.conflictscoredown_sum + self.conflict_weight
end

function HighsPseudocost:setMinReliable(minreliable) self.minreliable = minreliable end

function HighsPseudocost:getMinReliable() return self.minreliable end

function HighsPseudocost:getNumObservations(col) return self.nsamplesup[col] + self.nsamplesdown[col] end

function HighsPseudocost:getNumObservationsUp(col) return self.nsamplesup[col] end

function HighsPseudocost:getNumObservationsDown(col) return self.nsamplesdown[col] end

function HighsPseudocost:addCutoffObservation(col, upbranch)
    local delta = self:markChanged(col)
    self.ncutoffstotal = self.ncutoffstotal + 1
    if upbranch then
        self.ncutoffsup[col] = self.ncutoffsup[col] + 1
        delta.ncutoffsup = delta.ncutoffsup + 1
    else
        self.ncutoffsdown[col] = self.ncutoffsdown[col] + 1
        delta.ncutoffsdown = delta.ncutoffsdown + 1
    end
end

function HighsPseudocost:addObservation(col, delta, objdelta)
    local ps_delta = self:markChanged(col)
    if delta > 0.0 then
        local unit_gain = objdelta / delta
        local d = unit_gain - self.pseudocostup[col]
        self.nsamplesup[col] = self.nsamplesup[col] + 1
        self.pseudocostup[col] = self.pseudocostup[col] + d / self.nsamplesup[col]
        ps_delta.nsamplesup = ps_delta.nsamplesup + 1
        ps_delta.pseudocostup_sum = ps_delta.pseudocostup_sum + unit_gain

        d = unit_gain - self.cost_total
        self.nsamplestotal = self.nsamplestotal + 1
        self.cost_total = self.cost_total + d / self.nsamplestotal
        self.delta_nsamplestotal = self.delta_nsamplestotal + 1
        self.delta_cost_sum = self.delta_cost_sum + unit_gain
    else
        local unit_gain = -objdelta / delta
        local d = unit_gain - self.pseudocostdown[col]
        self.nsamplesdown[col] = self.nsamplesdown[col] + 1
        self.pseudocostdown[col] = self.pseudocostdown[col] + d / self.nsamplesdown[col]
        ps_delta.nsamplesdown = ps_delta.nsamplesdown + 1
        ps_delta.pseudocostdown_sum = ps_delta.pseudocostdown_sum + unit_gain

        d = unit_gain - self.cost_total
        self.nsamplestotal = self.nsamplestotal + 1
        self.cost_total = self.cost_total + d / self.nsamplestotal
        self.delta_nsamplestotal = self.delta_nsamplestotal + 1
        self.delta_cost_sum = self.delta_cost_sum + unit_gain
    end
end

function HighsPseudocost:addInferenceObservation(col, ninferences, upbranch)
    local delta = self:markChanged(col)
    local d = ninferences - self.inferences_total
    self.ninferencestotal = self.ninferencestotal + 1
    self.inferences_total = self.inferences_total + d / self.ninferencestotal
    self.delta_ninferencestotal = self.delta_ninferencestotal + 1
    self.delta_inferences_sum = self.delta_inferences_sum + ninferences
    if upbranch then
        d = ninferences - self.inferencesup[col]
        self.ninferencesup[col] = self.ninferencesup[col] + 1
        self.inferencesup[col] = self.inferencesup[col] + d / self.ninferencesup[col]
        delta.ninferencesup = delta.ninferencesup + 1
        delta.inferencesup_sum = delta.inferencesup_sum + ninferences
    else
        d = ninferences - self.inferencesdown[col]
        self.ninferencesdown[col] = self.ninferencesdown[col] + 1
        self.inferencesdown[col] = self.inferencesdown[col] + d / self.ninferencesdown[col]
        delta.ninferencesdown = delta.ninferencesdown + 1
        delta.inferencesdown_sum = delta.inferencesdown_sum + ninferences
    end
end

function HighsPseudocost:isReliable(col)
    return math_min(self.nsamplesup[col], self.nsamplesdown[col]) >= self.minreliable
end

function HighsPseudocost:isReliableUp(col) return self.nsamplesup[col] >= self.minreliable end

function HighsPseudocost:isReliableDown(col) return self.nsamplesdown[col] >= self.minreliable end

function HighsPseudocost:getAvgPseudocost() return self.cost_total end

-- double getPseudocostUp(HighsInt col, double frac, double offset) const, and
-- double getPseudocostUp(HighsInt col, double frac) const
function HighsPseudocost:getPseudocostUp(col, frac, offset)
    local up = math_ceil(frac) - frac
    local nsamplesup = self.nsamplesup[col]
    if offset == nil then
        if nsamplesup == 0 then return up * self.cost_total end
        return up * self.pseudocostup[col]
    end
    local cost

    if nsamplesup == 0 or nsamplesup < self.minreliable then
        local weightPs = nsamplesup == 0 and 0 or 0.9 + 0.1 * nsamplesup / self.minreliable
        cost = weightPs * self.pseudocostup[col]
        cost = cost + (1.0 - weightPs) * self:getAvgPseudocost()
    else
        cost = self.pseudocostup[col]
    end
    return up * (offset + cost)
end

-- double getPseudocostDown(HighsInt col, double frac, double offset) const, and
-- double getPseudocostDown(HighsInt col, double frac) const
function HighsPseudocost:getPseudocostDown(col, frac, offset)
    local down = frac - math_floor(frac)
    local nsamplesdown = self.nsamplesdown[col]
    if offset == nil then
        if nsamplesdown == 0 then return down * self.cost_total end
        return down * self.pseudocostdown[col]
    end
    local cost

    if nsamplesdown == 0 or nsamplesdown < self.minreliable then
        local weightPs = nsamplesdown == 0 and 0 or 0.9 + 0.1 * nsamplesdown / self.minreliable
        cost = weightPs * self.pseudocostdown[col]
        cost = cost + (1.0 - weightPs) * self:getAvgPseudocost()
    else
        cost = self.pseudocostdown[col]
    end

    return down * (offset + cost)
end

function HighsPseudocost:getConflictScoreUp(col) return self.conflictscoreup[col] / self.conflict_weight end

function HighsPseudocost:getConflictScoreDown(col) return self.conflictscoredown[col] / self.conflict_weight end

local function mapScore(score) return 1.0 - 1.0 / (1.0 + score) end

-- double getScore(HighsInt col, double upcost, double downcost) const, and
-- double getScore(HighsInt col, double frac) const
function HighsPseudocost:getScore(col, upcost, downcost)
    if downcost == nil then
        local frac = upcost
        upcost = self:getPseudocostUp(col, frac)
        downcost = self:getPseudocostDown(col, frac)

        return self:getScore(col, upcost, downcost)
    end
    local cost_total, inferences_total = self.cost_total, self.inferences_total
    local costScore = stdmax(upcost, minThreshold) * stdmax(downcost, minThreshold) /
        stdmax(minThreshold, cost_total * cost_total)
    local inferenceScore = stdmax(self.inferencesup[col], minThreshold) *
        stdmax(self.inferencesdown[col], minThreshold) /
        stdmax(minThreshold, inferences_total * inferences_total)

    local cutOffScoreUp = self.ncutoffsup[col] / stdmax(1.0, self.ncutoffsup[col] + self.nsamplesup[col])
    local cutOffScoreDown = self.ncutoffsdown[col] / stdmax(1.0, self.ncutoffsdown[col] + self.nsamplesdown[col])
    local avgCutoffs = self.ncutoffstotal / stdmax(1.0, self.ncutoffstotal + self.nsamplestotal)

    local cutoffScore = stdmax(cutOffScoreUp, minThreshold) * stdmax(cutOffScoreDown, minThreshold) /
        stdmax(minThreshold, avgCutoffs * avgCutoffs)

    local conflictScoreUp = self.conflictscoreup[col] / self.conflict_weight
    local conflictScoreDown = self.conflictscoredown[col] / self.conflict_weight
    local conflictScoreAvg = self.conflict_avg_score / (self.conflict_weight * self.conflictscoreup.n)
    local conflictScore = stdmax(conflictScoreUp, minThreshold) * stdmax(conflictScoreDown, minThreshold) /
        stdmax(minThreshold, conflictScoreAvg * conflictScoreAvg)

    local degeneracyFactor = self.degeneracyFactor
    return mapScore(costScore) / degeneracyFactor +
        degeneracyFactor * (1e-2 * mapScore(conflictScore) + 1e-4 * (mapScore(cutoffScore) + mapScore(inferenceScore)))
end

function HighsPseudocost:getScoreUp(col, frac)
    local costScore = self:getPseudocostUp(col, frac) / stdmax(minThreshold, self.cost_total)
    local inferenceScore = self.inferencesup[col] / stdmax(minThreshold, self.inferences_total)

    local cutOffScoreUp = self.ncutoffsup[col] / stdmax(1.0, self.ncutoffsup[col] + self.nsamplesup[col])
    local avgCutoffs = self.ncutoffstotal / stdmax(1.0, self.ncutoffstotal + self.nsamplestotal)

    local cutoffScore = cutOffScoreUp / stdmax(minThreshold, avgCutoffs)

    local conflictScoreUp = self.conflictscoreup[col] / self.conflict_weight
    local conflictScoreAvg = self.conflict_avg_score / (self.conflict_weight * self.conflictscoreup.n)
    local conflictScore = conflictScoreUp / stdmax(minThreshold, conflictScoreAvg)

    return mapScore(costScore) + (1e-2 * mapScore(conflictScore) + 1e-4 * (mapScore(cutoffScore) + mapScore(inferenceScore)))
end

function HighsPseudocost:getScoreDown(col, frac)
    local costScore = self:getPseudocostDown(col, frac) / stdmax(minThreshold, self.cost_total)
    local inferenceScore = self.inferencesdown[col] / stdmax(minThreshold, self.inferences_total)

    local cutOffScoreDown = self.ncutoffsdown[col] / stdmax(1.0, self.ncutoffsdown[col] + self.nsamplesdown[col])
    local avgCutoffs = self.ncutoffstotal / stdmax(1.0, self.ncutoffstotal + self.nsamplestotal)

    local cutoffScore = cutOffScoreDown / stdmax(minThreshold, avgCutoffs)

    local conflictScoreDown = self.conflictscoredown[col] / self.conflict_weight
    local conflictScoreAvg = self.conflict_avg_score / (self.conflict_weight * self.conflictscoredown.n)
    local conflictScore = conflictScoreDown / stdmax(minThreshold, conflictScoreAvg)

    return mapScore(costScore) + (1e-2 * mapScore(conflictScore) + 1e-4 * (mapScore(cutoffScore) + mapScore(inferenceScore)))
end

function HighsPseudocost:getAvgInferencesUp(col) return self.inferencesup[col] end

function HighsPseudocost:getAvgInferencesDown(col) return self.inferencesdown[col] end

function HighsPseudocost:flushPseudoCost(pseudocost)
    local deltas = pseudocost.deltas
    for k = 0, deltas.n - 1 do
        local delta = deltas[k]
        local col = delta.col
        self.pseudocostup[col], self.nsamplesup[col] = addDeltaAverage(self.pseudocostup[col], self.nsamplesup[col],
            delta.pseudocostup_sum, delta.nsamplesup)
        self.pseudocostdown[col], self.nsamplesdown[col] = addDeltaAverage(self.pseudocostdown[col],
            self.nsamplesdown[col], delta.pseudocostdown_sum, delta.nsamplesdown)
        self.inferencesup[col], self.ninferencesup[col] = addDeltaAverage(self.inferencesup[col],
            self.ninferencesup[col], delta.inferencesup_sum, delta.ninferencesup)
        self.inferencesdown[col], self.ninferencesdown[col] = addDeltaAverage(self.inferencesdown[col],
            self.ninferencesdown[col], delta.inferencesdown_sum, delta.ninferencesdown)
        local conflict_scale = self.conflict_weight / pseudocost.conflict_weight
        local conflict_delta_up = conflict_scale * delta.conflictscoreup_sum
        local conflict_delta_down = conflict_scale * delta.conflictscoredown_sum
        self.conflictscoreup[col] = self.conflictscoreup[col] + conflict_delta_up
        self.conflictscoredown[col] = self.conflictscoredown[col] + conflict_delta_down
        self.conflict_avg_score = self.conflict_avg_score + (conflict_delta_up + conflict_delta_down)
        self.ncutoffsup[col] = self.ncutoffsup[col] + delta.ncutoffsup
        self.ncutoffsdown[col] = self.ncutoffsdown[col] + delta.ncutoffsdown
        self.ncutoffstotal = self.ncutoffstotal + (delta.ncutoffsup + delta.ncutoffsdown)
    end
    self.cost_total, self.nsamplestotal = addDeltaAverage(self.cost_total, self.nsamplestotal,
        pseudocost.delta_cost_sum, pseudocost.delta_nsamplestotal)
    self.inferences_total, self.ninferencestotal = addDeltaAverage(self.inferences_total, self.ninferencestotal,
        pseudocost.delta_inferences_sum, pseudocost.delta_ninferencestotal)
    pseudocost:removeChanged()
end

-- std::copy(a.begin(), a.end(), b.begin()): b keeps its length
local function copyInto(from, to)
    for i = 0, from.n - 1 do to[i] = from[i] end
end

function HighsPseudocost:syncPseudoCost(pseudocost)
    copyInto(self.pseudocostup, pseudocost.pseudocostup)
    copyInto(self.pseudocostdown, pseudocost.pseudocostdown)
    copyInto(self.nsamplesup, pseudocost.nsamplesup)
    copyInto(self.nsamplesdown, pseudocost.nsamplesdown)
    copyInto(self.inferencesup, pseudocost.inferencesup)
    copyInto(self.inferencesdown, pseudocost.inferencesdown)
    copyInto(self.ninferencesup, pseudocost.ninferencesup)
    copyInto(self.ninferencesdown, pseudocost.ninferencesdown)
    copyInto(self.ncutoffsup, pseudocost.ncutoffsup)
    copyInto(self.ncutoffsdown, pseudocost.ncutoffsdown)
    copyInto(self.conflictscoreup, pseudocost.conflictscoreup)
    copyInto(self.conflictscoredown, pseudocost.conflictscoredown)
    pseudocost.conflict_weight = self.conflict_weight
    pseudocost.conflict_avg_score = self.conflict_avg_score
    pseudocost.cost_total = self.cost_total
    pseudocost.inferences_total = self.inferences_total
    pseudocost.nsamplestotal = self.nsamplestotal
    pseudocost.ninferencestotal = self.ninferencestotal
    pseudocost.ncutoffstotal = self.ncutoffstotal
    pseudocost:removeChanged()
end

function HighsPseudocost:removeChanged()
    local deltas, changedpos = self.deltas, self.changedpos
    for k = 0, deltas.n - 1 do changedpos[deltas[k].col] = -1 end
    vecClear(deltas)
    self.delta_cost_sum = 0.0
    self.delta_inferences_sum = 0.0
    self.delta_nsamplestotal = 0
    self.delta_ninferencestotal = 0
end

--------------------------------------------------------------------------
-- struct HighsPseudocostInitialization
--------------------------------------------------------------------------
local HighsPseudocostInitialization = {}
HighsPseudocostInitialization.__index = HighsPseudocostInitialization
H.HighsPseudocostInitialization = HighsPseudocostInitialization

-- HighsPseudocostInitialization(const HighsPseudocost& pscost, HighsInt maxCount), and
-- HighsPseudocostInitialization(const HighsPseudocost& pscost, HighsInt maxCount,
--                               const presolve::HighsPostsolveStack& postsolveStack)
function HighsPseudocostInitialization.new(pscost, maxCount, postsolveStack)
    local self = setmetatable({
        cost_total = pscost.cost_total,
        inferences_total = pscost.inferences_total,
        conflict_avg_score = pscost.conflict_avg_score,
        nsamplestotal = math_min(1, pscost.nsamplestotal),
        ninferencestotal = math_min(1, pscost.ninferencestotal),
    }, HighsPseudocostInitialization)

    if postsolveStack == nil then
        self.pseudocostup = vecCopy(pscost.pseudocostup)
        self.pseudocostdown = vecCopy(pscost.pseudocostdown)
        self.nsamplesup = vecCopy(pscost.nsamplesup)
        self.nsamplesdown = vecCopy(pscost.nsamplesdown)
        self.inferencesup = vecCopy(pscost.inferencesup)
        self.inferencesdown = vecCopy(pscost.inferencesdown)
        self.ninferencesup = vecCopy(pscost.ninferencesup)
        self.ninferencesdown = vecCopy(pscost.ninferencesdown)
        self.conflictscoreup = vecNew(pscost.conflictscoreup.n, 0.0)
        self.conflictscoredown = vecNew(pscost.conflictscoreup.n, 0.0)

        local ncol = self.pseudocostup.n
        self.conflict_avg_score = self.conflict_avg_score / (ncol * pscost.conflict_weight)
        for i = 0, ncol - 1 do
            self.nsamplesup[i] = math_min(self.nsamplesup[i], maxCount)
            self.nsamplesdown[i] = math_min(self.nsamplesdown[i], maxCount)
            self.ninferencesup[i] = math_min(self.ninferencesup[i], 1)
            self.ninferencesdown[i] = math_min(self.ninferencesdown[i], 1)
            self.conflictscoreup[i] = pscost.conflictscoreup[i] / pscost.conflict_weight
            self.conflictscoredown[i] = pscost.conflictscoredown[i] / pscost.conflict_weight
        end
        return self
    end

    local origNumCol = postsolveStack:getOrigNumCol()
    self.pseudocostup = vecNew(origNumCol, 0.0)
    self.pseudocostdown = vecNew(origNumCol, 0.0)
    self.nsamplesup = vecNew(origNumCol, 0)
    self.nsamplesdown = vecNew(origNumCol, 0)
    self.inferencesup = vecNew(origNumCol, 0.0)
    self.inferencesdown = vecNew(origNumCol, 0.0)
    self.ninferencesup = vecNew(origNumCol, 0)
    self.ninferencesdown = vecNew(origNumCol, 0)
    self.conflictscoreup = vecNew(origNumCol, 0.0)
    self.conflictscoredown = vecNew(origNumCol, 0.0)

    local ncols = pscost.pseudocostup.n
    self.conflict_avg_score = self.conflict_avg_score / (ncols * pscost.conflict_weight)

    local origCols = postsolveStack:getOrigCols()
    for k = 0, origCols.n - 1 do
        local i = origCols[k]
        local origCol = postsolveStack:getOrigColIndex(i)
        self.pseudocostup[origCol] = pscost.pseudocostup[i]
        self.pseudocostdown[origCol] = pscost.pseudocostdown[i]
        self.nsamplesup[origCol] = math_min(maxCount, pscost.nsamplesup[i])
        self.nsamplesdown[origCol] = math_min(maxCount, pscost.nsamplesdown[i])
        self.inferencesup[origCol] = pscost.inferencesup[i]
        self.inferencesdown[origCol] = pscost.inferencesdown[i]
        self.ninferencesup[origCol] = 1
        self.ninferencesdown[origCol] = 1
        self.conflictscoreup[origCol] = pscost.conflictscoreup[i] / pscost.conflict_weight
        self.conflictscoredown[origCol] = pscost.conflictscoredown[i] / pscost.conflict_weight
    end
    return self
end
