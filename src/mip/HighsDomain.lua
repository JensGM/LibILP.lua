-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsDomain.cpp and HighsDomain.h, HiGHS 1.16.0. MIT licence.
--
-- The domain of the MIP: the column bounds with the stack of changes made to
-- them, activity-based propagation of the model rows, of the cut pools and
-- of the conflict pools, the objective propagation, dual fixing during
-- probing, and conflict analysis (HighsDomain::ConflictSet).
--
-- Differences in form, so that the code of the other MIP classes fits:
--
--   - Copying. HighsDomain is copied by value in C++; here `dom:copy()` is the
--     copy constructor and `dom:assign(other)` the assignment operator. The
--     propagation objects of the cut and conflict pools register with their
--     pool when made and leave it in their destructor; Lua has no
--     destructors, so `dom:destroy()` is ~HighsDomain: whoever lets a copied
--     domain go (where the C++ object goes out of scope) calls it, or the
--     pools keep notifying the dead domain.
--   - Pointers into arrays. A C++ parameter `const HighsInt* inds,
--     const double* vals` (always into the same position of their arrays) is
--     a pair of vectors and an optional offset at the end of the argument
--     list (0 if left out): `propagateRowUpper(Rindex, Rvalue, Rlen, Rupper,
--     minactivity, ninfmin, boundchgs [, Roffset [, boundchgsOffset]])`,
--     `conflictAnalysis(proofinds, proofvals, prooflen, proofrhs,
--     conflictPool, globaldom, pseudocost [, proofOffset])`,
--     `tightenCoefficients(inds, vals, len, rhs)` returns the new rhs.
--     getCutoffConstraint() and ObjectivePropagation:getPropagationConstraint
--     return vals, inds, len, rhs (all from position 0).
--   - What this file calls on other classes, read when called and under
--     their C++ names: mipsolver:numCol(), numRow(), numNonzero(),
--     rowLower(i), rowUpper(i), variableType(i), isColIntegral(i),
--     isColContinuous(i), mipsolver.model_, mipsolver.submip,
--     mipsolver.mipdata_ with feastol, epsilon, upper_limit, ARstart_,
--     ARindex_, ARvalue_, integral_cols, detectSymmetries, objectiveFunction,
--     cliquetable, implications, nodequeue, debugSolution, getDomain(),
--     getCutPool(), getConflictPool(), parallelLockActive(), and
--     getRow(row), which returns rowlen, rowinds, rowvals, offset as
--     HighsCutPool:getCut does (the C++ returns pointers).
--   - Out-parameters are extra return values: computeMinActivity(start, end,
--     ARindex, ARvalue) returns ninfmin, activitymin; adjustedUb(col,
--     boundVal) returns bound, accept; getColLowerPos(col, stackpos)
--     returns lb, pos; walkBoundChain(pos, target, direction) returns
--     found, pos.
--   - Overloads: changeBound(boundchg [, reason]) or changeBound(boundtype,
--     col, boundval [, reason]); setDomainChangeStack(domchgstack
--     [, branchingPositions]); conflictAnalysis with three or with seven
--     arguments.
--   - std::set<LocalDomChg> (the frontiers) is a LocalDomChgSet: a vector of
--     LocalDomChg in increasing pos, whose elements stand for the set's
--     iterators (they stay the same tables while they are in the set).
--   - The vectors of HighsDomainChange in this file hold tables that are not
--     changed after they are stored; a change that the C++ makes to a copy
--     is made to a copy here too.
--   - `assert` and the #ifndef NDEBUG checks are dropped.
local H = LibILP.highs

local vec, vecPush, vecPop, vecResize, vecClear, vecAssign, vecCopy =
    H.vec, H.vecPush, H.vecPop, H.vecResize, H.vecClear, H.vecAssign, H.vecCopy
local HighsCDouble = H.HighsCDouble
local HighsDomainChange = H.HighsDomainChange
local CD = HighsCDouble.new
local pairAdd, pairTimesNum, pairMinus, pairMinusNum, pairNumMinus, pairPlusNum, pairDivNum, pairAbs =
    HighsCDouble.pairAdd, HighsCDouble.pairTimesNum, HighsCDouble.pairMinus, HighsCDouble.pairMinusNum,
    HighsCDouble.pairNumMinus, HighsCDouble.pairPlusNum, HighsCDouble.pairDivNum, HighsCDouble.pairAbs
local pairSub = HighsCDouble.pairSub
local pairFloor, pairCeil, pairRenormalize = HighsCDouble.pairFloor, HighsCDouble.pairCeil, HighsCDouble.pairRenormalize
local factor = 134217729 -- (HighsCDouble's split factor, double((1 << 27) + 1))
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local kHighsTiny = H.kHighsTiny
-- split(kHighsTiny) (HighsCDouble's): the same two numbers at every call, made once
local tinyB1, tinyB2
do
    local s = factor * kHighsTiny
    tinyB1 = s - (s - kHighsTiny)
    tinyB2 = kHighsTiny - tinyB1
end
local kHighsInvMacheps = H.kHighsInvMacheps
local kLower = H.HighsBoundType.kLower
local kUpper = H.HighsBoundType.kUpper
local kContinuous = H.HighsVarType.kContinuous
local band, bor = bit.band, bit.bor
local math_min, math_abs, math_floor, math_ceil = math.min, math.abs, math.floor, math.ceil
-- std::max({a, b, c}) (max_element: the first largest) is stdmax(stdmax(a, b), c)
local stdmax, stdmin = H.stdmax, H.stdmin
local setmetatable = setmetatable

-- (the port's yield points in the loops over a row or a column: the entries
-- visited since the last one, counted over calls, so that many short rows or
-- columns in a row of calls also reach one)
local yieldWork = 0

local function newDomchg(boundval, column, boundtype) return HighsDomainChange.new(boundval, column, boundtype) end

-- a vector of HighsCDouble, copied deeply
local function vecCopyCD(v)
    local c = { n = v.n }
    for i = 0, v.n - 1 do c[i] = CD(v[i]) end
    return c
end

-- vector::resize for a vector of HighsCDouble: new entries are 0
local function vecResizeCD(v, n)
    for i = v.n, n - 1 do v[i] = CD(0.0) end
    v.n = n
end

-- a vector of {first, second} pairs (or other flat tables), copied deeply
local function vecCopyPairs(v)
    local c = { n = v.n }
    for i = 0, v.n - 1 do
        local p = v[i]
        c[i] = { first = p.first, second = p.second }
    end
    return c
end

-- sorts v[first .. last - 1] by the strict order before(a, b), or by `<`
-- without one: HiGHS's own pdqsort (H.pdqsort, in Lua so that a long sort can
-- give the frame back; a table.sort comparator cannot yield), as the C++
-- calls it (resolveCandidate's operator< is `before`)
local function sortRange(v, first, last, before)
    H.pdqsort(v, first, last, before)
end

-- std::push_heap / std::pop_heap of libstdc++ with comp(a, b) the "less"
local function pushHeapHole(h, holeIndex, topIndex, value, comp)
    local parent = math_floor((holeIndex - 1) / 2)
    while holeIndex > topIndex and comp(h[parent], value) do
        h[holeIndex] = h[parent]
        holeIndex = parent
        parent = math_floor((holeIndex - 1) / 2)
    end
    h[holeIndex] = value
end

local function pushHeap(h, comp) pushHeapHole(h, h.n - 1, 0, h[h.n - 1], comp) end

-- pop_heap: moves the top to the back (the caller pops it)
local function popHeap(h, comp)
    local len = h.n
    if len > 1 then
        local value = h[len - 1]
        h[len - 1] = h[0]
        local n = len - 1
        local holeIndex = 0
        local secondChild = 0
        while secondChild < math_floor((n - 1) / 2) do
            secondChild = 2 * (secondChild + 1)
            if comp(h[secondChild], h[secondChild - 1]) then secondChild = secondChild - 1 end
            h[holeIndex] = h[secondChild]
            holeIndex = secondChild
        end
        if n % 2 == 0 and secondChild == math_floor((n - 2) / 2) then
            secondChild = 2 * (secondChild + 1)
            h[holeIndex] = h[secondChild - 1]
            holeIndex = secondChild - 1
        end
        pushHeapHole(h, holeIndex, 0, value, comp)
    end
end

local function b2n(b) return b and 1 or 0 end

--------------------------------------------------------------------------
-- static helpers
--------------------------------------------------------------------------
-- The HighsCDouble values of these helpers and of their callers' locals are
-- kept as two numbers hi, lo (HighsCDouble.pair*: the same operations as the
-- operators, without a table per value); coef, val, lb, ub, the bounds and
-- the right-hand sides are C++ doubles, Lua numbers.

-- static HighsCDouble activityContributionMin(double coef, double lb, double ub):
-- returns its hi, lo
local function activityContributionMinPair(coef, lb, ub)
    if coef < 0 then
        if ub == kHighsInf then return -kHighsInf, 0.0 end -- CD(-kHighsInf)

        return pairTimesNum(ub, 0.0, coef) -- coef * CD(ub)
    else
        if lb == -kHighsInf then return -kHighsInf, 0.0 end

        return pairTimesNum(lb, 0.0, coef)
    end
end

local function activityContributionMaxPair(coef, lb, ub)
    if coef < 0 then
        if lb == -kHighsInf then return kHighsInf, 0.0 end -- CD(kHighsInf)

        return pairTimesNum(lb, 0.0, coef) -- coef * CD(lb)
    else
        if ub == kHighsInf then return kHighsInf, 0.0 end

        return pairTimesNum(ub, 0.0, coef)
    end
end

-- static HighsCDouble computeDelta(double val, double oldbound, double newbound,
--                                  double inf, HighsInt& numinfs): returns delta's hi, lo and numinfs
local function computeDeltaPair(val, oldbound, newbound, inf, numinfs)
    local hi, lo
    if oldbound == inf then
        numinfs = numinfs - 1
        hi, lo = pairTimesNum(newbound, 0.0, val) -- CD(newbound) * val
    elseif newbound == inf then
        numinfs = numinfs + 1
        hi, lo = pairTimesNum(-oldbound, 0.0, val) -- CD(-oldbound) * val
    else
        -- (CD(newbound) - CD(oldbound)) * val, written out:
        -- hi, lo = pairMinus(newbound, 0.0, oldbound, 0.0)
        local b = -oldbound
        local x = newbound + b
        local z = x - newbound
        local ahi, alo = x, ((newbound - (x - z)) + (b - z)) + 0.0 - 0.0
        -- hi, lo = pairTimesNum(ahi, alo, val)
        hi = ahi * val
        local s = factor * ahi
        local a1 = s - (s - ahi)
        local a2 = ahi - a1
        s = factor * val
        local b1 = s - (s - val)
        local b2 = val - b1
        lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
        local c = alo * val
        x = c + hi
        z = x - c
        hi, lo = x, lo + ((c - (x - z)) + (hi - z))
    end
    return hi, lo, numinfs
end

local function boundRange(upper_bound, lower_bound, tolerance, var_type)
    -- the range is infinite if one of the bounds is infinite
    if lower_bound <= -kHighsInf or upper_bound >= kHighsInf then return kHighsInf end
    local range = upper_bound - lower_bound
    return range - (var_type == kContinuous and stdmax(0.3 * range, 1000.0 * tolerance) or tolerance)
end

local function computePrio(val, bound, globalbound, numnodes)
    return math_abs(val * (bound - globalbound) * (1 + numnodes))
end

--------------------------------------------------------------------------
-- class HighsDomain
--------------------------------------------------------------------------
local HighsDomain = {}
HighsDomain.__index = HighsDomain
H.HighsDomain = HighsDomain

--------------------------------------------------------------------------
-- struct HighsDomain::Reason
--------------------------------------------------------------------------
local Reason = {}
Reason.__index = Reason
HighsDomain.Reason = Reason

Reason.kBranching = -1
Reason.kUnknown = -2
Reason.kModelRowUpper = -3
Reason.kModelRowLower = -4
Reason.kCliqueTable = -5
Reason.kConflictingBounds = -6
Reason.kObjective = -7

local kBranching, kUnknown, kModelRowUpper, kModelRowLower = -1, -2, -3, -4
local kCliqueTable, kConflictingBounds, kObjective = -5, -6, -7

function Reason.new(type, index) return setmetatable({ type = type or 0, index = index or 0 }, Reason) end

local newReason = Reason.new

function Reason.branching() return newReason(kBranching, 0) end

function Reason.unspecified() return newReason(kUnknown, 0) end

function Reason.cliqueTable(col, val) return newReason(kCliqueTable, 2 * col + val) end

function Reason.modelRowUpper(row) return newReason(kModelRowUpper, row) end

function Reason.modelRowLower(row) return newReason(kModelRowLower, row) end

function Reason.cut(cutpool, cut) return newReason(cutpool, cut) end

function Reason.conflictingBounds(pos) return newReason(kConflictingBounds, pos) end

function Reason.objective() return newReason(kObjective, 0) end

function Reason:copy() return newReason(self.type, self.index) end

--------------------------------------------------------------------------
-- struct HighsDomain::ConflictSet::LocalDomChg, and the std::set of them
--------------------------------------------------------------------------
local ConflictSet = {}
ConflictSet.__index = ConflictSet
HighsDomain.ConflictSet = ConflictSet

local LocalDomChg = {}
LocalDomChg.__index = LocalDomChg
ConflictSet.LocalDomChg = LocalDomChg

-- LocalDomChg{pos, domchg}: holds its own copy of the domain change
function LocalDomChg.new(pos, domchg)
    return setmetatable({ pos = pos, domchg = domchg and domchg:copy() or newDomchg() }, LocalDomChg)
end

local newLocalDomChg = LocalDomChg.new

function LocalDomChg:copy() return newLocalDomChg(self.pos, self.domchg) end

function LocalDomChg.lt(a, b) return a.pos < b.pos end

-- std::set<LocalDomChg>, ordered by pos: the entries are set[0 .. set.n - 1]
local LocalDomChgSet = {}
LocalDomChgSet.__index = LocalDomChgSet
ConflictSet.LocalDomChgSet = LocalDomChgSet

function LocalDomChgSet.new() return setmetatable({ n = 0 }, LocalDomChgSet) end

-- the first index whose pos is not less than pos
function LocalDomChgSet:lower_bound(pos)
    local lo, hi = 0, self.n
    while lo < hi do
        local mid = math_floor((lo + hi) / 2)
        if self[mid].pos < pos then lo = mid + 1 else hi = mid end
    end
    return lo
end

-- the first index whose pos is greater than pos
function LocalDomChgSet:upper_bound(pos)
    local lo, hi = 0, self.n
    while lo < hi do
        local mid = math_floor((lo + hi) / 2)
        if self[mid].pos <= pos then lo = mid + 1 else hi = mid end
    end
    return lo
end

-- find: the element with this pos, or nil (end())
function LocalDomChgSet:find(pos)
    local i = self:lower_bound(pos)
    if i < self.n and self[i].pos == pos then return self[i] end
    return nil
end

function LocalDomChgSet:count(locdomchg) return self:find(locdomchg.pos) and 1 or 0 end

-- insert(value): returns the element in the set and whether it was inserted
-- (a copy of the value)
function LocalDomChgSet:insert(locdomchg)
    local i = self:lower_bound(locdomchg.pos)
    if i < self.n and self[i].pos == locdomchg.pos then return self[i], false end
    for k = self.n, i + 1, -1 do self[k] = self[k - 1] end
    local elem = locdomchg:copy()
    self[i] = elem
    self.n = self.n + 1
    return elem, true
end

-- insert(first, last) of a vector of LocalDomChg
function LocalDomChgSet:insertRange(v)
    for k = 0, v.n - 1 do self:insert(v[k]) end
end

-- erase(iterator): the element
function LocalDomChgSet:erase(elem)
    local i = self:lower_bound(elem.pos)
    if i < self.n and self[i] == elem then
        for k = i, self.n - 2 do self[k] = self[k + 1] end
        self[self.n - 1] = nil
        self.n = self.n - 1
    end
end

function LocalDomChgSet:size() return self.n end

function LocalDomChgSet:empty() return self.n == 0 end

function LocalDomChgSet:clear()
    for k = 0, self.n - 1 do self[k] = nil end
    self.n = 0
end

--------------------------------------------------------------------------
-- struct HighsDomain::ConflictPoolPropagation
--------------------------------------------------------------------------
local ConflictPoolPropagation = {}
ConflictPoolPropagation.__index = ConflictPoolPropagation
HighsDomain.ConflictPoolPropagation = ConflictPoolPropagation

-- struct WatchedLiteral { HighsDomainChange domchg = {0.0, -1, kLower}; HighsInt prev = -1; HighsInt next = -1; }
local WatchedLiteral = {}
ConflictPoolPropagation.WatchedLiteral = WatchedLiteral
function WatchedLiteral.new() return { domchg = newDomchg(0.0, -1, kLower), prev = -1, next = -1 } end

local function copyWatchedLiterals(v)
    local c = { n = v.n }
    for i = 0, v.n - 1 do
        local w = v[i]
        c[i] = { domchg = w.domchg:copy(), prev = w.prev, next = w.next }
    end
    return c
end

function ConflictPoolPropagation:linkWatchedLiteral(linkPos)
    local w = self.watchedLiterals_[linkPos]
    -- HighsInt& head = ...: the vector that holds it, at index column
    local headT = w.domchg.boundtype == kLower and self.colLowerWatched_ or self.colUpperWatched_
    local headK = w.domchg.column

    w.prev = -1
    w.next = headT[headK]
    if headT[headK] ~= -1 then self.watchedLiterals_[headT[headK]].prev = linkPos end
    headT[headK] = linkPos
end

function ConflictPoolPropagation:unlinkWatchedLiteral(linkPos)
    local watchedLiterals_ = self.watchedLiterals_
    local w = watchedLiterals_[linkPos]
    if w.domchg.column == -1 then return end

    local headT = w.domchg.boundtype == kLower and self.colLowerWatched_ or self.colUpperWatched_
    local headK = w.domchg.column
    w.domchg.column = -1
    local prev = w.prev
    local next = w.next
    if prev ~= -1 then
        watchedLiterals_[prev].next = next
    else
        headT[headK] = next
    end

    if next ~= -1 then watchedLiterals_[next].prev = prev end
end

-- ConflictPoolPropagation(HighsInt conflictpoolindex, HighsDomain* domain, HighsConflictPool& conflictpool_)
function ConflictPoolPropagation.new(conflictpoolindex, domain, conflictpool_)
    local self = setmetatable({
        conflictpoolindex = conflictpoolindex,
        domain = domain,
        conflictpool_ = conflictpool_,
        colLowerWatched_ = vec(),
        colUpperWatched_ = vec(),
        conflictFlag_ = vec(),
        propagateConflictInds_ = vec(),
        watchedLiterals_ = vec(),
    }, ConflictPoolPropagation)
    vecResize(self.colLowerWatched_, domain.mipsolver:numCol(), -1)
    vecResize(self.colUpperWatched_, domain.mipsolver:numCol(), -1)
    conflictpool_:addPropagationDomain(self)
    return self
end

-- the copy constructor
function ConflictPoolPropagation:copy()
    local other = self
    local c = setmetatable({
        conflictpoolindex = other.conflictpoolindex,
        domain = other.domain,
        conflictpool_ = other.conflictpool_,
        colLowerWatched_ = vecCopy(other.colLowerWatched_),
        colUpperWatched_ = vecCopy(other.colUpperWatched_),
        conflictFlag_ = vecCopy(other.conflictFlag_),
        propagateConflictInds_ = vecCopy(other.propagateConflictInds_),
        watchedLiterals_ = copyWatchedLiterals(other.watchedLiterals_),
    }, ConflictPoolPropagation)
    local mipdata_ = c.domain.mipsolver.mipdata_
    if not mipdata_:parallelLockActive() or c.conflictpool_ ~= mipdata_:getConflictPool() then
        c.conflictpool_:addPropagationDomain(c)
    end
    return c
end

-- operator=
function ConflictPoolPropagation:assign(other)
    if self == other then return self end
    if self.conflictpool_ then self.conflictpool_:removePropagationDomain(self) end
    self.conflictpoolindex = other.conflictpoolindex
    self.domain = other.domain
    self.conflictpool_ = other.conflictpool_
    self.colLowerWatched_ = vecCopy(other.colLowerWatched_)
    self.colUpperWatched_ = vecCopy(other.colUpperWatched_)
    self.conflictFlag_ = vecCopy(other.conflictFlag_)
    self.propagateConflictInds_ = vecCopy(other.propagateConflictInds_)
    self.watchedLiterals_ = copyWatchedLiterals(other.watchedLiterals_)
    if self.conflictpool_ then self.conflictpool_:addPropagationDomain(self) end
    return self
end

-- ~ConflictPoolPropagation()
function ConflictPoolPropagation:destroy() self.conflictpool_:removePropagationDomain(self) end

function ConflictPoolPropagation:conflictDeleted(conflict)
    self.conflictFlag_[conflict] = bor(self.conflictFlag_[conflict], 8)
    self:unlinkWatchedLiteral(2 * conflict)
    self:unlinkWatchedLiteral(2 * conflict + 1)
end

function ConflictPoolPropagation:conflictAdded(conflict)
    local conflictpool_ = self.conflictpool_
    local domain = self.domain
    local start = conflictpool_:getConflictRanges()[conflict].first
    local end_ = conflictpool_:getConflictRanges()[conflict].second
    local conflictEntries = conflictpool_:getConflictEntryVector()
    local watchedLiterals_ = self.watchedLiterals_

    if self.conflictFlag_.n <= conflict then
        -- watchedLiterals_.resize(2 * conflict + 2)
        for i = watchedLiterals_.n, 2 * conflict + 1 do watchedLiterals_[i] = WatchedLiteral.new() end
        if watchedLiterals_.n < 2 * conflict + 2 then watchedLiterals_.n = 2 * conflict + 2 end
        vecResize(self.conflictFlag_, conflict + 1)
    end

    local numWatched = 0
    for i = start, end_ - 1 do
        if not domain:isActive(conflictEntries[i]) then
            local watchPos = 2 * conflict + numWatched
            watchedLiterals_[watchPos].domchg = conflictEntries[i]:copy()
            self:linkWatchedLiteral(watchPos)
            numWatched = numWatched + 1
            if numWatched == 2 then break end
        end
    end
    if numWatched == 0 then
        -- std::array<std::pair<HighsInt, HighsInt>, 2> latestActive
        local la0f, la0s, la1f, la1s
        local numActive = 0
        for i = start, end_ - 1 do
            local pos
            if conflictEntries[i].boundtype == kLower then
                pos = domain.colLowerPos_[conflictEntries[i].column]
            else
                pos = domain.colUpperPos_[conflictEntries[i].column]
            end
            if numActive == 0 then
                la0f, la0s = pos, i
                numActive = 1
            elseif numActive == 1 then
                la1f, la1s = pos, i
                numActive = 2
                if la0f < la1f then la0f, la0s, la1f, la1s = la1f, la1s, la0f, la0s end
            elseif numActive == 2 then
                if pos > la1f then
                    la1f, la1s = pos, i
                    if la0f < la1f then la0f, la0s, la1f, la1s = la1f, la1s, la0f, la0s end
                end
            end
        end
        for i = 0, numActive - 1 do
            local watchPos = 2 * conflict + i
            watchedLiterals_[watchPos].domchg = conflictEntries[i == 0 and la0s or la1s]:copy()
            self:linkWatchedLiteral(watchPos)
        end
    elseif numWatched == 1 then
        local latestActive = -1
        local latestPos = -1

        for i = start, end_ - 1 do
            -- the inactive literal is already watched, so only consider the active
            -- ones
            if domain:isActive(conflictEntries[i]) then
                local pos
                if conflictEntries[i].boundtype == kLower then
                    pos = domain.colLowerPos_[conflictEntries[i].column]
                else
                    pos = domain.colUpperPos_[conflictEntries[i].column]
                end
                if pos > latestPos then
                    latestActive = i
                    latestPos = pos
                end
            end
        end
        if latestActive ~= -1 then
            local watchPos = 2 * conflict + 1
            watchedLiterals_[watchPos].domchg = conflictEntries[latestActive]:copy()
            self:linkWatchedLiteral(watchPos)
        end
    end

    self.conflictFlag_[conflict] = bor(numWatched, band(self.conflictFlag_[conflict], 4))
    self:markPropagateConflict(conflict)
end

function ConflictPoolPropagation:markPropagateConflict(conflict)
    if self.conflictFlag_[conflict] < 2 then
        vecPush(self.propagateConflictInds_, conflict)
        self.conflictFlag_[conflict] = bor(self.conflictFlag_[conflict], 4)
    end
end

function ConflictPoolPropagation:updateActivityLbChange(col, oldbound, newbound)
    local watchedLiterals_ = self.watchedLiterals_
    local i = self.colLowerWatched_[col]
    while i ~= -1 do
        local conflict = math_floor(i / 2)

        local domchg = watchedLiterals_[i].domchg
        -- uint8_t numInactiveDelta: -1 is 255, and the flag wraps modulo 256
        local numInactiveDelta = b2n(domchg.boundval > newbound) - b2n(domchg.boundval > oldbound)
        if numInactiveDelta ~= 0 then
            self.conflictFlag_[conflict] = (self.conflictFlag_[conflict] + numInactiveDelta) % 256
            self:markPropagateConflict(conflict)
        end
        i = watchedLiterals_[i].next
    end
end

function ConflictPoolPropagation:updateActivityUbChange(col, oldbound, newbound)
    local watchedLiterals_ = self.watchedLiterals_
    local i = self.colUpperWatched_[col]
    while i ~= -1 do
        local conflict = math_floor(i / 2)

        local domchg = watchedLiterals_[i].domchg
        local numInactiveDelta = b2n(domchg.boundval < newbound) - b2n(domchg.boundval < oldbound)
        if numInactiveDelta ~= 0 then
            self.conflictFlag_[conflict] = (self.conflictFlag_[conflict] + numInactiveDelta) % 256
            self:markPropagateConflict(conflict)
        end
        i = watchedLiterals_[i].next
    end
end

function ConflictPoolPropagation:propagateConflict(conflict)
    local domain = self.domain
    -- remove propagate flag, but keep watched and deleted information
    self.conflictFlag_[conflict] = band(self.conflictFlag_[conflict], 3 + 8)
    -- if two inactive literals are watched or conflict has been deleted skip
    if self.conflictFlag_[conflict] >= 2 then return end

    if domain.infeasible_ then return end

    local conflictpool_ = self.conflictpool_
    local entries = conflictpool_:getConflictEntryVector()
    local start = conflictpool_:getConflictRanges()[conflict].first
    if start == -1 then
        self:unlinkWatchedLiteral(2 * conflict)
        self:unlinkWatchedLiteral(2 * conflict + 1)
        return
    end
    local end_ = conflictpool_:getConflictRanges()[conflict].second
    -- WatchedLiteral* watched = watchedLiterals_.data() + 2 * conflict;
    local watchedLiterals_ = self.watchedLiterals_
    local w0 = 2 * conflict

    -- HighsInt inactive[2]: the two locals inactive0, inactive1 (each read
    -- only after it is set)
    local inactive0, inactive1
    local numInactive = 0
    local col_lower_, col_upper_ = domain.col_lower_, domain.col_upper_
    for i = start, end_ - 1 do
        -- domain:isActive(entries[i]), written out
        local e = entries[i]
        local active
        if e.boundtype == kLower then
            active = e.boundval <= col_lower_[e.column]
        else
            active = e.boundval >= col_upper_[e.column]
        end
        if not active then
            if numInactive == 0 then inactive0 = i else inactive1 = i end
            numInactive = numInactive + 1
            if numInactive == 2 then break end
        end
    end

    self.conflictFlag_[conflict] = numInactive

    if numInactive == 0 then
        domain.mipsolver.mipdata_.debugSolution:nodePruned(domain)
        domain.infeasible_ = true
        domain.infeasible_reason = Reason.cut(domain.cutpoolpropagation.n + self.conflictpoolindex, conflict)
        domain.infeasible_pos = domain.domchgstack_.n
        conflictpool_:resetAge(conflict)
    elseif numInactive == 1 then
        local domchg = domain:flip(entries[inactive0])
        if not domain:isActive(domchg) then
            domain:changeBound(domain:flip(entries[inactive0]),
                Reason.cut(domain.cutpoolpropagation.n + self.conflictpoolindex, conflict))
            conflictpool_:resetAge(conflict)
        end
    elseif numInactive == 2 then
        if watchedLiterals_[w0].domchg:ne(entries[inactive0]) then
            self:unlinkWatchedLiteral(2 * conflict)
            watchedLiterals_[w0].domchg = entries[inactive0]:copy()
            self:linkWatchedLiteral(2 * conflict)
        end

        if watchedLiterals_[w0 + 1].domchg:ne(entries[inactive1]) then
            self:unlinkWatchedLiteral(2 * conflict + 1)
            watchedLiterals_[w0 + 1].domchg = entries[inactive1]:copy()
            self:linkWatchedLiteral(2 * conflict + 1)
        end

        return
    end
end

--------------------------------------------------------------------------
-- struct HighsDomain::CutpoolPropagation
--------------------------------------------------------------------------
local CutpoolPropagation = {}
CutpoolPropagation.__index = CutpoolPropagation
HighsDomain.CutpoolPropagation = CutpoolPropagation

-- CutpoolPropagation(HighsInt cutpoolindex, HighsDomain* domain, HighsCutPool& cutpool)
function CutpoolPropagation.new(cutpoolindex, domain, cutpool_)
    local self = setmetatable({
        cutpoolindex = cutpoolindex,
        domain = domain,
        cutpool = cutpool_,
        activitycuts_ = vec(),
        activitycutsinf_ = vec(),
        propagatecutflags_ = vec(),
        propagatecutinds_ = vec(),
        capacityThreshold_ = vec(),
    }, CutpoolPropagation)
    self.cutpool:addPropagationDomain(self)
    return self
end

-- the copy constructor
function CutpoolPropagation:copy()
    local other = self
    local c = setmetatable({
        cutpoolindex = other.cutpoolindex,
        domain = other.domain,
        cutpool = other.cutpool,
        activitycuts_ = vecCopyCD(other.activitycuts_),
        activitycutsinf_ = vecCopy(other.activitycutsinf_),
        propagatecutflags_ = vecCopy(other.propagatecutflags_),
        propagatecutinds_ = vecCopy(other.propagatecutinds_),
        capacityThreshold_ = vecCopy(other.capacityThreshold_),
    }, CutpoolPropagation)
    local mipdata_ = c.domain.mipsolver.mipdata_
    if not mipdata_:parallelLockActive() or c.cutpool ~= mipdata_:getCutPool() then
        c.cutpool:addPropagationDomain(c)
    end
    return c
end

-- Warning: When a domain is copy-assigned, e.g., in `resetLocalDomain`,
-- with the line `localdom = getDomain()`, then it is going to notify
-- all cut / conflict pools that the original was propagating.
-- This would be non-deterministic in the order in which the global
-- pool gets notified. Currently, such code is only run in serial.

-- operator=
function CutpoolPropagation:assign(other)
    if self == other then return self end
    if self.cutpool then self.cutpool:removePropagationDomain(self) end
    self.cutpoolindex = other.cutpoolindex
    self.domain = other.domain
    self.cutpool = other.cutpool
    self.activitycuts_ = vecCopyCD(other.activitycuts_)
    self.activitycutsinf_ = vecCopy(other.activitycutsinf_)
    self.propagatecutflags_ = vecCopy(other.propagatecutflags_)
    self.propagatecutinds_ = vecCopy(other.propagatecutinds_)
    self.capacityThreshold_ = vecCopy(other.capacityThreshold_)
    if self.cutpool then self.cutpool:addPropagationDomain(self) end
    return self
end

-- ~CutpoolPropagation()
function CutpoolPropagation:destroy() self.cutpool:removePropagationDomain(self) end

function CutpoolPropagation:recomputeCapacityThreshold(cut)
    local domain = self.domain
    local matrix = self.cutpool:getMatrix()
    local start = matrix:getRowStart(cut)
    local end_ = matrix:getRowEnd(cut)
    local arindex = matrix:getARindex()
    local arvalue = matrix:getARvalue()
    local col_lower_, col_upper_ = domain.col_lower_, domain.col_upper_
    local capacityThreshold_ = self.capacityThreshold_
    -- (domain:feastol() called once: nothing below changes it)
    local feastol = domain:feastol()
    capacityThreshold_[cut] = -feastol
    for i = start, end_ - 1 do
        local col = arindex[i]
        if col_upper_[col] ~= col_lower_[col] then
            local threshold = math_abs(arvalue[i]) *
                boundRange(col_upper_[col], col_lower_[col], feastol, domain:variableType(col))

            capacityThreshold_[cut] = stdmax(stdmax(capacityThreshold_[cut], threshold), feastol)
        end
    end
end

-- (the two branches of the C++ differ only in the last two calls)
function CutpoolPropagation:cutAdded(cut, propagate)
    local domain = self.domain
    if not propagate then
        if domain ~= domain.mipsolver.mipdata_:getDomain() then return end
    end
    local matrix = self.cutpool:getMatrix()
    local start = matrix:getRowStart(cut)
    local end_ = matrix:getRowEnd(cut)
    local arindex = matrix:getARindex()
    local arvalue = matrix:getARvalue()

    if self.activitycuts_.n <= cut then
        vecResizeCD(self.activitycuts_, cut + 1)
        vecResize(self.activitycutsinf_, cut + 1)
        vecResize(self.propagatecutflags_, cut + 1, 2)
        vecResize(self.capacityThreshold_, cut + 1)
    end

    self.propagatecutflags_[cut] = band(self.propagatecutflags_[cut], 253) -- &= ~uint8_t{2}
    self.activitycutsinf_[cut], self.activitycuts_[cut] = domain:computeMinActivity(start, end_, arindex, arvalue)

    if propagate then
        self:recomputeCapacityThreshold(cut)
        self:markPropagateCut(cut)
    end
end

function CutpoolPropagation:cutDeleted(cut, deletedOnlyForPropagation)
    local domain = self.domain
    if deletedOnlyForPropagation and domain == domain.mipsolver.mipdata_:getDomain() then return end

    if cut < self.propagatecutflags_.n then
        self.propagatecutflags_[cut] = bor(self.propagatecutflags_[cut], 2)
    end
end

function CutpoolPropagation:markPropagateCut(cut)
    if self.propagatecutflags_[cut] ~= 0 then return end
    -- activitycutsinf_[cut] == 1 or (rhs[cut] - activitycuts_[cut]):le(capacityThreshold_[cut]),
    -- the difference on pairs
    local mark = self.activitycutsinf_[cut] == 1
    if not mark then
        local act = self.activitycuts_[cut]
        local hi, lo = pairNumMinus(self.cutpool:getRhs()[cut], act.hi, act.lo)
        mark = hi + lo <= self.capacityThreshold_[cut]
    end
    if mark then
        vecPush(self.propagatecutinds_, cut)
        self.propagatecutflags_[cut] = bor(self.propagatecutflags_[cut], 1)
    end
end

function CutpoolPropagation:updateActivityLbChange(col, oldbound, newbound, threshold, activity, infeasdomain)
    local domain = self.domain
    local matrix = self.cutpool:getMatrix()
    local capacityThreshold_ = self.capacityThreshold_
    ---@type HighsCDouble[]
    local activitycuts_, activitycutsinf_ = self.activitycuts_, self.activitycutsinf_

    -- The lambdas are run as the loops of matrix:forEachNegativeColumnEntry
    -- and forEachPositiveColumnEntry (HighsDynamicRowMatrix's column lists,
    -- read as those methods read them), their bodies in place: `return
    -- false` stops the loop, `return true` goes on to the next entry.
    local ARrowindex_, ARvalue_ = matrix.ARrowindex_, matrix.ARvalue_

    if newbound < oldbound and threshold then
        local AnextNeg_ = matrix.AnextNeg_
        local iter = matrix.AheadNeg_[col]
        while iter ~= -1 do
            local row, val = ARrowindex_[iter], ARvalue_[iter]
            capacityThreshold_[row] = domain:updateThresholdLbChange(col, newbound, val, capacityThreshold_[row])
            iter = AnextNeg_[iter]
        end
    end

    if not activity then return end

    local AnextPos_ = matrix.AnextPos_
    if not infeasdomain then
        local iter = matrix.AheadPos_[col]
        while iter ~= -1 do
            local row, val = ARrowindex_[iter], ARvalue_[iter]
            local dhi, dlo
            dhi, dlo, activitycutsinf_[row] = computeDeltaPair(val, oldbound, newbound, -kHighsInf, activitycutsinf_[row])
            local act = activitycuts_[row]
            act.hi, act.lo = pairAdd(act.hi, act.lo, dhi, dlo) -- activitycuts_[row]:add(deltamin)

            if dhi + dlo <= 0 then -- deltamin:le(0)
                capacityThreshold_[row] = domain:updateThresholdLbChange(col, newbound, val, capacityThreshold_[row])
            else
                -- activitycutsinf_[row] == 0 and (activitycuts_[row] - rhs[row]):gt(domain:feastol())
                local cutInfeasible = false
                if activitycutsinf_[row] == 0 then
                    local h, l = pairMinusNum(act.hi, act.lo, self.cutpool:getRhs()[row])
                    cutInfeasible = h + l > domain:feastol()
                end
                if cutInfeasible then
                    domain.mipsolver.mipdata_.debugSolution:nodePruned(domain)
                    domain.infeasible_ = true
                    domain.infeasible_pos = domain.domchgstack_.n
                    domain.infeasible_reason = Reason.cut(self.cutpoolindex, row)
                    break
                end

                self:markPropagateCut(row)
            end
            iter = AnextPos_[iter]
        end
    end

    if domain.infeasible_ then
        oldbound, newbound = newbound, oldbound
        local iter = matrix.AheadPos_[col]
        while iter ~= -1 do
            local row, val = ARrowindex_[iter], ARvalue_[iter]
            local dhi, dlo
            dhi, dlo, activitycutsinf_[row] = computeDeltaPair(val, oldbound, newbound, -kHighsInf, activitycutsinf_[row])
            local act = activitycuts_[row]
            act.hi, act.lo = pairAdd(act.hi, act.lo, dhi, dlo) -- activitycuts_[row]:add(delta)

            if domain.infeasible_reason.index == row and domain.infeasible_reason.type == self.cutpoolindex then
                break
            end
            iter = AnextPos_[iter]
        end
    end
end

function CutpoolPropagation:updateActivityUbChange(col, oldbound, newbound, threshold, activity, infeasdomain)
    local domain = self.domain
    local matrix = self.cutpool:getMatrix()
    local capacityThreshold_ = self.capacityThreshold_
    ---@type HighsCDouble[]
    local activitycuts_, activitycutsinf_ = self.activitycuts_, self.activitycutsinf_

    -- (the lambdas run as the loops of the column lists, as in
    -- updateActivityLbChange)
    local ARrowindex_, ARvalue_ = matrix.ARrowindex_, matrix.ARvalue_

    if newbound > oldbound and threshold then
        local AnextPos_ = matrix.AnextPos_
        local iter = matrix.AheadPos_[col]
        while iter ~= -1 do
            local row, val = ARrowindex_[iter], ARvalue_[iter]
            capacityThreshold_[row] = domain:updateThresholdUbChange(col, newbound, val, capacityThreshold_[row])
            iter = AnextPos_[iter]
        end
    end

    if not activity then return end

    local AnextNeg_ = matrix.AnextNeg_
    if not infeasdomain then
        local iter = matrix.AheadNeg_[col]
        while iter ~= -1 do
            local row, val = ARrowindex_[iter], ARvalue_[iter]
            local dhi, dlo
            dhi, dlo, activitycutsinf_[row] = computeDeltaPair(val, oldbound, newbound, kHighsInf, activitycutsinf_[row])

            local act = activitycuts_[row]
            act.hi, act.lo = pairAdd(act.hi, act.lo, dhi, dlo) -- activitycuts_[row]:add(deltamin)

            if dhi + dlo <= 0 then -- deltamin:le(0)
                capacityThreshold_[row] = domain:updateThresholdUbChange(col, newbound, val, capacityThreshold_[row])
            else
                -- activitycutsinf_[row] == 0 and (activitycuts_[row] - rhs[row]):gt(domain:feastol())
                local cutInfeasible = false
                if activitycutsinf_[row] == 0 then
                    local h, l = pairMinusNum(act.hi, act.lo, self.cutpool:getRhs()[row])
                    cutInfeasible = h + l > domain:feastol()
                end
                if cutInfeasible then
                    domain.mipsolver.mipdata_.debugSolution:nodePruned(domain)
                    domain.infeasible_ = true
                    domain.infeasible_pos = domain.domchgstack_.n
                    domain.infeasible_reason = Reason.cut(self.cutpoolindex, row)
                    break
                end

                self:markPropagateCut(row)
            end
            iter = AnextNeg_[iter]
        end
    end

    if domain.infeasible_ then
        oldbound, newbound = newbound, oldbound
        local iter = matrix.AheadNeg_[col]
        while iter ~= -1 do
            local row, val = ARrowindex_[iter], ARvalue_[iter]
            local dhi, dlo
            dhi, dlo, activitycutsinf_[row] = computeDeltaPair(val, oldbound, newbound, kHighsInf, activitycutsinf_[row])
            local act = activitycuts_[row]
            act.hi, act.lo = pairAdd(act.hi, act.lo, dhi, dlo) -- activitycuts_[row]:add(delta)

            if domain.infeasible_reason.index == row and domain.infeasible_reason.type == self.cutpoolindex then
                break
            end
            iter = AnextNeg_[iter]
        end
    end
end

--------------------------------------------------------------------------
-- struct HighsDomain::DualFixProbingPropagation
--------------------------------------------------------------------------
local DualFixProbingPropagation = {}
DualFixProbingPropagation.__index = DualFixProbingPropagation
HighsDomain.DualFixProbingPropagation = DualFixProbingPropagation

-- enum DualFixProbingFixDirection (plain: reachable both ways)
local FixUndecided, FixLowerBound, FixUpperBound = 0, 1, 2
DualFixProbingPropagation.DualFixProbingFixDirection = { FixUndecided = 0, FixLowerBound = 1, FixUpperBound = 2 }
DualFixProbingPropagation.FixUndecided = FixUndecided
DualFixProbingPropagation.FixLowerBound = FixLowerBound
DualFixProbingPropagation.FixUpperBound = FixUpperBound

-- struct RowSide { HighsInt row; bool isRhs; operator size_t() const { return 2 * row + isRhs; } }
local function rowSideIndex(side) return 2 * side.row + (side.isRhs and 1 or 0) end
DualFixProbingPropagation.rowSideIndex = rowSideIndex

function DualFixProbingPropagation.new()
    return setmetatable({
        domain = nil,
        mipsolver = nil,
        redundantRowFlags_ = vec(),
        redundantRowInds_ = vec(),
        previousRedundantRowSize = 0,
        numGlobalRedundantRows_ = 0,
        numCachedGlobalRedundantRows_ = 0,
        zeroCostDirections_ = vec(),
        fixedZeroCostColumns_ = vec(),
        applyingZeroCostFixings_ = false,
        zeroCostStartPos_ = kHighsIInf,
        storeLiftingOpportunity = nil,
        enabled_ = false,
        colLowerLocksOriginal_ = vec(),
        colUpperLocksOriginal_ = vec(),
        colLowerReducedNumLocks_ = vec(),
        colUpperReducedNumLocks_ = vec(),
        clearColNumReducedLocks_ = vec(),
        candidateFixedCols_ = vec(),
        candidateColFixedFlags_ = vec(),
        globalCandidateFixedCols_ = vec(),
    }, DualFixProbingPropagation)
end

function DualFixProbingPropagation:setEnabled(val) self.enabled_ = val end

function DualFixProbingPropagation:isEnabled() return self.enabled_ end

-- active only when new redundant rows are found.
function DualFixProbingPropagation:isActive()
    return self.enabled_ and (self.candidateFixedCols_.n ~= 0 or self.redundantRowInds_.n > self.previousRedundantRowSize)
end

function DualFixProbingPropagation:isZeroCostFixingActive() return self.applyingZeroCostFixings_ end

-- mark the position when the first zero-cost variable can be fixed to its
-- lower or upper bound.
function DualFixProbingPropagation:setZeroCostFixingPosition(v) self.zeroCostStartPos_ = v end

function DualFixProbingPropagation:getZeroCostFixingPosition() return self.zeroCostStartPos_ end

function DualFixProbingPropagation:ableToFixToLb(col)
    return self.domain.col_lower_[col] ~= -kHighsInf and self.mipsolver.model_.col_cost_[col] >= 0
end

function DualFixProbingPropagation:ableToFixToUb(col)
    return self.domain.col_upper_[col] ~= kHighsInf and self.mipsolver.model_.col_cost_[col] <= 0
end

function DualFixProbingPropagation:beginProbing()
    self.previousRedundantRowSize = self.numGlobalRedundantRows_
    vecClear(self.fixedZeroCostColumns_)
    self:setZeroCostFixingPosition(kHighsIInf)
    self.applyingZeroCostFixings_ = false
    self:setEnabled(true)

    local clear = self.clearColNumReducedLocks_
    for k = 0, clear.n - 1 do
        local col = clear[k]
        self.colLowerReducedNumLocks_[col] = 0
        self.colUpperReducedNumLocks_[col] = 0
    end
    vecClear(clear)
    self:cacheGlobalRedundantRows()
end

function DualFixProbingPropagation:endProbing()
    self:setEnabled(false)
    for i = self.numGlobalRedundantRows_, self.redundantRowInds_.n - 1 do
        self.redundantRowFlags_[rowSideIndex(self.redundantRowInds_[i])] = false
    end
    vecResize(self.redundantRowInds_, self.numGlobalRedundantRows_)
    vecClear(self.fixedZeroCostColumns_)
    self.applyingZeroCostFixings_ = false
    self.storeLiftingOpportunity = nil
    local cand = self.candidateFixedCols_
    for k = 0, cand.n - 1 do self.candidateColFixedFlags_[cand[k]] = false end
    vecClear(cand)
end

function DualFixProbingPropagation:recomputeLocks()
    local mipsolver = self.domain.mipsolver
    self.mipsolver = mipsolver
    local numCol, numRow = mipsolver:numCol(), mipsolver:numRow()
    vecAssign(self.redundantRowFlags_, 2 * numRow, false)
    vecClear(self.redundantRowInds_)
    vecAssign(self.zeroCostDirections_, numCol, FixUndecided)
    vecClear(self.fixedZeroCostColumns_)

    self.applyingZeroCostFixings_ = false
    self.previousRedundantRowSize = 0
    self.numGlobalRedundantRows_ = 0
    self.numCachedGlobalRedundantRows_ = 0

    vecAssign(self.colLowerLocksOriginal_, numCol, 0)
    vecAssign(self.colUpperLocksOriginal_, numCol, 0)
    vecAssign(self.colLowerReducedNumLocks_, numCol, 0)
    vecAssign(self.colUpperReducedNumLocks_, numCol, 0)

    vecClear(self.candidateFixedCols_)
    vecAssign(self.candidateColFixedFlags_, numCol, false)
    vecClear(self.clearColNumReducedLocks_)
    vecClear(self.globalCandidateFixedCols_)

    -- compute the locks for each variable
    local model = mipsolver.model_
    local a_matrix_ = model.a_matrix_
    local colUpperLocksOriginal_, colLowerLocksOriginal_ = self.colUpperLocksOriginal_, self.colLowerLocksOriginal_
    for col = 0, a_matrix_.num_col_ - 1 do
        for k = a_matrix_.start_[col], a_matrix_.start_[col + 1] - 1 do
            local row = a_matrix_.index_[k]
            local val = a_matrix_.value_[k]
            local lhs = model.row_lower_[row]
            local rhs = model.row_upper_[row]
            if (val > 0 and rhs ~= kHighsInf) or (val < 0 and lhs ~= -kHighsInf) then
                colUpperLocksOriginal_[col] = colUpperLocksOriginal_[col] + 1
            end
            if (val > 0 and lhs ~= -kHighsInf) or (val < 0 and rhs ~= kHighsInf) then
                colLowerLocksOriginal_[col] = colLowerLocksOriginal_[col] + 1
            end
        end
    end

    -- Check for any pre-redundant rows
    for row = 0, numRow - 1 do
        self:updateRhsRedundant(row)
        self:updateLhsRedundant(row)
    end
end

function DualFixProbingPropagation:cacheGlobalRedundantRows()
    local mipsolver = self.mipsolver
    local mipdata_ = mipsolver.mipdata_
    -- Go through rows made redundant via domain changes made while
    -- dualFixProbingPropagation was not enabled
    while self.numCachedGlobalRedundantRows_ < self.numGlobalRedundantRows_ do
        local side = self.redundantRowInds_[self.numCachedGlobalRedundantRows_]
        local start = mipdata_.ARstart_[side.row]
        local end_ = mipdata_.ARstart_[side.row + 1]
        for i = start, end_ - 1 do
            local val = mipdata_.ARvalue_[i]
            if val ~= 0.0 then
                local col = mipdata_.ARindex_[i]
                local isUpperLock = (val > 0) == side.isRhs
                local locksT = isUpperLock and self.colUpperLocksOriginal_ or self.colLowerLocksOriginal_
                locksT[col] = locksT[col] - 1
                local cost = mipsolver.model_.col_cost_[col]
                if locksT[col] == 0 and ((isUpperLock and cost <= 0) or (not isUpperLock and cost >= 0)) then
                    vecPush(self.globalCandidateFixedCols_, col)
                end
            end
        end
        self.numCachedGlobalRedundantRows_ = self.numCachedGlobalRedundantRows_ + 1
    end

    -- Schedule candidate fixes. These will naturally get fixed in the
    -- global domain over time.
    local numCandidates = 0
    local global = self.globalCandidateFixedCols_
    for k = 0, global.n - 1 do
        local col = global[k]
        if not (self.domain:isFixed(col) or self.candidateColFixedFlags_[col]) then
            global[numCandidates] = col
            numCandidates = numCandidates + 1
            self.candidateColFixedFlags_[col] = true
            vecPush(self.candidateFixedCols_, col)
        end
    end
    vecResize(global, numCandidates)
end

-- (the RowSide { row, isRhs } is made only where it is stored; rowSideIndex of
-- it is 2 * row + 1 for the right-hand side, 2 * row + 0 for the left)
function DualFixProbingPropagation:updateRhsRedundant(row)
    local sideIndex = 2 * row + 1
    if self.domain.activitymaxinf_[row] ~= 0 or self.redundantRowFlags_[sideIndex] or
        self.mipsolver.model_.row_upper_[row] == kHighsInf then
        return
    end

    if self.domain:isRowUpperRedundant(row) then
        vecPush(self.redundantRowInds_, { row = row, isRhs = true })
        self.redundantRowFlags_[sideIndex] = true
        if not self:isEnabled() then self.numGlobalRedundantRows_ = self.numGlobalRedundantRows_ + 1 end
    end
end

function DualFixProbingPropagation:updateLhsRedundant(row)
    local sideIndex = 2 * row + 0
    if self.domain.activitymininf_[row] ~= 0 or self.redundantRowFlags_[sideIndex] or
        self.mipsolver.model_.row_lower_[row] == -kHighsInf then
        return
    end

    if self.domain:isRowLowerRedundant(row) then
        vecPush(self.redundantRowInds_, { row = row, isRhs = false })
        self.redundantRowFlags_[sideIndex] = true
        if not self:isEnabled() then self.numGlobalRedundantRows_ = self.numGlobalRedundantRows_ + 1 end
    end
end

function DualFixProbingPropagation:propagate()
    if not self:isActive() then return end
    local mipsolver = self.mipsolver
    local mipdata_ = mipsolver.mipdata_
    local domain = self.domain
    local candidateFixedCols_, candidateColFixedFlags_ = self.candidateFixedCols_, self.candidateColFixedFlags_
    local colLowerReducedNumLocks_, colUpperReducedNumLocks_ = self.colLowerReducedNumLocks_, self.colUpperReducedNumLocks_
    local colLowerLocksOriginal_, colUpperLocksOriginal_ = self.colLowerLocksOriginal_, self.colUpperLocksOriginal_

    local function addCandidateFixing(col)
        if not candidateColFixedFlags_[col] then
            vecPush(candidateFixedCols_, col)
            candidateColFixedFlags_[col] = true
        end
    end

    local function collectZeroCostFixing(col, direction)
        vecPush(self.fixedZeroCostColumns_, { col = col, direction = direction })
    end

    for i = self.previousRedundantRowSize, self.redundantRowInds_.n - 1 do
        local idx = self.redundantRowInds_[i]
        local row = idx.row
        local isLhs = not idx.isRhs
        local start = mipdata_.ARstart_[row]
        local end_ = mipdata_.ARstart_[row + 1]
        for j = start, end_ - 1 do
            local col = mipdata_.ARindex_[j]
            if not domain:isFixed(col) then
                local val = mipdata_.ARvalue_[j]
                local cost = mipsolver.model_.col_cost_[col]
                if val ~= 0.0 then
                    -- if LHS: Positive val removes a lower lock, negative an upper
                    -- if RHS: Negative val removes a lower lock, positive an upper
                    local reducesLowerLock = (val > 0) == isLhs
                    if reducesLowerLock and cost >= 0 then
                        if colLowerReducedNumLocks_[col] == 0 and colUpperReducedNumLocks_[col] == 0 then
                            vecPush(self.clearColNumReducedLocks_, col)
                        end
                        colLowerReducedNumLocks_[col] = colLowerReducedNumLocks_[col] + 1
                        if colLowerReducedNumLocks_[col] == colLowerLocksOriginal_[col] then addCandidateFixing(col) end
                    elseif not reducesLowerLock and cost <= 0 then
                        if colLowerReducedNumLocks_[col] == 0 and colUpperReducedNumLocks_[col] == 0 then
                            vecPush(self.clearColNumReducedLocks_, col)
                        end
                        colUpperReducedNumLocks_[col] = colUpperReducedNumLocks_[col] + 1
                        if colUpperReducedNumLocks_[col] == colUpperLocksOriginal_[col] then addCandidateFixing(col) end
                    end
                end
            end
        end
    end

    self.previousRedundantRowSize = self.redundantRowInds_.n

    -- for (const HighsInt col : candidateFixedCols_): the vector does not grow in the loop
    for k = 0, candidateFixedCols_.n - 1 do
        local col = candidateFixedCols_[k]
        if not domain:isFixed(col) then
            local canBeFixedToLower = self:ableToFixToLb(col) and
                colLowerReducedNumLocks_[col] == colLowerLocksOriginal_[col]
            local canBeFixedToUpper = self:ableToFixToUb(col) and
                colUpperReducedNumLocks_[col] == colUpperLocksOriginal_[col]
            if canBeFixedToLower or canBeFixedToUpper then
                local cost = mipsolver.model_.col_cost_[col]
                if cost == 0 then
                    local direction = self.zeroCostDirections_[col]
                    if direction == FixUndecided then
                        direction = canBeFixedToLower and FixLowerBound or FixUpperBound
                    end
                    if direction == FixLowerBound and canBeFixedToLower then
                        collectZeroCostFixing(col, FixLowerBound)
                    elseif direction == FixUpperBound and canBeFixedToUpper then
                        collectZeroCostFixing(col, FixUpperBound)
                    end
                else
                    if canBeFixedToLower then
                        domain:changeBound(kUpper, col, domain.col_lower_[col], Reason.unspecified())
                    elseif canBeFixedToUpper then
                        domain:changeBound(kLower, col, domain.col_upper_[col], Reason.unspecified())
                    end
                    if domain:infeasible() then break end
                end
            end
        end
    end

    for k = 0, candidateFixedCols_.n - 1 do candidateColFixedFlags_[candidateFixedCols_[k]] = false end
    vecClear(candidateFixedCols_)
end

function DualFixProbingPropagation:propagateZeroCosts()
    if self.fixedZeroCostColumns_.n == 0 then return end
    local domain = self.domain

    if self.storeLiftingOpportunity ~= nil then
        self.storeLiftingOpportunity()
        self.storeLiftingOpportunity = nil
    end

    self.applyingZeroCostFixings_ = true
    if self.zeroCostStartPos_ == kHighsIInf then
        self:setZeroCostFixingPosition(domain:getDomainChangeStack().n)
    end

    local fixed = self.fixedZeroCostColumns_
    for k = 0, fixed.n - 1 do
        local fixing = fixed[k]
        if not domain:isFixed(fixing.col) then
            if fixing.direction == FixLowerBound then
                domain:changeBound(kUpper, fixing.col, domain.col_lower_[fixing.col], Reason.unspecified())
            else
                domain:changeBound(kLower, fixing.col, domain.col_upper_[fixing.col], Reason.unspecified())
            end
            if not domain:infeasible() then
                self.zeroCostDirections_[fixing.col] = fixing.direction
            else
                break
            end
        end
    end

    vecClear(self.fixedZeroCostColumns_)
end

--------------------------------------------------------------------------
-- struct HighsDomain::ObjectivePropagation
--------------------------------------------------------------------------
local ObjectivePropagation = {}
ObjectivePropagation.__index = ObjectivePropagation
HighsDomain.ObjectivePropagation = ObjectivePropagation

-- class ObjectiveContributionTree : public highs::CacheMinRbTree<ObjectiveContributionTree>
-- with the key std::pair<double, HighsInt>(-contribution, col)
local ObjectiveContributionTree = setmetatable({}, { __index = H.CacheMinRbTree })
ObjectiveContributionTree.__index = ObjectiveContributionTree
ObjectivePropagation.ObjectiveContributionTree = ObjectiveContributionTree

function ObjectiveContributionTree.new(objProp, partition)
    local self = setmetatable({ nodes = objProp.objectiveLowerContributions }, ObjectiveContributionTree)
    local set = objProp.contributionPartitionSets[partition]
    H.CacheMinRbTree.init(self, set, "first", set, "second")
    return self
end

function ObjectiveContributionTree:getRbTreeLinks(node) return self.nodes[node].links end

function ObjectiveContributionTree:getKey(node)
    local n = self.nodes[node]
    return { -n.contribution, n.col }
end

function ObjectiveContributionTree:keyLess(a, b)
    if a[1] < b[1] then return true end
    if b[1] < a[1] then return false end
    return a[2] < b[2]
end

-- ObjectivePropagation(): the inactive one
function ObjectivePropagation.new(domain)
    if domain == nil then
        return setmetatable({
            domain = nil,
            objFunc = nil,
            cost = nil,
            objectiveLower = CD(0.0),
            numInfObjLower = 0,
            capacityThreshold = 0.0,
            isPropagated = false,
            objectiveLowerContributions = vec(),
            contributionPartitionSets = vec(),
            propagationConsBuffer = vec(),
            partitionCliqueData = vec(),
        }, ObjectivePropagation)
    end

    -- ObjectivePropagation(HighsDomain* domain)
    local self = setmetatable({
        domain = domain,
        objFunc = domain.mipsolver.mipdata_.objectiveFunction,
        -- cost(domain->mipsolver->model_->col_cost_.data())
        cost = domain.mipsolver.model_.col_cost_,
        objectiveLower = CD(0.0),
        numInfObjLower = 0,
        capacityThreshold = 0.0,
        isPropagated = false,
        objectiveLowerContributions = vec(),
        contributionPartitionSets = vec(),
        propagationConsBuffer = vec(),
        partitionCliqueData = vec(),
    }, ObjectivePropagation)
    local objFunc = self.objFunc
    local cost = self.cost
    local objNonzeros = objFunc:getObjectiveNonzeros()
    local partitionStarts = objFunc:getCliquePartitionStarts()

    local numPartitions = objFunc:getNumCliquePartitions()

    if numPartitions ~= 0 then
        self.propagationConsBuffer = vecCopy(objFunc:getObjectiveValuesPacked())
        for i = 0, objFunc:getNumCliquePartitions() - 1 do
            self.partitionCliqueData[i] = { multiplier = 0.0, rhs = 0, changed = false }
        end
        self.partitionCliqueData.n = objFunc:getNumCliquePartitions()
    end

    self.isPropagated = false
    self.capacityThreshold = kHighsInf
    self.objectiveLower = CD(0.0)
    self.numInfObjLower = 0
    local contributions = self.objectiveLowerContributions
    for j = 0, partitionStarts[numPartitions] - 1 do
        contributions[j] = { contribution = 0.0, col = 0, partition = 0, links = H.RbTreeLinks.new() }
    end
    contributions.n = partitionStarts[numPartitions]
    for i = 0, numPartitions - 1 do self.contributionPartitionSets[i] = { first = -1, second = -1 } end
    self.contributionPartitionSets.n = numPartitions

    -- for each clique partition first set up all columns as contributing with
    -- their largest possible value and then remove the largest contribution of
    -- each clique partition. For these columns we do not need to check for finite
    -- bounds as they must be binary. We do not assume, however, that they must be
    -- unfixed but could be fixed to 0 or 1. We maintain a heap that fulfills the
    -- invariant that the largest column may be not fixed to its value with the
    -- larger contribution.
    for i = 0, numPartitions - 1 do
        local contributionTree = ObjectiveContributionTree.new(self, i)
        self.partitionCliqueData[i].rhs = 1
        for j = partitionStarts[i], partitionStarts[i + 1] - 1 do
            local col = objNonzeros[j]
            contributions[j].col = col
            contributions[j].partition = i
            if cost[col] > 0.0 then
                self.objectiveLower:add(cost[col])
                contributions[j].contribution = cost[col]
                self.partitionCliqueData[i].rhs = self.partitionCliqueData[i].rhs - 1
                if domain.col_lower_[col] == 0.0 then contributionTree:link(j) end
            else
                contributions[j].contribution = -cost[col]
                if domain.col_upper_[col] == 1.0 then contributionTree:link(j) end
            end
        end

        local worstPos = contributionTree:first()
        if worstPos ~= -1 then self.objectiveLower:sub(contributions[worstPos].contribution) end
    end

    -- add contribution of remaining objective nonzeros
    local numObjNz = objNonzeros.n
    for i = partitionStarts[numPartitions], numObjNz - 1 do
        local col = objNonzeros[i]
        if cost[col] > 0.0 then
            if domain.col_lower_[col] == -kHighsInf then
                self.numInfObjLower = self.numInfObjLower + 1
            else
                self.objectiveLower:add(CD(domain.col_lower_[col]) * cost[col])
            end
        else
            if domain.col_upper_[col] == kHighsInf then
                self.numInfObjLower = self.numInfObjLower + 1
            else
                self.objectiveLower:add(CD(domain.col_upper_[col]) * cost[col])
            end
        end
    end

    self:recomputeCapacityThreshold()
    self:debugCheckObjectiveLower()
    return self
end

-- the (implicit) copy constructor
function ObjectivePropagation:copy()
    local c = setmetatable({}, ObjectivePropagation)
    c.domain = self.domain
    c.objFunc = self.objFunc
    c.cost = self.cost
    c.objectiveLower = CD(self.objectiveLower)
    c.numInfObjLower = self.numInfObjLower
    c.capacityThreshold = self.capacityThreshold
    c.isPropagated = self.isPropagated
    local contributions = { n = self.objectiveLowerContributions.n }
    for j = 0, contributions.n - 1 do
        local o = self.objectiveLowerContributions[j]
        local links = H.RbTreeLinks.new()
        links.child[0], links.child[1] = o.links.child[0], o.links.child[1]
        links.parent, links.color = o.links.parent, o.links.color
        contributions[j] = { contribution = o.contribution, col = o.col, partition = o.partition, links = links }
    end
    c.objectiveLowerContributions = contributions
    c.contributionPartitionSets = vecCopyPairs(self.contributionPartitionSets)
    c.propagationConsBuffer = vecCopy(self.propagationConsBuffer)
    local pcd = { n = self.partitionCliqueData.n }
    for i = 0, pcd.n - 1 do
        local o = self.partitionCliqueData[i]
        pcd[i] = { multiplier = o.multiplier, rhs = o.rhs, changed = o.changed }
    end
    c.partitionCliqueData = pcd
    return c
end

function ObjectivePropagation:isActive() return self.domain ~= nil end

-- construct the proof constraint at the time when the domain change stack
-- had the given size: returns vals, inds, len, rhs
function ObjectivePropagation:getPropagationConstraint(domchgStackSize, domchgCol)
    if domchgCol == nil then domchgCol = -1 end
    local objFunc = self.objFunc
    local domain = self.domain
    local cost = self.cost
    local numPartitions = objFunc:getNumCliquePartitions()
    local inds = objFunc:getObjectiveNonzeros()
    local len = objFunc:getObjectiveNonzeros().n
    if numPartitions == 0 then
        return objFunc:getObjectiveValuesPacked(), inds, len, domain.mipsolver.mipdata_.upper_limit
    end
    local partitionStarts = objFunc:getCliquePartitionStarts()

    local tmpRhs = CD(domain.mipsolver.mipdata_.upper_limit)
    for i = 0, numPartitions - 1 do
        local start = partitionStarts[i]
        local end_ = partitionStarts[i + 1]
        local largest = 0.0
        for j = start, end_ - 1 do
            local c = inds[j]
            -- skip the column we might want to explain a bound change for and take
            -- the second largest column instead.
            if c ~= domchgCol then
                if cost[c] > 0 then
                    local lb = domain:getColLowerPos(c, domchgStackSize)
                    if lb < 1 then largest = stdmax(largest, cost[c]) end
                else
                    local ub = domain:getColUpperPos(c, domchgStackSize)
                    if ub > 0 then largest = stdmax(largest, -cost[c]) end
                end
            end
        end

        tmpRhs:add(CD(largest) * self.partitionCliqueData[i].rhs)
        if self.partitionCliqueData[i].multiplier ~= largest then
            self.partitionCliqueData[i].multiplier = largest
            local packedObjVals = objFunc:getObjectiveValuesPacked()
            for j = start, end_ - 1 do
                -- std::copysign(largest, packedObjVals[j]), largest >= 0
                local signed = packedObjVals[j] < 0 and -largest or largest
                self.propagationConsBuffer[j] = packedObjVals[j] - signed
            end
        end
    end

    return self.propagationConsBuffer, inds, len, tmpRhs:double()
end

function ObjectivePropagation:recomputeCapacityThreshold()
    local objFunc = self.objFunc
    local domain = self.domain
    local cost = self.cost
    local contributions = self.objectiveLowerContributions
    local partitionStarts = objFunc:getCliquePartitionStarts()
    local numPartitions = objFunc:getNumCliquePartitions()

    self.capacityThreshold = -domain:feastol()
    for i = 0, numPartitions - 1 do
        local contributionTree = ObjectiveContributionTree.new(self, i)
        local worstPos = contributionTree:first()
        if worstPos ~= -1 and not domain:isFixed(contributions[worstPos].col) then
            local contribution = contributions[worstPos].contribution
            local bestPos = contributionTree:last()
            if bestPos ~= worstPos then contribution = contribution - contributions[bestPos].contribution end

            self.capacityThreshold = stdmax(self.capacityThreshold, contribution * (1.0 - domain:feastol()))
        end
    end

    local objNonzeros = objFunc:getObjectiveNonzeros()
    local numObjNzs = objNonzeros.n
    for i = partitionStarts[numPartitions], numObjNzs - 1 do
        local col = objNonzeros[i]

        self.capacityThreshold = stdmax(self.capacityThreshold,
            math_abs(cost[col]) * boundRange(domain.col_upper_[col], domain.col_lower_[col], domain:feastol(),
                domain:variableType(col)))
    end
end

-- the part of updateActivityLbChange / UbChange for a binary column of a
-- clique partition whose bound is relaxed (the C++ has it twice)
local function partitionColumnRelaxed(self, partitionPos)
    local domain = self.domain
    local contributions = self.objectiveLowerContributions
    local partition = contributions[partitionPos].partition
    local contributionTree = ObjectiveContributionTree.new(self, partition)
    local currFirst = contributionTree:first()

    contributionTree:link(partitionPos)

    local oldContribution = 0.0
    if currFirst ~= -1 then oldContribution = contributions[currFirst].contribution end

    if partitionPos == contributionTree:first() and contributions[partitionPos].contribution ~= oldContribution then
        self.objectiveLower:add(oldContribution)
        self.objectiveLower:sub(contributions[partitionPos].contribution)

        -- update the capacity threshold with the difference of the new highest
        -- contribution position to the lowest contribution as the column with
        -- the lowest contribution can be fixed to its bound that yields the
        -- highest objective value.
        local bestPos = contributionTree:last()
        local delta = contributions[partitionPos].contribution
        if bestPos ~= partitionPos then delta = delta - contributions[bestPos].contribution end
        self.capacityThreshold = stdmax(delta * (1.0 - domain:feastol()), self.capacityThreshold)
    else
        -- the new linked column could be the one with the new lowest
        -- contribution so update the capacity threshold to ensure propagation
        -- runs when it can be fixed to the bound that yields the highest
        -- objective value
        self.capacityThreshold = stdmax(
            (oldContribution - contributions[partitionPos].contribution) * (1.0 - domain:feastol()),
            self.capacityThreshold)
    end

    self:debugCheckObjectiveLower()
end

-- and the part for a binary column of a clique partition whose bound is
-- tightened: returns true if the domain became infeasible by the objective
local function partitionColumnTightened(self, partitionPos)
    local domain = self.domain
    local contributions = self.objectiveLowerContributions
    local partition = contributions[partitionPos].partition
    local contributionTree = ObjectiveContributionTree.new(self, partition)
    local wasFirst = contributionTree:first() == partitionPos
    if wasFirst then self.objectiveLower:add(contributions[partitionPos].contribution) end

    contributionTree:unlink(partitionPos)

    if wasFirst then
        local newWorst = contributionTree:first()
        if newWorst ~= -1 then self.objectiveLower:sub(contributions[newWorst].contribution) end
    end

    self:debugCheckObjectiveLower()

    if self.numInfObjLower == 0 and self.objectiveLower:gt(domain.mipsolver.mipdata_.upper_limit) then
        domain.infeasible_ = true
        domain.infeasible_pos = domain.domchgstack_.n
        domain.infeasible_reason = Reason.objective()
        return true
    end
    return false
end

function ObjectivePropagation:updateActivityLbChange(col, oldbound, newbound)
    local domain = self.domain
    local cost = self.cost
    if cost[col] <= 0.0 then
        if cost[col] ~= 0.0 and newbound < oldbound then
            self.capacityThreshold = stdmax(self.capacityThreshold,
                -cost[col] * boundRange(domain.col_upper_[col], newbound, domain:feastol(), domain:variableType(col)))
            self.isPropagated = false
        end
        self:debugCheckObjectiveLower()
        return
    end

    self.isPropagated = false

    local partitionPos = self.objFunc:getColCliquePartition(col)
    if partitionPos == -1 then
        -- (objectiveLower:sub/add(CD(bound) * cost[col]) on pairs: the product
        -- is pairTimesNum, the update pairSub/pairAdd, as in tuning 2)
        local objectiveLower = self.objectiveLower
        if oldbound == -kHighsInf then
            self.numInfObjLower = self.numInfObjLower - 1
        else
            local phi, plo = pairTimesNum(oldbound, 0.0, cost[col])
            objectiveLower.hi, objectiveLower.lo = pairSub(objectiveLower.hi, objectiveLower.lo, phi, plo)
        end

        if newbound == -kHighsInf then
            self.numInfObjLower = self.numInfObjLower + 1
        else
            local phi, plo = pairTimesNum(newbound, 0.0, cost[col])
            objectiveLower.hi, objectiveLower.lo = pairAdd(objectiveLower.hi, objectiveLower.lo, phi, plo)
        end

        self:debugCheckObjectiveLower()

        if newbound < oldbound then
            self.capacityThreshold = stdmax(self.capacityThreshold,
                cost[col] * boundRange(domain.col_upper_[col], domain.col_lower_[col], domain:feastol(),
                    domain:variableType(col)))
        elseif self.numInfObjLower == 0 and self.objectiveLower:gt(domain.mipsolver.mipdata_.upper_limit) then
            domain.infeasible_ = true
            domain.infeasible_pos = domain.domchgstack_.n
            domain.infeasible_reason = Reason.objective()
            self:updateActivityLbChange(col, newbound, oldbound)
        end
    else
        if newbound == 0.0 then
            -- binary lower bound of variable in clique partition is relaxed to 0
            partitionColumnRelaxed(self, partitionPos)
        else
            -- binary lower bound of variable in clique partition is tightened to 1
            if partitionColumnTightened(self, partitionPos) then self:updateActivityLbChange(col, newbound, oldbound) end
        end
    end
end

function ObjectivePropagation:updateActivityUbChange(col, oldbound, newbound)
    local domain = self.domain
    local cost = self.cost
    if cost[col] >= 0.0 then
        if cost[col] ~= 0.0 and newbound > oldbound then
            self.capacityThreshold = stdmax(self.capacityThreshold,
                cost[col] * boundRange(newbound, domain.col_lower_[col], domain:feastol(), domain:variableType(col)))
            self.isPropagated = false
        end
        self:debugCheckObjectiveLower()
        return
    end

    self.isPropagated = false

    local partitionPos = self.objFunc:getColCliquePartition(col)
    if partitionPos == -1 then
        -- (on pairs, as in updateActivityLbChange)
        local objectiveLower = self.objectiveLower
        if oldbound == kHighsInf then
            self.numInfObjLower = self.numInfObjLower - 1
        else
            local phi, plo = pairTimesNum(oldbound, 0.0, cost[col])
            objectiveLower.hi, objectiveLower.lo = pairSub(objectiveLower.hi, objectiveLower.lo, phi, plo)
        end

        if newbound == kHighsInf then
            self.numInfObjLower = self.numInfObjLower + 1
        else
            local phi, plo = pairTimesNum(newbound, 0.0, cost[col])
            objectiveLower.hi, objectiveLower.lo = pairAdd(objectiveLower.hi, objectiveLower.lo, phi, plo)
        end

        self:debugCheckObjectiveLower()

        if newbound > oldbound then
            self.capacityThreshold = stdmax(self.capacityThreshold,
                -cost[col] * boundRange(domain.col_upper_[col], domain.col_lower_[col], domain:feastol(),
                    domain:variableType(col)))
        elseif self.numInfObjLower == 0 and self.objectiveLower:gt(domain.mipsolver.mipdata_.upper_limit) then
            domain.infeasible_ = true
            domain.infeasible_pos = domain.domchgstack_.n
            domain.infeasible_reason = Reason.objective()
            self:updateActivityUbChange(col, newbound, oldbound)
        end
    else
        if newbound == 1.0 then
            -- binary upper bound of variable in clique partition is relaxed to 1
            partitionColumnRelaxed(self, partitionPos)
        else
            -- binary upper bound of variable in clique partition is tightened to 0
            if partitionColumnTightened(self, partitionPos) then self:updateActivityUbChange(col, newbound, oldbound) end
        end
    end
end

function ObjectivePropagation:shouldBePropagated()
    if self.isPropagated then return false end
    if self.numInfObjLower > 1 then return false end
    if self.domain.infeasible_ then return false end
    local upperLimit = self.domain.mipsolver.mipdata_.upper_limit
    if upperLimit == kHighsInf then return false end
    if (upperLimit - self.objectiveLower):gt(self.capacityThreshold) then return false end

    return true
end

-- debugCheckObjectiveLower() only asserts, under #ifndef NDEBUG: dropped
function ObjectivePropagation:debugCheckObjectiveLower() end

function ObjectivePropagation:propagate()
    if not self:shouldBePropagated() then return end
    local domain = self.domain
    local objFunc = self.objFunc
    local cost = self.cost
    local contributions = self.objectiveLowerContributions

    self:debugCheckObjectiveLower()

    local upperLimit = domain.mipsolver.mipdata_.upper_limit
    if self.numInfObjLower == 0 and self.objectiveLower:gt(upperLimit) then
        domain.infeasible_ = true
        domain.infeasible_pos = domain.domchgstack_.n
        domain.infeasible_reason = Reason.objective()
        return
    end

    local objNonzeros = objFunc:getObjectiveNonzeros()

    local capacity = upperLimit - self.objectiveLower
    if self.numInfObjLower == 1 then
        -- Scan non-binary columns for infinite bound contribution until the one
        -- column that contributes with an infinite bound is found which is the only
        -- column that can be propagated
        local numCol = objNonzeros.n
        for i = objFunc:getNumBinariesInObjective(), numCol - 1 do
            local col = objNonzeros[i]
            if not ((cost[col] > 0 and domain.col_lower_[col] ~= -kHighsInf) or
                    (cost[col] < 0 and domain.col_upper_[col] ~= kHighsInf)) then
                domain:checkChangeBound(cost[col] > 0 and kUpper or kLower, col, capacity / cost[col], Reason.objective())
                break
            end
        end
    else
        local numPartitions = objFunc:getNumCliquePartitions()
        while true do
            local numBoundChanges = 0
            for i = 0, numPartitions - 1 do
                if i % 16 == 15 then H.tick() end -- (the port's yield point)
                local contributionTree = ObjectiveContributionTree.new(self, i)
                local worst = contributionTree:first()
                if worst ~= -1 then
                    local contribution = contributions[worst].contribution

                    local secondWorst = contributionTree:successor(worst)
                    if secondWorst ~= -1 then contribution = contribution - contributions[secondWorst].contribution end

                    -- the upper limit already uses a tolerance, so we can do a hard cutoff
                    if capacity:lt(contribution) then
                        local col = contributions[worst].col
                        if cost[col] > 0 then
                            if domain.col_upper_[col] > 0.0 then
                                numBoundChanges = numBoundChanges + 1
                                domain:changeBound(kUpper, col, 0.0, Reason.objective())
                                if domain.infeasible_ then break end
                            end
                        else
                            if domain.col_lower_[col] < 1.0 then
                                numBoundChanges = numBoundChanges + 1
                                domain:changeBound(kLower, col, 1.0, Reason.objective())
                                if domain.infeasible_ then break end
                            end
                        end
                    elseif secondWorst ~= -1 then
                        -- it might be that we can the column with the lowest possible
                        -- contribution to its bound value that yields the highest objective
                        -- contribution.
                        local best = contributionTree:last()
                        while best ~= contributionTree:first() do
                            -- difference to the column with the highest contribution is the
                            -- objective increase when fixing the column to its bound with the
                            -- lowest objective contribution. Due to the clique information that
                            -- means the current column with the highest contribution will
                            -- contribute with its worst bound.
                            if capacity:lt(contributions[contributionTree:first()].contribution -
                                    contributions[best].contribution) then
                                local col = contributions[best].col
                                if cost[col] > 0 then
                                    numBoundChanges = numBoundChanges + 1
                                    domain:changeBound(kLower, col, 1.0, Reason.objective())
                                    if domain.infeasible_ then break end
                                else
                                    numBoundChanges = numBoundChanges + 1
                                    domain:changeBound(kUpper, col, 0.0, Reason.objective())
                                    if domain.infeasible_ then break end
                                end
                            else
                                break
                            end

                            best = contributionTree:last()
                        end

                        if domain.infeasible_ then break end
                    end
                end
            end

            if domain.infeasible_ then break end

            local numObjNzs = objNonzeros.n
            for i = objFunc:getCliquePartitionStarts()[numPartitions], numObjNzs - 1 do
                if i % 32 == 31 then H.tick() end -- (the port's yield point)
                local col = objNonzeros[i]

                if cost[col] > 0 then
                    if domain:checkChangeBound(kUpper, col, (capacity + CD(domain.col_lower_[col]) * cost[col]) / cost[col],
                            Reason.objective()) then
                        numBoundChanges = numBoundChanges + 1
                    end
                else
                    if domain:checkChangeBound(kLower, col, (capacity + CD(domain.col_upper_[col]) * cost[col]) / cost[col],
                            Reason.objective()) then
                        numBoundChanges = numBoundChanges + 1
                    end
                end
                if domain.infeasible_ then break end
            end
            if domain.infeasible_ then break end

            if numBoundChanges == 0 then break end
            capacity = upperLimit - self.objectiveLower
        end
    end

    self:recomputeCapacityThreshold()
    self.isPropagated = true
end

--------------------------------------------------------------------------
-- HighsDomain: construction, copying
--------------------------------------------------------------------------

-- the members that are default-constructed in every constructor
local function emptyDomain()
    return setmetatable({
        changedcolsflags_ = vec(),
        changedcols_ = vec(),
        propRowNumChangedBounds_ = vec(),
        domchgstack_ = vec(),
        domchgreason_ = vec(),
        prevboundval_ = vec(),
        activitymin_ = vec(),
        activitymax_ = vec(),
        activitymininf_ = vec(),
        activitymaxinf_ = vec(),
        capacityThreshold_ = vec(),
        propagateflags_ = vec(),
        propagateinds_ = vec(),
        objProp_ = ObjectivePropagation.new(),
        mipsolver = nil,
        cutpoolpropagation = vec(),
        conflictPoolPropagation = vec(),
        dualFixProbingPropagation = DualFixProbingPropagation.new(),
        infeasible_ = false,
        infeasible_reason = Reason.unspecified(),
        infeasible_pos = 0,
        colLowerPos_ = vec(),
        colUpperPos_ = vec(),
        branchPos_ = vec(),
        redundantRows_ = H.HighsHashTable.new(),
        recordRedundantRows_ = false,
        dualFixProbingActive_ = false,
        col_lower_ = vec(),
        col_upper_ = vec(),
    }, HighsDomain)
end

-- HighsDomain(HighsMipSolver& mipsolver)
function HighsDomain.new(mipsolver)
    local self = emptyDomain()
    self.mipsolver = mipsolver
    self.col_lower_ = vecCopy(mipsolver.model_.col_lower_)
    self.col_upper_ = vecCopy(mipsolver.model_.col_upper_)
    vecAssign(self.colLowerPos_, mipsolver:numCol(), -1)
    vecAssign(self.colUpperPos_, mipsolver:numCol(), -1)
    vecResize(self.changedcolsflags_, mipsolver:numCol(), false)
    self.infeasible_reason = Reason.unspecified()
    self.infeasible_ = false
    self.dualFixProbingPropagation.domain = self
    self.dualFixProbingPropagation.mipsolver = mipsolver
    return self
end

-- HighsDomain(const HighsDomain& other)
function HighsDomain:copy()
    local other = self
    local c = emptyDomain()
    c.changedcolsflags_ = vecCopy(other.changedcolsflags_)
    c.changedcols_ = vecCopy(other.changedcols_)
    c.domchgstack_ = vecCopy(other.domchgstack_)
    c.domchgreason_ = vecCopy(other.domchgreason_)
    c.prevboundval_ = vecCopy(other.prevboundval_)
    c.activitymin_ = vecCopyCD(other.activitymin_)
    c.activitymax_ = vecCopyCD(other.activitymax_)
    c.activitymininf_ = vecCopy(other.activitymininf_)
    c.activitymaxinf_ = vecCopy(other.activitymaxinf_)
    c.capacityThreshold_ = vecCopy(other.capacityThreshold_)
    c.propagateflags_ = vecCopy(other.propagateflags_)
    c.propagateinds_ = vecCopy(other.propagateinds_)
    c.objProp_ = other.objProp_:copy()
    c.mipsolver = other.mipsolver
    for k = 0, other.cutpoolpropagation.n - 1 do vecPush(c.cutpoolpropagation, other.cutpoolpropagation[k]:copy()) end
    for k = 0, other.conflictPoolPropagation.n - 1 do
        vecPush(c.conflictPoolPropagation, other.conflictPoolPropagation[k]:copy())
    end
    c.infeasible_ = other.infeasible_
    c.infeasible_reason = other.infeasible_reason
    c.infeasible_pos = other.infeasible_pos
    c.colLowerPos_ = vecCopy(other.colLowerPos_)
    c.colUpperPos_ = vecCopy(other.colUpperPos_)
    c.branchPos_ = vecCopy(other.branchPos_)
    c.col_lower_ = vecCopy(other.col_lower_)
    c.col_upper_ = vecCopy(other.col_upper_)
    for k = 0, c.cutpoolpropagation.n - 1 do c.cutpoolpropagation[k].domain = c end
    for k = 0, c.conflictPoolPropagation.n - 1 do c.conflictPoolPropagation[k].domain = c end
    if c.objProp_.domain then c.objProp_.domain = c end
    c.dualFixProbingPropagation.domain = c
    c.dualFixProbingPropagation.mipsolver = c.mipsolver
    return c
end

-- std::deque<T>::operator= for the propagation objects: assign the common
-- elements, then copy-construct the rest or destroy the surplus
local function assignPropagations(own, other)
    local common = math_min(own.n, other.n)
    for k = 0, common - 1 do own[k]:assign(other[k]) end
    if own.n >= other.n then
        for k = other.n, own.n - 1 do
            own[k]:destroy()
            own[k] = nil
        end
        own.n = other.n
    else
        for k = own.n, other.n - 1 do vecPush(own, other[k]:copy()) end
    end
end

-- HighsDomain& operator=(const HighsDomain& other)
-- (as in the C++, infeasible_pos is not assigned)
-- (the vectors are assigned into the tables this domain already has, as
-- std::vector::operator= keeps the vector, so that references held to them
-- stay valid)
local function vecSet(to, from)
    local n = from.n
    for i = 0, n - 1 do to[i] = from[i] end
    for i = n, to.n - 1 do to[i] = nil end
    to.n = n
end

local function vecSetCD(to, from)
    local n = from.n
    for i = 0, n - 1 do to[i] = CD(from[i]) end
    for i = n, to.n - 1 do to[i] = nil end
    to.n = n
end

function HighsDomain:assign(other)
    if self == other then return self end
    vecSet(self.changedcolsflags_, other.changedcolsflags_)
    vecSet(self.changedcols_, other.changedcols_)
    vecSet(self.domchgstack_, other.domchgstack_)
    vecSet(self.domchgreason_, other.domchgreason_)
    vecSet(self.prevboundval_, other.prevboundval_)
    vecSetCD(self.activitymin_, other.activitymin_)
    vecSetCD(self.activitymax_, other.activitymax_)
    vecSet(self.activitymininf_, other.activitymininf_)
    vecSet(self.activitymaxinf_, other.activitymaxinf_)
    vecSet(self.capacityThreshold_, other.capacityThreshold_)
    vecSet(self.propagateflags_, other.propagateflags_)
    vecSet(self.propagateinds_, other.propagateinds_)
    self.objProp_ = other.objProp_:copy()
    self.mipsolver = other.mipsolver
    assignPropagations(self.cutpoolpropagation, other.cutpoolpropagation)
    assignPropagations(self.conflictPoolPropagation, other.conflictPoolPropagation)
    self.infeasible_ = other.infeasible_
    self.infeasible_reason = other.infeasible_reason
    vecSet(self.colLowerPos_, other.colLowerPos_)
    vecSet(self.colUpperPos_, other.colUpperPos_)
    vecSet(self.branchPos_, other.branchPos_)
    vecSet(self.col_lower_, other.col_lower_)
    vecSet(self.col_upper_, other.col_upper_)
    for k = 0, self.cutpoolpropagation.n - 1 do self.cutpoolpropagation[k].domain = self end
    for k = 0, self.conflictPoolPropagation.n - 1 do self.conflictPoolPropagation[k].domain = self end
    if self.objProp_.domain then self.objProp_.domain = self end
    self.dualFixProbingPropagation.domain = self
    self.dualFixProbingActive_ = false
    self.dualFixProbingPropagation.mipsolver = self.mipsolver
    self.dualFixProbingPropagation:endProbing()
    return self
end

-- ~HighsDomain(): the propagation objects leave their pools
function HighsDomain:destroy()
    for k = 0, self.cutpoolpropagation.n - 1 do self.cutpoolpropagation[k]:destroy() end
    for k = 0, self.conflictPoolPropagation.n - 1 do self.conflictPoolPropagation[k]:destroy() end
    vecClear(self.cutpoolpropagation)
    vecClear(self.conflictPoolPropagation)
end

function HighsDomain:addCutpool(cutpool)
    local cutpoolindex = self.cutpoolpropagation.n
    vecPush(self.cutpoolpropagation, CutpoolPropagation.new(cutpoolindex, self, cutpool))
end

function HighsDomain:addConflictPool(conflictPool)
    local conflictPoolIndex = self.conflictPoolPropagation.n
    vecPush(self.conflictPoolPropagation, ConflictPoolPropagation.new(conflictPoolIndex, self, conflictPool))
end

--------------------------------------------------------------------------
-- activities and bounds
--------------------------------------------------------------------------

-- void computeMinActivity(HighsInt start, HighsInt end, const HighsInt* ARindex,
--                         const double* ARvalue, HighsInt& ninfmin, HighsCDouble& activitymin) const
-- returns ninfmin, activitymin
function HighsDomain:computeMinActivity(start, end_, ARindex, ARvalue)
    local ahi, alo = 0.0, 0.0 -- activitymin = CD(0.0)
    local ninfmin = 0
    if self.infeasible_ then
        for j = start, end_ - 1 do
            local col = ARindex[j]
            local val = ARvalue[j]

            local lb = self:getColLowerPos(col, self.infeasible_pos - 1)
            local ub = self:getColUpperPos(col, self.infeasible_pos - 1)
            local chi, clo = activityContributionMinPair(val, lb, ub)

            if chi + clo == -kHighsInf then -- contributionmin:eq(-kHighsInf)
                ninfmin = ninfmin + 1
            else
                ahi, alo = pairAdd(ahi, alo, chi, clo) -- activitymin:add(contributionmin)
            end
        end
    else
        local col_lower_, col_upper_ = self.col_lower_, self.col_upper_
        for j = start, end_ - 1 do
            local col = ARindex[j]
            local val = ARvalue[j]

            local chi, clo = activityContributionMinPair(val, col_lower_[col], col_upper_[col])

            if chi + clo == -kHighsInf then
                ninfmin = ninfmin + 1
            else
                ahi, alo = pairAdd(ahi, alo, chi, clo)
            end
        end
    end
    ahi, alo = pairRenormalize(ahi, alo) -- activitymin:renormalize()
    return ninfmin, CD(ahi, alo)
end

-- returns ninfmax, activitymax
function HighsDomain:computeMaxActivity(start, end_, ARindex, ARvalue)
    local ahi, alo = 0.0, 0.0 -- activitymax = CD(0.0)
    local ninfmax = 0
    if self.infeasible_ then
        for j = start, end_ - 1 do
            local col = ARindex[j]
            local val = ARvalue[j]

            local lb = self:getColLowerPos(col, self.infeasible_pos - 1)
            local ub = self:getColUpperPos(col, self.infeasible_pos - 1)
            local chi, clo = activityContributionMaxPair(val, lb, ub)

            if chi + clo == kHighsInf then -- contributionmin:eq(kHighsInf)
                ninfmax = ninfmax + 1
            else
                ahi, alo = pairAdd(ahi, alo, chi, clo) -- activitymax:add(contributionmin)
            end
        end
    else
        local col_lower_, col_upper_ = self.col_lower_, self.col_upper_
        for j = start, end_ - 1 do
            local col = ARindex[j]
            local val = ARvalue[j]

            local chi, clo = activityContributionMaxPair(val, col_lower_[col], col_upper_[col])

            if chi + clo == kHighsInf then
                ninfmax = ninfmax + 1
            else
                ahi, alo = pairAdd(ahi, alo, chi, clo)
            end
        end
    end
    ahi, alo = pairRenormalize(ahi, alo) -- activitymax:renormalize()
    return ninfmax, CD(ahi, alo)
end

-- double adjustedUb(HighsInt col, HighsCDouble boundVal, bool& accept) const: returns bound, accept
-- (adjustedUbPair takes boundVal as bhi, blo)
local function adjustedUbPair(self, col, bhi, blo)
    local bound
    local accept
    local col_lower_, col_upper_ = self.col_lower_, self.col_upper_

    if self.mipsolver:isColIntegral(col) then
        -- HighsCDouble.floor(boundVal + self:feastol()):double(), written out:
        -- pairPlusNum(bhi, blo, feastol), then pairFloor
        local ft = self:feastol()
        local x = bhi + ft
        local z = x - bhi
        local xhi, xlo = x, ((bhi - (x - z)) + (ft - z)) + blo
        local dx = xhi + xlo
        if (dx < 0 and -dx or dx) < 1 then
            if dx == 0 or dx > 0 then bound = 0.0 + 0.0 else bound = -1.0 + 0.0 end
        else
            local floor_x = math_floor(dx)
            local b = -floor_x
            local s = xhi + b
            z = s - xhi
            local f = math_floor(s + (((xhi - (s - z)) + (b - z)) + xlo))
            s = floor_x + f
            z = s - floor_x
            bound = s + ((floor_x - (s - z)) + (f - z))
        end
        -- (ft is self:feastol(), read above: nothing changes it in between)
        accept = bound < col_upper_[col] and col_upper_[col] - bound > 1000.0 * ft * math_abs(bound)
    else
        -- With an infinite bound (or boundVal) C++'s HighsCDouble difference
        -- is a NaN or an infinity and `<= epsilon` is false; that case is
        -- taken first, so that no NaN is compared (the game's Lua compares a
        -- NaN as true).
        -- (H.isfinite(col_lower_[col]) and H.isfinite(boundVal:double()) and
        -- HighsCDouble.abs(boundVal - col_lower_[col]):le(self:epsilon()))
        local near = false
        if H.isfinite(col_lower_[col]) and H.isfinite(bhi + blo) then
            local h, l = pairAbs(pairMinusNum(bhi, blo, col_lower_[col]))
            near = h + l <= self:epsilon()
        end
        if near then
            bound = col_lower_[col]
        else
            bound = bhi + blo
        end
        if col_upper_[col] == kHighsInf then
            accept = true
        elseif bound + 1000.0 * self:feastol() < col_upper_[col] then
            local relativeImprove = col_upper_[col] - bound
            if col_lower_[col] ~= -kHighsInf then
                relativeImprove = relativeImprove / (col_upper_[col] - col_lower_[col])
            else
                relativeImprove = relativeImprove / stdmax(math_abs(col_upper_[col]), math_abs(bound))
            end
            accept = relativeImprove >= 0.3
        else
            accept = false
        end
    end

    return bound, accept
end

function HighsDomain:adjustedUb(col, boundVal) return adjustedUbPair(self, col, boundVal.hi, boundVal.lo) end

-- double adjustedLb(HighsInt col, HighsCDouble boundVal, bool& accept) const: returns bound, accept
local function adjustedLbPair(self, col, bhi, blo)
    local bound
    local accept
    local col_lower_, col_upper_ = self.col_lower_, self.col_upper_

    if self.mipsolver:isColIntegral(col) then
        -- HighsCDouble.ceil(boundVal - self:feastol()):double()
        -- written out: pairMinusNum(bhi, blo, feastol), then pairCeil
        local ft = self:feastol()
        local nft = -ft
        local x = bhi + nft
        local z = x - bhi
        local xhi, xlo = x, ((bhi - (x - z)) + (nft - z)) + blo
        local dx = xhi + xlo
        if (dx < 0 and -dx or dx) < 1 then
            if dx == 0 or dx < 0 then bound = 0.0 + 0.0 else bound = 1.0 + 0.0 end
        else
            local ceil_x = math_ceil(dx)
            local b = -ceil_x
            local s = xhi + b
            z = s - xhi
            local f = math_ceil(s + (((xhi - (s - z)) + (b - z)) + xlo))
            s = ceil_x + f
            z = s - ceil_x
            bound = s + ((ceil_x - (s - z)) + (f - z))
        end
        -- (ft is self:feastol(), read above)
        accept = bound > col_lower_[col] and bound - col_lower_[col] > 1000.0 * ft * math_abs(bound)
    else
        -- (an infinite bound: as in adjustedUb, decided without a NaN)
        -- (H.isfinite(col_upper_[col]) and H.isfinite(boundVal:double()) and
        -- HighsCDouble.abs(col_upper_[col] - boundVal):le(self:epsilon()))
        local near = false
        if H.isfinite(col_upper_[col]) and H.isfinite(bhi + blo) then
            local h, l = pairAbs(pairNumMinus(col_upper_[col], bhi, blo))
            near = h + l <= self:epsilon()
        end
        if near then
            bound = col_upper_[col]
        else
            bound = bhi + blo
        end
        if col_lower_[col] == -kHighsInf then
            accept = true
        elseif bound - 1000.0 * self:feastol() > col_lower_[col] then
            local relativeImprove = bound - col_lower_[col]
            if col_upper_[col] ~= kHighsInf then
                relativeImprove = relativeImprove / (col_upper_[col] - col_lower_[col])
            else
                relativeImprove = relativeImprove / stdmax(math_abs(col_lower_[col]), math_abs(bound))
            end
            accept = relativeImprove >= 0.3
        else
            accept = false
        end
    end

    return bound, accept
end

function HighsDomain:adjustedLb(col, boundVal) return adjustedLbPair(self, col, boundVal.hi, boundVal.lo) end

-- HighsInt propagateRowUpper(const HighsInt* Rindex, const double* Rvalue, HighsInt Rlen,
--                            double Rupper, const HighsCDouble& minactivity, HighsInt ninfmin,
--                            HighsDomainChange* boundchgs) const
-- Rindex, Rvalue from position Roffset; boundchgs written from position boundchgsOffset
---@param Rlen integer
-- For propagateRowUpper/Lower: boundVal = (Rside - resact) / val with resact
-- = (rhi, rlo), and whether (HighsCDouble.abs(boundVal) * kHighsTiny):gt(feastol)
-- is false; returns boundVal's hi, lo and that flag. The bodies of
-- pairNumMinus, pairDivNum, pairAbs and pairTimesNum written out in turn (the
-- split of the constant kHighsTiny is made once, at load). (Its body is
-- written out at its two callers, which make the split of val once for it
-- and their pairTimesNum; it stays here as their reference.)
local function rowBoundVal(Rside, rhi, rlo, val, feastol)
    -- pairNumMinus(Rside, rhi, rlo)
    local nhi, nlo = -rhi, -rlo
    local x = nhi + Rside
    local z = x - nhi
    local bhi, blo = x, ((nhi - (x - z)) + (Rside - z)) + nlo
    -- pairDivNum(bhi, blo, val)
    local dhi, dlo = bhi / val, blo / val
    local th = dhi * val
    local s = factor * dhi
    local a1 = s - (s - dhi)
    local a2 = dhi - a1
    s = factor * val
    local b1 = s - (s - val)
    local b2 = val - b1
    local tl = a2 * b2 - (((th - a1 * b1) - a2 * b1) - a1 * b2)
    local c = dlo * val
    x = c + th
    z = x - c
    tl = tl + ((c - (x - z)) + (th - z))
    th = x
    local b = -bhi
    x = th + b
    z = x - th
    local chi = x
    local clo = ((th - (x - z)) + (b - z)) + tl - blo
    chi = chi / val
    clo = clo / val
    b = -chi
    x = dhi + b
    z = x - dhi
    bhi, blo = x, ((dhi - (x - z)) + (b - z)) + dlo - clo
    -- pairAbs(bhi, blo)
    local ahi, alo = bhi, blo
    if ahi + alo < 0 then ahi, alo = -ahi, -alo end
    -- pairTimesNum(ahi, alo, kHighsTiny)
    local hi = ahi * kHighsTiny
    s = factor * ahi
    a1 = s - (s - ahi)
    a2 = ahi - a1
    local lo = a2 * tinyB2 - (((hi - a1 * tinyB1) - a2 * tinyB1) - a1 * tinyB2)
    c = alo * kHighsTiny
    x = c + hi
    z = x - c
    ahi, alo = x, lo + ((c - (x - z)) + (hi - z))
    return bhi, blo, not (ahi + alo > feastol)
end

---@param Rupper number
---@param minactivity HighsCDouble
---@param ninfmin integer
---@return integer
function HighsDomain:propagateRowUpper(Rindex, Rvalue, Rlen, Rupper, minactivity, ninfmin, boundchgs, Roffset,
                                       boundchgsOffset)
    Roffset = Roffset or 0
    boundchgsOffset = boundchgsOffset or 0
    if ninfmin > 1 then return 0 end
    local col_lower_, col_upper_ = self.col_lower_, self.col_upper_
    local feastol = self:feastol() -- (mipdata_.feastol: read once, nothing below changes it)
    local numchgs = 0
    for i = 0, Rlen - 1 do
        yieldWork = yieldWork + 1
        if yieldWork >= 128 then yieldWork = 0; H.tick() end -- (the port's yield point)
        local col = Rindex[Roffset + i]
        ---@type number
        local val = Rvalue[Roffset + i]
        local rhi, rlo -- minresact
        -- split(val): pairTimesNum below and pairDivNum in the bound make it
        -- of the same number, with the same operations; made once
        local vs = factor * val
        local b1 = vs - (vs - val)
        local b2 = val - b1
        -- chi, clo = activityContributionMinPair(val, col_lower_[col], col_upper_[col]), written out
        local chi, clo
        local bnd, infinite
        if val < 0 then
            bnd = col_upper_[col]
            infinite = bnd == kHighsInf
        else
            bnd = col_lower_[col]
            infinite = bnd == -kHighsInf
        end
        if infinite then
            chi, clo = -kHighsInf, 0.0
        else
            -- pairTimesNum(bnd, 0.0, val)
            local hi = bnd * val
            local s = factor * bnd
            local a1 = s - (s - bnd)
            local a2 = bnd - a1
            local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
            local c = 0.0 * val
            local x = c + hi
            local z = x - c
            chi, clo = x, lo + ((c - (x - z)) + (hi - z))
        end
        local skip = false
        if ninfmin == 1 then
            if chi + clo ~= -kHighsInf then -- actcontribution:ne(-kHighsInf)
                skip = true -- continue
            else
                rhi, rlo = minactivity.hi, minactivity.lo
            end
        else
            -- pairMinus(minactivity.hi, minactivity.lo, chi, clo), written out
            local mhi = minactivity.hi
            local b = -chi
            local x = mhi + b
            local z = x - mhi
            rhi, rlo = x, ((mhi - (x - z)) + (b - z)) + minactivity.lo - clo
        end

        if not skip then
            -- boundVal = (Rupper - minresact) / val, and
            -- not (HighsCDouble.abs(boundVal) * kHighsTiny):gt(self:feastol()):
            -- rowBoundVal(Rupper, rhi, rlo, val, feastol) written out, with the
            -- split of val made above
            local bhi, blo, small
            do
                local Rside = Rupper
                local nhi, nlo = -rhi, -rlo
                local x = nhi + Rside
                local z = x - nhi
                bhi, blo = x, ((nhi - (x - z)) + (Rside - z)) + nlo
                local dhi, dlo = bhi / val, blo / val
                local th = dhi * val
                local s = factor * dhi
                local a1 = s - (s - dhi)
                local a2 = dhi - a1
                local tl = a2 * b2 - (((th - a1 * b1) - a2 * b1) - a1 * b2)
                local c = dlo * val
                x = c + th
                z = x - c
                tl = tl + ((c - (x - z)) + (th - z))
                th = x
                local b = -bhi
                x = th + b
                z = x - th
                local chi2 = x
                local clo2 = ((th - (x - z)) + (b - z)) + tl - blo
                chi2 = chi2 / val
                clo2 = clo2 / val
                b = -chi2
                x = dhi + b
                z = x - dhi
                bhi, blo = x, ((dhi - (x - z)) + (b - z)) + dlo - clo2
                local ahi, alo = bhi, blo
                if ahi + alo < 0 then ahi, alo = -ahi, -alo end
                local hi = ahi * kHighsTiny
                s = factor * ahi
                a1 = s - (s - ahi)
                a2 = ahi - a1
                local lo = a2 * tinyB2 - (((hi - a1 * tinyB1) - a2 * tinyB1) - a1 * tinyB2)
                c = alo * kHighsTiny
                x = c + hi
                z = x - c
                ahi, alo = x, lo + ((c - (x - z)) + (hi - z))
                small = not (ahi + alo > feastol)
            end
            if small then
                if val > 0 then
                    local bound, accept = adjustedUbPair(self, col, bhi, blo)
                    if accept then
                        boundchgs[boundchgsOffset + numchgs] = newDomchg(bound, col, kUpper)
                        numchgs = numchgs + 1
                    end
                else
                    local bound, accept = adjustedLbPair(self, col, bhi, blo)
                    if accept then
                        boundchgs[boundchgsOffset + numchgs] = newDomchg(bound, col, kLower)
                        numchgs = numchgs + 1
                    end
                end
            end
        end
    end

    return numchgs
end

---@param Rlen integer
---@param Rlower number
---@param maxactivity HighsCDouble
---@param ninfmax integer
---@return integer
function HighsDomain:propagateRowLower(Rindex, Rvalue, Rlen, Rlower, maxactivity, ninfmax, boundchgs, Roffset,
                                       boundchgsOffset)
    Roffset = Roffset or 0
    boundchgsOffset = boundchgsOffset or 0
    if ninfmax > 1 then return 0 end
    local col_lower_, col_upper_ = self.col_lower_, self.col_upper_
    local feastol = self:feastol() -- (mipdata_.feastol: read once, nothing below changes it)
    local numchgs = 0
    for i = 0, Rlen - 1 do
        yieldWork = yieldWork + 1
        if yieldWork >= 128 then yieldWork = 0; H.tick() end -- (the port's yield point)
        local col = Rindex[Roffset + i]
        ---@type number
        local val = Rvalue[Roffset + i]
        local rhi, rlo -- maxresact
        -- split(val), made once (as in propagateRowUpper)
        local vs = factor * val
        local b1 = vs - (vs - val)
        local b2 = val - b1
        -- chi, clo = activityContributionMaxPair(val, col_lower_[col], col_upper_[col]), written out
        local chi, clo
        local bnd, infinite
        if val < 0 then
            bnd = col_lower_[col]
            infinite = bnd == -kHighsInf
        else
            bnd = col_upper_[col]
            infinite = bnd == kHighsInf
        end
        if infinite then
            chi, clo = kHighsInf, 0.0
        else
            -- pairTimesNum(bnd, 0.0, val)
            local hi = bnd * val
            local s = factor * bnd
            local a1 = s - (s - bnd)
            local a2 = bnd - a1
            local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
            local c = 0.0 * val
            local x = c + hi
            local z = x - c
            chi, clo = x, lo + ((c - (x - z)) + (hi - z))
        end
        local skip = false
        if ninfmax == 1 then
            if chi + clo ~= kHighsInf then -- actcontribution:ne(kHighsInf)
                skip = true -- continue
            else
                rhi, rlo = maxactivity.hi, maxactivity.lo
            end
        else
            -- pairMinus(maxactivity.hi, maxactivity.lo, chi, clo), written out
            local mhi = maxactivity.hi
            local b = -chi
            local x = mhi + b
            local z = x - mhi
            rhi, rlo = x, ((mhi - (x - z)) + (b - z)) + maxactivity.lo - clo
        end

        if not skip then
            -- boundVal = (Rlower - maxresact) / val, and
            -- not (HighsCDouble.abs(boundVal) * kHighsTiny):gt(self:feastol()):
            -- rowBoundVal(Rlower, rhi, rlo, val, feastol) written out, with the
            -- split of val made above
            local bhi, blo, small
            do
                local Rside = Rlower
                local nhi, nlo = -rhi, -rlo
                local x = nhi + Rside
                local z = x - nhi
                bhi, blo = x, ((nhi - (x - z)) + (Rside - z)) + nlo
                local dhi, dlo = bhi / val, blo / val
                local th = dhi * val
                local s = factor * dhi
                local a1 = s - (s - dhi)
                local a2 = dhi - a1
                local tl = a2 * b2 - (((th - a1 * b1) - a2 * b1) - a1 * b2)
                local c = dlo * val
                x = c + th
                z = x - c
                tl = tl + ((c - (x - z)) + (th - z))
                th = x
                local b = -bhi
                x = th + b
                z = x - th
                local chi2 = x
                local clo2 = ((th - (x - z)) + (b - z)) + tl - blo
                chi2 = chi2 / val
                clo2 = clo2 / val
                b = -chi2
                x = dhi + b
                z = x - dhi
                bhi, blo = x, ((dhi - (x - z)) + (b - z)) + dlo - clo2
                local ahi, alo = bhi, blo
                if ahi + alo < 0 then ahi, alo = -ahi, -alo end
                local hi = ahi * kHighsTiny
                s = factor * ahi
                a1 = s - (s - ahi)
                a2 = ahi - a1
                local lo = a2 * tinyB2 - (((hi - a1 * tinyB1) - a2 * tinyB1) - a1 * tinyB2)
                c = alo * kHighsTiny
                x = c + hi
                z = x - c
                ahi, alo = x, lo + ((c - (x - z)) + (hi - z))
                small = not (ahi + alo > feastol)
            end
            if small then
                if val < 0 then
                    local bound, accept = adjustedUbPair(self, col, bhi, blo)
                    if accept then
                        boundchgs[boundchgsOffset + numchgs] = newDomchg(bound, col, kUpper)
                        numchgs = numchgs + 1
                    end
                else
                    local bound, accept = adjustedLbPair(self, col, bhi, blo)
                    if accept then
                        boundchgs[boundchgsOffset + numchgs] = newDomchg(bound, col, kLower)
                        numchgs = numchgs + 1
                    end
                end
            end
        end
    end

    return numchgs
end

-- void updateThresholdLbChange(HighsInt col, double newbound, double val, double& threshold) const:
-- returns the new threshold
-- (self:feastol() is read once, as nothing changes it between its two
-- calls; self:variableType(col) is mipsolver:variableType(col); stdmax is
-- written out as tools/build.lua inlines it)
function HighsDomain:updateThresholdLbChange(col, newbound, val, threshold)
    local col_upper_ = self.col_upper_
    if newbound ~= col_upper_[col] then
        local feastol = self:feastol()
        local thresholdNew = math_abs(val) *
            boundRange(col_upper_[col], newbound, feastol, self.mipsolver:variableType(col))

        -- the new threshold is now the maximum of the new threshold and the current
        -- one
        -- threshold = stdmax(stdmax(threshold, thresholdNew), feastol)
        local t = threshold
        if not (t ~= t or (t == 0 and t == 1) or thresholdNew ~= thresholdNew or
                (thresholdNew == 0 and thresholdNew == 1)) and t < thresholdNew then
            t = thresholdNew
        end
        if not (t ~= t or (t == 0 and t == 1) or feastol ~= feastol or (feastol == 0 and feastol == 1)) and
            t < feastol then
            t = feastol
        end
        threshold = t
    end
    return threshold
end

function HighsDomain:updateThresholdUbChange(col, newbound, val, threshold)
    local col_lower_ = self.col_lower_
    if newbound ~= col_lower_[col] then
        local feastol = self:feastol()
        local thresholdNew = math_abs(val) *
            boundRange(newbound, col_lower_[col], feastol, self.mipsolver:variableType(col))

        -- the new threshold is now the maximum of the new threshold and the current
        -- one
        -- threshold = stdmax(stdmax(threshold, thresholdNew), feastol)
        local t = threshold
        if not (t ~= t or (t == 0 and t == 1) or thresholdNew ~= thresholdNew or
                (thresholdNew == 0 and thresholdNew == 1)) and t < thresholdNew then
            t = thresholdNew
        end
        if not (t ~= t or (t == 0 and t == 1) or feastol ~= feastol or (feastol == 0 and feastol == 1)) and
            t < feastol then
            t = feastol
        end
        threshold = t
    end
    return threshold
end

function HighsDomain:updateActivityLbChange(col, oldbound, newbound)
    local mip = self.mipsolver.model_
    local a_start, a_index, a_value = mip.a_matrix_.start_, mip.a_matrix_.index_, mip.a_matrix_.value_
    local start = a_start[col]
    local end_ = a_start[col + 1]
    ---@type HighsCDouble[], HighsCDouble[]
    local activitymin_, activitymax_ = self.activitymin_, self.activitymax_
    local activitymininf_, activitymaxinf_ = self.activitymininf_, self.activitymaxinf_
    local capacityThreshold_ = self.capacityThreshold_
    local dualFixProbingPropagation = self.dualFixProbingPropagation
    -- (members nothing in the loop below assigns, read once)
    local recordRedundantRows_, propagateflags_ = self.recordRedundantRows_, self.propagateflags_

    if self.objProp_:isActive() then
        self.objProp_:updateActivityLbChange(col, oldbound, newbound)
        if self.infeasible_ then return end
    end

    local trackRedundancy = newbound > oldbound and self:getDualFixProbingActive()
    -- (the loop's own reads, written out below: self:feastol() is
    -- mipdata_.feastol, which nothing in the loop changes, read once;
    -- self:variableType(col) is mipsolver:variableType(col))
    local mipsolver = self.mipsolver
    local feastol = self:feastol()
    local col_upper_ = self.col_upper_

    for i = start, end_ - 1 do
        yieldWork = yieldWork + 1
        if yieldWork >= 128 then yieldWork = 0; H.tick() end -- (the port's yield point)
        local row = a_index[i]
        local val = a_value[i]
        -- computeDeltaPair(val, oldbound, newbound, -kHighsInf, numinfs) written
        -- out: both branches below compute the same delta, only the count
        -- they change differs (dinf is what computeDelta adds to it)
        local dhi, dlo, dinf
        if oldbound == -kHighsInf then
            dinf = -1
            dhi, dlo = pairTimesNum(newbound, 0.0, val) -- CD(newbound) * val
        elseif newbound == -kHighsInf then
            dinf = 1
            dhi, dlo = pairTimesNum(-oldbound, 0.0, val) -- CD(-oldbound) * val
        else
            dinf = 0
            -- (CD(newbound) - CD(oldbound)) * val, as in computeDeltaPair
            local b = -oldbound
            local x = newbound + b
            local z = x - newbound
            local ahi, alo = x, ((newbound - (x - z)) + (b - z)) + 0.0 - 0.0
            local hi = ahi * val
            local s = factor * ahi
            local a1 = s - (s - ahi)
            local a2 = ahi - a1
            s = factor * val
            local b1 = s - (s - val)
            local b2 = val - b1
            local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
            local c = alo * val
            x = c + hi
            z = x - c
            dhi, dlo = x, lo + ((c - (x - z)) + (hi - z))
        end
        if val > 0 then
            -- deltamin = (dhi, dlo)
            activitymininf_[row] = activitymininf_[row] + dinf
            local act = activitymin_[row]
            -- activitymin_[row]:add(deltamin): pairAdd written out
            local ahi = act.hi
            local x = dhi + ahi
            local z = x - dhi
            act.hi, act.lo = x, (act.lo + ((dhi - (x - z)) + (ahi - z))) + dlo

            if recordRedundantRows_ and not dualFixProbingPropagation:isZeroCostFixingActive() and
                mip.row_lower_[row] ~= -kHighsInf and mip.row_upper_[row] == kHighsInf then
                self:updateRedundantRows(row)
            end

            if trackRedundancy then dualFixProbingPropagation:updateLhsRedundant(row) end

            if dhi + dlo <= 0 then -- deltamin:le(0)
                -- capacityThreshold_[row] = self:updateThresholdLbChange(col, newbound, val,
                -- capacityThreshold_[row]), written out (stdmax as tools/build.lua inlines it)
                if newbound ~= col_upper_[col] then
                    local thresholdNew = math_abs(val) *
                        boundRange(col_upper_[col], newbound, feastol, mipsolver:variableType(col))
                    local t = capacityThreshold_[row]
                    if not (t ~= t or (t == 0 and t == 1) or thresholdNew ~= thresholdNew or
                            (thresholdNew == 0 and thresholdNew == 1)) and t < thresholdNew then
                        t = thresholdNew
                    end
                    if not (t ~= t or (t == 0 and t == 1) or feastol ~= feastol or (feastol == 0 and feastol == 1)) and
                        t < feastol then
                        t = feastol
                    end
                    capacityThreshold_[row] = t
                end
            else
                -- self:isRowUpperInfeasible(row), written out
                local rowUpper = mipsolver:rowUpper(row)
                local infeasible = false
                if not (rowUpper == kHighsInf or activitymininf_[row] ~= 0) then
                    -- pairMinusNum(act.hi, act.lo, rowUpper) > feastol
                    local ahi = act.hi
                    local b = -rowUpper
                    x = ahi + b
                    z = x - ahi
                    infeasible = x + (((ahi - (x - z)) + (b - z)) + act.lo) > feastol
                end
                if infeasible then
                    self.mipsolver.mipdata_.debugSolution:nodePruned(self)
                    self.infeasible_ = true
                    self.infeasible_pos = self.domchgstack_.n
                    self.infeasible_reason = Reason.modelRowUpper(row)
                    end_ = i + 1
                    break
                end

                if activitymininf_[row] <= 1 and not propagateflags_[row] and mip.row_upper_[row] ~= kHighsInf then
                    self:markPropagate(row)
                end
            end
        else
            -- deltamax = (dhi, dlo)
            activitymaxinf_[row] = activitymaxinf_[row] + dinf
            local act = activitymax_[row]
            -- activitymax_[row]:add(deltamax): pairAdd written out
            local ahi = act.hi
            local x = dhi + ahi
            local z = x - dhi
            act.hi, act.lo = x, (act.lo + ((dhi - (x - z)) + (ahi - z))) + dlo

            if recordRedundantRows_ and not dualFixProbingPropagation:isZeroCostFixingActive() and
                mip.row_lower_[row] == -kHighsInf and mip.row_upper_[row] ~= kHighsInf then
                self:updateRedundantRows(row)
            end

            if trackRedundancy then dualFixProbingPropagation:updateRhsRedundant(row) end

            if dhi + dlo >= 0 then -- deltamax:ge(0)
                -- self:updateThresholdLbChange(...), written out as above
                if newbound ~= col_upper_[col] then
                    local thresholdNew = math_abs(val) *
                        boundRange(col_upper_[col], newbound, feastol, mipsolver:variableType(col))
                    local t = capacityThreshold_[row]
                    if not (t ~= t or (t == 0 and t == 1) or thresholdNew ~= thresholdNew or
                            (thresholdNew == 0 and thresholdNew == 1)) and t < thresholdNew then
                        t = thresholdNew
                    end
                    if not (t ~= t or (t == 0 and t == 1) or feastol ~= feastol or (feastol == 0 and feastol == 1)) and
                        t < feastol then
                        t = feastol
                    end
                    capacityThreshold_[row] = t
                end
            else
                -- self:isRowLowerInfeasible(row), written out
                local rowLower = mipsolver:rowLower(row)
                local infeasible = false
                if not (rowLower == -kHighsInf or activitymaxinf_[row] ~= 0) then
                    -- pairNumMinus(rowLower, act.hi, act.lo) > feastol
                    local nhi = -act.hi
                    x = nhi + rowLower
                    z = x - nhi
                    infeasible = x + (((nhi - (x - z)) + (rowLower - z)) + -act.lo) > feastol
                end
                if infeasible then
                    self.mipsolver.mipdata_.debugSolution:nodePruned(self)
                    self.infeasible_ = true
                    self.infeasible_pos = self.domchgstack_.n
                    self.infeasible_reason = Reason.modelRowLower(row)
                    end_ = i + 1
                    break
                end

                if activitymaxinf_[row] <= 1 and not propagateflags_[row] and mip.row_lower_[row] ~= -kHighsInf then
                    self:markPropagate(row)
                end
            end
        end
    end

    if not self.infeasible_ then
        -- Explanation: If cutpoolpropagation[i] returns infeasible,
        -- we still need to update the domain threshold values using
        -- cutpoolpropagation[j], j > i, and reverse the activity
        -- changes made by cutpoolpropagation[j] j < i.
        local infeascutpool = -1
        local ncutpoolprop = self.cutpoolpropagation.n
        for i = 0, ncutpoolprop - 1 do
            if not self.infeasible_ then
                self.cutpoolpropagation[i]:updateActivityLbChange(col, oldbound, newbound, true, true, self.infeasible_)
                if self.infeasible_ then infeascutpool = i end
            else
                self.cutpoolpropagation[i]:updateActivityLbChange(col, oldbound, newbound, true, false, self.infeasible_)
            end
        end
        for i = 0, infeascutpool - 1 do
            self.cutpoolpropagation[i]:updateActivityLbChange(col, oldbound, newbound, false, true, self.infeasible_)
        end
    end

    if self.infeasible_ then
        oldbound, newbound = newbound, oldbound
        for i = start, end_ - 1 do
            local row = a_index[i]
            local dhi, dlo -- delta
            if a_value[i] > 0 then
                dhi, dlo, activitymininf_[row] = computeDeltaPair(a_value[i], oldbound, newbound, -kHighsInf, activitymininf_[row])
                local act = activitymin_[row]
                act.hi, act.lo = pairAdd(act.hi, act.lo, dhi, dlo) -- activitymin_[row]:add(delta)
            else
                dhi, dlo, activitymaxinf_[row] = computeDeltaPair(a_value[i], oldbound, newbound, -kHighsInf, activitymaxinf_[row])
                local act = activitymax_[row]
                act.hi, act.lo = pairAdd(act.hi, act.lo, dhi, dlo) -- activitymax_[row]:add(delta)
            end
        end

        if self.objProp_:isActive() then self.objProp_:updateActivityLbChange(col, oldbound, newbound) end

        return
    else
        for k = 0, self.conflictPoolPropagation.n - 1 do
            self.conflictPoolPropagation[k]:updateActivityLbChange(col, oldbound, newbound)
        end
    end
end

function HighsDomain:updateActivityUbChange(col, oldbound, newbound)
    local mip = self.mipsolver.model_
    local a_start, a_index, a_value = mip.a_matrix_.start_, mip.a_matrix_.index_, mip.a_matrix_.value_
    local start = a_start[col]
    local end_ = a_start[col + 1]
    ---@type HighsCDouble[], HighsCDouble[]
    local activitymin_, activitymax_ = self.activitymin_, self.activitymax_
    local activitymininf_, activitymaxinf_ = self.activitymininf_, self.activitymaxinf_
    local capacityThreshold_ = self.capacityThreshold_
    local dualFixProbingPropagation = self.dualFixProbingPropagation
    -- (members nothing in the loop below assigns, read once)
    local recordRedundantRows_, propagateflags_ = self.recordRedundantRows_, self.propagateflags_

    if self.objProp_:isActive() then
        self.objProp_:updateActivityUbChange(col, oldbound, newbound)
        if self.infeasible_ then return end
    end

    local trackRedundancy = newbound < oldbound and self:getDualFixProbingActive()
    -- (as in updateActivityLbChange: feastol read once, variableType through
    -- mipsolver)
    local mipsolver = self.mipsolver
    local feastol = self:feastol()
    local col_lower_ = self.col_lower_

    for i = start, end_ - 1 do
        yieldWork = yieldWork + 1
        if yieldWork >= 128 then yieldWork = 0; H.tick() end -- (the port's yield point)
        local row = a_index[i]
        local val = a_value[i]
        -- computeDeltaPair(val, oldbound, newbound, kHighsInf, numinfs) written
        -- out, once for both branches (dinf is what it adds to the count)
        local dhi, dlo, dinf
        if oldbound == kHighsInf then
            dinf = -1
            dhi, dlo = pairTimesNum(newbound, 0.0, val) -- CD(newbound) * val
        elseif newbound == kHighsInf then
            dinf = 1
            dhi, dlo = pairTimesNum(-oldbound, 0.0, val) -- CD(-oldbound) * val
        else
            dinf = 0
            -- (CD(newbound) - CD(oldbound)) * val, as in computeDeltaPair
            local b = -oldbound
            local x = newbound + b
            local z = x - newbound
            local ahi, alo = x, ((newbound - (x - z)) + (b - z)) + 0.0 - 0.0
            local hi = ahi * val
            local s = factor * ahi
            local a1 = s - (s - ahi)
            local a2 = ahi - a1
            s = factor * val
            local b1 = s - (s - val)
            local b2 = val - b1
            local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
            local c = alo * val
            x = c + hi
            z = x - c
            dhi, dlo = x, lo + ((c - (x - z)) + (hi - z))
        end
        if val > 0 then
            -- deltamax = (dhi, dlo)
            activitymaxinf_[row] = activitymaxinf_[row] + dinf
            local act = activitymax_[row]
            -- activitymax_[row]:add(deltamax): pairAdd written out
            local ahi = act.hi
            local x = dhi + ahi
            local z = x - dhi
            act.hi, act.lo = x, (act.lo + ((dhi - (x - z)) + (ahi - z))) + dlo

            if recordRedundantRows_ and not dualFixProbingPropagation:isZeroCostFixingActive() and
                mip.row_lower_[row] == -kHighsInf and mip.row_upper_[row] ~= kHighsInf then
                self:updateRedundantRows(row)
            end

            if trackRedundancy then dualFixProbingPropagation:updateRhsRedundant(row) end

            if dhi + dlo >= 0 then -- deltamax:ge(0)
                -- capacityThreshold_[row] = self:updateThresholdUbChange(col, newbound, val,
                -- capacityThreshold_[row]), written out (stdmax as tools/build.lua inlines it)
                if newbound ~= col_lower_[col] then
                    local thresholdNew = math_abs(val) *
                        boundRange(newbound, col_lower_[col], feastol, mipsolver:variableType(col))
                    local t = capacityThreshold_[row]
                    if not (t ~= t or (t == 0 and t == 1) or thresholdNew ~= thresholdNew or
                            (thresholdNew == 0 and thresholdNew == 1)) and t < thresholdNew then
                        t = thresholdNew
                    end
                    if not (t ~= t or (t == 0 and t == 1) or feastol ~= feastol or (feastol == 0 and feastol == 1)) and
                        t < feastol then
                        t = feastol
                    end
                    capacityThreshold_[row] = t
                end
            else
                -- self:isRowLowerInfeasible(row), written out
                local rowLower = mipsolver:rowLower(row)
                local infeasible = false
                if not (rowLower == -kHighsInf or activitymaxinf_[row] ~= 0) then
                    -- pairNumMinus(rowLower, act.hi, act.lo) > feastol
                    local nhi = -act.hi
                    x = nhi + rowLower
                    z = x - nhi
                    infeasible = x + (((nhi - (x - z)) + (rowLower - z)) + -act.lo) > feastol
                end
                if infeasible then
                    self.mipsolver.mipdata_.debugSolution:nodePruned(self)
                    self.infeasible_ = true
                    self.infeasible_pos = self.domchgstack_.n
                    self.infeasible_reason = Reason.modelRowLower(row)
                    end_ = i + 1
                    break
                end

                if activitymaxinf_[row] <= 1 and not propagateflags_[row] and mip.row_lower_[row] ~= -kHighsInf then
                    self:markPropagate(row)
                end
            end
        else
            -- deltamin = (dhi, dlo)
            activitymininf_[row] = activitymininf_[row] + dinf
            local act = activitymin_[row]
            -- activitymin_[row]:add(deltamin): pairAdd written out
            local ahi = act.hi
            local x = dhi + ahi
            local z = x - dhi
            act.hi, act.lo = x, (act.lo + ((dhi - (x - z)) + (ahi - z))) + dlo

            if recordRedundantRows_ and not dualFixProbingPropagation:isZeroCostFixingActive() and
                mip.row_lower_[row] ~= -kHighsInf and mip.row_upper_[row] == kHighsInf then
                self:updateRedundantRows(row)
            end

            if trackRedundancy then dualFixProbingPropagation:updateLhsRedundant(row) end

            if dhi + dlo <= 0 then -- deltamin:le(0)
                -- self:updateThresholdUbChange(...), written out as above
                if newbound ~= col_lower_[col] then
                    local thresholdNew = math_abs(val) *
                        boundRange(newbound, col_lower_[col], feastol, mipsolver:variableType(col))
                    local t = capacityThreshold_[row]
                    if not (t ~= t or (t == 0 and t == 1) or thresholdNew ~= thresholdNew or
                            (thresholdNew == 0 and thresholdNew == 1)) and t < thresholdNew then
                        t = thresholdNew
                    end
                    if not (t ~= t or (t == 0 and t == 1) or feastol ~= feastol or (feastol == 0 and feastol == 1)) and
                        t < feastol then
                        t = feastol
                    end
                    capacityThreshold_[row] = t
                end
            else
                -- self:isRowUpperInfeasible(row), written out
                local rowUpper = mipsolver:rowUpper(row)
                local infeasible = false
                if not (rowUpper == kHighsInf or activitymininf_[row] ~= 0) then
                    -- pairMinusNum(act.hi, act.lo, rowUpper) > feastol
                    local ahi2 = act.hi
                    local b = -rowUpper
                    x = ahi2 + b
                    z = x - ahi2
                    infeasible = x + (((ahi2 - (x - z)) + (b - z)) + act.lo) > feastol
                end
                if infeasible then
                    self.mipsolver.mipdata_.debugSolution:nodePruned(self)
                    self.infeasible_ = true
                    self.infeasible_pos = self.domchgstack_.n
                    self.infeasible_reason = Reason.modelRowUpper(row)
                    end_ = i + 1
                    break
                end

                if activitymininf_[row] <= 1 and not propagateflags_[row] and mip.row_upper_[row] ~= kHighsInf then
                    self:markPropagate(row)
                end
            end
        end
    end

    if not self.infeasible_ then
        -- Explanation: If cutpoolpropagation[i] returns infeasible,
        -- we still need to update the domain threshold values using
        -- cutpoolpropagation[j], j > i, and reverse the activity
        -- changes made by cutpoolpropagation[j] j < i.
        local infeascutpool = -1
        local ncutpoolprop = self.cutpoolpropagation.n
        for i = 0, ncutpoolprop - 1 do
            if not self.infeasible_ then
                self.cutpoolpropagation[i]:updateActivityUbChange(col, oldbound, newbound, true, true, self.infeasible_)
                if self.infeasible_ then infeascutpool = i end
            else
                self.cutpoolpropagation[i]:updateActivityUbChange(col, oldbound, newbound, true, false, self.infeasible_)
            end
        end
        for i = 0, infeascutpool - 1 do
            self.cutpoolpropagation[i]:updateActivityUbChange(col, oldbound, newbound, false, true, self.infeasible_)
        end
    end

    if self.infeasible_ then
        oldbound, newbound = newbound, oldbound
        for i = start, end_ - 1 do
            local row = a_index[i]
            local dhi, dlo -- delta
            if a_value[i] > 0 then
                dhi, dlo, activitymaxinf_[row] = computeDeltaPair(a_value[i], oldbound, newbound, kHighsInf, activitymaxinf_[row])
                local act = activitymax_[row]
                act.hi, act.lo = pairAdd(act.hi, act.lo, dhi, dlo) -- activitymax_[row]:add(delta)
            else
                dhi, dlo, activitymininf_[row] = computeDeltaPair(a_value[i], oldbound, newbound, kHighsInf, activitymininf_[row])
                local act = activitymin_[row]
                act.hi, act.lo = pairAdd(act.hi, act.lo, dhi, dlo) -- activitymin_[row]:add(delta)
            end
        end

        if self.objProp_:isActive() then self.objProp_:updateActivityUbChange(col, oldbound, newbound) end

        return
    else
        for k = 0, self.conflictPoolPropagation.n - 1 do
            self.conflictPoolPropagation[k]:updateActivityUbChange(col, oldbound, newbound)
        end
    end
end

function HighsDomain:recomputeCapacityThreshold(row)
    local mipdata_ = self.mipsolver.mipdata_
    local start = mipdata_.ARstart_[row]
    local end_ = mipdata_.ARstart_[row + 1]
    local col_lower_, col_upper_ = self.col_lower_, self.col_upper_
    local capacityThreshold_ = self.capacityThreshold_

    -- (self:feastol() is mipdata_.feastol, which nothing below changes: called once)
    local feastol = self:feastol()
    local ARindex_, ARvalue_ = mipdata_.ARindex_, mipdata_.ARvalue_
    local mipsolver = self.mipsolver -- (self:variableType(col) is mipsolver:variableType(col))
    -- capacityThreshold_[row] is held in t while the loop runs (nothing else
    -- reads or writes it meanwhile)
    local t = -feastol
    for i = start, end_ - 1 do
        yieldWork = yieldWork + 1
        if yieldWork >= 128 then yieldWork = 0; H.tick() end -- (the port's yield point)
        local col = ARindex_[i]

        if col_upper_[col] ~= col_lower_[col] then
            local threshold = math_abs(ARvalue_[i]) *
                boundRange(col_upper_[col], col_lower_[col], feastol, mipsolver:variableType(col))

            -- t = stdmax(stdmax(t, threshold), feastol), written out as tools/build.lua inlines stdmax
            if not (t ~= t or (t == 0 and t == 1) or threshold ~= threshold or (threshold == 0 and threshold == 1)) and
                t < threshold then
                t = threshold
            end
            if not (t ~= t or (t == 0 and t == 1) or feastol ~= feastol or (feastol == 0 and feastol == 1)) and
                t < feastol then
                t = feastol
            end
        end
    end
    capacityThreshold_[row] = t
end

function HighsDomain:updateRedundantRows(row)
    if not self:isRedundantRow(row) then
        -- row that was found to be redundant should not be non-redundant
        return
    end
    -- row is redundant
    self.redundantRows_:insert(row)
end

function HighsDomain:getRedundantRowValue(row)
    local mipsolver = self.mipsolver
    if mipsolver:rowLower(row) ~= -kHighsInf then
        return (self.activitymin_[row] - mipsolver:rowLower(row)):double()
    else
        return (self.activitymax_[row] - mipsolver:rowUpper(row)):double()
    end
end

function HighsDomain:isRedundantRow(row) return self:isRowLowerRedundant(row) and self:isRowUpperRedundant(row) end

function HighsDomain:markPropagateCut(reason)
    local t = reason.type
    if t == kUnknown or t == kCliqueTable or t == kBranching or t == kModelRowLower or t == kModelRowUpper or
        t == kConflictingBounds or t == kObjective then
        return
    end
    if t < self.cutpoolpropagation.n then
        self.cutpoolpropagation[t]:markPropagateCut(reason.index)
    else
        self.conflictPoolPropagation[t - self.cutpoolpropagation.n]:markPropagateConflict(reason.index)
    end
end

function HighsDomain:markPropagate(row)
    if not self.propagateflags_[row] then
        local mipsolver = self.mipsolver
        -- not redundant and (activitymaxinf_ == 1 or (activitymax_ - rowLower):le(capacityThreshold_)),
        -- the difference on pairs
        -- (isRowLowerRedundant and isRowUpperRedundant written out; each side's
        -- mipsolver:rowLower/rowUpper(row) and self:feastol() read once, as
        -- nothing here changes them)
        local feastol = self:feastol()
        local proplower = false
        local rowLower = mipsolver:rowLower(row)
        -- self:isRowLowerRedundant(row)
        local redundant
        if rowLower == -kHighsInf then
            redundant = true
        elseif self.activitymininf_[row] ~= 0 then
            redundant = false
        else
            -- (rowLower - activitymin_[row]):le(feastol)
            local act = self.activitymin_[row]
            local hi, lo = pairNumMinus(rowLower, act.hi, act.lo)
            redundant = hi + lo <= feastol
        end
        if not redundant then
            if self.activitymaxinf_[row] == 1 then
                proplower = true
            else
                local act = self.activitymax_[row]
                local hi, lo = pairMinusNum(act.hi, act.lo, rowLower)
                proplower = hi + lo <= self.capacityThreshold_[row]
            end
        end
        -- not redundant and (activitymininf_ == 1 or (rowUpper - activitymin_):le(capacityThreshold_))
        local propupper = false
        local rowUpper = mipsolver:rowUpper(row)
        -- self:isRowUpperRedundant(row)
        if rowUpper == kHighsInf then
            redundant = true
        elseif self.activitymaxinf_[row] ~= 0 then
            redundant = false
        else
            -- (activitymax_[row] - rowUpper):le(feastol)
            local act = self.activitymax_[row]
            local hi, lo = pairMinusNum(act.hi, act.lo, rowUpper)
            redundant = hi + lo <= feastol
        end
        if not redundant then
            if self.activitymininf_[row] == 1 then
                propupper = true
            else
                local act = self.activitymin_[row]
                local hi, lo = pairNumMinus(rowUpper, act.hi, act.lo)
                propupper = hi + lo <= self.capacityThreshold_[row]
            end
        end

        if proplower or propupper then
            vecPush(self.propagateinds_, row)
            self.propagateflags_[row] = true
        end
    end
end

function HighsDomain:computeRowActivities()
    local mipsolver = self.mipsolver
    local numRow = mipsolver:numRow()
    vecResizeCD(self.activitymin_, numRow)
    vecResize(self.activitymininf_, numRow)
    vecResizeCD(self.activitymax_, numRow)
    vecResize(self.activitymaxinf_, numRow)
    vecResize(self.capacityThreshold_, numRow)
    vecResize(self.propagateflags_, numRow, false)

    local mipdata_ = mipsolver.mipdata_
    for i = 0, numRow - 1 do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        local start = mipdata_.ARstart_[i]
        local end_ = mipdata_.ARstart_[i + 1]

        self.activitymininf_[i], self.activitymin_[i] = self:computeMinActivity(start, end_, mipdata_.ARindex_,
            mipdata_.ARvalue_)
        self.activitymaxinf_[i], self.activitymax_[i] = self:computeMaxActivity(start, end_, mipdata_.ARindex_,
            mipdata_.ARvalue_)

        self:recomputeCapacityThreshold(i)

        if (self.activitymininf_[i] <= 1 and mipsolver:rowUpper(i) ~= kHighsInf) or
            (self.activitymaxinf_[i] <= 1 and mipsolver:rowLower(i) ~= -kHighsInf) then
            self:markPropagate(i)
        end
    end
end

-- doChangeBound on the domain change's three fields (backtrack calls it
-- without making a HighsDomainChange for it; isChangedCol(column) is read
-- as its body, changedcolsflags_[column])
local function doChangeBoundFields(self, boundtype, column, boundval)
    local oldbound

    if boundtype == kLower then
        local col_lower_ = self.col_lower_
        oldbound = col_lower_[column]
        col_lower_[column] = boundval
        if oldbound ~= boundval then
            if not self.infeasible_ then self:updateActivityLbChange(column, oldbound, boundval) end

            local changedcolsflags_ = self.changedcolsflags_
            if not changedcolsflags_[column] then
                changedcolsflags_[column] = true
                local changedcols_ = self.changedcols_
                changedcols_[changedcols_.n] = column -- vecPush(self.changedcols_, column)
                changedcols_.n = changedcols_.n + 1
            end
        end
    else
        local col_upper_ = self.col_upper_
        oldbound = col_upper_[column]
        col_upper_[column] = boundval
        if oldbound ~= boundval then
            if not self.infeasible_ then self:updateActivityUbChange(column, oldbound, boundval) end

            local changedcolsflags_ = self.changedcolsflags_
            if not changedcolsflags_[column] then
                changedcolsflags_[column] = true
                local changedcols_ = self.changedcols_
                changedcols_[changedcols_.n] = column -- vecPush(self.changedcols_, column)
                changedcols_.n = changedcols_.n + 1
            end
        end
    end

    return oldbound
end

function HighsDomain:doChangeBound(boundchg)
    return doChangeBoundFields(self, boundchg.boundtype, boundchg.column, boundchg.boundval)
end

-- changeBound's body, on a domain change that is already its own (the copy
-- C++ takes by value): propagate hands over the ones propagateRowUpper/Lower
-- made, which nothing reads again, without copying them
local changeBoundOwned

-- void changeBound(HighsDomainChange boundchg, Reason reason = Reason::branching()), and
-- void changeBound(HighsBoundType boundtype, HighsInt col, double boundval, Reason reason = Reason::branching())
function HighsDomain:changeBound(a, b, c, d)
    if type(a) == "table" then
        -- the domain change is taken by value
        return changeBoundOwned(self, a:copy(), b or Reason.branching())
    end
    return changeBoundOwned(self, newDomchg(c, b, a), d or Reason.branching())
end

changeBoundOwned = function(self, boundchg, reason)
    local mipsolver = self.mipsolver
    local column = boundchg.column
    local col_lower_, col_upper_ = self.col_lower_, self.col_upper_
    -- mipsolver:isColIntegral(column), asked here and again by isBinary
    -- below: the column's type does not change in between, so asked once
    local integral = mipsolver:isColIntegral(column)

    local prevPos
    if boundchg.boundtype == kLower then
        if integral then boundchg.boundval = math_ceil(boundchg.boundval - self:feastol()) end
        if boundchg.boundval <= col_lower_[column] then
            if reason.type ~= kBranching then return end
            boundchg.boundval = col_lower_[column]
        end
        if boundchg.boundval > col_upper_[column] then
            if boundchg.boundval - col_upper_[column] > self:feastol() then
                mipsolver.mipdata_.debugSolution:nodePruned(self)
                if not self.infeasible_ then
                    self.infeasible_pos = self.domchgstack_.n
                    self.infeasible_ = true
                    self.infeasible_reason = Reason.conflictingBounds(self.domchgstack_.n)
                end
            else
                boundchg.boundval = col_upper_[column]
                if boundchg.boundval == col_lower_[column] then return end
            end
        end

        prevPos = self.colLowerPos_[column]
        self.colLowerPos_[column] = self.domchgstack_.n
    else
        if integral then boundchg.boundval = math_floor(boundchg.boundval + self:feastol()) end
        if boundchg.boundval >= col_upper_[column] then
            if reason.type ~= kBranching then return end
            boundchg.boundval = col_upper_[column]
        end
        if boundchg.boundval < col_lower_[column] then
            if col_lower_[column] - boundchg.boundval > self:feastol() then
                mipsolver.mipdata_.debugSolution:nodePruned(self)
                if not self.infeasible_ then
                    self.infeasible_pos = self.domchgstack_.n
                    self.infeasible_ = true
                    self.infeasible_reason = Reason.conflictingBounds(self.domchgstack_.n)
                end
            else
                boundchg.boundval = col_lower_[column]
                if boundchg.boundval == col_upper_[column] then return end
            end
        end

        prevPos = self.colUpperPos_[column]
        self.colUpperPos_[column] = self.domchgstack_.n
    end

    mipsolver.mipdata_.debugSolution:boundChangeAdded(self, boundchg, reason.type == kBranching)

    local domchgstack_ = self.domchgstack_
    if reason.type == kBranching then vecPush(self.branchPos_, domchgstack_.n) end

    -- self:isBinary(column), written out (with the answer of isColIntegral above)
    local binary = integral and col_lower_[column] == 0.0 and col_upper_[column] == 1.0

    local oldbound = doChangeBoundFields(self, boundchg.boundtype, column, boundchg.boundval)

    -- the three vecPush written out
    local prevboundval_, domchgreason_ = self.prevboundval_, self.domchgreason_
    local n = prevboundval_.n
    prevboundval_[n] = { first = oldbound, second = prevPos }
    prevboundval_.n = n + 1
    n = domchgstack_.n
    domchgstack_[n] = boundchg
    domchgstack_.n = n + 1
    n = domchgreason_.n
    domchgreason_[n] = reason
    domchgreason_.n = n + 1

    -- self:isFixed(column), written out
    if binary and not self.infeasible_ and col_lower_[column] == col_upper_[column] then
        -- the bool col_lower_ > 0.5 is converted to the HighsInt val of the callee
        local val = col_lower_[column] > 0.5 and 1 or 0
        mipsolver.mipdata_.cliquetable:addImplications(self, column, val)
        if not self.infeasible_ then
            mipsolver.mipdata_.implications:applyImplications(self, column, val)
        end
    end
end

-- bool checkChangeBound(HighsBoundType boundtype, HighsInt col, HighsCDouble boundval, Reason reason)
function HighsDomain:checkChangeBound(boundtype, col, boundval, reason)
    if (HighsCDouble.abs(boundval) * kHighsTiny):gt(self:feastol()) then return false end
    local bound, accept
    if boundtype == kLower then
        bound, accept = self:adjustedLb(col, boundval)
    else
        bound, accept = self:adjustedUb(col, boundval)
    end
    if not accept then return false end
    self:changeBound(boundtype, col, bound, reason)
    return true
end

local function skipRedundant(self, domchg)
    if domchg.boundtype == kLower and domchg.boundval <= self.col_lower_[domchg.column] then return true end
    if domchg.boundtype == kUpper and domchg.boundval >= self.col_upper_[domchg.column] then return true end
    return false
end

local function clearDomainChangeStack(self)
    local domchgstack_ = self.domchgstack_
    if domchgstack_.n ~= 0 then
        for k = 0, domchgstack_.n - 1 do
            local domchg = domchgstack_[k]
            if domchg.boundtype == kLower then
                self.colLowerPos_[domchg.column] = -1
            else
                self.colUpperPos_[domchg.column] = -1
            end
        end
    end

    vecClear(self.prevboundval_)
    vecClear(self.domchgstack_)
    vecClear(self.domchgreason_)
    vecClear(self.branchPos_)
end

-- void setDomainChangeStack(const std::vector<HighsDomainChange>& domchgstack), and
-- void setDomainChangeStack(const std::vector<HighsDomainChange>& domchgstack,
--                           const std::vector<HighsInt>& branchingPositions)
function HighsDomain:setDomainChangeStack(domchgstack, branchingPositions)
    self.infeasible_ = false
    local mipdata_ = self.mipsolver.mipdata_
    mipdata_.debugSolution:resetDomain(self)

    if branchingPositions == nil then
        clearDomainChangeStack(self)
        local stacksize = domchgstack.n
        for k = 0, stacksize - 1 do
            if not skipRedundant(self, domchgstack[k]) then
                self:changeBound(domchgstack[k], Reason.unspecified())

                if self.infeasible_ then break end
            end
        end
        return
    end

    local noSymmetry = not mipdata_.detectSymmetries

    clearDomainChangeStack(self)
    local stacksize = domchgstack.n
    local k = 0
    for b = 0, branchingPositions.n - 1 do
        local branchPos = branchingPositions[b]
        while k < branchPos do
            if not skipRedundant(self, domchgstack[k]) then
                self:changeBound(domchgstack[k], Reason.unspecified())
                if not self.infeasible_ then self:propagate() end
                if self.infeasible_ then return end
            end
            k = k + 1
        end

        if k == stacksize then return end

        -- Remove redundant branching changes unless symmetry is active
        local skip = false -- continue of the loop over the branching positions
        if noSymmetry then
            local d = domchgstack[k]
            if d.boundtype == kLower then
                if d.boundval <= self.col_lower_[d.column] then
                    if d.boundval < self.col_lower_[d.column] then
                        skip = true
                    elseif self.colLowerPos_[d.column] ~= -1 then
                        skip = true
                    end
                end
            else
                if d.boundval >= self.col_upper_[d.column] then
                    if d.boundval > self.col_upper_[d.column] then
                        skip = true
                    elseif self.colUpperPos_[d.column] ~= -1 then
                        skip = true
                    end
                end
            end
        end

        if not skip then
            self:changeBound(domchgstack[k], Reason.branching())
            if not self.infeasible_ then self:propagate() end
            if self.infeasible_ then return end
        end
    end

    while k < stacksize do
        if not skipRedundant(self, domchgstack[k]) then
            mipdata_.debugSolution:boundChangeAdded(self, domchgstack[k], true)

            self:changeBound(domchgstack[k], Reason.unspecified())
            if not self.infeasible_ then self:propagate() end
            if self.infeasible_ then break end
        end
        k = k + 1
    end
end

function HighsDomain:backtrackToGlobal()
    local domchgstack_, prevboundval_ = self.domchgstack_, self.prevboundval_
    local k = domchgstack_.n - 1
    local old_infeasible = self.infeasible_
    local old_reason = self.infeasible_reason

    if self.infeasible_ and self.infeasible_pos == domchgstack_.n then
        self.infeasible_ = false
        self.infeasible_reason = Reason.unspecified()
    end

    while k >= 0 do
        local prevbound = prevboundval_[k].first
        local prevpos = prevboundval_[k].second
        local domchg = domchgstack_[k]

        self.mipsolver.mipdata_.debugSolution:boundChangeRemoved(self, domchg)

        if domchg.boundtype == kLower then
            self.colLowerPos_[domchg.column] = prevpos
        else
            self.colUpperPos_[domchg.column] = prevpos
        end

        if prevbound ~= domchg.boundval then
            -- change back to global bound
            -- (self:doChangeBound(HighsDomainChange{prevbound, column, boundtype}) on the fields)
            doChangeBoundFields(self, domchg.boundtype, domchg.column, prevbound)
        end

        if self.infeasible_ and self.infeasible_pos == k then
            self.infeasible_ = false
            self.infeasible_reason = Reason.unspecified()
        end

        k = k - 1
    end

    if old_infeasible then
        self:markPropagateCut(old_reason)
        self.infeasible_reason = Reason.unspecified()
        self.infeasible_ = false
    end

    local domchgreason_ = self.domchgreason_
    local numreason = domchgreason_.n
    for i = k + 1, numreason - 1 do
        -- (markPropagateCut returns at once for the reasons of these types, so
        -- it is called for the others only)
        local reason = domchgreason_[i]
        local t = reason.type
        if not (t == kUnknown or t == kCliqueTable or t == kBranching or t == kModelRowLower or t == kModelRowUpper or
                t == kConflictingBounds or t == kObjective) then
            self:markPropagateCut(reason)
        end
    end

    vecClear(self.domchgstack_)
    vecClear(self.prevboundval_)
    vecClear(self.domchgreason_)
    vecClear(self.branchPos_)
end

function HighsDomain:backtrack()
    local domchgstack_, prevboundval_ = self.domchgstack_, self.prevboundval_
    local k = domchgstack_.n - 1
    local old_infeasible = self.infeasible_
    local old_reason = self.infeasible_reason

    if self.infeasible_ and self.infeasible_pos == domchgstack_.n then
        self.infeasible_ = false
        self.infeasible_reason = Reason.unspecified()
    end
    while k >= 0 do
        local prevbound = prevboundval_[k].first
        local prevpos = prevboundval_[k].second
        local domchg = domchgstack_[k]

        self.mipsolver.mipdata_.debugSolution:boundChangeRemoved(self, domchg)

        if domchg.boundtype == kLower then
            self.colLowerPos_[domchg.column] = prevpos
        else
            self.colUpperPos_[domchg.column] = prevpos
        end

        -- change back to global bound
        -- (self:doChangeBound(HighsDomainChange{prevbound, column, boundtype}) on the fields)
        doChangeBoundFields(self, domchg.boundtype, domchg.column, prevbound)

        if self.infeasible_ and self.infeasible_pos == k then
            self.infeasible_ = false
            self.infeasible_reason = Reason.unspecified()
        end

        if self.domchgreason_[k].type == kBranching then
            vecPop(self.branchPos_)
            break
        end

        k = k - 1
    end

    if old_infeasible then
        self:markPropagateCut(old_reason)
        self.infeasible_reason = Reason.unspecified()
        self.infeasible_ = false
    end

    local domchgreason_ = self.domchgreason_
    local numreason = domchgreason_.n
    for i = k + 1, numreason - 1 do
        -- (markPropagateCut returns at once for the reasons of these types, so
        -- it is called for the others only)
        local reason = domchgreason_[i]
        local t = reason.type
        if not (t == kUnknown or t == kCliqueTable or t == kBranching or t == kModelRowLower or t == kModelRowUpper or
                t == kConflictingBounds or t == kObjective) then
            self:markPropagateCut(reason)
        end
    end

    if k < 0 then
        vecClear(self.domchgstack_)
        vecClear(self.prevboundval_)
        vecClear(self.domchgreason_)
        vecClear(self.branchPos_)
        return newDomchg(0.0, -1, kLower)
    end

    local backtrackboundchg = domchgstack_[k]:copy()
    vecResize(self.domchgstack_, k)
    vecResize(self.domchgreason_, k)
    vecResize(self.prevboundval_, k)

    return backtrackboundchg
end

-- propRowNumChangedBounds_[k] = { first = 0, second = 0 } for k < n: the
-- slot's pair is set to zeros where it exists (the pairs are only ever
-- reached through their slot, so the values seen are the same)
local function resetNumChangedBounds(v, n)
    for k = 0, n - 1 do
        local e = v[k]
        if e then
            e.first, e.second = 0, 0
        else
            v[k] = { first = 0, second = 0 }
        end
    end
end

-- propagate's lambda havePropagationRows (it captures only this)
local function havePropagationRows(self)
    if self.propagateinds_.n ~= 0 then return true end

    if self.objProp_:isActive() and self.objProp_:shouldBePropagated() then return true end

    for k = 0, self.cutpoolpropagation.n - 1 do
        if self.cutpoolpropagation[k].propagatecutinds_.n ~= 0 then return true end
    end

    for k = 0, self.conflictPoolPropagation.n - 1 do
        if self.conflictPoolPropagation[k].propagateConflictInds_.n ~= 0 then return true end
    end

    if not self.infeasible_ and self.dualFixProbingPropagation:isActive() then return true end

    return false
end

function HighsDomain:propagate()
    local propagateinds = vec()
    local mipsolver = self.mipsolver
    local mipdata_ = mipsolver.mipdata_

    if not havePropagationRows(self) then return false end

    -- std::unique_ptr<HighsDomainChange[]> changedbounds(new HighsDomainChange[changedboundsize]):
    -- a table; its entries are written before they are read. The table of
    -- this domain's last call is used again (taken from the domain while
    -- this call runs, so that a call made from inside it gets a new one, and
    -- given back at the end): no slot is read before this call writes it,
    -- and the slots keep nothing a later read could see
    local changedbounds = self.propChangedBounds_ or {}
    self.propChangedBounds_ = nil

    while havePropagationRows(self) do
        H.tick() -- (the port's yield point)
        if self.objProp_:isActive() then self.objProp_:propagate() end

        local numConflictPools = self.conflictPoolPropagation.n
        for conflictPool = 0, numConflictPools - 1 do
            local conflictprop = self.conflictPoolPropagation[conflictPool]
            while conflictprop.propagateConflictInds_.n ~= 0 do
                propagateinds, conflictprop.propagateConflictInds_ = conflictprop.propagateConflictInds_, propagateinds

                for k = 0, propagateinds.n - 1 do
                    if k % 16 == 15 then H.tick() end -- (the port's yield point)
                    conflictprop:propagateConflict(propagateinds[k])
                end

                vecClear(propagateinds)
            end
        end

        if self.propagateinds_.n ~= 0 then
            propagateinds, self.propagateinds_ = self.propagateinds_, propagateinds

            local numproprows = propagateinds.n
            for i = 0, numproprows - 1 do
                local row = propagateinds[i]
                self.propagateflags_[row] = false
            end

            if not self.infeasible_ then
                local propRowNumChangedBounds_ = self.propRowNumChangedBounds_
                resetNumChangedBounds(propRowNumChangedBounds_, numproprows)
                propRowNumChangedBounds_.n = numproprows

                for k = 0, numproprows - 1 do
                    if k % 16 == 15 then H.tick() end -- (the port's yield point)
                    -- propagateIndex(k): the C++ lambda's body, in place
                    local i = propagateinds[k]
                    local start = mipdata_.ARstart_[i]
                    local end_ = mipdata_.ARstart_[i + 1]
                    local Rlen = end_ - start
                    -- Rindex = ARindex_.data() + start, Rvalue = ARvalue_.data() + start
                    local recomputeCapThreshold = false

                    if not self:isRowUpperRedundant(i) then
                        self.activitymin_[i]:renormalize()
                        propRowNumChangedBounds_[k].first = self:propagateRowUpper(mipdata_.ARindex_, mipdata_.ARvalue_,
                            Rlen, mipsolver:rowUpper(i), self.activitymin_[i], self.activitymininf_[i], changedbounds,
                            start, 2 * start)

                        recomputeCapThreshold = true
                    end

                    if not self:isRowLowerRedundant(i) then
                        self.activitymax_[i]:renormalize()
                        propRowNumChangedBounds_[k].second = self:propagateRowLower(mipdata_.ARindex_, mipdata_.ARvalue_,
                            Rlen, mipsolver:rowLower(i), self.activitymax_[i], self.activitymaxinf_[i], changedbounds,
                            start, 2 * start + propRowNumChangedBounds_[k].first)

                        recomputeCapThreshold = true
                    end

                    if recomputeCapThreshold then self:recomputeCapacityThreshold(i) end
                end

                for k = 0, numproprows - 1 do
                    if k % 16 == 15 then H.tick() end -- (the port's yield point)
                    local i = propagateinds[k]

                    if propRowNumChangedBounds_[k].first ~= 0 then
                        local start = 2 * mipdata_.ARstart_[i]
                        local end_ = start + propRowNumChangedBounds_[k].first
                        local j = start
                        -- Reason::modelRowUpper(i), one table for the row's changes (a Reason is
                        -- never changed after it is made, so the stack holds the same values)
                        local reason = Reason.modelRowUpper(i)
                        while j ~= end_ and not self.infeasible_ do
                            if (j - start) % 16 == 15 then H.tick() end -- (the port's yield point)
                            -- self:changeBound(changedbounds[j], ...): the change is not read again here,
                            -- so it is handed over instead of copied
                            changeBoundOwned(self, changedbounds[j], reason)
                            j = j + 1
                        end

                        if self.infeasible_ then break end
                    end
                    if propRowNumChangedBounds_[k].second ~= 0 then
                        local start = 2 * mipdata_.ARstart_[i] + propRowNumChangedBounds_[k].first
                        local end_ = start + propRowNumChangedBounds_[k].second
                        local j = start
                        local reason = Reason.modelRowLower(i) -- (one for the row's changes, as above)
                        while j ~= end_ and not self.infeasible_ do
                            if (j - start) % 16 == 15 then H.tick() end -- (the port's yield point)
                            changeBoundOwned(self, changedbounds[j], reason) -- (as above)
                            j = j + 1
                        end

                        if self.infeasible_ then break end
                    end
                end
            end

            vecClear(propagateinds)
        end

        local numpools = self.cutpoolpropagation.n
        for cutpool = 0, numpools - 1 do
            local cutpoolprop = self.cutpoolpropagation[cutpool]
            if cutpoolprop.propagatecutinds_.n ~= 0 then
                propagateinds, cutpoolprop.propagatecutinds_ = cutpoolprop.propagatecutinds_, propagateinds

                local numproprows = propagateinds.n
                for i = 0, numproprows - 1 do
                    local cut = propagateinds[i]
                    cutpoolprop.propagatecutflags_[cut] = band(cutpoolprop.propagatecutflags_[cut], 2)
                end

                if not self.infeasible_ then
                    local propRowNumChangedBounds_ = self.propRowNumChangedBounds_
                    resetNumChangedBounds(propRowNumChangedBounds_, numproprows)
                    propRowNumChangedBounds_.n = numproprows

                    for k = 0, numproprows - 1 do
                        if k % 16 == 15 then H.tick() end -- (the port's yield point)
                        -- propagateIndex(k): the C++ lambda's body, in place
                        local i = propagateinds[k]
                        -- first check if cut is marked as deleted (the lambda returns if so)
                        if not (band(cutpoolprop.propagatecutflags_[i], 2) ~= 0) then
                            local Rlen, Rindex, Rvalue, Roffset = cutpoolprop.cutpool:getCut(i)
                            cutpoolprop.activitycuts_[i]:renormalize()

                            propRowNumChangedBounds_[k].first = self:propagateRowUpper(Rindex, Rvalue, Rlen,
                                cutpoolprop.cutpool:getRhs()[i], cutpoolprop.activitycuts_[i],
                                cutpoolprop.activitycutsinf_[i], changedbounds, Roffset,
                                cutpoolprop.cutpool:getMatrix():getRowStart(i))

                            cutpoolprop:recomputeCapacityThreshold(i)
                        end
                    end

                    for k = 0, numproprows - 1 do
                        if k % 16 == 15 then H.tick() end -- (the port's yield point)
                        local i = propagateinds[k]
                        if propRowNumChangedBounds_[k].first ~= 0 then
                            cutpoolprop.cutpool:resetAge(i, mipdata_:parallelLockActive())
                            local start = cutpoolprop.cutpool:getMatrix():getRowStart(i)
                            local end_ = start + propRowNumChangedBounds_[k].first
                            local j = start
                            local reason = Reason.cut(cutpool, i) -- (one for the cut's changes, as above)
                            while j ~= end_ and not self.infeasible_ do
                                if (j - start) % 16 == 15 then H.tick() end -- (the port's yield point)
                                changeBoundOwned(self, changedbounds[j], reason) -- (as above)
                                j = j + 1
                            end
                        end

                        if self.infeasible_ then break end
                    end
                end

                vecClear(propagateinds)
            end
        end

        if not self.infeasible_ and self.dualFixProbingPropagation:isActive() then
            self.dualFixProbingPropagation:propagate()
        end
        if not self.infeasible_ and self.dualFixProbingPropagation:isEnabled() and not havePropagationRows(self) then
            self.dualFixProbingPropagation:propagateZeroCosts()
        end
    end

    self.propChangedBounds_ = changedbounds
    return true
end

-- double getColLowerPos(HighsInt col, HighsInt stackpos, HighsInt& pos) const: returns lb, pos
function HighsDomain:getColLowerPos(col, stackpos)
    local prevboundval_ = self.prevboundval_
    local lb = self.col_lower_[col]
    local pos = self.colLowerPos_[col]
    while pos > stackpos or (pos ~= -1 and prevboundval_[pos].first == lb) do
        lb = prevboundval_[pos].first
        pos = prevboundval_[pos].second
    end
    return lb, pos
end

-- double getColUpperPos(HighsInt col, HighsInt stackpos, HighsInt& pos) const: returns ub, pos
function HighsDomain:getColUpperPos(col, stackpos)
    local prevboundval_ = self.prevboundval_
    local ub = self.col_upper_[col]
    local pos = self.colUpperPos_[col]
    while pos > stackpos or (pos ~= -1 and prevboundval_[pos].first == ub) do
        ub = prevboundval_[pos].first
        pos = prevboundval_[pos].second
    end
    return ub, pos
end

-- void conflictAnalysis(HighsConflictPool& conflictPool, HighsDomain& globaldom, HighsPseudocost& pseudocost), and
-- void conflictAnalysis(const HighsInt* proofinds, const double* proofvals, HighsInt prooflen, double proofrhs,
--                       HighsConflictPool& conflictPool, HighsDomain& globaldom, HighsPseudocost& pseudocost)
-- (the second with proofinds, proofvals from position proofOffset)
function HighsDomain:conflictAnalysis(a, b, c, d, e, f, g, proofOffset)
    if d == nil then
        local conflictPool, globaldom, pseudocost = a, b, c
        if globaldom == self then return end
        if globaldom:infeasible() or not self.infeasible_ then return end

        globaldom:propagate()
        if globaldom:infeasible() then return end

        local conflictSet = ConflictSet.new(self, globaldom)

        conflictSet:conflictAnalysis(conflictPool, pseudocost)
        return
    end

    local proofinds, proofvals, prooflen, proofrhs, conflictPool, globaldom, pseudocost = a, b, c, d, e, f, g
    if globaldom == self then return end

    if globaldom:infeasible() then return end

    globaldom:propagate()
    if globaldom:infeasible() then return end

    local conflictSet = ConflictSet.new(self, globaldom)
    conflictSet:conflictAnalysis(proofinds, proofvals, prooflen, proofrhs, conflictPool, pseudocost, proofOffset)
end

function HighsDomain:conflictAnalyzeReconvergence(domchg, proofinds, proofvals, prooflen, proofrhs, conflictPool,
                                                  globaldom, pseudocost, proofOffset)
    proofOffset = proofOffset or 0
    if globaldom == self then return end

    if globaldom:infeasible() then return end

    globaldom:propagate()
    if globaldom:infeasible() then return end

    local conflictSet = ConflictSet.new(self, globaldom)

    local ninfmin, activitymin = globaldom:computeMinActivity(proofOffset, proofOffset + prooflen, proofinds, proofvals)
    if ninfmin ~= 0 then return end

    if not conflictSet:explainBoundChangeLeq(conflictSet.reconvergenceFrontier,
            newLocalDomChg(self.domchgstack_.n, domchg), proofinds, proofvals, prooflen, proofrhs,
            activitymin:double(), proofOffset) then
        return
    end

    if 10 * conflictSet.resolvedDomainChanges.n > 1000 + 3 * self.mipsolver.mipdata_.integral_cols.n then return end

    conflictSet.reconvergenceFrontier:insertRange(conflictSet.resolvedDomainChanges)

    local depth = self.branchPos_.n

    while depth > 0 do
        local branchPos = self.branchPos_[depth - 1]
        if self.domchgstack_[branchPos].boundval ~= self.prevboundval_[branchPos].first then break end

        depth = depth - 1
    end

    conflictSet:resolveDepth(conflictSet.reconvergenceFrontier, depth, 0, pseudocost)
    conflictPool:addReconvergenceCut(self, conflictSet.reconvergenceFrontier, domchg)
end

-- void tightenCoefficients(HighsInt* inds, double* vals, HighsInt len, double& rhs) const:
-- vals is changed in place; returns the new rhs
function HighsDomain:tightenCoefficients(inds, vals, len, rhs)
    local col_lower_, col_upper_ = self.col_lower_, self.col_upper_
    -- the HighsCDouble locals maxactivity, maxabscoef, upper and delta are
    -- held as pairs (tuning 2's pair forms of the same operators; rhs is a
    -- double): maxactivity = CD(0)
    local ahi, alo = 0.0, 0.0

    for i = 0, len - 1 do
        if vals[i] > 0 then
            if col_upper_[inds[i]] == kHighsInf then return rhs end

            -- maxactivity:add(CD(col_upper_[inds[i]]) * vals[i])
            local phi, plo = pairTimesNum(col_upper_[inds[i]], 0.0, vals[i])
            ahi, alo = pairAdd(ahi, alo, phi, plo)
        else
            if col_lower_[inds[i]] == -kHighsInf then return rhs end

            local phi, plo = pairTimesNum(col_lower_[inds[i]], 0.0, vals[i])
            ahi, alo = pairAdd(ahi, alo, phi, plo)
        end
    end

    -- maxabscoef = maxactivity - rhs
    local mhi, mlo = pairMinusNum(ahi, alo, rhs)
    if mhi + mlo > self:feastol() then
        local uhi, ulo = rhs, 0.0 -- upper = CD(rhs)
        local tightened = 0
        for i = 0, len - 1 do
            if not self.mipsolver:isColContinuous(inds[i]) then
                if mhi + mlo < vals[i] then -- maxabscoef:lt(vals[i])
                    -- delta = vals[i] - maxabscoef; upper:sub(delta * col_upper_[inds[i]])
                    local dhi, dlo = pairNumMinus(vals[i], mhi, mlo)
                    dhi, dlo = pairTimesNum(dhi, dlo, col_upper_[inds[i]])
                    uhi, ulo = pairSub(uhi, ulo, dhi, dlo)
                    vals[i] = mhi + mlo
                    tightened = tightened + 1
                elseif -mhi + -mlo > vals[i] then -- (-maxabscoef):gt(vals[i])
                    -- delta = -vals[i] - maxabscoef; upper:add(delta * col_lower_[inds[i]])
                    local dhi, dlo = pairNumMinus(-vals[i], mhi, mlo)
                    dhi, dlo = pairTimesNum(dhi, dlo, col_lower_[inds[i]])
                    uhi, ulo = pairAdd(uhi, ulo, dhi, dlo)
                    vals[i] = -(mhi + mlo)
                    tightened = tightened + 1
                end
            end
        end

        if tightened ~= 0 then rhs = uhi + ulo end
    end
    return rhs
end

function HighsDomain:getMinCutActivity(cutpool, cut)
    for k = 0, self.cutpoolpropagation.n - 1 do
        local cutpoolprop = self.cutpoolpropagation[k]
        if cutpoolprop.cutpool == cutpool then
            if cut < cutpoolprop.propagatecutflags_.n and band(cutpoolprop.propagatecutflags_[cut], 2) == 0 and
                cutpoolprop.activitycutsinf_[cut] == 0 then
                return cutpoolprop.activitycuts_[cut]:double()
            end
            return -kHighsInf
        end
    end

    return -kHighsInf
end

function HighsDomain:isFixing(domchg)
    local otherbound
    if domchg.boundtype == kUpper then
        otherbound = self.col_lower_[domchg.column]
    else
        otherbound = self.col_upper_[domchg.column]
    end
    return math_abs(domchg.boundval - otherbound) <= self:epsilon()
end

function HighsDomain:flip(domchg)
    if domchg.boundtype == kLower then
        local flipped = newDomchg(domchg.boundval - self:feastol(), domchg.column, kUpper)
        if self.mipsolver:isColIntegral(domchg.column) then flipped.boundval = math_floor(flipped.boundval) end
        return flipped
    else
        local flipped = newDomchg(domchg.boundval + self:feastol(), domchg.column, kLower)
        if self.mipsolver:isColIntegral(domchg.column) then flipped.boundval = math_ceil(flipped.boundval) end
        return flipped
    end
end

function HighsDomain:feastol() return self.mipsolver.mipdata_.feastol end

function HighsDomain:epsilon() return self.mipsolver.mipdata_.epsilon end

--------------------------------------------------------------------------
-- the inline members of HighsDomain.h
--------------------------------------------------------------------------
function HighsDomain:getChangedCols() return self.changedcols_ end

-- void clearChangedCols(), and void clearChangedCols(size_t start)
function HighsDomain:clearChangedCols(start)
    if start == nil then
        for k = 0, self.changedcols_.n - 1 do self.changedcolsflags_[self.changedcols_[k]] = false end
        vecClear(self.changedcols_)
        return
    end
    for i = start, self.changedcols_.n - 1 do self.changedcolsflags_[self.changedcols_[i]] = false end

    vecResize(self.changedcols_, start)
end

function HighsDomain:removeContinuousChangedCols()
    local changedcols_ = self.changedcols_
    for k = 0, changedcols_.n - 1 do
        local i = changedcols_[k]
        self.changedcolsflags_[i] = self.mipsolver:isColIntegral(i)
    end

    -- std::remove_if keeps the order of the others
    local m = 0
    for k = 0, changedcols_.n - 1 do
        local i = changedcols_[k]
        if self:isChangedCol(i) then
            changedcols_[m] = i
            m = m + 1
        end
    end
    vecResize(changedcols_, m)
end

function HighsDomain:isChangedCol(col) return self.changedcolsflags_[col] end

function HighsDomain:isActive(domchg)
    if domchg.boundtype == kLower then return domchg.boundval <= self.col_lower_[domchg.column] end
    return domchg.boundval >= self.col_upper_[domchg.column]
end

function HighsDomain:setupObjectivePropagation() self.objProp_ = ObjectivePropagation.new(self) end

function HighsDomain:markInfeasible(reason)
    self.infeasible_ = true
    self.infeasible_pos = self.domchgstack_.n
    self.infeasible_reason = reason or Reason.unspecified()
end

function HighsDomain:infeasible() return self.infeasible_ end

function HighsDomain:fixCol(col, val, reason)
    reason = reason or Reason.unspecified()
    if self.col_lower_[col] < val then
        self:changeBound(newDomchg(val, col, kLower), reason)
        if not self.infeasible_ then self:propagate() end
    end

    if not self.infeasible_ and self.col_upper_[col] > val then self:changeBound(newDomchg(val, col, kUpper), reason) end
end

function HighsDomain:getBranchingPositions() return self.branchPos_ end

function HighsDomain:getPreviousBounds() return self.prevboundval_ end

-- Walk the prevboundval_ chain until we find a position where the bound
-- value is strictly past the target (in the given direction).
-- direction = +1: walk while value >= target (lower bound relaxation)
-- direction = -1: walk while value <= target (upper bound relaxation)
-- Returns false if the chain is exhausted (pos becomes -1), and pos.
function HighsDomain:walkBoundChain(pos, target, direction)
    local prevboundval_ = self.prevboundval_
    while pos ~= -1 and direction * prevboundval_[pos].first >= direction * target do
        pos = prevboundval_[pos].second
    end
    return pos ~= -1, pos
end

function HighsDomain:getDomainChangeStack() return self.domchgstack_ end

function HighsDomain:getDomainChangeReason() return self.domchgreason_ end

function HighsDomain:getObjectiveLowerBound()
    if self.objProp_:isActive() and self.objProp_.numInfObjLower == 0 then return self.objProp_.objectiveLower:double() end

    return -kHighsInf
end

-- void getCutoffConstraint(const double*& vals, const HighsInt*& inds, HighsInt& len, double& rhs):
-- returns vals, inds, len, rhs
function HighsDomain:getCutoffConstraint() return self.objProp_:getPropagationConstraint(self.domchgstack_.n) end

function HighsDomain:getNumDomainChanges() return self.domchgstack_.n end

function HighsDomain:colBoundsAreGlobal(col) return self.colLowerPos_[col] == -1 and self.colUpperPos_[col] == -1 end

function HighsDomain:getBranchDepth() return self.branchPos_.n end

-- std::vector<HighsDomainChange> getReducedDomainChangeStack(std::vector<HighsInt>& branchingPositions) const
function HighsDomain:getReducedDomainChangeStack(branchingPositions)
    local reducedstack = vec()
    local domchgstack_, domchgreason_, prevboundval_ = self.domchgstack_, self.domchgreason_, self.prevboundval_
    if domchgstack_.n == 0 then return reducedstack end
    local function addChangeToReducedStack(i)
        if domchgreason_[i].type == kBranching then
            vecPush(branchingPositions, reducedstack.n)
        else
            local k = i
            while prevboundval_[k].second ~= -1 do
                k = prevboundval_[k].second
                if domchgreason_[k].type == kBranching then
                    vecPush(branchingPositions, reducedstack.n)
                    break
                end
            end
        end

        vecPush(reducedstack, domchgstack_[i]:copy())
    end
    -- Collect tightest bound on each column in stack order
    local stackSize = domchgstack_.n
    local numCols = self.mipsolver:numCol()
    local logNumCols = 0
    local v = numCols - 1
    while v > 0 do
        logNumCols = logNumCols + 1
        v = math_floor(v / 2)
    end
    if math_floor((stackSize - 1) / numCols) <= logNumCols then
        -- Stack smaller than n * (1 + ceil(log2(n)))
        for i = 0, stackSize - 1 do
            -- keep only the tightest bound change for each variable
            local d = domchgstack_[i]
            if not ((d.boundtype == kLower and self.colLowerPos_[d.column] ~= i) or
                    (d.boundtype == kUpper and self.colUpperPos_[d.column] ~= i)) then
                addChangeToReducedStack(i)
            end
        end
    else
        -- Stack is large. Avoid iterating over entire stack to
        -- hedge against worst-case performance
        local positions = vec()
        for col = 0, numCols - 1 do
            if self.colLowerPos_[col] ~= -1 then vecPush(positions, self.colLowerPos_[col]) end
            if self.colUpperPos_[col] ~= -1 then vecPush(positions, self.colUpperPos_[col]) end
        end
        sortRange(positions, 0, positions.n)
        for k = 0, positions.n - 1 do addChangeToReducedStack(positions[k]) end
    end

    return reducedstack
end

function HighsDomain:getMinActivity(row)
    if self.activitymininf_[row] == 0 then return self.activitymin_[row]:double() end
    return -kHighsInf
end

function HighsDomain:getMaxActivity(row)
    if self.activitymaxinf_[row] == 0 then return self.activitymax_[row]:double() end
    return kHighsInf
end

-- the differences between activities and row sides are computed in full
-- precision before comparing with the tolerance, since comparing a
-- HighsCDouble with a double rounds it first; this keeps the redundancy and
-- infeasibility checks consistent at the tolerance boundary
-- (the differences on pairs: rowLower - activity is pairNumMinus, activity -
-- rowUpper is pairMinusNum; the same short-circuit order of the tests)
function HighsDomain:isRowLowerRedundant(row)
    local mipsolver = self.mipsolver
    if mipsolver:rowLower(row) == -kHighsInf then return true end
    if self.activitymininf_[row] ~= 0 then return false end
    -- (mipsolver:rowLower(row) - self.activitymin_[row]):le(self:feastol())
    local act = self.activitymin_[row]
    local hi, lo = pairNumMinus(mipsolver:rowLower(row), act.hi, act.lo)
    return hi + lo <= self:feastol()
end

function HighsDomain:isRowUpperRedundant(row)
    local mipsolver = self.mipsolver
    if mipsolver:rowUpper(row) == kHighsInf then return true end
    if self.activitymaxinf_[row] ~= 0 then return false end
    -- (self.activitymax_[row] - mipsolver:rowUpper(row)):le(self:feastol())
    local act = self.activitymax_[row]
    local hi, lo = pairMinusNum(act.hi, act.lo, mipsolver:rowUpper(row))
    return hi + lo <= self:feastol()
end

function HighsDomain:isRowLowerInfeasible(row)
    local mipsolver = self.mipsolver
    if mipsolver:rowLower(row) == -kHighsInf or self.activitymaxinf_[row] ~= 0 then return false end
    -- (mipsolver:rowLower(row) - self.activitymax_[row]):gt(self:feastol())
    local act = self.activitymax_[row]
    local hi, lo = pairNumMinus(mipsolver:rowLower(row), act.hi, act.lo)
    return hi + lo > self:feastol()
end

function HighsDomain:isRowUpperInfeasible(row)
    local mipsolver = self.mipsolver
    if mipsolver:rowUpper(row) == kHighsInf or self.activitymininf_[row] ~= 0 then return false end
    -- (self.activitymin_[row] - mipsolver:rowUpper(row)):gt(self:feastol())
    local act = self.activitymin_[row]
    local hi, lo = pairMinusNum(act.hi, act.lo, mipsolver:rowUpper(row))
    return hi + lo > self:feastol()
end

function HighsDomain:isBinary(col)
    return self.mipsolver:isColIntegral(col) and self.col_lower_[col] == 0.0 and self.col_upper_[col] == 1.0
end

function HighsDomain:isGlobalBinary(col)
    local model_ = self.mipsolver.model_
    return self.mipsolver:isColIntegral(col) and model_.col_lower_[col] == 0.0 and model_.col_upper_[col] == 1.0
end

function HighsDomain:variableType(col) return self.mipsolver:variableType(col) end

function HighsDomain:isFixed(col) return self.col_lower_[col] == self.col_upper_[col] end

function HighsDomain:isFixedToVal(col, val) return self.col_lower_[col] == val and self.col_upper_[col] == val end

function HighsDomain:numModelNonzeros() return self.mipsolver:numNonzero() end

function HighsDomain:inSubmip() return self.mipsolver.submip end

function HighsDomain:clearRedundantRows() self.redundantRows_:clear() end

function HighsDomain:getRedundantRows() return self.redundantRows_ end

function HighsDomain:setRecordRedundantRows(val) self.recordRedundantRows_ = val end

function HighsDomain:getDualFixProbingPropagation() return self.dualFixProbingPropagation end

function HighsDomain:setDualFixProbingActive(val) self.dualFixProbingActive_ = val end

function HighsDomain:getDualFixProbingActive() return self.dualFixProbingActive_ end

--------------------------------------------------------------------------
-- class HighsDomain::ConflictSet
--------------------------------------------------------------------------

-- ConflictSet(HighsDomain& localdom, const HighsDomain& globaldom)
function ConflictSet.new(localdom_, globaldom_)
    return setmetatable({
        localdom = localdom_,
        globaldom = globaldom_,
        reasonSideFrontier = LocalDomChgSet.new(),
        reconvergenceFrontier = LocalDomChgSet.new(),
        resolveQueue = vec(),
        resolvedDomainChanges = vec(),
        resolveBuffer = vec(),
    }, ConflictSet)
end

-- struct ResolveCandidate { double delta; double baseBound; double prio; HighsInt boundPos; HighsInt valuePos; }
-- (the explain functions build the candidates they keep with these fields
-- directly, from locals)
local function newResolveCandidate()
    return { delta = 0.0, baseBound = 0.0, prio = 0.0, boundPos = -1, valuePos = 0 }
end

-- bool ResolveCandidate::operator<(const ResolveCandidate& other) const
local function resolveCandidateLess(a, b)
    if a.prio > b.prio then return true end
    if b.prio > a.prio then return false end

    return a.boundPos < b.boundPos
end
ConflictSet.resolveCandidateLess = resolveCandidateLess

-- the relaxation of the explanation once it covers the bound (resolveLinearGeq)
function ConflictSet:resolveLinearGeq(Min, Mupper, vals, voff)
    voff = voff or 0
    local localdom = self.localdom
    local resolveBuffer, resolvedDomainChanges = self.resolveBuffer, self.resolvedDomainChanges
    local M = CD(Min)
    vecClear(resolvedDomainChanges)
    local covered = (M - Mupper):double()
    if covered > 0 then
        for r = 0, resolveBuffer.n - 1 do
            local reasonDomchg = resolveBuffer[r]
            local locdomchg = newLocalDomChg(reasonDomchg.boundPos, localdom.domchgstack_[reasonDomchg.boundPos])
            M:add(reasonDomchg.delta)
            vecPush(resolvedDomainChanges, locdomchg)
            covered = (M - Mupper):double()
            if covered <= 0 then break end
        end

        if covered > 0 then return false end

        if covered < -localdom:feastol() then
            -- there is room for relaxing bounds / dropping unneeded bound changes
            -- from the explanation
            for k = resolvedDomainChanges.n - 1, 0, -1 do
                local reasonDomchg = resolveBuffer[k]
                local locdomchg = resolvedDomainChanges[k]
                local i = reasonDomchg.valuePos
                local col = locdomchg.domchg.column
                local stop = false
                if locdomchg.domchg.boundtype == kLower then
                    local lb = locdomchg.domchg.boundval
                    local glb = reasonDomchg.baseBound
                    local relaxLb = (((Mupper - (M - reasonDomchg.delta)) / vals[voff + i]) + glb):double()
                    if not localdom.mipsolver:isColContinuous(col) then relaxLb = math_ceil(relaxLb) end

                    if not (relaxLb - lb >= -localdom:feastol()) then
                        locdomchg.domchg.boundval = relaxLb

                        -- only drop if explanation stays valid without this entry
                        if relaxLb - glb <= localdom:epsilon() and (M - reasonDomchg.delta - Mupper):le(localdom:feastol()) then
                            -- domain change can be fully removed from conflict
                            local last = resolvedDomainChanges.n - 1
                            resolvedDomainChanges[last], resolvedDomainChanges[k] = resolvedDomainChanges[k], resolvedDomainChanges[last]
                            vecResize(resolvedDomainChanges, last)

                            M:sub(reasonDomchg.delta)
                        else
                            local found
                            found, locdomchg.pos = localdom:walkBoundChain(locdomchg.pos, relaxLb, 1)
                            if not found then return false end

                            -- bound can be relaxed
                            M:add(vals[voff + i] * (CD(relaxLb) - lb))
                        end

                        covered = (M - Mupper):double()
                        if covered >= -localdom:feastol() then stop = true end
                    end
                else
                    local ub = locdomchg.domchg.boundval
                    local gub = reasonDomchg.baseBound
                    local relaxUb = (((Mupper - (M - reasonDomchg.delta)) / vals[voff + i]) + gub):double()
                    if not localdom.mipsolver:isColContinuous(col) then relaxUb = math_floor(relaxUb) end

                    if not (relaxUb - ub <= localdom:feastol()) then
                        locdomchg.domchg.boundval = relaxUb

                        -- only drop if explanation stays valid without this entry
                        if relaxUb - gub >= -localdom:epsilon() and (M - reasonDomchg.delta - Mupper):le(localdom:feastol()) then
                            -- domain change can be fully removed from conflict
                            local last = resolvedDomainChanges.n - 1
                            resolvedDomainChanges[last], resolvedDomainChanges[k] = resolvedDomainChanges[k], resolvedDomainChanges[last]
                            vecResize(resolvedDomainChanges, last)

                            M:sub(reasonDomchg.delta)
                        else
                            -- bound can be relaxed
                            local found
                            found, locdomchg.pos = localdom:walkBoundChain(locdomchg.pos, relaxUb, -1)
                            if not found then return false end

                            M:add(vals[voff + i] * (CD(relaxUb) - ub))
                        end

                        covered = (M - Mupper):double()
                        if covered >= -localdom:feastol() then stop = true end
                    end
                end
                if stop then break end
            end
        end
    end

    return true
end

function ConflictSet:resolveLinearLeq(Min, Mlower, vals, voff)
    voff = voff or 0
    local localdom = self.localdom
    local resolveBuffer, resolvedDomainChanges = self.resolveBuffer, self.resolvedDomainChanges
    local M = CD(Min)
    vecClear(resolvedDomainChanges)
    local covered = (M - Mlower):double()
    if covered < 0 then
        for r = 0, resolveBuffer.n - 1 do
            local reasonDomchg = resolveBuffer[r]
            local locdomchg = newLocalDomChg(reasonDomchg.boundPos, localdom.domchgstack_[reasonDomchg.boundPos])
            M:add(reasonDomchg.delta)
            vecPush(resolvedDomainChanges, locdomchg)
            covered = (M - Mlower):double()
            if covered >= 0 then break end
        end

        if covered < 0 then return false end

        if covered > localdom:feastol() then
            -- there is room for relaxing bounds / dropping unneeded bound changes
            -- from the explanation
            for k = resolvedDomainChanges.n - 1, 0, -1 do
                local reasonDomchg = resolveBuffer[k]
                local locdomchg = resolvedDomainChanges[k]
                local i = reasonDomchg.valuePos
                local col = locdomchg.domchg.column
                local stop = false
                if locdomchg.domchg.boundtype == kLower then
                    local lb = locdomchg.domchg.boundval
                    local glb = reasonDomchg.baseBound
                    local relaxLb = (((Mlower - (M - reasonDomchg.delta)) / vals[voff + i]) + glb):double()
                    if not localdom.mipsolver:isColContinuous(col) then relaxLb = math_ceil(relaxLb) end

                    if not (relaxLb - lb >= -localdom:feastol()) then
                        locdomchg.domchg.boundval = relaxLb

                        -- only drop if explanation stays valid without this entry
                        if relaxLb - glb <= localdom:epsilon() and (M - reasonDomchg.delta - Mlower):ge(-localdom:feastol()) then
                            -- domain change can be fully removed from conflict
                            local last = resolvedDomainChanges.n - 1
                            resolvedDomainChanges[last], resolvedDomainChanges[k] = resolvedDomainChanges[k], resolvedDomainChanges[last]
                            vecResize(resolvedDomainChanges, last)

                            M:sub(reasonDomchg.delta)
                        else
                            -- bound can be relaxed
                            local found
                            found, locdomchg.pos = localdom:walkBoundChain(locdomchg.pos, relaxLb, 1)
                            if not found then return false end

                            M:add(vals[voff + i] * (CD(relaxLb) - lb))
                        end

                        covered = (M - Mlower):double()
                        if covered <= localdom:feastol() then stop = true end
                    end
                else
                    local ub = locdomchg.domchg.boundval
                    local gub = reasonDomchg.baseBound
                    local relaxUb = (((Mlower - (M - reasonDomchg.delta)) / vals[voff + i]) + gub):double()
                    if not localdom.mipsolver:isColContinuous(col) then relaxUb = math_floor(relaxUb) end

                    if not (relaxUb - ub <= localdom:feastol()) then
                        locdomchg.domchg.boundval = relaxUb

                        -- only drop if explanation stays valid without this entry
                        if relaxUb - gub >= -localdom:epsilon() and (M - reasonDomchg.delta - Mlower):ge(-localdom:feastol()) then
                            -- domain change can be fully removed from conflict
                            local last = resolvedDomainChanges.n - 1
                            resolvedDomainChanges[last], resolvedDomainChanges[k] = resolvedDomainChanges[k], resolvedDomainChanges[last]
                            vecResize(resolvedDomainChanges, last)

                            M:sub(reasonDomchg.delta)
                        else
                            -- bound can be relaxed
                            local found
                            found, locdomchg.pos = localdom:walkBoundChain(locdomchg.pos, relaxUb, -1)
                            if not found then return false end

                            M:add(vals[voff + i] * (CD(relaxUb) - ub))
                        end

                        covered = (M - Mlower):double()
                        if covered <= localdom:feastol() then stop = true end
                    end
                end
                if stop then break end
            end
        end
    end
    return true
end

-- explainBoundChangeGeq(currentFrontier, domchg, inds, vals, len, rhs, maxAct [, off])
function ConflictSet:explainBoundChangeGeq(currentFrontier, domchg, inds, vals, len, rhs, maxAct, off)
    off = off or 0
    if maxAct == kHighsInf or math_abs(maxAct) > kHighsInvMacheps then return false end
    local localdom, globaldom = self.localdom, self.globaldom

    -- get the coefficient value of the column for which we want to explain
    -- the bound change
    local domchgVal = 0

    local resolveBuffer = self.resolveBuffer
    vecClear(resolveBuffer)
    local nodequeue = localdom.mipsolver.mipdata_.nodequeue
    local M = CD(maxAct)
    for i = 0, len - 1 do
        local col = inds[off + i]
        local val = vals[off + i]

        if col == domchg.domchg.column then
            domchgVal = val
        else
            -- the candidate's fields are held in locals and the
            -- ResolveCandidate is made only when it is kept (every field is
            -- set by then; one that is not kept is never read)
            local cBoundPos, cBaseBound, cDelta, cPrio = -1, 0.0, 0.0, 0.0
            local keep = true

            if val > 0 then
                local ub
                ub, cBoundPos = localdom:getColUpperPos(col, domchg.pos)
                if globaldom.col_upper_[col] <= ub or cBoundPos == -1 then
                    keep = false
                else
                    local it = currentFrontier:find(cBoundPos)
                    if it ~= nil then
                        cBaseBound = it.domchg.boundval
                        if cBaseBound ~= globaldom.col_upper_[col] then
                            M:add(val * (CD(cBaseBound) - globaldom.col_upper_[col]))
                        end
                        if cBaseBound <= ub then keep = false end
                    else
                        cBaseBound = globaldom.col_upper_[col]
                    end

                    if keep then
                        cDelta = val * (ub - cBaseBound)
                        cPrio = computePrio(val, ub, globaldom.col_upper_[col], nodequeue:numNodesDown(col))
                    end
                end
            else
                local lb
                lb, cBoundPos = localdom:getColLowerPos(col, domchg.pos)
                if globaldom.col_lower_[col] >= lb or cBoundPos == -1 then
                    keep = false
                else
                    local it = currentFrontier:find(cBoundPos)

                    if it ~= nil then
                        cBaseBound = it.domchg.boundval
                        if cBaseBound ~= globaldom.col_lower_[col] then
                            M:add(val * (CD(cBaseBound) - globaldom.col_lower_[col]))
                        end
                        if cBaseBound >= lb then keep = false end
                    else
                        cBaseBound = globaldom.col_lower_[col]
                    end

                    if keep then
                        cDelta = val * (lb - cBaseBound)
                        cPrio = computePrio(val, lb, globaldom.col_lower_[col], nodequeue:numNodesUp(col))
                    end
                end
            end

            if keep then
                vecPush(resolveBuffer, { delta = cDelta, baseBound = cBaseBound, prio = cPrio, boundPos = cBoundPos,
                    valuePos = i })
            end
        end
    end

    if domchgVal == 0 then return false end

    sortRange(resolveBuffer, 0, resolveBuffer.n, resolveCandidateLess)

    -- to explain the bound change we start from the bound constraint,
    -- multiply it by the columns coefficient in the constraint. Then the
    -- bound constraint is a0 * x0 >= b0 and the constraint
    -- a0 * x0 + \sum ai * xi >= b. Let the max activity of \sum ai xi be M,
    -- then the constraint yields the bound a0 * x0 >= b - M. If M is
    -- sufficiently small the bound constraint is implied. Therefore we
    -- decrease M by updating it with the stronger local bounds until
    -- M <= b - b0 holds.
    local b0 = domchg.domchg.boundval
    if not localdom.mipsolver:isColContinuous(domchg.domchg.column) then
        -- in case of an integral variable the bound was rounded and can be
        -- relaxed by 1-feastol. We use 1 - 10 * feastol for numerical safety.
        if domchg.domchg.boundtype == kLower then
            b0 = b0 - (1.0 - 10 * localdom:feastol())
        else
            b0 = b0 + (1.0 - 10 * localdom:feastol())
        end
    else
        -- for a continuous variable we relax the bound by epsilon to
        -- accommodate for tiny rounding errors
        if domchg.domchg.boundtype == kLower then
            b0 = b0 - localdom:epsilon()
        else
            b0 = b0 + localdom:epsilon()
        end
    end

    -- now multiply the bound constraint with the coefficient value in the
    -- constraint to obtain b0
    b0 = b0 * domchgVal

    -- compute the lower bound of M that is necessary
    local Mupper = rhs - b0

    -- M is the current residual activity initially
    if domchgVal < 0 then
        M:sub(CD(domchgVal) * globaldom.col_lower_[domchg.domchg.column])
    else
        M:sub(CD(domchgVal) * globaldom.col_upper_[domchg.domchg.column])
    end

    return self:resolveLinearGeq(M, Mupper, vals, off)
end

-- explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len, rhs, minAct [, off])
function ConflictSet:explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len, rhs, minAct, off)
    off = off or 0
    if minAct == -kHighsInf or math_abs(minAct) > kHighsInvMacheps then return false end
    local localdom, globaldom = self.localdom, self.globaldom
    -- get the coefficient value of the column for which we want to explain
    -- the bound change
    local domchgVal = 0

    local resolveBuffer = self.resolveBuffer
    vecClear(resolveBuffer)
    local nodequeue = localdom.mipsolver.mipdata_.nodequeue
    local M = CD(minAct)
    for i = 0, len - 1 do
        local col = inds[off + i]
        local val = vals[off + i]

        if col == domchg.domchg.column then
            domchgVal = val
        else
            -- (the candidate made only when kept, as in explainBoundChangeGeq)
            local cBoundPos, cBaseBound, cDelta, cPrio = -1, 0.0, 0.0, 0.0
            local keep = true

            if val > 0 then
                local lb
                lb, cBoundPos = localdom:getColLowerPos(col, domchg.pos)
                if globaldom.col_lower_[col] >= lb or cBoundPos == -1 then
                    keep = false
                else
                    local it = currentFrontier:find(cBoundPos)

                    if it ~= nil then
                        cBaseBound = it.domchg.boundval
                        if cBaseBound ~= globaldom.col_lower_[col] then
                            M:add(val * (CD(cBaseBound) - globaldom.col_lower_[col]))
                        end
                        if cBaseBound >= lb then keep = false end
                    else
                        cBaseBound = globaldom.col_lower_[col]
                    end

                    if keep then
                        cDelta = val * (lb - cBaseBound)
                        cPrio = computePrio(val, lb, globaldom.col_lower_[col], nodequeue:numNodesUp(col))
                    end
                end
            else
                local ub
                ub, cBoundPos = localdom:getColUpperPos(col, domchg.pos)
                if globaldom.col_upper_[col] <= ub or cBoundPos == -1 then
                    keep = false
                else
                    local it = currentFrontier:find(cBoundPos)
                    if it ~= nil then
                        cBaseBound = it.domchg.boundval
                        if cBaseBound ~= globaldom.col_upper_[col] then
                            M:add(val * (CD(cBaseBound) - globaldom.col_upper_[col]))
                        end
                        if cBaseBound <= ub then keep = false end
                    else
                        cBaseBound = globaldom.col_upper_[col]
                    end

                    if keep then
                        cDelta = val * (ub - cBaseBound)
                        cPrio = computePrio(val, ub, globaldom.col_upper_[col], nodequeue:numNodesDown(col))
                    end
                end
            end

            if keep then
                vecPush(resolveBuffer, { delta = cDelta, baseBound = cBaseBound, prio = cPrio, boundPos = cBoundPos,
                    valuePos = i })
            end
        end
    end

    if domchgVal == 0 then return false end

    sortRange(resolveBuffer, 0, resolveBuffer.n, resolveCandidateLess)

    -- to explain the bound change we start from the bound constraint,
    -- multiply it by the columns coefficient in the constraint. Then the
    -- bound constraint is a0 * x0 <= b0 and the constraint
    -- a0 * x0 + \sum ai * xi <= b. Let the min activity of \sum ai xi be M,
    -- then the constraint yields the bound a0 * x0 <= b - M. If M is
    -- sufficiently large the bound constraint is implied. Therefore we
    -- increase M by updating it with the stronger local bounds until
    -- M >= b - b0 holds.
    local b0 = domchg.domchg.boundval
    if not localdom.mipsolver:isColContinuous(domchg.domchg.column) then
        -- in case of an integral variable the bound was rounded and can be
        -- relaxed by 1-feastol. We use 1 - 10 * feastol for numerical safety
        if domchg.domchg.boundtype == kLower then
            b0 = b0 - (1.0 - 10 * localdom:feastol())
        else
            b0 = b0 + (1.0 - 10 * localdom:feastol())
        end
    else
        -- for a continuous variable we relax the bound by epsilon to
        -- accommodate for tiny rounding errors
        if domchg.domchg.boundtype == kLower then
            b0 = b0 - localdom:epsilon()
        else
            b0 = b0 + localdom:epsilon()
        end
    end

    -- now multiply the bound constraint with the coefficient value in the
    -- constraint to obtain b0
    b0 = b0 * domchgVal

    -- compute the lower bound of M that is necessary
    local Mlower = rhs - b0

    -- M is the global residual activity initially
    if domchgVal < 0 then
        M:sub(CD(domchgVal) * globaldom.col_upper_[domchg.domchg.column])
    else
        M:sub(CD(domchgVal) * globaldom.col_lower_[domchg.domchg.column])
    end

    return self:resolveLinearLeq(M, Mlower, vals, off)
end

function ConflictSet:explainInfeasibility()
    local localdom, globaldom = self.localdom, self.globaldom
    local t = localdom.infeasible_reason.type
    if t == kUnknown or t == kBranching then
        return false
    elseif t == kConflictingBounds then
        local resolvedDomainChanges = self.resolvedDomainChanges
        vecClear(resolvedDomainChanges)
        local conflictingBoundPos = localdom.infeasible_reason.index
        local col = localdom.domchgstack_[conflictingBoundPos].column

        vecPush(resolvedDomainChanges, newLocalDomChg(conflictingBoundPos, localdom.domchgstack_[conflictingBoundPos]))

        local otherBoundPos
        if localdom.domchgstack_[conflictingBoundPos].boundtype == kLower then
            local _
            _, otherBoundPos = localdom:getColUpperPos(col, conflictingBoundPos)
        else
            local _
            _, otherBoundPos = localdom:getColLowerPos(col, conflictingBoundPos)
        end
        if otherBoundPos ~= -1 then
            vecPush(resolvedDomainChanges, newLocalDomChg(otherBoundPos, localdom.domchgstack_[otherBoundPos]))
        end
        return true
    elseif t == kCliqueTable then
        return false
    elseif t == kModelRowLower then
        local rowIndex = localdom.infeasible_reason.index

        -- retrieve the matrix values of the cut
        local len, inds, vals, off = localdom.mipsolver.mipdata_:getRow(rowIndex)

        local maxAct = globaldom:getMaxActivity(rowIndex)

        return self:explainInfeasibilityGeq(inds, vals, len, localdom.mipsolver:rowLower(rowIndex), maxAct, off)
    elseif t == kModelRowUpper then
        local rowIndex = localdom.infeasible_reason.index

        -- retrieve the matrix values of the cut
        local len, inds, vals, off = localdom.mipsolver.mipdata_:getRow(rowIndex)

        local minAct = globaldom:getMinActivity(rowIndex)

        return self:explainInfeasibilityLeq(inds, vals, len, localdom.mipsolver:rowUpper(rowIndex), minAct, off)
    elseif t == kObjective then
        local vals, inds, len, rhs = localdom.objProp_:getPropagationConstraint(localdom.infeasible_pos)

        local ninfmin, minAct = globaldom:computeMinActivity(0, len, inds, vals)
        -- This case should only happen when a globally unbounded column is
        -- bounded in the local domain, e.g., by a branching choice in some
        -- heuristic.
        if ninfmin > 0 then return false end

        return self:explainInfeasibilityLeq(inds, vals, len, rhs, minAct:double())
    else
        if t < localdom.cutpoolpropagation.n then
            local cutpoolIndex = t
            local cutIndex = localdom.infeasible_reason.index

            -- retrieve the matrix values of the cut
            local cutpool = localdom.cutpoolpropagation[cutpoolIndex].cutpool
            local len, inds, vals, off = cutpool:getCut(cutIndex)

            local minAct = globaldom:getMinCutActivity(cutpool, cutIndex)

            return self:explainInfeasibilityLeq(inds, vals, len, cutpool:getRhs()[cutIndex], minAct, off)
        else
            local conflictPoolIndex = t - localdom.cutpoolpropagation.n
            local conflictIndex = localdom.infeasible_reason.index
            local conflictprop = localdom.conflictPoolPropagation[conflictPoolIndex]

            if band(conflictprop.conflictFlag_[conflictIndex], 8) ~= 0 then return false end

            -- retrieve the conflict entries
            local conflictRange = conflictprop.conflictpool_:getConflictRanges()[conflictIndex]
            local conflict = conflictprop.conflictpool_:getConflictEntryVector()
            local len = conflictRange.second - conflictRange.first

            return self:explainInfeasibilityConflict(conflict, len, conflictRange.first)
        end
    end
end

-- explainInfeasibilityConflict(conflict, len [, off]): conflict[off .. off + len - 1]
function ConflictSet:explainInfeasibilityConflict(conflict, len, off)
    off = off or 0
    local localdom, globaldom = self.localdom, self.globaldom
    local resolvedDomainChanges = self.resolvedDomainChanges
    vecClear(resolvedDomainChanges)
    for i = 0, len - 1 do
        local c = conflict[off + i]
        if not globaldom:isActive(c) then
            local pos
            if c.boundtype == kLower then
                local lb
                lb, pos = localdom:getColLowerPos(c.column, localdom.infeasible_pos)
                if pos == -1 or lb < c.boundval then return false end

                local found
                found, pos = localdom:walkBoundChain(pos, c.boundval, 1)
                if not found then return false end
            else
                local ub
                ub, pos = localdom:getColUpperPos(c.column, localdom.infeasible_pos)
                if pos == -1 or ub > c.boundval then return false end

                local found
                found, pos = localdom:walkBoundChain(pos, c.boundval, -1)
                if not found then return false end
            end

            vecPush(resolvedDomainChanges, newLocalDomChg(pos, c))
        end
    end

    return true
end

function ConflictSet:explainInfeasibilityGeq(inds, vals, len, rhs, maxAct, off)
    off = off or 0
    if maxAct == kHighsInf or math_abs(maxAct) > kHighsInvMacheps then return false end
    local localdom, globaldom = self.localdom, self.globaldom

    local infeasible_pos = kHighsIInf
    if localdom.infeasible_ then infeasible_pos = localdom.infeasible_pos end

    local resolveBuffer = self.resolveBuffer
    vecClear(resolveBuffer)
    local nodequeue = localdom.mipsolver.mipdata_.nodequeue
    for i = 0, len - 1 do
        local col = inds[off + i]
        local val = vals[off + i]

        -- (the candidate made only when kept, as in explainBoundChangeGeq)
        local cBoundPos, cBaseBound, cDelta, cPrio = -1, 0.0, 0.0, 0.0
        local keep = true

        if val > 0 then
            local ub
            ub, cBoundPos = localdom:getColUpperPos(col, infeasible_pos)
            cBaseBound = globaldom.col_upper_[col]
            if cBaseBound <= ub or cBoundPos == -1 then
                keep = false
            else
                cDelta = val * (ub - cBaseBound)
                cPrio = computePrio(val, ub, globaldom.col_upper_[col], nodequeue:numNodesDown(col))
            end
        else
            local lb
            lb, cBoundPos = localdom:getColLowerPos(col, infeasible_pos)
            cBaseBound = globaldom.col_lower_[col]
            if cBaseBound >= lb or cBoundPos == -1 then
                keep = false
            else
                cDelta = val * (lb - cBaseBound)
                cPrio = computePrio(val, lb, globaldom.col_lower_[col], nodequeue:numNodesUp(col))
            end
        end

        if keep then
            vecPush(resolveBuffer, { delta = cDelta, baseBound = cBaseBound, prio = cPrio, boundPos = cBoundPos,
                valuePos = i })
        end
    end

    sortRange(resolveBuffer, 0, resolveBuffer.n, resolveCandidateLess)

    -- compute the lower bound of M that is necessary
    local Mupper = rhs - stdmax(10.0, math_abs(rhs)) * localdom:feastol()

    return self:resolveLinearGeq(maxAct, Mupper, vals, off)
end

function ConflictSet:explainInfeasibilityLeq(inds, vals, len, rhs, minAct, off)
    off = off or 0
    if minAct == -kHighsInf or math_abs(minAct) > kHighsInvMacheps then return false end
    local localdom, globaldom = self.localdom, self.globaldom

    local infeasible_pos = kHighsIInf
    if localdom.infeasible_ then infeasible_pos = localdom.infeasible_pos end

    local resolveBuffer = self.resolveBuffer
    vecClear(resolveBuffer)
    local nodequeue = localdom.mipsolver.mipdata_.nodequeue
    for i = 0, len - 1 do
        local col = inds[off + i]
        local val = vals[off + i]

        -- (the candidate made only when kept, as in explainBoundChangeGeq)
        local cBoundPos, cBaseBound, cDelta, cPrio = -1, 0.0, 0.0, 0.0
        local keep = true

        if val > 0 then
            local lb
            lb, cBoundPos = localdom:getColLowerPos(col, infeasible_pos)
            cBaseBound = globaldom.col_lower_[col]
            if cBaseBound >= lb or cBoundPos == -1 then
                keep = false
            else
                cDelta = val * (lb - cBaseBound)
                cPrio = computePrio(val, lb, globaldom.col_lower_[col], nodequeue:numNodesUp(col))
            end
        else
            local ub
            ub, cBoundPos = localdom:getColUpperPos(col, infeasible_pos)
            cBaseBound = globaldom.col_upper_[col]
            if cBaseBound <= ub or cBoundPos == -1 then
                keep = false
            else
                cDelta = val * (ub - cBaseBound)
                cPrio = computePrio(val, ub, globaldom.col_upper_[col], nodequeue:numNodesDown(col))
            end
        end

        if keep then
            vecPush(resolveBuffer, { delta = cDelta, baseBound = cBaseBound, prio = cPrio, boundPos = cBoundPos,
                valuePos = i })
        end
    end

    sortRange(resolveBuffer, 0, resolveBuffer.n, resolveCandidateLess)

    -- compute the lower bound of M that is necessary
    local Mlower = rhs + stdmax(10.0, math_abs(rhs)) * localdom:feastol()

    return self:resolveLinearLeq(minAct, Mlower, vals, off)
end

function ConflictSet:explainBoundChange(currentFrontier, domchg)
    local localdom, globaldom = self.localdom, self.globaldom
    local reason = localdom.domchgreason_[domchg.pos]
    local t = reason.type
    if t == kUnknown or t == kBranching or t == kConflictingBounds then
        return false
    elseif t == kCliqueTable then
        local col = math_floor(reason.index / 2)
        local val = reason.index % 2
        local resolvedDomainChanges = self.resolvedDomainChanges
        vecClear(resolvedDomainChanges)
        local boundPos, _
        if val ~= 0 then
            _, boundPos = localdom:getColLowerPos(col, domchg.pos)
        else
            _, boundPos = localdom:getColUpperPos(col, domchg.pos)
        end

        if boundPos ~= -1 then
            vecPush(resolvedDomainChanges, newLocalDomChg(boundPos, localdom.domchgstack_[boundPos]))
        end

        return true
    elseif t == kModelRowLower then
        local rowIndex = reason.index

        -- retrieve the matrix values of the cut
        local len, inds, vals, off = localdom.mipsolver.mipdata_:getRow(rowIndex)

        local maxAct = globaldom:getMaxActivity(rowIndex)

        return self:explainBoundChangeGeq(currentFrontier, domchg, inds, vals, len, localdom.mipsolver:rowLower(rowIndex),
            maxAct, off)
    elseif t == kModelRowUpper then
        local rowIndex = reason.index

        -- retrieve the matrix values of the cut
        local len, inds, vals, off = localdom.mipsolver.mipdata_:getRow(rowIndex)

        local minAct = globaldom:getMinActivity(rowIndex)

        return self:explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len, localdom.mipsolver:rowUpper(rowIndex),
            minAct, off)
    elseif t == kObjective then
        local vals, inds, len, rhs = localdom.objProp_:getPropagationConstraint(domchg.pos, domchg.domchg.column)

        local ninfmin, minAct = globaldom:computeMinActivity(0, len, inds, vals)
        -- todo: treat case with a single infinite contribution
        if ninfmin > 0 then return false end

        return self:explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len, rhs, minAct:double())
    else
        if t < localdom.cutpoolpropagation.n then
            local cutpoolIndex = t
            local cutIndex = reason.index

            -- retrieve the matrix values of the cut
            local cutpool = localdom.cutpoolpropagation[cutpoolIndex].cutpool
            local len, inds, vals, off = cutpool:getCut(cutIndex)
            local minAct = globaldom:getMinCutActivity(cutpool, cutIndex)

            return self:explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len, cutpool:getRhs()[cutIndex], minAct,
                off)
        else
            local conflictPoolIndex = t - localdom.cutpoolpropagation.n
            local conflictIndex = reason.index
            local conflictprop = localdom.conflictPoolPropagation[conflictPoolIndex]

            if band(conflictprop.conflictFlag_[conflictIndex], 8) ~= 0 then return false end

            -- retrieve the conflict entries
            local conflictRange = conflictprop.conflictpool_:getConflictRanges()[conflictIndex]
            local conflict = conflictprop.conflictpool_:getConflictEntryVector()
            local len = conflictRange.second - conflictRange.first

            return self:explainBoundChangeConflict(domchg, conflict, len, conflictRange.first)
        end
    end
end

-- explainBoundChangeConflict(locdomchg, conflict, len [, off]): conflict[off .. off + len - 1]
function ConflictSet:explainBoundChangeConflict(locdomchg, conflict, len, off)
    off = off or 0
    local localdom, globaldom = self.localdom, self.globaldom
    local resolvedDomainChanges = self.resolvedDomainChanges
    vecClear(resolvedDomainChanges)
    local domchg = localdom:flip(locdomchg.domchg)
    local foundDomchg = false
    for i = 0, len - 1 do
        local c = conflict[off + i]
        local skip = false
        if not foundDomchg and c.column == domchg.column and c.boundtype == domchg.boundtype then
            if c.boundtype == kLower then
                if c.boundval <= domchg.boundval then
                    foundDomchg = true
                    skip = true
                end
            else
                if c.boundval >= domchg.boundval then
                    foundDomchg = true
                    skip = true
                end
            end
        end
        if not skip and not globaldom:isActive(c) then
            local pos
            if c.boundtype == kLower then
                local lb
                lb, pos = localdom:getColLowerPos(c.column, locdomchg.pos - 1)

                if pos == -1 or lb < c.boundval then return false end

                local found
                found, pos = localdom:walkBoundChain(pos, c.boundval, 1)
                if not found then return false end
            else
                local ub
                ub, pos = localdom:getColUpperPos(c.column, locdomchg.pos - 1)

                if pos == -1 or ub > c.boundval then return false end

                local found
                found, pos = localdom:walkBoundChain(pos, c.boundval, -1)
                if not found then return false end
            end

            vecPush(resolvedDomainChanges, newLocalDomChg(pos, localdom.domchgstack_[pos]))
        end
    end

    return foundDomchg
end

-- the resolve queue: a heap of frontier elements, the largest pos on top
local function queueLess(a, b) return a.pos < b.pos end

function ConflictSet:pushQueue(domchgPos)
    vecPush(self.resolveQueue, domchgPos)
    pushHeap(self.resolveQueue, queueLess)
end

function ConflictSet:popQueue()
    popHeap(self.resolveQueue, queueLess)
    return vecPop(self.resolveQueue)
end

function ConflictSet:clearQueue() vecClear(self.resolveQueue) end

function ConflictSet:queueSize() return self.resolveQueue.n end

function ConflictSet:resolvable(domChgPos)
    local t = self.localdom.domchgreason_[domChgPos].type
    if t == kBranching or t == kUnknown then return false end
    return true
end

-- static std::pair<std::set<LocalDomChg>::iterator, bool> insertIntoFrontier(
--     std::set<LocalDomChg>& frontier, const LocalDomChg& locdomchg): returns the element and whether it was inserted
function ConflictSet.insertIntoFrontier(frontier, locdomchg)
    -- the frontier is ordered by stack position only, so if an entry for the
    -- same position already exists, keep the stronger of the two relaxed bounds
    local elem, inserted = frontier:insert(locdomchg)
    if not inserted then
        if locdomchg.domchg.boundtype == kLower then
            elem.domchg.boundval = stdmax(elem.domchg.boundval, locdomchg.domchg.boundval)
        else
            elem.domchg.boundval = stdmin(elem.domchg.boundval, locdomchg.domchg.boundval)
        end
    end
    return elem, inserted
end

function ConflictSet:resolveDepth(frontier, depthLevel, stopSize, pseudocost, minResolve, increaseConflictScore)
    minResolve = minResolve or 0
    increaseConflictScore = increaseConflictScore or false
    local localdom = self.localdom
    local branchPos_ = localdom.branchPos_
    self:clearQueue()
    local startPos = depthLevel == 0 and 0 or branchPos_[depthLevel - 1] + 1
    while depthLevel < branchPos_.n do
        local branchPos = branchPos_[depthLevel]
        if localdom.domchgstack_[branchPos].boundval ~= localdom.prevboundval_[branchPos].first then break end
        depthLevel = depthLevel + 1
    end

    local iterEnd
    if depthLevel == branchPos_.n then
        iterEnd = frontier.n
    else
        iterEnd = frontier:upper_bound(branchPos_[depthLevel])
    end
    local empty = true
    for it = frontier:lower_bound(startPos), iterEnd - 1 do
        empty = false
        if self:resolvable(frontier[it].pos) then self:pushQueue(frontier[it]) end
    end

    if empty then return -1 end

    local numResolved = 0

    while self:queueSize() > stopSize or (self:queueSize() > 0 and numResolved < minResolve) do
        H.tick() -- (the port's yield point)
        local pos = self:popQueue()
        if self:explainBoundChange(frontier, pos) then
            numResolved = numResolved + 1
            frontier:erase(pos)
            local resolvedDomainChanges = self.resolvedDomainChanges
            for r = 0, resolvedDomainChanges.n - 1 do
                if r % 32 == 31 then H.tick() end -- (the port's yield point)
                local i = resolvedDomainChanges[r]
                local elem, inserted = ConflictSet.insertIntoFrontier(frontier, i)
                if inserted then
                    if increaseConflictScore then
                        if localdom.domchgstack_[i.pos].boundtype == kLower then
                            pseudocost:increaseConflictScoreUp(localdom.domchgstack_[i.pos].column)
                        else
                            pseudocost:increaseConflictScoreDown(localdom.domchgstack_[i.pos].column)
                        end
                    end
                    if i.pos >= startPos and self:resolvable(i.pos) then self:pushQueue(elem) end
                end
            end
        end
    end

    return numResolved
end

function ConflictSet:computeCuts(depthLevel, conflictPool, pseudocost)
    local localdom = self.localdom
    local numResolved = self:resolveDepth(self.reasonSideFrontier, depthLevel, 1, pseudocost,
        depthLevel == localdom.branchPos_.n and 1 or 0, true)
    if numResolved == -1 then return -1 end
    local numConflicts = 0
    if numResolved > 0 then
        -- add conflict cut
        localdom.mipsolver.mipdata_.debugSolution:checkConflictReasonFrontier(self.reasonSideFrontier, localdom.domchgstack_)

        conflictPool:addConflictCut(localdom, self.reasonSideFrontier)
        numConflicts = numConflicts + 1
    end

    -- if the queue size is 1 then we have a resolvable UIP that is not the
    -- branch vertex
    if self:queueSize() == 1 then
        local uip = self:popQueue():copy()
        self:clearQueue()

        -- compute the UIP reconvergence cut
        self.reconvergenceFrontier:clear()
        self.reconvergenceFrontier:insert(uip)
        local numResolvedUip = self:resolveDepth(self.reconvergenceFrontier, depthLevel, 0, pseudocost)

        if numResolvedUip > 0 and self.reconvergenceFrontier:count(uip) == 0 then
            localdom.mipsolver.mipdata_.debugSolution:checkConflictReconvergenceFrontier(self.reconvergenceFrontier, uip,
                localdom.domchgstack_)
            conflictPool:addReconvergenceCut(localdom, self.reconvergenceFrontier, uip.domchg)
            numConflicts = numConflicts + 1
        end
    end

    return numConflicts
end

-- the loop over the depth levels that both conflictAnalysis overloads end with
local function analyseDepths(self, conflictPool, pseudocost)
    local localdom = self.localdom
    local numConflicts = 0
    local lastDepth = localdom.branchPos_.n
    local currDepth = lastDepth
    while currDepth >= 0 do
        local skip = false
        if currDepth > 0 then
            -- skip redundant branching changes which are just added for symmetry
            -- handling
            local branchpos = localdom.branchPos_[currDepth - 1]
            if localdom.domchgstack_[branchpos].boundval == localdom.prevboundval_[branchpos].first then
                lastDepth = lastDepth - 1
                skip = true -- continue
            end
        end
        if not skip then
            local numNewConflicts = self:computeCuts(currDepth, conflictPool, pseudocost)
            -- if the depth level was empty, do not consider it
            if numNewConflicts == -1 then
                lastDepth = lastDepth - 1
            else
                numConflicts = numConflicts + numNewConflicts
                -- if no conflict was found in the first non-empty depth level we stop here
                if numConflicts == 0 then break end
                -- if no conflict was found in this depth level and all conflicts of the
                -- first 5 non-empty depth levels are generated we stop here
                if lastDepth - currDepth >= 4 and numNewConflicts == 0 then break end
            end
        end
        currDepth = currDepth - 1
    end

    -- if we stopped in the highest non-empty depth it means no conflicts where
    -- added yet. We want to at least add the current conflict frontier as it
    -- means the bound change leading to infeasibility was the last branching
    -- itself and hence should have been propagated in the previous depth but was
    -- not, e.g. because the threshold for an integral variable was not reached.
    if currDepth == lastDepth then conflictPool:addConflictCut(localdom, self.reasonSideFrontier) end
end

-- void conflictAnalysis(HighsConflictPool& conflictPool, HighsPseudocost& pseudocost), and
-- void conflictAnalysis(const HighsInt* proofinds, const double* proofvals, HighsInt prooflen,
--                       double proofrhs, HighsConflictPool& conflictPool, HighsPseudocost& pseudocost)
-- (the second with proofinds, proofvals from position proofOffset)
function ConflictSet:conflictAnalysis(a, b, c, d, e, f, proofOffset)
    local localdom = self.localdom
    local resolvedDomainChanges = self.resolvedDomainChanges
    if c == nil then
        local conflictPool, pseudocost = a, b

        if not self:explainInfeasibility() then return end

        pseudocost:increaseConflictWeight()

        for k = 0, resolvedDomainChanges.n - 1 do
            local locdomchg = resolvedDomainChanges[k]
            if locdomchg.domchg.boundtype == kLower then
                pseudocost:increaseConflictScoreUp(locdomchg.domchg.column)
            else
                pseudocost:increaseConflictScoreDown(locdomchg.domchg.column)
            end
        end

        if 10 * resolvedDomainChanges.n > 1000 + 3 * localdom.mipsolver.mipdata_.integral_cols.n then return end

        for k = 0, resolvedDomainChanges.n - 1 do
            ConflictSet.insertIntoFrontier(self.reasonSideFrontier, resolvedDomainChanges[k])
        end

        localdom.mipsolver.mipdata_.debugSolution:checkConflictReasonFrontier(self.reasonSideFrontier,
            localdom.domchgstack_)

        analyseDepths(self, conflictPool, pseudocost)
        return
    end

    local proofinds, proofvals, prooflen, proofrhs, conflictPool, pseudocost = a, b, c, d, e, f
    proofOffset = proofOffset or 0

    local ninfmin, activitymin = self.globaldom:computeMinActivity(proofOffset, proofOffset + prooflen, proofinds,
        proofvals)
    if ninfmin ~= 0 then return end

    if not self:explainInfeasibilityLeq(proofinds, proofvals, prooflen, proofrhs, activitymin:double(), proofOffset) then
        return
    end

    pseudocost:increaseConflictWeight()
    for k = 0, resolvedDomainChanges.n - 1 do
        local locdomchg = resolvedDomainChanges[k]
        if locdomchg.domchg.boundtype == kLower then
            pseudocost:increaseConflictScoreUp(locdomchg.domchg.column)
        else
            pseudocost:increaseConflictScoreDown(locdomchg.domchg.column)
        end
    end

    if 10 * resolvedDomainChanges.n > 1000 + 3 * localdom.mipsolver.mipdata_.integral_cols.n then return end

    self.reasonSideFrontier:insertRange(resolvedDomainChanges)

    localdom.mipsolver.mipdata_.debugSolution:checkConflictReasonFrontier(self.reasonSideFrontier, localdom.domchgstack_)

    analyseDepths(self, conflictPool, pseudocost)
end
