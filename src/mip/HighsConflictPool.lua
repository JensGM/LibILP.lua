-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsConflictPool.cpp and HighsConflictPool.h, HiGHS 1.16.0. MIT licence.
--
-- The pool of conflicts found by conflict analysis: each conflict is a range
-- of domain changes in one vector.
--
-- Differences in form:
--   - addConflictFromOtherPool(conflictEntries, conflictLen [, offset]): the
--     C++ takes a pointer; here a vector and the position of the first entry
--     (0 if left out), nil where the C++ passes nullptr with length 0.
--   - A std::set<HighsDomain::ConflictSet::LocalDomChg> (the frontiers of
--     conflict analysis) is a vector of LocalDomChg in increasing order of
--     pos, as HighsDomain keeps it.
--   - The atomics of ageResetWhileLocked_ are plain numbers: one thread.
--   - The entries stored are copies of the domain changes given.
local H = LibILP.highs

local vec, vecPush, vecPop, vecResize, vecClear = H.vec, H.vecPush, H.vecPop, H.vecResize, H.vecClear
local setmetatable = setmetatable

local kLower = H.HighsBoundType.kLower
local kContinuous = H.HighsVarType.kContinuous

local HighsConflictPool = {}
HighsConflictPool.__index = HighsConflictPool
H.HighsConflictPool = HighsConflictPool

function HighsConflictPool.new(agelim, softlimit)
    local self = setmetatable({
        agelim_ = agelim,
        softlimit_ = softlimit,
        age_lock_ = false,
        ageDistribution_ = vec(),
        ages_ = vec(),
        modification_ = vec(),
        ageResetWhileLocked_ = vec(),

        conflictEntries_ = vec(),
        conflictRanges_ = vec(),

        -- keep an ordered set of free spaces in the row arrays so that they can be
        -- reused efficiently
        freeSpaces_ = H.StdPairSet.new(),

        -- vector of deleted conflicts so that their indices can be reused
        deletedConflicts_ = vec(),

        propagationDomains = vec(),
    }, HighsConflictPool)
    vecResize(self.ageDistribution_, self.agelim_ + 1)
    return self
end

-- std::pair<HighsInt, HighsInt> allocateConflict(HighsInt conflictLen): returns the pair as two values
-- pool = HighsConflictPool(...): the implicit (memberwise) move assignment
-- from a temporary, into the table that others hold; `other` is not used afterwards
function HighsConflictPool:assign(other)
    if self == other then return self end
    for k in pairs(self) do self[k] = nil end
    for k, v in pairs(other) do self[k] = v end
    return self
end

function HighsConflictPool:allocateConflict(conflictLen)
    local conflictIndex
    local start
    local end_
    local freeSpaces_ = self.freeSpaces_
    local it
    if freeSpaces_:empty() then
        it = freeSpaces_:size()
    else
        it = freeSpaces_:lower_bound(conflictLen, -1)
    end
    if it == freeSpaces_:size() then
        start = self.conflictEntries_.n
        end_ = start + conflictLen
        -- conflictEntries_.resize(end): new entries are value-initialised domain changes
        local entries = self.conflictEntries_
        for i = entries.n, end_ - 1 do entries[i] = H.HighsDomainChange.new() end
        entries.n = end_
    else
        local freeslotFirst, freeslotSecond = freeSpaces_:get(it)
        freeSpaces_:eraseAt(it)
        start = freeslotSecond
        end_ = start + conflictLen
        -- if the space was not completely occupied, we register the remainder of
        -- it again in the priority queue
        if freeslotFirst > conflictLen then freeSpaces_:emplace(freeslotFirst - conflictLen, end_) end
    end

    -- register the range of entries for this conflict with a reused or a new
    -- index
    if self.deletedConflicts_.n == 0 then
        conflictIndex = self.conflictRanges_.n
        vecPush(self.conflictRanges_, { first = start, second = end_ })
        vecResize(self.ages_, self.conflictRanges_.n)
        vecResize(self.modification_, self.conflictRanges_.n)
        vecResize(self.ageResetWhileLocked_, self.conflictRanges_.n)
    else
        conflictIndex = vecPop(self.deletedConflicts_)
        self.conflictRanges_[conflictIndex].first = start
        self.conflictRanges_[conflictIndex].second = end_
    end

    self.ageResetWhileLocked_[conflictIndex] = 0
    self.modification_[conflictIndex] = self.modification_[conflictIndex] + 1
    self.ages_[conflictIndex] = 0
    self.ageDistribution_[self.ages_[conflictIndex]] = self.ageDistribution_[self.ages_[conflictIndex]] + 1

    return conflictIndex, start
end

-- void addConflictCut(const HighsDomain& domain,
--                     const std::set<HighsDomain::ConflictSet::LocalDomChg>& reasonSideFrontier)
function HighsConflictPool:addConflictCut(domain, reasonSideFrontier)
    local conflictLen = reasonSideFrontier.n
    local conflictIndex, start = self:allocateConflict(conflictLen)

    local i = start
    local conflictEntries_ = self.conflictEntries_
    local feastol = domain:feastol()
    for k = 0, reasonSideFrontier.n - 1 do
        local domchg = reasonSideFrontier[k]
        conflictEntries_[i] = domchg.domchg:copy()
        if domain:variableType(conflictEntries_[i].column) == kContinuous then
            if conflictEntries_[i].boundtype == kLower then
                conflictEntries_[i].boundval = conflictEntries_[i].boundval + feastol
            else
                conflictEntries_[i].boundval = conflictEntries_[i].boundval - feastol
            end
        end
        i = i + 1
    end

    local propagationDomains = self.propagationDomains
    for k = 0, propagationDomains.n - 1 do propagationDomains[k]:conflictAdded(conflictIndex) end
end

-- void addReconvergenceCut(const HighsDomain& domain,
--                          const std::set<HighsDomain::ConflictSet::LocalDomChg>& reconvergenceFrontier,
--                          const HighsDomainChange& reconvergenceDomchg)
function HighsConflictPool:addReconvergenceCut(domain, reconvergenceFrontier, reconvergenceDomchg)
    local conflictLen = reconvergenceFrontier.n + 1
    local conflictIndex, start = self:allocateConflict(conflictLen)

    local i = start
    local conflictEntries_ = self.conflictEntries_
    conflictEntries_[i] = domain:flip(reconvergenceDomchg)
    i = i + 1
    local feastol = domain:feastol()
    for k = 0, reconvergenceFrontier.n - 1 do
        local domchg = reconvergenceFrontier[k]
        conflictEntries_[i] = domchg.domchg:copy()
        if domain:variableType(conflictEntries_[i].column) == kContinuous then
            if conflictEntries_[i].boundtype == kLower then
                conflictEntries_[i].boundval = conflictEntries_[i].boundval + feastol
            else
                conflictEntries_[i].boundval = conflictEntries_[i].boundval - feastol
            end
        end
        i = i + 1
    end

    local propagationDomains = self.propagationDomains
    for k = 0, propagationDomains.n - 1 do propagationDomains[k]:conflictAdded(conflictIndex) end
end

function HighsConflictPool:removeConflict(conflict)
    local propagationDomains = self.propagationDomains
    for k = 0, propagationDomains.n - 1 do propagationDomains[k]:conflictDeleted(conflict) end

    if self.ages_[conflict] >= 0 then
        self.ageDistribution_[self.ages_[conflict]] = self.ageDistribution_[self.ages_[conflict]] - 1
        self.ages_[conflict] = -1
    end

    local start = self.conflictRanges_[conflict].first
    local end_ = self.conflictRanges_[conflict].second

    -- register the space of the deleted row and the index so that it can be
    -- reused
    vecPush(self.deletedConflicts_, conflict)
    self.freeSpaces_:emplace(end_ - start, start)

    -- set the range to -1,-1 to indicate a deleted row
    self.conflictRanges_[conflict].first = -1
    self.conflictRanges_[conflict].second = -1
    self.modification_[conflict] = self.modification_[conflict] + 1
end

function HighsConflictPool:performAging(thread_safe)
    if self.age_lock_ then return end
    local ages_, ageDistribution_ = self.ages_, self.ageDistribution_
    local conflictMaxIndex = self.conflictRanges_.n
    local agelim = self.agelim_
    local numActiveConflicts = self:getNumConflicts()
    while agelim > 5 and numActiveConflicts > self.softlimit_ do
        numActiveConflicts = numActiveConflicts - ageDistribution_[agelim]
        agelim = agelim - 1
    end

    for i = 0, conflictMaxIndex - 1 do
        if ages_[i] >= 0 then
            if thread_safe and self.ageResetWhileLocked_[i] == 1 then self:resetAge(i) end

            ageDistribution_[ages_[i]] = ageDistribution_[ages_[i]] - 1
            ages_[i] = ages_[i] + 1
            self.ageResetWhileLocked_[i] = 0

            if ages_[i] > agelim then
                ages_[i] = -1
                self:removeConflict(i)
            else
                ageDistribution_[ages_[i]] = ageDistribution_[ages_[i]] + 1
            end
        end
    end
end

-- void addConflictFromOtherPool(const HighsDomainChange* conflictEntries, HighsInt conflictLen)
function HighsConflictPool:addConflictFromOtherPool(conflictEntries, conflictLen, offset)
    offset = offset or 0
    local conflictIndex, start = self:allocateConflict(conflictLen)

    for i = 0, conflictLen - 1 do self.conflictEntries_[start + i] = conflictEntries[offset + i]:copy() end

    local propagationDomains = self.propagationDomains
    for k = 0, propagationDomains.n - 1 do propagationDomains[k]:conflictAdded(conflictIndex) end
end

function HighsConflictPool:syncConflictPool(syncpool)
    local conflictMaxIndex = self.conflictRanges_.n
    for i = 0, conflictMaxIndex - 1 do
        if self.ages_[i] >= 0 then
            local start = self.conflictRanges_[i].first
            local end_ = self.conflictRanges_[i].second
            -- use pointer arithmetic since start equals the number of entries for an
            -- empty conflict at the end of the entries
            syncpool:addConflictFromOtherPool(self.conflictEntries_, end_ - start, start)
            self:removeConflict(i)
        end
    end
    vecClear(self.deletedConflicts_)
    self.freeSpaces_:clear()
    vecClear(self.conflictRanges_)
    vecClear(self.conflictEntries_)
    vecClear(self.modification_)
    vecClear(self.ages_)
    vecClear(self.ageResetWhileLocked_)
end

function HighsConflictPool:resetAge(conflict)
    if self.ages_[conflict] > 0 then
        if self.age_lock_ then
            self.ageResetWhileLocked_[conflict] = 1
            return
        end
        self.ageDistribution_[self.ages_[conflict]] = self.ageDistribution_[self.ages_[conflict]] - 1
        self.ageDistribution_[0] = self.ageDistribution_[0] + 1
        self.ages_[conflict] = 0
    end
end

function HighsConflictPool:setAgeLimit(agelim)
    self.agelim_ = agelim
    vecResize(self.ageDistribution_, self.agelim_ + 1)
end

function HighsConflictPool:getModificationCount(cut) return self.modification_[cut] end

function HighsConflictPool:addPropagationDomain(domain) vecPush(self.propagationDomains, domain) end

function HighsConflictPool:removePropagationDomain(domain)
    local propagationDomains = self.propagationDomains
    for k = propagationDomains.n - 1, 0, -1 do
        if propagationDomains[k] == domain then
            -- propagationDomains.erase(propagationDomains.begin() + k)
            for q = k, propagationDomains.n - 2 do propagationDomains[q] = propagationDomains[q + 1] end
            vecPop(propagationDomains)
            return
        end
    end
end

function HighsConflictPool:getConflictEntryVector() return self.conflictEntries_ end

function HighsConflictPool:getConflictRanges() return self.conflictRanges_ end

function HighsConflictPool:getNumConflicts() return self.conflictRanges_.n - self.deletedConflicts_.n end

function HighsConflictPool:setAgeLock(ageLock) self.age_lock_ = ageLock end
