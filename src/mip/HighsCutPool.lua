-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsCutPool.cpp and HighsCutPool.h, HiGHS 1.16.0. MIT licence.
--
-- The pool of cutting planes, and HighsCutSet, the cuts selected for the LP.
--
-- Differences in form:
--   - getCut(cut) returns cutlen, cutinds, cutvals, offset: the C++ returns
--     pointers into the matrix's arrays, here they are the arrays themselves
--     and the cut is cutinds[offset + i], cutvals[offset + i] for
--     i = 0 .. cutlen - 1.
--   - Pointers passed in (Rindex, Rvalue of addCut, isDuplicate) are vectors
--     whose first Rlen entries are used.
--   - The atomics (numLps_, ageResetWhileLocked_) are plain numbers: one thread.
--   - std::unordered_multimap<uint64_t, HighsInt> hashToCutMap is a table of
--     tables keyed by the hash's high and low words, each holding a vector
--     of row indices; the C++ only asks it whether some entry matches, or
--     erases the entry of one row, so the order inside a bucket does not
--     matter.
--   - The cut pools of the parallel solver (const std::deque<HighsCutPool>&)
--     are a vector of pools.
local H = LibILP.highs

local vec, vecPush, vecResize, vecClear = H.vec, H.vecPush, H.vecResize, H.vecClear
local HighsCDouble = H.HighsCDouble
local HighsHashHelpers = H.HighsHashHelpers
local u64 = H.u64
local kHighsInf = H.kHighsInf
local math_max, math_abs, math_sqrt, math_floor = math.max, math.abs, math.sqrt, math.floor
local stdmax = H.stdmax
local setmetatable = setmetatable

--------------------------------------------------------------------------
-- struct HighsCutSet
--------------------------------------------------------------------------
local HighsCutSet = {}
HighsCutSet.__index = HighsCutSet
H.HighsCutSet = HighsCutSet

function HighsCutSet.new()
    return setmetatable({
        cutindices = vec(),
        cutpools = vec(),
        ARstart_ = vec(),
        ARindex_ = vec(),
        ARvalue_ = vec(),
        lower_ = vec(), -- Currently only ever contains -kHighsInf
        upper_ = vec(),
    }, HighsCutSet)
end

function HighsCutSet:numCuts() return self.cutindices.n end

function HighsCutSet:resize(nnz)
    local ncuts = self:numCuts()
    vecResize(self.lower_, ncuts, -kHighsInf)
    vecResize(self.upper_, ncuts)
    vecResize(self.ARstart_, ncuts + 1)
    vecResize(self.ARindex_, nnz)
    vecResize(self.ARvalue_, nnz)
end

function HighsCutSet:clear()
    vecClear(self.cutindices)
    vecClear(self.cutpools)
    vecClear(self.upper_)
    vecClear(self.ARstart_)
    vecClear(self.ARindex_)
    vecClear(self.ARvalue_)
end

function HighsCutSet:empty() return self.cutindices.n == 0 end

--------------------------------------------------------------------------
-- static uint64_t compute_cut_hash(const HighsInt* Rindex, const double* Rvalue,
--                                  double maxabscoef, const HighsInt Rlen)
-- (Rindex and Rvalue from position offset): returns the hash as hi, lo
--------------------------------------------------------------------------
local indexWords = {}
local valueHashCodes = {}
local function compute_cut_hash(Rindex, Rvalue, maxabscoef, Rlen, offset)
    offset = offset or 0
    local scale = 1.0 / maxabscoef
    for i = 0, Rlen - 1 do
        valueHashCodes[i] = HighsHashHelpers.double_hash_code(scale * Rvalue[offset + i])
        -- the bytes of a HighsInt (32 bits)
        indexWords[i] = Rindex[offset + i] % 4294967296
    end

    local h1hi, h1lo = HighsHashHelpers.vector_hash(indexWords, Rlen)
    local h2hi, h2lo = HighsHashHelpers.vector_hash(valueHashCodes, Rlen)
    local shi, slo = u64.shr(h2hi, h2lo, 32)
    return u64.bxor(h1hi, h1lo, shi, slo)
end

-- hashToCutMap: equal_range(hash) gives the bucket (a vector, maybe nil)
local function hashBucket(map, hi, lo, create)
    local byLo = map[hi]
    if not byLo then
        if not create then return nil end
        byLo = {}
        map[hi] = byLo
    end
    local bucket = byLo[lo]
    if not bucket and create then
        bucket = vec()
        byLo[lo] = bucket
    end
    return bucket
end

--------------------------------------------------------------------------
-- class HighsCutPool
--------------------------------------------------------------------------
local HighsCutPool = {}
HighsCutPool.__index = HighsCutPool
H.HighsCutPool = HighsCutPool

function HighsCutPool.new(ncols, agelim, softlimit, index)
    local self = setmetatable({
        matrix_ = H.HighsDynamicRowMatrix.new(ncols),
        rhs_ = vec(),
        ages_ = vec(),
        numLps_ = vec(),
        ageResetWhileLocked_ = vec(), -- Was the cut propagated?
        hasSynced_ = vec(), -- Has the cut been globally synced?
        rownormalization_ = vec(),
        maxabscoef_ = vec(),
        rowintegral = vec(),
        hashToCutMap = {},
        propagationDomains = vec(),
        propRows = H.StdPairSet.new(),

        bestObservedScore = 0.0,
        minScoreFactor = 0.0,
        minDensityLim = 0.0,

        agelim_ = agelim,
        softlimit_ = softlimit,
        numLpCuts = 0,
        numPropNzs = 0,
        numPropRows = 0,
        ageDistribution = vec(),
        sortBuffer = vec(),

        index_ = index,
    }, HighsCutPool)
    vecResize(self.ageDistribution, math_max(self.agelim_, 1) + 1)
    self.minScoreFactor = 0.9
    self.bestObservedScore = 0.0
    self.minDensityLim = 0.1 * ncols
    return self
end

-- pool = HighsCutPool(...): the implicit (memberwise) move assignment from a
-- temporary, into the table that others hold; `other` is not used afterwards
function HighsCutPool:assign(other)
    if self == other then return self end
    for k in pairs(self) do self[k] = nil end
    for k, v in pairs(other) do self[k] = v end
    return self
end

function HighsCutPool:getMatrix() return self.matrix_ end

function HighsCutPool:getRhs() return self.rhs_ end

-- bool isDuplicate(uint64_t hash, double norm, const HighsInt* Rindex,
--                  const double* Rvalue, HighsInt Rlen, double rhs): the hash as hi, lo
function HighsCutPool:isDuplicate(hash_hi, hash_lo, norm, Rindex, Rvalue, Rlen, rhs)
    local range = hashBucket(self.hashToCutMap, hash_hi, hash_lo, false)
    if not range then return false end
    local matrix_ = self.matrix_
    local ARvalue = matrix_:getARvalue()
    local ARindex = matrix_:getARindex()

    for r = 0, range.n - 1 do
        local rowindex = range[r]
        local start = matrix_:getRowStart(rowindex)
        local end_ = matrix_:getRowEnd(rowindex)

        if end_ - start == Rlen then
            -- std::equal(Rindex, Rindex + Rlen, &ARindex[start])
            local equal = true
            for i = 0, Rlen - 1 do
                if Rindex[i] ~= ARindex[start + i] then
                    equal = false
                    break
                end
            end
            if equal then
                local dotprod = 0.0

                for i = 0, Rlen - 1 do dotprod = dotprod + Rvalue[i] * ARvalue[start + i] end

                local parallelism = dotprod * self.rownormalization_[rowindex] * norm

                if parallelism >= 1 - 1e-6 then return true end
            end
        end
    end

    return false
end

function HighsCutPool:resetAge(cut, thread_safe)
    local ages_ = self.ages_
    if ages_[cut] > 0 then
        if thread_safe then
            self.ageResetWhileLocked_[cut] = 1
            return
        end
        if self.matrix_:columnsLinked(cut) then
            self.propRows:erase(ages_[cut], cut)
            self.propRows:emplace(0, cut)
        end
        self.ageDistribution[ages_[cut]] = self.ageDistribution[ages_[cut]] - 1
        self.ageDistribution[0] = self.ageDistribution[0] + 1
        ages_[cut] = 0
        self.ageResetWhileLocked_[cut] = 0
    end
end

-- double getParallelism(HighsInt row1, HighsInt row2) const, and
-- double getParallelism(HighsInt row1, HighsInt row2, const HighsCutPool& pool2) const
function HighsCutPool:getParallelism(row1, row2, pool2)
    pool2 = pool2 or self
    local i1 = self.matrix_:getRowStart(row1)
    local end1 = self.matrix_:getRowEnd(row1)

    local i2 = pool2.matrix_:getRowStart(row2)
    local end2 = pool2.matrix_:getRowEnd(row2)

    local ARindex1 = self.matrix_:getARindex()
    local ARvalue1 = self.matrix_:getARvalue()
    local ARindex2 = pool2.matrix_:getARindex()
    local ARvalue2 = pool2.matrix_:getARvalue()

    local dotprod = 0.0
    while i1 ~= end1 and i2 ~= end2 do
        local col1 = ARindex1[i1]
        local col2 = ARindex2[i2]

        if col1 < col2 then
            i1 = i1 + 1
        elseif col2 < col1 then
            i2 = i2 + 1
        else
            dotprod = dotprod + ARvalue1[i1] * ARvalue2[i2]
            i1 = i1 + 1
            i2 = i2 + 1
        end
    end

    return dotprod * self.rownormalization_[row1] * pool2.rownormalization_[row2]
end

function HighsCutPool:lpCutRemoved(cut, thread_safe)
    -- const HighsInt n = numLps_[cut].fetch_add(-1): n is the value before
    local n = self.numLps_[cut]
    self.numLps_[cut] = n - 1
    if thread_safe or n > 1 then return end
    if self.matrix_:columnsLinked(cut) then
        self.propRows:erase(self.ages_[cut], cut)
        self.propRows:emplace(1, cut)
    end
    self.ages_[cut] = 1
    self.numLpCuts = self.numLpCuts - 1
    self.ageDistribution[1] = self.ageDistribution[1] + 1
end

function HighsCutPool:performAging()
    local matrix_ = self.matrix_
    local ages_, numLps_, rhs_ = self.ages_, self.numLps_, self.rhs_
    local ageDistribution = self.ageDistribution
    local ageResetWhileLocked_ = self.ageResetWhileLocked_
    local propRows = self.propRows
    local cutIndexEnd = matrix_:getNumRows()

    local agelim = self.agelim_
    local numAvailableCuts = self:getNumAvailableCuts()
    while agelim > 5 and numAvailableCuts > self.softlimit_ do
        numAvailableCuts = numAvailableCuts - ageDistribution[agelim]
        agelim = agelim - 1
    end

    for i = 0, cutIndexEnd - 1 do
        if i % 64 == 63 then H.tick() end -- (the port's yield point)
        local skip = false
        -- Catch buffered changes (should only occur in parallel case)
        if numLps_[i] > 0 and ages_[i] >= 0 then
            -- Cut has been added to the LP, but age changes haven't been made
            ageDistribution[ages_[i]] = ageDistribution[ages_[i]] - 1
            if matrix_:columnsLinked(i) then
                propRows:erase(ages_[i], i)
                propRows:emplace(-1, i)
            end
            ages_[i] = -1
            self.numLpCuts = self.numLpCuts + 1
            ageResetWhileLocked_[i] = 0
        elseif numLps_[i] == 0 and ages_[i] == -1 and rhs_[i] ~= kHighsInf then
            -- Cut was removed from the LP, but age changes haven't been made
            if matrix_:columnsLinked(i) then
                propRows:erase(ages_[i], i)
                propRows:emplace(1, i)
            end
            ages_[i] = 1
            self.numLpCuts = self.numLpCuts - 1
            ageDistribution[1] = ageDistribution[1] + 1
            ageResetWhileLocked_[i] = 0
            skip = true -- continue
        elseif ageResetWhileLocked_[i] == 1 then
            self:resetAge(i)
        end
        if not skip then
            ageResetWhileLocked_[i] = 0
            if ages_[i] >= 0 then
                local isPropagated = matrix_:columnsLinked(i)
                if isPropagated then propRows:erase(ages_[i], i) end
                ageDistribution[ages_[i]] = ageDistribution[ages_[i]] - 1
                ages_[i] = ages_[i] + 1

                if ages_[i] > agelim then
                    local propagationDomains = self.propagationDomains
                    for k = 0, propagationDomains.n - 1 do propagationDomains[k]:cutDeleted(i) end

                    if isPropagated then
                        self.numPropRows = self.numPropRows - 1
                        self.numPropNzs = self.numPropNzs - self:getRowLength(i)
                    end

                    matrix_:removeRow(i)
                    ages_[i] = -1
                    rhs_[i] = kHighsInf
                    self.hasSynced_[i] = false
                else
                    if isPropagated then propRows:emplace(ages_[i], i) end
                    ageDistribution[ages_[i]] = ageDistribution[ages_[i]] + 1
                end
            end
        end
    end
end

-- the comparator of the pdqsort in separate: a goes before b
local function efficaciousBefore(a, b, size)
    if a.first > b.first then return true end
    if a.first < b.first then return false end
    -- std::make_pair(HighsHashHelpers::hash((uint64_t(a.second) << 32) + size), a.second) > (the same for b)
    local ahi, alo = HighsHashHelpers.hash_u64(a.second, size)
    local bhi, blo = HighsHashHelpers.hash_u64(b.second, size)
    if ahi ~= bhi then return ahi > bhi end
    if alo ~= blo then return alo > blo end
    return a.second > b.second
end

-- sorts v[first .. last - 1] by the strict order before(a, b): HiGHS's own
-- pdqsort (H.pdqsort, in Lua so that a long sort can give the frame back;
-- a table.sort comparator cannot yield), as the C++ calls it
local function sortRange(v, first, last, before) H.pdqsort(v, first, last, before) end
HighsCutPool.sortRange = sortRange

-- void separate(const std::vector<double>& sol, const HighsDomain& domprop,
--               HighsCutSet& cutset, double feastol,
--               const std::deque<HighsCutPool>& cutpools, bool thread_safe = false)
function HighsCutPool:separate(sol, domain, cutset, feastol, cutpools, thread_safe)
    local matrix_ = self.matrix_
    local ages_, rhs_ = self.ages_, self.rhs_
    local ageDistribution = self.ageDistribution
    local propRows = self.propRows
    local nrows = matrix_:getNumRows()
    local ARindex = matrix_:getARindex()
    local ARvalue = matrix_:getARvalue()

    local efficacious_cuts = vec()

    local agelim = self.agelim_

    local numCuts = self:getNumCuts() - self.numLpCuts
    while agelim > 1 and numCuts > self.softlimit_ do
        numCuts = numCuts - ageDistribution[agelim]
        agelim = agelim - 1
    end

    for i = 0, nrows - 1 do
        if i % 32 == 31 then H.tick() end -- (the port's yield point)
        -- cuts with an age of -1 are already in the LP and are therefore skipped
        -- Warning: Parallel case tries to add cuts already in current LP.
        -- Inefficient. Not sure what happens if added twice.
        -- The cut shouldn't have enough violation to be added though.
        if ages_[i] >= 0 then
            local start = matrix_:getRowStart(i)
            local end_ = matrix_:getRowEnd(i)

            local viol = -rhs_[i]

            for j = start, end_ - 1 do
                local col = ARindex[j]
                local solval = sol[col]

                viol = viol + ARvalue[j] * solval
            end

            -- if the cut is not violated more than feasibility tolerance
            -- we skip it and increase its age, otherwise we reset its age
            local isPropagated = matrix_:columnsLinked(i)
            if not thread_safe then
                ageDistribution[ages_[i]] = ageDistribution[ages_[i]] - 1
                if isPropagated then propRows:erase(ages_[i], i) end
            end
            if viol <= feastol then
                if not thread_safe then
                    ages_[i] = ages_[i] + 1
                    if ages_[i] >= agelim then
                        local hhi, hlo = compute_cut_hash(ARindex, ARvalue, self.maxabscoef_[i], end_ - start, start)

                        local propagationDomains = self.propagationDomains
                        for k = 0, propagationDomains.n - 1 do propagationDomains[k]:cutDeleted(i) end

                        if isPropagated then
                            self.numPropRows = self.numPropRows - 1
                            self.numPropNzs = self.numPropNzs - self:getRowLength(i)
                        end

                        matrix_:removeRow(i)
                        ages_[i] = -1
                        rhs_[i] = kHighsInf
                        self.ageResetWhileLocked_[i] = 0
                        self.hasSynced_[i] = false
                        local range = hashBucket(self.hashToCutMap, hhi, hlo, false)

                        if range then
                            for r = 0, range.n - 1 do
                                if range[r] == i then
                                    -- hashToCutMap.erase(it)
                                    for q = r, range.n - 2 do range[q] = range[q + 1] end
                                    H.vecPop(range)
                                    break
                                end
                            end
                        end
                    else
                        if isPropagated then propRows:emplace(ages_[i], i) end
                        ageDistribution[ages_[i]] = ageDistribution[ages_[i]] + 1
                    end
                end
            else
                -- compute the norm only for those entries that do not sit at their minimal
                -- activity in the current solution this avoids the phenomenon that the
                -- traditional efficacy gets weaker for stronger cuts E.g. when considering
                -- a clique cut which has additional entries whose value in the current
                -- solution is 0 then the efficacy gets lower for each such entry even
                -- though the cut dominates the clique cut where all those entries are
                -- relaxed out.
                local rownorm = HighsCDouble.new(0.0)
                local numActiveNzs = 0
                for j = start, end_ - 1 do
                    local col = ARindex[j]
                    local solval = sol[col]
                    if ARvalue[j] > 0 then
                        if solval > domain.col_lower_[col] + feastol then
                            rownorm:add(ARvalue[j] * ARvalue[j])
                            numActiveNzs = numActiveNzs + 1
                        end
                    else
                        if solval < domain.col_upper_[col] - feastol then
                            rownorm:add(ARvalue[j] * ARvalue[j])
                            numActiveNzs = numActiveNzs + 1
                        end
                    end
                end

                if not thread_safe then
                    ages_[i] = 0
                    ageDistribution[0] = ageDistribution[0] + 1
                    if isPropagated then propRows:emplace(ages_[i], i) end
                end
                local score = viol / (numActiveNzs * math_sqrt(rownorm:double()))

                vecPush(efficacious_cuts, { first = score, second = i })
            end
        end
    end
    if efficacious_cuts.n == 0 then return end

    local size = efficacious_cuts.n
    sortRange(efficacious_cuts, 0, size, function(a, b) return efficaciousBefore(a, b, size) end)

    -- double& bestObservedScore_ = thread_safe ? bestObservedScoreCopy : bestObservedScore;
    local bestObservedScore_ = stdmax(efficacious_cuts[0].first, self.bestObservedScore)
    if not thread_safe then self.bestObservedScore = bestObservedScore_ end
    local minScoreFactor_ = self.minScoreFactor
    local minScore = minScoreFactor_ * bestObservedScore_

    -- std::upper_bound(..., minScore, [](mscore, c) { return mscore > c.first; })
    local numefficacious
    do
        local lo, hi = 0, efficacious_cuts.n
        while lo < hi do
            local mid = math_floor((lo + hi) / 2)
            if minScore > efficacious_cuts[mid].first then
                hi = mid
            else
                lo = mid + 1
            end
        end
        numefficacious = lo
    end

    local lowerThreshold = math_floor(efficacious_cuts.n / 20)
    local upperThreshold = efficacious_cuts.n - 1

    if numefficacious <= lowerThreshold then
        numefficacious = math_max(math_floor(efficacious_cuts.n / 2), 1)
        minScoreFactor_ = efficacious_cuts[numefficacious - 1].first / bestObservedScore_
    elseif numefficacious > upperThreshold then
        minScoreFactor_ = efficacious_cuts[upperThreshold].first / bestObservedScore_
    end
    if not thread_safe then self.minScoreFactor = minScoreFactor_ end

    vecResize(efficacious_cuts, numefficacious)

    local orignumcuts = cutset:numCuts()
    local origselectednnz = cutset.ARindex_.n
    local selectednnz = origselectednnz

    for e = 0, efficacious_cuts.n - 1 do
        if e % 16 == 15 then H.tick() end -- (the port's yield point)
        local p = efficacious_cuts[e]
        local discard = false
        local maxpar = 0.1
        for i = 0, cutset.cutindices.n - 1 do
            if cutset.cutpools[i] == self.index_ then
                if self:getParallelism(cutset.cutindices[i], p.second) > maxpar then
                    discard = true
                    break
                end
            else
                -- Warning: This assumes the cuts in the pool are not changing during,
                -- this query, i.e., the worker's pool and the global pool.
                -- Currently safe, but doesn't generalise to all designs.
                if self:getParallelism(p.second, cutset.cutindices[i], cutpools[cutset.cutpools[i]]) > maxpar then
                    discard = true
                    break
                end
            end
        end

        if not discard then
            self.numLps_[p.second] = self.numLps_[p.second] + 1
            if not thread_safe then
                ageDistribution[ages_[p.second]] = ageDistribution[ages_[p.second]] - 1
                self.numLpCuts = self.numLpCuts + 1
                if matrix_:columnsLinked(p.second) then
                    propRows:erase(ages_[p.second], p.second)
                    propRows:emplace(-1, p.second)
                end
                ages_[p.second] = -1
            end
            vecPush(cutset.cutindices, p.second)
            vecPush(cutset.cutpools, self.index_)
            selectednnz = selectednnz + matrix_:getRowEnd(p.second) - matrix_:getRowStart(p.second)
        end
    end

    cutset:resize(selectednnz)

    local offset = origselectednnz
    for i = orignumcuts, cutset:numCuts() - 1 do
        cutset.ARstart_[i] = offset
        local cut = cutset.cutindices[i]
        local start = matrix_:getRowStart(cut)
        local end_ = matrix_:getRowEnd(cut)
        cutset.upper_[i] = rhs_[cut]

        for j = start, end_ - 1 do
            cutset.ARvalue_[offset] = ARvalue[j]
            cutset.ARindex_[offset] = ARindex[j]
            offset = offset + 1
        end
    end

    cutset.ARstart_[cutset:numCuts()] = offset
end

function HighsCutPool:separateLpCutsAfterRestart(cutset)
    -- should only be called after a restart with a fresh row matrix right now
    local matrix_ = self.matrix_
    local ages_ = self.ages_
    local numcuts = matrix_:getNumRows()

    vecResize(cutset.cutindices, numcuts)
    vecResize(cutset.cutpools, numcuts, self.index_)
    for i = 0, numcuts - 1 do cutset.cutindices[i] = i end -- std::iota
    cutset:resize(matrix_:nonzeroCapacity())

    local offset = 0
    local ARindex = matrix_:getARindex()
    local ARvalue = matrix_:getARvalue()
    for i = 0, cutset:numCuts() - 1 do
        self.ageDistribution[ages_[i]] = self.ageDistribution[ages_[i]] - 1
        self.numLpCuts = self.numLpCuts + 1
        if matrix_:columnsLinked(i) then
            self.propRows:erase(ages_[i], i)
            self.propRows:emplace(-1, i)
        end
        self.numLps_[i] = 1
        ages_[i] = -1
        cutset.ARstart_[i] = offset
        local cut = cutset.cutindices[i]
        local start = matrix_:getRowStart(cut)
        local end_ = matrix_:getRowEnd(cut)
        cutset.upper_[i] = self.rhs_[cut]

        for j = start, end_ - 1 do
            cutset.ARvalue_[offset] = ARvalue[j]
            cutset.ARindex_[offset] = ARindex[j]
            offset = offset + 1
        end
    end

    cutset.ARstart_[cutset:numCuts()] = offset
end

local function sortBufferBefore(a, b) return a.first < b.first end

-- HighsInt addCut(const HighsMipSolver& mipsolver, HighsInt* Rindex,
--                 double* Rvalue, HighsInt Rlen, double rhs,
--                 bool integral = false, bool propagate = true,
--                 bool extractCliques = true, bool isConflict = false)
-- Rindex and Rvalue are sorted in place, as in the C++.
function HighsCutPool:addCut(mipsolver, Rindex, Rvalue, Rlen, rhs, integral, propagate, extractCliques, isConflict)
    if integral == nil then integral = false end
    if propagate == nil then propagate = true end
    if extractCliques == nil then extractCliques = true end
    if isConflict == nil then isConflict = false end

    mipsolver.mipdata_.debugSolution:checkCut(Rindex, Rvalue, Rlen, rhs)

    -- sortBuffer.resize(Rlen), and sortBuffer[i] = std::make_pair(...): the
    -- pair tables of earlier calls are reused (the buffer is private to the
    -- pool and its pairs are only read in this function, every one written
    -- before it is read); a position without one gets a new table
    local sortBuffer = self.sortBuffer
    sortBuffer.n = Rlen

    -- compute 1/||a|| for the cut
    -- as it is only computed once
    local norm = 0.0
    local maxabscoef = 0.0
    for i = 0, Rlen - 1 do
        norm = norm + Rvalue[i] * Rvalue[i]
        maxabscoef = stdmax(maxabscoef, math_abs(Rvalue[i]))
        local pair = sortBuffer[i]
        if pair then
            pair.first, pair.second = Rindex[i], Rvalue[i]
        else
            sortBuffer[i] = { first = Rindex[i], second = Rvalue[i] }
        end
    end
    -- pdqsort_branchless by the column index
    H.pdqsort_branchless(sortBuffer, 0, Rlen, sortBufferBefore)
    for i = 0, Rlen - 1 do
        Rindex[i] = sortBuffer[i].first
        Rvalue[i] = sortBuffer[i].second
    end
    local hhi, hlo = compute_cut_hash(Rindex, Rvalue, maxabscoef, Rlen)
    local normalization = 1.0 / math_sqrt(norm)

    -- Warning: This global duplicate check assumes the global pool doesn't
    -- have cuts added or deleted during time when local pools can add a cut.
    if self ~= mipsolver.mipdata_:getCutPool() then
        if mipsolver.mipdata_:getCutPool():isDuplicate(hhi, hlo, normalization, Rindex, Rvalue, Rlen, rhs) then
            return -1
        end
    end
    if self:isDuplicate(hhi, hlo, normalization, Rindex, Rvalue, Rlen, rhs) then return -1 end

    if propagate then
        local newPropNzs = self.numPropNzs + Rlen

        -- A model without rows gives C++ 0 / 0 here, a NaN: std::max(NaN, lim)
        -- is NaN and both tests below are false (the row is propagated). The
        -- game's Lua does not compare a NaN reliably, so that case is kept
        -- apart: `denseLimit` false stands for the NaN.
        local numModelRow = mipsolver:numRow()
        local avgModelNzs = numModelRow ~= 0 and mipsolver:numNonzero() / numModelRow or 0
        local denseLimit = numModelRow ~= 0

        local newAvgPropNzs = newPropNzs / (self.numPropRows + 1)

        local alpha = 2.0
        if isConflict then
            -- for conflicts we allow an increased average propagation density
            if denseLimit and newAvgPropNzs > stdmax(alpha * avgModelNzs, self.minDensityLim) then
                propagate = false
            else
                self.numPropRows = self.numPropRows + 1
                self.numPropNzs = newPropNzs
            end
        else
            -- for cuts we do not want to accept any dense cuts and don't use the
            -- average but its actual length
            if denseLimit and Rlen >= stdmax(alpha * avgModelNzs, self.minDensityLim) then
                propagate = false
            else
                self.numPropRows = self.numPropRows + 1
                self.numPropNzs = newPropNzs
            end
        end
    end

    -- if we have more than twice the number of nonzeros of the model in use for
    -- propagation we stop propagating the rows with the highest age
    local propRowExcessNzs = self.numPropNzs - 2 * mipsolver:numNonzero()
    if propRowExcessNzs > 0 then
        local propRows = self.propRows
        -- auto it = propRows.rbegin(): it is the position, counting down
        local it = propRows:size() - 1

        while propRowExcessNzs > 0 and it >= 0 do
            local _, second = propRows:get(it)
            local len = self:getRowLength(second)
            propRowExcessNzs = propRowExcessNzs - len
            self.numPropNzs = self.numPropNzs - len
            self.numPropRows = self.numPropRows - 1
            it = it - 1
        end

        for i = propRows:size() - 1, it + 1, -1 do
            local _, row = propRows:get(i)
            self.matrix_:unlinkColumns(row)
            local propagationDomains = self.propagationDomains
            for k = 0, propagationDomains.n - 1 do propagationDomains[k]:cutDeleted(row, true) end
        end

        -- propRows.erase(it.base(), propRows.end())
        propRows:eraseFrom(it + 1)
    end

    -- if no such cut exists we append the new cut
    local rowindex = self.matrix_:addRow(Rindex, Rvalue, Rlen, propagate)
    vecPush(hashBucket(self.hashToCutMap, hhi, hlo, true), rowindex)

    if rowindex == self.rhs_.n then
        vecResize(self.rhs_, rowindex + 1)
        vecResize(self.ages_, rowindex + 1)
        vecResize(self.numLps_, rowindex + 1)
        vecResize(self.ageResetWhileLocked_, rowindex + 1)
        vecResize(self.hasSynced_, rowindex + 1, false)
        vecResize(self.rownormalization_, rowindex + 1)
        vecResize(self.maxabscoef_, rowindex + 1)
        vecResize(self.rowintegral, rowindex + 1, false)
    end

    -- set the right hand side and reset the age
    self.rhs_[rowindex] = rhs
    self.ages_[rowindex] = math_max(0, self.agelim_ - 5)
    self.ageDistribution[self.ages_[rowindex]] = self.ageDistribution[self.ages_[rowindex]] + 1
    self.rowintegral[rowindex] = integral
    self.numLps_[rowindex] = 0
    self.ageResetWhileLocked_[rowindex] = 0
    self.hasSynced_[rowindex] = false
    if propagate then self.propRows:emplace(self.ages_[rowindex], rowindex) end

    self.rownormalization_[rowindex] = normalization
    self.maxabscoef_[rowindex] = maxabscoef

    local propagationDomains = self.propagationDomains
    for k = 0, propagationDomains.n - 1 do propagationDomains[k]:cutAdded(rowindex, propagate) end
    H.tick() -- (the port's yield point)

    if extractCliques and self == mipsolver.mipdata_:getCutPool() then
        -- if this is the global cutpool extract cliques from the cut
        if Rlen <= 100 then
            mipsolver.mipdata_.cliquetable:extractCliquesFromCut(mipsolver, Rindex, Rvalue, Rlen, rhs)
        end
    end

    return rowindex
end

function HighsCutPool:addPropagationDomain(domain) vecPush(self.propagationDomains, domain) end

function HighsCutPool:removePropagationDomain(domain)
    local propagationDomains = self.propagationDomains
    for k = propagationDomains.n - 1, 0, -1 do
        if propagationDomains[k] == domain then
            -- propagationDomains.erase(propagationDomains.begin() + k)
            for q = k, propagationDomains.n - 2 do propagationDomains[q] = propagationDomains[q + 1] end
            H.vecPop(propagationDomains)
            return
        end
    end
end

function HighsCutPool:setAgeLimit(agelim)
    self.agelim_ = agelim
    vecResize(self.ageDistribution, math_max(self.agelim_, 1) + 1)
end

function HighsCutPool:increaseNumLps(cut, n) self.numLps_[cut] = self.numLps_[cut] + n end

function HighsCutPool:cutIsIntegral(cut) return self.rowintegral[cut] end

function HighsCutPool:getNumCuts() return self.matrix_:getNumRows() - self.matrix_:getNumDelRows() end

function HighsCutPool:getNumAvailableCuts() return self:getNumCuts() - self.numLpCuts end

function HighsCutPool:getMaxAbsCutCoef(cut) return self.maxabscoef_[cut] end

function HighsCutPool:getRowNormalization(cut) return self.rownormalization_[cut] end

function HighsCutPool:getRowLength(row) return self.matrix_:getRowEnd(row) - self.matrix_:getRowStart(row) end

-- void getCut(HighsInt cut, HighsInt& cutlen, const HighsInt*& cutinds, const double*& cutvals) const
-- returns cutlen, cutinds, cutvals, offset (see the head of the file)
function HighsCutPool:getCut(cut)
    local start = self.matrix_:getRowStart(cut)
    local cutlen = self.matrix_:getRowEnd(cut) - start
    return cutlen, self.matrix_:getARindex(), self.matrix_:getARvalue(), start
end

function HighsCutPool:syncCutPool(mipsolver, syncpool)
    local cutIndexEnd = self.matrix_:getNumRows()
    local idxs = vec()
    local vals = vec()

    for i = 0, cutIndexEnd - 1 do
        -- Only sync cuts in the LP that are not already synced
        if (self.numLps_[i] > 0 or self.ageResetWhileLocked_[i] == 1) and not self.hasSynced_[i] then
            local Rlen, Rindex, Rvalue, offset = self:getCut(i)
            -- copy cut into something mutable (addCut reorders so can't take const)
            H.vecAssign(idxs, Rlen, 0)
            H.vecAssign(vals, Rlen, 0)
            for k = 0, Rlen - 1 do
                idxs[k] = Rindex[offset + k]
                vals[k] = Rvalue[offset + k]
            end
            syncpool:addCut(mipsolver, idxs, vals, Rlen, self.rhs_[i], self.rowintegral[i])
            self.hasSynced_[i] = true
        end
    end
end
