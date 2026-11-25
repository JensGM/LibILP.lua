-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsRedcostFixing.cpp and HighsRedcostFixing.h, HiGHS 1.16.0. MIT licence.
--
-- Reduced cost fixing using the current cutoff bound, and the lurking bounds
-- found from the root reduced costs.
--
-- Differences in form:
--   - std::multimap<double, HighsInt> is a vector of pairs { first = , second = }
--     sorted by first, equal keys in the order of insertion (as a multimap
--     keeps them); an iterator is a position in it.
--   - getLurkingBounds returns a vector of { first = cutoff bound, second = HighsDomainChange }.
--   - propagateRedCost is static: HighsRedcostFixing.propagateRedCost(mipsolver, ...).
local H = LibILP.highs

local vec, vecPush, vecResize = H.vec, H.vecPush, H.vecResize
local HighsCDouble = H.HighsCDouble
local HighsDomainChange = H.HighsDomainChange
local kHighsInf = H.kHighsInf
local math_abs, math_min, math_floor, math_frexp = math.abs, math.min, math.floor, math.frexp
local stdmax, stdmin = H.stdmax, H.stdmin
local setmetatable = setmetatable

-- enum class HighsBoundType { kLower, kUpper } (mip/HighsDomainChange.lua)
local kLower = 0
local kUpper = 1

local function Reason_unspecified()
    local HighsDomain = H.HighsDomain
    if HighsDomain == nil then H.notPorted("HighsDomain::Reason") end
    return HighsDomain.Reason.unspecified()
end

-- static_cast<HighsInt>(x) / static_cast<int64_t>(x): truncation towards zero
local function trunc(x)
    if x >= 0 then return math_floor(x) end
    return -math_floor(-x)
end

--------------------------------------------------------------------------
-- std::multimap<double, HighsInt>
--------------------------------------------------------------------------
local function mm_new() return { n = 0 } end

-- first position whose key is not less than key
-- (mid is lo + floor((hi - lo) / 2), with the floor of the whole number d written d - d % 2)
local function mm_lower_bound(m, key)
    local lo, hi = 0, m.n
    while lo < hi do
        local d = hi - lo
        local mid = lo + (d - d % 2) / 2
        if m[mid].first < key then lo = mid + 1 else hi = mid end
    end
    return lo
end

-- first position whose key is greater than key
local function mm_upper_bound(m, key)
    local lo, hi = 0, m.n
    while lo < hi do
        local d = hi - lo
        local mid = lo + (d - d % 2) / 2
        if key < m[mid].first then hi = mid else lo = mid + 1 end
    end
    return lo
end

local function mm_insert_at(m, pos, first, second)
    for i = m.n, pos + 1, -1 do m[i] = m[i - 1] end
    m[pos] = { first = first, second = second }
    m.n = m.n + 1
    return pos
end

-- emplace(key, value): after the elements with an equal key
local function mm_emplace(m, first, second) return mm_insert_at(m, mm_upper_bound(m, first), first, second) end

-- emplace_hint(pos, key, value): as close as possible before pos
local function mm_emplace_hint(m, pos, first, second)
    local n = m.n
    if (pos == 0 or not (first < m[pos - 1].first)) and (pos == n or not (m[pos].first < first)) then
        return mm_insert_at(m, pos, first, second)
    end
    -- the hint is wrong: where emplace would put it (never the case in HiGHS's calls)
    return mm_insert_at(m, mm_lower_bound(m, first), first, second)
end

-- erase(first, last) for positions first <= last
local function mm_erase_range(m, first, last)
    local count = last - first
    if count <= 0 then return end
    local n = m.n
    for i = first, n - count - 1 do m[i] = m[i + count] end
    for i = n - count, n - 1 do m[i] = nil end
    m.n = n - count
end

local function mm_clear(m)
    for i = 0, m.n - 1 do m[i] = nil end
    m.n = 0
end

--------------------------------------------------------------------------
-- class HighsRedcostFixing
--------------------------------------------------------------------------
local HighsRedcostFixing = {}
HighsRedcostFixing.__index = HighsRedcostFixing
H.HighsRedcostFixing = HighsRedcostFixing

function HighsRedcostFixing.new()
    return setmetatable({ lurkingColUpper = vec(), lurkingColLower = vec() }, HighsRedcostFixing)
end

-- the copy constructor and the copy assignment
function HighsRedcostFixing:assign(other)
    local function copyMaps(maps)
        local result = vec()
        for i = 0, maps.n - 1 do
            local m = mm_new()
            for k = 0, maps[i].n - 1 do m[k] = { first = maps[i][k].first, second = maps[i][k].second } end
            m.n = maps[i].n
            vecPush(result, m)
        end
        return result
    end
    self.lurkingColUpper = copyMaps(other.lurkingColUpper)
    self.lurkingColLower = copyMaps(other.lurkingColLower)
    return self
end

function HighsRedcostFixing:copy() return HighsRedcostFixing.new():assign(self) end

function HighsRedcostFixing:getLurkingBounds(mipsolver, globaldom)
    local domchgs = vec()
    if self.lurkingColLower.n == 0 then return domchgs end

    local integral_cols = mipsolver.mipdata_.integral_cols
    for k = 0, integral_cols.n - 1 do
        local col = integral_cols[k]
        local lurkingLower = self.lurkingColLower[col]
        for p = 0, lurkingLower.n - 1 do
            local lower = lurkingLower[p]
            if lower.second > globaldom.col_lower_[col] then
                vecPush(domchgs, { first = lower.first, second = HighsDomainChange.new(lower.second, col, kLower) })
            end
        end

        local lurkingUpper = self.lurkingColUpper[col]
        for p = 0, lurkingUpper.n - 1 do
            local upper = lurkingUpper[p]
            if upper.second < globaldom.col_upper_[col] then
                vecPush(domchgs, { first = upper.first, second = HighsDomainChange.new(upper.second, col, kUpper) })
            end
        end
    end

    return domchgs
end

function HighsRedcostFixing:propagateRootRedcost(mipsolver)
    if self.lurkingColLower.n == 0 then return end

    local mipdata = mipsolver.mipdata_
    local integral_cols = mipdata.integral_cols
    for k = 0, integral_cols.n - 1 do
        local col = integral_cols[k]
        local lurkingLower = self.lurkingColLower[col]
        local lurkingUpper = self.lurkingColUpper[col]
        mm_erase_range(lurkingLower, 0, mm_upper_bound(lurkingLower, mipdata.lower_bound))
        mm_erase_range(lurkingUpper, 0, mm_upper_bound(lurkingUpper, mipdata.lower_bound))

        for it = mm_lower_bound(lurkingLower, mipdata.upper_limit), lurkingLower.n - 1 do
            if lurkingLower[it].second > mipdata:getDomain().col_lower_[col] then
                mipdata:getDomain():changeBound(kLower, col, lurkingLower[it].second, Reason_unspecified())
                if mipdata:getDomain():infeasible() then return end
            end
        end

        for it = mm_lower_bound(lurkingUpper, mipdata.upper_limit), lurkingUpper.n - 1 do
            if lurkingUpper[it].second < mipdata:getDomain().col_upper_[col] then
                mipdata:getDomain():changeBound(kUpper, col, lurkingUpper[it].second, Reason_unspecified())
                if mipdata:getDomain():infeasible() then return end
            end
        end
    end

    mipdata:getDomain():propagate()
end

-- static void propagateRedCost(const HighsMipSolver& mipsolver, HighsDomain& localdomain,
--     HighsDomain& globaldom, const HighsLpRelaxation& lp, HighsConflictPool& conflictpool,
--     HighsPseudocost& pseudocost, double upper_limit)
function HighsRedcostFixing.propagateRedCost(mipsolver, localdomain, globaldom, lp, conflictpool, pseudocost,
                                             upper_limit)
    local mipdata = mipsolver.mipdata_
    local lpredcost = lp:getSolution().col_dual
    local lpobjective = lp:getObjective()
    local gap = HighsCDouble.new(upper_limit) - lpobjective
    -- the comparisons with gap are those of double(gap)
    local gapd = gap:double()

    local tolerance = stdmax(10 * mipdata.feastol, mipdata.epsilon * gapd)

    local boundChanges = vec()
    local integral_cols = mipdata.integral_cols
    for k = 0, integral_cols.n - 1 do
        if k % 16 == 15 then H.tick() end -- (the port's yield point)
        local col = integral_cols[k]
        -- lpobj + (col - bnd) * redcost <= cutoffbound
        -- (col - bnd) * redcost <= gap
        -- redcost * col <= gap + redcost * bnd
        --   case bnd is upper bound  => redcost < 0 :
        --      col >= gap/redcost + ub
        --      <=> redcost < gap / (lb - ub)
        --   case bnd is lower bound  => redcost > 0 :
        --      col <= gap/redcost + lb
        --      <=> redcost > gap / (ub - lb)
        if localdomain.col_upper_[col] ~= localdomain.col_lower_[col] and math_abs(lpredcost[col]) > tolerance then
            local maxIncrease = lpredcost[col] * (localdomain.col_upper_[col] - localdomain.col_lower_[col])
            if maxIncrease > gapd then
                local newub = HighsCDouble.floor(gap / lpredcost[col] + localdomain.col_lower_[col] + mipdata.feastol):double()
                if newub < localdomain.col_upper_[col] then
                    if globaldom:isBinary(col) then
                        vecPush(boundChanges, HighsDomainChange.new(newub, col, kUpper))
                    else
                        localdomain:changeBound(kUpper, col, newub, Reason_unspecified())
                        if localdomain:infeasible() then return end
                    end
                end
            elseif maxIncrease < -gapd then
                local newlb = HighsCDouble.ceil(gap / lpredcost[col] + localdomain.col_upper_[col] - mipdata.feastol):double()

                if newlb > localdomain.col_lower_[col] then
                    if globaldom:isBinary(col) then
                        vecPush(boundChanges, HighsDomainChange.new(newlb, col, kLower))
                    else
                        localdomain:changeBound(kLower, col, newlb, Reason_unspecified())
                        if localdomain:infeasible() then return end
                    end
                end
            end
        end
    end

    if boundChanges.n ~= 0 then
        local inds = vec()
        local vals = vec()
        local rhs

        local proven = false
        if boundChanges.n <= 100 then
            proven, rhs = lp:computeDualProof(globaldom, upper_limit, inds, vals, false)
        end
        if proven then
            local addedConstraints = false

            local oldNumConflicts = conflictpool:getNumConflicts()
            for i = 0, boundChanges.n - 1 do
                H.tick() -- (the port's yield point)
                local domchg = boundChanges[i]
                if not localdomain:isActive(domchg) then
                    localdomain:conflictAnalyzeReconvergence(domchg, inds, vals, inds.n, rhs, conflictpool, globaldom,
                        pseudocost)
                end
            end
            addedConstraints = conflictpool:getNumConflicts() ~= oldNumConflicts

            if addedConstraints then
                localdomain:propagate()
                if localdomain:infeasible() then return end

                -- boundChanges.erase(std::remove_if(..., localdomain.isActive(domchg)), boundChanges.end())
                local kept = 0
                for i = 0, boundChanges.n - 1 do
                    local domchg = boundChanges[i]
                    if not localdomain:isActive(domchg) then
                        boundChanges[kept] = domchg
                        kept = kept + 1
                    end
                end
                vecResize(boundChanges, kept)
            end

            if boundChanges.n ~= 0 then
                for i = 0, boundChanges.n - 1 do
                    localdomain:changeBound(boundChanges[i], Reason_unspecified())
                    if localdomain:infeasible() then break end
                end

                if not localdomain:infeasible() then localdomain:propagate() end
            end
        else
            for i = 0, boundChanges.n - 1 do
                localdomain:changeBound(boundChanges[i], Reason_unspecified())
                if localdomain:infeasible() then break end
            end

            if not localdomain:infeasible() then localdomain:propagate() end
        end
    end
end

-- void addRootRedcost(const HighsMipSolver& mipsolver, const std::vector<double>& lpredcost, double lpobjective)
function HighsRedcostFixing:addRootRedcost(mipsolver, lpredcost, lpobjective)
    local numCol = mipsolver:numCol()
    -- lurkingColLower.resize(mipsolver.numCol()); lurkingColUpper.resize(mipsolver.numCol());
    for i = self.lurkingColLower.n, numCol - 1 do self.lurkingColLower[i] = mm_new() end
    self.lurkingColLower.n = numCol
    for i = self.lurkingColUpper.n, numCol - 1 do self.lurkingColUpper[i] = mm_new() end
    self.lurkingColUpper.n = numCol

    local mipdata = mipsolver.mipdata_
    -- Provided domains won't be used (only used for dual proof)
    mipdata:getLp():computeBasicDegenerateDuals(mipdata.feastol, mipdata:getDomain(), mipdata:getDomain(),
        mipdata:getConflictPool(), mipdata:getPseudoCost(), false)

    -- Compute maximum number of steps per column with large domain
    -- max_steps = 2 ** k, k = max(5, min(10 ,round(log(|D| / 10)))),
    -- D = {col : integral_cols | (ub - lb) >= 512}
    -- This is to avoid doing 2**10 steps when there's many unbounded columns
    local integral_cols = mipdata.integral_cols
    local numRedcostLargeDomainCols = 0
    for k = 0, integral_cols.n - 1 do
        local col = integral_cols[k]
        if (mipdata:getDomain().col_upper_[col] - mipdata:getDomain().col_lower_[col]) >= 512 and
            math_abs(lpredcost[col]) > mipdata.feastol then
            numRedcostLargeDomainCols = numRedcostLargeDomainCols + 1
        end
    end
    local maxNumStepsExp = 10
    -- std::frexp(numRedcostLargeDomainCols / 10, &expshift): an integer division
    local _, expshift = math_frexp(math_floor(numRedcostLargeDomainCols / 10))
    if expshift > 5 then
        expshift = math_min(expshift, maxNumStepsExp)
        maxNumStepsExp = maxNumStepsExp - expshift + 5
    end
    local maxNumSteps = 2 ^ maxNumStepsExp

    -- bounds whose absolute value is at least this are not handled: they
    -- cannot be cast to HighsInt (kHighsIInf) or, for 64-bit HighsInt, leave
    -- no room for the integer arithmetic in findLurkingBounds and are not
    -- exact integers in double precision (kHighsInvMacheps)
    local kHighsIInf = H.kHighsIInf
    local maxBound = stdmin(kHighsIInf, H.kHighsInvMacheps)

    -- lambda for finding lurking bounds
    --
    -- The order of the stored bounds: in each of lurkingColUpper[col] (filled with
    -- direction 1) and lurkingColLower[col] (direction -1), direction * second
    -- increases strictly from one entry to the next. It holds for an empty map and
    -- for the one entry left by the infinite case. propagateRootRedcost only erases
    -- a first part. Here an entry (c, b) is stored only if every entry from pos on
    -- has direction * second >= direction * (b + step) > direction * b (step has
    -- the sign of direction), and every entry before it with direction * second >=
    -- direction * b is then erased. So the order holds after every change.
    local function findLurkingBounds(col, direction, inputBound, inputOtherBound, lpObjective, redCost, maxNumSteps,
                                     maxNumStepsExp, lurkingBounds, otherLurkingBounds)
        -- bounds whose absolute value is at least maxBound cannot be handled
        if math_abs(inputBound) >= maxBound then return end
        local bound = trunc(inputBound)

        if direction * redCost == kHighsInf then
            mm_clear(lurkingBounds)
            mm_clear(otherLurkingBounds)
            mm_emplace(lurkingBounds, -kHighsInf, bound)
            return
        end

        local lastBound
        if direction * inputOtherBound >= maxBound then
            -- other bound cannot be handled, treat it as infinite
            lastBound = bound + direction * maxNumSteps
            -- keep the lurking bounds in the range of HighsInt
            lastBound = direction * math_min(direction * lastBound, kHighsIInf)
        else
            lastBound = trunc(inputOtherBound) - direction
        end
        local step = 1
        local range = direction * (lastBound - bound)
        -- (range + maxNumSteps - 1) >> maxNumStepsExp
        if range > maxNumSteps then step = math_floor((range + maxNumSteps - 1) / 2 ^ maxNumStepsExp) end
        local shift = direction * (1 - 10 * mipdata.feastol)
        step = step * direction

        local lurkingBound = bound
        while direction * lurkingBound <= direction * lastBound do
            H.tick() -- (the port's yield point)
            local fracBound = lurkingBound - bound + shift
            local requiredCutoffBound = fracBound * redCost + lpObjective
            if not (requiredCutoffBound < mipdata.lower_bound + mipdata.feastol) then
                -- check if we already have a better lurking bound stored
                -- (the C++ tests every entry from pos on and stops at the first that fails;
                -- by the order of the stored bounds, see below, the entry at pos decides)
                local pos = mm_lower_bound(lurkingBounds, requiredCutoffBound)
                local useful = pos == lurkingBounds.n or
                    direction * lurkingBounds[pos].second >= direction * (lurkingBound + step)
                if useful then
                    -- we have no better lurking bound stored; store this lurking bound
                    -- and check if it dominates one that is already stored
                    local it = mm_emplace_hint(lurkingBounds, pos, requiredCutoffBound, lurkingBound)

                    -- (the C++ erases, from begin() to it, every entry whose bound is at
                    -- least lurkingBound in direction; by the order of the stored bounds
                    -- these entries are the last ones before it, erased here at once)
                    local i = it
                    while i > 0 and direction * lurkingBounds[i - 1].second >= direction * lurkingBound do i = i - 1 end
                    mm_erase_range(lurkingBounds, i, it)
                end
            end
            lurkingBound = lurkingBound + step
        end
    end

    for k = 0, integral_cols.n - 1 do
        if k % 8 == 7 then H.tick() end -- (the port's yield point)
        local col = integral_cols[k]
        local lb = mipdata:getDomain().col_lower_[col]
        local ub = mipdata:getDomain().col_upper_[col]

        if lpredcost[col] > mipdata.feastol then
            -- col <= (cutoffbound - lpobj)/redcost + lb
            -- so for lurkub = lb to ub - 1 we can compute the necessary cutoff
            -- bound to reach this bound which is:
            --  lurkub = (cutoffbound - lpobj)/redcost + lb
            --  cutoffbound = (lurkub - lb) * redcost + lpobj
            findLurkingBounds(col, 1, lb, ub, lpobjective, lpredcost[col], maxNumSteps, maxNumStepsExp,
                self.lurkingColUpper[col], self.lurkingColLower[col])
        elseif lpredcost[col] < -mipdata.feastol then
            -- col >= (cutoffbound - lpobj)/redcost + ub
            -- so for lurklb = lb + 1 to ub we can compute the necessary cutoff
            -- bound to reach this bound which is:
            --  lurklb = (cutoffbound - lpobj)/redcost + ub
            --  cutoffbound = (lurklb - ub) * redcost + lpobj
            findLurkingBounds(col, -1, ub, lb, lpobjective, lpredcost[col], maxNumSteps, maxNumStepsExp,
                self.lurkingColLower[col], self.lurkingColUpper[col])
        end
    end
end
