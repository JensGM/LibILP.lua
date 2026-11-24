-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: the port's own check of two classes of the MIP search that
-- can be checked alone, each against a plain second implementation.
--
--   (a) HighsNodeQueue (mip/HighsNodeQueue.lua) against a queue kept as Lua
--       lists, the order of HighsNodeQueue.cpp's red-black trees and sets
--       computed directly from their keys;
--   (b) HighsPseudocost (mip/HighsPseudocost.lua) against the formulas of
--       HighsPseudocost.h computed from plain sums.
--
-- Both run random sequences of the operations. The only part of the MIP
-- solver they need is a table shaped like HighsMipSolver with the members
-- the two classes read (numCol(), options_mip_.mip_pscost_minreliable,
-- pscostinit) and, for pruneInfeasibleNodes, a table shaped like HighsDomain
-- (infeasible(), getDomainChangeStack(), col_lower_, col_upper_,
-- changeBound(), propagate()).
local H = dofile("tests/load.lua")()
dofile("tests/load.lua")("mip/HighsDomainChange", "mip/HighsPseudocost", "mip/HighsNodeQueue")

local vec, vecPush = H.vec, H.vecPush
local kHighsInf = H.kHighsInf
local kLower, kUpper = 0, 1

-- A small generator of our own, so that the sequences are the same on every run
-- and nothing else that uses math.random is disturbed.
local function Rng(seed)
    local state = seed
    local rng = {}
    function rng.int(n) -- 0 .. n - 1
        state = (state * 1103515245 + 12345) % 2147483648
        return math.floor(state / 65536) % n
    end
    function rng.real(a, b) return a + (b - a) * rng.int(1000000) / 1000000 end
    return rng
end

-- the mipsolver-shaped table: exactly what HighsPseudocost's constructor reads
local function mipsolverShaped(numCol, minreliable)
    return {
        numCol = function() return numCol end,
        options_mip_ = { mip_pscost_minreliable = minreliable },
        pscostinit = nil,
    }
end

--------------------------------------------------------------------------
-- (a) HighsNodeQueue
--------------------------------------------------------------------------

-- The plain queue. Every open node has its slot (the index HighsNodeQueue
-- gives it: the smallest free slot, else the next new one).
local function PlainQueue(numCol)
    local q = { slots = {}, nslots = 0, free = {}, optimality_limit = kHighsInf }

    local function weight(node) return 2 ^ (1 - node.depth) end

    function q.emplace(domchgs, lb, est, depth)
        local slot
        local best
        for s in pairs(q.free) do if best == nil or s < best then best = s end end
        if best then
            slot = best
            q.free[best] = nil
        else
            slot = q.nslots
            q.nslots = q.nslots + 1
        end
        local node = { slot = slot, domchgs = domchgs, lb = lb, est = est, depth = depth, size = domchgs.n }
        q.slots[slot] = node
        if lb > q.optimality_limit then
            node.est = kHighsInf
            node.suboptimal = true
            return weight(node)
        end
        return 0
    end

    function q.remove(slot)
        q.slots[slot] = nil
        q.free[slot] = true
    end

    local function each(fn)
        local list = {}
        for _, node in pairs(q.slots) do list[#list + 1] = node end
        table.sort(list, function(a, b) return a.slot < b.slot end)
        for _, node in ipairs(list) do fn(node) end
    end
    q.each = each

    -- lexicographic comparison of two lists of numbers
    local function less(a, b)
        for i = 1, #a do
            if a[i] < b[i] then return true end
            if b[i] < a[i] then return false end
        end
        return false
    end

    local function minBy(key)
        local best, bestKey
        each(function(node)
            if not node.suboptimal then
                local k = key(node)
                if best == nil or less(k, bestKey) then best, bestKey = node, k end
            end
        end)
        return best
    end

    function q.bestNode() return minBy(function(n) return { 0.5 * n.lb + 0.5 * n.est, -n.size, n.slot } end) end

    function q.bestBoundNode() return minBy(function(n) return { n.lb, n.size, n.est, n.slot } end) end

    function q.prune(slot)
        local node = q.slots[slot]
        local w = node.suboptimal and 0 or weight(node)
        q.remove(slot)
        return w
    end

    function q.performBounding(upper_limit)
        local any = false
        each(function(node) if not node.suboptimal then any = true end end)
        if not any then return 0 end
        local w = 0
        each(function(node)
            if not node.suboptimal and node.lb >= upper_limit then w = w + q.prune(node.slot) end
        end)
        if q.optimality_limit < upper_limit then
            each(function(node)
                if not node.suboptimal and node.lb >= q.optimality_limit then
                    w = w + weight(node)
                    node.est = kHighsInf
                    node.suboptimal = true
                end
            end)
        end
        each(function(node)
            if node.suboptimal and node.lb >= upper_limit then q.remove(node.slot) end
        end)
        return w
    end

    function q.bestLowerBound()
        local lb = kHighsInf
        each(function(node) if node.lb < lb then lb = node.lb end end)
        return lb
    end

    function q.numNodes()
        local n = 0
        each(function() n = n + 1 end)
        return n
    end

    function q.numActiveNodes()
        local n = 0
        each(function(node) if not node.suboptimal then n = n + 1 end end)
        return n
    end

    -- the entries (val, slot) of the set of a column: distinct pairs, as in a std::set
    function q.entries(col, boundtype)
        local seen, list = {}, {}
        each(function(node)
            for i = 0, node.domchgs.n - 1 do
                local d = node.domchgs[i]
                if d.column == col and d.boundtype == boundtype then
                    local key = d.boundval .. "/" .. node.slot
                    if not seen[key] then
                        seen[key] = true
                        list[#list + 1] = { val = d.boundval, slot = node.slot }
                    end
                end
            end
        end)
        return list
    end

    function q.numNodesUp(col, val)
        local n = 0
        for _, e in ipairs(q.entries(col, kLower)) do if val == nil or e.val > val then n = n + 1 end end
        return n
    end

    function q.numNodesDown(col, val)
        local n = 0
        for _, e in ipairs(q.entries(col, kUpper)) do if val == nil or e.val < val then n = n + 1 end end
        return n
    end

    function q.pruneInfeasibleNodes(dom, feastol)
        local w = 0
        repeat
            if dom.infeasible_ then break end
            local numchgs = dom.stack.n
            for i = 0, numCol - 1 do
                local del = {}
                for _, e in ipairs(q.entries(i, kLower)) do
                    if e.val >= dom.col_upper_[i] + feastol then del[e.slot] = true end
                end
                for _, e in ipairs(q.entries(i, kUpper)) do
                    if e.val <= dom.col_lower_[i] - feastol then del[e.slot] = true end
                end
                local slots = {}
                for s in pairs(del) do slots[#slots + 1] = s end
                table.sort(slots)
                for _, s in ipairs(slots) do
                    if not q.slots[s].suboptimal then w = w + 2 ^ (1 - q.slots[s].depth) end
                    q.remove(s)
                end
            end
            local numopen = q.numNodes()
            if numopen == 0 then break end
            for i = 0, numCol - 1 do
                local ups = q.entries(i, kLower)
                if #ups == numopen then
                    local m = kHighsInf
                    for _, e in ipairs(ups) do m = math.min(m, e.val) end
                    if m > dom.col_lower_[i] then
                        dom:changeBound(kLower, i, m)
                        if dom.infeasible_ then break end
                    end
                end
                local downs = q.entries(i, kUpper)
                if #downs == numopen then
                    local m = -kHighsInf
                    for _, e in ipairs(downs) do m = math.max(m, e.val) end
                    if m < dom.col_upper_[i] then
                        dom:changeBound(kUpper, i, m)
                        if dom.infeasible_ then break end
                    end
                end
            end
            dom:propagate()
        until numchgs == dom.stack.n
        return w
    end

    return q
end

-- The HighsDomain-shaped table, global bounds [lo, up] on every column.
local function DomainShaped(numCol, lo, up)
    local dom = { col_lower_ = H.vecNew(numCol, lo), col_upper_ = H.vecNew(numCol, up), stack = vec(), infeasible_ = false }
    function dom:infeasible() return self.infeasible_ end
    function dom:getDomainChangeStack() return self.stack end
    -- changeBound(HighsBoundType boundtype, HighsInt col, double boundval, Reason reason)
    function dom:changeBound(boundtype, col, boundval)
        if boundtype == kLower then self.col_lower_[col] = boundval else self.col_upper_[col] = boundval end
        vecPush(self.stack, H.HighsDomainChange.new(boundval, col, boundtype))
        if self.col_lower_[col] > self.col_upper_[col] then self.infeasible_ = true end
    end
    function dom:propagate() return true end
    function dom:copy()
        local other = DomainShaped(numCol, lo, up)
        for i = 0, numCol - 1 do
            other.col_lower_[i], other.col_upper_[i] = self.col_lower_[i], self.col_upper_[i]
        end
        for i = 0, self.stack.n - 1 do vecPush(other.stack, self.stack[i]) end
        other.infeasible_ = self.infeasible_
        return other
    end
    return dom
end

-- pruneInfeasibleNodes reads HighsDomain::Reason::unspecified(); without the
-- HighsDomain class loaded, a stand-in for that one function is put there
-- while the case runs, and taken away after.
local function withReason(fn)
    local had = rawget(H, "HighsDomain")
    if not had then H.HighsDomain = { Reason = { unspecified = function() return { type = -1, index = 0 } end } } end
    local ok, problem = pcall(fn)
    if not had then H.HighsDomain = nil end
    if not ok then error(problem, 0) end
end

local function sameNode(node, ref)
    if ref == nil then return node == nil end
    return node ~= nil and node.domchgstack == ref.domchgs and node.lower_bound == ref.lb and node.estimate == ref.est
        and node.depth == ref.depth
end

local function runNodeQueue(seed, numCol, steps, withLimit)
    local rng = Rng(seed)
    local nq = H.HighsNodeQueue.new()
    nq:setNumCol(numCol)
    local ref = PlainQueue(numCol)
    if withLimit then
        nq:setOptimalityLimit(5.0)
        ref.optimality_limit = 5.0
    end
    local dom = DomainShaped(numCol, -10, 10)
    local refdom = dom:copy()

    local function agree(what)
        REQUIRE(nq:numNodes() == ref.numNodes(), what .. ": numNodes")
        REQUIRE(nq:numActiveNodes() == ref.numActiveNodes(), what .. ": numActiveNodes")
        REQUIRE(nq:empty() == (ref.numActiveNodes() == 0), what .. ": empty")
        REQUIRE(nq:getBestLowerBound() == ref.bestLowerBound(), what .. ": getBestLowerBound")
        for col = 0, numCol - 1 do
            REQUIRE(nq:numNodesUp(col) == ref.numNodesUp(col), what .. ": numNodesUp " .. col)
            REQUIRE(nq:numNodesDown(col) == ref.numNodesDown(col), what .. ": numNodesDown " .. col)
            local val = rng.int(21) - 10
            REQUIRE(nq:numNodesUp(col, val) == ref.numNodesUp(col, val), what .. ": numNodesUp(col, val)")
            REQUIRE(nq:numNodesDown(col, val) == ref.numNodesDown(col, val), what .. ": numNodesDown(col, val)")
            REQUIRE(nq:getUpNodes(col):size() == #ref.entries(col, kLower), what .. ": getUpNodes")
        end
        for i = 0, numCol - 1 do
            REQUIRE(dom.col_lower_[i] == refdom.col_lower_[i] and dom.col_upper_[i] == refdom.col_upper_[i],
                what .. ": global bounds")
        end
    end

    for step = 1, steps do
        local op = rng.int(100)
        if op < 45 or ref.numNodes() == 0 then
            -- emplaceNode: a reduced stack, at most one change per column and bound type
            local domchgs = vec()
            local used = {}
            local nchg = rng.int(numCol + 1)
            for _ = 1, nchg do
                local col = rng.int(numCol)
                local boundtype = rng.int(2)
                if not used[col * 2 + boundtype] then
                    used[col * 2 + boundtype] = true
                    local val = rng.int(13) - 6
                    vecPush(domchgs, H.HighsDomainChange.new(val, col, boundtype))
                end
            end
            local lb = rng.int(10) - 2 + (rng.int(2) == 0 and 0.5 or 0)
            local est = lb + rng.int(5)
            local depth = 1 + rng.int(12)
            local w = nq:emplaceNode(domchgs, vec(), lb, est, depth)
            local wref = ref.emplace(domchgs, lb, est, depth)
            REQUIRE(w == wref, "emplaceNode: tree weight")
            agree("emplaceNode")
        elseif op < 60 then
            if ref.numActiveNodes() > 0 then
                local expected = ref.bestNode()
                local node = nq:popBestNode()
                REQUIRE(sameNode(node, expected), "popBestNode: the node")
                ref.remove(expected.slot)
                agree("popBestNode")
            end
        elseif op < 72 then
            if ref.numActiveNodes() > 0 then
                local expected = ref.bestBoundNode()
                local node = nq:popBestBoundNode()
                REQUIRE(sameNode(node, expected), "popBestBoundNode: the node")
                ref.remove(expected.slot)
                agree("popBestBoundNode")
            end
        elseif op < 82 then
            -- pruneNode of a random open node
            local slots = {}
            ref.each(function(node) slots[#slots + 1] = node.slot end)
            local slot = slots[1 + rng.int(#slots)]
            REQUIRE(nq:pruneNode(slot) == ref.prune(slot), "pruneNode: tree weight")
            agree("pruneNode")
        elseif op < 92 then
            local upper_limit = rng.int(12) - 1
            REQUIRE(nq:performBounding(upper_limit) == ref.performBounding(upper_limit), "performBounding: tree weight")
            agree("performBounding")
        else
            -- random global domain changes, then pruneInfeasibleNodes
            if not dom.infeasible_ then
                for _ = 1, 1 + rng.int(2) do
                    local col = rng.int(numCol)
                    if rng.int(2) == 0 then
                        local val = math.min(dom.col_lower_[col] + 1 + rng.int(4), dom.col_upper_[col])
                        dom:changeBound(kLower, col, val)
                        refdom:changeBound(kLower, col, val)
                    else
                        local val = math.max(dom.col_upper_[col] - 1 - rng.int(4), dom.col_lower_[col])
                        dom:changeBound(kUpper, col, val)
                        refdom:changeBound(kUpper, col, val)
                    end
                end
                local w = nq:pruneInfeasibleNodes(dom, 1e-6)
                local wref = ref.pruneInfeasibleNodes(refdom, 1e-6)
                REQUIRE(w == wref, "pruneInfeasibleNodes: tree weight")
                agree("pruneInfeasibleNodes")
            end
        end
        if step % 50 == 0 then
            -- getBestBoundDomchgStackSize against the plain queue
            local size = H.kHighsIInf
            ref.each(function(node)
                if not node.suboptimal then
                    local b = ref.bestBoundNode()
                    size = b.size
                end
            end)
            local subMin
            ref.each(function(node)
                if node.suboptimal and (subMin == nil or node.lb < subMin.lb or (node.lb == subMin.lb and node.slot < subMin.slot)) then
                    subMin = node
                end
            end)
            if subMin then size = math.min(size, subMin.size) end
            REQUIRE(nq:getBestBoundDomchgStackSize() == size, "getBestBoundDomchgStackSize")
        end
    end

    nq:clear()
    REQUIRE(nq:numNodes() == 0 and nq:empty() and nq:getBestLowerBound() == kHighsInf, "clear")
end

TEST_CASE("HighsNodeQueue-oracle-small", "[highs_node_queue_oracle]", function()
    withReason(function()
        for seed = 1, 20 do runNodeQueue(seed, 3, 120, false) end
    end)
end)

TEST_CASE("HighsNodeQueue-oracle-optimality-limit", "[highs_node_queue_oracle]", function()
    withReason(function()
        for seed = 101, 120 do runNodeQueue(seed, 4, 150, true) end
    end)
end)

TEST_CASE("HighsNodeQueue-oracle-long", "[highs_node_queue_oracle]", function()
    withReason(function()
        runNodeQueue(7, 6, 1500, false)
        runNodeQueue(8, 6, 1500, true)
    end)
end)

--------------------------------------------------------------------------
-- (b) HighsPseudocost
--------------------------------------------------------------------------
local minThreshold = 1e-6

local function PlainPseudocost(numCol, minreliable)
    local p = { minreliable = minreliable, degeneracyFactor = 1.0, conflict_weight = 1.0, conflict_avg_score = 0.0 }
    local function zeros() local t = {} for i = 0, numCol - 1 do t[i] = 0 end return t end
    p.sumup, p.nup, p.sumdown, p.ndown = zeros(), zeros(), zeros(), zeros()
    p.infsumup, p.ninfup, p.infsumdown, p.ninfdown = zeros(), zeros(), zeros(), zeros()
    p.cutup, p.cutdown = zeros(), zeros()
    p.confup, p.confdown = zeros(), zeros()
    p.costsum, p.nsamples, p.infsum, p.ninf, p.ncutoffs = 0, 0, 0, 0, 0

    function p.addObservation(col, delta, objdelta)
        local unit_gain
        if delta > 0 then
            unit_gain = objdelta / delta
            p.sumup[col] = p.sumup[col] + unit_gain
            p.nup[col] = p.nup[col] + 1
        else
            unit_gain = -objdelta / delta
            p.sumdown[col] = p.sumdown[col] + unit_gain
            p.ndown[col] = p.ndown[col] + 1
        end
        p.costsum = p.costsum + unit_gain
        p.nsamples = p.nsamples + 1
    end

    function p.addInferenceObservation(col, ninferences, upbranch)
        p.infsum = p.infsum + ninferences
        p.ninf = p.ninf + 1
        if upbranch then
            p.infsumup[col] = p.infsumup[col] + ninferences
            p.ninfup[col] = p.ninfup[col] + 1
        else
            p.infsumdown[col] = p.infsumdown[col] + ninferences
            p.ninfdown[col] = p.ninfdown[col] + 1
        end
    end

    function p.addCutoffObservation(col, upbranch)
        p.ncutoffs = p.ncutoffs + 1
        if upbranch then p.cutup[col] = p.cutup[col] + 1 else p.cutdown[col] = p.cutdown[col] + 1 end
    end

    -- the conflict scores are kept unscaled: conflictscore / conflict_weight
    -- of HighsPseudocost is this sum of weights divided by the current weight
    p.weightNow = 1.0
    function p.increaseConflictWeight() p.weightNow = p.weightNow * 1.02 end
    function p.increaseConflictScoreUp(col) p.confup[col] = p.confup[col] + p.weightNow end
    function p.increaseConflictScoreDown(col) p.confdown[col] = p.confdown[col] + p.weightNow end

    local function mean(sum, n) if n == 0 then return 0 end return sum / n end
    function p.cost_total() return mean(p.costsum, p.nsamples) end
    function p.inferences_total() return mean(p.infsum, p.ninf) end
    function p.pcup(col) return mean(p.sumup[col], p.nup[col]) end
    function p.pcdown(col) return mean(p.sumdown[col], p.ndown[col]) end

    function p.getPseudocostUp(col, frac, offset)
        local up = math.ceil(frac) - frac
        if offset == nil then
            if p.nup[col] == 0 then return up * p.cost_total() end
            return up * p.pcup(col)
        end
        local cost
        if p.nup[col] == 0 or p.nup[col] < p.minreliable then
            local weightPs = p.nup[col] == 0 and 0 or 0.9 + 0.1 * p.nup[col] / p.minreliable
            cost = weightPs * p.pcup(col) + (1.0 - weightPs) * p.cost_total()
        else
            cost = p.pcup(col)
        end
        return up * (offset + cost)
    end

    function p.getPseudocostDown(col, frac, offset)
        local down = frac - math.floor(frac)
        if offset == nil then
            if p.ndown[col] == 0 then return down * p.cost_total() end
            return down * p.pcdown(col)
        end
        local cost
        if p.ndown[col] == 0 or p.ndown[col] < p.minreliable then
            local weightPs = p.ndown[col] == 0 and 0 or 0.9 + 0.1 * p.ndown[col] / p.minreliable
            cost = weightPs * p.pcdown(col) + (1.0 - weightPs) * p.cost_total()
        else
            cost = p.pcdown(col)
        end
        return down * (offset + cost)
    end

    local function mapScore(score) return 1.0 - 1.0 / (1.0 + score) end

    function p.getScore(col, upcost, downcost)
        if downcost == nil then
            local frac = upcost
            upcost, downcost = p.getPseudocostUp(col, frac), p.getPseudocostDown(col, frac)
        end
        local ct, it = p.cost_total(), p.inferences_total()
        local costScore = math.max(upcost, minThreshold) * math.max(downcost, minThreshold) / math.max(minThreshold, ct * ct)
        local infup, infdown = mean(p.infsumup[col], p.ninfup[col]), mean(p.infsumdown[col], p.ninfdown[col])
        local inferenceScore = math.max(infup, minThreshold) * math.max(infdown, minThreshold) / math.max(minThreshold, it * it)
        local cutOffScoreUp = p.cutup[col] / math.max(1.0, p.cutup[col] + p.nup[col])
        local cutOffScoreDown = p.cutdown[col] / math.max(1.0, p.cutdown[col] + p.ndown[col])
        local avgCutoffs = p.ncutoffs / math.max(1.0, p.ncutoffs + p.nsamples)
        local cutoffScore = math.max(cutOffScoreUp, minThreshold) * math.max(cutOffScoreDown, minThreshold) /
            math.max(minThreshold, avgCutoffs * avgCutoffs)
        local total = 0
        for i = 0, numCol - 1 do total = total + p.confup[i] + p.confdown[i] end
        local conflictScoreUp = p.confup[col] / p.weightNow
        local conflictScoreDown = p.confdown[col] / p.weightNow
        local conflictScoreAvg = total / (p.weightNow * numCol)
        local conflictScore = math.max(conflictScoreUp, minThreshold) * math.max(conflictScoreDown, minThreshold) /
            math.max(minThreshold, conflictScoreAvg * conflictScoreAvg)
        return mapScore(costScore) / p.degeneracyFactor +
            p.degeneracyFactor * (1e-2 * mapScore(conflictScore) + 1e-4 * (mapScore(cutoffScore) + mapScore(inferenceScore)))
    end

    function p.isReliable(col) return math.min(p.nup[col], p.ndown[col]) >= p.minreliable end

    return p
end

-- relative agreement: the class keeps running means, the plain one sums
local function close(a, b)
    if a == b then return true end
    return math.abs(a - b) <= 1e-9 * math.max(1.0, math.abs(a), math.abs(b))
end

local function runPseudocost(seed, numCol, minreliable, steps)
    local rng = Rng(seed)
    local ps = H.HighsPseudocost.new(mipsolverShaped(numCol, minreliable))
    local ref = PlainPseudocost(numCol, minreliable)
    REQUIRE(ps:getMinReliable() == minreliable, "getMinReliable")

    local function agree(what)
        REQUIRE(close(ps:getAvgPseudocost(), ref.cost_total()), what .. ": getAvgPseudocost")
        for col = 0, numCol - 1 do
            local frac = rng.int(40) - 20 + 0.05 + rng.int(90) / 100
            local offset = rng.real(0, 0.01)
            REQUIRE(close(ps:getPseudocostUp(col, frac), ref.getPseudocostUp(col, frac)), what .. ": getPseudocostUp")
            REQUIRE(close(ps:getPseudocostDown(col, frac), ref.getPseudocostDown(col, frac)), what .. ": getPseudocostDown")
            REQUIRE(close(ps:getPseudocostUp(col, frac, offset), ref.getPseudocostUp(col, frac, offset)),
                what .. ": getPseudocostUp with offset")
            REQUIRE(close(ps:getPseudocostDown(col, frac, offset), ref.getPseudocostDown(col, frac, offset)),
                what .. ": getPseudocostDown with offset")
            REQUIRE(close(ps:getScore(col, frac), ref.getScore(col, frac)), what .. ": getScore(col, frac)")
            local upcost, downcost = rng.real(0, 3), rng.real(0, 3)
            REQUIRE(close(ps:getScore(col, upcost, downcost), ref.getScore(col, upcost, downcost)),
                what .. ": getScore(col, upcost, downcost)")
            REQUIRE(ps:isReliable(col) == ref.isReliable(col), what .. ": isReliable")
            REQUIRE(ps:isReliableUp(col) == (ref.nup[col] >= minreliable), what .. ": isReliableUp")
            REQUIRE(ps:isReliableDown(col) == (ref.ndown[col] >= minreliable), what .. ": isReliableDown")
            REQUIRE(ps:getNumObservations(col) == ref.nup[col] + ref.ndown[col], what .. ": getNumObservations")
            REQUIRE(close(ps:getAvgInferencesUp(col), (ref.ninfup[col] == 0) and 0 or ref.infsumup[col] / ref.ninfup[col]),
                what .. ": getAvgInferencesUp")
        end
    end

    agree("start")
    for _ = 1, steps do
        local op = rng.int(100)
        local col = rng.int(numCol)
        if op < 40 then
            local delta = (rng.int(2) == 0 and 1 or -1) * rng.real(0.01, 0.99)
            local objdelta = rng.int(4) == 0 and 0 or rng.real(0, 50)
            ps:addObservation(col, delta, objdelta)
            ref.addObservation(col, delta, objdelta)
            agree("addObservation")
        elseif op < 70 then
            local ninferences = rng.int(30)
            local upbranch = rng.int(2) == 0
            ps:addInferenceObservation(col, ninferences, upbranch)
            ref.addInferenceObservation(col, ninferences, upbranch)
            agree("addInferenceObservation")
        elseif op < 85 then
            local upbranch = rng.int(2) == 0
            ps:addCutoffObservation(col, upbranch)
            ref.addCutoffObservation(col, upbranch)
            agree("addCutoffObservation")
        elseif op < 95 then
            if rng.int(2) == 0 then
                ps:increaseConflictScoreUp(col)
                ref.increaseConflictScoreUp(col)
            else
                ps:increaseConflictScoreDown(col)
                ref.increaseConflictScoreDown(col)
            end
            agree("increaseConflictScore")
        else
            ps:increaseConflictWeight()
            ref.increaseConflictWeight()
            local factor = 1 + rng.int(20)
            ps:setDegeneracyFactor(factor)
            ref.degeneracyFactor = factor
            agree("increaseConflictWeight")
        end
    end
end

TEST_CASE("HighsPseudocost-oracle", "[highs_pseudocost_oracle]", function()
    for seed = 1, 10 do runPseudocost(seed, 4, 8, 200) end
    for seed = 11, 15 do runPseudocost(seed, 3, 1, 200) end
end)

TEST_CASE("HighsPseudocost-oracle-reliability-zero", "[highs_pseudocost_oracle]", function()
    -- mip_pscost_minreliable = 0: every column is reliable from the start
    runPseudocost(21, 5, 0, 300)
end)

TEST_CASE("HighsPseudocost-oracle-many-conflicts", "[highs_pseudocost_oracle]", function()
    -- enough conflict weight increases to pass 1000 and rescale (1.02^350 > 1000)
    local numCol = 3
    local ps = H.HighsPseudocost.new(mipsolverShaped(numCol, 4))
    local ref = PlainPseudocost(numCol, 4)
    local rng = Rng(5)
    for _ = 1, 400 do
        local col = rng.int(numCol)
        if rng.int(2) == 0 then
            ps:increaseConflictScoreUp(col); ref.increaseConflictScoreUp(col)
        else
            ps:increaseConflictScoreDown(col); ref.increaseConflictScoreDown(col)
        end
        ps:increaseConflictWeight(); ref.increaseConflictWeight()
        for c = 0, numCol - 1 do
            REQUIRE(close(ps:getConflictScoreUp(c), ref.confup[c] / ref.weightNow), "getConflictScoreUp")
            REQUIRE(close(ps:getConflictScoreDown(c), ref.confdown[c] / ref.weightNow), "getConflictScoreDown")
            REQUIRE(close(ps:getScore(c, 0.5), ref.getScore(c, 0.5)), "getScore")
        end
    end
end)
