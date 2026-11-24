-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsNodeQueue.cpp and HighsNodeQueue.h, HiGHS 1.16.0. MIT licence.
--
-- The queue of open nodes of the branch-and-bound tree: nodes ordered by
-- lower bound and by a hybrid of lower bound and estimate (red-black trees
-- over the node slots), suboptimal nodes apart, and for every column the
-- sets of nodes that tighten its lower or its upper bound.
--
-- Differences in form:
--   - The chunk allocator (Chunk, AllocatorState, NodesetAllocator) only
--     manages memory and is not ported.
--   - NodeSet, std::set<std::pair<double, int64_t>>, is a balanced search
--     tree (AVL; each node is an element { first = boundval, second = node }
--     that also counts its subtree; length in n), so that an insertion or an
--     erase costs a logarithm as in std::set's red-black tree, with the
--     methods of the set that HiGHS uses:
--       set:size(), set:empty(),
--       set:lower_bound(first, second), set:upper_bound(first, second)
--           (or with one argument, a pair table): the position, set.n for end()
--       set:get(pos): first, second of the element at a position (*it)
--       set:emplace(first, second): the element and whether it was inserted
--       set:erase(element)
--     An iterator is a position, the element's rank in key order: begin() is
--     0, end() is set.n, rbegin() is set.n - 1. Positions move when the set
--     changes, so what OpenNode keeps in domchglinks (iterators in C++) is
--     the element itself, which erase finds by its key. The keys are
--     distinct, so the order of the elements is the set's.
--   - The three red-black trees order the nodes by tuples of their fields;
--     their getKey returns the node and keyLess compares the tuples, so that
--     no tuple is made for every comparison.
--   - freeslots, the std::priority_queue with std::greater, is a binary
--     min-heap of slots.
--   - popBestNode() and popBestBoundNode() return the OpenNode table itself
--     (an rvalue reference in C++): the queue no longer uses it.
--   - emplaceNode takes the two vectors over (they are moved in C++).
--   - numNodesUp(col [, val]), numNodesDown(col [, val]): the overload with val
--     when it is given.
--   - checkGlobalBounds(col, lb, ub, feastol, treeweight): treeweight is a
--     HighsCDouble, added to in place.
local H = LibILP.highs

local vec, vecPush, vecClear = H.vec, H.vecPush, H.vecClear
local HighsCDouble = H.HighsCDouble
local RbTreeLinks = H.RbTreeLinks
local CacheMinRbTree = H.CacheMinRbTree
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local math_ldexp, math_min = math.ldexp, math.min
local setmetatable = setmetatable
local table_sort = table.sort

-- enum class HighsBoundType { kLower, kUpper } (mip/HighsDomainChange.lua)
local kLower = 0
local kUpper = 1

--------------------------------------------------------------------------
-- NodeSet: std::set<std::pair<double, int64_t>>
--------------------------------------------------------------------------
-- An AVL tree whose nodes are the elements: first, second (the key), left,
-- right (nil for none), height and count (the size of the subtree). The
-- count gives an element's rank, which is the position callers use.
local NodeSet = {}
NodeSet.__index = NodeSet

function NodeSet.new() return setmetatable({ n = 0, root = nil }, NodeSet) end

function NodeSet:size() return self.n end

function NodeSet:empty() return self.n == 0 end

-- std::pair operator<
local function pairLess(af, as, bf, bs) return af < bf or (not (bf < af) and as < bs) end

-- the element at the position pos (0 <= pos < n)
local function atPos(t, pos)
    while true do
        local l = t.left
        local ls = l and l.count or 0
        if pos < ls then
            t = l
        elseif pos == ls then
            return t
        else
            pos = pos - ls - 1
            t = t.right
        end
    end
end

-- *it for the position pos: returns first, second (as H.StdPairSet:get)
function NodeSet:get(pos)
    local p = atPos(self.root, pos)
    return p.first, p.second
end

function NodeSet:lower_bound(first, second)
    if type(first) == "table" then first, second = first.first, first.second end
    local t, pos = self.root, 0
    while t do
        if pairLess(t.first, t.second, first, second) then
            local l = t.left
            pos = pos + (l and l.count or 0) + 1
            t = t.right
        else
            t = t.left
        end
    end
    return pos
end

function NodeSet:upper_bound(first, second)
    if type(first) == "table" then first, second = first.first, first.second end
    local t, pos = self.root, 0
    while t do
        if pairLess(first, second, t.first, t.second) then
            t = t.left
        else
            local l = t.left
            pos = pos + (l and l.count or 0) + 1
            t = t.right
        end
    end
    return pos
end

local function height(t) return t and t.height or 0 end

local function update(t)
    local l, r = t.left, t.right
    local hl, hr = l and l.height or 0, r and r.height or 0
    t.height = (hl > hr and hl or hr) + 1
    t.count = (l and l.count or 0) + (r and r.count or 0) + 1
end

local function rotateRight(t)
    local l = t.left
    t.left = l.right
    l.right = t
    update(t)
    update(l)
    return l
end

local function rotateLeft(t)
    local r = t.right
    t.right = r.left
    r.left = t
    update(t)
    update(r)
    return r
end

local function rebalance(t)
    update(t)
    local balance = height(t.left) - height(t.right)
    if balance > 1 then
        if height(t.left.left) < height(t.left.right) then t.left = rotateLeft(t.left) end
        return rotateRight(t)
    elseif balance < -1 then
        if height(t.right.right) < height(t.right.left) then t.right = rotateRight(t.right) end
        return rotateLeft(t)
    end
    return t
end

local function insert(t, elem)
    if t == nil then return elem end
    if pairLess(elem.first, elem.second, t.first, t.second) then
        t.left = insert(t.left, elem)
    else
        t.right = insert(t.right, elem)
    end
    return rebalance(t)
end

-- the subtree t without its smallest element
local function removeMin(t)
    if t.left == nil then return t.right end
    t.left = removeMin(t.left)
    return rebalance(t)
end

-- the subtree t without the element elem (which is in it). The elements
-- themselves stay where callers hold them: an inner element is replaced by
-- its successor's table, not by a copy of the successor's key.
local function remove(t, elem)
    if t == elem then
        local l, r = t.left, t.right
        t.left, t.right = nil, nil
        if r == nil then return l end
        local m = r
        while m.left do m = m.left end
        m.right = removeMin(r)
        m.left = l
        return rebalance(m)
    end
    if pairLess(elem.first, elem.second, t.first, t.second) then
        t.left = remove(t.left, elem)
    else
        t.right = remove(t.right, elem)
    end
    return rebalance(t)
end

-- the element with the key (first, second), nil if there is none
local function find(t, first, second)
    while t do
        if pairLess(first, second, t.first, t.second) then
            t = t.left
        elseif pairLess(t.first, t.second, first, second) then
            t = t.right
        else
            return t
        end
    end
    return nil
end

-- std::pair<iterator, bool> emplace(first, second): returns the element and whether it is new
function NodeSet:emplace(first, second)
    local p = find(self.root, first, second)
    if p then return p, false end
    local elem = { first = first, second = second, left = nil, right = nil, height = 1, count = 1 }
    self.root = insert(self.root, elem)
    self.n = self.n + 1
    return elem, true
end

-- erase(iterator): the element is found by its key. (In C++ an iterator
-- erased twice is undefined; here the second erase finds nothing.)
function NodeSet:erase(elem)
    if find(self.root, elem.first, elem.second) ~= elem then return end
    self.root = remove(self.root, elem)
    self.n = self.n - 1
end

--------------------------------------------------------------------------
-- freeslots: std::priority_queue<int64_t, std::vector<int64_t>, std::greater<int64_t>>
--------------------------------------------------------------------------
local function heapNew() return { n = 0 } end

local function heapPush(heap, value)
    local i = heap.n
    heap.n = i + 1
    while i > 0 do
        local parent = math.floor((i - 1) / 2)
        if heap[parent] <= value then break end
        heap[i] = heap[parent]
        i = parent
    end
    heap[i] = value
end

local function heapPop(heap)
    local n = heap.n - 1
    local last = heap[n]
    heap[n] = nil
    heap.n = n
    if n == 0 then return end
    local i = 0
    while true do
        local child = 2 * i + 1
        if child >= n then break end
        if child + 1 < n and heap[child + 1] < heap[child] then child = child + 1 end
        if last <= heap[child] then break end
        heap[i] = heap[child]
        i = child
    end
    heap[i] = last
end

--------------------------------------------------------------------------
-- class HighsNodeQueue
--------------------------------------------------------------------------
local HighsNodeQueue = {}
HighsNodeQueue.__index = HighsNodeQueue
H.HighsNodeQueue = HighsNodeQueue
HighsNodeQueue.NodeSet = NodeSet

--------------------------------------------------------------------------
-- struct OpenNode
--------------------------------------------------------------------------
local OpenNode = {}
OpenNode.__index = OpenNode
HighsNodeQueue.OpenNode = OpenNode

-- OpenNode(), and OpenNode(std::vector<HighsDomainChange>&& domchgstack,
--     std::vector<HighsInt>&& branchings, double lower_bound, double estimate, HighsInt depth)
function OpenNode.new(domchgstack, branchings, lower_bound, estimate, depth)
    if domchgstack == nil then
        return setmetatable({
            domchgstack = vec(),
            branchings = vec(),
            domchglinks = vec(),
            lower_bound = -kHighsInf,
            estimate = -kHighsInf,
            depth = 0,
            lowerLinks = RbTreeLinks.new(),
            hybridEstimLinks = RbTreeLinks.new(),
        }, OpenNode)
    end
    return setmetatable({
        domchgstack = domchgstack,
        branchings = branchings,
        domchglinks = vec(),
        lower_bound = lower_bound,
        estimate = estimate,
        depth = depth,
        lowerLinks = RbTreeLinks.new(),
        hybridEstimLinks = RbTreeLinks.new(),
    }, OpenNode)
end

--------------------------------------------------------------------------
-- class HighsNodeQueue::NodeLowerRbTree : public CacheMinRbTree<NodeLowerRbTree>
-- KeyType = std::tuple<double, HighsInt, double, int64_t>
--------------------------------------------------------------------------
local NodeLowerRbTree = setmetatable({}, { __index = CacheMinRbTree })
NodeLowerRbTree.__index = NodeLowerRbTree

function NodeLowerRbTree.new(nodeQueue)
    local self = setmetatable({ nodeQueue = nodeQueue }, NodeLowerRbTree)
    CacheMinRbTree.init(self, nodeQueue, "lowerRoot", nodeQueue, "lowerMin")
    return self
end

function NodeLowerRbTree:getRbTreeLinks(node) return self.nodeQueue.nodes[node].lowerLinks end

-- the key is std::make_tuple(lower_bound, domchgstack.size(), estimate, node), compared in keyLess
function NodeLowerRbTree:getKey(node) return node end

function NodeLowerRbTree:keyLess(a, b)
    local nodes = self.nodeQueue.nodes
    local na, nb = nodes[a], nodes[b]
    if na.lower_bound < nb.lower_bound then return true end
    if nb.lower_bound < na.lower_bound then return false end
    local sa, sb = na.domchgstack.n, nb.domchgstack.n
    if sa < sb then return true end
    if sb < sa then return false end
    if na.estimate < nb.estimate then return true end
    if nb.estimate < na.estimate then return false end
    return a < b
end

--------------------------------------------------------------------------
-- class HighsNodeQueue::NodeHybridEstimRbTree : public CacheMinRbTree<NodeHybridEstimRbTree>
-- KeyType = std::tuple<double, HighsInt, int64_t>
--------------------------------------------------------------------------
local NodeHybridEstimRbTree = setmetatable({}, { __index = CacheMinRbTree })
NodeHybridEstimRbTree.__index = NodeHybridEstimRbTree

function NodeHybridEstimRbTree.new(nodeQueue)
    local self = setmetatable({ nodeQueue = nodeQueue }, NodeHybridEstimRbTree)
    CacheMinRbTree.init(self, nodeQueue, "hybridEstimRoot", nodeQueue, "hybridEstimMin")
    return self
end

function NodeHybridEstimRbTree:getRbTreeLinks(node) return self.nodeQueue.nodes[node].hybridEstimLinks end

-- the key is std::make_tuple(kLbWeight * lower_bound + kEstimWeight * estimate,
-- -HighsInt(domchgstack.size()), node), compared in keyLess
function NodeHybridEstimRbTree:getKey(node) return node end

local kLbWeight = 0.5
local kEstimWeight = 0.5

function NodeHybridEstimRbTree:keyLess(a, b)
    local nodes = self.nodeQueue.nodes
    local na, nb = nodes[a], nodes[b]
    local ka = kLbWeight * na.lower_bound + kEstimWeight * na.estimate
    local kb = kLbWeight * nb.lower_bound + kEstimWeight * nb.estimate
    if ka < kb then return true end
    if kb < ka then return false end
    local sa, sb = -na.domchgstack.n, -nb.domchgstack.n
    if sa < sb then return true end
    if sb < sa then return false end
    return a < b
end

--------------------------------------------------------------------------
-- class HighsNodeQueue::SuboptimalNodeRbTree : public CacheMinRbTree<SuboptimalNodeRbTree>
-- KeyType = std::pair<double, int64_t>
--------------------------------------------------------------------------
local SuboptimalNodeRbTree = setmetatable({}, { __index = CacheMinRbTree })
SuboptimalNodeRbTree.__index = SuboptimalNodeRbTree

function SuboptimalNodeRbTree.new(nodeQueue)
    local self = setmetatable({ nodeQueue = nodeQueue }, SuboptimalNodeRbTree)
    CacheMinRbTree.init(self, nodeQueue, "suboptimalRoot", nodeQueue, "suboptimalMin")
    return self
end

function SuboptimalNodeRbTree:getRbTreeLinks(node) return self.nodeQueue.nodes[node].lowerLinks end

-- the key is std::make_pair(lower_bound, node), compared in keyLess
function SuboptimalNodeRbTree:getKey(node) return node end

function SuboptimalNodeRbTree:keyLess(a, b)
    local nodes = self.nodeQueue.nodes
    local la, lb = nodes[a].lower_bound, nodes[b].lower_bound
    if la < lb then return true end
    if lb < la then return false end
    return a < b
end

HighsNodeQueue.NodeLowerRbTree = NodeLowerRbTree
HighsNodeQueue.NodeHybridEstimRbTree = NodeHybridEstimRbTree
HighsNodeQueue.SuboptimalNodeRbTree = SuboptimalNodeRbTree

--------------------------------------------------------------------------
-- HighsNodeQueue
--------------------------------------------------------------------------
function HighsNodeQueue.new()
    return setmetatable({
        nodes = vec(),
        freeslots = heapNew(),
        colLowerNodesPtr = vec(),
        colUpperNodesPtr = vec(),
        lowerRoot = -1,
        lowerMin = -1,
        hybridEstimRoot = -1,
        hybridEstimMin = -1,
        suboptimalRoot = -1,
        suboptimalMin = -1,
        numSuboptimal = 0,
        optimality_limit = kHighsInf,
        numCol = 0,
    }, HighsNodeQueue)
end

function HighsNodeQueue:link_estim(node)
    local rbTree = NodeHybridEstimRbTree.new(self)
    rbTree:link(node)
end

function HighsNodeQueue:unlink_estim(node)
    local rbTree = NodeHybridEstimRbTree.new(self)
    rbTree:unlink(node)
end

function HighsNodeQueue:link_lower(node)
    local rbTree = NodeLowerRbTree.new(self)
    rbTree:link(node)
end

function HighsNodeQueue:unlink_lower(node)
    local rbTree = NodeLowerRbTree.new(self)
    rbTree:unlink(node)
end

function HighsNodeQueue:link_suboptimal(node)
    local rbTree = SuboptimalNodeRbTree.new(self)
    rbTree:link(node)
    self.numSuboptimal = self.numSuboptimal + 1
end

function HighsNodeQueue:unlink_suboptimal(node)
    local rbTree = SuboptimalNodeRbTree.new(self)
    rbTree:unlink(node)
    self.numSuboptimal = self.numSuboptimal - 1
end

function HighsNodeQueue:link_domchgs(node)
    local opennode = self.nodes[node]
    local domchgstack = opennode.domchgstack
    local numchgs = domchgstack.n
    local domchglinks = opennode.domchglinks
    -- domchglinks.resize(numchgs)
    domchglinks.n = numchgs

    for i = 0, numchgs - 1 do
        if i % 128 == 127 then H.tick() end -- (the port's yield point)
        local val = domchgstack[i].boundval
        local col = domchgstack[i].column
        local boundtype = domchgstack[i].boundtype
        if boundtype == kLower then
            domchglinks[i] = self.colLowerNodesPtr[col]:emplace(val, node)
        elseif boundtype == kUpper then
            domchglinks[i] = self.colUpperNodesPtr[col]:emplace(val, node)
        end
    end
end

function HighsNodeQueue:unlink_domchgs(node)
    local opennode = self.nodes[node]
    local domchgstack = opennode.domchgstack
    local numchgs = domchgstack.n
    local domchglinks = opennode.domchglinks

    for i = 0, numchgs - 1 do
        if i % 128 == 127 then H.tick() end -- (the port's yield point)
        local col = domchgstack[i].column
        local boundtype = domchgstack[i].boundtype
        if boundtype == kLower then
            self.colLowerNodesPtr[col]:erase(domchglinks[i])
        elseif boundtype == kUpper then
            self.colUpperNodesPtr[col]:erase(domchglinks[i])
        end
    end

    -- domchglinks.clear(); domchglinks.shrink_to_fit();
    opennode.domchglinks = vec()
end

function HighsNodeQueue:link(node)
    local opennode = self.nodes[node]
    if opennode.lower_bound > self.optimality_limit then
        opennode.estimate = kHighsInf
        self:link_suboptimal(node)
        self:link_domchgs(node)
        return math_ldexp(1.0, 1 - opennode.depth)
    end

    self:link_estim(node)
    self:link_lower(node)
    self:link_domchgs(node)
    return 0.0
end

function HighsNodeQueue:unlink(node)
    if self.nodes[node].estimate == kHighsInf then
        self:unlink_suboptimal(node)
    else
        self:unlink_estim(node)
        self:unlink_lower(node)
    end
    self:unlink_domchgs(node)
    heapPush(self.freeslots, node)
end

function HighsNodeQueue:setOptimalityLimit(optimality_limit) self.optimality_limit = optimality_limit end

function HighsNodeQueue:setNumCol(numCol)
    if self.numCol == numCol then return end
    self.numCol = numCol
    -- allocatorState = std::unique_ptr<AllocatorState>(new AllocatorState()): not ported

    if numCol == 0 then return end
    local colLowerNodesPtr = vec()
    local colUpperNodesPtr = vec()
    for _ = 0, numCol - 1 do
        vecPush(colLowerNodesPtr, NodeSet.new())
        vecPush(colUpperNodesPtr, NodeSet.new())
    end
    self.colLowerNodesPtr = colLowerNodesPtr
    self.colUpperNodesPtr = colUpperNodesPtr
end

-- void checkGlobalBounds(HighsInt col, double lb, double ub, double feastol, HighsCDouble& treeweight)
function HighsNodeQueue:checkGlobalBounds(col, lb, ub, feastol, treeweight)
    -- std::set<int64_t> delnodes: a list made unique and sorted below
    local delnodes = {}
    local seen = {}

    local colLowerNodes = self.colLowerNodesPtr[col]
    local colUpperNodes = self.colUpperNodesPtr[col]

    local prunestart = colLowerNodes:lower_bound(ub + feastol, -1)
    for it = prunestart, colLowerNodes.n - 1 do
        local _, node = colLowerNodes:get(it)
        if not seen[node] then
            seen[node] = true
            delnodes[#delnodes + 1] = node
        end
    end

    local pruneend = colUpperNodes:upper_bound(lb - feastol, kHighsIInf)
    for it = 0, pruneend - 1 do
        local _, node = colUpperNodes:get(it)
        if not seen[node] then
            seen[node] = true
            delnodes[#delnodes + 1] = node
        end
    end

    table_sort(delnodes)
    for k = 1, #delnodes do
        if k % 8 == 0 then H.tick() end -- (the port's yield point)
        local delnode = delnodes[k]
        if self.nodes[delnode].estimate ~= kHighsInf then
            treeweight:add(math_ldexp(1.0, 1 - self.nodes[delnode].depth))
        end
        self:unlink(delnode)
    end
end

function HighsNodeQueue:pruneInfeasibleNodes(globaldomain, feastol)
    local numchgs

    local treeweight = HighsCDouble.new(0.0)

    repeat
        if globaldomain:infeasible() then break end

        numchgs = globaldomain:getDomainChangeStack().n

        local numCol = self.numCol
        for i = 0, numCol - 1 do
            if i % 64 == 63 then H.tick() end -- (the port's yield point)
            self:checkGlobalBounds(i, globaldomain.col_lower_[i], globaldomain.col_upper_[i], feastol, treeweight)
        end

        local numopennodes = self:numNodes()
        if numopennodes == 0 then break end

        local colLowerNodes = self.colLowerNodesPtr
        local colUpperNodes = self.colUpperNodesPtr

        local HighsDomain = H.HighsDomain
        if HighsDomain == nil then H.notPorted("HighsDomain::Reason") end
        for i = 0, numCol - 1 do
            if i % 64 == 63 then H.tick() end -- (the port's yield point)
            if colLowerNodes[i].n == numopennodes then
                local globallb = colLowerNodes[i]:get(0)
                if globallb > globaldomain.col_lower_[i] then
                    globaldomain:changeBound(kLower, i, globallb, HighsDomain.Reason.unspecified())
                    if globaldomain:infeasible() then break end
                end
            end

            if colUpperNodes[i].n == numopennodes then
                local globalub = colUpperNodes[i]:get(colUpperNodes[i].n - 1)
                if globalub < globaldomain.col_upper_[i] then
                    globaldomain:changeBound(kUpper, i, globalub, HighsDomain.Reason.unspecified())
                    if globaldomain:infeasible() then break end
                end
            end
        end

        globaldomain:propagate()
    until numchgs == globaldomain:getDomainChangeStack().n

    return treeweight:double()
end

function HighsNodeQueue:pruneNode(nodeId)
    local treeweight = self.nodes[nodeId].estimate ~= kHighsInf and math_ldexp(1.0, 1 - self.nodes[nodeId].depth) or 0.0
    self:unlink(nodeId)
    return treeweight
end

function HighsNodeQueue:performBounding(upper_limit)
    local lowerTree = NodeLowerRbTree.new(self)

    if lowerTree:empty() then return 0.0 end

    local treeweight = HighsCDouble.new(0.0)
    local nodes = self.nodes

    local maxLbNode = lowerTree:last()
    while maxLbNode ~= -1 do
        if nodes[maxLbNode].lower_bound < upper_limit then break end
        local nextNode = lowerTree:predecessor(maxLbNode)
        treeweight:add(self:pruneNode(maxLbNode))
        maxLbNode = nextNode
        H.tick() -- (the port's yield point)
    end

    if self.optimality_limit < upper_limit then
        while maxLbNode ~= -1 do
            if nodes[maxLbNode].lower_bound < self.optimality_limit then break end
            local nextNode = lowerTree:predecessor(maxLbNode)
            self:unlink_estim(maxLbNode)
            self:unlink_lower(maxLbNode)
            treeweight:add(math_ldexp(1.0, 1 - nodes[maxLbNode].depth))
            nodes[maxLbNode].estimate = kHighsInf
            self:link_suboptimal(maxLbNode)
            maxLbNode = nextNode
            H.tick() -- (the port's yield point)
        end
    end

    if self.numSuboptimal ~= 0 then
        local suboptimalTree = SuboptimalNodeRbTree.new(self)
        maxLbNode = suboptimalTree:last()
        while maxLbNode ~= -1 do
            if nodes[maxLbNode].lower_bound < upper_limit then break end
            local nextNode = suboptimalTree:predecessor(maxLbNode)
            self:unlink(maxLbNode)
            maxLbNode = nextNode
            H.tick() -- (the port's yield point)
        end
    end

    return treeweight:double()
end

-- double emplaceNode(std::vector<HighsDomainChange>&& domchgs, std::vector<HighsInt>&& branchings,
--                    double lower_bound, double estimate, HighsInt depth)
function HighsNodeQueue:emplaceNode(domchgs, branchPositions, lower_bound, estimate, depth)
    local pos

    local freeslots = self.freeslots
    if freeslots.n == 0 then
        pos = self.nodes.n
        vecPush(self.nodes, OpenNode.new(domchgs, branchPositions, lower_bound, estimate, depth))
    else
        pos = freeslots[0]
        heapPop(freeslots)
        self.nodes[pos] = OpenNode.new(domchgs, branchPositions, lower_bound, estimate, depth)
    end

    return self:link(pos)
end

function HighsNodeQueue:popBestNode()
    local bestNode = self.hybridEstimMin

    self:unlink(bestNode)

    return self.nodes[bestNode]
end

function HighsNodeQueue:popBestBoundNode()
    local bestBoundNode = self.lowerMin

    self:unlink(bestBoundNode)

    return self.nodes[bestBoundNode]
end

-- int64_t numNodesUp(HighsInt col) const, and int64_t numNodesUp(HighsInt col, double val) const
function HighsNodeQueue:numNodesUp(col, val)
    local colLowerNodes = self.colLowerNodesPtr[col]
    if val == nil then return colLowerNodes.n end
    local it = colLowerNodes:upper_bound(val, kHighsIInf)
    if it == 0 then return colLowerNodes.n end
    return colLowerNodes.n - it
end

-- int64_t numNodesDown(HighsInt col) const, and int64_t numNodesDown(HighsInt col, double val) const
function HighsNodeQueue:numNodesDown(col, val)
    local colUpperNodes = self.colUpperNodesPtr[col]
    if val == nil then return colUpperNodes.n end
    local it = colUpperNodes:lower_bound(val, -1)
    if it == colUpperNodes.n then return colUpperNodes.n end
    return it
end

function HighsNodeQueue:getUpNodes(col) return self.colLowerNodesPtr[col] end

function HighsNodeQueue:getDownNodes(col) return self.colUpperNodesPtr[col] end

function HighsNodeQueue:getBestLowerBound()
    local nodes = self.nodes
    local lb = self.lowerMin == -1 and kHighsInf or nodes[self.lowerMin].lower_bound

    if self.suboptimalMin == -1 then return lb end

    return H.stdmin(nodes[self.suboptimalMin].lower_bound, lb)
end

function HighsNodeQueue:getBestBoundDomchgStackSize()
    local nodes = self.nodes
    local domchgStackSize = self.lowerMin == -1 and kHighsIInf or nodes[self.lowerMin].domchgstack.n
    if self.suboptimalMin == -1 then return domchgStackSize end

    return math_min(nodes[self.suboptimalMin].domchgstack.n, domchgStackSize)
end

function HighsNodeQueue:clear()
    local nodequeue = HighsNodeQueue.new()
    nodequeue:setNumCol(self.numCol)
    self.nodes = nodequeue.nodes
    self.colLowerNodesPtr = nodequeue.colLowerNodesPtr
    self.colUpperNodesPtr = nodequeue.colUpperNodesPtr
    self.freeslots = nodequeue.freeslots
    self.lowerRoot = nodequeue.lowerRoot
    self.lowerMin = nodequeue.lowerMin
    self.hybridEstimRoot = nodequeue.hybridEstimRoot
    self.hybridEstimMin = nodequeue.hybridEstimMin
    self.suboptimalRoot = nodequeue.suboptimalRoot
    self.suboptimalMin = nodequeue.suboptimalMin
    self.numSuboptimal = nodequeue.numSuboptimal
    self.optimality_limit = nodequeue.optimality_limit
    self.numCol = nodequeue.numCol
end

function HighsNodeQueue:numNodes() return self.nodes.n - self.freeslots.n end

function HighsNodeQueue:numActiveNodes() return self.nodes.n - self.freeslots.n - self.numSuboptimal end

function HighsNodeQueue:empty() return self:numActiveNodes() == 0 end
