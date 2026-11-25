-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsCliqueTable.cpp and HighsCliqueTable.h, HiGHS 1.16.0. MIT licence.
--
-- The clique table of the MIP solver: cliques of binary literals (at most one
-- literal of a clique is true), stored in one array of entries, with for each
-- literal the hash trees of the cliques it is in.
--
-- How the C++ is carried over:
--   * CliqueVar is a table { col = , val = } (H.HighsCliqueTable.CliqueVar.new(col, val))
--     with index(), weight(sol), complement() and == (by index()). The table
--     never changes a CliqueVar it stores: what it stores is a fresh copy or
--     one that is never changed. resolveSubstitution(v) changes v in place (it
--     takes a CliqueVar& in C++), so give it a CliqueVar of your own.
--   * Clique is a table { start = , ["end"] = , origin = , numZeroFixed = , equality = }
--     with numActive(); `end` is a Lua keyword, so the field is written c["end"].
--   * A CliqueVar* argument (an array) is a vector; where the C++ passes a
--     pointer into the middle of a vector (q in partitionNeighbourhood,
--     shrinkToNeighbourhood and queryNeighbourhood), the Lua function takes
--     the vector and, as its last argument, the offset (0 if omitted).
--   * int64_t& numQueries (an in-out scalar) is passed in and returned after
--     the declared return value: `n, queries = ct:partitionNeighbourhood(inds, queries, v, q, N)`.
--     separateCliques returns the new localNumNeighbourhoodQueries.
--   * Overloads are one function told apart by the arguments:
--     findCommonCliqueId([numQueries,] v1, v2), haveCommonClique([numQueries,] v1, v2),
--     resolveSubstitution(v) / resolveSubstitution(col, val, offset) (returns col, val, offset),
--     numCliques() / numCliques(v) / numCliques(col, val),
--     getNumImplications(col) / getNumImplications(col, val),
--     cliquePartition(clqVars, partitionStart) / cliquePartition(objective, clqVars, partitionStart),
--     extractCliques(mipsolver [, transformRows]) / the private one (mipsolver, inds, vals, ...),
--     runCliqueMerging(globaldomain) / runCliqueMerging(globaldomain, clique [, equation]),
--     extendClique with or without the candidate order (with it the C++'s Sort = true).
--   * findCommonClique(v1, v2) returns two values, a vector holding a copy of
--     the clique's entries (nil where the C++ returns nullptr) and the length.
--   * getNumNeighbourhoodQueries() returns the number; to add to it as the
--     C++ does through the reference, add to the field numNeighbourhoodQueries.
--   * std::set<std::pair<HighsInt, HighsInt>> freespaces is a balanced search
--     tree of pairs (PairSet below) with the same order; a position (rank)
--     stands for an iterator.
--   * pdqsort and pdqsort_branchless are H.pdqsort and H.pdqsort_branchless
--     (HiGHS's own, so ties end in HiGHS's order). std::partition is the
--     algorithm of libstdc++ for bidirectional iterators.
--   * The checks of HighsDebugSol (mipdata_->debugSolution) are left out, as in a
--     HiGHS built without HIGHS_DEBUGSOL, where they are empty.
--   * One thread: the parallel neighbourhood query is the sequential loop,
--     which gives the same indices in the same order.
local H = LibILP.highs

local vec, vecPush, vecPop, vecClear, vecResize = H.vec, H.vecPush, H.vecPop, H.vecClear, H.vecResize
local HighsHashTree = H.HighsHashTree
local HighsHashTable = H.HighsHashTable
local HighsHashHelpers = H.HighsHashHelpers
local HighsCDouble = H.HighsCDouble
local pairMinusNum, pairMinus, pairDivNum, pairAddNum, pairSubNum = HighsCDouble.pairMinusNum, HighsCDouble.pairMinus,
    HighsCDouble.pairDivNum, HighsCDouble.pairAddNum, HighsCDouble.pairSubNum
local pairNumMinus, pairTimesNum, pairAdd, pairPlus, pairPlusNum = HighsCDouble.pairNumMinus,
    HighsCDouble.pairTimesNum, HighsCDouble.pairAdd, HighsCDouble.pairPlus, HighsCDouble.pairPlusNum
local HighsRandom = H.HighsRandom
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local setmetatable, type, pairs = setmetatable, type, pairs
local math_floor, math_ceil, math_abs, math_max, math_min = math.floor, math.ceil, math.abs, math.max, math.min

-- (the port's yield point in doAddClique: the entries added since the last
-- one, counted over calls)
local yieldWork = 0

--------------------------------------------------------------------------
-- helpers for what the C++ takes from the standard library
--------------------------------------------------------------------------
-- pdqsort(v.begin() + first, v.begin() + last, comp)
local function sortRange(v, first, last, comp) H.pdqsort(v, first, last, comp) end
-- pdqsort_branchless(v.begin() + first, v.begin() + last, comp)
local function sortRangeBranchless(v, first, last, comp) H.pdqsort_branchless(v, first, last, comp) end

-- std::partition(v.begin() + first, v.begin() + last, pred): the position returned
local function partition(v, first, last, pred)
    while true do
        while true do
            if first == last then
                return first
            elseif pred(v[first]) then
                first = first + 1
            else
                break
            end
        end
        last = last - 1
        while true do
            if first == last then
                return first
            elseif not pred(v[last]) then
                last = last - 1
            else
                break
            end
        end
        v[first], v[last] = v[last], v[first]
        first = first + 1
    end
end

-- std::remove_if(v.begin() + first, v.begin() + last, pred): the new end
local function removeIf(v, first, last, pred)
    local out = first
    for i = first, last - 1 do
        if not pred(v[i]) then
            v[out] = v[i]
            out = out + 1
        end
    end
    return out
end

-- std::partition_point(v.begin() + first, v.begin() + last, pred)
local function partitionPoint(v, first, last, pred)
    local len = last - first
    while len > 0 do
        local half = math_floor(len / 2)
        local middle = first + half
        if pred(v[middle]) then
            first = middle + 1
            len = len - half - 1
        else
            len = half
        end
    end
    return first
end

-- HighsRandom::shuffle(data + offset, N)
local function shuffleAt(randgen, data, offset, N)
    for i = N, 2, -1 do
        local pos = randgen:integer(i)
        data[offset + pos], data[offset + i - 1] = data[offset + i - 1], data[offset + pos]
    end
end

-- std::vector<T> a = b, for a vector that must stay the same table
local function assignVec(dst, src, first, last)
    first = first or 0
    last = last or src.n
    local n = 0
    for i = first, last - 1 do
        dst[n] = src[i]
        n = n + 1
    end
    dst.n = n
end

-- std::set<std::pair<HighsInt, HighsInt>>: a balanced search tree (AVL) of
-- pairs, each node { f, s, left, right, height, count } counting its subtree,
-- so that a position (an element's rank in the set's order) stands for an
-- iterator and an insertion or an erase costs a logarithm as in std::set.
local PairSet = {}
PairSet.__index = PairSet

function PairSet.new() return setmetatable({ root = nil, n = 0 }, PairSet) end

local function pairLess(a1, b1, a2, b2) return a1 < a2 or (a1 == a2 and b1 < b2) end

-- the first position whose pair is not less than (a, b); n for end()
function PairSet:lower_bound(a, b)
    local t, pos = self.root, 0
    while t do
        if pairLess(t.f, t.s, a, b) then
            local l = t.left
            pos = pos + (l and l.count or 0) + 1
            t = t.right
        else
            t = t.left
        end
    end
    return pos
end

local function pairSetHeight(t) return t and t.height or 0 end

local function pairSetUpdate(t)
    local l, r = t.left, t.right
    local hl, hr = l and l.height or 0, r and r.height or 0
    t.height = (hl > hr and hl or hr) + 1
    t.count = (l and l.count or 0) + (r and r.count or 0) + 1
end

local function pairSetRotateRight(t)
    local l = t.left
    t.left = l.right
    l.right = t
    pairSetUpdate(t)
    pairSetUpdate(l)
    return l
end

local function pairSetRotateLeft(t)
    local r = t.right
    t.right = r.left
    r.left = t
    pairSetUpdate(t)
    pairSetUpdate(r)
    return r
end

local function pairSetRebalance(t)
    pairSetUpdate(t)
    local balance = pairSetHeight(t.left) - pairSetHeight(t.right)
    if balance > 1 then
        if pairSetHeight(t.left.left) < pairSetHeight(t.left.right) then t.left = pairSetRotateLeft(t.left) end
        return pairSetRotateRight(t)
    elseif balance < -1 then
        if pairSetHeight(t.right.right) < pairSetHeight(t.right.left) then t.right = pairSetRotateRight(t.right) end
        return pairSetRotateLeft(t)
    end
    return t
end

local function pairSetInsert(t, node)
    if t == nil then return node end
    if pairLess(node.f, node.s, t.f, t.s) then
        t.left = pairSetInsert(t.left, node)
    else
        t.right = pairSetInsert(t.right, node)
    end
    return pairSetRebalance(t)
end

local function pairSetRemoveMin(t)
    if t.left == nil then return t.right end
    t.left = pairSetRemoveMin(t.left)
    return pairSetRebalance(t)
end

-- the subtree t without the pair (a, b), which is in it
local function pairSetRemove(t, a, b)
    if pairLess(a, b, t.f, t.s) then
        t.left = pairSetRemove(t.left, a, b)
    elseif pairLess(t.f, t.s, a, b) then
        t.right = pairSetRemove(t.right, a, b)
    else
        local l, r = t.left, t.right
        if r == nil then return l end
        local m = r
        while m.left do m = m.left end
        m.right = pairSetRemoveMin(r)
        m.left = l
        return pairSetRebalance(m)
    end
    return pairSetRebalance(t)
end

-- the node at the position pos (0 <= pos < n)
local function pairSetAt(t, pos)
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

function PairSet:emplace(a, b)
    local t = self.root
    while t do
        if pairLess(a, b, t.f, t.s) then
            t = t.left
        elseif pairLess(t.f, t.s, a, b) then
            t = t.right
        else
            return
        end
    end
    self.root = pairSetInsert(self.root, { f = a, s = b, left = nil, right = nil, height = 1, count = 1 })
    self.n = self.n + 1
end

function PairSet:eraseAt(pos)
    local node = pairSetAt(self.root, pos)
    self.root = pairSetRemove(self.root, node.f, node.s)
    self.n = self.n - 1
end

function PairSet:get(pos)
    local node = pairSetAt(self.root, pos)
    return node.f, node.s
end

function PairSet:empty() return self.n == 0 end

local function pairSetCopy(t)
    if t == nil then return nil end
    return { f = t.f, s = t.s, left = pairSetCopy(t.left), right = pairSetCopy(t.right), height = t.height,
        count = t.count }
end

function PairSet:copy()
    local other = PairSet.new()
    other.root = pairSetCopy(self.root)
    other.n = self.n
    return other
end

--------------------------------------------------------------------------
-- HighsCliqueTable
--------------------------------------------------------------------------
local HighsCliqueTable = {}
HighsCliqueTable.__index = HighsCliqueTable
H.HighsCliqueTable = HighsCliqueTable

--------------------------------------------------------------------------
-- struct CliqueVar
--------------------------------------------------------------------------
local CliqueVar = {}
CliqueVar.__index = CliqueVar
HighsCliqueTable.CliqueVar = CliqueVar

-- CliqueVar(HighsInt col, HighsInt val); CliqueVar() = default (zeros here). A
-- boolean val is converted as C++ converts it.
local function newCliqueVar(col, val)
    if val == true then
        val = 1
    elseif val == false or val == nil then
        val = 0
    end
    return setmetatable({ col = col or 0, val = val }, CliqueVar)
end
CliqueVar.new = newCliqueVar

function CliqueVar:index() return 2 * self.col + self.val end

function CliqueVar:weight(sol)
    if self.val ~= 0 then return sol[self.col] end
    return 1.0 - sol[self.col]
end

function CliqueVar:complement() return newCliqueVar(self.col, 1 - self.val) end

-- bool operator==(const CliqueVar& other) const { return index() == other.index(); }
CliqueVar.__eq = function(a, b) return a.col == b.col and a.val == b.val end

function CliqueVar:copy() return newCliqueVar(self.col, self.val) end

local function sameVar(a, b) return a.col == b.col and a.val == b.val end

--------------------------------------------------------------------------
-- struct Clique
--------------------------------------------------------------------------
local Clique = {}
Clique.__index = Clique
HighsCliqueTable.Clique = Clique

function Clique.new()
    return setmetatable({ start = 0, ["end"] = 0, origin = 0, numZeroFixed = 0, equality = false }, Clique)
end

function Clique:numActive() return self["end"] - self.start - self.numZeroFixed end

-- struct Substitution { HighsInt substcol; CliqueVar replace; }
local Substitution = {}
Substitution.__index = Substitution
HighsCliqueTable.Substitution = Substitution

function Substitution.new(substcol, replace)
    return setmetatable({ substcol = substcol or 0, replace = replace or newCliqueVar(0, 0) }, Substitution)
end

--------------------------------------------------------------------------
-- the key of sizeTwoCliques: std::pair<CliqueVar, CliqueVar>, 8 bytes; a
-- CliqueVar is the 32-bit word col | val << 31
--------------------------------------------------------------------------
local edgeWords = {}
local hash_words = HighsHashHelpers.hash_words

local function edgeHash(key)
    edgeWords[0] = key.first.col + key.first.val * 2147483648
    edgeWords[1] = key.second.col + key.second.val * 2147483648
    return hash_words(edgeWords, 2)
end

local function edgeEqual(a, b) return sameVar(a.first, b.first) and sameVar(a.second, b.second) end

local edgeFunctions = { hash = edgeHash, equal = edgeEqual }

local function sortedEdge(v1, v2)
    if v1.col > v2.col then return { first = v2, second = v1 } end

    return { first = v1, second = v2 }
end

-- sortedEdge(v1, v2) for a lookup only (sizeTwoCliques:find hashes and
-- compares the key and keeps nothing of it): one edge table, filled anew
-- for each lookup
local lookupEdge = { first = false, second = false }
local function findEdge(v1, v2)
    if v1.col > v2.col then
        lookupEdge.first, lookupEdge.second = v2, v1
    else
        lookupEdge.first, lookupEdge.second = v1, v2
    end
    return lookupEdge
end

--------------------------------------------------------------------------
-- construction
--------------------------------------------------------------------------
function HighsCliqueTable.new(ncols)
    local self = setmetatable({
        cliqueentries = vec(),
        invertedHashList = vec(),
        invertedHashListSizeTwo = vec(),
        sizeTwoCliques = HighsHashTable.new(nil, edgeFunctions),
        sizeTwoLinks = vec(),
        freespaces = PairSet.new(),
        freeslots = vec(),
        cliques = vec(),
        numcliquesvar = vec(),
        infeasvertexstack = vec(),
        colsubstituted = vec(),
        substitutions = vec(),
        deletedrows = vec(),
        cliqueextensions = vec(),
        iscandidate = vec(),
        colDeleted = vec(),
        cliquehits = vec(),
        cliquehitinds = vec(),
        randgen = HighsRandom.new(),
        nfixings = 0,
        numEntries = 0,
        maxEntries = 0,
        minEntriesForParallelism = 0,
        inPresolveProbing = false,
        allowParallel = true,
        numNeighbourhoodQueries = 0,
    }, HighsCliqueTable)
    self:resize(ncols)
    self.nfixings = 0
    self.numNeighbourhoodQueries = 0
    self.numEntries = 0
    self.maxEntries = kHighsIInf
    self.minEntriesForParallelism = kHighsIInf
    self.inPresolveProbing = false
    self.allowParallel = true
    return self
end

function HighsCliqueTable:resize(ncols)
    local invertedHashList, invertedHashListSizeTwo = self.invertedHashList, self.invertedHashListSizeTwo
    for i = invertedHashList.n, 2 * ncols - 1 do
        if i % 1024 == 1023 then H.tick() end -- (the port's yield point)
        invertedHashList[i] = HighsHashTree.new()
    end
    invertedHashList.n = 2 * ncols
    for i = invertedHashListSizeTwo.n, 2 * ncols - 1 do
        if i % 1024 == 1023 then H.tick() end -- (the port's yield point)
        invertedHashListSizeTwo[i] = HighsHashTree.new()
    end
    invertedHashListSizeTwo.n = 2 * ncols
    vecResize(self.numcliquesvar, 2 * ncols, 0)
    vecResize(self.colsubstituted, ncols, 0)
    vecResize(self.colDeleted, ncols, false)
end

function HighsCliqueTable:setinPresolveProbingFlag(inPresolveProbing) self.inPresolveProbing = inPresolveProbing end

function HighsCliqueTable:getNumEntries() return self.numEntries end

function HighsCliqueTable:getRandgen() return self.randgen end

-- int64_t& getNumNeighbourhoodQueries(): the value (see the top of the file)
function HighsCliqueTable:getNumNeighbourhoodQueries() return self.numNeighbourhoodQueries end

function HighsCliqueTable:getDeletedRows() return self.deletedrows end

function HighsCliqueTable:getSubstitutions() return self.substitutions end

function HighsCliqueTable:getSubstitution(col)
    local k = self.colsubstituted[col]
    if k ~= 0 then return self.substitutions[k - 1] end
    return nil
end

function HighsCliqueTable:getCliqueExtensions() return self.cliqueextensions end

function HighsCliqueTable:setMaxEntries(numNz) self.maxEntries = 2000000 + 10 * numNz end

function HighsCliqueTable:setMinEntriesForParallelism(minEntriesForParallelism)
    self.minEntriesForParallelism = minEntriesForParallelism
end

function HighsCliqueTable:isFull() return self.numEntries >= self.maxEntries end

function HighsCliqueTable:getNumFixings() return self.nfixings end

function HighsCliqueTable:setAllowParallel(allowParallel) self.allowParallel = allowParallel end

-- numCliques() / numCliques(CliqueVar v) / numCliques(HighsInt col, bool val)
function HighsCliqueTable:numCliques(v, val)
    if v == nil then return self.cliques.n - self.freeslots.n end
    if type(v) == "number" then return self.numcliquesvar[newCliqueVar(v, val):index()] end
    return self.numcliquesvar[v:index()]
end

--------------------------------------------------------------------------
-- size-two cliques
--------------------------------------------------------------------------
function HighsCliqueTable:addSizeTwoClique(cliqueid)
    local cliques, cliqueentries, sizeTwoLinks = self.cliques, self.cliqueentries, self.sizeTwoLinks
    local start = cliques[cliqueid].start
    if cliques[cliqueid]["end"] - start ~= 2 then return end
    local edge = sortedEdge(cliqueentries[start], cliqueentries[start + 1])
    local sizeTwoCliqueId = self.sizeTwoCliques:find(edge)
    if sizeTwoCliqueId == nil then
        -- first clique on this edge
        self.sizeTwoCliques:insert(edge, cliqueid)
        sizeTwoLinks[cliqueid] = { prev = -1, next = -1 }
        return
    end
    -- insert the clique after the stored one
    local prev = sizeTwoCliqueId.value_
    local next = sizeTwoLinks[prev].next
    sizeTwoLinks[cliqueid] = { prev = prev, next = next }
    sizeTwoLinks[prev].next = cliqueid
    if next ~= -1 then sizeTwoLinks[next].prev = cliqueid end
end

function HighsCliqueTable:removeSizeTwoClique(cliqueid)
    local cliques, cliqueentries, sizeTwoLinks = self.cliques, self.cliqueentries, self.sizeTwoLinks
    local start = cliques[cliqueid].start
    if cliques[cliqueid]["end"] - start ~= 2 then return end
    local prev = sizeTwoLinks[cliqueid].prev
    local next = sizeTwoLinks[cliqueid].next
    if prev ~= -1 then
        sizeTwoLinks[prev].next = next
    else
        -- the clique is the stored one, so store the next one if there is one
        local edge = sortedEdge(cliqueentries[start], cliqueentries[start + 1])
        local sizeTwoCliqueId = self.sizeTwoCliques:find(edge)
        if next ~= -1 then
            sizeTwoCliqueId.value_ = next
        else
            self.sizeTwoCliques:erase(edge)
        end
    end
    if next ~= -1 then sizeTwoLinks[next].prev = prev end
    sizeTwoLinks[cliqueid] = { prev = -1, next = -1 }
end

function HighsCliqueTable:unlink(pos, cliqueid)
    local v = self.cliqueentries[pos]
    local idx = v:index()
    self.numcliquesvar[idx] = self.numcliquesvar[idx] - 1

    local cliquelen = self.cliques[cliqueid]["end"] - self.cliques[cliqueid].start
    if cliquelen == 2 then
        self.invertedHashListSizeTwo[idx]:erase(cliqueid)
    else
        self.invertedHashList[idx]:erase(cliqueid)
    end
end

function HighsCliqueTable:link(pos, cliqueid)
    local v = self.cliqueentries[pos]
    local idx = v:index()
    self.numcliquesvar[idx] = self.numcliquesvar[idx] + 1

    local cliquelen = self.cliques[cliqueid]["end"] - self.cliques[cliqueid].start
    if cliquelen == 2 then
        self.invertedHashListSizeTwo[idx]:insert(cliqueid)
    else
        self.invertedHashList[idx]:insert(cliqueid, pos)
    end
end

-- HighsInt findCommonCliqueId(int64_t& numQueries, CliqueVar v1, CliqueVar v2) const: returns id, numQueries
-- HighsInt findCommonCliqueId(CliqueVar v1, CliqueVar v2): counts in numNeighbourhoodQueries
function HighsCliqueTable:findCommonCliqueId(numQueries, v1, v2)
    if type(numQueries) ~= "number" then
        local id
        id, self.numNeighbourhoodQueries = self:findCommonCliqueId(self.numNeighbourhoodQueries, numQueries, v1)
        return id
    end
    numQueries = numQueries + 1
    local i1, i2 = 2 * v1.col + v1.val, 2 * v2.col + v2.val -- v1:index(), v2:index()
    local sizeTwo = self.invertedHashListSizeTwo
    if not sizeTwo[i1]:empty() and not sizeTwo[i2]:empty() then
        local sizeTwoCliqueId = self.sizeTwoCliques:find(findEdge(v1, v2))
        if sizeTwoCliqueId ~= nil then return sizeTwoCliqueId.value_, numQueries end
    end

    local h1 = self.invertedHashList[i1]
    local h2 = self.invertedHashList[i2]

    local commonClique = h1:find_common(h2)

    if commonClique then return commonClique.key_, numQueries end
    return -1, numQueries
end

-- bool haveCommonClique(CliqueVar v1, CliqueVar v2)
-- bool haveCommonClique(int64_t& numQueries, CliqueVar v1, CliqueVar v2) const: returns found, numQueries
function HighsCliqueTable:haveCommonClique(numQueries, v1, v2)
    if type(numQueries) ~= "number" then
        v1, v2 = numQueries, v1
        if v1.col == v2.col then return false end
        return self:findCommonCliqueId(v1, v2) ~= -1
    end
    if v1.col == v2.col then return false, numQueries end
    local id
    id, numQueries = self:findCommonCliqueId(numQueries, v1, v2)
    return id ~= -1, numQueries
end

-- std::pair<const CliqueVar*, HighsInt> findCommonClique(CliqueVar v1, CliqueVar v2): see the top
function HighsCliqueTable:findCommonClique(v1, v2)
    if sameVar(v1, v2) then return nil, 0 end
    local clq = self:findCommonCliqueId(v1, v2)
    if clq == -1 then return nil, 0 end

    local c = self.cliques[clq]
    local first = vec()
    assignVec(first, self.cliqueentries, c.start, c["end"])
    return first, c["end"] - c.start
end

-- void resolveSubstitution(CliqueVar& v) const: v is changed in place (and returned)
-- void resolveSubstitution(HighsInt& col, double& val, double& offset) const: returns col, val, offset
function HighsCliqueTable:resolveSubstitution(v, val, offset)
    local colsubstituted, substitutions = self.colsubstituted, self.substitutions
    if type(v) == "number" then
        local col = v
        while colsubstituted[col] ~= 0 do
            local subst = substitutions[colsubstituted[col] - 1]
            if subst.replace.val == 0 then
                offset = offset + val
                val = -val
            end
            col = subst.replace.col
        end
        return col, val, offset
    end
    while colsubstituted[v.col] ~= 0 do
        local subst = substitutions[colsubstituted[v.col] - 1]
        local r = subst.replace
        if v.val == 1 then
            v.col, v.val = r.col, r.val
        else
            v.col, v.val = r.col, 1 - r.val
        end
    end
    return v
end

--------------------------------------------------------------------------
-- subsumption
--------------------------------------------------------------------------
function HighsCliqueTable:runCliqueSubsumption(globaldom, clique)
    -- remove deleted cols
    local colDeleted = self.colDeleted
    clique.n = removeIf(clique, 0, clique.n, function(clqvar) return colDeleted[clqvar.col] end)

    -- return if clique does not have enough elements
    if clique.n <= 2 then return 0 end

    -- callback for removing cliques
    local nremoved = 0
    local removeCliques = function(cliqueid)
        nremoved = nremoved + 1
        self.cliques[cliqueid].origin = kHighsIInf
        self:removeClique(cliqueid)
    end

    -- check clique
    local redundant = self:cliqueSubsumption(clique, removeCliques)

    if redundant then vecClear(clique) end

    if self.infeasvertexstack.n ~= 0 then
        clique.n = removeIf(clique, 0, clique.n, function(v) return globaldom:isFixed(v.col) end)
    end

    return nremoved
end

-- void cliqueSubsumption(const std::vector<CliqueVar>& clique, bool& redundant, HighsInt& dominatingOrigin,
--                        const std::function<void(HighsInt)>& removeCliqueCallback): returns redundant, dominatingOrigin
function HighsCliqueTable:cliqueSubsumption(clique, removeCliqueCallback)
    -- collect indices of cliques that contain variables from the
    -- provided vector
    self:collectCliques(clique)

    -- initialise
    local redundant = false
    local dominatingOrigin = kHighsIInf

    local cliques, cliquehits, cliquehitinds = self.cliques, self.cliquehits, self.cliquehitinds
    for k = 0, cliquehitinds.n - 1 do
        local cliqueid = cliquehitinds[k]
        -- remember hits and zero out vector
        local hits = cliquehits[cliqueid]
        cliquehits[cliqueid] = 0

        if hits == clique.n then
            -- clique is redundant
            redundant = true
            if cliques[cliqueid].origin ~= kHighsIInf and cliques[cliqueid].origin ~= -1 then
                dominatingOrigin = cliques[cliqueid].origin
            end
        elseif cliques[cliqueid]:numActive() == hits then
            -- clique is subset of another clique
            if cliques[cliqueid].equality then
                -- subset of clique is an equality clique (stored in the clique table),
                -- thus the remaining variables can be fixed
                local sizeTwo = cliques[cliqueid]["end"] - cliques[cliqueid].start == 2
                for i = 0, clique.n - 1 do
                    local v = clique[i]
                    local vHasClq
                    if sizeTwo then
                        vHasClq = self.invertedHashListSizeTwo[v:index()]:contains(cliqueid)
                    else
                        vHasClq = self.invertedHashList[v:index()]:contains(cliqueid)
                    end
                    if not vHasClq then vecPush(self.infeasvertexstack, v) end
                end
            else
                -- clique from clique table contains a subset of the variables, thus it
                -- can be removed
                removeCliqueCallback(cliqueid)
            end
        end
    end
    -- clear vector of cliques indices
    vecClear(cliquehitinds)
    return redundant, dominatingOrigin
end

function HighsCliqueTable:collectCliques(clique)
    local cliquehits, cliquehitinds = self.cliquehits, self.cliquehitinds
    -- resize vector
    if cliquehits.n < self.cliques.n then vecResize(cliquehits, self.cliques.n, 0) end

    -- collect indices of cliques that contain variables from the
    -- provided vector
    local count = function(cliqueid)
        if cliquehits[cliqueid] == 0 then vecPush(cliquehitinds, cliqueid) end
        cliquehits[cliqueid] = cliquehits[cliqueid] + 1
    end
    for i = 0, clique.n - 1 do
        local idx = clique[i]:index()
        self.invertedHashList[idx]:for_each(count)
        self.invertedHashListSizeTwo[idx]:for_each(count)
    end
end

--------------------------------------------------------------------------
-- Bron-Kerbosch
--------------------------------------------------------------------------
-- struct BronKerboschData
local BronKerboschData = {}
BronKerboschData.__index = BronKerboschData
HighsCliqueTable.BronKerboschData = BronKerboschData

function BronKerboschData.new(sol)
    return setmetatable({
        sol = sol,
        P = vec(),
        R = vec(),
        Z = vec(),
        cliques = vec(),
        neighbourhoodInds = vec(),
        wR = 0.0,
        minW = 1.05,
        feastol = 1e-6,
        ncalls = 0,
        maxcalls = 10000,
        maxcliques = 100,
        maxNeighbourhoodQueries = math.huge, -- std::numeric_limits<int64_t>::max()
        numNeighbourhoodQueries = 0,
    }, BronKerboschData)
end

function BronKerboschData:stop()
    return self.maxcalls == self.ncalls or self.cliques.n == self.maxcliques or
        self.numNeighbourhoodQueries > self.maxNeighbourhoodQueries
end

-- void bronKerboschRecurse(BronKerboschData& data, HighsInt Plen, const CliqueVar* X, HighsInt Xlen) const:
-- X is a vector or nil
function HighsCliqueTable:bronKerboschRecurse(data, Plen, X, Xlen)
    H.tick() -- (the port's yield point)
    local w = data.wR
    local sol = data.sol
    local P = data.P

    for i = 0, Plen - 1 do w = w + P[i]:weight(sol) end

    if w < data.minW - data.feastol then return end

    if Plen == 0 and Xlen == 0 then
        local clique = H.vecCopy(data.R)

        if data.minW < w - data.feastol then
            data.maxcliques = data.maxcliques - data.cliques.n
            vecClear(data.cliques)
            data.minW = w
        end
        vecPush(data.cliques, clique)
        -- do not further search for cliques that are violated less than this
        -- current clique
        return
    end

    data.ncalls = data.ncalls + 1

    if data:stop() then return end

    local pivweight = -1.0
    local pivot = newCliqueVar(0, 0)

    for i = 0, Xlen - 1 do
        if X[i]:weight(sol) > pivweight then
            pivweight = X[i]:weight(sol)
            pivot = X[i]
            if pivweight >= 1.0 - data.feastol then break end
        end
    end

    if pivweight < 1.0 - data.feastol then
        for i = 0, Plen - 1 do
            if P[i]:weight(sol) > pivweight then
                pivweight = P[i]:weight(sol)
                pivot = P[i]
                if pivweight >= 1.0 - data.feastol then break end
            end
        end
    end

    local PminusNu = vec()
    data.numNeighbourhoodQueries = self:queryNeighbourhood(data.neighbourhoodInds, data.numNeighbourhoodQueries,
        pivot, P, Plen)
    local neighbourhoodInds = data.neighbourhoodInds
    vecPush(neighbourhoodInds, Plen)
    local k = 0
    for n = 0, neighbourhoodInds.n - 1 do
        local i = neighbourhoodInds[n]
        while k < i do
            vecPush(PminusNu, P[k])
            k = k + 1
        end
        k = k + 1
    end

    sortRange(PminusNu, 0, PminusNu.n, function(a, b)
        local wa, wb = a:weight(sol), b:weight(sol)
        return wa > wb or (wa == wb and a:index() > b:index())
    end)

    local localX = vec()
    for i = 0, Xlen - 1 do vecPush(localX, X[i]) end

    for n = 0, PminusNu.n - 1 do
        local v = PminusNu[n]
        local newPlen, newXlen
        newPlen, data.numNeighbourhoodQueries = self:partitionNeighbourhood(data.neighbourhoodInds,
            data.numNeighbourhoodQueries, v, P, Plen)
        newXlen, data.numNeighbourhoodQueries = self:partitionNeighbourhood(data.neighbourhoodInds,
            data.numNeighbourhoodQueries, v, localX, localX.n)

        -- add v to R, update the weight, and do the recursive call
        vecPush(data.R, v)
        local wv = v:weight(sol)
        data.wR = data.wR + wv
        self:bronKerboschRecurse(data, newPlen, localX, newXlen)
        if data:stop() then return end

        -- remove v from R restore the weight and continue the loop in this call
        vecPop(data.R)
        data.wR = data.wR - wv

        w = w - wv
        if w < data.minW then return end
        -- find the position of v in the vertices removed from P for the recursive
        -- call
        -- and also remove it from the set P for this call
        local vpos = -1
        for i = newPlen, Plen - 1 do
            if sameVar(P[i], v) then
                vpos = i
                break
            end
        end

        -- do the removal by first swapping it to the end of P and reduce the size
        -- of P accordingly
        Plen = Plen - 1
        P[vpos], P[Plen] = P[Plen], P[vpos]

        vecPush(localX, v)
    end
end

--------------------------------------------------------------------------
-- adding cliques
--------------------------------------------------------------------------
-- cliqueentries.resize(n): new entries are CliqueVar()
local function resizeEntries(entries, n)
    for i = entries.n, n - 1 do entries[i] = newCliqueVar(0, 0) end
    entries.n = n
end

function HighsCliqueTable:doAddClique(cliquevars, numcliquevars, equality, origin)
    if equality == nil then equality = false end
    if origin == nil then origin = kHighsIInf end
    local cliques, cliqueentries = self.cliques, self.cliqueentries
    local cliqueid

    if self.freeslots.n == 0 then
        cliqueid = cliques.n
        vecPush(cliques, Clique.new())
        vecPush(self.sizeTwoLinks, { prev = -1, next = -1 })
    else
        cliqueid = vecPop(self.freeslots)
    end

    local clique = cliques[cliqueid]
    clique.equality = equality
    clique.origin = origin

    local freespaces = self.freespaces
    local it
    local maxEnd
    if freespaces:empty() then it = nil else it = freespaces:lower_bound(numcliquevars, -1) end
    if it == nil or it == freespaces.n then
        clique.start = cliqueentries.n
        clique["end"] = clique.start + numcliquevars
        maxEnd = clique["end"]
        resizeEntries(cliqueentries, clique["end"])
    else
        local first, second = freespaces:get(it)
        freespaces:eraseAt(it)

        clique.start = second
        clique["end"] = clique.start + numcliquevars
        maxEnd = clique.start + first
    end

    clique.numZeroFixed = 0

    local infeasvertexstack = self.infeasvertexstack
    local fixtozero = false
    local k = clique.start
    for i = 0, numcliquevars - 1 do
        yieldWork = yieldWork + 1
        if yieldWork >= 64 then yieldWork = 0; H.tick() end -- (the port's yield point)
        local v = cliquevars[i]:copy()

        self:resolveSubstitution(v)

        if fixtozero then
            vecPush(infeasvertexstack, v)
        else
            -- due to substitutions the variable may occur together with its complement
            -- in this clique and we can fix all other variables in the clique to zero:
            --          x + ~x + ... <= 1
            --   <=> x + 1 - x + ... <= 1
            --   <=>             ... <= 0
            local compl = 2 * v.col + 1 - v.val
            local clqHasVCompl
            if numcliquevars == 2 then
                clqHasVCompl = self.invertedHashListSizeTwo[compl]:contains(cliqueid)
            else
                clqHasVCompl = self.invertedHashList[compl]:contains(cliqueid)
            end

            if clqHasVCompl then
                fixtozero = true
                for j = clique.start, k - 1 do
                    if cliqueentries[j].col ~= v.col then vecPush(infeasvertexstack, cliqueentries[j]) end
                    self:unlink(j, cliqueid)
                end
                k = clique.start
            else
                -- due to substitutions the variable may occur twice in this clique and
                -- we can fix it to zero:  x + x + ... <= 1  <=>  2x <= 1 <=> x <= 0.5 <=>
                -- x = 0
                local inserted
                if numcliquevars == 2 then
                    inserted = self.invertedHashListSizeTwo[v:index()]:insert(cliqueid)
                else
                    inserted = self.invertedHashList[v:index()]:insert(cliqueid, k)
                end

                if not inserted then
                    vecPush(infeasvertexstack, v)
                else
                    cliqueentries[k] = v
                    self.numcliquesvar[v:index()] = self.numcliquesvar[v:index()] + 1
                    k = k + 1
                end
            end
        end
    end

    if maxEnd > k then
        if cliqueentries.n == maxEnd then
            resizeEntries(cliqueentries, k)
        else
            freespaces:emplace(maxEnd - k, k)
        end

        if clique["end"] > k then
            local size = k - clique.start
            if size == 0 then
                -- clique empty, so just mark it as deleted
                clique.start = -1
                clique["end"] = -1
                vecPush(self.freeslots, cliqueid)
                return
            elseif size == 1 then
                -- size 1 clique is redundant, so unlink the single linked entry
                -- and mark it as deleted
                self:unlink(clique.start, cliqueid)
                clique.start = -1
                clique["end"] = -1
                vecPush(self.freeslots, cliqueid)
                return
            elseif size == 2 then
                -- due to substitutions the clique became smaller and is now of size
                -- two as a result we need to link it to the size two cliqueset
                -- instead of the normal cliqueset
                self:unlink(clique.start, cliqueid)
                self:unlink(clique.start + 1, cliqueid)

                clique["end"] = k

                self:link(clique.start, cliqueid)
                self:link(clique.start + 1, cliqueid)
            else
                clique["end"] = k
            end
        end
    end

    local cliqueLen = clique["end"] - clique.start
    self.numEntries = self.numEntries + cliqueLen
    self:addSizeTwoClique(cliqueid)
end

-- void queryNeighbourhood(std::vector<HighsInt>& neighbourhoodInds, int64_t& numQueries, CliqueVar v,
--                         CliqueVar* q, HighsInt N) const: returns numQueries; q[qOffset + i]
function HighsCliqueTable:queryNeighbourhood(neighbourhoodInds, numQueries, v, q, N, qOffset)
    qOffset = qOffset or 0
    vecClear(neighbourhoodInds)

    if self:numCliques(v) == 0 then return numQueries end

    -- with allowParallel and enough entries HiGHS runs this loop as parallel
    -- tasks and sorts the indices afterwards: on one thread it is this loop
    -- self:haveCommonClique(numQueries, v, q[qOffset + i]) and the
    -- findCommonCliqueId it calls, written out; what depends on v alone
    -- (its index, whether its size-two list is empty, its hash tree) is
    -- read once, as nothing in the loop changes the clique table
    local vcol = v.col
    local i1 = 2 * vcol + v.val -- v:index()
    local sizeTwo = self.invertedHashListSizeTwo
    local sizeTwo1Empty = sizeTwo[i1]:empty()
    local invertedHashList = self.invertedHashList
    local h1 = invertedHashList[i1]
    local sizeTwoCliques = self.sizeTwoCliques
    for i = 0, N - 1 do
        local w = q[qOffset + i]
        if vcol ~= w.col then -- (the same column: haveCommonClique is false, no query)
            numQueries = numQueries + 1
            local i2 = 2 * w.col + w.val -- w:index()
            local found, decided = false, false
            if not sizeTwo1Empty and not sizeTwo[i2]:empty() then
                local sizeTwoCliqueId = sizeTwoCliques:find(findEdge(v, w))
                if sizeTwoCliqueId ~= nil then found, decided = sizeTwoCliqueId.value_ ~= -1, true end
            end
            if not decided then
                local commonClique = h1:find_common(invertedHashList[i2])
                if commonClique then found = commonClique.key_ ~= -1 end
            end
            if found then vecPush(neighbourhoodInds, i) end
        end
    end
    return numQueries
end

-- returns the size of the neighbourhood, numQueries
function HighsCliqueTable:partitionNeighbourhood(neighbourhoodInds, numQueries, v, q, N, qOffset)
    qOffset = qOffset or 0
    numQueries = self:queryNeighbourhood(neighbourhoodInds, numQueries, v, q, N, qOffset)

    for i = 0, neighbourhoodInds.n - 1 do
        local a, b = qOffset + i, qOffset + neighbourhoodInds[i]
        q[a], q[b] = q[b], q[a]
    end

    return neighbourhoodInds.n, numQueries
end

-- returns the size of the neighbourhood, numQueries
function HighsCliqueTable:shrinkToNeighbourhood(neighbourhoodInds, numQueries, v, q, N, qOffset)
    qOffset = qOffset or 0
    numQueries = self:queryNeighbourhood(neighbourhoodInds, numQueries, v, q, N, qOffset)

    for i = 0, neighbourhoodInds.n - 1 do q[qOffset + i] = q[qOffset + neighbourhoodInds[i]] end

    return neighbourhoodInds.n, numQueries
end

function HighsCliqueTable:fixCol(globaldom, v, doProcessInfeasibleVertices)
    local wasfixed = globaldom:isFixed(v.col)
    globaldom:fixCol(v.col, 1 - v.val)
    if globaldom:infeasible() then return false end
    if not wasfixed then
        self.nfixings = self.nfixings + 1
        vecPush(self.infeasvertexstack, v)
        if doProcessInfeasibleVertices then self:processInfeasibleVertices(globaldom) end
    end
    return true
end

function HighsCliqueTable:processNewEdge(globaldom, v1, v2)
    if v1.col == v2.col then
        if v1.val == v2.val then
            self:fixCol(globaldom, v1, true)
            return false
        end

        return true
    end

    -- invertedEdgeCache.erase(sortedEdge(v1, v2));

    if self:haveCommonClique(v1:complement(), v2) then
        self:fixCol(globaldom, v2, true)
        return false
    elseif self:haveCommonClique(v2:complement(), v1) then
        self:fixCol(globaldom, v1, true)
        return false
    else
        -- return if complements are not in a clique
        if not self:foundCover(globaldom, v1:complement(), v2:complement()) then return false end
        if globaldom:infeasible() then return true end

        self:foundCover(globaldom, v1, v2)
        if globaldom:isFixed(v1.col) or globaldom:isFixed(v2.col) or globaldom:infeasible() then return true end

        local substitution = Substitution.new()
        if v2.col < v1.col then
            if v1.val == 1 then v2 = v2:complement() end

            substitution.substcol = v1.col
            substitution.replace = v2
        else
            if v2.val == 1 then v1 = v1:complement() end

            substitution.substcol = v2.col
            substitution.replace = v1
        end

        self:recordSubstitution(substitution)

        return true
    end
end

function HighsCliqueTable:replaceLiteral(substitutedVar, replacementVar)
    local substIdx, replaceIdx = substitutedVar:index(), replacementVar:index()
    local substList = self.invertedHashList[substIdx]
    local replaceList = self.invertedHashList[replaceIdx]
    local numcliquesvar = self.numcliquesvar
    numcliquesvar[replaceIdx] = numcliquesvar[replaceIdx] + numcliquesvar[substIdx]
    numcliquesvar[substIdx] = 0

    local cliqueentries = self.cliqueentries
    substList:for_each(function(cliqueid, location)
        replaceList:insert(cliqueid, location)
        cliqueentries[location] = replacementVar
    end)

    substList:clear()

    local substListSizeTwo = self.invertedHashListSizeTwo[substIdx]
    local replaceListSizeTwo = self.invertedHashListSizeTwo[replaceIdx]

    local cliques = self.cliques
    substListSizeTwo:for_each(function(cliqueid)
        local pos = cliques[cliqueid].start
        local otherPos = pos + 1

        if sameVar(cliqueentries[otherPos], substitutedVar) then pos, otherPos = otherPos, pos end

        replaceListSizeTwo:insert(cliqueid)
        self:removeSizeTwoClique(cliqueid)
        cliqueentries[pos] = replacementVar
        self:addSizeTwoClique(cliqueid)
    end)

    substListSizeTwo:clear()
end

function HighsCliqueTable:recordSubstitution(substitution)
    vecPush(self.substitutions, substitution)
    self.colsubstituted[substitution.substcol] = self.substitutions.n

    self:replaceLiteral(newCliqueVar(substitution.substcol, 1), substitution.replace)
    self:replaceLiteral(newCliqueVar(substitution.substcol, 0), substitution.replace:complement())
end

function HighsCliqueTable:addClique(mipsolver, cliquevars, numcliquevars, equality, origin)
    if equality == nil then equality = false end
    if origin == nil then origin = kHighsIInf end
    local mipdata = mipsolver.mipdata_
    local globaldom = mipdata:getDomain()
    -- mipsolver.mipdata_->debugSolution.checkClique(cliquevars, numcliquevars);
    local maxNumCliqueVars = 100

    -- lambda for complementing clique
    local function complementClique()
        for i = 0, numcliquevars - 1 do cliquevars[i] = cliquevars[i]:complement() end
    end

    -- lambda for analysing the clique to see if all variables can be fixed
    -- (bool& hasNewEdge: passed in and returned)
    local function fixAllVarsInClique(hasNewEdge)
        for i = 0, numcliquevars - 1 do
            if globaldom:isFixedToVal(cliquevars[i].col, cliquevars[i].val) then
                -- column is fixed to 1, every other entry can be fixed to zero
                for k = 0, numcliquevars - 1 do
                    if k ~= i then
                        if not self:fixCol(globaldom, cliquevars[k]) then return false, hasNewEdge end
                    end
                end
                self:processInfeasibleVertices(globaldom)
                return true, hasNewEdge
            end
        end

        if numcliquevars > maxNumCliqueVars then return false, hasNewEdge end

        -- todo, sort new clique to allow log n lookup of membership in size by
        -- binary search

        for i = 0, numcliquevars - 2 do
            if not globaldom:isFixed(cliquevars[i].col) then
                if self:numCliques(cliquevars[i]) == 0 and self:numCliques(cliquevars[i]:complement()) == 0 then
                    hasNewEdge = true
                else
                    for j = i + 1, numcliquevars - 1 do
                        if not globaldom:isFixed(cliquevars[j].col) and
                            not self:haveCommonClique(cliquevars[i], cliquevars[j]) then
                            -- todo: Instead of haveCommonClique use findCommonClique. If the
                            -- common clique is smaller than this clique check if it is a subset
                            -- of this clique. If it is a subset remove the clique and iterate the
                            -- process until either a common clique that is not a subset of this
                            -- one is found, or no common clique exists anymore in which case we
                            -- proceed with the code below and set hasNewEdge to true

                            hasNewEdge = true

                            local iscover = self:processNewEdge(globaldom, cliquevars[i], cliquevars[j])
                            if globaldom:infeasible() then return false, hasNewEdge end

                            local nodequeue = mipdata.nodequeue
                            if not nodequeue:empty() then
                                local v1Nodes, v2Nodes
                                if cliquevars[i].val == 1 then
                                    v1Nodes = nodequeue:getUpNodes(cliquevars[i].col)
                                else
                                    v1Nodes = nodequeue:getDownNodes(cliquevars[i].col)
                                end
                                if cliquevars[j].val == 1 then
                                    v2Nodes = nodequeue:getUpNodes(cliquevars[j].col)
                                else
                                    v2Nodes = nodequeue:getDownNodes(cliquevars[j].col)
                                end

                                if not v1Nodes:empty() and not v2Nodes:empty() then
                                    -- general integer variables can become binary during the search
                                    -- and the cliques might be discovered. That means we need to take
                                    -- care here, since the set of nodes branched upwards or downwards
                                    -- are not necessarily containing domain changes setting the
                                    -- variables to the corresponding clique value but could be
                                    -- redundant bound changes setting the upper bound to u >= 1 or
                                    -- the lower bound to l <= 0.

                                    -- itV1 will point to the first node where v1 is fixed to val and
                                    -- endV1 to the end of the range of such nodes. Same for
                                    -- itV2/endV2 with v2.
                                    -- (NodeSet positions; pruneNode only removes nodes the two
                                    -- iterators have passed, so the node ids are read first)
                                    local itV1 = v1Nodes:lower_bound(cliquevars[i].val, kHighsIInf)
                                    local endV1 = v1Nodes:upper_bound(cliquevars[i].val, kHighsIInf)
                                    local itV2 = v2Nodes:lower_bound(cliquevars[j].val, kHighsIInf)
                                    local endV2 = v2Nodes:upper_bound(cliquevars[j].val, kHighsIInf)

                                    if itV1 ~= endV1 and itV2 ~= endV2 then
                                        local _, it1second = v1Nodes:get(itV1)
                                        local _, it2second = v2Nodes:get(itV2)
                                        local _, last1second = v1Nodes:get(endV1 - 1)
                                        local _, last2second = v2Nodes:get(endV2 - 1)
                                        if it1second <= last2second or it2second <= last1second then
                                            local nodes1, nodes2 = {}, {}
                                            for p = itV1, endV1 - 1 do
                                                local _, s = v1Nodes:get(p)
                                                nodes1[#nodes1 + 1] = s
                                            end
                                            for p = itV2, endV2 - 1 do
                                                local _, s = v2Nodes:get(p)
                                                nodes2[#nodes2 + 1] = s
                                            end
                                            -- node ranges overlap, check for nodes that can be pruned
                                            local p1, p2 = 1, 1
                                            while p1 <= #nodes1 and p2 <= #nodes2 do
                                                if nodes1[p1] < nodes2[p2] then
                                                    p1 = p1 + 1
                                                elseif nodes2[p2] < nodes1[p1] then
                                                    p2 = p2 + 1
                                                else
                                                    local prunedNode = nodes2[p2]
                                                    p1 = p1 + 1
                                                    p2 = p2 + 1
                                                    mipdata.pruned_treeweight:add(nodequeue:pruneNode(prunedNode))
                                                end
                                            end
                                        end
                                    end
                                end
                            end

                            if iscover then
                                for k = 0, numcliquevars - 1 do
                                    if k ~= i and k ~= j then
                                        if not self:fixCol(globaldom, cliquevars[k]) then return false, hasNewEdge end
                                    end
                                end
                                self:processInfeasibleVertices(globaldom)
                                return true, hasNewEdge
                            end
                        end
                    end
                end
            end
        end
        return false, hasNewEdge
    end

    -- lambda for checking the (complemented) clique
    local function checkClique(hasNewEdge, complement)
        if complement then complementClique() end
        local done
        done, hasNewEdge = fixAllVarsInClique(hasNewEdge)
        if complement then complementClique() end
        if done then return true, hasNewEdge end
        return false, hasNewEdge
    end

    -- resolve substitutions
    for i = 0, numcliquevars - 1 do
        local v = cliquevars[i]:copy()
        self:resolveSubstitution(v)
        cliquevars[i] = v
    end

    -- initialise flag
    local hasNewEdge = false

    -- check if all variables can be fixed or infeasibility is detected
    local done
    done, hasNewEdge = checkClique(hasNewEdge, false)
    if done then return end
    if globaldom:infeasible() then return end

    if numcliquevars == 2 and equality then
        -- try complemented clique
        done, hasNewEdge = checkClique(hasNewEdge, true)
        if done then return end
        if globaldom:infeasible() then return end
    end

    if not hasNewEdge and origin == kHighsIInf then return end

    local unfixedend = removeIf(cliquevars, 0, numcliquevars, function(v) return globaldom:isFixed(v.col) end)
    numcliquevars = unfixedend
    if numcliquevars < 2 then return end

    self:doAddClique(cliquevars, numcliquevars, equality, origin)
    self:processInfeasibleVertices(globaldom)
end

function HighsCliqueTable:removeClique(cliqueid, recordDeletedRow)
    if recordDeletedRow == nil then recordDeletedRow = true end
    local clique = self.cliques[cliqueid]
    if recordDeletedRow and clique.origin ~= kHighsIInf and clique.origin ~= -1 then
        vecPush(self.deletedrows, clique.origin)
    end

    local start = clique.start
    local end_ = clique["end"]
    local len = end_ - start
    self:removeSizeTwoClique(cliqueid)

    for i = start, end_ - 1 do self:unlink(i, cliqueid) end

    vecPush(self.freeslots, cliqueid)
    self.freespaces:emplace(len, start)

    clique.start = -1
    clique["end"] = -1
    self.numEntries = self.numEntries - len
end

function HighsCliqueTable:fixLastActiveAndRemove(globaldom, cliqueid)
    local clique = self.cliques[cliqueid]
    local cliqueentries = self.cliqueentries
    if clique.equality and clique:numActive() == 1 then
        for i = clique.start, clique["end"] - 1 do
            if not self.colDeleted[cliqueentries[i].col] then
                if not globaldom:isFixed(cliqueentries[i].col) then
                    self:fixCol(globaldom, cliqueentries[i]:complement(), false)
                elseif globaldom.col_lower_[cliqueentries[i].col] ~= cliqueentries[i].val then
                    globaldom:markInfeasible()
                end
                break
            end
        end
    end
    self:removeClique(cliqueid)
end

--------------------------------------------------------------------------
-- extraction of cliques
--------------------------------------------------------------------------
-- void extractCliques(HighsMipSolver& mipsolver, bool transformRows = true), and the private
-- void extractCliques(const HighsMipSolver& mipsolver, std::vector<HighsInt>& inds, std::vector<double>& vals,
--                     std::vector<int8_t>& complementation, double rhs, HighsInt nbin,
--                     std::vector<HighsInt>& perm, std::vector<CliqueVar>& clique, double feastol)
function HighsCliqueTable:extractCliques(mipsolver, inds, vals, complementation, rhs, nbin, perm, clique, feastol)
    if type(inds) ~= "table" then return self:extractCliquesFromRows(mipsolver, inds) end
    local implics = mipsolver.mipdata_.implications
    local globaldom = mipsolver.mipdata_:getDomain()

    vecResize(perm, inds.n, 0)
    for i = 0, perm.n - 1 do perm[i] = i end

    local binaryend = partition(perm, 0, perm.n, function(pos) return globaldom:isBinary(inds[pos]) end)
    nbin = binaryend
    local ntotal = perm.n

    -- if not all variables are binary, we extract variable upper and lower bounds
    -- constraints on the non-binary variable for each binary variable in the
    -- constraint
    if nbin < ntotal then
        for i = 0, nbin - 1 do
            H.tick() -- (the port's yield point)
            local bincol = inds[perm[i]]
            -- (the HighsCDouble locals impliedub, colub, implcolub, coef and
            -- constant as pairs of numbers, HighsCDouble.pair*)
            -- impliedub = HighsCDouble.new(rhs) - vals[perm[i]]
            local iuhi, iulo = pairMinusNum(rhs, 0.0, vals[perm[i]])
            if implics:tooManyVarBounds() then break end
            for j = nbin, ntotal - 1 do
                if (j - nbin) % 64 == 63 then H.tick() end -- (the port's yield point)
                local col = inds[perm[j]]
                if not globaldom:isFixed(col) then
                    -- colub = HighsCDouble.new(globaldom.col_upper_[col]) - globaldom.col_lower_[col]
                    local cuhi, culo = pairMinusNum(globaldom.col_upper_[col], 0.0, globaldom.col_lower_[col])
                    -- implcolub = impliedub / vals[perm[j]]
                    local ichi, iclo = pairDivNum(iuhi, iulo, vals[perm[j]])
                    if mipsolver:isColIntegral(col) then
                        ichi, iclo = math_floor(ichi + iclo + mipsolver.mipdata_.feastol), 0.0
                    end

                    -- implcolub:lt(colub - feastol)
                    local th, tl = pairMinusNum(cuhi, culo, feastol)
                    if ichi + iclo < th + tl then
                        local chi, clo -- coef
                        local khi, klo -- constant

                        if complementation[perm[i]] == -1 then
                            chi, clo = pairMinus(cuhi, culo, ichi, iclo) -- colub - implcolub
                            khi, klo = ichi, iclo
                        else
                            chi, clo = pairMinus(ichi, iclo, cuhi, culo) -- implcolub - colub
                            khi, klo = cuhi, culo
                        end

                        if complementation[perm[j]] == -1 then
                            khi, klo = pairSubNum(khi, klo, globaldom.col_upper_[col]) -- constant:sub(...)
                            implics:addVLB(col, bincol, -(chi + clo), -(khi + klo))
                        else
                            khi, klo = pairAddNum(khi, klo, globaldom.col_lower_[col]) -- constant:add(...)
                            implics:addVUB(col, bincol, chi + clo, khi + klo)
                        end
                    end
                end
            end
        end
    end

    -- only one binary means we do have no cliques
    if nbin <= 1 then return end

    sortRange(perm, 0, binaryend, function(p1, p2)
        return vals[p1] > vals[p2] or (vals[p1] == vals[p2] and p1 > p2)
    end)
    -- check if any cliques exists
    if vals[perm[0]] + vals[perm[1]] <= rhs + feastol then return end

    -- check if this is a set packing constraint (or easily transformable
    -- into one)
    if math_abs(vals[perm[0]] - vals[perm[nbin - 1]]) <= feastol and rhs < 2 * vals[perm[nbin - 1]] - feastol then
        -- the coefficients on the binary variables are all equal and the
        -- right hand side is strictly below two times the coefficient value.
        -- Therefore the constraint can be transformed into a set packing
        -- constraint by relaxing out all non-binary variables (if any),
        -- dividing by the coefficient value of the binary variables, and then
        -- possibly rounding down the right hand side
        vecClear(clique)

        for j = 0, nbin - 1 do
            local pos = perm[j]
            if complementation[pos] == -1 then
                vecPush(clique, newCliqueVar(inds[pos], 0))
            else
                vecPush(clique, newCliqueVar(inds[pos], 1))
            end
        end

        self:addClique(mipsolver, clique, nbin)
        return
    end

    for k = nbin - 1, 1, -1 do
        H.tick() -- (the port's yield point)
        local mincliqueval = rhs - vals[perm[k]] + feastol
        local cliqueend = partitionPoint(perm, 0, k, function(p) return vals[p] > mincliqueval end)

        -- no clique for this variable
        if cliqueend ~= 0 then
            vecClear(clique)

            for j = 0, cliqueend - 1 do
                local pos = perm[j]
                if complementation[pos] == -1 then
                    vecPush(clique, newCliqueVar(inds[pos], 0))
                else
                    vecPush(clique, newCliqueVar(inds[pos], 1))
                end
            end

            if complementation[perm[k]] == -1 then
                vecPush(clique, newCliqueVar(inds[perm[k]], 0))
            else
                vecPush(clique, newCliqueVar(inds[perm[k]], 1))
            end

            if clique.n >= 2 then
                -- if (clique.size() > 2) runCliqueSubsumption(globaldom, clique);
                -- runCliqueMerging(globaldom, clique);
                -- if (clique.size() >= 2) {
                self:addClique(mipsolver, clique, clique.n)
                if globaldom:infeasible() then return end
                --}
            end

            -- further cliques are just subsets of this clique
            if cliqueend == k then return end
        end
    end
end

-- HighsInt extendClique(std::vector<HighsInt>& neighbourhoodInds, std::vector<CliqueVar>& clqVars,
--                       HighsInt seedPos, HighsInt extensionEnd [, const Comparator& candidateOrder])
function HighsCliqueTable:extendClique(neighbourhoodInds, clqVars, seedPos, extensionEnd, candidateOrder)
    local i = seedPos
    while i < extensionEnd do
        if candidateOrder ~= nil then sortRangeBranchless(clqVars, i, extensionEnd, candidateOrder) end
        local v = clqVars[i]
        local extensionStart = i + 1
        local n
        n, self.numNeighbourhoodQueries = self:partitionNeighbourhood(neighbourhoodInds,
            self.numNeighbourhoodQueries, v, clqVars, extensionEnd - extensionStart, extensionStart)
        extensionEnd = n + extensionStart
        i = i + 1
    end
    return extensionEnd
end

-- void cliquePartition(std::vector<CliqueVar>& clqVars, std::vector<HighsInt>& partitionStart)
-- void cliquePartition(const std::vector<double>& objective, std::vector<CliqueVar>& clqVars,
--                      std::vector<HighsInt>& partitionStart)
function HighsCliqueTable:cliquePartition(objective, clqVars, partitionStart)
    if partitionStart == nil then
        clqVars, partitionStart = objective, clqVars
        self.randgen:shuffle(clqVars, clqVars.n)

        local neighbourhoodInds = vec()

        local numClqVars = clqVars.n
        vecClear(partitionStart)

        local pos = 0
        while pos < numClqVars do
            H.tick() -- (the port's yield point)
            vecPush(partitionStart, pos)
            pos = self:extendClique(neighbourhoodInds, clqVars, pos, numClqVars)
        end
        vecPush(partitionStart, numClqVars)
        return
    end

    self.randgen:shuffle(clqVars, clqVars.n)

    local order = function(v1, v2)
        return (2 * v1.val - 1) * objective[v1.col] > (2 * v2.val - 1) * objective[v2.col]
    end
    sortRangeBranchless(clqVars, 0, clqVars.n, order)

    local neighbourhoodInds = vec()

    local numClqVars = clqVars.n
    vecClear(partitionStart)
    local extensionEnd = numClqVars
    vecPush(partitionStart, 0)
    local lastSwappedIndex = 0
    for i = 0, numClqVars - 1 do
        if i % 4 == 3 then H.tick() end -- (the port's yield point)
        if i == extensionEnd then
            vecPush(partitionStart, i)
            extensionEnd = numClqVars
            if lastSwappedIndex >= i then sortRangeBranchless(clqVars, i, lastSwappedIndex + 1, order) end
            lastSwappedIndex = 0
        end
        local v = clqVars[i]
        local extensionStart = i + 1
        local n
        n, self.numNeighbourhoodQueries = self:partitionNeighbourhood(neighbourhoodInds,
            self.numNeighbourhoodQueries, v, clqVars, extensionEnd - extensionStart, extensionStart)
        extensionEnd = n + extensionStart
        if neighbourhoodInds.n ~= 0 then
            lastSwappedIndex = math_max(neighbourhoodInds[neighbourhoodInds.n - 1] + extensionStart, lastSwappedIndex)
        end
    end

    vecPush(partitionStart, numClqVars)
end

-- void cliqueCover(std::vector<CliqueVar>& clqVars, std::vector<std::vector<CliqueVar>>& cover)
function HighsCliqueTable:cliqueCover(clqVars, cover)
    vecClear(cover)
    if clqVars.n == 0 then return end

    local numcliquesvar = self.numcliquesvar
    local candidateOrder = function(a, b) return numcliquesvar[a:index()] > numcliquesvar[b:index()] end

    local neighbourhoodInds = vec()

    local numClqVars = clqVars.n
    local pos = 0

    while pos < numClqVars do
        H.tick() -- (the port's yield point)
        local cliqueEnd = self:extendClique(neighbourhoodInds, clqVars, pos, numClqVars, candidateOrder)

        local clique = vec()
        assignVec(clique, clqVars, pos, cliqueEnd)

        for i = 0, pos - 1 do
            if i % 8 == 7 then H.tick() end -- (the port's yield point)
            local all = true
            for c = 0, clique.n - 1 do
                if not self:haveCommonClique(clqVars[i], clique[c]) then
                    all = false
                    break
                end
            end
            if all then vecPush(clique, clqVars[i]) end
        end

        vecPush(cover, clique)
        pos = cliqueEnd
    end

    -- count variable occurrences
    local count = HighsHashTable.new(nil, { default = 0 })
    for c = 0, cover.n - 1 do
        local clique = cover[c]
        for k = 0, clique.n - 1 do
            local entry = count:index(clique[k]:index())
            entry.value_ = entry.value_ + 1
        end
    end

    -- remove cliques where every member appears in at least one other clique
    local kept = 0
    for c = 0, cover.n - 1 do
        local clique = cover[c]
        local all = true
        for k = 0, clique.n - 1 do
            if not (count:index(clique[k]:index()).value_ >= 2) then
                all = false
                break
            end
        end
        if all then
            for k = 0, clique.n - 1 do
                local entry = count:index(clique[k]:index())
                entry.value_ = entry.value_ - 1
            end
        else
            cover[kept], cover[c] = cover[c], cover[kept]
            kept = kept + 1
        end
    end
    vecResize(cover, kept)
end

function HighsCliqueTable:foundCover(globaldom, v1, v2)
    local commonclique = self:findCommonCliqueId(v1, v2)
    if commonclique == -1 then return false end

    local cliqueentries = self.cliqueentries
    while commonclique ~= -1 do
        local start = self.cliques[commonclique].start
        local end_ = self.cliques[commonclique]["end"]

        for i = start, end_ - 1 do
            if not (sameVar(cliqueentries[i], v1) or sameVar(cliqueentries[i], v2) or
                    self.colDeleted[cliqueentries[i].col]) then
                if not self:fixCol(globaldom, cliqueentries[i]) then return true end
            end
        end

        self:removeClique(commonclique)
        commonclique = self:findCommonCliqueId(v1, v2)
    end

    self:processInfeasibleVertices(globaldom)
    return true
end

-- void extractCliquesFromCut(const HighsMipSolver& mipsolver, const HighsInt* inds, const double* vals,
--                            HighsInt len, double rhs)
function HighsCliqueTable:extractCliquesFromCut(mipsolver, inds, vals, len, rhs)
    if self:isFull() then return end

    local implics = mipsolver.mipdata_.implications
    local globaldom = mipsolver.mipdata_:getDomain()

    local feastol = mipsolver.mipdata_.feastol

    -- The HighsCDouble minact and the temporaries made from it are held as
    -- pairs hi, lo (HighsCDouble.pair*, the operators' own operations; rhs
    -- is a double): minact = (mhi, mlo)
    local mhi, mlo = 0.0, 0.0
    local nbin = 0
    for i = 0, len - 1 do
        if globaldom:isBinary(inds[i]) then nbin = nbin + 1 end

        if vals[i] > 0 then
            if globaldom.col_lower_[inds[i]] == -kHighsInf then return end
            -- minact:add(vals[i] * HighsCDouble.new(col_lower_)): times, then add
            local phi, plo = pairTimesNum(globaldom.col_lower_[inds[i]], 0.0, vals[i])
            mhi, mlo = pairAdd(mhi, mlo, phi, plo)
        else
            if globaldom.col_upper_[inds[i]] == kHighsInf then return end
            local phi, plo = pairTimesNum(globaldom.col_upper_[inds[i]], 0.0, vals[i])
            mhi, mlo = pairAdd(mhi, mlo, phi, plo)
        end
    end

    -- (rhs - minact):lt(0.0)
    do
        local h, l = pairNumMinus(rhs, mhi, mlo)
        if h + l < 0.0 then mhi, mlo = rhs, 0.0 end -- minact = HighsCDouble.new(rhs)
    end
    -- rhs - minact, the same value at every use below (minact does not change
    -- after this point): made once
    local shi, slo = pairNumMinus(rhs, mhi, mlo)

    local HighsBoundType = H.HighsBoundType
    -- Reason::unspecified(), one table for the calls below: a Reason is
    -- never changed after it is made, so the domain change stack holds the
    -- same values whether its entries share it or not
    local unspecified = H.HighsDomain.Reason.unspecified()
    for i = 0, len - 1 do
        if not mipsolver:isColContinuous(inds[i]) then
            -- impliedBound = (rhs - minact) / vals[i]
            local ibhi, iblo = pairDivNum(shi, slo, vals[i])
            local boundTol = H.stdmax(globaldom:feastol(), globaldom:epsilon() / math_abs(vals[i]))
            if vals[i] > 0 then
                -- (impliedBound + col_lower_ + boundTol):double()
                local h, l = pairPlusNum(ibhi, iblo, globaldom.col_lower_[inds[i]])
                h, l = pairPlusNum(h, l, boundTol)
                local boundVal = math_floor(h + l)
                globaldom:changeBound(HighsBoundType.kUpper, inds[i], boundVal, unspecified)
                if globaldom:infeasible() then return end
            else
                -- (impliedBound + col_upper_ - boundTol):double()
                local h, l = pairPlusNum(ibhi, iblo, globaldom.col_upper_[inds[i]])
                h, l = pairMinusNum(h, l, boundTol)
                local boundVal = math_ceil(h + l)
                globaldom:changeBound(HighsBoundType.kLower, inds[i], boundVal, unspecified)
                if globaldom:infeasible() then return end
            end
        end
    end

    if nbin <= 1 then return end

    local perm = vec()
    vecResize(perm, len, 0)
    for i = 0, len - 1 do perm[i] = i end

    local binaryend = partition(perm, 0, perm.n, function(pos) return globaldom:isBinary(inds[pos]) end)

    nbin = binaryend

    -- if not all variables are binary, we extract variable upper and lower bounds
    -- constraints on the non-binary variable for each binary variable in the
    -- constraint:
    if nbin < len then
        for i = 0, nbin - 1 do
            H.tick() -- (the port's yield point)
            local bincol = inds[perm[i]]
            -- impliedActivity = rhs - minact - math_abs(vals[perm[i]])
            local iahi, ialo = pairMinusNum(shi, slo, math_abs(vals[perm[i]]))
            for j = nbin, len - 1 do
                local col = inds[perm[j]]
                if not globaldom:isFixed(col) then
                    if vals[perm[j]] > 0 then
                        -- ((impliedActivity + vals[perm[j]] * HighsCDouble.new(col_lower_[col]))
                        -- / vals[perm[j]]):double()
                        local phi, plo = pairTimesNum(globaldom.col_lower_[col], 0.0, vals[perm[j]])
                        phi, plo = pairPlus(iahi, ialo, phi, plo)
                        phi, plo = pairDivNum(phi, plo, vals[perm[j]])
                        local implcolub = phi + plo
                        if mipsolver:isColIntegral(col) then
                            implcolub = math_floor(implcolub + mipsolver.mipdata_.feastol)
                        end

                        if implcolub < globaldom.col_upper_[col] - feastol then
                            local coef
                            local constant
                            local skip = false
                            if vals[perm[i]] < 0 then
                                coef = globaldom.col_upper_[col] - implcolub
                                constant = implcolub
                            else
                                -- make sure that upper bound is not infinite to avoid adding VUB
                                -- with coefficient '-kHighsInf' and constant 'kHighsInf'
                                if globaldom.col_upper_[col] == kHighsInf then
                                    skip = true
                                else
                                    coef = implcolub - globaldom.col_upper_[col]
                                    constant = globaldom.col_upper_[col]
                                end
                            end
                            if not skip then implics:addVUB(col, bincol, coef, constant) end
                        end
                    else
                        -- ((impliedActivity + vals[perm[j]] * HighsCDouble.new(col_upper_[col]))
                        -- / vals[perm[j]]):double()
                        local phi, plo = pairTimesNum(globaldom.col_upper_[col], 0.0, vals[perm[j]])
                        phi, plo = pairPlus(iahi, ialo, phi, plo)
                        phi, plo = pairDivNum(phi, plo, vals[perm[j]])
                        local implcollb = phi + plo
                        if mipsolver:isColIntegral(col) then
                            implcollb = math_ceil(implcollb - mipsolver.mipdata_.feastol)
                        end

                        if implcollb > globaldom.col_lower_[col] + feastol then
                            local coef
                            local constant
                            local skip = false
                            if vals[perm[i]] < 0 then
                                coef = globaldom.col_lower_[col] - implcollb
                                constant = implcollb
                            else
                                -- make sure that lower bound is not infinite to avoid adding VLB
                                -- with coefficient 'kHighsInf' and constant '-kHighsInf'
                                if globaldom.col_lower_[col] == -kHighsInf then
                                    skip = true
                                else
                                    coef = implcollb - globaldom.col_lower_[col]
                                    constant = globaldom.col_lower_[col]
                                end
                            end

                            if not skip then implics:addVLB(col, bincol, coef, constant) end
                        end
                    end
                end
            end
        end
    end

    -- only one binary means we do have no cliques
    if nbin <= 1 then return end

    local clique = vec()

    sortRange(perm, 0, binaryend, function(p1, p2)
        local a1, a2 = math_abs(vals[p1]), math_abs(vals[p2])
        return a1 > a2 or (a1 == a2 and p1 > p2)
    end)
    -- check if any cliques exists
    -- ((rhs - minact + feastol):double(), on the pair)
    do
        local h, l = pairPlusNum(shi, slo, feastol)
        if math_abs(vals[perm[0]]) + math_abs(vals[perm[1]]) <= h + l then return end
    end

    local maxNewEntries = math_min(mipsolver.mipdata_.numCliqueEntriesAfterPresolve + 100000 +
        4 * globaldom:numModelNonzeros(), self.numEntries + 10 * nbin)

    local k = nbin - 1
    while k ~= 0 and self.numEntries < maxNewEntries do
        H.tick() -- (the port's yield point)
        -- (rhs - minact - math_abs(vals[perm[k]]) + feastol):double(), on pairs
        local mhk, mlk = pairMinusNum(shi, slo, math_abs(vals[perm[k]]))
        mhk, mlk = pairPlusNum(mhk, mlk, feastol)
        local mincliqueval = mhk + mlk
        local cliqueend = partitionPoint(perm, 0, k, function(p) return math_abs(vals[p]) > mincliqueval end)

        -- no clique for this variable
        if cliqueend ~= 0 then
            vecClear(clique)

            for j = 0, cliqueend - 1 do
                local pos = perm[j]
                if vals[pos] < 0 then
                    vecPush(clique, newCliqueVar(inds[pos], 0))
                else
                    vecPush(clique, newCliqueVar(inds[pos], 1))
                end
            end

            if vals[perm[k]] < 0 then
                vecPush(clique, newCliqueVar(inds[perm[k]], 0))
            else
                vecPush(clique, newCliqueVar(inds[perm[k]], 1))
            end

            if clique.n >= 2 then
                -- if (clique.size() > 2) runCliqueSubsumption(globaldom, clique);

                self:addClique(mipsolver, clique, clique.n)
                if globaldom:infeasible() or self.numEntries >= maxNewEntries then return end
            end

            -- further cliques are just subsets of this clique
            if cliqueend == k then return end
        end
        k = k - 1
    end
end

-- void extractCliques(HighsMipSolver& mipsolver, bool transformRows = true)
function HighsCliqueTable:extractCliquesFromRows(mipsolver, transformRows)
    if transformRows == nil then transformRows = true end
    local inds = vec()
    local vals = vec()
    local perm = vec()
    local complementation = vec()
    local clique = vec()
    local entries = HighsHashTable.new(nil, { default = 0.0 })
    local offset

    local mipdata = mipsolver.mipdata_
    local globaldom = mipdata:getDomain()
    local ARstart_, ARindex_, ARvalue_ = mipdata.ARstart_, mipdata.ARindex_, mipdata.ARvalue_

    local nonCutRows = mipdata.postSolveStack:getNonCutRows()
    for r = 0, nonCutRows.n - 1 do
        if r % 8 == 7 then H.tick() end -- (the port's yield point)
        local i = nonCutRows[r]
        local start = ARstart_[i]
        local end_ = ARstart_[i + 1]
        local done = false

        -- catch set packing and partitioning constraints that already have the
        -- form of a clique without transformations and add those cliques with
        -- the rows being recorded. only <= and = rows are checked because
        -- normaliseCliqueRows has already flipped >= rows to <= form.
        if mipsolver:rowUpper(i) < kHighsInf then
            local issetppc = true
            local fixedTerm = HighsCDouble.new(0.0)
            local numComp = 0
            for j = start, end_ - 1 do
                local col = ARindex_[j]
                local val = ARvalue_[j]

                -- handle fixed non-binary variables
                if not globaldom:isBinary(col) and globaldom:isFixed(col) then
                    fixedTerm:add(val * HighsCDouble.new(globaldom.col_upper_[col]))
                else
                    -- check if we have a set partitioning / packing row
                    issetppc = globaldom:isBinary(col) and math_abs(val) == 1.0
                    if not issetppc then break end

                    -- count number of complemented binaries (with coefficient -1)
                    if val < 0 then numComp = numComp + 1 end
                end
            end

            if issetppc then
                -- subtract fixed term and round right-hand side
                local rhs = HighsCDouble.floor(mipsolver:rowUpper(i) - fixedTerm + mipdata.feastol):double()

                if rhs == 1.0 - numComp then
                    -- subtract fixed term and round left-hand side if finite
                    local lhs = mipsolver:rowLower(i)
                    if lhs > -kHighsInf then lhs = HighsCDouble.ceil(lhs - fixedTerm - mipdata.feastol):double() end

                    vecClear(clique)

                    for j = start, end_ - 1 do
                        local col = ARindex_[j]
                        local val = ARvalue_[j]
                        local dir = val > 0 and 1 or 0

                        -- skip non-binary variables (fixed, see previous loop) and binaries
                        -- that are fixed to "inactive" values
                        if not (not globaldom:isBinary(col) or globaldom:isFixedToVal(col, 1 - dir)) then
                            -- add to clique
                            vecPush(clique, newCliqueVar(col, dir))
                        end
                    end

                    -- add clique to clique table
                    if clique.n >= 2 then
                        self:addClique(mipsolver, clique, clique.n, rhs == lhs, i)
                        if globaldom:infeasible() then return end
                    end
                    done = true
                end
            end
        end

        if not done and transformRows and not self:isFull() then
            offset = 0
            for j = start, end_ - 1 do
                local col = ARindex_[j]
                local val = ARvalue_[j]

                col, val, offset = self:resolveSubstitution(col, val, offset)
                local entry = entries:index(col)
                entry.value_ = entry.value_ + val
            end

            local function checkRow(rhs, direction)
                if direction * rhs == kHighsInf then return end
                rhs = direction * (rhs - offset)
                vecClear(inds)
                vecClear(vals)
                vecClear(complementation)
                local freevar = false
                local nbin = 0

                for entry in entries:iter() do
                    local col = entry.key_
                    local val = direction * entry.value_

                    if not (math_abs(val) < mipdata.epsilon) then
                        if globaldom:isBinary(col) then nbin = nbin + 1 end

                        if val < 0 then
                            freevar = globaldom.col_upper_[col] == kHighsInf
                            if freevar then break end

                            vecPush(vals, -val)
                            vecPush(inds, col)
                            vecPush(complementation, -1)
                            rhs = rhs - val * globaldom.col_upper_[col]
                        else
                            freevar = globaldom.col_lower_[col] == -kHighsInf
                            if freevar then break end

                            vecPush(vals, val)
                            vecPush(inds, col)
                            vecPush(complementation, 1)
                            rhs = rhs - val * globaldom.col_lower_[col]
                        end
                    end
                end

                if not freevar and nbin ~= 0 then
                    self:extractCliques(mipsolver, inds, vals, complementation, rhs, nbin, perm, clique, mipdata.feastol)
                    if globaldom:infeasible() then return end
                end
            end

            checkRow(mipsolver:rowUpper(i), 1)
            checkRow(mipsolver:rowLower(i), -1)

            entries:clear()
        end
    end
end

function HighsCliqueTable:extractObjCliques(mipsolver)
    local nbin = mipsolver.mipdata_.objectiveFunction:getNumBinariesInObjective()
    if nbin <= 1 then return end
    local globaldom = mipsolver.mipdata_:getDomain()
    if globaldom:getObjectiveLowerBound() == -kHighsInf then return end

    -- void getCutoffConstraint(const double*& vals, const HighsInt*& inds, HighsInt& len, double& rhs)
    local vals, inds, len, rhs = globaldom:getCutoffConstraint()

    local perm = vec()
    vecResize(perm, nbin, 0)
    for i = 0, nbin - 1 do perm[i] = i end

    local binaryend = partition(perm, 0, perm.n, function(pos)
        return vals[pos] ~= 0.0 and not globaldom:isFixed(inds[pos])
    end)

    nbin = binaryend

    -- only one binary means we do have no cliques
    if nbin <= 1 then return end

    local clique = vec()

    sortRange(perm, 0, binaryend, function(p1, p2)
        local a1, a2 = math_abs(vals[p1]), math_abs(vals[p2])
        return a1 > a2 or (a1 == a2 and p1 > p2)
    end)

    -- check if any cliques exists
    local ninf, minact = globaldom:computeMinActivity(0, len, inds, vals)
    local feastol = mipsolver.mipdata_.feastol
    if math_abs(vals[perm[0]]) + math_abs(vals[perm[1]]) <= (rhs - minact + feastol):double() then return end

    for k = nbin - 1, 1, -1 do
        H.tick() -- (the port's yield point)
        local mincliqueval = (rhs - minact - math_abs(vals[perm[k]]) + feastol):double()
        local cliqueend = partitionPoint(perm, 0, k, function(p) return math_abs(vals[p]) > mincliqueval end)

        -- no clique for this variable
        if cliqueend ~= 0 then
            vecClear(clique)

            for j = 0, cliqueend - 1 do
                local pos = perm[j]
                if vals[pos] < 0 then
                    vecPush(clique, newCliqueVar(inds[pos], 0))
                else
                    vecPush(clique, newCliqueVar(inds[pos], 1))
                end
            end

            if vals[perm[k]] < 0 then
                vecPush(clique, newCliqueVar(inds[perm[k]], 0))
            else
                vecPush(clique, newCliqueVar(inds[perm[k]], 1))
            end

            if clique.n >= 2 then
                -- if (clique.size() > 2) runCliqueSubsumption(globaldom, clique);

                self:addClique(mipsolver, clique, clique.n)
                if globaldom:infeasible() then return end
            end

            -- further cliques are just subsets of this clique
            if cliqueend == k then return end
        end
    end
end

--------------------------------------------------------------------------
-- fixings
--------------------------------------------------------------------------
function HighsCliqueTable:processInfeasibleVertices(globaldom)
    local infeasvertexstack = self.infeasvertexstack
    local cliques, cliqueentries, colDeleted = self.cliques, self.cliqueentries, self.colDeleted
    while infeasvertexstack.n ~= 0 and not globaldom:infeasible() do
        H.tick() -- (the port's yield point)
        local v = infeasvertexstack[infeasvertexstack.n - 1]:complement()
        vecPop(infeasvertexstack)

        self:resolveSubstitution(v)
        local wasfixed = globaldom:isFixed(v.col)
        globaldom:fixCol(v.col, v.val)
        if globaldom:infeasible() then return end
        if not wasfixed then self.nfixings = self.nfixings + 1 end
        if not colDeleted[v.col] then
            colDeleted[v.col] = true

            -- std::move of the two trees: they are taken, and empty trees left in their place
            local vIdx = v:index()
            local vHashLists = self.invertedHashList[vIdx]
            self.invertedHashList[vIdx] = HighsHashTree.new()
            local vHashListsSizeTwo = self.invertedHashListSizeTwo[vIdx]
            self.invertedHashListSizeTwo[vIdx] = HighsHashTree.new()

            local fixOthers = function(cliqueid)
                local start = cliques[cliqueid].start
                local end_ = cliques[cliqueid]["end"]

                for i = start, end_ - 1 do
                    if not (cliqueentries[i].col == v.col or colDeleted[cliqueentries[i].col]) then
                        if not self:fixCol(globaldom, cliqueentries[i]) then return true end
                    end
                end

                self:removeClique(cliqueid)
                return false
            end

            local infeas = vHashLists:for_each(fixOthers)

            if infeas then return end

            infeas = vHashListsSizeTwo:for_each(fixOthers)

            if infeas then return end

            local cIdx = 2 * v.col + 1 - v.val
            vHashLists = self.invertedHashList[cIdx]
            self.invertedHashList[cIdx] = HighsHashTree.new()
            vHashListsSizeTwo = self.invertedHashListSizeTwo[cIdx]
            self.invertedHashListSizeTwo[cIdx] = HighsHashTree.new()

            vHashListsSizeTwo:for_each(function(cliqueid)
                cliques[cliqueid].numZeroFixed = cliques[cliqueid].numZeroFixed + 1
                self:fixLastActiveAndRemove(globaldom, cliqueid)
            end)

            local clq = vec()
            vHashLists:for_each(function(cliqueid)
                -- assert(cliqueentries[entry.value()].val == 1 - v.val);

                local clique = cliques[cliqueid]
                clique.numZeroFixed = clique.numZeroFixed + 1
                if clique:numActive() <= 1 then
                    self:fixLastActiveAndRemove(globaldom, cliqueid)
                elseif not self.inPresolveProbing and
                    clique.numZeroFixed >= math_max(10, math_floor((clique["end"] - clique.start) / 2)) then
                    local equality = clique.equality
                    local origin = clique.origin
                    assignVec(clq, cliqueentries, clique.start, clique["end"])

                    self:removeClique(cliqueid, false)
                    clq.n = removeIf(clq, 0, clq.n, function(x)
                        return globaldom:isFixedToVal(x.col, 1 - x.val) or colDeleted[x.col]
                    end)
                    if clq.n > 1 then
                        self:doAddClique(clq, clq.n, equality, origin)
                    elseif equality then
                        if clq.n == 0 or globaldom:isFixedToVal(clq[0].col, 1 - clq[0].val) then
                            globaldom:markInfeasible()
                        elseif not globaldom:isFixed(clq[0].col) then
                            self:fixCol(globaldom, clq[0]:complement(), false)
                        end
                    end
                end
            end)
        end
    end

    self:propagateAndCleanup(globaldom)
end

function HighsCliqueTable:propagateAndCleanup(globaldom)
    local domchgstack = globaldom:getDomainChangeStack()
    local start = domchgstack.n
    globaldom:propagate()
    local end_ = domchgstack.n

    while not globaldom:infeasible() and start ~= end_ do
        for k = start, end_ - 1 do
            local col = domchgstack[k].column
            if globaldom:isFixed(col) and (globaldom.col_lower_[col] == 1.0 or globaldom.col_lower_[col] == 0.0) then
                local fixval = globaldom.col_lower_[col]
                local v = newCliqueVar(col, 1 - fixval)
                if self:numCliques(v) ~= 0 then
                    self:vertexInfeasible(globaldom, col, 1 - fixval)
                    if globaldom:infeasible() then return end
                end
            end
        end
        start = domchgstack.n
        globaldom:propagate()
        end_ = domchgstack.n
    end
end

function HighsCliqueTable:vertexInfeasible(globaldom, col, val)
    local wasfixed = globaldom:isFixed(col)
    globaldom:fixCol(col, 1 - val)
    if globaldom:infeasible() then return end
    if not wasfixed then self.nfixings = self.nfixings + 1 end
    vecPush(self.infeasvertexstack, newCliqueVar(col, val))
    self:processInfeasibleVertices(globaldom)
end

--------------------------------------------------------------------------
-- separation
--------------------------------------------------------------------------
-- void separateCliques(const HighsMipSolver& mipsolver, const std::vector<double>& sol, HighsCutPool& cutpool,
--                      double feastol, HighsRandom& randgen, int64_t& localNumNeighbourhoodQueries):
-- returns localNumNeighbourhoodQueries
-- std::vector<std::vector<CliqueVar>> separateCliques(const std::vector<double>& sol,
--                                                     const HighsDomain& globaldom, double feastol)
function HighsCliqueTable:separateCliques(mipsolver, sol, cutpool, feastol, randgen, localNumNeighbourhoodQueries)
    if mipsolver.n ~= nil then
        -- the overload (sol, globaldom, feastol): HiGHS calls exit(0) there, and nothing calls it
        H.notPorted("HighsCliqueTable::separateCliques(sol, globaldom, feastol)")
    end
    local data = BronKerboschData.new(sol)
    data.feastol = feastol
    data.maxNeighbourhoodQueries = 1000000 + 100 * mipsolver:numNonzero() +
        mipsolver.mipdata_.total_lp_iterations * 1000
    if self.numNeighbourhoodQueries > data.maxNeighbourhoodQueries then return localNumNeighbourhoodQueries end
    data.maxNeighbourhoodQueries = data.maxNeighbourhoodQueries - self.numNeighbourhoodQueries
    local globaldom = mipsolver.mipdata_:getDomain()

    local integral_cols = mipsolver.mipdata_.integral_cols
    for k = 0, integral_cols.n - 1 do
        local i = integral_cols[k]
        if not (self.colsubstituted[i] ~= 0 or self.colDeleted[i]) then
            -- #ifdef ADD_ZERO_WEIGHT_VARS (defined)
            if self:numCliques(i, 0) ~= 0 then
                if newCliqueVar(i, 0):weight(sol) > feastol then
                    vecPush(data.P, newCliqueVar(i, 0))
                else
                    vecPush(data.Z, newCliqueVar(i, 0))
                end
            end
            if self:numCliques(i, 1) ~= 0 then
                if newCliqueVar(i, 1):weight(sol) > feastol then
                    vecPush(data.P, newCliqueVar(i, 1))
                else
                    vecPush(data.Z, newCliqueVar(i, 1))
                end
            end
        end
    end

    self:bronKerboschRecurse(data, data.P.n, nil, 0)

    local runcliquesubsumption = false
    local inds = vec()
    local vals = vec()
    for c = 0, data.cliques.n - 1 do
        local clique = data.cliques[c]
        -- #ifdef ADD_ZERO_WEIGHT_VARS
        local extensionend = data.Z.n
        for k = 0, clique.n - 1 do
            local v = clique[k]
            extensionend, data.numNeighbourhoodQueries = self:partitionNeighbourhood(data.neighbourhoodInds,
                data.numNeighbourhoodQueries, v, data.Z, extensionend)
            if extensionend == 0 then break end
        end

        if extensionend ~= 0 then
            randgen:shuffle(data.Z, extensionend)

            local i = 0
            while i < extensionend do
                local k = i + 1
                local n
                n, data.numNeighbourhoodQueries = self:partitionNeighbourhood(data.neighbourhoodInds,
                    data.numNeighbourhoodQueries, data.Z[i], data.Z, extensionend - k, k)
                extensionend = k + n
                i = i + 1
            end

            for z = 0, extensionend - 1 do vecPush(clique, data.Z[z]) end
        end
        -- #endif

        local rhs = 1
        runcliquesubsumption = self.cliques.n > 2
        vecClear(inds)
        vecClear(vals)

        for k = 0, clique.n - 1 do
            local v = clique[k]
            vecPush(inds, v.col)
            if v.val == 0 then
                vecPush(vals, -1)
                rhs = rhs - 1
            else
                vecPush(vals, 1)
            end
        end

        rhs = math_floor(rhs + 0.5)

        cutpool:addCut(mipsolver, inds, vals, inds.n, rhs, true, false, false)
    end

    localNumNeighbourhoodQueries = localNumNeighbourhoodQueries + data.numNeighbourhoodQueries

    if runcliquesubsumption and randgen == self.randgen then
        for c = 0, data.cliques.n - 1 do
            local clique = data.cliques[c]
            local nremoved = self:runCliqueSubsumption(globaldom, clique)

            if clique.n ~= 0 then
                if nremoved ~= 0 then self:doAddClique(clique, clique.n, false, -1) end
            end
        end
    end
    return localNumNeighbourhoodQueries
end

function HighsCliqueTable:computeMaximalCliques(vars, feastol)
    -- return if there are no variables
    if vars.n == 0 then return vec() end

    -- find max column index in clique variables
    local maxcolindex = 0
    for k = 0, vars.n - 1 do maxcolindex = math_max(vars[k].col, maxcolindex) end

    -- set up data
    local sol = H.vecNew(maxcolindex + 1, 0.0)
    for k = 0, vars.n - 1 do sol[vars[k].col] = vars[k].val end
    local data = BronKerboschData.new(sol)
    data.feastol = feastol

    for k = 0, vars.n - 1 do
        local var = vars[k]
        if not (self.colsubstituted[var.col] ~= 0 or self.colDeleted[var.col]) then
            if self:numCliques(var) ~= 0 then vecPush(data.P, var) end
        end
    end

    self:bronKerboschRecurse(data, data.P.n, nil, 0)

    return data.cliques
end

function HighsCliqueTable:addImplications(domain, col, val)
    local v = newCliqueVar(col, val)
    local HighsBoundType = H.HighsBoundType
    local Reason = H.HighsDomain.Reason

    while self.colsubstituted[v.col] ~= 0 do
        local subst = self.substitutions[self.colsubstituted[v.col] - 1]
        if v.val == 1 then v = subst.replace else v = subst.replace:complement() end
        if v.val == 1 then
            if domain.col_lower_[v.col] ~= 1.0 then
                domain:changeBound(HighsBoundType.kLower, v.col, 1.0, Reason.cliqueTable(col, val))
                if domain:infeasible() then return end
            end
        else
            if domain.col_upper_[v.col] ~= 0.0 then
                domain:changeBound(HighsBoundType.kUpper, v.col, 0.0, Reason.cliqueTable(col, val))
                if domain:infeasible() then return end
            end
        end
    end

    local cliques, cliqueentries, colDeleted = self.cliques, self.cliqueentries, self.colDeleted
    -- Reason::cliqueTable(col, val), the same for every change below: one
    -- table for them all (a Reason is never changed after it is made, so the
    -- domain change stack holds the same values)
    local reason = Reason.cliqueTable(col, val)
    local doFixings = function(cliqueid)
        local start = cliques[cliqueid].start
        local end_ = cliques[cliqueid]["end"]

        for i = start, end_ - 1 do
            local e = cliqueentries[i]
            if not (e.col == v.col or colDeleted[e.col]) then
                if e.val == 1 then
                    if domain.col_upper_[e.col] ~= 0.0 then
                        domain:changeBound(HighsBoundType.kUpper, e.col, 0.0, reason)
                        if domain:infeasible() then return true end
                    end
                else
                    if domain.col_lower_[e.col] ~= 1.0 then
                        domain:changeBound(HighsBoundType.kLower, e.col, 1.0, reason)
                        if domain:infeasible() then return true end
                    end
                end
            end
        end

        return false
    end

    local infeas = self.invertedHashList[v:index()]:for_each(doFixings)

    if infeas then return end

    self.invertedHashListSizeTwo[v:index()]:for_each(doFixings)
end

function HighsCliqueTable:cleanupFixed(globaldom)
    local numcol = globaldom.col_upper_.n
    local oldnfixings = self.nfixings
    for i = 0, numcol - 1 do
        if i % 64 == 63 then H.tick() end -- (the port's yield point)
        if not (self.colDeleted[i] or not globaldom:isFixed(i)) and
            (globaldom.col_lower_[i] == 1.0 or globaldom.col_lower_[i] == 0.0) then
            local fixval = globaldom.col_lower_[i]
            local v = newCliqueVar(i, 1 - fixval)

            self:vertexInfeasible(globaldom, v.col, v.val)
            if globaldom:infeasible() then return end
        end
    end

    if self.nfixings ~= oldnfixings then self:propagateAndCleanup(globaldom) end
end

-- HighsInt getNumImplications(HighsInt col) const; HighsInt getNumImplications(HighsInt col, bool val) const
function HighsCliqueTable:getNumImplications(col, val)
    local cliques = self.cliques
    if val == nil then
        -- first count all cliques as one implication, so that cliques of size two
        -- are accounted for already
        local i0 = newCliqueVar(col, 0):index()
        local i1 = newCliqueVar(col, 1):index()
        local numimplics = self.numcliquesvar[i0] + self.numcliquesvar[i1]

        -- now loop over cliques larger than size two and add the cliquelength - 1 as
        -- additional implications
        local countImplics = function(cliqueid)
            local nimplics = cliques[cliqueid]:numActive() - 1
            nimplics = nimplics * (cliques[cliqueid].equality and 2 or 1)
            numimplics = numimplics + nimplics - 1
        end
        self.invertedHashList[i0]:for_each(countImplics)
        self.invertedHashList[i1]:for_each(countImplics)
        return numimplics
    end

    local iVal = newCliqueVar(col, val):index()

    -- each size two clique is one implication
    local numimplics = self.numcliquesvar[iVal]

    -- now loop over cliques larger than size two and add the cliquelength - 1 as
    -- additional implications
    self.invertedHashList[iVal]:for_each(function(cliqueid)
        local nimplics = cliques[cliqueid]:numActive() - 1
        nimplics = nimplics * (cliques[cliqueid].equality and 2 or 1)
        numimplics = numimplics + nimplics - 1
    end)

    return numimplics
end

--------------------------------------------------------------------------
-- merging
--------------------------------------------------------------------------
-- void runCliqueMerging(HighsDomain& globaldomain, std::vector<CliqueVar>& clique, bool equation = false)
-- void runCliqueMerging(HighsDomain& globaldomain)
function HighsCliqueTable:runCliqueMerging(globaldomain, clique, equation)
    if clique == nil then return self:runCliqueMergingAll(globaldomain) end
    local cliques, cliqueentries = self.cliques, self.cliqueentries
    local extensionstart = newCliqueVar(0, 0)
    local numcliques = kHighsIInf
    local iscandidate = self.iscandidate
    vecResize(iscandidate, self.invertedHashList.n, false)
    local neighbourhoodInds = vec()

    local initialCliqueSize = clique.n
    for i = 0, initialCliqueSize - 1 do
        if not globaldomain:isFixed(clique[i].col) then
            local thisNumClqs = self:numCliques(clique[i])
            if thisNumClqs < numcliques then
                numcliques = thisNumClqs
                extensionstart = clique[i]
            end
        end
    end

    if numcliques == kHighsIInf then
        vecClear(clique)
        return
    end

    for i = 0, initialCliqueSize - 1 do iscandidate[clique[i]:index()] = true end

    local addCands = function(cliqueid)
        local start = cliques[cliqueid].start
        local end_ = cliques[cliqueid]["end"]

        for i = start, end_ - 1 do
            if not (iscandidate[cliqueentries[i]:index()] or globaldomain:isFixed(cliqueentries[i].col)) then
                iscandidate[cliqueentries[i]:index()] = true
                vecPush(clique, cliqueentries[i])
            end
        end
    end

    self.invertedHashList[extensionstart:index()]:for_each(function(cliqueid) addCands(cliqueid) end)

    self.invertedHashListSizeTwo[extensionstart:index()]:for_each(function(cliqueid) addCands(cliqueid) end)

    local sizeWithCandidates = clique.n
    for i = 0, sizeWithCandidates - 1 do iscandidate[clique[i]:index()] = false end

    local i = 0
    while i ~= initialCliqueSize and initialCliqueSize < clique.n do
        H.tick() -- (the port's yield point)
        if not sameVar(clique[i], extensionstart) then
            local n
            n, self.numNeighbourhoodQueries = self:shrinkToNeighbourhood(neighbourhoodInds,
                self.numNeighbourhoodQueries, clique[i], clique, clique.n - initialCliqueSize, initialCliqueSize)
            local newSize = initialCliqueSize + n
            vecResize(clique, newSize)
        end
        i = i + 1
    end

    if initialCliqueSize < clique.n then
        -- todo, shuffle extension vars?
        shuffleAt(self.randgen, clique, initialCliqueSize, clique.n - initialCliqueSize)
        local i = initialCliqueSize
        while i < clique.n do
            local extvar = clique[i]
            i = i + 1

            local n
            n, self.numNeighbourhoodQueries = self:shrinkToNeighbourhood(neighbourhoodInds,
                self.numNeighbourhoodQueries, extvar, clique, clique.n - i, i)
            local newSize = i + n
            vecResize(clique, newSize)
        end
    end

    if equation then
        for i = initialCliqueSize, clique.n - 1 do self:vertexInfeasible(globaldomain, clique[i].col, clique[i].val) end
    else
        self:runCliqueSubsumption(globaldomain, clique)

        if clique.n ~= 0 then
            clique.n = removeIf(clique, 0, clique.n, function(v) return globaldomain:isFixedToVal(v.col, 1 - v.val) end)
        end
    end

    self:processInfeasibleVertices(globaldomain)
end

-- void runCliqueMerging(HighsDomain& globaldomain)
function HighsCliqueTable:runCliqueMergingAll(globaldomain)
    local cliques, cliqueentries = self.cliques, self.cliqueentries
    local extensionvars = vec()
    local iscandidate = self.iscandidate
    vecResize(iscandidate, self.invertedHashList.n, false)
    local neighbourhoodInds = vec()

    local numcliqueslots = cliques.n
    local maxNewEntries = self.numEntries + globaldomain:numModelNonzeros()
    local haveNonModelCliquesToMerge = false
    for k = 0, numcliqueslots - 1 do
        if k % 16 == 15 then H.tick() end -- (the port's yield point)
        local skip = false
        if cliques[k].start == -1 then skip = true end
        if not skip and not cliques[k].equality and cliques[k].origin == kHighsIInf then skip = true end
        if not skip and cliques[k].origin == -1 then
            haveNonModelCliquesToMerge = true
            skip = true
        end
        local numclqvars = 0
        if not skip then
            numclqvars = cliques[k]["end"] - cliques[k].start
            if numclqvars == 0 then skip = true end
        end

        if not skip then
            -- CliqueVar* clqvars = &cliqueentries[cliques[k].start]: clqvars[i] is cliqueentries[cstart + i]
            local cstart = cliques[k].start

            local extensionstart = cliqueentries[cstart]
            local numcliques = self:numCliques(cliqueentries[cstart])
            for i = 1, numclqvars - 1 do
                local thisNumClqs = self:numCliques(cliqueentries[cstart + i])
                if thisNumClqs < numcliques then
                    numcliques = thisNumClqs
                    extensionstart = cliqueentries[cstart + i]
                end
            end

            for i = 0, numclqvars - 1 do iscandidate[cliqueentries[cstart + i]:index()] = true end

            local addCands = function(cliqueid)
                local start = cliques[cliqueid].start
                local end_ = cliques[cliqueid]["end"]

                for i = start, end_ - 1 do
                    if not (iscandidate[cliqueentries[i]:index()] or globaldomain:isFixed(cliqueentries[i].col)) then
                        iscandidate[cliqueentries[i]:index()] = true
                        vecPush(extensionvars, cliqueentries[i])
                    end
                end
            end

            self.invertedHashList[extensionstart:index()]:for_each(function(cliqueid) addCands(cliqueid) end)

            self.invertedHashListSizeTwo[extensionstart:index()]:for_each(function(cliqueid) addCands(cliqueid) end)

            for i = 0, numclqvars - 1 do iscandidate[cliqueentries[cstart + i]:index()] = false end
            for e = 0, extensionvars.n - 1 do iscandidate[extensionvars[e]:index()] = false end

            local i = 0
            while i ~= numclqvars and extensionvars.n ~= 0 do
                if not sameVar(cliqueentries[cstart + i], extensionstart) then
                    local newSize
                    newSize, self.numNeighbourhoodQueries = self:shrinkToNeighbourhood(neighbourhoodInds,
                        self.numNeighbourhoodQueries, cliqueentries[cstart + i], extensionvars, extensionvars.n)
                    vecResize(extensionvars, newSize)
                end
                i = i + 1
            end

            if extensionvars.n ~= 0 then
                -- todo, shuffle extension vars?
                self.randgen:shuffle(extensionvars, extensionvars.n)
                local i = 0
                while i < extensionvars.n do
                    local extvar = extensionvars[i]
                    i = i + 1

                    local n
                    n, self.numNeighbourhoodQueries = self:shrinkToNeighbourhood(neighbourhoodInds,
                        self.numNeighbourhoodQueries, extvar, extensionvars, extensionvars.n - i, i)
                    vecResize(extensionvars, i + n)
                end
            end

            if cliques[k].equality then
                for e = 0, extensionvars.n - 1 do
                    local v = extensionvars[e]
                    self:vertexInfeasible(globaldomain, v.col, v.val)
                end
            else
                local originrow = cliques[k].origin
                cliques[k].origin = kHighsIInf

                local numExtensions = extensionvars.n
                for p = cliques[k].start, cliques[k]["end"] - 1 do vecPush(extensionvars, cliqueentries[p]) end
                local colDeleted = self.colDeleted
                extensionvars.n = removeIf(extensionvars, numExtensions, extensionvars.n,
                    function(clqvar) return colDeleted[clqvar.col] end)
                self:removeClique(k)

                -- callback for removing cliques
                local removeCliques = function(cliqueid) self:removeClique(cliqueid) end

                -- check extension
                local redundant, dominatingOrigin = self:cliqueSubsumption(extensionvars, removeCliques)

                if not redundant then
                    for e = 0, numExtensions - 1 do
                        vecPush(self.cliqueextensions, { first = originrow, second = extensionvars[e] })
                    end

                    extensionvars.n = removeIf(extensionvars, 0, extensionvars.n,
                        function(v) return globaldomain:isFixedToVal(v.col, 1 - v.val) end)

                    if extensionvars.n > 1 then
                        self:doAddClique(extensionvars, extensionvars.n, false, originrow)
                    end
                else
                    -- the extended clique is redundant, check if the row can be removed
                    if dominatingOrigin ~= kHighsIInf then
                        vecPush(self.deletedrows, originrow)
                    else
                        -- this clique is redundant in the cliquetable but its row is not
                        -- necessarily. Also there might be rows that have been deleted due to
                        -- being dominated by this row after adding the lifted entries so they
                        -- must be added to the cliqueextension vector
                        for e = 0, numExtensions - 1 do
                            vecPush(self.cliqueextensions, { first = originrow, second = extensionvars[e] })
                        end
                    end
                end
            end

            vecClear(extensionvars)
            self:processInfeasibleVertices(globaldomain)

            if self.numEntries >= maxNewEntries then break end
        end
    end

    if haveNonModelCliquesToMerge then
        for k = 0, numcliqueslots - 1 do
            if cliques[k].start ~= -1 and cliques[k].origin == -1 then
                vecClear(extensionvars)
                for p = cliques[k].start, cliques[k]["end"] - 1 do vecPush(extensionvars, cliqueentries[p]) end
                self:removeClique(k)
                self:runCliqueMerging(globaldomain, extensionvars)

                if extensionvars.n > 1 then self:doAddClique(extensionvars, extensionvars.n) end
            end
        end
    end
end

--------------------------------------------------------------------------
-- rebuilding
--------------------------------------------------------------------------
-- *this = std::move(other)
local function moveAssign(self, other)
    for key in pairs(self) do self[key] = nil end
    for key, value in pairs(other) do self[key] = value end
end

function HighsCliqueTable:rebuild(ncols, postSolveStack, globaldomain, orig2reducedcol, orig2reducedrow)
    local newCliqueTable = HighsCliqueTable.new(ncols)
    newCliqueTable:setinPresolveProbingFlag(self.inPresolveProbing)
    newCliqueTable:setMinEntriesForParallelism(self.minEntriesForParallelism)
    local cliques, cliqueentries = self.cliques, self.cliqueentries
    for i = 0, cliques.n - 1 do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        if cliques[i].start ~= -1 then
            local numActive = cliques[i]:numActive()

            for k = cliques[i].start, cliques[i]["end"] - 1 do
                local col = orig2reducedcol[cliqueentries[k].col]

                -- cliqueentries[k].col = ...: a new CliqueVar (stored ones are not changed in place)
                if self.colDeleted[cliqueentries[k].col] or col == -1 or not globaldomain:isBinary(col) or
                    not postSolveStack:isColLinearlyTransformable(col) then
                    cliqueentries[k] = newCliqueVar(kHighsIInf, cliqueentries[k].val)
                else
                    cliqueentries[k] = newCliqueVar(col, cliqueentries[k].val)
                end
            end

            local newend = removeIf(cliqueentries, cliques[i].start, cliques[i]["end"],
                function(v) return v.col == kHighsIInf end)
            local numvars = newend - cliques[i].start
            -- Preserve equality if all active entries survive, else relax to <=.
            if numvars > 1 then
                local origin = cliques[i].origin ~= kHighsIInf and -1 or kHighsIInf
                -- &cliqueentries[cliques[i].start]: the entries are copied out
                local clq = vec()
                assignVec(clq, cliqueentries, cliques[i].start, cliques[i].start + numvars)
                newCliqueTable:doAddClique(clq, numvars, numvars == numActive and cliques[i].equality, origin)
            end
        end
    end

    newCliqueTable:setAllowParallel(self.allowParallel)
    moveAssign(self, newCliqueTable)
end

function HighsCliqueTable:buildFrom(origModel, init)
    local ncols = init.colsubstituted.n
    local newCliqueTable = HighsCliqueTable.new(ncols)
    newCliqueTable:setinPresolveProbingFlag(self.inPresolveProbing)
    newCliqueTable:setMinEntriesForParallelism(self.minEntriesForParallelism)
    local ncliques = init.cliques.n
    local clqBuffer = vec()
    for i = 0, ncliques - 1 do
        if i % 16 == 15 then H.tick() end -- (the port's yield point)
        local c = init.cliques[i]
        if c.start ~= -1 and not (c:numActive() <= 1) then
            assignVec(clqBuffer, init.cliqueentries, c.start, c["end"])
            clqBuffer.n = removeIf(clqBuffer, 0, clqBuffer.n, function(v)
                return origModel.col_lower_[v.col] ~= 0.0 or origModel.col_upper_[v.col] ~= 1.0 or
                    init.colDeleted[v.col]
            end)
            if clqBuffer.n > 1 then
                local origin = c.origin ~= kHighsIInf and -1 or kHighsIInf
                newCliqueTable:doAddClique(clqBuffer, clqBuffer.n, false, origin)
            end
        end
    end

    newCliqueTable.colsubstituted = H.vecCopy(init.colsubstituted)
    newCliqueTable.substitutions = H.vecCopy(init.substitutions)
    -- Currently assume buildFrom is always used for sub-mips
    newCliqueTable:setAllowParallel(false)
    moveAssign(self, newCliqueTable)
end
