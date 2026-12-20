-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsHashTree.h, HiGHS 1.16.0. MIT licence.
--
-- template <typename K, typename V = void> class HighsHashTree: a hash array
-- mapped trie with the same shape and the same order of iteration as in HiGHS
-- (the hashes are those of HiGHS, see util/HighsHash.lua).
--
--   HighsHashTree.new()                        a tree whose keys are integers (or vectors or pairs of them)
--   HighsHashTree.new({ hash = f, equal = g }) other keys: f(key) returns hi, lo; g(a, b) returns a boolean
--   tree:insert(key [, value])                 returns false if the key is there
--   tree:insert_or_get(key [, value])          returns entry, inserted   (std::pair<ValueType*, bool> in C++)
--   tree:erase(key), tree:contains(key), tree:empty(), tree:clear()
--   tree:find(key)                             the entry or nil          (a pointer to the value in C++)
--   tree:find_common(other)                    an entry of this tree whose key is in both, or nil
--   tree:for_each(f)                           calls f(key, value, entry) for every entry, and stops and returns
--                                              what f returns as soon as that is neither nil nor false
--   tree:copy()                                the copy constructor; tree:assign(other) the copy assignment
--
-- An entry is a table { key_ = , value_ = } (H.HighsHashTableEntry); assign
-- entry.value_ to change the value. Mind that a C++ callback which returns
-- the integer 0 to go on must return false or nil here: 0 is true in Lua.
--
-- How the C++ is carried over: a NodePtr (a pointer with the node's type in
-- its low bits) is a node table with a field `type`, nil for kEmpty; a
-- NodePtr* (the place a node hangs from) is the table that holds it and the
-- key in it. The leaves InnerLeaf<1> .. InnerLeaf<4> differ only in capacity:
-- moving a leaf to the next size is a change of its `type`. The 64-bit
-- occupation flags are two 32-bit halves, `occHi` and `occLo`.
local H = LibILP.highs

local HighsHashHelpers = H.HighsHashHelpers
local HighsHashTableEntry = H.HighsHashTableEntry
local popcnt32 = HighsHashHelpers.popcnt32
local log2i = HighsHashHelpers.log2i
local band = bit.band
local floor = math.floor
local setmetatable, type = setmetatable, type

local TWO32 = 4294967296

local pow2 = {}
for i = 0, 64 do pow2[i] = 2 ^ i end

-- enum Type
local kEmpty = 0
local kListLeaf = 1
local kInnerLeafSizeClass1 = 2
local kInnerLeafSizeClass2 = 3
local kInnerLeafSizeClass3 = 4
local kInnerLeafSizeClass4 = 5
local kBranchNode = 6

-- enum Constants
local kBitsPerLevel = 6
local kBranchFactor = 64
-- even though we could use up to 64 bits of the hash this would require
-- additional handling in the last levels to avoid negative shift values
-- up to 9 depth levels are Ok though as up to index 8 the
-- get_hash_chunks16() function shifts right by a non-negative amount
local kMaxDepth = 9
local kMinLeafSize = 6
local kLeafBurstThreshold = 54

local HighsHashTree = {}
HighsHashTree.__index = HighsHashTree
H.HighsHashTree = HighsHashTree

HighsHashTree.Type = {
    kEmpty = kEmpty,
    kListLeaf = kListLeaf,
    kInnerLeafSizeClass1 = kInnerLeafSizeClass1,
    kInnerLeafSizeClass2 = kInnerLeafSizeClass2,
    kInnerLeafSizeClass3 = kInnerLeafSizeClass3,
    kInnerLeafSizeClass4 = kInnerLeafSizeClass4,
    kBranchNode = kBranchNode,
}
HighsHashTree.Constants = {
    kBitsPerLevel = kBitsPerLevel,
    kBranchFactor = kBranchFactor,
    kMaxDepth = kMaxDepth,
    kMinLeafSize = kMinLeafSize,
    kLeafBurstThreshold = kLeafBurstThreshold,
}

-- static uint8_t get_hash_chunk(uint64_t hash, int pos)
--
-- (For speed in Lua, here and in the occupation flags below, floor(x / p)
-- of a whole x >= 0 and a power of two p is written (x - x % p) / p, and
-- the test floor(x / p) % 2 == 0 is x % (2 p) < p: the same values,
-- exactly, without a call of math.floor.)
local function get_hash_chunk(hhi, hlo, pos)
    -- (hash >> (64 - kBitsPerLevel - pos * kBitsPerLevel)) & (kBranchFactor - 1)
    local shift = 58 - pos * 6
    if shift >= 32 then
        local p = pow2[shift - 32]
        return (hhi - hhi % p) / p % 64
    end
    local p = pow2[shift]
    return ((hlo - hlo % p) / p + (hhi % p) * pow2[32 - shift]) % 64
end

-- static uint16_t get_hash_chunks16(uint64_t hash, int pos)
local function get_hash_chunks16(hhi, hlo, pos)
    -- (hash >> (48 - pos * kBitsPerLevel))
    local shift = 48 - pos * 6
    if shift >= 32 then
        local p = pow2[shift - 32]
        return (hhi - hhi % p) / p % 65536
    end
    local p = pow2[shift]
    return ((hlo - hlo % p) / p + (hhi % p) * pow2[32 - shift]) % 65536
end

-- static uint8_t get_first_chunk16(uint16_t chunks) { return chunks >> (16 - kBitsPerLevel); }
local function get_first_chunk16(chunks) return (chunks - chunks % 1024) / 1024 end

-- static void set_hash_chunk(uint64_t& hash, uint64_t chunk, int chunkPos): returns the hash
local function set_hash_chunk(hhi, hlo, chunk, chunkPos)
    local u64 = H.u64
    local shiftAmount = 60 - kBitsPerLevel - chunkPos * kBitsPerLevel
    local _, slo = u64.shr(hhi, hlo, shiftAmount)
    chunk = bit.bxor(chunk, slo % 64) % TWO32
    local chi, clo = u64.shl(0, chunk, shiftAmount)
    return u64.bxor(hhi, hlo, chi, clo)
end
HighsHashTree.get_hash_chunk = get_hash_chunk
HighsHashTree.get_hash_chunks16 = get_hash_chunks16
HighsHashTree.get_first_chunk16 = get_first_chunk16
HighsHashTree.set_hash_chunk = set_hash_chunk

-- struct Occupation: the methods take the node that holds the flags
local function occ_set(node, pos)
    if pos >= 32 then
        local p = pow2[pos - 32]
        if node.occHi % pow2[pos - 31] < p then node.occHi = node.occHi + p end
    else
        local p = pow2[pos]
        if node.occLo % pow2[pos + 1] < p then node.occLo = node.occLo + p end
    end
end

local function occ_flip(node, pos)
    if pos >= 32 then
        local p = pow2[pos - 32]
        if node.occHi % pow2[pos - 31] < p then
            node.occHi = node.occHi + p
        else
            node.occHi = node.occHi - p
        end
    else
        local p = pow2[pos]
        if node.occLo % pow2[pos + 1] < p then
            node.occLo = node.occLo + p
        else
            node.occLo = node.occLo - p
        end
    end
end

local function occ_test(node, pos)
    if pos >= 32 then return node.occHi % pow2[pos - 31] >= pow2[pos - 32] end
    return node.occLo % pow2[pos + 1] >= pow2[pos]
end

-- int num_set_until(uint8_t pos) const { return popcnt(occupation >> pos); }
local function occ_num_set_until(node, pos)
    if pos >= 32 then
        local x, p = node.occHi, pow2[pos - 32]
        return popcnt32((x - x % p) / p)
    end
    local x, p = node.occLo, pow2[pos]
    return popcnt32(node.occHi) + popcnt32((x - x % p) / p)
end

-- int num_set_after(uint8_t pos) const { return popcnt(occupation << (63 - (pos))); }
local function occ_num_set_after(node, pos)
    if pos >= 32 then return popcnt32(node.occLo) + popcnt32(node.occHi % pow2[pos - 31]) end
    return popcnt32(node.occLo % pow2[pos + 1])
end

local function occ_num_set(node) return popcnt32(node.occHi) + popcnt32(node.occLo) end

-- static constexpr int entries_to_size_class(unsigned int numEntries)
local function entries_to_size_class(numEntries)
    -- 1 + unsigned(numEntries + ((kLeafBurstThreshold - kMinLeafSize) / 3 - kMinLeafSize - 1)) /
    --         ((kLeafBurstThreshold - kMinLeafSize) / 3)
    return 1 + floor((numEntries + 9) / 16)
end

-- InnerLeaf<kSizeClass>::capacity(), by node type
local capacity = {
    [kInnerLeafSizeClass1] = 6,
    [kInnerLeafSizeClass2] = 22,
    [kInnerLeafSizeClass3] = 38,
    [kInnerLeafSizeClass4] = 54,
}
local kCapacity1 = 6

-- the leaf stores entries the same way as inner nodes
-- but handles collisions on the occupation flag like a
-- linear probing hash table.
-- Since the occupation flag has 64 bits and we only use
-- 15 collisions should be rare and most often we won't need
-- to do a linear scan and key comparisons at all
local function newInnerLeaf(sizeClass)
    return { type = kInnerLeafSizeClass1 + sizeClass - 1, occHi = 0, occLo = 0, size = 0, hashes = { [0] = 0 }, entries = {} }
end

local function leaf_move_backward(leaf, first, last)
    -- move elements backwards
    local entries, hashes = leaf.entries, leaf.hashes
    for i = last, first + 1, -1 do
        entries[i] = entries[i - 1]
        hashes[i] = hashes[i - 1]
    end
end

-- bool find_key(const K& key, const uint16_t& hash, int& pos) const: returns found, pos
local function leaf_find_key(tree, leaf, key, hash, pos)
    -- find key
    local size, hashes, entries, equal = leaf.size, leaf.hashes, leaf.entries, tree.equal_
    while pos ~= size and hashes[pos] == hash do
        if equal(key, entries[pos].key_) then return true, pos end
        pos = pos + 1
    end
    return false, pos
end

-- std::pair<ValueType*, bool> insert_entry(uint64_t fullHash, int hashPos, Entry& entry)
local function leaf_insert_entry(tree, leaf, hhi, hlo, hashPos, entry)
    local hash = get_hash_chunks16(hhi, hlo, hashPos)
    local hashChunk = get_first_chunk16(hash)
    local hashes = leaf.hashes

    local pos = occ_num_set_until(leaf, hashChunk)

    if occ_test(leaf, hashChunk) then
        -- since the occupation flag is set we need to start searching from
        -- pos-1 and can rely on a hash chunk with the same value existing for
        -- the scan
        pos = pos - 1
        while hashes[pos] > hash do pos = pos + 1 end

        local found
        found, pos = leaf_find_key(tree, leaf, entry.key_, hash, pos)
        if found then return leaf.entries[pos], false end
    else
        occ_set(leaf, hashChunk)

        if pos < leaf.size then
            while hashes[pos] > hash do pos = pos + 1 end
        end
    end

    if pos < leaf.size then leaf_move_backward(leaf, pos, leaf.size) end
    leaf.entries[pos] = entry
    hashes[pos] = hash
    leaf.size = leaf.size + 1
    hashes[leaf.size] = 0

    return entry, true
end

-- ValueType* find_entry(uint64_t fullHash, int hashPos, const K& key)
local function leaf_find_entry(tree, leaf, hhi, hlo, hashPos, key)
    local hash = get_hash_chunks16(hhi, hlo, hashPos)
    local hashChunk = get_first_chunk16(hash)
    if not occ_test(leaf, hashChunk) then return nil end

    local hashes = leaf.hashes
    local pos = occ_num_set_until(leaf, hashChunk) - 1
    while hashes[pos] > hash do pos = pos + 1 end

    local found
    found, pos = leaf_find_key(tree, leaf, key, hash, pos)
    if found then return leaf.entries[pos] end

    return nil
end

-- bool erase_entry(uint64_t fullHash, int hashPos, const K& key)
local function leaf_erase_entry(tree, leaf, hhi, hlo, hashPos, key)
    local hash = get_hash_chunks16(hhi, hlo, hashPos)
    local hashChunk = get_first_chunk16(hash)
    if not occ_test(leaf, hashChunk) then return false end

    local hashes, entries = leaf.hashes, leaf.entries
    local startPos = occ_num_set_until(leaf, hashChunk) - 1
    while get_first_chunk16(hashes[startPos]) > hashChunk do startPos = startPos + 1 end

    local pos = startPos
    while hashes[pos] > hash do pos = pos + 1 end

    local found
    found, pos = leaf_find_key(tree, leaf, key, hash, pos)
    if not found then return false end

    leaf.size = leaf.size - 1
    local size = leaf.size
    if pos < size then
        for i = pos, size - 1 do
            entries[i] = entries[i + 1]
            hashes[i] = hashes[i + 1]
        end
        if get_first_chunk16(hashes[startPos]) ~= hashChunk then occ_flip(leaf, hashChunk) end
    elseif startPos == pos then
        occ_flip(leaf, hashChunk)
    end
    entries[size] = nil

    hashes[size] = 0
    return true
end

-- void rehash(int hashPos)
local function leaf_rehash(tree, leaf, hashPos)
    -- function needs to possibly reorder elements by a different hash value
    -- chances are very high we are already ordered correctly as we use 16
    -- bits of the hash and one level is uses 6 bits, so the new values
    -- are guaranteed to be ordered correctly by their 10 most significant
    -- bits if increasing the hash position by 1 and only if the 10 bits of
    -- the hash had a collision the new 6 bits might break a tie differently.
    -- It is, however, important to maintain the exact ordering as otherwise
    -- elements may not be found.
    local hashes, entries, size = leaf.hashes, leaf.entries, leaf.size
    local compute_hash = tree.hash_
    leaf.occHi, leaf.occLo = 0, 0
    for i = 0, size - 1 do
        local hhi, hlo = compute_hash(entries[i].key_)
        hashes[i] = get_hash_chunks16(hhi, hlo, hashPos)
        occ_set(leaf, get_first_chunk16(hashes[i]))
    end

    local i = 0
    while i < size do
        local hashChunk = get_first_chunk16(hashes[i])
        local pos = occ_num_set_until(leaf, hashChunk) - 1

        -- if the position is after i the element definitely comes later, so we
        -- swap it to that position and proceed without increasing i until
        -- eventually an element appears that comes at position i or before
        if pos > i then
            hashes[pos], hashes[i] = hashes[i], hashes[pos]
            entries[pos], entries[i] = entries[i], entries[pos]
        else
            -- the position is before or at i, now check where the exact location
            -- should be for the ordering by hash so that the invariant is that all
            -- elements up to i are properly sorted. Essentially insertion sort but
            -- with the modification of having a high chance to guess the correct
            -- position already using the occupation flags.
            while pos < i and hashes[pos] >= hashes[i] do pos = pos + 1 end

            -- if the final position is before i we need to move elements to
            -- make space at that position, otherwise nothing needs to be done but
            -- incrementing i increasing the sorted range by 1.
            if pos < i then
                local hash = hashes[i]
                local entry = entries[i]
                leaf_move_backward(leaf, pos, i)
                hashes[pos] = hash
                entries[pos] = entry
            end
            i = i + 1
        end
    end
end

-- struct ListNode { ListNode* next; HighsHashTableEntry<K, V> entry; }
-- struct ListLeaf { ListNode first; int count; }
local function newListLeaf(entry) return { type = kListLeaf, first = { next = nil, entry = entry }, count = 1 } end

local function getType(node)
    if node == nil then return kEmpty end
    return node.type
end

-- int NodePtr::numEntriesEstimate() const
local function numEntriesEstimate(node)
    local t = getType(node)
    if t == kEmpty then
        return 0
    elseif t == kListLeaf then
        return 1
    elseif t == kBranchNode then
        -- something large should be returned so that the number of entries
        -- is estimated above the threshold to merge when the parent checks
        -- its children after deletion
        return kBranchFactor
    else
        return capacity[t]
    end
end

-- int NodePtr::numEntries() const
local function numEntries(node)
    local t = getType(node)
    if t == kEmpty then
        return 0
    elseif t == kListLeaf then
        return node.count
    elseif t == kBranchNode then
        -- something large should be returned so that the number of entries
        -- is estimated above the threshold to merge when the parent checks
        -- its children after deletion
        return kBranchFactor
    else
        return node.size
    end
end

-- struct BranchNode { Occupation occupation; NodePtr children[]; }: children is a zero-based table
local function createBranchingNode(numChilds) return { type = kBranchNode, occHi = 0, occLo = 0, children = {} } end

-- static BranchNode* addChildToBranchNode(BranchNode* branch, uint8_t hashValue, int location):
-- makes room at `location`; the branch is changed in place (the C++ may reallocate it)
local function addChildToBranchNode(branch, hashValue, location)
    local rightChilds = occ_num_set_after(branch, hashValue)

    local children = branch.children
    for i = location + rightChilds, location + 1, -1 do children[i] = children[i - 1] end

    return branch
end

-- template <int SizeClass> static void mergeIntoLeaf(InnerLeaf<SizeClass>* leaf, int hashPos, NodePtr mergeNode)
local function mergeIntoLeaf(tree, leaf, hashPos, mergeNode)
    local compute_hash = tree.hash_
    local t = getType(mergeNode)
    if t == kListLeaf then
        local mergeLeaf = mergeNode
        local hhi, hlo = compute_hash(mergeLeaf.first.entry.key_)
        leaf_insert_entry(tree, leaf, hhi, hlo, hashPos, mergeLeaf.first.entry)
        local iter = mergeLeaf.first.next
        while iter ~= nil do
            local next = iter.next
            hhi, hlo = compute_hash(iter.entry.key_)
            leaf_insert_entry(tree, leaf, hhi, hlo, hashPos, iter.entry)
            iter = next
        end
    elseif t >= kInnerLeafSizeClass1 and t <= kInnerLeafSizeClass4 then
        local mergeLeaf = mergeNode
        for i = 0, mergeLeaf.size - 1 do
            local hhi, hlo = compute_hash(mergeLeaf.entries[i].key_)
            leaf_insert_entry(tree, leaf, hhi, hlo, hashPos, mergeLeaf.entries[i])
        end
    end
end

local function pastChunkEnd(leaf, i, pos) return i >= leaf.size or get_first_chunk16(leaf.hashes[i]) ~= pos end

-- static void advancePastCurrentHash(InnerLeaf<SizeClass>* leaf, int& i, int pos): returns i
local function advancePastCurrentHash(leaf, i, pos)
    local commonHash = leaf.hashes[i]
    i = i + 1
    while not pastChunkEnd(leaf, i, pos) and leaf.hashes[i] == commonHash do i = i + 1 end
    return i
end

local find_recurse

-- static HighsHashTableEntry<K, V>* findCommonInLeaf(InnerLeaf<SizeClass1>* leaf1, InnerLeaf<SizeClass2>* leaf2,
--                                                    int hashPos)
local function findCommonInLeafLeaf(tree, leaf1, leaf2, hashPos)
    local mhi = band(leaf1.occHi, leaf2.occHi) % TWO32
    local mlo = band(leaf1.occLo, leaf2.occLo) % TWO32
    if mhi == 0 and mlo == 0 then return nil end

    local equal = tree.equal_
    local hashes1, hashes2 = leaf1.hashes, leaf2.hashes
    local offset1 = -1
    local offset2 = -1
    while mhi ~= 0 or mlo ~= 0 do
        -- int pos = HighsHashHelpers::log2i(matchMask); matchMask ^= (uint64_t{1} << pos);
        local pos
        if mhi ~= 0 then
            pos = 32 + log2i(mhi)
            mhi = mhi - pow2[pos - 32]
        else
            pos = log2i(mlo)
            mlo = mlo - pow2[pos]
        end

        local i = occ_num_set_until(leaf1, pos) + offset1
        while get_first_chunk16(hashes1[i]) ~= pos do
            i = i + 1
            offset1 = offset1 + 1
        end

        local j = occ_num_set_until(leaf2, pos) + offset2
        while get_first_chunk16(hashes2[j]) ~= pos do
            j = j + 1
            offset2 = offset2 + 1
        end

        while true do
            if hashes1[i] > hashes2[j] then
                i = i + 1
            elseif hashes2[j] > hashes1[i] then
                j = j + 1
            else
                local iSave = i
                local jSave = j
                i = advancePastCurrentHash(leaf1, i, pos)
                j = advancePastCurrentHash(leaf2, j, pos)
                for ii = iSave, i - 1 do
                    for jj = jSave, j - 1 do
                        if equal(leaf1.entries[ii].key_, leaf2.entries[jj].key_) then return leaf1.entries[ii] end
                    end
                end
            end
            if pastChunkEnd(leaf1, i, pos) or pastChunkEnd(leaf2, j, pos) then break end
        end
    end

    return nil
end

-- static HighsHashTableEntry<K, V>* findCommonInLeaf(InnerLeaf<SizeClass>* leaf, NodePtr n2, int hashPos)
local function findCommonInLeaf(tree, leaf, n2, hashPos)
    local t = getType(n2)
    if t >= kInnerLeafSizeClass1 and t <= kInnerLeafSizeClass4 then
        return findCommonInLeafLeaf(tree, leaf, n2, hashPos)
    elseif t == kBranchNode then
        local branch = n2
        local mhi = band(branch.occHi, leaf.occHi) % TWO32
        local mlo = band(branch.occLo, leaf.occLo) % TWO32
        local compute_hash = tree.hash_

        local offset = -1
        while mhi ~= 0 or mlo ~= 0 do
            local pos
            if mhi ~= 0 then
                pos = 32 + log2i(mhi)
                mhi = mhi - pow2[pos - 32]
            else
                pos = log2i(mlo)
                mlo = mlo - pow2[pos]
            end

            local i = occ_num_set_until(leaf, pos) + offset
            while get_first_chunk16(leaf.hashes[i]) ~= pos do
                i = i + 1
                offset = offset + 1
            end

            local j = occ_num_set_until(branch, pos) - 1

            repeat
                local key = leaf.entries[i].key_
                local hhi, hlo = compute_hash(key)
                if find_recurse(tree, branch.children[j], hhi, hlo, hashPos + 1, key) then return leaf.entries[i] end
                i = i + 1
            until pastChunkEnd(leaf, i, pos)
        end
    end

    return nil
end

-- static NodePtr removeChildFromBranchNode(BranchNode* branch, int location, uint64_t hash, int hashPos)
local function removeChildFromBranchNode(tree, branch, location, hhi, hlo, hashPos)
    local newNode
    local newNumChild = occ_num_set(branch)
    local children = branch.children

    -- first check if we might be able to merge all children into one new leaf
    -- based on the node numbers and assuming all of them might be in the
    -- smallest size class
    if newNumChild * kCapacity1 <= kLeafBurstThreshold then
        -- since we have a good chance of merging we now check the actual size
        -- classes to see if that yields a number of entries at most the burst
        -- threshold
        local childEntries = 0
        for i = 0, newNumChild do
            childEntries = childEntries + numEntriesEstimate(children[i])
            if childEntries > kLeafBurstThreshold then break end
        end

        if childEntries < kLeafBurstThreshold then
            -- create a new merged inner leaf node containing all entries of
            -- children first recompute the number of entries, but this time access
            -- each child to get the actual number of entries needed and determine
            -- this nodes size class since before we estimated the number of child
            -- entries from the capacities of our child leaf node types which are
            -- stored in the branch nodes pointers directly and avoid unnecessary
            -- accesses of nodes that are not in cache.
            childEntries = 0
            for i = 0, newNumChild do childEntries = childEntries + numEntries(children[i]) end

            -- check again if we exceed due to the extremely unlikely case
            -- of having less than 5 list nodes with together more than 30 entries
            -- as list nodes are only created in the last depth level
            if childEntries < kLeafBurstThreshold then
                -- (As in HiGHS: a branch node that has lost its only child becomes an empty
                -- leaf here, not an empty node, and empty() is then false for a tree without entries.)
                local newLeaf = newInnerLeaf(entries_to_size_class(childEntries))
                newNode = newLeaf
                for i = 0, newNumChild do mergeIntoLeaf(tree, newLeaf, hashPos, children[i]) end

                return newNode
            end
        end
    end

    -- the child at `location` is taken out of the array of children
    for i = location, newNumChild - 1 do children[i] = children[i + 1] end
    children[newNumChild] = nil
    newNode = branch

    return newNode
end

-- static std::pair<ValueType*, bool> insert_into_leaf(NodePtr* insertNode, InnerLeaf<SizeClass>* leaf,
--                                                     uint64_t hash, int hashPos, HighsHashTableEntry<K, V>& entry)
local function insert_into_leaf(tree, leaf, hhi, hlo, hashPos, entry)
    if leaf.size == capacity[leaf.type] then
        local existingEntry = leaf_find_entry(tree, leaf, hhi, hlo, hashPos, entry.key_)
        if existingEntry then return existingEntry, false end

        -- InnerLeaf<SizeClass + 1>* newLeaf = new InnerLeaf<SizeClass + 1>(std::move(*leaf)); *insertNode = newLeaf;
        leaf.type = leaf.type + 1
        return leaf_insert_entry(tree, leaf, hhi, hlo, hashPos, entry)
    end

    return leaf_insert_entry(tree, leaf, hhi, hlo, hashPos, entry)
end

-- static std::pair<ValueType*, bool> insert_recurse(NodePtr* insertNode, uint64_t hash, int hashPos,
--                                                   HighsHashTableEntry<K, V>& entry)
-- insertNode is holder[slot]. The recursion at the end of the C++ function is the loop here.
local function insert_recurse(tree, holder, slot, hhi, hlo, hashPos, entry)
    local equal = tree.equal_
    local compute_hash = tree.hash_
    while true do
        local node = holder[slot]
        local t = getType(node)
        if t == kEmpty then
            if hashPos == kMaxDepth then
                local leaf = newListLeaf(entry)
                holder[slot] = leaf
                return leaf.first.entry, true
            else
                local leaf = newInnerLeaf(1)
                holder[slot] = leaf
                return leaf_insert_entry(tree, leaf, hhi, hlo, hashPos, entry)
            end
        elseif t == kListLeaf then
            local leaf = node
            local iter = leaf.first
            while true do
                -- check for existing key
                if equal(iter.entry.key_, entry.key_) then return iter.entry, false end

                if iter.next == nil then
                    -- reached the end of the list and key is not duplicate, so insert
                    iter.next = { next = nil, entry = entry }
                    leaf.count = leaf.count + 1
                    return iter.next.entry, true
                end
                iter = iter.next
            end
        elseif t == kInnerLeafSizeClass1 or t == kInnerLeafSizeClass2 or t == kInnerLeafSizeClass3 then
            return insert_into_leaf(tree, node, hhi, hlo, hashPos, entry)
        elseif t == kInnerLeafSizeClass4 then
            local leaf = node
            if leaf.size < capacity[kInnerLeafSizeClass4] then
                return leaf_insert_entry(tree, leaf, hhi, hlo, hashPos, entry)
            end

            local existingEntry = leaf_find_entry(tree, leaf, hhi, hlo, hashPos, entry.key_)
            if existingEntry then return existingEntry, false end

            local hashChunk = get_hash_chunk(hhi, hlo, hashPos)

            -- Occupation occupation = leaf->occupation; occupation.set(hashChunk);
            local branch = createBranchingNode(0)
            branch.occHi, branch.occLo = leaf.occHi, leaf.occLo
            occ_set(branch, hashChunk)
            local occupation = branch

            local branchSize = occ_num_set(occupation)

            holder[slot] = branch
            local children = branch.children

            if hashPos + 1 == kMaxDepth then
                for i = 0, branchSize - 1 do children[i] = nil end

                for i = 0, leaf.size - 1 do
                    local pos = occ_num_set_until(occupation, get_first_chunk16(leaf.hashes[i])) - 1
                    if getType(children[pos]) == kEmpty then
                        children[pos] = newListLeaf(leaf.entries[i])
                    else
                        local listLeaf = children[pos]
                        local newNode = { next = listLeaf.first.next, entry = listLeaf.first.entry }
                        listLeaf.first.next = newNode
                        listLeaf.first.entry = leaf.entries[i]
                        listLeaf.count = listLeaf.count + 1
                    end
                end

                local listLeaf

                local pos = occ_num_set_until(occupation, get_hash_chunk(hhi, hlo, hashPos)) - 1
                if getType(children[pos]) == kEmpty then
                    listLeaf = newListLeaf(entry)
                    children[pos] = listLeaf
                else
                    listLeaf = children[pos]
                    local newNode = { next = listLeaf.first.next, entry = listLeaf.first.entry }
                    listLeaf.first.next = newNode
                    listLeaf.first.entry = entry
                    listLeaf.count = listLeaf.count + 1
                end

                return listLeaf.first.entry, true
            end

            if branchSize > 1 then
                -- maxsize in one bucket = number of items - (num buckets-1)
                -- since each bucket has at least 1 item the largest one can only
                -- have all remaining ones After adding the item: If it does not
                -- collide
                local maxEntriesPerLeaf = 2 + leaf.size - branchSize

                if maxEntriesPerLeaf <= kCapacity1 then
                    -- all items can go into the smallest leaf size
                    for i = 0, branchSize - 1 do children[i] = newInnerLeaf(1) end

                    for i = 0, leaf.size - 1 do
                        local pos = occ_num_set_until(occupation, get_first_chunk16(leaf.hashes[i])) - 1
                        local ehi, elo = compute_hash(leaf.entries[i].key_)
                        leaf_insert_entry(tree, children[pos], ehi, elo, hashPos + 1, leaf.entries[i])
                    end

                    local pos = occ_num_set_until(occupation, get_hash_chunk(hhi, hlo, hashPos)) - 1
                    return leaf_insert_entry(tree, children[pos], hhi, hlo, hashPos + 1, entry)
                else
                    -- there are many collisions, determine the exact sizes first
                    local sizes = {}
                    for i = 0, capacity[kInnerLeafSizeClass4] do sizes[i] = 0 end
                    local own = occ_num_set_until(occupation, hashChunk) - 1
                    sizes[own] = sizes[own] + 1
                    for i = 0, leaf.size - 1 do
                        local pos = occ_num_set_until(occupation, get_first_chunk16(leaf.hashes[i])) - 1
                        sizes[pos] = sizes[pos] + 1
                    end

                    for i = 0, branchSize - 1 do children[i] = newInnerLeaf(entries_to_size_class(sizes[i])) end

                    for i = 0, leaf.size - 1 do
                        local pos = occ_num_set_until(occupation, get_first_chunk16(leaf.hashes[i])) - 1

                        local ehi, elo = compute_hash(leaf.entries[i].key_)
                        leaf_insert_entry(tree, children[pos], ehi, elo, hashPos + 1, leaf.entries[i])
                    end
                end

                local pos = occ_num_set_until(occupation, hashChunk) - 1
                holder, slot = children, pos
                hashPos = hashPos + 1
            else
                -- extremely unlikely that the new branch node only gets one
                -- child in that case create it and defer the insertion into
                -- the next depth
                children[0] = leaf
                holder, slot = children, 0
                hashPos = hashPos + 1
                leaf_rehash(tree, leaf, hashPos)
            end
        else -- kBranchNode
            local branch = node

            local hashChunk = get_hash_chunk(hhi, hlo, hashPos)
            local location = occ_num_set_until(branch, hashChunk)

            if occ_test(branch, hashChunk) then
                location = location - 1
            else
                branch = addChildToBranchNode(branch, hashChunk, location)

                branch.children[location] = nil
                occ_set(branch, hashChunk)
            end

            holder[slot] = branch
            holder, slot = branch.children, location
            hashPos = hashPos + 1
        end
    end
end

-- static void erase_recurse(NodePtr* erase_node, uint64_t hash, int hashPos, const K& key)
local function erase_recurse(tree, holder, slot, hhi, hlo, hashPos, key)
    local node = holder[slot]
    local t = getType(node)
    if t == kEmpty then
        return
    elseif t == kListLeaf then
        local leaf = node
        local equal = tree.equal_

        -- check for existing key
        local iter = leaf.first

        repeat
            local next = iter.next
            if equal(iter.entry.key_, key) then
                -- key found, decrease count
                leaf.count = leaf.count - 1
                -- (As in HiGHS: when the key is in the last node of a list with other nodes, the
                -- node stays linked and the key is still found. Keys only share a list when their
                -- hashes agree in 54 bits.)
                if next ~= nil then
                    -- if we have a next node after replace the entry in iter by
                    -- moving that node into it
                    iter.next = next.next
                    iter.entry = next.entry
                end

                break
            end

            iter = next
        until iter == nil

        if leaf.count == 0 then holder[slot] = nil end

        return
    elseif t == kInnerLeafSizeClass1 then
        local leaf = node
        if leaf_erase_entry(tree, leaf, hhi, hlo, hashPos, key) then
            if leaf.size == 0 then holder[slot] = nil end
        end

        return
    elseif t == kInnerLeafSizeClass2 or t == kInnerLeafSizeClass3 or t == kInnerLeafSizeClass4 then
        local leaf = node

        if leaf_erase_entry(tree, leaf, hhi, hlo, hashPos, key) then
            -- if (leaf->size == InnerLeaf<SizeClass - 1>::capacity()): move to the smaller leaf
            if leaf.size == capacity[t - 1] then leaf.type = t - 1 end
        end

        return
    else -- kBranchNode
        local branch = node

        local hashChunk = get_hash_chunk(hhi, hlo, hashPos)
        if not occ_test(branch, hashChunk) then return end

        local location = occ_num_set_until(branch, hashChunk) - 1
        erase_recurse(tree, branch.children, location, hhi, hlo, hashPos + 1, key)

        if getType(branch.children[location]) ~= kEmpty then return end

        occ_flip(branch, hashChunk)

        holder[slot] = removeChildFromBranchNode(tree, branch, location, hhi, hlo, hashPos)
    end
end

-- static ValueType* find_recurse(NodePtr node, uint64_t hash, int hashPos, const K& key)
find_recurse = function(tree, node, hhi, hlo, hashPos, key)
    while true do
        local t = getType(node)
        if t == kEmpty then
            return nil
        elseif t == kListLeaf then
            local equal = tree.equal_
            local iter = node.first
            repeat
                if equal(iter.entry.key_, key) then return iter.entry end
                iter = iter.next
            until iter == nil
            return nil
        elseif t == kBranchNode then
            local branch = node
            local hashChunk = get_hash_chunk(hhi, hlo, hashPos)
            if not occ_test(branch, hashChunk) then return nil end
            local location = occ_num_set_until(branch, hashChunk) - 1
            node = branch.children[location]
            hashPos = hashPos + 1
        else
            return leaf_find_entry(tree, node, hhi, hlo, hashPos, key)
        end
    end
end

-- static const HighsHashTableEntry<K, V>* find_common_recurse(NodePtr n1, NodePtr n2, int hashPos)
local function find_common_recurse(tree, n1, n2, hashPos)
    if getType(n1) > getType(n2) then n1, n2 = n2, n1 end

    local t = getType(n1)
    if t == kEmpty then
        return nil
    elseif t == kListLeaf then
        local compute_hash = tree.hash_
        local iter = n1.first
        repeat
            local hhi, hlo = compute_hash(iter.entry.key_)
            if find_recurse(tree, n2, hhi, hlo, hashPos, iter.entry.key_) then return iter.entry end
            iter = iter.next
        until iter == nil
        return nil
    elseif t == kBranchNode then
        local branch1 = n1
        local branch2 = n2

        local mhi = band(branch1.occHi, branch2.occHi) % TWO32
        local mlo = band(branch1.occLo, branch2.occLo) % TWO32

        while mhi ~= 0 or mlo ~= 0 do
            local pos
            if mhi ~= 0 then
                pos = 32 + log2i(mhi)
                mhi = mhi - pow2[pos - 32]
            else
                pos = log2i(mlo)
                mlo = mlo - pow2[pos]
            end

            local location1 = occ_num_set_until(branch1, pos) - 1
            local location2 = occ_num_set_until(branch2, pos) - 1

            local match = find_common_recurse(tree, branch1.children[location1], branch2.children[location2],
                hashPos + 1)
            if match ~= nil then return match end
        end

        return nil
    else
        return findCommonInLeaf(tree, n1, n2, hashPos)
    end
end

-- a copy of an entry, as the copy constructor of the entry makes it
local function copyEntry(entry) return entry:copy() end

-- static NodePtr copy_recurse(NodePtr node)
local function copy_recurse(node)
    local t = getType(node)
    if t == kEmpty then
        return nil
    elseif t == kListLeaf then
        local leaf = node

        local copyLeaf = newListLeaf(copyEntry(leaf.first.entry))
        copyLeaf.count = leaf.count

        local iter = leaf.first
        local copyIter = copyLeaf.first
        while iter.next ~= nil do
            copyIter.next = { next = nil, entry = copyEntry(iter.next.entry) }
            iter = iter.next
            copyIter = copyIter.next
        end

        return copyLeaf
    elseif t == kBranchNode then
        local branch = node
        local size = occ_num_set(branch)
        local newBranch = createBranchingNode(size)
        newBranch.occHi, newBranch.occLo = branch.occHi, branch.occLo
        for i = 0, size - 1 do newBranch.children[i] = copy_recurse(branch.children[i]) end

        return newBranch
    else
        local leaf = node
        local copyLeaf = { type = t, occHi = leaf.occHi, occLo = leaf.occLo, size = leaf.size, hashes = {}, entries = {} }
        for i = 0, leaf.size do copyLeaf.hashes[i] = leaf.hashes[i] end
        for i = 0, leaf.size - 1 do copyLeaf.entries[i] = copyEntry(leaf.entries[i]) end
        return copyLeaf
    end
end

-- static R for_each_recurse(NodePtr node, F&& f)
local function for_each_recurse(node, f)
    local t = getType(node)
    if t == kEmpty then
        return nil
    elseif t == kListLeaf then
        local iter = node.first
        repeat
            local entry = iter.entry
            local x = f(entry.key_, entry.value_, entry)
            if x then return x end
            iter = iter.next
        until iter == nil
    elseif t == kBranchNode then
        local branch = node
        local size = occ_num_set(branch)

        for i = 0, size - 1 do
            local x = for_each_recurse(branch.children[i], f)
            if x then return x end
        end
    else
        local leaf = node
        local entries = leaf.entries
        for i = 0, leaf.size - 1 do
            local entry = entries[i]
            local x = f(entry.key_, entry.value_, entry)
            if x then return x end
        end
    end

    return nil
end

-- (root, nil for an empty tree, is left out of the constructor: a field
-- given as nil there still takes a slot, and most trees stay empty)
function HighsHashTree.new(functions)
    local self = setmetatable({ hash_ = HighsHashHelpers.hash, equal_ = HighsHashHelpers.equal }, HighsHashTree)
    if functions then
        self.hash_ = functions.hash or self.hash_
        self.equal_ = functions.equal or self.equal_
    end
    return self
end

function HighsHashTree:insert(key, value)
    local entry = HighsHashTableEntry.new(key, value)
    local hhi, hlo = self.hash_(key)
    local _, inserted = insert_recurse(self, self, "root", hhi, hlo, 0, entry)
    return inserted
end

function HighsHashTree:insert_or_get(key, value)
    local entry = HighsHashTableEntry.new(key, value)
    local hhi, hlo = self.hash_(key)
    return insert_recurse(self, self, "root", hhi, hlo, 0, entry)
end

function HighsHashTree:erase(key)
    local hhi, hlo = self.hash_(key)

    erase_recurse(self, self, "root", hhi, hlo, 0, key)
end

function HighsHashTree:contains(key)
    local hhi, hlo = self.hash_(key)
    return find_recurse(self, self.root, hhi, hlo, 0, key) ~= nil
end

function HighsHashTree:find(key)
    local hhi, hlo = self.hash_(key)

    return find_recurse(self, self.root, hhi, hlo, 0, key)
end

function HighsHashTree:find_common(other) return find_common_recurse(self, self.root, other.root, 0) end

function HighsHashTree:empty() return getType(self.root) == kEmpty end

function HighsHashTree:clear() self.root = nil end

function HighsHashTree:for_each(f) return for_each_recurse(self.root, f) end

-- HighsHashTree(const HighsHashTree& other) : root(copy_recurse(other.root)) {}
function HighsHashTree:copy()
    local other = HighsHashTree.new({ hash = self.hash_, equal = self.equal_ })
    other.root = copy_recurse(self.root)
    return other
end

-- HighsHashTree& operator=(const HighsHashTree& other)
function HighsHashTree:assign(other)
    self.root = copy_recurse(other.root)
    return self
end

-- HighsHashTree& operator=(HighsHashTree&& other)
function HighsHashTree:move(other)
    self.root = other.root
    other.root = nil
    return self
end
