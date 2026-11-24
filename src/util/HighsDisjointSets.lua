-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsDisjointSets.h, HiGHS 1.16.0. MIT licence.
--
-- Disjoint sets (union-find) over the items 0 .. numItems - 1, with full path
-- compression in getSet. The template parameter comes first (PORTING.md):
--
--   HighsDisjointSets<> sets;                 H.HighsDisjointSets.new()
--   HighsDisjointSets<> sets(n);              H.HighsDisjointSets.new(false, n)
--   HighsDisjointSets<true> sets(n);          H.HighsDisjointSets.new(true, n)
--
-- With kMinimalRepresentative a merged set is represented by its smaller
-- representative, otherwise by the representative of the larger set (union
-- by size; on equal sizes, the second item's).
local H = LibILP.highs

local setmetatable = setmetatable

local HighsDisjointSets = {}
HighsDisjointSets.__index = HighsDisjointSets
H.HighsDisjointSets = HighsDisjointSets

-- HighsDisjointSets() = default; HighsDisjointSets(HighsInt numItems) { reset(numItems); }
function HighsDisjointSets.new(kMinimalRepresentative, numItems)
    local self = setmetatable({
        kMinimalRepresentative = kMinimalRepresentative or false,
        sizes = { n = 0 },
        sets = { n = 0 },
        linkCompressionStack = { n = 0 },
    }, HighsDisjointSets)
    if numItems ~= nil then self:reset(numItems) end
    return self
end

function HighsDisjointSets:reset(numItems)
    -- sizes.assign(numItems, 1); sets.resize(numItems); std::iota(sets.begin(), sets.end(), 0);
    H.vecAssign(self.sizes, numItems, 1)
    local sets = self.sets
    for i = 0, numItems - 1 do sets[i] = i end
    sets.n = numItems
end

function HighsDisjointSets:getSet(item)
    local sets = self.sets
    local repr = sets[item]

    if repr ~= sets[repr] then
        local linkCompressionStack = self.linkCompressionStack
        repeat
            linkCompressionStack[linkCompressionStack.n] = item
            linkCompressionStack.n = linkCompressionStack.n + 1
            item = repr
            repr = sets[repr]
        until repr == sets[repr]

        repeat
            linkCompressionStack.n = linkCompressionStack.n - 1
            local i = linkCompressionStack[linkCompressionStack.n]
            sets[i] = repr
        until linkCompressionStack.n == 0

        sets[item] = repr
    end

    return repr
end

function HighsDisjointSets:getSetSize(set) return self.sizes[set] end

function HighsDisjointSets:merge(item1, item2)
    local repr1 = self:getSet(item1)
    local repr2 = self:getSet(item2)

    if repr1 == repr2 then return end

    local sets, sizes = self.sets, self.sizes
    if self.kMinimalRepresentative then
        if repr2 > repr1 then
            sets[repr2] = repr1
            sizes[repr1] = sizes[repr1] + sizes[repr2]
        else
            sets[repr1] = repr2
            sizes[repr2] = sizes[repr2] + sizes[repr1]
        end
    else
        if sizes[repr1] > sizes[repr2] then
            sets[repr2] = repr1
            sizes[repr1] = sizes[repr1] + sizes[repr2]
        else
            sets[repr1] = repr2
            sizes[repr2] = sizes[repr2] + sizes[repr1]
        end
    end
end
