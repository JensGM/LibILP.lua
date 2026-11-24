-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsRbTree.h (namespace highs), HiGHS 1.16.0. MIT licence.
--
-- A red-black tree over nodes that live in the implementation's own storage
-- and are named by an integer link, -1 for none.
--
-- The C++ class is a CRTP template, RbTree<Impl>: the implementation derives
-- from it and provides getRbTreeLinks(node) and getKey(node). In Lua the
-- implementation is a class whose metatable chain leads to H.RbTree (or
-- H.CacheMinRbTree):
--
--   local MyTree = setmetatable({}, { __index = H.RbTree })
--   MyTree.__index = MyTree
--   function MyTree.new(...)
--       local self = setmetatable({ ... }, MyTree)
--       H.RbTree.init(self, rootTable, rootKey)   -- RbTree<MyTree>(rootNode): the root link is rootTable[rootKey]
--       return self
--   end
--   function MyTree:getRbTreeLinks(node) return self.nodes[node].links end   -- an H.RbTreeLinks
--   function MyTree:getKey(node) return self.nodes[node].key end
--
-- The constructor takes references in C++ (LinkType& rootNode, and LinkType&
-- first for CacheMinRbTree): a reference is the table that holds the variable
-- and its key. H.CacheMinRbTree.init(self, rootTable, rootKey, firstTable, firstKey).
--
-- Keys are compared with `<`. An implementation whose KeyType is a std::pair
-- or a std::tuple returns a table from getKey and overrides
-- keyLess(a, b) with the lexicographic comparison.
--
-- find(key [, treeRoot]) returns the std::pair as two values: link, found.
--
-- Only integer links are ported (HiGHS uses no pointer links).
local H = LibILP.highs

local setmetatable = setmetatable

local kNoLink = -1

--------------------------------------------------------------------------
-- template <typename T> struct RbTreeLinks
--------------------------------------------------------------------------
-- The C++ packs the parent (plus one) and the colour bit into one unsigned
-- integer, parentAndColor. Here they are the two fields `parent` and `color`
-- (0 black, 1 red), read and written through the same methods.
local RbTreeLinks = {}
RbTreeLinks.__index = RbTreeLinks
H.RbTreeLinks = RbTreeLinks

RbTreeLinks.kLeft = 0
RbTreeLinks.kRight = 1

function RbTreeLinks.new()
    return setmetatable({ child = { [0] = kNoLink, [1] = kNoLink }, parent = kNoLink, color = 0 }, RbTreeLinks)
end

function RbTreeLinks.noLink() return kNoLink end

function RbTreeLinks:getColor() return self.color == 1 end

function RbTreeLinks:isBlack() return self.color == 0 end

function RbTreeLinks:isRed() return self.color == 1 end

function RbTreeLinks:makeRed() self.color = 1 end

function RbTreeLinks:makeBlack() self.color = 0 end

function RbTreeLinks:setColor(color) self.color = color and 1 or 0 end

function RbTreeLinks:setParent(p) self.parent = p end

function RbTreeLinks:getParent() return self.parent end

--------------------------------------------------------------------------
-- template <typename Impl> class RbTree
--------------------------------------------------------------------------
local RbTree = {}
RbTree.__index = RbTree
H.RbTree = RbTree

local kLeft = 0
local kRight = 1

-- RbTree(LinkType& rootNode) : rootNode(rootNode) {}
function RbTree.init(self, rootTable, rootKey)
    self.rootTable_ = rootTable
    self.rootKey_ = rootKey
end

-- getKey(x) < key
function RbTree:keyLess(a, b) return a < b end

local function isRed(self, node) return node ~= kNoLink and self:getRbTreeLinks(node).color == 1 end

local function isBlack(self, node) return node == kNoLink or self:getRbTreeLinks(node).color == 0 end

local function makeRed(self, node) self:getRbTreeLinks(node).color = 1 end

local function makeBlack(self, node) self:getRbTreeLinks(node).color = 0 end

-- void setColor(LinkType node, HighsUInt color), HighsUInt getColor(LinkType node): the colour is 0 or 1
local function setColor(self, node, color) self:getRbTreeLinks(node).color = color end

local function getColor(self, node) return self:getRbTreeLinks(node).color end

local function setParent(self, node, parent) self:getRbTreeLinks(node).parent = parent end

local function getParent(self, node) return self:getRbTreeLinks(node).parent end

local function getChild(self, node, dir) return self:getRbTreeLinks(node).child[dir] end

local function setChild(self, node, dir, child) self:getRbTreeLinks(node).child[dir] = child end

local function rotate(self, x, dir)
    local y = getChild(self, x, 1 - dir)
    local yDir = getChild(self, y, dir)
    setChild(self, x, 1 - dir, yDir)
    if yDir ~= kNoLink then setParent(self, yDir, x) end

    local pX = getParent(self, x)
    setParent(self, y, pX)

    if pX == kNoLink then
        self.rootTable_[self.rootKey_] = y
    else
        -- setChild(pX, Dir((x != getChild(pX, dir)) ^ dir), y);
        local side = dir
        if x ~= getChild(self, pX, dir) then side = 1 - dir end
        setChild(self, pX, side, y)
    end

    setChild(self, y, dir, x)
    setParent(self, x, y)
end

local function insertFixup(self, z)
    local pZ = getParent(self, z)
    while isRed(self, pZ) do
        local zGrandParent = getParent(self, pZ)

        local dir = (getChild(self, zGrandParent, kLeft) == pZ) and 1 or 0

        local y = getChild(self, zGrandParent, dir)
        if isRed(self, y) then
            makeBlack(self, pZ)
            makeBlack(self, y)
            makeRed(self, zGrandParent)
            z = zGrandParent
        else
            if z == getChild(self, pZ, dir) then
                z = pZ
                rotate(self, z, 1 - dir)
                pZ = getParent(self, z)
                zGrandParent = getParent(self, pZ)
            end

            makeBlack(self, pZ)
            makeRed(self, zGrandParent)
            rotate(self, zGrandParent, dir)
        end

        pZ = getParent(self, z)
    end

    makeBlack(self, self.rootTable_[self.rootKey_])
end

-- void transplant(LinkType u, LinkType v, LinkType& nilParent): returns nilParent
local function transplant(self, u, v, nilParent)
    local p = getParent(self, u)

    if p == kNoLink then
        self.rootTable_[self.rootKey_] = v
    else
        setChild(self, p, (u ~= getChild(self, p, kLeft)) and 1 or 0, v)
    end

    if v == kNoLink then
        nilParent = p
    else
        setParent(self, v, p)
    end
    return nilParent
end

local function deleteFixup(self, x, nilParent)
    while x ~= self.rootTable_[self.rootKey_] and isBlack(self, x) do
        local dir

        local p
        if x == kNoLink then
            p = nilParent
        else
            p = getParent(self, x)
        end
        dir = (x == getChild(self, p, kLeft)) and 1 or 0
        local w = getChild(self, p, dir)

        if isRed(self, w) then
            makeBlack(self, w)
            makeRed(self, p)
            rotate(self, p, 1 - dir)
            w = getChild(self, p, dir)
        end

        if isBlack(self, getChild(self, w, kLeft)) and isBlack(self, getChild(self, w, kRight)) then
            makeRed(self, w)
            x = p
        else
            if isBlack(self, getChild(self, w, dir)) then
                makeBlack(self, getChild(self, w, 1 - dir))
                makeRed(self, w)
                rotate(self, w, dir)
                w = getChild(self, p, dir)
            end
            setColor(self, w, getColor(self, p))
            makeBlack(self, p)
            makeBlack(self, getChild(self, w, dir))
            rotate(self, p, 1 - dir)
            x = self.rootTable_[self.rootKey_]
        end
    end

    if x ~= kNoLink then makeBlack(self, x) end
end

function RbTree:empty() return self.rootTable_[self.rootKey_] == kNoLink end

-- LinkType first(LinkType x) const, and LinkType first() const { return first(rootNode); }
function RbTree:first(x)
    if x == nil then x = self.rootTable_[self.rootKey_] end
    if x == kNoLink then return kNoLink end

    while true do
        local lX = getChild(self, x, kLeft)
        if lX == kNoLink then return x end
        x = lX
    end
end

-- LinkType last(LinkType x) const, and LinkType last() const { return last(rootNode); }
function RbTree:last(x)
    if x == nil then x = self.rootTable_[self.rootKey_] end
    if x == kNoLink then return kNoLink end

    while true do
        local rX = getChild(self, x, kRight)
        if rX == kNoLink then return x end
        x = rX
    end
end

function RbTree:successor(x)
    local y = getChild(self, x, kRight)
    if y ~= kNoLink then return RbTree.first(self, y) end

    y = getParent(self, x)
    while y ~= kNoLink and x == getChild(self, y, kRight) do
        x = y
        y = getParent(self, x)
    end

    return y
end

function RbTree:predecessor(x)
    local y = getChild(self, x, kLeft)
    if y ~= kNoLink then return RbTree.last(self, y) end

    y = getParent(self, x)
    while y ~= kNoLink and x == getChild(self, y, kLeft) do
        x = y
        y = getParent(self, x)
    end

    return y
end

-- std::pair<LinkType, bool> find(const KeyType& key, LinkType treeRoot) const, and
-- std::pair<LinkType, bool> find(const KeyType& key) const { return find(key, rootNode); }
function RbTree:find(key, treeRoot)
    if treeRoot == nil then treeRoot = self.rootTable_[self.rootKey_] end
    local y = kNoLink
    local x = treeRoot
    while x ~= kNoLink do
        local xKey = self:getKey(x)
        -- HighsInt cmp = 1 - (getKey(x) < key) + (key < getKey(x));
        local cmp = 1 - (self:keyLess(xKey, key) and 1 or 0) + (self:keyLess(key, xKey) and 1 or 0)
        if cmp == 0 then
            y = x
            x = getChild(self, y, kRight)
        elseif cmp == 1 then
            return x, true
        else
            y = x
            x = getChild(self, y, kLeft)
        end
    end

    return y, false
end

-- void link(LinkType z, LinkType parent), and void link(LinkType z), which
-- finds the parent first and then calls the implementation's link(z, parent)
function RbTree:link(z, parent)
    if parent == nil then
        local y = kNoLink
        local x = self.rootTable_[self.rootKey_]
        while x ~= kNoLink do
            y = x
            x = getChild(self, y, self:keyLess(self:getKey(x), self:getKey(z)) and 1 or 0)
        end

        -- static_cast<Impl*>(this)->link(z, y);
        return self:link(z, y)
    end
    setParent(self, z, parent)
    if parent == kNoLink then
        self.rootTable_[self.rootKey_] = z
    else
        setChild(self, parent, self:keyLess(self:getKey(parent), self:getKey(z)) and 1 or 0, z)
    end

    setChild(self, z, kLeft, kNoLink)
    setChild(self, z, kRight, kNoLink)
    makeRed(self, z)
    insertFixup(self, z)
end

function RbTree:unlink(z)
    local nilParent = kNoLink
    local y = z
    local yWasBlack = isBlack(self, y)
    local x

    if getChild(self, z, kLeft) == kNoLink then
        x = getChild(self, z, kRight)
        nilParent = transplant(self, z, x, nilParent)
    elseif getChild(self, z, kRight) == kNoLink then
        x = getChild(self, z, kLeft)
        nilParent = transplant(self, z, x, nilParent)
    else
        y = RbTree.first(self, getChild(self, z, kRight))
        yWasBlack = isBlack(self, y)
        x = getChild(self, y, kRight)
        if getParent(self, y) == z then
            if x == kNoLink then
                nilParent = y
            else
                setParent(self, x, y)
            end
        else
            nilParent = transplant(self, y, getChild(self, y, kRight), nilParent)
            local zRight = getChild(self, z, kRight)
            setChild(self, y, kRight, zRight)
            setParent(self, zRight, y)
        end
        nilParent = transplant(self, z, y, nilParent)
        local zLeft = getChild(self, z, kLeft)
        setChild(self, y, kLeft, zLeft)
        setParent(self, zLeft, y)
        setColor(self, y, getColor(self, z))
    end

    if yWasBlack then deleteFixup(self, x, nilParent) end
end

--------------------------------------------------------------------------
-- template <typename Impl> class CacheMinRbTree : public RbTree<Impl>
--------------------------------------------------------------------------
local CacheMinRbTree = setmetatable({}, { __index = RbTree })
CacheMinRbTree.__index = CacheMinRbTree
H.CacheMinRbTree = CacheMinRbTree

-- CacheMinRbTree(LinkType& rootNode, LinkType& first) : RbTree<Impl>(rootNode), first_(first) {}
function CacheMinRbTree.init(self, rootTable, rootKey, firstTable, firstKey)
    RbTree.init(self, rootTable, rootKey)
    self.firstTable_ = firstTable
    self.firstKey_ = firstKey
end

-- LinkType first() const { return first_; }; using RbTree<Impl>::first;
function CacheMinRbTree:first(x)
    if x == nil then return self.firstTable_[self.firstKey_] end
    return RbTree.first(self, x)
end

-- void link(LinkType z, LinkType parent); using RbTree<Impl>::link;
function CacheMinRbTree:link(z, parent)
    if parent == nil then return RbTree.link(self, z) end
    local first_ = self.firstTable_[self.firstKey_]
    if first_ == parent then
        if parent == kNoLink or self:keyLess(self:getKey(z), self:getKey(parent)) then
            self.firstTable_[self.firstKey_] = z
        end
    end

    RbTree.link(self, z, parent)
end

function CacheMinRbTree:unlink(z)
    if z == self.firstTable_[self.firstKey_] then self.firstTable_[self.firstKey_] = self:successor(z) end
    RbTree.unlink(self, z)
end
