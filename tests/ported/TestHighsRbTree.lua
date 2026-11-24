-- Ported from check/TestHighsRbTree.cpp, HiGHS 1.16.0.
local H = dofile("tests/load.lua")("lp_data/HConst", "util/HighsHash", "util/HighsRandom", "util/HighsRbTree")

local HighsRandom = H.HighsRandom
local RbTree = H.RbTree
local RbTreeLinks = H.RbTreeLinks

-- struct Node { HighsInt key; RbTreeLinks<HighsInt> links; };
local function Node() return { key = 0, links = RbTreeLinks.new() } end

-- class MyRbTree : public RbTree<MyRbTree>, with KeyType = HighsInt and LinkType = HighsInt
local MyRbTree = setmetatable({}, { __index = RbTree })
MyRbTree.__index = MyRbTree

function MyRbTree.new()
    local self = setmetatable({ root = -1, nodes = H.vec() }, MyRbTree)
    -- MyRbTree() : RbTree<MyRbTree>(root) {}
    RbTree.init(self, self, "root")
    return self
end

function MyRbTree:getRbTreeLinks(node) return self.nodes[node].links end

function MyRbTree:getKey(node) return self.nodes[node].key end

function MyRbTree:insert(x)
    local p_first, p_second = self:find(x)

    if p_second then return false end

    local newNode = self.nodes.n
    H.vecPush(self.nodes, Node())
    self.nodes[self.nodes.n - 1].key = x
    self:link(newNode, p_first)
    return true
end

function MyRbTree:erase(node) self:unlink(node) end

function MyRbTree:contains(x)
    local _, found = self:find(x)
    return found
end

local function checkRbTree(tree, expectedKeys, numExpectedKeys)
    local keys = H.vec()
    if tree.root ~= -1 then REQUIRE(tree.nodes[tree.root].links:isBlack()) end

    local x = tree:first()
    while x ~= -1 do
        H.vecPush(keys, tree.nodes[x].key)
        if tree.nodes[x].links:isRed() then
            local lChild = tree.nodes[x].links.child[0]
            local rChild = tree.nodes[x].links.child[1]
            if lChild ~= -1 then REQUIRE(tree.nodes[lChild].links:isBlack()) end
            if rChild ~= -1 then REQUIRE(tree.nodes[rChild].links:isBlack()) end
        end
        x = tree:successor(x)
        REQUIRE(keys.n <= numExpectedKeys)
    end

    REQUIRE(keys.n == numExpectedKeys)
    -- std::sort(expectedKeys, expectedKeys + numExpectedKeys), in place
    local sorted = {}
    for i = 0, numExpectedKeys - 1 do sorted[i + 1] = expectedKeys[i] end
    table.sort(sorted)
    for i = 0, numExpectedKeys - 1 do expectedKeys[i] = sorted[i + 1] end
    local isOk = true
    for i = 0, keys.n - 1 do
        if keys[i] ~= expectedKeys[i] then isOk = false end
    end
    REQUIRE(isOk)
end

TEST_CASE("HighsRbTree", "[util]", function()
    local keys = H.vec()
    H.vecResize(keys, 1000)
    for i = 0, keys.n - 1 do keys[i] = i end

    local rand = HighsRandom.new()
    rand:shuffle(keys, keys.n)
    local rbTree = MyRbTree.new()

    for i = 0, keys.n - 1 do
        local x = keys[i]
        local inserted = rbTree:insert(x)
        REQUIRE(inserted)
        checkRbTree(rbTree, keys, i + 1)
    end

    -- randomly delete half of the elements and check the tree after each deletion

    for i = keys.n - 1, math.floor(keys.n / 2) + 1, -1 do
        local k = rand:integer(i + 1)
        keys[k], keys[i] = keys[i], keys[k]
        local x = keys[i]
        local node_first, node_second = rbTree:find(x)
        REQUIRE(node_second)
        rbTree:erase(node_first)
        checkRbTree(rbTree, keys, i)
    end
end)
