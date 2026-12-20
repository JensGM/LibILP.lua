-- Ported from check/TestHighsHash.cpp, HiGHS 1.16.0.
local H = dofile("tests/load.lua")("lp_data/HConst", "util/HighsHash", "util/HighsHashTree")

local HighsHashHelpers = H.HighsHashHelpers
local HighsHashTree = H.HighsHashTree

-- std::sort on a vector
local function sortVec(v)
    local list = {}
    for i = 0, v.n - 1 do list[i + 1] = v[i] end
    table.sort(list)
    for i = 0, v.n - 1 do v[i] = list[i + 1] end
end

TEST_CASE("Highs_log2i", "[util]", function()
    -- test 32 bit and 64 bit values whoes log2 value should be floored
    local x = 12345
    local y = 1234567891011
    REQUIRE(HighsHashHelpers.log2i(x) == 13)
    REQUIRE(HighsHashHelpers.log2i(y) == 40)

    -- test 2^13 and 2^40 which should yield the same result
    x = 8192
    y = 1099511627776
    REQUIRE(HighsHashHelpers.log2i(x) == 13)
    REQUIRE(HighsHashHelpers.log2i(y) == 40)
end)

TEST_CASE("Highs_HashTree", "[util]", function()
    -- test 32 bit and 64 bit values whoes log2 value should be floored
    local htree = HighsHashTree.new()

    htree:insert(1)
    htree:insert(2)
    htree:insert(3)

    REQUIRE(not htree:contains(4))
    REQUIRE(htree:contains(1))
    REQUIRE(htree:contains(2))
    REQUIRE(htree:contains(3))

    htree:erase(2)
    REQUIRE(htree:contains(1))
    REQUIRE(not htree:contains(2))
    REQUIRE(htree:contains(3))

    REQUIRE(not htree:insert(1))
    REQUIRE(not htree:insert(3))

    local NUM_CHECK = 10000
    for i = 0, NUM_CHECK - 1 do
        htree:insert(i)
    end

    local test = H.vec()
    local testReference = H.vec()
    H.vecResize(testReference, NUM_CHECK)
    for i = 0, NUM_CHECK - 1 do testReference[i] = i end

    htree:for_each(function(key)
        H.vecPush(test, key)
        return false
    end)

    REQUIRE(test.n == NUM_CHECK)
    sortVec(test)
    REQUIRE(H.vecEqual(test, testReference))

    for i = 0, NUM_CHECK - 1 do
        REQUIRE(htree:contains(i))
    end

    H.vecClear(testReference)

    for i = 0, NUM_CHECK - 1 do
        if (i % 7) == 0 then
            REQUIRE(htree:contains(i))
            htree:erase(i)
            REQUIRE(not htree:contains(i))
        else
            H.vecPush(testReference, i)
        end
    end

    H.vecClear(test)
    htree:for_each(function(key)
        H.vecPush(test, key)
        return false
    end)

    REQUIRE(test.n == testReference.n)
    sortVec(test)
    REQUIRE(H.vecEqual(test, testReference))

    local htree2 = HighsHashTree.new()
    for i = 0, NUM_CHECK - 1 do
        if htree:contains(i) then
            REQUIRE((i % 7) ~= 0)
        else
            REQUIRE((i % 7) == 0)
            htree2:insert(i)
        end
    end

    local commonElement = htree:find_common(htree2)
    REQUIRE(commonElement == nil)

    for i = 0, NUM_CHECK - 1 do
        if i % 7 ~= 0 then
            htree2:insert(i)
            commonElement = htree:find_common(htree2)
            REQUIRE(commonElement ~= nil)
            REQUIRE(commonElement:key() == i)
            htree:erase(i)

            commonElement = htree:find_common(htree2)
            REQUIRE(commonElement == nil)
        end
    end

    -- HighsHashTree<int> htree3 = htree2;
    local htree3 = htree2:copy()

    for i = 0, NUM_CHECK - 1 do
        -- find returns a pointer to the value in the original: the entry here
        local a = htree2:find(i)
        local b = htree3:find(i)

        if a == b then
            REQUIRE(a == nil)
        else
            REQUIRE(a:value() == b:value())
        end
    end
end)

TEST_CASE("Highs_HashTree_findCommon_hash_collision", "[util]", function()
    -- findCommonInLeaf may not work when 16-bit hashes
    -- match but keys differ.

    -- These three keys all share the same top-16 bits of their 64-bit hash
    local keyA = 57501
    local keyB = 91344
    local keyC = 159347

    -- hash() returns the high and the low 32 bits: hash >> 48 is the top 16 bits of the high word
    local function top16(key)
        local hi = HighsHashHelpers.hash(key)
        return math.floor(hi / 65536)
    end
    REQUIRE(top16(keyA) == top16(keyB))
    REQUIRE(top16(keyA) == top16(keyC))

    local tree1 = HighsHashTree.new()
    local tree2 = HighsHashTree.new()

    tree1:insert(keyA)
    tree1:insert(keyB)
    tree2:insert(keyB)
    tree2:insert(keyC)

    REQUIRE(tree1:contains(keyB))
    REQUIRE(tree2:contains(keyB))

    -- Confirm that a common element exists
    local hasCommon = false
    tree1:for_each(function(k)
        if tree2:contains(k) then hasCommon = true end
    end)
    REQUIRE(hasCommon)

    -- find_common should find the common element in both orders
    local common = tree1:find_common(tree2)
    REQUIRE(common ~= nil)
    common = tree2:find_common(tree1)
    REQUIRE(common ~= nil)
end)
