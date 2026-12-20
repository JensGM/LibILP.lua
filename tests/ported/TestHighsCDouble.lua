-- Ported from check/TestHighsCDouble.cpp, HiGHS 1.16.0.
local H = dofile("tests/load.lua")("lp_data/HConst", "util/HighsCDouble", "util/HighsHash", "util/HighsRandom")

local HighsCDouble = H.HighsCDouble
local HighsRandom = H.HighsRandom

local function testCeil(x)
    local ceil_x
    local double_x
    ceil_x = HighsCDouble.ceil(x):double()
    double_x = x:double()
    REQUIRE(ceil_x >= double_x)
    REQUIRE(HighsCDouble.ceil(x) >= x)
end

local function testFloor(x)
    local floor_x
    local double_x
    floor_x = HighsCDouble.floor(x):double()
    double_x = x:double()
    REQUIRE(floor_x <= double_x)
    REQUIRE(HighsCDouble.floor(x) <= x)
end

TEST_CASE("HighsCDouble-ceil", "[util]", function()
    local x
    x = HighsCDouble.new(-1e-34)
    testCeil(x)
    x = HighsCDouble.new(-1e-32)
    testCeil(x)
    x = HighsCDouble.new(-1e-30)
    testCeil(x)
    x = HighsCDouble.new(-1e-23)
    testCeil(x)
    x = HighsCDouble.new(-1e-12)
    testCeil(x)
    x = HighsCDouble.new(-1e-1)
    testCeil(x)
    x = HighsCDouble.new(-0.99)
    testCeil(x)

    x = HighsCDouble.new(0.99)
    testCeil(x)
    x = HighsCDouble.new(1e-1)
    testCeil(x)
    x = HighsCDouble.new(1e-12)
    testCeil(x)
    -- This and rest failed in #2041
    x = HighsCDouble.new(1e-23)
    testCeil(x)
    x = HighsCDouble.new(1e-30)
    testCeil(x)
    x = HighsCDouble.new(1e-32)
    testCeil(x)
    x = HighsCDouble.new(1e-34)
    testCeil(x)

    local rand = HighsRandom.new()
    for k = 0, 1000 - 1 do
        local man = rand:fraction()
        local power = 2 - rand:integer(5)
        local exp = math.pow(10, power)
        x = HighsCDouble.new(man * exp)
        testCeil(x)
    end
end)

TEST_CASE("HighsCDouble-floor", "[util]", function()
    local x

    x = HighsCDouble.new(1e-34)
    testFloor(x)
    x = HighsCDouble.new(1e-32)
    testFloor(x)
    x = HighsCDouble.new(1e-30)
    testFloor(x)
    x = HighsCDouble.new(1e-23)
    testFloor(x)
    x = HighsCDouble.new(1e-12)
    testFloor(x)
    x = HighsCDouble.new(1e-1)
    testFloor(x)
    x = HighsCDouble.new(0.99)
    testFloor(x)

    x = HighsCDouble.new(-0.99)
    testFloor(x)
    x = HighsCDouble.new(-1e-1)
    testFloor(x)
    x = HighsCDouble.new(-1e-12)
    testFloor(x)
    -- This and rest failed in #2041
    x = HighsCDouble.new(-1e-23)
    testFloor(x)
    x = HighsCDouble.new(-1e-30)
    testFloor(x)
    x = HighsCDouble.new(-1e-32)
    testFloor(x)
    x = HighsCDouble.new(-1e-34)
    testFloor(x)

    local rand = HighsRandom.new()
    for k = 0, 1000 - 1 do
        local man = rand:fraction()
        local power = 2 - rand:integer(5)
        local exp = math.pow(10, power)
        x = HighsCDouble.new(man * exp)
        testFloor(x)
    end
end)
