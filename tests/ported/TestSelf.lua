-- Not from HiGHS: checks the test support itself (tests/catch.lua).
dofile("tests/load.lua")()

TEST_CASE("catch: sections run the case once each", "[self]", function()
    local runs = (rawget(_G, "__selfRuns") or 0) + 1
    __selfRuns = runs
    local entered = {}
    SECTION("first", function() entered[#entered + 1] = "first" end)
    SECTION("second", function() entered[#entered + 1] = "second" end)
    REQUIRE(#entered == 1)
    REQUIRE(entered[1] == (runs == 1 and "first" or "second"))
end)

TEST_CASE("catch: Approx is relative to the expected value", "[self]", function()
    REQUIRE(Approx(100.0001, 100))
    REQUIRE_FALSE(Approx(100.01, 100))
    REQUIRE(Approx(0.00001, 0, nil, 1e-4))
    REQUIRE_FALSE(Approx(0.00001, 0))
end)

TEST_CASE("catch: the namespace of the port is there", "[self]", function()
    REQUIRE(type(LibILP.highs) == "table")
    REQUIRE(LibILP.highs.tick() == false)
end)
