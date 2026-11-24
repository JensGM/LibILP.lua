-- Ported from check/TestHSet.cpp, HiGHS 1.16.0.
local H = dofile("tests/load.lua")("lp_data/HConst", "util/HSet")

local HSet = H.HSet

TEST_CASE("HSet", "[highs_test_hset]", function()
    local size = 5
    local max_entry = 10
    local set = HSet.new()
    REQUIRE(not set:setup(-1, max_entry))
    REQUIRE(not set:setup(0, max_entry))
    REQUIRE(not set:setup(size, -1))
    local debug = true
    -- Don't allow asserts so that debugging can be tested without
    -- triggering an assert!
    local allow_assert = false
    local log_file = nil
    local output_flag = false
    REQUIRE(set:setup(size, max_entry, output_flag, log_file, debug, allow_assert))
    REQUIRE(not set:add(-1))
    REQUIRE(set:add(0))
    REQUIRE(set:add(1))
    REQUIRE(not set:add(1))
    REQUIRE(set:add(3))
    REQUIRE(set:add(8))
    REQUIRE(set:add(7))
    REQUIRE(set:add(5))
    REQUIRE(set:add(11))
    REQUIRE(set:add(99))
    REQUIRE(not set:remove(4))
    REQUIRE(set:remove(3))
    REQUIRE(set:remove(11))
    REQUIRE(set:remove(0))
    -- Confirm that 8 is in the set
    REQUIRE(set:in_(8))
    REQUIRE(set:remove(8))
    -- Confirm that 8 is not in the set
    REQUIRE(not set:in_(8))
    -- Confirm that entry too small is not in the set
    REQUIRE(not set:in_(-1))
    -- Confirm that entry too big is not in the set
    REQUIRE(not set:in_(999))
    REQUIRE(set:remove(5))
    REQUIRE(set:remove(99))
    REQUIRE(set:remove(1))
    REQUIRE(set:remove(7))
    set:clear()
    REQUIRE(set:add(3))
    REQUIRE(set:add(8))
    REQUIRE(set:add(7))
    REQUIRE(set:add(5))
    set:print()
    local count = set:count()
    local entry = set:entry()
    local entry_size = entry.n
    REQUIRE(count == 4)
    REQUIRE(entry_size == 8)
    REQUIRE(entry[0] == 3)
    REQUIRE(entry[1] == 8)
    REQUIRE(entry[2] == 7)
    REQUIRE(entry[3] == 5)
end)
