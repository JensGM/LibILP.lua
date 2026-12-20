-- Ported from check/TestThrow.cpp, HiGHS 1.16.0. MIT licence.
--
-- The original checks that std::invalid_argument, std::logic_error and
-- std::bad_alloc are each caught by a handler for their own type and by a
-- handler for std::exception. Lua has no exception types: a throw is `error`
-- and every handler is `pcall`, so the two halves of the case differ only in
-- the C++. The case calls nothing of HiGHS, so it needs no pending guard.
dofile("tests/load.lua")()

local dev_run = false

-- Used in the .lp file reader
local function invalidArgument()
    error("Exception: invalid_argument")
end

-- Used in IPX
local function logicError()
    error("Exception: logic_error")
end

-- Used in IPX
local function badAlloc()
    error("std::bad_alloc")
end

TEST_CASE("ThrowCatch", "[highs_test_throw]", function()
    local ok
    -- catch (const std::invalid_argument& exception)
    ok = false
    if not pcall(invalidArgument) then ok = true end
    REQUIRE(ok)
    -- catch (const std::logic_error& exception)
    ok = false
    if not pcall(logicError) then ok = true end
    REQUIRE(ok)
    -- catch (const std::bad_alloc& exception)
    ok = false
    if not pcall(badAlloc) then ok = true end
    REQUIRE(ok)
    -- catch (const std::exception& exception)
    ok = false
    if not pcall(invalidArgument) then ok = true end
    REQUIRE(ok)
    ok = false
    if not pcall(logicError) then ok = true end
    REQUIRE(ok)
    ok = false
    if not pcall(badAlloc) then ok = true end
    REQUIRE(ok)
end)
