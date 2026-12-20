-- From check/TestCAPI.c, HiGHS 1.16.0. MIT licence.
--
-- Not applicable (see PORTING.md, Scope): the file tests HiGHS's C interface
-- (highs/interfaces/highs_c_api.h), a binding that does not exist in Lua. What
-- the C interface reaches is the Highs class, which the other ported tests
-- drive directly.
--
-- The original is a C program without Catch2: main() calls its test functions
-- one after the other. Each of them is kept here as a case under its function
-- name, in the order main() calls them, and skipped. The tag is the name of
-- the test in check/CMakeLists.txt.
dofile("tests/load.lua")()

local reason = "the C interface: a binding that does not exist in Lua"

TEST_CASE("minimalApiIllegalLp", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testCallback", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("versionApi", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("minimalApiLp", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("minimalApiMip", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("minimalApiQp", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("fullApiOptions", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("fullApiLp", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("fullApiMip", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("fullApiQp", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("passPresolveGetLp", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("options", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testGetColsByRange", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testPassHessian", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testRanging", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testFeasibilityRelaxation", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testNames", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testGetModel", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testMultiObjective", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testQpIndefiniteFailure", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testDualRayTwice", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testDeleteRowResolveWithBasis", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testIis", "[capi_unit_tests]", function() SKIP(reason) end)

TEST_CASE("testFixedLp", "[capi_unit_tests]", function() SKIP(reason) end)

-- Defined in the original but not called: main() ends with the comment
-- "//  testSetSolution();".
TEST_CASE("testSetSolution", "[capi_unit_tests]", function() SKIP(reason) end)
