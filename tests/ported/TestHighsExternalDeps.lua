-- From check/TestHighsExternalDeps.cpp, HiGHS 1.16.0. MIT licence.
--
-- Not applicable (see PORTING.md, Scope): the file tests HighsExternalApi, the
-- loading of external native libraries (the "extras" shared library, BLAS,
-- Metis, ...) and the notices about them. Nothing of that exists in a Lua
-- library. Every case is kept by name and skipped.
--
-- In the original, "HighsExternalDeps-reload" is only compiled with
-- HIGHS_SHARED_EXTRAS_LIBRARY and HIGHS_TEST_EXTRAS_DIR defined.
dofile("tests/load.lua")()

local reason = "loading external native libraries: does not exist in Lua"

TEST_CASE("HighsExternalDeps-reload", "[highs_external_deps]", function() SKIP(reason) end)

TEST_CASE("HighsExternalDeps", "[highs_external_deps]", function() SKIP(reason) end)

TEST_CASE("HighsExternalDeps-thirdPartyNoticeHeader", "[highs_external_deps]", function() SKIP(reason) end)

TEST_CASE("HighsExternalDeps-getThirdPartyNoticeAll", "[highs_external_deps]", function() SKIP(reason) end)

TEST_CASE("HighsExternalDeps-getThirdPartyNoticeHipo", "[highs_external_deps]", function() SKIP(reason) end)

TEST_CASE("HighsExternalDeps-getMissingFeatures", "[highs_external_deps]", function() SKIP(reason) end)

TEST_CASE("HighsExternalDeps-isSubstringCase", "[highs_external_deps]", function() SKIP(reason) end)

TEST_CASE("HighsExternalDeps-openblasThreads", "[highs_external_deps]", function() SKIP(reason) end)
