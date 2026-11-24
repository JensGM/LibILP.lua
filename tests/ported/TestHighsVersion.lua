-- Ported from check/TestHighsVersion.cpp, HiGHS 1.16.0. MIT licence.
local H = dofile("tests/load.lua")()
local Highs = H.Highs

local dev_run = false

-- No commas in test case name.
TEST_CASE("HighsVersion", "[highs_version]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local version = H.highsVersion()
    local major = H.highsVersionMajor()
    local minor = H.highsVersionMinor()
    local patch = H.highsVersionPatch()
    local compilation = H.highsCompilationDate()
    local githash = H.highsGithash()
    -- The original builds this with a std::stringstream
    local local_version = major .. "." .. minor .. "." .. patch
    REQUIRE(major == H.HIGHS_VERSION_MAJOR)
    REQUIRE(minor == H.HIGHS_VERSION_MINOR)
    REQUIRE(patch == H.HIGHS_VERSION_PATCH)
    REQUIRE(githash == H.HIGHS_GITHASH)
    REQUIRE(version == local_version)
    -- Check that the corresponding methods
    local highs = Highs.new()
    local version0 = highs:version()
    REQUIRE(version0 == version)
    local major0 = highs:versionMajor()
    REQUIRE(major0 == major)
    local minor0 = highs:versionMinor()
    REQUIRE(minor0 == minor)
    local patch0 = highs:versionPatch()
    REQUIRE(patch0 == patch)
    local githash0 = highs:githash()
    REQUIRE(githash0 == githash)
    local compilation0 = highs:compilationDate()
    REQUIRE(compilation == compilation)
    local third_party_notice = highs:getThirdPartyNotice()
    REQUIRE(third_party_notice:find("Third-party components", 1, true) ~= nil)
end)

TEST_CASE("sizeof-highs-int", "[highs_version]", function()
    if not H.Highs then SKIP("pending: the Highs class (package 5)") end
    local highs = Highs.new()
    local sizeof_highs_int = highs:getSizeofHighsInt()
    -- #ifdef HIGHSINT64 in the original: the macro of HConfig.h is H.HIGHSINT64,
    -- nil where it is not defined
    if H.HIGHSINT64 then
        REQUIRE(sizeof_highs_int == 8)
    else
        REQUIRE(sizeof_highs_int == 4)
    end
end)
