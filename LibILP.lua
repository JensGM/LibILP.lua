--[[
LibILP: a port to Lua of HiGHS (https://highs.dev), the open-source solver for
linear, mixed-integer and quadratic programming, for World of Warcraft addons.

The algorithms, the structure of the code and the tests are HiGHS's
(https://github.com/ERGO-Code/HiGHS). HiGHS is distributed under the MIT
licence and so is this port: see LICENSE. LibILP is not an official HiGHS
release.

This file sets the library up: the global `LibILP` and the namespace the port
lives in. The port is in the files under src/, which mirror the HiGHS source
tree. PORTING.md is the guide to it.
--]]

local VERSION = 1

local lib = rawget(_G, "LibILP")
if type(lib) == "table" and (lib.version or 0) >= VERSION then return end
lib = lib or {}
lib.version = VERSION
LibILP = lib

-- The port lives in LibILP.highs (`H` in every file under src/): HiGHS's
-- classes, constants and helpers, under HiGHS's own names.
lib.highs = lib.highs or {}
-- Long loops call H.tick(): it gives the frame back when a solve is being
-- spread over frames, and returns true once the solve has been cancelled.
lib.highs.tick = lib.highs.tick or function() return false end

-- The clock the port's timer reads, in seconds. The game has no os.clock;
-- outside the game the host sets it (tests/load.lua does).
if not lib.highs.getWallTime and rawget(_G, "debugprofilestop") then
    lib.highs.getWallTime = function() return debugprofilestop() / 1000 end
end

-- What is not ported yet says so when it is called: the error names the
-- missing piece and points at the caller's line.
lib.highs.notPorted = lib.highs.notPorted or function(what)
    error("not ported: " .. what, 3)
end
-- A class that is not ported yet stands as a shell, so that the code and the
-- tests that use it run up to the point where they need it.
lib.highs.shell = lib.highs.shell or function(name)
    return { new = function() lib.highs.notPorted(name) end }
end

if rawget(_G, "LibStub") then
    -- Also reachable as LibStub("LibILP-2.0") for addons that use LibStub.
    local stub = LibStub:NewLibrary("LibILP-2.0", VERSION)
    if stub then setmetatable(stub, { __index = lib }) end
end
