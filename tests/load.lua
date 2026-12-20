-- Loads the library for a test, from the addon folder:
--
--   local H = dofile("tests/load.lua")("util/HVector", "util/HFactor")
--
-- loads LibILP.lua, src/util/HighsVec.lua (the vector helpers every file
-- uses), and then src/util/HVector.lua and src/util/HFactor.lua, in that
-- order, each only once however often it is asked for, and returns
-- LibILP.highs (the namespace of the port, `H` in every file).
--
-- Called with no names, it loads every file of LibILP.toc in the order listed
-- there, which is how the game loads the library; a file must therefore only
-- rely on files that come before it.
--
-- It also gives the port a way to the file system, which it does not have in
-- the game: H.readFile(path) returns the file's text (nil if it cannot be
-- opened), H.writeFile(path, text) writes it and returns true or false.
--
-- LIBILP_BUILD=build loads the library from the build step's output (the
-- same tree under build/: LibILP.lua, LibILP.toc, src/) instead of the
-- source. The build is made from the whole program, so it is always loaded
-- whole, in the order of its LibILP.toc.
local ROOT = os.getenv("LIBILP_BUILD")
ROOT = ROOT and ROOT ~= "" and (ROOT:gsub("/*$", "") .. "/") or ""
if not rawget(_G, "LibILP") then dofile(ROOT .. "LibILP.lua") end
local H = LibILP.highs
H.loaded = H.loaded or {}

local function load(name)
    if not H.loaded[name] then
        dofile(ROOT .. "src/" .. name .. ".lua")
        H.loaded[name] = true
    end
end
load("util/HighsVec")

H.readFile = function(path)
    local file = io.open(path, "rb")
    if not file then return nil end
    local text = file:read("*a")
    file:close()
    return text
end
-- The clock the port's timer reads: seconds. (In the game it is set from
-- debugprofilestop.)
H.getWallTime = function() return os.clock() end
H.writeFile = function(path, text)
    local file = io.open(path, "wb")
    if not file then return false end
    file:write(text)
    file:close()
    return true
end

-- With no names, the whole library is loaded, as the game loads it: every
-- file of LibILP.toc, in its order.
-- A file that does not load (it is being written) is reported once and the
-- rest still load, so that one broken file does not hide every test.
local function loadAll()
    for line in io.lines(ROOT .. "LibILP.toc") do
        local name = line:match("^src\\(.+)%.lua%s*$")
        if name then
            name = name:gsub("\\", "/")
            local ok, problem = pcall(load, name)
            if not ok and not H.loaded[name] then
                H.loaded[name] = "failed"
                print(("FAIL  src/%s.lua does not load: %s"):format(name, tostring(problem)))
            end
        end
    end
end

return function(...)
    if select("#", ...) == 0 or ROOT ~= "" then loadAll() end
    for index = 1, select("#", ...) do load((select(index, ...))) end
    return H
end
