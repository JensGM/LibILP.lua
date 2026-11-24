-- Runs the tests ported from HiGHS's own suite (reference/HiGHS/check/Test*.cpp).
-- From the addon folder:
--
--   luajit tests/ported.lua              every tests/ported/Test*.lua
--   luajit tests/ported.lua TestFactor   only the files, cases or tags containing that text
--
-- Exits with 1 if a case fails. Skipped cases are listed with their reason:
-- they stand for parts of HiGHS the port does not cover.
local catch = dofile("tests/catch.lua")
io.stdout:setvbuf("no")

local filter = arg[1]
local broken = 0
local files = {}
local list = io.popen("ls tests/ported/Test*.lua 2>/dev/null")
for path in list:lines() do files[#files + 1] = path end
list:close()

for _, path in ipairs(files) do
    -- A file is only loaded if it could hold what is asked for: by its name, or (cheaply) by its text.
    local wanted = not filter or path:find(filter, 1, true)
    if not wanted then
        local file = io.open(path)
        wanted = file:read("*a"):find(filter, 1, true) ~= nil
        file:close()
    end
    if wanted then
        -- A file that does not load (a syntax error, or it asks for a source
        -- file that is not written yet) is reported and counted as failed;
        -- the other files still run.
        local chunk, problem = loadfile(path)
        local ok = chunk ~= nil
        if ok then ok, problem = pcall(chunk) end
        if not ok then
            broken = broken + 1
            print(("FAIL  %s does not load: %s"):format(path, tostring(problem):gsub("\n.*", "")))
        end
    end
end

-- Files that are not ports of a HiGHS test file: the port's own checks.
catch.ownFiles(function(file)
    return file:find("TestPackage", 1, true) or file:find("TestFactorDirect", 1, true) or file:find("TestSelf", 1, true)
        or file:find("TestInterface", 1, true) or file:find("Oracle%.lua$") or file:find("Check%.lua$")
end)

local passed, failed, skipped = catch.run(filter)
local pending = catch.pending()
local own = catch.own()
print(("HiGHS's cases: %d passed, %d failed, %d skipped. The port's own: %d passed, %d failed, %d skipped."):format(
    passed - own.passed, failed - own.failed, skipped - own.skipped, own.passed, own.failed, own.skipped))
print(("%d passed, %d failed, %d skipped (%d of them pending, %d not applicable)%s"):format(passed, failed + broken, skipped, pending,
    skipped - pending, broken > 0 and (", %d files did not load"):format(broken) or ""))
os.exit(failed + broken == 0 and 0 or 1)
