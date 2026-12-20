-- A small stand-in for Catch2, so that HiGHS's tests (check/Test*.cpp) can be
-- ported case by case with the same shape. Defines these globals:
--
--   TEST_CASE(name, tags, fn)   registers a case (tags as in the original, e.g. "[highs_test_factor]")
--   SECTION(name, fn)           as in Catch2, the case is run once for each of its top-level sections,
--                               each time from the top with only that section entered. (A section
--                               inside a section is simply run where it stands.)
--   REQUIRE(cond [, message])   fails the case and leaves it if cond is false or nil
--   REQUIRE_FALSE(cond [, message])
--   CHECK(cond [, message])     records a failure and goes on
--   CHECK_FALSE(cond [, message])
--   SKIP(reason)                leaves the case as skipped: for what is out of the port's scope
--   Approx(a, b [, epsilon [, margin]])   true if a is b as Catch's Approx(b) counts it:
--                               |a - b| <= max(margin, epsilon * |b|), epsilon 1.19e-5 by default
--
-- and returns a table with run(filter) to run what was registered.
local cases = {}
local current -- the case that is running
local pendingCount = 0

local SKIPPED = {}
local FAILED = {}

function TEST_CASE(name, tags, fn)
    if type(tags) == "function" then tags, fn = "", tags end
    cases[#cases + 1] = { name = name, tags = tags or "", fn = fn, file = (debug.getinfo(2, "S").short_src) }
end

function SECTION(name, fn)
    local run = current
    if run.depth > 0 then
        -- nested: run in place
        run.depth = run.depth + 1
        fn()
        run.depth = run.depth - 1
        return
    end
    run.seen = run.seen + 1
    if run.seen == run.want then
        run.section = name
        run.depth = 1
        fn()
        run.depth = 0
    end
end

local function where(level)
    local info = debug.getinfo(level + 1, "Sl")
    return ("%s:%d"):format(info.short_src, info.currentline)
end

local function failure(kind, message, level)
    local run = current
    run.failures[#run.failures + 1] = ("%s at %s%s%s"):format(kind, where(level + 1),
        run.section and (" [section " .. run.section .. "]") or "", message and (": " .. tostring(message)) or "")
end

function REQUIRE(cond, message)
    current.checks = current.checks + 1
    if not cond then
        failure("REQUIRE", message, 2)
        error(FAILED, 0)
    end
end

function REQUIRE_FALSE(cond, message)
    current.checks = current.checks + 1
    if cond then
        failure("REQUIRE_FALSE", message, 2)
        error(FAILED, 0)
    end
end

function CHECK(cond, message)
    current.checks = current.checks + 1
    if not cond then failure("CHECK", message, 2) end
end

function CHECK_FALSE(cond, message)
    current.checks = current.checks + 1
    if cond then failure("CHECK_FALSE", message, 2) end
end

function SKIP(reason)
    current.skipped = reason or "skipped"
    error(SKIPPED, 0)
end

function Approx(a, b, epsilon, margin)
    if type(a) ~= "number" or type(b) ~= "number" then return false end
    -- a NaN is not approximately anything (tested as H.isnan does, so that it
    -- also holds in the game's Lua, where a NaN compares equal to everything)
    local function isnan(x) return x ~= x or (x == 0 and x == 1) end
    if isnan(a) or isnan(b) then return false end
    if a == b then return true end
    local allowed = math.max(margin or 0, (epsilon or 1.19209290e-5) * math.abs(b))
    return math.abs(a - b) <= allowed
end

local function runCase(case)
    local run = { failures = {}, checks = 0, seen = 0, want = 1, depth = 0 }
    current = run
    local sections
    repeat
        run.seen, run.section, run.depth = 0, nil, 0
        local ok, problem = xpcall(case.fn, function(message)
            if message == FAILED or message == SKIPPED then return message end
            return debug.traceback(tostring(message), 2)
        end)
        if not ok and problem ~= FAILED and problem ~= SKIPPED then
            run.failures[#run.failures + 1] = "error" .. (run.section and (" [section " .. run.section .. "]") or "") .. ": " .. tostring(problem)
        end
        sections = run.seen
        run.want = run.want + 1
    until run.skipped or run.want > sections
    current = nil
    return run
end

local M = {}

-- Cases that are not from HiGHS (the port's own checks) are also counted
-- apart: ownFiles(fn) names them, fn(file) being true for such a file.
local isOwn
local own = { passed = 0, failed = 0, skipped = 0 }
function M.ownFiles(fn) isOwn = fn end
function M.own() return own end

-- Runs the registered cases whose name, tags or file contain `filter` (all
-- of them without one). Returns passed, failed, skipped.
function M.run(filter)
    local passed, failed, skipped = 0, 0, 0
    for _, case in ipairs(cases) do
        if not filter or case.name:find(filter, 1, true) or case.tags:find(filter, 1, true) or case.file:find(filter, 1, true) then
            local run = runCase(case)
            if isOwn and isOwn(case.file) then
                local outcome = #run.failures > 0 and "failed" or run.skipped and "skipped" or "passed"
                own[outcome] = own[outcome] + 1
            end
            if #run.failures > 0 then
                failed = failed + 1
                print(("FAIL  %s  (%s)"):format(case.name, case.file))
                for _, line in ipairs(run.failures) do print("        " .. line) end
            elseif run.skipped then
                skipped = skipped + 1
                -- "pending: ..." is work still to do; any other reason is a case that cannot apply.
                if tostring(run.skipped):find("^pending") then pendingCount = pendingCount + 1 end
                print(("skip  %s: %s"):format(case.name, run.skipped))
            else
                passed = passed + 1
                print(("ok    %s  (%d checks)"):format(case.name, run.checks))
            end
        end
    end
    return passed, failed, skipped
end

function M.count() return #cases end

-- How many of the skipped cases of the last run were pending.
function M.pending() return pendingCount end

return M
