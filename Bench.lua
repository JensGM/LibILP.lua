-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- A benchmark of the game's Lua and of a solve spread over frames, to compare the game with a
-- Lua 5.1 outside it. In the game: `/libilp bench [budget in ms]` (default 185). Outside it,
-- the same code through LibILP.pump:
--
--   lua-5.1 -e "dofile('tests/bit51.lua')" tests/benchgame.lua [budget in ms]
--
-- `/libilp bench gc [ms]` runs the solve with different collector pauses instead (see startGc).
-- In the game the lines go to a window with an edit box, to select and copy; outside it they
-- are printed.
--
-- Everything runs in jobs of LibILP.spawn / runAsync, so that no frame is held long. It prints:
--  * ns per operation of a few interpreter loops (the empty loop's cost subtracted, best of REPS);
--  * the cost of one clock read and of one H.tick with (interval 1) and without a clock read;
--  * the garbage collector: KiB in use, the pause and step multiplier (set and set back), the
--    time of one full collection;
--  * one fixed MIP built in code, solved three times through runAsync with the clock read every
--    1, 8 and 64 calls of H.tick: solver seconds (the time spent inside the job's resumes), wall
--    seconds, frames, the mean and largest slice, the mean gap between slices, nodes, LP
--    iterations, objective, and LUA_WARNING events counted during the solve (in the game).
local lib = LibILP
local H = lib.highs

local Bench = {}
lib.bench = Bench

local floor, format, concat = math.floor, string.format, table.concat
local rawget, pcall, tostring, type, collectgarbage = rawget, pcall, tostring, type, collectgarbage
local co_yield = coroutine.yield
local huge = math.huge

-- The clock Interface.lua reads (src/Interface.lua, systemClock), in seconds.
local profilestop = rawget(_G, "debugprofilestop")
local osLib = rawget(_G, "os")
local osClock = osLib and osLib.clock
local function clock()
    if profilestop then return profilestop() / 1000 end
    if osClock then return osClock() end
    return 0
end
local rawClock = profilestop or osClock

-- The output window of the game: the lines of the run in an edit box, to select and copy
-- (Ctrl+A, Ctrl+C). Made at the first line; nil outside the game.
local lines = {}
local window
local function showWindow()
    local CreateFrame, UIParent = rawget(_G, "CreateFrame"), rawget(_G, "UIParent")
    if not CreateFrame or not UIParent then return nil end
    if not window then
        local name = "LibILPBenchFrame"
        window = CreateFrame("Frame", name, UIParent, "ButtonFrameTemplate")
        window:SetSize(760, 360)
        window:SetPoint("CENTER")
        window:SetFrameStrata("DIALOG")
        window:SetToplevel(true)
        window:SetClampedToScreen(true)
        local hidePortrait, hideAttic = rawget(_G, "ButtonFrameTemplate_HidePortrait"), rawget(_G, "ButtonFrameTemplate_HideAttic")
        if hidePortrait then hidePortrait(window) end
        if hideAttic then hideAttic(window) end
        if type(window.Inset) == "table" then window.Inset:Hide() end
        if type(window.SetTitle) == "function" then
            window:SetTitle("LibILP benchmark")
        elseif type(window.TitleText) == "table" then
            window.TitleText:SetText("LibILP benchmark")
        end
        window:EnableMouse(true)
        window:SetMovable(true)
        window:RegisterForDrag("LeftButton")
        window:SetScript("OnDragStart", window.StartMoving)
        window:SetScript("OnDragStop", window.StopMovingOrSizing)
        local special = rawget(_G, "UISpecialFrames")
        if type(special) == "table" then special[#special + 1] = name end -- close on Escape
        local scroll = CreateFrame("ScrollFrame", nil, window, "UIPanelScrollFrameTemplate")
        scroll:SetPoint("TOPLEFT", 14, -30)
        scroll:SetPoint("BOTTOMRIGHT", -34, 14)
        local edit = CreateFrame("EditBox", nil, scroll)
        edit:SetMultiLine(true)
        edit:SetAutoFocus(false)
        edit:SetMaxLetters(0) -- no limit
        edit:SetMaxBytes(0)
        local font = rawget(_G, "ChatFontNormal")
        if font then edit:SetFontObject(font) end
        edit:SetWidth(700)
        edit:SetScript("OnEscapePressed", function() window:Hide() end)
        -- read-only: whatever is typed, the text stays as it was
        edit:SetScript("OnTextChanged", function(self, typed)
            if typed and self:GetText() ~= window.text then self:SetText(window.text) end
        end)
        scroll:SetScrollChild(edit)
        window.edit = edit
        window:SetScript("OnHide", function() edit:ClearFocus() end)
    end
    window:Show()
    return window
end

-- One line of output: the window in the game, print elsewhere (Bench.out can be replaced).
function Bench.out(text)
    local shown = showWindow()
    if shown then
        lines[#lines + 1] = text
        shown.text = concat(lines, "\n")
        shown.edit:SetText(shown.text)
    else
        local p = rawget(_G, "print")
        if p then p(text) end
    end
end
local function out(...) Bench.out(format(...)) end

---------------------------------------------------------------------------------------------------
-- Micro-benchmarks: each runs outer * 1000 times its body
---------------------------------------------------------------------------------------------------

local OUTER = 100 -- 100 000 operations per timed chunk
local REPS = 7    -- chunks per benchmark; the fastest counts

local array = {}
for i = 0, 999 do array[i] = i * 0.5 end
local object = { v = 3 }
function object:get(i) return self.v + i end
local upvalue = 2
local function closure(i) return i + upvalue end
local mfloor = math.floor
local bitLib = rawget(_G, "bit")
local band, bxor = bitLib and bitLib.band, bitLib and bitLib.bxor

local job -- the job of the micro-benchmarks, while it runs

local MICRO = {
    { "loop", function(n) for _ = 1, n do for i = 0, 999 do end end end },
    { "float", function(n)
        local x, a, b = 1, 0.999999, 1.5
        for _ = 1, n do for i = 0, 999 do x = x * a + b end end
        return x
    end },
    { "aread", function(n)
        local t, s = array, 0
        for _ = 1, n do for i = 0, 999 do s = s + t[i] end end
        return s
    end },
    { "awrite", function(n)
        local t = array
        for _ = 1, n do for i = 0, 999 do t[i] = i end end
    end },
    { "field", function(n)
        local o, s = object, 0
        for _ = 1, n do for i = 0, 999 do s = s + o.v end end
        return s
    end },
    { "method", function(n)
        local o, s = object, 0
        for _ = 1, n do for i = 0, 999 do s = o:get(i) end end
        return s
    end },
    { "closure", function(n)
        local f, s = closure, 0
        for _ = 1, n do for i = 0, 999 do s = f(i) end end
        return s
    end },
    { "Cfloor", function(n)
        local f, s = mfloor, 0
        for _ = 1, n do for i = 0, 999 do s = f(i) end end
        return s
    end },
    { "alloc", function(n)
        local t
        for _ = 1, n do for i = 0, 999 do t = { i, i } end end
        return t
    end },
    { "band", function(n)
        local f, s = band, 0
        for _ = 1, n do for i = 0, 999 do s = f(i, 255) end end
        return s
    end },
    { "bxor", function(n)
        local f, s = bxor, 0
        for _ = 1, n do for i = 0, 999 do s = f(i, 21845) end end
        return s
    end },
    { "rawclock", function(n)
        local f, s = rawClock, 0
        for _ = 1, n do for i = 0, 999 do s = f() end end
        return s
    end },
    { "clock", function(n)
        local f, s = clock, 0
        for _ = 1, n do for i = 0, 999 do s = f() end end
        return s
    end },
    -- H.tick of the running job: interval 1 reads the clock at every call, a huge interval never
    -- does; the deadline is pushed away so that it never yields inside the timed chunk
    { "tick1", function(n)
        job.deadline, job.interval, job.calls = huge, 1, 0
        local tick = H.tick
        for _ = 1, n do for i = 0, 999 do tick() end end
        job.interval, job.calls = 1, 0
    end },
    { "tick-", function(n)
        job.deadline, job.interval, job.calls = huge, 2 ^ 52, 0
        local tick = H.tick
        for _ = 1, n do for i = 0, 999 do tick() end end
        job.interval, job.calls = 1, 0
    end },
}

local function runMicro()
    local best = {}
    for rep = 1, REPS do
        for k = 1, #MICRO do
            local fn = MICRO[k][2]
            local t0 = clock()
            fn(OUTER)
            local dt = clock() - t0
            if rep == 1 or dt < best[k] then best[k] = dt end
            co_yield() -- one chunk per frame
        end
    end
    local ops = OUTER * 1000
    local loop = best[1]
    local ns = {}
    for k = 1, #MICRO do
        local t = k == 1 and loop or best[k] - loop
        ns[k] = t / ops * 1e9
    end
    return ns
end

---------------------------------------------------------------------------------------------------
-- Garbage collector and client settings
---------------------------------------------------------------------------------------------------

-- What collectgarbage(name, value) returns (the previous value), set back at once.
local function gcSetting(name)
    local ok, previous = pcall(collectgarbage, name, 200)
    if not ok then return "err" end
    if type(previous) == "number" then pcall(collectgarbage, name, previous) end
    return tostring(previous)
end

local function cvar(name)
    local C = rawget(_G, "C_CVar")
    local get = (type(C) == "table" and C.GetCVar) or rawget(_G, "GetCVar")
    if not get then return nil end
    local ok, value = pcall(get, name)
    return ok and tostring(value) or "?"
end

-- LUA_WARNING events (the game's "exceeded execution limit" warnings among them), counted.
local warnings = 0
local warningFrame
local function listenWarnings()
    if warningFrame then return end
    local CreateFrame = rawget(_G, "CreateFrame")
    if not CreateFrame then return end
    local ok, frame = pcall(CreateFrame, "Frame")
    if not ok or not frame then return end
    pcall(frame.RegisterEvent, frame, "LUA_WARNING")
    frame:SetScript("OnEvent", function() warnings = warnings + 1 end)
    warningFrame = frame
end

---------------------------------------------------------------------------------------------------
-- The fixed MIP: capacitated facility location, with the strong linking rows
---------------------------------------------------------------------------------------------------

-- 25 x 60: 1525 columns, 1585 rows; 1 node, 238 LP iterations, 6.6 s on lua-5.1 (2026-11-25)
Bench.FACILITIES = 25
Bench.CUSTOMERS = 60

-- Facilities f (binary y_f, column f) serve customers c (continuous x_fc in [0, 1], column
-- F + f * C + c, the share of c's demand): every customer served once, a facility's load at most
-- its capacity if open, x_fc <= y_f. Data from a Park-Miller generator with a fixed seed.
function Bench.buildModel(F, C)
    F, C = F or Bench.FACILITIES, C or Bench.CUSTOMERS
    local vec, vecNew = H.vec, H.vecNew
    local seed = 20261125
    local function rand()
        seed = (16807 * seed) % 2147483647
        return seed / 2147483647
    end
    local fx, fy, cap, open = {}, {}, {}, {}
    for f = 0, F - 1 do
        fx[f], fy[f] = rand(), rand()
        cap[f] = floor(60 + 140 * rand())
        open[f] = floor(400 + 600 * rand())
    end
    local cx, cy, demand = {}, {}, {}
    for c = 0, C - 1 do
        cx[c], cy[c] = rand(), rand()
        demand[c] = floor(5 + 30 * rand())
    end
    local highs = lib.Highs.new()
    highs:setOptionValue("output_flag", false)
    local n = F + F * C
    local cost, lower, upper = vecNew(n, 0), vecNew(n, 0), vecNew(n, 1)
    for f = 0, F - 1 do
        cost[f] = open[f]
        for c = 0, C - 1 do
            local dx, dy = fx[f] - cx[c], fy[f] - cy[c]
            cost[F + f * C + c] = floor(1000 * (dx * dx + dy * dy) ^ 0.5 * demand[c]) / 10
        end
    end
    highs:addCols(n, cost, lower, upper, 0, nil, nil, nil)
    local integer = vecNew(F, lib.HighsVarType.kInteger)
    local which = vecNew(F, 0)
    for f = 0, F - 1 do which[f] = f end
    highs:changeColsIntegrality(F, which, integer)
    -- rows, row-wise
    local m = C + F + F * C
    local rlo, rup = vecNew(m, 0), vecNew(m, 0)
    local start, index, value = vecNew(m, 0), vec(), vec()
    local r, nz = 0, 0
    local function put(col, v)
        index[nz], value[nz] = col, v
        nz = nz + 1
    end
    for c = 0, C - 1 do
        start[r], rlo[r], rup[r] = nz, 1, 1
        for f = 0, F - 1 do put(F + f * C + c, 1) end
        r = r + 1
    end
    for f = 0, F - 1 do
        start[r], rlo[r], rup[r] = nz, -lib.kHighsInf, 0
        for c = 0, C - 1 do put(F + f * C + c, demand[c]) end
        put(f, -cap[f])
        r = r + 1
    end
    for f = 0, F - 1 do
        for c = 0, C - 1 do
            start[r], rlo[r], rup[r] = nz, -lib.kHighsInf, 0
            put(F + f * C + c, 1)
            put(f, -1)
            r = r + 1
        end
    end
    index.n, value.n = nz, nz
    highs:addRows(m, rlo, rup, nz, start, index, value)
    return highs
end

---------------------------------------------------------------------------------------------------
-- The run
---------------------------------------------------------------------------------------------------

local INTERVALS = { 1, 8, 64 }

local function fmt(x)
    if x < 10 then return format("%.1f", x) end
    return format("%d", floor(x + 0.5))
end

-- One solve of the fixed MIP. With `pause`, the collector's pause is set to it for the length of
-- the solve and set back after (the line then starts "p<pause>" instead of "i<interval>").
local function solve(interval, budget, nextStep, pause)
    local label = pause and ("p" .. pause) or ("i" .. interval)
    local restore
    local function setBack()
        if restore then pcall(collectgarbage, "setpause", restore) end
        restore = nil
    end
    collectgarbage("collect")
    if pause then
        local ok, previous = pcall(collectgarbage, "setpause", pause)
        if ok and type(previous) == "number" then restore = previous end
    end
    local kb0 = collectgarbage("count")
    local tb = clock()
    local highs = Bench.buildModel()
    local build = clock() - tb
    local st = { frames = 0, solver = 0, largest = 0, peak = kb0, first = nil, last = nil }
    local w0 = warnings
    local solveJob
    -- every resume ends here: it started frameBudget before the deadline advance() set (the
    -- job's share of one pump with one job running)
    local function slice()
        local now = clock()
        local s = now - (solveJob.deadline - solveJob.frameBudget)
        if not st.first then st.first = now - s end
        st.last = now
        st.frames = st.frames + 1
        st.solver = st.solver + s
        st.lastSlice = s
        if s > st.largest then st.largest = s end
        local kb = collectgarbage("count")
        if kb > st.peak then st.peak = kb end
    end
    solveJob = highs:runAsync({
        frameBudget = budget,
        checkInterval = interval,
        onProgress = slice,
        onDone = function()
            slice()
            setBack()
            local info = highs:getInfo()
            local wall = st.last - st.first
            local gap = st.frames > 1 and (wall - st.solver) / (st.frames - 1) or 0
            -- the mean slice leaves out the last one, which ends when the solve does
            local mean = st.frames > 1 and (st.solver - st.lastSlice) / (st.frames - 1) or st.solver
            out("%s: solver %.2f s, wall %.2f s, %d fr, slice %s/%s ms, gap %s ms, nodes %s, LP it %s, obj %.6g, warn %d, build %.2f s, KiB %d/%d",
                label, st.solver, wall, st.frames, fmt(mean * 1000), fmt(st.largest * 1000),
                fmt(gap * 1000), tostring(info.mip_node_count), tostring(info.simplex_iteration_count),
                info.objective_function_value or 0, warnings - w0, build, floor(kb0), floor(st.peak))
            nextStep()
        end,
        onError = function(message)
            setBack()
            out("%s: error %s", label, tostring(message))
            Bench.running = false
        end,
    })
end

-- `/libilp bench gc`: the same solve with the collector's pause as the client has it, then at
-- 200 (Lua's default) and 400. A higher pause collects less often, so the heap grows further
-- before a cycle starts: the last number of each line is the peak, in KiB.
local PAUSES = { false, 200, 400 }

function Bench.startGc(budget)
    if Bench.running then
        out("LibILP bench: already running")
        return
    end
    Bench.running = true
    lines = {} -- a new run, a new text
    budget = budget or 0.185
    listenWarnings()
    collectgarbage("collect")
    out("LibILP bench gc: budget %d ms, KiB %d, pause %s, stepmul %s (i1: the pause as it is; pN: pause N for the solve)",
        floor(budget * 1000 + 0.5), floor(collectgarbage("count")), gcSetting("setpause"), gcSetting("setstepmul"))
    local steps = {}
    local function nextStep()
        local step = table.remove(steps, 1)
        if step then step() end
    end
    for _, pause in ipairs(PAUSES) do
        steps[#steps + 1] = function() solve(1, budget, nextStep, pause or nil) end
    end
    steps[#steps + 1] = function()
        collectgarbage("collect")
        out("done: KiB %d after a full collect, pause %s", floor(collectgarbage("count")), gcSetting("setpause"))
        Bench.running = false
    end
    nextStep()
end

-- Starts the benchmark (budget: the frame budget of the solves, in seconds).
function Bench.start(budget)
    if Bench.running then
        out("LibILP bench: already running")
        return
    end
    Bench.running = true
    lines = {} -- a new run, a new text
    budget = budget or 0.185
    listenWarnings()
    local version = rawget(_G, "GetBuildInfo")
    local where
    if version then
        local v, b = version()
        where = format("game %s (%s)", tostring(v), tostring(b))
    else
        where = (rawget(_G, "jit") and "LuaJIT " .. tostring(rawget(_G, "jit").version) or tostring(rawget(_G, "_VERSION")))
            .. (rawget(_G, "jit") and (rawget(_G, "jit").status() and " (JIT on)" or " (JIT off)") or "")
    end
    out("LibILP bench 1: %s, clock %s, budget %d ms, F=%d C=%d", where,
        profilestop and "debugprofilestop" or "os.clock", floor(budget * 1000 + 0.5), Bench.FACILITIES, Bench.CUSTOMERS)
    local kbStart = collectgarbage("count")
    local warnStart = warnings
    local steps = {}
    local function nextStep()
        local step = table.remove(steps, 1)
        if step then step() end
    end
    steps[#steps + 1] = function()
        job = lib.spawn(function()
            local ns = runMicro()
            local parts = {}
            for k = 1, 11 do parts[#parts + 1] = MICRO[k][1] .. " " .. fmt(ns[k]) end
            out("ns/op: %s", concat(parts, ", "))
            out("ns/op: rawclock %s, clock %s, tick1 %s, tick- %s (clock read in tick %s)", fmt(ns[12]), fmt(ns[13]),
                fmt(ns[14]), fmt(ns[15]), fmt(ns[14] - ns[15]))
        end, {
            frameBudget = 0.05,
            onDone = function()
                job = nil
                nextStep()
            end,
            onError = function(message)
                job = nil
                out("micro: error %s", tostring(message))
                Bench.running = false
            end,
        })
    end
    steps[#steps + 1] = function()
        local kb = collectgarbage("count")
        local pause, stepmul = gcSetting("setpause"), gcSetting("setstepmul")
        local t0 = clock()
        collectgarbage("collect")
        local full = clock() - t0
        local line = format("gc: KiB %d at start, %d before collect, %d after; full collect %s ms; pause %s, stepmul %s",
            floor(kbStart), floor(kb), floor(collectgarbage("count")), fmt(full * 1000), pause, stepmul)
        local sp = cvar("scriptProfile")
        if sp then line = line .. format("; cvar scriptProfile %s, taintLog %s", sp, tostring(cvar("taintLog"))) end
        out("%s", line)
        nextStep()
    end
    for _, interval in ipairs(INTERVALS) do
        steps[#steps + 1] = function() solve(interval, budget, nextStep) end
    end
    steps[#steps + 1] = function()
        out("done: KiB %d, warnings %d in all", floor(collectgarbage("count")), warnings - warnStart)
        Bench.running = false
    end
    nextStep()
end

-- /libilp bench [ms]. The game finds slash commands through globals: SLASH_LIBILP1 is the one
-- global this file writes, and only in the game.
local slash = rawget(_G, "SlashCmdList")
if type(slash) == "table" then
    rawset(_G, "SLASH_LIBILP1", "/libilp")
    slash.LIBILP = function(text)
        local word, second, third = tostring(text or ""):match("^%s*(%S*)%s*(%S*)%s*(%S*)")
        if word == "bench" and second == "gc" then
            local budget = tonumber(third)
            Bench.startGc(budget and budget / 1000 or nil)
        elseif word == "bench" then
            local budget = tonumber(second)
            Bench.start(budget and budget / 1000 or nil)
        else
            out("usage: /libilp bench [frame budget in ms, default 185], or /libilp bench gc [ms]")
        end
    end
end
