-- Where the time of a solve goes, on any Lua 5.1 (PUC-Rio lua-5.1 is the one
-- that matters: it is the game's language version). From the addon folder:
--
--   lua-5.1 -e "dofile('tests/bit51.lua')" tests/profile.lua model.mps [seconds] [options]
--
-- seconds: HiGHS's time_limit for the solve (default none). Options:
--   --mode sample   (default) a count hook every --every VM instructions:
--                   time per solver phase, the top functions by self and by
--                   total time, the top lines
--   --mode calls    a call hook: calls per function (C functions included),
--                   closures made per function prototype (distinct function
--                   objects seen being called), H.tick calls
--   --mode alloc    no hook: objects made per class (every setmetatable
--                   call, by metatable), H.vec tables, HighsCDouble values,
--                   bit-library calls, and the memory allocated per phase
--                   (the collector is stopped and run by hand every 256 MB,
--                   so that what is allocated is counted, not what survives)
--   --mode phases   phase times only (wrappers on a few dozen functions:
--                   the cheapest mode, nearly the plain solve time)
--   --every N       instructions between samples (default 20000)
--   --top N         rows per table (default 40)
--   --out FILE      also write the results as a Lua table (for tests/bench/PROFILE.md)
--   --set name=value  a HiGHS option (repeatable)
--
-- The library is loaded from the source tree, or from the tree named by the
-- environment variable LIBILP_BUILD (for example build/, from tools/build.lua).
--
-- Phases are not read from HiGHS's log (the port drops it) but from the
-- functions HiGHS's own timers are around: the profiler wraps them (it does
-- not change src/). Time is CPU time (os.clock). The innermost wrapped
-- function names the phase, except that everything below a primal heuristic
-- (in particular a whole sub-MIP, with its own presolve, root LP and search)
-- stays with that heuristic. Time inside the simplex (HEkk:solve) is also
-- shown apart within each phase.
--
-- In sample mode the time between two samples is given to the function and
-- line where the second one lands (so time in C functions goes to the Lua
-- line that called them); the hook's own time is left out of every figure,
-- and the phase times are given both ways (from the samples, without the
-- hook, and from the clock at the phase boundaries, with it).

local clock = os.clock
local getinfo, sethook = debug.getinfo, debug.sethook
local format = string.format

---------------------------------------------------------------------------
-- Arguments
---------------------------------------------------------------------------
local opts = { mode = "sample", every = 20000, top = 40, set = {} }
do
    local i = 1
    while arg and arg[i] do
        local a = arg[i]
        if a == "--mode" then i = i + 1; opts.mode = arg[i]
        elseif a == "--every" then i = i + 1; opts.every = tonumber(arg[i])
        elseif a == "--top" then i = i + 1; opts.top = tonumber(arg[i])
        elseif a == "--out" then i = i + 1; opts.out = arg[i]
        elseif a == "--set" then i = i + 1; opts.set[#opts.set + 1] = arg[i]
        elseif not opts.model then opts.model = a
        elseif not opts.limit then opts.limit = tonumber(arg[i])
        else error("unknown argument " .. a) end
        i = i + 1
    end
end
if not opts.model then
    io.stderr:write("usage: lua-5.1 -e \"dofile('tests/bit51.lua')\" tests/profile.lua model.mps [seconds] [--mode sample|calls|alloc|phases]\n")
    os.exit(2)
end
io.stdout:setvbuf("line")

local function readText(path)
    local f = io.open(path, "rb")
    if not f then return nil end
    local t = f:read("*a")
    f:close()
    return t
end

local function machine()
    local load = (readText("/proc/loadavg") or "?"):match("^(%S+ %S+ %S+)") or "?"
    local temps = {}
    for z = 0, 15 do
        local ty = readText("/sys/class/thermal/thermal_zone" .. z .. "/type")
        if not ty then break end
        ty = ty:gsub("%s+$", "")
        if ty == "x86_pkg_temp" or ty == "TCPU" or ty == "acpitz" then
            local t = tonumber(readText("/sys/class/thermal/thermal_zone" .. z .. "/temp") or "")
            if t then temps[#temps + 1] = format("%s %.0f C", ty, t / 1000) end
        end
    end
    local d = io.popen("date '+%Y-%m-%d %H:%M:%S'")
    local date = d:read("*l")
    d:close()
    return format("%s, load %s, %s", date, load, table.concat(temps, ", "))
end

---------------------------------------------------------------------------
-- Loading, with the counters that must be in place before the files keep
-- library functions in locals
---------------------------------------------------------------------------
local ROOT = os.getenv("LIBILP_BUILD")
if ROOT and ROOT ~= "" then ROOT = ROOT:gsub("/*$", "") .. "/" else ROOT = "" end

local counts = { setmetatable = {}, vec = {}, bit = {}, tick = 0 }
local alloc = opts.mode == "alloc"
if alloc then
    local real = setmetatable
    local byMt = counts.setmetatable
    setmetatable = function(t, mt)
        if mt then byMt[mt] = (byMt[mt] or 0) + 1 end
        return real(t, mt)
    end
    if rawget(_G, "bit") then
        local wrapped = {}
        for name, fn in pairs(bit) do
            if type(fn) == "function" then
                counts.bit[name] = 0
                wrapped[name] = function(...)
                    counts.bit[name] = counts.bit[name] + 1
                    return fn(...)
                end
            else wrapped[name] = fn end
        end
        bit = wrapped
    end
end

local t0 = clock()
dofile(ROOT .. "LibILP.lua")
local H = LibILP.highs
H.loaded = H.loaded or {}
local function loadFile(name)
    if not H.loaded[name] then
        dofile(ROOT .. "src/" .. name .. ".lua")
        H.loaded[name] = true
    end
end
loadFile("util/HighsVec")
if alloc then
    for _, name in ipairs({ "vec", "vecNew", "vecCopy", "vecFrom" }) do
        local fn = H[name]
        counts.vec[name] = 0
        H[name] = function(...)
            counts.vec[name] = counts.vec[name] + 1
            return fn(...)
        end
    end
end
H.readFile = function(path) return readText(path) end
H.getWallTime = clock
H.writeFile = function(path, text)
    local f = io.open(path, "wb")
    if not f then return false end
    f:write(text)
    f:close()
    return true
end
for line in io.lines(ROOT .. "LibILP.toc") do
    local name = line:match("^src\\(.+)%.lua%s*$")
    if name then
        name = name:gsub("\\", "/")
        local ok, problem = pcall(loadFile, name)
        if not ok then print(("FAIL  src/%s.lua does not load: %s"):format(name, tostring(problem))) end
    end
end
local loadTime = clock() - t0
collectgarbage("collect")
local memAfterLoad = collectgarbage("count")
local lib = LibILP

---------------------------------------------------------------------------
-- Names of functions: the fields of H and of its classes
---------------------------------------------------------------------------
local fnName = {}
local mtName = {}
do
    local seen = {}
    local function walk(t, prefix, depth)
        if seen[t] or depth > 3 then return end
        seen[t] = true
        local keys = {}
        for k in pairs(t) do if type(k) == "string" then keys[#keys + 1] = k end end
        table.sort(keys)
        for _, k in ipairs(keys) do
            local v = rawget(t, k)
            local name = prefix == "" and k or (depth == 1 and prefix .. "." .. k or prefix .. "." .. k)
            if type(v) == "function" then
                local cur = fnName[v]
                if not cur or #name < #cur then fnName[v] = name end
            elseif type(v) == "table" and k ~= "loaded" and k ~= "__index" then
                if not mtName[v] or #name < #mtName[v] then mtName[v] = name end
                walk(v, name, depth + 1)
            end
        end
    end
    walk(H, "", 1)
    for k, v in pairs(math) do fnName[v] = "math." .. k end
    for k, v in pairs(string) do fnName[v] = "string." .. k end
    for k, v in pairs(table) do fnName[v] = "table." .. k end
    for _, k in ipairs({ "setmetatable", "getmetatable", "select", "type", "pairs", "ipairs", "next", "unpack",
        "tostring", "tonumber", "rawget", "rawset", "error", "pcall", "assert" }) do
        local v = rawget(_G, k)
        if v then fnName[v] = k end
    end
    if rawget(_G, "bit") then for k, v in pairs(bit) do fnName[v] = "bit." .. k end end
end
local function describe(f)
    local info = getinfo(f, "S")
    local where = info.what == "C" and "[C]" or format("%s:%d", (info.short_src:gsub("^.*/src/", "")), info.linedefined)
    local name = fnName[f]
    if name then
        if info.what == "C" then return name end
        return name .. "  (" .. where .. ")"
    end
    return "<local> " .. where
end

---------------------------------------------------------------------------
-- Phases
---------------------------------------------------------------------------
-- { class path, method or "*" for every method, phase, sticky }
local PHASES = {
    -- "top": only for the outer Highs object (the MIP solves its LP
    -- relaxations through Highs objects of its own; those stay in the MIP phase)
    { "Highs", "run", "other (Highs:run outside the phases)", false, true },
    { "Highs", "runPresolve", "presolve", false, true },
    { "PresolveComponent", "run", "presolve", false, true },
    { "Highs", "callSolveLp", "LP solve (Highs:callSolveLp)", false, true },
    { "Highs", "runPostsolve", "postsolve", false, true },
    { "Highs", "callRunPostsolve", "postsolve", false, true },
    { "HighsMipSolver", "run", "branch and bound (search loop) and other MIP" },
    { "HighsMipSolver", "cleanupSolve", "postsolve" },
    { "HighsMipSolverData", "init", "setup" },
    { "HighsMipSolverData", "runMipPresolve", "presolve" },
    { "HighsMipSolverData", "runSetup", "setup" },
    { "HighsMipSolverData", "startSymmetryDetection", "setup" },
    { "HighsMipSolverData", "finishSymmetryDetection", "setup" },
    { "HighsMipSolverData", "startAnalyticCenterComputation", "analytic centre (IPX)" },
    { "HighsMipSolverData", "finishAnalyticCenterComputation", "analytic centre (IPX)" },
    { "HighsMipSolverData", "trivialHeuristics", "heuristics: trivial", true },
    { "HighsMipSolverData", "feasibilityJump", "heuristics: feasibility jump", true },
    { "HighsMipSolverData", "evaluateRootNode", "root node (other)" },
    { "HighsMipSolverData", "evaluateRootLp", "root LP" },
    { "HighsMipSolverData", "rootSeparationRound", "cuts/separation" },
    { "HighsSeparation", "separationRound", "cuts/separation" },
    { "HighsMipSolverData", "performRestart", "restart" },
    { "HighsPrimalHeuristics", "*", "heuristics: LP-based (RENS, RINS, rounding, ...)", true },
    { "HighsPrimalHeuristics", "solveSubMip", "heuristics: sub-MIP", true },
    { "HighsSearch", "evaluateNode", "branch and bound" },
    { "HighsSearch", "branch", "branch and bound" },
    { "HighsSearch", "backtrack", "branch and bound" },
    { "HighsSearch", "backtrackPlunge", "branch and bound" },
    { "HighsSearch", "dive", "branch and bound" },
    { "HighsSearch", "installNode", "branch and bound" },
    { "HighsSearch", "solveDepthFirst", "branch and bound" },
    { "HighsSearch", "selectBranchingCandidate", "branch and bound" },
}
local ORDER = { "presolve", "setup", "heuristics: trivial", "heuristics: feasibility jump", "root LP",
    "cuts/separation", "root node (other)", "heuristics: LP-based (RENS, RINS, rounding, ...)",
    "heuristics: sub-MIP", "analytic centre (IPX)", "restart", "branch and bound",
    "branch and bound (search loop) and other MIP", "LP solve (Highs:callSolveLp)", "postsolve",
    "other (Highs:run outside the phases)", "outside Highs:run" }

local phase = "outside Highs:run"
local sticky = false
local inSimplex = 0
local phaseClock = {}    -- with the hook's time, from the clock at the boundaries
local phaseSample = {}   -- without it, from the samples
local phaseAllocKB = {}
local phaseSince = clock()
local hookTotal = 0      -- the hook's own time, all of it
local hookSince = 0      -- at the last boundary
local function key() return inSimplex > 0 and phase .. " [in simplex]" or phase end

local gcStopped = false
local lastKB = 0
local function allocCheck()
    local now = collectgarbage("count")
    local k = key()
    phaseAllocKB[k] = (phaseAllocKB[k] or 0) + (now - lastKB)
    lastKB = now
    if now > 262144 then
        collectgarbage("collect")
        collectgarbage("stop")
        lastKB = collectgarbage("count")
    end
end

local function boundary()
    local now = clock()
    local k = key()
    phaseClock[k] = (phaseClock[k] or 0) + (now - phaseSince)
    phaseSince = now
    if gcStopped then allocCheck() end
end

local function leave(oldPhase, oldSticky, ...)
    boundary()
    phase, sticky = oldPhase, oldSticky
    return ...
end
local TOPLEVEL = { ["outside Highs:run"] = true, ["other (Highs:run outside the phases)"] = true }
local function wrapPhase(fn, name, isSticky, topOnly)
    return function(...)
        local oldPhase, oldSticky = phase, sticky
        boundary()
        if topOnly and not TOPLEVEL[phase] then
            -- an inner Highs object: the phase stays
        elseif not sticky then phase = name; sticky = isSticky or false
        elseif isSticky and name == "heuristics: sub-MIP" and phase ~= name then
            -- a sub-MIP started by a heuristic is shown as a sub-MIP
            phase = name
        end
        return leave(oldPhase, oldSticky, fn(...))
    end
end
local function leaveSimplex(...)
    boundary()
    inSimplex = inSimplex - 1
    return ...
end
local function wrapSimplex(fn)
    return function(...)
        boundary()
        inSimplex = inSimplex + 1
        return leaveSimplex(fn(...))
    end
end

local function classOf(path)
    local t = H
    for part in path:gmatch("[^.]+") do
        t = type(t) == "table" and rawget(t, part) or nil
    end
    return t
end
local wrappedFns = {}
local function installPhases()
    local plan = {}
    for _, p in ipairs(PHASES) do
        local cls = classOf(p[1])
        if not cls then print("profile: no class " .. p[1])
        elseif p[2] == "*" then
            for k, v in pairs(cls) do
                if type(v) == "function" and k ~= "new" and not k:find("^__") then
                    plan[cls] = plan[cls] or {}
                    plan[cls][k] = plan[cls][k] or p
                end
            end
        else
            if type(rawget(cls, p[2])) ~= "function" then print("profile: no method " .. p[1] .. ":" .. p[2])
            else plan[cls] = plan[cls] or {}; plan[cls][p[2]] = p end
        end
    end
    for cls, methods in pairs(plan) do
        for k, p in pairs(methods) do
            local fn = rawget(cls, k)
            wrappedFns[fn] = true
            cls[k] = wrapPhase(fn, p[3], p[4], p[5])
        end
    end
    local HEkk = H.HEkk
    if HEkk and HEkk.solve then HEkk.solve = wrapSimplex(HEkk.solve) end
end
installPhases()

local tick = H.tick
H.tick = function()
    counts.tick = counts.tick + 1
    return tick()
end

---------------------------------------------------------------------------
-- Hooks
---------------------------------------------------------------------------
local selfT, totalT, lineT, samples = {}, {}, {}, 0
local callerT = {} -- [function][caller function] = { t = seconds, lines = { [line] = seconds } }
local stamp = {}
local last = 0
local function sampleHook()
    local t = clock()
    local dt = t - last
    local info = getinfo(2, "fl")
    if info and info.func then
        local f = info.func
        selfT[f] = (selfT[f] or 0) + dt
        local lines = lineT[f]
        if not lines then lines = {}; lineT[f] = lines end
        local l = info.currentline
        lines[l] = (lines[l] or 0) + dt
        samples = samples + 1
        stamp[f] = samples
        totalT[f] = (totalT[f] or 0) + dt
        -- the caller and its line (skipping the profiler's own wrappers)
        local lv = 3
        local cinfo = getinfo(lv, "fSl")
        while cinfo and cinfo.short_src:find("profile%.lua$") do lv = lv + 1; cinfo = getinfo(lv, "fSl") end
        if cinfo and cinfo.func then
            local byCaller = callerT[f]
            if not byCaller then byCaller = {}; callerT[f] = byCaller end
            local entry = byCaller[cinfo.func]
            if not entry then entry = { t = 0, lines = {} }; byCaller[cinfo.func] = entry end
            entry.t = entry.t + dt
            local cl = cinfo.currentline
            entry.lines[cl] = (entry.lines[cl] or 0) + dt
        end
        local level = 3
        while true do
            local up = getinfo(level, "f")
            if not up then break end
            local g = up.func -- nil for the "(tail call)" levels of Lua 5.1
            if g and stamp[g] ~= samples then
                stamp[g] = samples
                totalT[g] = (totalT[g] or 0) + dt
            end
            level = level + 1
        end
    end
    local k = key()
    phaseSample[k] = (phaseSample[k] or 0) + dt
    last = clock()
    hookTotal = hookTotal + (last - t)
end

local callsT, protoSeen = {}, {}
local function callHook()
    local info = getinfo(2, "f")
    if info and info.func then
        local f = info.func
        local c = callsT[f]
        if c then callsT[f] = c + 1 else callsT[f] = 1 end
    end
end

local allocHook = function() allocCheck() end

---------------------------------------------------------------------------
-- The solve
---------------------------------------------------------------------------
local before = machine()
print("LibILP profile: " .. opts.model .. (opts.limit and (" (time_limit " .. opts.limit .. " s)") or "")
    .. ", mode " .. opts.mode .. (opts.mode == "sample" and (", every " .. opts.every .. " instructions") or ""))
print("interpreter: " .. (rawget(_G, "jit") and jit.version or _VERSION) .. "; library from " .. (ROOT == "" and "src/" or ROOT))
print("before: " .. before)
print(format("library load: %.3f s CPU, %.0f KiB after load", loadTime, memAfterLoad))

local highs = lib.Highs.new()
highs:setOptionValue("output_flag", false)
if opts.limit then highs:setOptionValue("time_limit", opts.limit) end
for _, s in ipairs(opts.set) do
    local name, value = s:match("^([^=]+)=(.*)$")
    local v = value
    if value == "true" then v = true elseif value == "false" then v = false
    elseif tonumber(value) then v = tonumber(value) end
    highs:setOptionValue(name, v)
end
local tr = clock()
local status = highs:readModel(opts.model)
print(format("read: %.3f s, status %s", clock() - tr, tostring(status)))

collectgarbage("collect")
local memBefore = collectgarbage("count")
if alloc then
    collectgarbage("collect")
    collectgarbage("stop")
    gcStopped = true
    lastKB = collectgarbage("count")
end
phaseSince = clock()
local tStart = clock()
last = tStart
if opts.mode == "sample" then sethook(sampleHook, "", opts.every)
elseif opts.mode == "calls" then sethook(callHook, "c")
elseif alloc then sethook(allocHook, "", 1000000) end
local runStatus = highs:run()
sethook()
local tEnd = clock()
boundary()
if gcStopped then gcStopped = false; collectgarbage("restart") end

local info = highs:getInfo()
local ms = highs:getModelStatus()
local msText = highs.modelStatusToString and highs:modelStatusToString(ms) or tostring(ms)
local after = machine()
print(format("solve: %.2f s CPU (hook time %.2f s, so %.2f s without it); status %s, model status %s",
    tEnd - tStart, hookTotal, tEnd - tStart - hookTotal, tostring(runStatus), tostring(msText)))
print(format("objective %.12g, MIP nodes %s, simplex iterations %s, H.tick calls %d",
    info.objective_function_value or 0, tostring(info.mip_node_count), tostring(info.simplex_iteration_count), counts.tick))
print("after: " .. after)

local results = { model = opts.model, mode = opts.mode, limit = opts.limit, before = before, after = after,
    load = loadTime, memAfterLoad = memAfterLoad, solve = tEnd - tStart, hook = hookTotal,
    status = tostring(msText), nodes = info.mip_node_count, iterations = info.simplex_iteration_count,
    objective = info.objective_function_value, ticks = counts.tick, root = ROOT }

---------------------------------------------------------------------------
-- Report
---------------------------------------------------------------------------
local TOP = opts.top
local function sortedPairs(t)
    local list = {}
    for k, v in pairs(t) do list[#list + 1] = { k, v } end
    table.sort(list, function(a, b) return a[2] > b[2] end)
    return list
end

local function phaseTable(byKey, title, total)
    print("")
    print(title)
    local rows = {}
    local done = {}
    local function add(k)
        local plain, simplex = byKey[k] or 0, byKey[k .. " [in simplex]"] or 0
        done[k] = true; done[k .. " [in simplex]"] = true
        if plain + simplex > 0 then rows[#rows + 1] = { k, plain + simplex, simplex } end
    end
    for _, k in ipairs(ORDER) do add(k) end
    for k in pairs(byKey) do
        if not done[k] then add((k:gsub(" %[in simplex%]$", ""))) end
    end
    print(format("  %-52s %10s %7s %12s", "phase", "seconds", "share", "in simplex"))
    local sum = 0
    for _, r in ipairs(rows) do
        sum = sum + r[2]
        print(format("  %-52s %10.2f %6.1f%% %12.2f", r[1], r[2], 100 * r[2] / total, r[3]))
    end
    print(format("  %-52s %10.2f", "total", sum))
    return rows
end

if opts.mode == "sample" or opts.mode == "phases" then
    local total = tEnd - tStart - hookTotal
    results.phasesClock = phaseTable(phaseClock, "Phases, from the clock at the boundaries (hook time included):", tEnd - tStart)
    if opts.mode == "sample" then
        results.phasesSample = phaseTable(phaseSample, "Phases, from the samples (hook time left out):", total)
    end
end

if opts.mode == "sample" then
    local total = tEnd - tStart - hookTotal
    print("")
    print(format("%d samples; %.2f s attributed", samples, total))
    local function fnTable(t, title, keyName)
        print("")
        print(title)
        print(format("  %4s %9s %7s  %s", "#", "seconds", "share", "function"))
        local list = {}
        for _, kv in ipairs(sortedPairs(t)) do
            local info2 = getinfo(kv[1], "S")
            -- the profiler's own wrappers and the main chunk are left out
            if not (info2.short_src:find("profile%.lua$") or (info2.what == "C" and not fnName[kv[1]])) then
                list[#list + 1] = kv
            end
        end
        local out = {}
        for i = 1, math.min(TOP, #list) do
            local f, v = list[i][1], list[i][2]
            local d = describe(f)
            out[#out + 1] = { d, v, 100 * v / total }
            print(format("  %4d %9.2f %6.1f%%  %s", i, v, 100 * v / total, d))
        end
        results[keyName] = out
    end
    fnTable(selfT, "Top functions by self time:", "self")
    -- where the hottest are called from
    print("")
    print("Callers of the 15 hottest functions (self time spent in the function, by the calling line):")
    results.callers = {}
    do
        local list = {}
        for _, kv in ipairs(sortedPairs(selfT)) do
            local info2 = getinfo(kv[1], "S")
            if not info2.short_src:find("profile%.lua$") then list[#list + 1] = kv end
            if #list >= 15 then break end
        end
        for _, kv in ipairs(list) do
            local f = kv[1]
            print(format("  %s", describe(f)))
            local rows = {}
            for cf, entry in pairs(callerT[f] or {}) do
                for line, t in pairs(entry.lines) do rows[#rows + 1] = { cf, line, t } end
            end
            table.sort(rows, function(a, b) return a[3] > b[3] end)
            for j = 1, math.min(5, #rows) do
                local src = getinfo(rows[j][1], "S").short_src:gsub("^.*/src/", "")
                print(format("      %8.2f s  %s:%d", rows[j][3], src, rows[j][2]))
                results.callers[#results.callers + 1] = { describe(f), src .. ":" .. rows[j][2], rows[j][3] }
            end
        end
    end
    fnTable(totalT, "Top functions by total time (callees included):", "total")
    local lineList = {}
    for f, lines in pairs(lineT) do
        for l, v in pairs(lines) do lineList[#lineList + 1] = { f, l, v } end
    end
    table.sort(lineList, function(a, b) return a[3] > b[3] end)
    print("")
    print("Top lines:")
    print(format("  %4s %9s %7s  %s", "#", "seconds", "share", "line (function)"))
    results.lines = {}
    for i = 1, math.min(TOP, #lineList) do
        local f, l, v = lineList[i][1], lineList[i][2], lineList[i][3]
        local src = getinfo(f, "S").short_src:gsub("^.*/src/", "")
        local d = fnName[f] or ("<local> line " .. getinfo(f, "S").linedefined)
        results.lines[#results.lines + 1] = { src .. ":" .. l, v, 100 * v / total, d }
        print(format("  %4d %9.2f %6.1f%%  %s:%d  (%s)", i, v, 100 * v / total, src, l, d))
    end
    -- per-file self time
    local byFile = {}
    for f, v in pairs(selfT) do
        local info2 = getinfo(f, "S")
        local src = info2.what == "C" and "[C functions]" or info2.short_src:gsub("^.*/src/", "")
        byFile[src] = (byFile[src] or 0) + v
    end
    print("")
    print("Self time by file:")
    results.files = {}
    for i, kv in ipairs(sortedPairs(byFile)) do
        if i > TOP then break end
        results.files[#results.files + 1] = { kv[1], kv[2], 100 * kv[2] / total }
        print(format("  %9.2f %6.1f%%  %s", kv[2], 100 * kv[2] / total, kv[1]))
    end
end

if opts.mode == "calls" then
    local list = sortedPairs(callsT)
    local totalCalls = 0
    for _, kv in ipairs(list) do totalCalls = totalCalls + kv[2] end
    print("")
    print(format("Calls: %d in all (C functions included)", totalCalls))
    print(format("  %4s %13s %7s  %s", "#", "calls", "share", "function"))
    results.calls = {}
    for i = 1, math.min(TOP * 2, #list) do
        local d = describe(list[i][1])
        results.calls[#results.calls + 1] = { d, list[i][2] }
        print(format("  %4d %13d %6.1f%%  %s", i, list[i][2], 100 * list[i][2] / totalCalls, d))
    end
    -- closures: distinct function objects per prototype
    local protos = {}
    for f, c in pairs(callsT) do
        local info2 = getinfo(f, "S")
        if info2.what == "Lua" then
            local k = info2.short_src .. ":" .. info2.linedefined
            local p = protos[k]
            if not p then p = { objects = 0, calls = 0, src = info2.short_src:gsub("^.*/src/", ""), line = info2.linedefined }; protos[k] = p end
            p.objects = p.objects + 1
            p.calls = p.calls + c
        end
    end
    local plist = {}
    local closures = 0
    for _, p in pairs(protos) do
        if p.objects > 1 then plist[#plist + 1] = p; closures = closures + p.objects end
    end
    table.sort(plist, function(a, b) return a.objects > b.objects end)
    print("")
    print(format("Closures made during the solve (distinct function objects seen being called, prototypes with more than one): %d", closures))
    print(format("  %4s %11s %13s  %s", "#", "closures", "their calls", "defined at"))
    results.closures = {}
    for i = 1, math.min(TOP, #plist) do
        local p = plist[i]
        results.closures[#results.closures + 1] = { p.src .. ":" .. p.line, p.objects, p.calls }
        print(format("  %4d %11d %13d  %s:%d", i, p.objects, p.calls, p.src, p.line))
    end
end

if alloc then
    print("")
    print("Objects given a metatable during load and solve (setmetatable calls), by metatable:")
    local list = sortedPairs(counts.setmetatable)
    results.objects = {}
    for i = 1, math.min(TOP, #list) do
        local name = mtName[list[i][1]] or tostring(list[i][1])
        results.objects[#results.objects + 1] = { name, list[i][2] }
        print(format("  %13d  %s", list[i][2], name))
    end
    print("")
    print("H.vec constructors called through H (load and solve):")
    results.vec = {}
    for name, c in pairs(counts.vec) do
        results.vec[name] = c
        print(format("  %13d  H.%s", c, name))
    end
    print("")
    print("bit-library calls (tests/bit51.lua is Lua, the game's is C):")
    results.bit = {}
    local bitTotal = 0
    for name, c in pairs(counts.bit) do
        results.bit[name] = c
        bitTotal = bitTotal + c
        if c > 0 then print(format("  %13d  bit.%s", c, name)) end
    end
    results.bitTotal = bitTotal
    print("")
    print("Memory allocated per phase (MB; the collector stopped, run by hand):")
    local rows = {}
    local sum = 0
    for k, v in pairs(phaseAllocKB) do rows[#rows + 1] = { k, v }; sum = sum + v end
    table.sort(rows, function(a, b) return a[2] > b[2] end)
    results.allocMB = {}
    for _, r in ipairs(rows) do
        results.allocMB[#results.allocMB + 1] = { r[1], r[2] / 1024 }
        print(format("  %10.1f  %s", r[2] / 1024, r[1]))
    end
    print(format("  %10.1f  total", sum / 1024))
    results.allocTotalMB = sum / 1024
    print(format("memory before the solve %.0f KiB", memBefore))
end

if opts.out then
    local function ser(v, ind)
        local t = type(v)
        if t == "table" then
            local parts = {}
            local isList = #v > 0
            for k, x in pairs(v) do
                local ks = isList and "" or (type(k) == "string" and format("[%q] = ", k) or "[" .. tostring(k) .. "] = ")
                parts[#parts + 1] = ind .. "  " .. ks .. ser(x, ind .. "  ")
            end
            if isList then
                parts = {}
                for i = 1, #v do parts[i] = ind .. "  " .. ser(v[i], ind .. "  ") end
            end
            return "{\n" .. table.concat(parts, ",\n") .. "\n" .. ind .. "}"
        elseif t == "string" then return format("%q", v)
        elseif t == "number" then return format("%.17g", v)
        else return tostring(v) end
    end
    local f = assert(io.open(opts.out, "wb"))
    f:write("return " .. ser(results, "") .. "\n")
    f:close()
    print("results written to " .. opts.out)
end
