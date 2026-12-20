-- Times LibILP's MIP solve on the benchmark problems. From the addon folder:
--
--   luajit tests/bench/bench.lua [options] [names]
--   luajit -joff tests/bench/bench.lua [options] [names]
--   lua tests/bench/bench.lua [options] [names]        (PUC Lua 5.1, or 5.4/5.5 with the shim below)
--
-- names: comma-separated problem names (as in tests/bench/problems.txt); a
-- name ending in '*' matches every problem that starts with it. Default: all.
-- Options:
--   --reps N         timed runs per problem (default 3; after a run over
--                    --once seconds no further runs are made)
--   --once S         (default 120)
--   --presolve off   sets presolve = "off"
--   --async          solve through highs:runAsync driven by LibILP.pump with
--                    the default frame budget, counting frames
--   --nosample       no memory sampling during synchronous runs (to measure
--                    what the sampling costs)
--   --count-bit      counts the calls of each `bit` function per run (the
--                    counting itself costs time: such runs are not timings)
--   --load-reps N    times the library load N times (default 3)
--   --out FILE       JSON output (default tests/bench/results/<label>.json)
--   --label NAME     column label (default from the interpreter)
--   --limit S        time_limit option given to the port (default 2700: a run
--                    that reaches it is recorded as over 45 minutes)
--   --budget S       with --async: frameBudget given to runAsync and the
--                    seconds given to LibILP.pump (default: the library's 8 ms)
--   --cpu N          the CPU the process is pinned to (taskset): its current
--                    frequency is recorded with every run, beside the load
--                    average and the package temperature
--
-- Times: wall clock from `date +%s.%N` (os.clock is CPU time, and Lua has no
-- finer wall clock), read just before highs:run() and just after it; CPU from
-- os.clock() around the same call. Model reading is not timed. Memory:
-- collectgarbage("count") (KiB) after reading the model and a full
-- collection; its peak during the run, sampled every SAMPLE_EVERY calls of
-- H.tick (the hook through which the solver hands control to the frame
-- scheduler; replaced here by a counter during synchronous runs) or, with
-- --async, in the onProgress hook after every frame; and at the end after a
-- full collection (with the solved Highs object still alive).

local ROOT_CHECK = io.open("LibILP.toc", "rb")
if not ROOT_CHECK then
    io.stderr:write("bench.lua: run it from the addon folder (where LibILP.toc is)\n")
    os.exit(2)
end
ROOT_CHECK:close()

---------------------------------------------------------------------------
-- Interpreter and, for Lua 5.2 and later, the shim of what Lua 5.1 has
---------------------------------------------------------------------------
local IS_JIT = rawget(_G, "jit") ~= nil
local interpreter
if IS_JIT then
    interpreter = jit.version .. (jit.status() and " (JIT on)" or " (JIT off: interpreter)")
else
    interpreter = _VERSION .. " (PUC-Rio)"
end
local shimmed = {}
if _VERSION ~= "Lua 5.1" then
    -- the library is written for Lua 5.1 (and LuaJIT): give it what it uses
    if not rawget(_G, "unpack") then unpack = table.unpack; shimmed[#shimmed + 1] = "unpack" end
    if not rawget(_G, "loadstring") then loadstring = load; shimmed[#shimmed + 1] = "loadstring" end
    if not table.getn then table.getn = function(t) return #t end; shimmed[#shimmed + 1] = "table.getn" end
    if not math.pow then math.pow = function(a, b) return a ^ b end; shimmed[#shimmed + 1] = "math.pow" end
    if not math.log10 then math.log10 = function(x) return math.log(x, 10) end; shimmed[#shimmed + 1] = "math.log10" end
    if not math.ldexp then math.ldexp = function(m, e) return m * 2.0 ^ e end; shimmed[#shimmed + 1] = "math.ldexp" end
    if not math.frexp then
        math.frexp = function(x)
            if x == 0 or x ~= x or x == math.huge or x == -math.huge then return x, 0 end
            local e = math.floor(math.log(math.abs(x), 2)) + 1
            local m = x / 2.0 ^ e
            if math.abs(m) >= 1 then m = m / 2; e = e + 1 elseif math.abs(m) < 0.5 then m = m * 2; e = e - 1 end
            return m, e
        end
        shimmed[#shimmed + 1] = "math.frexp"
    end
    if not rawget(_G, "bit") then
        -- LuaJIT's bit library: 32-bit operations, results as signed 32-bit
        -- numbers (floats here, as Lua 5.1 numbers are), written with the
        -- integer operators of Lua 5.3+ (loaded as a chunk so that this file
        -- still parses under Lua 5.1).
        bit = assert(load([[
            local floor = math.floor
            local function norm(x) return floor(x) % 4294967296 end
            local function out(r)
                r = r & 0xFFFFFFFF
                if r >= 0x80000000 then r = r - 0x100000000 end
                return r + 0.0
            end
            local function toint(x) return math.tointeger(norm(x)) end
            local b = {}
            function b.tobit(x) return out(toint(x)) end
            function b.band(a, ...) local r = toint(a)
                for i = 1, select("#", ...) do r = r & toint((select(i, ...))) end return out(r) end
            function b.bor(a, ...) local r = toint(a)
                for i = 1, select("#", ...) do r = r | toint((select(i, ...))) end return out(r) end
            function b.bxor(a, ...) local r = toint(a)
                for i = 1, select("#", ...) do r = r ~ toint((select(i, ...))) end return out(r) end
            function b.bnot(a) return out(~toint(a)) end
            function b.lshift(a, n) return out(toint(a) << (toint(n) & 31)) end
            function b.rshift(a, n) return out(toint(a) >> (toint(n) & 31)) end
            function b.arshift(a, n) local v = toint(a); if v >= 0x80000000 then v = v - 0x100000000 end
                return out(v >> (toint(n) & 31) | (v < 0 and ~(0xFFFFFFFF >> (toint(n) & 31)) or 0)) end
            function b.rol(a, n) n = toint(n) & 31; local v = toint(a)
                return out((v << n) | (v >> (32 - n))) end
            function b.ror(a, n) n = toint(n) & 31; local v = toint(a)
                return out((v >> n) | (v << (32 - n))) end
            function b.tohex(a, n) return string.format("%0" .. (n or 8) .. "x", toint(a)) end
            function b.bswap(a) local v = toint(a)
                return out(((v & 0xFF) << 24) | ((v & 0xFF00) << 8) | ((v >> 8) & 0xFF00) | (v >> 24)) end
            return b
        ]], "=bitshim"))()
        shimmed[#shimmed + 1] = "bit"
    end
    if not rawget(_G, "setfenv") then shimmed[#shimmed + 1] = "(setfenv absent, not shimmed: not used by src/)" end
end

---------------------------------------------------------------------------
-- Arguments
---------------------------------------------------------------------------
local opts = { reps = 3, once = 120, presolve = nil, async = false, sample = true, loadReps = 3,
    out = nil, label = nil, limit = 2700, names = nil }
do
    local i = 1
    while arg and arg[i] do
        local a = arg[i]
        if a == "--reps" then i = i + 1; opts.reps = tonumber(arg[i])
        elseif a == "--once" then i = i + 1; opts.once = tonumber(arg[i])
        elseif a == "--presolve" then i = i + 1; opts.presolve = arg[i]
        elseif a == "--async" then opts.async = true
        elseif a == "--nosample" then opts.sample = false
        elseif a == "--count-bit" then opts.countBit = true
        elseif a == "--cpu" then i = i + 1; opts.cpu = tonumber(arg[i])
        elseif a == "--budget" then i = i + 1; opts.budget = tonumber(arg[i])
        elseif a == "--load-reps" then i = i + 1; opts.loadReps = tonumber(arg[i])
        elseif a == "--out" then i = i + 1; opts.out = arg[i]
        elseif a == "--label" then i = i + 1; opts.label = arg[i]
        elseif a == "--limit" then i = i + 1; opts.limit = tonumber(arg[i])
        else opts.names = a end
        i = i + 1
    end
end
if not opts.label then
    if IS_JIT then opts.label = jit.status() and "luajit" or "luajit-joff"
    else opts.label = (_VERSION:gsub("Lua ", "lua")) end
end

---------------------------------------------------------------------------
-- Clocks
---------------------------------------------------------------------------
local cpu = os.clock
-- the load average (1, 5, 15 minutes) as /proc/loadavg has it, or nil
local function loadavg()
    local fh = io.open("/proc/loadavg", "rb")
    if not fh then return nil end
    local text = fh:read("*l")
    fh:close()
    local a, b, c = text:match("^(%S+) (%S+) (%S+)")
    return { tonumber(a), tonumber(b), tonumber(c) }
end
-- The package temperature (degrees C, the x86_pkg_temp thermal zone) and the
-- current frequency (MHz) of the CPU given with --cpu, or nil.
local pkgZone
for z = 0, 31 do
    local fh = io.open("/sys/class/thermal/thermal_zone" .. z .. "/type", "rb")
    if fh then
        local t = fh:read("*l")
        fh:close()
        if t == "x86_pkg_temp" then pkgZone = "/sys/class/thermal/thermal_zone" .. z .. "/temp" end
    end
end
local function readNumber(path)
    if not path then return nil end
    local fh = io.open(path, "rb")
    if not fh then return nil end
    local v = tonumber(fh:read("*l"))
    fh:close()
    return v
end
local function readings()
    local l = loadavg()
    local t = readNumber(pkgZone)
    local f = opts.cpu and readNumber("/sys/devices/system/cpu/cpu" .. opts.cpu .. "/cpufreq/scaling_cur_freq")
    return { load = l and l[1], temp_c = t and t / 1000, freq_mhz = f and f / 1000, cpu = opts.cpu }
end
local function wall()
    local pipe = io.popen("date +%s.%N")
    local text = pipe:read("*l")
    pipe:close()
    return tonumber(text)
end

---------------------------------------------------------------------------
-- The library load, timed (each time from nothing: the global LibILP removed)
---------------------------------------------------------------------------
-- --count-bit: every call of a bit function is counted (per function), to
-- estimate the share of a Lua-written bit library in the time. The wrapping
-- is done before the library loads, as its files keep `bit` in locals.
local bitCalls
if opts.countBit and rawget(_G, "bit") then
    bitCalls = {}
    local wrapped = {}
    for name, fn in pairs(bit) do
        if type(fn) == "function" then
            bitCalls[name] = 0
            wrapped[name] = function(...)
                bitCalls[name] = bitCalls[name] + 1
                return fn(...)
            end
        else
            wrapped[name] = fn
        end
    end
    bit = wrapped
end

local loads = {}
local H
for r = 1, math.max(1, opts.loadReps) do
    LibILP = nil
    collectgarbage("collect")
    local w0, c0 = wall(), cpu()
    H = dofile("tests/load.lua")()
    local c1, w1 = cpu(), wall()
    loads[#loads + 1] = { wall = w1 - w0, cpu = c1 - c0 }
end
collectgarbage("collect")
local memAfterLoad = collectgarbage("count")

-- Which state of the library was measured (it is being edited while the
-- benchmark runs): the number of `H.tick()` sites in the files of LibILP.toc.
local tickSites = 0
for line in io.lines("LibILP.toc") do
    local name = line:match("^(src\\.+%.lua)%s*$")
    if name then
        local fh = io.open((name:gsub("\\", "/")), "rb")
        if fh then
            local text = fh:read("*a")
            fh:close()
            for _ in text:gmatch("H%.tick%(%)") do tickSites = tickSites + 1 end
        end
    end
end

-- Where `bit` comes from: LuaJIT's built-in library, the shim above, or one
-- loaded before this file (tests/bit51.lua for Lua 5.1, through -e).
local bitSource = IS_JIT and "LuaJIT built-in (C)" or nil
for _, s in ipairs(shimmed) do if s == "bit" then bitSource = "bench.lua shim (Lua 5.3+ integer operators)" end end
if not bitSource then bitSource = "loaded before bench.lua (for Lua 5.1: tests/bit51.lua, written in Lua)" end
local lib = LibILP
local failedFiles = {}
for name, state in pairs(H.loaded) do
    if state == "failed" then failedFiles[#failedFiles + 1] = name end
end
table.sort(failedFiles)

---------------------------------------------------------------------------
-- Problems
---------------------------------------------------------------------------
local problems = {}
for line in io.lines("tests/bench/problems.txt") do
    local path = line:match("^%s*([^#%s]+)")
    if path then
        -- the name: the file name without ".mps" (".lp" is kept: some instances exist as both)
        local name = path:match("([^/]+)$"):gsub("%.mps$", "")
        problems[#problems + 1] = { name = name, path = path }
    end
end
local function wanted(name)
    if not opts.names then return true end
    for pattern in opts.names:gmatch("[^,]+") do
        if pattern:sub(-1) == "*" then
            if name:sub(1, #pattern - 1) == pattern:sub(1, -2) then return true end
        elseif name == pattern then
            return true
        end
    end
    return false
end

---------------------------------------------------------------------------
-- One run
---------------------------------------------------------------------------
local SAMPLE_EVERY = 64
local function newHighs(path)
    local highs = lib.Highs.new()
    highs:setOptionValue("output_flag", false)
    if opts.presolve then highs:setOptionValue("presolve", opts.presolve) end
    highs:setOptionValue("time_limit", opts.limit)
    local status = highs:readModel(path)
    return highs, status
end

local function results(highs, out)
    local info = highs:getInfo()
    out.status = highs:modelStatusToString(highs:getModelStatus())
    out.objective = info.objective_function_value
    out.nodes = info.mip_node_count
    out.lp_iterations = info.simplex_iteration_count
    out.mip_gap = info.mip_gap
end

local function runSync(path)
    local highs, readStatus = newHighs(path)
    local out = { read_status = readStatus }
    collectgarbage("collect")
    out.mem_before_kb = collectgarbage("count")
    local peak = out.mem_before_kb
    local savedTick = H.tick
    if opts.sample then
        local calls = 0
        local count = collectgarbage
        H.tick = function()
            calls = calls + 1
            if calls >= SAMPLE_EVERY then
                calls = 0
                local m = count("count")
                if m > peak then peak = m end
            end
            return false
        end
    end
    if bitCalls then for name in pairs(bitCalls) do bitCalls[name] = 0 end end
    out.started = os.date("%Y-%m-%dT%H:%M:%S")
    out.loadavg_start = loadavg()
    out.at_start = readings()
    local w0, c0 = wall(), cpu()
    local ok, err = pcall(highs.run, highs)
    local c1, w1 = cpu(), wall()
    out.loadavg_end = loadavg()
    out.at_end = readings()
    H.tick = savedTick
    if bitCalls then
        out.bit_calls = {}
        for name, n in pairs(bitCalls) do if n > 0 then out.bit_calls[name] = n end end
    end
    local m = collectgarbage("count")
    if m > peak then peak = m end
    out.wall = w1 - w0
    out.cpu = c1 - c0
    if not ok then
        out.error = tostring(err)
        return out
    end
    out.mem_peak_kb = peak
    collectgarbage("collect")
    out.mem_end_kb = collectgarbage("count")
    results(highs, out)
    return out
end

local function runAsync(path)
    local highs, readStatus = newHighs(path)
    local out = { read_status = readStatus }
    collectgarbage("collect")
    out.mem_before_kb = collectgarbage("count")
    local peak = out.mem_before_kb
    local failure
    local job = highs:runAsync({
        frameBudget = opts.budget, -- nil: the library's default (a job is capped at its own budget)
        onProgress = function()
            local m = collectgarbage("count")
            if m > peak then peak = m end
        end,
        onError = function(message) failure = message end,
    })
    local budget = job.frameBudget
    local frames, work, maxFrame, over = 0, 0, 0, 0
    out.started = os.date("%Y-%m-%dT%H:%M:%S")
    out.loadavg_start = loadavg()
    out.at_start = readings()
    local w0, c0 = wall(), cpu()
    while true do
        local f0 = cpu()
        local left = lib.pump(opts.budget)
        local dt = cpu() - f0
        frames = frames + 1
        work = work + dt
        if dt > maxFrame then maxFrame = dt end
        if dt > budget * 1.5 then over = over + 1 end
        if left == 0 then break end
    end
    local c1, w1 = cpu(), wall()
    out.loadavg_end = loadavg()
    out.at_end = readings()
    out.wall = w1 - w0
    out.cpu = c1 - c0
    out.frames = frames
    out.frame_budget = budget
    out.work_cpu = work
    out.mean_frame = work / frames
    out.max_frame = maxFrame
    out.frames_over_1_5_budget = over
    out.job_status = job:status()
    if failure then
        out.error = failure
        return out
    end
    out.mem_peak_kb = peak
    collectgarbage("collect")
    out.mem_end_kb = collectgarbage("count")
    results(highs, out)
    return out
end

---------------------------------------------------------------------------
-- JSON
---------------------------------------------------------------------------
local function json(v, indent)
    indent = indent or ""
    local t = type(v)
    if t == "nil" then return "null"
    elseif t == "boolean" then return tostring(v)
    elseif t == "number" then
        if v ~= v then return "null" end
        if v == math.huge then return "1e999" end
        if v == -math.huge then return "-1e999" end
        return string.format("%.17g", v)
    elseif t == "string" then
        return '"' .. v:gsub('[%c"\\]', function(c)
            if c == '"' then return '\\"' elseif c == "\\" then return "\\\\"
            elseif c == "\n" then return "\\n" elseif c == "\t" then return "\\t" end
            return string.format("\\u%04x", c:byte())
        end) .. '"'
    end
    local inner = indent .. " "
    if #v > 0 or next(v) == nil then
        local parts = {}
        for k = 1, #v do parts[k] = inner .. json(v[k], inner) end
        if #parts == 0 then return "[]" end
        return "[\n" .. table.concat(parts, ",\n") .. "\n" .. indent .. "]"
    end
    local keys = {}
    for k in pairs(v) do keys[#keys + 1] = tostring(k) end
    table.sort(keys)
    local parts = {}
    for _, k in ipairs(keys) do parts[#parts + 1] = inner .. json(k) .. ": " .. json(v[k], inner) end
    return "{\n" .. table.concat(parts, ",\n") .. "\n" .. indent .. "}"
end

local function median(list)
    local s = {}
    for k = 1, #list do s[k] = list[k] end
    table.sort(s)
    local n = #s
    if n == 0 then return nil end
    if n % 2 == 1 then return s[(n + 1) / 2] end
    return (s[n / 2] + s[n / 2 + 1]) / 2
end

---------------------------------------------------------------------------
-- Main
---------------------------------------------------------------------------
local report = {
    label = opts.label, interpreter = interpreter, version = _VERSION, shim = shimmed,
    mode = opts.async and "async" or "sync", presolve = opts.presolve or "default",
    sample_memory = opts.sample, sample_every = SAMPLE_EVERY,
    load = loads, load_wall_median = median((function() local l = {}
        for k = 1, #loads do l[k] = loads[k].wall end return l end)()),
    load_cpu_median = median((function() local l = {}
        for k = 1, #loads do l[k] = loads[k].cpu end return l end)()),
    mem_after_load_kb = memAfterLoad, files_failed_to_load = failedFiles,
    tick_sites = tickSites, bit_source = bitSource, count_bit = opts.countBit or false,
    started = os.date("!%Y-%m-%dT%H:%M:%SZ"), loadavg_start = loadavg(), problems = {},
}
io.stderr:write(("%s  load %.3f s (median of %d)%s\n"):format(interpreter, report.load_wall_median, #loads,
    #failedFiles > 0 and ("  FAILED FILES: " .. table.concat(failedFiles, " ")) or ""))

local outPath = opts.out or ("tests/bench/results/" .. opts.label .. (opts.async and "-async" or "")
    .. (opts.presolve and ("-presolve-" .. opts.presolve) or "") .. ".json")
local function save()
    local fh = assert(io.open(outPath, "wb"))
    fh:write(json(report), "\n")
    fh:close()
end

-- With a list of plain names, the problems run in the order of that list
-- (so that a resume can go shortest first); otherwise in problems.txt order.
if opts.names and not opts.names:find("%*") then
    local byName = {}
    for _, problem in ipairs(problems) do byName[problem.name] = problem end
    local ordered = {}
    for name in opts.names:gmatch("[^,]+") do
        if byName[name] then ordered[#ordered + 1] = byName[name] end
    end
    problems = ordered
end

for _, problem in ipairs(problems) do
    if wanted(problem.name) then
        local runs = {}
        for r = 1, opts.reps do
            collectgarbage("collect")
            local ok, out = pcall(opts.async and runAsync or runSync, problem.path)
            if not ok then out = { error = tostring(out) } end
            runs[#runs + 1] = out
            io.stderr:write(("  %-28s run %d  wall %8.3f  cpu %8.3f  %s  obj %s  nodes %s  iters %s%s\n"):format(
                problem.name, r, out.wall or -1, out.cpu or -1, tostring(out.status), tostring(out.objective),
                tostring(out.nodes), tostring(out.lp_iterations),
                out.frames and ("  frames " .. out.frames) or "")
                .. (out.error and ("    ERROR: " .. out.error:sub(1, 300) .. "\n") or ""))
            if out.error or (out.wall or 0) > opts.once then break end
        end
        local walls, cpus = {}, {}
        for k = 1, #runs do
            if runs[k].wall then walls[#walls + 1] = runs[k].wall; cpus[#cpus + 1] = runs[k].cpu end
        end
        local last = runs[#runs]
        local peak, endMem = 0, nil
        for k = 1, #runs do
            if (runs[k].mem_peak_kb or 0) > peak then peak = runs[k].mem_peak_kb end
            endMem = runs[k].mem_end_kb or endMem
        end
        report.problems[problem.name] = {
            path = problem.path, runs = runs, n = #runs,
            wall = median(walls), cpu = median(cpus),
            status = last.status, objective = last.objective, nodes = last.nodes,
            lp_iterations = last.lp_iterations, error = last.error,
            mem_before_kb = last.mem_before_kb, mem_peak_kb = peak, mem_end_kb = endMem,
            frames = last.frames, work_cpu = last.work_cpu, mean_frame = last.mean_frame,
            max_frame = last.max_frame, frame_budget = last.frame_budget, bit_calls = last.bit_calls,
        }
        save()
    end
end
report.finished = os.date("!%Y-%m-%dT%H:%M:%SZ")
report.loadavg_end = loadavg()
save()
