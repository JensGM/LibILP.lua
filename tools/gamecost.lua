-- A cost model of the game's interpreter: counts the operations of one solve
-- and weights them with what each kind costs in the World of Warcraft client
-- (measured there with Bench.lua's micro-benchmarks, 2026-11-25), so that a
-- build variant can be judged by its predicted time in the game, which the
-- offline wall clock cannot show (calls cost 3 to 4 times as much there,
-- arithmetic and table reads about twice).
--
-- The counts come from lua51count, Lua 5.1.5 with tools/lcount/ added
-- (see tools/lcount/README): every VM instruction by opcode and function
-- prototype, every call by callee and by calling prototype, tables and
-- closures made, bytes allocated; and a native `bit` library with the
-- semantics of tests/bit51.lua, so that bit operations count as the C calls
-- they are in the game.
--
--   lua51count tools/gamecost.lua run DUMP [model.mps [name=value ...]]
--       one solve, counted (without a model: Bench.lua's fixed MIP, the one
--       `/libilp bench` solves); LIBILP_BUILD=dir loads a build. The counts
--       go to DUMP, with the names of the C functions; a trace of the solve
--       (nodes, iterations, objective and every column value to 17 digits)
--       to DUMP.trace.
--   lua-5.1 tools/gamecost.lua report DUMP [DUMP2 ...]
--       per dump: the counts by kind, the predicted time offline (desktop
--       lua-5.1) and in the game; with several dumps, each against the
--       first; --top N adds the N prototypes and C functions that cost most
--       in the game.
--
-- The model: time = sum over kinds of count x cost. Costs per kind (ns),
-- derived from the micro-benchmarks by subtracting the instructions each
-- loop body has besides the one measured (`closure` is MOVE, MOVE, CALL,
-- GETUPVAL, ADD, RETURN; `method` adds SELF and a GETTABLE; `alloc` is
-- NEWTABLE, two MOVEs and SETLIST); the cost of a cheap instruction (MOVE,
-- LOADK, JMP, ...) is not measured and is taken as 0.6 of a loop step.
local GAME = {
    cheap = 2.5, loop = 4.0, arith = 4.9, mod = 9, pow = 25, cmp = 5.5, get = 11.1, set = 14,
    self = 11.9, luacall = 48.6, ccall = 49, table = 158, setlist = 10, closure = 150, concat = 80,
    len = 6, vararg = 6,
}
local OFFLINE = { -- desktop lua-5.1, Bench.lua's micro-benchmarks on CPU 12 (2026-11-25)
    cheap = 1.5, loop = 2.7, arith = 2.45, mod = 5, pow = 15, cmp = 2.7, get = 4.3, set = 6.9,
    self = 5.7, luacall = 10.05, ccall = 13, table = 85, setlist = 5, closure = 80, concat = 50,
    len = 3, vararg = 3,
}
local KIND = {
    MOVE = "cheap", LOADK = "cheap", LOADBOOL = "cheap", LOADNIL = "cheap", GETUPVAL = "cheap",
    SETUPVAL = "cheap", JMP = "cheap", TEST = "cheap", TESTSET = "cheap", NOT = "cheap", CLOSE = "cheap",
    FORLOOP = "loop", FORPREP = "loop", TFORLOOP = "loop",
    ADD = "arith", SUB = "arith", MUL = "arith", DIV = "arith", UNM = "arith", MOD = "mod", POW = "pow",
    EQ = "cmp", LT = "cmp", LE = "cmp",
    GETTABLE = "get", GETGLOBAL = "get", SETTABLE = "set", SETGLOBAL = "set",
    SELF = "self", SETLIST = "setlist", CLOSURE = "closure", CONCAT = "concat", LEN = "len", VARARG = "vararg",
    -- calls are counted by callee (entries), whatever made them (CALL, TAILCALL,
    -- a metamethod, a C function calling back); NEWTABLE by tables made
    CALL = false, TAILCALL = false, RETURN = false, NEWTABLE = false,
}
local ORDER = { "cheap", "loop", "arith", "mod", "pow", "cmp", "get", "set", "self", "luacall", "ccall",
    "table", "setlist", "closure", "concat", "len", "vararg" }

local mode = arg[1]

---------------------------------------------------------------------------
-- run
---------------------------------------------------------------------------
if mode == "run" then
    assert(rawget(_G, "__count"), "run this under lua51count (tools/lcount/README)")
    local dump, model = arg[2], arg[3]
    dofile("tests/load.lua")()
    local lib = LibILP
    local H = lib.highs
    local highs
    if model then
        highs = lib.Highs.new()
        highs:setOptionValue("output_flag", false)
        for i = 4, #arg do
            local name, value = arg[i]:match("^([^=]+)=(.*)$")
            highs:setOptionValue(name, tonumber(value) or (value == "true" and true) or (value == "false" and false) or value)
        end
        assert(highs:readModel(model) == 0, "cannot read " .. model)
    else
        dofile("Bench.lua")
        highs = lib.bench.buildModel()
    end
    local ticks = 0
    H.tick = function()
        ticks = ticks + 1
        return false
    end
    collectgarbage("collect")
    local t0 = os.clock()
    __countreset()
    __count(true)
    highs:run()
    __count(false)
    local t = os.clock() - t0
    __countdump(dump)
    -- names of the C functions
    local f = assert(io.open(dump, "a"))
    local seen = {}
    local function scan(tbl, prefix)
        for k, v in pairs(tbl) do
            if type(v) == "function" and type(k) == "string" then
                local key = tostring(v)
                if not seen[key] then
                    seen[key] = true
                    f:write("N ", key, " ", prefix, k, "\n")
                end
            end
        end
    end
    for _, libname in ipairs({ "math", "string", "table", "bit", "coroutine", "os", "io", "debug" }) do
        if type(_G[libname]) == "table" then scan(_G[libname], libname .. ".") end
    end
    scan(_G, "")
    scan(H, "H.")
    local info = highs:getInfo()
    f:write(("RUN seconds %.3f ticks %d nodes %d lpit %d obj %.17g\n"):format(t, ticks, info.mip_node_count or -1,
        info.simplex_iteration_count or -1, info.objective_function_value or 0))
    f:close()
    local tr = assert(io.open(dump .. ".trace", "w"))
    tr:write(("status %s nodes %s lpit %s obj %.17g\n"):format(tostring(highs:getModelStatus()),
        tostring(info.mip_node_count), tostring(info.simplex_iteration_count), info.objective_function_value))
    local sol = highs:getSolution()
    for _, field in ipairs({ "col_value", "row_value" }) do
        local v = sol[field]
        if v and v.n then
            local parts = {}
            for j = 0, v.n - 1 do parts[#parts + 1] = ("%.17g"):format(v[j]) end
            tr:write(field, " ", table.concat(parts, " "), "\n")
        end
    end
    tr:close()
    print(("counted: %.2f s (with counting), %d H.tick calls"):format(t, ticks))
    return
end

---------------------------------------------------------------------------
-- report
---------------------------------------------------------------------------
assert(mode == "report", "usage: gamecost.lua run DUMP [model ...] | report DUMP [DUMP2 ...] [--top N]")
local files, top = {}, 0
do
    local i = 2
    while arg[i] do
        if arg[i] == "--top" then i = i + 1; top = tonumber(arg[i])
        else files[#files + 1] = arg[i] end
        i = i + 1
    end
end

local function readDump(path)
    local d = { ops = {}, fns = {}, cfns = {}, names = {}, kinds = {} }
    local opnames
    for line in io.lines(path) do
        local tag = line:match("^(%S+)")
        if tag == "TOT" then
            d.tables, d.closures, d.bytes = line:match("tables (%d+) lclosures (%d+) bytes (%d+)")
            d.tables, d.closures, d.bytes = tonumber(d.tables), tonumber(d.closures), tonumber(d.bytes)
        elseif tag == "OPS" then
            opnames = {}
            for w in line:gmatch("%S+") do opnames[#opnames + 1] = w end
            table.remove(opnames, 1)
        elseif tag == "L" then
            local fields = {}
            for w in line:gmatch("%S+") do fields[#fields + 1] = w end
            local fn = { name = fields[2], entries = tonumber(fields[3]), callsLua = tonumber(fields[4]),
                callsC = tonumber(fields[5]), ops = {} }
            for k, op in ipairs(opnames) do
                local n = tonumber(fields[5 + k])
                fn.ops[op] = n
                d.ops[op] = (d.ops[op] or 0) + n
            end
            local prev = d.fns[fn.name]
            if prev then -- two prototypes on one line (a function literal and its file's chunk...)
                prev.entries, prev.callsLua, prev.callsC = prev.entries + fn.entries, prev.callsLua + fn.callsLua,
                    prev.callsC + fn.callsC
                for op, n in pairs(fn.ops) do prev.ops[op] = prev.ops[op] + n end
            else
                d.fns[fn.name] = fn
            end
        elseif tag == "C" then
            local key, n = line:match("^C (function: %S+) (%d+)")
            d.cfns[key] = (d.cfns[key] or 0) + tonumber(n)
        elseif tag == "N" then
            local key, name = line:match("^N (function: %S+) (%S+)")
            d.names[key] = d.names[key] or name
        elseif tag == "RUN" then
            d.run = line:sub(5)
        elseif tag == "S" then
            local site, nl, nc = line:match("^S (%S+) (%d+) (%d+)")
            d.sites = d.sites or {}
            d.sites[#d.sites + 1] = { site = site, lua = tonumber(nl), c = tonumber(nc) }
        end
    end
    -- counts by kind
    local k = d.kinds
    for _, kind in ipairs(ORDER) do k[kind] = 0 end
    for op, n in pairs(d.ops) do
        local kind = KIND[op]
        assert(kind ~= nil, "opcode without a kind: " .. op)
        if kind then k[kind] = k[kind] + n end
    end
    for _, fn in pairs(d.fns) do k.luacall = k.luacall + fn.entries end
    for _, n in pairs(d.cfns) do k.ccall = k.ccall + n end
    k.table = d.tables
    return d
end

local function cost(kinds, model)
    local t = 0
    for _, kind in ipairs(ORDER) do t = t + kinds[kind] * model[kind] end
    return t * 1e-9
end

local function fnCost(fn, model)
    local t = 0
    for op, n in pairs(fn.ops) do
        local kind = KIND[op]
        if kind then t = t + n * model[kind] end
    end
    t = t + fn.callsLua * model.luacall + fn.callsC * model.ccall + (fn.ops.NEWTABLE or 0) * model.table
    return t * 1e-9
end

local dumps = {}
for i, path in ipairs(files) do dumps[i] = readDump(path) end
local base = dumps[1]
local function fmtCount(n) return ("%.1fM"):format(n / 1e6) end

print(("%-10s" .. ("%12s"):rep(#dumps)):format("kind", unpack(files)))
for _, kind in ipairs(ORDER) do
    local row = { ("%-10s"):format(kind) }
    for _, d in ipairs(dumps) do
        local s = fmtCount(d.kinds[kind])
        if d ~= base and base.kinds[kind] > 0 then s = s .. (" %+.0f%%"):format((d.kinds[kind] / base.kinds[kind] - 1) * 100) end
        row[#row + 1] = ("%12s"):format(s)
    end
    print(table.concat(row, " "))
end
local function line(label, f)
    local row = { ("%-10s"):format(label) }
    for _, d in ipairs(dumps) do row[#row + 1] = ("%12s"):format(f(d)) end
    print(table.concat(row, " "))
end
line("MB alloc", function(d) return ("%.1f"):format(d.bytes / 2 ^ 20) end)
line("closures", function(d) return fmtCount(d.closures) end)
line("offline s", function(d) return ("%.3f"):format(cost(d.kinds, OFFLINE)) end)
line("game s", function(d) return ("%.3f"):format(cost(d.kinds, GAME)) end)
line("game ratio", function(d) return ("%.4f"):format(cost(d.kinds, GAME) / cost(base.kinds, GAME)) end)
line("offl ratio", function(d) return ("%.4f"):format(cost(d.kinds, OFFLINE) / cost(base.kinds, OFFLINE)) end)
line("game share", function(d)
    local c = cost(d.kinds, GAME)
    return ("calls %.0f%%"):format((d.kinds.luacall * GAME.luacall + d.kinds.ccall * GAME.ccall + d.kinds.self * GAME.self) * 1e-9 / c * 100)
end)
for _, d in ipairs(dumps) do if d.run then print("run: " .. d.run) end end

if top > 0 then
    for i, d in ipairs(dumps) do
        print(("\n%s: the %d prototypes that cost most in the game (self: own instructions and the calls they make)"):format(files[i], top))
        local list = {}
        for _, fn in pairs(d.fns) do list[#list + 1] = fn end
        for _, fn in ipairs(list) do fn.cost = fnCost(fn, GAME) end
        table.sort(list, function(a, b) return a.cost > b.cost end)
        print(("%8s %10s %10s %10s %8s  %s"):format("game s", "entries", "Lua calls", "C calls", "SELF", "prototype"))
        for j = 1, math.min(top, #list) do
            local fn = list[j]
            print(("%8.3f %10d %10d %10d %8d  %s"):format(fn.cost, fn.entries, fn.callsLua, fn.callsC, fn.ops.SELF or 0, fn.name))
        end
        if d.sites then
            for _, kind in ipairs({ "lua", "c" }) do
                table.sort(d.sites, function(a, b) return a[kind] > b[kind] end)
                print(("\n%s: the %d lines that make the most %s calls"):format(files[i], top, kind == "lua" and "Lua" or "C"))
                for j = 1, math.min(top, #d.sites) do print(("%12d  %s"):format(d.sites[j][kind], d.sites[j].site)) end
            end
        end
        print(("\n%s: C functions by calls"):format(files[i]))
        local cl = {}
        for key, n in pairs(d.cfns) do cl[#cl + 1] = { name = d.names[key] or key, n = n } end
        table.sort(cl, function(a, b) return a.n > b.n end)
        for j = 1, math.min(top, #cl) do print(("%12d  %s"):format(cl[j].n, cl[j].name)) end
    end
end
