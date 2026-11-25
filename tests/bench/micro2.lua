-- Micro-benchmarks, second set: the patterns of mature source-to-source
-- optimisers (Closure Compiler, Terser, Prepack, classic compiler passes)
-- and the Lua 5.1 "with the grain" idioms, each in two (or three) forms run
-- back to back, a million times each, best of REPS. From the addon folder:
--
--   lua-5.1 tests/bench/micro2.lua [reps] [filter]
--
-- Same harness as tests/bench/micro.lua: the forms run in alternation
-- (A B A B ...), the empty loop's cost is subtracted, the ratio is the
-- figure to read. Every form computes the same thing as the first.
local clock = os.clock
local N = 1000000
local REPS = tonumber(arg and arg[1]) or 5
local FILTER = arg and arg[2]

local function time(f)
    local t = clock()
    f(N)
    return clock() - t
end

local results = {}
local function bench(name, forms)
    if FILTER and not name:find(FILTER, 1, true) then return end
    local best = {}
    for _ = 1, REPS do
        for i, form in ipairs(forms) do
            collectgarbage()
            local t = time(form[2])
            if not best[i] or t < best[i] then best[i] = t end
        end
    end
    results[#results + 1] = { name = name, forms = forms, best = best }
end

local empty = function(n) for i = 1, n do end end
local emptyTime = math.huge
for _ = 1, REPS * 2 do emptyTime = math.min(emptyTime, time(empty)) end

local floor, abs = math.floor, math.abs
local sink = 0

---------------------------------------------------------------------------
-- Classic passes
---------------------------------------------------------------------------
-- CSE: a[i] read three times in a block / once into a local
local arr = {}
for i = 0, 1023 do arr[i] = i * 0.5 end
bench("CSE: a[i] read 3x / once to a local", {
    { "a[i] three times", function(n) local a, s = arr, 0
        for i = 1, n do local k = i % 1024; s = a[k] * 2 + a[k] * a[k] end; sink = s end },
    { "local x = a[i]", function(n) local a, s = arr, 0
        for i = 1, n do local k = i % 1024; local x = a[k]; s = x * 2 + x * x end; sink = s end },
})
local obj = { rhs = 3.5, sense = 2, coeff = 1.25, value = 7 }
bench("CSE: o.f read 2x / once to a local", {
    { "o.f twice", function(n) local o, s = obj, 0
        for i = 1, n do s = o.coeff * i + o.coeff end; sink = s end },
    { "local f = o.f", function(n) local o, s = obj, 0
        for i = 1, n do local c = o.coeff; s = c * i + c end; sink = s end },
})
bench("CSE: elseif chain on o.f (3rd arm) / field read once", {
    { "if o.f == 1 elseif o.f == 2 ..", function(n) local o, s = obj, 0
        for i = 1, n do if o.sense == 0 then s = 1 elseif o.sense == 1 then s = 2 else s = 3 end end; sink = s end },
    { "local f = o.f; if f == ..", function(n) local o, s = obj, 0
        for i = 1, n do local f = o.sense; if f == 0 then s = 1 elseif f == 1 then s = 2 else s = 3 end end; sink = s end },
})
local nested = { a = { b = { c = 5 } } }
bench("property flattening: t.a.b.c / local", {
    { "t.a.b.c", function(n) local t, s = nested, 0; for i = 1, n do s = s + t.a.b.c end; sink = s end },
    { "flattened local", function(n) local c, s = nested.a.b.c, 0; for i = 1, n do s = s + c end; sink = s end },
})
local K = { HighsDebugLevel = { kNone = 0 }, kSomeString = "x", Cls = { new = function() end } }
bench("H.X.kY non-number (a function) / upvalue", {
    { "K.Cls.new (upvalue K)", function(n) local s; for i = 1, n do s = K.Cls.new end; sink = s end },
    { "upvalue new", (function() local new = K.Cls.new; return function(n) local s; for i = 1, n do s = new end; sink = s end end)() },
})
bench("strength reduction: i % 64 == 0 / countdown", {
    { "i % 64 == 0", function(n) local c = 0; for i = 1, n do if i % 64 == 0 then c = c + 1 end end; sink = c end },
    { "countdown", function(n) local c, d = 0, 64; for i = 1, n do d = d - 1; if d == 0 then d = 64; c = c + 1 end end; sink = c end },
})
bench("strength reduction: x / 2 / x * 0.5 (exact)", {
    { "x / 2", function(n) local s = 0; for i = 1, n do s = i / 2 end; sink = s end },
    { "x * 0.5", function(n) local s = 0; for i = 1, n do s = i * 0.5 end; sink = s end },
})
bench("strength reduction: x ^ 2 / x * x (NOT exact in general)", {
    { "x ^ 2", function(n) local s = 0; for i = 1, n do s = i ^ 2 end; sink = s end },
    { "x * x", function(n) local s = 0; for i = 1, n do s = i * i end; sink = s end },
})
local flag = false
bench("loop unswitching: if inv in the body / two loops", {
    { "if flag inside", function(n) local f, s = flag, 0
        for i = 1, n do if f then s = s + i else s = s - i end end; sink = s end },
    { "if outside, two loops", function(n) local f, s = flag, 0
        if f then for i = 1, n do s = s + i end else for i = 1, n do s = s - i end end; sink = s end },
})
bench("dead code: if upvalue-false then / nothing", {
    { "if DEBUG then .. end", function(n) local s = 0
        for i = 1, n do if flag then s = s + 1 end; s = s + i end; sink = s end },
    { "removed", function(n) local s = 0; for i = 1, n do s = s + i end; sink = s end },
})
bench("loop-invariant: v.n in a while condition / hoisted", {
    { "while i < v.n", function(n) local v = { n = n }; local i = 0; while i < v.n do i = i + 1 end; sink = i end },
    { "local vn = v.n", function(n) local v = { n = n }; local i, vn = 0, v.n; while i < vn do i = i + 1 end; sink = i end },
})
bench("escape analysis: {x=,y=} temporary read back / two locals", {
    { "temporary table", function(n) local s = 0; for i = 1, n do local p = { x = i, y = 2 }; s = p.x + p.y end; sink = s end },
    { "scalar replaced", function(n) local s = 0; for i = 1, n do local px, py = i, 2; s = px + py end; sink = s end },
})
local function small(a, b) return a * b + 1 end
bench("inlining: small local function call / body", {
    { "small(a, b)", function(n) local s = 0; for i = 1, n do s = small(i, 3) end; sink = s end },
    { "inlined", function(n) local s = 0; for i = 1, n do s = i * 3 + 1 end; sink = s end },
})

---------------------------------------------------------------------------
-- Lua 5.1 idioms
---------------------------------------------------------------------------
G_global_x = 1.5
local upv = 1.5
bench("variable: global / upvalue / local", {
    { "global", function(n) local s = 0; for i = 1, n do s = G_global_x end; sink = s end },
    { "upvalue", function(n) local s = 0; for i = 1, n do s = upv end; sink = s end },
    { "local", function(n) local s, l = 0, upv; for i = 1, n do s = l end; sink = s end },
})
local list = {}
for i = 1, 100 do list[i] = i end
bench("iteration over 100: numeric for / ipairs / pairs (per element)", {
    { "for i = 1, #t", function(n) local s = 0; for r = 1, n / 100 do local t = list; for i = 1, #t do s = s + t[i] end end; sink = s end },
    { "ipairs", function(n) local s = 0; for r = 1, n / 100 do for _, v in ipairs(list) do s = s + v end end; sink = s end },
    { "pairs", function(n) local s = 0; for r = 1, n / 100 do for _, v in pairs(list) do s = s + v end end; sink = s end },
})
bench("append: t[#t+1] / counter / v[v.n], v.n = v.n+1", {
    { "t[#t + 1] = x", function(n) local t = {}; for i = 1, n do t[#t + 1] = i end; sink = #t end },
    { "c = c + 1; t[c] = x", function(n) local t, c = {}, 0; for i = 1, n do c = c + 1; t[c] = i end; sink = c end },
    { "v[v.n] = x; v.n = v.n + 1", function(n) local v = { n = 0 }; for i = 1, n do v[v.n] = i; v.n = v.n + 1 end; sink = v.n end },
})
bench("length: #t (100 entries) / field t.n", {
    { "#t", function(n) local t, s = list, 0; for i = 1, n do s = #t end; sink = s end },
    { "t.n", function(n) local t, s = { n = 100 }, 0; for i = 1, n do s = t.n end; sink = s end },
})
local function va(...) return select("#", ...) + (select(1, ...)) end
local function fixed(a, b) return 2 + a end
bench("varargs + select / fixed parameters", {
    { "f(...) select", function(n) local s = 0; for i = 1, n do s = va(i, 2) end; sink = s end },
    { "f(a, b)", function(n) local s = 0; for i = 1, n do s = fixed(i, 2) end; sink = s end },
})
local pairT = { 1, 2, 3 }
bench("unpack(t) of 3 / t[1], t[2], t[3]", {
    { "unpack", function(n) local s = 0; for i = 1, n do local a, b, c = unpack(pairT); s = a + b + c end; sink = s end },
    { "indexing", function(n) local s = 0; for i = 1, n do local t = pairT; local a, b, c = t[1], t[2], t[3]; s = a + b + c end; sink = s end },
})
bench("string building, 100 pieces: .. in a loop / table.concat (per piece)", {
    { "s = s .. x", function(n) local r; for k = 1, n / 100 do local s = ""; for i = 1, 100 do s = s .. "ab" end; r = s end; sink = #r end },
    { "table.concat", function(n) local r; for k = 1, n / 100 do local t = {}; for i = 1, 100 do t[i] = "ab" end; r = table.concat(t) end; sink = #r end },
})
bench("closure per iteration / none", {
    { "function() end per iteration", function(n) local s = 0; for i = 1, n do local f = function() return i end; s = s + 1 end; sink = s end },
    { "none", function(n) local s = 0; for i = 1, n do s = s + 1 end; sink = s end },
})
local Cls = {}
Cls.__index = Cls
function Cls:get() return self.v end
local Sub = setmetatable({}, { __index = Cls })
Sub.__index = Sub
local inst = setmetatable({ v = 3 }, Cls)
local inst2 = setmetatable({ v = 3 }, Sub)
local get = Cls.get
bench("method call: o:m() / one-level __index / two-level __index / local fn", {
    { "o:get() (1 __index)", function(n) local o, s = inst, 0; for i = 1, n do s = o:get() end; sink = s end },
    { "o:get() (2 __index)", function(n) local o, s = inst2, 0; for i = 1, n do s = o:get() end; sink = s end },
    { "get(o)", function(n) local o, s = inst, 0; for i = 1, n do s = get(o) end; sink = s end },
    { "o.v (getter inlined)", function(n) local o, s = inst, 0; for i = 1, n do s = o.v end; sink = s end },
})
bench("guarded inlining: o:get() / lookup, compare with the known function, body", {
    { "o:get()", function(n) local o, s = inst, 0; for i = 1, n do s = o:get() end; sink = s end },
    { "if o.get == G then o.v else o:get()", function(n) local o, s, G = inst, 0, get
        for i = 1, n do local r; do local m = o.get; if m == G then local self = o; r = self.v else r = o:get() end end; s = r end; sink = s end },
})
bench("missing field through __index: o.absent (1 level) / rawget-able present field", {
    { "o.absent (nil via __index)", function(n) local o, s = inst, 0; for i = 1, n do s = o.absent end; sink = s end },
    { "o.v (own field)", function(n) local o, s = inst, 0; for i = 1, n do s = o.v end; sink = s end },
})
bench("a and b or c / if-else", {
    { "x = c and a or b", function(n) local s = 0; for i = 1, n do s = (i > 5) and i or 5 end; sink = s end },
    { "if c then x = a else x = b end", function(n) local s = 0; for i = 1, n do if i > 5 then s = i else s = 5 end end; sink = s end },
})
local mt = { __add = function(a, b) return a.v + b end }
local mo = setmetatable({ v = 1 }, mt)
bench("metamethod __add / plain field + number", {
    { "o + 1 (__add)", function(n) local o, s = mo, 0; for i = 1, n do s = o + i end; sink = s end },
    { "o.v + 1", function(n) local o, s = mo, 0; for i = 1, n do s = o.v + i end; sink = s end },
})
bench("table constructor: {} then 3 fields / {a=,b=,c=}", {
    { "t = {}; t.a=; t.b=; t.c=", function(n) for i = 1, n do local t = {}; t.a = i; t.b = i; t.c = i end end },
    { "{ a =, b =, c = }", function(n) for i = 1, n do local t = { a = i, b = i, c = i } end end },
})
bench("vector constructor: {n=0} then v[0..2] / { [0]=, , , n= }", {
    { "v = {n=0}; v[0]=..", function(n) for i = 1, n do local v = { n = 3 }; v[0] = i; v[1] = i; v[2] = i end end },
    { "{ [0] = a, b, c, n = 3 }", function(n) for i = 1, n do local v = { [0] = i, i, i, n = 3 } end end },
})
bench("math.abs(x) via upvalue / x < 0 and -x or x (NaN, -0 differ)", {
    { "abs(x)", function(n) local s = 0; for i = 1, n do s = abs(i - 500000) end; sink = s end },
    { "inline compare", function(n) local s = 0; for i = 1, n do local x = i - 500000; s = x < 0 and -x or x end; sink = s end },
})
bench("math.floor(x) via upvalue / x - x % 1 (exact for finite x)", {
    { "floor(x)", function(n) local s = 0; for i = 1, n do s = floor(i * 0.3) end; sink = s end },
    { "x - x % 1", function(n) local s = 0; for i = 1, n do local x = i * 0.3; s = x - x % 1 end; sink = s end },
})
bench("type(v) == 'number' / v == v + 0 style check skipped", {
    { "type(v) == 'number'", function(n) local s = 0; for i = 1, n do if type(i) == "number" then s = s + 1 end end; sink = s end },
    { "no check", function(n) local s = 0; for i = 1, n do s = s + 1 end; sink = s end },
})

---------------------------------------------------------------------------
print(("%s, %d iterations per form, best of %d; empty loop %.1f ns per iteration (subtracted)"):format(
    rawget(_G, "jit") and jit.version or _VERSION, N, REPS, emptyTime / N * 1e9))
for _, r in ipairs(results) do
    print(r.name)
    local base = (r.best[1] - emptyTime) / N * 1e9
    for i, form in ipairs(r.forms) do
        local ns = (r.best[i] - emptyTime) / N * 1e9
        print(("  %-34s %8.1f ns  %s"):format(form[1], ns, i == 1 and "" or ("(%.2fx of the first, saves %.1f ns)"):format(ns / base, base - ns)))
    end
end
