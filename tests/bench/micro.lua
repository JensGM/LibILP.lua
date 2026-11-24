-- Micro-benchmarks for the rewrites a build step (tools/build.lua) or a
-- Lua-specific rewrite could make: each operation in two (or three) forms,
-- run back to back, a million times each, best of REPS. From the addon folder:
--
--   lua-5.1 tests/bench/micro.lua [reps] [filter]
--
-- Prints nanoseconds per iteration for each form (the empty loop's cost
-- subtracted) and the ratio. The forms are run in alternation (A B A B ...)
-- so that a change of load or clock speed affects both alike; the ratio is
-- the figure to read, the absolute values depend on the machine.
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
            local t = time(form[2])
            if not best[i] or t < best[i] then best[i] = t end
        end
    end
    results[#results + 1] = { name = name, forms = forms, best = best }
end

-- the loop itself
local empty = function(n) for i = 1, n do end end
local emptyTime = math.huge
for _ = 1, REPS * 2 do emptyTime = math.min(emptyTime, time(empty)) end

---------------------------------------------------------------------------
-- A stand-in for H with the shapes of the port
---------------------------------------------------------------------------
local H = {}
local function isnan(x) return x ~= x or (x == 0 and x == 1) end
H.isnan = isnan
function H.stdmax(a, b)
    if isnan(a) or isnan(b) then return a end
    if a < b then return b end
    return a
end
local stdmax = H.stdmax
H.kHighsInf = math.huge
H.kHighsTiny = 1e-14
H.HighsStatus = { kOk = 0, kWarning = 1, kError = -1 }
for i = 1, 300 do H["filler" .. i] = i end -- H has hundreds of fields
function H.vecPush(v, value)
    v[v.n] = value
    v.n = v.n + 1
end
local vecPush = H.vecPush
local Class = {}
Class.__index = Class
function Class:get(i) return self.values[i] end
local obj = setmetatable({ values = {}, count = 0, tol = 1e-9 }, Class)
for i = 0, 99 do obj.values[i] = i end
local CD = {}
CD.__index = CD
local function cdnew(hi, lo) return setmetatable({ hi = hi, lo = lo }, CD) end
local function two_sum(a, b)
    local x = a + b
    local z = x - a
    local y = (a - (x - z)) + (b - z)
    return x, y
end
function CD:add(v)
    local c
    self.hi, c = two_sum(v, self.hi)
    self.lo = self.lo + c
    return self
end
CD.__add = function(a, v)
    local hi, lo = two_sum(a.hi, v)
    return cdnew(hi, lo + a.lo)
end

---------------------------------------------------------------------------
-- The pairs
---------------------------------------------------------------------------
bench("constant: H.kHighsTiny / file-level local / literal", {
    { "H.kHighsTiny", function(n) local s = 0; for i = 1, n do s = s + H.kHighsTiny end end },
    { "local (upvalue)", function(n) local k = H.kHighsTiny; local f = function(n2) local s = 0; for i = 1, n2 do s = s + k end end; f(n) end },
    { "literal 1e-14", function(n) local s = 0; for i = 1, n do s = s + 1e-14 end end },
})
local kTinyUp = H.kHighsTiny
bench("constant read as upvalue vs H field (both from an inner function)", {
    { "H.kHighsTiny", function(n) local s = 0; for i = 1, n do s = s + H.kHighsTiny end end },
    { "upvalue", function(n) local s = 0; for i = 1, n do s = s + kTinyUp end end },
})
bench("enum: H.HighsStatus.kOk / literal 0", {
    { "H.HighsStatus.kOk", function(n) local c = 0; for i = 1, n do if c == H.HighsStatus.kOk then c = 0 end end end },
    { "literal", function(n) local c = 0; for i = 1, n do if c == 0 then c = 0 end end end },
})
bench("library function: math.floor / local floor", {
    { "math.floor", function(n) local s = 0; for i = 1, n do s = math.floor(i * 0.5) end end },
    { "upvalue floor", (function() local floor = math.floor; return function(n) local s = 0; for i = 1, n do s = floor(i * 0.5) end end end)() },
})
bench("H function call: H.stdmax(a, b) / upvalue stdmax(a, b) / inlined NaN-safe expression", {
    { "H.stdmax", function(n) local a, b = 1.5, 2.5; local s; for i = 1, n do s = H.stdmax(a, b) end end },
    { "upvalue stdmax", function(n) local a, b = 1.5, 2.5; local s; for i = 1, n do s = stdmax(a, b) end end },
    { "inline expression", function(n) local a, b = 1.5, 2.5; local s
        for i = 1, n do s = (a ~= a or (a == 0 and a == 1) or b ~= b or (b == 0 and b == 1) or not (a < b)) and a or b end end },
})
bench("H.isnan(x) / upvalue isnan(x) / inlined", {
    { "H.isnan", function(n) local x = 1.5; local c = 0; for i = 1, n do if H.isnan(x) then c = c + 1 end end end },
    { "upvalue isnan", function(n) local x = 1.5; local c = 0; for i = 1, n do if isnan(x) then c = c + 1 end end end },
    { "inline", function(n) local x = 1.5; local c = 0; for i = 1, n do if x ~= x or (x == 0 and x == 1) then c = c + 1 end end end },
})
bench("H.vecPush(v, x) / upvalue vecPush / inlined", {
    { "H.vecPush", function(n) local v = { n = 0 }; for i = 1, n do H.vecPush(v, i) end end },
    { "upvalue vecPush", function(n) local v = { n = 0 }; for i = 1, n do vecPush(v, i) end end },
    { "inline", function(n) local v = { n = 0 }; for i = 1, n do v[v.n] = i; v.n = v.n + 1 end end },
})
bench("self.field read in a loop / hoisted to a local", {
    { "self.tol", function(n) local self = obj; local s = 0; for i = 1, n do s = s + self.tol end end },
    { "local tol", function(n) local self = obj; local s = 0; local tol = self.tol; for i = 1, n do s = s + tol end end },
})
bench("self.values[i] (two lookups) / hoisted values[i]", {
    { "self.values[i]", function(n) local self = obj; local s = 0; for i = 1, n do s = s + self.values[i % 100] end end },
    { "values[i]", function(n) local self = obj; local s = 0; local values = self.values; for i = 1, n do s = s + values[i % 100] end end },
})
bench("method call obj:get(i) / direct Class.get(obj, i) through an upvalue", {
    { "obj:get(i)", function(n) local s = 0; for i = 1, n do s = obj:get(5) end end },
    { "get(obj, i)", (function() local get = Class.get; return function(n) local s = 0; for i = 1, n do s = get(obj, 5) end end end)() },
})
bench("tick counter: i % 64 == 0 / a countdown", {
    { "i % 64 == 0", function(n) local c = 0; for i = 1, n do if i % 64 == 0 then c = c + 1 end end end },
    { "countdown", function(n) local c, k = 0, 64; for i = 1, n do k = k - 1; if k == 0 then k = 64; c = c + 1 end end end },
})
local tick = function() return false end
H.tick = tick
bench("H.tick() call / no call (the cost of a yield point)", {
    { "H.tick()", function(n) for i = 1, n do H.tick() end end },
    { "nothing", function(n) for i = 1, n do end end },
})
bench("HighsCDouble: a + x (new table) / x:add (in place) / two plain numbers", {
    { "cd + x (allocates)", function(n) local s = cdnew(0, 0); for i = 1, n do s = s + 1e-3 end end },
    { "cd:add(x)", function(n) local s = cdnew(0, 0); for i = 1, n do s:add(1e-3) end end },
    { "hi, lo locals", function(n) local hi, lo = 0, 0; for i = 1, n do local c; hi, c = two_sum(1e-3, hi); lo = lo + c end end },
    { "hi, lo inlined two_sum", function(n) local hi, lo = 0, 0
        for i = 1, n do local x = 1e-3 + hi; local z = x - 1e-3; lo = lo + ((1e-3 - (x - z)) + (hi - z)); hi = x end end },
})
bench("temporary table per iteration / reused", {
    { "{ a, b } per iteration", function(n) local t; for i = 1, n do t = { first = i, second = i } end end },
    { "reused", function(n) local t = {}; for i = 1, n do t.first = i; t.second = i end end },
})
bench("closure per iteration / hoisted", {
    { "function() ... end per iteration", function(n) local s = 0; for i = 1, n do local f = function(x) return x + i end; s = f(s) end end },
    { "hoisted, argument passed", function(n) local s = 0; local f = function(x, j) return x + j end; for i = 1, n do s = f(s, i) end end },
})
bench("sparse vector as table of tables v[k].index / two arrays index[k]", {
    { "v[k].index", (function() local v = {}; for k = 0, 99 do v[k] = { index = k, value = k } end
        return function(n) local s = 0; for i = 1, n do local e = v[i % 100]; s = s + e.index * e.value end end end)() },
    { "index[k], value[k]", (function() local idx, val = {}, {}; for k = 0, 99 do idx[k] = k; val[k] = k end
        return function(n) local s = 0; for i = 1, n do local k = i % 100; s = s + idx[k] * val[k] end end end)() },
})
bench("table key: string of two numbers / one number", {
    { "hi .. ':' .. lo", function(n) local t = {}; for i = 1, n do t[(i % 1000) .. ":" .. 7] = i end end },
    { "hi * 2^20 + lo", function(n) local t = {}; for i = 1, n do t[(i % 1000) * 1048576 + 7] = i end end },
})
bench("varargs constructor H.vec(a, b) / table constructor", {
    { "select loop", (function()
        local function vec(...) local c = select("#", ...); local v = { n = c }
            for index = 1, c do v[index - 1] = (select(index, ...)) end; return v end
        return function(n) for i = 1, n do local v = vec(i, i) end end end)() },
    { "{ [0] = a, b, n = 2 }", function(n) for i = 1, n do local v = { [0] = i, i, n = 2 } end end },
})
local bxor = rawget(_G, "bit") and bit.bxor
if bxor then
    bench("bit.bxor (tests/bit51.lua: Lua) / plain addition (a floor for a C bit)", {
        { "bit.bxor", function(n) local s = 0; for i = 1, n do s = bxor(i, 12345) end end },
        { "i + 12345", function(n) local s = 0; for i = 1, n do s = i + 12345 end end },
    })
end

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
