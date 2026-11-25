-- Differential test of passes2's cmath formulas (tools/passes2.lua, CMATH_TEXT)
-- against the C functions math.abs, math.floor and math.ceil: the formula text
-- itself is compiled and run on edge values and random doubles, and each
-- result must be the C function's, bit for bit as far as Lua can see (the
-- value to 17 digits, the sign of a zero, NaN for NaN). Run it under every
-- interpreter whose comparisons matter: lua-5.1 (IEEE) and the game-like
-- build of tests/lua51/README.md (every comparison with a NaN true):
--
--   lua-5.1 tools/cmathdiff.lua [millions of random values, default 3]
--   lua51game tools/cmathdiff.lua
local P2 = dofile("tools/passes2.lua")
local N = (tonumber(arg and arg[1]) or 3) * 1e6

local function isnan(x) return x ~= x or (x == 0 and x == 1) end
local function same(a, b)
    if type(a) ~= "number" or type(b) ~= "number" then return false end
    -- (a NaN's sign shows in its text: "nan" or "-nan")
    if isnan(a) or isnan(b) then return isnan(a) and isnan(b) and tostring(a) == tostring(b) end
    if a ~= b then return false end
    if a == 0 then return (1 / a > 0) == (1 / b > 0) end
    return ("%.17g"):format(a) == ("%.17g"):format(b)
end

local formulas = {}
for name, text in pairs(P2.CMATH_TEXT) do
    local src = "return function(XX, FF) local RR " .. text .. " return RR end"
    formulas[name] = assert(loadstring(src, "=cmath." .. name))()
end

local values = {}
local function add(x) values[#values + 1] = x end
local inf, nan = math.huge, 0 / 0
for _, x in ipairs({ 0, -0, 1, -1, 0.5, -0.5, 1.5, -1.5, 2.5, -2.5, inf, -inf, nan, -nan, 2 ^ 52, -2 ^ 52, 2 ^ 52 + 0.5,
    -(2 ^ 52 + 0.5), 2 ^ 53, -2 ^ 53, 2 ^ 53 + 1, 2 ^ 1023, -2 ^ 1023, 4.9e-324, -4.9e-324, 2.2250738585072014e-308,
    -2.2250738585072014e-308, 1e-300, -1e-300, 1e300, -1e300, 0.1, -0.1, 0.9, -0.9, 0.99999999999999989, -0.99999999999999989,
    1.0000000000000002, -1.0000000000000002 }) do add(x) end
-- around integers and powers of two: k, k +- ulp, k +- 0.5, k +- 2^-54 ...
for e = 0, 60 do
    local k = 2 ^ e
    for _, d in ipairs({ 0, 2 ^ -54, 2 ^ -53, 2 ^ -52, 2 ^ -30, 0.25, 0.5, 0.75, 1 }) do
        for _, s in ipairs({ 1, -1 }) do
            add(s * (k + d)); add(s * (k - d)); add(s * (k + d * k)); add(s * (k - d * k))
        end
    end
end
for k = -3000, 3000 do
    add(k); add(k + 0.5); add(k - 1e-12); add(k + 1e-12); add(k * 0.1); add(k / 3)
end
local fixed = #values

math.randomseed(20261125)
local floor, ldexp = math.floor, math.ldexp
local function randomDouble()
    -- a random sign, exponent and 52-bit fraction: normal and subnormal doubles
    local m = (2 ^ 52 + floor(math.random() * 2 ^ 26) * 2 ^ 26 + floor(math.random() * 2 ^ 26)) / 2 ^ 53
    local r = math.random()
    local e
    if r < 0.6 then e = floor(math.random() * 128) - 64 -- where the solver's numbers live
    elseif r < 0.95 then e = floor(math.random() * 2098) - 1074
    else e = floor(math.random() * 60) - 1075 end
    local x = ldexp(m, e)
    if math.random() < 0.5 then x = -x end
    return x
end

local C = { abs = math.abs, floor = math.floor, ceil = math.ceil }
local bad, checked = 0, 0
local function check(x)
    for name, f in pairs(formulas) do
        local want = C[name](x)
        local got = f(x, C[name])
        checked = checked + 1
        if not same(want, got) then
            bad = bad + 1
            if bad <= 20 then print(("DIFF %s(%.17g): C %.17g, formula %.17g"):format(name, x, want, got)) end
        end
    end
end
for i = 1, fixed do check(values[i]) end
for _ = 1, N do check(randomDouble()) end
-- numeric strings are converted as luaL_checknumber converts them
for _, s in ipairs({ "1.5", "-2.5", "0", "-0", "1e300", " 3 " }) do
    for name, f in pairs(formulas) do
        local want = C[name](s)
        local got = f(s, C[name])
        checked = checked + 1
        if not same(want, got) then bad = bad + 1; print(("DIFF %s(%q): C %s, formula %s"):format(name, s, tostring(want), tostring(got))) end
    end
end
-- anything else raises an error, as the C function does
for _, v in ipairs({ "abc", {}, true, setmetatable({}, { __sub = function() return {} end, __unm = function() return {} end }) }) do
    for name, f in pairs(formulas) do
        local okC = pcall(C[name], v)
        local okF = pcall(f, v, C[name])
        checked = checked + 1
        if okC or okF then bad = bad + 1; print(("DIFF %s(%s): C ok=%s, formula ok=%s"):format(name, tostring(v), tostring(okC), tostring(okF))) end
    end
end
local nanCmp = (nan < 1) and "the game's (NaN comparisons true)" or "IEEE"
print(("cmathdiff: %d checks (%d edge values, %d random doubles, each in abs, floor, ceil), comparisons %s: %d differ")
    :format(checked, fixed, N, nanCmp, bad))
if bad > 0 then os.exit(1) end
