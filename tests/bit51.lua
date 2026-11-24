-- A `bit` library for plain Lua 5.1 that behaves as the game's does (measured in game on
-- 2026-11-24): results are unsigned 32-bit numbers, except arshift, which is signed;
-- arguments wrap modulo 2^32; shift counts wrap modulo 32.
local floor = math.floor
local P32 = 4294967296

local function norm(x) return floor(x) % P32 end

-- xor of two bytes, by table
local xor8 = {}
for a = 0, 255 do
    local row = {}
    for b = 0, 255 do
        local r, p, x, y = 0, 1, a, b
        for _ = 1, 8 do
            local xa, yb = x % 2, y % 2
            if xa ~= yb then r = r + p end
            x, y, p = (x - xa) / 2, (y - yb) / 2, p * 2
        end
        row[b] = r
    end
    xor8[a] = row
end

local function xor2(a, b)
    a, b = norm(a), norm(b)
    local a0, b0 = a % 256, b % 256
    a, b = (a - a0) / 256, (b - b0) / 256
    local a1, b1 = a % 256, b % 256
    a, b = (a - a1) / 256, (b - b1) / 256
    local a2, b2 = a % 256, b % 256
    a, b = (a - a2) / 256, (b - b2) / 256
    return xor8[a0][b0] + xor8[a1][b1] * 256 + xor8[a2][b2] * 65536 + xor8[a][b] * 16777216
end

local function and2(a, b)
    a, b = norm(a), norm(b)
    return (a + b - xor2(a, b)) / 2
end

local function or2(a, b)
    a, b = norm(a), norm(b)
    return (a + b + xor2(a, b)) / 2
end

local function fold(f)
    return function(a, b, ...)
        local r = f(a, b or 0)
        if b == nil then r = norm(a) end
        for i = 1, select("#", ...) do r = f(r, (select(i, ...))) end
        return r
    end
end

bit = {
    band = fold(and2),
    bor = fold(or2),
    bxor = fold(xor2),
    bnot = function(a) return 4294967295 - norm(a) end,
    lshift = function(a, n) return (norm(a) * 2 ^ (n % 32)) % P32 end,
    rshift = function(a, n) return floor(norm(a) / 2 ^ (n % 32)) end,
    arshift = function(a, n)
        n = n % 32
        a = norm(a)
        local r = floor(a / 2 ^ n)
        if a >= 2147483648 then r = r + (P32 - 2 ^ (32 - n)) end
        if r >= 2147483648 then r = r - P32 end
        return r
    end,
}
