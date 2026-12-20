-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from a HiGHS file: the stand-in for std::vector that the whole port uses.
--
-- A vector is a Lua table whose entries are at 0 .. n - 1, as in the C++, and
-- whose length is in the field `n`. Never use `#` or `ipairs` on one. Entries
-- past n - 1 may be left over from an earlier, longer life: they are not part
-- of the vector, exactly like memory past size() in a std::vector.
--
--   C++                              Lua
--   std::vector<double> v;           local v = H.vec()
--   std::vector<double> v = {1, 2};  local v = H.vec(1, 2)
--   std::vector<double> v(n, 0.0);   local v = H.vecNew(n, 0.0)
--   v.size()                         v.n
--   v.resize(n) / v.resize(n, x)     H.vecResize(v, n) / H.vecResize(v, n, x)   (new entries are x, or 0)
--   v.assign(n, x)                   H.vecAssign(v, n, x)
--   v.push_back(x)                   H.vecPush(v, x)
--   v.pop_back()                     H.vecPop(v)
--   v.back()                         v[v.n - 1]
--   v.clear()                        H.vecClear(v)
--   v.empty()                        v.n == 0
--   w = v (a copy)                   local w = H.vecCopy(v)
--   v == w                           H.vecEqual(v, w)
--
-- A vector of booleans or of strings works the same way; pass the fill value.
local H = LibILP.highs

local select, unpack = select, unpack

-- For speed in Lua, H.vec, H.vecNew and H.vecCopy make the table with one
-- constructor whose last item is a call of select or unpack: Lua then sizes
-- the array part (entries 1 ..) once, for exactly that many entries, where
-- filling a new table one entry at a time reallocates it at every power of
-- two. Entry 0 and n are given in the constructor too. The vector has the
-- same entries as one filled by a loop; only the table's internal layout
-- (array part against hash part) differs, which nothing in the port sees
-- (no code depends on the order of pairs over a vector).
--
-- unpack returns at most UNPACK_MAX values here: Lua 5.1 refuses more than
-- LUAI_MAXCSTACK (8000) results from a C function ("too many results to
-- unpack"); a longer vector gets its first UNPACK_MAX + 1 entries that way
-- and the rest from a loop.
local UNPACK_MAX = 4000

-- vecNew's common fill values (0 is +0), each with a table t[1 .. top] of
-- that value to unpack from, grown as needed up to UNPACK_MAX. Any other
-- fill is filled by the loop. A NaN and -0 never reach the lookup: a table
-- key -0 is the key 0, and the game's Lua compares a NaN equal to every
-- number.
local fillTables, fillTop = {}, {}
local commonFills = { 0, -1, 1, false, true, math.huge, -math.huge }
for k = 1, 7 do
    fillTables[commonFills[k]] = {}
    fillTop[commonFills[k]] = 0
end

function H.vec(...)
    local count = select("#", ...)
    if count == 0 then return { n = 0 } end
    return { [0] = (...), n = count, select(2, ...) }
end

function H.vecNew(n, fill)
    if fill == nil then fill = 0 end
    -- (the NaN test is H.isnan's, made before any other comparison)
    if n > 2 and not (fill ~= fill or (fill == 0 and fill == 1)) and not (fill == 0 and 1 / fill < 0) then
        local t = fillTables[fill]
        if t ~= nil then
            local m = n - 1
            if m > UNPACK_MAX then m = UNPACK_MAX end
            local top = fillTop[fill]
            if top < m then
                for index = top + 1, m do t[index] = fill end
                fillTop[fill] = m
            end
            local v = { [0] = fill, n = n, unpack(t, 1, m) }
            for index = m + 1, n - 1 do v[index] = fill end
            return v
        end
    end
    local v = { n = n }
    for index = 0, n - 1 do v[index] = fill end
    return v
end

-- From a plain Lua list (entries at 1 .. #list), for writing test data.
function H.vecFrom(list)
    local count = #list
    local v = { n = count }
    for index = 1, count do v[index - 1] = list[index] end
    return v
end

function H.vecResize(v, n, fill)
    if fill == nil then fill = 0 end
    for index = v.n, n - 1 do v[index] = fill end
    v.n = n
    return v
end

function H.vecAssign(v, n, fill)
    if fill == nil then fill = 0 end
    for index = 0, n - 1 do v[index] = fill end
    v.n = n
    return v
end

function H.vecPush(v, value)
    v[v.n] = value
    v.n = v.n + 1
end

function H.vecPop(v)
    v.n = v.n - 1
    local value = v[v.n]
    v[v.n] = nil
    return value
end

function H.vecClear(v)
    v.n = 0
    return v
end

-- (unpack reads the entries raw, where v[index] would consult a metatable
-- for an entry that is nil: no vector has a metatable that gives entries)
function H.vecCopy(v)
    local n = v.n
    if n > 2 then
        local m = n - 1
        if m > UNPACK_MAX then m = UNPACK_MAX end
        local copy = { [0] = v[0], n = n, unpack(v, 1, m) }
        for index = m + 1, n - 1 do copy[index] = v[index] end
        return copy
    end
    local copy = { n = n }
    for index = 0, n - 1 do copy[index] = v[index] end
    return copy
end

function H.vecEqual(a, b)
    if a.n ~= b.n then return false end
    for index = 0, a.n - 1 do
        if a[index] ~= b[index] then return false end
    end
    return true
end

-- std::max(a, b) is (a < b) ? b : a and std::min(a, b) is (b < a) ? b : a: with
-- a NaN in either place, or for equal arguments (+0 and -0 too), they return
-- the FIRST argument. LuaJIT's math.max/math.min return the second in those
-- cases (math.max(2, nan) is nan, math.max(0, -0) is -0), so they do not
-- translate std::max/std::min on doubles; use these, with the C++'s argument
-- order. (Plain Lua 5.1's two-argument math.max/min happen to agree.)
--
-- H.isnan(x): the port's one test for a NaN (std::isnan). Every NaN test in
-- src/ goes through it, and no other code may let a NaN reach a comparison.
-- The game's Lua does not compare a NaN as IEEE 754 says. Measured in the
-- client on 2026-11-24, with n = 0/0: every comparison the VM makes with a
-- NaN operand is TRUE: n == n, n >= n, n > 0.01, n < 0.01, 0.01 > n and
-- n == 0 are all true, n ~= n is false (a NaN equals every number and is
-- both less and greater than every number); math.max/math.min (C) keep
-- their first argument when a NaN is involved; tostring(n) is "-nan(ind)".
-- So `x ~= x` never finds a NaN there. The test below works in both worlds:
-- under IEEE comparisons (LuaJIT, standard Lua) `x ~= x` is true exactly for
-- a NaN and `x == 0 and x == 1` never; in the game `x ~= x` is never true and
-- `x == 0 and x == 1` is true exactly for a NaN (no number equals both).
local function isnan(x) return x ~= x or (x == 0 and x == 1) end
H.isnan = isnan

-- std::isfinite: not a NaN and not an infinity (the two infinity tests are
-- only made on a number that is not a NaN, so they are dependable).
function H.isfinite(x) return not isnan(x) and x ~= math.huge and x ~= -math.huge end
-- std::isinf, likewise (in the game a NaN would equal math.huge).
function H.isinf(x) return not isnan(x) and (x == math.huge or x == -math.huge) end

-- With a NaN either way C++'s comparison is false and the first argument is
-- returned; that case is taken before the comparison, which the game would
-- answer true.
function H.stdmax(a, b)
    if isnan(a) or isnan(b) then return a end
    if a < b then return b end
    return a
end
function H.stdmin(a, b)
    if isnan(a) or isnan(b) then return a end
    if b < a then return b end
    return a
end

-- std::fmax/std::fmin (C99 fmax/fmin, as glibc writes them): a NaN argument
-- is ignored (the other one is returned); otherwise a >= b (a <= b) gives a.
function H.fmax(a, b)
    if isnan(a) then return b end
    if isnan(b) then return a end
    if a >= b then return a end
    return b
end

function H.fmin(a, b)
    if isnan(a) then return b end
    if isnan(b) then return a end
    if a <= b then return a end
    return b
end
