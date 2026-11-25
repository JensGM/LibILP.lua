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

function H.vec(...)
    local count = select("#", ...)
    local v = { n = count }
    for index = 1, count do v[index - 1] = (select(index, ...)) end
    return v
end

function H.vecNew(n, fill)
    if fill == nil then fill = 0 end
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

function H.vecCopy(v)
    local copy = { n = v.n }
    for index = 0, v.n - 1 do copy[index] = v[index] end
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
