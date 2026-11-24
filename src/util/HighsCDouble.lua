-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsCDouble.h, HiGHS 1.16.0. MIT licence.
--
-- A compensated double number achieving roughly quad precision on the
-- supported operations: a table { hi = , lo = }.
--
--   C++                         Lua
--   HighsCDouble x = v;         local x = HighsCDouble.new(v)        (v a number; a copy if v is a HighsCDouble)
--   double(x)                   x:double()   or HighsCDouble.double(x), which also takes a plain number
--   x += v, -=, *=, /=          x:add(v), x:sub(v), x:mul(v), x:div(v)   in place, v a number or a HighsCDouble
--   x + v, x - v, x * v, x / v  the same operators (a new HighsCDouble), either side may be a number
--   -x                          -x
--   x < v, >, <=, >=, ==, !=    x:lt(v), x:gt(v), x:le(v), x:ge(v), x:eq(v), x:ne(v)
--   abs(x), sqrt(x), floor(x),  HighsCDouble.abs(x), .sqrt(x), .floor(x), .ceil(x), .round(x), .ldexp(x, exp),
--   ceil(x), round(x), ...      .min(a, b), .max(a, b); x:renormalize()
--
-- Lua 5.1 only calls a comparison metamethod when both sides are tables, and
-- `x == 0` between a table and a number is simply false: so `<`, `<=` and `==`
-- may be written between two HighsCDouble, but a comparison with a number
-- must use the methods (or x:double()).
--
-- For speed in Lua, the operations after `set` write two_sum, split and
-- two_product out in place (a call costs more than their flops) and make
-- their results with the table constructor directly: every floating-point
-- operation, its operands and their order are those of the helpers, step by
-- step (the comments name the calls written out).
local H = LibILP.highs

local HighsCDouble = {}
HighsCDouble.__index = HighsCDouble
H.HighsCDouble = HighsCDouble

local setmetatable, type = setmetatable, type
local math_floor, math_ceil, math_sqrt, math_ldexp = math.floor, math.ceil, math.sqrt, math.ldexp

-- The following functions are implemented as described in:
-- Rump, Siegfried M. "High precision evaluation of nonlinear functions."
-- Proceedings of. 2005.

-- performs an exact transformation such that x + y = a + b
-- and x = double(a + b). The operation uses 6 flops (addition/subtraction).
-- (x and y are returned)
local function two_sum(a, b)
    local x = a + b
    local z = x - a
    local y = (a - (x - z)) + (b - z)
    return x, y
end

-- splits a 53 bit double precision number into two 26 bit parts
-- such that x + y = a holds exactly
local factor = 134217729 -- double((1 << 27) + 1)
local function split(a)
    local c = factor * a
    local x = c - (c - a)
    local y = a - x
    return x, y
end

-- performs an exact transformation such that x + y = a * b
-- and x = double(a * b). The operation uses 10 flops for
-- addition/subtraction and 7 flops for multiplication.
local function two_product(a, b)
    local x = a * b
    local a1, a2 = split(a)
    local b1, b2 = split(b)
    local y = a2 * b2 - (((x - a1 * b1) - a2 * b1) - a1 * b2)
    return x, y
end

HighsCDouble.two_sum = two_sum
HighsCDouble.split = split
HighsCDouble.two_product = two_product

-- HighsCDouble(double val), HighsCDouble(double hi_, double lo_), and the copy constructor
function HighsCDouble.new(hi, lo)
    if type(hi) == "table" then return setmetatable({ hi = hi.hi, lo = hi.lo }, HighsCDouble) end
    return setmetatable({ hi = hi or 0.0, lo = lo or 0.0 }, HighsCDouble)
end

-- explicit operator double(); as a plain function it also accepts a number
function HighsCDouble.double(self)
    if type(self) == "number" then return self end
    return self.hi + self.lo
end

-- (the comparisons below write this out; the function stays because
-- tools/build.lua's cdscalar checks its text)
local function double(v)
    if type(v) == "number" then return v end
    return v.hi + v.lo
end
HighsCDouble.doubleOf = double

-- operator=: takes the value of v, a number or a HighsCDouble
function HighsCDouble:set(v)
    if type(v) == "number" then
        self.hi, self.lo = v, 0.0
    else
        self.hi, self.lo = v.hi, v.lo
    end
    return self
end

-- operator+=
function HighsCDouble:add(v)
    if type(v) == "number" then
        -- self.hi, c = two_sum(v, self.hi); self.lo = self.lo + c
        local b = self.hi
        local x = v + b
        local z = x - v
        self.hi = x
        self.lo = self.lo + ((v - (x - z)) + (b - z))
    else
        -- self.hi, c = two_sum(v.hi, self.hi); self.lo = self.lo + c; self.lo = self.lo + v.lo
        local a, b = v.hi, self.hi
        local x = a + b
        local z = x - a
        self.hi = x
        self.lo = self.lo + ((a - (x - z)) + (b - z))
        self.lo = self.lo + v.lo
    end
    return self
end

-- operator-=
function HighsCDouble:sub(v)
    if type(v) == "number" then
        -- self.hi, c = two_sum(-v, self.hi); self.lo = self.lo + c
        local a, b = -v, self.hi
        local x = a + b
        local z = x - a
        self.hi = x
        self.lo = self.lo + ((a - (x - z)) + (b - z))
    else
        -- self.hi, c = two_sum(-v.hi, self.hi); self.lo = self.lo + c; self.lo = self.lo - v.lo
        local a, b = -v.hi, self.hi
        local x = a + b
        local z = x - a
        self.hi = x
        self.lo = self.lo + ((a - (x - z)) + (b - z))
        self.lo = self.lo - v.lo
    end
    return self
end

-- operator*=
function HighsCDouble:mul(v)
    if type(v) == "number" then
        local c = self.lo * v
        -- hi, lo = two_product(self.hi, v)
        local a = self.hi
        local hi = a * v
        local s = factor * a
        local a1 = s - (s - a)
        local a2 = a - a1
        s = factor * v
        local b1 = s - (s - v)
        local b2 = v - b1
        local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
        -- self:add(c): two_sum(c, hi)
        local x = c + hi
        local z = x - c
        self.hi = x
        self.lo = lo + ((c - (x - z)) + (hi - z))
    else
        local c1 = self.hi * v.lo
        local c2 = self.lo * v.hi
        -- hi, lo = two_product(self.hi, v.hi)
        local a, b = self.hi, v.hi
        local hi = a * b
        local s = factor * a
        local a1 = s - (s - a)
        local a2 = a - a1
        s = factor * b
        local b1 = s - (s - b)
        local b2 = b - b1
        local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
        -- self:add(c1)
        local x = c1 + hi
        local z = x - c1
        lo = lo + ((c1 - (x - z)) + (hi - z))
        hi = x
        -- self:add(c2)
        x = c2 + hi
        z = x - c2
        self.hi = x
        self.lo = lo + ((c2 - (x - z)) + (hi - z))
    end
    return self
end

-- operator+ (a new value)
local function plus(a, v)
    if type(v) == "number" then
        -- hi, lo = two_sum(a.hi, v); new(hi, lo + a.lo)
        local ahi = a.hi
        local x = ahi + v
        local z = x - ahi
        return setmetatable({ hi = x, lo = ((ahi - (x - z)) + (v - z)) + a.lo }, HighsCDouble)
    end
    -- hi, lo = two_sum(a.hi, v.hi); new(hi, lo + a.lo + v.lo)
    local ahi, b = a.hi, v.hi
    local x = ahi + b
    local z = x - ahi
    return setmetatable({ hi = x, lo = ((ahi - (x - z)) + (b - z)) + a.lo + v.lo }, HighsCDouble)
end

-- operator- (a new value)
local function minus(a, v)
    if type(v) == "number" then
        -- hi, lo = two_sum(a.hi, -v); new(hi, lo + a.lo)
        local ahi, b = a.hi, -v
        local x = ahi + b
        local z = x - ahi
        return setmetatable({ hi = x, lo = ((ahi - (x - z)) + (b - z)) + a.lo }, HighsCDouble)
    end
    -- hi, lo = two_sum(a.hi, -v.hi); new(hi, lo + a.lo - v.lo)
    local ahi, b = a.hi, -v.hi
    local x = ahi + b
    local z = x - ahi
    return setmetatable({ hi = x, lo = ((ahi - (x - z)) + (b - z)) + a.lo - v.lo }, HighsCDouble)
end

-- operator* (a new value)
local function times(a, v)
    if type(v) == "number" then
        -- hi, lo = two_product(a.hi, v)
        local ahi = a.hi
        local hi = ahi * v
        local s = factor * ahi
        local a1 = s - (s - ahi)
        local a2 = ahi - a1
        s = factor * v
        local b1 = s - (s - v)
        local b2 = v - b1
        local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
        -- res = new(hi, lo); res:add(a.lo * v)
        local c = a.lo * v
        local x = c + hi
        local z = x - c
        return setmetatable({ hi = x, lo = lo + ((c - (x - z)) + (hi - z)) }, HighsCDouble)
    end
    -- hi, lo = two_product(a.hi, v.hi)
    local ahi, b = a.hi, v.hi
    local hi = ahi * b
    local s = factor * ahi
    local a1 = s - (s - ahi)
    local a2 = ahi - a1
    s = factor * b
    local b1 = s - (s - b)
    local b2 = b - b1
    local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
    -- res = new(hi, lo); res:add(a.lo * v.hi)
    local c = a.lo * b
    local x = c + hi
    local z = x - c
    lo = lo + ((c - (x - z)) + (hi - z))
    hi = x
    -- res:add(a.hi * v.lo)
    c = ahi * v.lo
    x = c + hi
    z = x - c
    return setmetatable({ hi = x, lo = lo + ((c - (x - z)) + (hi - z)) }, HighsCDouble)
end

-- operator/=: d = new(self.hi / w, self.lo / w); c = minus(times(d, v), self);
-- c.hi = c.hi / w; c.lo = c.lo / w; r = minus(d, c); self.hi, self.lo = r.hi, r.lo,
-- with w = v (a number) or w = v.hi + v.lo, written out on numbers
function HighsCDouble:div(v)
    if type(v) == "number" then
        local dhi, dlo = self.hi / v, self.lo / v
        -- t = times(d, v): th, tl = two_product(dhi, v); t:add(dlo * v)
        local th = dhi * v
        local s = factor * dhi
        local a1 = s - (s - dhi)
        local a2 = dhi - a1
        s = factor * v
        local b1 = s - (s - v)
        local b2 = v - b1
        local tl = a2 * b2 - (((th - a1 * b1) - a2 * b1) - a1 * b2)
        local c = dlo * v
        local x = c + th
        local z = x - c
        tl = tl + ((c - (x - z)) + (th - z))
        th = x
        -- c = minus(t, self): two_sum(th, -self.hi); lo + tl - self.lo
        local b = -self.hi
        x = th + b
        z = x - th
        local chi = x
        local clo = ((th - (x - z)) + (b - z)) + tl - self.lo
        chi = chi / v
        clo = clo / v
        -- r = minus(d, c): two_sum(dhi, -chi); lo + dlo - clo
        b = -chi
        x = dhi + b
        z = x - dhi
        self.hi, self.lo = x, ((dhi - (x - z)) + (b - z)) + dlo - clo
    else
        local vdbl = v.hi + v.lo
        local dhi, dlo = self.hi / vdbl, self.lo / vdbl
        -- t = times(d, v): th, tl = two_product(dhi, v.hi); t:add(dlo * v.hi); t:add(dhi * v.lo)
        local vhi = v.hi
        local th = dhi * vhi
        local s = factor * dhi
        local a1 = s - (s - dhi)
        local a2 = dhi - a1
        s = factor * vhi
        local b1 = s - (s - vhi)
        local b2 = vhi - b1
        local tl = a2 * b2 - (((th - a1 * b1) - a2 * b1) - a1 * b2)
        local c = dlo * vhi
        local x = c + th
        local z = x - c
        tl = tl + ((c - (x - z)) + (th - z))
        th = x
        c = dhi * v.lo
        x = c + th
        z = x - c
        tl = tl + ((c - (x - z)) + (th - z))
        th = x
        -- c = minus(t, self)
        local b = -self.hi
        x = th + b
        z = x - th
        local chi = x
        local clo = ((th - (x - z)) + (b - z)) + tl - self.lo
        chi = chi / vdbl
        clo = clo / vdbl
        -- r = minus(d, c)
        b = -chi
        x = dhi + b
        z = x - dhi
        self.hi, self.lo = x, ((dhi - (x - z)) + (b - z)) + dlo - clo
    end
    return self
end

local div = HighsCDouble.div

HighsCDouble.__unm = function(a) return setmetatable({ hi = -a.hi, lo = -a.lo }, HighsCDouble) end

HighsCDouble.__add = function(a, b)
    -- friend operator+(double a, const HighsCDouble& b) { return b + a; }
    if type(a) == "number" then
        -- plus(b, a), a a number
        local bhi = b.hi
        local x = bhi + a
        local z = x - bhi
        return setmetatable({ hi = x, lo = ((bhi - (x - z)) + (a - z)) + b.lo }, HighsCDouble)
    end
    return plus(a, b)
end

HighsCDouble.__sub = function(a, b)
    -- friend operator-(double a, const HighsCDouble& b) { return -b + a; }
    if type(a) == "number" then
        -- plus(new(-b.hi, -b.lo), a), a a number
        local nhi, nlo = -b.hi, -b.lo
        local x = nhi + a
        local z = x - nhi
        return setmetatable({ hi = x, lo = ((nhi - (x - z)) + (a - z)) + nlo }, HighsCDouble)
    end
    return minus(a, b)
end

HighsCDouble.__mul = function(a, b)
    -- friend operator*(double a, const HighsCDouble& b) { return b * a; }
    if type(a) == "number" then return times(b, a) end
    return times(a, b)
end

HighsCDouble.__div = function(a, b)
    -- friend operator/(double a, const HighsCDouble& b) { return HighsCDouble(a) / b; }
    local res
    if type(a) == "number" then
        res = setmetatable({ hi = a, lo = 0.0 }, HighsCDouble)
    else
        res = setmetatable({ hi = a.hi or 0.0, lo = a.lo or 0.0 }, HighsCDouble)
    end
    return div(res, b)
end

-- Comparisons are those of the double values
function HighsCDouble.gt(a, b)
    if type(a) ~= "number" then a = a.hi + a.lo end
    if type(b) ~= "number" then b = b.hi + b.lo end
    return a > b
end

function HighsCDouble.lt(a, b)
    if type(a) ~= "number" then a = a.hi + a.lo end
    if type(b) ~= "number" then b = b.hi + b.lo end
    return a < b
end

function HighsCDouble.ge(a, b)
    if type(a) ~= "number" then a = a.hi + a.lo end
    if type(b) ~= "number" then b = b.hi + b.lo end
    return a >= b
end

function HighsCDouble.le(a, b)
    if type(a) ~= "number" then a = a.hi + a.lo end
    if type(b) ~= "number" then b = b.hi + b.lo end
    return a <= b
end

function HighsCDouble.eq(a, b)
    if type(a) ~= "number" then a = a.hi + a.lo end
    if type(b) ~= "number" then b = b.hi + b.lo end
    return a == b
end

function HighsCDouble.ne(a, b)
    if type(a) ~= "number" then a = a.hi + a.lo end
    if type(b) ~= "number" then b = b.hi + b.lo end
    return a ~= b
end

HighsCDouble.__lt = HighsCDouble.lt
HighsCDouble.__le = HighsCDouble.le
HighsCDouble.__eq = HighsCDouble.eq

function HighsCDouble:renormalize()
    -- self.hi, self.lo = two_sum(self.hi, self.lo)
    local a, b = self.hi, self.lo
    local x = a + b
    local z = x - a
    self.hi, self.lo = x, (a - (x - z)) + (b - z)
end

function HighsCDouble.abs(v)
    local hi, lo = v.hi, v.lo
    if hi + lo < 0 then return setmetatable({ hi = -hi, lo = -lo }, HighsCDouble) end
    return setmetatable({ hi = hi, lo = lo }, HighsCDouble)
end

function HighsCDouble.sqrt(v)
    local c = math_sqrt(v.hi + v.lo)

    -- guard against division by zero
    if c == 0.0 then return setmetatable({ hi = 0.0, lo = 0.0 }, HighsCDouble) end

    -- calculate precise square root by newton step
    local res = div(setmetatable({ hi = v.hi, lo = v.lo }, HighsCDouble), c)
    res:add(c)
    -- multiplication by 0.5 is exact
    res.hi = res.hi * 0.5
    res.lo = res.lo * 0.5
    return res
end

function HighsCDouble.floor(x)
    -- Treat |x| < 1 as special case, as per (for example)
    -- https://github.com/shibatch/tlfloat: see #2041
    local xhi, xlo = x.hi, x.lo
    local dx = xhi + xlo
    if (dx < 0 and -dx or dx) < 1 then
        if dx == 0 or dx > 0 then return setmetatable({ hi = 0.0, lo = 0.0 }, HighsCDouble) end
        return setmetatable({ hi = -1.0, lo = 0.0 }, HighsCDouble)
    end
    local floor_x = math_floor(dx)

    -- f = math_floor(double(minus(x, floor_x))): two_sum(x.hi, -floor_x), then hi + (lo + x.lo)
    local b = -floor_x
    local s = xhi + b
    local z = s - xhi
    local f = math_floor(s + (((xhi - (s - z)) + (b - z)) + xlo))
    -- hi, lo = two_sum(floor_x, f)
    s = floor_x + f
    z = s - floor_x
    return setmetatable({ hi = s, lo = (floor_x - (s - z)) + (f - z) }, HighsCDouble)
end

function HighsCDouble.ceil(x)
    -- Treat |x| < 1 as special case, as per (for example)
    -- https://github.com/shibatch/tlfloat: see #2041
    local xhi, xlo = x.hi, x.lo
    local dx = xhi + xlo
    if (dx < 0 and -dx or dx) < 1 then
        if dx == 0 or dx < 0 then return setmetatable({ hi = 0.0, lo = 0.0 }, HighsCDouble) end
        return setmetatable({ hi = 1.0, lo = 0.0 }, HighsCDouble)
    end
    local ceil_x = math_ceil(dx)

    -- f = math_ceil(double(minus(x, ceil_x))); hi, lo = two_sum(ceil_x, f)
    local b = -ceil_x
    local s = xhi + b
    local z = s - xhi
    local f = math_ceil(s + (((xhi - (s - z)) + (b - z)) + xlo))
    s = ceil_x + f
    z = s - ceil_x
    return setmetatable({ hi = s, lo = (ceil_x - (s - z)) + (f - z) }, HighsCDouble)
end

function HighsCDouble.round(x) return HighsCDouble.floor(plus(x, 0.5)) end

function HighsCDouble.ldexp(v, exp)
    return setmetatable({ hi = math_ldexp(v.hi, exp), lo = math_ldexp(v.lo, exp) }, HighsCDouble)
end

-- min and max return one of their arguments (a reference in C++), not a copy
function HighsCDouble.min(a, b)
    local da, db = a, b
    if type(da) ~= "number" then da = da.hi + da.lo end
    if type(db) ~= "number" then db = db.hi + db.lo end
    if da < db then return a end
    return b
end

function HighsCDouble.max(a, b)
    local da, db = a, b
    if type(da) ~= "number" then da = da.hi + da.lo end
    if type(db) ~= "number" then db = db.hi + db.lo end
    if da > db then return a end
    return b
end

--------------------------------------------------------------------------
-- The same operations on a value held as two numbers hi, lo (for callers
-- that keep a C++ HighsCDouble local, or an element of a vector of them, in
-- two locals instead of a table): each returns the hi, lo of the result and
-- is the body of the method or operator it names, the same floating-point
-- operations in the same order. v is a number where the name ends in Num,
-- else the pair vhi, vlo. For the in-place forms (add, sub, mul, div):
-- x:add(v) is x.hi, x.lo = pairAdd(x.hi, x.lo, v.hi, v.lo) only when v is
-- not x itself (x:add(x) reads x.lo after changing it); mul and div read
-- everything first and need no such care.
--------------------------------------------------------------------------

-- x:add(v), x += v
function HighsCDouble.pairAddNum(hi, lo, v)
    local x = v + hi
    local z = x - v
    return x, lo + ((v - (x - z)) + (hi - z))
end

function HighsCDouble.pairAdd(hi, lo, vhi, vlo)
    local x = vhi + hi
    local z = x - vhi
    return x, (lo + ((vhi - (x - z)) + (hi - z))) + vlo
end

-- x:sub(v), x -= v
function HighsCDouble.pairSubNum(hi, lo, v)
    local a = -v
    local x = a + hi
    local z = x - a
    return x, lo + ((a - (x - z)) + (hi - z))
end

function HighsCDouble.pairSub(hi, lo, vhi, vlo)
    local a = -vhi
    local x = a + hi
    local z = x - a
    return x, (lo + ((a - (x - z)) + (hi - z))) - vlo
end

-- x:mul(v) with v a number, and x * v, v * x (times): the same operations
local function pairTimesNum(ahi, alo, v)
    -- hi, lo = two_product(a.hi, v)
    local hi = ahi * v
    local s = factor * ahi
    local a1 = s - (s - ahi)
    local a2 = ahi - a1
    s = factor * v
    local b1 = s - (s - v)
    local b2 = v - b1
    local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
    -- add(a.lo * v)
    local c = alo * v
    local x = c + hi
    local z = x - c
    return x, lo + ((c - (x - z)) + (hi - z))
end
HighsCDouble.pairTimesNum = pairTimesNum
HighsCDouble.pairMulNum = pairTimesNum

-- x:mul(v), x *= v (adds hi * v.lo, then lo * v.hi)
function HighsCDouble.pairMul(hi, lo, vhi, vlo)
    local c1 = hi * vlo
    local c2 = lo * vhi
    local a = hi
    hi = a * vhi
    local s = factor * a
    local a1 = s - (s - a)
    local a2 = a - a1
    s = factor * vhi
    local b1 = s - (s - vhi)
    local b2 = vhi - b1
    lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
    local x = c1 + hi
    local z = x - c1
    lo = lo + ((c1 - (x - z)) + (hi - z))
    hi = x
    x = c2 + hi
    z = x - c2
    return x, lo + ((c2 - (x - z)) + (hi - z))
end

-- a * v (adds a.lo * v.hi, then a.hi * v.lo)
function HighsCDouble.pairTimes(ahi, alo, vhi, vlo)
    local hi = ahi * vhi
    local s = factor * ahi
    local a1 = s - (s - ahi)
    local a2 = ahi - a1
    s = factor * vhi
    local b1 = s - (s - vhi)
    local b2 = vhi - b1
    local lo = a2 * b2 - (((hi - a1 * b1) - a2 * b1) - a1 * b2)
    local c = alo * vhi
    local x = c + hi
    local z = x - c
    lo = lo + ((c - (x - z)) + (hi - z))
    hi = x
    c = ahi * vlo
    x = c + hi
    z = x - c
    return x, lo + ((c - (x - z)) + (hi - z))
end

-- a + v, and v + a with v a number
function HighsCDouble.pairPlusNum(ahi, alo, v)
    local x = ahi + v
    local z = x - ahi
    return x, ((ahi - (x - z)) + (v - z)) + alo
end

function HighsCDouble.pairPlus(ahi, alo, vhi, vlo)
    local x = ahi + vhi
    local z = x - ahi
    return x, ((ahi - (x - z)) + (vhi - z)) + alo + vlo
end

-- a - v
function HighsCDouble.pairMinusNum(ahi, alo, v)
    local b = -v
    local x = ahi + b
    local z = x - ahi
    return x, ((ahi - (x - z)) + (b - z)) + alo
end

function HighsCDouble.pairMinus(ahi, alo, vhi, vlo)
    local b = -vhi
    local x = ahi + b
    local z = x - ahi
    return x, ((ahi - (x - z)) + (b - z)) + alo - vlo
end

-- a - b with a a number
function HighsCDouble.pairNumMinus(a, bhi, blo)
    local nhi, nlo = -bhi, -blo
    local x = nhi + a
    local z = x - nhi
    return x, ((nhi - (x - z)) + (a - z)) + nlo
end

-- x:div(v) and x / v with v a number
function HighsCDouble.pairDivNum(hi, lo, v)
    local dhi, dlo = hi / v, lo / v
    local th = dhi * v
    local s = factor * dhi
    local a1 = s - (s - dhi)
    local a2 = dhi - a1
    s = factor * v
    local b1 = s - (s - v)
    local b2 = v - b1
    local tl = a2 * b2 - (((th - a1 * b1) - a2 * b1) - a1 * b2)
    local c = dlo * v
    local x = c + th
    local z = x - c
    tl = tl + ((c - (x - z)) + (th - z))
    th = x
    local b = -hi
    x = th + b
    z = x - th
    local chi = x
    local clo = ((th - (x - z)) + (b - z)) + tl - lo
    chi = chi / v
    clo = clo / v
    b = -chi
    x = dhi + b
    z = x - dhi
    return x, ((dhi - (x - z)) + (b - z)) + dlo - clo
end

-- x:div(v) and x / v; a / v with a a number is pairDiv(a, 0.0, vhi, vlo)
function HighsCDouble.pairDiv(hi, lo, vhi, vlo)
    local vdbl = vhi + vlo
    local dhi, dlo = hi / vdbl, lo / vdbl
    local th = dhi * vhi
    local s = factor * dhi
    local a1 = s - (s - dhi)
    local a2 = dhi - a1
    s = factor * vhi
    local b1 = s - (s - vhi)
    local b2 = vhi - b1
    local tl = a2 * b2 - (((th - a1 * b1) - a2 * b1) - a1 * b2)
    local c = dlo * vhi
    local x = c + th
    local z = x - c
    tl = tl + ((c - (x - z)) + (th - z))
    th = x
    c = dhi * vlo
    x = c + th
    z = x - c
    tl = tl + ((c - (x - z)) + (th - z))
    th = x
    local b = -hi
    x = th + b
    z = x - th
    local chi = x
    local clo = ((th - (x - z)) + (b - z)) + tl - lo
    chi = chi / vdbl
    clo = clo / vdbl
    b = -chi
    x = dhi + b
    z = x - dhi
    return x, ((dhi - (x - z)) + (b - z)) + dlo - clo
end

-- HighsCDouble.abs
function HighsCDouble.pairAbs(hi, lo)
    if hi + lo < 0 then return -hi, -lo end
    return hi, lo
end

-- x:renormalize()
function HighsCDouble.pairRenormalize(a, b)
    local x = a + b
    local z = x - a
    return x, (a - (x - z)) + (b - z)
end

-- HighsCDouble.floor
function HighsCDouble.pairFloor(xhi, xlo)
    local dx = xhi + xlo
    if (dx < 0 and -dx or dx) < 1 then
        if dx == 0 or dx > 0 then return 0.0, 0.0 end
        return -1.0, 0.0
    end
    local floor_x = math_floor(dx)
    local b = -floor_x
    local s = xhi + b
    local z = s - xhi
    local f = math_floor(s + (((xhi - (s - z)) + (b - z)) + xlo))
    s = floor_x + f
    z = s - floor_x
    return s, (floor_x - (s - z)) + (f - z)
end

-- HighsCDouble.ceil
function HighsCDouble.pairCeil(xhi, xlo)
    local dx = xhi + xlo
    if (dx < 0 and -dx or dx) < 1 then
        if dx == 0 or dx < 0 then return 0.0, 0.0 end
        return 1.0, 0.0
    end
    local ceil_x = math_ceil(dx)
    local b = -ceil_x
    local s = xhi + b
    local z = s - xhi
    local f = math_ceil(s + (((xhi - (s - z)) + (b - z)) + xlo))
    s = ceil_x + f
    z = s - ceil_x
    return s, (ceil_x - (s - z)) + (f - z)
end
