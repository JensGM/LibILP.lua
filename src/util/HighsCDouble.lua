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

local new = HighsCDouble.new

-- explicit operator double(); as a plain function it also accepts a number
function HighsCDouble.double(self)
    if type(self) == "number" then return self end
    return self.hi + self.lo
end

local function double(v)
    if type(v) == "number" then return v end
    return v.hi + v.lo
end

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
        local c
        self.hi, c = two_sum(v, self.hi)
        self.lo = self.lo + c
    else
        local c
        self.hi, c = two_sum(v.hi, self.hi)
        self.lo = self.lo + c
        self.lo = self.lo + v.lo
    end
    return self
end

-- operator-=
function HighsCDouble:sub(v)
    if type(v) == "number" then
        local c
        self.hi, c = two_sum(-v, self.hi)
        self.lo = self.lo + c
    else
        local c
        self.hi, c = two_sum(-v.hi, self.hi)
        self.lo = self.lo + c
        self.lo = self.lo - v.lo
    end
    return self
end

-- operator*=
function HighsCDouble:mul(v)
    if type(v) == "number" then
        local c = self.lo * v
        self.hi, self.lo = two_product(self.hi, v)
        self:add(c)
    else
        local c1 = self.hi * v.lo
        local c2 = self.lo * v.hi
        self.hi, self.lo = two_product(self.hi, v.hi)
        self:add(c1)
        self:add(c2)
    end
    return self
end

-- operator+ (a new value)
local function plus(a, v)
    if type(v) == "number" then
        local hi, lo = two_sum(a.hi, v)
        return new(hi, lo + a.lo)
    end
    local hi, lo = two_sum(a.hi, v.hi)
    return new(hi, lo + a.lo + v.lo)
end

-- operator- (a new value)
local function minus(a, v)
    if type(v) == "number" then
        local hi, lo = two_sum(a.hi, -v)
        return new(hi, lo + a.lo)
    end
    local hi, lo = two_sum(a.hi, -v.hi)
    return new(hi, lo + a.lo - v.lo)
end

-- operator* (a new value)
local function times(a, v)
    if type(v) == "number" then
        local hi, lo = two_product(a.hi, v)
        local res = new(hi, lo)
        res:add(a.lo * v)
        return res
    end
    local hi, lo = two_product(a.hi, v.hi)
    local res = new(hi, lo)
    res:add(a.lo * v.hi)
    res:add(a.hi * v.lo)
    return res
end

-- operator/=
function HighsCDouble:div(v)
    if type(v) == "number" then
        local d = new(self.hi / v, self.lo / v)
        local c = minus(times(d, v), self)
        c.hi = c.hi / v
        c.lo = c.lo / v
        local r = minus(d, c)
        self.hi, self.lo = r.hi, r.lo
    else
        local vdbl = v.hi + v.lo
        local d = new(self.hi / vdbl, self.lo / vdbl)
        local c = minus(times(d, v), self)
        c.hi = c.hi / vdbl
        c.lo = c.lo / vdbl
        local r = minus(d, c)
        self.hi, self.lo = r.hi, r.lo
    end
    return self
end

HighsCDouble.__unm = function(a) return new(-a.hi, -a.lo) end

HighsCDouble.__add = function(a, b)
    -- friend operator+(double a, const HighsCDouble& b) { return b + a; }
    if type(a) == "number" then return plus(b, a) end
    return plus(a, b)
end

HighsCDouble.__sub = function(a, b)
    -- friend operator-(double a, const HighsCDouble& b) { return -b + a; }
    if type(a) == "number" then return plus(new(-b.hi, -b.lo), a) end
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
        res = new(a, 0.0)
    else
        res = new(a.hi, a.lo)
    end
    return res:div(b)
end

-- Comparisons are those of the double values
function HighsCDouble.gt(a, b) return double(a) > double(b) end

function HighsCDouble.lt(a, b) return double(a) < double(b) end

function HighsCDouble.ge(a, b) return double(a) >= double(b) end

function HighsCDouble.le(a, b) return double(a) <= double(b) end

function HighsCDouble.eq(a, b) return double(a) == double(b) end

function HighsCDouble.ne(a, b) return double(a) ~= double(b) end

HighsCDouble.__lt = HighsCDouble.lt
HighsCDouble.__le = HighsCDouble.le
HighsCDouble.__eq = HighsCDouble.eq

function HighsCDouble:renormalize()
    self.hi, self.lo = two_sum(self.hi, self.lo)
end

function HighsCDouble.abs(v)
    if double(v) < 0 then return new(-v.hi, -v.lo) end
    return new(v.hi, v.lo)
end

function HighsCDouble.sqrt(v)
    local c = math_sqrt(v.hi + v.lo)

    -- guard against division by zero
    if c == 0.0 then return new(0.0) end

    -- calculate precise square root by newton step
    local res = new(v.hi, v.lo):div(c)
    res:add(c)
    -- multiplication by 0.5 is exact
    res.hi = res.hi * 0.5
    res.lo = res.lo * 0.5
    return res
end

function HighsCDouble.floor(x)
    -- Treat |x| < 1 as special case, as per (for example)
    -- https://github.com/shibatch/tlfloat: see #2041
    local dx = x.hi + x.lo
    if (dx < 0 and -dx or dx) < 1 then
        if dx == 0 or dx > 0 then return new(0.0) end
        return new(-1.0)
    end
    local floor_x = math_floor(dx)

    local hi, lo = two_sum(floor_x, math_floor(double(minus(x, floor_x))))
    return new(hi, lo)
end

function HighsCDouble.ceil(x)
    -- Treat |x| < 1 as special case, as per (for example)
    -- https://github.com/shibatch/tlfloat: see #2041
    local dx = x.hi + x.lo
    if (dx < 0 and -dx or dx) < 1 then
        if dx == 0 or dx < 0 then return new(0.0) end
        return new(1.0)
    end
    local ceil_x = math_ceil(dx)

    local hi, lo = two_sum(ceil_x, math_ceil(double(minus(x, ceil_x))))
    return new(hi, lo)
end

function HighsCDouble.round(x) return HighsCDouble.floor(plus(x, 0.5)) end

function HighsCDouble.ldexp(v, exp) return new(math_ldexp(v.hi, exp), math_ldexp(v.lo, exp)) end

-- min and max return one of their arguments (a reference in C++), not a copy
function HighsCDouble.min(a, b)
    if double(a) < double(b) then return a end
    return b
end

function HighsCDouble.max(a, b)
    if double(a) > double(b) then return a end
    return b
end
