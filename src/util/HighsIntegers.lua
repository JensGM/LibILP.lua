-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsIntegers.h, HiGHS 1.16.0. MIT licence.
--
-- The C++ computes with int64_t and uint64_t. Here they are whole doubles,
-- which is exact up to 2^53: beyond that the C++ would still be exact (up to
-- 2^63) and this port is not. (integer division is done with fmod, which is
-- exact, never by rounding a quotient.)
--
-- Overloads: mod(int64_t, int64_t) is HighsIntegers.mod, mod(double, double)
-- is HighsIntegers.modDouble; integralScale(vals, deltadown, deltaup) takes a
-- vector, integralScale(vals, numVals, deltadown, deltaup) a table and a count.
local H = LibILP.highs

local HighsCDouble = H.HighsCDouble
local pairDiv, pairTimesNum, pairFloor = HighsCDouble.pairDiv, HighsCDouble.pairTimesNum, HighsCDouble.pairFloor
local pairPlusNum, pairMinus = HighsCDouble.pairPlusNum, HighsCDouble.pairMinus

local math_abs, math_floor, math_fmod, math_frexp, math_max, math_min = math.abs, math.floor, math.fmod, math.frexp,
    math.max, math.min

local HighsIntegers = {}
H.HighsIntegers = HighsIntegers

-- (int64_t)x and std::trunc(x): towards zero
local function trunc(x)
    if x >= 0 then return math_floor(x) end
    return -math_floor(-x)
end

-- a / b for integers, as C++ divides them (towards zero)
local function idiv(a, b) return (a - math_fmod(a, b)) / b end

-- static int64_t mod(int64_t a, int64_t m)
function HighsIntegers.mod(a, m)
    local r = math_fmod(a, m)
    return r + (r < 0 and m or 0)
end

-- static double mod(double a, double m)
function HighsIntegers.modDouble(a, m) return trunc(math_fmod(a, m)) + (a < 0 and m or 0) end

function HighsIntegers.nearestInteger(x)
    -- (int64_t)(x + std::copysign(0.5, x))
    local half = 0.5
    if x < 0 or (x == 0 and 1 / x < 0) then half = -0.5 end
    return trunc(x + half)
end

function HighsIntegers.isIntegral(x, eps)
    local y = math_abs(x - trunc(x))
    return H.stdmin(y, 1.0 - y) <= eps
end

function HighsIntegers.modularInverse(a, m)
    local y = 0
    local x = 1

    if m == 1 then return 0 end

    a = HighsIntegers.mod(a, m)

    while a > 1 do
        -- compute quotient q = a / m and remainder r = a % m
        local q = idiv(a, m)
        local r = a - q * m

        -- update (a,m) = (m,r)
        a = m
        m = r

        -- update x and y of extended euclidean algorithm
        r = x - q * y
        x = y
        y = r
    end

    return x
end

function HighsIntegers.gcd(a, b)
    local h
    if a < 0 then a = -a end
    if b < 0 then b = -b end

    if a == 0 then return b end
    if b == 0 then return a end

    repeat
        h = math_fmod(a, b)
        a = b
        b = h
    until b == 0

    return a
end

local gcd = HighsIntegers.gcd

-- computes a rational approximation with given maximal denominator
-- (For speed in Lua, the HighsCDouble locals xi and fraction are held as
-- pairs hi, lo and the operators are written out on them: `xi - ai` is
-- minus(xi, ai), `1.0 / fraction` is HighsCDouble.pairDiv(1.0, 0.0, ...),
-- the body of the operator; the int64_t m[4] is four locals.)
function HighsIntegers.denominator(x, eps, maxdenom)
    local ai = trunc(x)
    local m0, m1, m2, m3 = ai, 1, 1, 0

    -- xi = HighsCDouble.new(x); fraction = xi - ai
    local xhi, xlo = x, 0.0
    local b = -ai
    local s = xhi + b
    local z = s - xhi
    local fhi, flo = s, ((xhi - (s - z)) + (b - z)) + xlo

    while fhi + flo > eps do
        xhi, xlo = pairDiv(1.0, 0.0, fhi, flo)
        if xhi + xlo > 9007199254740992 then break end -- double(int64_t{1} << 53)

        ai = trunc(xhi + xlo)
        local t = m2 * ai + m3
        if t > maxdenom then break end

        m3 = m2
        m2 = t

        t = m0 * ai + m1
        m1 = m0
        m0 = t

        -- fraction = xi - ai
        b = -ai
        s = xhi + b
        z = s - xhi
        fhi, flo = s, ((xhi - (s - z)) + (b - z)) + xlo
    end

    ai = idiv(maxdenom - m3, m2)
    m1 = m1 + m0 * ai
    m3 = m3 + m2 * ai

    local x0 = m0 / m2
    local x1 = m1 / m3
    x = math_abs(x)
    local err0 = math_abs(x - x0)
    local err1 = math_abs(x - x1)

    if err0 < err1 then return m2 end
    return m3
end

local denominator = HighsIntegers.denominator

-- static double integralScale(const double* vals, HighsInt numVals, double deltadown, double deltaup)
-- static double integralScale(const std::vector<double>& vals, double deltadown, double deltaup)
function HighsIntegers.integralScale(vals, numVals, deltadown, deltaup)
    if deltaup == nil then
        -- the overload for a vector
        numVals, deltadown, deltaup = vals.n, numVals, deltadown
    end
    if numVals == 0 then return 0.0 end

    -- std::minmax_element by absolute value: the first smallest and the last largest
    local minval = vals[0]
    local maxval = vals[0]
    for i = 1, numVals - 1 do
        local v = vals[i]
        if math_abs(v) < math_abs(minval) then minval = v end
        if not (math_abs(v) < math_abs(maxval)) then maxval = v end
    end

    local expshift = 0

    -- to cover many small denominators at once use a denominator of 75 * 2^n
    -- with n-3 being large enough so that the smallest value is not below 0.5
    -- but ignore tiny values bew deltadown/deltaup.
    if minval < -deltadown or minval > deltaup then
        local _
        _, expshift = math_frexp(minval)
    end
    expshift = math_max(-expshift, 0) + 3

    -- guard against making the largest value too big which may cause overflows
    -- with intermediate gcd values
    local _, expMaxVal = math_frexp(maxval)
    expMaxVal = math_min(expMaxVal, 32)
    if expMaxVal + expshift > 32 then expshift = 32 - expMaxVal end

    local denom = 75 * 2 ^ expshift
    local startdenom = denom
    -- now check if the values are integral and if not compute a common
    -- denominator for their remaining fraction
    --
    -- (For speed in Lua, the HighsCDouble values val, downval and fraction
    -- are held as pairs hi, lo, each operator replaced by the pair form that
    -- is its body: d * HighsCDouble(v) is pairTimesNum(v, 0.0, d), x +
    -- deltaup pairPlusNum, floor pairFloor, x - y pairMinus, double(x) and
    -- the comparison x > deltadown are on hi + lo.)
    local vhi, vlo = pairTimesNum(vals[0], 0.0, startdenom)
    local dhi, dlo = pairFloor(pairPlusNum(vhi, vlo, deltaup))
    local fhi, flo = pairMinus(vhi, vlo, dhi, dlo)

    if fhi + flo > deltadown then
        -- use a continued fraction algorithm to compute small missing
        -- denominators for the remaining fraction
        denom = denom * denominator(fhi + flo, deltaup, 1000)
        vhi, vlo = pairTimesNum(vals[0], 0.0, denom)
        dhi, dlo = pairFloor(pairPlusNum(vhi, vlo, deltaup))
        fhi, flo = pairMinus(vhi, vlo, dhi, dlo)

        -- if this is not sufficient for reaching integrality, we stop here
        if fhi + flo > deltadown then return 0.0 end
    end

    local currgcd = trunc(math_abs(dhi + dlo))

    for i = 1, numVals - 1 do
        local v = vals[i]
        vhi, vlo = pairTimesNum(v, 0.0, denom)
        dhi, dlo = pairFloor(pairPlusNum(vhi, vlo, deltaup))
        fhi, flo = pairMinus(vhi, vlo, dhi, dlo)

        if fhi + flo > deltadown then
            vhi, vlo = pairTimesNum(v, 0.0, startdenom)
            -- fraction = val - HighsCDouble.floor(val)
            local ghi, glo = pairFloor(vhi, vlo)
            fhi, flo = pairMinus(vhi, vlo, ghi, glo)
            denom = denom * denominator(fhi + flo, deltaup, 1000)
            vhi, vlo = pairTimesNum(v, 0.0, denom)
            dhi, dlo = pairFloor(pairPlusNum(vhi, vlo, deltaup))
            fhi, flo = pairMinus(vhi, vlo, dhi, dlo)

            if fhi + flo > deltadown then return 0.0 end
        end

        if currgcd ~= 1 then
            currgcd = gcd(currgcd, trunc(dhi + dlo))

            -- if the denominator is large, divide by the current gcd to prevent
            -- unnecessary overflows
            if denom > 4294967295 then -- std::numeric_limits<unsigned int>::max()
                denom = idiv(denom, currgcd)
                if startdenom ~= 1 then startdenom = idiv(startdenom, gcd(currgcd, startdenom)) end
                currgcd = 1
            end
        end
    end

    return denom / currgcd
end
