-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_def.h, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- Definitions shared by the BASICLU internals. See basiclu.lua for how the C is carried over.
local H = LibILP.highs
local basiclu = H.basiclu

local floor, ceil = math.floor, math.ceil

basiclu.BASICLU_HASH = 7743090 -- hash in istore[0], xstore[0]

-- enum { NO_TASK, SINGLETONS, SETUP_BUMP, FACTORIZE_BUMP, BUILD_FACTORS };
basiclu.NO_TASK = 0
basiclu.SINGLETONS = 1
basiclu.SETUP_BUMP = 2
basiclu.FACTORIZE_BUMP = 3
basiclu.BUILD_FACTORS = 4

-- ----------------------------
-- standard macros and inlines
-- ----------------------------

function basiclu.MAX(a, b) if a >= b then return a end return b end
function basiclu.MIN(a, b) if a <= b then return a end return b end

-- The swaps take the table and the two positions (an offset pointer's offset added to them).
function basiclu.lu_iswap(x, i, j)
    local t = x[i]; x[i] = x[j]; x[j] = t
end

function basiclu.lu_fswap(x, i, j)
    local t = x[i]; x[i] = x[j]; x[j] = t
end

-- Not in the C: the conversion `lu_int x = <double>`, which truncates toward zero.
function basiclu.trunc(x)
    if x >= 0 then return floor(x) end
    return ceil(x)
end

-- Not in the C: C's fmax and fmin, which return the other argument when one is NaN.
function basiclu.fmax(a, b)
    if H.isnan(a) then return b end
    if H.isnan(b) then return a end
    if a >= b then return a end
    return b
end

function basiclu.fmin(a, b)
    if H.isnan(a) then return b end
    if H.isnan(b) then return a end
    if a <= b then return a end
    return b
end
