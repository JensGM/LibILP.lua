-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/util.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- This function contains various utility routines. x[i]*y[i] is idx_t times real_t: float
-- arithmetic. x is x[xo ...] of the C code.
local H = LibILP.highs
local M = H.metis

local real_t = M.real_t

-- Returns the highest weight index of x[i]*y[i]
function M.iargmax_nrm(n, x, xo, y)
    local max = 0

    for i = 1, n - 1 do
        if real_t(real_t(x[xo + i]) * y[i]) > real_t(real_t(x[xo + max]) * y[max]) then
            max = i
        end
    end

    return max
end

-- These functions return the index of the second largest elements in the vector formed by x.y
-- where '.' is element-wise multiplication
function M.iargmax2_nrm(n, x, xo, y)
    local max1, max2
    local function xy(i) return real_t(real_t(x[xo + i]) * y[i]) end

    if xy(0) > xy(1) then
        max1 = 0
        max2 = 1
    else
        max1 = 1
        max2 = 0
    end

    for i = 2, n - 1 do
        if xy(i) > xy(max1) then
            max2 = max1
            max1 = i
        elseif xy(i) > xy(max2) then
            max2 = i
        end
    end

    return max2
end
