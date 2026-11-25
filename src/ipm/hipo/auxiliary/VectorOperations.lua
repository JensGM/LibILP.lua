-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/auxiliary/VectorOperations.cpp and VectorOperations.h, HiGHS 1.16.0. MIT licence.
--
-- vectorAdd(v1, alpha, v2, beta) and vectorAdd(v1, alpha): the two overloads,
-- told apart by the number of arguments.
local H = LibILP.highs
local Hipo = H.Hipo

local math_abs, math_max, math_sqrt = math.abs, math.max, math.sqrt
local huge = math.huge

-- =======================================================================
-- COMPONENT-WISE VECTOR OPERATIONS
-- =======================================================================

function Hipo.vectorAdd(v1, alpha, v2, beta)
    if v2 == nil then
        -- v1[i] + alpha
        for i = 0, v1.n - 1 do
            v1[i] = v1[i] + alpha
        end
        return
    end
    -- v1[i] = alpha * v1[i] + beta * v2[i]
    for i = 0, v1.n - 1 do
        v1[i] = alpha * v1[i] + beta * v2[i]
    end
end

function Hipo.vectorDivide(v1, v2)
    for i = 0, v1.n - 1 do
        v1[i] = v1[i] / v2[i]
    end
end

function Hipo.vectorScale(v1, alpha)
    for i = 0, v1.n - 1 do
        v1[i] = v1[i] * alpha
    end
end

-- =======================================================================

function Hipo.dotProd(v1, v2)
    local result = 0.0
    for i = 0, v1.n - 1 do
        result = result + v1[i] * v2[i]
    end
    return result
end

function Hipo.norm2(x)
    local norm = 0.0
    for i = 0, x.n - 1 do
        norm = norm + (x[i] * x[i])
    end
    return math_sqrt(norm)
end

function Hipo.infNorm(x)
    local norm = 0.0
    for i = 0, x.n - 1 do
        -- std::max(norm, nan) is norm
        local value = math_abs(x[i])
        -- (the NaN is tested first, as the game's Lua compares a NaN as true)
        if not H.isnan(value) and norm < value then norm = value end
    end
    return norm
end

function Hipo.isNanVector(x)
    for i = 0, x.n - 1 do
        if H.isnan(x[i]) then return true end
    end
    return false
end

function Hipo.isInfVector(x)
    for i = 0, x.n - 1 do
        if math_abs(x[i]) == huge then return true end
    end
    return false
end
