-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/scaling.cpp and scaling.hpp, HiGHS 1.16.0. MIT licence.
--
--   H.scale(rt)   fills rt.scaled; nothing in HiGHS 1.16.0 calls it
local H = LibILP.highs

local abs, sqrt, log, floor, ceil = math.abs, math.sqrt, math.log, math.floor, math.ceil
local fmax, fmin = H.fmax, H.fmin
local kHighsInf = H.kHighsInf

local function largestpoweroftwo(value)
    local l = log(value) / log(2)
    local il = l >= 0 and floor(l) or ceil(l) -- (HighsInt)l
    -- As in HiGHS: powf(1.0, il), which is 1 whatever il is
    return 1.0 ^ il
end

local function scale_rows(rt)
    if not rt.settings.rowscaling then
        return
    end

    local scaled = rt.scaled
    local maxabscoefperrow = {}
    for row = 0, scaled.num_con - 1 do
        maxabscoefperrow[row] = 0.0
    end

    local mat = scaled.A.mat
    for var = 0, scaled.num_var - 1 do
        for index = mat.start[var], mat.start[var + 1] - 1 do
            -- (operator[] of the std::map inserts 0 for a missing row)
            if abs(mat.value[index]) > (maxabscoefperrow[mat.index[index]] or 0.0) then
                maxabscoefperrow[mat.index[index]] = abs(mat.value[index])
            end
        end
    end

    for var = 0, scaled.num_var - 1 do
        for index = mat.start[var], mat.start[var + 1] - 1 do
            local factor = largestpoweroftwo(maxabscoefperrow[mat.index[index]] or 0.0)
            mat.value[index] = mat.value[index] / factor
        end
    end

    for row = 0, scaled.num_con - 1 do
        local factor = largestpoweroftwo(maxabscoefperrow[row])
        if scaled.con_lo[row] > -kHighsInf then
            scaled.con_lo[row] = scaled.con_lo[row] / factor
        end
        if scaled.con_up[row] < kHighsInf then
            scaled.con_up[row] = scaled.con_up[row] / factor
        end
    end
end

local function scale_cols(rt)
    if not rt.settings.varscaling then
        return
    end

    local scaled = rt.scaled
    local maxabscoefpervar = {}
    for var = 0, scaled.num_var - 1 do
        maxabscoefpervar[var] = 0.0
    end

    local A, Q = scaled.A.mat, scaled.Q.mat
    for var = 0, scaled.num_var - 1 do
        -- gather information about variable
        for index = A.start[var], A.start[var + 1] - 1 do
            if abs(A.value[index]) > maxabscoefpervar[var] then
                maxabscoefpervar[var] = abs(A.value[index])
            end
        end

        for index = Q.start[var], Q.start[var + 1] - 1 do
            if Q.index[index] == var then
                maxabscoefpervar[var] = fmax(maxabscoefpervar[var], sqrt(abs(Q.value[index])))
            end
        end
    end

    local factorpervar = {}

    for var = 0, scaled.num_var - 1 do
        factorpervar[var] = fmin(128.0, largestpoweroftwo(maxabscoefpervar[var]))
    end

    for var = 0, scaled.num_var - 1 do
        -- scale variable: constraint matrix
        local factor = factorpervar[var]
        for index = A.start[var], A.start[var + 1] - 1 do
            A.value[index] = A.value[index] / factor
        end

        -- scale variable: linear objective
        scaled.c.value[var] = scaled.c.value[var] / factor
    end

    -- scale variable: hessian matrix
    for var1 = 0, scaled.num_var - 1 do
        local factor1 = factorpervar[var1]
        for index = Q.start[var1], Q.start[var1 + 1] - 1 do
            local var2 = Q.index[index]
            local factor2 = factorpervar[var2]
            Q.value[index] = Q.value[index] / (factor1 * factor2)
        end
    end
end

function H.scale(rt)
    rt.scaled = rt.instance:copy()
    scale_rows(rt)
    scale_cols(rt)
    scale_rows(rt)
end
