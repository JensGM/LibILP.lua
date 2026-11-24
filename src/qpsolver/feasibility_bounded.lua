-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/feasibility_bounded.hpp, HiGHS 1.16.0. MIT licence.
--
--   modelstatus = H.computeStartingPointBounded(instance, settings, stats, modelstatus, result, timer)
--
-- (a static function of the header in HiGHS, used by a_quass.cpp). The
-- QpModelStatus& modelstatus is set only on some paths, so it is passed in and
-- returned; result, a QpHotstartInformation, is filled in place.
local H = LibILP.highs

local vec, vecNew, vecPush, vecAssign, vecCopy = H.vec, H.vecNew, H.vecPush, H.vecAssign, H.vecCopy
local abs, sqrt = math.abs, math.sqrt
local kHighsInf = H.kHighsInf

function H.computeStartingPointBounded(instance, settings, stats, modelstatus, result, timer)
    local QpModelStatus, BasisStatus = H.QpModelStatus, H.BasisStatus
    -- compute initial feasible point for problems with bounds only (no general
    -- linear constraints)
    local debug_printing = false
    -- Solve  Qx + c = 0 --> x = -Q^-1c
    local dim = instance.num_var
    local res = -instance.c
    local hessian = instance.Q.mat
    if hessian:isDiagonal() then
        -- Diagonal Hessian
        for iRow = 0, dim - 1 do
            local value = hessian:diagonal(iRow)
            if value <= 0 then
                modelstatus = QpModelStatus.kNonConvex
                return modelstatus
            end
            res.value[iRow] = res.value[iRow] / value
        end
    else
        -- General Hessian: compute Cholesky factorization of Q
        local L = vecNew(dim * dim, 0)

        -- (printL prints L when debug_printing, which is false)

        -- First copy the lower triangle of Q into L
        vecAssign(L, dim * dim, 0)
        local value = vecNew(dim, 0)
        local index = vecNew(dim, 0)
        for iCol = 0, dim - 1 do
            local num_entries = hessian:getColumn(iCol, index, value)
            for iEl = 0, num_entries - 1 do
                local iRow = index[iEl]
                -- Take the entries above or on the diagonal in column iCol of
                -- Q as the entries before or on the diagonal in row iCol of
                -- (row-wise) L
                if iRow <= iCol then L[iCol * dim + iRow] = value[iEl] end
            end
        end
        -- Now compute Cholesky factorization of L
        for iRow = 0, dim - 1 do
            for iCol = 0, iRow do
                local sum = 0
                for k = 0, iCol - 1 do
                    sum = sum + L[iRow * dim + k] * L[iCol * dim + k]
                end
                if iCol < iRow then
                    local v = (L[iRow * dim + iCol] - sum) / L[iCol * dim + iCol]
                    L[iRow * dim + iCol] = v
                else
                    local v = L[iCol * dim + iCol] - sum
                    if v <= 0 then
                        modelstatus = QpModelStatus.kNonConvex
                        return modelstatus
                    end
                    L[iCol * dim + iCol] = sqrt(v)
                end
            end
        end
        -- Solve for Qx = -c
        -- Solve Ly = -c
        local res_value = res.value
        for iRow = 0, dim - 1 do
            local sum = 0.0
            for iCol = 0, iRow - 1 do
                sum = sum + res_value[iCol] * L[iRow * dim + iCol]
            end
            res_value[iRow] = (res_value[iRow] - sum) / L[iRow * dim + iRow]
        end
        -- Solve L^Tx = y
        for iRow = dim - 1, 0, -1 do
            res_value[iRow] = res_value[iRow] / L[iRow * dim + iRow]
            for iCol = 0, iRow - 1 do
                res_value[iCol] = res_value[iCol] - res_value[iRow] * L[iRow * dim + iCol]
            end
        end
    end

    -- project solution to bounds and collect active bounds
    local x0 = H.QpVector.new(instance.num_var)
    local ra = H.QpVector.new(instance.num_con)
    local initialactive = vec()
    local initialinactive = vec()
    local atlower = vec()

    local res_value = res.value
    for i = 0, instance.num_var - 1 do
        -- Check for unboundedness so that qp-unbounded and test-qod pass:
        -- assumes diagonal Hessian and
        -- settings.hessian_regularization_value > 0
        if settings.hessian_regularization_value > 0 then
            if res_value[i] > 0.5 / settings.hessian_regularization_value and instance.var_up[i] == kHighsInf and
                instance.c.value[i] < 0.0 then
                modelstatus = QpModelStatus.kUnbounded
                return modelstatus
            elseif res_value[i] < -0.5 / settings.hessian_regularization_value and
                instance.var_lo[i] == -kHighsInf and instance.c.value[i] > 0.0 then
                modelstatus = QpModelStatus.kUnbounded
                return modelstatus
            end
        end
        if res_value[i] < instance.var_lo[i] - settings.primal_feasibility_tolerance then
            res_value[i] = instance.var_lo[i]
            vecPush(initialactive, i + instance.num_con)
            vecPush(atlower, BasisStatus.kActiveAtLower)
        elseif res_value[i] > instance.var_up[i] + settings.primal_feasibility_tolerance then
            res_value[i] = instance.var_up[i]
            vecPush(initialactive, i + instance.num_con)
            vecPush(atlower, BasisStatus.kActiveAtUpper)
        else
            vecPush(initialinactive, i + instance.num_con)
        end
        if abs(res_value[i]) > 1e-4 then
            x0.value[i] = res_value[i]
            x0.index[x0.num_nz] = i
            x0.num_nz = x0.num_nz + 1
        end
    end

    -- if no bounds are active, solution lies in the interior -> optimal
    if initialactive.n == 0 then
        modelstatus = QpModelStatus.kOptimal
    end

    result.status = vecCopy(atlower)
    result.active = vecCopy(initialactive)
    result.inactive = vecCopy(initialinactive)
    result.primal:assign(x0)
    result.rowact:assign(ra)
    return modelstatus
end
