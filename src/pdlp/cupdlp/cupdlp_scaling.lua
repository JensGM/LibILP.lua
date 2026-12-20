-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/cupdlp/cupdlp_scaling.c and cupdlp_scaling.h, HiGHS 1.16.0. MIT licence.
--
-- Scaling of the LP for cuPDLP-C: Ruiz, L2 and Pock-Chambolle ("same as the
-- Julia CPU version"). The CUPDLP_DEBUG statistics are not compiled in a
-- release build and are not ported; the "running scaling" messages are
-- dropped (no output). Where the original calls exit(1) (an unsupported Ruiz
-- norm, a Pock-Chambolle alpha outside [0, 2]) the port raises an error.
local H = LibILP.highs

H.cupdlp = H.cupdlp or {}
local C = H.cupdlp

local math_abs, math_sqrt = math.abs, math.sqrt
local INFINITY = math.huge
local SQRTF = math.sqrt
local function POWF(x, y) return x ^ y end
local function ABS(x) if x < 0 then return -x end return x end

-- This version disable dScalingTarget, which is the target of scaled matrix
-- elements (static in the original)
local function scale_problem(csc, cost, lower, upper, rhs, col_scaling, row_scaling)
    local retcode = C.RETCODE_OK
    local nRows = csc.nRows
    local nCols = csc.nCols

    C.cupdlp_cdiv(cost, col_scaling, nCols)
    C.cupdlp_cdot(lower, col_scaling, nCols)
    C.cupdlp_cdot(upper, col_scaling, nCols)
    C.cupdlp_cdiv(rhs, row_scaling, nRows)

    local colMatBeg, colMatIdx, colMatElem = csc.colMatBeg, csc.colMatIdx, csc.colMatElem
    -- row scaling
    for i = 0, colMatBeg[nCols] - 1 do
        colMatElem[i] = colMatElem[i] / row_scaling[colMatIdx[i]]
    end
    -- col scaling
    for i = 0, nCols - 1 do
        for j = colMatBeg[i], colMatBeg[i + 1] - 1 do
            colMatElem[j] = colMatElem[j] / col_scaling[i]
        end
    end

    return retcode
end

local function cupdlp_ruiz_scaling(csc, cost, lower, upper, rhs, scaling)
    local retcode = C.RETCODE_OK

    local nRows = csc.nRows
    local nCols = csc.nCols

    local current_col_scaling = C.cupdlp_init_zero_vec(nCols) -- for variable
    local current_row_scaling = C.cupdlp_init_zero_vec(nRows) -- for constraint

    for i = 0, scaling.RuizTimes - 1 do
        C.cupdlp_zero(current_col_scaling, nCols)
        C.cupdlp_zero(current_row_scaling, nRows)

        if csc ~= nil then
            local colMatBeg = csc.colMatBeg
            for j = 0, nCols - 1 do
                if colMatBeg[j] == colMatBeg[j + 1] then
                    current_col_scaling[j] = 0
                else
                    current_col_scaling[j] = SQRTF(C.GenNorm(csc.colMatElem, colMatBeg[j + 1] - colMatBeg[j],
                        scaling.RuizNorm, colMatBeg[j]))
                end
            end
        end
        for j = 0, nCols - 1 do
            if current_col_scaling[j] == 0.0 then current_col_scaling[j] = 1.0 end
        end

        if scaling.RuizNorm == INFINITY then
            if nRows > 0 and csc ~= nil then
                local colMatIdx, colMatElem = csc.colMatIdx, csc.colMatElem
                -- inf norm of rows of csc
                for j = 0, csc.colMatBeg[nCols] - 1 do
                    if current_row_scaling[colMatIdx[j]] < ABS(colMatElem[j]) then
                        current_row_scaling[colMatIdx[j]] = ABS(colMatElem[j])
                    end
                end
                for j = 0, nRows - 1 do
                    if current_row_scaling[j] == 0.0 then
                        current_row_scaling[j] = 1.0
                    else
                        current_row_scaling[j] = SQRTF(current_row_scaling[j])
                    end
                end
            end
        else
            -- cupdlp_printf("Currently only support infinity norm for Ruiz scaling\n"); exit(1);
            error("Currently only support infinity norm for Ruiz scaling")
        end

        -- apply scaling
        scale_problem(csc, cost, lower, upper, rhs, current_col_scaling, current_row_scaling)

        -- update scaling
        C.cupdlp_cdot(scaling.colScale, current_col_scaling, nCols)
        C.cupdlp_cdot(scaling.rowScale, current_row_scaling, nRows)
    end
    return retcode
end

local function cupdlp_l2norm_scaling(csc, cost, lower, upper, rhs, scaling)
    local retcode = C.RETCODE_OK
    local nRows = csc.nRows
    local nCols = csc.nCols

    local current_col_scaling = C.cupdlp_init_zero_vec(nCols) -- for variable
    local current_row_scaling = C.cupdlp_init_zero_vec(nRows) -- for constraint

    if nRows > 0 then
        local colMatBeg, colMatIdx, colMatElem = csc.colMatBeg, csc.colMatIdx, csc.colMatElem
        for j = 0, nCols - 1 do
            if colMatBeg[j] == colMatBeg[j + 1] then
                current_col_scaling[j] = 1.0
            else
                current_col_scaling[j] = SQRTF(C.GenNorm(colMatElem, colMatBeg[j + 1] - colMatBeg[j], 2.0,
                    colMatBeg[j]))
            end
        end

        for i = 0, colMatBeg[nCols] - 1 do
            current_row_scaling[colMatIdx[i]] = current_row_scaling[colMatIdx[i]] + colMatElem[i] ^ 2.0
        end
        for i = 0, nRows - 1 do
            current_row_scaling[i] = SQRTF(SQRTF(current_row_scaling[i]))
            if current_row_scaling[i] == 0.0 then current_row_scaling[i] = 1.0 end
        end
    end
    -- apply scaling
    scale_problem(csc, cost, lower, upper, rhs, current_col_scaling, current_row_scaling)

    -- update scaling
    C.cupdlp_cdot(scaling.colScale, current_col_scaling, nCols)
    C.cupdlp_cdot(scaling.rowScale, current_row_scaling, nRows)

    return retcode
end

local function cupdlp_pc_scaling(csc, cost, lower, upper, rhs, scaling)
    local retcode = C.RETCODE_OK
    local nRows = csc.nRows
    local nCols = csc.nCols
    local alpha = scaling.PcAlpha

    local current_col_scaling = C.cupdlp_init_zero_vec(nCols) -- for variable
    local current_row_scaling = C.cupdlp_init_zero_vec(nRows) -- for constraint

    if alpha > 2.0 or alpha < 0.0 then
        -- cupdlp_printf("alpha should be in [0, 2]\n"); exit(1);
        error("alpha should be in [0, 2]")
    end

    if nRows > 0 then
        local colMatBeg, colMatIdx, colMatElem = csc.colMatBeg, csc.colMatIdx, csc.colMatElem
        for i = 0, nCols - 1 do
            for j = colMatBeg[i], colMatBeg[i + 1] - 1 do
                current_col_scaling[i] = current_col_scaling[i] + POWF(ABS(colMatElem[j]), alpha)
            end
            current_col_scaling[i] = SQRTF(POWF(current_col_scaling[i], 1.0 / alpha))
            if current_col_scaling[i] == 0.0 then current_col_scaling[i] = 1.0 end
        end

        for i = 0, colMatBeg[nCols] - 1 do
            current_row_scaling[colMatIdx[i]] = current_row_scaling[colMatIdx[i]] +
                POWF(ABS(colMatElem[i]), 2.0 - alpha)
        end
        for i = 0, nRows - 1 do
            current_row_scaling[i] = SQRTF(POWF(current_row_scaling[i], 1.0 / (2.0 - alpha)))
            if current_row_scaling[i] == 0.0 then current_row_scaling[i] = 1.0 end
        end
    end

    -- apply scaling
    scale_problem(csc, cost, lower, upper, rhs, current_col_scaling, current_row_scaling)

    -- update scaling
    C.cupdlp_cdot(scaling.colScale, current_col_scaling, nCols)
    C.cupdlp_cdot(scaling.rowScale, current_row_scaling, nRows)

    return retcode
end

function C.PDHG_Scale_Data(log_level, csc, ifScaling, scaling, cost, lower, upper, rhs)
    local retcode = C.RETCODE_OK

    if ifScaling ~= 0 then
        if scaling.ifRuizScaling ~= 0 then
            -- CUPDLP_CALL
            if cupdlp_ruiz_scaling(csc, cost, lower, upper, rhs, scaling) ~= C.RETCODE_OK then
                return C.RETCODE_FAILED
            end
            scaling.ifScaled = 1
        end
        if scaling.ifL2Scaling ~= 0 then
            if cupdlp_l2norm_scaling(csc, cost, lower, upper, rhs, scaling) ~= C.RETCODE_OK then
                return C.RETCODE_FAILED
            end
            scaling.ifScaled = 1
        end
        if scaling.ifPcScaling ~= 0 then
            if cupdlp_pc_scaling(csc, cost, lower, upper, rhs, scaling) ~= C.RETCODE_OK then
                return C.RETCODE_FAILED
            end
            scaling.ifScaled = 1
        end
    end

    -- make sure the csr matrix is also scaled
    -- csc2csr(data->csr_matrix, csc);

    return retcode
end

function C.Init_Scaling(log_level, scaling, ncols, nrows, cost, rhs)
    local retcode = C.RETCODE_OK

    scaling.rowScale = nil
    scaling.colScale = nil

    scaling.ifRuizScaling = 1
    scaling.ifL2Scaling = 0
    scaling.ifPcScaling = 1

    -- todo, read these paras
    scaling.RuizTimes = 10
    scaling.RuizNorm = INFINITY
    scaling.PcAlpha = 1.0
    scaling.colScale = C.cupdlp_init_zero_vec(ncols)
    scaling.rowScale = C.cupdlp_init_zero_vec(nrows)

    for iCol = 0, ncols - 1 do scaling.colScale[iCol] = 1.0 end
    for iRow = 0, nrows - 1 do scaling.rowScale[iRow] = 1.0 end

    scaling.dNormCost = C.twoNorm(cost, ncols)
    scaling.dNormRhs = C.twoNorm(rhs, nrows)

    return retcode
end
