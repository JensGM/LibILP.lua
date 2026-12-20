-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/basiclu_update.c and basiclu_update.h, HiGHS 1.16.0.
-- MIT licence. BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
--   status = basiclu.basiclu_update(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx, xtbl)
--
-- Replace the column given by the last transposed basiclu_solve_for_update by the column of the
-- last forward one. xtbl (a number) is only used to report xstore[BASICLU_PIVOT_ERROR].
-- Described in full in basiclu_update.h.
local H = LibILP.highs
local basiclu = H.basiclu

local lu_load, lu_save = basiclu.lu_load, basiclu.lu_save
local lu_update = basiclu.lu_update

function basiclu.basiclu_update(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx, xtbl)
    local this = {}
    local status

    status = lu_load(this, istore, xstore, Li, Lx, Ui, Ux, Wi, Wx)
    if status ~= basiclu.BASICLU_OK then
        return status
    end

    if not (Li and Lx and Ui and Ux and Wi and Wx) then
        status = basiclu.BASICLU_ERROR_argument_missing
    elseif this.nupdate < 0 or this.ftran_for_update < 0 or this.btran_for_update < 0 then
        status = basiclu.BASICLU_ERROR_invalid_call
    else
        status = lu_update(this, xtbl)
    end
    return lu_save(this, istore, xstore, status)
end
