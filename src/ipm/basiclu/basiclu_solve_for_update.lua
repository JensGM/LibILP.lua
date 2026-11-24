-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/basiclu_solve_for_update.c and basiclu_solve_for_update.h,
-- HiGHS 1.16.0. MIT licence. BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
--   status, nzlhs = basiclu.basiclu_solve_for_update(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx,
--                                                    nzrhs, irhs, xrhs, ilhs, lhs, trans)
--
-- Prepare an update. Forward ("N", any string but "t"/"T"): the column to be inserted is
-- irhs[0..nzrhs-1], xrhs[0..nzrhs-1]. Transposed ("t"/"T"): the column to be replaced is
-- irhs[0]; nzrhs and xrhs are not read and xrhs may be nil.
-- `lu_int *p_nzlhs` is not an argument: the solution is computed when ilhs and lhs are both
-- given (lhs zero on entry; the solution scattered into it, its pattern in ilhs[0..nzlhs-1]),
-- and then nzlhs is returned after the status; with ilhs or lhs nil only the update is prepared
-- and nzlhs is nil (where the C leaves *p_nzlhs unchanged). Described in full in
-- basiclu_solve_for_update.h.
local H = LibILP.highs
local basiclu = H.basiclu

local lu_load, lu_save = basiclu.lu_load, basiclu.lu_save
local lu_solve_for_update = basiclu.lu_solve_for_update

function basiclu.basiclu_solve_for_update(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx, nzrhs, irhs, xrhs, ilhs,
                                          lhs, trans)
    local this = {}
    local status, ok
    local nzlhs

    status = lu_load(this, istore, xstore, Li, Lx, Ui, Ux, Wi, Wx)
    if status ~= basiclu.BASICLU_OK then
        return status
    end

    if not (Li and Lx and Ui and Ux and Wi and Wx and irhs) then
        status = basiclu.BASICLU_ERROR_argument_missing
    elseif trans ~= "t" and trans ~= "T" and not xrhs then
        status = basiclu.BASICLU_ERROR_argument_missing
    elseif this.nupdate < 0 then
        status = basiclu.BASICLU_ERROR_invalid_call
    elseif this.nforrest == this.m then
        status = basiclu.BASICLU_ERROR_maximum_updates
    else
        -- check RHS indices
        if trans == "t" or trans == "T" then
            ok = irhs[0] >= 0 and irhs[0] < this.m
        else
            ok = nzrhs >= 0 and nzrhs <= this.m
            local n = 0
            while n < nzrhs and ok do
                ok = ok and irhs[n] >= 0 and irhs[n] < this.m
                n = n + 1
            end
        end
        if not ok then
            status = basiclu.BASICLU_ERROR_invalid_argument
        end
    end

    if status == basiclu.BASICLU_OK then
        -- may request reallocation
        status, nzlhs = lu_solve_for_update(this, nzrhs, irhs, xrhs, ilhs, lhs, trans)
    end

    return lu_save(this, istore, xstore, status), nzlhs
end
