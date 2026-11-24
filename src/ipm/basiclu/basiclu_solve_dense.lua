-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/basiclu_solve_dense.c and basiclu_solve_dense.h,
-- HiGHS 1.16.0. MIT licence. BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
--   status = basiclu.basiclu_solve_dense(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx, rhs, lhs, trans)
--
-- Solve B x = rhs (trans any other string) or B' x = rhs (trans "t" or "T") with the current
-- factorization; rhs[0..m-1] is read, lhs[0..m-1] is written (both the caller's tables, may be
-- the same table). Described in full in basiclu_solve_dense.h.
local H = LibILP.highs
local basiclu = H.basiclu

local lu_load, lu_save = basiclu.lu_load, basiclu.lu_save
local lu_solve_dense = basiclu.lu_solve_dense

function basiclu.basiclu_solve_dense(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx, rhs, lhs, trans)
    local this = {}
    local status

    status = lu_load(this, istore, xstore, Li, Lx, Ui, Ux, Wi, Wx)
    if status ~= basiclu.BASICLU_OK then
        return status
    end

    if not (Li and Lx and Ui and Ux and Wi and Wx and rhs and lhs) then
        status = basiclu.BASICLU_ERROR_argument_missing
    elseif this.nupdate < 0 then
        status = basiclu.BASICLU_ERROR_invalid_call
    else
        lu_solve_dense(this, rhs, lhs, trans)
    end

    return lu_save(this, istore, xstore, status)
end
