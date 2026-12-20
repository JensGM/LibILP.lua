-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/basiclu_solve_sparse.c and basiclu_solve_sparse.h,
-- HiGHS 1.16.0. MIT licence. BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
--   status, nzlhs = basiclu.basiclu_solve_sparse(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx,
--                                                nzrhs, irhs, xrhs, ilhs, lhs, trans)
--
-- Solve with the sparse right-hand side irhs[0..nzrhs-1], xrhs[0..nzrhs-1]. lhs[0..m-1] must be
-- zero on entry and holds the solution on return, its pattern in ilhs[0..nzlhs-1].
-- `lu_int *p_nzlhs` is not an argument: nzlhs is returned after the status (nil when the solve
-- did not run). Described in full in basiclu_solve_sparse.h.
local H = LibILP.highs
local basiclu = H.basiclu

local lu_load, lu_save = basiclu.lu_load, basiclu.lu_save
local lu_solve_sparse = basiclu.lu_solve_sparse

function basiclu.basiclu_solve_sparse(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx, nzrhs, irhs, xrhs, ilhs, lhs,
                                      trans)
    local this = {}
    local status, ok
    local nzlhs

    status = lu_load(this, istore, xstore, Li, Lx, Ui, Ux, Wi, Wx)
    if status ~= basiclu.BASICLU_OK then
        return status
    end

    -- (p_nzlhs, a return value here, is never missing)
    if not (Li and Lx and Ui and Ux and Wi and Wx and irhs and xrhs and ilhs and lhs) then
        status = basiclu.BASICLU_ERROR_argument_missing
    elseif this.nupdate < 0 then
        status = basiclu.BASICLU_ERROR_invalid_call
    else
        -- check RHS indices
        ok = nzrhs >= 0 and nzrhs <= this.m
        local n = 0
        while n < nzrhs and ok do
            ok = ok and irhs[n] >= 0 and irhs[n] < this.m
            n = n + 1
        end
        if not ok then
            status = basiclu.BASICLU_ERROR_invalid_argument
        end
    end

    if status == basiclu.BASICLU_OK then
        nzlhs = lu_solve_sparse(this, nzrhs, irhs, xrhs, ilhs, lhs, trans)
    end

    return lu_save(this, istore, xstore, status), nzlhs
end
