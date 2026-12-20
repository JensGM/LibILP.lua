-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_solve_dense.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- rhs and lhs are the user's tables (from position 0); trans is a string.
local H = LibILP.highs
local basiclu = H.basiclu

local lu_garbage_perm = basiclu.lu_garbage_perm

function basiclu.lu_solve_dense(this, rhs, lhs, trans)
    local I             = this.istore
    local X             = this.xstore
    local m             = this.m
    local nforrest      = this.nforrest
    local p             = this.p
    local eta_row       = this.eta_row
    local pivotcol      = this.pivotcol
    local pivotrow      = this.pivotrow
    local Lbegin_p      = this.Lbegin_p
    local Ltbegin_p     = this.Ltbegin_p
    local Ubegin        = this.Ubegin
    local Rbegin        = this.Rbegin
    local Wbegin        = this.Wbegin
    local Wend          = this.Wend
    local col_pivot     = this.col_pivot
    local row_pivot     = this.row_pivot
    local Lindex        = this.Lindex
    local Lvalue        = this.Lvalue
    local Uindex        = this.Uindex
    local Uvalue        = this.Uvalue
    local Windex        = this.Windex
    local Wvalue        = this.Wvalue
    local work1         = this.work1

    local i, ipivot, jpivot, pos
    local x

    lu_garbage_perm(this)

    if trans == "t" or trans == "T" then
        -- -----------------------
        -- Solve transposed system
        -- -----------------------

        for k = 0, m - 1 do X[work1 + k] = rhs[k] end -- memcpy(work1, rhs, m*sizeof(double))

        -- Solve with U'.
        for k = 0, m - 1 do
            jpivot = I[pivotcol + k]
            ipivot = I[pivotrow + k]
            x = X[work1 + jpivot] / X[col_pivot + jpivot]
            for pos2 = I[Wbegin + jpivot], I[Wend + jpivot] - 1 do
                X[work1 + Windex[pos2]] = X[work1 + Windex[pos2]] - x * Wvalue[pos2]
            end
            lhs[ipivot] = x
        end

        -- Solve with update ETAs backwards.
        for t = nforrest - 1, 0, -1 do
            ipivot = I[eta_row + t]
            x = lhs[ipivot]
            for pos2 = I[Rbegin + t], I[Rbegin + t + 1] - 1 do
                i = Lindex[pos2]
                lhs[i] = lhs[i] - x * Lvalue[pos2]
            end
        end

        -- Solve with L'.
        for k = m - 1, 0, -1 do
            x = 0.0
            pos = I[Lbegin_p + k]
            i = Lindex[pos]
            while i >= 0 do
                x = x + lhs[i] * Lvalue[pos]
                pos = pos + 1
                i = Lindex[pos]
            end
            lhs[I[p + k]] = lhs[I[p + k]] - x
        end
    else
        -- --------------------
        -- Solve forward system
        -- --------------------

        for k = 0, m - 1 do X[work1 + k] = rhs[k] end -- memcpy(work1, rhs, m*sizeof(double))

        -- Solve with L.
        for k = 0, m - 1 do
            x = 0.0
            pos = I[Ltbegin_p + k]
            i = Lindex[pos]
            while i >= 0 do
                x = x + X[work1 + i] * Lvalue[pos]
                pos = pos + 1
                i = Lindex[pos]
            end
            X[work1 + I[p + k]] = X[work1 + I[p + k]] - x
        end

        -- Solve with update ETAs.
        pos = I[Rbegin + 0]
        for t = 0, nforrest - 1 do
            ipivot = I[eta_row + t]
            x = 0.0
            local pend = I[Rbegin + t + 1]
            while pos < pend do
                x = x + X[work1 + Lindex[pos]] * Lvalue[pos]
                pos = pos + 1
            end
            X[work1 + ipivot] = X[work1 + ipivot] - x
        end

        -- Solve with U.
        for k = m - 1, 0, -1 do
            jpivot = I[pivotcol + k]
            ipivot = I[pivotrow + k]
            x = X[work1 + ipivot] / X[row_pivot + ipivot]
            pos = I[Ubegin + ipivot]
            i = Uindex[pos]
            while i >= 0 do
                X[work1 + i] = X[work1 + i] - x * Uvalue[pos]
                pos = pos + 1
                i = Uindex[pos]
            end
            lhs[jpivot] = x
        end
    end
end
