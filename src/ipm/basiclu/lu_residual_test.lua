-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_residual_test.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- Stability test of fresh LU factorization based on relative residual.
local H = LibILP.highs
local basiclu = H.basiclu

local abs = math.abs
local fmax = basiclu.fmax
local lu_matrix_norm = basiclu.lu_matrix_norm

-- x is xstore and the vector starts at offset x0
local function lu_onenorm(m, X, x0)
    local d = 0
    for i = 0, m - 1 do
        d = d + abs(X[x0 + i])
    end
    return d
end

function basiclu.lu_residual_test(this, Bbegin, Bend, Bi, Bx)
    local I             = this.istore
    local X             = this.xstore
    local m             = this.m
    local rank          = this.rank
    local p             = this.p
    local pivotcol      = this.pivotcol
    local pivotrow      = this.pivotrow
    local Lbegin_p      = this.Lbegin_p
    local Ltbegin_p     = this.Ltbegin_p
    local Ubegin        = this.Ubegin
    local row_pivot     = this.row_pivot
    local Lindex        = this.Lindex
    local Lvalue        = this.Lvalue
    local Uindex        = this.Uindex
    local Uvalue        = this.Uvalue
    local rhs           = this.work0
    local lhs           = this.work1

    local i, ipivot, jpivot, pos
    local norm_ftran, norm_ftran_res, norm_btran, norm_btran_res, d

    -- ---------------------------------
    -- Residual Test with Forward System
    -- ---------------------------------

    -- Compute lhs = L\rhs and build rhs on-the-fly.
    for k = 0, m - 1 do
        d = 0.0
        pos = I[Ltbegin_p + k]
        i = Lindex[pos]
        while i >= 0 do
            d = d + X[lhs + i] * Lvalue[pos]
            pos = pos + 1
            i = Lindex[pos]
        end
        ipivot = I[p + k]
        X[rhs + ipivot] = d <= 0.0 and 1.0 or -1.0
        X[lhs + ipivot] = X[rhs + ipivot] - d
    end

    -- Overwrite lhs by U\lhs.
    for k = m - 1, 0, -1 do
        ipivot = I[pivotrow + k]
        d = X[lhs + ipivot] / X[row_pivot + ipivot]
        X[lhs + ipivot] = d
        pos = I[Ubegin + ipivot]
        i = Uindex[pos]
        while i >= 0 do
            X[lhs + i] = X[lhs + i] - d * Uvalue[pos]
            pos = pos + 1
            i = Uindex[pos]
        end
    end

    -- Overwrite rhs by the residual rhs-B*lhs.
    for k = 0, rank - 1 do
        ipivot = I[pivotrow + k]
        jpivot = I[pivotcol + k]
        d = X[lhs + ipivot]
        for pos2 = Bbegin[jpivot], Bend[jpivot] - 1 do
            X[rhs + Bi[pos2]] = X[rhs + Bi[pos2]] - d * Bx[pos2]
        end
    end
    for k = rank, m - 1 do
        ipivot = I[pivotrow + k]
        X[rhs + ipivot] = X[rhs + ipivot] - X[lhs + ipivot]
    end
    norm_ftran = lu_onenorm(m, X, lhs)
    norm_ftran_res = lu_onenorm(m, X, rhs)

    -- ----------------------------------
    -- Residual Test with Backward System
    -- ----------------------------------

    -- Compute lhs = U'\rhs and build rhs on-the-fly.
    for k = 0, m - 1 do
        ipivot = I[pivotrow + k]
        d = 0.0
        pos = I[Ubegin + ipivot]
        i = Uindex[pos]
        while i >= 0 do
            d = d + X[lhs + i] * Uvalue[pos]
            pos = pos + 1
            i = Uindex[pos]
        end
        X[rhs + ipivot] = d <= 0.0 and 1.0 or -1.0
        X[lhs + ipivot] = (X[rhs + ipivot] - d) / X[row_pivot + ipivot]
    end

    -- Overwrite lhs by L'\lhs.
    for k = m - 1, 0, -1 do
        d = 0.0
        pos = I[Lbegin_p + k]
        i = Lindex[pos]
        while i >= 0 do
            d = d + X[lhs + i] * Lvalue[pos]
            pos = pos + 1
            i = Lindex[pos]
        end
        X[lhs + I[p + k]] = X[lhs + I[p + k]] - d
    end

    -- Overwrite rhs by the residual rhs-B'*lhs.
    for k = 0, rank - 1 do
        ipivot = I[pivotrow + k]
        jpivot = I[pivotcol + k]
        d = 0.0
        for pos2 = Bbegin[jpivot], Bend[jpivot] - 1 do
            d = d + X[lhs + Bi[pos2]] * Bx[pos2]
        end
        X[rhs + ipivot] = X[rhs + ipivot] - d
    end
    for k = rank, m - 1 do
        ipivot = I[pivotrow + k]
        X[rhs + ipivot] = X[rhs + ipivot] - X[lhs + ipivot]
    end
    norm_btran = lu_onenorm(m, X, lhs)
    norm_btran_res = lu_onenorm(m, X, rhs)

    -- --------
    -- Finalize
    -- --------

    lu_matrix_norm(this, Bbegin, Bend, Bi, Bx)
    this.residual_test = fmax(norm_ftran_res / (m + this.onenorm * norm_ftran),
                              norm_btran_res / (m + this.infnorm * norm_btran))

    -- reset workspace
    for i = 0, m - 1 do X[rhs + i] = 0 end
end
