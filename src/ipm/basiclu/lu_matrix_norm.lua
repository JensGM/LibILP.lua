-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_matrix_norm.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- Computes the 1-norm and infinity-norm of the matrix that was freshly
-- factorized. Unit cols inserted by the factorization are handled implicitly.
local H = LibILP.highs
local basiclu = H.basiclu

local abs = math.abs
local fmax = basiclu.fmax

function basiclu.lu_matrix_norm(this, Bbegin, Bend, Bi, Bx)
    local I         = this.istore
    local X         = this.xstore
    local m         = this.m
    local rank      = this.rank
    local pivotcol  = this.pivotcol
    local pivotrow  = this.pivotrow
    local rowsum    = this.work1
    local ipivot, jpivot
    local onenorm, infnorm, colsum

    for i = 0, m - 1 do X[rowsum + i] = 0 end
    onenorm = 0
    infnorm = 0
    for k = 0, rank - 1 do
        jpivot = I[pivotcol + k]
        colsum = 0
        for pos = Bbegin[jpivot], Bend[jpivot] - 1 do
            colsum = colsum + abs(Bx[pos])
            X[rowsum + Bi[pos]] = X[rowsum + Bi[pos]] + abs(Bx[pos])
        end
        onenorm = fmax(onenorm, colsum)
    end
    for k = rank, m - 1 do
        ipivot = I[pivotrow + k]
        X[rowsum + ipivot] = X[rowsum + ipivot] + 1
        onenorm = fmax(onenorm, 1)
    end
    for i = 0, m - 1 do infnorm = fmax(infnorm, X[rowsum + i]) end

    this.onenorm = onenorm
    this.infnorm = infnorm
end
