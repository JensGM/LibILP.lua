-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/basiclu_get_factors.c and basiclu_get_factors.h,
-- HiGHS 1.16.0. MIT licence. BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
--   status = basiclu.basiclu_get_factors(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx,
--                                        rowperm, colperm, Lcolptr, Lrowidx, Lvalue_,
--                                        Ucolptr, Urowidx, Uvalue_)
--
-- After a fresh factorization (no updates) fill rowperm[0..m-1], colperm[0..m-1] (each may be
-- nil), L (Lcolptr[0..m], Lrowidx, Lvalue_ of length Lnz+m, unit diagonal first in each
-- column) and U (Ucolptr[0..m], Urowidx, Uvalue_ of length Unz+m, pivot last in each column)
-- such that B[rowperm,colperm] = L*U; L and U are skipped when any of their arrays is nil.
-- The arrays are the caller's tables, filled in place. Described in full in
-- basiclu_get_factors.h.
local H = LibILP.highs
local basiclu = H.basiclu

local lu_load, lu_save = basiclu.lu_load, basiclu.lu_save
local BASICLU_OK = basiclu.BASICLU_OK
local BASICLU_ERROR_invalid_call = basiclu.BASICLU_ERROR_invalid_call

function basiclu.basiclu_get_factors(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx, rowperm, colperm,
                                     Lcolptr, Lrowidx, Lvalue_, Ucolptr, Urowidx, Uvalue_)
    local this = {}
    local m, status

    status = lu_load(this, istore, xstore, Li, Lx, Ui, Ux, Wi, Wx)
    if status ~= BASICLU_OK then
        return status
    end
    if this.nupdate ~= 0 then
        status = BASICLU_ERROR_invalid_call
        return lu_save(this, istore, xstore, status)
    end
    m = this.m
    local I = istore
    local X = xstore

    if rowperm then
        for k = 0, m - 1 do rowperm[k] = I[this.pivotrow + k] end
    end
    if colperm then
        for k = 0, m - 1 do colperm[k] = I[this.pivotcol + k] end
    end

    if Lcolptr and Lrowidx and Lvalue_ then
        local Lbegin_p  = this.Lbegin_p
        local Ltbegin_p = this.Ltbegin_p
        local Lindex    = this.Lindex
        local Lvalue    = this.Lvalue
        local p         = this.p
        local colptr    = this.iwork1 -- size m workspace
        local i, put, pos

        --
        -- L[:,k] will hold the elimination factors from the k-th pivot step.
        -- First set the column pointers and store the unit diagonal elements
        -- at the front of each column. Then scatter each row of L' into the
        -- columnwise L so that the row indices become sorted.
        --
        put = 0
        for k = 0, m - 1 do
            Lcolptr[k] = put
            Lrowidx[put] = k
            Lvalue_[put] = 1.0
            put = put + 1
            I[colptr + I[p + k]] = put -- next free position in column
            put = put + I[Lbegin_p + k + 1] - I[Lbegin_p + k] - 1
            -- subtract 1 because internal storage uses (-1) terminators
        end
        Lcolptr[m] = put

        for k = 0, m - 1 do
            pos = I[Ltbegin_p + k]
            i = Lindex[pos]
            while i >= 0 do
                put = I[colptr + i]
                I[colptr + i] = put + 1
                Lrowidx[put] = k
                Lvalue_[put] = Lvalue[pos]
                pos = pos + 1
                i = Lindex[pos]
            end
        end
    end

    if Ucolptr and Urowidx and Uvalue_ then
        local Wbegin    = this.Wbegin
        local Wend      = this.Wend
        local Windex    = this.Windex
        local Wvalue    = this.Wvalue
        local col_pivot = this.col_pivot
        local pivotcol  = this.pivotcol
        local colptr    = this.iwork1 -- size m workspace
        local j, put

        --
        -- U[:,k] will hold the column of B from the k-th pivot step.
        -- First set the column pointers and store the pivot element at the end
        -- of each column. Then scatter each row of U' into the columnwise U so
        -- that the row indices become sorted.
        --
        for k = 0, m - 1 do I[colptr + k] = 0 end -- column counts
        for j = 0, m - 1 do
            for pos = I[Wbegin + j], I[Wend + j] - 1 do
                I[colptr + Windex[pos]] = I[colptr + Windex[pos]] + 1
            end
        end
        put = 0
        for k = 0, m - 1 do -- set column pointers
            j = I[pivotcol + k]
            Ucolptr[k] = put
            put = put + I[colptr + j]
            I[colptr + j] = Ucolptr[k] -- next free position in column
            Urowidx[put] = k
            Uvalue_[put] = X[col_pivot + j]
            put = put + 1
        end
        Ucolptr[m] = put
        for k = 0, m - 1 do -- scatter row k
            j = I[pivotcol + k]
            for pos = I[Wbegin + j], I[Wend + j] - 1 do
                put = I[colptr + Windex[pos]]
                I[colptr + Windex[pos]] = put + 1
                Urowidx[put] = k
                Uvalue_[put] = Wvalue[pos]
            end
        end
    end

    return BASICLU_OK
end
