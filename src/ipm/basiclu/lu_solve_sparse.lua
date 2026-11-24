-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_solve_sparse.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
--   nlhs = lu_solve_sparse(this, nrhs, irhs, xrhs, ilhs, xlhs, trans)
--
-- irhs, xrhs, ilhs, xlhs are the user's tables (from position 0); `lu_int *p_nlhs` is
-- returned. The workspaces are offsets into istore (I) and xstore (X); pstack, which the C
-- keeps in the double array work1, is in xstore at work1.
local H = LibILP.highs
local basiclu = H.basiclu

local abs = math.abs
local trunc = basiclu.trunc
local lu_solve_symbolic = basiclu.lu_solve_symbolic
local lu_solve_triangular = basiclu.lu_solve_triangular

function basiclu.lu_solve_sparse(this, nrhs, irhs, xrhs, ilhs, xlhs, trans)
    local I             = this.istore
    local X             = this.xstore
    local m             = this.m
    local nforrest      = this.nforrest
    local pivotlen      = this.pivotlen
    local nz_sparse     = trunc(this.sparse_thres * m)
    local droptol       = this.droptol
    local p             = this.p
    local pmap          = this.pmap
    local qmap          = this.qmap
    local eta_row       = this.eta_row
    local pivotcol      = this.pivotcol
    local pivotrow      = this.pivotrow
    local Lbegin        = this.Lbegin
    local Ltbegin       = this.Ltbegin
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
    local marked        = this.marked

    local i, j, n, t, top, pos, ipivot, jpivot, nz, nz_symb, M
    local x
    local p_nlhs

    local Lflops, Uflops, Rflops = 0, 0, 0

    if trans == "t" or trans == "T" then
        -- -----------------------
        -- Solve transposed system
        -- -----------------------

        local pattern_symb = this.iwork1
        local pattern      = this.iwork1 + m
        local work         = this.work0
        local pstack       = this.work1 -- (void *) this->work1

        --
        -- Sparse triangular solve with U'.
        -- Solution scattered into work, indices in pattern[0..nz-1].
        --
        this.marker = this.marker + 1
        M = this.marker
        top = lu_solve_symbolic(m, I, Wbegin, I, Wend, Windex, nrhs, irhs, 0, I, pattern_symb, X, pstack,
            I, marked, M)
        nz_symb = m - top

        for n = 0, nrhs - 1 do
            X[work + irhs[n]] = xrhs[n]
        end
        nz, Uflops = lu_solve_triangular(nz_symb, I, pattern_symb + top, I, Wbegin, I, Wend, Windex, Wvalue,
            X, col_pivot, droptol, X, work, I, pattern, Uflops)

        --
        -- Permute solution into xlhs.
        -- Map pattern from column indices to row indices.
        --
        this.marker = this.marker + 1
        M = this.marker
        for n = 0, nz - 1 do
            j = I[pattern + n]
            i = I[pmap + j]
            I[pattern + n] = i
            xlhs[i] = X[work + j]
            X[work + j] = 0
            I[marked + i] = M
        end

        --
        -- Solve with update etas.
        -- Append fill-in to pattern.
        --
        for t = nforrest - 1, 0, -1 do
            ipivot = I[eta_row + t]
            if xlhs[ipivot] ~= 0 then
                x = xlhs[ipivot]
                for pos = I[Rbegin + t], I[Rbegin + t + 1] - 1 do
                    i = Lindex[pos]
                    if I[marked + i] ~= M then
                        I[marked + i] = M
                        I[pattern + nz] = i
                        nz = nz + 1
                    end
                    xlhs[i] = xlhs[i] - x * Lvalue[pos]
                    Rflops = Rflops + 1
                end
            end
        end

        if nz <= nz_sparse then
            --
            -- Sparse triangular solve with L'.
            -- Solution scattered into xlhs, indices in ilhs[0..nz-1].
            --
            this.marker = this.marker + 1
            M = this.marker
            top = lu_solve_symbolic(m, I, Ltbegin, nil, 0, Lindex, nz, I, pattern, I, pattern_symb, X, pstack,
                I, marked, M)
            nz_symb = m - top

            nz, Lflops = lu_solve_triangular(nz_symb, I, pattern_symb + top, I, Ltbegin, nil, 0, Lindex, Lvalue,
                nil, 0, droptol, xlhs, 0, ilhs, 0, Lflops)
            p_nlhs = nz
        else
            --
            -- Sequential triangular solve with L'.
            -- Solution scattered into xlhs, indices in ilhs[0..nz-1].
            --
            nz = 0
            for k = m - 1, 0, -1 do
                ipivot = I[p + k]
                if xlhs[ipivot] ~= 0 then
                    x = xlhs[ipivot]
                    pos = I[Ltbegin_p + k]
                    i = Lindex[pos]
                    while i >= 0 do
                        xlhs[i] = xlhs[i] - x * Lvalue[pos]
                        Lflops = Lflops + 1
                        pos = pos + 1
                        i = Lindex[pos]
                    end
                    if abs(x) > droptol then
                        ilhs[nz] = ipivot
                        nz = nz + 1
                    else
                        xlhs[ipivot] = 0.0
                    end
                end
            end
            p_nlhs = nz
        end
    else
        -- --------------------
        -- Solve forward system
        -- --------------------

        local pattern_symb = this.iwork1
        local pattern      = this.iwork1 + m
        local work         = this.work0
        local pstack       = this.work1 -- (void *) this->work1

        --
        -- Sparse triangular solve with L.
        -- Solution scattered into work, indices in pattern[0..nz-1].
        --
        this.marker = this.marker + 1
        M = this.marker
        top = lu_solve_symbolic(m, I, Lbegin, nil, 0, Lindex, nrhs, irhs, 0, I, pattern_symb, X, pstack,
            I, marked, M)
        nz_symb = m - top

        for n = 0, nrhs - 1 do
            X[work + irhs[n]] = xrhs[n]
        end
        nz, Lflops = lu_solve_triangular(nz_symb, I, pattern_symb + top, I, Lbegin, nil, 0, Lindex, Lvalue,
            nil, 0, droptol, X, work, I, pattern, Lflops)

        -- unmark cancellation
        if nz < nz_symb then
            t = top
            n = 0
            while n < nz do
                i = I[pattern_symb + t]
                if i == I[pattern + n] then
                    n = n + 1
                else
                    I[marked + i] = I[marked + i] - 1
                end
                t = t + 1
            end
            while t < m do
                I[marked + I[pattern_symb + t]] = I[marked + I[pattern_symb + t]] - 1
                t = t + 1
            end
        end

        --
        -- Solve with update etas.
        -- Append fill-in to pattern.
        --
        pos = I[Rbegin + 0]
        for t = 0, nforrest - 1 do
            ipivot = I[eta_row + t]
            x = 0.0
            local pend = I[Rbegin + t + 1]
            while pos < pend do
                x = x + X[work + Lindex[pos]] * Lvalue[pos]
                pos = pos + 1
            end
            X[work + ipivot] = X[work + ipivot] - x
            if x ~= 0 and I[marked + ipivot] ~= M then
                I[marked + ipivot] = M
                I[pattern + nz] = ipivot
                nz = nz + 1
            end
        end
        Rflops = Rflops + I[Rbegin + nforrest] - I[Rbegin + 0]

        if nz <= nz_sparse then
            --
            -- Sparse triangular solve with U.
            -- Solution scattered into work, indices in ilhs[0..nz-1].
            --
            this.marker = this.marker + 1
            M = this.marker
            top = lu_solve_symbolic(m, I, Ubegin, nil, 0, Uindex, nz, I, pattern, I, pattern_symb, X, pstack,
                I, marked, M)
            nz_symb = m - top

            nz, Uflops = lu_solve_triangular(nz_symb, I, pattern_symb + top, I, Ubegin, nil, 0, Uindex, Uvalue,
                X, row_pivot, droptol, X, work, ilhs, 0, Uflops)

            --
            -- Permute solution into xlhs.
            -- Map pattern from row indices to column indices.
            --
            for n = 0, nz - 1 do
                i = ilhs[n]
                j = I[qmap + i]
                ilhs[n] = j
                xlhs[j] = X[work + i]
                X[work + i] = 0
            end
        else
            --
            -- Sequential triangular solve with U.
            -- Solution computed in work and permuted into xlhs.
            -- Pattern (in column indices) stored in ilhs[0..nz-1].
            --
            nz = 0
            for k = pivotlen - 1, 0, -1 do
                ipivot = I[pivotrow + k]
                jpivot = I[pivotcol + k]
                if X[work + ipivot] ~= 0 then
                    x = X[work + ipivot] / X[row_pivot + ipivot]
                    X[work + ipivot] = 0.0
                    pos = I[Ubegin + ipivot]
                    i = Uindex[pos]
                    while i >= 0 do
                        X[work + i] = X[work + i] - x * Uvalue[pos]
                        Uflops = Uflops + 1
                        pos = pos + 1
                        i = Uindex[pos]
                    end
                    if abs(x) > droptol then
                        ilhs[nz] = jpivot
                        nz = nz + 1
                        xlhs[jpivot] = x
                    end
                end
            end
        end
        p_nlhs = nz
    end

    this.Lflops = this.Lflops + Lflops
    this.Uflops = this.Uflops + Uflops
    this.Rflops = this.Rflops + Rflops
    this.update_cost_numer = this.update_cost_numer + Rflops
    return p_nlhs
end
