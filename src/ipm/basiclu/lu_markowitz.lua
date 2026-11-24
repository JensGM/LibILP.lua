-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_markowitz.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2019 ERGO-Code.
--
-- Search for pivot element with small Markowitz cost. An eligible pivot
-- must be nonzero and satisfy
--
--  (1) abs(piv) >= abstol,
--  (2) abs(piv) >= reltol * max[pivot column].
--
--  From all eligible pivots search for one that minimizes
--
--   mc := (nnz[pivot row] - 1) * (nnz[pivot column] - 1).
--
-- The search is terminated when maxsearch rows or columns with eligible pivots
-- have been searched (if not before). The row and column of the cheapest one
-- found is stored in pivot_row and pivot_col.
--
-- When the active submatrix contains columns with column count = 0, then such a
-- column is chosen immediately and pivot_row = -1 is returned. Otherwise, when
-- the Markowitz search does not find a pivot that is nonzero and >= abstol,
-- then pivot_col = pivot_row = -1 is returned. (The latter cannot happen in the
-- current version of the code because lu_pivot() erases columns of the active
-- submatrix whose maximum absolute value drops below abstol.)
--
-- The Markowitz search is implemented as described in [1].
--
-- [1] U. Suhl, L. Suhl, "Computing Sparse LU Factorizations for Large-Scale
--     Linear Programming Bases", ORSA Journal on Computing (1990)
--
-- The C leaves the search with `goto done`; here a flag `done` breaks out of the loops.
local H = LibILP.highs
local basiclu = H.basiclu

local abs = math.abs
local MIN, fmax = basiclu.MIN, basiclu.fmax
local lu_list_move = basiclu.lu_list_move
local BASICLU_OK = basiclu.BASICLU_OK

function basiclu.lu_markowitz(this)
    local I                 = this.istore
    local X                 = this.xstore
    local m                 = this.m
    local Wbegin            = this.Wbegin
    local Wend              = this.Wend
    local Windex            = this.Windex
    local Wvalue            = this.Wvalue
    local colcount_flink    = this.colcount_flink
    local rowcount_flink    = this.rowcount_flink
    local rowcount_blink    = this.rowcount_blink
    local colmax            = this.col_pivot
    local abstol            = this.abstol
    local reltol            = this.reltol
    local maxsearch         = this.maxsearch
    local search_rows       = this.search_rows
    local nz_start
    if search_rows ~= 0 then
        nz_start = MIN(this.min_colnz, this.min_rownz)
    else
        nz_start = this.min_colnz
    end

    local i, j, where, inext, pivot_row, pivot_col
    local nsearch, cheap, found, min_colnz, min_rownz
    local cmx, x, tol

    -- integers for Markowitz cost must be 64 bit to prevent overflow (doubles are exact here)
    local M = m
    local nz1, nz2, mc, MC

    pivot_row = -1 -- row of best pivot so far
    pivot_col = -1 -- col of best pivot so far
    MC = M * M -- Markowitz cost of best pivot so far
    nsearch = 0 -- count rows/columns searched
    min_colnz = -1 -- minimum col count in active submatrix
    min_rownz = -1 -- minimum row count in active submatrix

    local done = false

    -- If the active submatrix contains empty columns, choose one and return
    -- with pivot_row = -1.
    if I[colcount_flink + m] ~= m then
        pivot_col = I[colcount_flink + m]
        done = true
    end

    local nz = nz_start
    while not done and nz <= m do
        -- Search columns with nz nonzeros.
        j = I[colcount_flink + m + nz]
        while j < m do
            if min_colnz == -1 then
                min_colnz = nz
            end
            cmx = X[colmax + j]
            if not (cmx == 0 or cmx < abstol) then
                tol = fmax(abstol, reltol * cmx)
                for pos = I[Wbegin + j], I[Wend + j] - 1 do
                    x = abs(Wvalue[pos])
                    if not (x == 0 or x < tol) then
                        i = Windex[pos]
                        nz1 = nz
                        nz2 = I[Wend + m + i] - I[Wbegin + m + i]
                        mc = (nz1 - 1) * (nz2 - 1)
                        if mc < MC then
                            MC = mc
                            pivot_row = i
                            pivot_col = j
                            if search_rows ~= 0 and MC <= (nz1 - 1) * (nz1 - 1) then
                                done = true
                                break
                            end
                        end
                    end
                end
                if done then break end
                -- We have seen at least one eligible pivot in column j.
                nsearch = nsearch + 1
                if nsearch >= maxsearch then
                    done = true
                    break
                end
            end
            j = I[colcount_flink + j]
        end
        if done then break end

        if search_rows ~= 0 then
            -- Search rows with nz nonzeros.
            i = I[rowcount_flink + m + nz]
            while i < m do
                if min_rownz == -1 then
                    min_rownz = nz
                end
                -- rowcount_flink[i] might be changed below, so keep a copy
                inext = I[rowcount_flink + i]
                cheap = false -- row has entries with Markowitz cost < MC?
                found = false -- eligible pivot found?
                for pos = I[Wbegin + m + i], I[Wend + m + i] - 1 do
                    j = Windex[pos]
                    nz1 = nz
                    nz2 = I[Wend + j] - I[Wbegin + j]
                    mc = (nz1 - 1) * (nz2 - 1)
                    if mc < MC then
                        cheap = true
                        cmx = X[colmax + j]
                        if not (cmx == 0 or cmx < abstol) then
                            -- find position of pivot in column file
                            where = I[Wbegin + j]
                            while Windex[where] ~= i do where = where + 1 end
                            x = abs(Wvalue[where])
                            if x >= abstol and x >= reltol * cmx then
                                found = true
                                MC = mc
                                pivot_row = i
                                pivot_col = j
                                if MC <= nz1 * (nz1 - 1) then
                                    done = true
                                    break
                                end
                            end
                        end
                    end
                end
                if done then break end
                -- If row i has cheap entries but none of them is numerically
                -- acceptable, then don't search the row again until updated.
                if cheap and not found then
                    lu_list_move(i, m + 1, I, rowcount_flink, I, rowcount_blink, m, nil)
                else
                    nsearch = nsearch + 1
                    if nsearch >= maxsearch then
                        done = true
                        break
                    end
                end
                i = inext
            end
        end
        nz = nz + 1
    end

    -- done:
    this.pivot_row = pivot_row
    this.pivot_col = pivot_col
    this.nsearch_pivot = this.nsearch_pivot + nsearch
    if min_colnz >= 0 then
        this.min_colnz = min_colnz
    end
    if min_rownz >= 0 then
        this.min_rownz = min_rownz
    end
    return BASICLU_OK
end
