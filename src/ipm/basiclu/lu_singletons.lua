-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_singletons.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- Build initial triangular factors
--
-- singleton_cols and singleton_rows take istore (I) and xstore (X) once, and their pointers
-- into them as offsets: Btp, Up, Lp, pinv, qinv, iset, queue into I, col_pivot into X. The other
-- pointers are user arrays, passed as tables.
local H = LibILP.highs
local basiclu = H.basiclu

local abs = math.abs
local bxor = bit.bxor
local luTime = basiclu.luTime
local BASICLU_OK = basiclu.BASICLU_OK
local BASICLU_REALLOCATE = basiclu.BASICLU_REALLOCATE
local BASICLU_ERROR_invalid_argument = basiclu.BASICLU_ERROR_invalid_argument
local BASICLU_WARNING_timeout = basiclu.BASICLU_WARNING_timeout

--
-- singleton_cols()
--
-- The method successively removes singleton cols from an active submatrix.
-- The active submatrix is composed of columns j for which qinv[j] < 0 and
-- rows i for which pinv[i] < 0. When removing a singleton column and its
-- associated row generates new singleton columns, these are appended to a
-- queue. The method stops when the active submatrix has no more singleton
-- columns.
--
-- For each active column j iset[j] is the XOR of row indices in the column
-- in the active submatrix. For a singleton column, this is its single row
-- index. The technique is due to J. Gilbert and described in [1], ex 3.7.
--
-- For each eliminated column its associated row is stored in U without the
-- pivot element. The pivot elements are stored in col_pivot. For each
-- eliminated pivot an empty column is appended to L.
--
-- Pivot elements which are zero or less than abstol, and empty columns in
-- the active submatrix are not eliminated. In these cases the matrix is
-- numerically or structurally singular and the bump factorization handles
-- it. (We want singularities at the end of the pivot sequence.)
--
-- [1] T. Davis, "Direct methods for sparse linear systems"
--
local function singleton_cols(m, Bbegin, Bend, Bi, Bx, I, X, Btp, Bti, Btx, Up, Ui, Ux, Lp, Li, Lx,
                              col_pivot, pinv, qinv, iset, queue, rank, abstol)
    local i, j, j2, nz, pos, put, end_, tail
    local rk = rank
    local piv

    -- Build index sets and initialize queue.
    tail = 0
    for j = 0, m - 1 do
        if I[qinv + j] < 0 then
            nz = Bend[j] - Bbegin[j]
            i = 0
            for pos = Bbegin[j], Bend[j] - 1 do
                i = bxor(i, Bi[pos]) -- put row into set j
            end
            I[iset + j] = i
            I[qinv + j] = -nz - 1 -- use as nonzero counter
            if nz == 1 then
                I[queue + tail] = j
                tail = tail + 1
            end
        end
    end

    -- Eliminate singleton columns.
    put = I[Up + rank]
    local front = 0
    while front < tail do
        j = I[queue + front]
        -- (the C `continue`s are the `skip` flag)
        local skip = I[qinv + j] == -1 -- empty column in active submatrix
        if not skip then
            i = I[iset + j]
            end_ = I[Btp + i + 1]
            pos = I[Btp + i]
            while Bti[pos] ~= j do pos = pos + 1 end -- find pivot
            piv = Btx[pos]
            skip = piv == 0 or abs(piv) < abstol -- skip singularity
        end
        if not skip then
            -- Eliminate pivot.
            I[qinv + j] = rank
            I[pinv + i] = rank
            for pos = I[Btp + i], end_ - 1 do
                j2 = Bti[pos]
                if I[qinv + j2] < 0 then
                    -- test is mandatory because the initial active submatrix may
                    -- not be the entire matrix (rows eliminated before)
                    Ui[put] = j2
                    Ux[put] = Btx[pos]
                    put = put + 1
                    I[iset + j2] = bxor(I[iset + j2], i) -- remove i from set j2
                    I[qinv + j2] = I[qinv + j2] + 1
                    if I[qinv + j2] == -2 then
                        I[queue + tail] = j2 -- new singleton
                        tail = tail + 1
                    end
                end
            end
            I[Up + rank + 1] = put
            X[col_pivot + j] = piv
            rank = rank + 1
        end
        front = front + 1
    end

    -- Put empty columns into L.
    pos = I[Lp + rk]
    while rk < rank do
        Li[pos] = -1
        pos = pos + 1
        I[Lp + rk + 1] = pos
        rk = rk + 1
    end
    return rank
end

--
-- singleton_rows()
--
-- Analogous singleton_cols except that for each singleton row the
-- associated column is stored in L and divided by the pivot element. The
-- pivot element is stored in col_pivot.
--
local function singleton_rows(m, Bbegin, Bend, Bi, Bx, I, X, Btp, Bti, Btx, Up, Ui, Ux, Lp, Li, Lx,
                              col_pivot, pinv, qinv, iset, queue, rank, abstol)
    local i, j, i2, nz, pos, put, end_, tail
    local rk = rank
    local piv

    -- Build index sets and initialize queue.
    tail = 0
    for i = 0, m - 1 do
        if I[pinv + i] < 0 then
            nz = I[Btp + i + 1] - I[Btp + i]
            j = 0
            for pos = I[Btp + i], I[Btp + i + 1] - 1 do
                j = bxor(j, Bti[pos]) -- put column into set i
            end
            I[iset + i] = j
            I[pinv + i] = -nz - 1 -- use as nonzero counter
            if nz == 1 then
                I[queue + tail] = i
                tail = tail + 1
            end
        end
    end

    -- Eliminate singleton rows.
    put = I[Lp + rank]
    local front = 0
    while front < tail do
        i = I[queue + front]
        -- (the C `continue`s are the `skip` flag)
        local skip = I[pinv + i] == -1 -- empty column in active submatrix
        if not skip then
            j = I[iset + i]
            end_ = Bend[j]
            pos = Bbegin[j]
            while Bi[pos] ~= i do pos = pos + 1 end -- find pivot
            piv = Bx[pos]
            skip = piv == 0 or abs(piv) < abstol -- skip singularity
        end
        if not skip then
            -- Eliminate pivot.
            I[qinv + j] = rank
            I[pinv + i] = rank
            for pos = Bbegin[j], end_ - 1 do
                i2 = Bi[pos]
                if I[pinv + i2] < 0 then
                    -- test is mandatory because the initial active submatrix may
                    -- not be the entire matrix (columns eliminated before)
                    Li[put] = i2
                    Lx[put] = Bx[pos] / piv
                    put = put + 1
                    I[iset + i2] = bxor(I[iset + i2], j) -- remove j from set i2
                    I[pinv + i2] = I[pinv + i2] + 1
                    if I[pinv + i2] == -2 then
                        I[queue + tail] = i2 -- new singleton
                        tail = tail + 1
                    end
                end
            end
            Li[put] = -1 -- terminate column
            put = put + 1
            I[Lp + rank + 1] = put
            X[col_pivot + j] = piv
            rank = rank + 1
        end
        front = front + 1
    end

    -- Put empty rows into U.
    pos = I[Up + rk]
    while rk < rank do
        I[Up + rk + 1] = pos
        rk = rk + 1
    end

    return rank
end

--
-- lu_singletons()
--
-- Initialize the data structures which store the LU factors during
-- factorization and eliminate pivots with Markowitz cost zero.
--
-- During factorization the inverse pivot sequence is recorded in pinv, qinv:
--
--   pinv[i] >=  0   if row i was pivot row in stage pinv[i]
--   pinv[i] == -1   if row i has not been pivot row yet
--   qinv[j] >=  0   if col j was pivot col in stage qinv[j]
--   qinv[j] == -1   if col j has not been pivot col yet
--
-- The lower triangular factor is composed columnwise in Lindex, Lvalue.
-- The upper triangular factor is composed rowwise in Uindex, Uvalue.
-- After rank steps of factorization:
--
--   Lbegin_p[rank] is the next unused position in Lindex, Lvalue.
--
--   Lindex[Lbegin_p[k]..], Lvalue[Lbegin_p[k]..] for 0 <= k < rank
--   stores the column of L computed in stage k without the unit diagonal.
--   The column is terminated by a negative index.
--
--   Ubegin[rank] is the next unused position in Uindex, Uvalue.
--
--   Uindex[Ubegin[k]..Ubegin[k+1]-1], Uvalue[Ubegin[k]..Ubegin[k+1]-1]
--   stores the row of U computed in stage k without the pivot element.
--
-- lu_singletons() does rank >= 0 steps of factorization until no singletons are
-- left. We can either eliminate singleton columns before singleton rows or vice
-- versa. When nzbias >= 0, then eliminate singleton columns first to keep L
-- sparse. Otherwise eliminate singleton rows first. The resulting permutations
-- P, Q (stored in inverse form) make PBQ' of the form
--
--          \uuuuuuuuuuuuuuuuuuuuuuu
--           \u                    u
--            \u                   u
--             \u                  u
--              \u                 u
--  PBQ' =       \uuuuuuu__________u               singleton columns before
--                \     |          |               singleton rows
--                l\    |          |
--                ll\   |          |
--                l l\  |   BUMP   |
--                l  l\ |          |
--                lllll\|__________|
--
--          \
--          l\
--          ll\
--          l l\
--          l  l\
--          l   l\       __________
--  PBQ' =  l    l\uuuuu|          |               singleton rows before
--          l    l \u  u|          |               singleton columns
--          l    l  \u u|          |
--          l    l   \uu|   BUMP   |
--          l    l    \u|          |
--          llllll     \|__________|
--
-- Off-diagonals from singleton columns (u) are stored in U, off-diagonals from
-- singleton rows (l) are stored in L and divided by the diagonal. Diagonals (\)
-- are stored in col_pivot.
--
-- Do not pivot on elements which are zero or less than abstol in magnitude.
-- When such pivots occur, the row/column remains in the active submatrix and
-- the bump factorization will detect the singularity.
--
-- Return:
--
--  BASICLU_REALLOCATE              less than nnz(B) memory in L, U or W
--  BASICLU_ERROR_invalid_argument  matrix B is invalid (negative number of
--                                  entries in column, index out of range,
--                                  duplicates)
--  BASICLU_OK
--
function basiclu.lu_singletons(this, Bbegin, Bend, Bi, Bx)
    local m         = this.m
    local Lmem      = this.Lmem
    local Umem      = this.Umem
    local Wmem      = this.Wmem
    local abstol    = this.abstol
    local nzbias    = this.nzbias
    local istore    = this.istore
    local xstore    = this.xstore
    local pinv      = this.pinv
    local qinv      = this.qinv
    local Lbegin_p  = this.Lbegin_p
    local Ubegin    = this.Ubegin
    local col_pivot = this.col_pivot
    local Lindex    = this.Lindex
    local Lvalue    = this.Lvalue
    local Uindex    = this.Uindex
    local Uvalue    = this.Uvalue
    local iwork1    = this.iwork1
    local iwork2    = iwork1 + m

    local Btp       = this.Wbegin -- build B rowwise in W
    local Bti       = this.Windex
    local Btx       = this.Wvalue

    local i, put, rank, Bnz, ok

    -- --------------------------------
    -- Check matrix and build transpose
    -- --------------------------------

    -- Check pointers and count nnz(B).
    Bnz = 0
    ok = true
    local j = 0
    while j < m and ok do
        if Bend[j] < Bbegin[j] then
            ok = false
        else
            Bnz = Bnz + Bend[j] - Bbegin[j]
        end
        j = j + 1
    end
    if not ok then
        return BASICLU_ERROR_invalid_argument
    end

    -- Check if sufficient memory in L, U, W.
    ok = true
    if Lmem < Bnz then this.addmemL = Bnz - Lmem; ok = false end
    if Umem < Bnz then this.addmemU = Bnz - Umem; ok = false end
    if Wmem < Bnz then this.addmemW = Bnz - Wmem; ok = false end
    if not ok then
        return BASICLU_REALLOCATE
    end

    -- Count nz per row, check indices.
    for k = 0, m - 1 do istore[iwork1 + k] = 0 end -- row counts
    ok = true
    j = 0
    while j < m and ok do
        local pos = Bbegin[j]
        while pos < Bend[j] and ok do
            i = Bi[pos]
            if i < 0 or i >= m then
                ok = false
            else
                istore[iwork1 + i] = istore[iwork1 + i] + 1
            end
            pos = pos + 1
        end
        j = j + 1
    end
    if not ok then
        return BASICLU_ERROR_invalid_argument
    end

    -- Pack matrix rowwise, check for duplicates.
    put = 0
    for i = 0, m - 1 do -- set row pointers
        istore[Btp + i] = put
        put = put + istore[iwork1 + i]
        istore[iwork1 + i] = istore[Btp + i]
    end
    istore[Btp + m] = put
    ok = true
    for j = 0, m - 1 do -- fill rows
        for pos = Bbegin[j], Bend[j] - 1 do
            i = Bi[pos]
            put = istore[iwork1 + i]
            istore[iwork1 + i] = put + 1
            Bti[put] = j
            Btx[put] = Bx[pos]
            if put > istore[Btp + i] and Bti[put - 1] == j then
                ok = false
            end
        end
    end
    if not ok then
        return BASICLU_ERROR_invalid_argument
    end

    -- ----------------
    -- Pivot singletons
    -- ----------------

    -- No pivot rows or pivot columns so far.
    for i = 0, m - 1 do
        istore[pinv + i] = -1
    end
    for j = 0, m - 1 do
        istore[qinv + j] = -1
    end

    if nzbias >= 0 then -- put more in U
        rank = 0
        istore[Ubegin + 0] = rank
        istore[Lbegin_p + 0] = rank

        rank = singleton_cols(m, Bbegin, Bend, Bi, Bx, istore, xstore, Btp, Bti, Btx,
            Ubegin, Uindex, Uvalue, Lbegin_p, Lindex, Lvalue,
            col_pivot, pinv, qinv, iwork1, iwork2, rank, abstol)

        rank = singleton_rows(m, Bbegin, Bend, Bi, Bx, istore, xstore, Btp, Bti, Btx,
            Ubegin, Uindex, Uvalue, Lbegin_p, Lindex, Lvalue,
            col_pivot, pinv, qinv, iwork1, iwork2, rank, abstol)
    else -- put more in L
        rank = 0
        istore[Ubegin + 0] = rank
        istore[Lbegin_p + 0] = rank

        rank = singleton_rows(m, Bbegin, Bend, Bi, Bx, istore, xstore, Btp, Bti, Btx,
            Ubegin, Uindex, Uvalue, Lbegin_p, Lindex, Lvalue,
            col_pivot, pinv, qinv, iwork1, iwork2, rank, abstol)

        rank = singleton_cols(m, Bbegin, Bend, Bi, Bx, istore, xstore, Btp, Bti, Btx,
            Ubegin, Uindex, Uvalue, Lbegin_p, Lindex, Lvalue,
            col_pivot, pinv, qinv, iwork1, iwork2, rank, abstol)
    end

    -- pinv, qinv were used as nonzero counters. Reset to -1 if not pivoted.
    for i = 0, m - 1 do
        if istore[pinv + i] < 0 then
            istore[pinv + i] = -1
        end
    end
    for j = 0, m - 1 do
        if istore[qinv + j] < 0 then
            istore[qinv + j] = -1
        end
    end

    if luTime() - this.basiclu_time_start > this.basiclu_time_limit then return BASICLU_WARNING_timeout end
    this.matrix_nz = Bnz
    this.rank = rank
    return BASICLU_OK
end
