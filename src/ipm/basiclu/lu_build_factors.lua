-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_build_factors.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- Build rowwise and columnwise form of L and U
--
--   BASICLU maintains the factorization in the form
--
--     B = L * R^1 * R^2 * ... * R^{nforrest} * U,
--
--   where L[p,p] is unit lower triangular and U[pivotrow,pivotcol] is upper
--   triangular. After refactorization nforrest = 0 and p and pivotrow hold the
--   same permutation. pivotrow and pivotcol are modified by updates, p is not.
--
--   The permutations are stored as follows:
--   ---------------------------------------
--
--     p[0..m-1] is a vector.
--
--     pivotrow[0..pivotlen-1],
--     pivotcol[0..pivotlen-1]
--
--       are vectors of length m <= pivotlen < 2*m which may contain duplicate
--       indices. For each index its last occurrence is its position in the pivot
--       sequence, see lu_garbage_perm().
--
--     pmap[0..m-1],
--     qmap[0..m-1]
--
--       are vectors such that i = pmap[j] and j = qmap[i] when element (i,j) of
--       U is pivot element.
--
--   The matrix L is stored as follows:
--   ----------------------------------
--
--     Lindex[0..Lnz+m-1],
--     Lvalue[0..Lnz+m-1]
--
--       hold L columnwise without the unit diagonal. Each column is terminated
--       by index -1. Row indices are row indices of B.
--
--     Lbegin[i]       points to the first element in column i.
--     Lbegin_p[k]     points to the first element in column p[k].
--
--     Lindex[Lnz+m..2*(Lnz+m)-1],
--     Lvalue[Lnz+m..2*(Lnz+m)-1]
--
--       hold L rowwise without the unit diagonal. Each row is terminated
--       by index -1. Column indices are such that column i holds the elimination
--       factors from the pivot step in which row i was pivot row.
--
--     Ltbegin[i]      points to the first element in row i.
--     Ltbegin_p[k]    points to the first element in row p[k].
--
--   The matrices R^k are stored as follows:
--   ---------------------------------------
--
--     Lindex[Rbegin[k]..Rbegin[k+1]-1],
--     Lvalue[Rbegin[k]..Rbegin[k+1]-1]
--
--       hold the nontrivial column of R^k without the unit diagonal.
--       Row indices are row indices of B. Rbegin[0] is one past the last
--       element of the L storage.
--
--     eta_row[k]
--
--       holds the row index of the diagonal element of the nontrivial column
--       of R^k. These are row indices of B.
--
--   The matrix U is stored as follows:
--   ----------------------------------
--
--     Uindex[1..Unz+m],
--     Uvalue[1..Unz+m]
--
--       hold U columnwise without the pivot elements. Each column is terminated
--       by index -1. Row indices are row indices of B. Updates will introduce
--       gaps into the data structure.
--
--       Uindex[0] stores index -1. All empty columns (ie. column in U with no
--       off-diagonal elements) are stored in Uindex[0]. For each empty column
--       the length of the data structure decreases by 1.
--
--     Ubegin[i]       points to the first element in column qmap[i].
--
--     Windex[..],
--     Wvalue[..]
--
--       hold U rowwise without the pivot elements. Column indices are column
--       indices of B. The rows are stored in a dynamic file structure with gaps
--       between them and out of order.
--
--     Wbegin[j]       points to the first element in row pmap[j].
--     Wend[j]         points to one past the last element in row pmap[j].
--     Wflink, Wblink  double linked list of rows in memory order.
--
--     col_pivot[0..m-1],
--     row_pivot[0..m-1]
--
--       hold the pivot elements by column and by row index.
local H = LibILP.highs
local basiclu = H.basiclu

local abs = math.abs
local trunc, fmax, fmin = basiclu.trunc, basiclu.fmax, basiclu.fmin
local luTime = basiclu.luTime
local lu_list_move = basiclu.lu_list_move
local lu_file_empty = basiclu.lu_file_empty
local BASICLU_OK = basiclu.BASICLU_OK
local BASICLU_REALLOCATE = basiclu.BASICLU_REALLOCATE
local BASICLU_WARNING_timeout = basiclu.BASICLU_WARNING_timeout

--
-- lu_build_factors() - build data structures for L, R, U and permutations
--
-- Return:
--
--  BASICLU_REALLOCATE  require more memory in L, U, and/or W
--  BASICLU_OK
--
function basiclu.lu_build_factors(this)
    local I                 = this.istore
    local X                 = this.xstore
    local m                 = this.m
    local rank              = this.rank
    local Lmem              = this.Lmem
    local Umem              = this.Umem
    local Wmem              = this.Wmem
    local pad               = this.pad
    local stretch           = this.stretch
    local pinv              = this.pinv
    local qinv              = this.qinv
    local pmap              = this.pmap -- shares memory with pinv
    local qmap              = this.qmap -- shares memory with qinv
    local pivotcol          = this.pivotcol
    local pivotrow          = this.pivotrow
    local Lbegin            = this.Lbegin
    local Lbegin_p          = this.Lbegin_p
    local Ltbegin           = this.Ltbegin
    local Ltbegin_p         = this.Ltbegin_p
    local Ubegin            = this.Ubegin
    local Rbegin            = this.Rbegin
    local Wbegin            = this.Wbegin
    local Wend              = this.Wend
    local Wflink            = this.Wflink
    local Wblink            = this.Wblink
    local col_pivot         = this.col_pivot
    local row_pivot         = this.row_pivot
    local Lindex            = this.Lindex
    local Lvalue            = this.Lvalue
    local Uindex            = this.Uindex
    local Uvalue            = this.Uvalue
    local Windex            = this.Windex
    local Wvalue            = this.Wvalue
    local iwork1            = this.iwork1

    local i, j, ipivot, jpivot, lrank, nz, Lnz, Unz, need, put, get
    local pivot, min_pivot, max_pivot
    local status = BASICLU_OK

    --
    -- So far L is stored columnwise in Lindex, Lvalue and U stored rowwise
    -- in Uindex, Uvalue. The factorization has computed rank columns of L
    -- and rank rows of U. If rank < m, then the columns which have not been
    -- pivotal will be removed from U.
    --
    Lnz = I[Lbegin_p + rank]
    Lnz = Lnz - rank -- because each column is terminated by -1
    Unz = I[Ubegin + rank] -- might be decreased when rank < m

    --
    -- Calculate memory and reallocate. The rowwise and columnwise storage of
    -- L both need space for Lnz nonzeros + m terminators. The same for the
    -- columnwise storage of U except that Uindex[0] = -1 is reserved to
    -- accommodate pointers to empty columns. In the rowwise storage of U each
    -- row with nz nonzeros is padded by stretch*nz + pad elements.
    --
    need = 2 * (Lnz + m)
    if Lmem < need then
        this.addmemL = need - Lmem
        status = BASICLU_REALLOCATE
    end
    need = Unz + m + 1
    if Umem < need then
        this.addmemU = need - Umem
        status = BASICLU_REALLOCATE
    end
    need = trunc(Unz + stretch * Unz + m * pad)
    if Wmem < need then
        this.addmemW = need - Wmem
        status = BASICLU_REALLOCATE
    end
    if status ~= BASICLU_OK then
        return status
    end

    -- ------------------
    -- Build permutations
    -- ------------------

    --
    -- Append columns/rows which have not been pivotal to the end of the
    -- pivot sequence. Build pivotrow, pivotcol as inverse of pinv, qinv.
    --
    lrank = rank
    for i = 0, m - 1 do
        if I[pinv + i] < 0 then
            I[pinv + i] = lrank
            lrank = lrank + 1
        end
        I[pivotrow + I[pinv + i]] = i
    end
    lrank = rank
    for j = 0, m - 1 do
        if I[qinv + j] < 0 then
            I[qinv + j] = lrank
            lrank = lrank + 1
        end
        I[pivotcol + I[qinv + j]] = j
    end

    -- Dependent columns get unit pivot elements.
    for k = rank, m - 1 do
        X[col_pivot + I[pivotcol + k]] = 1.0
    end

    -- -----------------------
    -- Lower triangular factor
    -- -----------------------

    --
    -- L columnwise. If rank < m, then complete with unit columns (no
    -- off-diagonals, so nothing to store here).
    --
    put = I[Lbegin_p + rank]
    for k = rank, m - 1 do
        Lindex[put] = -1
        put = put + 1
        I[Lbegin_p + k + 1] = put
    end
    for i = 0, m - 1 do
        I[Lbegin + i] = I[Lbegin_p + I[pinv + i]]
    end

    --
    -- L rowwise.
    --
    for k = 0, m - 1 do I[iwork1 + k] = 0 end -- row counts
    for get = 0, Lnz + m - 1 do
        i = Lindex[get]
        if i >= 0 then
            I[iwork1 + i] = I[iwork1 + i] + 1
        end
    end
    put = Lnz + m -- L rowwise starts here
    for k = 0, m - 1 do
        i = I[pivotrow + k]
        I[Ltbegin_p + k] = put
        I[Ltbegin + i] = put
        put = put + I[iwork1 + i]
        Lindex[put] = -1 -- terminate row
        put = put + 1
        I[iwork1 + i] = I[Ltbegin_p + k]
    end
    for k = 0, m - 1 do -- fill rows
        ipivot = I[pivotrow + k]
        get = I[Lbegin_p + k]
        i = Lindex[get]
        while i >= 0 do
            put = I[iwork1 + i] -- put into row i
            I[iwork1 + i] = put + 1
            Lindex[put] = ipivot
            Lvalue[put] = Lvalue[get]
            get = get + 1
            i = Lindex[get]
        end
    end

    I[Rbegin + 0] = 2 * (Lnz + m) -- beginning of update etas

    -- -----------------------
    -- Upper triangular factor
    -- -----------------------

    --
    -- U rowwise.
    --
    lu_file_empty(m, I, Wbegin, I, Wend, I, Wflink, I, Wblink, Wmem)
    for k = 0, m - 1 do I[iwork1 + k] = 0 end -- column counts
    put = 0

    --
    -- Use separate loops for full rank and rank deficient factorizations. In
    -- the first case no elements are removed from U, so skip the test.
    --
    if rank == m then
        for k = 0, m - 1 do
            jpivot = I[pivotcol + k]
            I[Wbegin + jpivot] = put
            nz = 0
            for pos = I[Ubegin + k], I[Ubegin + k + 1] - 1 do
                j = Uindex[pos]
                Windex[put] = j
                Wvalue[put] = Uvalue[pos]
                put = put + 1
                I[iwork1 + j] = I[iwork1 + j] + 1
                nz = nz + 1
            end
            I[Wend + jpivot] = put
            put = trunc(put + (stretch * nz + pad))
            lu_list_move(jpivot, 0, I, Wflink, I, Wblink, m, nil)
        end
    else
        Unz = 0 -- actual number of nonzeros
        for k = 0, rank - 1 do
            jpivot = I[pivotcol + k]
            I[Wbegin + jpivot] = put
            nz = 0
            for pos = I[Ubegin + k], I[Ubegin + k + 1] - 1 do
                j = Uindex[pos]
                if I[qinv + j] < rank then
                    Windex[put] = j
                    Wvalue[put] = Uvalue[pos]
                    put = put + 1
                    I[iwork1 + j] = I[iwork1 + j] + 1
                    nz = nz + 1
                end
            end
            I[Wend + jpivot] = put
            put = trunc(put + (stretch * nz + pad))
            lu_list_move(jpivot, 0, I, Wflink, I, Wblink, m, nil)
            Unz = Unz + nz
        end
        for k = rank, m - 1 do
            jpivot = I[pivotcol + k]
            I[Wbegin + jpivot] = put
            I[Wend + jpivot] = put
            put = put + pad
            lu_list_move(jpivot, 0, I, Wflink, I, Wblink, m, nil)
        end
    end
    I[Wbegin + m] = put -- beginning of free space

    --
    -- U columnwise.
    --
    Uindex[0] = -1
    put = 1
    for k = 0, m - 1 do -- set column pointers
        j = I[pivotcol + k]
        i = I[pivotrow + k]
        nz = I[iwork1 + j]
        if nz == 0 then
            I[Ubegin + i] = 0 -- empty columns all in position 0
        else
            I[Ubegin + i] = put
            put = put + nz
            Uindex[put] = -1 -- terminate column
            put = put + 1
        end
        I[iwork1 + j] = I[Ubegin + i]
    end
    I[Ubegin + m] = put
    for k = 0, m - 1 do -- fill columns
        jpivot = I[pivotcol + k]
        i = I[pivotrow + k]
        for pos = I[Wbegin + jpivot], I[Wend + jpivot] - 1 do
            j = Windex[pos]
            put = I[iwork1 + j]
            I[iwork1 + j] = put + 1
            Uindex[put] = i
            Uvalue[put] = Wvalue[pos]
        end
    end

    -- --------------------
    -- Build pivot sequence
    -- --------------------

    -- Build row-column mappings, overwriting pinv, qinv.
    for k = 0, m - 1 do
        i = I[pivotrow + k]
        j = I[pivotcol + k]
        I[pmap + j] = i
        I[qmap + i] = j
    end

    -- Build pivots by row index.
    max_pivot = 0.0
    min_pivot = math.huge
    for i = 0, m - 1 do
        X[row_pivot + i] = X[col_pivot + I[qmap + i]]
        pivot = abs(X[row_pivot + i])
        max_pivot = fmax(pivot, max_pivot)
        min_pivot = fmin(pivot, min_pivot)
    end

    local p = this.p
    for k = 0, m - 1 do I[p + k] = I[pivotrow + k] end -- memcpy(this->p, pivotrow, m*sizeof(lu_int))

    this.min_pivot = min_pivot
    this.max_pivot = max_pivot
    this.pivotlen = m
    this.Lnz = Lnz
    this.Unz = Unz
    this.Rnz = 0
    if luTime() - this.basiclu_time_start > this.basiclu_time_limit then return BASICLU_WARNING_timeout end
    return status
end
