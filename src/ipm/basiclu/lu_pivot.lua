-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_pivot.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2019 ERGO-Code.
--
-- Pivot elimination from active submatrix
--
-- lu_pivot() is the only routine callable from extern. It branches out the
-- implementation of the pivot operation. The pivot operation removes row
-- this->pivot_row and column this->pivot_col from the active submatrix and
-- applies a rank-1 update to the remaining active submatrix. It updates the
-- row and column counts and the column maxima.
--
-- Each pivot elimination adds one column to L and one row to U. On entry
-- Lbegin_p[rank] and Ubegin[rank] must point to the next position in Lindex,
-- Lvalue respectively Uindex, Uvalue. On return the column in L is terminated
-- by index -1 and Lbegin_p[rank+1] and Ubegin[rank+1] point to the next free
-- position.
--
-- The routines check if memory is sufficient and request reallocation before
-- manipulating data structures otherwise.
--
-- Updating the columns of the active submatrix is implemented like in the
-- Coin-OR code Clp (J. Forrest) by compressing unmodified entries and then
-- appending the entries updated or filled-in by the pivot column. Compared
-- to the technique from the Suhl/Suhl paper, this method often produces
-- sparser factors. I assume the reason is tie breaking in the Markowitz
-- search and that in Forrest's method updated elements are moved to the end
-- of the column (and likewise for rows).
--
-- In the port: I is istore and X is xstore; the pointers into them are offsets (basiclu.lua).
-- lu_pivot_small keeps its 64-bit masks of cancelled rows, which the C stores in the memory of
-- row_pivot as int64_t, in two tables of this file (the low and the high 32 bits), since a
-- double holds only 53 bits; row_pivot is not otherwise used during the factorisation.
local H = LibILP.highs
local basiclu = H.basiclu

local abs = math.abs
local band, bor, lshift = bit.band, bit.bor, bit.lshift
local trunc = basiclu.trunc
local lu_iswap, lu_fswap = basiclu.lu_iswap, basiclu.lu_fswap
local lu_list_move, lu_list_remove = basiclu.lu_list_move, basiclu.lu_list_remove
local lu_file_compress, lu_file_reappend = basiclu.lu_file_compress, basiclu.lu_file_reappend
local BASICLU_OK = basiclu.BASICLU_OK
local BASICLU_REALLOCATE = basiclu.BASICLU_REALLOCATE

--
-- MAXROW_SMALL is the maximum number of off-diagonal elements in the pivot
-- column handled by lu_pivot_small(). lu_pivot_small() uses int64_t integers
-- for bit masking. Since each row to be updated requires one bit, the routine
-- can handle pivot operations for up to 64 rows (excluding pivot row).
--
-- Since int64_t is optional in the C99 standard, using it limits portability
-- of the code. However, using a fixed threshold to switch between
-- lu_pivot_small() and lu_pivot_any() guarantees identical pivot operations
-- on all architectures. If int64_t does not exist, then the user can adapt it
-- by hand and is aware of it.
--
local MAXROW_SMALL = 64

-- the int64_t masks of lu_pivot_small: cancelled[col_number] is
-- cancelled_lo[col_number] (bits 0..31) and cancelled_hi[col_number] (bits 32..63)
local cancelled_lo, cancelled_hi = {}, {}

-- ==========================================================================
--   lu_pivot_any
-- ==========================================================================

local function lu_pivot_any(this)
    local I                 = this.istore
    local X                 = this.xstore
    local m                 = this.m
    local rank              = this.rank
    local droptol           = this.droptol
    local pad               = this.pad
    local stretch           = this.stretch
    local pivot_col         = this.pivot_col
    local pivot_row         = this.pivot_row
    local colcount_flink    = this.colcount_flink
    local colcount_blink    = this.colcount_blink
    local rowcount_flink    = this.rowcount_flink
    local rowcount_blink    = this.rowcount_blink
    local colmax            = this.col_pivot
    local Lbegin_p          = this.Lbegin_p
    local Ubegin            = this.Ubegin
    local Wbegin            = this.Wbegin
    local Wend              = this.Wend
    local Wflink            = this.Wflink
    local Wblink            = this.Wblink
    local Lindex            = this.Lindex
    local Lvalue            = this.Lvalue
    local Uindex            = this.Uindex
    local Uvalue            = this.Uvalue
    local Windex            = this.Windex
    local Wvalue            = this.Wvalue
    local marked            = this.iwork0
    local work              = this.work0

    local cbeg = I[Wbegin + pivot_col] -- changed by file compression
    local cend = I[Wend + pivot_col]
    local rbeg = I[Wbegin + m + pivot_row]
    local rend = I[Wend + m + pivot_row]
    local cnz1 = cend - cbeg - 1 -- nz in pivot column except pivot
    local rnz1 = rend - rbeg - 1 -- nz in pivot row except pivot

    local i, j, pos1, put, Uput, where, nz, wi
    local grow, room, found, position
    local pivot, a, x, cmx, xrj, wx

    --
    -- Check if room is available in W. At most each updated row and each
    -- updated column will be reappended and filled-in with rnz1 respectively
    -- cnz1 elements. Move pivot to the front of pivot row and pivot column.
    --
    grow = 0
    where = -1
    for pos = cbeg, cend - 1 do
        i = Windex[pos]
        if i == pivot_row then
            where = pos
        else
            nz = I[Wend + m + i] - I[Wbegin + m + i]
            grow = trunc(grow + (nz + rnz1 + stretch * (nz + rnz1) + pad))
        end
    end
    lu_iswap(Windex, cbeg, where)
    lu_fswap(Wvalue, cbeg, where)
    pivot = Wvalue[cbeg]
    where = -1
    for rpos = rbeg, rend - 1 do
        j = Windex[rpos]
        if j == pivot_col then
            where = rpos
        else
            nz = I[Wend + j] - I[Wbegin + j]
            grow = trunc(grow + (nz + cnz1 + stretch * (nz + cnz1) + pad))
        end
    end
    lu_iswap(Windex, rbeg, where)
    room = I[Wend + 2 * m] - I[Wbegin + 2 * m]
    if grow > room then
        lu_file_compress(2 * m, I, Wbegin, I, Wend, I, Wflink, Windex, Wvalue, stretch, pad)
        cbeg = I[Wbegin + pivot_col]
        cend = I[Wend + pivot_col]
        rbeg = I[Wbegin + m + pivot_row]
        rend = I[Wend + m + pivot_row]
        room = I[Wend + 2 * m] - I[Wbegin + 2 * m]
        this.ngarbage = this.ngarbage + 1
    end
    if grow > room then
        this.addmemW = grow - room
        return BASICLU_REALLOCATE
    end

    -- get pointer to U
    Uput = I[Ubegin + rank]

    -- ----------------------------------------------------------------------
    -- Column file update
    -- ----------------------------------------------------------------------

    -- For each row i to be updated set marked[i] > 0 to its position
    -- in the (packed) pivot column.
    position = 1
    for pos = cbeg + 1, cend - 1 do
        i = Windex[pos]
        I[marked + i] = position
        position = position + 1
    end

    wi = cbeg -- wi = Windex + cbeg
    wx = cbeg -- wx = Wvalue + cbeg
    for rpos = rbeg + 1, rend - 1 do
        j = Windex[rpos]
        cmx = 0.0 -- column maximum

        -- Compress unmodified column entries. Store entries to be updated
        -- in workspace. Move pivot row entry to the front of column.
        where = -1
        pos1 = I[Wbegin + j]
        put = pos1
        for pos = pos1, I[Wend + j] - 1 do
            i = Windex[pos]
            position = I[marked + i]
            if position > 0 then
                X[work + position] = Wvalue[pos]
            else
                if i == pivot_row then
                    where = put
                else
                    x = abs(Wvalue[pos])
                    if x > cmx then cmx = x end
                end
                Windex[put] = Windex[pos]
                Wvalue[put] = Wvalue[pos]
                put = put + 1
            end
        end
        I[Wend + j] = put
        lu_iswap(Windex, pos1, where)
        lu_fswap(Wvalue, pos1, where)
        xrj = Wvalue[pos1] -- pivot row entry

        -- Reappend column if no room for update.
        room = I[Wbegin + I[Wflink + j]] - put
        if room < cnz1 then
            nz = I[Wend + j] - I[Wbegin + j]
            room = trunc(cnz1 + stretch * (nz + cnz1) + pad)
            lu_file_reappend(j, 2 * m, I, Wbegin, I, Wend, I, Wflink, I, Wblink, Windex, Wvalue, room)
            put = I[Wend + j]
            this.nexpand = this.nexpand + 1
        end

        -- Compute update in workspace and append to column.
        a = xrj / pivot
        for pos = 1, cnz1 do
            X[work + pos] = X[work + pos] - a * Wvalue[wx + pos]
        end
        for pos = 1, cnz1 do
            Windex[put] = Windex[wi + pos]
            Wvalue[put] = X[work + pos]
            put = put + 1
            x = abs(X[work + pos])
            if x > cmx then cmx = x end
            X[work + pos] = 0.0
        end
        I[Wend + j] = put

        -- Write pivot row entry to U and remove from file.
        if abs(xrj) > droptol then
            Uindex[Uput] = j
            Uvalue[Uput] = xrj
            Uput = Uput + 1
        end
        I[Wbegin + j] = I[Wbegin + j] + 1

        -- Move column to new list and update min_colnz.
        nz = I[Wend + j] - I[Wbegin + j]
        this.min_colnz = lu_list_move(j, nz, I, colcount_flink, I, colcount_blink, m, this.min_colnz)

        X[colmax + j] = cmx
    end
    for pos = cbeg + 1, cend - 1 do
        I[marked + Windex[pos]] = 0
    end

    -- ----------------------------------------------------------------------
    -- Row file update
    -- ----------------------------------------------------------------------

    for rpos = rbeg, rend - 1 do
        I[marked + Windex[rpos]] = 1
    end

    for pos = cbeg + 1, cend - 1 do
        i = Windex[pos]

        -- Compress unmodified row entries (not marked). Remove
        -- overlap with pivot row, including pivot column entry.
        found = 0
        put = I[Wbegin + m + i]
        for rpos = I[Wbegin + m + i], I[Wend + m + i] - 1 do
            j = Windex[rpos]
            if j == pivot_col then
                found = 1
            end
            if I[marked + j] == 0 then
                Windex[put] = j
                put = put + 1
            end
        end
        I[Wend + m + i] = put

        -- Reappend row if no room for update. Append pattern of pivot row.
        room = I[Wbegin + I[Wflink + m + i]] - put
        if room < rnz1 then
            nz = I[Wend + m + i] - I[Wbegin + m + i]
            room = trunc(rnz1 + stretch * (nz + rnz1) + pad)
            lu_file_reappend(m + i, 2 * m, I, Wbegin, I, Wend, I, Wflink, I, Wblink, Windex, Wvalue, room)
            put = I[Wend + m + i]
            this.nexpand = this.nexpand + 1
        end
        for rpos = rbeg + 1, rend - 1 do
            Windex[put] = Windex[rpos]
            put = put + 1
        end
        I[Wend + m + i] = put

        -- Move to new list. The row must be reinserted even if nz are
        -- unchanged since it might have been taken out in Markowitz search.
        nz = I[Wend + m + i] - I[Wbegin + m + i]
        this.min_rownz = lu_list_move(i, nz, I, rowcount_flink, I, rowcount_blink, m, this.min_rownz)
    end
    for rpos = rbeg, rend - 1 do
        I[marked + Windex[rpos]] = 0
    end

    -- Store column in L.
    put = I[Lbegin_p + rank]
    for pos = cbeg + 1, cend - 1 do
        x = Wvalue[pos] / pivot
        if abs(x) > droptol then
            Lindex[put] = Windex[pos]
            Lvalue[put] = x
            put = put + 1
        end
    end
    Lindex[put] = -1 -- terminate column
    put = put + 1
    I[Lbegin_p + rank + 1] = put
    I[Ubegin + rank + 1] = Uput

    --
    -- Cleanup:
    -- store pivot element;
    -- remove pivot column from column file, pivot row from row file;
    -- remove pivot column/row from column/row counts
    --
    X[colmax + pivot_col] = pivot
    I[Wend + pivot_col] = cbeg
    I[Wend + m + pivot_row] = rbeg
    lu_list_remove(I, colcount_flink, I, colcount_blink, pivot_col)
    lu_list_remove(I, rowcount_flink, I, rowcount_blink, pivot_row)

    return BASICLU_OK
end

-- ==========================================================================
--   lu_pivot_small
-- ==========================================================================

local function lu_pivot_small(this)
    local I                 = this.istore
    local X                 = this.xstore
    local m                 = this.m
    local rank              = this.rank
    local droptol           = this.droptol
    local pad               = this.pad
    local stretch           = this.stretch
    local pivot_col         = this.pivot_col
    local pivot_row         = this.pivot_row
    local colcount_flink    = this.colcount_flink
    local colcount_blink    = this.colcount_blink
    local rowcount_flink    = this.rowcount_flink
    local rowcount_blink    = this.rowcount_blink
    local colmax            = this.col_pivot
    local Lbegin_p          = this.Lbegin_p
    local Ubegin            = this.Ubegin
    local Wbegin            = this.Wbegin
    local Wend              = this.Wend
    local Wflink            = this.Wflink
    local Wblink            = this.Wblink
    local Lindex            = this.Lindex
    local Lvalue            = this.Lvalue
    local Uindex            = this.Uindex
    local Uvalue            = this.Uvalue
    local Windex            = this.Windex
    local Wvalue            = this.Wvalue
    local marked            = this.iwork0
    local work              = this.work0
    -- int64_t *cancelled = (void *) this->row_pivot: cancelled_lo, cancelled_hi (see the top)

    local cbeg = I[Wbegin + pivot_col] -- changed by file compression
    local cend = I[Wend + pivot_col]
    local rbeg = I[Wbegin + m + pivot_row]
    local rend = I[Wend + m + pivot_row]
    local cnz1 = cend - cbeg - 1 -- nz in pivot column except pivot
    local rnz1 = rend - rbeg - 1 -- nz in pivot row except pivot

    local i, j, pos1, put, Uput, where, nz, wi
    local grow, room, found, position, col_number
    local pivot, a, x, cmx, xrj, wx
    local mask_lo, mask_hi, bitpos

    --
    -- Check if room is available in W. At most each updated row and each
    -- updated column will be reappended and filled-in with rnz1 respectively
    -- cnz1 elements. Move pivot to the front of pivot row and pivot column.
    --
    grow = 0
    where = -1
    for pos = cbeg, cend - 1 do
        i = Windex[pos]
        if i == pivot_row then
            where = pos
        else
            nz = I[Wend + m + i] - I[Wbegin + m + i]
            grow = trunc(grow + (nz + rnz1 + stretch * (nz + rnz1) + pad))
        end
    end
    lu_iswap(Windex, cbeg, where)
    lu_fswap(Wvalue, cbeg, where)
    pivot = Wvalue[cbeg]
    where = -1
    for rpos = rbeg, rend - 1 do
        j = Windex[rpos]
        if j == pivot_col then
            where = rpos
        else
            nz = I[Wend + j] - I[Wbegin + j]
            grow = trunc(grow + (nz + cnz1 + stretch * (nz + cnz1) + pad))
        end
    end
    lu_iswap(Windex, rbeg, where)
    room = I[Wend + 2 * m] - I[Wbegin + 2 * m]
    if grow > room then
        lu_file_compress(2 * m, I, Wbegin, I, Wend, I, Wflink, Windex, Wvalue, stretch, pad)
        cbeg = I[Wbegin + pivot_col]
        cend = I[Wend + pivot_col]
        rbeg = I[Wbegin + m + pivot_row]
        rend = I[Wend + m + pivot_row]
        room = I[Wend + 2 * m] - I[Wbegin + 2 * m]
        this.ngarbage = this.ngarbage + 1
    end
    if grow > room then
        this.addmemW = grow - room
        return BASICLU_REALLOCATE
    end

    -- get pointer to U
    Uput = I[Ubegin + rank]

    -- ----------------------------------------------------------------------
    -- Column file update
    -- ----------------------------------------------------------------------

    -- For each row i to be updated set marked[i] > 0 to its position
    -- in the (packed) pivot column.
    position = 1
    for pos = cbeg + 1, cend - 1 do
        i = Windex[pos]
        I[marked + i] = position
        position = position + 1
    end

    wi = cbeg -- wi = Windex + cbeg
    wx = cbeg -- wx = Wvalue + cbeg
    col_number = 0 -- mask cancelled[col_number]
    for rpos = rbeg + 1, rend - 1 do
        j = Windex[rpos]
        cmx = 0.0 -- column maximum

        -- Compress unmodified column entries. Store entries to be updated
        -- in workspace. Move pivot row entry to the front of column.
        where = -1
        pos1 = I[Wbegin + j]
        put = pos1
        for pos = pos1, I[Wend + j] - 1 do
            i = Windex[pos]
            position = I[marked + i]
            if position > 0 then
                X[work + position] = Wvalue[pos]
            else
                if i == pivot_row then
                    where = put
                else
                    x = abs(Wvalue[pos])
                    if x > cmx then cmx = x end
                end
                Windex[put] = Windex[pos]
                Wvalue[put] = Wvalue[pos]
                put = put + 1
            end
        end
        I[Wend + j] = put
        lu_iswap(Windex, pos1, where)
        lu_fswap(Wvalue, pos1, where)
        xrj = Wvalue[pos1] -- pivot row entry

        -- Reappend column if no room for update.
        room = I[Wbegin + I[Wflink + j]] - put
        if room < cnz1 then
            nz = I[Wend + j] - I[Wbegin + j]
            room = trunc(cnz1 + stretch * (nz + cnz1) + pad)
            lu_file_reappend(j, 2 * m, I, Wbegin, I, Wend, I, Wflink, I, Wblink, Windex, Wvalue, room)
            put = I[Wend + j]
            this.nexpand = this.nexpand + 1
        end

        -- Compute update in workspace and append to column.
        a = xrj / pivot
        for pos = 1, cnz1 do
            X[work + pos] = X[work + pos] - a * Wvalue[wx + pos]
        end
        mask_lo, mask_hi = 0, 0
        for pos = 1, cnz1 do
            x = abs(X[work + pos])
            if x > droptol then
                Windex[put] = Windex[wi + pos]
                Wvalue[put] = X[work + pos]
                put = put + 1
                if x > cmx then cmx = x end
            else
                -- cancellation in row wi[pos]: mask |= (int64_t) 1 << (pos-1)
                bitpos = pos - 1
                if bitpos < 32 then
                    mask_lo = bor(mask_lo, lshift(1, bitpos))
                else
                    mask_hi = bor(mask_hi, lshift(1, bitpos - 32))
                end
            end
            X[work + pos] = 0.0
        end
        I[Wend + j] = put
        cancelled_lo[col_number] = mask_lo
        cancelled_hi[col_number] = mask_hi

        -- Write pivot row entry to U and remove from file.
        if abs(xrj) > droptol then
            Uindex[Uput] = j
            Uvalue[Uput] = xrj
            Uput = Uput + 1
        end
        I[Wbegin + j] = I[Wbegin + j] + 1

        -- Move column to new list and update min_colnz.
        nz = I[Wend + j] - I[Wbegin + j]
        this.min_colnz = lu_list_move(j, nz, I, colcount_flink, I, colcount_blink, m, this.min_colnz)

        X[colmax + j] = cmx
        col_number = col_number + 1
    end
    for pos = cbeg + 1, cend - 1 do
        I[marked + Windex[pos]] = 0
    end

    -- ----------------------------------------------------------------------
    -- Row file update
    -- ----------------------------------------------------------------------

    for rpos = rbeg, rend - 1 do
        I[marked + Windex[rpos]] = 1
    end

    bitpos = 0 -- mask = 1, shifted left with each row: mask is bit bitpos
    for pos = cbeg + 1, cend - 1 do
        i = Windex[pos]

        -- Compress unmodified row entries (not marked). Remove
        -- overlap with pivot row, including pivot column entry.
        found = 0
        put = I[Wbegin + m + i]
        for rpos = I[Wbegin + m + i], I[Wend + m + i] - 1 do
            j = Windex[rpos]
            if j == pivot_col then
                found = 1
            end
            if I[marked + j] == 0 then
                Windex[put] = j
                put = put + 1
            end
        end
        I[Wend + m + i] = put

        -- Reappend row if no room for update. Append pattern of pivot row.
        room = I[Wbegin + I[Wflink + m + i]] - put
        if room < rnz1 then
            nz = I[Wend + m + i] - I[Wbegin + m + i]
            room = trunc(rnz1 + stretch * (nz + rnz1) + pad)
            lu_file_reappend(m + i, 2 * m, I, Wbegin, I, Wend, I, Wflink, I, Wblink, Windex, Wvalue, room)
            put = I[Wend + m + i]
            this.nexpand = this.nexpand + 1
        end

        col_number = 0
        if bitpos < 32 then
            local mask = lshift(1, bitpos)
            for rpos = rbeg + 1, rend - 1 do
                if band(cancelled_lo[col_number], mask) == 0 then
                    Windex[put] = Windex[rpos]
                    put = put + 1
                end
                col_number = col_number + 1
            end
        else
            local mask = lshift(1, bitpos - 32)
            for rpos = rbeg + 1, rend - 1 do
                if band(cancelled_hi[col_number], mask) == 0 then
                    Windex[put] = Windex[rpos]
                    put = put + 1
                end
                col_number = col_number + 1
            end
        end
        I[Wend + m + i] = put

        -- Move to new list. The row must be reinserted even if nz are
        -- unchanged since it might have been taken out in Markowitz search.
        nz = I[Wend + m + i] - I[Wbegin + m + i]
        this.min_rownz = lu_list_move(i, nz, I, rowcount_flink, I, rowcount_blink, m, this.min_rownz)
        bitpos = bitpos + 1
    end
    for rpos = rbeg, rend - 1 do
        I[marked + Windex[rpos]] = 0
    end

    -- Store column in L.
    put = I[Lbegin_p + rank]
    for pos = cbeg + 1, cend - 1 do
        x = Wvalue[pos] / pivot
        if abs(x) > droptol then
            Lindex[put] = Windex[pos]
            Lvalue[put] = x
            put = put + 1
        end
    end
    Lindex[put] = -1 -- terminate column
    put = put + 1
    I[Lbegin_p + rank + 1] = put
    I[Ubegin + rank + 1] = Uput

    --
    -- Cleanup:
    -- store pivot element;
    -- remove pivot column from column file, pivot row from row file;
    -- remove pivot column/row from column/row counts
    --
    X[colmax + pivot_col] = pivot
    I[Wend + pivot_col] = cbeg
    I[Wend + m + pivot_row] = rbeg
    lu_list_remove(I, colcount_flink, I, colcount_blink, pivot_col)
    lu_list_remove(I, rowcount_flink, I, rowcount_blink, pivot_row)

    return BASICLU_OK
end

-- ==========================================================================
--   lu_pivot_singleton_row
-- ==========================================================================

local function lu_pivot_singleton_row(this)
    local I                 = this.istore
    local X                 = this.xstore
    local m                 = this.m
    local rank              = this.rank
    local droptol           = this.droptol
    local pivot_col         = this.pivot_col
    local pivot_row         = this.pivot_row
    local colcount_flink    = this.colcount_flink
    local colcount_blink    = this.colcount_blink
    local rowcount_flink    = this.rowcount_flink
    local rowcount_blink    = this.rowcount_blink
    local colmax            = this.col_pivot
    local Lbegin_p          = this.Lbegin_p
    local Ubegin            = this.Ubegin
    local Wbegin            = this.Wbegin
    local Wend              = this.Wend
    local Lindex            = this.Lindex
    local Lvalue            = this.Lvalue
    local Windex            = this.Windex
    local Wvalue            = this.Wvalue

    local cbeg = I[Wbegin + pivot_col]
    local cend = I[Wend + pivot_col]
    local rbeg = I[Wbegin + m + pivot_row]
    local rend = I[Wend + m + pivot_row]

    local i, put, nz, where
    local pivot, x

    -- Find pivot.
    where = cbeg
    while Windex[where] ~= pivot_row do where = where + 1 end
    pivot = Wvalue[where]

    -- Store column in L.
    put = I[Lbegin_p + rank]
    for pos = cbeg, cend - 1 do
        x = Wvalue[pos] / pivot
        if pos ~= where and abs(x) > droptol then
            Lindex[put] = Windex[pos]
            Lvalue[put] = x
            put = put + 1
        end
    end
    Lindex[put] = -1 -- terminate column
    put = put + 1
    I[Lbegin_p + rank + 1] = put
    I[Ubegin + rank + 1] = I[Ubegin + rank]

    -- Remove pivot column from row file. Update row lists.
    for pos = cbeg, cend - 1 do
        i = Windex[pos]
        if i ~= pivot_row then
            where = I[Wbegin + m + i]
            while Windex[where] ~= pivot_col do where = where + 1 end
            I[Wend + m + i] = I[Wend + m + i] - 1
            Windex[where] = Windex[I[Wend + m + i]]
            nz = I[Wend + m + i] - I[Wbegin + m + i]
            this.min_rownz = lu_list_move(i, nz, I, rowcount_flink, I, rowcount_blink, m, this.min_rownz)
        end
    end

    --
    -- Cleanup:
    -- store pivot element;
    -- remove pivot column from column file, pivot row from row file;
    -- remove pivot column/row from column/row counts
    --
    X[colmax + pivot_col] = pivot
    I[Wend + pivot_col] = cbeg
    I[Wend + m + pivot_row] = rbeg
    lu_list_remove(I, colcount_flink, I, colcount_blink, pivot_col)
    lu_list_remove(I, rowcount_flink, I, rowcount_blink, pivot_row)

    return BASICLU_OK
end

-- ==========================================================================
--   lu_pivot_singleton_col
-- ==========================================================================

local function lu_pivot_singleton_col(this)
    local I                 = this.istore
    local X                 = this.xstore
    local m                 = this.m
    local rank              = this.rank
    local droptol           = this.droptol
    local pivot_col         = this.pivot_col
    local pivot_row         = this.pivot_row
    local colcount_flink    = this.colcount_flink
    local colcount_blink    = this.colcount_blink
    local rowcount_flink    = this.rowcount_flink
    local rowcount_blink    = this.rowcount_blink
    local colmax            = this.col_pivot
    local Lbegin_p          = this.Lbegin_p
    local Ubegin            = this.Ubegin
    local Wbegin            = this.Wbegin
    local Wend              = this.Wend
    local Lindex            = this.Lindex
    local Uindex            = this.Uindex
    local Uvalue            = this.Uvalue
    local Windex            = this.Windex
    local Wvalue            = this.Wvalue

    local cbeg = I[Wbegin + pivot_col]
    local rbeg = I[Wbegin + m + pivot_row]
    local rend = I[Wend + m + pivot_row]

    local j, put, nz, where, found
    local pivot, cmx, x, xrj

    -- Remove pivot row from column file and store in U. Update column lists.
    put = I[Ubegin + rank]
    pivot = Wvalue[cbeg]
    found = 0
    xrj = 0.0 -- initialize to make gcc happy
    for rpos = rbeg, rend - 1 do
        j = Windex[rpos]
        if j == pivot_col then
            found = 1
        else
            where = -1
            cmx = 0.0 -- column maximum
            for pos = I[Wbegin + j], I[Wend + j] - 1 do
                if Windex[pos] == pivot_row then
                    where = pos
                    xrj = Wvalue[pos]
                else
                    x = abs(Wvalue[pos])
                    if x > cmx then cmx = x end
                end
            end
            if abs(xrj) > droptol then
                Uindex[put] = j
                Uvalue[put] = xrj
                put = put + 1
            end
            I[Wend + j] = I[Wend + j] - 1
            Windex[where] = Windex[I[Wend + j]]
            Wvalue[where] = Wvalue[I[Wend + j]]
            nz = I[Wend + j] - I[Wbegin + j]
            this.min_colnz = lu_list_move(j, nz, I, colcount_flink, I, colcount_blink, m, this.min_colnz)
            X[colmax + j] = cmx
        end
    end
    I[Ubegin + rank + 1] = put

    -- Store empty column in L.
    put = I[Lbegin_p + rank]
    Lindex[put] = -1 -- terminate column
    put = put + 1
    I[Lbegin_p + rank + 1] = put

    --
    -- Cleanup:
    -- store pivot element;
    -- remove pivot column from column file, pivot row from row file;
    -- remove pivot column/row from column/row counts
    --
    X[colmax + pivot_col] = pivot
    I[Wend + pivot_col] = cbeg
    I[Wend + m + pivot_row] = rbeg
    lu_list_remove(I, colcount_flink, I, colcount_blink, pivot_col)
    lu_list_remove(I, rowcount_flink, I, rowcount_blink, pivot_row)

    return BASICLU_OK
end

-- ==========================================================================
--   lu_pivot_doubleton_col
-- ==========================================================================

local function lu_pivot_doubleton_col(this)
    local I                 = this.istore
    local X                 = this.xstore
    local m                 = this.m
    local rank              = this.rank
    local droptol           = this.droptol
    local pad               = this.pad
    local stretch           = this.stretch
    local pivot_col         = this.pivot_col
    local pivot_row         = this.pivot_row
    local colcount_flink    = this.colcount_flink
    local colcount_blink    = this.colcount_blink
    local rowcount_flink    = this.rowcount_flink
    local rowcount_blink    = this.rowcount_blink
    local colmax            = this.col_pivot
    local Lbegin_p          = this.Lbegin_p
    local Ubegin            = this.Ubegin
    local Wbegin            = this.Wbegin
    local Wend              = this.Wend
    local Wflink            = this.Wflink
    local Wblink            = this.Wblink
    local Lindex            = this.Lindex
    local Lvalue            = this.Lvalue
    local Uindex            = this.Uindex
    local Uvalue            = this.Uvalue
    local Windex            = this.Windex
    local Wvalue            = this.Wvalue
    local marked            = this.iwork0

    local cbeg = I[Wbegin + pivot_col] -- changed by file compression
    local cend = I[Wend + pivot_col]
    local rbeg = I[Wbegin + m + pivot_row]
    local rend = I[Wend + m + pivot_row]
    local rnz1 = rend - rbeg - 1 -- nz in pivot row except pivot

    local j, put, Uput, nz, nfill, where, where_pivot, where_other
    local other_row, grow, room, space, end_, ncancelled
    local pivot, other_value, xrj, cmx, x, xabs

    -- Move pivot element to front of pivot column and pivot row.
    if Windex[cbeg] ~= pivot_row then
        lu_iswap(Windex, cbeg, cbeg + 1)
        lu_fswap(Wvalue, cbeg, cbeg + 1)
    end
    pivot = Wvalue[cbeg]
    other_row = Windex[cbeg + 1]
    other_value = Wvalue[cbeg + 1]
    where = rbeg
    while Windex[where] ~= pivot_col do where = where + 1 end
    lu_iswap(Windex, rbeg, where)

    --
    -- Check if room is available in W.
    -- Columns can be updated in place but the updated row may need to be
    -- expanded.
    --
    nz = I[Wend + m + other_row] - I[Wbegin + m + other_row]
    grow = trunc(nz + rnz1 + stretch * (nz + rnz1) + pad)
    room = I[Wend + 2 * m] - I[Wbegin + 2 * m]
    if grow > room then
        lu_file_compress(2 * m, I, Wbegin, I, Wend, I, Wflink, Windex, Wvalue, stretch, pad)
        cbeg = I[Wbegin + pivot_col]
        cend = I[Wend + pivot_col]
        rbeg = I[Wbegin + m + pivot_row]
        rend = I[Wend + m + pivot_row]
        room = I[Wend + 2 * m] - I[Wbegin + 2 * m]
        this.ngarbage = this.ngarbage + 1
    end
    if grow > room then
        this.addmemW = grow - room
        return BASICLU_REALLOCATE
    end

    -- ----------------------------------------------------------------------
    -- Column file update
    -- ----------------------------------------------------------------------

    Uput = I[Ubegin + rank]
    put = rbeg + 1
    ncancelled = 0
    for rpos = rbeg + 1, rend - 1 do
        j = Windex[rpos]
        cmx = 0.0 -- column maximum

        -- Find position of pivot row entry and possibly other row entry in
        -- column j.
        where_pivot = -1
        where_other = -1
        end_ = I[Wend + j]
        for pos = I[Wbegin + j], end_ - 1 do
            if Windex[pos] == pivot_row then
                where_pivot = pos
            elseif Windex[pos] == other_row then
                where_other = pos
            else
                x = abs(Wvalue[pos])
                if x > cmx then cmx = x end
            end
        end
        xrj = Wvalue[where_pivot]

        -- Store pivot row entry in U.
        if abs(Wvalue[where_pivot]) > droptol then
            Uindex[Uput] = j
            Uvalue[Uput] = Wvalue[where_pivot]
            Uput = Uput + 1
        end

        if where_other == -1 then
            -- Compute fill-in element.
            x = -xrj * (other_value / pivot)
            xabs = abs(x)
            if xabs > droptol then
                -- Store fill-in where pivot row entry was.
                Windex[where_pivot] = other_row
                Wvalue[where_pivot] = x
                Windex[put] = j
                put = put + 1
                if xabs > cmx then cmx = xabs end
            else
                -- Remove pivot row entry.
                end_ = I[Wend + j] - 1
                I[Wend + j] = end_
                Windex[where_pivot] = Windex[end_]
                Wvalue[where_pivot] = Wvalue[end_]

                -- Decrease column count.
                nz = end_ - I[Wbegin + j]
                this.min_colnz = lu_list_move(j, nz, I, colcount_flink, I, colcount_blink, m, this.min_colnz)
            end
        else
            -- Remove pivot row entry and update other row entry.
            end_ = I[Wend + j] - 1
            I[Wend + j] = end_
            Windex[where_pivot] = Windex[end_]
            Wvalue[where_pivot] = Wvalue[end_]
            if where_other == end_ then
                where_other = where_pivot
            end
            Wvalue[where_other] = Wvalue[where_other] - xrj * (other_value / pivot)

            -- If we have numerical cancellation, then remove the entry and mark
            -- the column.
            x = abs(Wvalue[where_other])
            if x <= droptol then
                end_ = I[Wend + j] - 1
                I[Wend + j] = end_
                Windex[where_other] = Windex[end_]
                Wvalue[where_other] = Wvalue[end_]
                I[marked + j] = 1
                ncancelled = ncancelled + 1
            elseif x > cmx then
                cmx = x
            end

            -- Decrease column count.
            nz = I[Wend + j] - I[Wbegin + j]
            this.min_colnz = lu_list_move(j, nz, I, colcount_flink, I, colcount_blink, m, this.min_colnz)
        end
        X[colmax + j] = cmx
    end
    rend = put
    I[Ubegin + rank + 1] = Uput

    -- ----------------------------------------------------------------------
    -- Row file update
    -- ----------------------------------------------------------------------

    -- If we have numerical cancellation, then we have to remove these entries
    -- (marked) from the row pattern. In any case remove pivot column entry.
    if ncancelled ~= 0 then
        I[marked + pivot_col] = 1 -- treat as cancelled
        put = I[Wbegin + m + other_row] -- compress remaining entries
        end_ = I[Wend + m + other_row]
        for pos = put, end_ - 1 do
            j = Windex[pos]
            if I[marked + j] ~= 0 then
                I[marked + j] = 0
            else
                Windex[put] = j
                put = put + 1
            end
        end
        I[Wend + m + other_row] = put
    else
        where = I[Wbegin + m + other_row]
        while Windex[where] ~= pivot_col do where = where + 1 end
        end_ = I[Wend + m + other_row] - 1
        I[Wend + m + other_row] = end_
        Windex[where] = Windex[end_]
    end

    -- Reappend row if no room for update.
    nfill = rend - (rbeg + 1)
    room = I[Wbegin + I[Wflink + m + other_row]] - I[Wend + m + other_row]
    if nfill > room then
        nz = I[Wend + m + other_row] - I[Wbegin + m + other_row]
        space = trunc(nfill + stretch * (nz + nfill) + pad)
        lu_file_reappend(m + other_row, 2 * m, I, Wbegin, I, Wend, I, Wflink, I, Wblink, Windex, Wvalue, space)
        this.nexpand = this.nexpand + 1
    end

    -- Append fill-in to row pattern.
    put = I[Wend + m + other_row]
    for pos = rbeg + 1, rend - 1 do
        Windex[put] = Windex[pos]
        put = put + 1
    end
    I[Wend + m + other_row] = put

    -- Reinsert other row into row counts.
    nz = I[Wend + m + other_row] - I[Wbegin + m + other_row]
    this.min_rownz = lu_list_move(other_row, nz, I, rowcount_flink, I, rowcount_blink, m, this.min_rownz)

    -- Store column in L.
    put = I[Lbegin_p + rank]
    x = other_value / pivot
    if abs(x) > droptol then
        Lindex[put] = other_row
        Lvalue[put] = x
        put = put + 1
    end
    Lindex[put] = -1 -- terminate column
    put = put + 1
    I[Lbegin_p + rank + 1] = put

    --
    -- Cleanup:
    -- store pivot element;
    -- remove pivot column from column file, pivot row from row file;
    -- remove pivot column/row from column/row counts
    --
    X[colmax + pivot_col] = pivot
    I[Wend + pivot_col] = cbeg
    I[Wend + m + pivot_row] = rbeg
    lu_list_remove(I, colcount_flink, I, colcount_blink, pivot_col)
    lu_list_remove(I, rowcount_flink, I, rowcount_blink, pivot_row)

    return BASICLU_OK
end

-- ==========================================================================
--   lu_remove_col
-- ==========================================================================

local function lu_remove_col(this, j)
    local I                 = this.istore
    local m                 = this.m
    local colcount_flink    = this.colcount_flink
    local colcount_blink    = this.colcount_blink
    local rowcount_flink    = this.rowcount_flink
    local rowcount_blink    = this.rowcount_blink
    local colmax            = this.col_pivot
    local Wbegin            = this.Wbegin
    local Wend              = this.Wend
    local Windex            = this.Windex
    local cbeg              = I[Wbegin + j]
    local cend              = I[Wend + j]

    local i, nz, where

    -- Remove column j from row file.
    for pos = cbeg, cend - 1 do
        i = Windex[pos]
        where = I[Wbegin + m + i]
        while Windex[where] ~= j do where = where + 1 end
        I[Wend + m + i] = I[Wend + m + i] - 1
        Windex[where] = Windex[I[Wend + m + i]]
        nz = I[Wend + m + i] - I[Wbegin + m + i]
        this.min_rownz = lu_list_move(i, nz, I, rowcount_flink, I, rowcount_blink, m, this.min_rownz)
    end

    -- Remove column j from column file.
    this.xstore[colmax + j] = 0.0
    I[Wend + j] = cbeg
    this.min_colnz = lu_list_move(j, 0, I, colcount_flink, I, colcount_blink, m, this.min_colnz)
end

-- ==========================================================================
--   lu_pivot
-- ==========================================================================

function basiclu.lu_pivot(this)
    local I                 = this.istore
    local X                 = this.xstore
    local m                 = this.m
    local rank              = this.rank
    local Lmem              = this.Lmem
    local Umem              = this.Umem
    local pivot_col         = this.pivot_col
    local pivot_row         = this.pivot_row
    local colmax            = this.col_pivot
    local Lbegin_p          = this.Lbegin_p
    local Ubegin            = this.Ubegin
    local Wbegin            = this.Wbegin
    local Wend              = this.Wend
    local Uindex            = this.Uindex
    local nz_col            = I[Wend + pivot_col] - I[Wbegin + pivot_col]
    local nz_row            = I[Wend + m + pivot_row] - I[Wbegin + m + pivot_row]

    local room, need, j
    local status = BASICLU_OK

    -- Check if room is available in L and U.
    room = Lmem - I[Lbegin_p + rank]
    need = nz_col -- # off-diagonals in pivot col + end marker (-1)
    if room < need then
        this.addmemL = need - room
        status = BASICLU_REALLOCATE
    end
    room = Umem - I[Ubegin + rank]
    need = nz_row - 1 -- # off-diagonals in pivot row
    if room < need then
        this.addmemU = need - room
        status = BASICLU_REALLOCATE
    end
    if status ~= BASICLU_OK then
        return status
    end

    -- Branch out implementation of pivot operation.
    if nz_row == 1 then
        status = lu_pivot_singleton_row(this)
    elseif nz_col == 1 then
        status = lu_pivot_singleton_col(this)
    elseif nz_col == 2 then
        status = lu_pivot_doubleton_col(this)
    elseif nz_col - 1 <= MAXROW_SMALL then
        status = lu_pivot_small(this)
    else
        status = lu_pivot_any(this)
    end

    -- Remove all entries in columns whose maximum entry has dropped below
    -- absolute pivot tolerance.
    if status == BASICLU_OK then
        for pos = I[Ubegin + rank], I[Ubegin + rank + 1] - 1 do
            j = Uindex[pos]
            if X[colmax + j] == 0.0 or X[colmax + j] < this.abstol then
                lu_remove_col(this, j)
            end
        end
    end

    this.factor_flops = this.factor_flops + (nz_col - 1) * (nz_row - 1)
    return status
end
