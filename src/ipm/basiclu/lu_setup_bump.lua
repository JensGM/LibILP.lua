-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_setup_bump.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2019 ERGO-Code.
--
-- Setup data structures for bump factorization
local H = LibILP.highs
local basiclu = H.basiclu

local abs = math.abs
local trunc, fmax = basiclu.trunc, basiclu.fmax
local luTime = basiclu.luTime
local lu_list_init, lu_list_add, lu_list_move = basiclu.lu_list_init, basiclu.lu_list_add, basiclu.lu_list_move
local lu_file_empty = basiclu.lu_file_empty
local BASICLU_OK = basiclu.BASICLU_OK
local BASICLU_REALLOCATE = basiclu.BASICLU_REALLOCATE
local BASICLU_WARNING_timeout = basiclu.BASICLU_WARNING_timeout

--
-- lu_setup_bump()
--
-- The bump is composed of rows i and columns j for which pinv[i] < 0 and
-- qinv[j] < 0. For the factorization, the bump is stored in Windex, Wvalue
-- columnwise and additionally the nonzero pattern rowwise:
--
--  Wbegin[j]   points to the first element in column j.
--  Wend[j]     points to one past the last element in column j.
--  Wbegin[m+i] points to the first element in row i.
--  Wend[m+i]   points to one past the last element in row i.
--
--  Wflink, Wblink hold the 2*m lines in a double linked list in memory order.
--
-- When a row or column is empty, then Wbegin == Wend. In the rowwise storage
-- the entries in Wvalue are undefined.
--
-- The Markowitz search requires double linked lists of columns with equal
-- column counts and rows with equal row counts:
--
--  colcount_flink, colcount_blink
--  rowcount_flink, rowcount_blink
--
-- They organize m elements (cols/rows) in m+2 lists. Column j is in list
-- 0 <= nz <= m when it has nz nonzeros in the active submatrix. Row i can
-- alternatively be in list m+1 to exclude it temporarily from the search.
-- A column/row not in the active submatrix is not in any list.
--
-- The Markowitz search also requires the maximum in each column of the
-- active submatrix. For column j the maximum is stored in col_pivot[j].
-- When j becomes pivot column, the maximum is replaced by the pivot element.
--
-- Return:
--
--  BASICLU_REALLOCATE  require more memory in W
--  BASICLU_OK
--
function basiclu.lu_setup_bump(this, Bbegin, Bend, Bi, Bx)
    local I                 = this.istore
    local m                 = this.m
    local rank              = this.rank
    local Wmem              = this.Wmem
    local Bnz               = this.matrix_nz
    local Lnz               = I[this.Lbegin_p + rank] - rank
    local Unz               = I[this.Ubegin + rank]
    local abstol            = this.abstol
    local pad               = this.pad
    local stretch           = this.stretch
    local colcount_flink    = this.colcount_flink
    local colcount_blink    = this.colcount_blink
    local rowcount_flink    = this.rowcount_flink
    local rowcount_blink    = this.rowcount_blink
    local pinv              = this.pinv
    local qinv              = this.qinv
    local Wbegin            = this.Wbegin
    local Wend              = this.Wend
    local Wbegin2           = Wbegin + m -- alias for row file
    local Wend2             = Wend + m
    local Wflink            = this.Wflink
    local Wblink            = this.Wblink
    local Windex            = this.Windex
    local Wvalue            = this.Wvalue
    local X                 = this.xstore
    local colmax            = this.col_pivot
    local iwork0            = this.iwork0

    local bump_nz = Bnz - Lnz - Unz - rank -- will change if columns are dropped
    local i, put, cnz, rnz, need, min_rownz, min_colnz
    local cmx

    --
    -- Calculate memory and reallocate. For each row/column with nz nonzeros
    -- add stretch*nz+pad elements extra space for fill-in.
    --
    need = trunc(bump_nz + stretch * bump_nz + (m - rank) * pad)
    need = 2 * need -- rowwise + columnwise
    if need > Wmem then
        this.addmemW = need - Wmem
        return BASICLU_REALLOCATE
    end

    lu_file_empty(2 * m, I, Wbegin, I, Wend, I, Wflink, I, Wblink, Wmem)

    --
    -- Build columnwise storage. Build row counts in iwork0.
    --
    min_colnz = lu_list_init(I, colcount_flink, I, colcount_blink, m, m + 2, 0)
    put = 0
    for j = 0, m - 1 do
        if I[qinv + j] < 0 then
            cnz = 0 -- count nz per column
            cmx = 0.0 -- find column maximum
            for pos = Bbegin[j], Bend[j] - 1 do
                i = Bi[pos]
                if I[pinv + i] < 0 then
                    cmx = fmax(cmx, abs(Bx[pos]))
                    cnz = cnz + 1
                end
            end
            if cmx == 0.0 or cmx < abstol then
                -- Leave column of active submatrix empty.
                X[colmax + j] = 0.0
                min_colnz = lu_list_add(j, 0, I, colcount_flink, I, colcount_blink, m, min_colnz)
                bump_nz = bump_nz - cnz
            else
                -- Copy column into active submatrix.
                X[colmax + j] = cmx
                min_colnz = lu_list_add(j, cnz, I, colcount_flink, I, colcount_blink, m, min_colnz)
                I[Wbegin + j] = put
                for pos = Bbegin[j], Bend[j] - 1 do
                    i = Bi[pos]
                    if I[pinv + i] < 0 then
                        Windex[put] = i
                        Wvalue[put] = Bx[pos]
                        put = put + 1
                        I[iwork0 + i] = I[iwork0 + i] + 1
                    end
                end
                I[Wend + j] = put
                put = trunc(put + (stretch * cnz + pad))
                -- reappend line to list end
                lu_list_move(j, 0, I, Wflink, I, Wblink, 2 * m, nil)
            end
        end
    end

    --
    -- Build rowwise storage (pattern only).
    --
    min_rownz = lu_list_init(I, rowcount_flink, I, rowcount_blink, m, m + 2, 0)
    for i = 0, m - 1 do -- set row pointers
        if I[pinv + i] < 0 then
            rnz = I[iwork0 + i]
            I[iwork0 + i] = 0
            min_rownz = lu_list_add(i, rnz, I, rowcount_flink, I, rowcount_blink, m, min_rownz)
            I[Wend2 + i] = put
            I[Wbegin2 + i] = put
            put = put + rnz
            -- reappend line to list end
            lu_list_move(m + i, 0, I, Wflink, I, Wblink, 2 * m, nil)
            put = trunc(put + (stretch * rnz + pad))
        end
    end
    for j = 0, m - 1 do -- fill rows
        for pos = I[Wbegin + j], I[Wend + j] - 1 do
            i = Windex[pos]
            local put2 = I[Wend2 + i]
            Windex[put2] = j
            I[Wend2 + i] = put2 + 1
        end
    end
    I[Wbegin + 2 * m] = put -- set beginning of free space

    this.bump_nz = bump_nz
    this.bump_size = m - rank
    this.min_colnz = min_colnz
    this.min_rownz = min_rownz
    if luTime() - this.basiclu_time_start > this.basiclu_time_limit then return BASICLU_WARNING_timeout end
    return BASICLU_OK
end
