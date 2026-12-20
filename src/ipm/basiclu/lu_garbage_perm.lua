-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_garbage_perm.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
local H = LibILP.highs
local basiclu = H.basiclu

--
-- lu_garbage_perm()
--
-- The sequence of pivot columns and pivot rows is stored in
--
--  pivotcol[0..pivotlen-1], pivotrow[0..pivotlen-1],
--
-- where pivotlen >= m. When pivotlen > m, then the arrays contain duplicates.
-- For each index its last occurrence in the arrays is its position in the pivot
-- sequence and occurrences before mark unused slots.
--
-- This routine removes duplicates and compresses the indices such that
-- pivotlen == m.
--
function basiclu.lu_garbage_perm(this)
    local m         = this.m
    local pivotlen  = this.pivotlen
    local istore    = this.istore
    local pivotcol  = this.pivotcol
    local pivotrow  = this.pivotrow
    local marked    = this.marked

    local j, put, marker

    if pivotlen > m then
        this.marker = this.marker + 1
        marker = this.marker
        put = pivotlen
        for get = pivotlen - 1, 0, -1 do
            j = istore[pivotcol + get]
            if istore[marked + j] ~= marker then
                istore[marked + j] = marker
                put = put - 1
                istore[pivotcol + put] = j
                istore[pivotrow + put] = istore[pivotrow + get]
            end
        end
        -- memmove(pivotcol, pivotcol+put, m*sizeof(lu_int)), the same for pivotrow: forward
        -- copies, the source being after the destination
        for k = 0, m - 1 do istore[pivotcol + k] = istore[pivotcol + put + k] end
        for k = 0, m - 1 do istore[pivotrow + k] = istore[pivotrow + put + k] end
        this.pivotlen = m
    end
end
