-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_file.c and lu_file.h, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- Data file implementation
--
-- A data file stores lines of (index,value) pairs. Entries of each line are
-- contiguous in memory. Lines can be in any order in memory and there can be
-- gaps between consecutive lines.
--
-- The data file implementation uses arrays
--
--  index[0:fmem-1], value[0:fmem-1],
--  begin[0:nlines], end[0:nlines],
--  next[0:nlines], prev[0:nlines]
--
--  index, value    storing (index,value) pairs
--  begin[k]        pointer to first element in line 0 <= k < nlines,
--  end[k]          pointer to one past the last element in line k.
--  begin[nlines]   pointer to the first element of unused space
--  end[nlines]     holds fmem
--
--  next, prev hold the line numbers (0..nlines-1) in a double linked list in
--  the order in which they appear in memory. That is, for line 0 <= k < nlines,
--  next[k] and prev[k] are the line which comes before respectively after line
--  k in memory. next[nlines] and prev[nlines] are the first respectively last
--  line in memory order.
--
-- Methods:
--
--  lu_file_empty
--  lu_file_reappend
--  lu_file_compress
--  lu_file_diff
--
-- In the port begin, end, next and prev are each a table and an offset (they live in istore):
-- the C `begin[i]` is `Bg[begin + i]`. index and value are the user arrays (Windex, Wvalue)
-- and passed alone. `end` is a Lua keyword, so that argument is called `end_`.
local H = LibILP.highs
local basiclu = H.basiclu

local lu_list_move = basiclu.lu_list_move
local trunc = basiclu.trunc

-- ==========================================================================
-- lu_file_empty
--
-- Initialize empty file with @fmem memory space.
-- ==========================================================================

function basiclu.lu_file_empty(nlines, Bg, begin, En, end_, Nx, next, Pv, prev, fmem)
    Bg[begin + nlines] = 0
    En[end_ + nlines] = fmem
    for i = 0, nlines - 1 do
        En[end_ + i] = 0
        Bg[begin + i] = 0
    end
    for i = 0, nlines - 1 do
        Nx[next + i] = i + 1
        Pv[prev + i + 1] = i
    end
    Nx[next + nlines] = 0
    Pv[prev + 0] = nlines
end

-- ==========================================================================
-- lu_file_reappend
--
-- Reappend line to file end and add @extra_space elements room. The file must
-- have at least length(line) + @extra_space elements free space.
-- ==========================================================================

function basiclu.lu_file_reappend(line, nlines, Bg, begin, En, end_, Nx, next, Pv, prev, index, value,
                                  extra_space)
    local fmem, used, room, ibeg, iend

    fmem = En[end_ + nlines]
    used = Bg[begin + nlines]
    room = fmem - used
    ibeg = Bg[begin + line] -- old beginning of line
    iend = En[end_ + line]
    Bg[begin + line] = used -- new beginning of line
    for pos = ibeg, iend - 1 do
        index[used] = index[pos]
        value[used] = value[pos]
        used = used + 1
    end
    En[end_ + line] = used
    room = fmem - used
    used = used + extra_space
    Bg[begin + nlines] = used -- beginning of unused space
    lu_list_move(line, 0, Nx, next, Pv, prev, nlines, nil)
end

-- ==========================================================================
-- lu_file_compress
--
-- Compress file to reuse memory gaps. The ordering of lines in the file is
-- unchanged. To each line with nz entries add @stretch*nz+@pad elements extra
-- space. Chop extra space if it would overlap the following line in memory.
--
-- Return: number of entries in file
-- ==========================================================================

function basiclu.lu_file_compress(nlines, Bg, begin, En, end_, Nx, next, index, value, stretch, pad)
    local i, ibeg, iend, used, extra_space
    local nz = 0

    used = 0; extra_space = 0
    i = Nx[next + nlines]
    while i < nlines do -- move line i
        ibeg = Bg[begin + i]
        iend = En[end_ + i]
        used = used + extra_space
        if used > ibeg then
            used = ibeg -- chop extra space added before
        end
        Bg[begin + i] = used
        for pos = ibeg, iend - 1 do
            index[used] = index[pos]
            value[used] = value[pos]
            used = used + 1
        end
        En[end_ + i] = used
        extra_space = trunc(stretch * (iend - ibeg) + pad)
        nz = nz + iend - ibeg
        i = Nx[next + i]
    end
    used = used + extra_space
    if used > Bg[begin + nlines] then
        used = Bg[begin + nlines] -- never use more space than before
    end
    Bg[begin + nlines] = used
    return nz
end

-- ==========================================================================
-- lu_file_diff (for debugging)
--
-- @begin_row, @end_row, @begin_col, @end_col are pointer into @index, @value,
-- defining lines of the "row file" and the "column file".
--
-- Task:
--
--  val == NULL: count row file entries that are missing in column file.
--  val != NULL: count row file entries that are missing in column file
--               or which values are different.
--
-- The method does a column file search for each row file entry. To check
-- consistency of rowwise and columnwise storage, the method must be called
-- twice with row pointers and column pointers swapped.
-- ==========================================================================

function basiclu.lu_file_diff(nrow, BR, begin_row, ER, end_row, BC, begin_col, EC, end_col, index, value)
    local j, where
    local ndiff = 0

    for i = 0, nrow - 1 do
        for pos = BR[begin_row + i], ER[end_row + i] - 1 do
            j = index[pos]
            where = BC[begin_col + j]
            while where < EC[end_col + j] and index[where] ~= i do
                where = where + 1
            end
            if where == EC[end_col + j] or (value and value[pos] ~= value[where]) then
                ndiff = ndiff + 1
            end
        end
    end
    return ndiff
end
