-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd_valid.c, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2022, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- Check if a column-form matrix is valid or not. The matrix A is n_row-by-n_col. The row
-- indices of entries in column j are in Ai [Ap [j] ... Ap [j+1]-1]. Required conditions are:
--
--      n_row >= 0
--      n_col >= 0
--      nz = Ap [n_col] >= 0        number of entries in the matrix
--      Ap [0] == 0
--      Ap [j] <= Ap [j+1] for all j in the range 0 to n_col.
--      Ai [0 ... nz-1] must be in the range 0 to n_row-1.
--
-- If any of the above conditions hold, AMD_INVALID is returned. If the following condition
-- holds, AMD_OK_BUT_JUMBLED is returned (a warning, not an error):
--
--      row indices in Ai [Ap [j] ... Ap [j+1]-1] are not sorted in ascending order, and/or
--      duplicate entries exist.
--
-- Otherwise, AMD_OK is returned.
--
--   status = H.amd.amd_valid(n_row, n_col, Ap, Ai)
local H = LibILP.highs
local amd = H.amd

local EMPTY = amd.EMPTY
local AMD_OK, AMD_INVALID, AMD_OK_BUT_JUMBLED = amd.AMD_OK, amd.AMD_INVALID, amd.AMD_OK_BUT_JUMBLED

function amd.amd_valid(n_row, n_col, Ap, Ai)
    local nz, p1, p2, ilast, i
    local result = AMD_OK

    if n_row < 0 or n_col < 0 or Ap == nil or Ai == nil then
        return AMD_INVALID
    end
    nz = Ap[n_col]
    if Ap[0] ~= 0 or nz < 0 then
        -- column pointers must start at Ap [0] = 0, and Ap [n] must be >= 0
        return AMD_INVALID
    end
    for j = 0, n_col - 1 do
        p1 = Ap[j]
        p2 = Ap[j + 1]

        if p1 > p2 then
            -- column pointers must be ascending
            return AMD_INVALID
        end
        ilast = EMPTY
        for p = p1, p2 - 1 do
            i = Ai[p]

            if i < 0 or i >= n_row then
                -- row index out of range
                return AMD_INVALID
            end
            if i <= ilast then
                -- row index unsorted, or duplicate entry present
                result = AMD_OK_BUT_JUMBLED
            end
            ilast = i
        end
    end
    return result
end
