-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd_preprocess.c, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2022, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- Sorts, removes duplicate entries, and transposes from the nonzero pattern of a column-form
-- matrix A, to obtain the matrix R. The input matrix can have duplicate entries and/or
-- unsorted columns (AMD_valid (n,Ap,Ai) must not be AMD_INVALID).
--
-- This input condition is NOT checked. This routine is not user-callable.
--
--   H.amd.amd_preprocess(n, Ap, Ai, Rp, Ri, W, Flag)    fills Rp (n+1), Ri; W, Flag: size n
local H = LibILP.highs
local amd = H.amd

local EMPTY = amd.EMPTY

function amd.amd_preprocess(n, Ap, Ai, Rp, Ri, W, Flag)
    local i, p2

    -- count the entries in each row of A (excluding duplicates)
    for i = 0, n - 1 do
        W[i] = 0 -- # of nonzeros in row i (excl duplicates)
        Flag[i] = EMPTY -- Flag [i] = j if i appears in column j
    end
    for j = 0, n - 1 do
        p2 = Ap[j + 1]
        for p = Ap[j], p2 - 1 do
            i = Ai[p]
            if Flag[i] ~= j then
                -- row index i has not yet appeared in column j
                W[i] = W[i] + 1 -- one more entry in row i
                Flag[i] = j -- flag row index i as appearing in col j
            end
        end
    end

    -- compute the row pointers for R
    Rp[0] = 0
    for i = 0, n - 1 do
        Rp[i + 1] = Rp[i] + W[i]
    end
    for i = 0, n - 1 do
        W[i] = Rp[i]
        Flag[i] = EMPTY
    end

    -- construct the row form matrix R
    -- R = row form of pattern of A
    for j = 0, n - 1 do
        p2 = Ap[j + 1]
        for p = Ap[j], p2 - 1 do
            i = Ai[p]
            if Flag[i] ~= j then
                -- row index i has not yet appeared in column j
                Ri[W[i]] = j -- put col j in row i
                W[i] = W[i] + 1
                Flag[i] = j -- flag row index i as appearing in col j
            end
        end
    end
end
