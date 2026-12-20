-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd_aat.c, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2022, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- AMD_aat: compute the symmetry of the pattern of A, and count the number of nonzeros each
-- column of A+A' (excluding the diagonal). Assumes the input matrix has no errors, with sorted
-- columns and no duplicates (AMD_valid (n, n, Ap, Ai) must be AMD_OK, but this condition is
-- not checked).
--
--   nzaat = H.amd.amd_aat(n, Ap, Ai, Len, Tp, Info)    Len, Tp: size n; Info: size AMD_INFO or nil
local H = LibILP.highs
local amd = H.amd

local EMPTY = amd.EMPTY
local AMD_INFO, AMD_STATUS, AMD_OK = amd.AMD_INFO, amd.AMD_STATUS, amd.AMD_OK

function amd.amd_aat(n, Ap, Ai, Len, Tp, Info)
    local p1, p2, p, i, j, pj, pj2, nzdiag, nzboth, nz
    local sym
    local nzaat

    if Info ~= nil then
        -- clear the Info array, if it exists
        for i = 0, AMD_INFO - 1 do
            Info[i] = EMPTY
        end
        Info[AMD_STATUS] = AMD_OK
    end

    for k = 0, n - 1 do
        Len[k] = 0
    end

    nzdiag = 0
    nzboth = 0
    nz = Ap[n]

    for k = 0, n - 1 do
        if k % 128 == 127 then H.tick() end -- (the port's yield point)
        p1 = Ap[k]
        p2 = Ap[k + 1]

        -- construct A+A'
        p = p1
        while p < p2 do
            -- scan the upper triangular part of A
            j = Ai[p]
            if j < k then
                -- entry A (j,k) is in the strictly upper triangular part, add both A (j,k)
                -- and A (k,j) to the matrix A+A'
                Len[j] = Len[j] + 1
                Len[k] = Len[k] + 1

                p = p + 1
            elseif j == k then
                -- skip the diagonal
                p = p + 1
                nzdiag = nzdiag + 1
                break
            else -- j > k
                -- first entry below the diagonal
                break
            end
            -- scan lower triangular part of A, in column j until reaching row k. Start where
            -- last scan left off.
            pj2 = Ap[j + 1]
            pj = Tp[j]
            while pj < pj2 do
                i = Ai[pj]
                if i < k then
                    -- A (i,j) is only in the lower part, not in upper. add both A (i,j) and
                    -- A (j,i) to the matrix A+A'
                    Len[i] = Len[i] + 1
                    Len[j] = Len[j] + 1

                    pj = pj + 1
                elseif i == k then
                    -- entry A (k,j) in lower part and A (j,k) in upper
                    pj = pj + 1
                    nzboth = nzboth + 1
                    break
                else -- i > k
                    -- consider this entry later, when k advances to i
                    break
                end
            end
            Tp[j] = pj
        end
        -- Tp [k] points to the entry just below the diagonal in column k
        Tp[k] = p
    end

    -- clean up, for remaining mismatched entries
    for j = 0, n - 1 do
        for pj = Tp[j], Ap[j + 1] - 1 do
            i = Ai[pj]
            -- A (i,j) is only in the lower part, not in upper. add both A (i,j) and A (j,i)
            -- to the matrix A+A'
            Len[i] = Len[i] + 1
            Len[j] = Len[j] + 1
        end
    end

    -- compute the symmetry of the nonzero pattern of A

    -- Given a matrix A, the symmetry of A is:
    --  B = tril (spones (A), -1) + triu (spones (A), 1) ;
    --  sym = nnz (B & B') / nnz (B) ;
    --  or 1 if nnz (B) is zero.

    if nz == nzdiag then
        sym = 1
    else
        sym = (2 * nzboth) / (nz - nzdiag)
    end

    nzaat = 0
    for k = 0, n - 1 do
        nzaat = nzaat + Len[k]
    end

    if Info ~= nil then
        Info[AMD_STATUS] = AMD_OK
        Info[amd.AMD_N] = n
        Info[amd.AMD_NZ] = nz
        Info[amd.AMD_SYMMETRY] = sym -- symmetry of pattern of A
        Info[amd.AMD_NZDIAG] = nzdiag -- nonzeros on diagonal of A
        Info[amd.AMD_NZ_A_PLUS_AT] = nzaat -- nonzeros in A+A'
    end

    return nzaat
end
