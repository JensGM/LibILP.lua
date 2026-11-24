-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd_1.c, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2022, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- AMD_1: Construct A+A' for a sparse matrix A and perform the AMD ordering.
--
-- The n-by-n sparse matrix A can be unsymmetric. It is stored in MATLAB-style compressed-column
-- form, with sorted row indices in each column, and no duplicate entries. Diagonal entries may
-- be present, but they are ignored. Row indices of column j of A are stored in
-- Ai [Ap [j] ... Ap [j+1]-1]. Ap [0] must be zero, and nz = Ap [n] is the number of entries in
-- A. The size of the matrix, n, must be greater than or equal to zero.
--
-- This routine must be preceded by a call to AMD_aat, which computes the number of entries in
-- each row/column in A+A', excluding the diagonal. Len [j], on input, is the number of entries
-- in row/column j of A+A'. This routine constructs the matrix A+A' and then calls AMD_2. No
-- error checking is performed (this was done in AMD_valid).
--
--   H.amd.amd_1(n, Ap, Ai, P, Pinv, Len, slen, S, Control, Info)
--
-- n > 0; Ap, Ai not modified; P: size n output permutation; Pinv: size n output inverse
-- permutation; Len: size n input, undefined on output; slen >= sum (Len [0..n-1]) + 7n,
-- ideally slen = 1.2 * sum (Len) + 8n; S: size slen workspace; Control: size AMD_CONTROL or
-- nil; Info: size AMD_INFO or nil.
--
-- In C, S is one block cut into Pe, Nv, Head, Elen, Degree, W (n each) and Iw (iwlen = slen -
-- 6n). Here each of them is its own H.vec of that size, so that amd_2 indexes them from 0 as
-- the C code does; S is not used (it may be nil).
local H = LibILP.highs
local amd = H.amd

local vecNew = H.vecNew
local amd_2 = amd.amd_2

function amd.amd_1(n, Ap, Ai, P, Pinv, Len, slen, S, Control, Info)
    local i, j, p, pfree, iwlen, pj, p1, p2, pj2, Iw, Pe, Nv, Head, Elen, Degree, W, Sp, Tp

    -- construct the matrix for AMD_2

    iwlen = slen - 6 * n
    -- s = S ; Pe = s ; s += n ; ... ; Iw = s ; s += iwlen ; (separate vectors in the port)
    Pe = vecNew(n, 0)
    Nv = vecNew(n, 0)
    Head = vecNew(n, 0)
    Elen = vecNew(n, 0)
    Degree = vecNew(n, 0)
    W = vecNew(n, 0)
    Iw = vecNew(iwlen, 0)

    -- construct the pointers for A+A'
    Sp = Nv -- use Nv and W as workspace for Sp and Tp [
    Tp = W
    pfree = 0
    for j = 0, n - 1 do
        Pe[j] = pfree
        Sp[j] = pfree
        pfree = pfree + Len[j]
    end

    -- Note that this restriction on iwlen is slightly more restrictive than what is strictly
    -- required in AMD_2. AMD_2 can operate with no elbow room at all, but it will be very
    -- slow. For better performance, at least size-n elbow room is enforced.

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
                -- entry A (j,k) in the strictly upper triangular part
                Iw[Sp[j]] = k
                Sp[j] = Sp[j] + 1
                Iw[Sp[k]] = j
                Sp[k] = Sp[k] + 1
                p = p + 1
            elseif j == k then
                -- skip the diagonal
                p = p + 1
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
                    -- A (i,j) is only in the lower part, not in upper
                    Iw[Sp[i]] = j
                    Sp[i] = Sp[i] + 1
                    Iw[Sp[j]] = i
                    Sp[j] = Sp[j] + 1
                    pj = pj + 1
                elseif i == k then
                    -- entry A (k,j) in lower part and A (j,k) in upper
                    pj = pj + 1
                    break
                else -- i > k
                    -- consider this entry later, when k advances to i
                    break
                end
            end
            Tp[j] = pj
        end
        Tp[k] = p
    end

    -- clean up, for remaining mismatched entries
    for j = 0, n - 1 do
        for pj = Tp[j], Ap[j + 1] - 1 do
            i = Ai[pj]

            -- A (i,j) is only in the lower part, not in upper
            Iw[Sp[i]] = j
            Sp[i] = Sp[i] + 1
            Iw[Sp[j]] = i
            Sp[j] = Sp[j] + 1
        end
    end

    -- Tp and Sp no longer needed ]

    -- order the matrix

    amd_2(n, Pe, Iw, Len, iwlen, pfree,
        Nv, Pinv, P, Head, Elen, Degree, W, Control, Info)
end
