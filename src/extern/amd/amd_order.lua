-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd_order.c, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2022, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- User-callable AMD minimum degree ordering routine. See amd.h (and src/extern/amd/amd.lua)
-- for documentation.
--
--   status = H.amd.amd_order(n, Ap, Ai, P, Control, Info)
--
-- A is n-by-n; Ap: column pointers (H.vec of size n+1); Ai: row indices (size Ap [n]); P:
-- output permutation, an H.vec of size n filled in place (P [k] = i if row i is the kth
-- pivot); Control: H.vec of size AMD_CONTROL, or nil for the defaults; Info: H.vec of size
-- AMD_INFO filled in place, or nil. Returns AMD_OK, AMD_OK_BUT_JUMBLED, AMD_INVALID (or
-- AMD_OUT_OF_MEMORY, which cannot happen in the port).
local H = LibILP.highs
local amd = H.amd

local EMPTY = amd.EMPTY
local AMD_INFO, AMD_N, AMD_STATUS, AMD_NZ, AMD_MEMORY = amd.AMD_INFO, amd.AMD_N, amd.AMD_STATUS, amd.AMD_NZ,
    amd.AMD_MEMORY
local AMD_OK, AMD_INVALID, AMD_OUT_OF_MEMORY, AMD_OK_BUT_JUMBLED = amd.AMD_OK, amd.AMD_INVALID,
    amd.AMD_OUT_OF_MEMORY, amd.AMD_OK_BUT_JUMBLED
local amd_int_max, sizeof_amd_int = amd.amd_int_max, amd.sizeof_amd_int
local amd_valid, amd_preprocess, amd_aat, amd_1 = amd.amd_valid, amd.amd_preprocess, amd.amd_aat, amd.amd_1
local SuiteSparse_malloc, SuiteSparse_free = amd.SuiteSparse_malloc, amd.SuiteSparse_free
local floor, max = math.floor, math.max

function amd.amd_order(n, Ap, Ai, P, Control, Info)
    local Len, S, nz, Pinv, info, status, Rp, Ri, Cp, Ci, ok
    local nzaat, slen
    local mem = 0

    -- clear the Info array, if it exists
    info = Info ~= nil
    if info then
        for i = 0, AMD_INFO - 1 do
            Info[i] = EMPTY
        end
        Info[AMD_N] = n
        Info[AMD_STATUS] = AMD_OK
    end

    -- make sure inputs exist and n is >= 0
    if Ai == nil or Ap == nil or P == nil or n < 0 then
        if info then Info[AMD_STATUS] = AMD_INVALID end
        return AMD_INVALID -- arguments are invalid
    end

    if n == 0 then
        return AMD_OK -- n is 0 so there's nothing to do
    end

    nz = Ap[n]
    if info then
        Info[AMD_NZ] = nz
    end
    if nz < 0 then
        if info then Info[AMD_STATUS] = AMD_INVALID end
        return AMD_INVALID
    end

    -- check if n or nz will cause integer overflow
    if n >= floor(amd_int_max / sizeof_amd_int) or nz >= floor(amd_int_max / sizeof_amd_int) then
        if info then Info[AMD_STATUS] = AMD_OUT_OF_MEMORY end
        return AMD_OUT_OF_MEMORY -- problem too large
    end

    -- check the input matrix: AMD_OK, AMD_INVALID, or AMD_OK_BUT_JUMBLED
    status = amd_valid(n, n, Ap, Ai)

    if status == AMD_INVALID then
        if info then Info[AMD_STATUS] = AMD_INVALID end
        return AMD_INVALID -- matrix is invalid
    end

    -- allocate two size-n integer workspaces
    local nn = n
    Len = SuiteSparse_malloc(nn, sizeof_amd_int)
    Pinv = SuiteSparse_malloc(nn, sizeof_amd_int)
    mem = mem + n
    mem = mem + n
    -- (the out-of-memory branch cannot be taken: SuiteSparse_malloc does not fail in the port)

    if status == AMD_OK_BUT_JUMBLED then
        -- sort the input matrix and remove duplicate entries

        Rp = SuiteSparse_malloc(nn + 1, sizeof_amd_int)
        Ri = SuiteSparse_malloc(nz, sizeof_amd_int)
        mem = mem + (n + 1)
        mem = mem + max(nz, 1)
        -- use Len and Pinv as workspace to create R = A'
        amd_preprocess(n, Ap, Ai, Rp, Ri, Len, Pinv)
        Cp = Rp
        Ci = Ri
    else
        -- order the input matrix as-is. No need to compute R = A' first
        Rp = nil
        Ri = nil
        Cp = Ap
        Ci = Ai
    end

    -- determine the symmetry and count off-diagonal nonzeros in A+A'

    nzaat = amd_aat(n, Cp, Ci, Len, P, Info)

    -- allocate workspace for matrix, elbow room, and 6 size-n vectors

    S = nil
    slen = nzaat -- space for matrix
    ok = true -- (check for size_t overflow: cannot overflow in Lua)
    slen = slen + floor(nzaat / 5) -- add elbow room
    for i = 0, 6 do
        slen = slen + nn -- size-n elbow room, 6 size-n work
    end
    mem = mem + slen
    -- S = SuiteSparse_malloc (slen, sizeof (amd_int)): amd_1 makes its own vectors in the port
    -- (see amd_1.lua), so S is not allocated
    if info then
        -- memory usage, in bytes.
        Info[AMD_MEMORY] = mem * sizeof_amd_int
    end

    -- order the matrix

    amd_1(n, Cp, Ci, P, Pinv, Len, slen, S, Control, Info)

    -- free the workspace

    Rp = SuiteSparse_free(Rp)
    Ri = SuiteSparse_free(Ri)
    Len = SuiteSparse_free(Len)
    Pinv = SuiteSparse_free(Pinv)
    S = SuiteSparse_free(S)
    if info then Info[AMD_STATUS] = status end
    return status -- successful ordering
end
