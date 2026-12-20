-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/SuiteSparse_config.c and SuiteSparse_config.h, HiGHS 1.16.0. MIT licence.
-- SuiteSparse_config, Copyright (c) 2012-2023, Timothy A. Davis. All Rights Reserved.
-- SPDX-License-Identifier: BSD-3-clause
--
-- SuiteSparse configuration : memory manager
--
--   H.amd.SuiteSparse_malloc(nitems, size_of_item)   a new H.vec of max(nitems, 1) zeros
--   H.amd.SuiteSparse_free(p)                        returns nil
--
-- (Highs_SuiteSparse_malloc and Highs_SuiteSparse_free in HiGHS: the prefix HiGHS added to
-- avoid name clashes is dropped, as the functions live in H.amd.)
local H = LibILP.highs

H.amd = H.amd or {}
local amd = H.amd

amd.SUITESPARSE_DATE = "Nov 4, 2025"
amd.SUITESPARSE_MAIN_VERSION = 7
amd.SUITESPARSE_SUB_VERSION = 12
amd.SUITESPARSE_SUBSUB_VERSION = 1

-- pointer to allocated block of memory. The block is an H.vec of zeros (malloc leaves it
-- uninitialised); it cannot fail, as there is no size_t overflow in Lua.
function amd.SuiteSparse_malloc(nitems, size_of_item)
    if nitems < 1 then nitems = 1 end
    return H.vecNew(nitems, 0)
end

-- SuiteSparse_free: free wrapper, always returns NULL
function amd.SuiteSparse_free(p)
    return nil
end
