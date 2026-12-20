-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd_info.c, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2022, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- User-callable. Prints the output statistics for AMD. See amd.h for details. If the Info
-- array is not present, nothing is printed.
--
--   H.amd.amd_info(Info)    Info: an H.vec of size AMD_INFO, or nil
--
-- HiGHS prints only in a debug build (HIGHS_ORDERING_PRINT is empty with NDEBUG); the port
-- prints nothing (PORTING.md: no output), so only the reading of Info is left.
local H = LibILP.highs
local amd = H.amd

function amd.amd_info(Info)
    -- HIGHS_ORDERING_PRINT of the version: dropped
    if not Info then
        return
    end
    local n = Info[amd.AMD_N]
    local ndiv = Info[amd.AMD_NDIV]
    local nmultsubs_ldl = Info[amd.AMD_NMULTSUBS_LDL]
    local nmultsubs_lu = Info[amd.AMD_NMULTSUBS_LU]
    local lnz = Info[amd.AMD_LNZ]
    local lnzd = (n >= 0 and lnz >= 0) and (n + lnz) or (-1)
    -- the status, the statistics about the input matrix, AMD's behaviour, the ordering quality
    -- and the flop counts are printed in HiGHS's debug build: dropped
end
