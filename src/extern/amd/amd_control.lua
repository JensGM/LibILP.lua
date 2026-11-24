-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd_control.c, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2022, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- User-callable. Prints the control parameters for AMD. See amd.h for details. If the Control
-- array is not present, the defaults are printed instead.
--
--   H.amd.amd_control(Control)    Control: an H.vec of size AMD_CONTROL, or nil
--
-- HiGHS prints only in a debug build (HIGHS_ORDERING_PRINT is empty with NDEBUG); the port
-- prints nothing (PORTING.md: no output), so this reads the settings and does nothing else.
local H = LibILP.highs
local amd = H.amd

local AMD_DENSE, AMD_AGGRESSIVE = amd.AMD_DENSE, amd.AMD_AGGRESSIVE
local AMD_DEFAULT_DENSE, AMD_DEFAULT_AGGRESSIVE = amd.AMD_DEFAULT_DENSE, amd.AMD_DEFAULT_AGGRESSIVE

function amd.amd_control(Control)
    local alpha, aggressive
    if Control ~= nil then
        alpha = Control[AMD_DENSE]
        aggressive = Control[AMD_AGGRESSIVE] ~= 0
    else
        alpha = AMD_DEFAULT_DENSE
        aggressive = AMD_DEFAULT_AGGRESSIVE
    end
    -- HIGHS_ORDERING_PRINT of the version, alpha, the dense rule, aggressive absorption and
    -- the size of the AMD integer: dropped
end
