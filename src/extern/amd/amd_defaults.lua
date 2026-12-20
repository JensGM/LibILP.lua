-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd_defaults.c, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2022, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- User-callable. Sets default control parameters for AMD. See amd.h for details.
--
--   H.amd.amd_defaults(Control)    Control: an H.vec of size AMD_CONTROL, or nil
local H = LibILP.highs
local amd = H.amd

local AMD_CONTROL, AMD_DENSE, AMD_AGGRESSIVE = amd.AMD_CONTROL, amd.AMD_DENSE, amd.AMD_AGGRESSIVE
local AMD_DEFAULT_DENSE, AMD_DEFAULT_AGGRESSIVE = amd.AMD_DEFAULT_DENSE, amd.AMD_DEFAULT_AGGRESSIVE

function amd.amd_defaults(Control)
    if Control ~= nil then
        for i = 0, AMD_CONTROL - 1 do
            Control[i] = 0
        end
        Control[AMD_DENSE] = AMD_DEFAULT_DENSE
        Control[AMD_AGGRESSIVE] = AMD_DEFAULT_AGGRESSIVE
    end
end
