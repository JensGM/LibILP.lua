-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/GKlib/memory.c, HiGHS 1.16.0 (GKlib of METIS 5.2.1, Apache 2.0
-- licence). MIT licence.
--
-- This file contains various allocation routines. gk_free(&ptr) frees and sets the pointer to
-- NULL; Lua cannot reach the caller's variable, so gk_free returns nil and the caller assigns
-- it: x = gk_free(x).
local H = LibILP.highs
local M = H.metis

function M.gk_free(ptr1)
    return nil
end
