-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/GKlib/error.c, HiGHS 1.16.0 (GKlib of METIS 5.2.1, Apache 2.0
-- licence). MIT licence.
--
-- Various error-handling functions. gk_errexit aborts in C; here it raises an error.
local H = LibILP.highs
local M = H.metis

function M.gk_errexit(f_str, ...)
    error("METIS: " .. tostring(f_str), 2)
end
