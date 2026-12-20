-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/auxapi.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- This file contains various helper API routines for using METIS.
--
--   status = H.metis.METIS_SetDefaultOptions(options)
--
-- options: a table with room for METIS_NOPTIONS entries at 0 .. 12 (an H.vec); filled in
-- place. Also reachable as Highs_METIS_SetDefaultOptions, its name in HiGHS.
local H = LibILP.highs
local M = H.metis

-- This function sets the default values for the options.
-- options points to an array of size at least METIS_NOPTIONS.
function M.Highs_METIS_SetDefaultOptions(options)
    M.iset(M.METIS_NOPTIONS, -1, options)

    return M.METIS_OK
end
M.METIS_SetDefaultOptions = M.Highs_METIS_SetDefaultOptions
