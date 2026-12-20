-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/metis.h and extern/HighsMetis.h, HiGHS 1.16.0 (METIS 5.2.1 as
-- trimmed for HiGHS, Apache 2.0 licence, see extern/metis/LICENSE.txt). MIT licence.
--
-- The copy of METIS that HiGHS bundles, for the nested dissection ordering of HiPO. Everything
-- of it lives in H.metis (called M in its files), under the C names: the functions under the
-- plain names of the source (Balance2Way, genmmd, rpqInsert, ...: the names before the
-- Highs_metis_ renaming of metis_mangle.h), the public ones as they are defined
-- (Highs_METIS_NodeND, Highs_METIS_SetDefaultOptions) and also as METIS_NodeND and
-- METIS_SetDefaultOptions. Constants and enumerators are fields too (METIS_OK,
-- METIS_OPTION_SEED, METIS_CTYPE_SHEM, ...).
--
-- How the C is carried over (the same in every file of src/extern/metis):
--
--   * idx_t is a whole Lua number (int32_t in HiGHS's default build, IDXTYPEWIDTH 32), and
--     integer arithmetic on it is exact; idx_t division truncates (M.idiv), and a conversion
--     from double to idx_t truncates (M.idx_t).
--   * real_t is float (REALTYPEWIDTH 32). Where the C stores into a real_t, or does arithmetic
--     in float (both operands float or integer), the result is rounded to single precision with
--     M.real_t, so that the comparisons on balance come out as in C. Where a double constant
--     takes part (0.5*x, 1.0/x), the arithmetic is double, as in C.
--   * Arrays are zero-based tables (H.vec style; the `n` field is set where one is made).
--     malloc and the workspace give new tables; free drops the reference. Where the C passes a
--     pointer into the middle of an array, the Lua function takes the array and an offset,
--     right after it (isum(n, x, xo, incx), icopy(n, a, ao, b, bo), ...).
--   * A pointer to a scalar that a function writes is an extra return value, in parameter
--     order; one that it reads and writes (the generator state, mmdupd's mdeg and tag) is
--     passed in and returned.
--   * Structs are tables with the C field names (graph_t, ctrl_t, rpq_t, gk_mcore_t; ikv_t and
--     rkv_t are { key = , val = }). An assignment of a whole struct copies its fields.
--   * HIGHS_ORDERING_PRINT and the IFSET(dbglvl, ...) reports print nothing; the Print*
--     functions are empty.
local H = LibILP.highs

local M = H.metis or {}
H.metis = M

local floor, ceil, frexp, ldexp = math.floor, math.ceil, math.frexp, math.ldexp

-- HighsMetis.h
M.IDXTYPEWIDTH = 32
M.METIS_NOPTIONS = 13

-- Return codes
M.METIS_OK = 1
M.METIS_ERROR_INPUT = -2
M.METIS_ERROR_MEMORY = -3
M.METIS_ERROR = -4

-- Options codes (i.e., options[])
M.METIS_OPTION_CTYPE = 0
M.METIS_OPTION_IPTYPE = 1
M.METIS_OPTION_RTYPE = 2
M.METIS_OPTION_DBGLVL = 3
M.METIS_OPTION_NITER = 4
M.METIS_OPTION_SEED = 5
M.METIS_OPTION_COMPRESS = 6
M.METIS_OPTION_CCORDER = 7
M.METIS_OPTION_PFACTOR = 8
M.METIS_OPTION_NSEPS = 9
M.METIS_OPTION_UFACTOR = 10
M.METIS_OPTION_DROPEDGES = 11
M.METIS_OPTION_NO2HOP = 12

-- metis.h
M.REALTYPEWIDTH = 32
M.IDX_MAX = 2147483647
M.IDX_MIN = -2147483648
M.REAL_MAX = 3.4028234663852886e38 -- FLT_MAX
M.REAL_MIN = 1.1754943508222875e-38 -- FLT_MIN
M.REAL_EPSILON = 1.1920928955078125e-07 -- FLT_EPSILON

M.METIS_VER_MAJOR = 5
M.METIS_VER_MINOR = 2
M.METIS_VER_SUBMINOR = 1

-- Operation type codes
M.METIS_OP_OMETIS = 0

-- Coarsening Schemes
M.METIS_CTYPE_RM = 0
M.METIS_CTYPE_SHEM = 1

-- Initial partitioning schemes
M.METIS_IPTYPE_EDGE = 0
M.METIS_IPTYPE_NODE = 1

-- Refinement schemes
M.METIS_RTYPE_SEP2SIDED = 0
M.METIS_RTYPE_SEP1SIDED = 1

-- Debug Levels
M.METIS_DBG_INFO = 1 -- Shows various diagnostic messages
M.METIS_DBG_COARSEN = 2 -- Show the coarsening progress
M.METIS_DBG_REFINE = 4 -- Show the refinement progress
M.METIS_DBG_IPART = 8 -- Show info on initial partitioning
M.METIS_DBG_MOVEINFO = 16 -- Show info on vertex moves during refinement
M.METIS_DBG_SEPINFO = 32 -- Show info on vertex moves during sep refinement

-- iabs and rabs
M.iabs = math.abs
M.rabs = math.abs

-- The C conversions, which Lua has no types for.

-- (real_t)x: x rounded to the nearest float, ties to even (as the FPU does). Values that are
-- not finite, zero, or outside the range of normal floats are left as they are: METIS's never
-- are (they are weights and ratios of weights).
function M.real_t(x)
    if H.isnan(x) or x == 0 or x == math.huge or x == -math.huge then return x end
    local m, e = frexp(x) -- x = m * 2^e, 0.5 <= |m| < 1
    local s = m * 16777216 -- 2^24: the float's mantissa
    local r = floor(s + 0.5)
    if r - s == 0.5 and r % 2 == 1 then r = r - 1 end -- a tie goes to even
    return ldexp(r, e - 24)
end

-- (idx_t)x for a double x: truncation towards zero.
function M.idx_t(x)
    if x >= 0 then return floor(x) end
    return ceil(x)
end

-- a/b on idx_t: truncation towards zero; a division by zero traps in C, here it raises.
function M.idiv(a, b)
    if b == 0 then error("METIS: integer division by zero", 2) end
    local q = a / b
    if q >= 0 then return floor(q) end
    return ceil(q)
end

-- a%b on idx_t: the sign of a, as in C.
function M.imod(a, b)
    if b == 0 then error("METIS: integer division by zero", 2) end
    local r = math.fmod(a, b)
    return r
end
