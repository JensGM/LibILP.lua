-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/cupdlp/glbopts.h, HiGHS 1.16.0. MIT licence.
--
-- The global options of cuPDLP-C: return codes, the allocation macros and
-- the small numeric macros. cuPDLP-C is C: its functions keep their C names
-- in the namespace table H.cupdlp, its enumerators and macros are fields of
-- that table too.
--
-- Memory: a C array made by malloc/calloc is a vector of src/util/HighsVec.lua
-- (zero-based, its length in n); malloc's array starts as zeros where C's is
-- uninitialised. free() becomes dropping the reference. The GPU branches
-- (#ifndef CUPDLP_CPU) are not ported: the port is the CPU build.
local H = LibILP.highs

H.cupdlp = H.cupdlp or {}
local C = H.cupdlp

local vecNew = H.vecNew

-- return code
C.RETCODE_OK = 0
C.RETCODE_FAILED = 1
C.BOOL = 1

C.cupdlp_VERSION = "1.0.0"

-- cupdlp_NULL is a null pointer: nil
C.cupdlp_NULL = nil

-- typedef double cupdlp_float; typedef int cupdlp_int (no DLONG, no SFLOAT)
-- INFINITY is math.huge

function C.MAX(a, b) if a > b then return a end return b end
function C.MIN(a, b) if a < b then return a end return b end
function C.ABS(x) if x < 0 then return -x end return x end

C.POWF = function(x, y) return x ^ y end
C.SQRTF = math.sqrt

-- CUPDLP_INIT_DOUBLE, CUPDLP_INIT_ZERO_DOUBLE, cupdlp_init_zero_vec_double,
-- cupdlp_init_zero_vec_int: an array of size zeros (allocation cannot fail)
function C.cupdlp_init_zero_vec(size) return vecNew(size, 0) end

-- CUPDLP_COPY_VEC(dst, src, type, size), cupdlp_copy: memcpy, with optional
-- offsets into dst and src where C passes dst + k or src + k
function C.CUPDLP_COPY_VEC(dst, src, size, dst_off, src_off)
    dst_off = dst_off or 0
    src_off = src_off or 0
    for i = 0, size - 1 do dst[dst_off + i] = src[src_off + i] end
end
C.cupdlp_copy = C.CUPDLP_COPY_VEC

-- CUPDLP_ZERO_VEC(var, type, size), cupdlp_zero: memset 0
function C.CUPDLP_ZERO_VEC(var, size)
    for i = 0, size - 1 do var[i] = 0 end
end
C.cupdlp_zero = C.CUPDLP_ZERO_VEC

C.EPS_TOL = 1E-18
C.EPS = 1E-8 -- for condition number in subnp
function C.SAFEDIV_POS(X, Y)
    if Y < C.EPS_TOL then return X / C.EPS_TOL end
    return X / Y
end

C.CONVERGED_INTERVAL = 1
C.INDETERMINATE_TOL = 1e-9

C.OUR_DBL_MAX = 1E+20
