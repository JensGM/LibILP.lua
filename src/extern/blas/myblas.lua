-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/blas/myblas.cpp, HiGHS 1.16.0. MIT licence.
--
--   n = H.blas.highs_openblas_set_num_threads(num_threads)
--
-- Returns the number of threads used by OpenBLAS after setting them, or -1 if OpenBLAS is not
-- used. If num_threads <= 0, the number of threads is not changed and is just returned. The
-- port's BLAS is the Lua one of mycblas.lua, not OpenBLAS (HIPO_USES_OPENBLAS is not set), so
-- this returns -1.
local H = LibILP.highs

H.blas = H.blas or {}

function H.blas.highs_openblas_set_num_threads(num_threads)
    return -1
end
