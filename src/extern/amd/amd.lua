-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/amd/amd.h and amd_internal.h, HiGHS 1.16.0. MIT licence.
-- AMD, Copyright (c) 1996-2024, Timothy A. Davis, Patrick R. Amestoy, and Iain S. Duff.
-- All Rights Reserved. SPDX-License-Identifier: BSD-3-clause
--
-- AMD finds a symmetric ordering P of a matrix A so that the Cholesky factorization of P*A*P'
-- has fewer nonzeros and takes less work than the Cholesky factorization of A. If A is not
-- symmetric, then it performs its ordering on the matrix A+A'. The method is based on the
-- approximate minimum degree algorithm, discussed in Amestoy, Davis, and Duff, "An approximate
-- degree ordering algorithm", SIAM Journal of Matrix Analysis and Applications, vol. 17, no.
-- 4, pp. 886-905, 1996. See amd.h for the documentation of amd_order, its Control and Info
-- arrays.
--
-- The functions are in H.amd under their C names without the prefix HiGHS gave them
-- (Highs_amd_order is H.amd.amd_order); the constants of amd.h and amd_internal.h are fields
-- of H.amd (H.amd.AMD_OK, H.amd.AMD_INFO, H.amd.EMPTY). Arrays are H.vec tables, zero-based;
-- a NULL array is nil. amd_int is HighsInt in its 32-bit form (HiGHS's default), so
-- amd_int_max is INT_MAX.
local H = LibILP.highs

H.amd = H.amd or {}
local amd = H.amd

-- typedef int amd_int (HIGHSINT64 is not set)
amd.amd_int_max = 2147483647
-- sizeof (amd_int), used for Info [AMD_MEMORY]
amd.sizeof_amd_int = 4

amd.AMD_CONTROL = 5 -- size of Control array
amd.AMD_INFO = 20 -- size of Info array

-- contents of Control
amd.AMD_DENSE = 0 -- "dense" if degree > Control [0] * sqrt (n)
amd.AMD_AGGRESSIVE = 1 -- do aggressive absorption if Control [1] != 0

-- default Control settings
amd.AMD_DEFAULT_DENSE = 10.0 -- default "dense" degree 10*sqrt(n)
amd.AMD_DEFAULT_AGGRESSIVE = 1 -- do aggressive absorption by default

-- contents of Info
amd.AMD_STATUS = 0 -- return value of amd_order and amd_l_order
amd.AMD_N = 1 -- A is n-by-n
amd.AMD_NZ = 2 -- number of nonzeros in A
amd.AMD_SYMMETRY = 3 -- symmetry of pattern (1 is sym., 0 is unsym.)
amd.AMD_NZDIAG = 4 -- # of entries on diagonal
amd.AMD_NZ_A_PLUS_AT = 5 -- nz in A+A'
amd.AMD_NDENSE = 6 -- number of "dense" rows/columns in A
amd.AMD_MEMORY = 7 -- amount of memory used by AMD
amd.AMD_NCMPA = 8 -- number of garbage collections in AMD
amd.AMD_LNZ = 9 -- approx. nz in L, excluding the diagonal
amd.AMD_NDIV = 10 -- number of fl. point divides for LU and LDL'
amd.AMD_NMULTSUBS_LDL = 11 -- number of fl. point (*,-) pairs for LDL'
amd.AMD_NMULTSUBS_LU = 12 -- number of fl. point (*,-) pairs for LU
amd.AMD_DMAX = 13 -- max nz. in any column of L, incl. diagonal

-- return values of AMD
amd.AMD_OK = 0 -- success
amd.AMD_OUT_OF_MEMORY = -1 -- malloc failed, or problem too large
amd.AMD_INVALID = -2 -- input arguments are not valid
-- input matrix is OK for amd_order, but columns were not sorted, and/or duplicate entries
-- were present. AMD had to do extra work before ordering the matrix. This is a warning, not
-- an error.
amd.AMD_OK_BUT_JUMBLED = 1

amd.AMD_DATE = "July 25, 2025"
amd.AMD_MAIN_VERSION = 3
amd.AMD_SUB_VERSION = 3
amd.AMD_SUBSUB_VERSION = 4

-- amd_internal.h
--
-- FLIP is a "negation about -1", and is used to mark an integer i that is normally
-- non-negative. FLIP (EMPTY) is EMPTY. FLIP of a number > EMPTY is negative, and FLIP of a
-- number < EMTPY is positive. FLIP (FLIP (i)) = i for all integers i. UNFLIP (i) is >= EMPTY.
amd.EMPTY = -1
function amd.FLIP(i) return -i - 2 end
function amd.UNFLIP(i) if i < -1 then return -i - 2 end return i end
amd.TRUE = 1
amd.FALSE = 0
