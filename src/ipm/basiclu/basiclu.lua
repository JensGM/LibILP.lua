-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/basiclu.h, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2019 ERGO-Code.
--
-- BASICLU: the sparse LU factorisation and Forrest-Tomlin update that IPX uses. Everything of
-- BASICLU lives in the table H.basiclu under its C name: the functions (basiclu_factorize,
-- basiclu_obj_update, lu_pivot, ...) and the constants of this header (BASICLU_OK,
-- BASICLU_DIM, ...). One Lua file per .c/.h pair of highs/ipm/basiclu/, same name.
--
-- How the C is carried over, in every file of this directory:
--
--   * Arrays are zero-based tables, as in the C. The user arrays (istore, xstore, Li, Lx, Ui,
--     Ux, Wi, Wx, Bbegin, ...) can be H.vec tables; BASICLU never reads or changes their `n`.
--   * struct lu (lu_internal.h) is a table with the C field names. Its pointers into istore and
--     xstore are offsets: this.pinv is the position of pinv[0] in this.istore, so the C
--     `pinv[i]` is `istore[pinv + i]` (and `xstore[col_pivot + j]` for the doubles). The
--     pointers to the user arrays (this.Lindex, this.Wvalue, ...) are the tables themselves.
--   * An argument of an internal function that is a pointer into istore or xstore, or that may
--     be one (an offset pointer such as `Windex + jbegin`), is passed as two arguments: the
--     table and the offset. Arguments that always point to the start of a user array
--     (index, value) are the table alone.
--   * A pointer to a scalar that a function writes (lu_int *min_list, lu_int *flops,
--     double *norm) is an extra return value, after the declared one; where the C passes the
--     current value through it (an in-out scalar) the value is passed in as well. NULL is nil.
--   * `char trans` is a one-character string ("N", "T", "t").
--   * `lu_int x = <double>` truncates toward zero: trunc(x) in the code (lu_def.lua).
--   * assert() and the #ifndef NDEBUG blocks are not carried over (HiGHS is built with NDEBUG).
--   * The time limit: luTime() reads H.getWallTime() if it is there (otherwise the clock is 0),
--     and calls H.tick() (lu_internal.lua).
local H = LibILP.highs

local basiclu = H.basiclu or {}
H.basiclu = basiclu

-- BASICLU integer type: lu_int is a 32-bit int (HiGHS without HIGHSINT64).
basiclu.LU_INT_MAX = 2147483647
basiclu.LU_DOUBLE_INFINITY = math.huge

-- size of istore
basiclu.BASICLU_SIZE_ISTORE_1 = 1024
basiclu.BASICLU_SIZE_ISTORE_M = 21

-- size of xstore
basiclu.BASICLU_SIZE_XSTORE_1 = 1024
basiclu.BASICLU_SIZE_XSTORE_M = 4

-- ------------
-- status codes
-- ------------

basiclu.BASICLU_OK = 0
basiclu.BASICLU_REALLOCATE = 1
basiclu.BASICLU_WARNING_singular_matrix = 2
basiclu.BASICLU_WARNING_timeout = 3
basiclu.BASICLU_ERROR_invalid_store = -1
basiclu.BASICLU_ERROR_invalid_call = -2
basiclu.BASICLU_ERROR_argument_missing = -3
basiclu.BASICLU_ERROR_invalid_argument = -4
basiclu.BASICLU_ERROR_maximum_updates = -5
basiclu.BASICLU_ERROR_singular_update = -6

basiclu.BASICLU_ERROR_invalid_object = -8
basiclu.BASICLU_ERROR_out_of_memory = -9

-- ------------------------
-- public entries in xstore
-- ------------------------

-- user parameters
basiclu.BASICLU_MEMORYL = 1
basiclu.BASICLU_MEMORYU = 2
basiclu.BASICLU_MEMORYW = 3
basiclu.BASICLU_DROP_TOLERANCE = 4
basiclu.BASICLU_ABS_PIVOT_TOLERANCE = 5
basiclu.BASICLU_REL_PIVOT_TOLERANCE = 6
basiclu.BASICLU_BIAS_NONZEROS = 7
basiclu.BASICLU_MAXN_SEARCH_PIVOT = 8
basiclu.BASICLU_PAD = 9
basiclu.BASICLU_STRETCH = 10
basiclu.BASICLU_COMPRESSION_THRESHOLD = 11
basiclu.BASICLU_SPARSE_THRESHOLD = 12
basiclu.BASICLU_REMOVE_COLUMNS = 13
basiclu.BASICLU_SEARCH_ROWS = 14
basiclu.BASICLU_TIME_START = 15
basiclu.BASICLU_TIME_LIMIT = 16

-- user readable
basiclu.BASICLU_DIM = 64
basiclu.BASICLU_STATUS = 65
basiclu.BASICLU_ADD_MEMORYL = 66
basiclu.BASICLU_ADD_MEMORYU = 67
basiclu.BASICLU_ADD_MEMORYW = 68

basiclu.BASICLU_NUPDATE = 70
basiclu.BASICLU_NFORREST = 71
basiclu.BASICLU_NFACTORIZE = 72
basiclu.BASICLU_NUPDATE_TOTAL = 73
basiclu.BASICLU_NFORREST_TOTAL = 74
basiclu.BASICLU_NSYMPERM_TOTAL = 75
basiclu.BASICLU_LNZ = 76
basiclu.BASICLU_UNZ = 77
basiclu.BASICLU_RNZ = 78
basiclu.BASICLU_MIN_PIVOT = 79
basiclu.BASICLU_MAX_PIVOT = 80
basiclu.BASICLU_UPDATE_COST = 81
basiclu.BASICLU_TIME_FACTORIZE = 82
basiclu.BASICLU_TIME_SOLVE = 83
basiclu.BASICLU_TIME_UPDATE = 84
basiclu.BASICLU_TIME_FACTORIZE_TOTAL = 85
basiclu.BASICLU_TIME_SOLVE_TOTAL = 86
basiclu.BASICLU_TIME_UPDATE_TOTAL = 87
basiclu.BASICLU_LFLOPS = 88
basiclu.BASICLU_UFLOPS = 89
basiclu.BASICLU_RFLOPS = 90
basiclu.BASICLU_CONDEST_L = 91
basiclu.BASICLU_CONDEST_U = 92
basiclu.BASICLU_MAX_ETA = 93
basiclu.BASICLU_NORM_L = 94
basiclu.BASICLU_NORM_U = 95
basiclu.BASICLU_NORMEST_LINV = 96
basiclu.BASICLU_NORMEST_UINV = 97
basiclu.BASICLU_MATRIX_ONENORM = 98
basiclu.BASICLU_MATRIX_INFNORM = 99
basiclu.BASICLU_RESIDUAL_TEST = 111

basiclu.BASICLU_MATRIX_NZ = 100
basiclu.BASICLU_RANK = 101
basiclu.BASICLU_BUMP_SIZE = 102
basiclu.BASICLU_BUMP_NZ = 103
basiclu.BASICLU_NSEARCH_PIVOT = 104
basiclu.BASICLU_NEXPAND = 105
basiclu.BASICLU_NGARBAGE = 106
basiclu.BASICLU_FACTOR_FLOPS = 107
basiclu.BASICLU_TIME_SINGLETONS = 108
basiclu.BASICLU_TIME_SEARCH_PIVOT = 109
basiclu.BASICLU_TIME_ELIM_PIVOT = 110

basiclu.BASICLU_PIVOT_ERROR = 120

-- Moved from private entries in xstore
basiclu.BASICLU_RANKDEF = 261

-- -----------------------
-- user callable functions
-- -----------------------
--
-- basiclu_initialize, basiclu_factorize, basiclu_get_factors, basiclu_solve_dense,
-- basiclu_solve_sparse, basiclu_solve_for_update, basiclu_update and the basiclu_obj_*
-- functions are in the files of the same names (the basiclu_obj_* ones in basiclu_object.lua).
--
-- double basiclu_wallclock() is defined by IPX (ipm/ipx/basiclu_wrapper.cc), not here.
