-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/cupdlp/cupdlp_defs.h and cupdlp.h, HiGHS 1.16.0. MIT licence.
--
-- The definitions of cuPDLP-C: its parameters, enums and structs. The
-- structs (CUPDLPvec, CUPDLPcsc, CUPDLPwork, ...) are plain tables with the C
-- field names, made where C mallocs them; their arrays are vectors of
-- src/util/HighsVec.lua. A fixed C array of two pointers (x[2] in
-- CUPDLP_ITERATES) is a table with entries at 0 and 1.
--
-- cupdlp.h only includes this file and the CUDA headers.
local H = LibILP.highs

H.cupdlp = H.cupdlp or {}
local C = H.cupdlp

-- An enum: its enumerators are fields of C, and of a table named as the enum
local function enum(name, list)
    local values = {}
    for value, enumerator in ipairs(list) do
        values[enumerator] = value - 1
        C[enumerator] = value - 1
    end
    C[name] = values
end

C.PDHG_USE_TIMERS = 1
C.USE_MY_BLAS = 1
C.USE_KERNELS = 1

C.PDHG_STEPSIZE_REDUCTION_EXP = 0.3 -- Parameters in PDLP adaptive linesearch
C.PDHG_STEPSIZE_GROWTH_EXP = 0.6
C.PDHG_DISPLAY_TERMINATION_CHECK = 1

C.PDHG_PROJECT_INITIAL_X = 0

C.CUPDLP_DEBUG_INTERVAL = 40
C.CUPDLP_RELEASE_INTERVAL = 40
C.CUPDLP_DUMP_ITERATES_STATS = 1
C.CUPDLP_DUMP_LINESEARCH_STATS = 1
C.CUPDLP_INEXACT_EPS = 1e-4

C.PDLP_DEBUG_LOG = 0
-- CUPDLP_DEBUG is not defined in a release build of HiGHS
C.CUPDLP_DEBUG = false

enum("termination_code", {
    "OPTIMAL",
    "INFEASIBLE",
    "UNBOUNDED",
    "INFEASIBLE_OR_UNBOUNDED",
    "TIMELIMIT_OR_ITERLIMIT",
    "FEASIBLE",
})

enum("termination_iterate", { "LAST_ITERATE", "AVERAGE_ITERATE" })

enum("pdhg_linesearch", { "PDHG_FIXED_LINESEARCH", "PDHG_MALITSKY_POCK_LINESEARCH", "PDHG_ADAPTIVE_LINESEARCH" })

enum("pdhg_restart", { "PDHG_WITHOUT_RESTART", "PDHG_GPU_RESTART", "PDHG_CPU_RESTART" })

enum("CUPDLP_DEVICE", { "CPU", "SINGLE_GPU", "MULTI_GPU" })

enum("CUPDLP_MATRIX_FORMAT", { "DENSE", "CSR", "CSC", "CSR_CSC" })

enum("CUPDLP_INT_USER_PARAM_INDEX", {
    "N_ITER_LIM",
    "IF_SCALING",
    "I_SCALING_METHOD",
    "E_LINE_SEARCH_METHOD",
    "E_RESTART_METHOD",
    "IF_RUIZ_SCALING",
    "IF_L2_SCALING",
    "IF_PC_SCALING",
    "N_LOG_LEVEL",
    "N_LOG_INTERVAL",
    "IF_PRESOLVE",
    "I_INF_NORM_ABS_LOCAL_TERMINATION",
    "N_INT_USER_PARAM",
})

enum("CUPDLP_FLOAT_USER_PARAM_INDEX", {
    "D_SCALING_LIMIT",
    "D_PRIMAL_TOL",
    "D_DUAL_TOL",
    "D_GAP_TOL",
    "D_FEAS_TOL",
    "D_TIME_LIM",
    "N_FLOAT_USER_PARAM",
})

-- The structs, as C leaves them after malloc: the fields are set by the
-- code that allocates them.
--   CUPDLPvec      { len, data }
--   CUPDLPdense    { nRows, nCols, data }
--   CUPDLPcsr      { nRows, nCols, nMatElem, rowMatBeg, rowMatIdx, rowMatElem }
--   CUPDLPcsc      { nRows, nCols, nMatElem, colMatBeg, colMatIdx, colMatElem, MatElemNormInf }
--   CUPDLPdata     { nRows, nCols, matrix_format, dense_matrix, csr_matrix, csc_matrix, device }
--   CUPDLPsettings, CUPDLPproblem, CUPDLPresobj, CUPDLPiterates, CUPDLPstepsize,
--   CUPDLPscaling, CUPDLPtimers, CUPDLPwork: the fields of cupdlp_defs.h
function C.newStruct() return {} end

-- struct DebugPdlpData
function C.DebugPdlpData()
    return { ax_norm = 0, aty_norm = 0, ax_average_norm = 0, aty_average_norm = 0, x_average_norm = 0 }
end
