-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/cupdlp/cupdlp_utils.c and cupdlp_utils.h, HiGHS 1.16.0. MIT licence.
--
-- Allocation, parameters, clearing, matrix conversions and the clock of
-- cuPDLP-C.
--
-- Calling conventions of this file:
--   * A function that fills a pointer to a new struct returns the retcode and
--     the struct: `local retcode, csc = csc_create()`; PDHG_Create(lp,
--     scaling) returns retcode, w. PDHG_Destroy(w) takes the work itself.
--   * The *_clear functions drop what C frees (the tables are left to the
--     garbage collector).
--   * The parameter arrays (ifChangeIntParam, intParam, ...) are zero-based
--     tables indexed by the enumerators of cupdlp_defs.
--   * Printing is dropped (no output in the port): PDHG_PrintPDHGParam,
--     PDHG_PrintHugeCUPDHG, PDHG_PrintUserParamHelper, vecPrint, vecIntPrint,
--     PDHG_Dump_Stats, csrPrintDense, cscPrintDense do nothing. The
--     debugPdlp* functions write to a FILE*, which the port never has
--     (PDLP_DEBUG_LOG is 0), so they return at once as the original does for
--     a null file. writeJson and writeSol write files: not ported.
--   * getTimeStamp() is time(NULL) in the original (whole seconds): here the
--     whole seconds of H.getWallTime() when the test support or the game has
--     set it, otherwise 0.
local H = LibILP.highs

H.cupdlp = H.cupdlp or {}
local C = H.cupdlp

local vecNew = H.vecNew
local math_floor, math_sqrt = math.floor, math.sqrt
local INFINITY = math.huge
local INT_MAX = 2147483647

local function MAX(a, b) if a > b then return a end return b end

function C.dense_clear(dense)
    if dense then dense.data = nil end
end

function C.csc_clear(csc)
    if csc then
        csc.colMatBeg = nil
        csc.colMatIdx = nil
        csc.colMatElem = nil
    end
    return 0
end

function C.csc_clear_host(csc)
    return C.csc_clear(csc)
end

function C.csr_clear(csr)
    if csr then
        csr.rowMatBeg = nil
        csr.rowMatIdx = nil
        csr.rowMatElem = nil
    end
    return 0
end

function C.data_clear(data)
    if data then
        local f = data.matrix_format
        if f == C.DENSE then
            C.dense_clear(data.dense_matrix)
        elseif f == C.CSR then
            C.csr_clear(data.csr_matrix)
        elseif f == C.CSC then
            C.csc_clear(data.csc_matrix)
        elseif f == C.CSR_CSC then
            C.csr_clear(data.csr_matrix)
            C.csc_clear(data.csc_matrix)
        end
    end
end

function C.problem_clear(problem)
    if problem then
        if problem.data then C.data_clear(problem.data) end
        problem.data = nil
        problem.lower = nil
        problem.upper = nil
        problem.cost = nil
        problem.rhs = nil
        problem.hasLower = nil
        problem.hasUpper = nil
    end
end

function C.settings_clear(settings) end

function C.vec_clear(vec)
    if vec then vec.data = nil end
    return 0
end

function C.iterates_clear(iterates) end

function C.resobj_clear(resobj) end

function C.stepsize_clear(stepsize) end

function C.timers_clear(log_level, timers) end

function C.scaling_clear(scaling)
    if scaling then
        scaling.colScale = nil
        scaling.rowScale = nil
    end
end

function C.PDHG_Clear(w)
    -- The original frees the buffers, the iterates, the residuals, the
    -- timers, the settings and the step sizes; the problem and the scaling
    -- are left to the caller.
    w.colScale = nil
    w.rowScale = nil
    w.buffer = nil
    w.buffer2 = nil
    w.buffer3 = nil
    w.iterates = nil
    w.resobj = nil
    w.timers = nil
    w.settings = nil
    w.stepsize = nil
    return 0
end

function C.PDHG_PrintPDHGParam(w) end

function C.PDHG_PrintHugeCUPDHG() end

function C.PDHG_PrintUserParamHelper() C.PDHG_PrintHugeCUPDHG() end

-- argv is a zero-based table of strings; atoi/atof are tonumber, truncated for atoi
function C.getUserParam(argc, argv, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam)
    local retcode = C.RETCODE_OK

    -- set ifChangeIntParam and ifChangeFloatParam to false
    for i = 0, C.N_INT_USER_PARAM - 1 do ifChangeIntParam[i] = false end
    for i = 0, C.N_FLOAT_USER_PARAM - 1 do ifChangeFloatParam[i] = false end

    local function atoi(s)
        local value = tonumber(s:match("^%s*[-+]?%d+")) or 0
        return value
    end
    local function atof(s) return tonumber(s:match("^%s*(%S+)")) or 0.0 end

    local intNames = {
        ["-nIterLim"] = C.N_ITER_LIM, ["-ifScaling"] = C.IF_SCALING, ["-iScalingMethod"] = C.I_SCALING_METHOD,
        ["-eLineSearchMethod"] = C.E_LINE_SEARCH_METHOD, ["-eRestartMethod"] = C.E_RESTART_METHOD,
        ["-ifRuizScaling"] = C.IF_RUIZ_SCALING, ["-ifL2Scaling"] = C.IF_L2_SCALING,
        ["-ifPcScaling"] = C.IF_PC_SCALING, ["-nLogLevel"] = C.N_LOG_LEVEL, ["-nLogInt"] = C.N_LOG_INTERVAL,
        ["-ifPre"] = C.IF_PRESOLVE,
    }
    local floatNames = {
        ["-dScalingLimit"] = C.D_SCALING_LIMIT, ["-dPrimalTol"] = C.D_PRIMAL_TOL, ["-dDualTol"] = C.D_DUAL_TOL,
        ["-dGapTol"] = C.D_GAP_TOL, ["-dFeasTol"] = C.D_FEAS_TOL, ["-dTimeLim"] = C.D_TIME_LIM,
    }
    -- parse command line arguments
    for i = 0, argc - 2 do
        if argv[i] == "-h" then
            C.PDHG_PrintUserParamHelper()
            return C.RETCODE_FAILED
        end
        local index = intNames[argv[i]]
        if index then
            ifChangeIntParam[index] = true
            intParam[index] = atoi(argv[i + 1])
        else
            index = floatNames[argv[i]]
            if index then
                ifChangeFloatParam[index] = true
                floatParam[index] = atof(argv[i + 1])
            end
        end
    end
    return retcode
end

function C.settings_SetUserParam(settings, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam)
    local retcode = C.RETCODE_OK
    if ifChangeIntParam[C.N_ITER_LIM] then settings.nIterLim = intParam[C.N_ITER_LIM] end
    if ifChangeIntParam[C.N_LOG_LEVEL] then settings.nLogLevel = intParam[C.N_LOG_LEVEL] end
    if ifChangeIntParam[C.N_LOG_INTERVAL] then settings.nLogInterval = intParam[C.N_LOG_INTERVAL] end
    if ifChangeIntParam[C.IF_SCALING] then settings.ifScaling = intParam[C.IF_SCALING] end
    if ifChangeIntParam[C.I_SCALING_METHOD] then settings.iScalingMethod = intParam[C.I_SCALING_METHOD] end
    if ifChangeFloatParam[C.D_SCALING_LIMIT] then settings.dScalingLimit = floatParam[C.D_SCALING_LIMIT] end
    if ifChangeFloatParam[C.D_PRIMAL_TOL] then settings.dPrimalTol = floatParam[C.D_PRIMAL_TOL] end
    if ifChangeFloatParam[C.D_DUAL_TOL] then settings.dDualTol = floatParam[C.D_DUAL_TOL] end
    if ifChangeFloatParam[C.D_GAP_TOL] then settings.dGapTol = floatParam[C.D_GAP_TOL] end
    if ifChangeFloatParam[C.D_TIME_LIM] then settings.dTimeLim = floatParam[C.D_TIME_LIM] end
    if ifChangeIntParam[C.E_RESTART_METHOD] then settings.eRestartMethod = intParam[C.E_RESTART_METHOD] end
    return retcode
end

function C.resobj_SetUserParam(resobj, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam)
    if ifChangeFloatParam[C.D_FEAS_TOL] then resobj.dFeasTol = floatParam[C.D_FEAS_TOL] end
    return C.RETCODE_OK
end

function C.iterates_SetUserParam(iterates, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam)
    return C.RETCODE_OK
end

function C.stepsize_SetUserParam(stepsize, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam)
    if ifChangeIntParam[C.E_LINE_SEARCH_METHOD] then
        stepsize.eLineSearchMethod = intParam[C.E_LINE_SEARCH_METHOD]
    end
    return C.RETCODE_OK
end

function C.scaling_SetUserParam(scaling, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam)
    if ifChangeIntParam[C.IF_RUIZ_SCALING] then scaling.ifRuizScaling = intParam[C.IF_RUIZ_SCALING] end
    if ifChangeIntParam[C.IF_L2_SCALING] then scaling.ifL2Scaling = intParam[C.IF_L2_SCALING] end
    if ifChangeIntParam[C.IF_PC_SCALING] then scaling.ifPcScaling = intParam[C.IF_PC_SCALING] end
    return C.RETCODE_OK
end

function C.timers_SetUserParam(timers, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam)
    return C.RETCODE_OK
end

function C.PDHG_SetUserParam(w, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam)
    local settings = w.settings
    local stepsize = w.stepsize
    local resobj = w.resobj
    local iterates = w.iterates
    local scaling = w.scaling
    local timers = w.timers
    -- CUPDLP_CALL: on a failure, RETCODE_FAILED
    if C.settings_SetUserParam(settings, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam) ~= C.RETCODE_OK
        or C.stepsize_SetUserParam(stepsize, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam) ~= C.RETCODE_OK
        or C.resobj_SetUserParam(resobj, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam) ~= C.RETCODE_OK
        or C.iterates_SetUserParam(iterates, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam) ~= C.RETCODE_OK
        or C.scaling_SetUserParam(scaling, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam) ~= C.RETCODE_OK
        or C.timers_SetUserParam(timers, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam) ~= C.RETCODE_OK then
        return C.RETCODE_FAILED
    end
    C.PDHG_PrintPDHGParam(w)
    return C.RETCODE_OK
end

function C.settings_Alloc(settings)
    -- settings->nIterLim = INFINITY;
    settings.nIterLim = INT_MAX -- INFINITY cause bug on MacOS
    settings.nLogLevel = 2 -- Ensures that, by default, cuPDLP-C printing is unchanged
    settings.nLogInterval = 100
    -- settings->dTimeLim = INFINITY;
    settings.dTimeLim = 3600
    settings.ifScaling = 1 -- true
    settings.iScalingMethod = 3 -- no use
    settings.dScalingLimit = 5 -- no use
    settings.eRestartMethod = C.PDHG_GPU_RESTART

    -- termination criteria
    settings.dPrimalTol = 1e-4
    settings.dDualTol = 1e-4
    settings.dGapTol = 1e-4

    return C.RETCODE_OK
end

function C.resobj_Alloc(resobj, problem, ncols, nrows)
    local zero = C.cupdlp_init_zero_vec

    resobj.primalResidual = zero(nrows)
    resobj.dualResidual = zero(ncols)
    resobj.primalResidualAverage = zero(nrows)
    resobj.dualResidualAverage = zero(ncols)

    resobj.dSlackPos = zero(ncols)
    resobj.dSlackNeg = zero(ncols)
    resobj.dSlackPosAverage = zero(ncols)
    resobj.dSlackNegAverage = zero(ncols)
    resobj.dLowerFiltered = zero(ncols)
    resobj.dUpperFiltered = zero(ncols)

    resobj.primalInfeasRay = zero(ncols)
    resobj.primalInfeasConstr = zero(nrows)
    resobj.primalInfeasBound = zero(ncols)
    resobj.dualInfeasRay = zero(nrows)
    resobj.dualInfeasLbRay = zero(ncols)
    resobj.dualInfeasUbRay = zero(ncols)

    resobj.dualInfeasConstr = zero(ncols)

    C.cupdlp_filterlb(resobj.dLowerFiltered, problem.lower, -INFINITY, ncols)
    C.cupdlp_filterub(resobj.dUpperFiltered, problem.upper, INFINITY, ncols)

    -- initialization
    resobj.dFeasTol = 1e-8
    resobj.dPrimalObj = 0.0
    resobj.dDualObj = 0.0
    resobj.dDualityGap = 0.0
    resobj.dComplementarity = 0.0
    resobj.dPrimalFeas = 0.0
    resobj.dDualFeas = 0.0
    resobj.dRelObjGap = 0.0
    resobj.dPrimalObjAverage = 0.0
    resobj.dDualObjAverage = 0.0
    resobj.dDualityGapAverage = 0.0
    resobj.dComplementarityAverage = 0.0
    resobj.dPrimalFeasAverage = 0.0
    resobj.dDualFeasAverage = 0.0
    resobj.dRelObjGapAverage = 0.0
    resobj.dPrimalFeasLastRestart = 0.0
    resobj.dDualFeasLastRestart = 0.0
    resobj.dDualityGapLastRestart = 0.0
    resobj.dPrimalFeasLastCandidate = 0.0
    resobj.dDualFeasLastCandidate = 0.0
    resobj.dDualityGapLastCandidate = 0.0

    resobj.primalCode = C.FEASIBLE
    resobj.dualCode = C.FEASIBLE
    resobj.termInfeasIterate = C.LAST_ITERATE
    resobj.dPrimalInfeasObj = 0.0
    resobj.dDualInfeasObj = 0.0
    resobj.dPrimalInfeasRes = 1.0
    resobj.dDualInfeasRes = 1.0
    resobj.dPrimalInfeasObjAverage = 0.0
    resobj.dDualInfeasObjAverage = 0.0
    resobj.dPrimalInfeasResAverage = 1.0
    resobj.dDualInfeasResAverage = 1.0

    resobj.termCode = C.TIMELIMIT_OR_ITERLIMIT
    resobj.termIterate = C.LAST_ITERATE

    return C.RETCODE_OK
end

function C.iterates_Alloc(iterates, ncols, nrows)
    local zero = C.cupdlp_init_zero_vec
    iterates.nCols = ncols
    iterates.nRows = nrows

    iterates.xSum = zero(ncols)
    iterates.ySum = zero(nrows)
    iterates.xLastRestart = zero(ncols)
    iterates.yLastRestart = zero(nrows)

    -- CUPDLP_INIT_CUPDLP_VEC(iterates->x[0], 1) and so on
    iterates.x = { [0] = {}, [1] = {} }
    iterates.xAverage = {}
    iterates.y = { [0] = {}, [1] = {} }
    iterates.yAverage = {}
    iterates.ax = { [0] = {}, [1] = {} }
    iterates.axAverage = {}
    iterates.aty = { [0] = {}, [1] = {} }
    iterates.atyAverage = {}

    C.vec_Alloc(iterates.x[0], ncols)
    C.vec_Alloc(iterates.x[1], ncols)
    C.vec_Alloc(iterates.xAverage, ncols)
    C.vec_Alloc(iterates.y[0], nrows)
    C.vec_Alloc(iterates.y[1], nrows)
    C.vec_Alloc(iterates.yAverage, nrows)
    C.vec_Alloc(iterates.ax[0], nrows)
    C.vec_Alloc(iterates.ax[1], nrows)
    C.vec_Alloc(iterates.axAverage, nrows)
    C.vec_Alloc(iterates.aty[0], ncols)
    C.vec_Alloc(iterates.aty[1], ncols)
    C.vec_Alloc(iterates.atyAverage, ncols)

    -- initialization
    iterates.iLastRestartIter = 0
    iterates.dLastRestartDualityGap = 0.0
    iterates.dLastRestartBeta = 0.0

    return C.RETCODE_OK
end

function C.stepsize_Alloc(stepsize)
    stepsize.eLineSearchMethod = C.PDHG_ADAPTIVE_LINESEARCH

    -- initialization
    stepsize.nStepSizeIter = 0
    stepsize.dPrimalStep = 0.0
    stepsize.dDualStep = 0.0
    stepsize.dSumPrimalStep = 0.0
    stepsize.dSumDualStep = 0.0
    stepsize.dBeta = 0.0
    stepsize.dTheta = 0.0

    return C.RETCODE_OK
end

function C.timers_Alloc(timers)
    timers.nIter = 0
    timers.dSolvingTime = 0.0
    timers.dSolvingBeg = 0.0
    timers.dScalingTime = 0.0
    timers.dPresolveTime = 0.0

    -- PDHG_USE_TIMERS
    timers.dAtyTime = 0.0
    timers.dAxTime = 0.0
    timers.dComputeResidualsTime = 0.0
    timers.dUpdateIterateTime = 0.0
    timers.nAtyCalls = 0
    timers.nAxCalls = 0
    timers.nComputeResidualsCalls = 0
    timers.nUpdateIterateCalls = 0

    return C.RETCODE_OK
end

function C.vec_Alloc(vec, n)
    vec.data = C.cupdlp_init_zero_vec(n)
    vec.len = n
    return C.RETCODE_OK
end

function C.PDHG_Alloc(w)
    w.settings = {}
    w.resobj = {}
    w.iterates = {}
    w.stepsize = {}

    w.timers = {}
    C.timers_Alloc(w.timers)

    -- buffer
    w.buffer = {}
    C.vec_Alloc(w.buffer, w.problem.data.nRows)

    w.buffer2 = C.cupdlp_init_zero_vec(MAX(2048, MAX(w.problem.data.nCols, w.problem.data.nRows)))
    -- defined(CUPDLP_CPU)
    w.buffer3 = C.cupdlp_init_zero_vec(MAX(2048, MAX(w.problem.data.nCols, w.problem.data.nRows)))

    -- for scaling
    w.colScale = C.cupdlp_init_zero_vec(w.problem.data.nCols)
    w.rowScale = C.cupdlp_init_zero_vec(w.problem.data.nRows)

    C.settings_Alloc(w.settings)
    C.resobj_Alloc(w.resobj, w.problem, w.problem.data.nCols, w.problem.data.nRows)
    C.iterates_Alloc(w.iterates, w.problem.data.nCols, w.problem.data.nRows)
    C.stepsize_Alloc(w.stepsize)

    return C.RETCODE_OK
end

-- cupdlp_retcode PDHG_Create(CUPDLPwork **ww, CUPDLPproblem *lp, CUPDLPscaling *scaling): returns retcode, w
function C.PDHG_Create(lp, scaling)
    local w = {}
    w.problem = lp
    w.scaling = scaling
    return C.RETCODE_OK, w
end

function C.PDHG_Destroy(w)
    if w then C.PDHG_Clear(w) end
end

function C.PDHG_Init_Data(work) end

function C.my_clock()
    -- CUPDLP_TIMER: time(NULL)
    local timeee = 0
    if H.getWallTime then timeee = math_floor(H.getWallTime()) end
    return timeee
end

function C.getTimeStamp() return C.my_clock() end

function C.dense_copy(dst, src)
    dst.nRows = src.nRows
    dst.nCols = src.nCols
    C.cupdlp_copy(dst.data, src.data, src.nRows * src.nCols)
end

function C.csr_copy(dst, src)
    dst.nRows = src.nRows
    dst.nCols = src.nCols
    dst.nMatElem = src.nMatElem
    C.cupdlp_copy(dst.rowMatBeg, src.rowMatBeg, src.nRows + 1)
    C.cupdlp_copy(dst.rowMatIdx, src.rowMatIdx, src.nMatElem)
    C.cupdlp_copy(dst.rowMatElem, src.rowMatElem, src.nMatElem)
end

function C.csc_copy(dst, src)
    dst.nRows = src.nRows
    dst.nCols = src.nCols
    dst.nMatElem = src.nMatElem
    C.CUPDLP_COPY_VEC(dst.colMatBeg, src.colMatBeg, src.nCols + 1)
    C.CUPDLP_COPY_VEC(dst.colMatIdx, src.colMatIdx, src.nMatElem)
    C.CUPDLP_COPY_VEC(dst.colMatElem, src.colMatElem, src.nMatElem)
    return 0
end

function C.csr2csc(csc, csr)
    local cs_csr = C.cupdlp_dcs_spalloc(csr.nCols, csc.nRows, csc.nMatElem, 1, 0)
    C.cupdlp_copy(cs_csr.p, csr.rowMatBeg, csr.nRows + 1)
    C.cupdlp_copy(cs_csr.i, csr.rowMatIdx, csr.nMatElem)
    C.cupdlp_copy(cs_csr.x, csr.rowMatElem, csr.nMatElem)

    local cs_csc = C.cupdlp_dcs_transpose(cs_csr, 1)
    csc.nCols = cs_csc.m
    csc.nRows = cs_csc.n
    csc.nMatElem = cs_csc.nzmax
    C.cupdlp_copy(csc.colMatBeg, cs_csc.p, cs_csc.n + 1)
    C.cupdlp_copy(csc.colMatIdx, cs_csc.i, cs_csc.nzmax)
    C.cupdlp_copy(csc.colMatElem, cs_csc.x, cs_csc.nzmax)
end

function C.csc2csr(csr, csc)
    -- The transpose may need to be done on the GPU
    -- Currently, it is done on the CPU
    local cs_csc = C.cupdlp_dcs_spalloc(csc.nRows, csc.nCols, csc.nMatElem, 1, 0)
    C.cupdlp_copy(cs_csc.p, csc.colMatBeg, csc.nCols + 1)
    C.cupdlp_copy(cs_csc.i, csc.colMatIdx, csc.nMatElem)
    C.cupdlp_copy(cs_csc.x, csc.colMatElem, csc.nMatElem)

    local cs_csr = C.cupdlp_dcs_transpose(cs_csc, 1)
    csr.nCols = cs_csr.m
    csr.nRows = cs_csr.n
    csr.nMatElem = cs_csr.nzmax
    C.CUPDLP_COPY_VEC(csr.rowMatBeg, cs_csr.p, cs_csr.n + 1)
    C.CUPDLP_COPY_VEC(csr.rowMatIdx, cs_csr.i, cs_csr.nzmax)
    C.CUPDLP_COPY_VEC(csr.rowMatElem, cs_csr.x, cs_csr.nzmax)
    return 0
end

function C.dense2csr(csr, dense)
    csr.nRows = dense.nRows
    csr.nCols = dense.nCols
    local nnz = 0
    csr.rowMatBeg[0] = 0
    for iRow = 0, csr.nRows - 1 do
        for iCol = 0, csr.nCols - 1 do
            if dense.data[iCol * csr.nRows + iRow] ~= 0 then
                csr.rowMatIdx[nnz] = iCol
                csr.rowMatElem[nnz] = dense.data[iCol * csr.nRows + iRow]
                nnz = nnz + 1
            end
        end
        csr.rowMatBeg[iRow + 1] = nnz
    end
    csr.nMatElem = nnz
end

function C.dense2csc(csc, dense)
    csc.nRows = dense.nRows
    csc.nCols = dense.nCols
    local nnz = 0
    csc.colMatBeg[0] = 0
    for iCol = 0, csc.nCols - 1 do
        for iRow = 0, csc.nRows - 1 do
            if dense.data[iCol * csc.nRows + iRow] ~= 0 then
                csc.colMatIdx[nnz] = iRow
                csc.colMatElem[nnz] = dense.data[iCol * csc.nRows + iRow]
                nnz = nnz + 1
            end
        end
        csc.colMatBeg[iCol + 1] = nnz
    end
    csc.nMatElem = nnz
end

-- As in the original, the entry counter runs over the rows without looking
-- at rowMatBeg.
function C.csr2dense(dense, csr)
    dense.nRows = csr.nRows
    dense.nCols = csr.nCols
    local iMatElem = 0
    for iRow = 0, dense.nRows - 1 do
        for iCol = 0, dense.nCols - 1 do
            if iCol == csr.rowMatIdx[iMatElem] then
                dense.data[iRow * dense.nCols + iCol] = csr.rowMatElem[iMatElem]
                iMatElem = iMatElem + 1
            else
                dense.data[iRow * dense.nCols + iCol] = 0
            end
        end
    end
end

function C.csc2dense(dense, csc)
    dense.nRows = csc.nRows
    dense.nCols = csc.nCols
    local iMatElem = 0
    for iCol = 0, dense.nCols - 1 do
        for iRow = 0, dense.nRows - 1 do
            if iRow == csc.colMatIdx[iMatElem] then
                dense.data[iRow * dense.nCols + iCol] = csc.colMatElem[iMatElem]
                iMatElem = iMatElem + 1
            else
                dense.data[iRow * dense.nCols + iCol] = 0
            end
        end
    end
end

function C.dense_create() return C.RETCODE_OK, {} end

function C.csr_create() return C.RETCODE_OK, {} end

function C.csc_create() return C.RETCODE_OK, {} end

function C.dense_alloc_matrix(dense, nRows, nCols, src, src_matrix_format)
    dense.data = C.cupdlp_init_zero_vec(nRows * nCols)
    if src_matrix_format == C.DENSE then
        C.dense_copy(dense, src)
    elseif src_matrix_format == C.CSR then
        C.csr2dense(dense, src)
    elseif src_matrix_format == C.CSC then
        C.csc2dense(dense, src)
    end
    return C.RETCODE_OK
end

function C.csr_alloc_matrix(csr, nRows, nCols, src, src_matrix_format)
    local nnz = 0
    if src_matrix_format == C.DENSE then
        nnz = nRows * nCols
    elseif src_matrix_format == C.CSR or src_matrix_format == C.CSC then
        nnz = src.nMatElem
    end
    -- todo make sure this is right
    csr.rowMatBeg = C.cupdlp_init_zero_vec(nRows + 1)
    csr.rowMatIdx = C.cupdlp_init_zero_vec(nnz)
    csr.rowMatElem = C.cupdlp_init_zero_vec(nnz)

    if src_matrix_format == C.DENSE then
        C.dense2csr(csr, src)
    elseif src_matrix_format == C.CSR then
        C.csr_copy(csr, src)
    elseif src_matrix_format == C.CSC then
        C.csc2csr(csr, src)
    end
    return C.RETCODE_OK
end

function C.csc_alloc_matrix(csc, nRows, nCols, src, src_matrix_format)
    local nnz = 0
    if src_matrix_format == C.DENSE then
        nnz = nRows * nCols
    elseif src_matrix_format == C.CSR or src_matrix_format == C.CSC then
        nnz = src.nMatElem
    end

    csc.colMatBeg = C.cupdlp_init_zero_vec(nCols + 1)
    csc.colMatIdx = C.cupdlp_init_zero_vec(nnz)
    csc.colMatElem = C.cupdlp_init_zero_vec(nnz)

    if src_matrix_format == C.DENSE then
        C.dense2csc(csc, src)
    elseif src_matrix_format == C.CSR then
        C.csr2csc(csc, src)
    elseif src_matrix_format == C.CSC then
        C.csc_copy(csc, src)
    end
    return C.RETCODE_OK
end

function C.dense_alloc(dense, nRows, nCols, val)
    dense.nRows = nRows
    dense.nCols = nCols
    dense.data = C.cupdlp_init_zero_vec(nRows * nCols)
    C.CUPDLP_COPY_VEC(dense.data, val, nRows * nCols)
    return C.RETCODE_OK
end

function C.csr_alloc(csr, nRows, nCols, nnz, row_ptr, col_ind, val)
    csr.nRows = nRows
    csr.nCols = nCols
    csr.nMatElem = nnz
    csr.rowMatBeg = C.cupdlp_init_zero_vec(nRows + 1)
    csr.rowMatIdx = C.cupdlp_init_zero_vec(nnz)
    csr.rowMatElem = C.cupdlp_init_zero_vec(nnz)
    C.CUPDLP_COPY_VEC(csr.rowMatBeg, row_ptr, nRows + 1)
    C.CUPDLP_COPY_VEC(csr.rowMatIdx, col_ind, nnz)
    C.CUPDLP_COPY_VEC(csr.rowMatElem, val, nnz)
    return C.RETCODE_OK
end

function C.csc_alloc(csc, nRows, nCols, nnz, col_ptr, row_ind, val)
    csc.nRows = nRows
    csc.nCols = nCols
    csc.nMatElem = nnz
    csc.colMatBeg = C.cupdlp_init_zero_vec(nCols + 1)
    csc.colMatIdx = C.cupdlp_init_zero_vec(nnz)
    csc.colMatElem = C.cupdlp_init_zero_vec(nnz)
    C.CUPDLP_COPY_VEC(csc.colMatBeg, col_ptr, nCols + 1)
    C.CUPDLP_COPY_VEC(csc.colMatIdx, row_ind, nnz)
    C.CUPDLP_COPY_VEC(csc.colMatElem, val, nnz)
    return C.RETCODE_OK
end

function C.vecPrint(s, a, n) end

function C.vecIntPrint(s, a, n) end

function C.PDHG_Dump_Stats(w) end

function C.csrPrintDense(s, csr) end

function C.cscPrintDense(s, csc) end

C.termCodeNames = { [0] = "OPTIMAL", "INFEASIBLE", "UNBOUNDED", "INFEASIBLE_OR_UNBOUNDED", "TIMELIMIT_OR_ITERLIMIT",
    "FEASIBLE" }
C.termIterateNames = { [0] = "LAST_ITERATE", "AVERAGE_ITERATE" }

function C.writeJson(fout, work) H.notPorted("writeJson") end

function C.writeSol(fout, nCols, nRows, col_value, col_dual, row_value, row_dual) H.notPorted("writeSol") end

-- The debug log goes to a FILE*, which is never open in the port.
function C.debugPdlpIterHeaderLog(file) end

function C.debugPdlpDataInitialise(debug_pdlp)
    debug_pdlp.ax_norm = 0
    debug_pdlp.aty_norm = 0
    debug_pdlp.ax_average_norm = 0
    debug_pdlp.aty_average_norm = 0
    debug_pdlp.x_average_norm = 0
end

function C.debugPdlpIterLog(file, iter_num, debug_pdlp, beta, primal_step, dual_step) end

function C.debugPdlpFeasOptLog(file, iter_num, primal_obj, dual_obj, gap, primal_feas, dual_feas, type) end

function C.debugPdlpRestartLog(file, iter_num, current_score, average_score) end

function C.debugPdlpRestarScoretLog(file, weight_squared, primal_feas, dual_feas, obj_gap) end

function C.debugPdlpFinalSolutionLog(file, x, nCols, y, nRows) end
