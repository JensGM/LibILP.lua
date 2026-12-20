-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/CupdlpWrapper.cpp and CupdlpWrapper.h, HiGHS 1.16.0. MIT licence.
--
-- HiGHS's interface to cuPDLP-C (src/pdlp/cupdlp/): the LP is put in the
-- form cuPDLP-C solves, scaled, solved, and its solution taken back.
--
-- Entry points, as HighsSolve calls them:
--   status = H.solveLpCupdlp(solver_object)          solver_object a HighsLpSolverObject; the model
--                                                     status is written to solver_object.model_status_
--   status, model_status = H.solveLpCupdlp(options, timer, lp, highs_basis, highs_solution,
--                                          model_status, highs_info, callback)
--       (the two overloads are told apart by the number of their arguments; HighsModelStatus&
--       model_status is returned)
-- Both are also fields of H.Pdlp, the table of the PDLP entry points, which
-- the tests look for.
--
-- Other functions of the file (C functions in H.cupdlp, under their names):
--   retcode, cost, nCols, nRows, nnz, nEqs, csc_beg, csc_idx, csc_val, rhs, lower, upper, offset,
--       sense_origin, nCols_origin, constraint_new_idx, constraint_type = formulateLP_highs(local_log_level, lp)
--   retcode, prob = problem_create()
--   retcode, alloc_matrix_time, copy_vec_time = problem_alloc(prob, nRows, nCols, nEqs, cost, offset,
--       sense_origin, matrix, src_matrix_format, dst_matrix_format, rhs, lower, upper)
--   retcode = data_alloc(data, nRows, nCols, matrix, src_matrix_format, dst_matrix_format)
--   getUserParamsFromOptions(options, timer, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam)
--   getCupdlpLogLevel(options)
-- infNorm, cupdlp_hasLower/Upper, cupdlp_haslb/ub are defined here in the
-- original too ("Why can linker not pick up infNorm ..."); infNorm is the one
-- of cupdlp_linalg, which this file's would replace with the same values.
--
-- The timer may be nil (no HighsTimer yet): then the time already spent is
-- taken as 0 when the time limit is passed on. analysePdlpSolution only
-- prints (under CUPDLP_DEBUG) and is not ported; the highsLogUser messages
-- are dropped.
local H = LibILP.highs

H.cupdlp = H.cupdlp or {}
local C = H.cupdlp

local vecResize = H.vecResize
local math_abs = math.abs
local INFINITY = math.huge

local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus

-- ConstraintType of lp_data/HConst.h: EQ = 0, LEQ = 1, GEQ = 2, BOUND = 3
local EQ, LEQ, GEQ, BOUND = 0, 1, 2, 3

-- HighsStatus solveLpCupdlp(HighsLpSolverObject& solver_object)
-- HighsStatus solveLpCupdlp(options, timer, lp, highs_basis, highs_solution, model_status, highs_info, callback)
function H.solveLpCupdlp(...)
    if select("#", ...) == 1 then
        local solver_object = ...
        local status
        status, solver_object.model_status_ = H.solveLpCupdlp(solver_object.options_, solver_object.timer_,
            solver_object.lp_, solver_object.basis_, solver_object.solution_, solver_object.model_status_,
            solver_object.highs_info_, solver_object.callback_)
        return status
    end
    local options, timer, lp, highs_basis, highs_solution, model_status, highs_info, callback = ...

    -- Indicate that no imprecise solution has (yet) been found
    model_status = H.resetModelStatusAndHighsInfo(model_status, highs_info)

    local fp = nil
    local fp_sol = nil

    local ifSaveSol = false

    -- The scaling struct is malloc'ed in the original, and ifScaled is not
    -- set unless scaling is done: it starts as 0 here.
    local scaling = { ifScaled = 0 }

    -- claim solvers variables
    -- prepare pointers
    local src_matrix_format = C.CSC
    local dst_matrix_format = C.CSR_CSC

    -- set solver parameters
    local ifChangeIntParam, intParam, ifChangeFloatParam, floatParam = {}, {}, {}, {}
    for i = 0, C.N_INT_USER_PARAM - 1 do
        ifChangeIntParam[i] = false
        intParam[i] = 0
    end
    for i = 0, C.N_FLOAT_USER_PARAM - 1 do
        ifChangeFloatParam[i] = false
        floatParam[i] = 0.0
    end

    -- Transfer from options
    C.getUserParamsFromOptions(options, timer, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam)

    local local_log_level = C.getCupdlpLogLevel(options)

    local _, cost, nCols, nRows, nnz, nEqs, csc_beg, csc_idx, csc_val, rhs, lower, upper, offset, sense_origin,
    nCols_origin, constraint_new_idx, constraint_type = C.formulateLP_highs(local_log_level, lp)

    C.Init_Scaling(local_log_level, scaling, nCols, nRows, cost, rhs)

    local ifScaling = intParam[C.IF_SCALING]

    local w = {} -- cupdlp_init_work(w, 1)

    local prob
    _, prob = C.problem_create()

    -- currently, only supprot that input matrix is CSC, and store both CSC and
    -- CSR
    local csc_cpu
    _, csc_cpu = C.csc_create()
    csc_cpu.nRows = nRows
    csc_cpu.nCols = nCols
    csc_cpu.nMatElem = nnz
    csc_cpu.colMatBeg = C.cupdlp_init_zero_vec(1 + nCols)
    csc_cpu.colMatIdx = C.cupdlp_init_zero_vec(nnz)
    csc_cpu.colMatElem = C.cupdlp_init_zero_vec(nnz)
    C.CUPDLP_COPY_VEC(csc_cpu.colMatBeg, csc_beg, nCols + 1)
    C.CUPDLP_COPY_VEC(csc_cpu.colMatIdx, csc_idx, nnz)
    C.CUPDLP_COPY_VEC(csc_cpu.colMatElem, csc_val, nnz)

    local scaling_time = C.getTimeStamp()

    C.PDHG_Scale_Data(local_log_level, csc_cpu, ifScaling, scaling, cost, lower, upper, rhs)

    scaling_time = C.getTimeStamp() - scaling_time

    C.problem_alloc(prob, nRows, nCols, nEqs, cost, offset, sense_origin, csc_cpu, src_matrix_format,
        dst_matrix_format, rhs, lower, upper)

    w.problem = prob
    w.scaling = scaling
    C.PDHG_Alloc(w)
    w.timers.dScalingTime = scaling_time
    w.timers.dPresolveTime = 0 -- presolve_time;
    -- CUPDLP_CPU
    C.CUPDLP_COPY_VEC(w.rowScale, scaling.rowScale, nRows)
    C.CUPDLP_COPY_VEC(w.colScale, scaling.colScale, nCols)

    -- Resize the highs_solution so cuPDLP-c can use it internally
    vecResize(highs_solution.col_value, lp.num_col_)
    vecResize(highs_solution.row_value, lp.num_row_)
    vecResize(highs_solution.col_dual, lp.num_col_)
    vecResize(highs_solution.row_dual, lp.num_row_)
    local value_valid = highs_solution.value_valid and 1 or 0
    local dual_valid = highs_solution.dual_valid and 1 or 0
    local pdlp_model_status = 0
    local pdlp_num_iter = 0

    local retcode
    retcode, value_valid, dual_valid, pdlp_model_status, pdlp_num_iter = C.LP_SolvePDHG(w, ifChangeIntParam,
        intParam, ifChangeFloatParam, floatParam, fp, nCols_origin, highs_solution.col_value,
        highs_solution.col_dual, highs_solution.row_value, highs_solution.row_dual, value_valid, dual_valid,
        ifSaveSol, fp_sol, constraint_new_idx, constraint_type, pdlp_model_status, pdlp_num_iter)
    highs_info.pdlp_iteration_count = pdlp_num_iter

    C.PDHG_Destroy(w)

    model_status = HighsModelStatus.kUnknown
    highs_solution.value_valid = value_valid ~= 0
    highs_solution.dual_valid = dual_valid ~= 0
    highs_basis.valid = false

    if retcode == C.RETCODE_OK then
        if pdlp_model_status == C.OPTIMAL then
            model_status = HighsModelStatus.kOptimal
        elseif pdlp_model_status == C.INFEASIBLE then
            model_status = HighsModelStatus.kInfeasible
        elseif pdlp_model_status == C.UNBOUNDED then
            model_status = HighsModelStatus.kUnbounded
        elseif pdlp_model_status == C.INFEASIBLE_OR_UNBOUNDED then
            model_status = HighsModelStatus.kUnboundedOrInfeasible
        elseif pdlp_model_status == C.TIMELIMIT_OR_ITERLIMIT then
            model_status = pdlp_num_iter >= intParam[C.N_ITER_LIM] - 1 and HighsModelStatus.kIterationLimit or
                HighsModelStatus.kTimeLimit
        elseif pdlp_model_status == C.FEASIBLE then
            -- assert(111 == 666);
            model_status = HighsModelStatus.kUnknown
        end
        -- (else: assert(111 == 777))
    else
        -- Failure return from LP_SolvePDHG
        model_status = HighsModelStatus.kSolveError
    end
    -- free problem
    if scaling then C.scaling_clear(scaling) end

    -- free memory
    C.csc_clear_host(csc_cpu)
    C.problem_clear(prob)
    return retcode == C.RETCODE_OK and HighsStatus.kOk or HighsStatus.kError, model_status
end

function C.formulateLP_highs(local_log_level, lp)
    local retcode = 0

    -- problem size for malloc
    local nCols_clp = lp.num_col_
    local nRows_clp = lp.num_row_
    local nnz_clp = lp.a_matrix_.start_[lp.num_col_]
    local nCols_origin = nCols_clp
    local nRows = nRows_clp -- need not recalculate
    local nCols = nCols_clp -- need recalculate
    local nEqs = 0 -- need recalculate
    local nnz = nnz_clp -- need recalculate
    local offset = lp.offset_ -- need not recalculate
    local sense_origin = 1.0 -- the caller's initial value
    if lp.sense_ == H.ObjSense.kMinimize then
        sense_origin = 1.0
    elseif lp.sense_ == H.ObjSense.kMaximize then
        sense_origin = -1.0
    end

    local lhs_clp = lp.row_lower_
    local rhs_clp = lp.row_upper_
    local A_csc_beg = lp.a_matrix_.start_
    local A_csc_idx = lp.a_matrix_.index_
    local A_csc_val = lp.a_matrix_.value_

    local constraint_type = C.cupdlp_init_zero_vec(nRows)
    local constraint_new_idx = C.cupdlp_init_zero_vec(nRows)

    -- recalculate nRows and nnz for Ax - z = 0
    for i = 0, nRows_clp - 1 do
        local has_lower = lhs_clp[i] > -1e20
        local has_upper = rhs_clp[i] < 1e20

        -- count number of equations and rows
        if has_lower and has_upper and lhs_clp[i] == rhs_clp[i] then
            constraint_type[i] = EQ
            nEqs = nEqs + 1
        elseif has_lower and not has_upper then
            constraint_type[i] = GEQ
        elseif not has_lower and has_upper then
            constraint_type[i] = LEQ
        elseif has_lower and has_upper then
            constraint_type[i] = BOUND
            nCols = nCols + 1
            nnz = nnz + 1
            nEqs = nEqs + 1
        else
            -- what if regard free as bounded
            constraint_type[i] = BOUND
            nCols = nCols + 1
            nnz = nnz + 1
            nEqs = nEqs + 1
        end
    end

    -- allocate memory
    local cost = C.cupdlp_init_zero_vec(nCols)
    local lower = C.cupdlp_init_zero_vec(nCols)
    local upper = C.cupdlp_init_zero_vec(nCols)
    local csc_beg = C.cupdlp_init_zero_vec(nCols + 1)
    local csc_idx = C.cupdlp_init_zero_vec(nnz)
    local csc_val = C.cupdlp_init_zero_vec(nnz)
    local rhs = C.cupdlp_init_zero_vec(nRows)

    -- cost, lower, upper
    for i = 0, nCols_clp - 1 do
        cost[i] = lp.col_cost_[i] * sense_origin
        lower[i] = lp.col_lower_[i]
        upper[i] = lp.col_upper_[i]
    end
    -- slack costs
    for i = nCols_clp, nCols - 1 do cost[i] = 0.0 end
    -- slack bounds
    do
        local j = nCols_clp
        for i = 0, nRows - 1 do
            if constraint_type[i] == BOUND then
                lower[j] = lhs_clp[i]
                upper[j] = rhs_clp[i]
                j = j + 1
            end
        end
    end

    for i = 0, nCols - 1 do
        if lower[i] < -1e20 then lower[i] = -INFINITY end
        if upper[i] > 1e20 then upper[i] = INFINITY end
    end

    -- permute LP rhs
    -- EQ or BOUND first
    do
        local j = 0
        for i = 0, nRows - 1 do
            if constraint_type[i] == EQ then
                rhs[j] = lhs_clp[i]
                constraint_new_idx[i] = j
                j = j + 1
            elseif constraint_type[i] == BOUND then
                rhs[j] = 0.0
                constraint_new_idx[i] = j
                j = j + 1
            end
        end
    end
    -- then LEQ or GEQ
    do
        local j = nEqs
        for i = 0, nRows - 1 do
            if constraint_type[i] == LEQ then
                rhs[j] = -rhs_clp[i] -- multiply -1
                constraint_new_idx[i] = j
                j = j + 1
            elseif constraint_type[i] == GEQ then
                rhs[j] = lhs_clp[i]
                constraint_new_idx[i] = j
                j = j + 1
            end
        end
    end

    -- formulate and permute LP matrix
    -- beg remains the same
    for i = 0, nCols_clp do csc_beg[i] = A_csc_beg[i] end
    for i = nCols_clp + 1, nCols do csc_beg[i] = csc_beg[i - 1] + 1 end

    -- row idx changes
    do
        local k = 0
        for i = 0, nCols_clp - 1 do
            -- same order as in rhs
            -- EQ or BOUND first
            for j = csc_beg[i], csc_beg[i + 1] - 1 do
                local t = constraint_type[A_csc_idx[j]]
                if t == EQ or t == BOUND then
                    csc_idx[k] = constraint_new_idx[A_csc_idx[j]]
                    csc_val[k] = A_csc_val[j]
                    k = k + 1
                end
            end
            -- then LEQ or GEQ
            for j = csc_beg[i], csc_beg[i + 1] - 1 do
                local t = constraint_type[A_csc_idx[j]]
                if t == LEQ then
                    csc_idx[k] = constraint_new_idx[A_csc_idx[j]]
                    csc_val[k] = -A_csc_val[j] -- multiply -1
                    k = k + 1
                elseif t == GEQ then
                    csc_idx[k] = constraint_new_idx[A_csc_idx[j]]
                    csc_val[k] = A_csc_val[j]
                    k = k + 1
                end
            end
        end
    end

    -- slacks for BOUND
    do
        local j = nCols_clp
        for i = 0, nRows - 1 do
            if constraint_type[i] == BOUND then
                csc_idx[csc_beg[j]] = constraint_new_idx[i]
                csc_val[csc_beg[j]] = -1.0
                j = j + 1
            end
        end
    end

    return retcode, cost, nCols, nRows, nnz, nEqs, csc_beg, csc_idx, csc_val, rhs, lower, upper, offset, sense_origin,
        nCols_origin, constraint_new_idx, constraint_type
end

function C.problem_create()
    return C.RETCODE_OK, {} -- cupdlp_init_problem(*prob, 1)
end

function C.data_alloc(data, nRows, nCols, matrix, src_matrix_format, dst_matrix_format)
    local retcode = C.RETCODE_OK

    data.nRows = nRows
    data.nCols = nCols
    data.matrix_format = dst_matrix_format
    data.dense_matrix = nil
    data.csr_matrix = nil
    data.csc_matrix = nil
    data.device = C.CPU -- CUPDLP_CPU

    local _
    if dst_matrix_format == C.DENSE then
        _, data.dense_matrix = C.dense_create()
        C.dense_alloc_matrix(data.dense_matrix, nRows, nCols, matrix, src_matrix_format)
    elseif dst_matrix_format == C.CSR then
        _, data.csr_matrix = C.csr_create()
        C.csr_alloc_matrix(data.csr_matrix, nRows, nCols, matrix, src_matrix_format)
    elseif dst_matrix_format == C.CSC then
        _, data.csc_matrix = C.csc_create()
        C.csc_alloc_matrix(data.csc_matrix, nRows, nCols, matrix, src_matrix_format)
    elseif dst_matrix_format == C.CSR_CSC then
        _, data.csc_matrix = C.csc_create()
        C.csc_alloc_matrix(data.csc_matrix, nRows, nCols, matrix, src_matrix_format)
        _, data.csr_matrix = C.csr_create()
        C.csr_alloc_matrix(data.csr_matrix, nRows, nCols, matrix, src_matrix_format)
    end
    -- currently, only supprot that input matrix is CSC, and store both CSC and
    -- CSR data->csc_matrix = matrix;

    return retcode
end

function C.problem_alloc(prob, nRows, nCols, nEqs, cost, offset, sense_origin, matrix, src_matrix_format,
                         dst_matrix_format, rhs, lower, upper)
    local retcode = C.RETCODE_OK
    prob.nRows = nRows
    prob.nCols = nCols
    prob.nEqs = nEqs
    prob.data = nil
    prob.cost = nil
    prob.offset = offset
    prob.sense_origin = sense_origin
    prob.rhs = nil
    prob.lower = nil
    prob.upper = nil

    local begin = C.getTimeStamp()

    prob.data = {}

    prob.cost = C.cupdlp_init_zero_vec(nCols)
    prob.rhs = C.cupdlp_init_zero_vec(nRows)
    prob.lower = C.cupdlp_init_zero_vec(nCols)
    prob.upper = C.cupdlp_init_zero_vec(nCols)
    prob.hasLower = C.cupdlp_init_zero_vec(nCols)
    prob.hasUpper = C.cupdlp_init_zero_vec(nCols)

    C.data_alloc(prob.data, nRows, nCols, matrix, src_matrix_format, dst_matrix_format)
    local alloc_matrix_time = C.getTimeStamp() - begin

    prob.data.csc_matrix.MatElemNormInf = C.infNorm(matrix.colMatElem, matrix.nMatElem)

    begin = C.getTimeStamp()
    -- CUPDLP_CPU
    C.CUPDLP_COPY_VEC(prob.cost, cost, nCols)
    C.CUPDLP_COPY_VEC(prob.rhs, rhs, nRows)
    C.CUPDLP_COPY_VEC(prob.lower, lower, nCols)
    C.CUPDLP_COPY_VEC(prob.upper, upper, nCols)

    local copy_vec_time = C.getTimeStamp() - begin

    -- Keep
    C.cupdlp_haslb(prob.hasLower, prob.lower, -INFINITY, nCols)
    C.cupdlp_hasub(prob.hasUpper, prob.upper, INFINITY, nCols)

    -- TODO: cal dMaxCost, dMaxRhs, dMaxRowBound

    return retcode, alloc_matrix_time, copy_vec_time
end

function C.cupdlp_hasLower(haslb, lb, bound, len)
    for i = 0, len - 1 do
        haslb[i] = lb[i] > bound and 1.0 or 0.0
    end
end

function C.cupdlp_hasUpper(hasub, ub, bound, len)
    for i = 0, len - 1 do
        hasub[i] = ub[i] < bound and 1.0 or 0.0
    end
end

function C.cupdlp_haslb(haslb, lb, bound, len) C.cupdlp_hasLower(haslb, lb, bound, len) end

function C.cupdlp_hasub(hasub, ub, bound, len) C.cupdlp_hasUpper(hasub, ub, bound, len) end

function C.getUserParamsFromOptions(options, timer, ifChangeIntParam, intParam, ifChangeFloatParam, floatParam)
    for i = 0, C.N_INT_USER_PARAM - 1 do ifChangeIntParam[i] = false end
    for i = 0, C.N_FLOAT_USER_PARAM - 1 do ifChangeFloatParam[i] = false end
    -- Assume all PDLP-related options in HiGHS cause changes
    ifChangeIntParam[C.N_ITER_LIM] = true
    -- If HiGHS is using 64-bit integers, then the default value of
    -- options.pdlp_iteration_limit is kHighsIInf, so copying this to
    -- intParam[N_ITER_LIM] will overflow.
    intParam[C.N_ITER_LIM] = options.pdlp_iteration_limit > H.kHighsIInf32 and H.kHighsIInf32 or
        options.pdlp_iteration_limit
    --
    ifChangeIntParam[C.N_LOG_LEVEL] = true
    intParam[C.N_LOG_LEVEL] = C.getCupdlpLogLevel(options)
    --
    ifChangeIntParam[C.IF_SCALING] = true
    local scaling_on = bit.band(options.pdlp_features_off, H.kPdlpScalingOff) == 0 and 1 or 0
    intParam[C.IF_SCALING] = scaling_on
    -- (highsLogUser "PDLP: Scaling off" is dropped)
    --
    ifChangeIntParam[C.E_LINE_SEARCH_METHOD] = true
    local adaptive_lineasearch = bit.band(options.pdlp_features_off, H.kPdlpAdaptiveStepSizeOff) == 0 and 1 or 0
    intParam[C.E_LINE_SEARCH_METHOD] = adaptive_lineasearch
    if adaptive_lineasearch == 1 then
        intParam[C.E_LINE_SEARCH_METHOD] = C.PDHG_ADAPTIVE_LINESEARCH
    else
        intParam[C.E_LINE_SEARCH_METHOD] = C.PDHG_FIXED_LINESEARCH
    end
    --
    ifChangeFloatParam[C.D_PRIMAL_TOL] = true
    floatParam[C.D_PRIMAL_TOL] = options.primal_feasibility_tolerance
    --
    ifChangeFloatParam[C.D_DUAL_TOL] = true
    floatParam[C.D_DUAL_TOL] = options.dual_feasibility_tolerance
    --
    ifChangeFloatParam[C.D_GAP_TOL] = true
    floatParam[C.D_GAP_TOL] = options.pdlp_optimality_tolerance
    -- Possibly over-write with uniform KKT tolerance
    if options.kkt_tolerance ~= H.kDefaultKktTolerance then
        floatParam[C.D_PRIMAL_TOL] = options.kkt_tolerance
        floatParam[C.D_DUAL_TOL] = options.kkt_tolerance
        floatParam[C.D_GAP_TOL] = options.kkt_tolerance
    end
    --
    -- cuPDLP-C has its own timer, so set its time limit according to
    -- the time remaining with respect to the HiGHS time limit (if
    -- finite)
    local time_limit = options.time_limit
    if time_limit < H.kHighsInf then
        if timer then time_limit = time_limit - timer:read() end
        time_limit = H.stdmax(0.0, time_limit)
    end
    ifChangeFloatParam[C.D_TIME_LIM] = true
    floatParam[C.D_TIME_LIM] = time_limit
    --
    ifChangeIntParam[C.E_RESTART_METHOD] = true
    local restart_on = bit.band(options.pdlp_features_off, H.kPdlpRestartOff) == 0 and 1 or 0
    if options.pdlp_cupdlpc_restart_method == 0 then restart_on = 0 end
    intParam[C.E_RESTART_METHOD] = restart_on
end

-- Prints only, under CUPDLP_DEBUG and a detailed log_dev_level
function C.analysePdlpSolution(options, lp, highs_solution) H.notPorted("analysePdlpSolution") end

function C.getCupdlpLogLevel(options)
    if options.output_flag then
        if options.log_dev_level ~= 0 then
            return 2
        else
            return 1
        end
    end
    return 0
end

-- The table of PDLP's entry points: its presence tells the tests that PDLP is there
H.Pdlp = { solveLpCupdlp = H.solveLpCupdlp }
