-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/IpxWrapper.cpp, IpxWrapper.h and IpxSolution.h, HiGHS 1.16.0. MIT licence.
--
-- How HiGHS calls IPX and takes back the solution and basis.
--
-- Calling conventions of this file:
--   local status = H.solveLpIpx(solver_object)          sets solver_object.model_status_
--     (both forms return, after their values, the what() of an exception IPX threw, or nil:
--     the port has no exceptions, so the catch of the caller is told this way)
--   local status, model_status = H.solveLpIpx(options, timer, lp, highs_basis, highs_solution,
--                                             model_status, highs_info, callback)
--     (the two overloads are told apart by the number of arguments; model_status, a reference
--     in C++, is passed in and returned; timer may be nil, then the IPX clock starts at 0)
--   local num_col, num_row, offset = H.fillInIpxData(lp, obj, col_lb, col_ub, Ap, Ai, Ax, rhs,
--                                                     constraint_type)
--     (the vectors are filled in place; constraint_type gets the strings "<", "=", ">")
--   H.fillInRhsAndConstraints(lp, rhs, constraint_type)
--   H.IpxSolution.new()                                   struct IpxSolution
--
-- The HiPO functions (solveLpHipo, solveQpHipo, solveHipo, reportHipoStatus,
-- reportHipoCrossoverStatus, reportHipoNoProgress, getHipoNonVertexSolution) belong to HiPO,
-- which is not ported: they raise "not ported". reportSolveData only writes a report (output
-- is dropped): it does nothing. The assert of ipxStatusError is dropped, like every assert.
--
-- Needs src/ipm/ipx/ (H.Ipx), lp_data/HighsSolution (ipxSolutionToHighsSolution,
-- ipxBasicSolutionToHighsBasicSolution, resetModelStatusAndHighsInfo), io/HighsIO, HConst.
local H = LibILP.highs

local vec, vecNew, vecPush, vecResize, vecClear = H.vec, H.vecNew, H.vecPush, H.vecResize, H.vecClear
local INFINITY = math.huge
local stdmin = H.stdmin

-- struct IpxSolution
local IpxSolution = {}
IpxSolution.__index = IpxSolution
H.IpxSolution = IpxSolution

function IpxSolution.new()
    return setmetatable({
        num_col = 0,
        num_row = 0,
        ipx_col_value = vec(),
        ipx_row_value = vec(),
        ipx_col_dual = vec(),
        ipx_row_dual = vec(),
        ipx_col_status = vec(),
        ipx_row_status = vec(),
    }, IpxSolution)
end

local function log(options, type_name, ...)
    H.highsLogUser(options.log_options, H.HighsLogType[type_name], ...)
end

function H.solveLpIpx(options, timer, lp, highs_basis, highs_solution, model_status, highs_info, callback)
    if lp == nil then
        local solver_object = options
        local status, model_status_, exception = H.solveLpIpx(solver_object.options_, solver_object.timer_,
            solver_object.lp_, solver_object.basis_, solver_object.solution_, solver_object.model_status_,
            solver_object.highs_info_, solver_object.callback_)
        -- (an exception leaves the model status as it was: the catch sets it)
        if exception == nil then solver_object.model_status_ = model_status_ end
        return status, exception
    end
    local HighsStatus, HighsModelStatus = H.HighsStatus, H.HighsModelStatus
    -- Use IPX to try to solve the LP
    --
    -- Can return HighsModelStatus (HighsStatus) values:
    --
    -- 1. kSolveError (kError) if various unlikely solution errors occur
    --
    -- 2. kTimeLimit (kWarning) if time limit is reached
    --
    -- 3. kIterationLimit (kWarning) if iteration limit is reached
    --
    -- 4. kUnknown (kWarning) if IPM makes no progress or if
    -- IPM/crossover are imprecise
    --
    -- 5. kInfeasible (kOk) if IPM identifies primal infeasibility
    --
    -- 6. kUnboundedOrInfeasible (kOk) if IPM identifies dual
    -- infeasibility
    --
    -- kOptimal (kOk) if IPM/crossover identify optimality
    --
    -- With a non-error return, if just IPM has been run then a
    -- non-vertex primal solution is obtained; if crossover has been run
    -- then a basis and primal+dual solution are obtained.
    --
    -- Indicate that there is no valid primal solution, dual solution or basis
    highs_basis.valid = false
    highs_solution.value_valid = false
    highs_solution.dual_valid = false
    -- Indicate that no imprecise solution has (yet) been found
    model_status = H.resetModelStatusAndHighsInfo(model_status, highs_info)
    -- Create the LpSolver instance
    local lps = H.Ipx.LpSolver.new()
    -- Use the current HiGHS time as an offset for the lps.control_
    -- elapsed time
    lps:setTimerOffset(timer and timer.read and timer:read() or 0)

    -- Set IPX parameters
    --
    -- Cannot set internal IPX parameters directly since they are
    -- private, so create instance of parameters
    local parameters = H.Ipx.Parameters.new()
    -- Set IPX parameters from options
    --
    -- Set display according to output
    parameters.display = 1
    if not options.output_flag or not options.log_to_console then parameters.display = 0 end
    -- Modify parameters.debug according to log_dev_level
    parameters.debug = 0
    if options.log_dev_level == H.kHighsLogDevLevelDetailed then
        -- Default options.log_dev_level setting is kHighsLogDevLevelNone, yielding
        -- default setting debug = 0
        parameters.debug = 0
    elseif options.log_dev_level == H.kHighsLogDevLevelInfo then
        parameters.debug = 2
    elseif options.log_dev_level == H.kHighsLogDevLevelVerbose then
        parameters.debug = 4
    end
    parameters.highs_logging = true
    parameters.timeless_log = options.timeless_log
    parameters.log_options = options.log_options
    -- Translate dualization option
    --
    -- parameters.dualize = -2 => Possibly dualize - Filippo style
    -- parameters.dualize = -1 => Possibly dualize - Lukas style
    -- parameters.dualize = 0 => No dualization
    -- parameters.dualize = 1 => Perform dualization
    if options.ipx_dualize_strategy == H.kIpxDualizeStrategyOn then
        parameters.dualize = 1
    elseif options.ipx_dualize_strategy == H.kIpxDualizeStrategyOff then
        parameters.dualize = 0
    elseif options.ipx_dualize_strategy == H.kIpxDualizeStrategyLukas then
        parameters.dualize = -1
    elseif options.ipx_dualize_strategy == H.kIpxDualizeStrategyFilippo then
        parameters.dualize = -2
    end

    parameters.ipm_feasibility_tol = stdmin(options.primal_feasibility_tolerance, options.dual_feasibility_tolerance)
    parameters.ipm_optimality_tol = options.ipm_optimality_tolerance
    parameters.start_crossover_tol = options.start_crossover_tolerance

    if options.kkt_tolerance ~= H.kDefaultKktTolerance then
        parameters.ipm_feasibility_tol = options.kkt_tolerance
        parameters.ipm_optimality_tol = 1e-1 * options.kkt_tolerance
        parameters.start_crossover_tol = 1e-1 * options.kkt_tolerance
    end

    parameters.analyse_basis_data = bit.band(H.kHighsAnalysisLevelNlaData, options.highs_analysis_level) ~= 0
    -- Now that the lps.control_ elapsed time includes the HiGHS time,
    -- can use the HiGHS time limit
    parameters.time_limit = options.time_limit
    parameters.ipm_maxiter = options.ipm_iteration_limit - highs_info.ipm_iteration_count
    -- Determine if crossover is to be run or not
    --
    -- When doing analytic centring calculations, crossover must not be
    -- run
    if options.run_centring then
        parameters.run_crossover = 0
    elseif options.run_crossover == H.kHighsOnString then
        parameters.run_crossover = 1
    elseif options.run_crossover == H.kHighsOffString then
        parameters.run_crossover = 0
    else
        parameters.run_crossover = -1
    end
    if parameters.run_crossover == 0 then
        -- If crossover is sure not to be run, then set crossover_start_ to
        -- -1 so that IPX can terminate according to its feasibility and
        -- optimality tolerances
        parameters.start_crossover_tol = -1
    end

    parameters.run_centring = options.run_centring and 1 or 0
    parameters.max_centring_steps = options.max_centring_steps
    parameters.centring_ratio_tolerance = options.centring_ratio_tolerance

    -- Set the internal IPX parameters
    lps:SetParameters(parameters)

    -- Set pointer to any callback
    lps:SetCallback(callback)

    local Ap, Ai = vec(), vec()
    local objective, col_lb, col_ub, Av, rhs = vec(), vec(), vec(), vec(), vec()
    local constraint_type = vec()
    local num_col, num_row, offset = H.fillInIpxData(lp, objective, col_lb, col_ub, Ap, Ai, Av, rhs, constraint_type)
    log(options, "kInfo", "IPX model has %d rows, %d columns and %d nonzeros\n", num_row, num_col, Ap[num_col])

    local load_status = lps:LoadModel(num_col, offset, objective, col_lb, col_ub, num_row, Ap, Ai, Av, rhs,
        constraint_type)

    if load_status ~= 0 then
        model_status = HighsModelStatus.kSolveError
        return HighsStatus.kError, model_status
    end

    -- Use IPX to solve the LP!
    local solve_status = lps:Solve()
    -- An exception thrown in IPX (recorded in its control: see
    -- ipx/basiclu_wrapper.lua) leaves this function at once; the third value
    -- is its what(), for the catch of solveLp (SOLVE_CATCH_CALL)
    local exception = lps.control_.exception_
    if exception then return HighsStatus.kError, model_status, exception end

    local report_solve_data = bit.band(H.kHighsAnalysisLevelSolverSummaryData, options.highs_analysis_level) ~= 0
    -- Get solver and solution information.
    -- Struct ipx_info defined in ipx/ipx_info.h
    local ipx_info = lps:GetInfo()
    if report_solve_data then H.reportSolveData(options.log_options, ipx_info) end
    highs_info.ipm_iteration_count = highs_info.ipm_iteration_count + ipx_info.iter
    highs_info.crossover_iteration_count = highs_info.crossover_iteration_count + ipx_info.updates_crossover
    -- Record the outcome of any centring, since the model status only
    -- indicates whether the LP is solved. Centring is not tried if the
    -- IPM stops before reaching optimality
    if ipx_info.centring_tried == 0 then
        highs_info.centring_status = H.kCentringStatusNone
    elseif ipx_info.centring_success ~= 0 then
        highs_info.centring_status = H.kCentringStatusSuccess
    else
        highs_info.centring_status = H.kCentringStatusFailed
    end

    -- If not solved...
    if solve_status ~= H.IPX_STATUS_solved then
        local solve_return_status = H.reportIpxSolveStatus(options, solve_status, ipx_info.errflag)
        -- Return error if IPX solve error has occurred
        if solve_return_status == HighsStatus.kError then
            model_status = HighsModelStatus.kSolveError
            return HighsStatus.kError, model_status
        end
    end
    local ipm_status = true
    local ipm_return_status = H.reportIpxIpmCrossoverStatus(options, ipx_info.status_ipm, ipm_status)
    ipm_status = false
    local crossover_return_status = H.reportIpxIpmCrossoverStatus(options, ipx_info.status_crossover, ipm_status)
    -- Return error if IPX IPM or crossover error has occurred
    if ipm_return_status == HighsStatus.kError or crossover_return_status == HighsStatus.kError then
        model_status = HighsModelStatus.kSolveError
        return HighsStatus.kError, model_status
    end
    -- Should only reach here if Solve() returned IPX_STATUS_solved or
    -- IPX_STATUS_stopped
    if H.ipxStatusError(solve_status ~= H.IPX_STATUS_solved and solve_status ~= H.IPX_STATUS_stopped, options, "Ipx",
            "solve_status should be solved or stopped here but value is", solve_status) then
        return HighsStatus.kError, model_status
    end

    -- Only error returns so far
    --

    if solve_status == H.IPX_STATUS_stopped then
        -- IPX stopped, so there's certainly no basic solution. Get the
        -- non-vertex solution, though. This needs the model status to
        -- know whether to worry about dual infeasibilities.
        local local_model_status = HighsModelStatus.kUnknown
        H.getHighsNonVertexSolution(options, lp, num_col, num_row, rhs, constraint_type, lps, local_model_status,
            highs_solution)
        --
        -- Look at the reason why IPX stopped
        --
        -- Return error if stopped status settings occur that JAJH doesn't
        -- think should happen
        --
        --==============
        -- For crossover
        --==============
        if H.illegalIpxStoppedCrossoverStatus(ipx_info, options) then return HighsStatus.kError, model_status end
        -- Can stop and reach time limit
        if ipx_info.status_crossover == H.IPX_STATUS_time_limit then
            model_status = HighsModelStatus.kTimeLimit
            return HighsStatus.kWarning, model_status
        end
        --========
        -- For IPM
        --========
        --
        -- Note that IPX can stop with IPM optimal, imprecise,
        -- primal_infeas or dual_infeas, due to crossover stopping with
        -- time limit, and this is why crossover returns are tested first
        if H.illegalIpxStoppedIpmStatus(ipx_info, options) then return HighsStatus.kError, model_status end
        -- Can stop with user interrupt
        -- Can stop with time limit
        -- Can stop with iter limit
        -- Can stop with no progress
        if ipx_info.status_ipm == H.IPX_STATUS_user_interrupt then
            model_status = HighsModelStatus.kInterrupt
            return HighsStatus.kWarning, model_status
        elseif ipx_info.status_ipm == H.IPX_STATUS_time_limit then
            model_status = HighsModelStatus.kTimeLimit
            return HighsStatus.kWarning, model_status
        elseif ipx_info.status_ipm == H.IPX_STATUS_iter_limit then
            model_status = HighsModelStatus.kIterationLimit
            return HighsStatus.kWarning, model_status
        else
            H.reportIpmNoProgress(options, ipx_info)
            model_status = HighsModelStatus.kUnknown
            return HighsStatus.kWarning, model_status
        end
    end
    -- Should only reach here if Solve() returned IPX_STATUS_solved
    if H.ipxStatusError(solve_status ~= H.IPX_STATUS_solved, options, "Ipx",
            "solve_status should be solved here but value is", solve_status) then
        return HighsStatus.kError, model_status
    end
    -- Return error if solved status settings occur that JAJH doesn't
    -- think should happen
    if H.illegalIpxSolvedStatus(ipx_info, options) then return HighsStatus.kError, model_status end
    --==============
    -- For crossover
    --==============
    -- Can be not run
    -- Can solve and be optimal
    -- Can solve and be imprecise
    --========
    -- For IPM
    --========
    -- Can solve and be optimal
    -- Can solve and be imprecise
    -- Can solve and be primal_infeas
    -- Can solve and be dual_infeas
    if ipx_info.status_ipm == H.IPX_STATUS_primal_infeas or ipx_info.status_ipm == H.IPX_STATUS_dual_infeas then
        -- IPM identified primal or dual infeasibility: crossover will not
        -- have run, so get the non-vertex solution and return
        if ipx_info.status_ipm == H.IPX_STATUS_primal_infeas then
            model_status = HighsModelStatus.kInfeasible
        elseif ipx_info.status_ipm == H.IPX_STATUS_dual_infeas then
            model_status = HighsModelStatus.kUnboundedOrInfeasible
        end
        H.getHighsNonVertexSolution(options, lp, num_col, num_row, rhs, constraint_type, lps, model_status,
            highs_solution)
        return HighsStatus.kOk, model_status
    end

    -- Should only reach here if IPM is optimal or imprecise
    if H.ipxStatusError(ipx_info.status_ipm ~= H.IPX_STATUS_optimal and ipx_info.status_ipm ~= H.IPX_STATUS_imprecise,
            options, "Ipx", "ipm status should be not run, optimal or imprecise but value is", ipx_info.status_ipm) then
        return HighsStatus.kError, model_status
    end

    -- Should only reach here if crossover is not run, optimal or imprecise
    if H.ipxStatusError(ipx_info.status_crossover ~= H.IPX_STATUS_not_run and
            ipx_info.status_crossover ~= H.IPX_STATUS_optimal and ipx_info.status_crossover ~= H.IPX_STATUS_imprecise,
            options, "Ipx", "crossover status should be not run, optimal or imprecise but value is",
            ipx_info.status_crossover) then
        return HighsStatus.kError, model_status
    end

    -- Basic solution depends on crossover being run
    local have_basic_solution = ipx_info.status_crossover ~= H.IPX_STATUS_not_run
    -- Both crossover and IPM can be imprecise
    local imprecise_solution = ipx_info.status_crossover == H.IPX_STATUS_imprecise or
        ipx_info.status_ipm == H.IPX_STATUS_imprecise
    if have_basic_solution then
        local ipx_solution = IpxSolution.new()
        ipx_solution.num_col = num_col
        ipx_solution.num_row = num_row
        vecResize(ipx_solution.ipx_col_value, num_col, 0.0)
        vecResize(ipx_solution.ipx_row_value, num_row, 0.0)
        vecResize(ipx_solution.ipx_col_dual, num_col, 0.0)
        vecResize(ipx_solution.ipx_row_dual, num_row, 0.0)
        vecResize(ipx_solution.ipx_row_status, num_row, 0)
        vecResize(ipx_solution.ipx_col_status, num_col, 0)
        local errflag = lps:GetBasicSolution(ipx_solution.ipx_col_value, ipx_solution.ipx_row_value,
            ipx_solution.ipx_row_dual, ipx_solution.ipx_col_dual, ipx_solution.ipx_row_status,
            ipx_solution.ipx_col_status)
        if errflag ~= 0 then
            log(options, "kError", "IPX crossover getting basic solution: flag = %d\n", errflag)
            return HighsStatus.kError, model_status
        end
        -- Convert the IPX basic solution to a HiGHS basic solution
        local status = H.ipxBasicSolutionToHighsBasicSolution(options.log_options, lp, rhs, constraint_type,
            ipx_solution, highs_basis, highs_solution)
        if status ~= HighsStatus.kOk then
            log(options, "kError", "Failed to convert IPX basic solution to Highs basic solution\n")
            return HighsStatus.kError, model_status
        end
    else
        -- No basic solution, so get a non-vertex HiGHS solution. This
        -- needs the model status to know whether to worry about dual
        -- infeasibilities.
        local local_model_status = imprecise_solution and HighsModelStatus.kUnknown or HighsModelStatus.kOptimal
        H.getHighsNonVertexSolution(options, lp, num_col, num_row, rhs, constraint_type, lps, local_model_status,
            highs_solution)
    end
    highs_info.basis_validity = highs_basis.valid and H.kBasisValidityValid or H.kBasisValidityInvalid
    local return_status
    if imprecise_solution then
        model_status = HighsModelStatus.kUnknown
        return_status = HighsStatus.kWarning
    else
        model_status = HighsModelStatus.kOptimal
        return_status = HighsStatus.kOk
    end
    return return_status, model_status
end

-- HiPO is not ported (PORTING.md, package 11 without HiPO).
function H.solveLpHipo() H.notPorted("solveLpHipo (HiPO)") end
function H.solveQpHipo() H.notPorted("solveQpHipo (HiPO)") end
function H.solveHipo() H.notPorted("solveHipo (HiPO)") end
function H.reportHipoStatus() H.notPorted("reportHipoStatus (HiPO)") end
function H.reportHipoCrossoverStatus() H.notPorted("reportHipoCrossoverStatus (HiPO)") end
function H.reportHipoNoProgress() H.notPorted("reportHipoNoProgress (HiPO)") end
function H.getHipoNonVertexSolution() H.notPorted("getHipoNonVertexSolution (HiPO)") end

-- Returns num_col, num_row and offset; fills the vectors.
function H.fillInIpxData(lp, obj, col_lb, col_ub, Ap, Ai, Ax, rhs, constraint_type)
    local kHighsInf = H.kHighsInf
    local num_col = lp.num_col_
    local num_row = lp.num_row_
    local row_lower_, row_upper_ = lp.row_lower_, lp.row_upper_

    -- For each row with both a lower and an upper bound introduce one new column
    -- so num_col may increase. Ignore each free row so num_row may decrease.
    -- lba <= a'x <= uba becomes
    -- a'x-s = 0 and lba <= s <= uba.

    -- For each row with bounds on both sides introduce explicit slack and
    -- transfer bounds.
    local general_bounded_rows = vec()
    local free_rows = vec()

    for row = 0, num_row - 1 do
        if row_lower_[row] < row_upper_[row] and row_lower_[row] > -kHighsInf and row_upper_[row] < kHighsInf then
            vecPush(general_bounded_rows, row)
        elseif row_lower_[row] <= -kHighsInf and row_upper_[row] >= kHighsInf then
            vecPush(free_rows, row)
        end
    end

    local num_slack = general_bounded_rows.n

    H.fillInRhsAndConstraints(lp, rhs, constraint_type)

    local reduced_rowmap = vecNew(lp.num_row_, -1)
    if free_rows.n > 0 then
        local counter = 0
        local findex = 0
        local free_rows_size = free_rows.n
        for row = 0, lp.num_row_ - 1 do
            if findex < free_rows_size and free_rows[findex] == row then
                findex = findex + 1
            else
                reduced_rowmap[row] = counter
                counter = counter + 1
            end
        end
    else
        for k = 0, lp.num_row_ - 1 do reduced_rowmap[k] = k end
    end
    num_row = num_row - free_rows.n
    num_col = num_col + num_slack

    local sizes = vecNew(num_col, 0)
    local a_matrix = lp.a_matrix_
    local start_, index_, value_ = a_matrix.start_, a_matrix.index_, a_matrix.value_

    for col = 0, lp.num_col_ - 1 do
        for k = start_[col], start_[col + 1] - 1 do
            local row = index_[k]
            if row_lower_[row] > -kHighsInf or row_upper_[row] < kHighsInf then sizes[col] = sizes[col] + 1 end
        end
    end
    -- Copy Astart and Aindex to ipx::Int array.
    local nnz = index_.n
    vecResize(Ap, num_col + 1, 0)
    vecClear(Ai)
    vecClear(Ax)

    -- Set starting points of original and newly introduced columns.
    Ap[0] = 0
    for col = 0, lp.num_col_ - 1 do Ap[col + 1] = Ap[col] + sizes[col] end
    for col = lp.num_col_, num_col - 1 do Ap[col + 1] = Ap[col] + 1 end
    for k = 0, nnz - 1 do
        local row = index_[k]
        if row_lower_[row] > -kHighsInf or row_upper_[row] < kHighsInf then
            vecPush(Ai, reduced_rowmap[index_[k]])
            vecPush(Ax, value_[k])
        end
    end

    for k = 0, num_slack - 1 do
        vecPush(Ai, reduced_rowmap[general_bounded_rows[k]])
        vecPush(Ax, -1)
    end

    -- Column bound vectors.
    vecResize(col_lb, num_col, 0.0)
    vecResize(col_ub, num_col, 0.0)
    for col = 0, lp.num_col_ - 1 do
        if lp.col_lower_[col] <= -kHighsInf then
            col_lb[col] = -INFINITY
        else
            col_lb[col] = lp.col_lower_[col]
        end

        if lp.col_upper_[col] >= kHighsInf then
            col_ub[col] = INFINITY
        else
            col_ub[col] = lp.col_upper_[col]
        end
    end
    for slack = 0, num_slack - 1 do
        local row = general_bounded_rows[slack]
        col_lb[lp.num_col_ + slack] = row_lower_[row]
        col_ub[lp.num_col_ + slack] = row_upper_[row]
    end

    local offset = lp.sense_ * lp.offset_
    vecResize(obj, num_col, 0.0)
    for col = 0, num_col - 1 do obj[col] = 0.0 end
    for col = 0, lp.num_col_ - 1 do obj[col] = lp.sense_ * lp.col_cost_[col] end
    return num_col, num_row, offset
end

function H.fillInRhsAndConstraints(lp, rhs, constraint_type)
    local kHighsInf = H.kHighsInf
    -- For each row except free rows add entry to char array and set up rhs
    -- vector
    local num_row = lp.num_row_
    local row_lower_, row_upper_ = lp.row_lower_, lp.row_upper_

    for row = 0, num_row - 1 do
        if row_lower_[row] > -kHighsInf and row_upper_[row] >= kHighsInf then
            vecPush(rhs, row_lower_[row])
            vecPush(constraint_type, ">")
        elseif row_lower_[row] <= -kHighsInf and row_upper_[row] < kHighsInf then
            vecPush(rhs, row_upper_[row])
            vecPush(constraint_type, "<")
        elseif row_lower_[row] == row_upper_[row] then
            vecPush(rhs, row_upper_[row])
            vecPush(constraint_type, "=")
        elseif row_lower_[row] > -kHighsInf and row_upper_[row] < kHighsInf then
            -- general bounded
            vecPush(rhs, 0)
            vecPush(constraint_type, "=")
        end
    end
end

function H.reportIpxSolveStatus(options, solve_status, error_flag)
    local HighsStatus = H.HighsStatus
    if solve_status == H.IPX_STATUS_solved then
        log(options, "kInfo", "Ipx: Solved\n")
        return HighsStatus.kOk
    elseif solve_status == H.IPX_STATUS_stopped then
        log(options, "kWarning", "Ipx: Stopped\n")
        return HighsStatus.kWarning
        -- Remaining cases are errors so drop through to return HighsStatus::kError;
    elseif solve_status == H.IPX_STATUS_no_model then
        if error_flag == H.IPX_ERROR_argument_null then
            log(options, "kError", "Ipx: Invalid input - argument_null\n")
        elseif error_flag == H.IPX_ERROR_invalid_dimension then
            log(options, "kError", "Ipx: Invalid input - invalid dimension\n")
        elseif error_flag == H.IPX_ERROR_invalid_matrix then
            log(options, "kError", "Ipx: Invalid input - invalid matrix\n")
        elseif error_flag == H.IPX_ERROR_invalid_vector then
            log(options, "kError", "Ipx: Invalid input - invalid vector\n")
        elseif error_flag == H.IPX_ERROR_invalid_basis then
            log(options, "kError", "Ipx: Invalid input - invalid basis\n")
        else
            log(options, "kError", "Ipx: Invalid input - unrecognised error\n")
        end
    elseif solve_status == H.IPX_STATUS_out_of_memory then
        log(options, "kError", "Ipx: Out of memory\n")
    elseif solve_status == H.IPX_STATUS_internal_error then
        log(options, "kError", "Ipx: Internal error %d\n", error_flag)
    else
        log(options, "kError", "Ipx: unrecognised solve status = %d\n", solve_status)
    end
    return HighsStatus.kError
end

function H.reportIpxIpmCrossoverStatus(options, status, ipm_status)
    local HighsStatus = H.HighsStatus
    local method_name
    if ipm_status then
        method_name = "IPM      "
    else
        method_name = "Crossover"
    end
    if status == H.IPX_STATUS_not_run then
        if ipm_status or options.run_crossover == H.kHighsOnString then
            -- Warn if method not run is IPM or method not run is crossover
            -- and run_crossover option is "on"
            log(options, "kWarning", "Ipx: %s not run\n", method_name)
            return HighsStatus.kWarning
        end
        -- OK if method not run is crossover and run_crossover option is
        -- not "on"
        return HighsStatus.kOk
    elseif status == H.IPX_STATUS_optimal then
        log(options, "kInfo", "Ipx: %s optimal\n", method_name)
        return HighsStatus.kOk
    elseif status == H.IPX_STATUS_imprecise then
        log(options, "kWarning", "Ipx: %s imprecise\n", method_name)
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_primal_infeas then
        log(options, "kWarning", "Ipx: %s primal infeasible\n", method_name)
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_dual_infeas then
        log(options, "kWarning", "Ipx: %s dual infeasible\n", method_name)
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_user_interrupt then
        log(options, "kWarning", "Ipx: %s user interrupt\n", method_name)
        return HighsStatus.kOk
    elseif status == H.IPX_STATUS_time_limit then
        log(options, "kWarning", "Ipx: %s reached time limit\n", method_name)
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_iter_limit then
        log(options, "kWarning", "Ipx: %s reached iteration limit\n", method_name)
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_no_progress then
        log(options, "kWarning", "Ipx: %s no progress\n", method_name)
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_failed then
        log(options, "kError", "Ipx: %s failed\n", method_name)
        return HighsStatus.kError
    elseif status == H.IPX_STATUS_debug then
        log(options, "kError", "Ipx: %s debug\n", method_name)
        return HighsStatus.kError
    else
        log(options, "kError", "Ipx: %s unrecognised status\n", method_name)
        return HighsStatus.kError
    end
end

function H.ipxStatusError(status_error, options, solver, message, value)
    if value == nil then value = -1 end
    if status_error then
        if value < 0 then
            log(options, "kError", "%s: %s\n", solver, message)
        else
            log(options, "kError", "%s: %s %d\n", solver, message, value)
        end
    end
    return status_error
end

function H.illegalIpxSolvedStatus(ipx_info, options)
    local found_illegal_status = false
    local s_ipm, s_cross = ipx_info.status_ipm, ipx_info.status_crossover
    local function check(cond, message)
        found_illegal_status = found_illegal_status or H.ipxStatusError(cond, options, "Ipx", message)
    end
    --========
    -- For IPX
    --========
    -- Can solve and be optimal
    -- Can solve and be imprecise
    -- Can solve and be primal_infeas
    -- Can solve and be dual_infeas
    -- Cannot solve and reach time limit
    check(s_ipm == H.IPX_STATUS_time_limit, "solved  status_ipm should not be IPX_STATUS_time_limit")
    -- Cannot solve and reach iteration limit
    check(s_ipm == H.IPX_STATUS_iter_limit, "solved  status_ipm should not be IPX_STATUS_iter_limit")
    -- Cannot solve and make no progress
    check(s_ipm == H.IPX_STATUS_no_progress, "solved  status_ipm should not be IPX_STATUS_no_progress")
    -- Cannot solve and failed
    check(s_ipm == H.IPX_STATUS_failed, "solved  status_ipm should not be IPX_STATUS_failed")
    -- Cannot solve and debug
    check(s_ipm == H.IPX_STATUS_debug, "solved  status_ipm should not be IPX_STATUS_debug")
    --==============
    -- For crossover
    --==============
    -- Can solve and be optimal
    -- Can solve and be imprecise
    -- Cannot solve with primal infeasibility
    check(s_cross == H.IPX_STATUS_primal_infeas, "solved  status_crossover should not be IPX_STATUS_primal_infeas")
    -- Cannot solve with dual infeasibility
    check(s_cross == H.IPX_STATUS_dual_infeas, "solved  status_crossover should not be IPX_STATUS_dual_infeas")
    -- Cannot solve and reach time limit
    check(s_cross == H.IPX_STATUS_time_limit, "solved  status_crossover should not be IPX_STATUS_time_limit")
    -- Cannot solve and reach time limit
    check(s_cross == H.IPX_STATUS_iter_limit, "solved  status_crossover should not be IPX_STATUS_iter_limit")
    -- Cannot solve and make no progress
    check(s_cross == H.IPX_STATUS_no_progress, "solved  status_crossover should not be IPX_STATUS_no_progress")
    -- Cannot solve and failed
    check(s_cross == H.IPX_STATUS_failed, "solved  status_crossover should not be IPX_STATUS_failed")
    -- Cannot solve and debug
    check(s_cross == H.IPX_STATUS_debug, "solved  status_crossover should not be IPX_STATUS_debug")
    return found_illegal_status
end

function H.illegalIpxStoppedIpmStatus(ipx_info, options)
    local found_illegal_status = false
    local s_ipm = ipx_info.status_ipm
    local function check(cond, message)
        found_illegal_status = found_illegal_status or H.ipxStatusError(cond, options, "Ipx", message)
    end
    -- Cannot stop and be optimal
    check(s_ipm == H.IPX_STATUS_optimal, "stopped status_ipm should not be IPX_STATUS_optimal")
    -- Cannot stop and be imprecise
    check(s_ipm == H.IPX_STATUS_imprecise, "stopped status_ipm should not be IPX_STATUS_imprecise")
    -- Cannot stop with primal infeasibility
    check(s_ipm == H.IPX_STATUS_primal_infeas, "stopped status_ipm should not be IPX_STATUS_primal_infeas")
    -- Cannot stop with dual infeasibility
    check(s_ipm == H.IPX_STATUS_dual_infeas, "stopped status_ipm should not be IPX_STATUS_dual_infeas")
    -- Can stop with time limit
    -- Can stop with iter limit
    -- Can stop with no progress
    -- Cannot stop and failed - should be error return earlier
    check(s_ipm == H.IPX_STATUS_failed, "stopped status_ipm should not be IPX_STATUS_failed")
    -- Cannot stop and debug - should be error return earlier
    check(s_ipm == H.IPX_STATUS_debug, "stopped status_ipm should not be IPX_STATUS_debug")
    return found_illegal_status
end

function H.illegalIpxStoppedCrossoverStatus(ipx_info, options)
    local found_illegal_status = false
    local s_cross = ipx_info.status_crossover
    local function check(cond, message)
        found_illegal_status = found_illegal_status or H.ipxStatusError(cond, options, "Ipx", message)
    end
    -- Cannot stop and be optimal
    check(s_cross == H.IPX_STATUS_optimal, "stopped status_crossover should not be IPX_STATUS_optimal")
    -- Cannot stop and be imprecise
    check(s_cross == H.IPX_STATUS_imprecise, "stopped status_crossover should not be IPX_STATUS_imprecise")
    -- Cannot stop with primal infeasibility
    check(s_cross == H.IPX_STATUS_primal_infeas, "stopped status_crossover should not be IPX_STATUS_primal_infeas")
    -- Cannot stop with dual infeasibility
    check(s_cross == H.IPX_STATUS_dual_infeas, "stopped status_crossover should not be IPX_STATUS_dual_infeas")
    -- Cannot stop and reach iteration limit
    check(s_cross == H.IPX_STATUS_iter_limit, "stopped status_crossover should not be IPX_STATUS_iter_limit")
    -- Can stop and reach time limit
    -- Cannot stop with no_progress
    check(s_cross == H.IPX_STATUS_no_progress, "stopped status_crossover should not be IPX_STATUS_no_progress")
    -- Cannot stop and failed - should be error return earlier
    check(s_cross == H.IPX_STATUS_failed, "stopped status_crossover should not be IPX_STATUS_failed")
    -- Cannot stop and debug - should be error return earlier
    check(s_cross == H.IPX_STATUS_debug, "stopped status_crossover should not be IPX_STATUS_debug")
    return found_illegal_status
end

function H.reportIpmNoProgress(options, ipx_info)
    log(options, "kWarning", "No progress: primal objective value       = %11.4g\n", ipx_info.pobjval)
    log(options, "kWarning", "No progress: max absolute primal residual = %11.4g\n", ipx_info.abs_presidual)
    log(options, "kWarning", "No progress: max absolute   dual residual = %11.4g\n", ipx_info.abs_dresidual)
end

function H.getHighsNonVertexSolution(options, lp, num_col, num_row, rhs, constraint_type, lps, model_status,
                                     highs_solution)
    -- Get the interior solution (available if IPM was started).
    -- GetInteriorSolution() returns the final IPM iterate, regardless if the
    -- IPM terminated successfully or not. (Only in case of out-of-memory no
    -- solution exists.)
    local x = vecNew(num_col, 0.0)
    local xl = vecNew(num_col, 0.0)
    local xu = vecNew(num_col, 0.0)
    local zl = vecNew(num_col, 0.0)
    local zu = vecNew(num_col, 0.0)
    local slack = vecNew(num_row, 0.0)
    local y = vecNew(num_row, 0.0)

    lps:GetInteriorSolution(x, xl, xu, slack, y, zl, zu)

    H.ipxSolutionToHighsSolution(options, lp, rhs, constraint_type, num_col, num_row, x, slack, y, zl, zu,
        highs_solution)
end

-- (writes a report of the IPX info: output is dropped)
function H.reportSolveData(log_options, ipx_info) end
