-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/HiPdlpWrapper.cpp and HiPdlpWrapper.h, HiGHS 1.16.0. MIT licence.
--
-- HiGHS's interface to its own PDLP solver, HiPDLP (src/pdlp/hipdlp/).
--
-- Entry points, as HighsSolve calls them:
--   status = H.solveLpHiPdlp(solver_object)          solver_object a HighsLpSolverObject; the model
--                                                     status is written to solver_object.model_status_
--   status, model_status = H.solveLpHiPdlp(options, timer, lp, highs_basis, highs_solution,
--                                          model_status, highs_info, callback)
--       (the two overloads are told apart by the number of their arguments; HighsModelStatus&
--       model_status is returned)
-- Both are also fields of H.Pdlp, the table of the PDLP entry points.
--
-- The timer may be nil (no HighsTimer yet): HiPDLP then has no time limit.
-- HiPdlpTimer.h is the profiling of PDLP_PROFILE, which is 0: not ported.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus

function H.solveLpHiPdlp(...)
    if select("#", ...) == 1 then
        local solver_object = ...
        local status
        status, solver_object.model_status_ = H.solveLpHiPdlp(solver_object.options_, solver_object.timer_,
            solver_object.lp_, solver_object.basis_, solver_object.solution_, solver_object.model_status_,
            solver_object.highs_info_, solver_object.callback_)
        return status
    end
    local options, timer, lp, highs_basis, highs_solution, model_status, highs_info, callback = ...
    local TerminationStatus = H.TerminationStatus

    -- Indicate that no imprecise solution has (yet) been found
    model_status = H.resetModelStatusAndHighsInfo(model_status, highs_info)

    --- Order of operations
    -- Preprocess with HiPdlp
    -- Scale with HiPdlp
    -- Solve with HiPdlp
    -- Unscale with HiPdlp
    -- Postprocess with HiPDLP
    local pdlp = H.PDLPSolver.new()

    -- 0. Set up logger and params
    if pdlp:setup(options, timer) ~= HighsStatus.kOk then
        model_status = HighsModelStatus.kSolveError
        return HighsStatus.kError, model_status
    end

    -- 1. Pass the LP to be solved
    pdlp:passLp(lp)

    -- 2. Preprocess with HiPdlp
    pdlp:preprocessLp()

    -- 3. Scale with HiPdlp
    pdlp:scaleProblem()

    -- 4. Solve with HiPdlp
    local x = H.vecNew(pdlp:getNumCol(), 0.0)
    local y = H.vecNew(pdlp:getNumRow(), 0.0)

    pdlp:solve(x, y)

    -- 5. Unscale with HiPdlp
    pdlp:unscaleSolution(x, y)

    -- 6. Postprocess with HiPDLP
    local pdlp_solution = H.HighsSolution.new()
    local retcode = pdlp:postprocess(pdlp_solution)
    if retcode ~= H.PostSolveRetcode.OK then
        -- assert(111 == 444);
        return HighsStatus.kError, model_status
    end

    -- --- Print Summary ---
    pdlp:logSummary()

    highs_info.pdlp_iteration_count = pdlp:getIterationCount()

    model_status = HighsModelStatus.kUnknown
    highs_solution:clear()
    highs_solution:assign(pdlp_solution)
    highs_basis.valid = false

    local termination_status = pdlp:getTerminationCode()
    if termination_status == TerminationStatus.OPTIMAL then
        model_status = HighsModelStatus.kOptimal
    elseif termination_status == TerminationStatus.INFEASIBLE then
        -- assert(111 == 222);
        model_status = HighsModelStatus.kInfeasible
        return HighsStatus.kOk, model_status
    elseif termination_status == TerminationStatus.UNBOUNDED then
        -- assert(111 == 333);
        model_status = HighsModelStatus.kUnbounded
        return HighsStatus.kOk, model_status
    elseif termination_status == TerminationStatus.MAXITER then
        model_status = HighsModelStatus.kIterationLimit
    elseif termination_status == TerminationStatus.TIMEOUT then
        model_status = HighsModelStatus.kTimeLimit
    else
        -- assert(termination_status == TerminationStatus::ERROR);
        return HighsStatus.kError, model_status
    end
    highs_solution.value_valid = true
    highs_solution.dual_valid = true
    return HighsStatus.kOk, model_status
end

-- The table of PDLP's entry points (made by CupdlpWrapper.lua, or here if
-- that has not loaded yet)
local Pdlp = (H.Pdlp and H.Pdlp.solveLpCupdlp) and H.Pdlp or {}
Pdlp.solveLpHiPdlp = H.solveLpHiPdlp
H.Pdlp = Pdlp
