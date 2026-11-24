-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from the HiPO part of highs/ipm/IpxWrapper.cpp and IpxWrapper.h (solveLpHipo, solveQpHipo,
-- prepareOpenBLAS, solveHipo, reportHipoStatus, reportHipoCrossoverStatus, reportHipoNoProgress,
-- getHipoNonVertexSolution), and from highs/HighsExternalApi.h, highs/HighsExternalDeps.{h,cpp} and
-- extern/HighsExtrasExternalDeps.{h,cpp} as far as HiGHS asks them about HiPO, HiGHS 1.16.0. MIT licence.
--
-- How HiGHS calls HiPO:
--   local status = H.solveLpHipo(solver_object)   a HighsLpSolverObject; sets solver_object.model_status_
--   local status = H.solveQpHipo(solver_object)   a HighsQpSolverObject; sets solver_object.model_status_
--   local status, model_status = H.solveHipo(options, timer, lp, Q, highs_basis, highs_solution,
--                                            model_status, highs_info, callback)
--     (HighsModelStatus& model_status is passed in and returned; timer is a HighsTimer, read as
--     timer:read(), or nil; Q is a HighsHessian, empty for an LP)
--   status = H.reportHipoStatus(options, status, hipo)
--   status = H.reportHipoCrossoverStatus(options, status, is_qp)
--   H.reportHipoNoProgress(options, hipo_info)
--   H.getHipoNonVertexSolution(options, lp, num_col, num_row, rhs, constraint_type, hipo, model_status,
--                              highs_solution)
--
-- The extras interface, which in HiGHS 1.16.0 offers HiPO's external parts (AMD, BLAS, METIS,
-- RCM) and which the port treats as always present (they are the Lua ports under src/extern/):
--   H.HighsExternalApi.isAvailable(feature, ...)    true when all the features are there
--   H.HighsExternalApi.getThirdPartyNotice(feature, ...), getMissingFeatures(feature, ...),
--   logUnavailable(features, log_options, type, format, ...), tryLoad(), getLoadStatus(),
--   thirdPartyNoticeHeader()
--   H.HighsExtras.hipo, .extrasAll, .all, .amd, .blas, .metis, .rcm, .pdqsort, .zstr, .zlib, .cuda
--   H.HighsExtras.require(feature, ...)             require<...>
--   H.HighsExtras.blas.getInfo(), H.HighsExtras.blas.openblas_set_num_threads(n)
--   H.HighsExtras.initialize(path, search_default_dirs)
-- A feature is available where its info says enabled: amd, blas, metis, rcm and pdqsort are;
-- zstr and ZLIB are not (H.ZLIB_FOUND is not set), nor is CUDA.
--
-- Load order: after ipm/IpxWrapper, which leaves stand-ins for the HiPO functions that this file
-- replaces. Read when called: H.Hipo.Solver (ipm/hipo/ipm/Solver), and of ipm/IpxWrapper and
-- lp_data/HighsSolution fillInRhsAndConstraints, ipxStatusError, illegalIpxStoppedCrossoverStatus,
-- IpxSolution, ipxSolutionToHighsSolution, ipxBasicSolutionToHighsBasicSolution,
-- resetModelStatusAndHighsInfo.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsLogType = H.HighsLogType
local vec, vecNew, vecResize = H.vec, H.vecNew, H.vecResize

local function need(name)
    local found = H[name]
    if not found then H.notPorted(name) end
    return found
end

local function log(options, type, format, ...)
    if H.highsLogUser then H.highsLogUser(options.log_options, type, format, ...) end
end

-- =========================================================================
-- HighsExtras and HighsExternalApi
-- =========================================================================

local HighsExtras = H.HighsExtras or {}
H.HighsExtras = HighsExtras

-- struct HighsExtrasFeatureInfo
local function featureInfo(provider, version, license, enabled)
    return { provider = provider, version = version, license = license, enabled = enabled }
end

-- a feature: name() and getInfo()
local function feature(name, info)
    return { name = function() return name end, getInfo = function() return info end }
end

-- require<Features...>
function HighsExtras.require(...)
    return { required = { ... } }
end

HighsExtras.amd = feature("amd", featureInfo("SuiteSparse AMD", "7.12.1+", "BSD-3-Clause", true))
HighsExtras.blas = feature("blas", featureInfo("LibILP mycblas (Lua)", "1.16.0", "MIT", true))
HighsExtras.metis = feature("metis", featureInfo("METIS-GKlib", "5.2.1+", "Apache-2.0", true))
HighsExtras.rcm = feature("rcm", featureInfo("SPARSEPAK", "unversioned+", "MIT", true))
HighsExtras.pdqsort = feature("pdqsort", featureInfo("pdqsort", "git:b1ef26a", "Zlib", true))
HighsExtras.zstr = feature("zstr", featureInfo("zstr", "1.0.6", "MIT", H.ZLIB_FOUND and true or false))
HighsExtras.zlib = feature("zlib", featureInfo("ZLIB", "unknown", "Zlib", H.ZLIB_FOUND and true or false))
HighsExtras.cuda = feature("cuda", featureInfo("NVIDIA Driver API", "runtime", "N/A (not redistributed)", false))

-- define feature set
HighsExtras.hipo = HighsExtras.require(HighsExtras.amd, HighsExtras.blas, HighsExtras.metis, HighsExtras.rcm)
HighsExtras.extrasAll = HighsExtras.require(HighsExtras.hipo)
HighsExtras.all = HighsExtras.require(HighsExtras.extrasAll, HighsExtras.pdqsort, HighsExtras.zstr,
    HighsExtras.zlib, HighsExtras.cuda)

-- HighsExtras::blas::openblas_set_num_threads: highs_openblas_set_num_threads of extern/blas/myblas
function HighsExtras.blas.openblas_set_num_threads(num_threads)
    local blas = H.blas
    if not (blas and blas.highs_openblas_set_num_threads) then H.notPorted("highs_openblas_set_num_threads") end
    return blas.highs_openblas_set_num_threads(num_threads)
end

local HighsExternalApi = {}
H.HighsExternalApi = HighsExternalApi

-- feature_traits: is_available, append_notice_rows, append_missing_names
local function isAvailableOne(f)
    if f.required then
        for _, g in ipairs(f.required) do
            if not isAvailableOne(g) then return false end
        end
        return true
    end
    local info = f.getInfo()
    return info ~= nil and info.enabled
end

local function appendNoticeRows(f, table)
    if f.required then
        for _, g in ipairs(f.required) do appendNoticeRows(g, table) end
        return
    end
    if isAvailableOne(f) then
        local info = f.getInfo()
        table:addRow(vec(f.name(), info.provider, info.version, info.license))
    end
end

local function appendMissingNames(f, names)
    if f.required then
        for _, g in ipairs(f.required) do appendMissingNames(g, names) end
        return
    end
    if not isAvailableOne(f) then names[f.name()] = true end
end

-- (no library to load: the extras are part of the port)
function HighsExternalApi.tryLoad(directory, search_if_empty) return true end
function HighsExternalApi.getLoadStatus() return "" end
function HighsExternalApi.unload() end
function HighsExternalApi.reset() end

function HighsExternalApi.isAvailable(...)
    HighsExternalApi.tryLoad()
    for index = 1, select("#", ...) do
        if not isAvailableOne((select(index, ...))) then return false end
    end
    return true
end

function HighsExternalApi.thirdPartyNoticeHeader()
    return "Includes third-party software components, see THIRD_PARTY_NOTICES.md for full details"
end

function HighsExternalApi.getThirdPartyNotice(...)
    HighsExternalApi.tryLoad()
    local headers = vec("key", "name", "version", "license")
    local table = H.HighsTextTable.new(headers)
    for index = 1, select("#", ...) do appendNoticeRows((select(index, ...)), table) end

    table:sortRows(0) -- sort by key for consistent ordering
    return "Third-party components:\n\n" .. table:render()
end

function HighsExternalApi.getMissingFeatures(...)
    HighsExternalApi.tryLoad()
    local set = {}
    for index = 1, select("#", ...) do appendMissingNames((select(index, ...)), set) end
    -- std::set<std::string>: sorted
    local names = {}
    for name in pairs(set) do names[#names + 1] = name end
    table.sort(names)
    return table.concat(names, ", ")
end

-- logUnavailable<Features...>(log_options, type, format, ...): the features come first, as a
-- feature or a require(...) set
function HighsExternalApi.logUnavailable(features, log_options, type, format, ...)
    if HighsExternalApi.isAvailable(features) then return end
    format = format or ""
    local message = string.format(format, ...)
    local load_failure = HighsExternalApi.tryLoad() and "" or ". " .. HighsExternalApi.getLoadStatus()
    if H.highsLogUser then
        H.highsLogUser(log_options, type, "%s%sThe following features are unavailable: %s%s\n", message,
            #message > 0 and " " or "", HighsExternalApi.getMissingFeatures(features), load_failure)
    end
end

function HighsExtras.initialize(path, search_default_dirs)
    return HighsExternalApi.tryLoad(path, search_default_dirs) and HighsStatus.kOk or HighsStatus.kError
end

-- =========================================================================
-- IpxWrapper.cpp: HiPO
-- =========================================================================

function H.solveLpHipo(solver_object)
    local return_status, model_status = H.solveHipo(solver_object.options_, solver_object.timer_, solver_object.lp_,
        H.HighsHessian.new(), solver_object.basis_, solver_object.solution_, solver_object.model_status_,
        solver_object.highs_info_, solver_object.callback_)
    solver_object.model_status_ = model_status
    return return_status
end

function H.solveQpHipo(solver_object)
    local return_status, model_status = H.solveHipo(solver_object.options_, solver_object.timer_,
        solver_object.model_.lp_, solver_object.model_.hessian_, solver_object.basis_, solver_object.solution_,
        solver_object.model_status_, solver_object.highs_info_, solver_object.callback_)
    solver_object.model_status_ = model_status
    return return_status
end

local function prepareOpenBLAS(options)
    -- OpenBLAS threads are a process-wide setting, so the user can opt out of
    -- changing them
    if not options.hipo_serial_blas then return 0 end

    -- force openblas to run in serial, for determinism and better performance
    -- no-op if openblas is not used
    local threads_used = HighsExtras.blas.openblas_set_num_threads(1)
    local provider = HighsExtras.blas.getInfo().provider
    if provider:lower():find("openblas", 1, true) and threads_used ~= 1 then
        log(options, HighsLogType.kError, "OpenBLAS failed to set the number of threads to 1\n")
        return 1
    end
    return 0
end

function H.solveHipo(options, timer, lp, Q, highs_basis, highs_solution, model_status, highs_info, callback)
    -- Use HiPO
    --
    -- Can return HighsModelStatus (HighsStatus) values:
    --
    -- 1. kSolveError (kError) if various unlikely solution errors occur
    --
    -- 2. kTimeLimit (kWarning) if time limit is reached
    --
    -- 3. kIterationLimit (kWarning) if iteration limit is reached
    --
    -- 4. kUnknown (kWarning) if HiPO makes no progress or if
    -- IPM/crossover are imprecise
    --
    -- 5. kInfeasible (kOk) if HiPO identifies primal infeasibility
    --
    -- 6. kUnboundedOrInfeasible (kOk) if HiPO identifies dual
    -- infeasibility
    --
    -- kOptimal (kOk) if HiPO/crossover identify optimality
    --
    -- With a non-error return, if just HiPO has been run then a
    -- non-vertex primal solution is obtained; if crossover has been run
    -- then a basis and primal+dual solution are obtained.
    --
    --
    -- Indicate that there is no valid primal solution, dual solution or basis
    highs_basis.valid = false
    highs_solution.value_valid = false
    highs_solution.dual_valid = false
    -- Indicate that no imprecise solution has (yet) been found
    model_status = need("resetModelStatusAndHighsInfo")(model_status, highs_info)

    if prepareOpenBLAS(options) ~= 0 then
        model_status = HighsModelStatus.kSolveError
        return HighsStatus.kError, model_status
    end

    -- Create solver instance
    local Hipo = H.Hipo
    if not (Hipo and Hipo.Solver) then H.notPorted("hipo::Solver") end
    local hipo = Hipo.Solver.new()
    -- This creates ipx::LpSolver ipx_lps_, in case HiPO has to switch
    -- to IPX, so use the current HiGHS time as an offset for the
    -- ipx_lps.control_ elapsed time
    hipo:setIpxTimerOffset(timer and timer:read() or 0)

    if options.kkt_tolerance ~= H.kDefaultKktTolerance then
        log(options, HighsLogType.kInfo, "IpxWrapper: feasibility_tol = %g; optimality_tol = %g; crossover_tol = %g\n",
            options.kkt_tolerance, 1e-1 * options.kkt_tolerance, 1e-1 * options.kkt_tolerance)
    end

    hipo:setOptions(options)
    hipo:setTimer(timer)
    hipo:setCallback(callback)

    -- Load the problem
    local load_status = hipo:load(lp, Q)
    if load_status ~= 0 then
        model_status = HighsModelStatus.kSolveError
        return HighsStatus.kError, model_status
    end

    -- This information about the problem loaded into HiPO is needed for later
    local num_row, num_col = hipo:getOriginalDims()
    local rhs = vec()
    local constraints = vec()
    need("fillInRhsAndConstraints")(lp, rhs, constraints)

    hipo:solve()

    -- hipo.solved(), hipo.stopped(), hipo.failed() can be used to query if the
    -- status belongs to the solved, stopped or failed group.

    -- Get solver and solution information.
    local hipo_info = hipo:getInfo():copy()
    local solve_status = hipo_info.status
    highs_info.ipm_iteration_count = highs_info.ipm_iteration_count + hipo_info.ipm_iter + hipo_info.ipx_info.iter
    highs_info.crossover_iteration_count = highs_info.crossover_iteration_count +
        hipo_info.ipx_info.updates_crossover

    -- Report hipo status
    local solve_return_status = H.reportHipoStatus(options, solve_status, hipo)
    if solve_return_status == HighsStatus.kError then
        model_status = HighsModelStatus.kSolveError
        return HighsStatus.kError, model_status
    end

    -- Report crossover status
    local crossover_return_status = H.reportHipoCrossoverStatus(options, hipo_info.ipx_info.status_crossover,
        not Q:empty())
    if crossover_return_status == HighsStatus.kError then
        model_status = HighsModelStatus.kSolveError
        return HighsStatus.kError, model_status
    end

    local ipxStatusError = need("ipxStatusError")

    -- Failures should have been handled. Status should be stopped or solved.
    if ipxStatusError(not hipo:solved() and not hipo:stopped(), options, "Hipo",
            "status should be solved or stopped but value is", solve_status) then
        return HighsStatus.kError, model_status
    end

    if hipo:stopped() then
        local local_model_status = HighsModelStatus.kUnknown

        H.getHipoNonVertexSolution(options, lp, num_col, num_row, rhs, constraints, hipo, local_model_status,
            highs_solution)

        -- For crossover
        if need("illegalIpxStoppedCrossoverStatus")(hipo_info.ipx_info, options) then
            return HighsStatus.kError, model_status
        end
        -- Can stop and reach time limit
        if hipo_info.ipx_info.status_crossover == H.IPX_STATUS_time_limit then
            model_status = HighsModelStatus.kTimeLimit
            return HighsStatus.kWarning, model_status
        end

        -- if crossover didn't time out, then solver can only stop as follows
        if solve_status == Hipo.kStatusUserInterrupt then
            model_status = HighsModelStatus.kInterrupt
            return HighsStatus.kWarning, model_status
        elseif solve_status == Hipo.kStatusTimeLimit then
            model_status = HighsModelStatus.kTimeLimit
            return HighsStatus.kWarning, model_status
        elseif solve_status == Hipo.kStatusMaxIter then
            model_status = HighsModelStatus.kIterationLimit
            return HighsStatus.kWarning, model_status
        elseif solve_status == Hipo.kStatusNoProgress then
            H.reportHipoNoProgress(options, hipo_info)
            model_status = HighsModelStatus.kUnknown
            return HighsStatus.kWarning, model_status
        end
        -- (assert(1 == 0) in HiGHS)
    end

    -- Stopped status should have been handled. Status should be solved.
    if ipxStatusError(not hipo:solved(), options, "Hipo", "status should be solved but value is", solve_status) then
        return HighsStatus.kError, model_status
    end

    -- primal/dual infeasible
    if solve_status == Hipo.kStatusPrimalInfeasible or solve_status == Hipo.kStatusDualInfeasible then
        if solve_status == Hipo.kStatusPrimalInfeasible then
            model_status = HighsModelStatus.kInfeasible
        else
            model_status = HighsModelStatus.kUnboundedOrInfeasible
        end

        H.getHipoNonVertexSolution(options, lp, num_col, num_row, rhs, constraints, hipo, model_status,
            highs_solution)

        return HighsStatus.kOk, model_status
    end

    -- Status should be optimal or imprecise
    if ipxStatusError(solve_status ~= Hipo.kStatusOptimal and solve_status ~= Hipo.kStatusImprecise, options, "Hipo",
            "status should be optimal or imprecise but value is", solve_status) then
        return HighsStatus.kError, model_status
    end

    local have_basic_solution = hipo_info.ipx_info.status_crossover ~= H.IPX_STATUS_not_run

    local imprecise_solution = hipo_info.status == Hipo.kStatusImprecise or
        hipo_info.ipx_info.status_crossover == H.IPX_STATUS_imprecise

    if have_basic_solution then
        local hipo_solution = need("IpxSolution").new()
        hipo_solution.num_col = num_col
        hipo_solution.num_row = num_row
        vecResize(hipo_solution.ipx_col_value, num_col)
        vecResize(hipo_solution.ipx_row_value, num_row)
        vecResize(hipo_solution.ipx_col_dual, num_col)
        vecResize(hipo_solution.ipx_row_dual, num_row)
        vecResize(hipo_solution.ipx_row_status, num_row)
        vecResize(hipo_solution.ipx_col_status, num_col)

        local errflag = hipo:getBasicSolution(hipo_solution.ipx_col_value, hipo_solution.ipx_row_value,
            hipo_solution.ipx_row_dual, hipo_solution.ipx_col_dual, hipo_solution.ipx_row_status,
            hipo_solution.ipx_col_status)

        if errflag ~= 0 then
            log(options, HighsLogType.kError, "IPX crossover getting basic solution: flag = %d\n", errflag)
            return HighsStatus.kError, model_status
        end
        -- Convert the IPX basic solution to a HiGHS basic solution
        local status = need("ipxBasicSolutionToHighsBasicSolution")(options.log_options, lp, rhs, constraints,
            hipo_solution, highs_basis, highs_solution)
        if status ~= HighsStatus.kOk then
            log(options, HighsLogType.kError, "Failed to convert IPX basic solution to Highs basic solution\n")
            return HighsStatus.kError, model_status
        end
    else
        local local_model_status = imprecise_solution and HighsModelStatus.kUnknown or HighsModelStatus.kOptimal
        H.getHipoNonVertexSolution(options, lp, num_col, num_row, rhs, constraints, hipo, local_model_status,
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

function H.reportHipoNoProgress(options, hipo_info)
    log(options, HighsLogType.kWarning, "No progress: primal objective value       = %11.4g\n", hipo_info.p_obj)
    log(options, HighsLogType.kWarning, "No progress: max absolute primal residual = %11.4g\n", hipo_info.p_res_abs)
    log(options, HighsLogType.kWarning, "No progress: max absolute   dual residual = %11.4g\n", hipo_info.d_res_abs)
end

function H.getHipoNonVertexSolution(options, lp, num_col, num_row, rhs, constraint_type, hipo, model_status,
                                    highs_solution)
    local x = vecNew(num_col, 0.0)
    local xl = vecNew(num_col, 0.0)
    local xu = vecNew(num_col, 0.0)
    local zl = vecNew(num_col, 0.0)
    local zu = vecNew(num_col, 0.0)
    local slack = vecNew(num_row, 0.0)
    local y = vecNew(num_row, 0.0)

    hipo:getInteriorSolution(x, xl, xu, slack, y, zl, zu)
    need("ipxSolutionToHighsSolution")(options, lp, rhs, constraint_type, num_col, num_row, x, slack, y, zl, zu,
        highs_solution)
end

function H.reportHipoStatus(options, status, hipo)
    local Hipo = H.Hipo
    if hipo:solved() then
        log(options, HighsLogType.kInfo, "Hipo: Solved\n")
        return HighsStatus.kOk
    elseif hipo:stopped() then
        log(options, HighsLogType.kWarning, "Hipo: %s\n", Hipo.statusString(status))
        return HighsStatus.kWarning
    elseif hipo:failed() then
        log(options, HighsLogType.kError, "Hipo: %s\n", Hipo.statusString(status))
    end
    return HighsStatus.kError
end

function H.reportHipoCrossoverStatus(options, status, is_qp)
    if is_qp and options.run_crossover == H.kHighsOnString then
        log(options, HighsLogType.kWarning, "Hipo: Crossover not available for QP\n")
        return HighsStatus.kWarning
    end

    if status == H.IPX_STATUS_not_run then
        if options.run_crossover == H.kHighsOnString then
            -- Warn if crossover not run and run_crossover option is "on"
            log(options, HighsLogType.kWarning, "Hipo: Crossover not run\n")
            return HighsStatus.kWarning
        end
        return HighsStatus.kOk
    elseif status == H.IPX_STATUS_optimal then
        log(options, HighsLogType.kInfo, "Hipo: Crossover optimal\n")
        return HighsStatus.kOk
    elseif status == H.IPX_STATUS_imprecise then
        log(options, HighsLogType.kWarning, "Hipo: Crossover imprecise\n")
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_primal_infeas then
        log(options, HighsLogType.kWarning, "Hipo: Crossover primal infeasible\n")
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_dual_infeas then
        log(options, HighsLogType.kWarning, "Hipo: Crossover dual infeasible\n")
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_user_interrupt then
        log(options, HighsLogType.kWarning, "Hipo: Crossover user interrupt\n")
        return HighsStatus.kOk
    elseif status == H.IPX_STATUS_time_limit then
        log(options, HighsLogType.kWarning, "Hipo: Crossover reached time limit\n")
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_iter_limit then
        log(options, HighsLogType.kWarning, "Hipo: Crossover reached iteration limit\n")
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_no_progress then
        log(options, HighsLogType.kWarning, "Hipo: Crossover no progress\n")
        return HighsStatus.kWarning
    elseif status == H.IPX_STATUS_failed then
        log(options, HighsLogType.kError, "Hipo: Crossover failed\n")
        return HighsStatus.kError
    elseif status == H.IPX_STATUS_debug then
        log(options, HighsLogType.kError, "Hipo: Crossover debug\n")
        return HighsStatus.kError
    else
        log(options, HighsLogType.kError, "Hipo: Crossover unrecognised status\n")
        return HighsStatus.kError
    end
end
