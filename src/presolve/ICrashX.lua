-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/ICrashX.cpp and ICrashX.h, HiGHS 1.16.0. MIT licence.
--
--   status, model_status = callCrossover(options, lp, highs_basis, highs_solution,
--                                        model_status, highs_info, highs_callback)
--
-- HighsModelStatus& model_status is an in-out scalar: it is passed in and
-- returned after the status. The basis, solution and info are changed in
-- place.
--
-- IPX is reached through what package 11 provides, under HiGHS's names:
--   num_col, num_row, offset = H.fillInIpxData(lp, objective, col_lb, col_ub, Ap, Ai, Av, rhs,
--                                              constraint_type)
--     (ipm/IpxWrapper: the HighsInt& and double& are returned, the vectors
--     filled in place; constraint_type holds one-character strings)
--   H.Ipx.Parameters.new(), H.Ipx.LpSolver.new() with SetParameters, SetCallback,
--   LoadModel, CrossoverFromStartingPoint (nil where C++ passes nullptr),
--   GetInfo and GetBasicSolution, the IPX_STATUS_* constants in H, and
--   H.IpxSolution.new() (ipm/IpxSolution.h) when it is there.
-- A piece that is not there raises "not ported: <name>".
local H = LibILP.highs

local vec, vecNew, vecPush, vecAssign, vecResize = H.vec, H.vecNew, H.vecPush, H.vecAssign, H.vecResize
local HighsCDouble = H.HighsCDouble
local kHighsInf = H.kHighsInf
local math_abs, math_min, math_max = math.abs, math.min, math.max

local function isfinite(x) return x == x and x ~= kHighsInf and x ~= -kHighsInf end

local function need(value, name)
    if value == nil then H.notPorted(name) end
    return value
end

function H.callCrossover(options, lp, highs_basis, highs_solution, model_status, highs_info, highs_callback)
    local fillInIpxData = need(H.fillInIpxData, "fillInIpxData")
    local Ipx = need(H.Ipx, "ipx")
    local objective, col_lb, col_ub, Av, rhs = vec(), vec(), vec(), vec(), vec()
    local Ap, Ai = vec(), vec()
    local constraint_type = vec()

    local num_col, num_row, offset = fillInIpxData(lp, objective, col_lb, col_ub, Ap, Ai, Av, rhs, constraint_type)
    -- if (res != IpxStatus::OK) return HighsStatus::kError;

    local log_options = options.log_options

    local parameters = need(Ipx.Parameters, "ipx::Parameters").new()
    parameters.run_crossover = 1 -- 1 = "on"
    parameters.crash_basis = 1 -- 0 = slack basis; 1 = crash basis
    parameters.display = 1
    if not options.output_flag then parameters.display = 0 end
    -- Modify parameters.debug according to log_dev_level
    parameters.debug = 0
    if options.log_dev_level == H.kHighsLogDevLevelDetailed then
        -- Default options.log_dev_level setting is kHighsLogDevLevelNone, yielding
        -- default setting debug = 0
    elseif options.log_dev_level == H.kHighsLogDevLevelInfo then
        parameters.debug = 2
    elseif options.log_dev_level == H.kHighsLogDevLevelVerbose then
        parameters.debug = 4
    end
    parameters.highs_logging = true
    parameters.log_options = options.log_options
    parameters.time_limit = options.time_limit

    local lps = need(Ipx.LpSolver, "ipx::LpSolver").new()
    lps:SetParameters(parameters)

    -- Set pointer to any callback
    lps:SetCallback(highs_callback)

    local load_status = lps:LoadModel(num_col, offset, objective, col_lb, col_ub, num_row, Ap, Ai, Av, rhs,
        constraint_type)
    if load_status ~= 0 then
        H.highsLogUser(log_options, H.HighsLogType.kError, "Error loading ipx model\n")
        return H.HighsStatus.kError, model_status
    end

    -- IPX's columns are the LP's plus one slack per row with two
    -- finite, distinct bounds (fillInIpxData; coefficient -1, the row
    -- becomes '='), and its rows are the LP's less any free rows.
    local use_duals = highs_solution.dual_valid and highs_solution.col_dual.n == lp.num_col_ and
        highs_solution.row_dual.n == lp.num_row_

    -- IPX accepts only an exactly complementary start: a column with z
    -- > 0 must sit at its lower bound, z < 0 at its upper; a row's
    -- slack must be at its bound wherever its dual is nonzero. An
    -- approximate (first-order or early-stopped) point is not, and IPX
    -- would refuse it (invalid vector).  Per coordinate, either move
    -- the primal onto the bound or zero the dual, whichever is the
    -- smaller relative change.
    local cost_scale = 1.0
    for k = 0, objective.n - 1 do cost_scale = math_max(cost_scale, math_abs(objective[k])) end
    local num_snapped = 0
    local num_dual_zeroed = 0
    local sum_snapped = 0
    local sum_dual_zeroed = 0
    local use_primal_tolerance = 0 -- options.primal_feasibility_tolerance;
    local use_dual_tolerance = 0 -- options.dual_feasibility_tolerance;

    local x = vecNew(num_col, 0.0)
    local y = vec()
    local z = vec()

    -- Duals of maximizations must be negated
    local sense = lp.sense_ == H.ObjSense.kMinimize and 1 or -1

    -- Boxed rows l <= a^Tx <= u are converted using explicit slack s to
    -- a^Tx - s = 0; l <= s <= u
    --
    -- Hence, i \in [lp.num_col_, num_col), Ap[i + 1] == Ap[i] + 1,
    -- Av[Ap[i]] = -1 and rhs[Ai[Ap[i]]] = 0
    --
    -- Since IPX excludes any free rows, skip them in mapping the LP's
    -- row duals onto y
    local ipx_num_row = 0
    for iRow = 0, lp.num_row_ - 1 do
        if lp.row_lower_[iRow] <= -kHighsInf and lp.row_upper_[iRow] >= kHighsInf then
            -- Free row not in IPX: any dual it has should be small, but is ignored
            local dual = sense * highs_solution.row_dual[iRow]
            if dual ~= 0 then
                num_dual_zeroed = num_dual_zeroed + 1
                sum_dual_zeroed = sum_dual_zeroed + math_abs(dual)
            end
        else
            if use_duals then vecPush(y, sense * highs_solution.row_dual[iRow]) end
            ipx_num_row = ipx_num_row + 1
        end
    end

    for i = 0, lp.num_col_ - 1 do
        x[i] = math_min(math_max(highs_solution.col_value[i], col_lb[i]), col_ub[i])
    end
    if use_duals then
        vecAssign(z, num_col, 0.0)
        for i = 0, lp.num_col_ - 1 do z[i] = sense * highs_solution.col_dual[i] end
        for i = lp.num_col_, num_col - 1 do z[i] = y[Ai[Ap[i]]] end
    end

    -- (double& value, double& dual are returned)
    local function complement(value, dual, lower, upper)
        if dual > use_dual_tolerance then
            if value == lower then return value, dual end
            if isfinite(lower) and (value - lower) / (1 + math_abs(lower)) <= dual / cost_scale then
                sum_snapped = sum_snapped + math_abs(value - lower)
                num_snapped = num_snapped + 1
                value = lower
            else
                sum_dual_zeroed = sum_dual_zeroed + math_abs(dual)
                num_dual_zeroed = num_dual_zeroed + 1
                dual = 0
            end
        elseif dual < -use_dual_tolerance then
            if value == upper then return value, dual end
            if isfinite(upper) and (upper - value) / (1 + math_abs(upper)) <= -dual / cost_scale then
                sum_snapped = sum_snapped + math_abs(value - upper)
                num_snapped = num_snapped + 1
                value = upper
            else
                sum_dual_zeroed = sum_dual_zeroed + math_abs(dual)
                num_dual_zeroed = num_dual_zeroed + 1
                dual = 0
            end
        end
        return value, dual
    end
    if use_duals then
        for i = 0, lp.num_col_ - 1 do x[i], z[i] = complement(x[i], z[i], col_lb[i], col_ub[i]) end
    end

    -- Compute the row activites for the original LP
    local activity = vec()
    for i = 0, num_row - 1 do vecPush(activity, HighsCDouble.new(0.0)) end
    for i = 0, lp.num_col_ - 1 do
        for p = Ap[i], Ap[i + 1] - 1 do activity[Ai[p]]:add(Av[p] * x[i]) end
    end

    if num_col > lp.num_col_ then
        for i = lp.num_col_, num_col - 1 do
            local row = Ai[Ap[i]]
            local value = activity[row]:double()
            x[i] = math_min(math_max(value, col_lb[i]), col_ub[i])
            if use_duals then
                x[i], z[i] = complement(x[i], z[i], col_lb[i], col_ub[i])
                y[row] = z[i]
            end
        end
    end

    -- Build slack variables from rhs-A*x but subject to sign conditions.
    -- Complete the calculation of the activities for IPX
    for i = lp.num_col_, num_col - 1 do activity[Ai[Ap[i]]]:sub(x[i]) end

    local slack = vecNew(num_row, 0)
    for i = 0, num_row - 1 do
        slack[i] = (HighsCDouble.new(rhs[i]) - activity[i]):double()
        local kind = constraint_type[i]
        if kind == "=" then
            slack[i] = 0.0
        elseif kind == "<" then
            -- slack in [0, inf), reduced cost -y
            slack[i] = math_max(slack[i], 0.0)
            if use_duals then
                local dual = -y[i]
                slack[i], dual = complement(slack[i], dual, 0.0, kHighsInf)
                y[i] = -dual
            end
        elseif kind == ">" then
            -- slack in (-inf, 0], reduced cost -y
            slack[i] = math_min(slack[i], 0.0)
            if use_duals then
                local dual = -y[i]
                slack[i], dual = complement(slack[i], dual, -kHighsInf, 0.0)
                y[i] = -dual
            end
        end
    end

    local crossover_status
    local kInfo = H.HighsLogType.kInfo
    if use_duals then
        H.highsLogUser(log_options, kInfo, "Calling IPX crossover with primal and dual values")
        if num_snapped ~= 0 or num_dual_zeroed ~= 0 then
            H.highsLogUser(log_options, kInfo, ": made complementary with\n")
            if num_snapped ~= 0 then
                H.highsLogUser(log_options, kInfo, "   %d primal value%s moved to a bound (total changes = %g)\n",
                    num_snapped, H.highsIntToPlural(num_snapped), sum_snapped)
            end
            if num_dual_zeroed ~= 0 then
                H.highsLogUser(log_options, kInfo, "   %d dual%s zeroed (total changes = %g)\n", num_dual_zeroed,
                    H.highsIntToPlural(num_dual_zeroed), sum_dual_zeroed)
            end
        else
            H.highsLogUser(log_options, kInfo, "\n")
        end
        crossover_status = lps:CrossoverFromStartingPoint(x, slack, y, z)
    else
        H.highsLogUser(log_options, kInfo, "Calling IPX crossover with only primal values\n")
        crossover_status = lps:CrossoverFromStartingPoint(x, slack, nil, nil)
    end

    if crossover_status ~= 0 then
        H.highsLogUser(log_options, H.HighsLogType.kError, "IPX crossover error: flag = %d\n", crossover_status)
        return H.HighsStatus.kError, model_status
    end
    local ipx_info = lps:GetInfo()
    highs_info.crossover_iteration_count = highs_info.crossover_iteration_count + ipx_info.updates_crossover
    local imprecise_solution = ipx_info.status_crossover == H.IPX_STATUS_imprecise
    if ipx_info.status_crossover ~= H.IPX_STATUS_optimal and ipx_info.status_crossover ~= H.IPX_STATUS_imprecise and
        ipx_info.status_crossover ~= H.IPX_STATUS_time_limit then
        H.highsLogUser(log_options, H.HighsLogType.kError, "IPX crossover failed: status = %d\n",
            ipx_info.status_crossover)
        return H.HighsStatus.kError, model_status
    end
    if ipx_info.status_crossover == H.IPX_STATUS_time_limit then
        model_status = H.HighsModelStatus.kTimeLimit
        return H.HighsStatus.kWarning, model_status
    end

    -- Get basis
    -- (IpxSolution of ipm/IpxSolution.h, or a table with its fields where
    -- that struct is not there: lp_data/HighsSolution takes either)
    local ipx_solution = H.IpxSolution and H.IpxSolution.new() or {}
    for _, field in ipairs({ "ipx_col_value", "ipx_row_value", "ipx_col_dual", "ipx_row_dual", "ipx_row_status",
        "ipx_col_status" }) do
        if ipx_solution[field] == nil then ipx_solution[field] = vec() end
    end
    ipx_solution.num_col = num_col
    ipx_solution.num_row = num_row
    vecResize(ipx_solution.ipx_col_value, num_col)
    vecResize(ipx_solution.ipx_row_value, num_row)
    vecResize(ipx_solution.ipx_col_dual, num_col)
    vecResize(ipx_solution.ipx_row_dual, num_row)
    vecResize(ipx_solution.ipx_row_status, num_row)
    vecResize(ipx_solution.ipx_col_status, num_col)
    local errflag = lps:GetBasicSolution(ipx_solution.ipx_col_value, ipx_solution.ipx_row_value,
        ipx_solution.ipx_row_dual, ipx_solution.ipx_col_dual, ipx_solution.ipx_row_status,
        ipx_solution.ipx_col_status)
    if errflag ~= 0 then
        H.highsLogUser(log_options, H.HighsLogType.kError, "IPX crossover getting basic solution: flag = %d\n",
            errflag)
        return H.HighsStatus.kError, model_status
    end

    -- Convert the IPX basic solution to a HiGHS basic solution
    local status = H.ipxBasicSolutionToHighsBasicSolution(options.log_options, lp, rhs, constraint_type,
        ipx_solution, highs_basis, highs_solution)

    if status ~= H.HighsStatus.kOk then
        H.highsLogUser(log_options, H.HighsLogType.kError,
            "Failed to convert IPX basic solution to Highs basic solution\n")
        return H.HighsStatus.kError, model_status
    end
    highs_info.basis_validity = highs_basis.valid and H.kBasisValidityValid or H.kBasisValidityInvalid
    local return_status
    if imprecise_solution then
        model_status = H.HighsModelStatus.kUnknown
        return_status = H.HighsStatus.kWarning
    else
        model_status = H.HighsModelStatus.kOptimal
        return_status = H.HighsStatus.kOk
    end
    return return_status, model_status
end
