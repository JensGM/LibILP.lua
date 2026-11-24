-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/quass.cpp and quass.hpp, HiGHS 1.16.0. MIT licence.
--
-- Quass: the active set method for convex QP.
--
--   local quass = H.Quass.new(rt)
--   quass:solve(x0, ra, b0, timer, callback)
--
-- timer is the HighsTimer of the run, read as timer:read(); it may be nil
-- while there is no HighsTimer, and then the time read is 0 and time_limit
-- has no effect. The loop calls H.tick() where it checks the time limit; a
-- cancelled solve stops as an interrupted one does (kInterrupt).
local H = LibILP.highs

local abs, log, floor = math.abs, math.log, math.floor
local kHighsInf = H.kHighsInf
local vecPush = H.vecPush

local Quass = {}
Quass.__index = Quass
H.Quass = Quass

function Quass.new(rt)
    return setmetatable({ runtime = rt }, Quass)
end

local function readTimer(timer)
    if timer then return timer:read() end
    return 0
end

local function wallTime()
    if H.getWallTime then return H.getWallTime() end
    return 0
end

local function loginformation(rt, basis, factor, timer)
    local statistics = rt.statistics
    vecPush(statistics.iteration, statistics.num_iterations)
    vecPush(statistics.nullspacedimension, rt.instance.num_var - basis:getnumactive())
    vecPush(statistics.objval, rt.instance:objval(rt.primal))
    vecPush(statistics.time, readTimer(timer))
    local sm = rt.instance:sumnumprimalinfeasibilities(rt.primal, rt.rowactivity)
    vecPush(statistics.sum_primal_infeasibilities, sm.sum)
    vecPush(statistics.num_primal_infeasibilities, sm.num)
    vecPush(statistics.density_factor, factor:density())
    vecPush(statistics.density_nullspace, 0.0)
end

local function tidyup(p, rowmove, basis, runtime)
    local active = basis:getactive()
    local num_con = runtime.instance.num_con
    for k = 0, active.n - 1 do
        local acon = active[k]
        if acon >= num_con then
            p.value[acon - num_con] = 0.0
        else
            rowmove.value[acon] = 0.0
        end
    end
end

local function computerowmove(runtime, basis, p, rowmove)
    runtime.instance.A:mat_vec(p, rowmove)
    return
    -- (HiGHS keeps here, commented out as unreachable, a computation of
    -- rowmove through the transpose of A)
end

-- VECTOR
-- QpVector& computesearchdirection_minor(rt, bas, cf, redgrad, p, QpSolverStatus& status):
-- returns p and status
local function computesearchdirection_minor(rt, bas, cf, redgrad, p)
    local status = H.QpSolverStatus.OK
    local g2 = -redgrad:get() -- TODO PERF: buffer QpVector
    g2:sanitize()
    status = cf:solve(g2)
    if status ~= H.QpSolverStatus.OK then
        return bas:Zprod(g2, p), status -- Bogus return to satisfy method definition
    end
    g2:sanitize()

    return bas:Zprod(g2, p), status
end

-- VECTOR
-- QpVector& computesearchdirection_major(runtime, basis, factor, yp, gradient, gyp, l, m, p,
--                                        QpSolverStatus& status): returns p and status
local function computesearchdirection_major(runtime, basis, factor, yp, gradient, gyp, l, m, p)
    local status = H.QpSolverStatus.OK
    local yyp = yp
    -- if (gradient.getGradient().dot(yp) > 0.0) {
    --   yyp.scale(-1.0);
    -- }
    runtime.instance.Q:mat_vec(yyp, gyp)
    if basis:getnumactive() < runtime.instance.num_var then
        basis:Ztprod(gyp, m)
        l:assign(m)
        status = factor:solveL(l)
        if status ~= H.QpSolverStatus.OK then
            return p:saxpy(-1.0, 1.0, yyp), status -- Bogus return to satisfy method definition
        end
        local v = l:copy() -- TODO PERF: buffer QpVector
        factor:solveLT(v)
        -- the triangular solves fill in v beyond the sparsity pattern of m,
        -- which Zprod reads
        v:resparsify()
        basis:Zprod(v, p)
        -- p = +/-(yp - Zv), the part of yp that is Q-conjugate to Z, with the
        -- sign that makes p a descent direction
        if gradient:getGradient():dot(yyp) < 0.0 then
            return p:saxpy(-1.0, 1.0, yyp), status
        else
            return p:saxpy(1.0, -1.0, yyp), status
        end
    else
        return p:repopulate(yp):scale(-gradient:getGradient():dot(yp)), status
        -- return -yp;
    end
end

-- double computemaxsteplength(runtime, p, gradient, buffer_Qp, bool& zcd): returns the step
-- length and zcd
local function computemaxsteplength(runtime, p, gradient, buffer_Qp, zcd)
    local denominator = p * runtime.instance.Q:mat_vec(p, buffer_Qp)
    if abs(denominator) > runtime.settings.pQp_zero_threshold then
        local numerator = -(p * gradient:getGradient())
        if numerator < 0.0 then
            return 0.0, zcd
        else
            return numerator / denominator, zcd
        end
    else
        zcd = true
        return kHighsInf, zcd
    end
end

-- QpSolverStatus reduce(rt, basis, newactivecon, buffer_d, HighsInt& maxabsd,
--                       HighsInt& constrainttodrop, double& log_d):
-- returns the status, maxabsd, constrainttodrop and log_d
local function reduce(rt, basis, newactivecon, buffer_d, maxabsd, constrainttodrop, log_d)
    local idx = H.indexof(basis:getinactive(), newactivecon)
    if idx ~= -1 then
        maxabsd = idx
        constrainttodrop = newactivecon
        H.QpVector.unit(basis:getinactive().n, idx, buffer_d)
        return H.QpSolverStatus.OK, maxabsd, constrainttodrop, log_d
        -- return NullspaceReductionResult(true);
    end

    -- TODO: this operation is inefficient.
    local aq = rt.instance.A:t():extractcol(newactivecon) -- TODO PERF: buffer QpVector
    basis:Ztprod(aq, buffer_d, true, newactivecon)

    maxabsd = 0
    local d_index, d_value = buffer_d.index, buffer_d.value
    for i = 0, buffer_d.num_nz - 1 do
        if abs(d_value[d_index[i]]) > abs(d_value[maxabsd]) then
            maxabsd = d_index[i]
        end
    end
    constrainttodrop = basis:getinactive()[maxabsd]
    if abs(d_value[maxabsd]) < rt.settings.d_zero_threshold then
        log_d = log(abs(d_value[maxabsd])) / log(10)
        return H.QpSolverStatus.DEGENERATE, maxabsd, constrainttodrop, log_d
    end
    return H.QpSolverStatus.OK, maxabsd, constrainttodrop, log_d
    -- return NullspaceReductionResult(idx != -1);
end

local function getPricing(runtime, basis, redcosts)
    local pricing = runtime.settings.pricing
    local PricingStrategy = H.PricingStrategy
    if pricing == PricingStrategy.SteepestEdge then
        return H.SteepestEdgePricing.new(runtime, basis, redcosts)
    elseif pricing == PricingStrategy.Devex then
        return H.DevexPricing.new(runtime, basis, redcosts)
    elseif pricing == PricingStrategy.DantzigWolfe then
        return H.DantzigPricing.new(runtime, basis, redcosts)
    end
    return nil
end

local function regularize(rt)
    if not rt.settings.hessian_regularization_on then
        return
    end
    -- This regularization is not called, since
    -- rt.settings.hessian_regularization_on is false
    --
    -- add small diagonal to hessian
    local mat = rt.instance.Q.mat
    for i = 0, rt.instance.num_var - 1 do
        for index = mat.start[i], mat.start[i + 1] - 1 do
            if mat.index[index] == i then
                mat.value[index] = mat.value[index] + rt.settings.hessian_regularization_value
            end
        end
    end
end

-- (compute_actual_duals, compute_primal_violation and compute_dual_violation
-- are inside #if 0 in HiGHS)

local function check_reinvert_due(basis)
    -- reinvert can be triggered by basis
    return basis:getreinversionhint()
end

local function reinvert(basis, factor, grad, rc, rg, pricing)
    basis:rebuild()
    -- Recompute Cholesky
    local status = factor:recompute()
    if status ~= H.QpSolverStatus.OK then return status end
    grad:recompute()
    rc:recompute()
    rg:recompute()
    -- pricing->recompute();
    return H.QpSolverStatus.OK
end

function Quass:solve(x0, ra, b0, timer, callback)
    -- feenableexcept(FE_ALL_EXCEPT & ~FE_INEXACT & ~FE_UNDERFLOW);
    local QpVector, QpSolverStatus, QpModelStatus, BasisStatus = H.QpVector, H.QpSolverStatus, H.QpModelStatus,
        H.BasisStatus
    local runtime = self.runtime
    local kCallbackQpInterrupt = H.kCallbackQpInterrupt

    runtime.statistics.time_start = wallTime()
    local basis = b0
    runtime.primal:assign(x0)

    -- TODO: remove redundant equations before starting
    -- HOWTO: from crash start, check all (near-)equality constraints (not
    -- bounds). if the residual is 0 (or near-zero?), remove constraint

    local gradient = H.Gradient.new(runtime)
    local redcosts = H.ReducedCosts.new(runtime, basis, gradient)
    local redgrad = H.ReducedGradient.new(runtime, basis, gradient)
    local factor = H.CholeskyFactor.new(runtime, basis)
    runtime.instance.A:mat_vec(runtime.primal, runtime.rowactivity)
    local pricing = getPricing(runtime, basis, redcosts)

    local num_var = runtime.instance.num_var
    local p = QpVector.new(num_var)
    local rowmove = QpVector.new(runtime.instance.num_con)

    local buffer_yp = QpVector.new(num_var)
    local buffer_gyp = QpVector.new(num_var)
    local buffer_l = QpVector.new(num_var)
    local buffer_m = QpVector.new(num_var)

    local buffer_Qp = QpVector.new(num_var)

    -- buffers for reduction
    local buffer_d = QpVector.new(num_var)

    regularize(runtime)

    runtime.relaxed_for_ratiotest = H.ratiotest_relax_instance(runtime)

    local last_logging_iteration = runtime.statistics.num_iterations - 1
    local last_logging_time = 0
    local logging_time_interval = 10

    local current_num_active = basis:getnumactive()
    local atfsep = current_num_active == num_var
    local null = 0
    runtime.settings.iteration_log_header:fire(null)
    local _ -- (the vectors that the search direction functions return)
    while true do
        -- check iteration limit
        if runtime.statistics.num_iterations >= runtime.settings.iteration_limit then
            runtime.status = QpModelStatus.kIterationLimit
            break
        end

        -- check time limit
        if readTimer(timer) >= runtime.settings.time_limit then
            runtime.status = QpModelStatus.kTimeLimit
            break
        end
        -- (the port: a cancelled solve stops here as an interrupted one does)
        if H.tick() then
            runtime.status = QpModelStatus.kInterrupt
            return
        end
        -- Check interrupt
        if callback.active[kCallbackQpInterrupt] then
            callback:clearHighsCallbackOutput()
            callback.data_out.qpasm_iteration_count = runtime.statistics.num_iterations
            callback.data_out.objective_function_value = runtime.instance:objval(runtime.primal)
            if callback:callbackAction(kCallbackQpInterrupt, "QP: interrupt") then
                runtime.status = QpModelStatus.kInterrupt
                return
            end
        end
        -- Check null space limit
        if basis:getnuminactive() > runtime.settings.nullspace_limit then
            runtime.settings.nullspace_limit_log:fire(runtime.settings.nullspace_limit)
            runtime.status = QpModelStatus.kLargeNullspace
            return
        end

        -- LOGGING
        local force_logging = false
        local run_time = readTimer(timer)
        if force_logging or
            ((runtime.statistics.num_iterations % runtime.settings.reportingfequency == 0 or
                    run_time - last_logging_time > logging_time_interval) and
                runtime.statistics.num_iterations > last_logging_iteration) then
            local log_report = true
            if runtime.statistics.num_iterations > 10 * runtime.settings.reportingfequency then
                runtime.settings.reportingfequency = runtime.settings.reportingfequency * 10
                log_report = false
            end
            if run_time > 10 * logging_time_interval then logging_time_interval = logging_time_interval * 2.0 end
            if force_logging or log_report then
                last_logging_time = run_time
                last_logging_iteration = runtime.statistics.num_iterations
                loginformation(runtime, basis, factor, timer)
                runtime.settings.iteration_log:fire(runtime.statistics)
            end
        end

        -- REINVERSION
        local status
        local function notOkReturn()
            if status == QpSolverStatus.NOTPOSITIVDEFINITE then
                runtime.status = QpModelStatus.kNonConvex
            else
                runtime.status = QpModelStatus.kError
            end
            return
        end

        if check_reinvert_due(basis) then
            status = reinvert(basis, factor, gradient, redcosts, redgrad, pricing)
            if status ~= QpSolverStatus.OK then return notOkReturn() end
        end

        local zero_curvature_direction = false
        local maxsteplength = 1.0
        if atfsep then
            -- Determine a variable to relax from being active. If there is
            -- none, then basis is optimal
            local minidx = pricing:price(runtime.primal, gradient:getGradient())
            if minidx == -1 then
                runtime.status = QpModelStatus.kOptimal
                break
            end
            -- Now perform a real iteration
            runtime.statistics.num_iterations = runtime.statistics.num_iterations + 1

            local unit = basis:getindexinfactor()[minidx]
            QpVector.unit(num_var, unit, buffer_yp)
            basis:btran(buffer_yp, buffer_yp, true, minidx)

            buffer_l.dim = basis:getnuminactive()
            buffer_m.dim = basis:getnuminactive()
            _, status = computesearchdirection_major(runtime, basis, factor, buffer_yp, gradient, buffer_gyp, buffer_l,
                buffer_m, p)
            if status ~= QpSolverStatus.OK then return notOkReturn() end
            basis:deactivate(minidx)
            computerowmove(runtime, basis, p, rowmove)
            tidyup(p, rowmove, basis, runtime)
            maxsteplength = kHighsInf
            -- if (runtime.instance.Q.mat.value.size() > 0) {
            maxsteplength, zero_curvature_direction = computemaxsteplength(runtime, p, gradient, buffer_Qp,
                zero_curvature_direction)
            if not zero_curvature_direction then
                status = factor:expand(buffer_yp, buffer_gyp, buffer_l, buffer_m, p * buffer_Qp)
                if status ~= QpSolverStatus.OK then return notOkReturn() end
            end
            redgrad:expand(buffer_yp)
        else
            -- Compute a search direction - which may be zero, in which case
            -- atfsep is set true and the loop repeats with this
            -- condition. In particular, this happens when the current basis
            -- is optimal
            _, status = computesearchdirection_minor(runtime, basis, factor, redgrad, p)
            if status ~= QpSolverStatus.OK then return notOkReturn() end
            computerowmove(runtime, basis, p, rowmove)
            tidyup(p, rowmove, basis, runtime)
            runtime.instance.Q:mat_vec(p, buffer_Qp)
        end
        if p:norm2() < runtime.settings.pnorm_zero_threshold or maxsteplength == 0.0 or
            (false and abs(gradient:getGradient():dot(p)) < runtime.settings.improvement_zero_threshold) then
            atfsep = true
        else
            -- Now perform a real iteration
            runtime.statistics.num_iterations = runtime.statistics.num_iterations + 1

            local stepres = H.ratiotest(runtime, p, rowmove, maxsteplength)
            if stepres.limitingconstraint ~= -1 then
                local constrainttodrop
                local maxabsd
                -- #2734 requires addition of log_d to parameter list of reduce
                -- so that former printf can be handled with
                -- runtime.settings.degeneracy_fail_log.fire, which isn't
                -- available to reduce since it's not a member of the Quass
                -- struct
                local kIllegalLogDValue = kHighsInf
                local log_d = kIllegalLogDValue
                status, maxabsd, constrainttodrop, log_d = reduce(runtime, basis, stepres.limitingconstraint, buffer_d,
                    maxabsd, constrainttodrop, log_d)
                if status ~= QpSolverStatus.OK then
                    -- Possibly perform degeneracy failure logging
                    if status == QpSolverStatus.DEGENERATE then
                        -- Ensure that log_d has been set
                        local degeneracy_fail_data = { first = maxabsd, second = log_d }
                        runtime.settings.degeneracy_fail_log:fire(degeneracy_fail_data)
                    end
                    runtime.status = QpModelStatus.kUndetermined
                    return
                end
                if not zero_curvature_direction then
                    factor:reduce(buffer_d, maxabsd,
                        H.indexof(basis:getinactive(), stepres.limitingconstraint) ~= -1)
                else
                    -- yp was not added to the factor, and the change of basis alters
                    -- the other null space columns too: recompute the factor when next
                    -- needed
                    factor:invalidate()
                end
                redgrad:reduce(buffer_d, maxabsd)
                redgrad:update(stepres.alpha, false)

                status = basis:activate(runtime.settings, stepres.limitingconstraint,
                    stepres.nowactiveatlower and BasisStatus.kActiveAtLower or BasisStatus.kActiveAtUpper,
                    constrainttodrop, pricing)
                if status ~= QpSolverStatus.OK then
                    runtime.status = QpModelStatus.kUndetermined
                    return
                end
                if basis:getnumactive() ~= num_var then
                    atfsep = false
                end
            else
                if stepres.alpha == kHighsInf then
                    -- unbounded
                    runtime.status = QpModelStatus.kUnbounded
                    return
                end
                atfsep = false
                redgrad:update(stepres.alpha, false)
            end

            runtime.primal:saxpy(stepres.alpha, p)
            runtime.rowactivity:saxpy(stepres.alpha, rowmove)

            gradient:update(buffer_Qp, stepres.alpha)
            redcosts:update()
        end
    end

    loginformation(runtime, basis, factor, timer)
    runtime.settings.iteration_log:fire(runtime.statistics)
    --  basis.report();

    runtime.instance:sumnumprimalinfeasibilities(runtime.primal, runtime.instance.A:mat_vec(runtime.primal))

    local lambda = redcosts:getReducedCosts()
    local active = basis:getactive()
    for k = 0, active.n - 1 do
        local e = active[k]
        local indexinbasis = basis:getindexinfactor()[e]
        if e >= runtime.instance.num_con then
            -- active variable bound
            local var = e - runtime.instance.num_con
            runtime.dualvar.value[var] = lambda.value[indexinbasis]
        else
            runtime.dualcon.value[e] = lambda.value[indexinbasis]
        end
    end
    runtime.dualcon:resparsify()
    runtime.dualvar:resparsify()

    -- (commented-out checks of the primal and dual violation)

    -- extract basis status
    for i = 0, runtime.instance.num_var - 1 do
        runtime.status_var[i] = basis:getstatus(runtime.instance.num_con + i)
    end

    for i = 0, runtime.instance.num_con - 1 do
        runtime.status_con[i] = basis:getstatus(i)
    end

    if basis:getnumactive() == runtime.instance.num_var then
        runtime.primal:assign(basis:recomputex(runtime.instance))
    end
    -- x.report("x");
    runtime.statistics.time_end = wallTime()
end
