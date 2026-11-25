-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/ipm.cc and ipm.h, HiGHS 1.16.0. MIT licence.
--
-- IPM implements an interior point method based on KKTSolver and Iterate.
-- The algorithm is a variant of Mehrotra's [1] predictor-corrector method
-- that requires two linear system solves per iteration.
--
-- [1] S. Mehrotra, "On the implementation of a primal-dual interior point
--     method", SIAM J. Optim., 2 (1992).
--
-- PrintHeader and PrintOutput write the iteration log, which the port drops:
-- they do nothing. (PrintOutput only reads the iterate; with debug level 4 it
-- would also add to info.time_symb_invert.) The pointers of SolveNewtonSystem
-- are vectors or nil.
-- Needs control, kkt_solver, iterate, timer and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local abs, sqrt, huge = math.abs, math.sqrt, math.huge
local vecNew = H.vecNew
local max, min, isfinite = Ipx.max, Ipx.min, Ipx.isfinite

-- std::fmin: the smaller one, the other if one is NaN
local function fmin(a, b)
    if H.isnan(a) then return b end
    if H.isnan(b) then return a end
    if b < a then return b end
    return a
end

local IPM = {}
IPM.__index = IPM
Ipx.IPM = IPM

-- IPM terminates when the complementarity gap of the current iterate
-- exceeds kDivergeTol times the smallest complementarity gap of all
-- iterates so far.
IPM.kDivergeTol = 1e6

-- struct IPM::Step
local Step = {}
Step.__index = Step
IPM.Step = Step

function Step.new(m, n)
    return setmetatable({
        x = vecNew(n + m, 0.0), xl = vecNew(n + m, 0.0), xu = vecNew(n + m, 0.0),
        y = vecNew(m, 0.0), zl = vecNew(n + m, 0.0), zu = vecNew(n + m, 0.0),
    }, Step)
end

-- Step& operator+=(const Step& rhs)
function Step:add(rhs)
    for _, name in ipairs({ "x", "xl", "xu", "y", "zl", "zu" }) do
        local a, b = self[name], rhs[name]
        for i = 0, a.n - 1 do a[i] = a[i] + b[i] end
    end
    return self
end

function IPM.new(control)
    return setmetatable({
        control_ = control,
        kkt_ = nil,
        iterate_ = nil,
        info_ = nil,
        step_primal_ = 0.0,
        step_dual_ = 0.0,
        -- Counts the # bad iterations since the last good iteration. An iteration
        -- is bad if the primal or dual step size is < 0.05.
        num_bad_iter_ = 0,
        -- Smallest complementarity gap of all iterates so far.
        best_complementarity_ = 0.0,
        maxiter_ = -1,
        -- indicators of centrality for centring steps
        centring_ratio = 0.0,
        bad_products = 0,
    }, IPM)
end

function IPM:maxiter(i)
    if i == nil then return self.maxiter_ end
    self.maxiter_ = i
end

-- Initializes @iterate with a starting point for Driver(). The KKT solver
-- must allow Factorize(NULL, info) (see kkt_solver.h).
-- On return info->status_ipm is
-- IPX_STATUS_not_run    if successful,
-- IPX_STATUS_time_limit if the KKT solver was interrupted by time limit,
-- IPX_STATUS_failed     if the KKT solver failed with info->errflag.
-- If the method did not terminate successfully, @iterate is unchanged.
function IPM:StartingPoint(kkt, iterate, info)
    self.kkt_ = kkt
    self.iterate_ = iterate
    self.info_ = info
    self:PrintHeader()
    self:ComputeStartingPoint()
    if info.errflag == 0 then self:PrintOutput() end
    -- Set status_ipm.
    if info.errflag == H.IPX_ERROR_user_interrupt then
        info.errflag = 0
        info.status_ipm = H.IPX_STATUS_user_interrupt
    elseif info.errflag == H.IPX_ERROR_time_interrupt then
        info.errflag = 0
        info.status_ipm = H.IPX_STATUS_time_limit
    elseif info.errflag ~= 0 then
        info.status_ipm = H.IPX_STATUS_failed
    else
        info.status_ipm = H.IPX_STATUS_not_run
    end
end

-- Updates @iterate by interior point iterations. On return ipm_status is
-- IPX_STATUS_optimal       if iterate->term_crit_reached() is true,
-- IPX_STATUS_iter_limit    if info->iter >= maxiter(),
-- IPX_STATUS_no_progress   if no progress over a number of iterations,
-- IPX_STATUS_time_limit    if interrupted by time limit,
-- IPX_STATUS_failed        if the KKT solver failed with info->errflag.
function IPM:Driver(kkt, iterate, info)
    local control_ = self.control_
    local model = iterate:model()
    local m = model:rows()
    local n = model:cols()
    local step = Step.new(m, n)
    self.kkt_ = kkt
    self.iterate_ = iterate
    self.info_ = info
    self.num_bad_iter_ = 0
    local iterate_ = iterate

    while true do
        if iterate:term_crit_reached() then
            info.status_ipm = H.IPX_STATUS_optimal
            break
        end
        if self.num_bad_iter_ >= 5 or
            (self.best_complementarity_ > 0.0 and
                iterate_:complementarity() > IPM.kDivergeTol * self.best_complementarity_) then
            -- No progress in reducing the complementarity gap.
            -- Check if model seems to be primal or dual infeasible.
            local dualized = iterate_:model():dualized()
            local pobjective = iterate_:pobjective_after_postproc()
            local dobjective = iterate_:dobjective_after_postproc()
            if iterate_:presidual() > iterate_:feasibility_tol() * (1.0 + model:norm_bounds()) and
                dobjective > max(10.0 * abs(pobjective), 1.0) then
                -- Dual objective tends to positive infinity. Looks like the
                -- model is dual unbounded, i.e. primal infeasible.
                info.status_ipm = dualized and H.IPX_STATUS_dual_infeas or H.IPX_STATUS_primal_infeas
            elseif iterate_:dresidual() > iterate_:feasibility_tol() * (1.0 + model:norm_c()) and
                pobjective < -max(10.0 * abs(dobjective), 1.0) then
                -- Primal objective tends to negative infinity. Looks like the
                -- model is primal unbounded, i.e. dual infeasible.
                info.status_ipm = dualized and H.IPX_STATUS_primal_infeas or H.IPX_STATUS_dual_infeas
            else
                info.status_ipm = H.IPX_STATUS_no_progress
            end
            break
        end
        if info.iter >= self.maxiter_ then
            info.status_ipm = H.IPX_STATUS_iter_limit
            break
        end
        info.errflag = control_:InterruptCheck(info.iter)
        if info.errflag ~= 0 then break end
        kkt:Factorize(iterate, info)
        if info.errflag ~= 0 then break end
        H.tick() -- (the port's yield point; also between the steps below)
        self:Predictor(step)
        if info.errflag ~= 0 then break end
        H.tick()
        self:AddCorrector(step)
        if info.errflag ~= 0 then break end
        H.tick()
        self:MakeStep(step)
        info.iter = info.iter + 1
        self:PrintOutput()
        H.tick()
    end

    -- Set status_ipm if errflag terminated IPM.
    if info.errflag ~= 0 then
        if info.errflag == H.IPX_ERROR_user_interrupt then
            info.errflag = 0
            info.status_ipm = H.IPX_STATUS_user_interrupt
        elseif info.errflag == H.IPX_ERROR_time_interrupt then
            info.errflag = 0
            info.status_ipm = H.IPX_STATUS_time_limit
        else
            info.status_ipm = H.IPX_STATUS_failed
        end
    end

    if control_:runCentring() ~= 0 and control_:runCentring() ~= false and
        info.status_ipm == H.IPX_STATUS_optimal and (info.centring_tried == 0 or info.centring_tried == false) then
        -- Centrality of a point is evaluated by the quantities
        --  min (xj * zj) / mu
        --  max (xj * zj) / mu
        -- Ideally, they are in the interval [0.1,10.0].
        -- As soon as the ratio
        --  max (xj * zj) / min (xj * zj)
        -- is below centringRatioTolerance, the point is considered centred.
        -- If the new point after centring has a ratio that is lower than the
        -- previous ratio times centringRatioReduction, then the step is
        -- accepted. Otherwise, the step is rejected and no more centring steps are
        -- performed.
        --
        -- If IPM is optimal and centring has not yet run, run centring
        -- (to avoid running it twice during initial IPM and main IPM).
        control_:hLog() -- (Performing centring steps...)

        -- freeze mu to its current value
        local mu_frozen = iterate_:mu()

        -- assess and print centrality of current point
        self:AssessCentrality(iterate_:xl(), iterate_:xu(), iterate_:zl(), iterate_:zu(), iterate_:mu())
        local prev_ratio = self.centring_ratio
        local prev_bad_products = self.bad_products

        info.centring_success = 0
        -- if ratio is below tolerance, point is centred
        if prev_ratio < control_:centringRatioTolerance() then
            control_:hLog() -- (Point is now centred)
            info.centring_success = 1
        else
            -- perform centring steps
            local centring_complete = false
            for ii = 0, control_:maxCentringSteps() - 1 do
                H.tick() -- (the port's yield point; also between the steps below)
                -- compute centring step
                self:Centring(step, mu_frozen)
                H.tick()

                -- assess whether to take the step
                local accept = self:EvaluateCentringStep(step, prev_ratio, prev_bad_products)
                H.tick()
                if not accept then
                    control_:hLog() -- (Point cannot be centred further)
                    centring_complete = true
                    break
                end

                -- take the step and print output
                self:MakeStep(step, true)
                info.iter = info.iter + 1
                self:PrintOutput()
                self:AssessCentrality(iterate_:xl(), iterate_:xu(), iterate_:zl(), iterate_:zu(), iterate_:mu())
                prev_ratio = self.centring_ratio
                prev_bad_products = self.bad_products

                -- if ratio is below tolerance, point is centred
                if prev_ratio < control_:centringRatioTolerance() then
                    control_:hLog() -- (Point is now centred)
                    info.centring_success = 1
                    centring_complete = true
                    break
                end
            end
            if not centring_complete then
                control_:hLog() -- (Point could not be centred within maxCentringSteps iterations)
            end
        end
        info.centring_tried = 1
    end
end

function IPM:ComputeStartingPoint()
    local iterate_, kkt_, info_ = self.iterate_, self.kkt_, self.info_
    local model = iterate_:model()
    local m = model:rows()
    local n = model:cols()
    local AI = model:AI()
    local b = model:b()
    local c = model:c()
    local lb = model:lb()
    local ub = model:ub()
    local x, xl, xu = vecNew(n + m, 0.0), vecNew(n + m, 0.0), vecNew(n + m, 0.0)
    local y, zl, zu = vecNew(m, 0.0), vecNew(n + m, 0.0), vecNew(n + m, 0.0)
    local rb = vecNew(m, 0.0) -- workspace

    -- Factorize the KKT matrix with the identity matrix in the (1,1) block.
    kkt_:Factorize(nil, info_)
    if info_.errflag ~= 0 then return end

    -- Set x within its bounds and compute the minimum norm solution dx to
    -- AI*dx = (b-AI*x). Then update x := x + dx to obtain a feasible point.
    for i = 0, m - 1 do rb[i] = b[i] end
    for j = 0, n + m - 1 do
        local xj = 0.0
        if xj < lb[j] then xj = lb[j] end
        if xj > ub[j] then xj = ub[j] end
        x[j] = xj
        if xj ~= 0.0 then Ipx.ScatterColumn(AI, j, -xj, rb) end
    end
    local tol = 0.1 * Ipx.Infnorm(rb)
    for j = 0, n + m - 1 do zl[j] = 0.0 end
    kkt_:Solve(zl, rb, tol, xl, y, info_)
    if info_.errflag ~= 0 then return end
    for j = 0, n + m - 1 do x[j] = x[j] + xl[j] end

    -- Compute xl, xu and shift to become positive.
    local xinfeas = 0.0
    for j = 0, n + m - 1 do
        xl[j] = x[j] - lb[j]
        xinfeas = max(xinfeas, -xl[j])
        xu[j] = ub[j] - x[j]
        xinfeas = max(xinfeas, -xu[j])
    end
    local xshift1 = 1.0 + 1.5 * xinfeas
    for j = 0, n + m - 1 do
        xl[j] = xl[j] + xshift1
        xu[j] = xu[j] + xshift1
    end

    local cnorm = Ipx.Twonorm(c)
    if cnorm == 0.0 then
        -- Special treatment for zero objective.
        for j = 0, n + m - 1 do
            zl[j] = isfinite(lb[j]) and 1.0 or 0.0
            zu[j] = isfinite(ub[j]) and 1.0 or 0.0
        end
    else
        -- Compute y as the least-squares solution to AI'*y=c.
        -- Recompute zl = c-AI'*y because the KKT system is solved
        -- approximately with a residual in the first block equation.
        for i = 0, m - 1 do rb[i] = 0.0 end
        local tol = 0.1 * Ipx.Infnorm(c)
        kkt_:Solve(c, rb, tol, zl, y, info_)
        if info_.errflag ~= 0 then return end
        for j = 0, n + m - 1 do zl[j] = c[j] end
        Ipx.MultiplyAdd(AI, y, -1.0, zl, "T")

        -- When c lies in range(AI'), then the dual slack variables are (close
        -- to) zero, and the initial point would be almost complementary but
        -- usually not primal feasible. To prevent this from happening, add
        -- a fraction of the objective to zl and adjust y. In exact computation
        -- this does not affect dual feasibility.
        local znorm = Ipx.Twonorm(zl)
        local rho = 0.05
        if znorm < rho * cnorm then
            for j = 0, n + m - 1 do zl[j] = zl[j] + rho * c[j] end
            for i = 0, m - 1 do y[i] = y[i] * (1.0 - rho) end
        end

        -- Split dual slack solution into zl, zu and shift to become positive.
        local zinfeas = 0.0
        for j = 0, n + m - 1 do
            local zval = zl[j]
            zl[j] = 0.0
            zu[j] = 0.0
            if isfinite(lb[j]) and isfinite(ub[j]) then
                zl[j] = 0.5 * zval
                zu[j] = -0.5 * zval
            elseif isfinite(lb[j]) then
                zl[j] = zval
            elseif isfinite(ub[j]) then
                zu[j] = -zval
            end
            zinfeas = max(zinfeas, -zl[j])
            zinfeas = max(zinfeas, -zu[j])
        end
        local zshift1 = 1.0 + 1.5 * zinfeas
        for j = 0, n + m - 1 do
            if isfinite(lb[j]) then zl[j] = zl[j] + zshift1 end
            if isfinite(ub[j]) then zu[j] = zu[j] + zshift1 end
        end
    end

    -- Level pairwise complementarity products.
    local xsum = 1.0
    local zsum = 1.0
    local mu = 1.0
    for j = 0, n + m - 1 do
        if isfinite(lb[j]) then
            xsum = xsum + xl[j]
            zsum = zsum + zl[j]
            mu = mu + xl[j] * zl[j]
        end
        if isfinite(ub[j]) then
            xsum = xsum + xu[j]
            zsum = zsum + zu[j]
            mu = mu + xu[j] * zu[j]
        end
    end
    local xshift2 = 0.5 * mu / zsum
    local zshift2 = 0.5 * mu / xsum
    for j = 0, n + m - 1 do
        xl[j] = xl[j] + xshift2
        xu[j] = xu[j] + xshift2
    end
    for j = 0, n + m - 1 do
        if isfinite(lb[j]) then zl[j] = zl[j] + zshift2 end
        if isfinite(ub[j]) then zu[j] = zu[j] + zshift2 end
    end
    iterate_:Initialize(x, xl, xu, y, zl, zu)
    self.best_complementarity_ = iterate_:complementarity()
end

-- Computes maximum alpha such that x + alpha*dx >= 0.
-- Returns alpha and the blocking index.
local damp = 1.0 - 2.220446049250313e-16 -- 1.0 - std::numeric_limits<double>::epsilon()
local function StepToBoundary(x, dx, alpha)
    alpha = alpha or 1.0
    local n = x.n
    local iblock = -1
    for i = 0, n - 1 do
        if x[i] + alpha * dx[i] < 0.0 then
            alpha = -(x[i] * damp) / dx[i]
            iblock = i
        end
    end
    return alpha, iblock
end
IPM.StepToBoundary = StepToBoundary

function IPM:Predictor(step)
    local iterate_ = self.iterate_
    local model = iterate_:model()
    local m = model:rows()
    local n = model:cols()
    local xl = iterate_:xl()
    local xu = iterate_:xu()
    local zl = iterate_:zl()
    local zu = iterate_:zu()

    -- sl = -xl.*zl
    local sl = vecNew(n + m, 0.0)
    for j = 0, n + m - 1 do
        if iterate_:has_barrier_lb(j) then
            sl[j] = -xl[j] * zl[j]
        else
            sl[j] = 0.0
        end
    end

    -- su = -xu.*zu
    local su = vecNew(n + m, 0.0)
    for j = 0, n + m - 1 do
        if iterate_:has_barrier_ub(j) then
            su[j] = -xu[j] * zu[j]
        else
            su[j] = 0.0
        end
    end

    H.tick() -- (the port's yield point)
    self:SolveNewtonSystem(iterate_:rb(), iterate_:rc(), iterate_:rl(), iterate_:ru(), sl, su, step)
end

function IPM:AddCorrector(step)
    local iterate_ = self.iterate_
    local model = iterate_:model()
    local m = model:rows()
    local n = model:cols()
    local xl = iterate_:xl()
    local xu = iterate_:xu()
    local zl = iterate_:zl()
    local zu = iterate_:zu()
    local dxl = step.xl
    local dxu = step.xu
    local dzl = step.zl
    local dzu = step.zu
    local mu = iterate_:mu()

    -- Choose centering parameter.
    local step_xl = StepToBoundary(xl, dxl)
    local step_xu = StepToBoundary(xu, dxu)
    local step_zl = StepToBoundary(zl, dzl)
    local step_zu = StepToBoundary(zu, dzu)
    local maxp = min(step_xl, step_xu)
    local maxd = min(step_zl, step_zu)
    local muaff = 0.0
    local num_finite = 0
    for j = 0, n + m - 1 do
        if iterate_:has_barrier_lb(j) then
            muaff = muaff + (xl[j] + maxp * dxl[j]) * (zl[j] + maxd * dzl[j])
            num_finite = num_finite + 1
        end
        if iterate_:has_barrier_ub(j) then
            muaff = muaff + (xu[j] + maxp * dxu[j]) * (zu[j] + maxd * dzu[j])
            num_finite = num_finite + 1
        end
    end
    muaff = muaff / num_finite
    local ratio = muaff / mu
    local sigma = ratio * ratio * ratio
    H.tick() -- (the port's yield point; also before the solve below)

    -- sl = -xl.*zl + sigma*mu - dxl.*dzl
    local sl = vecNew(n + m, 0.0)
    for j = 0, n + m - 1 do
        if iterate_:has_barrier_lb(j) then
            sl[j] = -xl[j] * zl[j] + sigma * mu - dxl[j] * dzl[j]
        else
            sl[j] = 0.0
        end
    end

    -- su = -xu.*zu + sigma*mu - dxu.*dzu
    local su = vecNew(n + m, 0.0)
    for j = 0, n + m - 1 do
        if iterate_:has_barrier_ub(j) then
            su[j] = -xu[j] * zu[j] + sigma * mu - dxu[j] * dzu[j]
        else
            su[j] = 0.0
        end
    end

    H.tick() -- (the port's yield point)
    self:SolveNewtonSystem(iterate_:rb(), iterate_:rc(), iterate_:rl(), iterate_:ru(), sl, su, step)
end

function IPM:Centring(step, mu)
    local iterate_ = self.iterate_
    local model = iterate_:model()
    local m = model:rows()
    local n = model:cols()
    local xl = iterate_:xl()
    local xu = iterate_:xu()
    local zl = iterate_:zl()
    local zu = iterate_:zu()

    local sl = vecNew(n + m, 0.0)
    local su = vecNew(n + m, 0.0)

    -- Set sigma to 1 for pure centring
    local sigma = 1.0

    -- sl = -xl.*zl + sigma*mu
    for j = 0, n + m - 1 do
        if iterate_:has_barrier_lb(j) then
            sl[j] = -xl[j] * zl[j] + sigma * mu
        else
            sl[j] = 0.0
        end
    end

    -- su = -xu.*zu + sigma*mu
    for j = 0, n + m - 1 do
        if iterate_:has_barrier_ub(j) then
            su[j] = -xu[j] * zu[j] + sigma * mu
        else
            su[j] = 0.0
        end
    end

    H.tick() -- (the port's yield point)
    self:SolveNewtonSystem(iterate_:rb(), iterate_:rc(), iterate_:rl(), iterate_:ru(), sl, su, step)
end

-- The function computes the ratio
--  min(x_j * z_j) / max(x_j * z_j)
-- and the number of products x_j * z_j that are not in the interval
--  [0.1 * mu, 10 * mu]
-- (and prints information to screen if print is on: not in the port).
function IPM:AssessCentrality(xl, xu, zl, zu, mu, print)
    local iterate_ = self.iterate_
    local m = iterate_:model():rows()
    local n = iterate_:model():cols()

    local minxz = huge
    local maxxz = 0.0

    local gamma = 0.1
    self.bad_products = 0

    for j = 0, n + m - 1 do
        if iterate_:has_barrier_lb(j) then
            local product = xl[j] * zl[j]
            if product < gamma * mu or product > mu / gamma then self.bad_products = self.bad_products + 1 end
            minxz = min(minxz, product)
            maxxz = max(maxxz, product)
        end
    end

    for j = 0, n + m - 1 do
        if iterate_:has_barrier_ub(j) then
            local product = xu[j] * zu[j]
            if product < gamma * mu or product > mu / gamma then self.bad_products = self.bad_products + 1 end
            minxz = min(minxz, product)
            maxxz = max(maxxz, product)
        end
    end

    maxxz = max(maxxz, mu)
    minxz = min(minxz, mu)

    self.centring_ratio = maxxz / minxz

    if print ~= false then self.control_:hLog() end
end

-- The function returns true is the step is to be accepted.
-- The step is accepted if the ratio of the new point is not worse
-- than the previous one times centringRatioReduction or if the
-- number of outliers products is reduced.
function IPM:EvaluateCentringStep(step, prev_ratio, prev_bad)
    self:StepSizes(step, true)

    local iterate_ = self.iterate_
    local n = iterate_:model():cols()
    local m = iterate_:model():rows()

    local xl_temp = H.vecCopy(iterate_:xl())
    local xu_temp = H.vecCopy(iterate_:xu())
    local zl_temp = H.vecCopy(iterate_:zl())
    local zu_temp = H.vecCopy(iterate_:zu())

    -- perform temporary step
    for j = 0, n + m - 1 do
        if iterate_:has_barrier_lb(j) then xl_temp[j] = xl_temp[j] + self.step_primal_ * step.xl[j] end
        if iterate_:has_barrier_ub(j) then xu_temp[j] = xu_temp[j] + self.step_primal_ * step.xu[j] end
        if iterate_:has_barrier_lb(j) then zl_temp[j] = zl_temp[j] + self.step_dual_ * step.zl[j] end
        if iterate_:has_barrier_ub(j) then zu_temp[j] = zu_temp[j] + self.step_dual_ * step.zu[j] end
    end

    -- compute temporary mu
    local mu_temp = 0.0
    local num_finite = 0
    for j = 0, n + m - 1 do
        if iterate_:has_barrier_lb(j) then
            mu_temp = mu_temp + xl_temp[j] * zl_temp[j]
            num_finite = num_finite + 1
        end
        if iterate_:has_barrier_ub(j) then
            mu_temp = mu_temp + xu_temp[j] * zu_temp[j]
            num_finite = num_finite + 1
        end
    end
    mu_temp = mu_temp / num_finite

    -- assess quality of temporary point
    self:AssessCentrality(xl_temp, xu_temp, zl_temp, zu_temp, mu_temp, false)

    -- accept the step if the new ratio is not more than centringRatioReduction
    -- times the previous one, or if the new point has fewer outliers
    return self.centring_ratio < self.control_:centringRatioReduction() * prev_ratio or self.bad_products < prev_bad
end

function IPM:StepSizes(step, isCentring)
    local iterate_ = self.iterate_
    local model = iterate_:model()
    local m = model:rows()
    local n = model:cols()
    local xl = iterate_:xl()
    local xu = iterate_:xu()
    local zl = iterate_:zl()
    local zu = iterate_:zu()
    local dxl = step.xl
    local dxu = step.xu
    local dzl = step.zl
    local dzu = step.zu
    local gammaf = 0.9
    local gammaa = 1.0 / (1.0 - gammaf)

    local step_xl, block_xl = StepToBoundary(xl, dxl)
    local step_xu, block_xu = StepToBoundary(xu, dxu)
    local step_zl, block_zl = StepToBoundary(zl, dzl)
    local step_zu, block_zu = StepToBoundary(zu, dzu)
    local maxp = fmin(step_xl, step_xu)
    local maxd = fmin(step_zl, step_zu)
    local mufull = 0.0
    local num_finite = 0
    for j = 0, n + m - 1 do
        if iterate_:has_barrier_lb(j) then
            mufull = mufull + (xl[j] + maxp * dxl[j]) * (zl[j] + maxd * dzl[j])
            num_finite = num_finite + 1
        end
        if iterate_:has_barrier_ub(j) then
            mufull = mufull + (xu[j] + maxp * dxu[j]) * (zu[j] + maxd * dzu[j])
            num_finite = num_finite + 1
        end
    end
    mufull = mufull / num_finite
    mufull = mufull / gammaa

    local alphap = 1.0
    local alphad = 1.0
    local blockp = -1
    local blockd = -1
    if maxp < 1.0 then
        if step_xl <= step_xu then
            blockp = block_xl
            local buffer = mufull / (zl[blockp] + maxd * dzl[blockp])
            alphap = (xl[blockp] - buffer) / (-dxl[blockp])
        else
            blockp = block_xu
            local buffer = mufull / (zu[blockp] + maxd * dzu[blockp])
            alphap = (xu[blockp] - buffer) / (-dxu[blockp])
        end
        alphap = max(alphap, gammaf * maxp)
        alphap = min(alphap, 1.0)
    end
    if maxd < 1.0 then
        if step_zl <= step_zu then
            blockd = block_zl
            local buffer = mufull / (xl[blockd] + maxp * dxl[blockd])
            alphad = (zl[blockd] - buffer) / (-dzl[blockd])
        else
            blockd = block_zu
            local buffer = mufull / (xu[blockd] + maxp * dxu[blockd])
            alphad = (zu[blockd] - buffer) / (-dzu[blockd])
        end
        alphad = max(alphad, gammaf * maxd)
        alphad = min(alphad, 1.0)
    end
    self.step_primal_ = min(alphap, 1.0 - 1e-6)
    self.step_dual_ = min(alphad, 1.0 - 1e-6)

    if isCentring then
        -- When computing stepsizes for a centring step, reduce them
        -- by centringAlphaScaling. This ensures that the point is
        -- well centred and does not get too close to the boundary.
        self.step_primal_ = alphap * self.control_:centringAlphaScaling()
        self.step_dual_ = alphad * self.control_:centringAlphaScaling()
    end
end

function IPM:MakeStep(step, isCentring)
    self:StepSizes(step, isCentring)
    H.tick() -- (the port's yield point)
    local iterate_ = self.iterate_

    local presidual = iterate_:presidual()
    local dresidual = iterate_:dresidual()
    local complementarity = iterate_:complementarity()

    iterate_:Update(self.step_primal_, step.x, step.xl, step.xu, self.step_dual_, step.y, step.zl, step.zu)
    if not isCentring then
        -- A step of length alpha should reduce the residuals by the factor
        -- (1-alpha). If a residual that is not yet small hardly decreases
        -- although the step is long, the Newton systems are inconsistent,
        -- as for a primal or dual infeasible LP. The complementarity gap may
        -- still decrease, so the iteration must be counted as bad for
        -- Driver() to detect infeasibility. Similarly, if the
        -- complementarity gap doesn't decrease although the step is long,
        -- the iterate has stagnated (for example when rounding errors in
        -- the objective prevent the optimality test from being satisfied).
        local large_step_thresh = 0.9
        local reduction_thresh = 0.9

        local model = iterate_:model()
        local tol = iterate_:feasibility_tol()
        local presidual_stalled = self.step_primal_ >= large_step_thresh and
            iterate_:presidual() > reduction_thresh * presidual and
            iterate_:presidual() > tol * (1.0 + model:norm_bounds())
        local dresidual_stalled = self.step_dual_ >= large_step_thresh and
            iterate_:dresidual() > reduction_thresh * dresidual and
            iterate_:dresidual() > tol * (1.0 + model:norm_c())
        local complementarity_stalled = min(self.step_primal_, self.step_dual_) >= large_step_thresh and
            iterate_:complementarity() > reduction_thresh * complementarity

        if min(self.step_primal_, self.step_dual_) < 0.05 or presidual_stalled or dresidual_stalled or
            complementarity_stalled then
            self.num_bad_iter_ = self.num_bad_iter_ + 1
        else
            self.num_bad_iter_ = 0
        end
        self.best_complementarity_ = min(self.best_complementarity_, iterate_:complementarity())
    end
end

-- Reduces the following linear system to KKT form:
--  [ AI                 ] [dx ]    [rb]
--  [ I  -I              ] [dxl] =  [rl]
--  [ I      I           ] [dxu]    [ru]
--  [          AI'  I -I ] [dy ]    [rc]
--  [    Zl        Xl    ] [dzl]    [sl]
--  [       Zu        Xu ] [dzu]    [su]
-- Each of @rb, @rc, @rl and @ru can be NULL, in which case its entries are
-- assumed to be 0.0.
function IPM:SolveNewtonSystem(rb, rc, rl, ru, sl, su, step)
    local iterate_, info_ = self.iterate_, self.info_
    local model = iterate_:model()
    local m = model:rows()
    local n = model:cols()
    local AI = model:AI()
    local xl = iterate_:xl()
    local xu = iterate_:xu()
    local zl = iterate_:zl()
    local zu = iterate_:zu()
    local dx = step.x
    local dxl = step.xl
    local dxu = step.xu
    local dy = step.y
    local dzl = step.zl
    local dzu = step.zu
    local State = Ipx.Iterate.State

    -- Build RHS for KKT system.
    local rhs1, rhs2 = vecNew(n + m, 0.0), vecNew(m, 0.0)
    if rc then
        for j = 0, n + m - 1 do rhs1[j] = -rc[j] end
    end
    for j = 0, n + m - 1 do
        local rlj = rl and rl[j] or 0.0
        local ruj = ru and ru[j] or 0.0
        if iterate_:has_barrier_lb(j) then rhs1[j] = rhs1[j] + (sl[j] + zl[j] * rlj) / xl[j] end
        if iterate_:has_barrier_ub(j) then rhs1[j] = rhs1[j] - (su[j] - zu[j] * ruj) / xu[j] end
        if iterate_:StateOf(j) == State.fixed then rhs1[j] = 0.0 end
    end
    if rb then
        for i = 0, m - 1 do rhs2[i] = rb[i] end
    end

    -- Solve KKT system.
    local tol = self.control_:kkt_tol() * sqrt(iterate_:mu())
    self.kkt_:Solve(rhs1, rhs2, tol, dx, dy, info_)
    if info_.errflag ~= 0 then return end

    -- Recover solution to Newton system.
    for i = 0, dy.n - 1 do dy[i] = dy[i] * -1.0 end
    for j = 0, n + m - 1 do
        local state = iterate_:StateOf(j)
        if state == State.fixed then
            dxl[j] = 0.0
            dzl[j] = 0.0
        elseif state == State.free then
            dxl[j] = 0.0
            dzl[j] = 0.0
        else
            local rlj = rl and rl[j] or 0.0
            dxl[j] = dx[j] - rlj
            dzl[j] = (sl[j] - zl[j] * dxl[j]) / xl[j]
        end
    end
    for j = 0, n + m - 1 do
        local state = iterate_:StateOf(j)
        if state == State.fixed then
            dxu[j] = 0.0
            dzu[j] = 0.0
        elseif state == State.free then
            dxu[j] = 0.0
            dzu[j] = 0.0
        else
            local ruj = ru and ru[j] or 0.0
            dxu[j] = ruj - dx[j]
            dzu[j] = (su[j] - zu[j] * dxu[j]) / xu[j]
        end
    end

    -- Shift residual to the last two block equations.
    for j = 0, n + m - 1 do
        if iterate_:StateOf(j) == State.barrier then
            local atdy = Ipx.DotColumn(AI, j, dy)
            local rcj = rc and rc[j] or 0.0
            if isfinite(xl[j]) and isfinite(xu[j]) then
                if zl[j] * xu[j] >= zu[j] * xl[j] then
                    dzl[j] = rcj + dzu[j] - atdy
                else
                    dzu[j] = -rcj + dzl[j] + atdy
                end
            elseif isfinite(xl[j]) then
                dzl[j] = rcj + dzu[j] - atdy
            else
                dzu[j] = -rcj + dzl[j] + atdy
            end
        end
    end
end

-- (the iteration log: output is dropped)
function IPM:PrintHeader() end
function IPM:PrintOutput() end
