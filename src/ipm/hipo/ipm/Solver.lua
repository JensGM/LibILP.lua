-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/Solver.cpp, Solver.h and Refine.cpp, HiGHS 1.16.0. MIT licence.
--
-- The interior point method of HiPO: Hipo.Solver.new(), then, as HiGHS's
-- wrapper (ipm/HipoWrapper) does:
--   solver:setIpxTimerOffset(offset)
--   solver:setOptions(highs_options); solver:setTimer(timer); solver:setCallback(callback)
--   local load_status = solver:load(lp, Q)
--   local num_row, num_col = solver:getOriginalDims()
--   solver:solve()
--   local info = solver:getInfo()                   (the table; copy it to keep it)
--   solver:solved(), solver:stopped(), solver:failed()
--   solver:getInteriorSolution(x, xl, xu, slack, y, zl, zu)     fills the vectors
--   local errflag = solver:getBasicSolution(x, slack, y, z, cbasis, vbasis)
-- isFailure, shouldTerminate and isSuccess are booleans.
--
-- ipx_lps_ is an ipx::LpSolver (H.Ipx.LpSolver), made with the Solver.
-- One thread: highs::parallel::num_threads() is 1, so every parallel
-- technique is off unless hipo_parallel_force asks for it (and then the work
-- still runs in order). Times are not measured and the log output (printInfo,
-- printHeader, printOutput, printSummary and the logger calls) is dropped
-- (no output in the port).
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local kHighsInf = H.kHighsInf
local vec, vecNew, vecAssign, vecCopy = H.vec, H.vecNew, H.vecAssign, H.vecCopy
local math_abs, math_floor = math.abs, math.floor
local ParallelTechnique = H.hipo.ParallelTechnique
local ParallelType = Hipo.ParallelType
local NewtonDir = Hipo.NewtonDir
local vecSet = Hipo.vecSet

-- std::max and std::min, which differ from math.max and math.min when one argument is nan
local math_max, math_min = H.stdmax, H.stdmin -- (NaN-safe in the game: util/HighsVec)

local kEpsilon = 2.220446049250313e-16 -- std::numeric_limits<double>::epsilon()

local function need(name)
    local found = H[name]
    if not found then H.notPorted(name) end
    return found
end

local Solver = {}
Solver.__index = Solver
Hipo.Solver = Solver

function Solver.new()
    local LpSolver = H.Ipx and H.Ipx.LpSolver
    if not (LpSolver and LpSolver.setTimerOffset) then H.notPorted("ipx::LpSolver") end
    return setmetatable({
        model_ = Hipo.Model.new(),
        LS_ = nil,
        kkt_ = nil,
        it_ = nil,
        m_ = 0,
        n_ = 0,
        iter_ = 0,
        alpha_primal_ = 0,
        alpha_dual_ = 0,
        sigma_ = 0,
        regul_ = Hipo.Regularisation.new(),
        info_ = Hipo.Info.new(),
        control_ = Hipo.Control.new(),
        options_ = Hipo.Options.new(),
        options_orig_ = Hipo.Options.new(),
        Hoptions_ = H.HighsOptions.new(),
        ipx_lps_ = LpSolver.new(),
        logger_ = Hipo.Logger.new(),
        start_time_ = 0,

        -- Status of ipm iterations up to pd feas solution found (potentially using
        -- ipx to refine, in which case the ipx status_ipm is converted to hipo
        -- status).
        status_phase1 = Hipo.kStatusNotSet,

        -- Status of ipm iterations after pd feas solution found, or status of
        -- crossover if it is run, in which case ipx status_crossover is converted to
        -- hipo status.
        status_phase2 = Hipo.kStatusNotSet,
    }, Solver)
end

function Solver:setIpxTimerOffset(offset) self.ipx_lps_:setTimerOffset(offset) end

function Solver:load(lp, Q)
    if self.model_:init(lp, Q) ~= 0 then return Hipo.kErrorModel end
    return Hipo.kOk
end

-- highs::parallel::num_threads(): the port runs on one thread
local function num_threads() return 1 end

function Solver:chooseAllowedParallelism(Hoptions)
    local options_ = self.options_
    for i = 0, ParallelTechnique.kCount - 1 do options_.parallel[i] = ParallelType.kChoose end

    -- set default based on option `parallel`
    options_:setParallel(ParallelTechnique.kAnalyse, ParallelType.kOn)
    options_:setParallel(ParallelTechnique.kOrderNE, ParallelType.kOn)
    options_:setParallel(ParallelTechnique.kOrderAS, ParallelType.kOn)
    if Hoptions.parallel == H.kHighsOffString then
        options_:setParallel(ParallelTechnique.kTree, ParallelType.kOff)
        options_:setParallel(ParallelTechnique.kNode, ParallelType.kOff)
        options_:setParallel(ParallelTechnique.kForwardSolve, ParallelType.kOff)
        options_:setParallel(ParallelTechnique.kDiagonalSolve, ParallelType.kOff)
        options_:setParallel(ParallelTechnique.kBackwardSolve, ParallelType.kOff)
    end

    -- override with option `hipo_parallel_type`
    if Hoptions.parallel == H.kHighsOnString then
        if Hoptions.hipo_parallel_type == H.kHipoTreeString then
            options_:setParallel(ParallelTechnique.kTree, ParallelType.kOn)
            options_:setParallel(ParallelTechnique.kNode, ParallelType.kOff)
        elseif Hoptions.hipo_parallel_type == H.kHipoNodeString then
            options_:setParallel(ParallelTechnique.kTree, ParallelType.kOff)
            options_:setParallel(ParallelTechnique.kNode, ParallelType.kOn)
        elseif Hoptions.hipo_parallel_type == H.kHipoBothString then
            options_:setParallel(ParallelTechnique.kTree, ParallelType.kOn)
            options_:setParallel(ParallelTechnique.kNode, ParallelType.kOn)
        end
    end

    -- override if threads is 1
    if num_threads() == 1 then
        for i = 0, ParallelTechnique.kCount - 1 do options_.parallel[i] = ParallelType.kOff end
    end

    -- override with option `hipo_parallel_force` or `hipo_parallel_forbid`
    for i = 0, ParallelTechnique.kCount - 1 do
        local force = Hipo.testParallelBit(Hoptions.hipo_parallel_force, i)
        local forbid = Hipo.testParallelBit(Hoptions.hipo_parallel_forbid, i)
        if not (force and forbid) then
            if force then options_.parallel[i] = ParallelType.kOn end
            if forbid then options_.parallel[i] = ParallelType.kOff end
        end
    end
end

function Solver:setOptions(highs_options)
    local options_ = self.options_
    options_.display = highs_options.output_flag
    options_.log_options = highs_options.log_options

    -- Debug option is already considered through log_options.log_dev_level in
    -- hipo::Logger::debug

    options_.timeless_log = highs_options.timeless_log
    options_.feasibility_tol = math_min(highs_options.primal_feasibility_tolerance,
        highs_options.dual_feasibility_tolerance)
    options_.optimality_tol = highs_options.ipm_optimality_tolerance
    options_.crossover_tol = highs_options.start_crossover_tolerance

    if highs_options.kkt_tolerance ~= H.kDefaultKktTolerance then
        options_.feasibility_tol = highs_options.kkt_tolerance
        options_.optimality_tol = 1e-1 * highs_options.kkt_tolerance
        options_.crossover_tol = 1e-1 * highs_options.kkt_tolerance
    end

    -- hipo uses same timer as highs, so it is fine to pass the same time limit
    options_.time_limit = highs_options.time_limit

    options_.max_iter = highs_options.ipm_iteration_limit
    options_.crossover = highs_options.run_crossover
    options_.nla = highs_options.hipo_system
    options_.ordering = highs_options.hipo_ordering
    options_.factor = highs_options.hipo_factor
    options_.block_size = highs_options.hipo_block_size
    options_.random_seed = highs_options.random_seed + 42
    self:chooseAllowedParallelism(highs_options)

    self.options_orig_:assign(options_)
    self.Hoptions_ = highs_options:copy()
    self:resetOptions()
end

function Solver:resetOptions()
    self.options_:assign(self.options_orig_)
    if self.options_.display then self.logger_:setOptions(self.options_.log_options) end
    self.control_:setOptions(self.options_)
end
function Solver:setCallback(callback) self.control_:setCallback(callback) end
function Solver:setTimer(timer) self.control_:setTimer(timer) end

function Solver:reset()
    self.m_ = self.model_:m()
    self.n_ = self.model_:n()

    local info_ = self.info_
    info_:assign(Hipo.Info.new())

    info_.ipx_used = false
    info_.m_solver = self.m_
    info_.n_solver = self.n_
    info_.m_original = self.model_:m_orig()
    info_.n_original = self.model_:n_orig()

    self:resetOptions()

    self.iter_ = 0
    self.alpha_primal_ = 0.0
    self.alpha_dual_ = 0.0
    self.sigma_ = 0.0
    self.regul_:assign(Hipo.Regularisation.new())

    self.LS_ = nil
    self.it_ = nil
end

function Solver:solve()
    self:doSolve()
    self.info_.ipm_iter = self.iter_
    self:finaliseStatus()
    self:printSummary()
end

function Solver:doSolve()
    if not self.model_:ready() then
        self.info_.error = Hipo.kErrorModel
        return
    end

    self:reset()

    -- iterate object needs to be initialised before potentially interrupting
    self.it_ = Hipo.Iterate.new(self.model_, self.info_, self.regul_)

    if self:checkInterrupt() then return end

    self:printInfo()

    self:runIpm()
    if self:errorOrInterrupt() then return end

    self:runIpx()
    if self:errorOrInterrupt() then return end

    self.it_:finalResiduals()
end

function Solver:runIpm()
    if self:initialise() then return end

    while self.iter_ < self.options_.max_iter do
        if self:prepareIter() then break end
        if self:predictor() then break end
        if self:correctors() then break end
        self:makeStep()
        self:printOutput()
    end
end

function Solver:initialise()
    self.start_time_ = self.control_:elapsed()

    self.kkt_ = Hipo.KktMatrix.new(self.model_, self.regul_, self.info_, self.logger_, self.options_)

    if self:initialiseLinearSolver() then return true end

    self.it_.data:append()
    self.it_.data:back().factorisation_used = self.LS_:type()

    if self:checkInterrupt() then return true end

    self:chooseNumberOfCorrectors()

    if self:startingPoint() then return true end

    self.it_:residual1234()
    self.it_:computeMu()
    self.it_:indicators()

    self:printOutput()

    if self:checkInterrupt() then return true end

    return false
end

function Solver:prepareIter()
    local it_ = self.it_
    it_:saveBest(self.options_.feasibility_tol, self.options_.optimality_tol, self.iter_)
    if self:checkIterate() then return true end
    if self:checkBadIter() then return true end
    if self:checkTermination() then return true end
    if self:checkInterrupt() then return true end

    self.iter_ = self.iter_ + 1

    self.model_:adjustFreeVars(it_.x, it_.xl, it_.xu, self.logger_)

    it_:clearDir()

    self.LS_:clear()

    it_.data:append()
    it_.data:back().factorisation_used = self.LS_:type()

    it_:computeScaling()

    return false
end

function Solver:predictor()
    if self:checkInterrupt() then return true end

    self:sigmaAffine()
    self.it_:residual56(self.sigma_)

    if self:solveNewtonSystem(self.it_.delta) then return true end

    return false
end

function Solver:correctors()
    if self:checkInterrupt() then return true end

    self:sigmaCorrectors()
    if self:centralityCorrectors() then return true end

    return false
end

function Solver:prepareIpx()
    local options_ = self.options_
    local ipx_param = H.Ipx.Parameters.new()
    ipx_param.display = options_.display
    ipx_param.highs_logging = true
    ipx_param.log_options = options_.log_options
    ipx_param.dualize = 0

    if options_.crossover == H.kHighsOnString then
        ipx_param.run_crossover = 1
    elseif options_.crossover == H.kHighsOffString then
        ipx_param.run_crossover = 0
    else
        ipx_param.run_crossover = -1
    end

    ipx_param.ipm_feasibility_tol = options_.feasibility_tol
    ipx_param.ipm_optimality_tol = options_.optimality_tol
    ipx_param.start_crossover_tol = options_.crossover_tol
    ipx_param.time_limit = options_.time_limit
    ipx_param.timeless_log = options_.timeless_log
    ipx_param.ipm_maxiter = options_.max_iter - self.iter_
    self.ipx_lps_:SetParameters(ipx_param)

    self.ipx_lps_:SetCallback(self.control_:callback())

    local load_status = self.model_:loadIntoIpx(self.ipx_lps_)

    if load_status ~= 0 then return true end
    return false
end

function Solver:prepareIpxStartingPoint()
    local x, xl, xu, slack, y, zl, zu = vec(), vec(), vec(), vec(), vec(), vec(), vec()
    self:getInteriorSolution(x, xl, xu, slack, y, zl, zu)

    local start_point_status = self.ipx_lps_:LoadIPMStartingPoint(x, xl, xu, slack, y, zl, zu)

    if start_point_status ~= 0 then return true end

    return false
end

function Solver:runIpx()
    if self:checkInterrupt() then return end

    if self:statusNeedsRefinement() and self:refinementIsOn() then
        self:refineWithIpx()
    elseif self:statusAllowsCrossover() and self:crossoverIsOn() then
        self:crossoverWithIpx()
    end
end

function Solver:refineWithIpx()
    if self:prepareIpx() then return end
    if self:prepareIpxStartingPoint() then return end
    self.ipx_lps_:Solve()
    local info_ = self.info_
    info_.ipx_info = self.ipx_lps_:GetInfo()

    -- Hipo status_1 is no progress. If ipx fails, leave current hipo status,
    -- because no progress is better than failed status.

    local ipx_status_usable = info_.ipx_info.status_ipm ~= H.IPX_STATUS_not_run and
        info_.ipx_info.status_ipm ~= H.IPX_STATUS_failed

    if ipx_status_usable then
        info_.ipx_used = true
        self:setStatus1(Hipo.IpxToHipoStatus(info_.ipx_info.status_ipm))

        local crossover_status_usable = info_.ipx_info.status_crossover ~= H.IPX_STATUS_not_run and
            info_.ipx_info.status_crossover ~= H.IPX_STATUS_failed

        if crossover_status_usable then self:setStatus2(Hipo.IpxToHipoStatus(info_.ipx_info.status_crossover)) end
    end
end

function Solver:crossoverWithIpx()
    -- at the moment this is almost identical to refineWithIpx, but in the
    -- future it will use ipx_lps_.CrossoverFromStartingPoint
    if self:prepareIpx() then return end
    if self:prepareIpxStartingPoint() then return end
    self.ipx_lps_:Solve()
    local info_ = self.info_
    info_.ipx_info = self.ipx_lps_:GetInfo()

    -- Hipo status_1 is optimal. If ipx fails, leave current hipo status,
    -- because optimal without crossover is better than failed status.

    local ipx_status_usable = info_.ipx_info.status_ipm ~= H.IPX_STATUS_not_run and
        info_.ipx_info.status_ipm ~= H.IPX_STATUS_failed

    if ipx_status_usable then
        info_.ipx_used = true
        self:setStatus2(Hipo.IpxToHipoStatus(info_.ipx_info.status_ipm))

        local crossover_status_usable = info_.ipx_info.status_crossover ~= H.IPX_STATUS_not_run and
            info_.ipx_info.status_crossover ~= H.IPX_STATUS_failed

        if crossover_status_usable then self:setStatus2(Hipo.IpxToHipoStatus(info_.ipx_info.status_crossover)) end
    end
end

function Solver:solveNewtonSystem(delta)
    local it_, info_ = self.it_, self.info_
    self:solve6x6(delta, it_.res)
    H.tick() -- (the port's yield point)
    local terminate = info_.error ~= 0

    if not terminate then
        self:refine(delta)
        if it_:isDirNan(delta) then
            terminate = true
            info_.error = Hipo.kErrorNan
        elseif it_:isDirInf(delta) then
            terminate = true
            info_.error = Hipo.kErrorNan
        end
    end

    if terminate then
        if self:switchToMultifrontal() then
            -- try FactorHighs factorisation before giving up
            it_.data:back().factorisation_used = self.LS_:type()
            self:resetToBestIter(self.iter_ - 1)

            -- Solve again. This does not create an infinite loop, as
            -- switchToMultifrontal() is false in the second solve.
            delta:clear()
            it_.data:back().omega = 0.0
            terminate = self:solveNewtonSystem(delta)
        end
    end

    return terminate
end

function Solver:solve2x2(delta, rhs)
    local it_, info_, LS_, options_, model_ = self.it_, self.info_, self.LS_, self.options_, self.model_
    local theta_inv = it_.scaling

    local res7 = it_:residual7(rhs)

    if options_.nla == H.kHipoNormalEqString then
        -- NORMAL EQUATIONS
        local res8 = it_:residual8(rhs, res7)

        if not LS_.valid_ then
            info_.error = LS_:factorNE(theta_inv)
            if info_.error ~= 0 then return end
            it_:getReg(LS_, options_.nla)
        end

        info_.error = LS_:solveNE(res8, delta.y)
        if info_.error ~= 0 then return end

        -- Compute delta.x
        -- Deltax = A^T * Deltay - res7;
        vecSet(delta.x, res7)
        model_:A():alphaProductPlusY(-1.0, delta.y, delta.x, true)
        Hipo.vectorScale(delta.x, -1.0)

        -- Deltax = (Theta^-1+Rp+Q)^-1 * Deltax
        local dx = delta.x
        for i = 0, self.n_ - 1 do
            local denom = theta_inv[i] + self.regul_.primal
            if model_:qp() then denom = denom + model_:sense() * model_:Q():diag(i) end
            dx[i] = dx[i] / denom
        end
    else
        -- AUGMENTED SYSTEM
        if not LS_.valid_ then
            info_.error = LS_:factorAS(theta_inv)
            if info_.error ~= 0 then return end
            it_:getReg(LS_, options_.nla)
        end

        info_.error = LS_:solveAS(res7, rhs.r1, delta.x, delta.y)
        if info_.error ~= 0 then return end
    end
end

function Solver:solve6x6(delta, rhs)
    self:solve2x2(delta, rhs)
    if self.info_.error ~= 0 then return end
    self:recoverDirection(delta, rhs)
end

function Solver:recoverDirection(delta, rhs)
    local it_, model_ = self.it_, self.model_
    local xl = it_.xl
    local xu = it_.xu
    local zl = it_.zl
    local zu = it_.zu
    local res2 = rhs.r2
    local res3 = rhs.r3
    local res5 = rhs.r5
    local res6 = rhs.r6
    local dx, dxl, dxu, dzl, dzu = delta.x, delta.xl, delta.xu, delta.zl, delta.zu

    for i = 0, self.n_ - 1 do
        if model_:hasLb(i) then
            dxl[i] = dx[i] - res2[i]
            dzl[i] = (res5[i] - zl[i] * dxl[i]) / xl[i]
        else
            dxl[i] = 0.0
            dzl[i] = 0.0
        end
    end
    for i = 0, self.n_ - 1 do
        if model_:hasUb(i) then
            dxu[i] = res3[i] - dx[i]
            dzu[i] = (res6[i] - zu[i] * dxu[i]) / xu[i]
        else
            dxu[i] = 0.0
            dzu[i] = 0.0
        end
    end
end

-- Int* block: the blocking index is returned after alpha
function Solver:stepToBoundary(x, dx, cor, weight, lo)
    -- Compute the largest alpha s.t. x + alpha * dx >= 0.
    -- If cor is valid, consider x + alpha * (dx + w * cor) instead.
    -- Use lo=1 for xl and zl, lo=0 for xu and zu.
    -- Return the blocking index in block.
    local model_ = self.model_

    local damp = 1.0 - 1e3 * kEpsilon

    local alpha = 1.0
    local bl = -1

    for i = 0, self.n_ - 1 do
        if (lo and model_:hasLb(i)) or (not lo and model_:hasUb(i)) then
            local c = cor and cor[i] * weight or 0.0
            if x[i] + alpha * (dx[i] + c) < 0.0 then
                alpha = -(x[i] * damp) / (dx[i] + c)
                bl = i
            end
        end
    end
    return alpha, bl
end

-- double& alpha_primal, double& alpha_dual are returned
function Solver:stepsToBoundary(delta, cor, weight)
    -- compute primal and dual steps to boundary, given direction, corrector and
    -- weight.
    if weight == nil then weight = 1.0 end
    local it_ = self.it_

    local axl = self:stepToBoundary(it_.xl, delta.xl, cor and cor.xl or nil, weight, true)
    local axu = self:stepToBoundary(it_.xu, delta.xu, cor and cor.xu or nil, weight, false)
    local azl = self:stepToBoundary(it_.zl, delta.zl, cor and cor.zl or nil, weight, true)
    local azu = self:stepToBoundary(it_.zu, delta.zu, cor and cor.zu or nil, weight, false)

    local alpha_primal = math_min(axl, axu)
    alpha_primal = math_min(alpha_primal, 1.0)
    local alpha_dual = math_min(azl, azu)
    alpha_dual = math_min(alpha_dual, 1.0)
    return alpha_primal, alpha_dual
end

function Solver:stepSizes()
    local it_, model_ = self.it_, self.model_
    local xl = it_.xl
    local xu = it_.xu
    local zl = it_.zl
    local zu = it_.zu
    local dxl = it_.delta.xl
    local dxu = it_.delta.xu
    local dzl = it_.delta.zl
    local dzu = it_.delta.zu

    -- parameters for Mehrotra heuristic
    local gamma_f = 0.9
    local gamma_a = 1.0 / (1.0 - gamma_f)

    -- compute stepsizes and blocking components
    local alpha_xl, block_xl = self:stepToBoundary(xl, dxl, nil, 0, true)
    local alpha_xu, block_xu = self:stepToBoundary(xu, dxu, nil, 0, false)
    local alpha_zl, block_zl = self:stepToBoundary(zl, dzl, nil, 0, true)
    local alpha_zu, block_zu = self:stepToBoundary(zu, dzu, nil, 0, false)

    local max_p = math_min(alpha_xl, alpha_xu)
    local max_d = math_min(alpha_zl, alpha_zu)

    -- compute mu with current stepsizes
    local mu_full = 0.0
    local num_finite = 0
    for i = 0, self.n_ - 1 do
        if model_:hasLb(i) then
            mu_full = mu_full + (xl[i] + max_p * dxl[i]) * (zl[i] + max_d * dzl[i])
            num_finite = num_finite + 1
        end
        if model_:hasUb(i) then
            mu_full = mu_full + (xu[i] + max_p * dxu[i]) * (zu[i] + max_d * dzu[i])
            num_finite = num_finite + 1
        end
    end
    mu_full = mu_full / num_finite
    mu_full = mu_full / gamma_a

    -- compute new stepsizes based on Mehrotra heuristic

    -- primal
    local alpha_p = 1.0
    local block_p = -1
    if max_p < 1.0 then
        if alpha_xl <= alpha_xu then
            block_p = block_xl
            local temp = mu_full / (zl[block_p] + max_d * dzl[block_p])
            alpha_p = (temp - xl[block_p]) / dxl[block_p]
        else
            block_p = block_xu
            local temp = mu_full / (zu[block_p] + max_d * dzu[block_p])
            alpha_p = (temp - xu[block_p]) / dxu[block_p]
        end
        alpha_p = math_max(alpha_p, gamma_f * max_p)
        alpha_p = math_min(alpha_p, 1.0)
    end

    -- dual
    local alpha_d = 1.0
    local block_d = -1
    if max_d < 1.0 then
        if alpha_zl <= alpha_zu then
            block_d = block_zl
            local temp = mu_full / (xl[block_d] + max_p * dxl[block_d])
            alpha_d = (temp - zl[block_d]) / dzl[block_d]
        else
            block_d = block_zu
            local temp = mu_full / (xu[block_d] + max_p * dxu[block_d])
            alpha_d = (temp - zu[block_d]) / dzu[block_d]
        end
        alpha_d = math_max(alpha_d, gamma_f * max_d)
        alpha_d = math_min(alpha_d, 1.0)
    end

    self.alpha_primal_ = math_min(alpha_p, 1.0 - 1e-4)
    self.alpha_dual_ = math_min(alpha_d, 1.0 - 1e-4)
end

function Solver:makeStep()
    self:stepSizes()
    local it_ = self.it_
    it_:makeStep(self.alpha_primal_, self.alpha_dual_)
    it_:residual1234()
    it_:computeMu()
    it_:indicators()
end

function Solver:startingPoint()
    local it_, model_, info_, LS_, options_ = self.it_, self.model_, self.info_, self.LS_, self.options_
    local n_, m_ = self.n_, self.m_
    local vectorAdd, norm2, infNorm = Hipo.vectorAdd, Hipo.norm2, Hipo.infNorm
    local x = it_.x
    local xl = it_.xl
    local xu = it_.xu
    local y = it_.y
    local zl = it_.zl
    local zu = it_.zu

    -- *********************************************************************
    -- x starting point
    -- *********************************************************************
    -- compute feasible x
    for i = 0, n_ - 1 do
        x[i] = 0.0
        x[i] = math_max(x[i], model_:lb(i))
        x[i] = math_min(x[i], model_:ub(i))
    end

    local empty_scaling = vec()
    local temp_m = vecNew(m_, 0)

    -- store b in y
    vecSet(y, model_:b())
    if norm2(y) < 1e-6 then vectorAdd(y, 1e-3) end

    if options_.nla == H.kHipoNormalEqString then
        -- use y to store b-A*x
        model_:A():alphaProductPlusY(-1.0, x, y)

        -- solve A*A^T * dx = b-A*x with factorisation and store the result in
        -- temp_m

        -- factorise A*A^T
        info_.error = LS_:factorNE(empty_scaling)
        if info_.error ~= 0 then return true end

        info_.error = LS_:solveNE(y, temp_m)
        if info_.error ~= 0 then return true end
    elseif options_.nla == H.kHipoAugmentedString then
        -- obtain solution of A*A^T * dx = b-A*x by solving
        -- [ -I  A^T] [...] = [ -x]
        -- [  A   0 ] [ dx] = [ b ]

        info_.error = LS_:factorAS(empty_scaling)
        if info_.error ~= 0 then return true end

        local rhs_x = vecNew(n_, 0)
        for i = 0, n_ - 1 do rhs_x[i] = -x[i] end
        local lhs_x = vecNew(n_, 0)
        info_.error = LS_:solveAS(rhs_x, y, lhs_x, temp_m)
        if info_.error ~= 0 then return true end
    end

    -- compute dx = A^T * (A*A^T)^{-1} * (b-A*x) and store the result in xl
    vecAssign(xl, n_, 0.0)
    model_:A():alphaProductPlusY(1.0, temp_m, xl, true)

    -- x += dx;
    vectorAdd(x, 1.0, xl, 1.0)
    -- *********************************************************************

    -- *********************************************************************
    -- xl, xu starting point
    -- *********************************************************************
    -- compute xl, xu that satisfy linear constraints
    do
        local violation = 0
        for i = 0, n_ - 1 do
            if model_:hasLb(i) then
                xl[i] = x[i] - model_:lb(i)
                violation = math_min(violation, xl[i])
            else
                xl[i] = 0.0
            end
            if model_:hasUb(i) then
                xu[i] = model_:ub(i) - x[i]
                violation = math_min(violation, xu[i])
            else
                xu[i] = 0.0
            end
        end

        -- shift to be positive
        violation = 1.0 + math_max(0.0, -1.5 * violation)
        vectorAdd(xl, violation)
        vectorAdd(xu, violation)
    end
    -- *********************************************************************

    -- *********************************************************************
    -- y starting point
    -- *********************************************************************

    local cPlusQx = vecCopy(model_:c())
    if norm2(cPlusQx) < 1e-6 then vectorAdd(cPlusQx, 1e-3) end
    if model_:qp() then model_:Q():alphaProductPlusY(model_:sense(), x, cPlusQx) end

    local max_norm_x = math_max(infNorm(x), math_max(infNorm(xl), infNorm(xu)))
    if infNorm(cPlusQx) > max_norm_x * 1e3 then cPlusQx = vecCopy(model_:c()) end

    if options_.nla == H.kHipoNormalEqString then
        -- compute A*(c+Qx)
        for i = 0, temp_m.n - 1 do temp_m[i] = 0.0 end
        model_:A():alphaProductPlusY(1.0, cPlusQx, temp_m)

        info_.error = LS_:solveNE(temp_m, y)
        if info_.error ~= 0 then return true end
    elseif options_.nla == H.kHipoAugmentedString then
        -- obtain solution of A*A^T * y = A*(c+Qx) by solving
        -- [ -I  A^T] [...] = [ c+Qx ]
        -- [  A   0 ] [ y ] = [   0  ]

        local rhs_y = vecNew(m_, 0.0)
        local lhs_x = vecNew(n_, 0)

        info_.error = LS_:solveAS(cPlusQx, rhs_y, lhs_x, y)
        if info_.error ~= 0 then return true end
    end
    -- *********************************************************************

    -- *********************************************************************
    -- zl, zu starting point
    -- *********************************************************************
    -- compute c + Q * x - A^T * y and store in zl
    vecSet(zl, cPlusQx)
    model_:A():alphaProductPlusY(-1.0, y, zl, true)

    -- split result between zl and zu
    do
        local violation = 0.0
        for i = 0, n_ - 1 do
            local val = zl[i]
            zl[i] = 0.0
            zu[i] = 0.0

            if model_:hasLb(i) and model_:hasUb(i) then
                zl[i] = 0.5 * val
                zu[i] = -0.5 * val
            elseif model_:hasLb(i) then
                zl[i] = val
            elseif model_:hasUb(i) then
                zu[i] = -val
            end

            violation = math_min(violation, zl[i])
            violation = math_min(violation, zu[i])
        end

        -- shift to be positive

        violation = 1.0 + math_max(0.0, -1.5 * violation)
        for i = 0, n_ - 1 do
            if model_:hasLb(i) then zl[i] = zl[i] + violation end
            if model_:hasUb(i) then zu[i] = zu[i] + violation end
        end
    end
    -- *********************************************************************

    -- *********************************************************************
    -- improve centrality
    -- *********************************************************************
    do
        local xsum = 1.0
        local zsum = 1.0
        local mu = 1.0

        for i = 0, n_ - 1 do
            if model_:hasLb(i) then
                xsum = xsum + xl[i]
                zsum = zsum + zl[i]
                mu = mu + xl[i] * zl[i]
            end
            if model_:hasUb(i) then
                xsum = xsum + xu[i]
                zsum = zsum + zu[i]
                mu = mu + xu[i] * zu[i]
            end
        end

        local dx = 0.5 * mu / zsum
        local dz = 0.5 * mu / xsum

        vectorAdd(xl, dx)
        vectorAdd(xu, dx)
        for i = 0, n_ - 1 do
            if model_:hasLb(i) then zl[i] = zl[i] + dz end
            if model_:hasUb(i) then zu[i] = zu[i] + dz end
        end
    end
    -- *********************************************************************

    return false
end

function Solver:sigmaAffine()
    self.sigma_ = Hipo.kSigmaAffine

    self.it_.data:back().sigma_aff = self.sigma_
end

function Solver:sigmaCorrectors()
    local alpha_primal_, alpha_dual_ = self.alpha_primal_, self.alpha_dual_
    if (alpha_primal_ > 0.5 and alpha_dual_ > 0.5) or self.iter_ == 1 then
        self.sigma_ = 0.01
    elseif alpha_primal_ > 0.2 and alpha_dual_ > 0.2 then
        self.sigma_ = 0.1
    elseif alpha_primal_ > 0.1 and alpha_dual_ > 0.1 then
        self.sigma_ = 0.25
    elseif alpha_primal_ > 0.05 and alpha_dual_ > 0.05 then
        self.sigma_ = 0.5
    else
        self.sigma_ = 0.9
    end

    self.it_.data:back().sigma = self.sigma_
end

function Solver:residualsMcc()
    -- compute right-hand side for multiple centrality correctors
    local it_, model_ = self.it_, self.model_
    local vectorAdd = Hipo.vectorAdd
    local xl = it_.xl
    local xu = it_.xu
    local zl = it_.zl
    local zu = it_.zu
    local res5 = it_.res.r5
    local res6 = it_.res.r6
    local mu = it_.mu
    local sigma_ = self.sigma_
    local kGammaCorrector = Hipo.kGammaCorrector

    it_:clearRes()

    -- stepsizes of current direction
    local alpha_p, alpha_d = self:stepsToBoundary(it_.delta)

    -- compute increased stepsizes
    alpha_p = math_max(1.0, alpha_p + Hipo.kMccIncreaseAlpha)
    alpha_d = math_max(1.0, alpha_d + Hipo.kMccIncreaseAlpha)

    -- compute trial point
    local xlt = vecCopy(xl)
    local xut = vecCopy(xu)
    local zlt = vecCopy(zl)
    local zut = vecCopy(zu)
    vectorAdd(xlt, 1.0, it_.delta.xl, alpha_p)
    vectorAdd(xut, 1.0, it_.delta.xu, alpha_p)
    vectorAdd(zlt, 1.0, it_.delta.zl, alpha_d)
    vectorAdd(zut, 1.0, it_.delta.zu, alpha_d)

    -- compute right-hand side for mcc
    for i = 0, self.n_ - 1 do
        -- res5
        if model_:hasLb(i) then
            local prod = xlt[i] * zlt[i]
            if prod < sigma_ * mu * kGammaCorrector then
                -- prod is small, we add something positive to res5

                local temp = sigma_ * mu * kGammaCorrector - prod
                res5[i] = res5[i] + temp
            elseif prod > sigma_ * mu / kGammaCorrector then
                -- prod is large, we may subtract something large from res5.
                -- limit the amount to subtract to -sigma*mu/gamma

                local temp = sigma_ * mu / kGammaCorrector - prod
                temp = math_max(temp, -sigma_ * mu / kGammaCorrector)
                res5[i] = res5[i] + temp
            end
        else
            res5[i] = 0.0
        end

        -- res6
        if model_:hasUb(i) then
            local prod = xut[i] * zut[i]
            if prod < sigma_ * mu * kGammaCorrector then
                -- prod is small, we add something positive to res6

                local temp = sigma_ * mu * kGammaCorrector - prod
                res6[i] = res6[i] + temp
            elseif prod > sigma_ * mu / kGammaCorrector then
                -- prod is large, we may subtract something large from res6.
                -- limit the amount to subtract to -sigma*mu/gamma

                local temp = sigma_ * mu / kGammaCorrector - prod
                temp = math_max(temp, -sigma_ * mu / kGammaCorrector)
                res6[i] = res6[i] + temp
            end
        else
            res6[i] = 0.0
        end
    end
end

function Solver:centralityCorrectors()
    local it_ = self.it_
    local vectorAdd = Hipo.vectorAdd
    local threshold = Hipo.kMccIncreaseAlpha * Hipo.kMccIncreaseMin

    -- compute stepsizes of current direction
    local alpha_p_old, alpha_d_old = self:stepsToBoundary(it_.delta)

    local cor = 0
    while cor < self.info_.correctors do
        H.tick() -- (the port's yield point)
        self:residualsMcc()

        local corrector = NewtonDir.new(self.m_, self.n_)
        if self:solveNewtonSystem(corrector) then return true end

        local wp = alpha_p_old * alpha_d_old
        local wd = wp
        local alpha_p, alpha_d
        wp, wd, alpha_p, alpha_d = self:bestWeight(it_.delta, corrector, wp, wd)

        if alpha_p < alpha_p_old + threshold and alpha_d < alpha_d_old + threshold then
            -- reject corrector
            break
        end

        local delta = it_.delta
        if alpha_p >= alpha_p_old + threshold then
            -- accept primal corrector
            vectorAdd(delta.x, 1.0, corrector.x, wp)
            vectorAdd(delta.xl, 1.0, corrector.xl, wp)
            vectorAdd(delta.xu, 1.0, corrector.xu, wp)
            alpha_p_old = alpha_p
        end
        if alpha_d >= alpha_d_old + threshold then
            -- accept dual corrector
            vectorAdd(delta.y, 1.0, corrector.y, wd)
            vectorAdd(delta.zl, 1.0, corrector.zl, wd)
            vectorAdd(delta.zu, 1.0, corrector.zu, wd)
            alpha_d_old = alpha_d
        end

        if alpha_p > 0.95 and alpha_d > 0.95 then
            -- stepsizes are large enough, stop
            cor = cor + 1
            break
        end

        -- else, keep computing correctors
        cor = cor + 1
    end

    it_.data:back().correctors = cor

    return false
end

-- double& wp, double& wd are read and written, alpha_p and alpha_d only
-- written: returns wp, wd, alpha_p, alpha_d
function Solver:bestWeight(delta, corrector, wp, wd)
    -- Find the best primal and dual weights for the corrector in the interval
    -- [alpha_p_old * alpha_d_old, 1].
    -- Upon return, wp and wd are the optimal weights, alpha_p and alpha_d are
    -- the corresponding stepsizes.

    -- keep track of best stepsizes
    local alpha_p = 0.0
    local alpha_d = 0.0

    -- initial weight
    local w = wp

    -- divide interval into 9 points
    local step = (1.0 - w) / 8

    -- for each weight, compute stepsizes and save best ones
    while w <= 1.0 do
        H.tick() -- (the port's yield point)
        local ap, ad = self:stepsToBoundary(delta, corrector, w)
        if ap > alpha_p then
            alpha_p = ap
            wp = w
        end
        if ad > alpha_d then
            alpha_d = ad
            wd = w
        end

        if step == 0.0 then break end
        w = w + step
    end
    return wp, wd, alpha_p, alpha_d
end

function Solver:checkIterate()
    local it_, model_, info_ = self.it_, self.model_, self.info_
    local terminate = false

    if it_:isNan() then
        info_.error = Hipo.kErrorNan
        terminate = true
    elseif it_:isInf() then
        info_.error = Hipo.kErrorNan
        -- (HiGHS declares a new `bool terminate = true` here, so the
        -- function's terminate stays false)
    else
        for i = 0, self.n_ - 1 do
            if (model_:hasLb(i) and it_.xl[i] < 0) or (model_:hasLb(i) and it_.zl[i] < 0) or
                (model_:hasUb(i) and it_.xu[i] < 0) or (model_:hasUb(i) and it_.zu[i] < 0) then
                info_.error = Hipo.kErrorNegativeComponent
                terminate = true
            end
        end
    end

    return terminate
end

function Solver:checkStagnation()
    local stagnation = self.it_:stagnation(nil)
    return stagnation
end

function Solver:checkBadIter()
    local it_ = self.it_
    local kDivergeTol = Hipo.kDivergeTol
    local terminate = false
    local stagnation = false
    if self.iter_ > 0 then stagnation = self:checkStagnation() end

    -- check for infeasibility
    local mu_is_large = false
    if it_.best_mu > 0.0 then mu_is_large = it_.mu > it_.best_mu * kDivergeTol end
    local pobj_is_very_large = it_.pobj < -math_max(math_abs(it_.dobj) * kDivergeTol * kDivergeTol, 1.0)
    local dobj_is_very_large = it_.dobj > math_max(math_abs(it_.pobj) * kDivergeTol * kDivergeTol, 1.0)
    local clearly_infeasible = self.iter_ > 5 and (pobj_is_very_large or dobj_is_very_large)

    if stagnation or mu_is_large or clearly_infeasible then
        local pobj_is_larger = it_.pobj < -math_max(math_abs(it_.dobj) * kDivergeTol, 1.0)
        local dobj_is_larger = it_.dobj > math_max(math_abs(it_.pobj) * kDivergeTol, 1.0)

        if pobj_is_larger then
            -- problem is likely to be primal unbounded, i.e. dual infeasible
            self:setStatus(Hipo.kStatusDualInfeasible)
            terminate = true
        elseif dobj_is_larger then
            -- problem is likely to be dual unbounded, i.e. primal infeasible
            self:setStatus(Hipo.kStatusPrimalInfeasible)
            terminate = true
        elseif stagnation then
            if self:switchToMultifrontal() then
                self:resetToBestIter(self.iter_)
            else
                if self:getStatus1() == Hipo.kStatusOptimal then
                    self:setStatus2(Hipo.kStatusNoProgress)
                    self:resetToBestIter(self.iter_)
                else
                    if self:checkTerminationKkt() then
                        -- (HiGHS warns that HiPO stagnated but HiGHS considers the solution acceptable)
                        self:setStatus1(Hipo.kStatusOptimal)
                    else
                        self:setStatus1(Hipo.kStatusNoProgress)
                        self:resetToBestIter(self.iter_)
                    end
                end

                terminate = true
            end
        end
    end

    return terminate
end

function Solver:checkTermination()
    local it_, options_ = self.it_, self.options_
    local feasible = it_.pinf < options_.feasibility_tol and it_.dinf < options_.feasibility_tol
    local optimal = it_.pdgap < options_.optimality_tol

    local terminate = false

    if feasible and optimal then
        if self:crossoverIsOn() then
            if self:getStatus1() ~= Hipo.kStatusOptimal then self:setStatus1(Hipo.kStatusOptimal) end
            local ready_for_crossover = it_:infeasAfterDropping() < options_.crossover_tol
            if ready_for_crossover then terminate = true end
        else
            if self.model_:qp() then
                terminate = true
            else
                terminate = self:checkTerminationKkt()
            end
            if terminate then self:setStatus1(Hipo.kStatusOptimal) end
        end
    end

    return terminate
end

function Solver:checkTerminationKkt()
    local model_ = self.model_
    if model_:qp() then
        -- Not yet implemented for QP
        return false
    else
        -- LP check
        local model_status = H.HighsModelStatus.kOptimal
        local highs_info = H.HighsInfo.new()
        local highs_solution = H.HighsSolution.new()

        -- Allow kktCheck to print only in debug mode (this is a copy of highs
        -- options, not the original)
        self.Hoptions_.output_flag = self.logger_:debug(2)

        if not model_:lpOrig() then return false end

        need("getHipoNonVertexSolution")(self.Hoptions_, model_:lpOrig(), model_:n_orig(), model_:m_orig(),
            model_:rhsOrig(), model_:constraintsOrig(), self, model_status, highs_solution)

        model_status = need("lpNoBasisKktCheck")(model_status, highs_info, model_:lpOrig(), highs_solution,
            self.Hoptions_, "During HiPO solve")

        if model_status == H.HighsModelStatus.kOptimal then return true end
    end

    return false
end

function Solver:checkInterrupt()
    local terminate = false
    local status = self.control_:interruptCheck(self.iter_)
    if status ~= 0 then
        self:setStatus(status)
        terminate = true
    end
    return terminate
end

function Solver:resetToBestIter(iter, print)
    if print == nil then print = true end
    local did_reset = self.it_:resetBest(iter)
    if did_reset and print then self:printOutput(true) end
end

function Solver:initialiseLinearSolver()
    local info_ = self.info_
    self.LS_ = Hipo.FactorHighsSolver.new(self.kkt_, self.options_, self.model_, self.regul_, info_, self.it_.data,
        self.logger_)
    info_.error = self.LS_:setup()
    if info_.error ~= 0 then return true end

    self.LS_:clear()

    -- Use uplooking factorisation instead of multifrontal if
    -- - very few operations needed or
    -- - very few nz per column in L or
    -- - multifrontal is dominated by assembly operations
    local LS_ = self.LS_
    local should_switch_to_uplooking = LS_:flops() < Hipo.kUplookFlopsThresh or
        LS_:nz() < Hipo.kUplookNzPerColLower * self.kkt_:n() or
        LS_:flops() < Hipo.kUplookSpopsRatioLower * LS_:spops() or
        (LS_:nz() < Hipo.kUplookNzPerColUpper * self.kkt_:n() and LS_:flops() < Hipo.kUplookSpopsRatioUpper * LS_:spops())

    local do_switch
    if self.options_.factor == H.kHipoFactorMultifrontal then
        do_switch = false
    elseif self.options_.factor == H.kHipoFactorUplooking then
        do_switch = true
    else
        do_switch = should_switch_to_uplooking
    end

    if do_switch then
        self.LS_ = Hipo.UpLookingSolver.new(self.kkt_, info_, self.it_.data, self.regul_, self.model_)
        self.LS_:setup()
        self.LS_:clear()
    end

    return false
end

function Solver:switchToMultifrontal()
    local switch_successful = false

    if self.LS_:type() == Hipo.kUpLookingType and self.options_.factor == H.kHighsChooseString then
        self.LS_ = Hipo.FactorHighsSolver.new(self.kkt_, self.options_, self.model_, self.regul_, self.info_,
            self.it_.data, self.logger_)
        local it_ = self.it_
        self.LS_:clear()
        it_.bad_iter_ = 0
        it_.best_pinf_ = kHighsInf
        it_.best_dinf_ = kHighsInf
        it_.largest_dx_x_ = 0
        it_.largest_dy_y_ = 0
        self.info_.error = Hipo.kOk
        switch_successful = true
    end

    return switch_successful
end

-- (these only write the log)
function Solver:printHeader() end
function Solver:printOutput(reset) end
function Solver:printInfo() end
function Solver:printSummary() end

-- Int& num_row, Int& num_col are returned
function Solver:getOriginalDims()
    return self.model_:m_orig(), self.model_:n_orig()
end
function Solver:getInfo() return self.info_ end
function Solver:getInteriorSolution(x, xl, xu, slack, y, zl, zu)
    -- prepare and return solution with internal format

    if not self.info_.ipx_used then
        self.model_:postprocess(x, xl, xu, slack, y, zl, zu, self.it_)
    else
        self.ipx_lps_:GetInteriorSolution(x, xl, xu, slack, y, zl, zu)
    end
end

function Solver:getBasicSolution(x, slack, y, z, cbasis, vbasis)
    return self.ipx_lps_:GetBasicSolution(x, slack, y, z, cbasis, vbasis)
end

function Solver:chooseNumberOfCorrectors()
    local info_, LS_ = self.info_, self.LS_
    if Hipo.kMaxCorrectors > 0 then
        -- Compute estimate of effort to factorise and solve

        -- Effort to factorise depends on the number of flops
        local fact_effort = LS_:flops() + 100 * LS_:spops()

        -- Effort to solve depends on the number of nonzeros of L multiplied by 2,
        -- because there are two sweeps through L (forward and backward).
        local solv_effort = 2.0 * LS_:nz()

        -- The factorise phase uses BLAS-3 and can be parallelised, the solve
        -- phase uses BLAS-2 and cannot be parallelised. To account for this, the
        -- factorisation effort is multiplied by a coefficient < 1, estimated
        -- empirically.
        local alpha = 1.0 / 112.0

        -- if (std::isnan(ratio)) ratio = 0: the ratio is a NaN only as 0 / 0
        -- (both efforts are counts), tested before it is made, as the game's
        -- Lua does not compare a NaN reliably
        local ratio = 0
        if not (fact_effort == 0 and solv_effort == 0) then ratio = alpha * fact_effort / solv_effort end

        -- At each ipm iteration, there are up to (1+k) directions computed, where
        -- k is the number of correctors. Each direction requires up (1+f) solves,
        -- where f is the number of refinement steps. So, up to (1+k)(1+f) solves
        -- are performed per iteration. However, not all refinement steps are used
        -- all the time, so use f/2.
        -- Therefore, we want (1+k)(1+f/2) < ratio.

        local thresh = ratio / (1.0 + Hipo.kRefineMaxIter / 2.0) - 1

        info_.correctors = math_floor(thresh)
        info_.correctors = math_max(info_.correctors, 1)
        info_.correctors = math_min(info_.correctors, Hipo.kMaxCorrectors)
    else
        info_.correctors = -Hipo.kMaxCorrectors
    end
end

function Solver:solved() return self.info_.status >= Hipo.kStatusTypeSolved end
function Solver:stopped()
    return self.info_.status > Hipo.kStatusTypeStopped and self.info_.status < Hipo.kStatusTypeFailed
end
function Solver:failed()
    return self.info_.status > Hipo.kStatusTypeFailed and self.info_.status < Hipo.kStatusTypeSolved
end
function Solver:statusAllowsCrossover() return self:getStatus1() == Hipo.kStatusOptimal end
function Solver:statusNeedsRefinement() return self:getStatus1() == Hipo.kStatusNoProgress end
function Solver:refinementIsOn() return self.options_.refine_with_ipx and not self.model_:qp() end
function Solver:crossoverIsOn() return self.options_.crossover == H.kHighsOnString and not self.model_:qp() end

function Solver:errorOrInterrupt()
    return self:getStatus() == Hipo.kStatusTimeLimit or self:getStatus() == Hipo.kStatusUserInterrupt or
        self.info_.error ~= 0
end

-- status1 should only be set if status2 is empty.
-- status2 should only be set if status1 is optimal or imprecise.
-- final status should consider status2 if non empty, or status 1 otherwise.

function Solver:setStatus1(status) self.status_phase1 = status end
function Solver:setStatus2(status) self.status_phase2 = status end
function Solver:setStatus(status)
    if self:getStatus1() == Hipo.kStatusNotSet then
        self:setStatus1(status)
    else
        self:setStatus2(status)
    end
end

function Solver:getStatus1() return self.status_phase1 end
function Solver:getStatus2() return self.status_phase2 end
function Solver:getStatus()
    if self:getStatus2() ~= Hipo.kStatusNotSet then
        return self:getStatus2()
    else
        return self:getStatus1()
    end
end

function Solver:finaliseStatus()
    local info_ = self.info_
    info_.status = self:getStatus()
    if info_.error ~= 0 then info_.status = Hipo.kStatusError end
    if info_.status == Hipo.kStatusNotSet then info_.status = Hipo.kStatusMaxIter end
end

-- =========================================================================
-- Refine.cpp: iterative refinement on the 6x6 system
-- =========================================================================

function Solver:refine(delta)
    local it_ = self.it_
    local correction = NewtonDir.new(self.m_, self.n_)
    local temp = NewtonDir.new(self.m_, self.n_)

    -- compute the residuals of the linear system in it_->ires
    it_:residuals6x6(delta)
    H.tick() -- (the port's yield point)

    local omega = self:computeOmega(delta)

    local old_omega = 0

    for iter = 0, Hipo.kRefineMaxIter - 1 do
        H.tick() -- (the port's yield point)
        if omega < Hipo.kRefineTol then break end

        correction:clear()
        self:solve6x6(correction, it_.ires)
        H.tick() -- (the port's yield point)

        temp:assign(delta)
        temp:add(correction)

        it_:residuals6x6(temp)
        H.tick() -- (the port's yield point)

        old_omega = omega

        omega = self:computeOmega(temp)

        if omega < old_omega then
            delta:assign(temp)
        else
            omega = old_omega
            break
        end
    end

    -- save worst residual seen in this ipm iteration
    local back = it_.data:back()
    back.omega = math_max(back.omega, omega)
end

-- double& omega1, double& omega2 are read and written: returns omega1, omega2
local function updateOmega(tau, omega1, omega2, num, den1, den2, den3)
    -- (a NaN sum or tau: C++'s `>` is false; tested first, as the game's Lua
    -- compares a NaN as true)
    if not H.isnan(den1 + den2) and not H.isnan(tau) and den1 + den2 > tau then
        local omega = num / (den1 + den2)
        omega1 = math_max(omega1, omega)
    else
        local omega = num / (den1 + den3)
        omega2 = math_max(omega2, omega)
    end
    return omega1, omega2
end

function Solver:computeOmega(delta)
    -- Evaluate iterative refinement progress. Based on "Solving sparse linear
    -- systems with sparse backward error", Arioli, Demmel, Duff.
    local it_, model_ = self.it_, self.model_
    local m_, n_ = self.m_, self.n_
    local infNorm = Hipo.infNorm
    local A = model_:A()
    local res, ires = it_.res, it_.ires
    local Rp, Rd, Rd_offset = it_.Rp, it_.Rd, it_.Rd_offset
    local dx, dy, dxl, dxu, dzl, dzu = delta.x, delta.y, delta.xl, delta.xu, delta.zl, delta.zu
    local xl, xu, zl, zu = it_.xl, it_.xu, it_.zl, it_.zu

    -- Compute |A| * |dx| and |A^T| * |dy|
    local abs_prod_A = vecNew(m_, 0)
    local abs_prod_At = vecNew(n_, 0)
    for col = 0, n_ - 1 do
        for el = A.start_[col], A.start_[col + 1] - 1 do
            local row = A.index_[el]
            local val = A.value_[el]
            abs_prod_A[row] = abs_prod_A[row] + math_abs(val) * math_abs(dx[col])
            abs_prod_At[col] = abs_prod_At[col] + math_abs(val) * math_abs(dy[row])
        end
    end

    local inf_norm_delta = 0
    inf_norm_delta = math_max(inf_norm_delta, infNorm(dx))
    inf_norm_delta = math_max(inf_norm_delta, infNorm(dxl))
    inf_norm_delta = math_max(inf_norm_delta, infNorm(dxu))
    inf_norm_delta = math_max(inf_norm_delta, infNorm(dy))
    inf_norm_delta = math_max(inf_norm_delta, infNorm(dzl))
    inf_norm_delta = math_max(inf_norm_delta, infNorm(dzu))

    -- rhs is in it_->res
    -- residual of linear system is in it_->ires

    -- tau_i =
    -- tau_const * (inf_norm_rows(big 6x6 matrix)_i * inf_norm_delta + |rhs_i|)

    local tau_const = 1000.0 * (5 * n_ + m_) * 1e-16
    local omega_1, omega_2 = 0, 0

    -- First block
    for i = 0, m_ - 1 do
        local Rdi = Rd[Rd_offset + i]
        local tau = tau_const * (math_max(model_:infNormRows(i), math_abs(Rdi)) * inf_norm_delta + math_abs(res.r1[i]))
        omega_1, omega_2 = updateOmega(tau, omega_1, omega_2,
            -- numerator
            math_abs(ires.r1[i]),
            -- denominators
            abs_prod_A[i] + math_abs(Rdi) * math_abs(dy[i]),
            math_abs(res.r1[i]),
            (model_:oneNormRows(i) + math_abs(Rdi)) * inf_norm_delta)
    end

    -- Second block
    for i = 0, n_ - 1 do
        if model_:hasLb(i) then
            local tau = tau_const * (1.0 * inf_norm_delta + math_abs(res.r2[i]))
            omega_1, omega_2 = updateOmega(tau, omega_1, omega_2,
                -- numerator
                math_abs(ires.r2[i]),
                -- denominators
                math_abs(dx[i]) + math_abs(dxl[i]),
                math_abs(res.r2[i]), 2 * inf_norm_delta)
        end
    end

    -- Third block
    for i = 0, n_ - 1 do
        if model_:hasUb(i) then
            local tau = tau_const * (1.0 * inf_norm_delta + math_abs(res.r3[i]))
            omega_1, omega_2 = updateOmega(tau, omega_1, omega_2,
                -- numerator
                math_abs(ires.r3[i]),
                -- denominators
                math_abs(dx[i]) + math_abs(dxu[i]),
                math_abs(res.r3[i]), 2 * inf_norm_delta)
        end
    end

    -- Fourth block
    for i = 0, n_ - 1 do
        local reg_p = Rp and Rp[i] or self.regul_.primal

        local tau = tau_const *
            (math_max(math_max(model_:infNormCols(i), 1.0), math_abs(reg_p)) * inf_norm_delta + math_abs(res.r4[i]))

        local denom1 = abs_prod_At[i]
        if model_:hasLb(i) then denom1 = denom1 + math_abs(dzl[i]) end
        if model_:hasUb(i) then denom1 = denom1 + math_abs(dzu[i]) end
        denom1 = denom1 + math_abs(reg_p) * math_abs(dx[i])

        omega_1, omega_2 = updateOmega(tau, omega_1, omega_2,
            -- numerator
            math_abs(ires.r4[i]),
            -- denominators
            denom1, math_abs(res.r4[i]),
            (model_:oneNormCols(i) + 2 + math_abs(reg_p)) * inf_norm_delta)
    end

    -- Fifth block
    for i = 0, n_ - 1 do
        if model_:hasLb(i) then
            local tau = tau_const * (math_max(math_abs(xl[i]), math_abs(zl[i])) * inf_norm_delta + math_abs(res.r5[i]))

            omega_1, omega_2 = updateOmega(tau, omega_1, omega_2,
                -- numerator
                math_abs(ires.r5[i]),
                -- denominators
                math_abs(zl[i]) * math_abs(dxl[i]) + math_abs(xl[i]) * math_abs(dzl[i]),
                math_abs(res.r5[i]),
                (math_abs(zl[i]) + math_abs(xl[i])) * inf_norm_delta)
        end
    end

    -- Sixth block
    for i = 0, n_ - 1 do
        if model_:hasUb(i) then
            local tau = tau_const * (math_max(math_abs(xu[i]), math_abs(zu[i])) * inf_norm_delta + math_abs(res.r6[i]))

            omega_1, omega_2 = updateOmega(tau, omega_1, omega_2,
                -- numerator
                math_abs(ires.r6[i]),
                -- denominators
                math_abs(zu[i]) * math_abs(dxu[i]) + math_abs(xu[i]) * math_abs(dzu[i]),
                math_abs(res.r6[i]),
                (math_abs(zu[i]) + math_abs(xu[i])) * inf_norm_delta)
        end
    end

    return omega_1 + omega_2
end
