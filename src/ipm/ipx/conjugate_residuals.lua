-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/conjugate_residuals.cc and conjugate_residuals.h, HiGHS 1.16.0. MIT licence.
--
-- Implementation of the (preconditioned) Conjugate Residuals (CR) method for
-- symmetric positive definite linear systems. Without preconditioning, the
-- method is implemented as in [1, Algorithm 6.20]. The implementation with
-- preconditioning is described in [2, Section 6.3].
--
-- [1] Y. Saad, "Iterative Methods for Sparse Linear Systems", 2nd (2003)
-- [2] L. Schork, "Basis Preconditioning in Interior Point Methods", PhD thesis
--     (2018)
--
-- The two overloads of Solve are told apart by their second argument (an
-- operator, which has a metatable, or the right-hand side vector):
--   cr:Solve(C, rhs, tol, resscale, maxiter, lhs)
--   cr:Solve(C, P, rhs, tol, resscale, maxiter, lhs)
-- resscale may be nil. The debug output is dropped.
-- Needs control, linear_operator, timer and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable, getmetatable = setmetatable, getmetatable
local abs = math.abs
local vecNew = H.vecNew
local max, isfinite = Ipx.max, Ipx.isfinite

local ConjugateResiduals = {}
ConjugateResiduals.__index = ConjugateResiduals
Ipx.ConjugateResiduals = ConjugateResiduals

-- Constructs a ConjugateReisdual object. The object does not have any
-- memory allocated between calls to Solve().
-- @control for InterruptCheck() and Debug(). No parameters are accessed.
function ConjugateResiduals.new(control)
    return setmetatable({ control_ = control, errflag_ = 0, iter_ = 0, time_ = 0.0 }, ConjugateResiduals)
end

local function copy(dst, src)
    for i = 0, src.n - 1 do dst[i] = src[i] end
end

local function resnormOf(resscale, residual, m)
    local resnorm = 0.0
    if resscale then
        for i = 0, m - 1 do resnorm = max(resnorm, abs(resscale[i] * residual[i])) end
    else
        resnorm = Ipx.Infnorm(residual)
    end
    return resnorm
end

-- Solves C*lhs = rhs. @lhs has initial iterate on entry, solution on
-- return. The method terminates when reaching the accuracy criterion
--
--   Infnorm(residual) <= tol               (if resscale == NULL), or
--   Infnorm(resscale.*residual) <= tol     (if resscale != NULL).
--
-- The method also stops after @maxiter iterations. If @maxiter < 0, a
-- maximum of @rhs.size()+100 iterations is performed.
--
-- If the @P argument is given, it is used as preconditioner (which
-- approximates inverse(C)) and must be symmetric positive definite.
function ConjugateResiduals:Solve(C, a2, a3, a4, a5, a6, a7)
    if getmetatable(a2) then return self:SolvePreconditioned(C, a2, a3, a4, a5, a6, a7) end
    local rhs, tol, resscale, maxiter, lhs = a2, a3, a4, a5, a6
    local control_ = self.control_
    local m = rhs.n
    local residual = vecNew(m, 0.0) -- rhs - C*lhs
    local step = vecNew(m, 0.0) -- update to lhs
    local Cresidual = vecNew(m, 0.0) -- C * residual
    local Cstep = vecNew(m, 0.0) -- C * step
    local cdot = 0.0 -- dot product from C.Apply
    local timer = Ipx.Timer.new()

    self.errflag_ = 0
    self.iter_ = 0
    self.time_ = 0.0
    if maxiter < 0 then maxiter = m + 100 end

    -- Initialize residual, step and Cstep.
    if Ipx.Infnorm(lhs) == 0.0 then
        copy(residual, rhs) -- saves a matrix-vector op
    else
        C:Apply(lhs, residual, false)
        for i = 0, m - 1 do residual[i] = rhs[i] - residual[i] end
    end
    cdot = C:Apply(residual, Cresidual, true)
    copy(step, residual)
    copy(Cstep, Cresidual)

    while true do
        -- Termination check.
        local resnorm = resnormOf(resscale, residual, m)
        if resnorm <= tol then break end
        if self.iter_ == maxiter then
            -- (debug output: CR method not converged)
            self.errflag_ = H.IPX_ERROR_cr_iter_limit
            break
        end
        if cdot <= 0.0 then
            self.errflag_ = H.IPX_ERROR_cr_matrix_not_posdef
            break
        end

        -- Update lhs, residual and Cresidual.
        local denom = Ipx.Dot(Cstep, Cstep)
        local alpha = cdot / denom
        if not isfinite(alpha) then
            self.errflag_ = H.IPX_ERROR_cr_inf_or_nan
            break
        end
        for i = 0, m - 1 do
            lhs[i] = lhs[i] + alpha * step[i]
            residual[i] = residual[i] - alpha * Cstep[i]
        end
        local cdotnew = C:Apply(residual, Cresidual, true)

        -- Update step and Cstep.
        local beta = cdotnew / cdot
        for i = 0, m - 1 do
            step[i] = residual[i] + beta * step[i]
            Cstep[i] = Cresidual[i] + beta * Cstep[i]
        end
        cdot = cdotnew

        self.iter_ = self.iter_ + 1
        self.errflag_ = control_:InterruptCheck()
        if self.errflag_ ~= 0 then break end
    end
    self.time_ = timer:Elapsed()
end

function ConjugateResiduals:SolvePreconditioned(C, P, rhs, tol, resscale, maxiter, lhs)
    local control_ = self.control_
    local m = rhs.n
    local residual = vecNew(m, 0.0) -- rhs - C*lhs
    local sresidual = vecNew(m, 0.0) -- preconditioned residual
    local step = vecNew(m, 0.0) -- update to lhs
    local Csresidual = vecNew(m, 0.0) -- C * sresidual
    local Cstep = vecNew(m, 0.0) -- C * step
    local cdot = 0.0 -- dot product from C.Apply
    local timer = Ipx.Timer.new()

    -- resnorm_precond_system = residual' * P * residual.
    -- This quantity is minimized by the preconditioned CR method over a Krylov
    -- subspace. Hence (in theory) must decrease strictly monotonically. If it
    -- does not, then the method stagnated due to round-off errors.
    local resnorm_precond_system = 0.0

    self.errflag_ = 0
    self.iter_ = 0
    self.time_ = 0.0
    if maxiter < 0 then maxiter = m + 100 end

    -- Initialize residual, sresidual, step and Cstep.
    if Ipx.Infnorm(lhs) == 0.0 then
        copy(residual, rhs) -- saves a matrix-vector op
    else
        C:Apply(lhs, residual, false)
        for i = 0, m - 1 do residual[i] = rhs[i] - residual[i] end
    end
    resnorm_precond_system = P:Apply(residual, sresidual, true)
    cdot = C:Apply(sresidual, Csresidual, true)
    copy(step, sresidual)
    copy(Cstep, Csresidual)

    while true do
        -- Termination check.
        local resnorm = resnormOf(resscale, residual, m)
        if resnorm <= tol then break end
        if self.iter_ == maxiter then
            -- (debug output: PCR method not converged)
            self.errflag_ = H.IPX_ERROR_cr_iter_limit
            break
        end
        if cdot <= 0.0 then
            -- (debug output: matrix in PCR method not posdef)
            self.errflag_ = H.IPX_ERROR_cr_matrix_not_posdef
            break
        end

        -- Update lhs, residual, sresidual and Csresidual.
        local cdotnew
        do
            -- Uses Csresidual as storage for preconditioned Cstep.
            local precond_Cstep = Csresidual
            local pdot = P:Apply(Cstep, precond_Cstep, true)
            if pdot <= 0.0 then
                self.errflag_ = H.IPX_ERROR_cr_precond_not_posdef
                break
            end
            local alpha = cdot / pdot
            if not isfinite(alpha) then
                self.errflag_ = H.IPX_ERROR_cr_inf_or_nan
                break
            end
            for i = 0, m - 1 do
                lhs[i] = lhs[i] + alpha * step[i]
                residual[i] = residual[i] - alpha * Cstep[i]
                sresidual[i] = sresidual[i] - alpha * precond_Cstep[i]
            end
            cdotnew = C:Apply(sresidual, Csresidual, true)
            -- Now Csresidual is restored and alias goes out of scope.
        end

        -- Update step and Cstep.
        local beta = cdotnew / cdot
        for i = 0, m - 1 do
            step[i] = sresidual[i] + beta * step[i]
            Cstep[i] = Csresidual[i] + beta * Cstep[i]
        end
        cdot = cdotnew

        self.iter_ = self.iter_ + 1
        if self.iter_ % 5 == 0 then
            -- We recompute the preconditioned residual from its definition
            -- all 5 iterations. Otherwise it happened that the preconditioned
            -- residual approached zero but the true residual stagnated. This
            -- was caused by the update to the preconditioned residual being not
            -- sufficiently accurate.
            -- As a second safeguard, we check that resnorm_precond_system
            -- decreased during the last 5 iterations.
            local rsdot = P:Apply(residual, sresidual, true)
            if rsdot >= resnorm_precond_system then
                -- (debug output: resnorm_precond_system old and new)
                self.errflag_ = H.IPX_ERROR_cr_no_progress
                break
            end
            resnorm_precond_system = rsdot
        end

        self.errflag_ = control_:InterruptCheck()
        if self.errflag_ ~= 0 then break end
    end
    self.time_ = timer:Elapsed()
end

-- Returns 0 if the last call to Solve() terminated successfully (i.e.
-- the system was solved to the required accuracy). Otherwise returns
-- IPX_ERROR_cr_iter_limit          if iteration limit was reached
-- IPX_ERROR_cr_matrix_not_posdef   if v'*C*v <= 0 for some vector v
-- IPX_ERROR_cr_precond_not_posdef  if v'*P*v <= 0 for some vector v
-- IPX_ERROR_cr_inf_or_nan          if overflow occurred
-- IPX_ERROR_cr_no_progress         if no progress due to round-off errors
-- IPX_ERROR_user_interrupt         if interrupted by user in control
-- IPX_ERROR_time_interrupt         if interrupted by time limit in control
function ConjugateResiduals:errflag() return self.errflag_ end

-- Returns the # iterations in the last call to Solve().
function ConjugateResiduals:iter() return self.iter_ end

-- Returns the runtime of the last call to Solve().
function ConjugateResiduals:time() return self.time_ end
