-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/iterate.cc and iterate.h, HiGHS 1.16.0. MIT licence.
--
-- Iterate manages the IPM iterate consisting of primal variables x[n+m],
-- xl[n+m], xu[n+m] and dual variables y[m], zl[n+m], zu[n+m], where m, n are
-- the # rows and structural columns of the model.
--
-- Each x[j] is in one of three "states":
--
-- "fixed":     The variable is not moved by the IPM. The IPM works as if b was
--              reduced by x[j]*AI[:,j] and column j of AI would not be present.
-- "free":      The variable is treated by the IPM as if lb[j] and ub[j] would
--              be infinite, regardless of their actual values.
-- "barrier":   The variable has at least one finite bound and a barrier term is
--              added by the IPM.
--
-- Calling conventions of this file: x(), x(j) etc. return the vector or an
-- entry; make_fixed(j) and make_fixed(j, value); the tolerances' getters and
-- setters by the number of arguments; H.Ipx.Iterate.State.fixed, .free,
-- .barrier (enum class State); the pointers of Update may be nil;
-- pres, dres = it:ResidualsFromDropping(). Assertions are dropped.
-- Needs model, sparse_matrix and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local abs, sqrt, huge = math.abs, math.sqrt, math.huge
local INFINITY = huge
local vecNew, vecCopy = H.vecNew, H.vecCopy
local isfinite, max, min = Ipx.isfinite, Ipx.max, Ipx.min

local Iterate = {}
Iterate.__index = Iterate
Ipx.Iterate = Iterate

-- enum class State { fixed, free, barrier };
local State = { fixed = 0, free = 1, barrier = 2 }
Iterate.State = State

-- enum class StateDetail
local BARRIER_LB, BARRIER_UB, BARRIER_BOXED, FREE, FIXED, IMPLIED_LB, IMPLIED_UB, IMPLIED_EQ = 0, 1, 2, 3, 4, 5,
    6, 7
Iterate.StateDetail = {
    BARRIER_LB = 0, BARRIER_UB = 1, BARRIER_BOXED = 2, FREE = 3, FIXED = 4, IMPLIED_LB = 5,
    IMPLIED_UB = 6, IMPLIED_EQ = 7,
}

-- A (primal or dual) variable that is required to be positive in the IPM is
-- not moved closer to zero than kBarrierMin.
local kBarrierMin = 1e-30
Iterate.kBarrierMin = kBarrierMin

-- Constructs an Iterate object associated with a model. @model must be
-- valid as long as the object is used; no data is copied. The constructor
-- initializes variables and states to be consistent with finite/infinite
-- bounds in the model.
function Iterate.new(model)
    local m = model:rows()
    local n = model:cols()
    local lb = model:lb()
    local ub = model:ub()
    local self = setmetatable({
        model_ = model,
        x_ = vecNew(n + m, 0.0),
        xl_ = vecNew(n + m, 0.0),
        xu_ = vecNew(n + m, 0.0),
        y_ = vecNew(m, 0.0),
        zl_ = vecNew(n + m, 0.0),
        zu_ = vecNew(n + m, 0.0),
        variable_state_ = vecNew(n + m, 0),
        -- The mutable quantities have a defined value if evaluated_ is true.
        -- They are computed by Evaluate(), which is called by any method that
        -- accesses any of these quantities.
        rb_ = vecNew(m, 0.0),
        rl_ = vecNew(n + m, 0.0),
        ru_ = vecNew(n + m, 0.0),
        rc_ = vecNew(n + m, 0.0),
        pobjective_ = 0.0,
        dobjective_ = 0.0,
        presidual_ = 0.0,
        dresidual_ = 0.0,
        offset_ = 0.0,
        complementarity_ = 0.0,
        mu_ = 0.0,
        mu_min_ = 0.0,
        mu_max_ = 0.0,
        evaluated_ = false,
        postprocessed_ = false,
        feasibility_tol_ = 1e-6,
        optimality_tol_ = 1e-8,
        start_crossover_tol_ = -1.0,
        bounds_measure_ = 0.0,
        costs_measure_ = 0.0,
    }, Iterate)
    local xl_, xu_, zl_, zu_, variable_state_ = self.xl_, self.xu_, self.zl_, self.zu_, self.variable_state_

    for j = 0, n + m - 1 do
        if isfinite(lb[j]) and isfinite(ub[j]) then
            variable_state_[j] = BARRIER_BOXED
            xl_[j] = 1.0
            xu_[j] = 1.0
            zl_[j] = 1.0
            zu_[j] = 1.0
        elseif isfinite(lb[j]) then
            variable_state_[j] = BARRIER_LB
            xl_[j] = 1.0
            xu_[j] = INFINITY
            zl_[j] = 1.0
            zu_[j] = 0.0
        elseif isfinite(ub[j]) then
            variable_state_[j] = BARRIER_UB
            xl_[j] = INFINITY
            xu_[j] = 1.0
            zl_[j] = 0.0
            zu_[j] = 1.0
        else
            variable_state_[j] = FREE
            xl_[j] = INFINITY
            xu_[j] = INFINITY
            zl_[j] = 0.0
            zu_[j] = 0.0
        end
    end
    self.bounds_measure_ = 1.0 + model:norm_bounds()
    self.costs_measure_ = 1.0 + model:norm_c()
    return self
end

-- Copies the given values into the Iterate object and sets the state of
-- each variable to
-- - free     if the variable has no finite bound in the model,
-- - barrier  otherwise.
function Iterate:Initialize(x, xl, xu, y, zl, zu)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local lb = self.model_:lb()
    local ub = self.model_:ub()
    -- (copied in place, as the valarray assignment does)
    local function assign(dst, src)
        for i = 0, src.n - 1 do dst[i] = src[i] end
        dst.n = src.n
    end
    assign(self.x_, x)
    assign(self.xl_, xl)
    assign(self.xu_, xu)
    assign(self.y_, y)
    assign(self.zl_, zl)
    assign(self.zu_, zu)

    -- Set variable statuses.
    local variable_state_ = self.variable_state_
    for j = 0, n + m - 1 do
        if lb[j] == ub[j] then
            variable_state_[j] = BARRIER_BOXED
        elseif isfinite(lb[j]) and isfinite(ub[j]) then
            variable_state_[j] = BARRIER_BOXED
        elseif isfinite(lb[j]) then
            variable_state_[j] = BARRIER_LB
        elseif isfinite(ub[j]) then
            variable_state_[j] = BARRIER_UB
        else
            variable_state_[j] = FREE
        end
    end
    self.evaluated_ = false
    self.postprocessed_ = false
end

-- Returns the state of variable j.
function Iterate:StateOf(j)
    local s = self.variable_state_[j]
    if s == FIXED then return State.fixed end
    if s == FREE or s == IMPLIED_LB or s == IMPLIED_UB or s == IMPLIED_EQ then return State.free end
    return State.barrier
end

-- Returns true if a barrier term exists for the lower or upper bound.
function Iterate:has_barrier_lb(j)
    local s = self.variable_state_[j]
    return s == BARRIER_LB or s == BARRIER_BOXED
end

function Iterate:has_barrier_ub(j)
    local s = self.variable_state_[j]
    return s == BARRIER_UB or s == BARRIER_BOXED
end

-- Returns true if variable j is "implied", i.e. StateOf(j)==State::free
-- but the variable has at least one finite bound in the model.
function Iterate:is_implied(j)
    local s = self.variable_state_[j]
    return s == IMPLIED_LB or s == IMPLIED_UB or s == IMPLIED_EQ
end

-- Adds sp*[dx;dxl;dxu] to the primal iterate and sd*[dy;dzl;dzu] to the
-- dual iterate (restrictions see below). Each of the pointer arguments can
-- be NULL, in which case its entries are assumed to be 0.0.
-- - x[j] is updated only if StateOf(j) != State::fixed.
-- - xl[j] and zl[j] are updated only if has_barrier_lb(j). The update to
--                   each of xl[j] and zl[j] is truncated such that
--                   xl[j] >= kBarrierMin and zl[j] >= kBarrierMin.
-- - xu[j] and zu[j] are updated only if has_barrier_ub(j). The update to
--                   each of xu[j] and zu[j] is truncated such that
--                   xu[j] >= kBarrierMin and zu[j] >= kBarrierMin.
-- If a variable is not updated, then the entry in the step direction is not
-- accessed.
function Iterate:Update(sp, dx, dxl, dxu, sd, dy, dzl, dzu)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local variable_state_ = self.variable_state_

    if dx then
        local x_ = self.x_
        for j = 0, n + m - 1 do
            if variable_state_[j] ~= FIXED then x_[j] = x_[j] + sp * dx[j] end
        end
    end
    if dxl then
        local xl_ = self.xl_
        for j = 0, n + m - 1 do
            local s = variable_state_[j]
            if s == BARRIER_LB or s == BARRIER_BOXED then
                xl_[j] = xl_[j] + sp * dxl[j]
                xl_[j] = max(xl_[j], kBarrierMin)
            end
        end
    end
    if dxu then
        local xu_ = self.xu_
        for j = 0, n + m - 1 do
            local s = variable_state_[j]
            if s == BARRIER_UB or s == BARRIER_BOXED then
                xu_[j] = xu_[j] + sp * dxu[j]
                xu_[j] = max(xu_[j], kBarrierMin)
            end
        end
    end
    if dy then
        local y_ = self.y_
        for i = 0, m - 1 do y_[i] = y_[i] + sd * dy[i] end
    end
    if dzl then
        local zl_ = self.zl_
        for j = 0, n + m - 1 do
            local s = variable_state_[j]
            if s == BARRIER_LB or s == BARRIER_BOXED then
                zl_[j] = zl_[j] + sd * dzl[j]
                zl_[j] = max(zl_[j], kBarrierMin)
            end
        end
    end
    if dzu then
        local zu_ = self.zu_
        for j = 0, n + m - 1 do
            local s = variable_state_[j]
            if s == BARRIER_UB or s == BARRIER_BOXED then
                zu_[j] = zu_[j] + sd * dzu[j]
                zu_[j] = max(zu_[j], kBarrierMin)
            end
        end
    end
    self.evaluated_ = false
end

function Iterate:model() return self.model_ end
function Iterate:x(j) if j == nil then return self.x_ end return self.x_[j] end
function Iterate:xl(j) if j == nil then return self.xl_ end return self.xl_[j] end
function Iterate:xu(j) if j == nil then return self.xu_ end return self.xu_[j] end
function Iterate:y(j) if j == nil then return self.y_ end return self.y_[j] end
function Iterate:zl(j) if j == nil then return self.zl_ end return self.zl_[j] end
function Iterate:zu(j) if j == nil then return self.zu_ end return self.zu_[j] end

-- Returns references to the residual vectors
-- rb = b-AI*x,
-- rl = lb-x+xl,
-- ru = ub-x-xu,
-- rc = c-AI'y-zl+zu.
function Iterate:rb() self:Evaluate() return self.rb_ end
function Iterate:rl() self:Evaluate() return self.rl_ end
function Iterate:ru() self:Evaluate() return self.ru_ end
function Iterate:rc() self:Evaluate() return self.rc_ end

-- Changes state of variable j to fixed and sets xl[j]=xu[j]=zl[j]=zu[j]=0.
-- If @value is given, sets x[j]=@value.
function Iterate:make_fixed(j, value)
    if value ~= nil then self.x_[j] = value end
    self.xl_[j] = 0.0
    self.xu_[j] = 0.0
    self.zl_[j] = 0.0
    self.zu_[j] = 0.0
    self.variable_state_[j] = FIXED
    self.evaluated_ = false
end

-- Changes the state of variable j to free.
function Iterate:make_implied_lb(j)
    self.xl_[j] = INFINITY
    self.xu_[j] = INFINITY
    self.variable_state_[j] = IMPLIED_LB
    self.evaluated_ = false
end

function Iterate:make_implied_ub(j)
    self.xl_[j] = INFINITY
    self.xu_[j] = INFINITY
    self.variable_state_[j] = IMPLIED_UB
    self.evaluated_ = false
end

function Iterate:make_implied_eq(j)
    self.xl_[j] = INFINITY
    self.xu_[j] = INFINITY
    self.zl_[j] = 0.0
    self.zu_[j] = 0.0
    self.variable_state_[j] = IMPLIED_EQ
    self.evaluated_ = false
end

-- Returns the IPM scaling factor for variable j, which is
-- 0                                 if StateOf(j)==State::fixed,
-- inf                               if StateOf(j)==State::free,
-- 1.0/sqrt(zl[j]/xl[j]+zu[j]/xu[j]) if StateOf(j)==State::barrier.
function Iterate:ScalingFactor(j)
    local state = self:StateOf(j)
    if state == State.fixed then return 0.0 end
    if state == State.free then return INFINITY end
    local g = self.zl_[j] / self.xl_[j] + self.zu_[j] / self.xu_[j]
    local d = 1.0 / sqrt(g)
    return d
end

-- Returns the primal/dual objective value in the LP that is currently
-- being solved (after fixing and implying variables).
function Iterate:pobjective() self:Evaluate() return self.pobjective_ end
function Iterate:dobjective() self:Evaluate() return self.dobjective_ end

-- Returns the primal/dual objective value obtained after postprocessing.
function Iterate:pobjective_after_postproc()
    self:Evaluate()
    return self.pobjective_ + self.offset_
end

function Iterate:dobjective_after_postproc()
    self:Evaluate()
    return self.dobjective_ + self.offset_
end

-- Returns the infinity norm of [rb;rl;ru] and rc.
function Iterate:presidual() self:Evaluate() return self.presidual_ end
function Iterate:dresidual() self:Evaluate() return self.dresidual_ end

function Iterate:complementarity() self:Evaluate() return self.complementarity_ end
function Iterate:mu() self:Evaluate() return self.mu_ end
function Iterate:mu_min() self:Evaluate() return self.mu_min_ end
function Iterate:mu_max() self:Evaluate() return self.mu_max_ end

-- Returns true if the relative primal and dual residuals are <=
-- feasibility_tol().
function Iterate:feasible()
    self:Evaluate()
    local primal_feasible = self.presidual_ <= self.feasibility_tol_ * self.bounds_measure_
    local dual_feasible = self.dresidual_ <= self.feasibility_tol_ * self.costs_measure_
    return primal_feasible and dual_feasible
end

-- Returns true if the relative objective gap is <= optimality_tol().
function Iterate:optimal()
    self:Evaluate()
    local pobj = self:pobjective_after_postproc()
    local dobj = self:dobjective_after_postproc()
    local ave_obj = 0.5 * (pobj + dobj - 2 * self.offset_)
    local gap = pobj - dobj
    local abs_gap = abs(gap)
    local obj_measure = 1.0 + abs(ave_obj)
    return abs_gap <= self.optimality_tol_ * obj_measure
end

-- Returns true if the iterate satisfies the IPM termination
-- criterion.
function Iterate:term_crit_reached()
    if self:feasible() and self:optimal() then
        if self.start_crossover_tol_ <= 0.0 then return true end
        local pres, dres = self:ResidualsFromDropping()
        if pres <= self.start_crossover_tol_ * (1.0 + self.model_:norm_bounds()) and
            dres <= self.start_crossover_tol_ * (1.0 + self.model_:norm_c()) then
            return true
        end
    end
    return false
end

function Iterate:feasibility_tol(new_tol)
    if new_tol == nil then return self.feasibility_tol_ end
    self.feasibility_tol_ = new_tol
end

function Iterate:optimality_tol(new_tol)
    if new_tol == nil then return self.optimality_tol_ end
    self.optimality_tol_ = new_tol
end

function Iterate:start_crossover_tol(new_tol)
    if new_tol == nil then return self.start_crossover_tol_ end
    self.start_crossover_tol_ = new_tol
end

-- Substitutes x[j], xl[j], xu[j], zl[j] and zu[j] for fixed and implied
-- variables as defined by their state. After Postprocess() the object is
-- invalid for use as an IPM iterate.
function Iterate:Postprocess()
    local model_ = self.model_
    local m = model_:rows()
    local n = model_:cols()
    local c = model_:c()
    local lb = model_:lb()
    local ub = model_:ub()
    local AI = model_:AI()
    local x_, xl_, xu_, y_, zl_, zu_ = self.x_, self.xl_, self.xu_, self.y_, self.zl_, self.zu_
    local variable_state_ = self.variable_state_

    -- For fixed variables compute xl[j] and xu[j] from x[j]. If the lower and
    -- upper bound are equal, set zl[j] or zu[j] such that the variable is dual
    -- feasible. Otherwise leave them zero.
    for j = 0, n + m - 1 do
        if variable_state_[j] == FIXED then
            xl_[j] = x_[j] - lb[j]
            xu_[j] = ub[j] - x_[j]
            if lb[j] == ub[j] then
                local z = c[j] - Ipx.DotColumn(AI, j, y_)
                if z >= 0.0 then
                    zl_[j] = z
                else
                    zu_[j] = -z
                end
            end
        end
    end
    -- For implied variables set x[j] to the bound at which it was implied and
    -- compute zl[j] or zu[j]. If the variable was implied at both bounds,
    -- choose between zl and zu depending on sign.
    for j = 0, n + m - 1 do
        if self:is_implied(j) then
            local z = c[j] - Ipx.DotColumn(AI, j, y_)
            local s = variable_state_[j]
            if s == IMPLIED_EQ then
                if z >= 0.0 then
                    zl_[j] = z
                    zu_[j] = 0.0
                else
                    zl_[j] = 0.0
                    zu_[j] = -z
                end
                x_[j] = lb[j]
            elseif s == IMPLIED_LB then
                zl_[j] = z
                zu_[j] = 0.0
                x_[j] = lb[j]
            elseif s == IMPLIED_UB then
                zl_[j] = 0.0
                zu_[j] = -z
                x_[j] = ub[j]
            end
            xl_[j] = x_[j] - lb[j]
            xu_[j] = ub[j] - x_[j]
        end
    end
    self.postprocessed_ = true
    self.evaluated_ = false
end

-- Calls Model::EvaluateInteriorSolution().
function Iterate:EvaluatePostsolved(info)
    self.model_:EvaluateInteriorSolution(self.x_, self.xl_, self.xu_, self.y_, self.zl_, self.zu_, info)
end

-- Copies y and constructs x and z from the iterate such that
-- x[j]==lb[j] || x[j]==ub[j] || z[j]==0.0 is true for each j.
-- The method can only be called after Postprocess().
function Iterate:DropToComplementarity(x, y, z)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local lb = self.model_:lb()
    local ub = self.model_:ub()
    local x_, xl_, xu_, y_, zl_, zu_ = self.x_, self.xl_, self.xu_, self.y_, self.zl_, self.zu_

    for i = 0, y_.n - 1 do y[i] = y_[i] end
    y.n = y_.n
    for j = 0, n + m - 1 do
        local xlj = xl_[j]
        local xuj = xu_[j]
        local zlj = zl_[j]
        local zuj = zu_[j]
        local xj = x_[j]
        xj = max(xj, lb[j])
        xj = min(xj, ub[j])

        if lb[j] == ub[j] then
            -- fixed variable
            x[j] = lb[j]
            z[j] = zlj - zuj
        elseif isfinite(lb[j]) and isfinite(ub[j]) then
            -- boxed variable
            if zlj * xuj >= zuj * xlj then
                -- either active at lower bound or inactive
                if zlj >= xlj then
                    x[j] = lb[j]
                    z[j] = max(0.0, zlj - zuj)
                else
                    x[j] = xj
                    z[j] = 0.0
                end
            else
                -- either active at upper bound or inactive
                if zuj >= xuj then
                    x[j] = ub[j]
                    z[j] = min(0.0, zlj - zuj)
                else
                    x[j] = xj
                    z[j] = 0.0
                end
            end
        elseif isfinite(lb[j]) then
            -- lower bound only
            if zlj >= xlj then
                x[j] = lb[j]
                z[j] = max(0.0, zlj - zuj)
            else
                x[j] = xj
                z[j] = 0.0
            end
        elseif isfinite(ub[j]) then
            -- upper bound only
            if zuj >= xuj then
                x[j] = ub[j]
                z[j] = min(0.0, zlj - zuj)
            else
                x[j] = xj
                z[j] = 0.0
            end
        else
            -- free variable
            x[j] = xj
            z[j] = 0.0
        end
    end
end

-- Computes the maximum primal and dual residual that results from dropping
-- a barrier variable. Dropping means to set either x[j] to a bound or zl[j]
-- and zu[j] to zero, where the decision is made by the ratios or primal to
-- dual variables. Returns pres, dres.
function Iterate:ResidualsFromDropping()
    local m = self.model_:rows()
    local n = self.model_:cols()
    local AI = self.model_:AI()
    local AIp, AIx = AI.colptr_, AI.values_
    local lb = self.model_:lb()
    local ub = self.model_:ub()
    local x_, xl_, xu_, zl_, zu_ = self.x_, self.xl_, self.xu_, self.zl_, self.zu_
    local variable_state_ = self.variable_state_
    local presmax = 0.0
    local dresmax = 0.0

    for j = 0, n + m - 1 do
        local xdrop = 0.0 -- xnew = xold - xdrop
        local zdrop = 0.0
        local s = variable_state_[j]
        if s == BARRIER_LB then
            if zl_[j] >= xl_[j] then
                xdrop = x_[j] - lb[j] -- active at lower bound
            else
                zdrop = zl_[j] - zu_[j] -- inactive
            end
        elseif s == BARRIER_UB then
            if zu_[j] >= xu_[j] then
                xdrop = x_[j] - ub[j] -- active at upper bound
            else
                zdrop = zl_[j] - zu_[j] -- inactive
            end
        elseif s == BARRIER_BOXED then
            if zl_[j] / xl_[j] >= zu_[j] / xu_[j] then
                if zl_[j] >= xl_[j] then
                    xdrop = x_[j] - lb[j] -- active at lower bound
                else
                    zdrop = zl_[j] - zu_[j] -- inactive
                end
            else
                if zu_[j] >= xu_[j] then
                    xdrop = x_[j] - ub[j] -- active at upper bound
                else
                    zdrop = zl_[j] - zu_[j] -- inactive
                end
            end
        end
        local amax = 0.0
        for p = AIp[j], AIp[j + 1] - 1 do amax = max(amax, abs(AIx[p])) end
        presmax = max(presmax, abs(xdrop) * amax)
        dresmax = max(dresmax, abs(zdrop))
    end
    return presmax, dresmax
end

function Iterate:Evaluate()
    if not self.evaluated_ then
        self:ComputeResiduals()
        self:ComputeObjectives()
        self:ComputeComplementarity()
        self.evaluated_ = true
    end
end

function Iterate:ComputeResiduals()
    local model_ = self.model_
    local m = model_:rows()
    local n = model_:cols()
    local lb = model_:lb()
    local ub = model_:ub()
    local AI = model_:AI()
    local x_, xl_, xu_, zl_, zu_ = self.x_, self.xl_, self.xu_, self.zl_, self.zu_
    local variable_state_ = self.variable_state_

    -- Primal residual: rb = b-AI*x.
    -- (in place: a reference to a residual vector stays valid, as in C++)
    local b, rb_ = model_:b(), self.rb_
    for i = 0, b.n - 1 do rb_[i] = b[i] end
    rb_.n = b.n
    Ipx.MultiplyAdd(AI, x_, -1.0, rb_, "N")

    -- Dual residual: rc = c-AI'y-zl+zu. If the iterate has not been
    -- postprocessed, then the dual residual for fixed variables is zero
    -- because these variables are treated as non-existent by the IPM.
    local c = model_:c()
    local rc_ = self.rc_
    for j = 0, c.n - 1 do rc_[j] = c[j] - zl_[j] + zu_[j] end
    rc_.n = c.n
    Ipx.MultiplyAdd(AI, self.y_, -1.0, rc_, "T")
    if not self.postprocessed_ then
        for j = 0, n + m - 1 do
            if variable_state_[j] == FIXED then rc_[j] = 0.0 end
        end
    end

    -- Bound residuals: rl = lb-x+xl and ru = ub-x-xu. If a variable has no
    -- lower or upper bound, then the corresponding bound residual is zero.
    -- Also, if the variable is implied (i.e. treated as free by the IPM) or
    -- fixed (i.e. treated as non-existent by the IPM), the bound residual is
    -- zero.
    local rl_, ru_ = self.rl_, self.ru_
    for j = 0, n + m - 1 do
        rl_[j] = self:has_barrier_lb(j) and lb[j] - x_[j] + xl_[j] or 0.0
        ru_[j] = self:has_barrier_ub(j) and ub[j] - x_[j] - xu_[j] or 0.0
    end

    self.presidual_ = Ipx.Infnorm(rb_)
    self.dresidual_ = Ipx.Infnorm(rc_)
    self.presidual_ = max(self.presidual_, Ipx.Infnorm(rl_))
    self.presidual_ = max(self.presidual_, Ipx.Infnorm(ru_))
end

function Iterate:ComputeObjectives()
    local model_ = self.model_
    local m = model_:rows()
    local n = model_:cols()
    local b = model_:b()
    local c = model_:c()
    local lb = model_:lb()
    local ub = model_:ub()
    local AI = model_:AI()
    local x_, y_, zl_, zu_ = self.x_, self.y_, self.zl_, self.zu_
    local variable_state_ = self.variable_state_

    if self.postprocessed_ then
        -- Compute objective values as defined for the LP model.
        self.offset_ = 0.0
        local pobjective_ = model_:offset() + Ipx.Dot(c, x_)
        local dobjective_ = model_:offset() + Ipx.Dot(b, y_)
        for j = 0, n + m - 1 do
            if isfinite(lb[j]) then dobjective_ = dobjective_ + lb[j] * zl_[j] end
            if isfinite(ub[j]) then dobjective_ = dobjective_ - ub[j] * zu_[j] end
        end
        self.pobjective_, self.dobjective_ = pobjective_, dobjective_
    else
        -- Compute objective values for the LP that is solved at the very moment
        -- (after fixing and implying variables). The offset is such that
        -- pobjective_ + offset_ is the primal objective after postprocessing.
        local offset_ = 0.0
        local pobjective_ = model_:offset()
        for j = 0, n + m - 1 do
            if variable_state_[j] ~= FIXED then
                pobjective_ = pobjective_ + c[j] * x_[j]
            else
                offset_ = offset_ + c[j] * x_[j]
            end
            if self:is_implied(j) then
                -- At the moment, we are solving an LP with the cost coefficient
                -- for variable j decreased by zl[j]-zu[j].
                pobjective_ = pobjective_ - (zl_[j] - zu_[j]) * x_[j]
                offset_ = offset_ + (zl_[j] - zu_[j]) * x_[j]
            end
        end
        local dobjective_ = model_:offset() + Ipx.Dot(b, y_)
        for j = 0, n + m - 1 do
            if self:has_barrier_lb(j) then dobjective_ = dobjective_ + lb[j] * zl_[j] end
            if self:has_barrier_ub(j) then dobjective_ = dobjective_ - ub[j] * zu_[j] end
            if variable_state_[j] == FIXED then
                -- At the moment, we are solving the LP without variable j,
                -- but with the RHS decreased by AI[:,j]*x[j].
                dobjective_ = dobjective_ - x_[j] * Ipx.DotColumn(AI, j, y_)
            end
        end
        self.offset_, self.pobjective_, self.dobjective_ = offset_, pobjective_, dobjective_
    end
end

function Iterate:ComputeComplementarity()
    local m = self.model_:rows()
    local n = self.model_:cols()
    local xl_, xu_, zl_, zu_ = self.xl_, self.xu_, self.zl_, self.zu_

    local complementarity_ = 0.0
    local mu_min_ = INFINITY
    local mu_max_ = 0.0
    local num_finite = 0
    for j = 0, n + m - 1 do
        if self:has_barrier_lb(j) then
            complementarity_ = complementarity_ + xl_[j] * zl_[j]
            mu_min_ = min(mu_min_, xl_[j] * zl_[j])
            mu_max_ = max(mu_max_, xl_[j] * zl_[j])
            num_finite = num_finite + 1
        end
    end
    for j = 0, n + m - 1 do
        if self:has_barrier_ub(j) then
            complementarity_ = complementarity_ + xu_[j] * zu_[j]
            mu_min_ = min(mu_min_, xu_[j] * zu_[j])
            mu_max_ = max(mu_max_, xu_[j] * zu_[j])
            num_finite = num_finite + 1
        end
    end
    self.complementarity_ = complementarity_
    if num_finite > 0 then
        self.mu_ = complementarity_ / num_finite
        self.mu_min_, self.mu_max_ = mu_min_, mu_max_
    else
        self.mu_, self.mu_min_ = 0.0, 0.0
        self.mu_max_ = mu_max_
    end
end
