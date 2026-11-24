-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/Iterate.cpp and Iterate.h, HiGHS 1.16.0. MIT licence.
--
-- Hipo.NewtonDir.new(m, n) holds the Newton direction Delta(x,y,xl,xu,zl,zu);
-- dir:assign(other) is the C++ copy assignment (temp = delta).
-- Hipo.Residuals.new() holds r1 .. r6.
-- Hipo.Iterate.new(model, info, regul): the iterate of the ipm.
--
-- The pointers Rp and Rd into total_reg are the table (or nil) and an offset:
-- Rp[i] is it.Rp[i] (Rp always points at the start), Rd[i] is
-- it.Rd[it.Rd_offset + i].
-- stagnation(log_stream) writes nothing to the stream (no output in the port).
-- The member vectors are never replaced: an assignment (res.r1 = model.b())
-- copies into them.
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local kHighsInf = H.kHighsInf
local vec, vecNew, vecAssign, vecResize, vecCopy = H.vec, H.vecNew, H.vecAssign, H.vecResize, H.vecCopy
local math_abs, math_sqrt = math.abs, math.sqrt
local setmetatable = setmetatable

-- std::max and std::min, which differ from math.max and math.min when one argument is nan
local function math_max(a, b) if a < b then return b end return a end
local function math_min(a, b) if b < a then return b end return a end

-- to = from (std::vector copy assignment) into a table that others hold
local function vecSet(to, from)
    local n = from.n
    for i = 0, n - 1 do to[i] = from[i] end
    for i = n, to.n - 1 do to[i] = nil end
    to.n = n
end
Hipo.vecSet = vecSet

-- =========================================================================
-- NewtonDir
-- =========================================================================

local NewtonDir = {}
NewtonDir.__index = NewtonDir
Hipo.NewtonDir = NewtonDir

function NewtonDir.new(m, n)
    return setmetatable({
        x = vecNew(n, 0.0),
        y = vecNew(m, 0.0),
        xl = vecNew(n, 0.0),
        xu = vecNew(n, 0.0),
        zl = vecNew(n, 0.0),
        zu = vecNew(n, 0.0),
    }, NewtonDir)
end

function NewtonDir:clear()
    for _, v in ipairs({ self.x, self.y, self.xl, self.xu, self.zl, self.zu }) do
        for i = 0, v.n - 1 do v[i] = 0.0 end
    end
end

function NewtonDir:add(d)
    local vectorAdd = Hipo.vectorAdd
    vectorAdd(self.x, 1.0, d.x, 1.0)
    vectorAdd(self.y, 1.0, d.y, 1.0)
    vectorAdd(self.xl, 1.0, d.xl, 1.0)
    vectorAdd(self.xu, 1.0, d.xu, 1.0)
    vectorAdd(self.zl, 1.0, d.zl, 1.0)
    vectorAdd(self.zu, 1.0, d.zu, 1.0)
end

function NewtonDir:assign(d)
    vecSet(self.x, d.x)
    vecSet(self.y, d.y)
    vecSet(self.xl, d.xl)
    vecSet(self.xu, d.xu)
    vecSet(self.zl, d.zl)
    vecSet(self.zu, d.zu)
    return self
end

local Residuals = {}
Residuals.__index = Residuals
Hipo.Residuals = Residuals

function Residuals.new()
    return setmetatable({ r1 = vec(), r2 = vec(), r3 = vec(), r4 = vec(), r5 = vec(), r6 = vec() }, Residuals)
end

-- =========================================================================
-- Iterate
-- =========================================================================

local Iterate = {}
Iterate.__index = Iterate
Hipo.Iterate = Iterate

function Iterate.new(model_input, info_input, r)
    local self = setmetatable({
        model = model_input,
        info = info_input,
        data = Hipo.IpmData.new(),
        x = vec(),
        xl = vec(),
        xu = vec(),
        y = vec(),
        zl = vec(),
        zu = vec(),
        res = Residuals.new(),
        delta = NewtonDir.new(model_input:m(), model_input:n()),
        pobj = 0,
        dobj = 0,
        pinf = 0,
        dinf = 0,
        pdgap = 0,
        mu = 0,
        scaling = vec(),
        best_mu = 0,
        regul = r,
        total_reg = vec(),
        Rp = nil,
        Rd = nil,
        Rd_offset = 0,
        ires = Residuals.new(), -- residuals for iterative refinement

        -- statistics for stagnation
        bad_iter_ = 0,
        largest_dx_x_ = 0,
        largest_dy_y_ = 0,
        best_pinf_ = kHighsInf,
        best_dinf_ = kHighsInf,

        best_violation = kHighsInf,
        best_iter = -1,
        best_x = vec(),
        best_xl = vec(),
        best_xu = vec(),
        best_y = vec(),
        best_zl = vec(),
        best_zu = vec(),
    }, Iterate)
    self:clearIter()
    self:clearRes()
    self:clearIres()
    self.best_mu = 0
    return self
end

function Iterate:isNan()
    local isNanVector = Hipo.isNanVector
    return isNanVector(self.x) or isNanVector(self.xl) or isNanVector(self.xu) or isNanVector(self.y) or
        isNanVector(self.zl) or isNanVector(self.zu)
end
function Iterate:isInf()
    local isInfVector = Hipo.isInfVector
    return isInfVector(self.x) or isInfVector(self.xl) or isInfVector(self.xu) or isInfVector(self.y) or
        isInfVector(self.zl) or isInfVector(self.zu)
end
function Iterate:isResNan()
    local isNanVector, res = Hipo.isNanVector, self.res
    return isNanVector(res.r1) or isNanVector(res.r2) or isNanVector(res.r3) or isNanVector(res.r4) or
        isNanVector(res.r5) or isNanVector(res.r6)
end
function Iterate:isResInf()
    local isInfVector, res = Hipo.isInfVector, self.res
    return isInfVector(res.r1) or isInfVector(res.r2) or isInfVector(res.r3) or isInfVector(res.r4) or
        isInfVector(res.r5) or isInfVector(res.r6)
end
function Iterate:isDirNan(d)
    local isNanVector = Hipo.isNanVector
    return isNanVector(d.x) or isNanVector(d.xl) or isNanVector(d.xu) or isNanVector(d.y) or
        isNanVector(d.zl) or isNanVector(d.zu)
end
function Iterate:isDirInf(d)
    local isInfVector = Hipo.isInfVector
    return isInfVector(d.x) or isInfVector(d.xl) or isInfVector(d.xu) or isInfVector(d.y) or
        isInfVector(d.zl) or isInfVector(d.zu)
end

function Iterate:computeMu()
    local model = self.model
    local xl, xu, zl, zu = self.xl, self.xu, self.zl, self.zu
    local mu = 0.0
    local number_finite_bounds = 0
    for i = 0, model:n() - 1 do
        if model:hasLb(i) then
            mu = mu + xl[i] * zl[i]
            number_finite_bounds = number_finite_bounds + 1
        end
        if model:hasUb(i) then
            mu = mu + xu[i] * zu[i]
            number_finite_bounds = number_finite_bounds + 1
        end
    end
    mu = mu / number_finite_bounds
    self.mu = mu

    if self.best_mu > 0.0 then
        self.best_mu = math_min(self.best_mu, mu)
    else
        self.best_mu = mu
    end
end

function Iterate:computeScaling()
    local model = self.model
    local xl, xu, zl, zu = self.xl, self.xu, self.zl, self.zu
    local scaling = self.scaling
    vecAssign(scaling, model:n(), 0.0)

    for i = 0, model:n() - 1 do
        if model:hasLb(i) then scaling[i] = scaling[i] + zl[i] / xl[i] end
        if model:hasUb(i) then scaling[i] = scaling[i] + zu[i] / xu[i] end

        -- slow down the growth of theta
        if scaling[i] < 1e-12 then scaling[i] = math_sqrt(1e-12 * scaling[i]) end
    end

    -- compute extremes of theta
    local back = self.data:back()
    back.min_theta = kHighsInf
    back.max_theta = 0.0
    for i = 0, scaling.n - 1 do
        local d = scaling[i]
        if d ~= 0.0 then
            back.min_theta = math_min(back.min_theta, 1.0 / d)
            back.max_theta = math_max(back.max_theta, 1.0 / d)
        end
    end
end

function Iterate:products()
    local model = self.model
    local xl, xu, zl, zu, mu = self.xl, self.xu, self.zl, self.zu, self.mu
    local back = self.data:back()

    local min_prod = kHighsInf
    local max_prod = 0.0
    local num_small = 0
    local num_large = 0

    for i = 0, model:n() - 1 do
        if model:hasLb(i) then
            local prod = xl[i] * zl[i] / mu
            min_prod = math_min(min_prod, prod)
            max_prod = math_max(max_prod, prod)
            if prod < Hipo.kSmallProduct then num_small = num_small + 1 end
            if prod > Hipo.kLargeProduct then num_large = num_large + 1 end
        end
        if model:hasUb(i) then
            local prod = xu[i] * zu[i] / mu
            min_prod = math_min(min_prod, prod)
            max_prod = math_max(max_prod, prod)
            if prod < Hipo.kSmallProduct then num_small = num_small + 1 end
            if prod > Hipo.kLargeProduct then num_large = num_large + 1 end
        end
    end

    back.min_prod = min_prod
    back.max_prod = max_prod
    back.num_small_prod = num_small
    back.num_large_prod = num_large
end

function Iterate:indicators()
    self:primalObj()
    self:dualObj()
    self:primalInfeasUnscaled()
    self:dualInfeasUnscaled()
    self:pdGap()
    self:products()
end

function Iterate:primalObj()
    local model = self.model
    self.pobj = model:offset() + Hipo.dotProd(self.x, model:c())
    if model:qp() then self.pobj = self.pobj + model:sense() * model:Q():objectiveValue(self.x) end
end
function Iterate:dualObj()
    local model = self.model
    local zl, zu = self.zl, self.zu
    local dobj = model:offset() + Hipo.dotProd(self.y, model:b())
    for i = 0, model:n() - 1 do
        if model:hasLb(i) then dobj = dobj + model:lb(i) * zl[i] end
        if model:hasUb(i) then dobj = dobj - model:ub(i) * zu[i] end
    end
    if model:qp() then dobj = dobj - model:sense() * model:Q():objectiveValue(self.x) end
    self.dobj = dobj
end
function Iterate:pdGap()
    -- relative primal-dual gap
    -- Uses the offset-free objectives.
    -- Assume pobj = offset + p, dobj = offset + d.
    -- If |offset| >> |p|,|d| then |pobj+dobj| ~ 2*offset and the gap gets small
    -- much earlier than it should.
    -- If offset ~ -p, -d, then |pobj+dobj| ~ 0, so the gap gets small much later
    -- than it should.
    self.pdgap = math_abs(self.pobj - self.dobj) /
        (1.0 + 0.5 * math_abs(self.pobj + self.dobj - 2 * self.model:offset()))
end

function Iterate:primalInfeas()
    -- relative infinity norm of scaled primal residuals
    local infNorm, res = Hipo.infNorm, self.res
    local pinf = infNorm(res.r1)
    pinf = math_max(pinf, infNorm(res.r2))
    pinf = math_max(pinf, infNorm(res.r3))
    self.pinf = pinf / (1.0 + self.model:normScaledRhs())
end
function Iterate:dualInfeas()
    -- relative infinity norm of scaled dual residual
    self.dinf = Hipo.infNorm(self.res.r4) / (1.0 + self.model:normScaledObj())
end
function Iterate:primalInfeasUnscaled()
    -- relative infinity norm of unscaled primal residuals
    local model, res = self.model, self.res
    local pinf = 0.0
    for i = 0, model:m() - 1 do
        local val = math_abs(res.r1[i])
        if model:scaled() then val = val / model:rowScale(i) end
        pinf = math_max(pinf, val)
    end
    for i = 0, model:n() - 1 do
        local val = math_abs(res.r2[i])
        if model:scaled() then val = val * model:colScale(i) end
        pinf = math_max(pinf, val)

        val = math_abs(res.r3[i])
        if model:scaled() then val = val * model:colScale(i) end
        pinf = math_max(pinf, val)
    end
    self.pinf = pinf / (1.0 + model:normUnscaledRhs())
end
function Iterate:dualInfeasUnscaled()
    -- relative infinity norm of unscaled dual residual
    local model, res = self.model, self.res
    local dinf = 0.0
    for i = 0, model:n() - 1 do
        local val = math_abs(res.r4[i])
        if model:scaled() then val = val / model:colScale(i) end
        dinf = math_max(dinf, val)
    end
    self.dinf = dinf / (1.0 + model:normUnscaledObj())
end

function Iterate:residual1234()
    local model, res = self.model, self.res
    local x, xl, xu, y, zl, zu = self.x, self.xl, self.xu, self.y, self.zl, self.zu

    -- res1
    vecSet(res.r1, model:b())
    model:A():alphaProductPlusY(-1.0, x, res.r1)

    -- res2
    local r2 = res.r2
    for i = 0, model:n() - 1 do
        if model:hasLb(i) then
            r2[i] = model:lb(i) - x[i] + xl[i]
        else
            r2[i] = 0.0
        end
    end

    -- res3
    local r3 = res.r3
    for i = 0, model:n() - 1 do
        if model:hasUb(i) then
            r3[i] = model:ub(i) - x[i] - xu[i]
        else
            r3[i] = 0.0
        end
    end

    -- res4
    local r4 = res.r4
    vecSet(r4, model:c())
    model:A():alphaProductPlusY(-1.0, y, r4, true)
    for i = 0, model:n() - 1 do
        if model:hasLb(i) then r4[i] = r4[i] - zl[i] end
        if model:hasUb(i) then r4[i] = r4[i] + zu[i] end
    end
    if model:qp() then model:Q():alphaProductPlusY(model:sense(), x, r4) end
end
function Iterate:residual56(sigma)
    local model, res = self.model, self.res
    local xl, xu, zl, zu, mu = self.xl, self.xu, self.zl, self.zu, self.mu
    local r5, r6 = res.r5, res.r6

    for i = 0, model:n() - 1 do
        -- res5
        if model:hasLb(i) then
            r5[i] = sigma * mu - xl[i] * zl[i]
        else
            r5[i] = 0.0
        end

        -- res6
        if model:hasUb(i) then
            r6[i] = sigma * mu - xu[i] * zu[i]
        else
            r6[i] = 0.0
        end
    end
end

function Iterate:residual7(r)
    local model = self.model
    local xl, xu, zl, zu = self.xl, self.xu, self.zl, self.zu
    local res7 = vecCopy(r.r4)
    for i = 0, model:n() - 1 do
        if model:hasLb(i) then res7[i] = res7[i] - ((r.r5[i] + zl[i] * r.r2[i]) / xl[i]) end
        if model:hasUb(i) then res7[i] = res7[i] + ((r.r6[i] - zu[i] * r.r3[i]) / xu[i]) end
    end
    return res7
end
function Iterate:residual8(r, res7)
    local model = self.model
    local res8 = vecCopy(r.r1)
    local temp = vecCopy(res7)

    -- temp = (Theta^-1+Rp+Q)^-1 * res7
    for i = 0, model:n() - 1 do
        local denom = self.scaling[i] + self.regul.primal
        if model:qp() then denom = denom + model:sense() * model:Q():diag(i) end
        temp[i] = temp[i] / denom
    end

    -- res8 += A * temp
    model:A():alphaProductPlusY(1.0, temp, res8)

    return res8
end

function Iterate:clearIter()
    local model = self.model
    vecAssign(self.x, model:n(), 0.0)
    vecAssign(self.xl, model:n(), 0.0)
    vecAssign(self.xu, model:n(), 0.0)
    vecAssign(self.y, model:m(), 0.0)
    vecAssign(self.zl, model:n(), 0.0)
    vecAssign(self.zu, model:n(), 0.0)
end
local function clearResiduals(res, m, n)
    vecAssign(res.r1, m, 0.0)
    vecAssign(res.r2, n, 0.0)
    vecAssign(res.r3, n, 0.0)
    vecAssign(res.r4, n, 0.0)
    vecAssign(res.r5, n, 0.0)
    vecAssign(res.r6, n, 0.0)
end
function Iterate:clearRes() clearResiduals(self.res, self.model:m(), self.model:n()) end
function Iterate:clearDir() self.delta:clear() end
function Iterate:clearIres() clearResiduals(self.ires, self.model:m(), self.model:n()) end

function Iterate:dropToComplementarity(x_cmp, y_cmp, z_cmp)
    local model = self.model
    local x, xl, xu, zl, zu = self.x, self.xl, self.xu, self.zl, self.zu
    vecAssign(x_cmp, model:n(), 0.0)
    vecAssign(z_cmp, model:n(), 0.0)
    vecSet(y_cmp, self.y)

    for j = 0, model:n() - 1 do
        -- value of x_[j] within bounds
        local xj = math_max(x[j], model:lb(j))
        xj = math_min(xj, model:ub(j))

        if model:lb(j) == model:ub(j) then
            -- FIXED VARIABLE
            x_cmp[j] = model:lb(j)
            z_cmp[j] = zl[j] - zu[j]
        elseif model:hasLb(j) and model:hasUb(j) then
            -- BOTH BOUNDS FINITE
            if zl[j] * xu[j] >= zu[j] * xl[j] then
                -- xlj/zlj <= xuj/zuj
                -- Primal lower is smaller than primal upper, wrt respective duals
                if zl[j] >= xl[j] then
                    -- drop x to lower bound, set z positive
                    x_cmp[j] = model:lb(j)
                    z_cmp[j] = math_max(0.0, zl[j] - zu[j])
                else
                    -- drop z to zero, set x within bounds
                    x_cmp[j] = xj
                    z_cmp[j] = 0.0
                end
            else
                -- xuj/zuj < xlj/zlj
                -- Primal upper is smaller than primal lower, wrt respective duals
                if zu[j] >= xu[j] then
                    -- drop x to upper bound, set z negative
                    x_cmp[j] = model:ub(j)
                    z_cmp[j] = math_min(0.0, zl[j] - zu[j])
                else
                    -- drop z to zero, set x within bounds
                    x_cmp[j] = xj
                    z_cmp[j] = 0.0
                end
            end
        elseif model:hasLb(j) then
            -- LOWER BOUND FINITE
            if zl[j] >= xl[j] then
                -- drop x to lower bound, set z positive
                x_cmp[j] = model:lb(j)
                z_cmp[j] = math_max(0.0, zl[j] - zu[j])
            else
                -- drop z to zero, set x within bounds
                x_cmp[j] = xj
                z_cmp[j] = 0.0
            end
        elseif model:hasUb(j) then
            -- UPPER BOUND FINITE
            if zu[j] >= xu[j] then
                -- drop x to upper bound, set z negative
                x_cmp[j] = model:ub(j)
                z_cmp[j] = math_min(0.0, zl[j] - zu[j])
            else
                -- drop z to zero, set x within bounds
                x_cmp[j] = xj
                z_cmp[j] = 0.0
            end
        else
            -- NO BOUNDS
            x_cmp[j] = xj
            z_cmp[j] = 0.0
        end
    end
end

function Iterate:infeasAfterDropping()
    -- Compute estimate of residuals after dropping to complementarity (taken from
    -- ipx).
    local model = self.model
    local x, xl, xu, zl, zu = self.x, self.xl, self.xu, self.zl, self.zu
    local A = model:A()

    local pinf_max = 0.0
    local dinf_max = 0.0

    for j = 0, model:n() - 1 do
        local xdrop = 0.0
        local zdrop = 0.0

        if model:hasLb(j) and model:hasUb(j) then
            -- BOTH BOUNDS FINITE
            if zl[j] * xu[j] >= zu[j] * xl[j] then
                if zl[j] >= xl[j] then
                    xdrop = x[j] - model:lb(j)
                else
                    zdrop = zl[j] - zu[j]
                end
            else
                if zu[j] >= xu[j] then
                    xdrop = x[j] - model:ub(j)
                else
                    zdrop = zl[j] - zu[j]
                end
            end
        elseif model:hasLb(j) then
            -- LOWER BOUND FINITE
            if zl[j] >= xl[j] then
                xdrop = x[j] - model:lb(j)
            else
                -- zu[j] is zero
                zdrop = zl[j]
            end
        elseif model:hasUb(j) then
            -- UPPER BOUND FINITE
            if zu[j] >= xu[j] then
                xdrop = x[j] - model:ub(j)
            else
                -- zl[j] is zero
                zdrop = -zu[j]
            end
        end

        -- largest entry in column j of A
        local Amax = 0.0
        for el = A.start_[j], A.start_[j + 1] - 1 do Amax = math_max(Amax, math_abs(A.value_[el])) end

        pinf_max = math_max(pinf_max, math_abs(xdrop) * Amax)
        dinf_max = math_max(dinf_max, math_abs(zdrop))
    end

    pinf_max = pinf_max / (1.0 + model:normScaledRhs())
    dinf_max = dinf_max / (1.0 + model:normScaledObj())

    return math_max(pinf_max, dinf_max)
end

function Iterate:finalResiduals()
    -- If ipx has been used, the information is already available, otherwise,
    -- compute it.
    local info, model, res = self.info, self.model, self.res

    if not info.ipx_used then
        info.p_obj = self.pobj
        info.d_obj = self.dobj
        info.pd_gap = self.pdgap

        local pinf = info.p_res_abs
        for i = 0, model:m() - 1 do
            local val = math_abs(res.r1[i])
            if model:scaled() then val = val / model:rowScale(i) end
            pinf = math_max(pinf, val)
        end
        for i = 0, model:n() - 1 do
            local val = math_abs(res.r2[i])
            if model:scaled() then val = val * model:colScale(i) end
            pinf = math_max(pinf, val)

            val = math_abs(res.r3[i])
            if model:scaled() then val = val * model:colScale(i) end
            pinf = math_max(pinf, val)
        end
        info.p_res_abs = pinf
        info.p_res_rel = pinf / (1.0 + model:normUnscaledRhs())

        local dinf = info.d_res_abs
        for i = 0, model:n() - 1 do
            local val = math_abs(res.r4[i])
            if model:scaled() then val = val / model:colScale(i) end
            dinf = math_max(dinf, val)
        end
        info.d_res_abs = dinf
        info.d_res_rel = dinf / (1.0 + model:normUnscaledObj())
    else
        info.p_res_abs = info.ipx_info.abs_presidual
        info.p_res_rel = info.ipx_info.rel_presidual
        info.d_res_abs = info.ipx_info.abs_dresidual
        info.d_res_rel = info.ipx_info.rel_dresidual
        info.p_obj = info.ipx_info.pobjval
        info.d_obj = info.ipx_info.dobjval
        info.pd_gap = math_abs(info.ipx_info.rel_objgap)
    end
end

function Iterate:getReg(LS, nla)
    local model = self.model
    if nla == H.kHipoNormalEqString then
        vecResize(self.total_reg, model:m())
    else
        vecResize(self.total_reg, model:m() + model:n())
    end

    -- extract regularisation
    LS:getReg(self.total_reg)

    -- easy access to primal/dual regularisation
    if nla == H.kHipoNormalEqString then
        self.Rp = nil
        self.Rd = self.total_reg
        self.Rd_offset = 0
    else
        self.Rp = self.total_reg
        if model:m() > 0 then
            self.Rd = self.total_reg
            self.Rd_offset = model:n()
        else
            self.Rd = nil
            self.Rd_offset = 0
        end
    end
end

function Iterate:residuals6x6(d)
    local model, res, ires = self.model, self.res, self.ires
    local xl, xu, zl, zu = self.xl, self.xu, self.zl, self.zu
    local dx = d.x
    local dy = d.y
    local dxl = d.xl
    local dxu = d.xu
    local dzl = d.zl
    local dzu = d.zu
    local m = model:m()
    local n = model:n()
    local Rp, Rd, Rd_offset = self.Rp, self.Rd, self.Rd_offset

    -- res1,2,3,4,5,6 contain the rhs of the linear system

    -- ires1 = res1 - A * dx - Rd * dy
    local r1 = ires.r1
    vecSet(r1, res.r1)
    model:A():alphaProductPlusY(-1.0, dx, r1)
    for i = 0, m - 1 do
        r1[i] = r1[i] - Rd[Rd_offset + i] * dy[i]
    end

    -- ires2 = res2 - dx + dxl
    local r2 = ires.r2
    for i = 0, n - 1 do
        if model:hasLb(i) then
            r2[i] = res.r2[i] - dx[i] + dxl[i]
        else
            r2[i] = 0.0
        end
    end

    -- ires3 = res3 - dx - dxu
    local r3 = ires.r3
    for i = 0, n - 1 do
        if model:hasUb(i) then
            r3[i] = res.r3[i] - dx[i] - dxu[i]
        else
            r3[i] = 0.0
        end
    end

    -- ires4 = res4 - A^T * dy - dzl + dzu + Q * dx + Rp * dx
    local r4 = ires.r4
    vecSet(r4, res.r4)
    for i = 0, n - 1 do
        if model:hasLb(i) then r4[i] = r4[i] - dzl[i] end
        if model:hasUb(i) then r4[i] = r4[i] + dzu[i] end
    end
    model:A():alphaProductPlusY(-1.0, dy, r4, true)
    for i = 0, n - 1 do
        local reg_p = Rp and Rp[i] or self.regul.primal
        r4[i] = r4[i] + reg_p * dx[i]
    end
    if model:qp() then model:Q():alphaProductPlusY(model:sense(), dx, r4) end

    -- ires5 = res5 - zl * dxl - xl * dzl
    local r5 = ires.r5
    for i = 0, n - 1 do
        if model:hasLb(i) then
            r5[i] = res.r5[i] - zl[i] * dxl[i] - xl[i] * dzl[i]
        else
            r5[i] = 0.0
        end
    end

    -- ires6 = res6 - zu * dxu - xu * dzu
    local r6 = ires.r6
    for i = 0, n - 1 do
        if model:hasUb(i) then
            r6[i] = res.r6[i] - zu[i] * dxu[i] - xu[i] * dzu[i]
        else
            r6[i] = 0.0
        end
    end
end

-- (assert only)
function Iterate:assertConsistency(n, m) end

function Iterate:makeStep(alpha_primal, alpha_dual)
    local vectorAdd, delta = Hipo.vectorAdd, self.delta
    if math_min(alpha_primal, alpha_dual) < 0.05 then
        self.bad_iter_ = self.bad_iter_ + 1
    else
        self.bad_iter_ = 0
    end

    vectorAdd(self.x, 1.0, delta.x, alpha_primal)
    vectorAdd(self.xl, 1.0, delta.xl, alpha_primal)
    vectorAdd(self.xu, 1.0, delta.xu, alpha_primal)
    vectorAdd(self.y, 1.0, delta.y, alpha_dual)
    vectorAdd(self.zl, 1.0, delta.zl, alpha_dual)
    vectorAdd(self.zu, 1.0, delta.zu, alpha_dual)
end

function Iterate:saveBest(feas_tol, opt_tol, iter)
    local primal_violation = self.pinf / feas_tol
    local dual_violation = self.dinf / feas_tol
    local gap_violation = self.pdgap / opt_tol

    local violation = math_max(primal_violation, dual_violation)
    violation = math_max(violation, gap_violation)

    if violation < self.best_violation then
        vecSet(self.best_x, self.x)
        vecSet(self.best_xl, self.xl)
        vecSet(self.best_xu, self.xu)
        vecSet(self.best_y, self.y)
        vecSet(self.best_zl, self.zl)
        vecSet(self.best_zu, self.zu)
        self.best_violation = violation
        self.best_iter = iter
        self.model:saveBounds()
    end
end

function Iterate:resetBest(iter)
    if iter == self.best_iter then return false end

    vecSet(self.x, self.best_x)
    vecSet(self.xl, self.best_xl)
    vecSet(self.xu, self.best_xu)
    vecSet(self.y, self.best_y)
    vecSet(self.zl, self.best_zl)
    vecSet(self.zu, self.best_zu)
    self.model:resetBounds()

    self:computeMu()
    self:residual1234()
    self:indicators()

    return true
end

function Iterate:stagnation(log_stream)
    local infNorm = Hipo.infNorm

    -- too many iterations in a row with small stepsize
    local stagnation = (self.bad_iter_ >= Hipo.kMaxBadIter)

    -- the next tests are aimed at problems where things are going
    -- catastrophically bad, which may continue iterating forever otherwise.

    -- dx / x or dy / y becoming way too small
    local thresh_dxy_xy = 1e-30

    local temp = vecCopy(self.delta.x)
    Hipo.vectorDivide(temp, self.x)
    local dx_x_max = infNorm(temp)

    temp = vecCopy(self.delta.y)
    Hipo.vectorDivide(temp, self.y)
    local dy_y_max = infNorm(temp)

    self.largest_dx_x_ = math_max(self.largest_dx_x_, dx_x_max)
    self.largest_dy_y_ = math_max(self.largest_dy_y_, dy_y_max)

    if dx_x_max < self.largest_dx_x_ * thresh_dxy_xy or dy_y_max < self.largest_dy_y_ * thresh_dxy_xy then
        stagnation = true
    end

    -- infeasibilities jumping back up
    local thresh_inf_to_best = 1e12

    if self.pinf > 0.0 then self.best_pinf_ = math_min(self.best_pinf_, self.pinf) end
    if self.dinf > 0.0 then self.best_dinf_ = math_min(self.best_dinf_, self.dinf) end

    if self.pinf > thresh_inf_to_best * self.best_pinf_ or self.dinf > thresh_inf_to_best * self.best_dinf_ then
        stagnation = true
    end

    return stagnation
end
