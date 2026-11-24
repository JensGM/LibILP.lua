-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/reducedgradient.hpp, HiGHS 1.16.0. MIT licence.
local H = LibILP.highs

local vecPush = H.vecPush

local ReducedGradient = {}
ReducedGradient.__index = ReducedGradient
H.ReducedGradient = ReducedGradient

function ReducedGradient.new(rt, bas, grad)
    return setmetatable({
        rg = H.QpVector.new(rt.instance.num_var),
        uptodate = false,
        gradient = grad,
        basis = bas,
    }, ReducedGradient)
end

function ReducedGradient:get()
    if not self.uptodate then
        self:recompute()
    end
    return self.rg
end

function ReducedGradient:recompute()
    local rg = self.rg
    rg.dim = self.basis:getinactive().n
    self.basis:Ztprod(self.gradient:getGradient(), rg)
    self.uptodate = true
end

function ReducedGradient:reduce(buffer_d, maxabsd)
    if not self.uptodate then
        return
    end
    -- (a commented-out construction of the reduction vector r in HiGHS)

    local rg = self.rg
    local rg_value = rg.value
    local d_index, d_value = buffer_d.index, buffer_d.value
    for i = 0, buffer_d.num_nz - 1 do
        local idx = d_index[i]
        if idx ~= maxabsd then
            rg_value[idx] = rg_value[idx] - rg_value[maxabsd] * d_value[idx] / d_value[maxabsd]
        end
    end

    rg:resparsify()

    self.uptodate = true
end

function ReducedGradient:expand(yp)
    if not self.uptodate then
        return
    end

    local rg = self.rg
    local newval = yp * self.gradient:getGradient()
    -- As in HiGHS: the new value goes to the end of rg.value, which is longer
    -- than rg.dim, and not to rg.value[rg.dim]
    vecPush(rg.value, newval)
    vecPush(rg.index, 0)
    rg.index[rg.num_nz] = rg.dim
    rg.num_nz = rg.num_nz + 1
    rg.dim = rg.dim + 1

    self.uptodate = true
end

function ReducedGradient:update(alpha, minor)
    if not self.uptodate then
        return
    end
    if minor then
        local rg = self.rg
        for i = 0, rg.num_nz - 1 do
            rg.value[rg.index[i]] = rg.value[rg.index[i]] * (1.0 - alpha)
        end
        self.uptodate = true
    else
        self.uptodate = false
    end
end
