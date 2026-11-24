-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/gradient.hpp, HiGHS 1.16.0. MIT licence.
local H = LibILP.highs

local Gradient = {}
Gradient.__index = Gradient
H.Gradient = Gradient

function Gradient.new(rt)
    return setmetatable({
        runtime = rt,
        gradient = H.QpVector.new(rt.instance.num_var),
        uptodate = false,
        numupdates = 0,
    }, Gradient)
end

function Gradient:recompute()
    local runtime = self.runtime
    runtime.instance.Q:vec_mat(runtime.primal, self.gradient)
    self.gradient:addAssign(runtime.instance.c)
    self.uptodate = true
    self.numupdates = 0
end

function Gradient:getGradient()
    if not self.uptodate or self.numupdates >= self.runtime.settings.gradientrecomputefrequency then
        self:recompute()
    end
    return self.gradient
end

function Gradient:update(buffer_Qp, stepsize)
    self.gradient:saxpy(stepsize, buffer_Qp)
    self.numupdates = self.numupdates + 1
end
