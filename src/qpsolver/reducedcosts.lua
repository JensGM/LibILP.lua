-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/reducedcosts.hpp, HiGHS 1.16.0. MIT licence.
local H = LibILP.highs

local ReducedCosts = {}
ReducedCosts.__index = ReducedCosts
H.ReducedCosts = ReducedCosts

function ReducedCosts.new(rt, bas, grad)
    return setmetatable({
        basis = bas,
        gradient = grad,
        reducedcosts = H.QpVector.new(rt.instance.num_var),
        uptodate = false,
    }, ReducedCosts)
end

function ReducedCosts:recompute()
    self.basis:ftran(self.gradient:getGradient(), self.reducedcosts)
    self.uptodate = true
end

function ReducedCosts:getReducedCosts()
    if not self.uptodate then
        self:recompute()
    end
    return self.reducedcosts
end

function ReducedCosts:update() self.uptodate = false end
