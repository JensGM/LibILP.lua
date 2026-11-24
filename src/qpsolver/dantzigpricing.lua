-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/dantzigpricing.hpp, HiGHS 1.16.0. MIT licence.
local H = LibILP.highs

-- 51561, 78965838.346823, 559, 213.280772, 0.000812, 801

local DantzigPricing = setmetatable({}, { __index = H.Pricing })
DantzigPricing.__index = DantzigPricing
H.DantzigPricing = DantzigPricing

function DantzigPricing.new(rt, bas, rc)
    return setmetatable({ runtime = rt, basis = bas, redcosts = rc }, DantzigPricing)
end

function DantzigPricing:chooseconstrainttodrop(lambda)
    local basis, runtime = self.basis, self.runtime
    local BasisStatus = H.BasisStatus
    -- (auto copies of the basis's vectors in HiGHS: they are only read)
    local active_constraint_index = basis:getactive()
    local constraintindexinbasisfactor = basis:getindexinfactor()

    local minidx = -1
    local maxabslambda = 0.0
    local value = lambda.value
    for i = 0, active_constraint_index.n - 1 do
        local iVar = active_constraint_index[i]
        local indexinbasis = constraintindexinbasisfactor[iVar]
        -- (HiGHS prints "error" if indexinbasis == -1)
        if not runtime.instance:isEquality(iVar) then
            if basis:getstatus(iVar) == BasisStatus.kActiveAtLower and -value[indexinbasis] > maxabslambda then
                minidx = iVar
                maxabslambda = -value[indexinbasis]
            elseif basis:getstatus(iVar) == BasisStatus.kActiveAtUpper and value[indexinbasis] > maxabslambda then
                minidx = iVar
                maxabslambda = value[indexinbasis]
            else
                -- TODO
            end
        end
    end

    if maxabslambda <= runtime.settings.lambda_zero_threshold then
        -- printf("maxabslambda %lf\n", log(maxabslambda));
        return -1
    end
    return minidx
end

function DantzigPricing:price(x, gradient)
    local minidx = self:chooseconstrainttodrop(self.redcosts:getReducedCosts())
    return minidx
end

function DantzigPricing:recompute()
    -- do nothing
end

function DantzigPricing:update_weights(aq, ep, p, q)
    -- does nothing
end
