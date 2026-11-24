-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/devexpricing.hpp, HiGHS 1.16.0. MIT licence.
local H = LibILP.highs

local abs = math.abs

-- 42726, 78965776.391299, 559, 104.321553, 0.000669, 7937

local DevexPricing = setmetatable({}, { __index = H.Pricing })
DevexPricing.__index = DevexPricing
H.DevexPricing = DevexPricing

function DevexPricing.new(rt, bas, rc)
    return setmetatable({
        runtime = rt,
        basis = bas,
        redcosts = rc,
        weights = H.vecNew(rt.instance.num_var, 1.0),
    }, DevexPricing)
end

function DevexPricing:chooseconstrainttodrop(lambda)
    local basis, runtime = self.basis, self.runtime
    local BasisStatus = H.BasisStatus
    -- (auto copies of the basis's vectors in HiGHS: they are only read)
    local active_constraint_index = basis:getactive()
    local constraintindexinbasisfactor = basis:getindexinfactor()
    local weights = self.weights
    local lambda_zero_threshold = runtime.settings.lambda_zero_threshold

    local minidx = -1
    local maxabslambda = 0.0
    local value = lambda.value
    for i = 0, active_constraint_index.n - 1 do
        local iVar = active_constraint_index[i]
        local indexinbasis = constraintindexinbasisfactor[iVar]
        -- (HiGHS prints "error" if indexinbasis == -1)
        if not runtime.instance:isEquality(iVar) then
            local val = value[indexinbasis] * value[indexinbasis] / weights[indexinbasis]
            if val > maxabslambda and abs(value[indexinbasis]) > lambda_zero_threshold then
                if basis:getstatus(iVar) == BasisStatus.kActiveAtLower and -value[indexinbasis] > 0 then
                    minidx = iVar
                    maxabslambda = val
                elseif basis:getstatus(iVar) == BasisStatus.kActiveAtUpper and value[indexinbasis] > 0 then
                    minidx = iVar
                    maxabslambda = val
                else
                    -- TODO
                end
            end
        end
    end

    return minidx
end

-- B lambda = g
-- lambda = inv(B)g
-- lambda = Z'g == reduced gradient ??
-- no: lambda = Y'g !!
-- dual values updated as:
-- c_N^T  += alpha_D * a_p^T (pivotal row)
-- alpha_D = -c_q / a_pq
function DevexPricing:price(x, gradient)
    local lambda = self.redcosts:getReducedCosts()
    local minidx = self:chooseconstrainttodrop(lambda)
    return minidx
end

function DevexPricing:recompute()
    -- do nothing
end

function DevexPricing:update_weights(aq, ep, p, q)
    local rowindex_p = self.basis:getindexinfactor()[p]
    local weights = self.weights
    local weight_p = weights[rowindex_p]
    local aq_value = aq.value
    for i = 0, self.runtime.instance.num_var - 1 do
        if i == rowindex_p then
            weights[i] = weight_p / (aq_value[rowindex_p] * aq_value[rowindex_p])
        else
            weights[i] = weights[i] + (aq_value[i] * aq_value[i]) / (aq_value[rowindex_p] * aq_value[rowindex_p]) *
                weight_p * weight_p
        end
        if weights[i] > 1e7 then
            weights[i] = 1.0
        end
    end
end
