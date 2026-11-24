-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/steepestedgepricing.hpp, HiGHS 1.16.0. MIT licence.
--
-- check_weights prints the lists of correct and incorrect weights in HiGHS;
-- here it only returns whether all are correct.
local H = LibILP.highs

local abs = math.abs

local SteepestEdgePricing = setmetatable({}, { __index = H.Pricing })
SteepestEdgePricing.__index = SteepestEdgePricing
H.SteepestEdgePricing = SteepestEdgePricing

function SteepestEdgePricing.new(rt, bas, rc)
    local self = setmetatable({
        runtime = rt,
        basis = bas,
        redcosts = rc,
        weights = H.vecNew(rt.instance.num_var, 1.0),
    }, SteepestEdgePricing)
    self:compute_exact_weights()
    return self
end

function SteepestEdgePricing:chooseconstrainttodrop(lambda)
    local basis, runtime = self.basis, self.runtime
    local BasisStatus = H.BasisStatus
    -- (auto copies of the basis's vectors in HiGHS: they are only read)
    local active_constraint_index = basis:getactive()
    local constraintindexinbasisfactor = basis:getindexinfactor()
    local weights = self.weights
    local lambda_zero_threshold = runtime.settings.lambda_zero_threshold

    local minidx = -1
    local maxval = 0.0
    local value = lambda.value
    for i = 0, active_constraint_index.n - 1 do
        local iVar = active_constraint_index[i]
        local indexinbasis = constraintindexinbasisfactor[iVar]
        -- (HiGHS prints "error" if indexinbasis == -1)
        if not runtime.instance:isEquality(iVar) then
            local val = value[indexinbasis] * value[indexinbasis] / weights[indexinbasis]
            if val > maxval and abs(value[indexinbasis]) > lambda_zero_threshold then
                if basis:getstatus(iVar) == BasisStatus.kActiveAtLower and -value[indexinbasis] > 0 then
                    minidx = iVar
                    maxval = val
                elseif basis:getstatus(iVar) == BasisStatus.kActiveAtUpper and value[indexinbasis] > 0 then
                    minidx = iVar
                    maxval = val
                else
                    -- TODO
                end
            end
        end
    end

    return minidx
end

function SteepestEdgePricing:price(x, gradient)
    local minidx = self:chooseconstrainttodrop(self.redcosts:getReducedCosts())
    return minidx
end

function SteepestEdgePricing:compute_exact_weight(i)
    local y_i = self.basis:btran(H.QpVector.unit(self.runtime.instance.num_var, i))
    return y_i:dot(y_i)
end

function SteepestEdgePricing:compute_exact_weights()
    for i = 0, self.runtime.instance.num_var - 1 do
        self.weights[i] = self:compute_exact_weight(i)
    end
end

function SteepestEdgePricing:check_weight(i)
    local weight_is = self.weights[i]
    local weight_comp = self:compute_exact_weight(i)
    if abs(weight_comp - weight_is) > 1e-2 then
        -- printf("weights[%d] = %lf, should be %lf\n", i, weight_is,
        -- weight_comp);
        return false
    end
    return true
end

function SteepestEdgePricing:check_weights()
    local correct_weights = H.vec()
    local incorrect_weights = H.vec()
    for i = 0, self.runtime.instance.num_var - 1 do
        local correct = self:check_weight(i)
        if correct then
            H.vecPush(correct_weights, i)
        else
            H.vecPush(incorrect_weights, i)
        end
    end

    -- (HiGHS prints both lists here)

    return incorrect_weights.n == 0
end

function SteepestEdgePricing:recompute() self:compute_exact_weights() end

function SteepestEdgePricing:update_weights(aq, ep, p, q)
    local rowindex_p = self.basis:getindexinfactor()[p]
    -- printf("Update weights, p = %d, rowindex = %d, q = %d\n", p, rowindex_p,
    -- q);

    -- if (!check_weights()) {
    --   printf("weight check failed\n");
    --   exit(1);
    -- }

    local delta = self.basis:ftran(aq)

    -- double old_weight_p_updated = weights[rowindex_p];
    --  exact weight coming in needs to come in before update.
    local old_weight_p_computed = ep:dot(ep)

    -- (a commented-out comparison of the updated and computed weights)

    local weight_p = old_weight_p_computed

    local weights = self.weights
    local aq_value, delta_value = aq.value, delta.value
    local t_p = aq_value[rowindex_p]
    for i = 0, self.runtime.instance.num_var - 1 do
        if i ~= rowindex_p then
            local t_i = aq_value[i]
            weights[i] = weights[i] - 2 * (t_i / t_p) * delta_value[i] + ((t_i * t_i) / (t_p * t_p)) * weight_p
            -- printf("weights[%d] = %lf\n", i, weights[i]);
        end
    end
    -- QpVector new_ep = basis.btran(QpVector::unit(runtime.instance.num_var,
    -- rowindex_p)); double computed_weight = new_ep.dot(new_ep);
    local new_weight_p_updated = weight_p / (t_p * t_p)

    -- (a commented-out comparison of the updated and computed weights)
    weights[rowindex_p] = new_weight_p_updated
end
