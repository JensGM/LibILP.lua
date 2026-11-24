-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/ratiotest.cpp and ratiotest.hpp, HiGHS 1.16.0. MIT licence.
--
--   result = H.ratiotest(runtime, p, rowmove, alphastart)    a RatiotestResult
--   instance = H.ratiotest_relax_instance(runtime)           a new Instance
local H = LibILP.highs

local abs = math.abs
local fmax = H.fmax
local kHighsInf = H.kHighsInf

local RatiotestResult = {}
RatiotestResult.__index = RatiotestResult
H.RatiotestResult = RatiotestResult

function RatiotestResult.new()
    -- (uninitialised in HiGHS)
    return setmetatable({ alpha = 0, limitingconstraint = 0, nowactiveatlower = false }, RatiotestResult)
end

function RatiotestResult:copy()
    return setmetatable({
        alpha = self.alpha,
        limitingconstraint = self.limitingconstraint,
        nowactiveatlower = self.nowactiveatlower,
    }, RatiotestResult)
end

local function step(x, p, l, u, t)
    if p < -t and l > -kHighsInf then
        return (l - x) / p
    elseif p > t and u < kHighsInf then
        return (u - x) / p
    else
        return kHighsInf
    end
end

local function ratiotest_textbook(rt, p, rowmove, instance, alphastart)
    local result = RatiotestResult.new()
    result.limitingconstraint = -1
    result.alpha = alphastart
    result.nowactiveatlower = false

    local ratiotest_t = rt.settings.ratiotest_t
    -- check ratio towards variable bounds
    local primal_value = rt.primal.value
    for j = 0, p.num_nz - 1 do
        local i = p.index[j]
        local alpha_i = step(primal_value[i], p.value[i], instance.var_lo[i], instance.var_up[i], ratiotest_t)
        if alpha_i < result.alpha then
            result.alpha = alpha_i
            result.limitingconstraint = instance.num_con + i
            result.nowactiveatlower = p.value[i] < 0
        end
    end

    -- check ratio towards constraint bounds
    local rowactivity_value = rt.rowactivity.value
    for j = 0, rowmove.num_nz - 1 do
        local i = rowmove.index[j]
        local alpha_i = step(rowactivity_value[i], rowmove.value[i], instance.con_lo[i], instance.con_up[i],
            ratiotest_t)
        if alpha_i < result.alpha then
            result.alpha = alpha_i
            result.limitingconstraint = i
            result.nowactiveatlower = rowmove.value[i] < 0
        end
    end

    return result
end

local function ratiotest_twopass(runtime, p, rowmove, relaxed, alphastart)
    local res1 = ratiotest_textbook(runtime, p, rowmove, relaxed, alphastart)

    if res1.limitingconstraint == -1 then
        return res1
    end

    local result = res1:copy()

    local instance = runtime.instance
    local max_pivot = 0
    if res1.limitingconstraint ~= -1 then
        if result.limitingconstraint < instance.num_con then
            max_pivot = rowmove.value[result.limitingconstraint]
        else
            max_pivot = p.value[result.limitingconstraint - instance.num_con]
        end
    end

    local ratiotest_t = runtime.settings.ratiotest_t
    local rowactivity_value, rowmove_value = runtime.rowactivity.value, rowmove.value
    for i = 0, instance.num_con - 1 do
        local step_i = step(rowactivity_value[i], rowmove_value[i], instance.con_lo[i], instance.con_up[i],
            ratiotest_t)
        if abs(rowmove_value[i]) >= abs(max_pivot) and step_i <= res1.alpha then
            max_pivot = rowmove_value[i]
            result.limitingconstraint = i
            result.alpha = step_i
            result.nowactiveatlower = rowmove_value[i] < 0
        end
    end

    local primal_value, p_value = runtime.primal.value, p.value
    for i = 0, instance.num_var - 1 do
        local step_i = step(primal_value[i], p_value[i], instance.var_lo[i], instance.var_up[i], ratiotest_t)
        if abs(p_value[i]) >= abs(max_pivot) and step_i <= res1.alpha then
            max_pivot = p_value[i]
            result.limitingconstraint = instance.num_con + i
            result.alpha = step_i
            result.nowactiveatlower = p_value[i] < 0
        end
    end

    -- fmax
    if result.alpha ~= result.alpha then
        result.alpha = 0.0
    else
        result.alpha = fmax(result.alpha, 0.0)
    end
    return result
end

function H.ratiotest_relax_instance(runtime)
    local relaxed_instance = runtime.instance:copy()
    local ratiotest_d = runtime.settings.ratiotest_d
    local con_lo, con_up = relaxed_instance.con_lo, relaxed_instance.con_up
    for k = 0, con_lo.n - 1 do
        if con_lo[k] ~= -kHighsInf then
            con_lo[k] = con_lo[k] - ratiotest_d
        end
    end

    for k = 0, con_up.n - 1 do
        if con_up[k] ~= kHighsInf then
            con_up[k] = con_up[k] + ratiotest_d
        end
    end

    local var_lo, var_up = relaxed_instance.var_lo, relaxed_instance.var_up
    for k = 0, var_lo.n - 1 do
        if var_lo[k] ~= -kHighsInf then
            var_lo[k] = var_lo[k] - ratiotest_d
        end
    end

    for k = 0, var_up.n - 1 do
        if var_up[k] ~= kHighsInf then
            var_up[k] = var_up[k] + ratiotest_d
        end
    end
    return relaxed_instance
end

function H.ratiotest(runtime, p, rowmove, alphastart)
    local strategy = runtime.settings.ratiotest
    if strategy == H.RatiotestStrategy.Textbook then
        return ratiotest_textbook(runtime, p, rowmove, runtime.instance, alphastart)
    end
    -- case RatiotestStrategy::TwoPass:
    -- default:  // to fix -Wreturn-type warning
    return ratiotest_twopass(runtime, p, rowmove, runtime.relaxed_for_ratiotest, alphastart)
end
