-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/runtime.hpp, HiGHS 1.16.0. MIT licence.
--
-- Runtime.new(inst, stats): the instance is copied (Runtime holds it by
-- value), the statistics are shared (Runtime holds a reference).
local H = LibILP.highs

local vecNew = H.vecNew

local Runtime = {}
Runtime.__index = Runtime
H.Runtime = Runtime

function Runtime.new(inst, stats)
    local QpVector, Instance = H.QpVector, H.Instance
    local instance = inst:copy()
    return setmetatable({
        instance = instance,
        relaxed_for_ratiotest = Instance.new(),
        scaled = Instance.new(),
        perturbed = Instance.new(),
        settings = H.Settings.new(),
        statistics = stats,

        primal = QpVector.new(instance.num_var),
        rowactivity = QpVector.new(instance.num_con),
        dualvar = QpVector.new(instance.num_var),
        dualcon = QpVector.new(instance.num_con),
        status = H.QpModelStatus.kUndetermined,

        status_var = vecNew(instance.num_var, H.BasisStatus.kInactive),
        status_con = vecNew(instance.num_con, H.BasisStatus.kInactive),
    }, Runtime)
end
