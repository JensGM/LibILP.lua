-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/settings.hpp, HiGHS 1.16.0. MIT licence.
--
-- settings:copy() is the copy that `rt.settings = settings` makes in C++ (the
-- event handlers are copied with their subscribers).
local H = LibILP.highs

local Eventhandler = H.Eventhandler

H.RatiotestStrategy = { TwoPass = 0, Textbook = 1 }

H.PricingStrategy = { SteepestEdge = 0, DantzigWolfe = 1, Devex = 2 }

H.Phase1Strategy = { HIGHS = 0, QUASS = 1, BOUNDED = 2 }

local Settings = {}
Settings.__index = Settings
H.Settings = Settings

function Settings.new()
    return setmetatable({
        ratiotest = H.RatiotestStrategy.TwoPass,
        ratiotest_t = 1e-9,
        ratiotest_d = 1e-8,
        primal_feasibility_tolerance = 1e-7,

        pricing = H.PricingStrategy.Devex,

        pnorm_zero_threshold = 1e-11, -- if ||p|| < this threshold, p is determined to not be an
        -- improving search direction
        improvement_zero_threshold = 1e-4, -- if p^t gradient < this threshold, p is determined to not be an
        -- improving search direction
        d_zero_threshold = 1e-12, -- minimal value for pivot, will declare
        -- degeneracy if no larger pivot is found
        lambda_zero_threshold = 1e-9, -- used for pricing / optimality checking
        pQp_zero_threshold = 1e-7, -- if p'Qp < this, p is determined to not have curvature, a
        -- simplex-like iteration is performed.

        hessian_regularization_on = false, -- if true, a small multiple of the identity matrix will be added
        -- to the Hessian.
        --
        -- This is always false, so regularization in
        -- regularize(Runtime& rt) never happens, but
        -- regularization in solveqp is _always_ performed
        --
        -- This explains the "perturbed" solutions of problems
        -- in TestQpSolver.cpp
        hessian_regularization_value = 1e-7, -- multiple of identity matrix added to Hessian in case of
        -- regularization

        allow_hot_start = false,
        phase1strategy = H.Phase1Strategy.HIGHS,
        phase1movefreevarsbasic = false,
        phase1boundfreevars = false,

        reportingfequency = 1,
        iteration_log_header = Eventhandler.new(),
        iteration_log = Eventhandler.new(),
        qp_model_status_log = Eventhandler.new(),
        nullspace_limit_log = Eventhandler.new(),
        degeneracy_fail_log = Eventhandler.new(),

        nullspace_limit = 4000,

        reinvertfrequency = 1000,
        gradientrecomputefrequency = 100,
        reducedgradientrecomputefrequency = H.kHighsIInf,
        reducedhessianrecomputefrequency = H.kHighsIInf,

        iteration_limit = H.kHighsIInf,
        time_limit = H.kHighsInf,

        rowscaling = true,
        varscaling = true,

        perturbation = false,
    }, Settings)
end

function Settings:copy()
    local copy = setmetatable({}, Settings)
    for key, value in pairs(self) do
        if getmetatable(value) == Eventhandler then value = value:copy() end
        copy[key] = value
    end
    return copy
end
