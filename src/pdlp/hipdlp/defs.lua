-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/hipdlp/defs.hpp, HiGHS 1.16.0. MIT licence.
--
-- The definitions of HiPDLP: its enum classes (fields of a table named as
-- the enum: H.RestartStrategy.ADAPTIVE_RESTART), the structs StepSizeConfig,
-- MalitskyPockParams, AdaptiveLinesearchParams, PrimalDualParams (X.new(),
-- with the default member initialisers of the header; initialise() is in
-- pdhg.cc, ported in pdhg.lua), PdlpIterate (its data only: the methods it
-- declares are defined nowhere in HiGHS 1.16.0) and DetailedTimings (whose
-- print() writes nothing: no output in the port).
local H = LibILP.highs

local vecNew = H.vecNew
local INFINITY = math.huge

H.Device = { CPU = 0, GPU = 1 }
H.ScalingMethod = { NONE = 0, RUIZ = 1, POCK_CHAMBOLLE = 2, L2_NORM = 3, COMBINED = 4 }
H.RestartStrategy = { NO_RESTART = 0, FIXED_RESTART = 1, ADAPTIVE_RESTART = 2, HALPERN_RESTART = 3 }
H.StepSizeStrategy = { FIXED = 0, ADAPTIVE = 1, MALITSKY_POCK = 2, PID = 3 }
H.PostSolveRetcode = {
    OK = 0,
    INVALID_SOLUTION = 1,
    SCALING_ERROR = 2,
    DIMENSION_MISMATCH = 3,
    NUMERICAL_ERROR = 4,
    CONSTRAINT_VIOLATION = 5,
}

local function class(name)
    local cls = {}
    cls.__index = cls
    H[name] = cls
    return cls
end

local StepSizeConfig = class("StepSizeConfig")
function StepSizeConfig.new()
    -- primal_step, dual_step, beta and power_method_lambda have no initialiser in C++
    return setmetatable({ primal_step = 0, dual_step = 0, beta = 0, power_method_lambda = 0, step_size_iter = 0 },
        StepSizeConfig)
end

local MalitskyPockParams = class("MalitskyPockParams")
function MalitskyPockParams.new()
    return setmetatable({
        step_size_interpolation = 0.5, -- Between 0 and 1
        step_size_downscaling_factor = 0.7,
        linesearch_contraction_factor = 0.99,
    }, MalitskyPockParams)
end

local AdaptiveLinesearchParams = class("AdaptiveLinesearchParams")
function AdaptiveLinesearchParams.new()
    return setmetatable({ step_size_reduction_exponent = 0.3, step_size_growth_exponent = 0.6 },
        AdaptiveLinesearchParams)
end

local PrimalDualParams = class("PrimalDualParams")
function PrimalDualParams.new()
    return setmetatable({
        eta = 0,
        omega = 0,
        tolerance = 0,
        max_iterations = 0,
        device_type = H.Device.CPU,
        time_limit = 3600.0,
        -- Restart parameters
        restart_strategy = H.RestartStrategy.NO_RESTART,
        fixed_restart_interval = 0,
        use_halpern_restart = false,
        halpern_gamma = 1.0, -- 0: standard Halpern, 1: full reflection, in between: over relaxation
        -- Scaling parameters
        use_ruiz_scaling = false,
        use_pc_scaling = false,
        use_l2_scaling = false,
        -- Ruiz scaling parameters
        ruiz_iterations = 10,
        ruiz_norm = INFINITY,
        -- Pock-Chambolle scaling parameters
        pc_alpha = 1.0,
        -- Step sizes strategy
        step_size_strategy = H.StepSizeStrategy.FIXED,
        k_p = 0.99,
        k_i = 0.01,
        k_d = 0.0,
        i_smooth = 0.3,
        malitsky_pock_params = MalitskyPockParams.new(),
        adaptive_linesearch_params = AdaptiveLinesearchParams.new(),
        log_options_ = H.HighsLogOptions and H.HighsLogOptions.new() or {},
    }, PrimalDualParams)
end

local PdlpIterate = class("PdlpIterate")
-- PdlpIterate(), PdlpIterate(num_cols, num_rows), PdlpIterate(x_init, y_init)
function PdlpIterate.new(a, b)
    local self = setmetatable({ Ax_valid = false, Aty_valid = false, block_structure = nil }, PdlpIterate)
    if a == nil then
        self.x, self.y, self.Ax, self.Aty = vecNew(0), vecNew(0), vecNew(0), vecNew(0)
    elseif type(a) == "number" then
        self.x, self.y, self.Ax, self.Aty = vecNew(a, 0.0), vecNew(b, 0.0), vecNew(b, 0.0), vecNew(a, 0.0)
    else
        self.x, self.y, self.Ax, self.Aty = H.vecCopy(a), H.vecCopy(b), vecNew(b.n, 0.0), vecNew(a.n, 0.0)
    end
    return self
end

local DetailedTimings = class("DetailedTimings")
function DetailedTimings.new()
    return setmetatable({
        total_time = 0.0,
        iterate_update_time = 0.0,
        matrix_multiply_time = 0.0, -- Ax and ATy
        convergence_check_time = 0.0,
        restart_check_time = 0.0,
        average_iterate_time = 0.0,
        projection_time = 0.0,
        step_size_adjustment_time = 0.0,
        other_time = 0.0,
    }, DetailedTimings)
end
function DetailedTimings:print(solver_name, log_options) end
