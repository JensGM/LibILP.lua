-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/ICrash.cpp and ICrash.h, HiGHS 1.16.0. MIT licence.
--
-- The structs are tables made by H.ICrashIterationDetails.new(),
-- H.ICrashInfo.new(), H.ICrashOptions.new() and H.Quadratic.new(lp, options),
-- with HiGHS's field names; ICrashStrategy is H.ICrashStrategy. The functions
-- are free functions in H, under their HiGHS names. Calling conventions:
--   * ok, icrash_strategy = parseICrashStrategy(strategy)
--     (ICrashStrategy& icrash_strategy is returned after the bool)
--   * callICrash(lp, options, result) fills the ICrashInfo `result` in place.
--   * Overloads told apart by their arguments (PORTING.md, "Overloads"):
--       initialize(idata, options)   here; initialize(lp, solution, lambda) of
--                                    presolve/ICrashUtil (three arguments)
--       checkOptions(lp, options)    here when the first argument is a
--                                    HighsLp; otherwise lp_data/HighsOptions'
--                                    checkOptions(report_log_options, option_records)
--       reportOptions(options)       here with one argument (an ICrashOptions);
--                                    otherwise lp_data/HighsOptions' reportOptions
--   * The clock of the original (std::chrono) is H.getWallTime() when it is
--     there; without it the times in ICrashInfo are 0.
local H = LibILP.highs

local vec, vecPush, vecCopy, vecNew = H.vec, H.vecPush, H.vecCopy, H.vecNew
local math_abs = math.abs

local kExitTolerance = 0.00000001

H.ICrashStrategy = {
    kPenalty = 0,
    kAdmm = 1,
    kICA = 2,
    kUpdatePenalty = 3,
    kUpdateAdmm = 4,
}
local ICrashStrategy = H.ICrashStrategy

local function struct(name, init)
    local class = {}
    class.__index = class
    H[name] = class
    function class.new(...)
        local self = setmetatable({}, class)
        init(self, ...)
        return self
    end
    return class
end

struct("ICrashIterationDetails", function(self, num, weight, lambda_norm_2, lp_objective, quadratic_objective,
                                          residual_norm_2, time)
    self.num = num or 0
    self.weight = weight or 0

    self.lambda_norm_2 = lambda_norm_2 or 0

    self.lp_objective = lp_objective or 0
    self.quadratic_objective = quadratic_objective or 0
    self.residual_norm_2 = residual_norm_2 or 0

    self.time = time or 0
end)

struct("ICrashInfo", function(self)
    self.num_iterations = 0

    self.final_lp_objective = 0
    self.final_quadratic_objective = 0
    self.final_residual_norm_2 = 0

    self.starting_weight = 0
    self.final_weight = 0

    self.details = vec()
    self.x_values = vec()

    self.total_time = 0
end)

struct("ICrashOptions", function(self)
    self.dualize = false
    self.strategy = ICrashStrategy.kPenalty
    self.starting_weight = 0
    self.iterations = 0
    self.approximate_minimization_iterations = 0
    self.exact = false
    self.breakpoints = false -- gets ignored if exact is set to true
    self.log_options = H.HighsLogOptions and H.HighsLogOptions.new() or nil
end)

-- Quadratic(HighsLp lp_, ICrashOptions options_): lp_ is taken by value
struct("Quadratic", function(self, lp_, options_)
    self.lp = lp_
    self.options = options_
    self.details = vec()

    self.xk = H.HighsSolution.new()

    self.lp_objective = 0.0
    self.quadratic_objective = 0.0
    self.residual = vec()
    self.residual_norm_2 = 0.0

    self.mu = 0.0
    self.lambda = vec()
end)

local function wallTime()
    if H.getWallTime then return H.getWallTime() end
    return 0
end

local function log(options, text)
    H.highsLogUser(options.log_options, H.HighsLogType.kInfo, "%s", text)
end

-- bool parseICrashStrategy(const std::string& strategy, ICrashStrategy& icrash_strategy)
function H.parseICrashStrategy(strategy)
    local lower = H.trim(strategy)
    lower = lower:lower()

    if lower == "penalty" then
        return true, ICrashStrategy.kPenalty
    elseif lower == "admm" then
        return true, ICrashStrategy.kAdmm
    elseif lower == "ica" then
        return true, ICrashStrategy.kICA
    elseif lower == "update_penalty" then
        return true, ICrashStrategy.kUpdatePenalty
    elseif lower == "update_admm" then
        return true, ICrashStrategy.kUpdateAdmm
    end
    return false
end

local function checkOptionsICrash(lp, options)
    if options.exact then
        log(options, "ICrashError: exact subproblem solution not available " .. "at the moment.\n")
        return false
    end

    if options.breakpoints then
        if options.exact then
            log(options, "ICrashError: exact strategy not allowed for " .. "breakpoints minimization.\n")
            return false
        end
        if options.dualize then
            log(options, "ICrashError: breakpoints does not support dualize option.\n")
            return false
        end
        log(options, "ICrashError: breakpoints not implemented yet.\n")
        return false
    end

    return true
end

-- bool checkOptions(const HighsLp& lp, const ICrashOptions& options), beside
-- HighsOptions' checkOptions(report_log_options, option_records)
local checkOptionsHighsOptions = H.checkOptions
function H.checkOptions(a, b, ...)
    if getmetatable(a) == H.HighsLp or getmetatable(b) == H.ICrashOptions then return checkOptionsICrash(a, b) end
    if not checkOptionsHighsOptions then H.notPorted("checkOptions") end
    return checkOptionsHighsOptions(a, b, ...)
end

function H.parseOptions(lp, options)
    local ilp = lp:copy()
    -- HighsLp local_lp; (only used by the code commented out below)
    H.convertToMinimization(ilp)
    if H.isEqualityProblem(ilp) then
        if options.dualize then
            -- status = dualizeEqualityProblem(ilp, local_lp);
            -- if (status == HighsStatus::kOk) {
            --   ilp = local_lp;
            -- } else {
            --   printf("Cannot dualize equality problem\n");
            -- }
        end
    else
        -- not equality problem.
        -- (the transformation into an equality problem is commented out in
        -- the original)
    end

    return H.Quadratic.new(ilp, options)
end

function H.getQuadraticObjective(idata)
    -- c'x
    local quadratic = H.vectorProduct(idata.lp.col_cost_, idata.xk.col_value)

    -- lambda'x
    quadratic = quadratic + H.vectorProduct(idata.lambda, idata.residual)

    -- 1/2mu r'r
    local rtr = H.vectorProduct(idata.residual, idata.lambda)
    quadratic = quadratic + rtr / (2 * idata.mu)

    return quadratic
end

-- bool initialize(Quadratic& idata, const ICrashOptions& options), beside
-- ICrashUtil's initialize(lp, solution, lambda)
-- (whichever of the two files is loaded second keeps the other's overload)
local initializeOther = H.initialize
local function initializeICrashUtil(lp, solution, lambda)
    if not initializeOther then H.notPorted("initialize(lp, solution, lambda) (presolve/ICrashUtil)") end
    return initializeOther(lp, solution, lambda)
end
function H.initialize(a, b, c)
    if c ~= nil then return initializeICrashUtil(a, b, c) end
    local idata, options = a, b
    if not H.initialize(idata.lp, idata.xk, idata.lambda) then return false end

    idata.mu = options.starting_weight

    -- Maybe other values for x0.
    return true
end

function H.update(idata)
    -- lp_objective
    idata.lp_objective = H.vectorProduct(idata.lp.col_cost_, idata.xk.col_value)

    -- residual & residual_norm_2
    H.calculateRowValuesQuad(idata.lp, idata.xk)
    H.updateResidual(idata.options.breakpoints, idata.lp, idata.xk, idata.residual)
    idata.residual_norm_2 = H.getNorm2(idata.residual)

    -- quadratic_objective
    idata.quadratic_objective = idata.lp_objective
    idata.quadratic_objective = idata.quadratic_objective + H.vectorProduct(idata.lambda, idata.residual)
    idata.quadratic_objective = idata.quadratic_objective +
        H.vectorProduct(idata.residual, idata.residual) / (2 * idata.mu)
end

function H.fillDetails(num, idata)
    local lambda_norm_2 = H.getNorm2(idata.lambda)
    return H.ICrashIterationDetails.new(num, idata.mu, lambda_norm_2, idata.lp_objective, idata.quadratic_objective,
        idata.residual_norm_2, 0)
end

function H.fillICrashInfo(n_iterations, result)
    result.num_iterations = n_iterations

    result.final_lp_objective = result.details[n_iterations].lp_objective
    result.final_quadratic_objective = result.details[n_iterations].quadratic_objective
    result.final_residual_norm_2 = result.details[n_iterations].residual_norm_2

    result.starting_weight = result.details[0].weight
    result.final_weight = result.details[n_iterations].weight
end

function H.updateParameters(idata, options, iteration)
    if iteration == 1 then return end

    -- The other strategies are WIP.
    local strategy = options.strategy
    if strategy == ICrashStrategy.kPenalty then
        idata.mu = 0.1 * idata.mu
    elseif strategy == ICrashStrategy.kAdmm then
        log(options, "ICrashError: ADMM parameter update not implemented yet.")
    elseif strategy == ICrashStrategy.kICA then
        -- Update mu every third iteration, otherwise update lambda.
        if iteration % 3 == 0 then
            idata.mu = 0.1 * idata.mu
        else
            local residual_ica = vecNew(idata.lp.num_row_, 0)
            H.updateResidualIca(idata.lp, idata.xk, residual_ica)
            for row = 0, idata.lp.num_row_ - 1 do idata.lambda[row] = idata.mu * residual_ica[row] end
        end
    elseif strategy == ICrashStrategy.kUpdatePenalty then
        -- Update mu every third iteration, otherwise do nothing.
        if iteration % 3 == 0 then idata.mu = 0.1 * idata.mu end
    elseif strategy == ICrashStrategy.kUpdateAdmm then
        -- Update mu every third iteration, otherwise update lambda.
        if iteration % 3 == 0 then
            idata.mu = 0.1 * idata.mu
        else
            H.calculateRowValuesQuad(idata.lp, idata.xk)
            local residual = vecNew(idata.lp.num_row_, 0)
            H.updateResidualFast(idata.lp, idata.xk, residual)
            for row = 0, idata.lp.num_row_ - 1 do
                -- todo: double check clp.
                idata.lambda[row] = idata.lambda[row] + idata.mu * residual[row]
            end
        end
    end
end

local function solveSubproblemICA(idata, options)
    local minor_iteration_details = false

    local residual_ica = vecNew(idata.lp.num_row_, 0)
    H.updateResidualIca(idata.lp, idata.xk, residual_ica)
    local objective_ica = 0

    local start_ = idata.lp.a_matrix_.start_
    for k = 0, options.approximate_minimization_iterations - 1 do
        for col = 0, idata.lp.num_col_ - 1 do
            -- determine whether to minimize for col.
            -- if empty skip.
            if start_[col] ~= start_[col + 1] then
                local old_value = idata.xk.col_value[col]
                local _
                _, objective_ica = H.minimizeComponentIca(col, idata.mu, idata.lambda, idata.lp, objective_ica,
                    residual_ica, idata.xk)

                local new_value = idata.xk.col_value[col]
                local delta_x = new_value - old_value
                if minor_iteration_details then
                    local quadratic_objective = H.getQuadraticObjective(idata)
                    H.printMinorIterationDetails(k, col, idata.xk.col_value[col] - delta_x, delta_x, objective_ica,
                        residual_ica, quadratic_objective, options.log_options)
                end
            end
        end
        H.tick()

        -- code below just for checking. Can comment out later if speed up is
        -- needed. (it only feeds an assert, which is dropped)
    end
end

local function solveSubproblemQP(idata, options)
    local minor_iteration_details = false

    H.calculateRowValuesQuad(idata.lp, idata.xk)
    local residual = vecNew(idata.lp.num_row_, 0)
    H.updateResidualFast(idata.lp, idata.xk, residual)
    local objective = 0

    local start_ = idata.lp.a_matrix_.start_
    -- todo: Ax = rv
    for k = 0, options.approximate_minimization_iterations - 1 do
        for col = 0, idata.lp.num_col_ - 1 do
            -- determine whether to minimize for col.
            -- if empty skip.
            if start_[col] ~= start_[col + 1] then
                local old_value = idata.xk.col_value[col]
                local _
                _, objective = H.minimizeComponentQP(col, idata.mu, idata.lp, objective, residual, idata.xk)

                local new_value = idata.xk.col_value[col]
                local delta_x = new_value - old_value
                if minor_iteration_details then
                    local quadratic_objective = H.getQuadraticObjective(idata)
                    H.printMinorIterationDetails(k, col, idata.xk.col_value[col] - delta_x, delta_x, objective,
                        residual, quadratic_objective, options.log_options)
                end
            end
        end
        H.tick()
    end
end

function H.solveSubproblem(idata, options)
    local strategy = options.strategy
    if strategy == ICrashStrategy.kUpdatePenalty or strategy == ICrashStrategy.kUpdateAdmm or
        strategy == ICrashStrategy.kICA then
        solveSubproblemICA(idata, options)
    elseif strategy == ICrashStrategy.kPenalty then
        solveSubproblemQP(idata, options)
    else
        log(options, "ICrashError: not implemented yet.\n")
        return false
    end
    return true
end

function H.reportSubproblem(options, idata, iteration)
    local text
    -- Report outcome.
    if iteration == 0 then
        text = ("Iteration %3d: objective %3.2f residual %5.2e\n"):format(0, idata.lp_objective,
            idata.residual_norm_2)
    else
        text = ("Iter %3d, mu %g, c'x %.5e, res %.5e, quad_obj %.5e\n"):format(iteration, idata.mu,
            idata.lp_objective, idata.residual_norm_2, idata.quadratic_objective)
    end
    log(options, text)
end

function H.ICrashtrategyToString(strategy)
    if strategy == ICrashStrategy.kPenalty then
        return "Penalty"
    elseif strategy == ICrashStrategy.kAdmm then
        return "ADMM"
    elseif strategy == ICrashStrategy.kICA then
        return "ICA"
    elseif strategy == ICrashStrategy.kUpdatePenalty then
        return "UpdatePenalty"
    elseif strategy == ICrashStrategy.kUpdateAdmm then
        return "UpdateAdmm"
    end
    return "ICrashError: Unknown strategy.\n"
end

local function reportOptionsICrash(options)
    local parts = {
        "ICrashOptions \n",
        "dualize: ", tostring(options.dualize), "\n",
        "strategy: ", H.ICrashtrategyToString(options.strategy), "\n",
        "starting_weight: ", ("%e"):format(options.starting_weight), "\n",
        "iterations: ", ("%d"):format(options.iterations), "\n",
    }
    if not options.exact then
        parts[#parts + 1] = ("approximate_minimization_iterations: %d\n"):format(
            options.approximate_minimization_iterations)
        parts[#parts + 1] = "breakpoints: " .. tostring(options.breakpoints) .. "\n"
    else
        parts[#parts + 1] = "exact: true\n"
    end
    parts[#parts + 1] = "\n"
    log(options, table.concat(parts))
end

-- void reportOptions(const ICrashOptions& options), beside HighsOptions' reportOptions
local reportOptionsHighsOptions = H.reportOptions
function H.reportOptions(...)
    local options = ...
    if select("#", ...) == 1 and getmetatable(options) == H.ICrashOptions then return reportOptionsICrash(options) end
    if not reportOptionsHighsOptions then H.notPorted("reportOptions") end
    return reportOptionsHighsOptions(...)
end

function H.callICrash(lp, options, result)
    if not checkOptionsICrash(lp, options) then return H.HighsStatus.kError end

    -- Initialize data structures and initial values.
    local idata = H.parseOptions(lp, options)
    reportOptionsICrash(options)
    H.initialize(idata, options)
    H.update(idata)
    H.reportSubproblem(options, idata, 0)
    vecPush(idata.details, H.fillDetails(0, idata))

    local residual_0 = idata.residual_norm_2
    -- Initialize clocks.
    local start = wallTime()
    local start_iteration, end_iteration

    -- Main loop.
    local iteration = 1
    while iteration <= options.iterations do
        H.updateParameters(idata, options, iteration)

        -- Solve subproblem.
        start_iteration = wallTime()
        local success = H.solveSubproblem(idata, options)
        if not success then return H.HighsStatus.kError end
        end_iteration = wallTime()
        local elapsed_seconds = end_iteration - start_iteration

        H.update(idata)

        H.reportSubproblem(options, idata, iteration)
        vecPush(idata.details, H.fillDetails(iteration, idata))
        idata.details[iteration].time = elapsed_seconds

        -- Exit if feasible.
        if idata.residual_norm_2 < kExitTolerance then
            H.highsLogUser(options.log_options, H.HighsLogType.kInfo,
                "Solution feasible within exit tolerance: %g\n", kExitTolerance)
            iteration = iteration + 1
            break
        end

        -- Exit if residual much larger
        if idata.residual_norm_2 > (5.0 * residual_0) then
            log(options, "Residual growing too large: exit iCrash\n")
            return H.HighsStatus.kError
        end
        iteration = iteration + 1
    end
    -- Fill in return values.
    iteration = iteration - 1
    result.details = idata.details
    H.fillICrashInfo(iteration, result)
    result.x_values = vecCopy(idata.xk.col_value)

    local end_ = wallTime()
    result.total_time = end_ - start

    H.highsLogUser(options.log_options, H.HighsLogType.kInfo,
        "\nICrash finished successfully after: %.3g sec.\n", result.total_time)

    return H.HighsStatus.kOk
end
