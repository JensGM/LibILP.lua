-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/ICrashUtil.cpp and ICrashUtil.h, HiGHS 1.16.0. MIT licence.
--
-- Free functions in H, under their HiGHS names. Calling conventions:
--   * double& objective is an in-out scalar: minimizeComponentQP and
--     minimizeComponentIca return delta_x, objective (the declared return
--     value first).
--   * initialize(lp, solution, lambda) is the overload of ICrashUtil.h; the
--     overload initialize(idata, options) of ICrash.h is told apart by the
--     number of arguments (presolve/ICrash.lua).
--   * printMinorIterationDetails logs through highsLogUser.
local H = LibILP.highs

local vecResize, vecAssign, vecClear = H.vecResize, H.vecAssign, H.vecClear
local math_abs, math_min, math_max = math.abs, math.min, math.max

function H.convertToMinimization(lp)
    if lp.sense_ ~= H.ObjSense.kMinimize then
        for col = 0, lp.num_col_ - 1 do lp.col_cost_[col] = -lp.col_cost_[col] end
    end
end

function H.isEqualityProblem(lp)
    for row = 0, lp.num_row_ - 1 do
        if lp.row_lower_[row] ~= lp.row_upper_[row] then return false end
    end

    return true
end

function H.vectorProduct(v1, v2)
    local sum = 0
    for i = 0, v1.n - 1 do sum = sum + v1[i] * v2[i] end
    return sum
end

-- Calculates value of A^t*v in result.
function H.muptiplyByTranspose(lp, v, result)
    vecAssign(result, lp.num_col_, 0)
    local start_, index_, value_ = lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_
    for col = 0, lp.num_col_ - 1 do
        for k = start_[col], start_[col + 1] - 1 do
            local row = index_[k]
            result[col] = result[col] + value_[k] * v[row]
        end
    end
end

function H.printMinorIterationDetails(iteration, col, old_value, update, ctx, r, quadratic_objective, options)
    local rnorm = H.getNorm2(r)
    local text = ("iter %.6g, col %.6g, update %.6g, old_value %.6g, new_value %.6g, ctx %.6g, r %.6g, " ..
        "quadratic_objective %.6g\n"):format(iteration, col, update, old_value, old_value + update, ctx, rnorm,
        quadratic_objective)
    H.highsLogUser(options, H.HighsLogType.kInfo, "%s", text)
end

-- bool initialize(const HighsLp& lp, HighsSolution& solution, std::vector<double>& lambda)
-- (the overload initialize(idata, options) of presolve/ICrash, if that file
-- was loaded first, is kept for two arguments)
local initializeOther = H.initialize
function H.initialize(lp, solution, lambda)
    if lambda == nil and initializeOther then return initializeOther(lp, solution) end
    -- Clear and resize primal column solution.
    solution:clear()
    vecResize(solution.col_value, lp.num_col_)

    for col = 0, lp.num_col_ - 1 do
        if lp.col_lower_[col] <= 0 and lp.col_upper_[col] >= 0 then
            solution.col_value[col] = 0
        elseif lp.col_lower_[col] > 0 then
            solution.col_value[col] = lp.col_lower_[col]
        elseif lp.col_upper_[col] < 0 then
            solution.col_value[col] = lp.col_upper_[col]
        else
            -- (printf("ICrash error: setting initial value for column %d\n", col) is dropped)
            return false
        end
    end

    vecResize(lambda, lp.num_row_)
    vecAssign(lambda, lp.num_row_, 0)

    return true
end

-- double minimizeComponentQP(const int col, const double mu, const HighsLp& lp,
--                            double& objective, std::vector<double>& residual, HighsSolution& sol)
-- returns delta_x, objective
function H.minimizeComponentQP(col, mu, lp, objective, residual, sol)
    -- Minimize quadratic for column col.

    -- Formulas for a and b when minimizing for x_j
    -- a = (1/(2*mu)) * sum_i a_ij^2
    -- b = -(1/(2*mu)) sum_i (2 * a_ij * (sum_{k!=j} a_ik * x_k - b_i))
    -- b / 2 = -(1/(2*mu)) sum_i (2 * a_ij
    local a = 0.0
    local b = 0.0
    local start_, index_, value_ = lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_

    for k = start_[col], start_[col + 1] - 1 do
        local row = index_[k]
        a = a + value_[k] * value_[k]
        -- matlab but with b = b / 2
        local bracket = -residual[row] - value_[k] * sol.col_value[col]
        -- clp minimizing for delta_x
        -- double bracket_clp = - residual_[row];
        b = b + value_[k] * bracket
    end

    a = (0.5 / mu) * a
    b = (0.5 / mu) * b + 0.5 * lp.col_cost_[col]

    local theta = -b / a
    local delta_x = 0

    -- matlab
    local new_x
    if theta > 0 then
        new_x = math_min(theta, lp.col_upper_[col])
    else
        new_x = math_max(theta, lp.col_lower_[col])
    end
    delta_x = new_x - sol.col_value[col]

    sol.col_value[col] = sol.col_value[col] + delta_x

    -- Update objective, row_value, residual after each component update.
    objective = objective + lp.col_cost_[col] * delta_x
    for k = start_[col], start_[col + 1] - 1 do
        local row = index_[k]
        sol.row_value[row] = sol.row_value[row] + value_[k] * delta_x
        residual[row] = math_abs(lp.row_upper_[row] - sol.row_value[row])
    end

    return delta_x, objective
end

-- double minimizeComponentIca(const int col, const double mu, const std::vector<double>& lambda,
--                             const HighsLp& lp, double& objective, std::vector<double>& residual,
--                             HighsSolution& sol)
-- returns delta_x, objective
function H.minimizeComponentIca(col, mu, lambda, lp, objective, residual, sol)
    -- Minimize quadratic for column col.

    -- Formulas for a and b when minimizing for x_j
    -- a = (1/(2*mu)) * sum_i a_ij^2
    -- b = -(1/(2*mu)) sum_i (2 * a_ij * (sum_{k!=j} a_ik * x_k - b_i)) + c_j (\)
    --     + sum_i a_ij * lambda_i
    -- b / 2 = -(1/(2*mu)) sum_i (2 * a_ij
    local a = 0.0
    local b = 0.0
    local start_, index_, value_ = lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_

    for k = start_[col], start_[col + 1] - 1 do
        local row = index_[k]
        a = a + value_[k] * value_[k]
        -- matlab but with b = b / 2
        local bracket = -residual[row] - value_[k] * sol.col_value[col]
        bracket = bracket + lambda[row]
        -- clp minimizing for delta_x
        -- double bracket_clp = - residual_[row];
        b = b + value_[k] * bracket
    end

    a = (0.5 / mu) * a
    b = (0.5 / mu) * b + 0.5 * lp.col_cost_[col]

    local theta = -b / a
    local delta_x = 0

    -- matlab
    local new_x
    if theta > 0 then
        new_x = math_min(theta, lp.col_upper_[col])
    else
        new_x = math_max(theta, lp.col_lower_[col])
    end
    delta_x = new_x - sol.col_value[col]

    sol.col_value[col] = sol.col_value[col] + delta_x

    -- Update objective, row_value, residual after each component update.
    objective = objective + lp.col_cost_[col] * delta_x
    for k = start_[col], start_[col + 1] - 1 do
        local row = index_[k]
        residual[row] = residual[row] - value_[k] * delta_x
        sol.row_value[row] = sol.row_value[row] + value_[k] * delta_x
        -- residual[row] = fabs(lp.row_upper_[row] - sol.row_value[row]); # ~~~
    end

    return delta_x, objective
end

-- todo: (declared in ICrashUtil.h, defined nowhere in HiGHS)
function H.minimizeComponentBreakpoints()
    H.notPorted("minimizeComponentBreakpoints (not defined in HiGHS)")
end

function H.updateResidual(piecewise, lp, sol, residual)
    vecClear(residual)
    vecAssign(residual, lp.num_row_, 0)

    if not piecewise then
        for row = 0, lp.num_row_ - 1 do
            residual[row] = math_abs(lp.row_upper_[row] - sol.row_value[row])
        end
    else
        -- piecewise
        for row = 0, lp.num_row_ - 1 do
            local value = 0
            if sol.row_value[row] <= lp.row_lower_[row] then
                value = lp.row_lower_[row] - sol.row_value[row]
            elseif sol.row_value[row] >= lp.row_upper_[row] then
                value = sol.row_value[row] - lp.row_upper_[row]
            end

            residual[row] = value
        end
    end
end

function H.updateResidualFast(lp, sol, residual)
    for row = 0, lp.num_row_ - 1 do
        residual[row] = math_abs(lp.row_upper_[row] - sol.row_value[row])
    end
end

-- Allows negative residuals
function H.updateResidualIca(lp, sol, residual)
    for row = 0, lp.num_row_ - 1 do residual[row] = lp.row_upper_[row] - sol.row_value[row] end
end
