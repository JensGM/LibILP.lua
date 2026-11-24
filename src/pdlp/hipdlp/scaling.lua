-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/hipdlp/scaling.cc and scaling.hpp, HiGHS 1.16.0. MIT licence.
--
-- The scaling of HiPDLP, in the class H.Scaling (Scaling.new()). passLp and
-- passParams keep the table they are given (a pointer in C++). The
-- highsLogDev messages are dropped; where the original logs an error and
-- asserts (an unsupported Ruiz norm, a PC alpha outside [0, 2]) the port
-- goes on, as a release build of HiGHS does.
local H = LibILP.highs

local vecAssign = H.vecAssign
local vecNew = H.vecNew
local math_abs, math_sqrt = math.abs, math.sqrt
local INFINITY = math.huge
local kHighsInf = H.kHighsInf

local function stdmax(a, b) if a < b then return b end return a end

local Scaling = {}
Scaling.__index = Scaling
H.Scaling = Scaling

function Scaling.new()
    return setmetatable({
        lp_ = nil,
        params_ = nil,
        col_scale_ = H.vec(),
        row_scale_ = H.vec(),
        is_scaled_ = false,
        norm_cost_ = 0,
        norm_rhs_ = 0,
        debug_pdlp_log_file_ = nil,
        debug_pdlp_data_ = nil,
    }, Scaling)
end

function Scaling:passLp(lp) self.lp_ = lp end
function Scaling:passParams(params) self.params_ = params end
function Scaling:passDebugPdlpLogFile(debug_pdlp_log_file) self.debug_pdlp_log_file_ = debug_pdlp_log_file end
function Scaling:passDebugPdlpData(debug_pdlp_data) self.debug_pdlp_data_ = debug_pdlp_data end
function Scaling:isScaled() return self.is_scaled_ end
function Scaling:getColScaling() return self.col_scale_ end
function Scaling:getRowScaling() return self.row_scale_ end
function Scaling:getNormCost() return self.norm_cost_ end
function Scaling:getNormRhs() return self.norm_rhs_ end

function Scaling:initialize(lp)
    vecAssign(self.col_scale_, lp.num_col_, 1.0)
    vecAssign(self.row_scale_, lp.num_row_, 1.0)
    self.is_scaled_ = false

    -- use linalg to compute norms
    self.norm_cost_ = H.linalg.computeCostNorm(lp, 2.0)
    self.norm_rhs_ = H.linalg.computeRhsNorm(lp, 2.0)
end

function Scaling:scaleProblem()
    self.is_scaled_ = false

    if self.params_.use_ruiz_scaling then
        self:applyRuizScaling()
        self.is_scaled_ = true
    end

    if self.params_.use_pc_scaling then
        self:applyPockChambolleScaling()
        self.is_scaled_ = true
    end

    if self.params_.use_l2_scaling then
        self:applyL2Scaling()
        self.is_scaled_ = true
    end
end

function Scaling:applyRuizScaling()
    local lp_ = self.lp_
    local params_ = self.params_
    local current_col_scaling = vecNew(lp_.num_col_, 0.0)
    local current_row_scaling = vecNew(lp_.num_row_, 0.0)
    local start, index, value = lp_.a_matrix_.start_, lp_.a_matrix_.index_, lp_.a_matrix_.value_

    for iter = 0, params_.ruiz_iterations - 1 do
        -- Reset current scaling factors
        for i = 0, lp_.num_col_ - 1 do current_col_scaling[i] = 0.0 end
        for i = 0, lp_.num_row_ - 1 do current_row_scaling[i] = 0.0 end

        -- Compute column norms (norm of each column)
        for col = 0, lp_.num_col_ - 1 do
            -- (the original copies the column's values into a vector first)
            local count = start[col + 1] - start[col]
            if count > 0 then
                current_col_scaling[col] = math_sqrt(self:computeNorm(value, count, params_.ruiz_norm, start[col]))
            end

            if current_col_scaling[col] == 0.0 then current_col_scaling[col] = 1.0 end
        end

        -- Compute row norms (infinity norm for rows)
        -- (if ruiz_norm is not INFINITY, the original logs an error and asserts)
        if params_.ruiz_norm == INFINITY then
            -- For infinity norm, find max absolute value in each row
            for col = 0, lp_.num_col_ - 1 do
                for el = start[col], start[col + 1] - 1 do
                    local row = index[el]
                    local abs_val = math_abs(value[el])
                    current_row_scaling[row] = stdmax(current_row_scaling[row], abs_val)
                end
            end

            for row = 0, lp_.num_row_ - 1 do
                if current_row_scaling[row] == 0.0 then
                    current_row_scaling[row] = 1.0
                else
                    current_row_scaling[row] = math_sqrt(current_row_scaling[row])
                end
            end
        end

        -- Apply the scaling
        self:applyScaling(current_col_scaling, current_row_scaling)

        -- Update cumulative scaling factors
        for i = 0, lp_.num_col_ - 1 do
            self.col_scale_[i] = self.col_scale_[i] * current_col_scaling[i]
        end
        for i = 0, lp_.num_row_ - 1 do
            self.row_scale_[i] = self.row_scale_[i] * current_row_scaling[i]
        end
    end
end

function Scaling:applyPockChambolleScaling()
    local lp_ = self.lp_
    local params_ = self.params_
    -- (if pc_alpha is not in [0, 2], the original logs an error and asserts)

    local current_col_scaling = vecNew(lp_.num_col_, 0.0)
    local current_row_scaling = vecNew(lp_.num_row_, 0.0)
    local start, index, value = lp_.a_matrix_.start_, lp_.a_matrix_.index_, lp_.a_matrix_.value_

    -- Compute column scaling: (sum |A_ij|^alpha)^(1/alpha)
    for col = 0, lp_.num_col_ - 1 do
        for el = start[col], start[col + 1] - 1 do
            current_col_scaling[col] = current_col_scaling[col] + math_abs(value[el]) ^ params_.pc_alpha
        end

        if current_col_scaling[col] > 0.0 then
            current_col_scaling[col] = math_sqrt(current_col_scaling[col] ^ (1.0 / params_.pc_alpha))
        else
            current_col_scaling[col] = 1.0
        end
    end

    -- Compute row scaling: (sum |A_ij|^(2-alpha))^(1/(2-alpha))
    for col = 0, lp_.num_col_ - 1 do
        for el = start[col], start[col + 1] - 1 do
            local row = index[el]
            current_row_scaling[row] = current_row_scaling[row] + math_abs(value[el]) ^ (2.0 - params_.pc_alpha)
        end
    end

    for row = 0, lp_.num_row_ - 1 do
        if current_row_scaling[row] > 0.0 then
            current_row_scaling[row] = math_sqrt(current_row_scaling[row] ^ (1.0 / (2.0 - params_.pc_alpha)))
        else
            current_row_scaling[row] = 1.0
        end
    end

    -- Apply the scaling
    self:applyScaling(current_col_scaling, current_row_scaling)

    -- Update cumulative scaling factors
    for i = 0, lp_.num_col_ - 1 do
        self.col_scale_[i] = self.col_scale_[i] * current_col_scaling[i]
    end
    for i = 0, lp_.num_row_ - 1 do
        self.row_scale_[i] = self.row_scale_[i] * current_row_scaling[i]
    end
end

function Scaling:applyL2Scaling()
    local lp_ = self.lp_
    local current_col_scaling = vecNew(lp_.num_col_, 1.0)
    local current_row_scaling = vecNew(lp_.num_row_, 0.0)
    local start, index, value = lp_.a_matrix_.start_, lp_.a_matrix_.index_, lp_.a_matrix_.value_

    -- Compute L2 norm of each column
    for col = 0, lp_.num_col_ - 1 do
        local sum_sq = 0.0
        for el = start[col], start[col + 1] - 1 do
            sum_sq = sum_sq + value[el] * value[el]
        end

        if sum_sq > 0.0 then
            current_col_scaling[col] = math_sqrt(math_sqrt(sum_sq))
        else
            current_col_scaling[col] = 1.0
        end
    end

    -- Compute L2 norm of each row
    for col = 0, lp_.num_col_ - 1 do
        for el = start[col], start[col + 1] - 1 do
            local row = index[el]
            current_row_scaling[row] = current_row_scaling[row] + value[el] * value[el]
        end
    end

    for row = 0, lp_.num_row_ - 1 do
        if current_row_scaling[row] > 0.0 then
            current_row_scaling[row] = math_sqrt(math_sqrt(current_row_scaling[row]))
        else
            current_row_scaling[row] = 1.0
        end
    end

    -- Apply the scaling
    self:applyScaling(current_col_scaling, current_row_scaling)

    -- Update cumulative scaling factors
    for i = 0, lp_.num_col_ - 1 do
        self.col_scale_[i] = self.col_scale_[i] * current_col_scaling[i]
    end
    for i = 0, lp_.num_row_ - 1 do
        self.row_scale_[i] = self.row_scale_[i] * current_row_scaling[i]
    end
end

function Scaling:applyScaling(col_scaling, row_scaling)
    local lp_ = self.lp_
    -- Scale cost vector: c_scaled = c / col_scaling
    for i = 0, lp_.num_col_ - 1 do
        lp_.col_cost_[i] = lp_.col_cost_[i] / col_scaling[i]
    end

    -- Scale column bounds: l_scaled = l * col_scaling, u_scaled = u * col_scaling
    for i = 0, lp_.num_col_ - 1 do
        if lp_.col_lower_[i] > -kHighsInf then lp_.col_lower_[i] = lp_.col_lower_[i] * col_scaling[i] end
        if lp_.col_upper_[i] < kHighsInf then lp_.col_upper_[i] = lp_.col_upper_[i] * col_scaling[i] end
    end

    -- Scale row bounds: b_scaled = b / row_scaling
    for i = 0, lp_.num_row_ - 1 do
        if lp_.row_lower_[i] > -kHighsInf then lp_.row_lower_[i] = lp_.row_lower_[i] / row_scaling[i] end
        if lp_.row_upper_[i] < kHighsInf then lp_.row_upper_[i] = lp_.row_upper_[i] / row_scaling[i] end
    end

    -- Scale matrix: A_scaled = diag(1/row_scaling) * A * diag(1/col_scaling)
    local start, index, value = lp_.a_matrix_.start_, lp_.a_matrix_.index_, lp_.a_matrix_.value_
    for col = 0, lp_.num_col_ - 1 do
        for el = start[col], start[col + 1] - 1 do
            local row = index[el]
            value[el] = value[el] / (row_scaling[row] * col_scaling[col])
        end
    end

    -- TO DO: Scale offset
end

function Scaling:unscaleSolution(x, y)
    if not self.is_scaled_ then return end

    -- Unscale primal variables: x_original = x_scaled / col_scale
    for i = 0, x.n - 1 do x[i] = x[i] / self.col_scale_[i] end

    -- Unscale dual variables: y_original = y_scaled / row_scale
    for i = 0, y.n - 1 do y[i] = y[i] / self.row_scale_[i] end
end

-- double computeNorm(const double* values, HighsInt size, double norm_type): off is the
-- offset of the first value
function Scaling:computeNorm(values, size, norm_type, off)
    off = off or 0
    if norm_type == INFINITY then
        local max_val = 0.0
        for i = off, off + size - 1 do
            max_val = stdmax(max_val, math_abs(values[i]))
        end
        return max_val
    elseif norm_type == 2.0 then
        local sum_sq = 0.0
        for i = off, off + size - 1 do
            sum_sq = sum_sq + values[i] * values[i]
        end
        return math_sqrt(sum_sq)
    else
        -- General p-norm
        local sum = 0.0
        for i = off, off + size - 1 do
            sum = sum + math_abs(values[i]) ^ norm_type
        end
        return sum ^ (1.0 / norm_type)
    end
end
