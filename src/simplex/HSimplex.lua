-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HSimplex.h and HSimplex.cpp, HiGHS 1.16.0. MIT licence.
--
-- Free functions of the simplex solvers, and the methods of SimplexBasis (the struct is declared
-- in simplex/SimplexStruct.lua).
--
-- Calling conventions of this file:
--
--   * appendNonbasicColsToBasis(lp, basis, XnumNewCol) and appendBasicRowsToBasis(lp, basis,
--     XnumNewRow) are overloaded for a HighsBasis and a SimplexBasis: told apart by the basis (a
--     SimplexBasis has nonbasicFlag_).
--   * cost_scale = scaleSimplexCost(options, lp): `double& cost_scale` is returned.
--   * isBasisRightSize(lp, basis) is overloaded in HiGHS: for a SimplexBasis here, for a HighsBasis
--     in lp_data/HighsSolution.cpp, and both are H.isBasisRightSize. The function of this file takes
--     either, so lp_data/HighsSolution has to be loaded BEFORE this file: the one loaded last is
--     the one in place, and the one of HighsSolution only knows a HighsBasis. (HiGHS itself never
--     calls the overload for a SimplexBasis.)
local H = LibILP.highs

local vecResize, vecClear = H.vecResize, H.vecClear
local abs, floor, log = math.abs, math.floor, math.log
local stdmax, stdmin = H.stdmax, H.stdmin

local HighsBasisStatus = H.HighsBasisStatus
local highs_isInfinity = H.highs_isInfinity
local kNonbasicFlagTrue = H.kNonbasicFlagTrue
local kNonbasicFlagFalse = H.kNonbasicFlagFalse
local kNonbasicMoveUp = H.kNonbasicMoveUp
local kNonbasicMoveDn = H.kNonbasicMoveDn
local kNonbasicMoveZe = H.kNonbasicMoveZe
local kIllegalMoveValue = H.kIllegalMoveValue

local SimplexBasis = H.SimplexBasis

function SimplexBasis:clear()
    self.hash.hi, self.hash.lo = 0, 0
    vecClear(self.basicIndex_)
    vecClear(self.nonbasicFlag_)
    vecClear(self.nonbasicMove_)
    self.debug_id = -1
    self.debug_update_count = -1
    self.debug_origin_name = "None"
end

function SimplexBasis:setup(num_col, num_row)
    self.hash.hi, self.hash.lo = 0, 0
    vecResize(self.basicIndex_, num_row)
    vecResize(self.nonbasicFlag_, num_col + num_row)
    vecResize(self.nonbasicMove_, num_col + num_row)
    self.debug_id = -1
    self.debug_update_count = -1
    self.debug_origin_name = "None"
end

-- void appendNonbasicColsToBasis(HighsLp& lp, HighsBasis& highs_basis, HighsInt XnumNewCol)
-- void appendNonbasicColsToBasis(HighsLp& lp, SimplexBasis& basis, HighsInt XnumNewCol)
function H.appendNonbasicColsToBasis(lp, basis, XnumNewCol)
    if basis.nonbasicFlag_ == nil then
        local highs_basis = basis
        -- Add nonbasic structurals
        if XnumNewCol == 0 then return end
        local newNumCol = lp.num_col_ + XnumNewCol
        vecResize(highs_basis.col_status, newNumCol)
        -- Make any new columns nonbasic
        for iCol = lp.num_col_, newNumCol - 1 do
            if not highs_isInfinity(-lp.col_lower_[iCol]) then
                highs_basis.col_status[iCol] = HighsBasisStatus.kLower
            elseif not highs_isInfinity(lp.col_upper_[iCol]) then
                highs_basis.col_status[iCol] = HighsBasisStatus.kUpper
            else
                highs_basis.col_status[iCol] = HighsBasisStatus.kZero
            end
        end
        return
    end
    -- Add nonbasic structurals
    if XnumNewCol == 0 then return end
    local newNumCol = lp.num_col_ + XnumNewCol
    local newNumTot = newNumCol + lp.num_row_
    local nonbasicFlag_, nonbasicMove_, basicIndex_ = basis.nonbasicFlag_, basis.nonbasicMove_, basis.basicIndex_
    vecResize(nonbasicFlag_, newNumTot)
    vecResize(nonbasicMove_, newNumTot)
    -- Shift the row data in basicIndex, nonbasicFlag and nonbasicMove if
    -- necessary
    for iRow = lp.num_row_ - 1, 0, -1 do
        local iCol = basicIndex_[iRow]
        if iCol >= lp.num_col_ then
            -- This basic variable is a row, so shift its index
            basicIndex_[iRow] = basicIndex_[iRow] + XnumNewCol
        end
        nonbasicFlag_[newNumCol + iRow] = nonbasicFlag_[lp.num_col_ + iRow]
        nonbasicMove_[newNumCol + iRow] = nonbasicMove_[lp.num_col_ + iRow]
    end
    -- Make any new columns nonbasic
    for iCol = lp.num_col_, newNumCol - 1 do
        nonbasicFlag_[iCol] = kNonbasicFlagTrue
        local lower = lp.col_lower_[iCol]
        local upper = lp.col_upper_[iCol]
        local move = kIllegalMoveValue
        if lower == upper then
            -- Fixed
            move = kNonbasicMoveZe
        elseif not highs_isInfinity(-lower) then
            -- Finite lower bound so boxed or lower
            if not highs_isInfinity(upper) then
                -- Finite upper bound so boxed
                if abs(lower) < abs(upper) then
                    move = kNonbasicMoveUp
                else
                    move = kNonbasicMoveDn
                end
            else
                -- Lower (since upper bound is infinite)
                move = kNonbasicMoveUp
            end
        elseif not highs_isInfinity(upper) then
            -- Upper
            move = kNonbasicMoveDn
        else
            -- FREE
            move = kNonbasicMoveZe
        end
        nonbasicMove_[iCol] = move
    end
end

-- void appendBasicRowsToBasis(HighsLp& lp, HighsBasis& highs_basis, HighsInt XnumNewRow)
-- void appendBasicRowsToBasis(HighsLp& lp, SimplexBasis& basis, HighsInt XnumNewRow)
function H.appendBasicRowsToBasis(lp, basis, XnumNewRow)
    if basis.nonbasicFlag_ == nil then
        local highs_basis = basis
        -- Add basic logicals
        if XnumNewRow == 0 then return end
        local newNumRow = lp.num_row_ + XnumNewRow
        vecResize(highs_basis.row_status, newNumRow)
        -- Make the new rows basic
        for iRow = lp.num_row_, newNumRow - 1 do highs_basis.row_status[iRow] = HighsBasisStatus.kBasic end
        return
    end
    -- Add basic logicals
    if XnumNewRow == 0 then return end

    local newNumRow = lp.num_row_ + XnumNewRow
    local newNumTot = lp.num_col_ + newNumRow
    vecResize(basis.nonbasicFlag_, newNumTot)
    vecResize(basis.nonbasicMove_, newNumTot)
    vecResize(basis.basicIndex_, newNumRow)
    -- Make the new rows basic
    for iRow = lp.num_row_, newNumRow - 1 do
        basis.nonbasicFlag_[lp.num_col_ + iRow] = kNonbasicFlagFalse
        basis.nonbasicMove_[lp.num_col_ + iRow] = 0
        basis.basicIndex_[iRow] = lp.num_col_ + iRow
    end
end

function H.getUnscaledInfeasibilities(options, scale, basis, info, highs_info)
    local primal_feasibility_tolerance = options.primal_feasibility_tolerance
    local dual_feasibility_tolerance = options.dual_feasibility_tolerance

    -- Zero the counts of unscaled primal and dual infeasibilities
    local num_primal_infeasibilities = 0
    local max_primal_infeasibility = 0
    local sum_primal_infeasibilities = 0
    local num_dual_infeasibilities = 0
    local max_dual_infeasibility = 0
    local sum_dual_infeasibilities = 0

    local scale_mu = 1.0
    local nonbasicFlag_, nonbasicMove_ = basis.nonbasicFlag_, basis.nonbasicMove_
    local workLower_, workUpper_, workDual_ = info.workLower_, info.workUpper_, info.workDual_
    for iVar = 0, scale.num_col + scale.num_row - 1 do
        -- Look at the dual infeasibilities of nonbasic variables
        -- No dual infeasibility for fixed rows and columns
        if nonbasicFlag_[iVar] ~= kNonbasicFlagFalse and workLower_[iVar] ~= workUpper_[iVar] then
            local col = iVar < scale.num_col
            if col then
                local iCol = iVar
                scale_mu = 1 / (scale.col[iCol] / scale.cost)
            else
                local iRow = iVar - scale.num_col
                scale_mu = scale.row[iRow] * scale.cost
            end
            local dual = workDual_[iVar]
            local lower = workLower_[iVar]
            local upper = workUpper_[iVar]
            local unscaled_dual = dual * scale_mu

            local dual_infeasibility
            if highs_isInfinity(-lower) and highs_isInfinity(upper) then
                -- Free: any nonzero dual value is infeasible
                dual_infeasibility = abs(unscaled_dual)
            else
                -- Not fixed: any dual infeasibility is given by value signed by
                -- nonbasicMove. This assumes that nonbasicMove=0 for fixed
                -- variables
                dual_infeasibility = -nonbasicMove_[iVar] * unscaled_dual
            end
            if dual_infeasibility > 0 then
                if dual_infeasibility >= dual_feasibility_tolerance then
                    num_dual_infeasibilities = num_dual_infeasibilities + 1
                end
                max_dual_infeasibility = stdmax(dual_infeasibility, max_dual_infeasibility)
                sum_dual_infeasibilities = sum_dual_infeasibilities + dual_infeasibility
            end
        end
    end
    -- Look at the primal infeasibilities of basic variables
    local basicIndex_ = basis.basicIndex_
    for ix = 0, scale.num_row - 1 do
        local iVar = basicIndex_[ix]
        local col = iVar < scale.num_col
        if col then
            local iCol = iVar
            scale_mu = scale.col[iCol]
        else
            local iRow = iVar - scale.num_col
            scale_mu = 1 / scale.row[iRow]
        end
        local unscaled_lower = info.baseLower_[ix] * scale_mu
        local unscaled_value = info.baseValue_[ix] * scale_mu
        local unscaled_upper = info.baseUpper_[ix] * scale_mu
        -- @primal_infeasibility calculation
        local primal_infeasibility = 0
        if unscaled_value < unscaled_lower - primal_feasibility_tolerance then
            primal_infeasibility = unscaled_lower - unscaled_value
        elseif unscaled_value > unscaled_upper + primal_feasibility_tolerance then
            primal_infeasibility = unscaled_value - unscaled_upper
        end
        if primal_infeasibility > 0 then
            num_primal_infeasibilities = num_primal_infeasibilities + 1
            max_primal_infeasibility = stdmax(primal_infeasibility, max_primal_infeasibility)
            sum_primal_infeasibilities = sum_primal_infeasibilities + primal_infeasibility
        end
    end
    highs_info.num_primal_infeasibilities = num_primal_infeasibilities
    highs_info.max_primal_infeasibility = max_primal_infeasibility
    highs_info.sum_primal_infeasibilities = sum_primal_infeasibilities
    highs_info.num_dual_infeasibilities = num_dual_infeasibilities
    highs_info.max_dual_infeasibility = max_dual_infeasibility
    highs_info.sum_dual_infeasibilities = sum_dual_infeasibilities
    H.setSolutionStatus(highs_info)
end

function H.setSolutionStatus(highs_info)
    if highs_info.num_primal_infeasibilities < 0 then
        highs_info.primal_solution_status = H.kSolutionStatusNone
    elseif highs_info.num_primal_infeasibilities == 0 then
        highs_info.primal_solution_status = H.kSolutionStatusFeasible
    else
        highs_info.primal_solution_status = H.kSolutionStatusInfeasible
    end
    if highs_info.num_dual_infeasibilities < 0 then
        highs_info.dual_solution_status = H.kSolutionStatusNone
    elseif highs_info.num_dual_infeasibilities == 0 then
        highs_info.dual_solution_status = H.kSolutionStatusFeasible
    else
        highs_info.dual_solution_status = H.kSolutionStatusInfeasible
    end
end

-- SCALING

-- void scaleSimplexCost(const HighsOptions& options, HighsLp& lp, double& cost_scale)
function H.scaleSimplexCost(options, lp)
    -- Scale the costs by no less than minAlwCostScale
    local max_allowed_cost_scale = 2.0 ^ options.allowed_cost_scale_factor
    local max_nonzero_cost = 0
    local col_cost_ = lp.col_cost_
    for iCol = 0, lp.num_col_ - 1 do
        if col_cost_[iCol] ~= 0 then max_nonzero_cost = stdmax(abs(col_cost_[iCol]), max_nonzero_cost) end
    end
    -- Scaling the costs up effectively increases the dual tolerance to
    -- which the problem is solved - so, if the max cost is small the
    -- scaling factor pushes it up by a power of 2 so it's close to 1
    -- Scaling the costs down effectively decreases the dual tolerance
    -- to which the problem is solved - so this can't be done too much
    local cost_scale = 1
    local ln2 = log(2.0)
    -- Scale if the max cost is positive and outside the range [1/16, 16]
    if (max_nonzero_cost > 0) and ((max_nonzero_cost < (1.0 / 16)) or (max_nonzero_cost > 16)) then
        cost_scale = max_nonzero_cost
        cost_scale = 2.0 ^ floor(log(cost_scale) / ln2 + 0.5)
        cost_scale = stdmin(cost_scale, max_allowed_cost_scale)
    end
    if cost_scale == 1 then return cost_scale end
    -- Scale the costs (and record of max_nonzero_cost) by cost_scale, being at
    -- most max_allowed_cost_scale
    for iCol = 0, lp.num_col_ - 1 do col_cost_[iCol] = col_cost_[iCol] / cost_scale end
    return cost_scale
end

function H.unscaleSimplexCost(lp, cost_scale)
    local col_cost_ = lp.col_cost_
    for iCol = 0, lp.num_col_ - 1 do col_cost_[iCol] = col_cost_[iCol] * cost_scale end
end

-- bool isBasisRightSize(const HighsLp& lp, const SimplexBasis& basis)
--
-- The overload for a HighsBasis is in lp_data/HighsSolution.cpp. If that file is loaded already,
-- its function is called for a HighsBasis; otherwise its two lines are here.
local isHighsBasisRightSize = H.isBasisRightSize

function H.isBasisRightSize(lp, basis)
    if basis.nonbasicFlag_ == nil then
        if isHighsBasisRightSize then return isHighsBasisRightSize(lp, basis) end
        return basis.col_status.n == lp.num_col_ and basis.row_status.n == lp.num_row_
    end
    local right_size = true
    right_size = basis.nonbasicFlag_.n == lp.num_col_ + lp.num_row_ and right_size
    right_size = basis.nonbasicMove_.n == lp.num_col_ + lp.num_row_ and right_size
    right_size = basis.basicIndex_.n == lp.num_row_ and right_size
    return right_size
end
