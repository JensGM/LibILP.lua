-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveImpliedInts.cpp, HiGHS 1.16.0. MIT licence.
--
-- Methods of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- isImpliedIntegral, isImpliedInteger and convertImpliedInteger return an
-- HPresolve::StatusResult (HPresolve.StatusResult.new(flag or result);
-- bool(sr) is sr:flag(), Result(sr) is sr:result()).
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveImpliedInts.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsInf = H.kHighsInf
local HighsVarType = H.HighsVarType
local math_abs, math_floor, math_ceil = math.abs, math.floor, math.ceil

-- StatusResult(x) is StatusResult.new(x)
local StatusResult = HPresolve.StatusResult.new

local function fractionality(x) return (H.fractionality(x)) end

function HPresolve:isImpliedIntegral(col)
    -- check if the integer constraint on a variable is implied by the model
    local model = self.model
    local primal_feastol = self.primal_feastol
    local rowsize, rowsizeInteger = self.rowsize, self.rowsizeInteger
    local runDualDetection = true

    for index, value in self:getColumnVector(col):iter() do
        -- if not all other columns are integer, skip row and also do not try the
        -- dual detection in the second loop as it must hold for all rows
        if rowsize[index] < 2 or rowsizeInteger[index] < rowsize[index] then
            runDualDetection = false
        else
            local rowLower = self:isImpliedEquationAtUpper(index) and model.row_upper_[index] or model.row_lower_[index]

            local rowUpper = self:isImpliedEquationAtLower(index) and model.row_lower_[index] or model.row_upper_[index]

            if rowUpper == rowLower then
                -- if there is an equation the dual detection does not need to be tried
                runDualDetection = false
                local scale = 1.0 / value

                if self:rowCoefficientsIntegral(index, scale) then
                    if fractionality(rowLower * scale) > primal_feastol then
                        return StatusResult(Result.kPrimalInfeasible)
                    end

                    return StatusResult(true)
                end
            end
        end
    end

    if not runDualDetection then return StatusResult(false) end

    for index, value in self:getColumnVector(col):iter() do
        local scale = 1.0 / value
        -- if row coefficients are not integral, variable is not (implied) integral
        if not self:rowCoefficientsIntegral(index, scale) then return StatusResult(false) end
        if model.row_upper_[index] ~= kHighsInf then
            -- right-hand side: scale, round down and unscale again
            local rUpper = math_abs(value) * math_floor(model.row_upper_[index] * math_abs(scale) + primal_feastol)
            -- check if modification is large enough
            if math_abs(model.row_upper_[index] - rUpper) > self.options.small_matrix_value then
                self:changeRowUpper(index, rUpper)
            end
        end
        if model.row_lower_[index] ~= -kHighsInf then
            -- left-hand side: scale, round up and unscale again
            local rLower = math_abs(value) * math_ceil(model.row_lower_[index] * math_abs(scale) - primal_feastol)
            -- check if modification is large enough
            if math_abs(model.row_lower_[index] - rLower) > self.options.small_matrix_value then
                self:changeRowLower(index, rLower)
            end
        end
    end

    return StatusResult(true)
end

function HPresolve:isImpliedInteger(col)
    -- check if a continuous variable is implied integer
    local model = self.model
    local options = self.options
    local primal_feastol = self.primal_feastol
    local rowsize, rowsizeInteger, rowsizeImplInt = self.rowsize, self.rowsizeInteger, self.rowsizeImplInt
    local runDualDetection = true

    for index, value in self:getColumnVector(col):iter() do
        -- if not all other columns are integer, skip row and also do not try the
        -- dual detection in the second loop as it must hold for all rows
        if rowsize[index] < 2 or rowsizeInteger[index] + rowsizeImplInt[index] < rowsize[index] - 1 then
            runDualDetection = false
        else
            local rowLower = self:isImpliedEquationAtUpper(index) and model.row_upper_[index] or model.row_lower_[index]

            local rowUpper = self:isImpliedEquationAtLower(index) and model.row_lower_[index] or model.row_upper_[index]

            if rowUpper == rowLower then
                -- if there is an equation the dual detection does not need to be tried
                runDualDetection = false
                local scale = 1.0 / value

                if not (fractionality(rowLower * scale) > primal_feastol) and
                    self:rowCoefficientsIntegral(index, scale) then
                    return StatusResult(true)
                end
            end
        end
    end

    if not runDualDetection then return StatusResult(false) end

    if (model.col_lower_[col] ~= -kHighsInf and fractionality(model.col_lower_[col]) > options.small_matrix_value) or
        (model.col_upper_[col] ~= kHighsInf and fractionality(model.col_upper_[col]) > options.small_matrix_value) then
        return StatusResult(false)
    end

    for index, value in self:getColumnVector(col):iter() do
        local scale = 1.0 / value
        if model.row_upper_[index] ~= kHighsInf and fractionality(model.row_upper_[index] * scale) > primal_feastol then
            return StatusResult(false)
        end

        if model.row_lower_[index] ~= -kHighsInf and fractionality(model.row_lower_[index] * scale) > primal_feastol then
            return StatusResult(false)
        end

        if not self:rowCoefficientsIntegral(index, scale) then return StatusResult(false) end
    end

    return StatusResult(true)
end

-- StatusResult convertImpliedInteger(HighsInt col, HighsInt row = -1, bool skipInputChecks = false)
function HPresolve:convertImpliedInteger(col, row, skipInputChecks)
    if row == nil then row = -1 end
    local model = self.model
    -- return if column was deleted
    if self.colDeleted[col] then return StatusResult(false) end

    -- return if column is not continuous or cannot be converted to an implied
    -- integer
    if not skipInputChecks then
        if model.integrality_[col] ~= HighsVarType.kContinuous then return StatusResult(false) end
        local impliedInteger = self:isImpliedInteger(col)
        if not impliedInteger:flag() then return impliedInteger end
    end

    -- convert to implied integer
    model.integrality_[col] = HighsVarType.kImplicitInteger

    local rowsizeImplInt = self.rowsizeImplInt
    if row ~= -1 then
        -- use row index supplied by caller (e.g. singleton)
        rowsizeImplInt[row] = rowsizeImplInt[row] + 1
    else
        -- iterate over rows
        for index in self:getColumnVector(col):iter() do
            rowsizeImplInt[index] = rowsizeImplInt[index] + 1
        end
    end

    -- Potentially strengthen existing bound using implied bounds
    -- If not done then there may be a stronger fractional
    -- implied bound for a non-continuous column, which causes
    -- errors in rules downstream that assume integrality.
    -- changeColBounds will perform rounding
    local newLower = model.col_lower_[col]
    local newUpper = model.col_upper_[col]
    if self.implColLower[col] > newLower + self.primal_feastol then newLower = self.implColLower[col] end
    if self.implColUpper[col] < newUpper - self.primal_feastol then newUpper = self.implColUpper[col] end
    -- round and update bounds
    return StatusResult(self:changeColBounds(col, newLower, newUpper))
end

function HPresolve:detectImpliedIntegers()
    for col = 0, self.model.num_col_ - 1 do
        local result = self:convertImpliedInteger(col):result()
        if result ~= Result.kOk then return result end
    end
    return Result.kOk
end
