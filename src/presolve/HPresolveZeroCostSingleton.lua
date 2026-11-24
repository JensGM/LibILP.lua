-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveZeroCostSingleton.cpp, HiGHS 1.16.0. MIT licence.
--
-- A method of HPresolve (src/presolve/HPresolve.lua, which loads first).
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveZeroCostSingleton.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

local kHighsInf = H.kHighsInf
local HighsVarType = H.HighsVarType
local math_abs, math_max, math_min = math.abs, math.max, math.min

function HPresolve:zeroCostSingleton(postsolve_stack, col)
    local model = self.model
    -- For a double-sided row b_0 <= a^Tx + cs <= b_1,
    -- where s is a singleton continuous column with 0 cost,
    -- relax s out as its value can be determined in postsolve.
    -- The row may now admit additional reductions afterwards.
    -- Dual fixing already handles single-sided row case with fixings.
    if model.integrality_[col] == HighsVarType.kInteger or model.col_cost_[col] ~= 0.0 or self.colsize[col] ~= 1 then
        return Result.kOk
    end

    local nzPos = self.colhead[col]
    local row = self.Arow[nzPos]
    -- Row must be ranged, but why can't it be an equation?
    local was_equation = self:isEquation(row)
    if not self:isRanged(row) then return Result.kOk end

    local coef = self.Avalue[nzPos]

    if math_abs(coef) == kHighsInf then return Result.kOk end

    local analysis_ = self.analysis_
    local logging_on = analysis_.logging_on_
    if logging_on then analysis_:startPresolveRuleLog(H.kPresolveRuleZeroCostSingleton) end
    self:storeRow(row)

    local lb = model.col_lower_[col]
    local ub = model.col_upper_[col]
    local change_from_col_lb = coef * lb
    local change_from_col_ub = coef * ub

    local newRowLower = model.row_lower_[row] - math_max(change_from_col_lb, change_from_col_ub)
    local newRowUpper = model.row_upper_[row] - math_min(change_from_col_lb, change_from_col_ub)

    postsolve_stack:zeroCostSingleton(row, col, model.row_lower_[row], model.row_upper_[row], newRowLower,
        newRowUpper, lb, ub, coef, self:getStoredRow())

    self:changeRowLower(row, newRowLower)
    self:changeRowUpper(row, newRowUpper)
    if was_equation and newRowLower ~= newRowUpper and H.HPresolveEquationIterValid(self, row) then
        -- equations.erase(eqiters[row]); eqiters[row] = equations.end();
        H.HPresolveEquationErase(self, row)
    end

    -- Delete the singleton column
    self:markColDeleted(col)
    self:unlink(nzPos)

    analysis_.logging_on_ = logging_on
    if logging_on then analysis_:stopPresolveRuleLog(H.kPresolveRuleZeroCostSingleton) end

    return self:checkLimits(postsolve_stack)
end
