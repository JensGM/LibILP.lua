-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveTest.cpp, HiGHS 1.16.0. MIT licence.
--
-- Methods of HPresolve (src/presolve/HPresolve.lua, which loads first). The
-- user log lines that name each test are dropped.
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveTest.lua: load src/presolve/HPresolve.lua first")
end
local Result = HPresolve.Result

function HPresolve:presolveRuleTest(postsolve_stack)
    local options = self.options
    if options.presolve_rule_test == H.kPresolveRuleColStuffing then
        return self:presolveRuleTestColStuffing(postsolve_stack)
    elseif options.presolve_rule_test == H.kPresolveRuleParallelRowsAndCols then
        return self:presolveRuleTestParallelRowsAndCols(postsolve_stack)
    elseif options.presolve_rule_test == H.kPresolveRuleProbing then
        return self:presolveRuleTestProbing(postsolve_stack)
    elseif options.presolve_rule_test == H.kPresolveRuleFourierMotzkin then
        return self:presolveRuleTestFourierMotzkin(postsolve_stack)
    elseif options.presolve_rule_test == H.kPresolveRuleAggregator then
        return self:presolveRuleTestAggregator(postsolve_stack)
    end
    return Result.kOk
end

function HPresolve:presolveRuleTestColStuffing(postsolve_stack)
    local result = Result.kOk
    for col = 0, self.model.num_col_ - 1 do
        if not self.colDeleted[col] then
            result = self:singletonColStuffing(postsolve_stack, col)
            if result ~= Result.kOk then return result end
        end
    end
    -- Possibly remove the row
    return self:rowPresolve(postsolve_stack, 0)
end

function HPresolve:presolveRuleTestParallelRowsAndCols(postsolve_stack)
    return self:detectParallelRowsAndCols(postsolve_stack)
end

function HPresolve:presolveRuleTestProbing(postsolve_stack)
    if self.mipsolver == nil then return Result.kStopped end
    return self:runProbing(postsolve_stack)
end

function HPresolve:presolveRuleTestFourierMotzkin(postsolve_stack)
    local numColsEliminated
    local result
    result, numColsEliminated = self:fourierMotzkin(postsolve_stack, numColsEliminated)
    return result
end

function HPresolve:presolveRuleTestAggregator(postsolve_stack)
    -- Compute the implied row dual bounds, which may make rows dual implied
    -- free, so that substitution opportunities are identified
    for col = 0, self.model.num_col_ - 1 do
        if not self.colDeleted[col] then self:updateRowDualImpliedBounds(col) end
    end
    return self:aggregator(postsolve_stack)
end
