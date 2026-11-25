-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveUtils.cpp and HPresolveUtils.h, HiGHS 1.16.0. MIT licence.
--
-- The macros of the header have no Lua form:
--   HPRESOLVE_CHECKED_CALL(call)   local result = call; if result ~= Result.kOk then return result end
--   HPRESOLVE_TIMED_CHECKED_CALL*  the same (timers are dropped in the port)
--
-- PresolveProbingScope sets the clique table's presolve probing flag and resets
-- it when the scope is left. Lua has no destructors, so the caller closes the
-- scope on every exit:
--   local probingFlag = H.PresolveProbingScope.new(cliquetable)
--   ...
--   probingFlag:close()
--
-- computeSingletonRowBounds returns the result and then its four reference
-- parameters: sr, lb, ub, lowerTightened, upperTightened.
local H = LibILP.highs

local kHighsInf = H.kHighsInf
local math_abs, math_max, math_ceil, math_floor = math.abs, math.max, math.ceil, math.floor
local stdmax = H.stdmax

-- std::numeric_limits<double>::epsilon()
local kDoubleEpsilon = 2.220446049250313e-16

-- class PresolveProbingScope
local PresolveProbingScope = {}
PresolveProbingScope.__index = PresolveProbingScope
H.PresolveProbingScope = PresolveProbingScope

function PresolveProbingScope.new(cliquetable)
    local self = setmetatable({ cliquetable_ = cliquetable }, PresolveProbingScope)
    cliquetable:setinPresolveProbingFlag(true)
    return self
end

-- ~PresolveProbingScope()
function PresolveProbingScope:close()
    if self.cliquetable_ == nil then return end
    self.cliquetable_:setinPresolveProbingFlag(false)
    self.cliquetable_ = nil
end

-- pdqsort(v.begin() + first, v.begin() + last, less) for the presolve rules:
-- HiGHS's own pdqsort (H.pdqsort), so that entries that compare equal end in
-- the order they end in in HiGHS. (Where the C++ sorts numbers with the
-- default std::less, the rule passes `a < b`: equal numbers cannot be told
-- apart, so the partition used does not matter.)
function H.HPresolveSort(v, first, last, less)
    if last - first < 2 then return end
    H.pdqsort(v, first, last, less)
end

-- Port-only: where the rule files meet parts of HPresolve that the C++ keeps
-- as nested types or standard containers. They are here, in one place, so
-- that the rule files read like the C++.

-- The set `equations` of pairs (rowsize, row) and the iterators `eqiters`
-- (HPresolve.lua: eqiters[row] is the row size the pair was inserted with,
-- -1 for equations.end()):
-- eqiters[row] != equations.end()
function H.HPresolveEquationIterValid(presolve, row)
    return presolve.eqiters[row] ~= -1
end

-- equations.erase(eqiters[row]); eqiters[row] = equations.end();
function H.HPresolveEquationErase(presolve, row)
    presolve.equations:erase(presolve.eqiters[row], row)
    presolve.eqiters[row] = -1
end

-- the rows of `equations` in the set's order (for (const auto& eq : equations) eq.second)
function H.HPresolveEquationRows(presolve)
    local rows = H.vec()
    for _, eq in presolve.equations:iter() do H.vecPush(rows, eq.second) end
    return rows
end

-- equations.size()
function H.HPresolveEquationCount(presolve) return presolve.equations:size() end

-- enum class SingletonRowResult
local SingletonRowResult = {
    kRedundant = 0,
    kPrimalInfeasible = 1,
    kBoundsTightened = 2,
}
H.SingletonRowResult = SingletonRowResult

function H.computeSingletonRowBounds(val, rowLower, rowUpper, colLower, colUpper, primalFeastol, maxAbsColVal,
                                     isIntegral)
    local lb, ub, lowerTightened, upperTightened
    if val > 0 then
        if colUpper * val <= rowUpper + primalFeastol and colLower * val >= rowLower - primalFeastol then
            return SingletonRowResult.kRedundant, lb, ub, lowerTightened, upperTightened
        end
    else
        if colLower * val <= rowUpper + primalFeastol and colUpper * val >= rowLower - primalFeastol then
            return SingletonRowResult.kRedundant, lb, ub, lowerTightened, upperTightened
        end
    end

    local newColUpper = kHighsInf
    local newColLower = -kHighsInf
    if val > 0 then
        if rowUpper ~= kHighsInf then newColUpper = rowUpper / val end
        if rowLower ~= -kHighsInf then newColLower = rowLower / val end
    else
        if rowUpper ~= kHighsInf then newColLower = rowUpper / val end
        if rowLower ~= -kHighsInf then newColUpper = rowLower / val end
    end

    -- use either the primal feasibility tolerance for the bound constraint or
    -- for the singleton row including scaling, whichever is tighter.
    local boundTol = stdmax(primalFeastol / stdmax(1.0, math_abs(val)), kDoubleEpsilon)

    lowerTightened = newColLower > colLower + boundTol
    upperTightened = newColUpper < colUpper - boundTol

    if lowerTightened then
        if isIntegral then newColLower = math_ceil(newColLower - boundTol) end
        lb = newColLower
    else
        lb = colLower
    end

    if upperTightened then
        if isIntegral then newColUpper = math_floor(newColUpper + boundTol) end
        ub = newColUpper
    else
        ub = colUpper
    end

    -- check whether the bounds are equal in tolerances
    if ub <= lb + primalFeastol then
        -- bounds could be infeasible or equal in tolerances, first check infeasible
        if ub < lb - primalFeastol then
            return SingletonRowResult.kPrimalInfeasible, lb, ub, lowerTightened, upperTightened
        end

        -- bounds are equal in tolerances, if they have a slight infeasibility below
        -- those tolerances or they have a slight numerical distance which changes
        -- the largest contribution below feasibility tolerance then we can safely
        -- set the bound to one of the values. To heuristically get rid of numerical
        -- errors we choose the bound that was not tightened, or the midpoint if
        -- both where tightened.
        if ub < lb or (ub > lb and (ub - lb) * stdmax(math_abs(val), maxAbsColVal) <= primalFeastol) then
            if lowerTightened and upperTightened then
                ub = 0.5 * (ub + lb)
                lb = ub
                lowerTightened = lb > colLower
                upperTightened = ub < colUpper
            elseif lowerTightened then
                lb = ub
                lowerTightened = lb > colLower
            else
                ub = lb
                upperTightened = ub < colUpper
            end
        end
    end

    return SingletonRowResult.kBoundsTightened, lb, ub, lowerTightened, upperTightened
end
