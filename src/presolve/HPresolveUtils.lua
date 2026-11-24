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

-- Port-only: sorts the entries first .. last - 1 of a zero-based vector with
-- a "less" function, stably (a merge sort). HiGHS uses pdqsort, which is not
-- stable: entries that compare equal may come out in another order.
function H.HPresolveSort(v, first, last, less)
    local n = last - first
    if n < 2 then return end
    local a, b = {}, {}
    for i = 0, n - 1 do a[i] = v[first + i] end
    local width = 1
    while width < n do
        local lo = 0
        while lo < n do
            local mid = math.min(lo + width, n)
            local hi = math.min(lo + 2 * width, n)
            local i, j, k = lo, mid, lo
            while i < mid and j < hi do
                if less(a[j], a[i]) then
                    b[k] = a[j]
                    j = j + 1
                else
                    b[k] = a[i]
                    i = i + 1
                end
                k = k + 1
            end
            while i < mid do
                b[k] = a[i]
                i = i + 1
                k = k + 1
            end
            while j < hi do
                b[k] = a[j]
                j = j + 1
                k = k + 1
            end
            lo = hi
        end
        a, b = b, a
        width = width * 2
    end
    for i = 0, n - 1 do v[first + i] = a[i] end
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
    local boundTol = math_max(primalFeastol / math_max(1.0, math_abs(val)), kDoubleEpsilon)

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
        if ub < lb or (ub > lb and (ub - lb) * math_max(math_abs(val), maxAbsColVal) <= primalFeastol) then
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
