-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- The interface for addons. Its conveniences are ported from highspy/highspy/highs.py (the Python
-- modelling layer of HiGHS 1.16.0); the run spread over frames exists only in the Lua port.
--
-- ## 1. The entry point
--
-- An addon starts from `LibILP.Highs`, which is HiGHS's class `Highs` itself (`LibILP.highs.Highs`):
-- its methods are HiGHS's own, called as PORTING.md says (a colon; extra return values instead of
-- out-parameters; zero-based vectors `H.vec` with their length in `n`). The constants and enums an
-- addon needs to read results are on `LibILP` under HiGHS's names: `kHighsInf`, `HighsStatus`,
-- `HighsModelStatus`, `ObjSense`, `HighsVarType`, `HighsBasisStatus`, `SolutionStatus` with
-- `kSolutionStatusNone`, `kSolutionStatusInfeasible`, `kSolutionStatusFeasible`, and for callbacks
-- `HighsCallbackType` with `kCallbackLogging`, `kCallbackSimplexInterrupt`, `kCallbackIpmInterrupt`,
-- `kCallbackMipSolution`, `kCallbackMipImprovingSolution`, `kCallbackMipLogging`,
-- `kCallbackMipInterrupt` (and the other kCallback* values).
--
--     local highs = LibILP.Highs.new()
--     highs:setOptionValue("output_flag", false)
--     highs:addVar(0, 10)                                  -- the plain HiGHS calls work as in C++
--     highs:changeColCost(0, 1)
--     local status = highs:run()                           -- synchronous, as in HiGHS
--     if highs:getModelStatus() == LibILP.HighsModelStatus.kOptimal then
--         print(highs:getInfo().objective_function_value, highs:getSolution().col_value[0])
--     end
--
-- ## 2. Modelling as in highspy
--
-- The conveniences of highspy's `Highs` are methods of the same class, under highspy's names, with
-- its defaults and its error messages. A variable is a handle (`highs_var`) and a constraint a
-- handle (`highs_cons`) holding the index HiGHS gave it; the operators `+`, `-`, `*` and `/` by a
-- number and unary minus make linear expressions (`highs_linear_expression`) from handles. Lua 5.1
-- cannot overload `<=` to return a constraint, so comparisons are methods:
--
--     expr:le(rhs)   expr <= rhs          expr:eq(rhs)          expr == rhs
--     expr:ge(rhs)   expr >= rhs          expr:eq({ lb, ub })   lb <= expr <= ub   (highspy's form)
--     expr:range(lhs, rhs)                lhs <= expr <= rhs    (highspy's chained comparison)
--
--     local highs = LibILP.Highs.new()
--     highs:silent()
--     local x = highs:addVariable(0, 4)                    -- lb, ub, obj, type, name
--     local y = highs:addIntegral(0, 10, 0, "y")
--     local buy = highs:addBinary()
--     local ore = highs:addVariables({ "copper", "tin" }, { ub = { copper = 20, tin = 8 } })
--     highs:addConstr((x + 2 * y + ore.copper):le(14), "budget")
--     highs:addConstr((x - y):range(-2, 3))
--     highs:addConstrs({ (ore.copper - 10 * buy):le(0), (ore.tin + x):ge(1) }, { name_prefix = "link" })
--     highs:setObjective(3 * x + 2 * y + ore.tin - 5 * buy, LibILP.ObjSense.kMaximize)
--     highs:run()                                          -- or highs:maximize(expr), which runs too
--     print(highs:val(x), highs:val(3 * x + 2 * y), highs:vals(ore).copper)
--
-- Collections that a call returns are HiGHS-style vectors (`v[0] .. v[v.n - 1]`) when the shape was
-- given by numbers (`addVariables(3)`, `addConstrs({...})`, `getVariables()`), and tables keyed as
-- given otherwise (`addVariables({"copper", "tin"}).tin`). Where highspy takes keyword arguments
-- (`addVariables`, `addIntegrals`, `addBinaries`, `addConstrs`) the last argument is a table of them.
--
-- ## 3. A run spread over frames
--
-- `highs:runAsync(options)` starts `highs:run()` in a coroutine and returns a job at once. While a job
-- runs, `H.tick()` (which the solver calls where HiGHS checks its time limit) gives the frame back
-- when the frame's budget is used up, and makes the solve stop once the job is cancelled. In the
-- game an OnUpdate script advances the jobs; elsewhere `LibILP.pump(seconds)` advances them once
-- and returns how many are left, or `job:step(seconds)` advances one of them.
--
--     local job = highs:runAsync({
--         frameBudget = 0.008,                             -- seconds of work per frame (default)
--         onProgress = function(info) print(info.elapsed, info.simplex_iteration_count) end,
--         onDone = function(status, highs) print(status, highs:getModelStatus()) end,
--         onError = function(message) print(message) end,  -- with a traceback
--     })
--     job:cancel()          -- stops at the solver's next check, ending with kInterrupt
--     job:status()          -- "running", "done", "cancelled" or "failed"
--     while LibILP.pump(0.01) > 0 do end                   -- outside the game
--
-- `LibILP.spawn(fn, options)` runs any function the same way (runAsync is spawn with fn = run); its
-- onDone receives what fn returns. Options: frameBudget, checkInterval (the calls of H.tick between
-- two looks at the clock, default 8), onDone, onProgress, onError.
local H = LibILP.highs
local lib = LibILP

local Highs = H.Highs
local HighsStatus = H.HighsStatus
local HighsVarType = H.HighsVarType
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf
local vec, vecNew = H.vec, H.vecNew

local type, pairs, ipairs, select, tostring, getmetatable, setmetatable, rawget, error, pcall, unpack =
    type, pairs, ipairs, select, tostring, getmetatable, setmetatable, rawget, error, pcall, unpack

local Interface = H.Interface or {}
H.Interface = Interface
-- The conveniences, also installed as methods of Highs (at the end of this file).
local M = {}
Interface.methods = M

---------------------------------------------------------------------------------------------------
-- 1. The entry point
---------------------------------------------------------------------------------------------------

lib.Highs = Highs
lib.kHighsInf = kHighsInf
lib.HighsStatus = HighsStatus
lib.HighsModelStatus = H.HighsModelStatus
lib.ObjSense = ObjSense
lib.HighsVarType = HighsVarType
lib.HighsBasisStatus = H.HighsBasisStatus
-- what a callback (setCallback, startCallback) and the solution's status need
lib.HighsCallbackType = H.HighsCallbackType
lib.SolutionStatus = H.SolutionStatus
for _, name in ipairs({ "kCallbackLogging", "kCallbackSimplexInterrupt", "kCallbackIpmInterrupt",
    "kCallbackMipSolution", "kCallbackMipImprovingSolution", "kCallbackMipLogging", "kCallbackMipInterrupt",
    "kCallbackMipGetCutPool", "kCallbackMipDefineLazyConstraints", "kCallbackMipUserSolution",
    "kSolutionStatusNone", "kSolutionStatusInfeasible", "kSolutionStatusFeasible" }) do
    lib[name] = H[name]
end

---------------------------------------------------------------------------------------------------
-- 2. The modelling layer of highspy
---------------------------------------------------------------------------------------------------

-- highspy's HighsError: the message as highspy has it.
local function HighsError(message) error(message, 0) end

-- highspy's HighsStatusError: "<operation> failed with HiGHS status <status name>".
local function HighsStatusError(operation, status)
    local name = tostring(status)
    for key, value in pairs(HighsStatus) do
        if value == status then name = key end
    end
    error(operation .. " failed with HiGHS status " .. name, 0)
end

-- the handles: class highs_var and class highs_cons
local highs_var = {}
highs_var.__index = highs_var
H.highs_var = highs_var
lib.highs_var = highs_var

local highs_cons = {}
highs_cons.__index = highs_cons
H.highs_cons = highs_cons
lib.highs_cons = highs_cons

-- class highs_linear_expression: idxs and vals are vectors, constant is nil or a number, bounds is
-- nil or the vector (lb, ub) (a tuple in highspy: it is never changed in place, only replaced).
local E = {}
E.__index = E
H.highs_linear_expression = E
lib.highs_linear_expression = E

local function isVar(v) return getmetatable(v) == highs_var end
local function isCons(v) return getmetatable(v) == highs_cons end
local function isExpr(v) return getmetatable(v) == E end
-- a table of the addon's that is not one of the classes above
local function isPlain(v) return type(v) == "table" and getmetatable(v) == nil end

function highs_var.new(i, highs) return setmetatable({ index = i, highs = highs }, highs_var) end
function highs_cons.new(i, highs) return setmetatable({ index = i, highs = highs }, highs_cons) end

-- int(var) in highspy
local function toIndex(v)
    if type(v) == "number" then return v end
    if isVar(v) or isCons(v) then return v.index end
    error("Cannot convert to int", 0)
end

-- Vectors -----------------------------------------------------------------------------------------

local function concat(a, b)
    local out = vecNew(a.n + b.n)
    for k = 0, a.n - 1 do out[k] = a[k] end
    for k = 0, b.n - 1 do out[a.n + k] = b[k] end
    return out
end

local function negated(a)
    local out = vecNew(a.n)
    for k = 0, a.n - 1 do out[k] = -a[k] end
    return out
end

local function scaled(a, scale)
    local out = vecNew(a.n)
    for k = 0, a.n - 1 do out[k] = scale * a[k] end
    return out
end

local function copyVec(a)
    local out = vecNew(a.n)
    for k = 0, a.n - 1 do out[k] = a[k] end
    return out
end

local function append(a, b)
    for k = 0, b.n - 1 do a[a.n + k] = b[k] end
    a.n = a.n + b.n
end

local function vecSame(a, b)
    if a.n ~= b.n then return false end
    for k = 0, a.n - 1 do
        if a[k] ~= b[k] then return false end
    end
    return true
end

-- The entries of an addon's sequence: a vector (v[0] .. v[n - 1]) or a Lua list (t[1] .. t[#t]).
-- Returns the number of entries and a function from position (0-based) to entry, or nil.
local function sequence(t)
    if type(t) ~= "table" or getmetatable(t) ~= nil then return nil end
    if type(t.n) == "number" then return t.n, function(k) return t[k] end end
    if t[1] ~= nil or next(t) == nil then return #t, function(k) return t[k + 1] end end
    return nil
end

-- The keys of a mapping, in a fixed order (Lua tables have none): numbers, then strings, then the rest.
local function sortedKeys(t)
    local keys = {}
    for k in pairs(t) do keys[#keys + 1] = k end
    local rank = { number = 1, string = 2 }
    table.sort(keys, function(a, b)
        local ra, rb = rank[type(a)] or 3, rank[type(b)] or 3
        if ra ~= rb then return ra < rb end
        if ra == 3 then return tostring(a) < tostring(b) end
        return a < b
    end)
    return keys
end

-- The values of a collection in order, nested plain tables flattened (as HighspyArray.flat).
local function eachValue(t, fn)
    local n, at = sequence(t)
    if n then
        for k = 0, n - 1 do
            local v = at(k)
            if isPlain(v) then eachValue(v, fn) else fn(v) end
        end
    else
        for _, key in ipairs(sortedKeys(t)) do
            local v = t[key]
            if isPlain(v) then eachValue(v, fn) else fn(v) end
        end
    end
end

-- The linear expression ---------------------------------------------------------------------------

local function blank()
    return setmetatable({ idxs = vec(), vals = vec(), constant = nil, bounds = nil }, E)
end

-- highs_linear_expression(other): other is nil, a number, a highs_var or an expression (copied)
function E.new(other)
    local e = blank()
    if other == nil then
        return e
    elseif isExpr(other) then
        e.idxs = copyVec(other.idxs)
        e.vals = copyVec(other.vals)
        e.constant = other.constant
        e.bounds = other.bounds
    elseif isVar(other) then
        e.idxs = vec(other.index)
        e.vals = vec(1)
    elseif type(other) == "number" then
        e.constant = other
    else
        HighsError("Unsupported type for linear expression initialization.")
    end
    return e
end

-- Simplifies the linear expression by combining duplicate variables.
function E:simplify()
    local copy = blank()
    copy.idxs, copy.vals = self:unique_elements()
    copy.bounds = self.bounds
    copy.constant = self.constant
    return copy
end

function E:copy() return E.new(self) end

-- Evaluates the linear expression given a solution vector (values): a number, or for a
-- constraint whether lb <= value <= ub.
function E:evaluate(values)
    local idxs, vals = self.idxs, self.vals
    local result = 0
    for k = 0, idxs.n - 1 do result = result + vals[k] * values[idxs[k]] end
    result = result + (self.constant or 0)
    if self.bounds == nil then return result end
    return self.bounds[0] <= result and result <= self.bounds[1]
end

-- Collects unique variables and sums their corresponding values. Keeps all values (including
-- zeros). As highspy computes it: a stable sort by index, then for duplicates the differences of
-- the cumulative sum.
function E:unique_elements()
    local idxs, vals = self.idxs, self.vals
    local n = idxs.n
    local order = {}
    for k = 1, n do order[k] = k - 1 end
    table.sort(order, function(a, b)
        if idxs[a] ~= idxs[b] then return idxs[a] < idxs[b] end
        return a < b
    end)
    local groups = vecNew(n)
    for k = 0, n - 1 do groups[k] = idxs[order[k + 1]] end
    local unique = true
    for k = 0, n - 2 do
        if groups[k + 1] == groups[k] then unique = false end
    end
    if unique then
        local values = vecNew(n)
        for k = 0, n - 1 do values[k] = vals[order[k + 1]] end
        return groups, values
    end
    local sums, sum = {}, 0
    for k = 0, n - 1 do
        sum = (k == 0) and vals[order[1]] or (sum + vals[order[k + 1]])
        sums[k] = sum
    end
    local outGroups, outSums = vec(), vec()
    for k = 0, n - 1 do
        if k == n - 1 or groups[k + 1] ~= groups[k] then
            outGroups[outGroups.n] = groups[k]
            outSums[outSums.n] = sums[k]
            outGroups.n = outGroups.n + 1
            outSums.n = outSums.n + 1
        end
    end
    local values = vecNew(outSums.n)
    for k = 0, outSums.n - 1 do
        values[k] = (k == 0) and outSums[0] or (outSums[k] - outSums[k - 1])
    end
    return outGroups, values
end

-- Similar to unique_elements, except keeps only non-zero values.
function E:reduced_elements()
    local vx, vl = self:unique_elements()
    local outX, outL = vec(), vec()
    for k = 0, vx.n - 1 do
        if vl[k] ~= 0 then
            outX[outX.n], outL[outL.n] = vx[k], vl[k]
            outX.n, outL.n = outX.n + 1, outL.n + 1
        end
    end
    return outX, outL
end

function E.__tostring(self)
    local idxs, vals = self:unique_elements()
    local parts = {}
    for k = 0, idxs.n - 1 do parts[#parts + 1] = tostring(vals[k]) .. "_v" .. tostring(idxs[k]) end
    local v = table.concat(parts, "  ")
    if self.bounds == nil then
        return v .. (self.constant ~= nil and ("  " .. tostring(self.constant)) or "")
    elseif self.bounds[0] == self.bounds[1] then
        return v .. " == " .. tostring(self.bounds[0] - (self.constant or 0))
    end
    return tostring(self.bounds[0]) .. " <= " .. v .. " <= " .. tostring(self.bounds[1])
end

-- self <= other
function E:le(other)
    if self.bounds ~= nil then HighsError("Bounds have already been set.") end
    -- (highspy's chained comparison lb <= expr <= ub is expr:range(lb, ub) here)
    if type(other) == "number" then
        -- self <= c
        local copy = E.new(self)
        copy.bounds = vec(-kHighsInf, other - (copy.constant or 0))
        copy.constant = nil
        return copy
    elseif isExpr(other) then
        -- self <= other
        if other.bounds ~= nil then HighsError("Bounds have already been set.") end
        local copy = blank()
        -- prefer most idxs, constant, 'left'
        if other.idxs.n > self.idxs.n or (other.idxs.n == self.idxs.n and other.constant == nil and self.constant ~= nil) then
            copy.idxs = concat(other.idxs, self.idxs)
            copy.vals = concat(other.vals, negated(self.vals))
            copy.bounds = vec((self.constant or 0) - (other.constant or 0), kHighsInf)
        else
            copy.idxs = concat(self.idxs, other.idxs)
            copy.vals = concat(self.vals, negated(other.vals))
            copy.bounds = vec(-kHighsInf, (other.constant or 0) - (self.constant or 0))
        end
        return copy
    elseif isVar(other) then
        -- self <= x
        local copy = blank()
        if self.idxs.n == 0 or self.idxs.n == 1 and self.constant ~= nil then
            copy.idxs = concat(vec(other.index), self.idxs)
            copy.vals = concat(vec(1), negated(self.vals))
            copy.bounds = vec(self.constant or 0, kHighsInf)
        else
            copy.idxs = concat(self.idxs, vec(other.index))
            copy.vals = concat(self.vals, vec(-1))
            copy.bounds = vec(-kHighsInf, -(self.constant or 0))
        end
        return copy
    end
    HighsError("Unsupported type for comparison.")
end

-- other <= self
function E:ge(other)
    if self.bounds ~= nil then HighsError("Bounds have already been set.") end
    if type(other) == "number" then
        -- c <= self
        local copy = E.new(self)
        copy.bounds = vec(other - (self.constant or 0), kHighsInf)
        copy.constant = nil
        return copy
    elseif isExpr(other) then
        -- other <= self
        if other.bounds ~= nil then HighsError("Bounds have already been set.") end
        local copy = blank()
        -- prefer most idxs, constant, 'left'
        if self.idxs.n > other.idxs.n or (self.idxs.n == other.idxs.n and self.constant == nil and other.constant ~= nil) then
            copy.idxs = concat(self.idxs, other.idxs)
            copy.vals = concat(self.vals, negated(other.vals))
            copy.bounds = vec((other.constant or 0) - (self.constant or 0), kHighsInf)
        else
            copy.idxs = concat(other.idxs, self.idxs)
            copy.vals = concat(other.vals, negated(self.vals))
            copy.bounds = vec(-kHighsInf, (self.constant or 0) - (other.constant or 0))
        end
        return copy
    elseif isVar(other) then
        -- x <= self
        local copy = blank()
        if self.idxs.n > 1 then
            copy.idxs = concat(self.idxs, vec(other.index))
            copy.vals = concat(self.vals, vec(-1))
            copy.bounds = vec(-(self.constant or 0), kHighsInf)
        else
            copy.idxs = concat(vec(other.index), self.idxs)
            copy.vals = concat(vec(1), negated(self.vals))
            copy.bounds = vec(-kHighsInf, self.constant or 0)
        end
        return copy
    end
    HighsError("Unsupported type for comparison.")
end

-- self == other; other may also be a pair { lb, ub } (a list or a vector): lb <= self <= ub
function E:eq(other)
    if self.bounds ~= nil then HighsError("Bounds have already been set.") end
    if type(other) == "number" then
        -- self == c
        local copy = E.new(self)
        local b = other - (self.constant or 0)
        copy.bounds = vec(b, b)
        copy.constant = nil
        return copy
    elseif isExpr(other) then
        -- self == other
        if other.bounds ~= nil then HighsError("Bounds have already been set.") end
        local copy = blank()
        -- prefer most idxs, constant, 'left'
        if other.idxs.n > self.idxs.n or (other.idxs.n == self.idxs.n and other.constant == nil and self.constant ~= nil) then
            copy.idxs = concat(other.idxs, self.idxs)
            copy.vals = concat(other.vals, negated(self.vals))
            local b = (self.constant or 0) - (other.constant or 0)
            copy.bounds = vec(b, b)
        else
            copy.idxs = concat(self.idxs, other.idxs)
            copy.vals = concat(self.vals, negated(other.vals))
            local b = (other.constant or 0) - (self.constant or 0)
            copy.bounds = vec(b, b)
        end
        return copy
    elseif isVar(other) then
        -- self == x
        local copy = blank()
        if self.idxs.n == 0 or self.idxs.n == 1 and self.constant ~= nil then
            copy.idxs = concat(vec(other.index), self.idxs)
            copy.vals = concat(vec(1), negated(self.vals))
            copy.bounds = vec(self.constant or 0, self.constant or 0)
        else
            copy.idxs = concat(self.idxs, vec(other.index))
            copy.vals = concat(self.vals, vec(-1))
            copy.bounds = vec(-(self.constant or 0), -(self.constant or 0))
        end
        return copy
    end
    local n, at = sequence(other)
    if n == 2 then
        -- support expr == [lb, ub] --> lb <= expr <= ub
        local lb, ub = at(0), at(1)
        if type(lb) ~= "number" or type(ub) ~= "number" then HighsError("Provided bounds were not valid numbers.") end
        local copy = E.new(self)
        copy.bounds = vec(lb - (copy.constant or 0), ub - (copy.constant or 0))
        copy.constant = nil
        return copy
    end
    HighsError("Unknown comparison.")
end

-- lhs <= self <= rhs: highspy's chained comparison (its __compose_chain), with lhs and rhs numbers,
-- handles or expressions that differ only by their constant (x + 2 <= y <= x + 5).
function E:range(lhs, rhs)
    if self.bounds ~= nil then HighsError("Bounds have already been set.") end
    local left, right = E.new(lhs), E.new(rhs)
    if left.bounds ~= nil or right.bounds ~= nil then HighsError("Bounds have already been set.") end
    local LHS_vars, LHS_vals = left:reduced_elements()
    local RHS_vars, RHS_vals = right:reduced_elements()
    if not vecSame(LHS_vars, RHS_vars) or not vecSame(LHS_vals, RHS_vals) then
        HighsError("Mismatched variables in chain comparison.")
    end
    local copy
    if LHS_vars.n > self.idxs.n then
        copy = blank()
        copy.idxs = concat(LHS_vars, self.idxs)
        copy.vals = concat(LHS_vals, negated(self.vals))
        copy.bounds = vec((self.constant or 0) - (right.constant or 0), (self.constant or 0) - (left.constant or 0))
    else
        copy = E.new(self)
        append(copy.idxs, LHS_vars)
        append(copy.vals, negated(LHS_vals))
        copy.bounds = vec((left.constant or 0) - (copy.constant or 0), (right.constant or 0) - (copy.constant or 0))
        copy.constant = nil
    end
    return copy
end

-- the mutable operations (__iadd__, __isub__, __imul__, __itruediv__), on a fresh copy only

local function iadd(self, other)
    if isVar(other) then
        self.idxs[self.idxs.n] = other.index
        self.idxs.n = self.idxs.n + 1
        self.vals[self.vals.n] = 1
        self.vals.n = self.vals.n + 1
        return self
    elseif isExpr(other) then
        if self.constant ~= nil and other.bounds ~= nil or self.bounds ~= nil and other.constant ~= nil then
            HighsError("Cannot add a bounded constraint to a constraint with a constant, i.e., (lb <= expr1 <= ub) + (expr2 + c). " ..
                "Unsure of your intent. Did you want: lb + c <= expr1 + expr2 <= ub + c?  Try: (lb <= expr1 <= ub) + (expr2 == c) instead.")
        end
        append(self.idxs, other.idxs)
        append(self.vals, other.vals)
        if self.constant ~= nil or other.constant ~= nil then
            self.constant = (self.constant or 0) + (other.constant or 0)
        end
        if self.bounds ~= nil and other.bounds ~= nil then
            -- (l1 <= expr1 <= u1) + (l2 <= expr2 <= u2)  -->  l1 + l2 <= expr1 + expr2 <= u1 + u2
            self.bounds = vec(self.bounds[0] + other.bounds[0], self.bounds[1] + other.bounds[1])
        elseif self.bounds == nil and other.bounds ~= nil then
            -- (expr1) + (lb <= expr2 <= ub)  -->  lb <= expr1 + expr2 <= ub
            self.bounds = other.bounds
        end
        return self
    end
    if self.bounds ~= nil then
        HighsError("Cannot add a constant to a bounded constraint, i.e., (lb <= expr <= ub) + c. " ..
            "Unsure of your intent. Did you want: lb + c <= expr <= ub + c?  Try: (lb <= expr <= ub) + (highs_linear_expression() == c) instead.")
    end
    if type(other) ~= "number" then HighsError("Unsupported type for linear expression initialization.") end
    self.constant = other + (self.constant or 0)
    return self
end

local function isub(self, other)
    if isVar(other) then
        self.idxs[self.idxs.n] = other.index
        self.idxs.n = self.idxs.n + 1
        self.vals[self.vals.n] = -1
        self.vals.n = self.vals.n + 1
        return self
    elseif isExpr(other) then
        if self.constant ~= nil and other.bounds ~= nil or self.bounds ~= nil and other.constant ~= nil then
            HighsError("Cannot subtract a bounded constraint to a constraint with a constant, i.e., (lb <= expr1 <= ub) - (expr2 + c). " ..
                "Unsure of your intent. Did you want: lb - c <= expr1 - expr2 <= ub - c?  Try: (lb <= expr1 <= ub) - (expr2 == c) instead.")
        end
        append(self.idxs, other.idxs)
        append(self.vals, negated(other.vals))
        if self.constant ~= nil or other.constant ~= nil then
            self.constant = (self.constant or 0) - (other.constant or 0)
        end
        if self.bounds ~= nil and other.bounds ~= nil then
            -- (l1 <= expr1 <= u1) - (l2 <= expr2 <= u2)  -->  l1 - u2 <= expr1 - expr2 <= u1 - l2
            self.bounds = vec(self.bounds[0] - other.bounds[1], self.bounds[1] - other.bounds[0])
        elseif self.bounds == nil and other.bounds ~= nil then
            -- expr1 - (lb <= expr2 <= ub)  -->  -ub <= expr1 - expr2 <= -lb
            self.bounds = vec(-other.bounds[1], -other.bounds[0])
        end
        return self
    end
    if self.bounds ~= nil then
        HighsError("Cannot subtract a constant to a bounded constraint, i.e., (lb <= expr <= ub) - c. " ..
            "Unsure of your intent. Did you want: lb - c <= expr <= ub - c?  Try: (lb <= expr <= ub) - (highs_linear_expression() == c) instead.")
    end
    if type(other) ~= "number" then HighsError("Unsupported type for linear expression initialization.") end
    self.constant = (self.constant or 0) - other
    return self
end

local function scaledBounds(bounds, scale)
    -- negative scale reverses bounds
    if scale >= 0 then return vec(scale * bounds[0], scale * bounds[1]) end
    return vec(scale * bounds[1], scale * bounds[0])
end

local function imul(self, other)
    local scale
    if type(other) == "number" then
        scale = other
    elseif isExpr(other) and other.idxs.n == 0 and other.constant ~= nil then
        -- other is a constant expression, so treat as a scalar
        scale = other.constant
    end
    if scale ~= nil then
        self.vals = scaled(self.vals, scale)
        if self.constant ~= nil then self.constant = self.constant * scale end
        if self.bounds ~= nil then self.bounds = scaledBounds(self.bounds, scale) end
        return self
    elseif self.idxs.n == 0 and self.constant ~= nil then
        -- self only has a constant, so treat as a scalar
        scale = self.constant
        if isExpr(other) then
            self.idxs = copyVec(other.idxs)
            self.vals = scaled(other.vals, scale)
            if other.constant ~= nil then self.constant = other.constant * scale else self.constant = nil end
            if other.bounds ~= nil then self.bounds = scaledBounds(other.bounds, scale) end
        elseif isVar(other) then
            self.idxs = vec(other.index)
            self.vals = vec(scale)
            self.constant = nil
        else
            HighsError("Unexpected parameters.")
        end
        return self
    elseif isVar(other) then
        HighsError("Only linear expressions are allowed.")
    end
    HighsError("Unexpected parameters.")
end

local function itruediv(self, other)
    local divisor
    if type(other) == "number" then
        divisor = other
    elseif isExpr(other) and other.idxs.n == 0 and other.constant ~= nil then
        divisor = other.constant
    else
        HighsError("Only division by a scalar is allowed.")
    end
    if divisor == 0 then error("division by zero", 0) end
    return imul(self, 1 / divisor)
end

-- The operators. Lua calls the metamethod of either operand, so a number may come first.
local function isTerm(v) return isVar(v) or isExpr(v) end

local function add(a, b)
    if isTerm(a) then return iadd(E.new(a), b) end
    return iadd(E.new(b), a) -- c + self (__radd__)
end

local function sub(a, b)
    -- self - other, and c - self (__rsub__): highs_linear_expression(left) -= right
    return isub(E.new(a), b)
end

local function mul(a, b)
    if isTerm(a) then return imul(E.new(a), b) end
    return imul(E.new(b), a) -- c * self (__rmul__)
end

local function div(a, b)
    if not isTerm(a) then HighsError("Only division of a linear expression by a scalar is allowed.") end
    return itruediv(E.new(a), b)
end

local function unm(a)
    local copy = blank()
    if isVar(a) then
        copy.idxs = vec(a.index)
        copy.vals = vec(-1)
        return copy
    end
    copy.idxs = copyVec(a.idxs)
    copy.vals = negated(a.vals)
    copy.constant = a.constant ~= nil and -a.constant or nil
    if a.bounds ~= nil then copy.bounds = vec(-a.bounds[1], -a.bounds[0]) end
    return copy
end

for _, class in ipairs({ E, highs_var }) do
    class.__add, class.__sub, class.__mul, class.__div, class.__unm = add, sub, mul, div, unm
end

-- the comparisons of a handle: self <= other, self >= other, self == other, lhs <= self <= rhs
function highs_var:le(other)
    if isExpr(other) then return other:ge(self) end
    return E.new(self):le(other)
end

function highs_var:ge(other)
    if isExpr(other) then return other:le(self) end
    return E.new(self):ge(other)
end

function highs_var:eq(other)
    if isExpr(other) then return other:eq(self) end
    return E.new(self):eq(other)
end

function highs_var:range(lhs, rhs) return E.new(self):range(lhs, rhs) end

-- highspy's property `name`: x:name() reads it, x:name(value) sets it
function highs_var:name(value)
    if value == nil then return self.highs:variableName(self) end
    self.highs:passColName(self.index, value)
end

function highs_var.__tostring(self) return "highs_var(" .. tostring(self.index) .. ")" end

-- Retrieves the expression of the constraint.
function highs_cons:expr() return self.highs:getExpr(self) end

function highs_cons:name(value)
    if value == nil then
        local status, name = self.highs:getRowName(self.index)
        if status ~= HighsStatus.kOk then HighsStatusError("Error retrieving constraint name.", status) end
        return name
    end
    self.highs:passRowName(self.index, value)
end

function highs_cons.__tostring(self) return "highs_cons(" .. tostring(self.index) .. ")" end

-- Performs a sum of linear expressions or handles: items is a vector, a list or a mapping (nested
-- tables are summed through).
local function qsum(items, initial)
    local expr = E.new(initial)
    eachValue(items, function(item) iadd(expr, item) end)
    return expr
end
H.qsum = qsum
lib.qsum = qsum

-- The Highs methods ------------------------------------------------------------------------------

-- Represents infinity in the context of the solver (highspy's property inf).
M.inf = kHighsInf

-- Gets the number of variables (highspy's property numVariables).
function M:numVariables() return self:getNumCol() end

-- Gets the number of constraints (highspy's property numConstrs).
function M:numConstrs() return self:getNumRow() end

-- Disables solver output to the console.
function M:silent(turn_off_output)
    if turn_off_output == nil then turn_off_output = true end
    self:setOptionValue("output_flag", not turn_off_output)
end

-- Runs the solver on the current problem (synchronously: see runAsync).
function M:solve() return self:run() end

-- Alias for the solve method.
function M:optimize() return self:solve() end

-- Retrieves the current objective function (as a linear expression) and sense.
function M:getObjective()
    local lp = self:getLp()
    local objective = blank()
    local cost = lp.col_cost_
    for k = 0, cost.n - 1 do
        if cost[k] ~= 0 then
            objective.idxs[objective.idxs.n], objective.vals[objective.vals.n] = k, cost[k]
            objective.idxs.n, objective.vals.n = objective.idxs.n + 1, objective.vals.n + 1
        end
    end
    objective.constant = lp.offset_
    local _, sense = self:getObjectiveSense()
    return objective, sense
end

-- Updates the costs (obj: a handle, a number or an expression without bounds) and the sense.
function M:setObjective(obj, sense)
    if obj ~= nil then
        -- if we have a single variable, wrap it in a linear expression
        local expr = isExpr(obj) and obj or E.new(obj)
        if expr.bounds ~= nil then HighsError("Objective cannot be an inequality") end
        -- reset objective
        local num = self:numVariables()
        local all, zero = vecNew(num), vecNew(num, 0)
        for k = 0, num - 1 do all[k] = k end
        self:changeColsCost(num, all, zero)
        -- if we have duplicate variables, add the vals
        local idxs, vals = expr:unique_elements()
        self:changeColsCost(idxs.n, idxs, vals)
        self:changeObjectiveOffset(expr.constant or 0)
    end
    if sense ~= nil then self:changeObjectiveSense(sense) end
end

-- Sets the objective (if given) and the sense to minimise, then solves (synchronously).
function M:minimize(obj)
    self:setObjective(obj, ObjSense.kMinimize)
    return self:solve()
end

-- Sets the objective (if given) and the sense to maximise, then solves (synchronously).
function M:maximize(obj)
    self:setObjective(obj, ObjSense.kMaximize)
    return self:solve()
end

-- The value of an index, a handle, an expression or a collection of them in a solution vector.
local function internal_get_value(array_values, index_collection)
    if type(index_collection) == "number" then return array_values[index_collection] end
    if isVar(index_collection) or isCons(index_collection) then return array_values[index_collection.index] end
    if isExpr(index_collection) then return index_collection:evaluate(array_values) end
    if isPlain(index_collection) then
        local out = {}
        for k, v in pairs(index_collection) do
            if k == "n" and type(v) == "number" then
                out.n = v
            else
                out[k] = internal_get_value(array_values, v)
            end
        end
        return out
    end
    HighsError("Unsupported type for value lookup.")
end

-- Gets the value of a variable/index or expression (or a collection of them) in the solution.
function M:val(var) return internal_get_value(self:getSolution().col_value, var) end
function M:vals(idxs) return internal_get_value(self:getSolution().col_value, idxs) end
function M:variableValue(var) return self:val(var) end
function M:variableValues(idxs) return self:vals(idxs) end
function M:allVariableValues() return self:getSolution().col_value end
function M:variableDual(var) return internal_get_value(self:getSolution().col_dual, var) end
function M:variableDuals(idxs) return internal_get_value(self:getSolution().col_dual, idxs) end
function M:allVariableDuals() return self:getSolution().col_dual end
function M:constrValue(con) return internal_get_value(self:getSolution().row_value, con) end
function M:constrValues(cons) return internal_get_value(self:getSolution().row_value, cons) end
function M:allConstrValues() return self:getSolution().row_value end
function M:constrDual(con) return internal_get_value(self:getSolution().row_dual, con) end
function M:constrDuals(cons) return internal_get_value(self:getSolution().row_dual, cons) end
function M:allConstrDuals() return self:getSolution().row_dual end

-- Retrieves the name of a specific variable.
function M:variableName(var)
    local status, name = self:getColName(toIndex(var))
    if status ~= HighsStatus.kOk then HighsStatusError("Variable name not found", status) end
    return name
end

-- Retrieves the names of multiple variables: a collection of the same shape.
function M:variableNames(idxs)
    local out = {}
    for k, v in pairs(idxs) do
        if k == "n" and type(v) == "number" then out.n = v else out[k] = self:variableName(v) end
    end
    return out
end

-- Retrieves the names of all variables in the model.
function M:allVariableNames() return self:getLp().col_names_ end

-- Adds a variable to the model: lb (default 0), ub (default kHighsInf), obj (default 0), type
-- (default kContinuous), name (optional). Returns its handle.
function M:addVariable(lb, ub, obj, vtype, name)
    if lb == nil then lb = 0 end
    if ub == nil then ub = kHighsInf end
    if obj == nil then obj = 0 end
    if vtype == nil then vtype = HighsVarType.kContinuous end
    local status = self:addCol(obj, lb, ub, 0, vec(), vec())
    if status ~= HighsStatus.kOk then HighsStatusError("Failed to add variable to the model.", status) end
    local var = highs_var.new(self:numVariables() - 1, self)
    if vtype ~= HighsVarType.kContinuous then self:changeColIntegrality(var.index, vtype) end
    if name ~= nil then self:passColName(var.index, name) end
    return var
end

-- Splits the arguments of addVariables and addConstrs: the last one is the table of keyword
-- arguments when it is a plain table whose keys are all keyword names of the method.
local VARIABLE_KEYWORDS = { lb = true, ub = true, obj = true, type = true, name = true, name_prefix = true, out_array = true }
local CONSTR_KEYWORDS = { name = true, name_prefix = true }

local function splitArgs(keywords, ...)
    local n = select("#", ...)
    local args = { ... }
    local kwargs
    if n > 0 then
        local last = args[n]
        if last == nil then
            n = n - 1
        elseif isPlain(last) and next(last) ~= nil then
            local all = true
            for key in pairs(last) do
                if not keywords[key] then all = false end
            end
            if all then
                kwargs = last
                n = n - 1
            end
        end
    end
    return args, n, kwargs or {}
end

local function isVarType(v)
    for _, value in pairs(HighsVarType) do
        if v == value then return true end
    end
    return false
end

-- The name of an index in highspy's f"{name_prefix}{i}": a key, or a tuple of keys.
local function keyText(key)
    if type(key) == "number" and key == math.floor(key) then return ("%d"):format(key) end
    return tostring(key)
end

local function tupleText(keys)
    local parts = {}
    for k, key in ipairs(keys) do
        parts[k] = type(key) == "string" and ("'" .. key .. "'") or keyText(key)
    end
    return "(" .. table.concat(parts, ", ") .. ")"
end

local function addVariablesWith(self, dims, ndims, kwargs)
    if ndims == 0 then return nil end
    local out_array = kwargs.out_array
    if out_array ~= nil and type(out_array) ~= "boolean" then
        error(("out_array expected bool or None, got %s"):format(type(out_array)), 0)
    end
    -- if all nvars are numbers, we can assume they are the dimensions
    local shape, allNumbers = {}, true
    local expanded = {}
    for d = 1, ndims do
        local dim = dims[d]
        local keys = {}
        if type(dim) == "number" then
            shape[#shape + 1] = dim
            for i = 0, dim - 1 do keys[#keys + 1] = i end
        else
            allNumbers = false
            local n, at = sequence(dim)
            if not n then HighsError("Invalid parameter.") end
            for k = 0, n - 1 do keys[#keys + 1] = at(k) end
        end
        expanded[d] = keys
    end
    -- the indices: the keys of the one dimension, or the tuples of the product of the dimensions
    local indices = {}
    if ndims == 1 then
        for k, key in ipairs(expanded[1]) do indices[k] = key end
    else
        local function product(d, prefix)
            if d > ndims then
                local tuple = {}
                for k = 1, #prefix do tuple[k] = prefix[k] end
                indices[#indices + 1] = tuple
                return
            end
            for _, key in ipairs(expanded[d]) do
                prefix[d] = key
                product(d + 1, prefix)
            end
            prefix[d] = nil
        end
        product(1, {})
    end
    local N = #indices
    if #shape ~= ndims then shape = { N } end

    -- a parameter's entry for an index: by key (a mapping, nested for tuples)
    local function lookup(x, index)
        if ndims == 1 then return x[index] end
        local v = x
        for _, key in ipairs(index) do
            if type(v) ~= "table" then return nil end
            v = v[key]
        end
        return v
    end
    -- parameter can be scalar, sequence (a vector or a list), or mapping keyed by the indices
    local function ensure(x, accept)
        local out = vecNew(N)
        local ok = true
        for i = 1, N do
            local v = lookup(x, indices[i])
            if not accept(v) then ok = false break end
            out[i - 1] = v
        end
        if ok then return out end
        local n, at = sequence(x)
        if n == N then
            for k = 0, N - 1 do
                local v = at(k)
                if not accept(v) then HighsError("Invalid parameter.") end
                out[k] = v
            end
            return out
        end
        HighsError("Invalid parameter.")
    end
    local function isNumber(v) return type(v) == "number" end
    local function ensure_real(x)
        if type(x) == "number" then return vecNew(N, x) end
        if type(x) == "table" then return ensure(x, isNumber) end
        HighsError("Invalid parameter.")
    end
    local function ensure_HighsVarType(x)
        if x == HighsVarType.kContinuous then return nil end
        if type(x) == "number" and isVarType(x) then return vecNew(N, x) end
        if type(x) == "table" then return ensure(x, isVarType) end
        HighsError("Invalid parameter.")
    end
    local function ensure_optional_str(x)
        if x == nil then return nil end
        local n, at = sequence(x)
        if n == N then
            local names = {}
            for k = 0, N - 1 do
                local v = at(k)
                if type(v) ~= "string" then HighsError("Invalid parameter.") end
                names[k + 1] = v
            end
            return names
        end
        HighsError("Invalid parameter.")
    end
    local function ensure_str_or_none(x)
        if x == nil or type(x) == "string" then return x end
        HighsError("Invalid parameter.")
    end

    local lb = ensure_real(kwargs.lb == nil and 0 or kwargs.lb)
    local ub = ensure_real(kwargs.ub == nil and kHighsInf or kwargs.ub)
    local obj = ensure_real(kwargs.obj == nil and 0 or kwargs.obj)
    local vartype = ensure_HighsVarType(kwargs.type == nil and HighsVarType.kContinuous or kwargs.type)
    local name_prefix = ensure_str_or_none(kwargs.name_prefix)
    local name = ensure_optional_str(kwargs.name)
    if out_array == nil then out_array = allNumbers end

    local start_idx = self:numVariables()
    local idx = vecNew(N)
    for k = 0, N - 1 do idx[k] = start_idx + k end
    local status = self:addCols(N, obj, lb, ub, 0, vec(), vec(), vec())
    if status ~= HighsStatus.kOk then HighsStatusError("Failed to add columns to the model.", status) end

    -- only set integrality if we have non-continuous variables
    if vartype ~= nil then self:changeColsIntegrality(N, idx, vartype) end

    if (name and #name > 0) or (name_prefix and name_prefix ~= "") then
        local names = name
        if not names or #names == 0 then
            names = {}
            for i = 1, N do
                local index = indices[i]
                local text = type(index) == "table" and tupleText(index) or keyText(index)
                names[i] = (name_prefix .. text):gsub(" ", "")
            end
        end
        for k = 0, N - 1 do
            if names[k + 1] == nil then break end
            self:passColName(idx[k], tostring(names[k + 1]))
        end
    end

    if out_array then
        -- an array of handles of the shape of the dimensions (vectors, nested for several)
        local position = 0
        local function build(d)
            local size = shape[d]
            local out = vecNew(size)
            for k = 0, size - 1 do
                if d == #shape then
                    out[k] = highs_var.new(idx[position], self)
                    position = position + 1
                else
                    out[k] = build(d + 1)
                end
            end
            return out
        end
        return build(1)
    end
    -- a mapping from index to handle (nested tables for tuples)
    local result = {}
    for i = 1, N do
        local index = indices[i]
        local var = highs_var.new(idx[i - 1], self)
        if ndims == 1 then
            result[index] = var
        else
            local t = result
            for d = 1, ndims - 1 do
                local key = index[d]
                t[key] = t[key] or {}
                t = t[key]
            end
            t[index[ndims]] = var
        end
    end
    return result
end

-- Adds multiple variables to the model: addVariables(dim, ... [, kwargs]), each dim a number (that
-- many, indexed from 0) or a list of keys; kwargs: lb, ub, obj, type (each a number, a sequence or
-- a mapping by key), name (a sequence of names), name_prefix, out_array.
function M:addVariables(...)
    local dims, ndims, kwargs = splitArgs(VARIABLE_KEYWORDS, ...)
    return addVariablesWith(self, dims, ndims, kwargs)
end

local function withDefaults(kwargs, defaults)
    local out = {}
    for k, v in pairs(kwargs) do out[k] = v end
    for k, v in pairs(defaults) do
        if out[k] == nil then out[k] = v end
    end
    return out
end

-- Alias for the addVariables method, for integer variables.
function M:addIntegrals(...)
    local dims, ndims, kwargs = splitArgs(VARIABLE_KEYWORDS, ...)
    return addVariablesWith(self, dims, ndims, withDefaults(kwargs, { type = HighsVarType.kInteger }))
end

-- Alias for the addVariables method, for binary variables.
function M:addBinaries(...)
    local dims, ndims, kwargs = splitArgs(VARIABLE_KEYWORDS, ...)
    return addVariablesWith(self, dims, ndims, withDefaults(kwargs, { lb = 0, ub = 1, type = HighsVarType.kInteger }))
end

-- Alias for the addVariable method, for integer variables.
function M:addIntegral(lb, ub, obj, name)
    return self:addVariable(lb == nil and 0 or lb, ub == nil and kHighsInf or ub, obj == nil and 0 or obj,
        HighsVarType.kInteger, name)
end

-- Alias for the addVariable method, for binary variables.
function M:addBinary(obj, name)
    return self:addVariable(0, 1, obj == nil and 0 or obj, HighsVarType.kInteger, name)
end

-- Sets index -1 on the handle of the deleted entry and lowers the later ones, in the collections
-- given (nested tables are gone through).
local function renumber(collection, index, class)
    if getmetatable(collection) == class then
        if collection.index > index then
            collection.index = collection.index - 1
        elseif collection.index == index then
            collection.index = -1
        end
    elseif isPlain(collection) then
        for _, v in pairs(collection) do renumber(v, index, class) end
    end
end

-- Deletes a variable from the model and updates the indices of subsequent variables in the
-- collections given.
function M:deleteVariable(var_or_index, ...)
    local index = toIndex(var_or_index)
    if index < self:numVariables() then self:deleteVars(1, vec(index)) end
    for k = 1, select("#", ...) do renumber((select(k, ...)), index, highs_var) end
end

-- Retrieves all variables in the model, as a vector of handles.
function M:getVariables()
    local num = self:numVariables()
    local out = vecNew(num)
    for i = 0, num - 1 do out[i] = highs_var.new(i, self) end
    return out
end

-- Internal method to add a constraint to the model.
local function addRow(self, expr, idx)
    if isExpr(expr) and expr.bounds ~= nil then
        -- if we have duplicate variables, add the vals
        local idxs, vals = expr:unique_elements()
        local status = self:addRow(expr.bounds[0], expr.bounds[1], idxs.n, idxs, vals)
        if status ~= HighsStatus.kOk then HighsStatusError("Error adding constraint to the model.", status) end
        return highs_cons.new(idx, self)
    end
    HighsError("Constraint bounds must be set via comparison (>=,==,<=).")
end

-- Adds a constraint (an expression with bounds, made with le, ge, eq or range) to the model.
function M:addConstr(expr, name)
    local con = addRow(self, expr, self:numConstrs())
    if name ~= nil then self:passRowName(con.index, name) end
    return con
end

-- Adds multiple constraints: addConstrs(list_or_mapping [, kwargs]) or addConstrs(expr, expr, ...
-- [, kwargs]); kwargs: name_prefix, name (a sequence of names). A vector or list gives a vector of
-- handles, a mapping a mapping of them. An error removes the constraints the call added.
function M:addConstrs(...)
    local args, n, kwargs = splitArgs(CONSTR_KEYWORDS, ...)
    local generator
    if n == 1 and isPlain(args[1]) then
        generator = args[1]
    else
        generator = {}
        for k = 1, n do generator[k] = args[k] end
    end
    local name_prefix, name = kwargs.name_prefix, kwargs.name
    local initial_rows = self:numConstrs()
    local cons
    local ok, problem = pcall(function()
        local count, at = sequence(generator)
        if count then
            cons = vecNew(count)
            for k = 0, count - 1 do cons[k] = addRow(self, at(k), initial_rows + k) end
        else
            cons = {}
            for k, key in ipairs(sortedKeys(generator)) do
                cons[key] = addRow(self, generator[key], initial_rows + k - 1)
            end
        end
        local names = name
        local numNames = names and sequence(names) or 0
        if numNames > 0 or (name_prefix and name_prefix ~= "") then
            local at
            if numNames > 0 then
                numNames, at = sequence(names)
            else
                numNames = self:numConstrs() - initial_rows
                at = function(k) return name_prefix .. keyText(k) end
            end
            local c = initial_rows
            for k = 0, numNames - 1 do
                if c >= self:numConstrs() then break end
                self:passRowName(c, tostring(at(k)))
                c = c + 1
            end
        end
    end)
    if not ok then
        -- rollback model if error - remove any constraints that were added
        local num = self:numConstrs() - initial_rows
        local set = vecNew(num)
        for k = 0, num - 1 do set[k] = initial_rows + k end
        local status = self:deleteRows(num, set)
        if status ~= HighsStatus.kOk then
            HighsStatusError("Failed to rollback model after failure.  Model might be in a undeterminate state.", status)
        end
        error(problem, 0)
    end
    return cons
end

-- Creates a new highs_linear_expression object.
function M:expr(optional) return E.new(optional) end

-- highspy's bindings getRow and getRowEntries, through Highs::getRows
local function getRow(self, row)
    local lower, upper = vec(0), vec(0)
    local status, _, num_nz = self:getRows(1, vec(row), lower, upper, nil, nil, nil)
    return status, lower[0], upper[0], num_nz
end

local function getRowEntries(self, row)
    local _, _, num_nz = self:getRows(1, vec(row), nil, nil, nil, nil, nil)
    if not (num_nz and num_nz > 0) then num_nz = 1 end
    local start, index, value = vec(0), vecNew(num_nz, 0), vecNew(num_nz, 0)
    local status = self:getRows(1, vec(row), nil, nil, start, index, value)
    return status, index, value
end

-- Retrieves the highs_linear_expression of a constraint.
function M:getExpr(cons)
    local row = toIndex(cons)
    local status, lb, ub = getRow(self, row)
    if status ~= HighsStatus.kOk then HighsStatusError("Error retrieving constraint expression.", status) end
    local idx, val
    status, idx, val = getRowEntries(self, row)
    if status ~= HighsStatus.kOk then HighsStatusError("Error retrieving constraint expression entries.", status) end
    local expr = blank()
    expr.bounds = vec(lb, ub)
    expr.idxs = copyVec(idx)
    expr.vals = copyVec(val)
    return expr
end

-- Changes the coefficient of a variable in a constraint.
function M:chgCoeff(cons, var, val) self:changeCoeff(toIndex(cons), toIndex(var), val) end

-- Retrieves all constraints in the model, as a vector of handles.
function M:getConstrs()
    local num = self:numConstrs()
    local out = vecNew(num)
    for i = 0, num - 1 do out[i] = highs_cons.new(i, self) end
    return out
end

-- Removes a constraint from the model and updates the indices of subsequent constraints in the
-- collections given.
function M:removeConstr(cons_or_index, ...)
    local index = toIndex(cons_or_index)
    if index < self:numConstrs() then
        local status = self:deleteRows(1, vec(index))
        if status ~= HighsStatus.kOk then HighsStatusError("Failed to delete constraint from the model.", status) end
        for k = 1, select("#", ...) do renumber((select(k, ...)), index, highs_cons) end
    end
end

function M:setMinimize() self:changeObjectiveSense(ObjSense.kMinimize) end
function M:setMaximize() self:changeObjectiveSense(ObjSense.kMaximize) end

local function setIntegrality(self, var_or_collection, integrality)
    if isPlain(var_or_collection) then
        local idx = vec()
        eachValue(var_or_collection, function(v)
            idx[idx.n] = toIndex(v)
            idx.n = idx.n + 1
        end)
        self:changeColsIntegrality(idx.n, idx, vecNew(idx.n, integrality))
    else
        self:changeColIntegrality(toIndex(var_or_collection), integrality)
    end
end

-- Sets a variable/collection to integer.
function M:setInteger(var_or_collection) setIntegrality(self, var_or_collection, HighsVarType.kInteger) end

-- Sets a variable/collection to continuous.
function M:setContinuous(var_or_collection) setIntegrality(self, var_or_collection, HighsVarType.kContinuous) end

-- Performs a sum of linear expressions or handles (highspy's static method qsum).
function M:qsum(items, initial) return qsum(items, initial) end

---------------------------------------------------------------------------------------------------
-- 3. A run spread over frames
---------------------------------------------------------------------------------------------------

local DEFAULT_BUDGET = 0.008 -- seconds of work per frame
-- Calls of H.tick between two looks at the clock. One: the solver's calls can be tenths of a
-- second apart (a factorisation, a heuristic), so skipping any of them freezes the game.
local DEFAULT_INTERVAL = 1

local co_create, co_resume, co_yield, co_status, co_running =
    coroutine.create, coroutine.resume, coroutine.yield, coroutine.status, coroutine.running

-- The clock, in seconds: debugprofilestop in the game (milliseconds), os.clock elsewhere.
local profilestop = rawget(_G, "debugprofilestop")
local osLib = rawget(_G, "os")
local function systemClock()
    if profilestop then return profilestop() / 1000 end
    if osLib and osLib.clock then return osLib.clock() end
    return 0
end
local clock = systemClock

-- For tests and hosts with their own clock: fn() returns seconds; nil restores the default.
function Interface.setClock(fn) clock = fn or systemClock end

local Job = {}
Job.__index = Job
Interface.Job = Job

local jobs = {} -- the running jobs, in the order they started
Interface.jobs = jobs
local jobOf = setmetatable({}, { __mode = "k" }) -- the job of a Highs object
local current -- the job being advanced
local turn = 0 -- which job a frame starts with

local function pack(...) return { n = select("#", ...), ... } end

-- H.tick while a job runs: true once the job is cancelled; every `interval` calls a look at the
-- clock, and when the budget is used up, the frame is given back.
local function jobTick()
    local job = current
    if job.cancelled then return true end
    local calls = job.calls + 1
    if calls < job.interval then
        job.calls = calls
        return false
    end
    job.calls = 0
    if clock() >= job.deadline and co_running() == job.co then
        co_yield()
        return job.cancelled
    end
    return false
end

local function traceback(co, err)
    local message = tostring(err)
    local debugLib = rawget(_G, "debug")
    if type(debugLib) == "table" and debugLib.traceback then return debugLib.traceback(co, message) end
    local debugstack = rawget(_G, "debugstack")
    if debugstack then
        local ok, stack = pcall(debugstack, co)
        if ok and stack then return message .. "\n" .. stack end
    end
    return message
end

local INFO_FIELDS = { "simplex_iteration_count", "ipm_iteration_count", "crossover_iteration_count",
    "pdlp_iteration_count", "qp_iteration_count", "mip_node_count", "objective_function_value",
    "mip_primal_bound", "mip_dual_bound", "mip_gap" }

-- The live figures of a MIP solve. HiGHS fills the info record only when the MIP solve ends, but
-- it hands node count, bounds and gap to the kCallbackMipInterrupt callback at every check of its
-- limits (HighsMipSolverData::checkLimits, top-level MIP only) and to kCallbackMipLogging with
-- every line of the progress table. While a job of runAsync runs, the layer listens to those two
-- beside the user's callback: the Highs object's HighsCallback gets its own callbackActive and
-- callbackAction (fields of that object, removed when the job ends) that report the two types as
-- active, keep the latest data, and pass every call on to the user's callback exactly when the
-- user's callback is set and started for that type, returning the user's answer (otherwise
-- false: no interrupt). checkLimits calls the callback only when a user callback is set, so when
-- none is, a function that is never called stands in for it (the log options, which the logging
-- callback uses, are not touched). `explored` is 100 * pruned_treeweight, the "Expl." column of
-- the progress table, which the port's setCallbackDataOut adds to the data as mip_explored.
local LIVE_FIELDS = { "mip_node_count", "mip_primal_bound", "mip_dual_bound", "mip_gap" }
local function noCallback() end

local function listen(job, highs)
    local callback = highs.callback_
    if type(callback) ~= "table" or job.listening then return end
    local HighsCallback = H.HighsCallback
    local mipInterrupt, mipLogging = H.kCallbackMipInterrupt, H.kCallbackMipLogging
    local live = {}
    job.live = live
    job.listening = callback
    if callback.user_callback == nil then callback.user_callback = noCallback end
    callback.callbackActive = function(self, callback_type)
        if callback_type == mipInterrupt or callback_type == mipLogging then return true end
        return HighsCallback.callbackActive(self, callback_type)
    end
    callback.callbackAction = function(self, callback_type, message)
        if callback_type == mipInterrupt or callback_type == mipLogging then
            local data_out = self.data_out
            for _, name in ipairs(LIVE_FIELDS) do live[name] = data_out[name] end
            if type(data_out.mip_explored) == "number" then live.explored = 100 * data_out.mip_explored end
            if not HighsCallback.callbackActive(self, callback_type) then return false end
        end
        return HighsCallback.callbackAction(self, callback_type, message)
    end
end

local function unlisten(job)
    local callback = job.listening
    if not callback then return end
    job.listening = nil
    callback.callbackActive = nil
    callback.callbackAction = nil
    if callback.user_callback == noCallback then callback.user_callback = nil end
end

-- What is cheap to read while a job runs: the seconds since it started and, for a solve, the
-- counts and bounds of the solver's info record that are there, and during a MIP solve the
-- latest node count, bounds, gap and share explored that the MIP solver gave its callbacks.
local function progressInfo(job)
    local info = { elapsed = clock() - job.started }
    local highs = job.highs
    if highs then
        local record = highs.info_
        if record then
            for _, name in ipairs(INFO_FIELDS) do
                if type(record[name]) == "number" then info[name] = record[name] end
            end
        end
        -- (only while the info record has no MIP figures of its own: it gets them when the MIP
        -- solve ends)
        local live = job.live
        if live and live.mip_node_count ~= nil and not ((info.mip_node_count or -1) >= 0) then
            for _, name in ipairs(LIVE_FIELDS) do info[name] = live[name] end
            info.explored = live.explored
        end
        -- the simplex counts its iterations as it goes; the info record has them only at the end
        local ekk = highs.ekk_instance_
        if type(ekk) == "table" and type(ekk.iteration_count_) == "number"
            and ekk.iteration_count_ > (info.simplex_iteration_count or -1) then
            info.simplex_iteration_count = ekk.iteration_count_
        end
    end
    return info
end

local function finish(job, status)
    job.status_ = status
    unlisten(job)
    for k = #jobs, 1, -1 do
        if jobs[k] == job then table.remove(jobs, k) end
    end
    if job.highs and jobOf[job.highs] == job then jobOf[job.highs] = nil end
    if #jobs == 0 and Interface.frame then Interface.frame:Hide() end
end

local function report(job, message)
    if job.onError then return job.onError(message) end
    local handler = rawget(_G, "geterrorhandler")
    if handler then return handler()(message) end
    error(message, 0)
end

-- Advances a job by at most `budget` seconds (plus one check interval). True when it has finished.
local function advance(job, budget)
    if job.status_ ~= "running" then return true end
    if current then error("LibILP: a job cannot advance another job", 3) end
    job.deadline = clock() + budget
    job.calls = 0
    local saved = H.tick
    current = job
    H.tick = jobTick
    local results = pack(co_resume(job.co))
    H.tick = saved
    current = nil
    if not results[1] then
        job.message = traceback(job.co, results[2])
        finish(job, "failed")
        report(job, job.message)
        return true
    end
    if co_status(job.co) == "dead" then
        local out = { n = results.n - 1 }
        for k = 2, results.n do out[k - 1] = results[k] end
        job.results = out
        finish(job, job.cancelled and "cancelled" or "done")
        if job.onDone then job.onDone(unpack(out, 1, out.n)) end
        return true
    end
    if job.onProgress then job.onProgress(progressInfo(job)) end
    return false
end

-- "running", "done", "cancelled" or "failed"
function Job:status() return self.status_ end

-- Makes the work stop at its next check (H.tick returns true from then on).
function Job:cancel()
    if self.status_ == "running" then self.cancelled = true end
end

-- Advances the job by hand (seconds: default its frameBudget); true when it has finished.
function Job:step(seconds) return advance(self, seconds or self.frameBudget) end

-- What the function returned (for runAsync: status, highs), once finished.
function Job:result()
    local out = self.results
    if not out then return end
    return unpack(out, 1, out.n)
end

local function showFrame()
    local frame = Interface.frame
    if not frame then
        local CreateFrame = rawget(_G, "CreateFrame")
        if not CreateFrame then return end
        frame = CreateFrame("Frame")
        frame:SetScript("OnUpdate", function() lib.pump() end)
        Interface.frame = frame
    end
    frame:Show()
end

-- Runs fn in a coroutine, spread over frames; returns the job at once, before any work.
function lib.spawn(fn, options)
    if type(fn) ~= "function" then error("LibILP.spawn: a function is expected", 2) end
    options = options or {}
    local job = setmetatable({
        co = co_create(fn),
        status_ = "running",
        cancelled = false,
        frameBudget = options.frameBudget or DEFAULT_BUDGET,
        interval = options.checkInterval or DEFAULT_INTERVAL,
        onDone = options.onDone,
        onProgress = options.onProgress,
        onError = options.onError,
        calls = 0,
        deadline = 0,
        started = clock(),
    }, Job)
    jobs[#jobs + 1] = job
    showFrame()
    return job
end

-- Advances every job once, sharing `seconds` (default: the largest frameBudget of the jobs)
-- between them; returns how many jobs are still running.
function lib.pump(seconds)
    local count = #jobs
    if count == 0 then return 0 end
    local budget = seconds
    if budget == nil then
        budget = 0
        for k = 1, count do
            if jobs[k].frameBudget > budget then budget = jobs[k].frameBudget end
        end
    end
    -- a different job goes first every frame, so that none is left without time
    local order = {}
    for k = 1, count do order[k] = jobs[(turn + k - 1) % count + 1] end
    turn = turn + 1
    local t0 = clock()
    for k = 1, count do
        local job = order[k]
        if job.status_ == "running" then
            local left = budget - (clock() - t0)
            if left <= 0 then break end
            local share = left / (count - k + 1)
            if share > job.frameBudget then share = job.frameBudget end
            advance(job, share)
        end
    end
    return #jobs
end

-- Starts run() spread over frames and returns the job at once; onDone(status, highs).
function M:runAsync(options)
    local running = jobOf[self]
    if running and running.status_ == "running" then HighsError("Solver is already running.") end
    local highs = self
    local job
    job = lib.spawn(function()
        listen(job, highs) -- the live MIP figures for onProgress, until the run ends
        local status = highs:run()
        unlisten(job)
        return status, highs
    end, options)
    job.highs = self
    jobOf[self] = job
    return job
end

-- Signals the solver to stop (the job of runAsync), as highspy's cancelSolve does.
function M:cancelSolve()
    local job = jobOf[self]
    if job then job:cancel() end
end

-- The conveniences become methods of Highs (where HiGHS has no method of that name).
for name, method in pairs(M) do
    if rawget(Highs, name) == nil then Highs[name] = method end
end
