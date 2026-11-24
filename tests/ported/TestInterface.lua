-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- The port's own tests of the interface for addons (src/Interface.lua), a layer that exists only
-- in the Lua port: HiGHS tests its C, Fortran and Python interfaces the same way. Three parts:
--
--   1. the entry point: the names an addon reads from LibILP;
--   2. the conveniences of highspy's modelling layer (highspy/highspy/highs.py), checked against a
--      recording stand-in for the Highs class: each convenience must make exactly the calls, with
--      exactly the arguments, that highs.py makes for the same use (the expected calls below were
--      taken from highspy 1.16.0 with its _Highs methods wrapped by a recorder); then the same
--      against the real class, up to but not including run;
--   3. the run spread over frames, with a fake long computation and a fake clock, so that the
--      timings are exact; and one end-to-end solve through runAsync and LibILP.pump.
dofile("tests/load.lua")()
local H = dofile("tests/load.lua")("Interface")
local defaultTick = H.tick

local vec = H.vec
local inf = H.kHighsInf
local HighsStatus = H.HighsStatus
local HighsVarType = H.HighsVarType
local ObjSense = H.ObjSense

-- Equality of two values, tables compared entry by entry (vectors with their n).
local function same(a, b)
    if type(a) ~= "table" or type(b) ~= "table" then
        if LibILP.highs.isnan(a) and LibILP.highs.isnan(b) then return true end -- NaN
        return a == b
    end
    if getmetatable(a) and getmetatable(a) == getmetatable(b) and rawequal(a, b) then return true end
    for k, v in pairs(a) do
        if not same(v, b[k]) then return false end
    end
    for k in pairs(b) do
        if a[k] == nil then return false end
    end
    return true
end

local function show(v)
    if type(v) ~= "table" then return type(v) == "string" and ("%q"):format(v) or tostring(v) end
    local parts = {}
    if v.n then
        for i = 0, v.n - 1 do parts[#parts + 1] = show(v[i]) end
        return "vec(" .. table.concat(parts, ", ") .. ")"
    end
    local keys = {}
    for k in pairs(v) do keys[#keys + 1] = k end
    table.sort(keys, function(x, y) return tostring(x) < tostring(y) end)
    for _, k in ipairs(keys) do parts[#parts + 1] = tostring(k) .. "=" .. show(v[k]) end
    return "{" .. table.concat(parts, ", ") .. "}"
end

local function errorOf(fn, ...)
    local ok, e = pcall(fn, ...)
    if ok then return nil end
    return tostring(e)
end

local function raises(fn, text)
    local e = errorOf(fn)
    return e ~= nil and e:find(text, 1, true) ~= nil, e
end

-- The recording stand-in for the Highs class: the plain methods the conveniences call, each
-- recording its call (vectors copied as they are at the call) and answering as HiGHS would.
-- Its other methods are the conveniences themselves (H.Interface.methods).
local StandIn = {}
local quiet = { getNumCol = true, getNumRow = true, getSolution = true, getLp = true, getObjectiveSense = true }

local function snapshot(v)
    if type(v) ~= "table" or getmetatable(v) then return v end
    local c = {}
    for k, x in pairs(v) do c[k] = x end
    return c
end

local function record(self, name, ...)
    if quiet[name] then return end
    local call = { name }
    for i = 1, select("#", ...) do call[i + 1] = snapshot((select(i, ...))) end
    self.calls[#self.calls + 1] = call
end

local function newStandIn()
    local s = {
        calls = {}, fail = {}, num_col = 0, num_row = 0, rows = {}, sense = ObjSense.kMinimize,
        col_names = {}, row_names = {},
        lp = { col_cost_ = vec(), offset_ = 0, col_names_ = vec() },
        solution = { col_value = vec(), col_dual = vec(), row_value = vec(), row_dual = vec() },
    }
    return setmetatable(s, { __index = function(_, k) return StandIn[k] or (H.Interface and H.Interface.methods[k]) end })
end

local function wrap(name, fn)
    StandIn[name] = function(self, ...)
        record(self, name, ...)
        if self.fail[name] then return self.fail[name] end
        return fn(self, ...)
    end
end

wrap("getNumCol", function(self) return self.num_col end)
wrap("getNumRow", function(self) return self.num_row end)
wrap("getSolution", function(self) return self.solution end)
wrap("getLp", function(self) return self.lp end)
wrap("getObjectiveSense", function(self) return HighsStatus.kOk, self.sense end)
wrap("addCol", function(self)
    self.lp.col_cost_[self.num_col] = 0
    self.num_col = self.num_col + 1
    self.lp.col_cost_.n = self.num_col
    return HighsStatus.kOk
end)
wrap("addCols", function(self, n)
    for _ = 1, n do
        self.lp.col_cost_[self.num_col] = 0
        self.num_col = self.num_col + 1
    end
    self.lp.col_cost_.n = self.num_col
    return HighsStatus.kOk
end)
wrap("addRow", function(self, lower, upper, nnz, index, value)
    local row = { lower = lower, upper = upper, index = {}, value = {}, nnz = nnz }
    for k = 0, nnz - 1 do row.index[k], row.value[k] = index[k], value[k] end
    self.rows[self.num_row] = row
    self.num_row = self.num_row + 1
    return HighsStatus.kOk
end)
for _, name in ipairs({ "changeColIntegrality", "changeColsIntegrality", "changeObjectiveOffset", "changeCoeff",
    "run", "setOptionValue" }) do
    wrap(name, function() return HighsStatus.kOk end)
end
wrap("changeObjectiveOffset", function(self, offset) self.lp.offset_ = offset; return HighsStatus.kOk end)
wrap("changeObjectiveSense", function(self, sense) self.sense = sense; return HighsStatus.kOk end)
wrap("changeColsCost", function(self, n, set, cost)
    for k = 0, n - 1 do self.lp.col_cost_[set[k]] = cost[k] end
    return HighsStatus.kOk
end)
wrap("passColName", function(self, col, name) self.col_names[col] = name; return HighsStatus.kOk end)
wrap("passRowName", function(self, row, name) self.row_names[row] = name; return HighsStatus.kOk end)
wrap("getColName", function(self, col)
    if self.col_names[col] == nil then return HighsStatus.kError end
    return HighsStatus.kOk, self.col_names[col]
end)
wrap("getRowName", function(self, row)
    if self.row_names[row] == nil then return HighsStatus.kError end
    return HighsStatus.kOk, self.row_names[row]
end)
-- getRows by set, one row: fills lower, upper, start, index, value where they are given
wrap("getRows", function(self, n, set, lower, upper, start, index, value)
    local row = self.rows[set[0]]
    if not row then return HighsStatus.kError end
    if lower then lower[0] = row.lower end
    if upper then upper[0] = row.upper end
    if start then start[0] = 0 end
    if index then for k = 0, row.nnz - 1 do index[k] = row.index[k] end end
    if value then for k = 0, row.nnz - 1 do value[k] = row.value[k] end end
    return HighsStatus.kOk, 1, row.nnz
end)
wrap("deleteVars", function(self, n) self.num_col = self.num_col - n; return HighsStatus.kOk end)
wrap("deleteRows", function(self, n) self.num_row = self.num_row - n; return HighsStatus.kOk end)

-- The calls recorded since the last look, as a list.
local function calls(s)
    local list = s.calls
    s.calls = {}
    return list
end

local function sameCalls(got, want)
    local ok = #got == #want
    for i = 1, math.max(#got, #want) do
        if not same(got[i], want[i]) then ok = false end
    end
    if ok then return true end
    local lines = { "calls differ; got:" }
    for _, c in ipairs(got) do lines[#lines + 1] = "  " .. show(c) end
    lines[#lines + 1] = "want:"
    for _, c in ipairs(want) do lines[#lines + 1] = "  " .. show(c) end
    return false, table.concat(lines, "\n")
end

local function requireInterface()
    REQUIRE(H.Interface ~= nil, "src/Interface.lua defines H.Interface")
end

---------------------------------------------------------------------------------------------------
-- 1. The entry point
---------------------------------------------------------------------------------------------------

TEST_CASE("interface-names", "[interface]", function()
    REQUIRE(LibILP.Highs ~= nil)
    CHECK(rawequal(LibILP.Highs, H.Highs))
    CHECK(LibILP.kHighsInf == H.kHighsInf)
    for _, name in ipairs({ "HighsStatus", "HighsModelStatus", "ObjSense", "HighsVarType", "HighsBasisStatus" }) do
        CHECK(LibILP[name] ~= nil and rawequal(LibILP[name], H[name]), name)
    end
    -- highspy's module-level names of its modelling layer
    for _, name in ipairs({ "highs_var", "highs_cons", "highs_linear_expression", "qsum" }) do
        CHECK(LibILP[name] ~= nil and rawequal(LibILP[name], H[name]), name)
    end
    CHECK(type(LibILP.spawn) == "function")
    CHECK(type(LibILP.pump) == "function")
    local highs = LibILP.Highs.new()
    CHECK(getmetatable(highs) == H.Highs)
    -- the methods are HiGHS's own, not wrapped
    CHECK(rawequal(highs.addCol, H.Highs.addCol))
    CHECK(rawequal(highs.run, H.Highs.run))
    CHECK(type(highs.runAsync) == "function")
    CHECK(highs.inf == inf)
end)

-- the constants an addon needs for callbacks and for the status of a solution
TEST_CASE("interface-constants", "[interface]", function()
    for _, name in ipairs({ "kCallbackLogging", "kCallbackMipInterrupt", "kCallbackMipLogging",
        "kCallbackMipSolution", "kCallbackMipImprovingSolution", "kCallbackSimplexInterrupt",
        "kCallbackIpmInterrupt", "kSolutionStatusNone", "kSolutionStatusInfeasible",
        "kSolutionStatusFeasible", "kHighsInf" }) do
        CHECK(type(LibILP[name]) == "number" and LibILP[name] == H[name], name)
    end
    CHECK(LibILP.kCallbackMipInterrupt == 6 and LibILP.kCallbackMipLogging == 5)
    CHECK(LibILP.kSolutionStatusFeasible == 2)
    CHECK(rawequal(LibILP.HighsCallbackType, H.HighsCallbackType))
    CHECK(rawequal(LibILP.SolutionStatus, H.SolutionStatus))
end)

---------------------------------------------------------------------------------------------------
-- 2. The conveniences of highspy's modelling layer, against the recording stand-in
---------------------------------------------------------------------------------------------------

TEST_CASE("interface-addVariable", "[interface]", function()
    requireInterface()
    local s = newStandIn()
    local x = s:addVariable()
    CHECK(sameCalls(calls(s), { { "addCol", 0, 0, inf, 0, vec(), vec() } }))
    CHECK(getmetatable(x) == H.highs_var and x.index == 0)
    local y = s:addVariable(-1, 5, 2.5, HighsVarType.kInteger, "x")
    CHECK(sameCalls(calls(s), {
        { "addCol", 2.5, -1, 5, 0, vec(), vec() },
        { "changeColIntegrality", 1, HighsVarType.kInteger },
        { "passColName", 1, "x" },
    }))
    CHECK(y.index == 1)
    local b = s:addBinary(3, "b")
    CHECK(sameCalls(calls(s), {
        { "addCol", 3, 0, 1, 0, vec(), vec() },
        { "changeColIntegrality", 2, HighsVarType.kInteger },
        { "passColName", 2, "b" },
    }))
    CHECK(b.index == 2)
    s:addIntegral(1, 9, 0.5)
    CHECK(sameCalls(calls(s), {
        { "addCol", 0.5, 1, 9, 0, vec(), vec() },
        { "changeColIntegrality", 3, HighsVarType.kInteger },
    }))
    -- a handle's name, read and set
    CHECK(b:name() == "b")
    b:name("bin")
    CHECK(sameCalls(calls(s), { { "getColName", 2 }, { "passColName", 2, "bin" } }))
    -- what HiGHS refuses is an error, with highspy's message
    s.fail.addCol = HighsStatus.kError
    CHECK(raises(function() s:addVariable() end,
        "Failed to add variable to the model. failed with HiGHS status kError"))
    CHECK(s:numVariables() == 4)
end)

TEST_CASE("interface-addVariables", "[interface]", function()
    requireInterface()
    local s = newStandIn()
    local x = s:addVariables(3, { lb = 1, ub = { 2, 3, 4 }, obj = 0.5, name_prefix = "x" })
    CHECK(sameCalls(calls(s), {
        { "addCols", 3, vec(0.5, 0.5, 0.5), vec(1, 1, 1), vec(2, 3, 4), 0, vec(), vec(), vec() },
        { "passColName", 0, "x0" }, { "passColName", 1, "x1" }, { "passColName", 2, "x2" },
    }))
    CHECK(x.n == 3 and x[0].index == 0 and x[2].index == 2)

    s = newStandIn()
    local v = s:addVariables({ "ore", "bar" }, { ub = { ore = 7, bar = 8 }, type = HighsVarType.kInteger })
    CHECK(sameCalls(calls(s), {
        { "addCols", 2, vec(0, 0), vec(0, 0), vec(7, 8), 0, vec(), vec(), vec() },
        { "changeColsIntegrality", 2, vec(0, 1), vec(1, 1) },
    }))
    CHECK(v.ore.index == 0 and v.bar.index == 1)

    s = newStandIn()
    local y = s:addVariables(2, 2, { name_prefix = "y" })
    CHECK(sameCalls(calls(s), {
        { "addCols", 4, vec(0, 0, 0, 0), vec(0, 0, 0, 0), vec(inf, inf, inf, inf), 0, vec(), vec(), vec() },
        { "passColName", 0, "y(0,0)" }, { "passColName", 1, "y(0,1)" },
        { "passColName", 2, "y(1,0)" }, { "passColName", 3, "y(1,1)" },
    }))
    CHECK(y[1][0].index == 2 and y.n == 2 and y[1].n == 2)

    s = newStandIn()
    s:addBinaries(2)
    CHECK(sameCalls(calls(s), {
        { "addCols", 2, vec(0, 0), vec(0, 0), vec(1, 1), 0, vec(), vec(), vec() },
        { "changeColsIntegrality", 2, vec(0, 1), vec(1, 1) },
    }))
    s = newStandIn()
    s:addIntegrals(2, { name = { "p", "q" } })
    CHECK(sameCalls(calls(s), {
        { "addCols", 2, vec(0, 0), vec(0, 0), vec(inf, inf), 0, vec(), vec(), vec() },
        { "changeColsIntegrality", 2, vec(0, 1), vec(1, 1) },
        { "passColName", 0, "p" }, { "passColName", 1, "q" },
    }))
    CHECK(s:addVariables() == nil)
    CHECK(raises(function() s:addVariables(2, { lb = { 1, 2, 3 } }) end, "Invalid parameter."))
    CHECK(raises(function() s:addVariables(2, { name_prefix = 5 }) end, "Invalid parameter."))
    CHECK(raises(function() s:addVariables(2, { out_array = 1 }) end, "out_array expected bool or None"))
end)

TEST_CASE("interface-expressions", "[interface]", function()
    requireInterface()
    local s = newStandIn()
    local x, y, z = s:addVariable(), s:addVariable(), s:addVariable()
    local E = H.highs_linear_expression
    -- the operators on handles and expressions, and highspy's representation of the result
    local e = x + 2 * y - x + 3 * z + 4
    CHECK(getmetatable(e) == E)
    CHECK(same(e.idxs, vec(0, 1, 0, 2)) and same(e.vals, vec(1, 2, -1, 3)) and e.constant == 4 and e.bounds == nil)
    local idxs, vals = e:unique_elements()
    CHECK(same(idxs, vec(0, 1, 2)) and same(vals, vec(0, 2, 3)))
    idxs, vals = e:reduced_elements()
    CHECK(same(idxs, vec(1, 2)) and same(vals, vec(2, 3)))
    local n = -x
    CHECK(same(n.idxs, vec(0)) and same(n.vals, vec(-1)) and n.constant == nil)
    local m = -(x + 1)
    CHECK(same(m.vals, vec(-1)) and m.constant == -1)
    local r = 5 - x
    CHECK(same(r.idxs, vec(0)) and same(r.vals, vec(-1)) and r.constant == 5)
    local d = (2 * x + 4) / 2
    CHECK(same(d.vals, vec(1)) and d.constant == 2)
    local k = (H.highs_linear_expression.new(3)) * x
    CHECK(same(k.idxs, vec(0)) and same(k.vals, vec(3)) and k.constant == nil)
    -- operands are not changed by an operation
    local a = x + y
    local _ = a + z
    CHECK(same(a.idxs, vec(0, 1)))
    -- qsum, highspy's sum of a collection
    local q = LibILP.qsum({ x, y, 2 * z })
    CHECK(same(q.idxs, vec(0, 1, 2)) and same(q.vals, vec(1, 1, 2)))
    local q0 = s:qsum(vec(x, y), 1)
    CHECK(same(q0.idxs, vec(0, 1)) and q0.constant == 1)
    -- what highspy refuses
    CHECK(raises(function() return x * y end, "Only linear expressions are allowed."))
    CHECK(raises(function() return 2 / x end, "Only division of a linear expression by a scalar is allowed."))
    CHECK(raises(function() return (x + 1) * (y + 1) end, "Unexpected parameters."))
    CHECK(raises(function() return x / 0 end, "division by zero"))
    CHECK(raises(function() return x:le(1) + 2 end, "Cannot add a constant to a bounded constraint"))
    CHECK(raises(function() return x:le(1) + (y + 1) end, "Cannot add a bounded constraint to a constraint with a constant"))
    CHECK(raises(function() return x:le(1) - 2 end, "Cannot subtract a constant to a bounded constraint"))
    CHECK(raises(function() return E.new("a") end, "Unsupported type for linear expression initialization."))
    CHECK(sameCalls(calls(s), { { "addCol", 0, 0, inf, 0, vec(), vec() }, { "addCol", 0, 0, inf, 0, vec(), vec() },
        { "addCol", 0, 0, inf, 0, vec(), vec() } }))
end)

TEST_CASE("interface-comparisons", "[interface]", function()
    requireInterface()
    local s = newStandIn()
    local x, y = s:addVariable(), s:addVariable()
    calls(s)
    -- highspy's rules for which side the variables and the constants go to (highs.py, the comment
    -- above highs_linear_expression), one constraint each
    local list = {
        x:le(y + 2), (x + 2):ge(y), (x + 2):le(y + 3), (y + 3):eq(x + 2), x:eq(5), (2 * x + y):ge(3),
        -(x - y):le(1), (x + y):eq({ 1, 4 }), (x + y):range(1, 6), y:range(x + 2, x + 5),
        (x + y):le(3) + x:ge(1), 2 * x:le(3), ((x - 2 * y) / 2):ge(-1),
    }
    for i, c in ipairs(list) do CHECK(s:addConstr(c).index == i - 1) end
    CHECK(sameCalls(calls(s), {
        { "addRow", -inf, 2, 2, vec(0, 1), vec(1, -1) },
        { "addRow", -inf, 2, 2, vec(0, 1), vec(-1, 1) },
        { "addRow", -inf, 1, 2, vec(0, 1), vec(1, -1) },
        { "addRow", -1, -1, 2, vec(0, 1), vec(-1, 1) },
        { "addRow", 5, 5, 1, vec(0), vec(1) },
        { "addRow", 3, inf, 2, vec(0, 1), vec(2, 1) },
        { "addRow", -1, inf, 2, vec(0, 1), vec(-1, 1) },
        { "addRow", 1, 4, 2, vec(0, 1), vec(1, 1) },
        { "addRow", 1, 6, 2, vec(0, 1), vec(1, 1) },
        { "addRow", 2, 5, 2, vec(0, 1), vec(-1, 1) },
        { "addRow", -inf, inf, 2, vec(0, 1), vec(2, 1) },
        { "addRow", -inf, 6, 1, vec(0), vec(2) },
        { "addRow", -1, inf, 2, vec(0, 1), vec(0.5, -1) },
    }))
    CHECK(raises(function() return x:le(1):le(2) end, "Bounds have already been set."))
    CHECK(raises(function() return (x + 1):le(y:ge(2)) end, "Bounds have already been set."))
    CHECK(raises(function() return (x + y):eq({ 1, "a" }) end, "Provided bounds were not valid numbers."))
    CHECK(raises(function() return y:range(x + 2, 3) end, "Mismatched variables in chain comparison."))
    CHECK(raises(function() return x:le("a") end, "Unsupported type for comparison."))
    -- evaluate, as val reads it
    local c = (x + 2 * y):le(5)
    CHECK(c:evaluate(vec(1, 2)) == true and c:evaluate(vec(2, 2)) == false)
    CHECK((x + 2 * y + 1):evaluate(vec(1, 2)) == 6)
end)

TEST_CASE("interface-addConstr", "[interface]", function()
    requireInterface()
    local s = newStandIn()
    local x, y, z = s:addVariable(), s:addVariable(), s:addVariable()
    calls(s)
    -- repeated variables are merged, constants move to the right-hand side
    local c = s:addConstr((x + 2 * y - x + 3 * z + 4):le(10), "c")
    CHECK(sameCalls(calls(s), {
        { "addRow", -inf, 6, 3, vec(0, 1, 2), vec(0, 2, 3) },
        { "passRowName", 0, "c" },
    }))
    CHECK(getmetatable(c) == H.highs_cons and c.index == 0 and c:name() == "c")
    calls(s)
    CHECK(raises(function() s:addConstr(x + 1) end, "Constraint bounds must be set via comparison (>=,==,<=)."))
    CHECK(raises(function() s:addConstr(x) end, "Constraint bounds must be set via comparison (>=,==,<=)."))
    s.fail.addRow = HighsStatus.kError
    CHECK(raises(function() s:addConstr(x:le(1)) end,
        "Error adding constraint to the model. failed with HiGHS status kError"))
    s.fail.addRow = nil
    calls(s)

    s = newStandIn()
    local v = s:addVariables(2)
    calls(s)
    local cs = s:addConstrs({ v[0]:le(1), v[1]:ge(2) }, { name_prefix = "r" })
    CHECK(sameCalls(calls(s), {
        { "addRow", -inf, 1, 1, vec(0), vec(1) },
        { "addRow", 2, inf, 1, vec(1), vec(1) },
        { "passRowName", 0, "r0" }, { "passRowName", 1, "r1" },
    }))
    CHECK(cs.n == 2 and cs[0].index == 0 and cs[1].index == 1)
    -- several expressions as arguments, and names
    local more = s:addConstrs(v[0]:ge(0), v[1]:le(3))
    CHECK(more.n == 2 and more[1].index == 3)
    local named = s:addConstrs(vec(v[0]:le(9)), { name = { "nine" } })
    CHECK(named[0].index == 4)
    CHECK(sameCalls(calls(s), {
        { "addRow", 0, inf, 1, vec(0), vec(1) },
        { "addRow", -inf, 3, 1, vec(1), vec(1) },
        { "addRow", -inf, 9, 1, vec(0), vec(1) },
        { "passRowName", 4, "nine" },
    }))
    -- a mapping of constraints gives a mapping of handles
    local byKey = s:addConstrs({ cap = v[0]:le(4) })
    CHECK(byKey.cap.index == 5)
    calls(s)
    -- an error rolls back the rows added by the call
    CHECK(raises(function() s:addConstrs({ v[0]:le(1), v[1] + 1 }) end,
        "Constraint bounds must be set via comparison (>=,==,<=)."))
    CHECK(sameCalls(calls(s), {
        { "addRow", -inf, 1, 1, vec(0), vec(1) },
        { "deleteRows", 1, vec(6) },
    }))
    CHECK(s:numConstrs() == 6)
end)

TEST_CASE("interface-objective", "[interface]", function()
    requireInterface()
    local s = newStandIn()
    local x, y = s:addVariable(), s:addVariable()
    s:addVariable()
    calls(s)
    s:setObjective(x + 2 * y + x + 5)
    CHECK(sameCalls(calls(s), {
        { "changeColsCost", 3, vec(0, 1, 2), vec(0, 0, 0) },
        { "changeColsCost", 2, vec(0, 1), vec(2, 2) },
        { "changeObjectiveOffset", 5 },
    }))
    local obj, sense = s:getObjective()
    CHECK(same(obj.idxs, vec(0, 1)) and same(obj.vals, vec(2, 2)) and obj.constant == 5 and sense == ObjSense.kMinimize)
    s:setObjective(nil, ObjSense.kMaximize)
    CHECK(sameCalls(calls(s), { { "changeObjectiveSense", ObjSense.kMaximize } }))
    s:setObjective(y)
    CHECK(sameCalls(calls(s), {
        { "changeColsCost", 3, vec(0, 1, 2), vec(0, 0, 0) },
        { "changeColsCost", 1, vec(1), vec(1) },
        { "changeObjectiveOffset", 0 },
    }))
    -- maximize and minimize set the objective and the sense, then run, as highspy's do
    local status = s:maximize(3 * y - x)
    CHECK(status == HighsStatus.kOk)
    CHECK(sameCalls(calls(s), {
        { "changeColsCost", 3, vec(0, 1, 2), vec(0, 0, 0) },
        { "changeColsCost", 2, vec(0, 1), vec(-1, 3) },
        { "changeObjectiveOffset", 0 },
        { "changeObjectiveSense", ObjSense.kMaximize },
        { "run" },
    }))
    s:minimize()
    CHECK(sameCalls(calls(s), { { "changeObjectiveSense", ObjSense.kMinimize }, { "run" } }))
    CHECK(raises(function() s:minimize(x:le(3)) end, "Objective cannot be an inequality"))
    s:setMaximize()
    s:setMinimize()
    CHECK(sameCalls(calls(s), { { "changeObjectiveSense", ObjSense.kMaximize },
        { "changeObjectiveSense", ObjSense.kMinimize } }))
end)

TEST_CASE("interface-values", "[interface]", function()
    requireInterface()
    local s = newStandIn()
    local x, y, z = s:addVariable(), s:addVariable(), s:addVariable()
    local c = s:addConstr((x + y):le(4))
    s.solution.col_value = vec(1.5, 2, 3)
    s.solution.col_dual = vec(0.1, 0.2, 0.3)
    s.solution.row_value = vec(3.5)
    s.solution.row_dual = vec(-1)
    CHECK(s:val(x) == 1.5)
    CHECK(s:val(2 * x + y + 1) == 6)
    CHECK(s:val(x:le(1)) == false)
    CHECK(s:val(0) == 1.5) -- a plain index, as highspy allows
    CHECK(same(s:vals({ a = x, b = y }), { a = 1.5, b = 2 }))
    CHECK(same(s:vals(vec(x, z)), vec(1.5, 3)))
    CHECK(same(s:vals({ x, y }), { 1.5, 2 }))
    CHECK(s:variableValue(z) == 3)
    CHECK(same(s:variableValues({ z, x }), { 3, 1.5 }))
    CHECK(s:variableDual(y) == 0.2)
    CHECK(same(s:variableDuals({ y }), { 0.2 }))
    CHECK(s:constrValue(c) == 3.5)
    CHECK(same(s:constrValues({ c }), { 3.5 }))
    CHECK(s:constrDual(c) == -1)
    CHECK(same(s:constrDuals({ c }), { -1 }))
    CHECK(rawequal(s:allVariableValues(), s.solution.col_value))
    CHECK(rawequal(s:allVariableDuals(), s.solution.col_dual))
    CHECK(rawequal(s:allConstrValues(), s.solution.row_value))
    CHECK(rawequal(s:allConstrDuals(), s.solution.row_dual))
    CHECK(raises(function() s:variableName(x) end, "Variable name not found failed with HiGHS status kError"))
    s:passColName(0, "x")
    s:passColName(1, "y")
    CHECK(s:variableName(x) == "x")
    CHECK(same(s:variableNames({ x, y }), { "x", "y" }))
    CHECK(same(s:variableNames({ first = x }), { first = "x" }))
    CHECK(rawequal(s:allVariableNames(), s.lp.col_names_))
    local all = s:getVariables()
    CHECK(all.n == 3 and all[2].index == 2)
    local rows = s:getConstrs()
    CHECK(rows.n == 1 and rows[0].index == 0)
end)

TEST_CASE("interface-model-edits", "[interface]", function()
    requireInterface()
    local s = newStandIn()
    local v = s:addVariables(2)
    local c = s:addConstr((3 * v[0] - v[1]):ge(2))
    calls(s)
    -- getExpr reads the row as highspy's bindings getRow and getRowEntries do
    local e = s:getExpr(c)
    CHECK(same(e.idxs, vec(0, 1)) and same(e.vals, vec(3, -1)) and same(e.bounds, vec(2, inf)) and e.constant == nil)
    local got = calls(s)
    CHECK(#got == 3 and got[1][1] == "getRows" and got[2][1] == "getRows" and got[3][1] == "getRows")
    local e2 = c:expr()
    CHECK(same(e2.idxs, e.idxs))
    calls(s)
    s:chgCoeff(c, v[1], 4)
    CHECK(sameCalls(calls(s), { { "changeCoeff", 0, 1, 4 } }))
    s.fail.getRows = HighsStatus.kError
    CHECK(raises(function() s:getExpr(c) end, "Error retrieving constraint expression. failed with HiGHS status kError"))
    s.fail.getRows = nil

    -- deleting a variable or a constraint renumbers the handles in the collections given
    s = newStandIn()
    v = s:addVariables(3)
    local cs = s:addConstrs({ v[0]:le(1), v[1]:le(2), v[2]:le(3) })
    calls(s)
    local held = v[2]
    s:deleteVariable(v[1], v)
    s:removeConstr(cs[0], cs)
    CHECK(sameCalls(calls(s), { { "deleteVars", 1, vec(1) }, { "deleteRows", 1, vec(0) } }))
    CHECK(v[0].index == 0 and v[1].index == -1 and v[2].index == 1 and held.index == 1)
    CHECK(cs[0].index == -1 and cs[1].index == 0 and cs[2].index == 1)
    -- a handle beyond the model is not deleted
    s:deleteVariable(5)
    CHECK(sameCalls(calls(s), {}))
    s.fail.deleteRows = HighsStatus.kError
    CHECK(raises(function() s:removeConstr(0) end, "Failed to delete constraint from the model. failed with HiGHS status kError"))
    s.fail.deleteRows = nil
    calls(s)

    s:setInteger(v[0])
    s:setInteger({ v[0], v[2] })
    s:setContinuous(v[2])
    s:setContinuous(vec(v[0]))
    CHECK(sameCalls(calls(s), {
        { "changeColIntegrality", 0, HighsVarType.kInteger },
        { "changeColsIntegrality", 2, vec(0, 1), vec(1, 1) },
        { "changeColIntegrality", 1, HighsVarType.kContinuous },
        { "changeColsIntegrality", 1, vec(0), vec(0) },
    }))
    s:silent()
    CHECK(sameCalls(calls(s), { { "setOptionValue", "output_flag", false } }))
end)

---------------------------------------------------------------------------------------------------
-- 2b. The conveniences against the real Highs class, up to but not including run
---------------------------------------------------------------------------------------------------

-- Runs fn; if it fails because a part of the class is not ported, the case is pending on it.
local function probe(method, fn)
    local ok, e = pcall(fn)
    if not ok and tostring(e):find("not ported", 1, true) then SKIP("pending: Highs::" .. method) end
    return ok, e
end

local function probeClass()
    local h = H.Highs.new()
    h:setOptionValue("output_flag", false)
    probe("addCol", function() h:addCol(0, 0, inf, 0, vec(), vec()) end)
    probe("addCols", function() h:addCols(2, vec(0, 0), vec(0, 0), vec(1, 1), 0, vec(), vec(), vec()) end)
    probe("changeColIntegrality", function() h:changeColIntegrality(0, HighsVarType.kInteger) end)
    probe("changeColsIntegrality", function() h:changeColsIntegrality(1, vec(1), vec(1)) end)
    probe("passColName", function() h:passColName(0, "a") end)
    probe("addRow", function() h:addRow(0, 1, 2, vec(0, 1), vec(1, 1)) end)
    probe("passRowName", function() h:passRowName(0, "r") end)
    probe("changeColsCost", function() h:changeColsCost(1, vec(0), vec(1)) end)
    probe("changeObjectiveOffset", function() h:changeObjectiveOffset(1) end)
    probe("changeObjectiveSense", function() h:changeObjectiveSense(ObjSense.kMaximize) end)
    probe("getRows", function() h:getRows(1, vec(0), vec(0), vec(0), nil, nil, nil) end)
    probe("changeCoeff", function() h:changeCoeff(0, 1, 2) end)
    probe("deleteVars", function() h:deleteVars(1, vec(2)) end)
    probe("deleteRows", function() h:deleteRows(1, vec(0)) end)
end

TEST_CASE("interface-real-model", "[interface]", function()
    requireInterface()
    probeClass()
    local h = LibILP.Highs.new()
    h:silent()
    local x = h:addVariable(0, 4, 1, nil, "x")
    local y = h:addIntegral(-1, 9, 0, "y")
    local z = h:addBinary(2)
    local w = h:addVariables(2, { ub = 7, name_prefix = "w" })
    local c1 = h:addConstr((x + 2 * y - x + 3 * z + 4):le(10), "c1")
    local c2 = h:addConstr((x + y):range(1, 6))
    h:setObjective(x + 2 * y + x + 5, ObjSense.kMaximize)
    local lp = h:getLp()
    CHECK(lp.num_col_ == 5 and lp.num_row_ == 2)
    CHECK(same(lp.col_cost_, vec(2, 2, 0, 0, 0)))
    CHECK(same(lp.col_lower_, vec(0, -1, 0, 0, 0)))
    CHECK(same(lp.col_upper_, vec(4, 9, 1, 7, 7)))
    CHECK(same(lp.integrality_, vec(0, 1, 1, 0, 0)))
    CHECK(lp.offset_ == 5 and lp.sense_ == ObjSense.kMaximize)
    CHECK(h:variableName(x) == "x" and h:variableName(w[1]) == "w1" and c1:name() == "c1")
    CHECK(same(lp.row_lower_, vec(-inf, 1)) and same(lp.row_upper_, vec(6, 6)))
    -- (HiGHS drops the zero coefficient of x from the row, as it does for highspy)
    local e = h:getExpr(c1)
    CHECK(same(e.idxs, vec(1, 2)) and same(e.vals, vec(2, 3)) and same(e.bounds, vec(-inf, 6)), show(e))
    h:chgCoeff(c2, y, 5)
    e = h:getExpr(c2)
    CHECK(same(e.idxs, vec(0, 1)) and same(e.vals, vec(1, 5)), show(e))
    local obj, sense = h:getObjective()
    CHECK(same(obj.idxs, vec(0, 1)) and same(obj.vals, vec(2, 2)) and obj.constant == 5 and sense == ObjSense.kMaximize)
    local all = { x, y, z, w[0], w[1] }
    h:deleteVariable(z, all)
    CHECK(h:numVariables() == 4 and w[0].index == 2 and all[3].index == -1)
    h:removeConstr(c1, { c1, c2 })
    CHECK(h:numConstrs() == 1 and c2.index == 0 and c1.index == -1)
    e = h:getExpr(c2)
    CHECK(same(e.idxs, vec(0, 1)) and same(e.vals, vec(1, 5)) and same(e.bounds, vec(1, 6)), show(e))
end)

---------------------------------------------------------------------------------------------------
-- 3. The run spread over frames
---------------------------------------------------------------------------------------------------

-- The fake clock: time moves only when the fake computation does a unit of work.
local unit = 1 / 1024 -- a power of two, so that sums of units are exact
local now, clockReads = 0, 0
local function useFakeClock()
    now, clockReads = 0, 0
    H.Interface.setClock(function()
        clockReads = clockReads + 1
        return now
    end)
end

-- A long computation in place of the solver: `units` units of work, H.tick() after each.
local function work(units, progress)
    return function()
        for i = 1, units do
            now = now + unit
            if progress then progress.done = i end
            if H.tick() then return "cancelled", i end
        end
        return "finished", units
    end
end

local function cleanUp()
    -- nothing may be left running for the next case
    for _ = 1, 100 do
        if LibILP.pump(1) == 0 then break end
    end
    H.Interface.setClock(nil)
end

TEST_CASE("jobs-spread-over-steps", "[interface]", function()
    requireInterface()
    useFakeClock()
    local progress = { done = 0 }
    local doneWith, progressCalls, elapsed = nil, 0, {}
    local job = LibILP.spawn(work(100, progress), {
        frameBudget = 8 * unit, checkInterval = 4,
        onDone = function(...) doneWith = { ... } end,
        onProgress = function(info)
            progressCalls = progressCalls + 1
            elapsed[progressCalls] = info.elapsed
        end,
    })
    CHECK(job:status() == "running")
    CHECK(progress.done == 0) -- spawn returns at once, before any work
    CHECK(H.tick == defaultTick)
    local steps, worst = 0, 0
    repeat
        local before, t0 = progress.done, now
        local finished = job:step()
        steps = steps + 1
        worst = math.max(worst, now - t0)
        CHECK(progress.done > before)
        CHECK(H.tick == defaultTick) -- restored after every step
    until finished or steps > 50
    -- 8 units per step (the budget, checked every 4 calls), the last step the remaining 4
    CHECK(steps == 13)
    CHECK(worst <= 8 * unit + 4 * unit)
    CHECK(job:status() == "done")
    CHECK(same(doneWith, { "finished", 100 }))
    CHECK(same({ job:result() }, { "finished", 100 }))
    -- onProgress at most once per step, and not for the step that finished
    CHECK(progressCalls == 12)
    for k = 1, progressCalls do CHECK(elapsed[k] == 8 * k * unit) end
    cleanUp()
end)

TEST_CASE("jobs-check-interval", "[interface]", function()
    requireInterface()
    useFakeClock()
    -- the clock is read every checkInterval calls of H.tick, not at every call
    local job = LibILP.spawn(work(64), { frameBudget = 1, checkInterval = 16 })
    local reads = clockReads
    CHECK(job:step())
    CHECK(clockReads - reads <= 64 / 16 + 2)
    cleanUp()
end)

TEST_CASE("jobs-cancel", "[interface]", function()
    requireInterface()
    useFakeClock()
    local doneWith
    local job = LibILP.spawn(work(100), { frameBudget = 8 * unit, checkInterval = 4,
        onDone = function(...) doneWith = { ... } end })
    for _ = 1, 3 do CHECK_FALSE(job:step()) end
    job:cancel()
    CHECK(job:status() == "running") -- it stops at the solver's next check
    CHECK(job:step())
    CHECK(job:status() == "cancelled")
    CHECK(same(doneWith, { "cancelled", 24 }))
    -- cancelling before the first step: the first check returns true
    local job2 = LibILP.spawn(work(100), { frameBudget = 8 * unit })
    job2:cancel()
    CHECK(job2:step())
    CHECK(job2:status() == "cancelled" and select(2, job2:result()) == 1)
    CHECK(LibILP.pump(1) == 0)
    cleanUp()
end)

TEST_CASE("jobs-error", "[interface]", function()
    requireInterface()
    useFakeClock()
    local message
    local job = LibILP.spawn(function()
        for _ = 1, 20 do
            now = now + unit
            H.tick()
        end
        error("boom in the solver")
    end, { frameBudget = 8 * unit, checkInterval = 4, onError = function(m) message = m end,
        onDone = function() message = "onDone must not be called" end })
    local steps = 0
    repeat steps = steps + 1 until job:step() or steps > 10
    CHECK(job:status() == "failed")
    REQUIRE(message ~= nil)
    CHECK(message:find("boom in the solver", 1, true) ~= nil, message)
    CHECK(message:find("traceback", 1, true) ~= nil, message)
    CHECK(H.tick == defaultTick)
    CHECK(LibILP.pump(1) == 0)
    -- without onError, the error is raised where the job is advanced (outside the game)
    local job2 = LibILP.spawn(function() error("second boom") end)
    local e = errorOf(job2.step, job2)
    CHECK(e ~= nil and e:find("second boom", 1, true) ~= nil, e)
    CHECK(job2:status() == "failed")
    CHECK(H.tick == defaultTick)
    -- the library is still usable
    local job3 = LibILP.spawn(work(10), { frameBudget = 1 })
    CHECK(job3:step() and job3:status() == "done")
    cleanUp()
end)

TEST_CASE("jobs-share-budget", "[interface]", function()
    requireInterface()
    useFakeClock()
    local pa, pb = { done = 0 }, { done = 0 }
    LibILP.spawn(work(100, pa), { frameBudget = 8 * unit, checkInterval = 2 })
    LibILP.spawn(work(100, pb), { frameBudget = 8 * unit, checkInterval = 2 })
    for frame = 1, 5 do
        local t0, a0, b0 = now, pa.done, pb.done
        CHECK(LibILP.pump(8 * unit) == 2)
        -- the two jobs share the frame's budget (plus at most one check interval)
        CHECK(now - t0 <= 8 * unit + 2 * unit, frame)
        CHECK(pa.done > a0 or pb.done > b0)
    end
    CHECK(pa.done >= 16 and pb.done >= 16)
    cleanUp()
end)

TEST_CASE("jobs-idle", "[interface]", function()
    requireInterface()
    useFakeClock()
    -- nothing runs when there are no jobs
    CHECK(LibILP.pump() == 0)
    CHECK(LibILP.pump(1) == 0)
    CHECK(clockReads == 0)
    CHECK(H.tick == defaultTick)
    CHECK(H.tick() == false)
    -- step after the end is harmless
    local dones = 0
    local job = LibILP.spawn(work(3), { onDone = function() dones = dones + 1 end })
    CHECK(job:step())
    CHECK(job:step())
    CHECK(job:step(1))
    CHECK(dones == 1 and job:status() == "done")
    job:cancel()
    CHECK(job:status() == "done")
    CHECK(LibILP.pump() == 0)
    cleanUp()
end)

TEST_CASE("jobs-runAsync", "[interface]", function()
    requireInterface()
    useFakeClock()
    local h = LibILP.Highs.new()
    -- a fake run in place of the solver, on this object only
    h.run = function(self)
        self.info_.simplex_iteration_count = 5
        for _ = 1, 40 do
            now = now + unit
            if H.tick() then
                self.model_status_ = H.HighsModelStatus.kInterrupt
                return HighsStatus.kWarning
            end
        end
        return HighsStatus.kOk
    end
    local doneWith, info
    local job = h:runAsync({ frameBudget = 8 * unit, checkInterval = 4,
        onDone = function(...) doneWith = { ... } end, onProgress = function(i) info = i end })
    CHECK(job:status() == "running")
    CHECK(raises(function() h:runAsync() end, "Solver is already running."))
    CHECK_FALSE(job:step())
    REQUIRE(info ~= nil)
    CHECK(info.elapsed == 8 * unit and info.simplex_iteration_count == 5)
    local pumps = 0
    while LibILP.pump() > 0 and pumps < 20 do pumps = pumps + 1 end
    CHECK(job:status() == "done")
    REQUIRE(doneWith ~= nil)
    CHECK(doneWith[1] == HighsStatus.kOk and rawequal(doneWith[2], h))
    -- once done, a new run may start; cancelSolve cancels it, as highspy's does
    local job2 = h:runAsync({ frameBudget = 8 * unit, onDone = function(...) doneWith = { ... } end })
    h:cancelSolve()
    CHECK(job2:step())
    CHECK(job2:status() == "cancelled")
    CHECK(doneWith[1] == HighsStatus.kWarning and h.model_status_ == H.HighsModelStatus.kInterrupt)
    cleanUp()
end)

TEST_CASE("jobs-frame", "[interface]", function()
    requireInterface()
    useFakeClock()
    -- in the game, a frame created with CreateFrame advances the jobs from its OnUpdate script,
    -- shown only while there are jobs
    local made = {}
    rawset(_G, "CreateFrame", function(kind)
        local f = { kind = kind, shown = true, scripts = {} }
        function f:Show() self.shown = true end
        function f:Hide() self.shown = false end
        function f:IsShown() return self.shown end
        function f:SetScript(name, fn) self.scripts[name] = fn end
        made[#made + 1] = f
        return f
    end)
    local ok, problem = pcall(function()
        local job = LibILP.spawn(work(30), { frameBudget = 8 * unit, checkInterval = 4 })
        local f = H.Interface.frame
        REQUIRE(f ~= nil and made[1] == f)
        CHECK(f:IsShown())
        local frames = 0
        while f:IsShown() and frames < 20 do
            f.scripts.OnUpdate(f, 0.016)
            frames = frames + 1
        end
        CHECK(job:status() == "done")
        CHECK(frames == 4)
        CHECK_FALSE(f:IsShown())
        -- a second job shows the same frame again
        local job2 = LibILP.spawn(work(3))
        CHECK(#made == 1 and f:IsShown())
        f.scripts.OnUpdate(f, 0.016)
        CHECK(job2:status() == "done" and not f:IsShown())
    end)
    rawset(_G, "CreateFrame", nil)
    cleanUp()
    if not ok then error(problem, 0) end
end)

---------------------------------------------------------------------------------------------------
-- 3b. End to end: an LP built with the conveniences, solved with runAsync through LibILP.pump
---------------------------------------------------------------------------------------------------

local function solveLpAsync(presolve)
    requireInterface()
    probeClass()
    H.Interface.setClock(nil)
    local h = LibILP.Highs.new()
    h:silent()
    if presolve then h:setOptionValue("presolve", presolve) end
    -- maximise 2x + 3y + z  subject to  x + y + z <= 10,  y - x <= 2,  z <= 3,  x, y, z >= 0
    local x, y = h:addVariable(), h:addVariable()
    local z = h:addVariable(0, 3)
    local cap = h:addConstr((x + y + z):le(10))
    h:addConstr((y - x):le(2))
    h:setObjective(2 * x + 3 * y + z, ObjSense.kMaximize)
    local status, failure
    local job = h:runAsync({ onDone = function(s) status = s end, onError = function(m) failure = m end })
    local pumps = 0
    while LibILP.pump(0.05) > 0 and pumps < 100000 do pumps = pumps + 1 end
    if failure then
        local missing = failure:match("not ported: ([^\n]+)")
        if missing then SKIP("pending: " .. missing) end
    end
    REQUIRE(failure == nil, failure)
    CHECK(job:status() == "done")
    CHECK(status == HighsStatus.kOk)
    CHECK(h:getModelStatus() == H.HighsModelStatus.kOptimal)
    CHECK(Approx(h:getInfo().objective_function_value, 26))
    CHECK(Approx(h:val(x), 4) and Approx(h:val(y), 6) and Approx(h:val(z), 0, nil, 1e-9))
    CHECK(Approx(h:constrValue(cap), 10))
    CHECK(Approx(h:val(2 * x + 3 * y + z), 26))
    CHECK(pumps > 0 or job:status() == "done")
end

-- with HiGHS's default options (presolve on)
TEST_CASE("interface-runAsync-lp", "[interface]", function() solveLpAsync(nil) end)

-- without presolve: the simplex alone
TEST_CASE("interface-runAsync-lp-no-presolve", "[interface]", function() solveLpAsync("off") end)

-- A MIP solved with runAsync: onProgress carries the live node count, bounds, gap and share
-- explored, which the info record has only at the end; a callback the user set gets exactly
-- the calls it asked for, and is as it was after the run.
local function solveMipAsync(userCallback)
    requireInterface()
    H.Interface.setClock(nil)
    local h = LibILP.Highs.new()
    h:setOptionValue("output_flag", false)
    REQUIRE(h:readModel("tests/instances/flugpl.mps") == HighsStatus.kOk)
    local interrupts, logs = 0, 0
    local function callback(callback_type, message, data_out, data_in, user_data)
        CHECK(user_data == "mine")
        if callback_type == LibILP.kCallbackMipInterrupt then
            interrupts = interrupts + 1
            CHECK(data_out.mip_node_count >= 0)
        elseif callback_type == LibILP.kCallbackLogging then
            logs = logs + 1
        end
    end
    if userCallback then
        h:setCallback(callback, "mine")
        if userCallback == "interrupt" then h:startCallback(LibILP.kCallbackMipInterrupt) end
    end
    local seen, last = 0, nil
    local status, failure
    local job = h:runAsync({ frameBudget = 0.002, onDone = function(s) status = s end,
        onError = function(m) failure = m end,
        onProgress = function(info)
            if info.mip_node_count ~= nil and info.mip_node_count >= 0 then
                seen = seen + 1
                last = info
            end
        end })
    local pumps = 0
    while LibILP.pump(0.002) > 0 and pumps < 1000000 do pumps = pumps + 1 end
    REQUIRE(failure == nil, failure)
    CHECK(status == HighsStatus.kOk)
    CHECK(h:getModelStatus() == H.HighsModelStatus.kOptimal)
    CHECK(Approx(h:getInfo().objective_function_value, 1201500))
    -- during the solve (the info record says -1 nodes until the end)
    CHECK(seen > 0)
    REQUIRE(last ~= nil)
    CHECK(type(last.mip_dual_bound) == "number" and last.mip_dual_bound > -inf)
    CHECK(type(last.mip_primal_bound) == "number" and type(last.mip_gap) == "number")
    CHECK(type(last.explored) == "number" and last.explored >= 0 and last.explored <= 100)
    CHECK(last.mip_dual_bound <= 1201500 + 1e-6)
    -- the user's callback: called for what was started, not for what was not
    if userCallback == "interrupt" then CHECK(interrupts > 0) else CHECK(interrupts == 0) end
    CHECK(logs == 0)
    -- the callback is as before the run
    CHECK(rawget(h.callback_, "callbackActive") == nil and rawget(h.callback_, "callbackAction") == nil)
    if userCallback then CHECK(h.callback_.user_callback == callback) else CHECK(h.callback_.user_callback == nil) end
end

TEST_CASE("interface-runAsync-mip-progress", "[interface]", function() solveMipAsync(nil) end)

TEST_CASE("interface-runAsync-mip-progress-user-callback", "[interface]", function()
    solveMipAsync("interrupt")
end)

TEST_CASE("interface-runAsync-mip-progress-callback-not-started", "[interface]", function()
    solveMipAsync("set")
end)
