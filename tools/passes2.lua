-- Second set of build transformations for tools/build.lua (option
-- --passes2[=LIST]). They run last, on the text the other transformations
-- produce: the text is parsed again with build.lua's own parser (so that
-- the code the earlier passes wrote as raw text is ordinary AST again), the
-- passes below rewrite that AST, and it is printed back with every token on
-- its line. A file whose result does not compile, or would pass the Lua 5.1
-- limits, keeps its input text.
--
-- Passes (names for --passes2=LIST; default all):
--
--   cse   common-subexpression elimination of table reads. A read `a.k`,
--         `a[k]` with `a` a local (or upvalue) name and `k` a literal or a
--         local name, made again while the first read's value is still
--         known to be the same, reads a local that holds the first value:
--         either the local the first read was stored in (`local x = a[k]`,
--         `x = a[k]`), or a new local `_sN` declared just before the
--         statement whose first effect is the first read.
--   fwd   store-to-load forwarding: after `a.k = e` (one target, one value),
--         a read of `a.k` while it is still known to hold e reads a local
--         holding e (`local _sN = e; a.k = _sN`), for e that cannot be nil
--         (a number or string literal, true, false, an arithmetic or
--         concatenation result, a table constructor, a function).
--
-- When a value is "still known to be the same" (both passes):
--   * Between the two reads nothing runs that can change a[k]: no call
--     (other than of the C functions math.*, type, select, rawget, bit.*,
--     through a file-level local never assigned, or as math.f directly),
--     no method call, no assignment to a or k, no assignment `b[j] = ...`
--     whose key may equal k (two different literal keys never alias; a
--     string literal never equals a numeric for-loop variable; any other
--     pair is taken to alias, whatever b is), no global assignment.
--   * The second read is on every path from the first: the first read is
--     before it in the same block or an enclosing one, or in the first
--     condition of an `if` whose branch holds the second; a value read in
--     a branch, a loop body, the right operand of `and`/`or`, or a later
--     condition of an `if` is not known after it. A loop with any such
--     effect in its body (or condition) forgets what was known before it.
--   * No table has __newindex: there is none in src/ (and the tests set
--     one only on the global table, which these passes never read through).
--     Operators may run the metamethods of src/ (__add, __sub, __mul,
--     __div, __unm, __eq, __lt, __le of HighsCDouble, the Interface.lua
--     expressions, QpVector, the structs' __eq, __call of the orbitope,
--     the __index functions of HighsIO, HighsOptions, Highs, HPresolve):
--     they read their operands and write only tables they create. The
--     build checks that the set of metamethod definitions in src/, tests/
--     and LibILP.lua is the audited one (METAMETHODS below); a new or
--     changed definition switches both passes off until it is audited.
--   * A new local `_sN = e` is placed before its statement only where e is
--     the first thing the statement evaluates that can fail or have an
--     effect (everything before it is a local, a literal or a function
--     literal), so e runs at the same moment as before, and only where e
--     sits on the statement's first line (line numbers stay).
--   * Error messages: a read that fails after the first one cannot be
--     reached (the first would have failed); an operation on the value may
--     name the local `_sN` instead of the field in its message.
--   * Coroutines yield only inside calls (H.tick), which forget everything.

local P2 = {}
P2.ALL = { "ginline", "cse", "fwd" } -- (xinline, below, only when named: --passes2=xinline,cse,fwd)

local format = string.format

---------------------------------------------------------------------------
-- The audited metamethod definitions: every line of src/, LibILP.lua and
-- the test files that defines one (whitespace and comments dropped), and
-- the files they are in. Printed by `lua-5.1 tools/build.lua --passes2-audit`.
---------------------------------------------------------------------------
P2.METAMETHOD_PATTERN = { "__add", "__sub", "__mul", "__div", "__mod", "__pow", "__unm", "__concat", "__len",
    "__eq", "__lt", "__le", "__call", "__newindex", "__gc" }

local function metamethodLines(paths, readFile)
    local found = {}
    for _, path in ipairs(paths) do
        local text = readFile(path)
        if text then
            for line in (text .. "\n"):gmatch("([^\n]*)\n") do
                local code = line:gsub("%-%-.*$", ""):gsub("%s+", " "):gsub("^ ", ""):gsub(" $", "")
                local hit = false
                for _, mm in ipairs(P2.METAMETHOD_PATTERN) do
                    if code:find(mm, 1, true) then hit = true; break end
                end
                if not hit and code:find("__index%s*=%s*function") then hit = true end
                if hit then found[#found + 1] = path .. ": " .. code end
            end
        end
    end
    table.sort(found)
    return found
end

-- the audited list (see the header); tests/conform.lua's __newindex is on
-- the global table of the environments it makes
P2.METAMETHODS = {
    "src/Interface.lua: class.__add, class.__sub, class.__mul, class.__div, class.__unm = add, sub, mul, div, unm",
    "src/Interface.lua: local jobOf = setmetatable({}, { __mode = \"k\" })",
    "src/io/HighsIO.lua: HighsLogOptions.__index = function(self, key)",
    "src/lp_data/Highs.lua: __index = function(_, name)",
    "src/lp_data/HighsLp.lua: HighsLp.__eq = HighsLp.equal",
    "src/lp_data/HighsOptions.lua: __index = function(_, name)",
    "src/mip/HighsCliqueTable.lua: CliqueVar.__eq = function(a, b) return a.col == b.col and a.val == b.val end",
    "src/mip/HighsDomainChange.lua: HighsDomainChange.__eq = HighsDomainChange.equal",
    "src/mip/HighsDomainChange.lua: HighsDomainChange.__lt = HighsDomainChange.lt",
    "src/model/HighsHessian.lua: HighsHessian.__eq = HighsHessian.equal",
    "src/model/HighsModel.lua: HighsModel.__eq = HighsModel.equal",
    "src/presolve/HPresolve.lua: __index = function(_, key)",
    "src/presolve/HPresolve.lua: return setmetatable({}, { __index = function() H.notPorted(name) end })",
    "src/presolve/HighsSymmetry.lua: __call = function(self, i, j) return self.matrix[i + j * self.numRows] end,",
    "src/qpsolver/qpvector.lua: function QpVector.__add(self, other)",
    "src/simplex/HEkk.lua: local scratchByEkk = setmetatable({}, { __mode = \"k\" })",
    "src/qpsolver/qpvector.lua: function QpVector.__mul(self, other)",
    "src/qpsolver/qpvector.lua: function QpVector.__sub(self, other)",
    "src/qpsolver/qpvector.lua: function QpVector.__unm(self)",
    "src/util/HighsCDouble.lua: HighsCDouble.__add = function(a, b)",
    "src/util/HighsCDouble.lua: HighsCDouble.__div = function(a, b)",
    "src/util/HighsCDouble.lua: HighsCDouble.__eq = HighsCDouble.eq",
    "src/util/HighsCDouble.lua: HighsCDouble.__le = HighsCDouble.le",
    "src/util/HighsCDouble.lua: HighsCDouble.__lt = HighsCDouble.lt",
    "src/util/HighsCDouble.lua: HighsCDouble.__mul = function(a, b)",
    "src/util/HighsCDouble.lua: HighsCDouble.__sub = function(a, b)",
    "src/util/HighsCDouble.lua: HighsCDouble.__unm = function(a) return setmetatable({ hi = -a.hi, lo = -a.lo }, HighsCDouble) end",
    "src/util/HVector.lua: local poolByOwner = setmetatable({}, { __mode = \"k\" })",
    "src/util/HVector.lua: local renewLength = setmetatable({}, { __mode = \"k\" })",
    "src/util/HighsSparseMatrix.lua: HighsSparseMatrix.__eq = HighsSparseMatrix.equal",
    "tests/conform.lua: __index = function(_, key)",
    "tests/conform.lua: __index = function(_, key) onRead(key) return nil end,",
    "tests/conform.lua: __newindex = function(t, key, value)",
    "tests/conform.lua: __newindex = function(t, key, value) onWrite(key) rawset(t, key, value) end,",
    "tests/conform.lua: local METAMETHODS_51_IGNORES = set(\"__len __pairs __ipairs __gc __close __idiv __band __bor __bxor __shl __shr __bnot __name\")",
    "tests/ported/TestDomainOracle.lua: local nothing = setmetatable({}, { __index = function() return function() end end })",
    "tests/ported/TestInterface.lua: return setmetatable(s, { __index = function(_, k) return StandIn[k] or (H.Interface and H.Interface.methods[k]) end })",
}

-- checks the definitions against the audited list: true, or false and the
-- lines that differ
function P2.auditOk(paths, readFile)
    local now = metamethodLines(paths, readFile)
    local want = {}
    for _, l in ipairs(P2.METAMETHODS) do want[l] = (want[l] or 0) + 1 end
    local have = {}
    for _, l in ipairs(now) do have[l] = (have[l] or 0) + 1 end
    local diff = {}
    for l, c in pairs(have) do if want[l] ~= c then diff[#diff + 1] = "new: " .. l end end
    for l, c in pairs(want) do if have[l] ~= c then diff[#diff + 1] = "gone: " .. l end end
    table.sort(diff)
    return #diff == 0, diff, now
end

---------------------------------------------------------------------------
-- Helpers on the AST of tools/build.lua
---------------------------------------------------------------------------

-- opairs(t): pairs in a fixed order. The order of pairs differs from run to
-- run (tables used as keys hash by their address) and between LuaJIT and Lua
-- 5.1 (strings hash differently), and every walk below that hands out names
-- or makes decisions in the order it meets things must not depend on it, or
-- the output would differ between builds of the same source. The keys come
-- sorted: numbers (ascending), then strings, then booleans (false first),
-- then tables by their `id` (declarations; another table key, or two
-- declarations with one id, is an error). The keys are taken before the
-- first step, so the loop may change t's values. Loops whose result cannot
-- depend on the order (copies, counts, removals, unions of sets) keep pairs.
local KEY_RANK = { number = 1, string = 2, boolean = 3, table = 4 }
local function keyLess(a, b)
    local ta, tb = type(a), type(b)
    if ta ~= tb then
        local ra, rb = KEY_RANK[ta], KEY_RANK[tb]
        if not ra or not rb then error("opairs: a key of type " .. (ra and tb or ta)) end
        return ra < rb
    end
    if ta == "number" or ta == "string" then return a < b end
    if ta == "boolean" then return (not a) and b end
    if ta == "table" then
        local ia, ib = a.id, b.id
        if type(ia) ~= "number" or type(ib) ~= "number" then error("opairs: a table key without an id") end
        if ia == ib and a ~= b then error("opairs: two table keys with the id " .. ia) end
        return ia < ib
    end
    error("opairs: a key of type " .. ta)
end
local function opairs(t)
    local keys = {}
    for k in pairs(t) do keys[#keys + 1] = k end
    table.sort(keys, keyLess)
    local i = 0
    return function()
        i = i + 1
        local k = keys[i]
        if k == nil then return nil end
        return k, t[k]
    end
end
P2.opairs = opairs

local PURE_MATH = {}
for w in ("abs ceil floor sqrt max min exp log log10 fmod pow sin cos tan atan atan2 frexp ldexp modf"):gmatch("%a+") do PURE_MATH[w] = true end
local PURE_BIT = {}
for w in ("band bor bxor bnot lshift rshift arshift"):gmatch("%a+") do PURE_BIT[w] = true end
local PURE_GLOBAL = { type = true, select = true, rawget = true, rawequal = true }

-- e is `math.f` (f pure) or `bit.f` with global math/bit
local function pureLibIndex(e)
    if e.k ~= "Index" or not e.dot or e.obj.k ~= "Name" or e.obj.decl then return false end
    local lib, f = e.obj.name, e.key.name
    return (lib == "math" and PURE_MATH[f]) or (lib == "bit" and PURE_BIT[f]) or false
end

local function numberKey(raw)
    local v = tonumber(raw)
    if not v then return nil end
    return format("%.17g", v)
end

local function lineSpan(e, lo, hi)
    -- smallest and largest line of the tokens of expression e
    lo, hi = lo or e.l, hi or e.l
    local function see(l) if l then if l < lo then lo = l end; if l > hi then hi = l end end end
    local function w(n)
        if type(n) ~= "table" then return end
        see(n.l); see(n.endLine); see(n.keyLine); see(n.opLine); see(n.argLine); see(n.nameLine)
        if n.k == "Index" then w(n.obj); w(n.key)
        elseif n.k == "Binop" then w(n.a); w(n.b)
        elseif n.k == "Unop" or n.k == "Paren" then w(n.a)
        elseif n.k == "Call" then w(n.f); for _, a in ipairs(n.args) do w(a) end
        elseif n.k == "Method" then w(n.obj); for _, a in ipairs(n.args) do w(a) end
        elseif n.k == "Table" or n.k == "Function" then see(n.endLine); lo = -math.huge end
    end
    w(e)
    return lo, hi
end

---------------------------------------------------------------------------
-- cse and fwd
---------------------------------------------------------------------------
local function cseFile(ast, ctx, on, report)
    local taken = ctx.taken
    local tmpCount = 0
    local function tmpName()
        repeat tmpCount = tmpCount + 1 until not taken["_s" .. tmpCount]
        local n = "_s" .. tmpCount
        taken[n] = true
        return n
    end

    -- numeric for variables (numbers whatever happens)
    ctx.walk(ast, function(node)
        if node.k == "NumFor" then node.var.numFor = true end
    end)

    -- the file-level locals that are pure C functions: local f = math.f,
    -- local type = type, never assigned
    local pureDecl = {}
    for _, s in ipairs(ast.body) do
        if s.k == "Local" then
            for i, d in ipairs(s.names) do
                local e = s.exprs[i]
                if e and d.writes == 0 and (i < #s.exprs or #s.names == #s.exprs) then
                    if pureLibIndex(e) then pureDecl[d] = true
                    elseif e.k == "Name" and not e.decl and PURE_GLOBAL[e.name] and e.name == d.name then pureDecl[d] = true
                    elseif e.k == "Name" and e.decl and pureDecl[e.decl] then pureDecl[d] = true end
                end
            end
        end
    end
    local function pureCallee(f)
        if f.k == "Name" and f.decl then return pureDecl[f.decl] == true end
        if f.k == "Name" and not f.decl then return false end -- a global may be anything
        return pureLibIndex(f)
    end

    -- key description of an Index node, or nil if it is not a candidate
    -- kinds: "s" string literal, "n" number literal, "d" local name
    local function keyOf(e)
        if e.k ~= "Index" then return nil end
        local o = e.obj
        if o.k ~= "Name" or not o.decl then return nil end
        local key = e.key
        if e.dot then return { base = o.decl, kind = "s", v = key.name } end
        if key.k == "String" then
            local ok, s = pcall(loadstring("return " .. key.raw))
            if ok and type(s) == "string" then return { base = o.decl, kind = "s", v = s } end
            return nil
        elseif key.k == "Number" then
            local nk = numberKey(key.raw)
            if nk then return { base = o.decl, kind = "n", v = nk } end
        elseif key.k == "Name" and key.decl then
            return { base = o.decl, kind = "d", v = key.decl }
        end
        return nil
    end
    local function canon(ki)
        local kv = ki.kind == "d" and ("d" .. ki.v.id) or (ki.kind .. ":" .. ki.v)
        return ki.base.id .. "|" .. kv
    end
    -- the key of a store target X[K] (any X): for alias tests
    local function storeKey(t)
        if t.dot then return { kind = "s", v = t.key.name } end
        local key = t.key
        if key.k == "String" then
            local ok, s = pcall(loadstring("return " .. key.raw))
            if ok and type(s) == "string" then return { kind = "s", v = s } end
        elseif key.k == "Number" then
            local nk = numberKey(key.raw)
            if nk then return { kind = "n", v = nk } end
        elseif key.k == "Name" and key.decl then
            return { kind = "d", v = key.decl }
        end
        return { kind = "?" }
    end
    -- a local that is certainly a number: a numeric for variable never assigned
    local function numberDecl(d) return d.isLoopVar and d.numFor and d.writes == 0 end
    local function mayAlias(a, b)
        if a.kind == "?" or b.kind == "?" then return true end
        if (a.kind == "s" or a.kind == "n") and (b.kind == "s" or b.kind == "n") then
            return a.kind == b.kind and a.v == b.v
        end
        if a.kind == "d" and b.kind == "d" then return true end
        -- a literal against a local
        local lit, d = a, b
        if a.kind == "d" then lit, d = b, a end
        if lit.kind == "s" and numberDecl(d.v) then return false end
        return true
    end

    -- avail: canon -> entry; entry = { ki, temp = decl | nil, bind = {...} | nil, uses = {} }
    local function copy(av) local c = {}; for k, v in pairs(av) do c[k] = v end; return c end
    local function killAll(av) for k in pairs(av) do av[k] = nil end end
    local function killLocal(av, d)
        for k, e in pairs(av) do
            if e.ki.base == d or (e.ki.kind == "d" and e.ki.v == d) or e.temp == d then av[k] = nil end
        end
    end
    -- an entry held in an existing local is printed by that local's name:
    -- a new local of the same name hides it from there on
    local function killName(av, name)
        for k, e in pairs(av) do
            if e.temp and e.temp.name == name then av[k] = nil end
        end
    end
    local function killStore(av, sk)
        for k, e in pairs(av) do
            if mayAlias(e.ki, sk) then av[k] = nil end
        end
    end

    local entries = {} -- every entry made (for phase 2)

    -- a pre-scan: the effects anywhere in a subtree, as a function that
    -- applies them to an avail set (for loops)
    local function effectsOf(nodes)
        local all = false
        local locals, stores = {}, {}
        local function w(n)
            if all or type(n) ~= "table" then return end
            local k = n.k
            if k == "Function" then return end -- not run here
            if k == "Call" then
                if not pureCallee(n.f) then all = true; return end
                w(n.f); for _, a in ipairs(n.args) do w(a) end
            elseif k == "Method" then all = true
            elseif k == "Assign" then
                for _, t in ipairs(n.targets) do
                    if t.k == "Name" then
                        if t.decl then locals[#locals + 1] = t.decl else all = true end
                    else stores[#stores + 1] = storeKey(t); w(t.obj); if not t.dot then w(t.key) end end
                end
                for _, e in ipairs(n.exprs) do w(e) end
            elseif k == "FunctionStat" then
                local t = n.target
                if t.k == "Name" then if t.decl then locals[#locals + 1] = t.decl else all = true end
                else stores[#stores + 1] = storeKey(t) end
            elseif k == "LocalFunction" then -- a new local
            elseif k == "GenFor" then
                all = true -- the iterator is called
            elseif k == "Local" then for _, e in ipairs(n.exprs) do w(e) end
            elseif k == "CallStat" then w(n.call)
            elseif k == "Do" then for _, s in ipairs(n.body) do w(s) end
            elseif k == "While" then w(n.cond); for _, s in ipairs(n.body) do w(s) end
            elseif k == "Repeat" then for _, s in ipairs(n.body) do w(s) end; w(n.cond)
            elseif k == "If" then
                for i = 1, #n.conds do w(n.conds[i]); for _, s in ipairs(n.blocks[i]) do w(s) end end
                if n.elseBlock then for _, s in ipairs(n.elseBlock) do w(s) end end
            elseif k == "NumFor" then w(n.start); w(n.limit); if n.step then w(n.step) end; for _, s in ipairs(n.body) do w(s) end
            elseif k == "Return" then for _, e in ipairs(n.exprs) do w(e) end
            elseif k == "Paren" or k == "Unop" then w(n.a)
            elseif k == "Binop" then w(n.a); w(n.b)
            elseif k == "Index" then w(n.obj); if not n.dot then w(n.key) end
            elseif k == "Table" then
                for _, it in ipairs(n.items) do if it.kind == "keyed" then w(it.key) end; w(it.value) end
            elseif k == "Raw" or k == "RawStat" then all = true
            end
        end
        for _, n in ipairs(nodes) do w(n) end
        return function(av)
            if all then killAll(av); return end
            for _, d in ipairs(locals) do killLocal(av, d) end
            for _, sk in ipairs(stores) do killStore(av, sk) end
        end
    end

    local block -- forward

    -- the walk of one function body; the binding state of the statement
    -- being walked: st = { clean = bool, list, index, line }
    local function funcBody(fn)
        block(fn.body, {})
    end

    local nestedFns = {}

    -- expression in evaluation order; cond = true inside a part that may
    -- not run (no new binding there)
    local function expr(e, av, st, cond)
        local k = e.k
        if k == "Name" then
            -- a global is read through the globals table (which a host may
            -- watch): it counts as an effect
            if not e.decl then st.clean = false end
            return
        elseif k == "Nil" or k == "True" or k == "False" or k == "Number" or k == "String" or k == "Vararg" then
            return
        elseif k == "Function" then
            nestedFns[#nestedFns + 1] = e
            return
        elseif k == "Paren" then expr(e.a, av, st, cond)
        elseif k == "Unop" then
            expr(e.a, av, st, cond)
            if e.op ~= "not" then st.clean = false end
        elseif k == "Binop" then
            if e.op == "and" or e.op == "or" then
                expr(e.a, av, st, cond)
                -- the right operand may not run: what it reads is not known
                -- afterwards, what it does is applied
                local inner = copy(av)
                expr(e.b, inner, st, true)
                effectsOf({ e.b })(av)
                -- entries made inside are dropped; entries killed inside are
                -- killed (effectsOf), entries used inside stay
            else
                expr(e.a, av, st, cond)
                expr(e.b, av, st, cond)
                st.clean = false
            end
        elseif k == "Index" then
            expr(e.obj, av, st, cond)
            if not e.dot then expr(e.key, av, st, cond) end
            local ki = keyOf(e)
            if ki and (on.cse or on.fwd) then
                local c = canon(ki)
                local en = av[c]
                if en then
                    en.uses[#en.uses + 1] = e
                elseif on.cse and st.clean and not cond and st.list and not e.p2Value then
                    local lo, hi = lineSpan(e)
                    if lo == st.line and hi == st.line then
                        en = { ki = ki, bind = { list = st.list, stmt = st.stmt, node = e }, uses = {} }
                        entries[#entries + 1] = en
                        av[c] = en
                    end
                end
            end
            st.clean = false
        elseif k == "Call" then
            expr(e.f, av, st, cond)
            for _, a in ipairs(e.args) do expr(a, av, st, cond) end
            if not pureCallee(e.f) then killAll(av) end
            st.clean = false
        elseif k == "Method" then
            expr(e.obj, av, st, cond)
            st.clean = false
            for _, a in ipairs(e.args) do expr(a, av, st, cond) end
            killAll(av)
        elseif k == "Table" then
            for _, it in ipairs(e.items) do
                if it.kind == "keyed" then expr(it.key, av, st, cond) end
                expr(it.value, av, st, cond)
            end
        else
            -- Raw or unknown: forget everything
            killAll(av)
            st.clean = false
        end
    end

    -- can e not be nil (for forwarding)?
    local function nonNil(e)
        local k = e.k
        if k == "Number" or k == "String" or k == "True" or k == "False" or k == "Table" or k == "Function" then return true end
        if k == "Binop" then
            local op = e.op
            return op == "+" or op == "-" or op == "*" or op == "/" or op == "%" or op == "^" or op == ".."
        end
        if k == "Unop" then return e.op == "-" or e.op == "not" or e.op == "#" end
        if k == "Paren" then return nonNil(e.a) end
        return false
    end

    local function stat(s, list, idx, av)
        local k = s.k
        local st = { clean = true, list = list, stmt = s, line = s.l }
        if k == "Local" then
            -- a value stored in a local of its own needs no new local
            if #s.exprs == 1 and #s.names >= 1 then s.exprs[1].p2Value = true end
            for _, e in ipairs(s.exprs) do expr(e, av, st, false) end
            -- the new locals hide older ones of the same names
            for _, d in ipairs(s.names) do killName(av, d.name) end
            -- `local x = a[k]`: x holds the value of a[k] (one value only:
            -- with more, a later one could change a[k] after it was read)
            if on.cse and #s.exprs == 1 then
                for i, d in ipairs(s.names) do
                    local e = s.exprs[i]
                    if e and (i < #s.exprs or #s.names == #s.exprs) and e.k == "Index" then
                        local ki = keyOf(e)
                        if ki and ki.base ~= d and not (ki.kind == "d" and ki.v == d) then
                            local c = canon(ki)
                            if not av[c] then
                                local en = { ki = ki, temp = d, uses = {} }
                                entries[#entries + 1] = en
                                av[c] = en
                            end
                        end
                    end
                end
            end
        elseif k == "LocalFunction" then
            killName(av, s.decl.name)
            nestedFns[#nestedFns + 1] = s.func
        elseif k == "FunctionStat" then
            local t = s.target
            if t.k == "Index" then expr(t.obj, av, st, false) end
            nestedFns[#nestedFns + 1] = s.func
            if t.k == "Name" then if t.decl then killLocal(av, t.decl) else killAll(av) end
            else killStore(av, storeKey(t)) end
        elseif k == "Assign" then
            if #s.targets == 1 and #s.exprs == 1 and s.targets[1].k == "Name" and s.targets[1].decl then s.exprs[1].p2Value = true end
            for _, t in ipairs(s.targets) do
                if t.k == "Index" then
                    expr(t.obj, av, st, false)
                    if not t.dot then expr(t.key, av, st, false) end
                end
            end
            for _, e in ipairs(s.exprs) do expr(e, av, st, false) end
            for _, t in ipairs(s.targets) do
                if t.k == "Name" then
                    if t.decl then killLocal(av, t.decl) else killAll(av) end
                else
                    killStore(av, storeKey(t))
                end
            end
            if #s.targets == 1 and #s.exprs == 1 then
                local t, e = s.targets[1], s.exprs[1]
                if on.cse and t.k == "Name" and t.decl and e.k == "Index" then
                    -- x = a[k]
                    local ki = keyOf(e)
                    if ki and ki.base ~= t.decl and not (ki.kind == "d" and ki.v == t.decl) then
                        local en = { ki = ki, temp = t.decl, uses = {} }
                        entries[#entries + 1] = en
                        av[canon(ki)] = en
                    end
                elseif on.fwd and t.k == "Index" then
                    -- a.k = e: forward e (held in a new local) to later reads
                    local ki = keyOf(t)
                    if ki and nonNil(e) then
                        local lo, hi = lineSpan(e)
                        if lo == s.l and hi == s.l and e.k ~= "Function" and e.k ~= "Table" then
                            local en = { ki = ki, fwd = { list = list, stmt = s, node = e }, uses = {} }
                            entries[#entries + 1] = en
                            av[canon(ki)] = en
                        end
                    end
                end
            end
        elseif k == "CallStat" then
            expr(s.call, av, st, false)
        elseif k == "Do" then
            local inner = copy(av)
            block(s.body, inner)
            -- what the block did applies; what it learnt is scoped to it
            effectsOf(s.body)(av)
        elseif k == "While" then
            effectsOf({ s.cond, { k = "Do", body = s.body } })(av)
            local inner = copy(av)
            expr(s.cond, inner, { clean = false }, true)
            block(s.body, inner)
        elseif k == "Repeat" then
            effectsOf({ { k = "Do", body = s.body }, s.cond })(av)
            local inner = copy(av)
            block(s.body, inner, function(bav) expr(s.cond, bav, { clean = false }, true) end)
        elseif k == "If" then
            expr(s.conds[1], av, st, false)
            local after = copy(av)
            local cur = copy(av)
            for i = 1, #s.conds do
                if i > 1 then expr(s.conds[i], cur, { clean = false }, true) end
                local inner = copy(cur)
                block(s.blocks[i], inner)
            end
            if s.elseBlock then block(s.elseBlock, copy(cur)) end
            -- after the if: what cond 1 established, minus every effect inside
            local parts = {}
            for i = 2, #s.conds do parts[#parts + 1] = s.conds[i] end
            for i = 1, #s.blocks do parts[#parts + 1] = { k = "Do", body = s.blocks[i] } end
            if s.elseBlock then parts[#parts + 1] = { k = "Do", body = s.elseBlock } end
            effectsOf(parts)(after)
            killAll(av)
            for c, en in pairs(after) do av[c] = en end
        elseif k == "NumFor" then
            expr(s.start, av, st, false)
            expr(s.limit, av, st, false)
            if s.step then expr(s.step, av, st, false) end
            s.var.numFor = true
            effectsOf(s.body)(av)
            local inner = copy(av)
            killName(inner, s.var.name)
            block(s.body, inner)
        elseif k == "GenFor" then
            for _, e in ipairs(s.exprs) do expr(e, av, st, false) end
            killAll(av)
            block(s.body, {})
        elseif k == "Return" then
            for _, e in ipairs(s.exprs) do expr(e, av, st, false) end
        elseif k == "Break" then
        else
            killAll(av)
        end
    end

    block = function(list, av, tail)
        -- statements are walked from a snapshot of the list (phase 2 inserts)
        local n = #list
        for i = 1, n do stat(list[i], list, i, av) end
        if tail then tail(av) end
    end

    -- the main chunk and every function in it
    local queue = { ast }
    local qi = 1
    while qi <= #queue do
        local fn = queue[qi]; qi = qi + 1
        nestedFns = {}
        local before = #entries
        funcBody(fn)
        -- the main chunk runs once, at load: nothing is gained there, and
        -- its locals are near the limit
        if fn.isMain then for i = before + 1, #entries do entries[i].main = true end end
        for _, g in ipairs(nestedFns) do queue[#queue + 1] = g end
    end

    -- phase 2: entries with uses
    local inserts = {} -- list -> { { stmt, ins, seq } }
    local seq = 0
    local count = { cse = 0, reuse = 0, fwd = 0 }
    for _, en in ipairs(entries) do
        if #en.uses > 0 and not en.main then
            local holder
            if en.temp then
                holder = en.temp
                count.reuse = count.reuse + #en.uses
            elseif en.bind then
                local d = { name = tmpName(), line = en.bind.node.l, writes = 0, reads = 0, id = -1 }
                local node = en.bind.node
                local first = {}
                for key, v in pairs(node) do first[key] = v end
                for key in pairs(node) do node[key] = nil end
                node.k, node.name, node.decl, node.l = "Name", d.name, d, first.l
                local ins = { k = "Local", names = { d }, exprs = { first }, l = en.bind.stmt.l, eqLine = en.bind.stmt.l }
                inserts[en.bind.list] = inserts[en.bind.list] or {}
                seq = seq + 1
                table.insert(inserts[en.bind.list], { stmt = en.bind.stmt, ins = ins, seq = seq })
                holder = d
                count.cse = count.cse + #en.uses
            elseif en.fwd then
                local d = { name = tmpName(), line = en.fwd.node.l, writes = 0, reads = 0, id = -1 }
                local node = en.fwd.node
                local val = {}
                for key, v in pairs(node) do val[key] = v end
                for key in pairs(node) do node[key] = nil end
                node.k, node.name, node.decl, node.l = "Name", d.name, d, val.l
                local ins = { k = "Local", names = { d }, exprs = { val }, l = en.fwd.stmt.l, eqLine = en.fwd.stmt.l }
                inserts[en.fwd.list] = inserts[en.fwd.list] or {}
                seq = seq + 1
                table.insert(inserts[en.fwd.list], { stmt = en.fwd.stmt, ins = ins, seq = seq })
                holder = d
                count.fwd = count.fwd + #en.uses
            end
            for _, u in ipairs(en.uses) do
                local l = u.l
                for key in pairs(u) do u[key] = nil end
                u.k, u.name, u.decl, u.l = "Name", holder.name, holder, l
            end
        end
    end
    for list, ins in pairs(inserts) do
        -- in reverse order of position
        local pos = {}
        for i, s in ipairs(list) do pos[s] = i end
        -- later positions first; at one position the later-made local first,
        -- so that the locals end up in the order they were made
        table.sort(ins, function(a, b)
            if pos[a.stmt] ~= pos[b.stmt] then return pos[a.stmt] > pos[b.stmt] end
            return a.seq > b.seq
        end)
        for _, x in ipairs(ins) do table.insert(list, pos[x.stmt], x.ins) end
    end
    report("cse: reads of a new local", count.cse)
    report("cse: reads of the local already holding the value", count.reuse)
    report("fwd: reads of a stored value", count.fwd)
    return count.cse + count.reuse + count.fwd
end

---------------------------------------------------------------------------
-- ginline: guarded inlining of the methods of the same file
--
-- A method `function A:m(...)` (or `function A.m(...)`) defined once in the
-- main chunk of a file, whose name m is set nowhere else in the file, small
-- (at most 12 statements), without varargs or nested functions, with every
-- return carrying at most one value and standing last in the body or last
-- in a branch of an `if` that stands last (recursively), and whose free
-- names (upvalues and globals) mean the same at the call site, is inlined
-- at the calls `o:m(args)` (o a local) and `A.m(args)` (A a local) of the
-- file's functions:
--
--     local _r                         (if the call's value is used)
--     do local _m = o.m                (the lookup the call makes)
--        if _m == _p2c_m then          (the function defined in the file)
--           local self', p1', ... = o, args...
--           body (renamed; return e becomes _r = e)
--        else _r = o:m(args) end       (anything else: the call as it was)
--     end
--
-- _p2c_m is a file-level local, a fresh table until the definition runs
-- and the defined function after it (`_p2c_m = A.m` right after the
-- definition), so the inlined body runs exactly when the call would have
-- run that very function, whatever o is and whatever tests or other files
-- put into A or into o's class later. The lookup `o.m` is the call's own
-- (the else branch repeats it: a read through __index, which the audited
-- metamethods do without effect, see the header). The call must be the
-- first thing its statement does, after operands that are hoisted into
-- locals in their order of evaluation (`local _t = e`), in a position where
-- one value is taken (not the last argument of a call, the last value of a
-- return or of a list assigned to more names); parameters get the
-- arguments as a call gives them (missing ones nil, extra ones evaluated
-- and dropped). The body's tokens carry the line of the call.
---------------------------------------------------------------------------
local LINE_FIELDS = { l = true, endLine = true, keyLine = true, opLine = true, argLine = true, nameLine = true,
    eqLine = true, doLine = true, inLine = true, untilLine = true, varLine = true, closeLine = true, elseLine = true,
    line = true, varargLine = true, openLine = true }

local function isDecl(t) return type(t) == "table" and t.k == nil and t.id ~= nil and t.name ~= nil end

-- a copy of an AST subtree: every line set to `line`, decls in `map`
-- replaced by their new decls (other decls kept: free names)
local function copyTree(n, line, map)
    if type(n) ~= "table" then return n end
    if isDecl(n) then return map[n] or n end
    -- (xinline) a local holding a literal: the literal
    if n.k == "Name" and n.decl and map[n.decl] and map[n.decl].literal then return copyTree(map[n.decl].literal, line, {}) end
    local c = {}
    for key, v in pairs(n) do
        if LINE_FIELDS[key] and type(v) == "number" then c[key] = line
        elseif (key == "lines" or key == "elseifLines") and type(v) == "table" then
            local t = {}
            for i, x in pairs(v) do t[i] = line end
            c[key] = t
        elseif key == "fs" or key == "p2Value" then
            -- parser state, not copied
        else
            c[key] = copyTree(v, line, map)
        end
    end
    -- a renamed local is printed by its new name
    if c.k == "Name" and n.decl and map[n.decl] then c.name = map[n.decl].name end
    return c
end

local function ginlineFile(ast, ctx, report)
    local taken = ctx.taken
    local function fresh(base)
        local i = 0
        local n
        repeat i = i + 1; n = "_" .. base .. i until not taken[n]
        taken[n] = true
        return n
    end
    local declId = -1000000
    local function newDecl(name, line)
        declId = declId - 1
        return { name = name, id = declId, line = line, writes = 0, reads = 0 }
    end
    local function nameNode(d, line) return { k = "Name", name = d.name, decl = d, l = line } end

    -- function statements per name (a name defined twice in the file is
    -- left alone: the candidates are found by name). Nothing else needs to
    -- be known about other writes: the guard compares the function itself.
    local fieldSets = {}
    ctx.walk(ast, function(node)
        if node.k == "FunctionStat" and node.target.k == "Index" then
            local m = node.target.key.name
            fieldSets[m] = (fieldSets[m] or 0) + 1
        end
    end)

    -- candidates
    local cands = {} -- name -> { fn, stat, index, bodyDecls, free = { {name, decl} }, writesFree }
    for idx, s in ipairs(ast.body) do
        if s.k == "FunctionStat" and s.target.k == "Index" and fieldSets[s.target.key.name] == 1 then
            local fn = s.func
            local m = s.target.key.name
            local ok = not fn.vararg
            local nstat = 0
            local bodyDecls = {}
            for _, p in ipairs(fn.params) do bodyDecls[p] = true end
            local free, freeSeen = {}, {}
            local assignsFree = {}
            -- returns in tail position only
            local tailRet = {}
            local function markTail(block)
                local last = block[#block]
                if not last then return end
                if last.k == "Return" then tailRet[last] = true
                elseif last.k == "If" then
                    for _, b in ipairs(last.blocks) do markTail(b) end
                    if last.elseBlock then markTail(last.elseBlock) end
                end
            end
            markTail(fn.body)
            local scanAny
            local function scan(node)
                if not ok or type(node) ~= "table" then return end
                local k = node.k
                if k == "Function" or k == "Vararg" or k == "Raw" or k == "RawStat" or k == "LocalFunction" or k == "FunctionStat" then ok = false; return end
                if k == "Local" or k == "Assign" or k == "CallStat" or k == "Do" or k == "While" or k == "Repeat" or k == "If"
                    or k == "NumFor" or k == "GenFor" or k == "Return" or k == "Break" then nstat = nstat + 1 end
                if k == "Return" then
                    if not tailRet[node] or #node.exprs > 1 then ok = false; return end
                end
                if k == "Local" then for _, d in ipairs(node.names) do bodyDecls[d] = true end end
                if k == "NumFor" then bodyDecls[node.var] = true end
                if k == "GenFor" then for _, d in ipairs(node.vars) do bodyDecls[d] = true end end
                if k == "Assign" then
                    for _, t in ipairs(node.targets) do
                        if t.k == "Name" and not (t.decl and bodyDecls[t.decl]) then assignsFree[t.decl or t.name] = true end
                    end
                end
                if k == "Name" then
                    if not (node.decl and bodyDecls[node.decl]) then
                        local key = node.decl or node.name
                        if not freeSeen[key] then freeSeen[key] = true; free[#free + 1] = { name = node.name, decl = node.decl } end
                    end
                    return
                end
                for key, v in opairs(node) do
                    if key ~= "fs" then scanAny(v) end
                end
            end
            -- nodes, and lists of nodes or of lists (blocks of an if)
            scanAny = function(v)
                if type(v) ~= "table" or isDecl(v) then return end
                if v.k then scan(v) else for key, x in opairs(v) do if key ~= "fs" then scanAny(x) end end end
            end
            for _, st in ipairs(fn.body) do scan(st) end
            -- error/assert positions would change; keep such bodies as calls
            for _, fr in ipairs(free) do
                if not fr.decl and (fr.name == "error" or fr.name == "assert" or fr.name == "debug" or fr.name == "getfenv" or fr.name == "setfenv") then ok = false end
            end
            if ok and nstat <= 12 then
                cands[m] = { fn = fn, stat = s, index = idx, bodyDecls = bodyDecls, free = free, assignsFree = assignsFree,
                    body = copyTree(fn.body, 0, {}), params = fn.params, sites = 0 }
            end
        end
    end
    if not next(cands) then return 0 end

    local count = 0
    -- scope: stack of decl lists
    local scope = {}
    local function resolve(name)
        for i = #scope, 1, -1 do
            local a = scope[i]
            for j = #a, 1, -1 do if a[j].name == name then return a[j] end end
        end
        return nil
    end
    local function freeOk(c)
        for _, fr in ipairs(c.free) do
            if resolve(fr.name) ~= fr.decl then return false end
        end
        return true
    end

    -- the site of a statement: the first candidate call in evaluation order,
    -- with the operands evaluated before it (to hoist); nil if none usable
    local function siteOf(s, curFn)
        -- prefix: the operands evaluated before the site, in evaluation
        -- order; they are collected on the way back from the site, each level
        -- putting its own (which come before everything deeper) in front
        local prefix = {}
        local found
        local function front(pieces)
            for j = #pieces, 1, -1 do table.insert(prefix, 1, pieces[j]) end
        end
        local function candOf(e)
            if e.k == "Method" and e.obj.k == "Name" and e.obj.decl and cands[e.name] then return cands[e.name], "method" end
            if e.k == "Call" and e.f.k == "Index" and e.f.dot and e.f.obj.k == "Name" and e.f.obj.decl and cands[e.f.key.name] then
                return cands[e.f.key.name], "call"
            end
            return nil
        end
        local search
        -- operands evaluated in order; lastMulti: the last keeps all its values
        local function seq(parent, list, lastMulti)
            for i, e in ipairs(list) do
                if search(e, lastMulti and i == #list) then
                    local pieces = {}
                    for j = 1, i - 1 do pieces[j] = { node = list[j], parent = list, key = j } end
                    front(pieces)
                    return true
                end
            end
            return false
        end
        -- true if a site was found in e (multi: e keeps all its values)
        search = function(e, multi)
            local k = e.k
            local c, form = candOf(e)
            if c and not multi and c.fn ~= curFn then
                found = { node = e, cand = c, form = form }
                return true
            end
            if k == "Binop" then
                if search(e.a, false) then return true end
                -- the right operand of and/or may not run: no site there
                if e.op == "and" or e.op == "or" then return false end
                if search(e.b, false) then front({ { node = e.a, parent = e, key = "a" } }); return true end
                return false
            elseif k == "Unop" or k == "Paren" then return search(e.a, false)
            elseif k == "Index" then
                if search(e.obj, false) then return true end
                if e.dot then return false end
                if search(e.key, false) then front({ { node = e.obj, parent = e, key = "obj" } }); return true end
                return false
            elseif k == "Call" then
                if search(e.f, false) then return true end
                if seq(e, e.args, true) then front({ { node = e.f, parent = e, key = "f" } }); return true end
                return false
            elseif k == "Method" then
                -- the lookup cannot be hoisted: no site in the arguments
                return search(e.obj, false)
            end
            -- tables, functions, names, literals: not searched
            return false
        end
        local k = s.k
        if k == "Local" then
            if #s.names >= #s.exprs then
                -- the last expression keeps several values when there are more names
                seq(s, s.exprs, #s.names > #s.exprs)
            end
        elseif k == "Assign" then
            local t = s.targets[1]
            if #s.targets == 1 and #s.exprs == 1 and ((t.k == "Name" and t.decl)
                or (t.k == "Index" and t.obj.k == "Name" and t.obj.decl
                    and (t.dot or t.key.k == "Number" or t.key.k == "String" or (t.key.k == "Name" and t.key.decl)))) then
                seq(s, s.exprs, false)
            end
        elseif k == "CallStat" then
            local c, form = candOf(s.call)
            if c then
                if c.fn ~= curFn then found = { node = s.call, cand = c, form = form, statement = true } end
            else
                search(s.call, false)
            end
        elseif k == "If" then
            search(s.conds[1], false)
        elseif k == "Return" then
            if #s.exprs >= 1 then seq(s, s.exprs, true) end
        end
        if not found then return nil end
        return found, prefix
    end

    -- does e need a local to keep its value until after the call? (literals
    -- and function literals do not; a local only if something may assign it)
    local function needsHoist(e, c)
        local k = e.k
        if k == "Number" or k == "String" or k == "Nil" or k == "True" or k == "False" or k == "Function" then return false end
        if k == "Name" and e.decl then
            return e.decl.upWrites or c.assignsFree[e.decl] or false
        end
        return true
    end

    local function expand(list, i, s, site, prefix)
        local c = site.cand
        local l = s.l
        local out = {}
        for _, p in ipairs(prefix) do
            if needsHoist(p.node, c) then
                local d = newDecl(fresh("t"), l)
                out[#out + 1] = { k = "Local", names = { d }, exprs = { p.node }, l = l, eqLine = l }
                p.parent[p.key] = nameNode(d, l)
            end
        end
        local call = site.node
        local rDecl
        if not site.statement then
            rDecl = newDecl(fresh("r"), l)
            out[#out + 1] = { k = "Local", names = { rDecl }, exprs = {}, l = l }
        end
        -- the lookup
        local mDecl = newDecl(fresh("m"), l)
        local lookup, selfArg, args
        if site.form == "method" then
            lookup = { k = "Index", obj = nameNode(call.obj.decl, l), key = { k = "String", raw = '"' .. call.name .. '"', name = call.name, l = l }, dot = true, l = l, keyLine = l }
            selfArg = nameNode(call.obj.decl, l)
            args = call.args
        else
            lookup = copyTree(call.f, l, {})
            args = call.args
        end
        -- parameters and body
        local map = {}
        for d in opairs(c.bodyDecls) do
            local nd = newDecl(fresh("i"), l)
            map[d] = nd
        end
        local pNames, pExprs = {}, {}
        for _, p in ipairs(c.params) do pNames[#pNames + 1] = map[p] end
        if selfArg then pExprs[1] = selfArg end
        for _, a in ipairs(args) do pExprs[#pExprs + 1] = copyTree(a, l, {}) end
        local inl = {}
        if #pNames > 0 then
            inl[1] = { k = "Local", names = pNames, exprs = pExprs, l = l, eqLine = l }
        elseif #pExprs > 0 then
            -- no parameters: the arguments are still evaluated
            local d = newDecl(fresh("i"), l)
            inl[1] = { k = "Local", names = { d }, exprs = pExprs, l = l, eqLine = l }
        end
        local body = copyTree(c.body, l, map)
        local function convert(block)
            local last = block[#block]
            if not last then return end
            if last.k == "Return" then
                if #last.exprs == 0 then
                    block[#block] = nil
                elseif rDecl then
                    block[#block] = { k = "Assign", targets = { nameNode(rDecl, l) }, exprs = { last.exprs[1] }, l = l, eqLine = l }
                else
                    -- the value is not used, but it is computed
                    local d = newDecl(fresh("i"), l)
                    block[#block] = { k = "Local", names = { d }, exprs = { last.exprs[1] }, l = l, eqLine = l }
                end
            elseif last.k == "If" then
                for _, b in ipairs(last.blocks) do convert(b) end
                if last.elseBlock then convert(last.elseBlock) end
            end
        end
        convert(body)
        for _, st in ipairs(body) do inl[#inl + 1] = st end
        local elseBlock
        if rDecl then
            elseBlock = { { k = "Assign", targets = { nameNode(rDecl, l) }, exprs = { call }, l = l, eqLine = l } }
        else
            elseBlock = { { k = "CallStat", call = call, l = l } }
        end
        local guard = { k = "Binop", op = "==", a = nameNode(mDecl, l), b = nameNode(c.capture, l), l = l, opLine = l }
        local ifs = { k = "If", conds = { guard }, blocks = { inl }, elseBlock = elseBlock, l = l, lines = { l }, elseLine = l, endLine = l }
        out[#out + 1] = { k = "Do", body = { { k = "Local", names = { mDecl }, exprs = { lookup }, l = l, eqLine = l }, ifs }, l = l, endLine = l }
        -- the statement itself
        if site.statement then
            table.remove(list, i)
        else
            -- the call's place now holds _r
            for key in pairs(call) do end
            local replaced = false
            local function swap(node)
                if replaced or type(node) ~= "table" then return end
                for key, v in pairs(node) do
                    if v == call then node[key] = nameNode(rDecl, l); replaced = true; return end
                    if type(v) == "table" and key ~= "fs" and not isDecl(v) and v ~= call then swap(v) end
                    if replaced then return end
                end
            end
            -- the call node was moved into the else branch: find its old place
            swap(s)
            if not replaced then error("ginline: lost the call") end
        end
        -- nothing in the inserted code is inlined again (one level only)
        local function markAll(stats)
            for _, st in ipairs(stats) do
                st.p2Inlined = true
                if st.body then markAll(st.body) end
                if st.blocks then for _, b in ipairs(st.blocks) do markAll(b) end end
                if st.elseBlock then markAll(st.elseBlock) end
            end
        end
        markAll(out)
        for j = #out, 1, -1 do table.insert(list, i, out[j]) end
        c.sites = c.sites + 1
        count = count + 1
        return #out
    end

    -- the walk, with scopes
    local block
    local function funcWalk(fn)
        scope[#scope + 1] = {}
        for _, p in ipairs(fn.params) do scope[#scope][#scope[#scope] + 1] = p end
        block(fn.body, fn)
        scope[#scope] = nil
    end
    local function exprFns(e, fn)
        -- nested functions in an expression
        if type(e) ~= "table" then return end
        if e.k == "Function" then funcWalk(e); return end
        for key, v in opairs(e) do
            if type(v) == "table" and key ~= "fs" and not isDecl(v) then exprFns(v, fn) end
        end
    end
    block = function(list, fn, extra)
        scope[#scope + 1] = {}
        if extra then for _, d in ipairs(extra) do scope[#scope][#scope[#scope] + 1] = d end end
        local i = 1
        local guardN = 0
        while i <= #list do
            local s = list[i]
            local done = false
            if not fn.isMain and not s.p2Inlined then
                local site, prefix = siteOf(s, fn)
                -- an assignment's target is evaluated before the call: its
                -- locals must keep their values through it
                if site and s.k == "Assign" then
                    local t = s.targets[1]
                    local function changes(d) return d and (d.upWrites or site.cand.assignsFree[d]) end
                    if t.k == "Index" and (changes(t.obj.decl) or (not t.dot and t.key.k == "Name" and changes(t.key.decl))) then site = nil end
                end
                if site and freeOk(site.cand) and guardN < 50 then
                    local n = expand(list, i, s, site, prefix)
                    guardN = guardN + 1
                    -- the inserted statements are walked as code (nothing in
                    -- them is inlined again: their bodies are marked)
                    for j = i, i + n - 1 do list[j].p2Inlined = true end
                    done = true
                end
            end
            if not done then
                s = list[i]
                local k = s.k
                if k == "Local" then
                    for _, e in ipairs(s.exprs) do exprFns(e, fn) end
                    for _, d in ipairs(s.names) do scope[#scope][#scope[#scope] + 1] = d end
                elseif k == "LocalFunction" then
                    scope[#scope][#scope[#scope] + 1] = s.decl
                    funcWalk(s.func)
                elseif k == "FunctionStat" then funcWalk(s.func)
                elseif k == "Do" then block(s.body, fn)
                elseif k == "While" then exprFns(s.cond, fn); block(s.body, fn)
                elseif k == "Repeat" then block(s.body, fn); exprFns(s.cond, fn)
                elseif k == "If" then
                    for j, cnd in ipairs(s.conds) do exprFns(cnd, fn); block(s.blocks[j], fn) end
                    if s.elseBlock then block(s.elseBlock, fn) end
                elseif k == "NumFor" then
                    exprFns(s.start, fn); exprFns(s.limit, fn); if s.step then exprFns(s.step, fn) end
                    block(s.body, fn, { s.var })
                elseif k == "GenFor" then
                    for _, e in ipairs(s.exprs) do exprFns(e, fn) end
                    block(s.body, fn, s.vars)
                else
                    exprFns(s, fn)
                end
                i = i + 1
            end
        end
        scope[#scope] = nil
    end

    -- the captures: declared first in the file, set after each definition
    for name, c in opairs(cands) do
        c.capture = newDecl("_p2c_" .. name, 1)
        while taken[c.capture.name] do c.capture.name = "_" .. c.capture.name end
        taken[c.capture.name] = true
    end
    funcWalk(ast)
    local used = {}
    for name, c in pairs(cands) do if c.sites > 0 then used[#used + 1] = c end end
    if #used == 0 then return 0 end
    table.sort(used, function(a, b) return a.index > b.index end)
    for _, c in ipairs(used) do
        local s = c.stat
        local pos
        for j, x in ipairs(ast.body) do if x == s then pos = j; break end end
        local l = s.func.endLine or s.l
        local read = { k = "Index", obj = copyTree(s.target.obj, l, {}), key = { k = "String", raw = '"' .. s.target.key.name .. '"', name = s.target.key.name, l = l },
            dot = true, l = l, keyLine = l }
        table.insert(ast.body, pos + 1, { k = "Assign", targets = { nameNode(c.capture, l) }, exprs = { read }, l = l, eqLine = l })
    end
    -- one statement at the top: local _p2c_a, _p2c_b = {}, {}
    local names, exprs = {}, {}
    table.sort(used, function(a, b) return a.capture.name < b.capture.name end)
    for _, c in ipairs(used) do names[#names + 1] = c.capture; exprs[#exprs + 1] = { k = "Table", items = {}, l = 1, endLine = 1 } end
    table.insert(ast.body, 1, { k = "Local", names = names, exprs = exprs, l = 1, eqLine = 1 })
    for _, c in ipairs(used) do report("ginline: calls of " .. c.stat.target.key.name .. " inlined under a guard", c.sites) end
    return count
end

---------------------------------------------------------------------------
-- xinline: inlining at calls, with a guard where the callee can be replaced
--
-- It removes calls of small functions where ginline (above) does not reach:
--
--   * methods and functions `function A:m(...)` / `function A.m(...)` defined
--     once in the main chunk of ANY file (A a local of that chunk), at the
--     calls `o:m(args)` (o any expression: it is evaluated first into a
--     local, as the call evaluates it first) and `B.m(args)` (B a local) of
--     every file. Each site keeps the call's own lookup and inlines the body
--     only when the looked-up function IS the one whose body it is:
--
--         local _r                          (if the value is used)
--         do local _m = o.m                 (the lookup the call makes)
--            if _m == C1 then BODY1         (C1: the function defined at A.m)
--            elseif _m == C2 then BODY2     (another definition of a method m)
--            else _r = _m(o, args) end      (anything else: the call, made
--         end                                with the function looked up)
--
--     C is the defined function itself: in the defining file a file-level
--     local set right after the definition (`_p2c_m = A.m`, as ginline does);
--     from another file an entry of a registry table shared by the build's
--     files (`__xir[k]`, written right after the definition, `__xir[k] = A.m`;
--     every entry holds the registry itself until then, which no lookup can
--     return). Whatever a test or another file puts into A, into o's class
--     or into o, the inlined body runs exactly when the call would have run
--     that very function, and the call runs otherwise.
--   * local functions never assigned (`local function f` with no `f = ...`
--     anywhere), at the calls `f(args)` in the scope where f means that
--     function: no guard is needed, f cannot be anything else.
--   * bodies with early returns: `if c then return e end; rest` is the same
--     as `if c then return e else rest end`; the rest of a block is moved
--     into the branches that do not end in a return until every return is
--     the last statement of its block (a return inside a loop, or in a `do`
--     block followed by more statements, leaves the function as it is).
--
-- The body (at most XI_MAX statements after that, no varargs, no nested
-- function, every return with at most one value, no call of error, assert,
-- debug, getfenv, setfenv or notPorted: they depend on the stack) is
-- copied with its locals renamed and its returns made assignments to _r. Its
-- free names must mean the same at the site: a local of the same file that
-- the site sees under the same declaration, a global the site does not
-- shadow, or, from another file, a file-level local never assigned whose
-- value is fixed when the library has loaded: LibILP.highs itself, a field
-- H.x that the build's load facts show fixed before both files load (the
-- facts of `localise`), or a standard library function (`math.abs`,
-- `type`...; the library never writes a global). At the site such a name is
-- a local of the site's file holding the same value (one is added at the
-- top of the file where there is none).
--
-- Sites, operands hoisted, the one-value rule and the limits are ginline's
-- (the call must be the first thing its statement does after operands that
-- are hoisted into locals in their order of evaluation; positions where all
-- values are kept are not sites). Upvalues stay within 58 per function and
-- active locals within 180; a file whose result does not compile keeps its
-- input text.
---------------------------------------------------------------------------
local XI_MAX = 12
local XI_CHAIN = 3
local XI_DEPTH = 2
local XI_PROFILE, XI_HOT = nil, 10000 -- (xprofile=, xhot=: see P2.setup)
local XI = nil -- the whole-program facts (P2.prepare)

-- cmath (with xinline: --passes2=xinline,cmath,...): math.abs(x), math.floor(x)
-- and math.ceil(x) written out in Lua where that gives the same number for
-- every double, and the C function called where it does not (the result
-- would be NaN). XX is the argument (a local), RR the result, FF the
-- function as the call named it. The NaN test is H.isnan's, which is right
-- under both IEEE comparisons and the game's (where every comparison with a
-- NaN is true, `~=` false). Why each is exact (n, r, u doubles; Lua 5.1's
-- a % b is a - floor(a/b)*b, in C, on doubles):
--   abs:   n = 0 - x is -x exactly, and +0 for x = +0 or -0; NaN only for
--          x NaN. n >= 0 (x <= 0) gives n = |x| (+0 for both zeros, as fabs);
--          n < 0 (x > 0) gives -n = x. x = +-inf: n = -+inf, the result +inf.
--   floor: x % 1 = x - floor(x) rounded; x - (x % 1) is floor(x) exactly for
--          every finite x: for x >= 0, x - floor(x) is exact (Sterbenz, or
--          floor(x) = 0); for x < 0 not an integer, f = floor(x) <= -1 and the
--          rounding error of d = x - f in (0, 1] is at most 2^-54, so
--          x - fl(d) = f + e with |e| <= 2^-54 rounds to f (ulp(f) >= 2^-52
--          above and below f's binade edge, a tie at 2^-54 goes to the even
--          f); x integral (|x| >= 2^52 included): x % 1 = +0 and x - 0 = x,
--          -0 - (+0) = -0 included. x = +-inf or NaN: NaN, so the C function.
--   ceil:  -floor(-x), with the floor above on u = -x (ceil(-0.5) = -0 as C's).
-- A non-number argument: a numeric string is converted by the arithmetic as
-- by luaL_checknumber; anything else raises an error, as the C function does
-- (a table with __sub/__unm makes a table, which the next comparison with a
-- number refuses; no metatable of the library defines __mod: the audit of
-- passes2 sees every metamethod definition), only with another message.
-- tools/cmathdiff.lua checks every formula against the C function on
-- millions of doubles, under both comparison semantics (lua-5.1 and the
-- game-like build of tests/lua51/README.md).
local CMATH_TEXT = {
    abs = "local NN = 0 - XX if NN ~= NN or (NN == 0 and NN == 1) then RR = FF(XX) elseif NN >= 0 then RR = NN else RR = -NN end",
    floor = "RR = XX - XX % 1 if RR ~= RR or (RR == 0 and RR == 1) then RR = FF(XX) end",
    ceil = "local UU = -XX RR = -(UU - UU % 1) if RR ~= RR or (RR == 0 and RR == 1) then RR = FF(XX) end",
}
P2.CMATH_TEXT = CMATH_TEXT

local STD_LIBS = { math = true, string = true, table = true, bit = true, coroutine = true }
local STD_GLOBALS = { type = true, setmetatable = true, getmetatable = true, rawget = true, rawset = true, rawequal = true,
    select = true, next = true, pairs = true, ipairs = true, tostring = true, tonumber = true, unpack = true, pcall = true }
local FORBIDDEN_FREE = { error = true, assert = true, debug = true, getfenv = true, setfenv = true }

-- file-level locals never assigned, with what they hold: "H" (LibILP.highs),
-- "H.x", "G.math.abs", "G.type"
local function aliasDescriptors(ast)
    local desc = {}
    for _, s in ipairs(ast.body) do
        if s.k == "Local" and #s.names == #s.exprs then
            for i, d in ipairs(s.names) do
                local e = s.exprs[i]
                if d.writes == 0 and not d.upWrites then
                    if e.k == "Index" and e.dot and e.obj.k == "Name" and not e.obj.decl and e.obj.name == "LibILP" and e.key.name == "highs" then
                        desc[d] = "H"
                    elseif e.k == "Index" and e.dot and e.obj.k == "Name" and e.obj.decl and desc[e.obj.decl] == "H" then
                        desc[d] = "H." .. e.key.name
                    elseif e.k == "Index" and e.dot and e.obj.k == "Name" and not e.obj.decl and STD_LIBS[e.obj.name] then
                        desc[d] = "G." .. e.obj.name .. "." .. e.key.name
                    elseif e.k == "Name" and not e.decl and STD_GLOBALS[e.name] then
                        desc[d] = "G." .. e.name
                    elseif e.k == "Index" and e.dot and e.obj.k == "Name" and e.obj.decl and type(desc[e.obj.decl]) == "string" then
                        -- a field of such a value, read at load (H.HighsCDouble.pairAdd):
                        -- not fixed as far as the build knows, a name for guarded calls only
                        desc[d] = desc[e.obj.decl] .. "." .. e.key.name
                    elseif e.k == "Name" and e.decl and desc[e.decl] then
                        desc[d] = desc[e.decl]
                    elseif e.k == "Number" or e.k == "String" or e.k == "True" or e.k == "False"
                        or (e.k == "Unop" and e.op == "-" and e.a.k == "Number") then
                        -- a constant: the literal itself wherever it is read
                        desc[d] = { literal = e }
                    end
                end
            end
        end
    end
    return desc
end

local function countStats(block)
    local n = 0
    local function w(b)
        for _, s in ipairs(b) do
            n = n + 1
            if s.body then w(s.body) end
            if s.blocks then for _, x in ipairs(s.blocks) do w(x) end end
            if s.elseBlock then w(s.elseBlock) end
        end
    end
    w(block)
    return n
end

local function endsInReturnP2(b)
    local last = b[#b]
    if not last then return false end
    if last.k == "Return" then return true end
    if last.k == "If" and last.elseBlock then
        for _, x in ipairs(last.blocks) do if not endsInReturnP2(x) then return false end end
        return endsInReturnP2(last.elseBlock)
    end
    return false
end

-- every return the last statement of its block (see the header), or nil
local function hasReturn(node)
    local found = false
    local function w(n)
        if found or type(n) ~= "table" or isDecl(n) then return end
        if n.k == "Return" then found = true; return end
        if n.k == "Function" then return end
        for key, v in pairs(n) do if key ~= "fs" then w(v) end end
    end
    w(node)
    return found
end
local function normReturns(block)
    local out = {}
    for i, s in ipairs(block) do
        if s.k == "Return" then
            out[#out + 1] = s
            return out
        elseif s.k == "If" and hasReturn(s) then
            local rest = {}
            for j = i + 1, #block do rest[#rest + 1] = block[j] end
            local n = {}
            for key, v in pairs(s) do n[key] = v end
            n.blocks = {}
            for j, b in ipairs(s.blocks) do
                local nb = {}
                for _, x in ipairs(b) do nb[#nb + 1] = x end
                if not endsInReturnP2(b) then for _, x in ipairs(rest) do nb[#nb + 1] = x end end
                nb = normReturns(nb)
                if not nb then return nil end
                n.blocks[j] = nb
            end
            local eb = {}
            for _, x in ipairs(s.elseBlock or {}) do eb[#eb + 1] = x end
            if not (s.elseBlock and endsInReturnP2(s.elseBlock)) then for _, x in ipairs(rest) do eb[#eb + 1] = x end end
            eb = normReturns(eb)
            if not eb then return nil end
            if #eb > 0 then
                n.elseBlock = eb
                n.elseLine = n.elseLine or n.endLine or n.l
            else
                n.elseBlock = nil
            end
            out[#out + 1] = n
            return out
        elseif hasReturn(s) then
            return nil
        else
            out[#out + 1] = s
        end
    end
    return out
end

-- the analysis of a function as an inlining candidate: nil, or { body (with
-- returns normalised), params, bodyDecls, free = { {name, decl} },
-- assignsFree }
local function analyseFn(fn)
    if fn.vararg then return nil end
    local ok = true
    local bodyDecls = {}
    for _, p in ipairs(fn.params) do bodyDecls[p] = true end
    local free, freeSeen, assignsFree = {}, {}, {}
    local function scan(node)
        if not ok or type(node) ~= "table" or isDecl(node) then return end
        local k = node.k
        if k == nil then
            for key, v in opairs(node) do if key ~= "fs" then scan(v) end end
            return
        end
        if k == "Function" or k == "Vararg" or k == "Raw" or k == "RawStat" or k == "LocalFunction" or k == "FunctionStat" then ok = false; return end
        if k == "Local" then for _, d in ipairs(node.names) do bodyDecls[d] = true end end
        if k == "NumFor" then bodyDecls[node.var] = true end
        if k == "GenFor" then for _, d in ipairs(node.vars) do bodyDecls[d] = true end end
        if k == "Assign" then
            for _, t in ipairs(node.targets) do
                if t.k == "Name" and not (t.decl and bodyDecls[t.decl]) then assignsFree[t.decl or t.name] = true end
            end
        end
        if (k == "Index" and node.dot and node.key.name == "notPorted") or (k == "Method" and node.name == "notPorted") then ok = false; return end
        if k == "Name" then
            if not (node.decl and bodyDecls[node.decl]) then
                local key = node.decl or node.name
                if not freeSeen[key] then freeSeen[key] = true; free[#free + 1] = { name = node.name, decl = node.decl } end
                if not node.decl and FORBIDDEN_FREE[node.name] then ok = false end
            end
            return
        end
        for key, v in opairs(node) do if key ~= "fs" then scan(v) end end
    end
    -- decls first (a local used before its declaration in a nested block is
    -- still a body decl: the walk below sees declarations in order)
    for _, st in ipairs(fn.body) do scan(st) end
    if not ok then return nil end
    local body = normReturns(fn.body)
    if not body then return nil end
    if countStats(body) > XI_MAX then return nil end
    -- one value on every path: every path ends in a return of one expression
    -- that is not a call or `...`
    local oneValue = endsInReturnP2(body)
    local function rets(n)
        if not oneValue or type(n) ~= "table" or isDecl(n) then return end
        if n.k == "Return" then
            local e = n.exprs[1]
            if #n.exprs ~= 1 or e.k == "Call" or e.k == "Method" or e.k == "Vararg" then oneValue = false end
            return
        end
        for key, v in pairs(n) do if key ~= "fs" then rets(v) end end
    end
    rets(body)
    -- a copy (same declarations): the function's own body may change later,
    -- when sites in it are inlined
    body = copyTree(body, 0, {})
    return { body = body, params = fn.params, bodyDecls = bodyDecls, free = free, assignsFree = assignsFree, oneValue = oneValue }
end

-- the candidates of one file: methods defined once in the main chunk, and
-- local functions never assigned
local function fileCandidates(ast, path)
    local fieldSets = {}
    for _, s in ipairs(ast.body) do
        if s.k == "FunctionStat" and s.target.k == "Index" then
            local m = s.target.key.name
            fieldSets[m] = (fieldSets[m] or 0) + 1
        end
    end
    -- names assigned as fields anywhere in the file (A.m = ... after the definition)
    local desc = aliasDescriptors(ast)
    local methods, locals = {}, {}
    for idx, s in ipairs(ast.body) do
        if s.k == "FunctionStat" and s.target.k == "Index" and s.target.dot ~= false and s.target.obj.k == "Name"
            and s.target.obj.decl and s.target.obj.decl.fs == ast.fs and fieldSets[s.target.key.name] == 1 then
            local c = analyseFn(s.func)
            if c then
                c.kind = "method"
                c.name = s.target.key.name
                c.stat = s
                c.index = idx
                c.fn = s.func
                c.path = path
                c.line = s.l
                -- usable from another file: every free name a global or an alias
                local xok = true
                for _, fr in ipairs(c.free) do
                    if fr.decl then
                        if not desc[fr.decl] then xok = false end
                    elseif not (STD_GLOBALS[fr.name] or STD_LIBS[fr.name]) then
                        xok = false
                    end
                end
                if next(c.assignsFree) then xok = false end
                c.cross = xok
                c.desc = desc
                methods[#methods + 1] = c
            end
        end
    end
    return methods, desc
end

-- P2.prepare: the candidates of every file (texts as the passes2 stages get
-- them), registry keys for those usable from other files
function P2.prepare(list)
    local ctx = P2.ctx
    if not (ctx and ctx.on and ctx.on.xinline) then return end
    XI = { byName = {}, byPath = {}, N = 0, order = {} }
    for fi, item in ipairs(list) do
        local ast = ctx.parse(ctx.lex(item.text, item.path), item.path)
        local methods = fileCandidates(ast, item.path)
        XI.byPath[item.path] = { index = fi, methods = methods }
        XI.order[item.path] = fi
        for _, c in ipairs(methods) do
            c.fileIndex = fi
            if c.cross then
                XI.N = XI.N + 1
                c.key = XI.N
            end
            XI.byName[c.name] = XI.byName[c.name] or {}
            table.insert(XI.byName[c.name], c)
        end
    end
    XI.cmath = ctx.on.cmath
    -- the registry's name: one per build (two builds loaded together keep apart)
    local h = 0
    for _, item in ipairs(list) do
        for i = 1, #item.text, 97 do h = (h * 31 + item.text:byte(i)) % 2147483647 end
    end
    XI.regName = "__xir" .. h
end

local function xinlineFile(ast, path, ctx, report)
    local taken = ctx.taken
    local function fresh(base)
        local i = 0
        local n
        repeat i = i + 1; n = "_" .. base .. i until not taken[n]
        taken[n] = true
        return n
    end
    local declId = -2000000
    local function newDecl(name, line)
        declId = declId - 1
        return { name = name, id = declId, line = line, writes = 0, reads = 0 }
    end
    local function nameNode(d, line) return { k = "Name", name = d.name, decl = d, l = line } end
    local function str(s, l) return { k = "String", raw = '"' .. s .. '"', name = s, l = l } end
    local fileFacts = XI.byPath[path]
    if not fileFacts then return 0 end
    local fileIndex = fileFacts.index

    -- this file's candidates, from this AST (the same text as prepared)
    local myMethods, desc = fileCandidates(ast, path)
    local myByName = {}
    for _, c in ipairs(myMethods) do myByName[c.name] = c end
    -- keys of the registry: by name and line of definition (the prepared copy)
    for _, c in ipairs(myMethods) do
        for _, pc in ipairs(XI.byName[c.name] or {}) do
            if pc.path == path and pc.line == c.line then c.key = pc.key end
        end
    end
    -- local functions never assigned
    local localCands = {}
    local function localCand(fn, decl)
        if decl.writes ~= 0 or decl.upWrites then return end
        local c = analyseFn(fn)
        if c then
            c.kind = "local"
            c.fn = fn
            c.decl = decl
            c.path = path
            c.sites = 0
            localCands[decl] = c
        end
    end
    ctx.walk(ast, function(node)
        if node.k == "LocalFunction" then
            localCand(node.func, node.decl)
        elseif node.k == "Local" and #node.names == #node.exprs then
            -- `local f = function(...) ... end`, f never assigned: the same
            for j, d in ipairs(node.names) do
                if node.exprs[j].k == "Function" then localCand(node.exprs[j], d) end
            end
        end
    end)

    -- this file's aliases by descriptor (the first declared)
    local aliasOf = {}
    for _, s in ipairs(ast.body) do
        if s.k == "Local" then
            for _, d in ipairs(s.names) do
                local ds = desc[d]
                if type(ds) == "string" and not aliasOf[ds] then aliasOf[ds] = d end
            end
        end
    end
    -- locals added to the main chunk (aliases, captures, the registry): within 190
    local mainAdded = 2
    local function mainRoom() return ast.fs.maxActive + mainAdded < 190 end
    local xCaptures, xCaptureList = {}, {} -- other files' candidates read from the registry at load
    local newAliases = {} -- descriptor -> decl (added at the top)
    local newAliasList = {}
    local regDecl -- the registry local, if used
    local captures = {} -- same-file candidate -> capture decl
    local count = 0

    local scope = {}
    local function resolve(name)
        for i = #scope, 1, -1 do
            local a = scope[i]
            for j = #a, 1, -1 do if a[j].name == name then return a[j] end end
        end
        return nil
    end
    local function fixedH(name, fi)
        return ctx.fixedName and ctx.fixedName(name, fi)
    end
    -- the free names of candidate c at this site: a map decl/name -> decl to
    -- use at the site (or false for "as is"), or nil if not possible
    local function freeMap(c)
        local map = {}
        local same = c.path == path
        for _, fr in ipairs(c.free) do
            if same then
                if resolve(fr.name) ~= fr.decl then return nil end
            elseif fr.decl and type(c.desc[fr.decl]) == "table" then
                map[fr.decl] = c.desc[fr.decl]
            elseif fr.decl then
                local ds = c.desc[fr.decl]
                if not ds then return nil end
                if ds:sub(1, 2) == "H." then
                    local x = ds:sub(3)
                    if not (fixedH(x, c.fileIndex) and fixedH(x, fileIndex)) then return nil end
                end
                local d = aliasOf[ds] or newAliases[ds]
                if not d then
                    -- (an H.x checked fixed above: read at this file's load, it is
                    -- already the value it keeps)
                    if (ds:sub(1, 2) == "G." or ds:sub(1, 2) == "H.") and mainRoom() then
                        mainAdded = mainAdded + 1
                        d = newDecl(fresh("xa"), 1)
                        newAliases[ds] = d
                        newAliasList[#newAliasList + 1] = { ds = ds, decl = d }
                    else
                        return nil
                    end
                end
                -- the alias must be what the name means at the site
                if resolve(d.name) ~= d and not newAliases[ds] then return nil end
                map[fr.decl] = d
            else
                if resolve(fr.name) ~= nil then return nil end
            end
        end
        return map
    end

    -- (cmath) math.abs, math.floor, math.ceil called through the global math
    -- (not shadowed) or a file-level local never assigned that holds one
    local CMATH = { abs = true, floor = true, ceil = true }
    local cmathCache = {}
    local function cmathOf(f)
        local fname
        if f.k == "Name" and f.decl and type(desc[f.decl]) == "string" and desc[f.decl]:match("^G%.math%.(%a+)$") then
            fname = desc[f.decl]:match("^G%.math%.(%a+)$")
        elseif f.k == "Index" and f.dot and f.obj.k == "Name" and not f.obj.decl and f.obj.name == "math" and resolve("math") == nil then
            fname = f.key.name
        end
        if not (fname and CMATH[fname]) then return nil end
        local key = fname .. ":" .. (f.k == "Name" and tostring(f.decl.id) or "math")
        if not cmathCache[key] then
            cmathCache[key] = { kind = "cmath", oneValue = true, name = fname, fname = fname, callee = f, path = path, free = {}, bodyDecls = {}, params = {},
                assignsFree = {}, fn = {}, sites = 0 }
        end
        return cmathCache[key]
    end

    local candsOf0
    -- the candidates for a call node (with a profile: the hot ones, hottest first)
    local function candsOf(e)
        local list, form = candsOf0(e)
        if not list or not XI_PROFILE or list[1].kind == "cmath" then return list, form end
        local hot = {}
        for _, c in ipairs(list) do
            local n = XI_PROFILE[c.path .. ":" .. tostring(c.fn.l)] or 0
            if n >= XI_HOT then hot[#hot + 1] = { c = c, n = n, i = #hot + 1 } end
        end
        if #hot == 0 then return nil end
        -- (equal counts keep the list's order: table.sort is not stable)
        table.sort(hot, function(a, b) return a.n > b.n or (a.n == b.n and a.i < b.i) end)
        local out = {}
        for i, h in ipairs(hot) do if i <= XI_CHAIN then out[i] = h.c end end
        return out, form
    end
    candsOf0 = function(e)
        if e.k == "Method" and e.form == "paren" then
            local list = {}
            local mine = myByName[e.name]
            if mine then list[#list + 1] = mine end
            for _, c in ipairs(XI.byName[e.name] or {}) do
                if c.path ~= path and c.cross and (XI_PROFILE or #list < XI_CHAIN) then list[#list + 1] = c end
            end
            if #list > 0 then return list, "method" end
        elseif e.k == "Call" and e.form == "paren" and e.f.k == "Index" and e.f.dot and e.f.obj.k == "Name" and e.f.obj.decl then
            local list = {}
            local mine = myByName[e.f.key.name]
            if mine then list[#list + 1] = mine end
            for _, c in ipairs(XI.byName[e.f.key.name] or {}) do
                if c.path ~= path and c.cross and (XI_PROFILE or #list < XI_CHAIN) then list[#list + 1] = c end
            end
            if #list > 0 then return list, "call" end
        elseif e.k == "Call" and e.form == "paren" and e.f.k == "Name" and e.f.decl and localCands[e.f.decl] then
            return { localCands[e.f.decl] }, "local"
        elseif XI.cmath and e.k == "Call" and e.form == "paren" and #e.args >= 1 and cmathOf(e.f) then
            return { cmathOf(e.f) }, "local"
        elseif e.k == "Call" and e.form == "paren" and e.f.k == "Name" and e.f.decl and type(desc[e.f.decl]) == "string"
            and desc[e.f.decl]:sub(1, 2) == "H." and ctx.hDefAt then
            -- a file-level local holding H.x, fixed when the library has loaded
            -- (the facts of `localise`): the function defined at H.x's
            -- definition, nothing else; no guard is needed
            local x = desc[e.f.decl]:sub(3)
            if fixedH(x, fileIndex) then
                local dpath, dline = ctx.hDefAt(x)
                for _, c in ipairs(XI.byName[x] or {}) do
                    if dpath and c.path == dpath and (c.fn.l == dline or c.line == dline)
                        and (c.cross or c.path == path) then
                        if c.path == path then c = myByName[x] or c end
                        return { c }, "local"
                    end
                end
            end
        end
        -- a file-level local holding a field read at load (`local pairAdd =
        -- HighsCDouble.pairAdd`): the methods of that name, under a guard on the
        -- local's value
        if e.k == "Call" and e.form == "paren" and e.f.k == "Name" and e.f.decl and type(desc[e.f.decl]) == "string" then
            local m = desc[e.f.decl]:match("%.([%a_][%w_]*)$")
            if m and not desc[e.f.decl]:match("^G%.") then
                local list = {}
                local mine = myByName[m]
                if mine then list[#list + 1] = mine end
                for _, c in ipairs(XI.byName[m] or {}) do
                    if c.path ~= path and c.cross and (XI_PROFILE or #list < XI_CHAIN) then list[#list + 1] = c end
                end
                if #list > 0 then return list, "call" end
            end
        end
        return nil
    end

    -- the site of a statement (ginline's siteOf, with candsOf)
    local function siteOf(s, curFn)
        local prefix = {}
        local found
        local function front(pieces)
            for j = #pieces, 1, -1 do table.insert(prefix, 1, pieces[j]) end
        end
        local search
        local function seq(parent, list, lastMulti)
            for i, e in ipairs(list) do
                if search(e, lastMulti and i == #list) then
                    local pieces = {}
                    for j = 1, i - 1 do pieces[j] = { node = list[j], parent = list, key = j } end
                    front(pieces)
                    return true
                end
            end
            return false
        end
        local function usable(list)
            local out = {}
            for _, c in ipairs(list) do if c.fn ~= curFn then out[#out + 1] = c end end
            return out
        end
        search = function(e, multi)
            local k = e.k
            local list, form = candsOf(e)
            -- where all values are kept, only a callee that gives exactly one
            -- value on every path, and no guard (the call in a guard's else
            -- branch could give any number)
            if list and multi and form == "local" then
                local one = {}
                for _, c in ipairs(list) do if c.oneValue then one[#one + 1] = c end end
                if #one == #list then multi = false end
            end
            if list and not multi then
                -- the receiver of a method call is evaluated first: no site in
                -- it is taken (it is hoisted as it is)
                list = usable(list)
                if #list > 0 then
                    found = { node = e, cands = list, form = form }
                    return true
                end
            end
            if k == "Binop" then
                if search(e.a, false) then return true end
                if e.op == "and" or e.op == "or" then return false end
                if search(e.b, false) then front({ { node = e.a, parent = e, key = "a" } }); return true end
                return false
            elseif k == "Unop" or k == "Paren" then return search(e.a, false)
            elseif k == "Index" then
                if search(e.obj, false) then return true end
                if e.dot then return false end
                if search(e.key, false) then front({ { node = e.obj, parent = e, key = "obj" } }); return true end
                return false
            elseif k == "Call" then
                if search(e.f, false) then return true end
                if seq(e, e.args, true) then front({ { node = e.f, parent = e, key = "f" } }); return true end
                return false
            elseif k == "Method" then
                return search(e.obj, false)
            end
            return false
        end
        local k = s.k
        -- `local a, b = f(...)`, `a, b = f(...)` (locals): all the values, to as many results
        local function multiSite(targets)
            if #s.exprs ~= 1 or #targets < 2 then return false end
            local list, form = candsOf(s.exprs[1])
            if list then list = usable(list) end
            if list and #list > 0 then
                found = { node = s.exprs[1], cands = list, form = form, multiN = #targets }
                return true
            end
            return false
        end
        if k == "Local" and multiSite(s.names) then
        elseif k == "Assign" and (function()
                -- targets: locals, or fields of locals with a literal or local key
                -- (nothing to evaluate before the values; the block walk below
                -- checks that the inlined code cannot assign those locals)
                for _, t in ipairs(s.targets) do
                    if not ((t.k == "Name" and t.decl) or (t.k == "Index" and t.obj.k == "Name" and t.obj.decl
                        and (t.dot or t.key.k == "Number" or t.key.k == "String" or (t.key.k == "Name" and t.key.decl)))) then
                        return false
                    end
                end
                return true
            end)() and multiSite(s.targets) then
        elseif k == "Local" then
            if #s.names >= #s.exprs then seq(s, s.exprs, #s.names > #s.exprs) end
        elseif k == "Assign" then
            local t = s.targets[1]
            if #s.targets == 1 and #s.exprs == 1 and ((t.k == "Name" and t.decl)
                or (t.k == "Index" and t.obj.k == "Name" and t.obj.decl
                    and (t.dot or t.key.k == "Number" or t.key.k == "String" or (t.key.k == "Name" and t.key.decl)))) then
                seq(s, s.exprs, false)
            end
        elseif k == "CallStat" then
            local list, form = candsOf(s.call)
            if list then list = usable(list) end
            if list and #list > 0 then
                found = { node = s.call, cands = list, form = form, statement = true }
            else
                search(s.call, false)
            end
        elseif k == "If" then
            search(s.conds[1], false)
        elseif k == "Return" then
            -- `return f(...)`: the body's own returns are the statement's
            -- (all their values), the call in a guard's else branch is returned
            local list, form
            if #s.exprs == 1 then list, form = candsOf(s.exprs[1]) end
            if list then list = usable(list) end
            if list and #list > 0 and list[1].kind ~= "cmath" then
                found = { node = s.exprs[1], cands = list, form = form, tailReturn = true }
            elseif #s.exprs >= 1 then
                seq(s, s.exprs, true)
            end
        end
        if not found then return nil end
        return found, prefix
    end

    local function needsHoist(e, assignsFree)
        local k = e.k
        if k == "Number" or k == "String" or k == "Nil" or k == "True" or k == "False" or k == "Function" then return false end
        if k == "Name" and e.decl then
            return e.decl.upWrites or assignsFree[e.decl] or false
        end
        return true
    end

    -- limits: upvalues added per function, locals added per function
    local parentFn = {}
    ctx.walk(ast, function(n, p, fld, depth, fn) if n.k == "Function" and n ~= ast then parentFn[n] = fn end end)
    local addedUp, addedUpDecl, addedLocals = {}, {}, {}
    local function upvalueCost(siteFn, decls)
        -- the functions from the site out to the main chunk that would gain each decl
        local gains = {}
        if not siteFn.fs then error("xinline: a function without its scope at " .. path .. ":" .. tostring(siteFn.l)) end
        for _, d in ipairs(decls) do
            local g = siteFn
            while g and g ~= ast and g.fs ~= d.fs do
                if not g.fs.upvals[d] and not (addedUpDecl[g] and addedUpDecl[g][d]) then
                    gains[g] = gains[g] or {}
                    gains[g][d] = true
                end
                g = parentFn[g]
            end
        end
        for g, ds in pairs(gains) do
            local n = 0
            for _ in pairs(ds) do n = n + 1 end
            if g.fs.nupvals + (addedUp[g] or 0) + n > 58 then return nil end
        end
        return gains
    end
    local function commitUp(gains)
        for g, ds in pairs(gains) do
            addedUpDecl[g] = addedUpDecl[g] or {}
            for d in pairs(ds) do
                addedUpDecl[g][d] = true
                addedUp[g] = (addedUp[g] or 0) + 1
            end
        end
    end
    local function bodyLocals(c)
        local n = 0
        for _ in pairs(c.bodyDecls) do n = n + 1 end
        return n
    end

    local function expand(list, i, s, site, prefix, curFn)
        local l = s.l
        -- (cmath: only where the value is used)
        if site.cands[1].kind == "cmath" and site.statement then return nil end
        -- a last argument that gives several values cannot go to a local
        if site.form ~= "local" then
            local last = site.node.args[#site.node.args]
            if last and (last.k == "Call" or last.k == "Method" or last.k == "Vararg") then return nil end
        end
        -- the decls the inserted code reads from outside: captures, registry, aliases
        local maps, outer = {}, {}
        local chain = {}
        for _, c in ipairs(site.cands) do
            local map = freeMap(c)
            if map then
                chain[#chain + 1] = c
                maps[c] = map
            end
        end
        if #chain == 0 then return nil end
        -- the guard's comparands
        local comparands = {}
        for _, c in ipairs(chain) do
            if c.kind == "method" then
                if c.path == path then
                    if not captures[c] then
                        if not mainRoom() then return nil end
                        mainAdded = mainAdded + 1
                        local d = newDecl("_p2c_" .. c.name, 1)
                        while taken[d.name] do d.name = "_" .. d.name end
                        taken[d.name] = true
                        captures[c] = d
                    end
                    comparands[c] = function() return nameNode(captures[c], l) end
                    outer[#outer + 1] = captures[c]
                elseif c.fileIndex < fileIndex and (xCaptures[c] or mainRoom()) then
                    -- defined in a file that loads before this one: its registry
                    -- entry is already the function when this file loads, and is
                    -- read once, into a file-level local
                    regDecl = regDecl or newDecl(fresh("xir"), 1)
                    if not xCaptures[c] then
                        mainAdded = mainAdded + 1
                        xCaptures[c] = newDecl(fresh("xc"), 1)
                        xCaptureList[#xCaptureList + 1] = c
                    end
                    comparands[c] = function() return nameNode(xCaptures[c], l) end
                    outer[#outer + 1] = xCaptures[c]
                else
                    regDecl = regDecl or newDecl(fresh("xir"), 1)
                    comparands[c] = function()
                        return { k = "Index", obj = nameNode(regDecl, l), key = { k = "Number", raw = tostring(c.key), l = l }, dot = false, l = l, keyLine = l }
                    end
                    outer[#outer + 1] = regDecl
                end
            end
            for _, d in pairs(maps[c]) do if not d.literal then outer[#outer + 1] = d end end
            if c.path == path then
                for _, fr in ipairs(c.free) do if fr.decl then outer[#outer + 1] = fr.decl end end
            end
        end
        local dbg = os.getenv("XI_DEBUG")
        dbg = dbg and site.cands[1].name == dbg
        local gains = upvalueCost(curFn, outer)
        if not gains then if dbg then print("xinline debug: upvalues at " .. path .. ":" .. l) end return nil end
        -- locals: hoisted operands, _r, _m and the largest body with its params
        local extra = 0
        for _, c in ipairs(chain) do extra = math.max(extra, bodyLocals(c) + #c.params) end
        local persistent = #prefix + 2 + (site.multiN or 1)
        if curFn.fs.maxActive + (addedLocals[curFn] or 0) + persistent + extra + 4 > 180 then
            if dbg then print("xinline debug: locals at " .. path .. ":" .. l) end
            return nil
        end
        if dbg then print("xinline debug: inlined at " .. path .. ":" .. l) end
        addedLocals[curFn] = (addedLocals[curFn] or 0) + persistent
        commitUp(gains)

        local assignsFree = {}
        for _, c in ipairs(chain) do for k in pairs(c.assignsFree) do assignsFree[k] = true end end
        local out = {}
        for _, p in ipairs(prefix) do
            if needsHoist(p.node, assignsFree) then
                local d = newDecl(fresh("t"), l)
                out[#out + 1] = { k = "Local", names = { d }, exprs = { p.node }, l = l, eqLine = l }
                p.parent[p.key] = nameNode(d, l)
            end
        end
        local call = site.node
        -- a method's receiver: a local (or upvalue never assigned in the
        -- arguments' reach) or hoisted
        local recv
        if site.form == "method" then
            local o = call.obj
            if o.k == "Name" and o.decl and not needsHoist(o, assignsFree) then
                recv = o.decl
            else
                recv = newDecl(fresh("o"), l)
                out[#out + 1] = { k = "Local", names = { recv }, exprs = { o }, l = l, eqLine = l }
            end
        end
        -- the results: one, or as many as the statement takes (multiN)
        local rDecls
        if not site.statement and not site.tailReturn then
            rDecls = {}
            for j = 1, site.multiN or 1 do rDecls[j] = newDecl(fresh("r"), l) end
            out[#out + 1] = { k = "Local", names = rDecls, exprs = {}, l = l }
        end
        local function rNames()
            local t = {}
            for j, d in ipairs(rDecls) do t[j] = nameNode(d, l) end
            return t
        end
        local mDecl
        local lookup
        if site.form == "method" then
            mDecl = newDecl(fresh("m"), l)
            lookup = { k = "Index", obj = nameNode(recv, l), key = str(call.name, l), dot = true, l = l, keyLine = l }
        elseif site.form == "call" then
            mDecl = newDecl(fresh("m"), l)
            lookup = copyTree(call.f, l, {})
        end
        -- the arguments: used as they are where each is a literal or a local
        -- nothing can assign; otherwise evaluated once into locals right after
        -- the lookup, where the call evaluates them (with a guard, the body
        -- and the call each need them)
        local argDecls
        if site.form ~= "local" then
            local simple = true
            for _, x in ipairs(call.args) do if x.k == "Function" or needsHoist(x, assignsFree) then simple = false end end
            if not simple then
                argDecls = {}
                for j = 1, #call.args do argDecls[j] = newDecl(fresh("a"), l) end
            end
        end
        local function argList()
            local a = {}
            if site.form == "method" then a[1] = nameNode(recv, l) end
            for j, x in ipairs(call.args) do
                if argDecls then a[#a + 1] = nameNode(argDecls[j], l)
                elseif site.form == "local" then a[#a + 1] = x -- (used once: the call is gone)
                else a[#a + 1] = copyTree(x, l, {}) end
            end
            return a
        end
        local function inlined(c)
            if c.kind == "cmath" then
                -- the argument once into a local, the function written out on it
                -- (see CMATH_TEXT), the C function itself where that gives NaN
                local xDecl = newDecl(fresh("x"), l)
                local names = { xDecl }
                for j = 2, #call.args do names[j] = newDecl(fresh("x"), l) end
                local stats = { { k = "Local", names = names, exprs = argList(), l = l, eqLine = l } }
                local snippet = ctx.parse(ctx.lex(CMATH_TEXT[c.fname], "(cmath)"), "(cmath)")
                local locals = {}
                local function sub(n)
                    if type(n) ~= "table" then return n end
                    if isDecl(n) then
                        locals[n] = locals[n] or newDecl(fresh("x"), l)
                        return locals[n]
                    end
                    if n.k == "Name" and not n.decl then
                        if n.name == "XX" then return nameNode(xDecl, l) end
                        if n.name == "RR" then return nameNode(rDecls[1], l) end
                        if n.name == "FF" then return copyTree(c.callee, l, {}) end
                    end
                    local out = {}
                    for key, v in opairs(n) do
                        if key == "fs" then
                        elseif LINE_FIELDS[key] and type(v) == "number" then out[key] = l
                        elseif (key == "lines" or key == "elseifLines") and type(v) == "table" then
                            local t = {}
                            for j in pairs(v) do t[j] = l end
                            out[key] = t
                        else out[key] = sub(v) end
                    end
                    if out.k == "Name" and n.decl then out.name = locals[n.decl].name; out.decl = locals[n.decl] end
                    return out
                end
                for _, st in ipairs(snippet.body) do stats[#stats + 1] = sub(st) end
                return stats
            end
            local map = {}
            for d in opairs(c.bodyDecls) do map[d] = newDecl(fresh("i"), l) end
            for from, to in pairs(maps[c]) do map[from] = to end
            local pNames = {}
            for _, p in ipairs(c.params) do pNames[#pNames + 1] = map[p] end
            local pExprs = argList()
            local inl = {}
            if #pNames > 0 then
                inl[1] = { k = "Local", names = pNames, exprs = pExprs, l = l, eqLine = l }
            elseif #pExprs > 0 then
                inl[1] = { k = "Local", names = { newDecl(fresh("i"), l) }, exprs = pExprs, l = l, eqLine = l }
            end
            local body = copyTree(c.body, l, map)
            if site.tailReturn then
                -- the returns are the statement's own; falling off the end
                -- returns nothing, as the call would
                if not endsInReturnP2(body) then body[#body + 1] = { k = "Return", exprs = {}, l = l } end
                for _, st in ipairs(body) do inl[#inl + 1] = st end
                return inl
            end
            local function convert(block)
                local last = block[#block]
                if not last then return end
                if last.k == "Return" then
                    -- every value is computed, as many as wanted are kept
                    -- (missing ones nil), as the call's results would be
                    if #last.exprs == 0 then
                        block[#block] = nil
                    elseif rDecls then
                        block[#block] = { k = "Assign", targets = rNames(), exprs = last.exprs, l = l, eqLine = l }
                    else
                        block[#block] = { k = "Local", names = { newDecl(fresh("i"), l) }, exprs = last.exprs, l = l, eqLine = l }
                    end
                elseif last.k == "If" then
                    for _, b in ipairs(last.blocks) do convert(b) end
                    if last.elseBlock then convert(last.elseBlock) end
                end
            end
            convert(body)
            for _, st in ipairs(body) do inl[#inl + 1] = st end
            return inl
        end
        if site.form == "local" then
            -- no guard: the local function is the one called
            out[#out + 1] = { k = "Do", body = inlined(chain[1]), l = l, endLine = l }
            chain[1].sites = (chain[1].sites or 0) + 1
        else
            local conds, blocks = {}, {}
            for _, c in ipairs(chain) do
                conds[#conds + 1] = { k = "Binop", op = "==", a = nameNode(mDecl, l), b = comparands[c](), l = l, opLine = l }
                blocks[#blocks + 1] = inlined(c)
                c.sites = (c.sites or 0) + 1
            end
            local callNode
            if site.form == "method" then
                callNode = { k = "Call", f = nameNode(mDecl, l), args = argList(), form = "paren", l = l, argLine = l, endLine = l }
            else
                callNode = { k = "Call", f = nameNode(mDecl, l), args = argList(), form = "paren", l = l, argLine = l, endLine = l }
            end
            local elseBlock
            if site.tailReturn then
                elseBlock = { { k = "Return", exprs = { callNode }, l = l } }
            elseif rDecls then
                elseBlock = { { k = "Assign", targets = rNames(), exprs = { callNode }, l = l, eqLine = l } }
            else
                elseBlock = { { k = "CallStat", call = callNode, l = l } }
            end
            local lines = {}
            for j = 1, #conds do lines[j] = l end
            local ifs = { k = "If", conds = conds, blocks = blocks, elseBlock = elseBlock, l = l, lines = lines, elseifLines = lines, elseLine = l, endLine = l }
            local doBody = { { k = "Local", names = { mDecl }, exprs = { lookup }, l = l, eqLine = l } }
            if argDecls and #argDecls > 0 then
                doBody[#doBody + 1] = { k = "Local", names = argDecls, exprs = call.args, l = l, eqLine = l }
            end
            doBody[#doBody + 1] = ifs
            out[#out + 1] = { k = "Do", body = doBody, l = l, endLine = l }
        end
        if site.statement or site.tailReturn then
            table.remove(list, i)
        elseif site.multiN then
            s.exprs = rNames()
        else
            local replaced = false
            local function swap(node)
                if replaced or type(node) ~= "table" then return end
                for key, v in pairs(node) do
                    if v == call then node[key] = nameNode(rDecls[1], l); replaced = true; return end
                    if type(v) == "table" and key ~= "fs" and not isDecl(v) then swap(v) end
                    if replaced then return end
                end
            end
            swap(s)
            if not replaced then error("xinline: lost the call") end
        end
        -- the scaffolding is never inlined into again; the statements of the
        -- inlined bodies may be, down to XI_DEPTH levels
        local depth = (s.p2Depth or 0) + 1
        local function markBody(stats)
            for _, st in ipairs(stats) do
                st.p2Depth = depth
                if st.body then markBody(st.body) end
                if st.blocks then for _, b in ipairs(st.blocks) do markBody(b) end end
                if st.elseBlock then markBody(st.elseBlock) end
            end
        end
        for _, st in ipairs(out) do
            st.p2Inlined = true
            if st.k == "Do" then
                for _, x in ipairs(st.body) do
                    if x.k == "If" and mDecl and x.conds[1].a and x.conds[1].a.decl == mDecl then
                        x.p2Inlined = true
                        for _, b in ipairs(x.blocks) do markBody(b) end
                        for _, y in ipairs(x.elseBlock) do y.p2Inlined = true end
                    elseif chain[1].kind == "cmath" then
                        -- the written-out function is not inlined into again
                        -- (its argument's local may be: it is the call's argument)
                        if x == st.body[1] then markBody({ x }) else
                            local function all(n)
                                if type(n) ~= "table" or isDecl(n) then return end
                                if n.k then n.p2Inlined = true end
                                for key, v in pairs(n) do if key ~= "fs" then all(v) end end
                            end
                            all(x)
                        end
                    elseif site.form == "local" then
                        markBody({ x })
                    else
                        x.p2Inlined = true
                    end
                end
            end
        end
        for j = #out, 1, -1 do table.insert(list, i, out[j]) end
        count = count + 1
        if chain[1].kind == "cmath" then
            report("cmath: math." .. chain[1].fname .. " written out", 1)
        else
            report("xinline: " .. (site.form == "local" and "local function" or "method or field function") .. " calls inlined", 1)
        end
        if #chain > 1 then report("xinline: sites with a chain of guards", 1) end
        return #out
    end

    local block
    local function funcWalk(fn)
        scope[#scope + 1] = {}
        for _, p in ipairs(fn.params) do scope[#scope][#scope[#scope] + 1] = p end
        block(fn.body, fn)
        scope[#scope] = nil
    end
    local function exprFns(e, fn)
        if type(e) ~= "table" then return end
        if e.k == "Function" then funcWalk(e); return end
        for key, v in opairs(e) do
            if type(v) == "table" and key ~= "fs" and not isDecl(v) then exprFns(v, fn) end
        end
    end
    -- does e contain a call that has candidates (not inside a function)?
    local function hasCand(e)
        local found = false
        local function w(n)
            if found or type(n) ~= "table" or isDecl(n) then return end
            if n.k == "Function" then return end
            if (n.k == "Call" or n.k == "Method") and candsOf(n) then found = true; return end
            for key, v in pairs(n) do if key ~= "fs" then w(v) end end
        end
        w(e)
        return found
    end
    -- `if a then A elseif b then B ... end` is `if a then A else if b then B ...
    -- end end`: split there when b has a site, so that b is the first
    -- condition of an if of its own (the else and the if on the elseif's line,
    -- the second end on the end's line)
    local function splitElseif(s)
        if s.k ~= "If" or #s.conds < 2 or s.p2Inlined then return end
        for j = 2, #s.conds do
            if hasCand(s.conds[j]) then
                local inner = { k = "If", conds = {}, blocks = {}, lines = {}, elseifLines = {}, elseBlock = s.elseBlock,
                    elseLine = s.elseLine, endLine = s.endLine, l = s.elseifLines[j], p2Depth = s.p2Depth }
                for jj = j, #s.conds do
                    inner.conds[#inner.conds + 1] = s.conds[jj]
                    inner.blocks[#inner.blocks + 1] = s.blocks[jj]
                    inner.lines[#inner.lines + 1] = s.lines[jj]
                    inner.elseifLines[#inner.elseifLines + 1] = s.elseifLines[jj]
                end
                for jj = #s.conds, j, -1 do
                    s.conds[jj] = nil; s.blocks[jj] = nil; s.lines[jj] = nil; s.elseifLines[jj] = nil
                end
                s.elseBlock = { inner }
                s.elseLine = inner.l
                return
            end
        end
    end
    block = function(list, fn, extra)
        scope[#scope + 1] = {}
        if extra then for _, d in ipairs(extra) do scope[#scope][#scope[#scope] + 1] = d end end
        local i = 1
        local guardN = 0
        while i <= #list do
            local s = list[i]
            local done = false
            if not fn.isMain and not s.p2Inlined and (s.p2Depth or 0) < XI_DEPTH and guardN < 50 then
                splitElseif(s)
                -- `while c do B end` is `while true do if not (c) then break end B end`:
                -- c then has its site in the first condition of an if
                -- (all on one line: the tokens keep their lines)
                if s.k == "While" and (s.doLine or s.l) == s.l and select(2, lineSpan(s.cond)) == s.l and hasCand(s.cond) then
                    local dl = s.doLine or s.l
                    local test = { k = "If", conds = { { k = "Unop", op = "not", l = s.l, a = { k = "Paren", a = s.cond, l = s.l, endLine = dl } } },
                        blocks = { { { k = "Break", l = dl } } }, lines = { dl }, elseifLines = {}, endLine = dl, l = s.l, p2Depth = s.p2Depth }
                    s.cond = { k = "True", l = s.l }
                    table.insert(s.body, 1, test)
                end
            end
            if not fn.isMain and not s.p2Inlined and (s.p2Depth or 0) < XI_DEPTH and guardN < 50 then
                local site, prefix = siteOf(s, fn)
                if site and s.k == "Assign" then
                    local af = {}
                    for _, c in ipairs(site.cands) do for k in pairs(c.assignsFree) do af[k] = true end end
                    local function changes(d) return d and (d.upWrites or af[d]) end
                    for _, t in ipairs(s.targets) do
                        if t.k == "Index" and (changes(t.obj.decl) or (not t.dot and t.key.k == "Name" and changes(t.key.decl))) then site = nil end
                    end
                end
                if site then
                    local n = expand(list, i, s, site, prefix, fn)
                    if n then
                        guardN = guardN + 1
                        for j = i, i + n - 1 do list[j].p2Inlined = true end
                        done = true
                    else
                        -- not here: the statement is walked as it is
                        s.p2Inlined = true
                    end
                end
            end
            if not done then
                s = list[i]
                local k = s.k
                if k == "Local" then
                    for _, e in ipairs(s.exprs) do exprFns(e, fn) end
                    for _, d in ipairs(s.names) do scope[#scope][#scope[#scope] + 1] = d end
                elseif k == "LocalFunction" then
                    scope[#scope][#scope[#scope] + 1] = s.decl
                    funcWalk(s.func)
                elseif k == "FunctionStat" then funcWalk(s.func)
                elseif k == "Do" then block(s.body, fn)
                elseif k == "While" then exprFns(s.cond, fn); block(s.body, fn)
                elseif k == "Repeat" then block(s.body, fn); exprFns(s.cond, fn)
                elseif k == "If" then
                    for j, cnd in ipairs(s.conds) do exprFns(cnd, fn); block(s.blocks[j], fn) end
                    if s.elseBlock then block(s.elseBlock, fn) end
                elseif k == "NumFor" then
                    exprFns(s.start, fn); exprFns(s.limit, fn); if s.step then exprFns(s.step, fn) end
                    block(s.body, fn, { s.var })
                elseif k == "GenFor" then
                    for _, e in ipairs(s.exprs) do exprFns(e, fn) end
                    block(s.body, fn, s.vars)
                else
                    exprFns(s, fn)
                end
                i = i + 1
            end
        end
        scope[#scope] = nil
    end
    funcWalk(ast)

    -- registrations of this file's methods usable elsewhere, and the
    -- captures of the ones inlined here: right after each definition
    local regs = {}
    for _, c in ipairs(myMethods) do if c.key then regs[#regs + 1] = c end end
    local capList = {}
    for c, d in pairs(captures) do capList[#capList + 1] = { c = c, d = d } end
    if count == 0 and #regs == 0 then return 0 end
    if #regs > 0 then regDecl = regDecl or newDecl(fresh("xir"), 1) end
    local after = {} -- stat -> list of statements to insert after it
    for _, c in ipairs(regs) do
        after[c.stat] = after[c.stat] or {}
        local s = c.stat
        local l = s.func.endLine or s.l
        local read = { k = "Index", obj = copyTree(s.target.obj, l, {}), key = str(s.target.key.name, l), dot = true, l = l, keyLine = l }
        table.insert(after[s], { k = "Assign", targets = { { k = "Index", obj = nameNode(regDecl, l), key = { k = "Number", raw = tostring(c.key), l = l }, dot = false, l = l, keyLine = l } },
            exprs = { read }, l = l, eqLine = l })
    end
    for _, cd in ipairs(capList) do
        local s = cd.c.stat
        local l = s.func.endLine or s.l
        after[s] = after[s] or {}
        local read = { k = "Index", obj = copyTree(s.target.obj, l, {}), key = str(s.target.key.name, l), dot = true, l = l, keyLine = l }
        table.insert(after[s], { k = "Assign", targets = { nameNode(cd.d, l) }, exprs = { read }, l = l, eqLine = l })
    end
    local newBody = {}
    for _, s in ipairs(ast.body) do
        newBody[#newBody + 1] = s
        if after[s] then for _, x in ipairs(after[s]) do newBody[#newBody + 1] = x end end
    end
    -- the top: captures (fresh tables until set), the registry, new aliases
    local top = {}
    if #capList > 0 then
        table.sort(capList, function(a, b) return a.d.name < b.d.name end)
        local names, exprs = {}, {}
        for _, cd in ipairs(capList) do names[#names + 1] = cd.d; exprs[#exprs + 1] = { k = "Table", items = {}, l = 1, endLine = 1 } end
        top[#top + 1] = { k = "Local", names = names, exprs = exprs, l = 1, eqLine = 1 }
    end
    if regDecl then
        -- local __xir = LibILP.highs.NAME
        -- if not __xir then __xir = {} for i = 1, N do __xir[i] = __xir end LibILP.highs.NAME = __xir end
        local text = ("local %s = LibILP.highs.%s if not %s then %s = {} for i = 1, %d do %s[i] = %s end LibILP.highs.%s = %s end")
            :format(regDecl.name, XI.regName, regDecl.name, regDecl.name, XI.N, regDecl.name, regDecl.name, XI.regName, regDecl.name)
        local snippet = ctx.parse(ctx.lex(text, "(xinline)"), "(xinline)")
        for _, st in ipairs(snippet.body) do top[#top + 1] = copyTree(st, 1, { [snippet.body[1].names[1]] = regDecl }) end
        -- local _xc1, _xc2 = __xir[k1], __xir[k2] (other files' functions, registered already)
        if #xCaptureList > 0 then
            local names, exprs = {}, {}
            for _, c in ipairs(xCaptureList) do
                names[#names + 1] = xCaptures[c]
                exprs[#exprs + 1] = { k = "Index", obj = nameNode(regDecl, 1), key = { k = "Number", raw = tostring(c.key), l = 1 }, dot = false, l = 1, keyLine = 1 }
            end
            top[#top + 1] = { k = "Local", names = names, exprs = exprs, l = 1, eqLine = 1 }
        end
    end
    if #newAliasList > 0 then
        local names, exprs = {}, {}
        for _, a in ipairs(newAliasList) do
            names[#names + 1] = a.decl
            local parts = {}
            for w in a.ds:sub(3):gmatch("[^.]+") do parts[#parts + 1] = w end
            local e
            if a.ds:sub(1, 2) == "H." then
                -- LibILP.highs.x
                e = { k = "Index", obj = { k = "Index", obj = { k = "Name", name = "LibILP", l = 1 }, key = str("highs", 1), dot = true, l = 1, keyLine = 1 },
                    key = str(parts[1], 1), dot = true, l = 1, keyLine = 1 }
            else
                e = { k = "Name", name = parts[1], l = 1 }
                if parts[2] then e = { k = "Index", obj = e, key = str(parts[2], 1), dot = true, l = 1, keyLine = 1 } end
            end
            exprs[#exprs + 1] = e
        end
        top[#top + 1] = { k = "Local", names = names, exprs = exprs, l = 1, eqLine = 1 }
    end
    for j = #top, 1, -1 do table.insert(newBody, 1, top[j]) end
    ast.body = newBody
    if #regs > 0 then report("xinline: methods registered for other files", #regs) end
    return count + #regs
end

---------------------------------------------------------------------------
-- Entry point: the text of one file in, the text out
---------------------------------------------------------------------------
-- ctx: lex, parse, printAst (build.lua's), strip (bool), on (set of pass
-- names), bump(path, what, n)
function P2.transformText(text, path, ctx)
    local on = ctx.on
    local taken = {}
    for w in text:gmatch("[%a_][%w_]*") do taken[w] = true end
    local cur = text
    -- a stage's result is kept only if it compiles (the Lua 5.1 limits: 200
    -- locals, 60 upvalues); its counts are reported only then
    local function stage(name, run)
        local pending = {}
        local function report(what, n) if n and n > 0 then pending[#pending + 1] = { what, n } end end
        local ast = ctx.parse(ctx.lex(cur, path), path)
        local n, ast2 = run(ast, report)
        if n == 0 then return end
        local out = ctx.printAst(ast2 or ast, ctx.strip)
        local chunk, problem = loadstring(out, "=" .. path)
        if not chunk then
            ctx.bump(path, name .. ": file left as it was (" .. tostring(problem):gsub("^.-:%d+: ", "") .. ")", 1)
            return
        end
        for _, p in ipairs(pending) do ctx.bump(path, p[1], p[2]) end
        cur = out
    end
    if on.xinline and XI then
        stage("xinline", function(ast, report)
            return xinlineFile(ast, path, { taken = taken, walk = ctx.walk, parse = ctx.parse, lex = ctx.lex, fixedName = ctx.fixedName,
                hDefAt = ctx.hDefAt }, report)
        end)
    elseif on.ginline then
        stage("ginline", function(ast, report) return ginlineFile(ast, { taken = taken, walk = ctx.walk }, report) end)
    end
    if on.cse or on.fwd then
        stage("cse/fwd", function(ast, report)
            -- twice: a read whose table was itself a repeated read (a.b.c)
            local total = 0
            for round = 1, 2 do
                if round > 1 then ast = ctx.parse(ctx.lex(ctx.printAst(ast, ctx.strip), path), path) end
                local c = cseFile(ast, { taken = taken, walk = ctx.walk }, on, report)
                total = total + c
                if c == 0 then break end
            end
            return total, ast
        end)
    end
    return cur
end

-- Called by tools/build.lua: list is true (all passes) or a comma-separated
-- list ("audit" prints the metamethod lines found); returns the function
-- text, path -> text, or nil when nothing is to be done
function P2.setup(list, ctx)
    local on = {}
    if list == true or list == "" then
        for _, p in ipairs(P2.ALL) do on[p] = true end
    else
        for w in tostring(list):gmatch("[^,]+") do
            -- xinline's limits: xmax=N statements, xdepth=N levels, xchain=N guards
            local key, v = w:match("^(x%a+)=(%d+)$")
            if key == "xmax" then XI_MAX = tonumber(v)
            elseif key == "xdepth" then XI_DEPTH = tonumber(v)
            elseif key == "xchain" then XI_CHAIN = tonumber(v)
            elseif key == "xhot" then XI_HOT = tonumber(v)
            elseif w:match("^xprofile=") then
                -- dumps of tools/gamecost.lua (a+b+c): only functions called at
                -- least XI_HOT times in them are inlined, the most called first
                XI_PROFILE = {}
                for p in w:sub(10):gmatch("[^+]+") do
                    for line in io.lines(p) do
                        local src, ln, n = line:match("^L @(%S-):(%d+) (%d+)")
                        if src then
                            local rel = src:match("(src/.*)$") or src:match("([^/]+%.lua)$") or src
                            local k = rel .. ":" .. ln
                            XI_PROFILE[k] = (XI_PROFILE[k] or 0) + tonumber(n)
                        end
                    end
                end
            else on[w] = true end
        end
    end
    local paths = { "LibILP.lua" }
    for _, pat in ipairs({ "src -name '*.lua'", "tests -maxdepth 1 -name '*.lua'", "tests/ported -name '*.lua'", "tests/oracle -name '*.lua'" }) do
        local p = io.popen("find " .. pat .. " 2>/dev/null")
        for path in p:lines() do paths[#paths + 1] = path end
        p:close()
    end
    table.sort(paths)
    local ok, diff, now = P2.auditOk(paths, ctx.readFile)
    if on.audit then
        for _, l in ipairs(now) do print(format("    %q,", l)) end
    end
    if (on.cse or on.fwd or on.ginline or on.xinline) and not ok then
        print("passes2: the metamethod definitions differ from the audited ones; passes2 is off:")
        for _, l in ipairs(diff) do print("  " .. l) end
        on.cse, on.fwd, on.ginline, on.xinline = false, false, false, false
    end
    if not (on.cse or on.fwd or on.ginline or on.xinline) then return nil end
    ctx.on = on
    P2.ctx = ctx
    return function(text, path) return P2.transformText(text, path, ctx) end
end

return P2
