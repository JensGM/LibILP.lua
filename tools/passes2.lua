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
P2.ALL = { "ginline", "cse", "fwd" }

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
    "src/util/HighsCDouble.lua: HighsCDouble.__unm = function(a) return new(-a.hi, -a.lo) end",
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
                for key, v in pairs(node) do
                    if key ~= "fs" then scanAny(v) end
                end
            end
            -- nodes, and lists of nodes or of lists (blocks of an if)
            scanAny = function(v)
                if type(v) ~= "table" or isDecl(v) then return end
                if v.k then scan(v) else for key, x in pairs(v) do if key ~= "fs" then scanAny(x) end end end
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
        for d in pairs(c.bodyDecls) do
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
        for key, v in pairs(e) do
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
    for name, c in pairs(cands) do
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
    if on.ginline then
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
        for w in tostring(list):gmatch("[^,]+") do on[w] = true end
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
    if (on.cse or on.fwd or on.ginline) and not ok then
        print("passes2: the metamethod definitions differ from the audited ones; passes2 is off:")
        for _, l in ipairs(diff) do print("  " .. l) end
        on.cse, on.fwd, on.ginline = false, false, false
    end
    if not (on.cse or on.fwd or on.ginline) then return nil end
    ctx.on = on
    return function(text, path) return P2.transformText(text, path, ctx) end
end

return P2
