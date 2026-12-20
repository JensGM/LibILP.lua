-- Builds the shipped form of LibILP from the source: reads the files of
-- LibILP.toc from src/ (and LibILP.lua), applies mechanical,
-- behaviour-preserving transformations, and writes the result to a build
-- directory with a LibILP.toc beside it, so that the addon (or the tests,
-- with LIBILP_BUILD=build) can be loaded from there. From the addon folder:
--
--   lua-5.1 tools/build.lua [options]          (or luajit tools/build.lua)
--
-- Options:
--   --out DIR        output directory (default build)
--   --only LIST      comma-separated transformations to apply (default: all)
--   --skip LIST      transformations not to apply
--   --report         print what each transformation did, per file
--   --verify         also prove the printer: every file is printed back with
--                    no transformation, and its compiled form (string.dump,
--                    with line numbers) must equal that of the source
--
-- The output is reproducible: the same source and options give the same
-- bytes on every run and under LuaJIT and Lua 5.1 alike (no transformation
-- depends on the order of pairs, the clock or table addresses; passes2.lua
-- walks with opairs where order counts). `make` writes target/, the folder
-- the game loads, with this tool; tools/reprocheck.sh builds twice with each
-- interpreter and compares (run it after a change to build.lua or
-- passes2.lua):
--
--   tools/reprocheck.sh                     (the passes `make` uses)
--
-- Transformations (names for --only/--skip):
--   strip     comments and indentation are dropped; every token stays on
--             its line, so line numbers in errors and profiles are those
--             of src/ (blank lines cost nothing at run time)
--   localise  H.x read in a function body becomes a file-level local, read
--             once when the file loads, where x is fixed after load: set by
--             exactly one file that loads earlier, never changed afterwards
--             while the library loads (observed by loading it), and never
--             written by code that runs after load (no `H.x =` inside a
--             function of src/ or LibILP.lua, nor in tests/: test stand-ins
--             and host hooks such as H.tick, H.readFile are written there),
--             with no runtime write to H through a computed key
--   fold      H.x and H.Enum.k (and E.k for a local E = H.Enum) that are
--             numbers fixed after load become literals; an enum table is
--             folded only if no field of that name is ever written through
--             it and it is never handed to code as a value after load
--   inline    calls of H.isnan, H.stdmax, H.stdmin (directly or through a
--             local alias) whose arguments are local names or number
--             literals become the functions' own NaN-safe expressions, with
--             the same comparisons in the same order; statement calls of
--             H.vecPush(v, x) with v and x local names or literals become
--             the function's two statements. Each body is checked against
--             the text of the function in src/util/HighsVec.lua: a changed
--             helper is not inlined
--
-- Limits of Lua 5.1 are respected: a file-level local is added only while
-- the main chunk stays at or below 180 active locals, and a function that
-- would get more than 60 upvalues keeps the H.x form for the names it
-- uses least.
--
--   --checked        write a build (default directory build-checked) in which
--                    every type annotation (below) is asserted where it is
--                    claimed: each annotated parameter at the function's
--                    entry, each annotated local after its declaration and
--                    after every assignment to it, each annotated return value
--                    at every return; a false claim raises an error naming
--                    the site, the value and its type
--   --guards         list the type guards cdscalar still writes on parameters
--                    (where an annotation would remove one)
--
-- Type annotations. The source may state facts about values that the tool
-- cannot prove from the Lua alone (a value could be a table with arithmetic
-- metamethods: HighsCDouble, Interface.lua's expressions, the QP vectors).
-- They are LuaLS/EmmyLua comments, so editors read them too, and they count
-- only in the comment block directly above a `function` statement (a
-- `function a.b:c(...)` or a `local function f(...)`) or a `local`
-- declaration:
--
--   ---@param coef number          the parameter coef
--   ---@return HighsCDouble         the first return value (one line each)
--   ---@return integer numinfs      a later one, named after the C++ out-parameter
--   ---@type number                 the local(s) declared below: `---@type A, B`
--
-- The types:
--   number        a Lua number (a C++ double, HighsInt or other scalar passed by
--                 value or by const reference): never a table, never nil
--   integer       a number with an integral value (treated as number for now)
--   boolean, string, table, function   the Lua type
--   HighsCDouble, HighsLp, HVector, ...  a table of that class: its metatable is
--                 the class table H.<name> (or derives from it through
--                 __index); for HighsCDouble exactly H.HighsCDouble
--   T[]           (a local only) a vector whose elements, where the build reads
--                 them, are T
--   T?            T or nil (the build then uses nothing of the claim)
--
-- The tool trusts a claim (`number` and `HighsCDouble` unlock the
-- transformations of cdscalar) and checks it against HiGHS's C++ declaration
-- of the function it sits on (tools/cxxsigs.out.lua, made by
-- tools/cxxfacts.lua; for a `---@type` on `local x = self.member`, the
-- member's declared type): the build fails on a contradiction (a `number`
-- claim on a parameter C++ declares HighsCDouble, a class, a pointer, a
-- non-const reference or bool; a class claim on another type), and where no
-- C++ declaration is found it warns and trusts. `--checked` checks the claims
-- at run time.

local format, byte, sub, find = string.format, string.byte, string.sub, string.find
local concat = table.concat

---------------------------------------------------------------------------
-- Arguments
---------------------------------------------------------------------------
local ALL = { "strip", "localise", "fold", "inline", "devirt", "hoist", "inlinefn", "cdscalar", "lambda" }
local opts = { out = "build", report = false, verify = false, on = {} }
for _, t in ipairs(ALL) do opts.on[t] = true end
do
    local i = 1
    while arg and arg[i] do
        local a = arg[i]
        if a == "--out" then i = i + 1; opts.out = arg[i]
        elseif a == "--only" then
            i = i + 1
            for _, t in ipairs(ALL) do opts.on[t] = false end
            for t in arg[i]:gmatch("[^,]+") do opts.on[t] = true end
        elseif a == "--skip" then
            i = i + 1
            for t in arg[i]:gmatch("[^,]+") do opts.on[t] = false end
        elseif a == "--report" then opts.report = true
        elseif a == "--verify" then opts.verify = true
        elseif a == "--members" then opts.members = true
        elseif a == "--cd-fingerprint" then opts.cdFingerprint = true
        elseif a == "--checked" then opts.checked = true
        elseif a == "--guards" then opts.guards = true
        elseif a:find("^%-%-passes2") then opts.passes2 = a:match("^%-%-passes2=(.*)$") or true -- tools/passes2.lua
        else error("unknown argument " .. a) end
        if a == "--out" then opts.outGiven = true end
        i = i + 1
    end
end
if opts.checked and not opts.outGiven then opts.out = "build-checked" end
opts.out = opts.out:gsub("/+$", "")

local function readFile(path)
    local f = io.open(path, "rb")
    if not f then return nil end
    local t = f:read("*a")
    f:close()
    return t
end
local function writeFile(path, text)
    local f = assert(io.open(path, "wb"))
    f:write(text)
    f:close()
end

---------------------------------------------------------------------------
-- Lexer (Lua 5.1, after llex.c). Tokens keep their source text.
---------------------------------------------------------------------------
local KEYWORDS = {}
for w in ("and break do else elseif end false for function if in local nil not or repeat return then true until while"):gmatch("%a+") do
    KEYWORDS[w] = true
end

local function lex(src, file)
    local toks = {}
    local n, pos, line, len = 0, 1, 1, #src
    local function push(t, v, l)
        n = n + 1
        toks[n] = { t = t, v = v, l = l or line }
    end
    local function err(msg) error(format("%s:%d: %s", file, line, msg), 0) end
    local function countNl(s)
        local c = 0
        for _ in s:gmatch("\n") do c = c + 1 end
        return c
    end
    if byte(src, 1) == 35 then pos = (find(src, "\n", 1, true) or len + 1) end
    while pos <= len do
        local c = byte(src, pos)
        if c == 10 then line = line + 1; pos = pos + 1
        elseif c == 32 or c == 9 or c == 13 or c == 11 or c == 12 then pos = pos + 1
        elseif (c >= 97 and c <= 122) or (c >= 65 and c <= 90) or c == 95 then
            local _, e = find(src, "^[%w_]*", pos + 1)
            local w = sub(src, pos, e)
            push(KEYWORDS[w] and "kw" or "name", w)
            pos = e + 1
        elseif c == 45 and byte(src, pos + 1) == 45 then
            local s, e, eqs = find(src, "^%[(=*)%[", pos + 2)
            if s then
                local cs, ce = find(src, "]" .. eqs .. "]", e + 1, true)
                if not cs then err("unfinished long comment") end
                line = line + countNl(sub(src, pos, ce))
                pos = ce + 1
            else
                local e = find(src, "\n", pos, true) or len + 1
                -- a `---` line: kept for the type annotations
                if byte(src, pos + 2) == 45 then
                    toks.doc = toks.doc or {}
                    toks.doc[line] = sub(src, pos, e - 1):gsub("\r$", "")
                end
                pos = e
            end
        elseif (c >= 48 and c <= 57) or (c == 46 and (byte(src, pos + 1) or 0) >= 48 and (byte(src, pos + 1) or 0) <= 57) then
            local _, q = find(src, "^[%d%.]*", pos)
            q = q + 1
            local cc = byte(src, q)
            if cc == 69 or cc == 101 then
                q = q + 1
                cc = byte(src, q)
                if cc == 43 or cc == 45 then q = q + 1 end
            end
            local _, e = find(src, "^[%w_]*", q)
            local raw = sub(src, pos, e)
            if not tonumber(raw) then err("malformed number " .. raw) end
            push("num", raw)
            pos = e + 1
        elseif c == 34 or c == 39 then
            local i = pos + 1
            local startLine = line
            while true do
                local s = find(src, c == 34 and '[\\\n"]' or "[\\\n']", i)
                if not s then err("unfinished string") end
                local ch = byte(src, s)
                if ch == c then i = s + 1; break
                elseif ch == 10 then err("unfinished string")
                else
                    local e = byte(src, s + 1)
                    if e == 10 then line = line + 1 end
                    if e == 13 then
                        line = line + 1
                        if byte(src, s + 2) == 10 then i = s + 3 else i = s + 2 end
                    else
                        i = s + 2
                    end
                end
            end
            push("str", sub(src, pos, i - 1), startLine)
            pos = i
        elseif c == 91 and find(src, "^%[=*%[", pos) then
            local _, e, eqs = find(src, "^%[(=*)%[", pos)
            local cs, ce = find(src, "]" .. eqs .. "]", e + 1, true)
            if not cs then err("unfinished long string") end
            local raw = sub(src, pos, ce)
            push("str", raw)
            line = line + countNl(raw)
            pos = ce + 1
        else
            local three = sub(src, pos, pos + 2)
            local two = sub(src, pos, pos + 1)
            if three == "..." then push("op", three); pos = pos + 3
            elseif two == ".." or two == "==" or two == "~=" or two == "<=" or two == ">=" then push("op", two); pos = pos + 2
            else
                local one = sub(src, pos, pos)
                if not find("+-*/%^#=<>(){}[];:,.", one, 1, true) then err("unexpected character " .. one) end
                push("op", one); pos = pos + 1
            end
        end
    end
    push("eof", "<eof>")
    return toks
end

---------------------------------------------------------------------------
-- Parser (Lua 5.1 grammar, after lparser.c) to an AST, with every name
-- resolved to its declaration (a local) or to nil (a global).
--
-- Expressions: { k = "Nil"|"True"|"False"|"Vararg" }, { k = "Number", raw },
-- { k = "String", raw }, { k = "Function", params, vararg, body, fs },
-- { k = "Table", items = { { kind = "pos"|"named"|"keyed", key, value } } },
-- { k = "Binop", op, a, b }, { k = "Unop", op, a }, { k = "Paren", a },
-- { k = "Name", name, decl }, { k = "Index", obj, key, dot = true|nil },
-- { k = "Call", f, args }, { k = "Method", obj, name, args }; each has `l`,
-- the line of its first token.
-- Statements: Local, LocalFunction, FunctionStat, Assign, CallStat, Do,
-- While, Repeat, If, NumFor, GenFor, Return, Break.
---------------------------------------------------------------------------
local BINARY = {
    ["or"] = { 1, 1 }, ["and"] = { 2, 2 },
    ["<"] = { 3, 3 }, [">"] = { 3, 3 }, ["<="] = { 3, 3 }, [">="] = { 3, 3 }, ["~="] = { 3, 3 }, ["=="] = { 3, 3 },
    [".."] = { 5, 4 }, ["+"] = { 6, 6 }, ["-"] = { 6, 6 }, ["*"] = { 7, 7 }, ["/"] = { 7, 7 }, ["%"] = { 7, 7 },
    ["^"] = { 10, 9 },
}
local UNARY_PRI = 8

local declCount = 0
local function parse(toks, file)
    local p = 1
    local tok = toks[1]
    -- the block of `---` lines directly above line l (type annotations)
    local doc, docUsed = toks.doc or {}, {}
    local function docAbove(l)
        local k = l - 1
        if not doc[k] then return nil end
        while doc[k - 1] do k = k - 1 end
        local list = {}
        for j = k, l - 1 do list[#list + 1] = { line = j, text = doc[j] }; docUsed[j] = true end
        return list
    end
    local function nxt() p = p + 1; tok = toks[p] end
    local function err(msg) error(format("%s:%d: %s near '%s'", file, tok.l, msg, tok.v), 0) end
    local function check(t, v)
        if tok.t ~= t or (v and tok.v ~= v) then err("'" .. (v or t) .. "' expected") end
    end
    local function checkNext(t, v) check(t, v); local x = tok; nxt(); return x end
    local function testNext(t, v)
        if tok.t == t and tok.v == v then nxt(); return true end
        return false
    end

    -- scopes
    local fs = nil -- current function state
    local function openFunc(node)
        fs = { parent = fs, actives = {}, upvals = {}, nupvals = 0, maxActive = 0, node = node, children = {} }
        if fs.parent then fs.parent.children[#fs.parent.children + 1] = fs end
        return fs
    end
    local function closeFunc() fs = fs.parent end
    local function newDecl(name, line)
        declCount = declCount + 1
        return { name = name, id = declCount, fs = fs, line = line, writes = 0, reads = 0 }
    end
    local function activate(d)
        local a = fs.actives
        a[#a + 1] = d
        if #a > fs.maxActive then fs.maxActive = #a end
    end
    local function blockMark() return #fs.actives end
    local function blockRelease(mark)
        local a = fs.actives
        for i = #a, mark + 1, -1 do a[i] = nil end
    end
    local function resolve(name)
        local f = fs
        while f do
            local a = f.actives
            for i = #a, 1, -1 do
                if a[i].name == name then
                    local d = a[i]
                    -- an upvalue of every function between
                    local g = fs
                    while g ~= f do
                        if not g.upvals[d] then g.upvals[d] = true; g.nupvals = g.nupvals + 1 end
                        g = g.parent
                    end
                    return d
                end
            end
            f = f.parent
        end
        return nil
    end

    local expr, block

    local function nameRef(t)
        local d = resolve(t.v)
        return { k = "Name", name = t.v, decl = d, l = t.l }
    end

    local function funcBody(line, isMethod)
        local node = { k = "Function", params = {}, l = line }
        openFunc(node)
        node.fs = fs
        checkNext("op", "(")
        if isMethod then
            local d = newDecl("self", line)
            d.isParam = true
            node.params[#node.params + 1] = d
            activate(d)
        end
        if not (tok.t == "op" and tok.v == ")") then
            repeat
                if tok.t == "op" and tok.v == "..." then node.varargLine = tok.l; nxt(); node.vararg = true; break end
                local t = checkNext("name")
                local d = newDecl(t.v, t.l)
                d.isParam = true
                node.params[#node.params + 1] = d
                activate(d)
            until not testNext("op", ",")
        end
        node.closeLine = tok.l
        checkNext("op", ")")
        node.body = block()
        node.endLine = tok.l
        checkNext("kw", "end")
        closeFunc()
        return node
    end

    local function exprList()
        local list = { expr() }
        while testNext("op", ",") do list[#list + 1] = expr() end
        return list
    end

    local function tableCons()
        local node = { k = "Table", items = {}, l = tok.l }
        checkNext("op", "{")
        while not (tok.t == "op" and tok.v == "}") do
            if tok.t == "name" and toks[p + 1].t == "op" and toks[p + 1].v == "=" then
                local key = tok; nxt()
                local eqLine = tok.l
                nxt()
                node.items[#node.items + 1] = { kind = "named", key = key.v, keyLine = key.l, eqLine = eqLine, value = expr() }
            elseif tok.t == "op" and tok.v == "[" then
                local openLine = tok.l
                nxt()
                local key = expr()
                local closeLine = tok.l
                checkNext("op", "]")
                local eqLine = tok.l
                checkNext("op", "=")
                node.items[#node.items + 1] = { kind = "keyed", key = key, openLine = openLine, closeLine = closeLine, eqLine = eqLine, value = expr() }
            else
                node.items[#node.items + 1] = { kind = "pos", value = expr() }
            end
            if not (testNext("op", ",") or testNext("op", ";")) then break end
        end
        node.endLine = tok.l
        checkNext("op", "}")
        return node
    end

    local function callArgs()
        if tok.t == "str" then
            local s = tok; nxt()
            return { { k = "String", raw = s.v, l = s.l } }, "string"
        elseif tok.t == "op" and tok.v == "{" then
            return { tableCons() }, "table"
        end
        local l = tok.l
        checkNext("op", "(")
        local args = {}
        if not (tok.t == "op" and tok.v == ")") then args = exprList() end
        local close = tok.l
        checkNext("op", ")")
        return args, "paren", close
    end

    local function primary()
        if tok.t == "name" then
            local t = tok; nxt()
            return nameRef(t)
        elseif tok.t == "op" and tok.v == "(" then
            local l = tok.l
            nxt()
            local e = expr()
            local close = tok.l
            checkNext("op", ")")
            return { k = "Paren", a = e, l = l, endLine = close }
        end
        err("unexpected symbol")
    end

    local function suffixed()
        local e = primary()
        while true do
            if tok.t == "op" and tok.v == "." then
                nxt()
                local t = checkNext("name")
                e = { k = "Index", obj = e, key = { k = "String", raw = '"' .. t.v .. '"', l = t.l, name = t.v }, dot = true, l = e.l, keyLine = t.l }
            elseif tok.t == "op" and tok.v == "[" then
                nxt()
                local key = expr()
                local close = tok.l
                checkNext("op", "]")
                e = { k = "Index", obj = e, key = key, l = e.l, endLine = close }
            elseif tok.t == "op" and tok.v == ":" then
                nxt()
                local t = checkNext("name")
                local argLine = tok.l
                local args, form, close = callArgs()
                e = { k = "Method", obj = e, name = t.v, nameLine = t.l, args = args, form = form, l = e.l, argLine = argLine, endLine = close }
            elseif (tok.t == "op" and (tok.v == "(" or tok.v == "{")) or tok.t == "str" then
                local argLine = tok.l
                local args, form, close = callArgs()
                e = { k = "Call", f = e, args = args, form = form, l = e.l, argLine = argLine, endLine = close }
            else
                return e
            end
        end
    end

    local function simple()
        local t = tok
        if t.t == "num" then nxt(); return { k = "Number", raw = t.v, l = t.l }
        elseif t.t == "str" then nxt(); return { k = "String", raw = t.v, l = t.l }
        elseif t.t == "kw" then
            if t.v == "nil" then nxt(); return { k = "Nil", l = t.l }
            elseif t.v == "true" then nxt(); return { k = "True", l = t.l }
            elseif t.v == "false" then nxt(); return { k = "False", l = t.l }
            elseif t.v == "function" then nxt(); return funcBody(t.l, false)
            end
        elseif t.t == "op" then
            if t.v == "..." then nxt(); return { k = "Vararg", l = t.l }
            elseif t.v == "{" then return tableCons() end
        end
        return suffixed()
    end

    local function subexpr(limit)
        local e
        if (tok.t == "kw" and tok.v == "not") or (tok.t == "op" and (tok.v == "-" or tok.v == "#")) then
            local t = tok; nxt()
            e = { k = "Unop", op = t.v, a = subexpr(UNARY_PRI), l = t.l }
        else
            e = simple()
        end
        while true do
            local op = tok.v
            local pri = (tok.t == "op" or tok.t == "kw") and BINARY[op]
            if not pri or pri[1] <= limit then break end
            local opLine = tok.l
            nxt()
            local b = subexpr(pri[2])
            e = { k = "Binop", op = op, a = e, b = b, l = e.l, opLine = opLine }
        end
        return e
    end
    expr = function() return subexpr(0) end

    local function blockFollow()
        if tok.t == "eof" then return true end
        if tok.t == "kw" and (tok.v == "else" or tok.v == "elseif" or tok.v == "end" or tok.v == "until") then return true end
        return false
    end

    local statement
    block = function()
        local mark = blockMark()
        local stats = {}
        while not blockFollow() do
            local s = statement()
            stats[#stats + 1] = s
            testNext("op", ";")
            if s.k == "Return" or s.k == "Break" then break end
        end
        blockRelease(mark)
        return stats
    end
    -- a block whose locals are visible to a later part (repeat ... until cond)
    local function blockNoRelease()
        local stats = {}
        while not blockFollow() do
            local s = statement()
            stats[#stats + 1] = s
            testNext("op", ";")
            if s.k == "Return" or s.k == "Break" then break end
        end
        return stats
    end

    local function markWrite(target)
        if target.k == "Name" and target.decl then
            target.decl.writes = target.decl.writes + 1
            if target.decl.fs ~= fs then target.decl.upWrites = true end
        end
    end

    statement = function()
        local t = tok
        local l = t.l
        if t.t == "kw" then
            local v = t.v
            if v == "if" then
                nxt()
                local node = { k = "If", conds = {}, blocks = {}, l = l, lines = {} }
                node.conds[1] = expr()
                node.lines[1] = tok.l
                checkNext("kw", "then")
                node.blocks[1] = block()
                while tok.t == "kw" and tok.v == "elseif" do
                    node.elseifLines = node.elseifLines or {}
                    node.elseifLines[#node.conds + 1] = tok.l
                    nxt()
                    node.conds[#node.conds + 1] = expr()
                    node.lines[#node.conds] = tok.l
                    checkNext("kw", "then")
                    node.blocks[#node.blocks + 1] = block()
                end
                if tok.t == "kw" and tok.v == "else" then
                    node.elseLine = tok.l
                    nxt()
                    node.elseBlock = block()
                end
                node.endLine = tok.l
                checkNext("kw", "end")
                return node
            elseif v == "while" then
                nxt()
                local cond = expr()
                local doLine = tok.l
                checkNext("kw", "do")
                local body = block()
                local endLine = tok.l
                checkNext("kw", "end")
                return { k = "While", cond = cond, body = body, l = l, doLine = doLine, endLine = endLine }
            elseif v == "do" then
                nxt()
                local body = block()
                local endLine = tok.l
                checkNext("kw", "end")
                return { k = "Do", body = body, l = l, endLine = endLine }
            elseif v == "for" then
                nxt()
                local n1 = checkNext("name")
                if tok.t == "op" and tok.v == "=" then
                    nxt()
                    local start = expr()
                    checkNext("op", ",")
                    local limit = expr()
                    local step
                    if testNext("op", ",") then step = expr() end
                    local doLine = tok.l
                    checkNext("kw", "do")
                    local mark = blockMark()
                    local d = newDecl(n1.v, n1.l)
                    d.isLoopVar = true
                    activate(d)
                    local body = block()
                    blockRelease(mark)
                    local endLine = tok.l
                    checkNext("kw", "end")
                    return { k = "NumFor", var = d, start = start, limit = limit, step = step, body = body, l = l, doLine = doLine, endLine = endLine, varLine = n1.l }
                else
                    local names = { n1 }
                    while testNext("op", ",") do names[#names + 1] = checkNext("name") end
                    local inLine = tok.l
                    checkNext("kw", "in")
                    local exprs = exprList()
                    local doLine = tok.l
                    checkNext("kw", "do")
                    local mark = blockMark()
                    local vars = {}
                    for i, nt in ipairs(names) do
                        local d = newDecl(nt.v, nt.l)
                        d.isLoopVar = true
                        vars[i] = d
                    end
                    -- the three hidden control variables count against the limit
                    for _ = 1, 3 do activate({ name = "(for)", hidden = true }) end
                    for _, d in ipairs(vars) do activate(d) end
                    local body = block()
                    blockRelease(mark)
                    local endLine = tok.l
                    checkNext("kw", "end")
                    return { k = "GenFor", vars = vars, exprs = exprs, body = body, l = l, inLine = inLine, doLine = doLine, endLine = endLine }
                end
            elseif v == "repeat" then
                nxt()
                local mark = blockMark()
                local body = blockNoRelease()
                local untilLine = tok.l
                checkNext("kw", "until")
                local cond = expr()
                blockRelease(mark)
                return { k = "Repeat", body = body, cond = cond, l = l, untilLine = untilLine }
            elseif v == "function" then
                nxt()
                local n1 = checkNext("name")
                local target = nameRef(n1)
                local isMethod = false
                local path = { n1.v }
                while tok.t == "op" and (tok.v == "." or tok.v == ":") do
                    local sep = tok.v
                    nxt()
                    local nt = checkNext("name")
                    target = { k = "Index", obj = target, key = { k = "String", raw = '"' .. nt.v .. '"', l = nt.l, name = nt.v }, dot = true, l = target.l, keyLine = nt.l, colon = sep == ":" }
                    path[#path + 1] = nt.v
                    if sep == ":" then isMethod = true; break end
                end
                if target.k == "Name" then markWrite(target) end
                local docs = docAbove(l)
                local f = funcBody(tok.l, isMethod)
                return { k = "FunctionStat", target = target, func = f, isMethod = isMethod, l = l, doc = docs }
            elseif v == "local" then
                nxt()
                local docs = docAbove(l)
                if testNext("kw", "function") then
                    local nt = checkNext("name")
                    local d = newDecl(nt.v, nt.l)
                    activate(d)
                    local f = funcBody(tok.l, false)
                    return { k = "LocalFunction", decl = d, func = f, l = l, nameLine = nt.l, doc = docs }
                end
                local names = {}
                repeat
                    local nt = checkNext("name")
                    names[#names + 1] = newDecl(nt.v, nt.l)
                until not testNext("op", ",")
                local exprs = {}
                local eqLine
                if tok.t == "op" and tok.v == "=" then
                    eqLine = tok.l
                    nxt()
                    exprs = exprList()
                end
                for _, d in ipairs(names) do activate(d) end
                return { k = "Local", names = names, exprs = exprs, l = l, eqLine = eqLine, doc = docs }
            elseif v == "return" then
                nxt()
                local exprs = {}
                if not blockFollow() and not (tok.t == "op" and tok.v == ";") then exprs = exprList() end
                return { k = "Return", exprs = exprs, l = l }
            elseif v == "break" then
                nxt()
                return { k = "Break", l = l }
            end
        end
        -- expression statement
        local e = suffixed()
        if tok.t == "op" and (tok.v == "=" or tok.v == ",") then
            local targets = { e }
            while testNext("op", ",") do targets[#targets + 1] = suffixed() end
            local eqLine = tok.l
            checkNext("op", "=")
            local exprs = exprList()
            for _, tg in ipairs(targets) do
                if tg.k ~= "Name" and tg.k ~= "Index" then err("syntax error") end
                markWrite(tg)
            end
            return { k = "Assign", targets = targets, exprs = exprs, l = l, eqLine = eqLine }
        end
        if e.k ~= "Call" and e.k ~= "Method" then err("syntax error") end
        return { k = "CallStat", call = e, l = l }
    end

    local main = { k = "Function", params = {}, vararg = true, l = 1, isMain = true }
    openFunc(main)
    main.fs = fs
    main.body = block()
    if tok.t ~= "eof" then err("'<eof>' expected") end
    closeFunc()
    -- annotations that sit above no function or local statement
    main.docStray = {}
    for line, text in pairs(doc) do
        if not docUsed[line] and text:find("^%-%-%-%s*@[%a_]+") then main.docStray[#main.docStray + 1] = line end
    end
    table.sort(main.docStray)
    return main
end

---------------------------------------------------------------------------
-- Printer: every token on the line it came from (a token made by a
-- transformation carries the line of what it replaces).
---------------------------------------------------------------------------
local function newPrinter(strip, indentText)
    local out, n = {}, 0
    local cur = 1
    local lastTok = ""
    local lastType = ""
    local P = {}
    local lineStart = true
    function P.tok(text, line, ty)
        if line and line > cur then
            -- Lua 5.1 refuses "(" at the start of a line after an
            -- expression ("ambiguous syntax"): keep it on the line before
            if text == "(" and ((lastType == "name" and not KEYWORDS[lastTok]) or lastTok == ")" or lastTok == "]") then
                -- stay on this line
            else
                n = n + 1; out[n] = string.rep("\n", line - cur)
                cur = line
                lineStart = true
            end
        end
        if lineStart then
            lineStart = false
        else
            -- a space where two tokens would otherwise run together
            local a, b = byte(lastTok, -1), byte(text, 1)
            local function word(c) return c and ((c >= 48 and c <= 57) or (c >= 65 and c <= 90) or (c >= 97 and c <= 122) or c == 95) end
            local need = (word(a) and word(b))
                or (a == 45 and b == 45)                   -- - -
                or (a == 46 and (b == 46 or word(b)) and lastType ~= "op1dot") -- 1 .. / a .. b
                or (word(a) and b == 46 and lastType == "num")
                or (a == 91 and b == 91) or (a == 91 and b == 61)  -- [ [ / [ =
                or (b == 61 and (a == 61 or a == 126 or a == 60 or a == 62)) -- = =, ~ =, < =, > =
                or (a == 61 and b == 61)
                or not strip
            if need then n = n + 1; out[n] = " " end
        end
        n = n + 1; out[n] = text
        if ty == "str" then
            local c = 0
            for _ in text:gmatch("\n") do c = c + 1 end
            cur = cur + c
        end
        lastTok = text
        lastType = ty or ""
    end
    function P.result() return concat(out, "", 1, n) .. "\n" end
    return P
end

-- prints an AST back to Lua
local function printAst(main, strip)
    local P = newPrinter(strip)
    local tk = P.tok
    local exprP, blockP

    local function lineOf(e) return e.l end

    local function nameTok(name, line) tk(name, line, "name") end

    local function argsP(args, form, argLine, endLine)
        if form == "string" then exprP(args[1]); return end
        if form == "table" then exprP(args[1]); return end
        tk("(", argLine)
        for i, a in ipairs(args) do
            if i > 1 then tk(",") end
            exprP(a)
        end
        tk(")", endLine)
    end

    local function funcP(f, isMethod)
        tk("(", f.l)
        local first = isMethod and 2 or 1
        for i = first, #f.params do
            if i > first then tk(",") end
            nameTok(f.params[i].name, f.params[i].line)
        end
        if f.vararg then
            if #f.params >= first then tk(",") end
            tk("...", f.varargLine or f.l)
        end
        tk(")", f.closeLine or f.l)
        blockP(f.body)
        tk("end", f.endLine)
    end

    exprP = function(e)
        local k = e.k
        if k == "Nil" then tk("nil", e.l, "name")
        elseif k == "True" then tk("true", e.l, "name")
        elseif k == "False" then tk("false", e.l, "name")
        elseif k == "Vararg" then tk("...", e.l)
        elseif k == "Number" then tk(e.raw, e.l, "num")
        elseif k == "String" then tk(e.raw, e.l, "str")
        elseif k == "Name" then nameTok(e.name, e.l)
        elseif k == "Function" then tk("function", e.l, "name"); funcP(e, false)
        elseif k == "Paren" then
            tk("(", e.l); exprP(e.a); tk(")", e.endLine or e.l)
        elseif k == "Unop" then
            tk(e.op, e.l, e.op == "not" and "name" or "op")
            exprP(e.a)
        elseif k == "Binop" then
            exprP(e.a)
            tk(e.op, e.opLine or e.l, (e.op == "and" or e.op == "or") and "name" or "op")
            exprP(e.b)
        elseif k == "Index" then
            exprP(e.obj)
            if e.dot then
                tk(".", e.keyLine or e.l, "op1dot")
                nameTok(e.key.name, e.keyLine or e.l)
            else
                tk("[", e.key.l or e.l)
                exprP(e.key)
                tk("]", e.endLine or e.key.l or e.l)
            end
        elseif k == "Call" then
            exprP(e.f)
            argsP(e.args, e.form, e.argLine or e.l, e.endLine or e.l)
        elseif k == "Method" then
            exprP(e.obj)
            tk(":", e.nameLine or e.l)
            nameTok(e.name, e.nameLine or e.l)
            argsP(e.args, e.form, e.argLine or e.l, e.endLine or e.l)
        elseif k == "Table" then
            tk("{", e.l)
            for i, it in ipairs(e.items) do
                if i > 1 then tk(",") end
                if it.kind == "named" then
                    nameTok(it.key, it.keyLine); tk("=", it.eqLine)
                elseif it.kind == "keyed" then
                    tk("[", it.openLine); exprP(it.key); tk("]", it.closeLine); tk("=", it.eqLine)
                end
                exprP(it.value)
            end
            tk("}", e.endLine or e.l)
        elseif k == "Raw" then
            -- text made by a transformation, already a complete expression
            for _, piece in ipairs(e.pieces) do
                if piece.node then exprP(piece.node) else tk(piece[1], piece[2] or e.l, piece[3]) end
            end
        else
            error("printer: expression " .. tostring(k))
        end
    end

    local function listP(list)
        for i, e in ipairs(list) do
            if i > 1 then tk(",") end
            exprP(e)
        end
    end

    local function statP(s)
        local k = s.k
        if k == "Local" then
            tk("local", s.l, "name")
            for i, d in ipairs(s.names) do
                if i > 1 then tk(",", d.line) end
                nameTok(d.name, d.line)
            end
            if #s.exprs > 0 then tk("=", s.eqLine or s.l); listP(s.exprs) end
        elseif k == "LocalFunction" then
            tk("local", s.l, "name"); tk("function", s.l, "name")
            nameTok(s.decl.name, s.nameLine)
            funcP(s.func, false)
        elseif k == "FunctionStat" then
            tk("function", s.l, "name")
            local t = s.target
            local function targetP(x)
                if x.k == "Name" then nameTok(x.name, x.l)
                else
                    targetP(x.obj)
                    tk(x.colon and ":" or ".", x.keyLine, "op1dot")
                    nameTok(x.key.name, x.keyLine)
                end
            end
            targetP(t)
            funcP(s.func, s.isMethod)
        elseif k == "Assign" then
            listP(s.targets)
            tk("=", s.eqLine or s.l)
            listP(s.exprs)
        elseif k == "CallStat" then
            exprP(s.call)
        elseif k == "Do" then
            tk("do", s.l, "name"); blockP(s.body); tk("end", s.endLine, "name")
        elseif k == "While" then
            tk("while", s.l, "name"); exprP(s.cond); tk("do", s.doLine, "name")
            blockP(s.body); tk("end", s.endLine, "name")
        elseif k == "Repeat" then
            tk("repeat", s.l, "name"); blockP(s.body); tk("until", s.untilLine, "name"); exprP(s.cond)
        elseif k == "If" then
            tk("if", s.l, "name")
            for i, c in ipairs(s.conds) do
                if i > 1 then tk("elseif", s.elseifLines[i], "name") end
                exprP(c)
                tk("then", s.lines[i], "name")
                blockP(s.blocks[i])
            end
            if s.elseBlock then tk("else", s.elseLine, "name"); blockP(s.elseBlock) end
            tk("end", s.endLine, "name")
        elseif k == "NumFor" then
            tk("for", s.l, "name"); nameTok(s.var.name, s.varLine); tk("=", s.varLine)
            exprP(s.start); tk(",", lineOf(s.limit)); exprP(s.limit)
            if s.step then tk(",", lineOf(s.step)); exprP(s.step) end
            tk("do", s.doLine, "name"); blockP(s.body); tk("end", s.endLine, "name")
        elseif k == "GenFor" then
            tk("for", s.l, "name")
            for i, d in ipairs(s.vars) do
                if i > 1 then tk(",", d.line) end
                nameTok(d.name, d.line)
            end
            tk("in", s.inLine, "name"); listP(s.exprs)
            tk("do", s.doLine, "name"); blockP(s.body); tk("end", s.endLine, "name")
        elseif k == "Return" and s.checkRet then
            -- (--checked) return __ilp.ret(site, spec, values...)
            tk("return", s.l, "name")
            tk("__ilp", s.l, "name"); tk(".", s.l, "op1dot"); tk("ret", s.l, "name"); tk("(", s.l)
            tk(format("%q", s.checkRet.site), s.l, "str"); tk(",", s.l); tk(format("%q", s.checkRet.spec), s.l, "str")
            for _, e in ipairs(s.exprs) do tk(",", s.l); exprP(e) end
            tk(")", s.l)
        elseif k == "Return" then
            tk("return", s.l, "name"); listP(s.exprs)
        elseif k == "Break" then
            tk("break", s.l, "name")
        elseif k == "RawStat" then
            for _, piece in ipairs(s.pieces) do
                if piece.node then exprP(piece.node) else tk(piece[1], piece[2] or s.l, piece[3]) end
            end
        else
            error("printer: statement " .. tostring(k))
        end
    end

    blockP = function(stats)
        for i, s in ipairs(stats) do
            statP(s)
            -- a statement that starts with "(" would continue the one before
            local nxtS = stats[i + 1]
            if nxtS and (nxtS.k == "CallStat" or nxtS.k == "Assign") then
                local first = nxtS.k == "CallStat" and nxtS.call or nxtS.targets[1]
                while first.k == "Call" or first.k == "Method" or first.k == "Index" do first = first.f or first.obj end
                if first.k == "Paren" then tk(";", s.l) end
            end
        end
    end

    blockP(main.body)
    return P.result()
end

---------------------------------------------------------------------------
-- AST walking
---------------------------------------------------------------------------
-- calls visit(node, parent, field, depth, fn) for every expression and
-- statement, pre-order; depth is 0 in the main chunk, 1 in a function
-- defined there, and so on; fn is the innermost function node
local function walk(main, visit)
    local fn = main
    local function w(node, parent, field, depth)
        if type(node) ~= "table" or not node.k then return end
        if visit(node, parent, field, depth, fn) == false then return end
        local k = node.k
        local function list(l, name, d)
            for i = 1, #l do w(l[i], l, i, d) end
        end
        if k == "Function" then
            local saved = fn
            fn = node
            list(node.body, "body", depth + 1)
            fn = saved
        elseif k == "Local" then list(node.exprs, "exprs", depth)
        elseif k == "LocalFunction" then w(node.func, node, "func", depth)
        elseif k == "FunctionStat" then w(node.target, node, "target", depth); w(node.func, node, "func", depth)
        elseif k == "Assign" then list(node.targets, "targets", depth); list(node.exprs, "exprs", depth)
        elseif k == "CallStat" then w(node.call, node, "call", depth)
        elseif k == "Do" then list(node.body, "body", depth)
        elseif k == "While" then w(node.cond, node, "cond", depth); list(node.body, "body", depth)
        elseif k == "Repeat" then list(node.body, "body", depth); w(node.cond, node, "cond", depth)
        elseif k == "If" then
            for i = 1, #node.conds do w(node.conds[i], node.conds, i, depth); list(node.blocks[i], "b", depth) end
            if node.elseBlock then list(node.elseBlock, "else", depth) end
        elseif k == "NumFor" then
            w(node.start, node, "start", depth); w(node.limit, node, "limit", depth)
            if node.step then w(node.step, node, "step", depth) end
            list(node.body, "body", depth)
        elseif k == "GenFor" then list(node.exprs, "exprs", depth); list(node.body, "body", depth)
        elseif k == "Return" then list(node.exprs, "exprs", depth)
        elseif k == "Paren" or k == "Unop" then w(node.a, node, "a", depth)
        elseif k == "Binop" then w(node.a, node, "a", depth); w(node.b, node, "b", depth)
        elseif k == "Index" then w(node.obj, node, "obj", depth); if not node.dot then w(node.key, node, "key", depth) end
        elseif k == "Call" then w(node.f, node, "f", depth); list(node.args, "args", depth)
        elseif k == "Method" then w(node.obj, node, "obj", depth); list(node.args, "args", depth)
        elseif k == "Table" then
            for _, it in ipairs(node.items) do
                if it.kind == "keyed" then w(it.key, it, "key", depth) end
                w(it.value, it, "value", depth)
            end
        elseif k == "Raw" or k == "RawStat" then
            -- expressions embedded in generated code
            for _, piece in ipairs(node.pieces) do
                if piece.node then w(piece.node, piece, "node", depth) end
            end
        end
    end
    w(main, nil, nil, -1)
end

---------------------------------------------------------------------------
-- The files
---------------------------------------------------------------------------
if not readFile("LibILP.toc") then
    io.stderr:write("build.lua: run it from the addon folder (where LibILP.toc is)\n")
    os.exit(2)
end
local tocLines = {}
local files = {} -- { path = "src/util/HighsVec.lua", name = "util/HighsVec" | nil }
for line in io.lines("LibILP.toc") do
    line = line:gsub("\r$", "")
    tocLines[#tocLines + 1] = line
    if not line:find("^%s*#") and line:find("%.lua%s*$") then
        local path = line:gsub("%s+$", ""):gsub("\\", "/")
        files[#files + 1] = { path = path, name = path:match("^src/(.+)%.lua$"), index = #files + 1 }
    end
end
local fileByPath = {}
for _, f in ipairs(files) do fileByPath[f.path] = f end

local clockStart = os.clock()
for _, f in ipairs(files) do
    f.src = assert(readFile(f.path), "cannot read " .. f.path)
    f.ast = parse(lex(f.src, f.path), f.path)
end
local parseTime = os.clock() - clockStart

local function dumpOf(text, path)
    local chunk, problem = loadstring(text, "@" .. path)
    if not chunk then return nil, problem end
    return string.dump(chunk)
end

---------------------------------------------------------------------------
-- Proof of the printer: printed back unchanged, every file compiles to the
-- same bytecode, line numbers included
---------------------------------------------------------------------------
---------------------------------------------------------------------------
-- The port's rule that member tables are assigned into, never replaced:
-- every `x.member = e` in the library, classified
--   construction  x is a fresh object: a local of the same function made by
--                 a table constructor, setmetatable({...}, ...) or X.new(...)
--   helper        e is H.vecResize / vecAssign / vecClear (x.member, ...),
--                 which return the table they are given
--   replacement   anything else (after construction the member may then be
--                 another table)
---------------------------------------------------------------------------
local SAME_TABLE_HELPERS = { vecResize = true, vecAssign = true, vecClear = true }
-- tools/cxxfacts.out.lua, beside this script (made by tools/cxxfacts.lua);
-- without it the type-driven transformations do nothing
local TOOLS_DIR = (arg and arg[0] and arg[0]:match("^(.*)/[^/]*$")) or "tools"
local factsCache
local function loadFacts()
    if factsCache then return factsCache end
    local path = TOOLS_DIR .. "/cxxfacts.out.lua"
    factsCache = readFile(path) and dofile(path) or {}
    if not next(factsCache) then print("build: no " .. path .. " (run tools/cxxfacts.lua): no type facts") end
    return factsCache
end
local function memberWrites()
    local dynamicCopies = {}
    local selfClass = {} -- the self parameter of a method -> its class name
    local byName = {} -- name -> { construction = n, helper = n, replacement = { "file:line", ... } }
    local function entry(name)
        local e = byName[name]
        if not e then e = { construction = 0, helper = 0, replacement = {}, byClass = {}, anyClass = false }; byName[name] = e end
        return e
    end
    for _, f in ipairs(files) do
        -- fresh locals: declared with a constructor-like initialiser, per function
        local fresh = {}
        local makers = {} -- local functions that return a fresh object
        local function freshExpr(e)
            return e.k == "Table"
                or (e.k == "Call" and e.f.k == "Name" and e.f.name == "setmetatable" and e.args[1] and e.args[1].k == "Table")
                or (e.k == "Call" and e.f.k == "Index" and e.f.dot and e.f.key.name == "new")
                or (e.k == "Call" and e.f.k == "Name" and e.f.decl and makers[e.f.decl])
                or (e.k == "Name" and e.decl and fresh[e.decl])
        end
        for _ = 1, 2 do
            walk(f.ast, function(node)
                if node.k == "Local" then
                    for i, d in ipairs(node.names) do
                        local e = node.exprs[i]
                        if e and freshExpr(e) then fresh[d] = true end
                    end
                elseif node.k == "Call" and node.f.k == "Name" and node.f.name == "struct" then
                    -- struct(name, function(self) ... end): the init of a new object
                    for _, a in ipairs(node.args) do
                        if a.k == "Function" and a.params[1] then fresh[a.params[1]] = true end
                    end
                elseif node.k == "LocalFunction" then
                    local all, any = true, false
                    walk(node.func, function(n2, p2, f2, d2, fn2)
                        if n2.k == "Return" and fn2 == node.func then
                            any = true
                            if not (n2.exprs[1] and freshExpr(n2.exprs[1])) then all = false end
                        end
                    end)
                    if any and all then makers[node.decl] = true end
                end
            end)
        end
        -- a whole-object copy, for k, v in pairs(other) do self[k] = v end, in
        -- a method of class C replaces every member of C
        local classOfFn, parentOfFn = {}, {}
        walk(f.ast, function(node, parent, field, depth, fn)
            if node.k == "FunctionStat" and node.target.k == "Index" and node.target.obj.k == "Name" then
                classOfFn[node.func] = node.target.obj.name
                if node.isMethod then selfClass[node.func.params[1]] = node.target.obj.name end
            end
            if node.k == "Function" and node ~= f.ast then parentOfFn[node] = fn end
        end)
        walk(f.ast, function(node, parent, field, depth, fn0)
            if node.k ~= "GenFor" then return end
            local g = fn0
            while g and not classOfFn[g] do g = parentOfFn[g] end
            local cname = g and classOfFn[g]
            if not cname then
                -- not in a method (a local helper): every class of the file
                local seenC = {}
                for _, c in pairs(classOfFn) do
                    if not seenC[c] then
                        seenC[c] = true
                        local loopVars0 = {}
                        for _, d in ipairs(node.vars) do loopVars0[d] = true end
                        walk(node, function(n3)
                            if n3.k == "Assign" then
                                for _, t in ipairs(n3.targets) do
                                    if t.k == "Index" and not t.dot and t.key.k == "Name" and loopVars0[t.key.decl] then
                                        dynamicCopies[#dynamicCopies + 1] = { class = c, where = f.path .. ":" .. t.l .. " (helper)" }
                                    end
                                end
                            end
                        end)
                    end
                end
                return
            end
            do
                local n2 = node
                if true then
                    local loopVars = {}
                    for _, d in ipairs(n2.vars) do loopVars[d] = true end
                    walk(n2, function(n3)
                        if n3.k == "Assign" then
                            for _, t in ipairs(n3.targets) do
                                if t.k == "Index" and not t.dot and t.key.k == "Name" and loopVars[t.key.decl] then
                                    dynamicCopies[#dynamicCopies + 1] = { class = cname, where = f.path .. ":" .. t.l }
                                end
                            end
                        end
                    end)
                end
            end
        end)
        walk(f.ast, function(node, parent, field, depth)
            if node.k ~= "Assign" then return end
            for i, t in ipairs(node.targets) do
                if t.k == "Index" and t.dot then
                    local e = entry(t.key.name)
                    local rhs = node.exprs[i]
                    if t.obj.k == "Name" and t.obj.decl and fresh[t.obj.decl] then
                        e.construction = e.construction + 1
                    elseif rhs and rhs.k == "Call" and rhs.f.k == "Index" and rhs.f.dot and SAME_TABLE_HELPERS[rhs.f.key.name]
                        and rhs.args[1] and rhs.args[1].k == "Index" and rhs.args[1].dot and rhs.args[1].key.name == t.key.name
                        and rhs.args[1].obj.k == "Name" and t.obj.k == "Name" and rhs.args[1].obj.decl == t.obj.decl then
                        e.helper = e.helper + 1
                    else
                        e.replacement[#e.replacement + 1] = f.path .. ":" .. t.l
                        -- self.m = e in a method of class C replaces C's m; any other
                        -- object: the member of that name in every class
                        local cls = t.obj.k == "Name" and t.obj.decl and selfClass[t.obj.decl]
                        if cls then e.byClass[cls] = true else e.anyClass = true end
                    end
                end
            end
        end)
    end
    -- whole-object copies: every member HiGHS declares for that class, and
    -- every field the class's own constructor sets, counts as replaced
    local facts = loadFacts()
    for _, dc in ipairs(dynamicCopies) do
        local c = facts[dc.class]
        if c then
            for mname in pairs(c.members) do
                local e = entry(mname)
                e.replacement[#e.replacement + 1] = dc.where .. " (whole-object copy of " .. dc.class .. ")"
                e.byClass[dc.class] = true
            end
        end
    end
    return byName
end

if opts.members then
    local facts = loadFacts()
    local writes = memberWrites()
    -- the members HiGHS declares as vectors or objects, per class
    local cnames = {}
    for cname in pairs(facts) do cnames[#cnames + 1] = cname end
    table.sort(cnames)
    local kept, replaced = 0, 0
    for _, cname in ipairs(cnames) do
        local ms = {}
        for mname, m in pairs(facts[cname].members) do
            if m.kind == "vector" or m.kind == "object" then ms[#ms + 1] = mname end
        end
        table.sort(ms)
        for _, mname in ipairs(ms) do
            local m = facts[cname].members[mname]
            local w = writes[mname]
            if w and (w.anyClass or w.byClass[cname]) then
                replaced = replaced + 1
                print(format("replaced  %s.%s (%s %s)%s: %s%s", cname, mname, m.kind, m.type,
                    w.anyClass and " [through an object of unknown class]" or "",
                    table.concat(w.replacement, " ", 1, math.min(4, #w.replacement)), #w.replacement > 4 and " ..." or ""))
            else
                kept = kept + 1
            end
        end
    end
    print(format("class members HiGHS declares as vectors or objects: %d never replaced after construction, %d replaced (or written through an object of unknown class)", kept, replaced))
    os.exit(0)
end

if opts.verify then
    local bad = 0
    for _, f in ipairs(files) do
        local printed = printAst(f.ast, false)
        local a = assert(dumpOf(f.src, f.path))
        local b, problem = dumpOf(printed, f.path)
        if a ~= b then
            bad = bad + 1
            print("verify: " .. f.path .. " prints back to different bytecode" .. (problem and (": " .. problem) or ""))
            writeFile("/tmp/build-verify-" .. f.path:gsub("/", "_"), printed)
        end
        -- and stripped, which must give the same code (only the text differs)
        local stripped = printAst(f.ast, true)
        local c, problem2 = dumpOf(stripped, f.path)
        if a ~= c then
            bad = bad + 1
            print("verify: " .. f.path .. " stripped gives different bytecode" .. (problem2 and (": " .. problem2) or ""))
        end
    end
    print(format("verify: %d files printed back and stripped, %d differ (parse of all files %.2f s)", #files, bad, parseTime))
    if bad > 0 then os.exit(1) end
end

---------------------------------------------------------------------------
-- What H holds while the library loads, file by file (the library is
-- loaded here, from src/, in the order of LibILP.toc)
---------------------------------------------------------------------------
local savedLib = rawget(_G, "LibILP")
local savedBit = rawget(_G, "bit")
if not rawget(_G, "bit") and readFile("tests/bit51.lua") then dofile("tests/bit51.lua") end
LibILP = nil
local firstSeen, lastValue, changed = {}, {}, {}
local enumChanged = {} -- [table][field] = true when a field changed during the load
local enumSnap = {}
local fieldFirst = {} -- [table][field] = index of the file after which the field was there
local H
do
    local function snapshot(fileIndex)
        for k, v in pairs(H) do
            if type(k) == "string" then
                if firstSeen[k] == nil then firstSeen[k] = fileIndex; lastValue[k] = v
                elseif lastValue[k] ~= v then changed[k] = true; lastValue[k] = v end
                if type(v) == "table" then
                    local snap = enumSnap[v]
                    if not snap then snap = {}; enumSnap[v] = snap; fieldFirst[v] = {} end
                    for fk, fv in pairs(v) do
                        if type(fk) == "string" and type(fv) == "number" then
                            if fieldFirst[v][fk] == nil then fieldFirst[v][fk] = fileIndex end
                            if snap[fk] ~= nil and snap[fk] ~= fv then
                                enumChanged[v] = enumChanged[v] or {}
                                enumChanged[v][fk] = true
                            end
                            snap[fk] = fv
                        end
                    end
                end
            end
        end
        for k in pairs(lastValue) do
            if rawget(H, k) == nil and lastValue[k] ~= nil then changed[k] = true; lastValue[k] = nil end
        end
    end
    for i, f in ipairs(files) do
        local chunk = assert(loadstring(f.src, "@" .. f.path))
        chunk()
        H = H or (LibILP and LibILP.highs)
        if H then snapshot(i) end
    end
end
local loadedH = H
LibILP = savedLib
bit = savedBit

---------------------------------------------------------------------------
-- Writes into H that can happen after the load
---------------------------------------------------------------------------
-- an expression that denotes H: a local initialised with LibILP.highs (or
-- with another such local) and never assigned again, or `LibILP.highs`,
-- `lib.highs` (LibILP.lua's name for the library table)
local function isHExpr(e)
    if e.k == "Index" and e.dot and e.key.name == "highs" and e.obj.k == "Name"
        and (e.obj.name == "LibILP" or e.obj.name == "lib") then return true end
    if e.k == "Name" and e.decl and e.decl.isH then return true end
    return false
end
local function markHAliases(f)
    walk(f.ast, function(node)
        if node.k == "Local" then
            for i, d in ipairs(node.names) do
                local e = node.exprs[i]
                if e and d.writes == 0 and (i < #node.exprs or #node.names == #node.exprs) and isHExpr(e) then
                    d.isH = true
                end
            end
        end
    end)
end
for _, f in ipairs(files) do markHAliases(f) end

local runtimeWritten = {}   -- H.x written inside a function: name -> where
local dynamicWrites = {}    -- H[expr] written where it may run after load
local hEscapes = {}         -- H used as a value inside a function
for _, f in ipairs(files) do
    -- local functions that write H through a computed key: allowed if they are
    -- only ever called from the main chunk (they then run at load only)
    local loadOnly = {}
    walk(f.ast, function(node, parent, field, depth, fn)
        local targets
        if node.k == "Assign" then targets = node.targets
        elseif node.k == "FunctionStat" then targets = { node.target } end
        if targets and depth >= 1 then
            for _, t in ipairs(targets) do
                if t.k == "Index" and isHExpr(t.obj) then
                    if t.dot or t.key.k == "String" then
                        local name = t.dot and t.key.name or loadstring("return " .. t.key.raw)()
                        runtimeWritten[name] = runtimeWritten[name] or (f.path .. ":" .. t.l)
                    else
                        dynamicWrites[#dynamicWrites + 1] = { file = f, line = t.l, fn = fn }
                    end
                end
            end
        end
        -- H as a value inside a function (not indexed)
        if depth >= 1 and node.k == "Name" and node.decl and node.decl.isH then
            local ok = parent and ((parent.k == "Index" and field == "obj") or (parent.k == "Method" and field == "obj"))
            if not ok then hEscapes[#hEscapes + 1] = f.path .. ":" .. node.l end
        end
    end)
end
-- a function with a computed-key write into H is acceptable if it is a local
-- function of the main chunk referenced only as the callee of calls made in
-- the main chunk
local unsafeDynamic = {}
for _, dw in ipairs(dynamicWrites) do
    local fnNode = dw.fn
    local decl
    walk(dw.file.ast, function(node, parent, field, depth)
        if node.k == "LocalFunction" and node.func == fnNode and depth == 0 then decl = node.decl end
    end)
    local ok = decl ~= nil
    if ok then
        walk(dw.file.ast, function(node, parent, field, depth)
            if node.k == "Name" and node.decl == decl then
                if not (depth == 0 and parent and parent.k == "Call" and field == "f") then ok = false end
            end
        end)
    end
    if not ok then unsafeDynamic[#unsafeDynamic + 1] = dw.file.path .. ":" .. dw.line end
end

-- the code that runs the library: the test support (tests/*.lua), the
-- suites (tests/ported, tests/oracle) and the bench drivers that load it
-- (buildcheck, bench, bitcost), and tests/bench/micro.lua (it has stand-in
-- classes of its own, but the proven build of 2026-11-24 counted its field
-- writes, which keeps HighsCDouble's self:add calls as calls). Only these: a
-- scratch or bench script elsewhere under tests/ (tests/bench/overnight/,
-- copies of src/) must not change the build (tests/ may be a symbolic link)
local TEST_FILES = "(find -L tests -maxdepth 1 -name '*.lua'; find -L tests/ported tests/oracle -name '*.lua';"
    .. " ls tests/bench/buildcheck.lua tests/bench/bench.lua tests/bench/bitcost.lua tests/bench/micro.lua) 2>/dev/null | sort"
-- names written by the hosts: the tests (stand-ins, file access, clocks) and
-- the profiler's tick counter; tests/profile.lua wraps H.vec and friends
-- before the other files load, so the copies made at load are its wrappers
local hostWritten = {}
do
    local p = io.popen(TEST_FILES)
    for path in p:lines() do
        if path == "tests/bench/micro.lua" then
            -- its own stand-in H, not the library's
        elseif path ~= "tests/profile.lua" then
            local text = readFile(path) or ""
            for name in text:gmatch("[^%w_%.]H%.([%a_][%w_]*)%s*=[^=]") do hostWritten[name] = hostWritten[name] or path end
            for name in text:gmatch("%.highs%.([%a_][%w_]*)%s*=[^=]") do hostWritten[name] = hostWritten[name] or path end
            for name in text:gmatch("rawset%(%s*H%s*,%s*\"([%a_][%w_]*)\"") do hostWritten[name] = hostWritten[name] or path end
        else
            hostWritten.tick = hostWritten.tick or path
        end
    end
    p:close()
end
-- never: replaced while a job runs, or set by the host
for _, name in ipairs({ "tick", "readFile", "writeFile", "getWallTime", "loaded" }) do
    hostWritten[name] = hostWritten[name] or "(host hook)"
end

local function fixedName(name, fileIndex)
    if type(name) ~= "string" then return false end
    if #unsafeDynamic > 0 then return false end
    local first = firstSeen[name]
    if not first or first >= fileIndex then return false end
    if changed[name] or runtimeWritten[name] or hostWritten[name] then return false end
    if rawget(loadedH, name) == nil then return false end
    return true
end

---------------------------------------------------------------------------
-- Type annotations (the vocabulary is in the header): read from the `---`
-- blocks the parser kept above function and local statements, and checked
-- against HiGHS's C++ declarations
---------------------------------------------------------------------------
local ANN_BUILTIN = { number = true, integer = true, boolean = true, string = true, table = true, ["function"] = true }
local annErrors, annWarnings = {}, {}
local annCount = { functions = 0, params = 0, returns = 0, locals = 0, checked = 0 }
local annFunctions = {} -- { f =, node =, info = }
local function annError(msg) annErrors[#annErrors + 1] = msg end
local function annWarn(msg) annWarnings[#annWarnings + 1] = msg end
local function parseAnnType(s, where)
    local base, vec, opt = s:match("^([%a_][%w_]*)(%[?%]?)(%??)$")
    if not base or (vec ~= "" and vec ~= "[]") then annError(where .. ": cannot read the type '" .. s .. "'"); return nil end
    if not ANN_BUILTIN[base] and type(rawget(loadedH, base)) ~= "table" then
        annError(where .. ": unknown type '" .. base .. "' (not a Lua type, nor a class table H." .. base .. ")")
        return nil
    end
    return { base = base, vec = vec == "[]", opt = opt == "?", text = s }
end
-- a comma-separated list of types at the start of s (then a description)
local function annTypeList(s)
    local list = {}
    local rest = s
    while true do
        local t, after = rest:match("^%s*([%w_%[%]%?]+)(.*)$")
        if not t then break end
        list[#list + 1] = t
        local more = after:match("^%s*,(.*)$")
        if not more then break end
        rest = more
    end
    return list
end
-- the names of a function statement: its class (the table it is stored in)
-- and its own name
local function funcNames(node)
    if node.k == "LocalFunction" then return nil, node.decl.name end
    local t = node.target
    if t.k == "Name" then return nil, t.name end
    local o = t.obj
    local cname = o.k == "Name" and o.name or (o.k == "Index" and o.dot and o.key.name) or nil
    return cname, t.key.name
end
local function readAnnotations(f)
    walk(f.ast, function(node, parent, field, depth, fn)
        if not node.doc then return end
        local tags = {}
        for _, dl in ipairs(node.doc) do
            local tag, rest = dl.text:match("^%-%-%-%s*@([%a_]+)%s*(.*)$")
            if tag == "param" or tag == "return" or tag == "type" then tags[#tags + 1] = { tag = tag, rest = rest, line = dl.line } end
        end
        if #tags == 0 then return end
        if node.k == "Local" then
            local names = {}
            for _, d in ipairs(node.names) do names[#names + 1] = d.name end
            node.annSite = f.path .. ":" .. node.l .. " local " .. concat(names, ", ")
            for _, t in ipairs(tags) do
                local where = f.path .. ":" .. t.line
                if t.tag ~= "type" then annError(where .. ": ---@" .. t.tag .. " above a local declaration (only ---@type counts there)")
                else
                    local list = annTypeList(t.rest)
                    if #list == 0 then annError(where .. ": ---@type without a type") end
                    if #list > #node.names then annError(where .. ": ---@type names more types than the local declares") end
                    for i, ts in ipairs(list) do
                        local d = node.names[i]
                        if d then
                            d.ann = parseAnnType(ts, where)
                            d.annSite = f.path .. ":" .. node.l .. " " .. d.name
                            annCount.locals = annCount.locals + 1
                        end
                    end
                end
            end
            node.annFn = fn
        else
            local fnode = node.func
            local cname, fname = funcNames(node)
            local info = { site = f.path .. ":" .. node.l .. " " .. (cname and (cname .. (node.isMethod and ":" or ".")) or "") .. fname,
                cname = cname, fname = fname, params = {}, returns = {}, isLocal = node.k == "LocalFunction" }
            for _, t in ipairs(tags) do
                local where = f.path .. ":" .. t.line
                if t.tag == "type" then annError(where .. ": ---@type above a function (use ---@param and ---@return)")
                elseif t.tag == "param" then
                    local pname, ts = t.rest:match("^([%a_][%w_]*)%s+([^%s]+)")
                    if not pname then annError(where .. ": cannot read ---@param " .. t.rest)
                    else
                        local decl
                        for _, d in ipairs(fnode.params) do if d.name == pname then decl = d end end
                        if not decl then annError(where .. ": ---@param " .. pname .. ": " .. fname .. " has no such parameter")
                        elseif decl.ann then annError(where .. ": ---@param " .. pname .. " given twice")
                        else
                            decl.ann = parseAnnType(ts, where)
                            decl.annSite = info.site .. " " .. pname
                            info.params[#info.params + 1] = decl
                            annCount.params = annCount.params + 1
                        end
                    end
                else
                    local ts, rname = t.rest:match("^([^%s]+)%s*([%a_]*)")
                    if not ts then annError(where .. ": cannot read ---@return " .. t.rest)
                    else
                        info.returns[#info.returns + 1] = { ann = parseAnnType(ts, where), name = rname ~= "" and rname or nil, text = ts }
                        annCount.returns = annCount.returns + 1
                    end
                end
            end
            fnode.ann = info
            annCount.functions = annCount.functions + 1
            annFunctions[#annFunctions + 1] = { f = f, node = node, info = info }
        end
    end)
    for _, line in ipairs(f.ast.docStray) do
        annWarn(f.path .. ":" .. line .. ": an annotation that is not directly above a function or local statement: ignored")
    end
end

-- C++ signatures (tools/cxxsigs.out.lua, made by tools/cxxfacts.lua)
local sigsCache
local function loadSigs()
    if sigsCache then return sigsCache end
    local path = TOOLS_DIR .. "/cxxsigs.out.lua"
    sigsCache = readFile(path) and dofile(path) or {}
    if not next(sigsCache) then print("build: no " .. path .. " (run tools/cxxfacts.lua): annotations are not checked against C++") end
    return sigsCache
end
local CXX_NUMERIC = {}
for w in ([[double float HighsInt HighsUInt int unsigned size_t int8_t int16_t int32_t int64_t uint8_t uint16_t
    uint32_t uint64_t u8 u16 u32 u64 i8 i16 i32 i64 long short Int Int64 HighsFloat HighsVarType char]]):gmatch("%S+") do CXX_NUMERIC[w] = true end
-- does the claim a agree with the C++ type cty? "agree", "contradict" or "unknown"
local function cxxAgree(a, cty, outParam)
    local facts = loadFacts()
    local isConst = cty:find("%f[%w]const%f[^%w]") ~= nil
    local t = cty:gsub("%f[%w]const%f[^%w]", ""):gsub("%f[%w]volatile%f[^%w]", ""):gsub("%s+", "")
    local ref, ptr = t:find("&") ~= nil, t:find("%*") ~= nil
    if outParam then ref = false end -- an out-parameter returned as a value
    local base = t:gsub("[&%*]", "")
    local plain = base:gsub("^.*::", "")
    -- (`unsigned int`, `long long`)
    if base:find("^unsigned") or base:find("^long") then plain = "int" end
    local b = a.base
    local isClass = facts[plain] ~= nil or base:find("^std::") ~= nil
    if b == "number" or b == "integer" then
        if ptr or (ref and not isConst) then return "contradict" end
        if CXX_NUMERIC[plain] then return "agree" end
        if plain == "HighsCDouble" or plain == "bool" or isClass then return "contradict" end
        return "unknown" -- (an enum, a template parameter)
    elseif b == "boolean" then
        if ptr or (ref and not isConst) then return "contradict" end
        if plain == "bool" then return "agree" end
        if CXX_NUMERIC[plain] or plain == "HighsCDouble" or isClass then return "contradict" end
        return "unknown"
    elseif b == "string" then
        if base == "std::string" or plain == "string" then return "agree" end
        if CXX_NUMERIC[plain] or plain == "bool" or plain == "HighsCDouble" then return "contradict" end
        return "unknown"
    elseif b == "table" or b == "function" then
        if CXX_NUMERIC[plain] or plain == "bool" or plain == "HighsCDouble" then return "contradict" end
        return "unknown"
    else
        if plain == b then return "agree" end
        local c = facts[plain]
        while c do
            if c.base == b then return "agree" end
            c = c.base and facts[c.base]
        end
        if CXX_NUMERIC[plain] or plain == "bool" or plain == "HighsCDouble" or isClass then return "contradict" end
        return "unknown"
    end
end
local function fileBases(f)
    local bases = {}
    bases[f.path:match("([^/]+)%.lua$") or ""] = true
    local head = f.src:sub(1, 1500)
    for b in head:gmatch("([%w_]+)%.[ch]%a*%f[^%w]") do bases[b] = true end
    return bases
end
local function checkAnnotationsAgainstCxx()
    local sigs = loadSigs()
    if not next(sigs) then return end
    local facts = loadFacts()
    for _, af in ipairs(annFunctions) do
        local f, info = af.f, af.info
        local cands = {}
        for _, sg in ipairs(sigs[info.fname] or {}) do
            if info.cname and not info.isLocal then
                if sg.class == info.cname then cands[#cands + 1] = sg end
            else
                local bases = fileBases(f)
                local b = sg.file:match("([^/]+)%.[%w]+$")
                if bases[b] then cands[#cands + 1] = sg end
            end
        end
        if #cands == 0 then
            annWarn(info.site .. ": no C++ declaration of " .. info.fname .. (info.cname and (" in class " .. info.cname) or "") .. " found: its claims are trusted")
        else
            local function describe(list)
                local seen, out = {}, {}
                for _, x in ipairs(list) do if not seen[x] then seen[x] = true; out[#out + 1] = x end end
                return concat(out, " / ")
            end
            for _, d in ipairs(info.params) do
                if d.ann then
                    local found, agree, contra, unknown, types = 0, 0, 0, 0, {}
                    for _, sg in ipairs(cands) do
                        for _, pa in ipairs(sg.params) do
                            if pa.name and (pa.name == d.name or pa.name == d.name:gsub("_$", "")) then
                                found = found + 1
                                types[#types + 1] = pa.type
                                local r = cxxAgree(d.ann, pa.type)
                                if r == "agree" then agree = agree + 1 elseif r == "contradict" then contra = contra + 1 else unknown = unknown + 1 end
                            end
                        end
                    end
                    if found == 0 then
                        annWarn(info.site .. ": parameter " .. d.name .. " is in no C++ declaration of " .. info.fname .. ": trusted")
                    elseif agree == 0 and unknown == 0 then
                        annError(info.site .. ": parameter " .. d.name .. " is claimed " .. d.ann.text .. ", C++ declares " .. describe(types))
                    elseif agree == 0 then
                        annWarn(info.site .. ": parameter " .. d.name .. " claimed " .. d.ann.text .. ", C++ declares " .. describe(types) .. ": not decided, trusted")
                    else
                        annCount.checked = annCount.checked + 1
                    end
                end
            end
            for i, r in ipairs(info.returns) do
                if r.ann then
                    local agree, contra, unknown, types = 0, 0, 0, {}
                    local function judge(cty, out)
                        types[#types + 1] = cty
                        local x = cxxAgree(r.ann, cty, out)
                        if x == "agree" then agree = agree + 1 elseif x == "contradict" then contra = contra + 1 else unknown = unknown + 1 end
                    end
                    for _, sg in ipairs(cands) do
                        local matched = false
                        if r.name then
                            for _, pa in ipairs(sg.params) do
                                if pa.name == r.name and pa.type:find("&") then judge(pa.type, true); matched = true end
                            end
                        end
                        if not matched and i == 1 and sg.ret ~= "void" then judge(sg.ret) end
                    end
                    if #types == 0 then
                        annWarn(info.site .. ": return value " .. i .. (r.name and (" (" .. r.name .. ")") or "") .. " has no C++ counterpart (a void function, or no out-parameter of that name): trusted")
                    elseif agree == 0 and unknown == 0 then
                        annError(info.site .. ": return value " .. i .. " is claimed " .. r.ann.text .. ", C++ declares " .. describe(types))
                    elseif agree == 0 then
                        annWarn(info.site .. ": return value " .. i .. " claimed " .. r.ann.text .. ", C++ declares " .. describe(types) .. ": not decided, trusted")
                    else
                        annCount.checked = annCount.checked + 1
                    end
                end
            end
        end
    end
    -- locals: `local x = self.member` in a method of class C, against the member
    for _, f in ipairs(files) do
        local methodClass = {}
        walk(f.ast, function(node)
            if node.k == "FunctionStat" and node.isMethod then
                local cname = funcNames(node)
                if cname then methodClass[node.func] = cname end
            end
        end)
        walk(f.ast, function(node, parent, field, depth, fn)
            if node.k ~= "Local" or not node.annSite then return end
            for i, d in ipairs(node.names) do
                if d.ann then
                    local e = (#node.names == #node.exprs or i < #node.exprs) and node.exprs[i] or nil
                    local cname = methodClass[fn]
                    local m = cname and e and e.k == "Index" and e.dot and e.obj.k == "Name" and e.obj.decl == fn.params[1]
                        and facts[cname] and facts[cname].members[e.key.name]
                    if not m then
                        annWarn(d.annSite .. ": no C++ declaration to check the local against (only `local x = self.member` is checked): trusted")
                    else
                        local r
                        if d.ann.vec then
                            if m.kind ~= "vector" then r = "contradict"
                            else r = cxxAgree({ base = d.ann.base }, m.elem) end
                        else
                            r = cxxAgree(d.ann, m.type)
                        end
                        if r == "contradict" then
                            annError(d.annSite .. ": claimed " .. d.ann.text .. ", C++ declares " .. cname .. "::" .. e.key.name .. " as " .. m.type)
                        elseif r == "unknown" then
                            annWarn(d.annSite .. ": claimed " .. d.ann.text .. ", C++ declares " .. cname .. "::" .. e.key.name .. " as " .. m.type .. ": not decided, trusted")
                        else
                            annCount.checked = annCount.checked + 1
                        end
                    end
                end
            end
        end)
    end
end

for _, f in ipairs(files) do readAnnotations(f) end
checkAnnotationsAgainstCxx()
for _, w in ipairs(annWarnings) do print("build: annotation warning: " .. w) end
if #annErrors > 0 then
    for _, e in ipairs(annErrors) do print("build: annotation error: " .. e) end
    print(format("build: %d annotation error(s): nothing written", #annErrors))
    os.exit(1)
end

---------------------------------------------------------------------------
-- Number literals
---------------------------------------------------------------------------
local function numberRaw(v)
    if type(v) ~= "number" or v ~= v or v == math.huge or v == -math.huge then return nil end
    if v == 0 and 1 / v < 0 then return nil end -- -0
    local a = math.abs(v)
    for _, fmt in ipairs({ "%.14g", "%.15g", "%.16g", "%.17g" }) do
        local s = format(fmt, a)
        if tonumber(s) == a then return s, v < 0 end
    end
    return nil
end
-- an expression node standing for the number v, on line l
local function numberNode(v, l)
    local raw, neg = numberRaw(v)
    if not raw then return nil end
    if neg then
        return { k = "Raw", l = l, pieces = { { "(", l }, { "-", l, "op" }, { raw, l, "num" }, { ")", l } } }
    end
    return { k = "Number", raw = raw, l = l }
end
local function replaceNode(node, new)
    for key in pairs(node) do node[key] = nil end
    for key, v in pairs(new) do node[key] = v end
end

---------------------------------------------------------------------------
-- Enum tables that may be folded: never handed out as a value after load,
-- no field written through them
---------------------------------------------------------------------------
local enumUnsafe = {}       -- [table] = reason
local enumFieldWritten = {} -- [table][field] = true
local READONLY_CALLS = { pairs = true, ipairs = true, next = true, type = true, tostring = true }
for _, f in ipairs(files) do
    walk(f.ast, function(node)
        if node.k == "Call" or node.k == "Method" then node.args.isArgs = true end
    end)
end
for _, f in ipairs(files) do
    -- aliases: local E = H.E (main chunk, never assigned again)
    local aliasOf = {}
    walk(f.ast, function(node, parent, field, depth)
        if node.k == "Local" and depth == 0 then
            for i, d in ipairs(node.names) do
                local e = node.exprs[i]
                if e and d.writes == 0 and e.k == "Index" and e.dot and isHExpr(e.obj) and (i < #node.exprs or #node.names == #node.exprs) then
                    local v = rawget(loadedH, e.key.name)
                    if type(v) == "table" then aliasOf[d] = v; d.enumTable = v; d.enumName = e.key.name end
                end
            end
        end
    end)
    walk(f.ast, function(node, parent, field, depth)
        local t
        if node.k == "Index" and node.dot and isHExpr(node.obj) then
            t = rawget(loadedH, node.key.name)
            if type(t) ~= "table" then t = nil end
        elseif node.k == "Name" and node.decl and aliasOf[node.decl] then
            t = aliasOf[node.decl]
        end
        if not t then return end
        -- how is it used?
        if parent and parent.k == "Index" and field == "obj" then
            return -- E.k or E[k]; writes are found below
        elseif parent and parent.isArgs then
            return -- an argument: judged below
        end
        if depth == 0 and not (parent and parent.k == "Method") then return end -- load time: observed by loading
        enumUnsafe[t] = enumUnsafe[t] or (f.path .. ":" .. node.l)
    end)
    -- arguments of calls: allowed only for read-only functions
    walk(f.ast, function(node, parent, field, depth)
        if node.k == "Call" or node.k == "Method" then
            local fname = node.k == "Call" and node.f.k == "Name" and not node.f.decl and node.f.name
            for _, a in ipairs(node.args) do
                local t
                if a.k == "Index" and a.dot and isHExpr(a.obj) then t = rawget(loadedH, a.key.name)
                elseif a.k == "Name" and a.decl and aliasOf[a.decl] then t = aliasOf[a.decl] end
                if type(t) == "table" and not (fname and READONLY_CALLS[fname]) then
                    enumUnsafe[t] = enumUnsafe[t] or (f.path .. ":" .. node.l .. " (argument)")
                end
            end
        end
        -- written fields
        local targets
        if node.k == "Assign" then targets = node.targets elseif node.k == "FunctionStat" then targets = { node.target } end
        if targets then
            for _, tg in ipairs(targets) do
                if tg.k == "Index" then
                    local o = tg.obj
                    local t
                    if o.k == "Index" and o.dot and isHExpr(o.obj) then t = rawget(loadedH, o.key.name)
                    elseif o.k == "Name" and o.decl and aliasOf[o.decl] then t = aliasOf[o.decl] end
                    if type(t) == "table" then
                        if tg.dot then
                            enumFieldWritten[t] = enumFieldWritten[t] or {}
                            enumFieldWritten[t][tg.key.name] = true
                        elseif depth >= 1 then
                            enumUnsafe[t] = enumUnsafe[t] or (f.path .. ":" .. tg.l .. " (computed key)")
                        end
                    end
                end
            end
        end
    end)
end
-- tests writing fields of H tables: H.X.k = ...
do
    local p = io.popen(TEST_FILES)
    for path in p:lines() do
        local text = readFile(path) or ""
        for tname, fname in text:gmatch("H%.([%a_][%w_]*)%.([%a_][%w_]*)%s*=[^=]") do
            local t = rawget(loadedH, tname)
            if type(t) == "table" then
                enumFieldWritten[t] = enumFieldWritten[t] or {}
                enumFieldWritten[t][fname] = true
            end
        end
    end
    p:close()
end
local function foldableField(tname, fname, fileIndex)
    if not fixedName(tname, fileIndex) then return nil end
    local t = rawget(loadedH, tname)
    if type(t) ~= "table" or enumUnsafe[t] then return nil end
    if getmetatable(t) then return nil end
    if (enumChanged[t] and enumChanged[t][fname]) or (enumFieldWritten[t] and enumFieldWritten[t][fname]) then return nil end
    local v = rawget(t, fname)
    if type(v) ~= "number" then return nil end
    -- there when this file loads (a field added by a later file is nil then)
    if not (fieldFirst[t] and fieldFirst[t][fname] and fieldFirst[t][fname] < fileIndex) then return nil end
    return v
end

---------------------------------------------------------------------------
-- The helpers that may be inlined, checked against their text
---------------------------------------------------------------------------
local HELPERS = {
    isnan = "local function isnan(x) return x ~= x or (x == 0 and x == 1) end",
    stdmax = "function H.stdmax(a, b) if isnan(a) or isnan(b) then return a end if a < b then return b end return a end",
    stdmin = "function H.stdmin(a, b) if isnan(a) or isnan(b) then return a end if b < a then return b end return a end",
    vecPush = "function H.vecPush(v, value) v[v.n] = value v.n = v.n + 1 end",
}
local helperOk = {}
local helperFn = {}
do
    for name, expected in pairs(HELPERS) do
        local fnv = rawget(loadedH, name)
        if type(fnv) == "function" and fixedName(name, #files + 1) then
            local info = debug.getinfo(fnv, "S")
            local src = readFile(info.source:sub(2)) or ""
            local lines = {}
            local i = 0
            for l in (src .. "\n"):gmatch("([^\n]*)\n") do
                i = i + 1
                if i >= info.linedefined and i <= info.lastlinedefined then lines[#lines + 1] = l end
            end
            local text = concat(lines, " "):gsub("%-%-[^\n]*", ""):gsub("%s+", " "):gsub("^ ", ""):gsub(" $", "")
            if text == expected then helperOk[name] = true; helperFn[fnv] = name
            else print("build: H." .. name .. " is not the expected text, not inlined: " .. text) end
        end
    end
end

---------------------------------------------------------------------------
-- Transformations of one file
---------------------------------------------------------------------------
local stats = {}
local function bump(file, what, n)
    stats[what] = stats[what] or { total = 0, files = {} }
    stats[what].total = stats[what].total + (n or 1)
    stats[what].files[file.path] = (stats[what].files[file.path] or 0) + (n or 1)
end

local function isSimpleArg(e)
    if e.k == "Name" and e.decl then return true end
    if e.k == "Number" then return true end
    if e.k == "Unop" and e.op == "-" and e.a.k == "Number" then return true end
    return false
end
local function argPieces(e, l)
    if e.k == "Name" then return { { e.name, l, "name" } } end
    if e.k == "Number" then return { { e.raw, l, "num" } } end
    return { { "-", l, "op" }, { e.a.raw, l, "num" } }
end
local function append(dst, src) for _, x in ipairs(src) do dst[#dst + 1] = x end end
-- (x ~= x or (x == 0 and x == 1)); nil for a literal (never a NaN)
local function isnanPieces(x, l)
    if x.k ~= "Name" then return nil end
    local p = {}
    local X = argPieces(x, l)
    append(p, { { "(", l } }); append(p, X); append(p, { { "~=", l, "op" } }); append(p, X)
    append(p, { { "or", l, "name" }, { "(", l } }); append(p, X); append(p, { { "==", l, "op" }, { "0", l, "num" }, { "and", l, "name" } })
    append(p, X); append(p, { { "==", l, "op" }, { "1", l, "num" }, { ")", l }, { ")", l } })
    return p
end

---------------------------------------------------------------------------
-- Type-driven facts: classes and their methods as loaded, HiGHS's declared
-- member types (tools/cxxfacts.out.lua), members never replaced
---------------------------------------------------------------------------
local TYPES = {}
local function prepareTypes()
    local facts = loadFacts()
    TYPES.facts = facts
    -- class tables reachable from H (T.__index == T)
    local classes, seen, className, classNames = {}, {}, {}, {}
    -- (keys in sorted order: the same build under any interpreter; a class
    -- reachable under several names is named by the smallest)
    local function scan(t, depth, name)
        if rawget(t, "__index") == t then
            classes[t] = true
            if not className[t] or name < className[t] then className[t] = name end
            classNames[t] = classNames[t] or {}
            classNames[t][name] = true
        end
        if seen[t] or depth > 3 then return end
        seen[t] = true
        local keys = {}
        for k, v in pairs(t) do
            if type(v) == "table" and type(k) == "string" then keys[#keys + 1] = k end
        end
        table.sort(keys)
        for _, k in ipairs(keys) do scan(rawget(t, k), depth + 1, k) end
    end
    scan(loadedH, 0, "H")
    -- where each method was defined: "path:line" -> its class table
    -- A function held by more than one table (a mixin copies methods into
    -- another class, Interface.lua into Highs) or by a table that is not a
    -- class has no single class: false. (Every table reachable from H counts,
    -- class or not.)
    local classAt = {}
    for t in pairs(seen) do
        for k, v in pairs(t) do
            if type(v) == "function" then
                local info = debug.getinfo(v, "S")
                local key = info.source:sub(2) .. ":" .. info.linedefined
                local holder = classes[t] and t or false
                if classAt[key] == nil then classAt[key] = holder
                elseif classAt[key] ~= holder then classAt[key] = false end
            end
        end
    end
    TYPES.classAt, TYPES.className, TYPES.classNames = classAt, className, classNames
    -- which class tables own each method name; which are subclassed
    local owners, subclassed = {}, {}
    for t in pairs(seen) do
        for k, v in pairs(t) do
            if type(k) == "string" and type(v) == "function" and classes[t] then
                owners[k] = owners[k] or {}
                owners[k][#owners[k] + 1] = t
            end
        end
        local mt = getmetatable(t)
        if mt then
            if classes[mt] then subclassed[mt] = true end
            if type(mt.__index) == "table" then subclassed[mt.__index] = true end
        end
    end
    -- fields set anywhere other than by `function C:m()`: x.m = e, { m = e }, rawset
    local setElsewhere = {}
    local setOnNamed = {} -- "X.m": m set on the main-chunk table X
    -- locals of a main chunk made by a table constructor
    for _, f in ipairs(files) do
        for _, s in ipairs(f.ast.body) do
            if s.k == "Local" then
                for i, d in ipairs(s.names) do
                    if s.exprs[i] and s.exprs[i].k == "Table" and (i < #s.exprs or #s.names == #s.exprs) then d.initTable = true end
                end
            end
        end
    end
    for _, f in ipairs(files) do
        walk(f.ast, function(node)
            if node.k == "Assign" then
                for _, t in ipairs(node.targets) do
                    if t.k == "Index" and t.dot then
                        -- X.m = e with X a table made by the file's main chunk
                        -- (local X = { ... }, never assigned again): a field of
                        -- that one table, named by X's name (a class table has
                        -- the class's name); anything else: any object's field
                        local o = t.obj
                        local d = o.k == "Name" and o.decl
                        if d and d.fs and d.fs.node == f.ast and d.writes == 0 and d.initTable then
                            setOnNamed[d.name .. "." .. t.key.name] = true
                        else
                            setElsewhere[t.key.name] = true
                        end
                    end
                    -- t["m"] = e; a key computed at run time is not followed (the
                    -- port writes methods through computed keys only while loading,
                    -- which the load observed)
                    if t.k == "Index" and not t.dot and t.key.k == "String" then
                        setElsewhere[loadstring("return " .. t.key.raw)()] = true
                    end
                end
            elseif node.k == "Table" then
                for _, it in ipairs(node.items) do
                    if it.kind == "named" then setElsewhere[it.key] = true end
                end
            end
        end)
    end
    local p = io.popen(TEST_FILES)
    for path in p:lines() do
        local text = readFile(path) or ""
        for name in text:gmatch("[%w_%]%)]%.([%a_][%w_]*)%s*=[^=]") do setElsewhere[name] = true end
        for name in text:gmatch("function%s+[%w_%.]+[:%.]([%a_][%w_]*)%s*%(") do setElsewhere[name] = true end
    end
    p:close()
    TYPES.classes, TYPES.owners, TYPES.subclassed, TYPES.setElsewhere = classes, owners, subclassed, setElsewhere
    TYPES.setOnNamed = setOnNamed
    -- the method's AST: by source and line of definition
    local defAt = {}
    for _, f in ipairs(files) do
        walk(f.ast, function(node)
            if node.k == "FunctionStat" and node.target.k == "Index" then defAt[f.path .. ":" .. node.func.l] = node end
        end)
    end
    TYPES.defAt = defAt
    -- members never replaced after construction
    TYPES.writes = memberWrites()
end

-- the class table T whose methods may be called directly as T.m: owns the
-- name m alone, has no subclass, no metatable, and m is not set anywhere else
local function uniqueMethod(T, m)
    local o = TYPES.owners[m]
    if not o or #o ~= 1 or o[1] ~= T then return false end
    if TYPES.subclassed[T] or getmetatable(T) then return false end
    if TYPES.setElsewhere[m] or TYPES.setElsewhere["[computed]"] then return false end
    return true
end

-- a getter: `function C:m(p...) return E end` with E made of self, the
-- parameters, literals and operators (no call, no function, no other name)
local getterCache = {}
local function getterOf(fnValue)
    if getterCache[fnValue] ~= nil then return getterCache[fnValue] end
    local info = debug.getinfo(fnValue, "S")
    local def = TYPES.defAt[info.source:sub(2) .. ":" .. info.linedefined]
    local result = false
    -- `if type(p1) == "number" then return p1 end return E`: for a receiver
    -- known to be a table (a local of known class) this is E
    local guarded = false
    if def and #def.func.body == 2 and def.func.body[1].k == "If" and def.func.body[2].k == "Return" and not def.func.vararg then
        local s1 = def.func.body[1]
        local p1 = def.func.params[1]
        local c = s1.conds[1]
        if #s1.conds == 1 and not s1.elseBlock and #s1.blocks[1] == 1 and s1.blocks[1][1].k == "Return"
            and #s1.blocks[1][1].exprs == 1 and s1.blocks[1][1].exprs[1].k == "Name" and s1.blocks[1][1].exprs[1].decl == p1
            and c.k == "Binop" and c.op == "==" and c.a.k == "Call" and c.a.f.k == "Name" and c.a.f.name == "type" and not c.a.f.decl
            and #c.a.args == 1 and c.a.args[1].k == "Name" and c.a.args[1].decl == p1
            and c.b.k == "String" and (c.b.raw == '"number"' or c.b.raw == "'number'") and #def.func.body[2].exprs == 1 then
            guarded = true
        end
    end
    -- (--checked: an annotated function keeps its call, so that its claims
    -- are asserted)
    if def and opts.checked and def.func.ann then def = nil end
    if def and (guarded or (#def.func.body == 1 and def.func.body[1].k == "Return" and #def.func.body[1].exprs == 1)) and not def.func.vararg then
        local ret = def.func.body[#def.func.body]
        local params = {}
        for i, d in ipairs(def.func.params) do params[d] = i end
        local ok, selfUses = true, 0
        local function check(e)
            local k = e.k
            if k == "Name" then
                if not (e.decl and params[e.decl]) then ok = false end
                if e.decl and params[e.decl] == 1 then selfUses = selfUses + 1 end
            elseif k == "Number" or k == "String" or k == "Nil" or k == "True" or k == "False" then
            elseif k == "Index" then check(e.obj); if not e.dot then check(e.key) end
            elseif k == "Binop" then check(e.a); check(e.b)
            elseif k == "Unop" or k == "Paren" then check(e.a)
            else ok = false end
        end
        local E = ret.exprs[1]
        check(E)
        if ok then result = { E = E, params = params, nparams = #def.func.params, selfUses = selfUses, guarded = guarded } end
    end
    getterCache[fnValue] = result
    return result
end

-- a copy of the getter's expression with self and the parameters replaced
local function instantiate(g, obj, args, l)
    local LINES = { l = true, keyLine = true, opLine = true, endLine = true, argLine = true, nameLine = true }
    local function copy(e)
        if e.k == "Name" then
            local i = g.params[e.decl]
            local src = i == 1 and obj or args[i - 1]
            if src == nil then return { k = "Nil", l = l } end
            return copy(src)
        end
        local c = {}
        for k, v in pairs(e) do
            if LINES[k] then c[k] = l
            elseif type(v) == "table" and v.k then c[k] = copy(v)
            else c[k] = v end
        end
        return c
    end
    -- the obj and args given here are nodes of the call site: copy them as is
    -- (their Names keep their declarations)
    local function copySite(e)
        local c = {}
        for k, v in pairs(e) do
            if LINES[k] then c[k] = l
            elseif type(v) == "table" and v.k then c[k] = copySite(v)
            else c[k] = v end
        end
        return c
    end
    local saved = copy
    copy = function(e)
        if e.k == "Name" and g.params[e.decl] then
            local i = g.params[e.decl]
            local src = i == 1 and obj or args[i - 1]
            if src == nil then return { k = "Nil", l = l } end
            return copySite(src)
        end
        return saved(e)
    end
    return { k = "Paren", a = copy(g.E), l = l, endLine = l }
end

local function isPureNode(e)
    return (e.k == "Name" and e.decl ~= nil and not e.decl.upWrites and e.decl.writes == 0)
        or e.k == "Number" or e.k == "String" or e.k == "Nil" or e.k == "True" or e.k == "False"
end

-- devirt: in a method of class C, self:m(...) becomes C.m(self, ...) when C
-- alone has m; a getter is inlined there and at obj.member:m(...) for members
-- HiGHS declares as objects of a class and the port never replaces
local function typePass(f)
    local count = 0
    -- x:m(...) with x a local of known class K and m a getter of K
    walk(f.ast, function(n2)
        if n2.k ~= "Method" or n2.form ~= "paren" then return end
        local o = n2.obj
        if not (o.k == "Name" and o.decl and o.decl.cls and not o.decl.upWrites) then return end
        local K = o.decl.cls
        if getmetatable(K) or TYPES.subclassed[K] or TYPES.setElsewhere[n2.name] then return end
        local mfn = rawget(K, n2.name)
        if type(mfn) ~= "function" then return end
        local g = getterOf(mfn)
        if not g then return end
        for _, a in ipairs(n2.args) do if not isPureNode(a) then return end end
        if #n2.args > g.nparams - 1 then return end
        -- the receiver is read as often as E reads it: a local, so no effect
        replaceNode(n2, instantiate(g, o, n2.args, n2.l))
        bump(f, "devirt: getter of a local of known class inlined")
        return false
    end)
    walk(f.ast, function(node, parent, field, depth, fn)
        if node.k ~= "FunctionStat" or not node.isMethod then return end
        local target = node.target
        if target.obj.k ~= "Name" then return end
        local T = TYPES.classAt[f.path .. ":" .. node.func.l]
        if not T then return end
        -- the local the method was defined through is that class table, under
        -- one of its names
        local cname = target.obj.name
        if not (TYPES.classNames[T] and TYPES.classNames[T][cname]) then return end
        if rawget(T, target.key.name) == nil then return end
        local selfDecl = node.func.params[1]
        if selfDecl.writes > 0 or selfDecl.upWrites then return end
        local classDecl = target.obj.decl
        -- the class's name must not be shadowed anywhere in the method
        walk(node.func, function(n3)
            local function chk(d) if d.name == cname then classDecl = nil end end
            if n3.k == "Local" then for _, d in ipairs(n3.names) do chk(d) end
            elseif n3.k == "LocalFunction" then chk(n3.decl)
            elseif n3.k == "Function" then for _, d in ipairs(n3.params) do chk(d) end
            elseif n3.k == "NumFor" then chk(n3.var)
            elseif n3.k == "GenFor" then for _, d in ipairs(n3.vars) do chk(d) end end
        end)
        local cfacts = TYPES.facts[cname]
        local parentFn = {}
        walk(node.func, function(n3, p3, f3, d3, fn3)
            if n3.k == "Function" and n3 ~= node.func then parentFn[n3] = fn3 end
        end)
        local function upvalueRoom(fn3)
            while fn3 do
                if fn3.fs.nupvals >= 59 then return false end
                if fn3 == node.func then return true end
                fn3 = parentFn[fn3]
            end
            return true
        end
        walk(node.func, function(n2, p2, f2, d2, fn2)
            if n2.k ~= "Method" then return end
            local obj = n2.obj
            local K, objIsSelf
            if obj.k == "Name" and obj.decl == selfDecl then
                K = T; objIsSelf = true
            elseif obj.k == "Index" and obj.dot and obj.obj.k == "Name" and obj.obj.decl == selfDecl and cfacts then
                local m = cfacts.members[obj.key.name]
                local w = TYPES.writes[obj.key.name]
                if m and m.kind == "object" and m.class and not (w and (w.anyClass or w.byClass[cname])) then
                    local cand = rawget(loadedH, m.class)
                    if type(cand) == "table" and TYPES.classes[cand] then K = cand end
                end
            end
            if not K or not uniqueMethod(K, n2.name) then return end
            local mfn = rawget(K, n2.name)
            if type(mfn) ~= "function" then return end
            local g = getterOf(mfn)
            local argsPure = true
            for _, a in ipairs(n2.args) do if not isPureNode(a) then argsPure = false end end
            if g and argsPure and #n2.args <= g.nparams - 1 and n2.form == "paren"
                and (isPureNode(obj) or (obj.k == "Name" and obj.decl == selfDecl) or g.selfUses == 1 or (obj.k == "Index" and obj.obj.decl == selfDecl)) then
                replaceNode(n2, instantiate(g, obj, n2.args, n2.l))
                bump(f, "devirt: getter inlined")
                count = count + 1
                return false
            end
            if objIsSelf and classDecl and classDecl.writes == 0 and not classDecl.upWrites and upvalueRoom(fn2) then
                local args = { obj }
                for _, a in ipairs(n2.args) do args[#args + 1] = a end
                local l = n2.l
                replaceNode(n2, { k = "Call", f = { k = "Index", obj = { k = "Name", name = cname, decl = classDecl, l = l },
                    key = { k = "String", raw = '"' .. n2.name .. '"', l = l, name = n2.name }, dot = true, l = l, keyLine = l },
                    args = args, form = "paren", l = l, argLine = n2.argLine or l, endLine = n2.endLine or l })
                bump(f, "devirt: self:m() called directly")
                count = count + 1
            end
        end)
    end)
    return count
end

-- hoist: in a method of class C (a class table with no metatable), a loop's
-- reads of self.m, where HiGHS declares m a vector or an object member of C
-- and the port never replaces a member of that name after construction (nor
-- does this method assign any .m), become reads of a local set just before
-- the loop: the table is the same one all through the loop
local function hoistPass(f)
    local taken = {}
    for w in f.src:gmatch("[%a_][%w_]*") do taken[w] = true end
    local n = 0
    local function newName()
        repeat n = n + 1 until not taken["_m" .. n]
        return "_m" .. n
    end
    if TYPES.writes["*"] then return end
    walk(f.ast, function(node, parent, field, depth, fn)
        if node.k ~= "FunctionStat" or not node.isMethod or node.target.obj.k ~= "Name" then return end
        local T = TYPES.classAt[f.path .. ":" .. node.func.l]
        if not T or getmetatable(T) then return end
        local cname = node.target.obj.name
        if not (TYPES.classNames[T] and TYPES.classNames[T][cname]) then return end
        local cfacts = TYPES.facts[cname]
        if not cfacts then return end
        local selfDecl = node.func.params[1]
        if selfDecl.writes > 0 or selfDecl.upWrites then return end
        -- members this method assigns, under any object
        local assigned = {}
        walk(node.func, function(n2)
            if n2.k == "Assign" then
                for _, t in ipairs(n2.targets) do if t.k == "Index" and t.dot then assigned[t.key.name] = true end end
            end
        end)
        local function qualifies(m)
            local info = cfacts.members[m]
            if not info or (info.kind ~= "vector" and info.kind ~= "object") then return false end
            local w = TYPES.writes[m]
            if w and (w.anyClass or w.byClass[cname]) then return false end
            return not assigned[m]
        end
        -- functions of the method, for the limits
        local parentFn = {}
        walk(node.func, function(n3, p3, f3, d3, fn3)
            if n3.k == "Function" and n3 ~= node.func then parentFn[n3] = fn3 end
        end)
        local addedLocals = {}
        -- outermost loops: their statement lists and position
        local function visitBlock(list, fnOfList)
            local i = 1
            while i <= #list do
                local s = list[i]
                local k = s.k
                if k == "NumFor" or k == "GenFor" or k == "While" or k == "Repeat" then
                    -- the reads of self.m in the loop (body, and a while/until condition)
                    local reads = {}
                    local order = {}
                    local function collect(root)
                        walk(root, function(n4, p4, f4, d4, fn4)
                            if n4.k == "Index" and n4.dot and not n4.isTarget and n4.obj.k == "Name" and n4.obj.decl == selfDecl
                                and qualifies(n4.key.name) then
                                local m = n4.key.name
                                if not reads[m] then reads[m] = {}; order[#order + 1] = m end
                                -- (walk calls the root its function: that is fnOfList)
                                reads[m][#reads[m] + 1] = { node = n4, fn = (fn4 == root) and fnOfList or fn4 }
                            end
                        end)
                    end
                    for _, st in ipairs(s.body) do collect(st) end
                    if k == "While" or k == "Repeat" then collect(s.cond) end
                    local inserted = 0
                    for _, m in ipairs(order) do
                        local sites = reads[m]
                        -- locals limit in the function holding the loop; upvalues of
                        -- the closures that read it
                        local ok = (fnOfList.fs.maxActive + (addedLocals[fnOfList] or 0)) < 190
                        for _, site in ipairs(sites) do
                            local g = site.fn
                            while ok and g and g ~= fnOfList do
                                if g.fs.nupvals >= 59 then ok = false end
                                g = parentFn[g]
                            end
                        end
                        if ok then
                            local name = newName()
                            local d = { name = name, line = s.l, writes = 0, reads = 0 }
                            for _, site in ipairs(sites) do
                                replaceNode(site.node, { k = "Name", name = name, decl = d, l = site.node.l })
                            end
                            table.insert(list, i, { k = "Local", names = { d }, l = s.l, eqLine = s.l, exprs = {
                                { k = "Index", obj = { k = "Name", name = selfDecl.name, decl = selfDecl, l = s.l },
                                  key = { k = "String", raw = '"' .. m .. '"', l = s.l, name = m }, dot = true, l = s.l, keyLine = s.l } } })
                            i = i + 1
                            inserted = inserted + 1
                            addedLocals[fnOfList] = (addedLocals[fnOfList] or 0) + 1
                            bump(f, "hoist: self.member loads out of a loop", #sites)
                            bump(f, "hoist: locals added")
                        end
                    end
                    i = i + 1
                else
                    -- loops further in: inside if/do blocks and nested functions
                    local function sub(b, fnB) visitBlock(b, fnB) end
                    if k == "If" then
                        for _, b in ipairs(s.blocks) do sub(b, fnOfList) end
                        if s.elseBlock then sub(s.elseBlock, fnOfList) end
                    elseif k == "Do" then sub(s.body, fnOfList) end
                    -- functions defined in this statement
                    walk(s, function(n5)
                        if n5.k == "Function" then sub(n5.body, n5); return false end
                    end)
                    i = i + 1
                end
            end
        end
        visitBlock(node.func.body, node.func)
    end)
end

-- (--checked) the calls of the assertions: __ilp.chk(...), __ilp.ret(...),
-- __ilp a local of each instrumented file
local ilpDecls = {} -- per file: the decl of the local __ilp
local function ilpName(f, l) return { k = "Name", name = "__ilp", decl = ilpDecls[f], l = l } end
local function ilpCall(f, fname, args, l)
    return { k = "Call", f = { k = "Index", obj = ilpName(f, l), key = { k = "String", raw = '"' .. fname .. '"', l = l, name = fname }, dot = true, l = l, keyLine = l },
        args = args, form = "paren", l = l, argLine = l, endLine = l }
end
local function strNode(s, l) return { k = "String", raw = format("%q", s), l = l } end
-- a block that cannot end without a return
local function endsInReturn(body)
    local last = body[#body]
    if not last then return false end
    if last.k == "Return" then return true end
    if last.k == "Do" then return endsInReturn(last.body) end
    if last.k == "If" and last.elseBlock then
        for _, b in ipairs(last.blocks) do if not endsInReturn(b) then return false end end
        return endsInReturn(last.elseBlock)
    end
    return false
end

-- inlinefn: a call of a small local function of the same file, made as a
-- statement (`f(...)`, `local a, b = f(...)`, `a, b = f(...)` with local or
-- t.k targets, `return f(...)`), becomes the function's body in a do block:
-- the arguments are given to the parameters (renamed) in one local
-- statement, the body runs, and its final return's values go where the
-- call's went. The function must be a `local function` never assigned
-- again, not recursive, without varargs, nested functions, or a return
-- anywhere but as its last statement; at most 15 statements.
local INLINE_MAX_STATEMENTS = 15
local function inlineFnPass(f)
    local ast = f.ast
    local taken = {}
    for w in f.src:gmatch("[%a_][%w_]*") do taken[w] = true end
    local counter = 0
    local function fresh(base)
        local name
        repeat counter = counter + 1; name = "_i" .. counter .. "_" .. base until not taken[name]
        taken[name] = true
        return name
    end
    -- candidate functions
    local cands = {}
    local clone -- (defined below)
    -- the conditions on a function body; d its local (for recursion) or nil;
    -- mname the method's name (a call of a method of that name is taken as
    -- recursion); maxCount the size limit
    local function analyse(fnode, d, mname, maxCount)
        if fnode.vararg then return nil end
        local body = fnode.body
        if #body == 0 or body[#body].k ~= "Return" then return nil end
        local ok, count, returns = true, 0, 0
        local free = {}
        local own = {}
        for _, p in ipairs(fnode.params) do own[p] = true end
        walk(fnode, function(n2)
            if n2 == fnode then return end
            local k = n2.k
            if k == "Function" or k == "Vararg" or k == "LocalFunction" or k == "Raw" or k == "RawStat" then ok = false end
            if k == "Return" then returns = returns + 1 end
            if k == "Local" then for _, x in ipairs(n2.names) do own[x] = true end end
            if k == "NumFor" then own[n2.var] = true end
            if k == "GenFor" then for _, x in ipairs(n2.vars) do own[x] = true end end
            if k == "Method" and mname and n2.name == mname then ok = false end
            if k == "Name" then
                if d and n2.decl == d then ok = false end
                if n2.decl and not own[n2.decl] then free[n2.decl] = true end
                if not n2.decl then free[n2.name] = true end -- a global
            end
            if k == "Local" or k == "Assign" or k == "CallStat" or k == "If" or k == "Do" or k == "While"
                or k == "Repeat" or k == "NumFor" or k == "GenFor" or k == "Return" or k == "Break" then count = count + 1 end
        end)
        for _, s in ipairs(body) do if s.k == "Break" then ok = false end end
        if ok and returns == 1 and count <= maxCount then return { fn = fnode, free = free } end
        return nil
    end
    -- methods of a known class K, inlined at x:m(...) for a local x of class
    -- K; from another file only if the body uses no local of its own file
    local methodCands = {}
    local function methodCand(K, m)
        local key = tostring(K) .. ":" .. m
        if methodCands[key] ~= nil then return methodCands[key] end
        local result = false
        local fnv = rawget(K, m)
        if type(fnv) == "function" and not getmetatable(K) and not TYPES.setElsewhere[m] and not TYPES.subclassed[K] then
            local info = debug.getinfo(fnv, "S")
            local def = TYPES.defAt[info.source:sub(2) .. ":" .. info.linedefined]
            if def and #def.func.params >= 1 then
                local c = analyse(def.func, nil, m, 25)
                if c then
                    local sameFile = info.source:sub(2) == f.path
                    for decl in pairs(c.free) do if type(decl) == "table" and not sameFile then c = nil; break end end
                    if c then
                        c.body = clone(def.func.body, {}, nil)
                        c.method = true
                        result = c
                    end
                end
            end
        end
        methodCands[key] = result
        return result
    end
    walk(ast, function(node, parent, field, depth)
        if node.k ~= "LocalFunction" then return end
        local d, fnode = node.decl, node.func
        if d.writes > 0 or d.upWrites or fnode.vararg then return end
        local c = analyse(fnode, d, nil, INLINE_MAX_STATEMENTS)
        if c then c.node = node; cands[d] = c end
    end)

    -- names declared anywhere in a function and the functions around it
    local parentFn = {}
    walk(ast, function(n, p, fld, depth, fn) if n.k == "Function" and n ~= ast then parentFn[n] = fn end end)
    local declaredIn = {}
    local function namesOf(fnode)
        if declaredIn[fnode] then return declaredIn[fnode] end
        local s = {}
        walk(fnode, function(n)
            if n.k == "Local" then for _, x in ipairs(n.names) do s[x.name] = true end
            elseif n.k == "LocalFunction" then s[n.decl.name] = true
            elseif n.k == "Function" then for _, x in ipairs(n.params) do s[x.name] = true end
            elseif n.k == "NumFor" then s[n.var.name] = true
            elseif n.k == "GenFor" then for _, x in ipairs(n.vars) do s[x.name] = true end end
        end)
        declaredIn[fnode] = s
        return s
    end
    -- declarations per name directly in a function (not in nested ones)
    local countCache = {}
    local function countIn(fnode)
        if countCache[fnode] then return countCache[fnode] end
        local s = {}
        local function add(nm) s[nm] = (s[nm] or 0) + 1 end
        walk(fnode, function(n, p, fld, depth, fn)
            if n.k == "Function" and n ~= fnode then return false end
            if n.k == "Local" then for _, x in ipairs(n.names) do add(x.name) end
            elseif n.k == "LocalFunction" then add(n.decl.name)
            elseif n.k == "NumFor" then add(n.var.name)
            elseif n.k == "GenFor" then for _, x in ipairs(n.vars) do add(x.name) end end
        end)
        if fnode ~= ast then for _, x in ipairs(fnode.params) do add(x.name) end end
        countCache[fnode] = s
        return s
    end
    -- a free name of the body means the same at the call site: no function
    -- from the call site out to the function's own level declares the name
    local function sameMeaning(c, siteFn)
        local g = siteFn
        local defFn = nil
        for decl in pairs(c.free) do
            local nm = type(decl) == "string" and decl or decl.name
            local g2 = siteFn
            while g2 do
                if type(decl) == "table" and g2 == decl.fs.node then
                    -- in its own function: declared there once only
                    if (countIn(g2)[nm] or 0) > 1 then return false end
                    break
                end
                if namesOf(g2)[nm] then return false end
                g2 = parentFn[g2]
            end
        end
        return true
    end

    local LINES = { l = true, keyLine = true, opLine = true, endLine = true, argLine = true, nameLine = true, eqLine = true,
        doLine = true, inLine = true, untilLine = true, elseLine = true, varLine = true, closeLine = true, varargLine = true }
    clone = function(node, rename, l)
        if type(node) ~= "table" then return node end
        if node.k == "Name" then
            local d = node.decl and rename[node.decl]
            -- a parameter bound to a function literal: the literal itself
            if d and d.literal then return d.literal end
            if d then return { k = "Name", name = d.name, decl = d, l = l } end
            return { k = "Name", name = node.name, decl = node.decl, l = l }
        end
        local c = {}
        for key, v in pairs(node) do
            if LINES[key] then c[key] = l
            elseif key == "names" or key == "vars" then
                local list = {}
                for i, d in ipairs(v) do list[i] = rename[d] or d end
                c[key] = list
            elseif key == "var" then c[key] = rename[v] or v
            elseif key == "lines" or key == "elseifLines" then
                local t = {}
                for i in pairs(v) do t[i] = l end
                c[key] = t
            elseif type(v) == "table" then c[key] = clone(v, rename, l)
            else c[key] = v end
        end
        return c
    end

    local function namesInExprs(list, set)
        for _, e in ipairs(list) do
            walk(e, function(n) if n.k == "Name" then set[n.name] = true end end)
        end
        return set
    end

    -- the bodies as they are now: a function inlined into another one changes
    -- that one's body, not the copy inlined elsewhere
    for _, c in pairs(cands) do c.body = clone(c.fn.body, {}, nil) end

    local blocks = {}
    walk(ast, function(node, parent, field, depth, fn)
        local k = node.k
        if k == "Function" then blocks[#blocks + 1] = { node.body, node }
        elseif k == "Do" or k == "While" or k == "Repeat" or k == "NumFor" or k == "GenFor" then blocks[#blocks + 1] = { node.body, fn }
        elseif k == "If" then
            for _, b in ipairs(node.blocks) do blocks[#blocks + 1] = { b, fn } end
            if node.elseBlock then blocks[#blocks + 1] = { node.elseBlock, fn } end
        end
    end)
    local addedUp = {}

    -- Lambda inlining. (1) A call of a function literal made as a statement,
    -- (function(p) BODY end)(args), is BODY in a do block with `local p =
    -- args`, when BODY has no return (none of its own) and no varargs: the
    -- same statements run at the same moment on the same variables, and no
    -- closure is made. (2) A method call made as a statement whose receiver's
    -- class is known (self in a method of a class, a member HiGHS declares as
    -- an object of a class and the port never replaces, a local of known
    -- class), with a function literal among its arguments: the method's body
    -- (no return, at most 15 statements, no closure of its own) inlined with
    -- the parameter that receives the literal replaced by the literal, if
    -- that parameter is used once, as the function of a call or as an
    -- argument. Repeated, a chain such as forEachMove -> forEachVarMove ->
    -- f(move) ends in (1).
    local fnRemap, fnExtra = {}, {}
    local function realFn(g)
        while fnRemap[g] do g = fnRemap[g] end
        return g
    end
    -- self parameters of the methods of known classes
    walk(ast, function(node)
        if node.k == "FunctionStat" and node.isMethod and node.target.obj.k == "Name" then
            local T = TYPES.classAt and TYPES.classAt[f.path .. ":" .. node.func.l]
            local d = node.func.params[1]
            -- only a method defined on the class table itself, under one of its
            -- names (Interface.lua defines methods on a table M and copies
            -- them into Highs, and tests apply them to stand-ins)
            if T and TYPES.classNames[T] and TYPES.classNames[T][node.target.obj.name]
                and d.writes == 0 and not d.upWrites and not d.cls then d.cls = T end
        end
    end)
    local classByName = {}
    if TYPES.className then
        for t, nm in pairs(TYPES.className) do
            if classByName[nm] == nil then classByName[nm] = t else classByName[nm] = false end
        end
    end
    local function noReturn(body)
        local ok = true
        walk({ k = "Do", body = body }, function(n)
            if n.k == "Function" then return false end
            if n.k == "Return" or n.k == "Vararg" then ok = false end
        end)
        return ok
    end
    local function tryBeta(list, i, siteFn, extra)
        local s = list[i]
        if s.k ~= "CallStat" or s.call.k ~= "Call" or s.call.form ~= "paren" then return false end
        local F = s.call.f
        while F.k == "Paren" do F = F.a end
        if F.k ~= "Function" or F.vararg or not noReturn(F.body) then return false end
        local realSite = realFn(siteFn)
        if realSite.fs.maxActive + extra + F.fs.maxActive + 2 > 190 then return false end
        local l = s.l
        local args = s.call.args
        local names = {}
        for _, d in ipairs(F.params) do names[#names + 1] = d end
        if #names == 0 and #args > 0 then names[1] = { name = fresh("arg"), line = l, writes = 0, reads = 0 } end
        if #names > 0 then table.insert(F.body, 1, { k = "Local", names = names, exprs = args, l = l, eqLine = l }) end
        list[i] = { k = "Do", body = F.body, l = l, endLine = F.endLine or l }
        fnRemap[F] = realSite
        fnExtra[F] = extra + F.fs.maxActive
        bump(f, "lambda: function literal called in place")
        return true
    end
    local function receiverClass(o)
        if o.k == "Name" and o.decl and o.decl.cls and not o.decl.upWrites then return o.decl.cls end
        if o.k == "Index" and o.dot and o.obj.k == "Name" and o.obj.decl and o.obj.decl.cls and not o.obj.decl.upWrites then
            local T = o.obj.decl.cls
            local cf = TYPES.facts and TYPES.facts[TYPES.className[T]]
            local m = cf and cf.members[o.key.name]
            local w = TYPES.writes and TYPES.writes[o.key.name]
            if m and m.kind == "object" and m.class and not (w and (w.anyClass or w.byClass[TYPES.className[T]])) then
                local K = classByName[m.class]
                if K then return K end
            end
        end
        return nil
    end
    local function tryHof(list, i, siteFn, extra)
        local s = list[i]
        if s.k ~= "CallStat" or s.call.k ~= "Method" or s.call.form ~= "paren" then return false end
        local call = s.call
        local hasLit = false
        for _, a in ipairs(call.args) do if a.k == "Function" then hasLit = true end end
        if not hasLit then return false end
        local K = receiverClass(call.obj)
        if not K or not TYPES.classes[K] or getmetatable(K) or TYPES.subclassed[K] or TYPES.setElsewhere[call.name] then return false end
        local fnv = rawget(K, call.name)
        if type(fnv) ~= "function" then return false end
        local info = debug.getinfo(fnv, "S")
        local def = TYPES.defAt[info.source:sub(2) .. ":" .. info.linedefined]
        if not def or not def.isMethod then return false end
        local fnode = def.func
        if fnode.vararg or #call.args > #fnode.params - 1 then return false end
        -- the body: no return, no closure, small; its free locals in this file
        local ok, count, free = true, 0, {}
        local own = {}
        for _, p in ipairs(fnode.params) do own[p] = true end
        local uses = {}
        walk({ k = "Do", body = fnode.body }, function(n, p, fld)
            local k = n.k
            if k == "Function" or k == "Return" or k == "Vararg" or k == "Raw" or k == "RawStat" or k == "LocalFunction" then ok = false end
            if k == "Local" then for _, x in ipairs(n.names) do own[x] = true end end
            if k == "NumFor" then own[n.var] = true end
            if k == "GenFor" then for _, x in ipairs(n.vars) do own[x] = true end end
            if k == "Name" then
                if n.decl and own[n.decl] then
                    uses[n.decl] = uses[n.decl] or {}
                    uses[n.decl][#uses[n.decl] + 1] = { node = n, parent = p, field = fld }
                elseif n.decl then free[n.decl] = true
                else free[n.name] = true end
            end
            if k == "Local" or k == "Assign" or k == "CallStat" or k == "If" or k == "Do" or k == "While"
                or k == "Repeat" or k == "NumFor" or k == "GenFor" or k == "Break" then count = count + 1 end
        end)
        for _, st in ipairs(fnode.body) do if st.k == "Break" then ok = false end end
        if not ok or count > INLINE_MAX_STATEMENTS then return false end
        local sameFile = info.source:sub(2) == f.path
        for decl in pairs(free) do if type(decl) == "table" and not sameFile then return false end end
        if not sameMeaning({ free = free }, realFn(siteFn)) then return false end
        -- each parameter given a literal: used once, called or passed on
        for j, a in ipairs(call.args) do
            if a.k == "Function" then
                local pd = fnode.params[j + 1]
                local u = uses[pd]
                if pd.writes > 0 or not u or #u ~= 1 then return false end
                local p = u[1].parent
                local isCallee = p and p.k == "Call" and u[1].field == "f"
                local isArg = p and p.isArgs
                if not (isCallee or isArg) then return false end
            end
        end
        local realSite = realFn(siteFn)
        if realSite.fs.maxActive + extra + fnode.fs.maxActive + 2 > 190 then return false end
        -- upvalues the site gains (free locals of the method's file)
        local nu = 0
        for decl in pairs(free) do if type(decl) == "table" and decl.fs ~= realSite.fs and not realSite.fs.upvals[decl] then nu = nu + 1 end end
        if realSite.fs.nupvals + (addedUp[realSite] or 0) + nu > 58 then return false end
        local l = s.l
        local rename = {}
        for j, d in ipairs(fnode.params) do
            local a = j == 1 and call.obj or call.args[j - 1]
            if a and a.k == "Function" then rename[d] = { literal = a }
            else rename[d] = { name = fresh(d.name), line = l, writes = d.writes, reads = 0, upWrites = d.upWrites } end
        end
        rename[fnode.params[1]].cls = K
        walk({ k = "Do", body = fnode.body }, function(n2)
            local function rn(d) rename[d] = rename[d] or { name = fresh(d.name), line = l, writes = d.writes, reads = 0, upWrites = d.upWrites } end
            if n2.k == "Local" then for _, d in ipairs(n2.names) do rn(d) end
            elseif n2.k == "NumFor" then rn(n2.var)
            elseif n2.k == "GenFor" then for _, d in ipairs(n2.vars) do rn(d) end end
        end)
        local names, exprs = {}, {}
        for j, d in ipairs(fnode.params) do
            local a = j == 1 and call.obj or call.args[j - 1]
            if not (a and a.k == "Function") then
                names[#names + 1] = rename[d]
                exprs[#exprs + 1] = a or { k = "Nil", l = l }
            end
        end
        local inner = { { k = "Local", names = names, exprs = exprs, l = l, eqLine = l } }
        for _, st in ipairs(fnode.body) do inner[#inner + 1] = clone(st, rename, l) end
        list[i] = { k = "Do", body = inner, l = l, endLine = l }
        addedUp[realSite] = (addedUp[realSite] or 0) + nu
        for decl in pairs(free) do if type(decl) == "table" then realSite.fs.upvals[decl] = true end end
        blocks[#blocks + 1] = { inner, siteFn, extra + fnode.fs.maxActive }
        bump(f, "lambda: method with a function argument inlined")
        return true
    end

    for _, bl in ipairs(blocks) do
        local list, siteFn = bl[1], bl[2]
        local extraHere = (bl[3] or 0) + (fnExtra[siteFn] or 0)
        local i = 1
        local budget = 200
        while i <= #list and budget > 0 do
          if opts.on.lambda and (tryBeta(list, i, siteFn, extraHere) or tryHof(list, i, siteFn, extraHere)) then
            budget = budget - 1
            -- (the inlined method body is visited as a block of its own, later;
            -- a literal's body is its own list, collected already, visited later
            -- as part of the site's function)
            i = i + 1
          else
            local s = list[i]
            local call, form
            if s.k == "CallStat" and s.call.k == "Call" then call, form = s.call, "stat"
            elseif s.k == "Local" and #s.exprs == 1 and s.exprs[1].k == "Call" then call, form = s.exprs[1], "local"
            elseif s.k == "Assign" and (s.exprs or error("Assign without exprs at " .. f.path .. ":" .. tostring(s.l) .. " " .. tostring(s.targets and #s.targets))) and #s.exprs == 1 and s.exprs[1].k == "Call" then call, form = s.exprs[1], "assign"
            elseif s.k == "Return" and #s.exprs == 1 and s.exprs[1].k == "Call" then call, form = s.exprs[1], "return" end
            if not call then
                if s.k == "CallStat" and s.call.k == "Method" then call, form = s.call, "stat"
                elseif s.k == "Local" and #s.exprs == 1 and s.exprs[1].k == "Method" then call, form = s.exprs[1], "local"
                elseif s.k == "Assign" and #s.exprs == 1 and s.exprs[1].k == "Method" then call, form = s.exprs[1], "assign"
                elseif s.k == "Return" and #s.exprs == 1 and s.exprs[1].k == "Method" then call, form = s.exprs[1], "return" end
            end
            local c
            if call and call.k == "Method" then
                -- x:m(...) with x a local of known class: m's body, self = x
                local o = call.obj
                if call.form == "paren" and o.k == "Name" and o.decl and o.decl.cls then
                    c = methodCand(o.decl.cls, call.name)
                    if c then
                        local args = { o }
                        for _, a in ipairs(call.args) do args[#args + 1] = a end
                        call = { k = "Call", args = args, form = "paren", l = call.l }
                    end
                end
            else
                c = call and call.form == "paren" and call.f.k == "Name" and call.f.decl and cands[call.f.decl]
            end
            local done = false
            if c and opts.on.inlinefn and c.fn ~= siteFn and #call.args <= #c.fn.params and sameMeaning(c, siteFn) then
                local ok = true
                local l = s.l
                if form == "assign" then
                    for _, t in ipairs(s.targets) do
                        local pure = (t.k == "Name" and t.decl and not t.decl.upWrites)
                            or (t.k == "Index" and t.obj.k == "Name" and t.obj.decl and not t.obj.decl.upWrites
                                and (t.dot or t.key.k == "Number" or t.key.k == "String" or (t.key.k == "Name" and t.key.decl and not t.key.decl.upWrites)))
                        if not pure then ok = false end
                    end
                end
                local targetNames = {}
                if form == "local" then
                    for _, d in ipairs(s.names) do targetNames[d.name] = true end
                    -- the new locals are declared before the arguments run: the
                    -- arguments and the body must not name them
                    local used = namesInExprs(call.args, {})
                    for nm in pairs(c.free) do used[type(nm) == "string" and nm or nm.name] = true end
                    for nm in pairs(targetNames) do if used[nm] then ok = false end end
                end
                -- limits: upvalues of the site's function and of every function
                -- between it and where the free locals live; active locals
                local newUps = {}
                for decl in pairs(c.free) do
                    if type(decl) == "table" then
                        local g = siteFn
                        while g and g ~= decl.fs.node do
                            if not g.fs.upvals[decl] then newUps[g] = (newUps[g] or 0) + 1 end
                            g = parentFn[g]
                        end
                    end
                end
                for g, nu in pairs(newUps) do
                    if g.fs.nupvals + (addedUp[g] or 0) + nu > 58 then ok = false end
                end
                local extra = bl[3] or 0
                if siteFn.fs.maxActive + extra + c.fn.fs.maxActive + #c.fn.params + (s.names and #s.names or 0) + 2 > 190 then ok = false end
                if ok then
                    local rename = {}
                    for _, d in ipairs(c.fn.params) do rename[d] = { name = fresh(d.name), line = l, writes = d.writes, reads = 0, upWrites = d.upWrites } end
                    walk({ k = "Do", body = c.body }, function(n2)
                        local function rn(d) rename[d] = rename[d] or { name = fresh(d.name), line = l, writes = d.writes, reads = 0, upWrites = d.upWrites } end
                        if n2.k == "Local" then for _, d in ipairs(n2.names) do rn(d) end
                        elseif n2.k == "NumFor" then rn(n2.var)
                        elseif n2.k == "GenFor" then for _, d in ipairs(n2.vars) do rn(d) end end
                    end)
                    local inner = {}
                    if #c.fn.params > 0 then
                        local names = {}
                        for j, d in ipairs(c.fn.params) do names[j] = rename[d] end
                        local args = {}
                        for j, a in ipairs(call.args) do args[j] = a end
                        inner[#inner + 1] = { k = "Local", names = names, exprs = args, l = l, eqLine = l }
                    end
                    local body = c.body
                    for j = 1, #body - 1 do inner[#inner + 1] = clone(body[j], rename, l) end
                    local ret = clone(body[#body], rename, l)
                    local out = {}
                    if form == "stat" then
                        -- the values are discarded but still computed
                        local keep = {}
                        for _, e in ipairs(ret.exprs) do
                            if not (e.k == "Name" or e.k == "Number" or e.k == "String" or e.k == "Nil" or e.k == "True" or e.k == "False") then keep[#keep + 1] = e end
                        end
                        if #keep > 0 then
                            local ds = {}
                            for j = 1, #keep do ds[j] = { name = fresh("r"), line = l, writes = 0, reads = 0 } end
                            inner[#inner + 1] = { k = "Local", names = ds, exprs = keep, l = l, eqLine = l }
                        end
                        out[1] = { k = "Do", body = inner, l = l, endLine = l }
                    elseif form == "return" then
                        inner[#inner + 1] = ret
                        out[1] = { k = "Do", body = inner, l = l, endLine = l }
                    elseif form == "local" then
                        inner[#inner + 1] = { k = "Assign", targets = (function()
                            local t = {}
                            for j, d in ipairs(s.names) do t[j] = { k = "Name", name = d.name, decl = d, l = l, isTarget = true } end
                            return t
                        end)(), exprs = ret.exprs, l = l, eqLine = l }
                        out[1] = { k = "Local", names = s.names, exprs = {}, l = l }
                        out[2] = { k = "Do", body = inner, l = l, endLine = l }
                    else -- assign
                        inner[#inner + 1] = { k = "Assign", targets = s.targets, exprs = ret.exprs, l = l, eqLine = s.eqLine or l }
                        out[1] = { k = "Do", body = inner, l = l, endLine = l }
                    end
                    -- (--checked) the callee's claims on its return values, on
                    -- the locals that received them
                    if ret.checkRet and (form == "local" or form == "assign") then
                        local vals, allNames = {}, true
                        local tl = form == "local" and s.names or s.targets
                        for j, t in ipairs(tl) do
                            if form == "local" then vals[j] = { k = "Name", name = t.name, decl = t, l = l }
                            elseif t.k == "Name" then vals[j] = { k = "Name", name = t.name, decl = t.decl, l = l }
                            else allNames = false end
                        end
                        if allNames then
                            local args = { strNode(ret.checkRet.site, l), strNode(ret.checkRet.spec, l) }
                            for _, v in ipairs(vals) do args[#args + 1] = v end
                            inner[#inner + 1] = { k = "CallStat", l = l, call = ilpCall(f, "ret", args, l) }
                        end
                    end
                    table.remove(list, i)
                    for j = #out, 1, -1 do table.insert(list, i, out[j]) end
                    for g, nu in pairs(newUps) do addedUp[g] = (addedUp[g] or 0) + nu end
                    for decl in pairs(c.free) do
                        if type(decl) == "table" then
                            local g = siteFn
                            while g and g ~= decl.fs.node do g.fs.upvals[decl] = true; g = parentFn[g] end
                        end
                    end
                    bump(f, "inlinefn: local function call inlined")
                    -- the inner block is visited too (calls in the body), its
                    -- locals on top of the ones active here
                    blocks[#blocks + 1] = { inner, siteFn, extra + c.fn.fs.maxActive + #c.fn.params }
                    done = true
                    budget = budget - 1
                end
            end
            i = i + 1
          end
        end
    end
end

-- Locals whose class is known: `local x = K.new(...)` (K a class table, read
-- as H.K or through a local alias of H.K, or a local alias of K.new), never
-- assigned otherwise than with such a call or, for HighsCDouble, with the
-- result of an arithmetic operator on such a local (its metamethods return a
-- new HighsCDouble). Sets decl.cls = K.
local function inferLocalClasses(f)
    local CD = rawget(loadedH, "HighsCDouble")
    local function tableOf(o)
        if o.k == "Name" and o.decl and o.decl.enumTable and o.decl.writes == 0 then return o.decl.enumTable end
        if o.k == "Index" and o.dot and isHExpr(o.obj) then return rawget(loadedH, o.key.name) end
        return nil
    end
    -- local aliases of K.new
    local newAlias = {}
    walk(f.ast, function(node, parent, field, depth)
        if node.k == "Local" and depth == 0 then
            for i, d in ipairs(node.names) do
                local e = node.exprs[i]
                if e and d.writes == 0 and e.k == "Index" and e.dot and e.key.name == "new" then
                    local K = tableOf(e.obj)
                    if type(K) == "table" and TYPES.classes[K] then newAlias[d] = K end
                end
            end
        end
    end)
    local function ctorClass(e)
        if not e or e.k ~= "Call" then return nil end
        if e.f.k == "Index" and e.f.dot and e.f.key.name == "new" then
            local K = tableOf(e.f.obj)
            if type(K) == "table" and TYPES.classes[K] and rawget(K, "new") then return K end
        elseif e.f.k == "Name" and e.f.decl and newAlias[e.f.decl] then
            return newAlias[e.f.decl]
        end
        return nil
    end
    local cand = {}
    walk(f.ast, function(node)
        if node.k == "Local" then
            for i, d in ipairs(node.names) do
                local K = (#node.names == #node.exprs or i < #node.exprs) and ctorClass(node.exprs[i])
                if K and not d.upWrites then cand[d] = K end
            end
        end
    end)
    -- every assignment must keep the class
    local changed = true
    local function keeps(d, e)
        local K = cand[d]
        if ctorClass(e) == K then return true end
        if K == CD and e then
            local function cdOperand(x) return x.k == "Name" and x.decl and cand[x.decl] == CD end
            if e.k == "Binop" and (e.op == "+" or e.op == "-" or e.op == "*" or e.op == "/") and (cdOperand(e.a) or cdOperand(e.b)) then return true end
            if e.k == "Unop" and e.op == "-" and cdOperand(e.a) then return true end
        end
        return false
    end
    while changed do
        changed = false
        walk(f.ast, function(node)
            if node.k == "Assign" then
                for i, t in ipairs(node.targets) do
                    if t.k == "Name" and t.decl and cand[t.decl] then
                        local e = (#node.targets == #node.exprs or i < #node.exprs) and node.exprs[i] or nil
                        if not keeps(t.decl, e) then cand[t.decl] = nil; changed = true end
                    end
                end
            elseif node.k == "FunctionStat" and node.target.k == "Name" and node.target.decl and cand[node.target.decl] then
                cand[node.target.decl] = nil; changed = true
            end
        end)
    end
    local n = 0
    for d, K in pairs(cand) do d.cls = K; n = n + 1 end
    return n
end

---------------------------------------------------------------------------
-- cdscalar: scalar replacement of HighsCDouble locals
--
-- A local x of a function, declared `local x = E` with E a HighsCDouble
-- expression (below), assigned only `x = E` with such E, and otherwise used
-- only as x:add(e), x:sub(e), x:mul(e), x:div(e), x:set(e), x:renormalize()
-- (statements), x:double(), HighsCDouble.double(x), x:lt(e) ... x:ne(e) with
-- e a local or a number literal, or as an operand inside such an E: never
-- stored, passed on, returned, compared with < or ==, or seen by a closure.
-- Such an x becomes two locals x_hi, x_lo, and each statement on it becomes
-- the bodies of the HighsCDouble functions it calls, written out on plain
-- numbers in the same order of floating-point operations (src/util/
-- HighsCDouble.lua; its text is checked, a changed file disables this). A
-- value of unknown type meets the same `type(v) == "number"` test as in the
-- method.
--
-- HighsCDouble expressions: a cdscalar local; HighsCDouble.new(a[, b]) (any
-- a, b); A + v, A - v, A * v, A / v with A such an expression and v anything;
-- n + A, n - A, n * A, n / A with n a number literal; -A; (A).
---------------------------------------------------------------------------
-- the fingerprint of the HighsCDouble functions the templates were written
-- from (`lua-5.1 tools/build.lua --cd-fingerprint` prints the current one).
-- 656884838 was the text with calls of two_sum, split and two_product; this
-- is the text with them written out, the same operations in the same order
-- (shown equal operation by operation, -0 and NaN included, by a differential test)
local CD_FINGERPRINT = 1588486594
local guardReport = {} -- (--guards) type guards cdscalar writes on parameters
local function cdTextOk()
    -- the functions whose bodies the templates below copy, by their text
    local src = readFile("src/util/HighsCDouble.lua") or ""
    local function body(pattern)
        local s = src:match(pattern)
        return s and s:gsub("%-%-[^\n]*", ""):gsub("%s+", " ") or "?"
    end
    local parts = {
        body("(local function two_sum%(a, b%).-\nend)"), body("(local factor = %d+)"), body("(local function split%(a%).-\nend)"),
        body("(local function two_product%(a, b%).-\nend)"), body("(function HighsCDouble%.new%(hi, lo%).-\nend)"),
        body("(function HighsCDouble%.double%(self%).-\nend)"), body("(local function double%(v%).-\nend)"),
        body("(function HighsCDouble:set%(v%).-\nend)"), body("(function HighsCDouble:add%(v%).-\nend)"),
        body("(function HighsCDouble:sub%(v%).-\nend)"), body("(function HighsCDouble:mul%(v%).-\nend)"),
        body("(local function plus%(a, v%).-\nend)"), body("(local function minus%(a, v%).-\nend)"),
        body("(local function times%(a, v%).-\nend)"), body("(function HighsCDouble:div%(v%).-\nend)"),
        body("(HighsCDouble%.__unm = [^\n]*)"), body("(HighsCDouble%.__add = .-\nend)"), body("(HighsCDouble%.__sub = .-\nend)"),
        body("(HighsCDouble%.__mul = .-\nend)"), body("(HighsCDouble%.__div = .-\nend)"),
        body("(function HighsCDouble%.gt%([^\n]*)"), body("(function HighsCDouble%.lt%([^\n]*)"), body("(function HighsCDouble%.ge%([^\n]*)"),
        body("(function HighsCDouble%.le%([^\n]*)"), body("(function HighsCDouble%.eq%([^\n]*)"), body("(function HighsCDouble%.ne%([^\n]*)"),
        body("(function HighsCDouble:renormalize%(%).-\nend)"),
    }
    local text = table.concat(parts, "|")
    local h = 0
    for i = 1, #text do h = (h * 31 + text:byte(i)) % 2147483647 end
    return h, text
end

local function cdscalarPass(f)
    local CD = rawget(loadedH, "HighsCDouble")
    if type(CD) ~= "table" then return end
    local ast = f.ast
    local taken = {}
    for w in f.src:gmatch("[%a_][%w_]*") do taken[w] = true end
    local counter = 0
    local function fresh(base)
        local name
        repeat counter = counter + 1; name = "_c" .. counter .. (base and ("_" .. base) or "") until not taken[name]
        taken[name] = true
        return name
    end
    -- what names the class table and its `new`
    local function isCDTable(o)
        if o.k == "Name" and o.decl and o.decl.enumTable == CD and o.decl.writes == 0 then return true end
        if o.k == "Index" and o.dot and isHExpr(o.obj) and o.key.name == "HighsCDouble" then return true end
        return false
    end
    local newAlias = {}
    walk(ast, function(node, parent, field, depth)
        if node.k == "Local" and depth == 0 then
            for i, d in ipairs(node.names) do
                local e = node.exprs[i]
                if e and d.writes == 0 and e.k == "Index" and e.dot and e.key.name == "new" and isCDTable(e.obj) then newAlias[d] = true end
            end
        end
    end)
    -- the name of the class table in this file (for the guards): its local
    -- alias `local HighsCDouble = H.HighsCDouble`; none: no guarded statements
    local cdref
    for _, s in ipairs(ast.body) do
        if s.k == "Local" then
            for _, d in ipairs(s.names) do
                if d.enumTable == CD and d.writes == 0 and not d.upWrites and not cdref then cdref = d.name end
            end
        end
    end
    if cdref and (f.src:find("local%s+getmetatable%s*=") and not f.src:find("local%s+getmetatable%s*=%s*getmetatable")) then cdref = nil end
    -- setmetatable must be the standard one where the made objects use it
    local setmetaOk = not f.src:find("local%s+setmetatable%s*=") or f.src:find("local%s+setmetatable%s*=%s*setmetatable") ~= nil
    if f.src:find("[^%w_]setmetatable%s*=[^=]") and not f.src:find("local%s+setmetatable%s*=%s*setmetatable") then setmetaOk = false end
    local function isNewCall(e)
        if e.k ~= "Call" or e.form ~= "paren" or #e.args < 1 or #e.args > 2 then return false end
        if e.f.k == "Index" and e.f.dot and e.f.key.name == "new" and isCDTable(e.f.obj) then return true end
        if e.f.k == "Name" and e.f.decl and newAlias[e.f.decl] then return true end
        return false
    end
    local function isDoubleCall(e)
        return e.k == "Call" and e.form == "paren" and #e.args == 1 and e.f.k == "Index" and e.f.dot and e.f.key.name == "double" and isCDTable(e.f.obj)
    end
    local READS = { double = true, lt = true, le = true, gt = true, ge = true, eq = true, ne = true }
    local OPS = { add = true, sub = true, mul = true, div = true, set = true, renormalize = true }
    local function isNumLit(e)
        return e.k == "Number" or (e.k == "Unop" and e.op == "-" and e.a.k == "Number")
    end
    -- `-n`, n a local no closure assigns
    local function isNegName(e)
        return e.k == "Unop" and e.op == "-" and e.a.k == "Name" and e.a.decl ~= nil and not e.a.decl.upWrites
    end

    -- What the annotations say (and what the code proves): "num" for a local
    -- claimed `number` or `integer`, "cd" for one claimed `HighsCDouble` or
    -- one that can only hold a HighsCDouble (declared `local x = new(...)`
    -- and assigned nothing but new(...), by its own function alone)
    do
        -- (a value that is a HighsCDouble whatever the locals in it hold, given
        -- the candidates: new(...); A op v with A such a value (its metamethod
        -- runs and makes a new one); n op A with n a number literal (A's
        -- metamethod runs); -A; a candidate local; a local alias of one is the
        -- same table)
        local provCand = {}
        local function cdValued(e)
            local k = e.k
            if k == "Paren" then return cdValued(e.a) end
            if k == "Name" then return e.decl ~= nil and provCand[e.decl] == true end
            if k == "Unop" then return e.op == "-" and cdValued(e.a) end
            if k == "Binop" and (e.op == "+" or e.op == "-" or e.op == "*" or e.op == "/") then
                return cdValued(e.a) or (isNumLit(e.a) and cdValued(e.b))
            end
            return isNewCall(e)
        end
        local inits = {}
        walk(ast, function(n)
            if n.k == "Local" and #n.names == 1 and #n.exprs <= 1 and not n.names[1].upWrites then
                provCand[n.names[1]] = true
                inits[n.names[1]] = n.exprs[1] or false
            end
        end)
        local changedP = true
        while changedP do
            changedP = false
            for d, e in pairs(inits) do
                if provCand[d] and e and not cdValued(e) then provCand[d] = nil; changedP = true end
            end
            walk(ast, function(n)
                if n.k == "Assign" then
                    for _, t in ipairs(n.targets) do
                        if t.k == "Name" and t.decl and provCand[t.decl] and not (#n.targets == 1 and #n.exprs == 1 and cdValued(n.exprs[1])) then
                            provCand[t.decl] = nil
                            changedP = true
                        end
                    end
                elseif n.k == "FunctionStat" and n.target.k == "Name" and n.target.decl and provCand[n.target.decl] then
                    provCand[n.target.decl] = nil
                    changedP = true
                end
            end)
        end
        -- (a `local x` assigned nothing at all is left out)
        local assigned = {}
        walk(ast, function(n)
            if n.k == "Assign" then for _, t in ipairs(n.targets) do if t.k == "Name" and t.decl then assigned[t.decl] = true end end end
        end)
        for d in pairs(provCand) do
            if inits[d] then d.provCD = true
            elseif assigned[d] then d.provCD = true; d.provCDLate = true end -- (nil until assigned)
        end
        -- and `local x = H.name` in the main chunk, H.name a number fixed
        -- after load (localise's condition), x never assigned again: a number
        for _, s in ipairs(ast.body) do
            if s.k == "Local" and #s.names == #s.exprs then
                for i, d in ipairs(s.names) do
                    local e = s.exprs[i]
                    if d.writes == 0 and not d.upWrites and e.k == "Index" and e.dot and isHExpr(e.obj)
                        and type(rawget(loadedH, e.key.name)) == "number" and fixedName(e.key.name, f.index) then
                        d.provNum = true
                    end
                end
            end
        end
        -- and the variable of a numeric for that the body never assigns (Lua
        -- makes it a number)
        walk(ast, function(n)
            if n.k == "NumFor" and n.var.writes == 0 then n.var.provNum = true end
        end)
    end
    local function annRole(d)
        if not d then return nil end
        local a = d.ann
        if a and not a.opt and not a.vec then
            if a.base == "number" or a.base == "integer" then return "num" end
            if a.base == "HighsCDouble" then return "cd" end
        end
        if d.provCD then return "cd" end
        if d.provNum then return "num" end
        return nil
    end
    -- v[k], v a local claimed HighsCDouble[] and k a local or a literal: a
    -- HighsCDouble read from the vector
    local function vecElem(e)
        if e.k ~= "Index" or e.dot or e.obj.k ~= "Name" or not e.obj.decl then return false end
        local a = e.obj.decl.ann
        return a ~= nil and a.vec and not a.opt and a.base == "HighsCDouble"
            and ((e.key.k == "Name" and e.key.decl ~= nil and not e.key.decl.upWrites) or e.key.k == "Number")
    end
    -- the function each function is nested in
    local parentFn = {}
    walk(ast, function(node, parent, field, depth, fn)
        if node.k == "Function" and node ~= ast then parentFn[node] = fn end
    end)
    local function within(g, h)
        while g do
            if g == h then return true end
            g = parentFn[g]
        end
        return false
    end

    -- Pair entries. A local function of the main chunk (never assigned again,
    -- no varargs) whose first return value is claimed HighsCDouble, every
    -- return of which gives as its first value a new HighsCDouble computed by
    -- the forms below from literals, locals with a "num" or "cd" role and
    -- new(...), and whose body cannot end without a return, gets a second
    -- version, declared just after it, that returns hi, lo (and the other
    -- values) instead: the same statements, each first return value computed
    -- on pairs as the HighsCDouble functions compute it. Where a call of the
    -- function is a HighsCDouble expression of a cdscalar statement below
    -- (and not inside the function itself, where the second one is not yet
    -- declared), the pair version is called.
    local pairOfFn = {} -- decl of the function -> { name =, decl =, orig = function node, node = statement, nret = }
    local function freshCD(e)
        local k = e.k
        if k == "Paren" then return freshCD(e.a) end
        local function cdish(x)
            if x.k == "Paren" then return cdish(x.a) end
            if x.k == "Name" then return annRole(x.decl) == "cd" end
            return freshCD(x)
        end
        if k == "Unop" then return e.op == "-" and cdish(e.a) end
        if k == "Binop" and (e.op == "+" or e.op == "-" or e.op == "*" or e.op == "/") then
            if cdish(e.a) then return true end
            if isNumLit(e.a) or (e.a.k == "Name" and annRole(e.a.decl) == "num") then return cdish(e.b) end
            return false
        end
        if isNewCall(e) then return true end
        if e.k == "Call" and e.form == "paren" and e.f.k == "Name" and e.f.decl and pairOfFn[e.f.decl] then return true end
        return false
    end
    -- a copy of a function node: its own locals are new declarations, the
    -- names it shares with the code around it keep theirs
    local function cloneFunction(fnode)
        local ownFs = {}
        local function markFs(fs) ownFs[fs] = true; for _, c in ipairs(fs.children) do markFs(c) end end
        markFs(fnode.fs)
        local seen = {}
        local function cl(x)
            if type(x) ~= "table" then return x end
            if seen[x] then return seen[x] end
            if x.id and x.name and x.writes and x.fs then
                -- a declaration
                if not ownFs[x.fs] then return x end
                local c = {}
                seen[x] = c
                for key, v in pairs(x) do c[key] = v end
                declCount = declCount + 1
                c.id = declCount
                c.fs = cl(x.fs)
                return c
            end
            if ownFs[x] then
                -- a function state: a shallow copy (its limits are the same)
                local c = {}
                seen[x] = c
                for key, v in pairs(x) do c[key] = v end
                local up = {}
                for key, v in pairs(x.upvals) do up[key] = v end
                c.upvals = up
                c.node = cl(x.node)
                if ownFs[x.parent] then c.parent = cl(x.parent) end
                local ch = {}
                for i, v in ipairs(x.children) do ch[i] = cl(v) end
                c.children = ch
                c.actives = {}
                return c
            end
            local c = {}
            seen[x] = c
            for key, v in pairs(x) do c[key] = cl(v) end
            return c
        end
        return cl(fnode)
    end
    if cdref then
        local i = 1
        while i <= #ast.body do
            local s = ast.body[i]
            local info = s.k == "LocalFunction" and s.func.ann
            local r1 = info and info.returns[1] and info.returns[1].ann
            if r1 and r1.base == "HighsCDouble" and not r1.opt and not r1.vec and s.decl.writes == 0 and not s.decl.upWrites
                and not s.func.vararg and endsInReturn(s.func.body) and ast.fs.maxActive < 180 then
                local ok, nret = true, 0
                walk(s.func, function(n2, p2, f2, d2, fn2)
                    if n2.k == "Return" and fn2 == s.func then
                        if not (n2.exprs[1] and freshCD(n2.exprs[1])) then ok = false end
                        if #n2.exprs > nret then nret = #n2.exprs end
                        -- (a value list that ends in a call: its count is not known)
                        local lastE = n2.exprs[#n2.exprs]
                        if #n2.exprs > 1 and lastE and (lastE.k == "Call" or lastE.k == "Method" or lastE.k == "Vararg") then ok = false end
                    end
                end)
                if ok then
                    local base = s.decl.name .. "__pair"
                    local name = base
                    local c = 0
                    while taken[name] do c = c + 1; name = base .. c end
                    taken[name] = true
                    declCount = declCount + 1
                    local pd = { name = name, id = declCount, fs = ast.fs, line = s.nameLine or s.l, writes = 0, reads = 0 }
                    local pf = cloneFunction(s.func)
                    pf.ann = nil
                    pf.pairOf = s.decl
                    walk(pf, function(n2, p2, f2, d2, fn2)
                        if n2.k == "Return" and fn2 == pf then
                            n2.pairRet = true
                            if n2.checkRet then
                                -- (--checked) hi, lo are numbers; the other values as claimed
                                local spec = { "number", "number" }
                                for j = 2, #info.returns do spec[#spec + 1] = info.returns[j].text end
                                n2.checkRet = { site = n2.checkRet.site .. " (pair entry " .. name .. ")", spec = concat(spec, ",") }
                            end
                        end
                    end)
                    local stat = { k = "LocalFunction", decl = pd, func = pf, l = s.func.endLine or s.l, nameLine = s.func.endLine or s.l }
                    table.insert(ast.body, i + 1, stat)
                    ast.fs.maxActive = ast.fs.maxActive + 1
                    pairOfFn[s.decl] = { name = name, decl = pd, orig = s.func, node = stat, nret = nret }
                    bump(f, "cdscalar: pair entries of functions returning HighsCDouble")
                    i = i + 1
                end
            end
            i = i + 1
        end
    end

    -- per function: candidates are the locals declared in it
    walk(ast, function(fnode, parent, field, depth, outer)
        if fnode.k ~= "Function" then return end
        local cand = {}
        local declStat = {}
        for _, s in ipairs({}) do end
        walk(fnode, function(n, p, fld, d2, fn)
            if fn ~= fnode then return end
            if n.k == "Local" and #n.names == 1 and #n.exprs <= 1 and not n.names[1].upWrites and annRole(n.names[1]) ~= "num" then
                cand[n.names[1]] = true
                declStat[n.names[1]] = n
            end
        end)
        -- is E a HighsCDouble expression, given the candidates
        local guardNames = nil
        local roleMode = nil -- in a guarded expression statement: decl -> "cd" | "num"
        -- the role of a local: guessed for a guarded statement, or known
        -- (annotation, or a local that can only hold a HighsCDouble)
        local function roleOf(d)
            if not d then return nil end
            return (roleMode and roleMode[d]) or annRole(d)
        end
        -- a call of a function with a pair entry, which can be called here
        local function pairCall(e)
            if e.k ~= "Call" or e.form ~= "paren" or e.f.k ~= "Name" or not e.f.decl then return nil end
            local pi = pairOfFn[e.f.decl]
            if not pi or pi.dead or within(fnode, pi.orig) then return nil end
            return pi
        end
        local function cdExpr(e)
            local k = e.k
            if k == "Name" then
                if e.decl and cand[e.decl] then return true end
                return e.decl ~= nil and roleOf(e.decl) == "cd"
            end
            if k == "Paren" then return cdExpr(e.a) end
            if k == "Unop" then return e.op == "-" and cdExpr(e.a) end
            if k == "Binop" and (e.op == "+" or e.op == "-" or e.op == "*" or e.op == "/") then
                if cdExpr(e.a) then return true end
                if isNumLit(e.a) then return cdExpr(e.b) end
                if e.a.k == "Name" and e.a.decl and not cand[e.a.decl] and roleOf(e.a.decl) == "num" then return cdExpr(e.b) end
                -- in a guarded statement: a local of unknown type on the left,
                -- taken as a number under the guard type(n) == "number"
                if guardNames and e.a.k == "Name" and e.a.decl and not e.a.decl.upWrites and not cand[e.a.decl] and cdExpr(e.b) then
                    guardNames[#guardNames + 1] = e.a.name
                    return true
                end
                return false
            end
            if vecElem(e) then return true end
            if pairCall(e) then return true end
            return isNewCall(e)
        end
        -- a bare local (copying it would lose the sharing of one table)
        local function bareName(e)
            while e.k == "Paren" do e = e.a end
            return e.k == "Name"
        end
        -- a read (x:le(v), :double() ...) on a HighsCDouble expression that is not
        -- a local, evaluated first in the condition of an if: its receiver can
        -- be computed on pairs just before the if
        local function pureArg(a)
            return a and (isNumLit(a) or (a.k == "Name" and a.decl and not a.decl.upWrites) or isNegName(a))
        end
        local function leftmostRead(e)
            if e.k == "Method" and READS[e.name] and e.form == "paren" and e.obj.k ~= "Name" and cdExpr(e.obj)
                and ((e.name == "double" and #e.args == 0) or (e.name ~= "double" and #e.args == 1 and pureArg(e.args[1]))) then
                return e
            end
            if e.k == "Paren" or e.k == "Unop" then return leftmostRead(e.a) end
            if e.k == "Binop" then
                local m = leftmostRead(e.a)
                if m then return m end
                if e.op ~= "and" and e.op ~= "or" and (isNumLit(e.a) or e.a.k == "Number" or (e.a.k == "Name" and e.a.decl and not e.a.decl.upWrites)) then
                    return leftmostRead(e.b)
                end
            end
            return nil
        end
        -- y = E, local y = E, return E with E arithmetic on locals, literals,
        -- HighsCDouble.new(...) of them, elements of claimed vectors and calls
        -- with pair entries: computed on pairs (under a guard on the locals
        -- whose role is only guessed), the result made as an object. The plan
        -- of such a statement, or nil; guess: decl -> true for the locals
        -- guessed to be HighsCDouble (nil: every guessed local needs a guard)
        local function gexprPlan(s, guess)
            if not (cdref and setmetaOk) then return nil end
            local E, form, tname
            if s.k == "Local" and #s.names == 1 and #s.exprs == 1 and not cand[s.names[1]] then E, form, tname = s.exprs[1], "local", s.names[1].name
            elseif s.k == "Assign" and #s.targets == 1 and #s.exprs == 1 and s.targets[1].k == "Name" and s.targets[1].decl
                and not cand[s.targets[1].decl] and not s.targets[1].decl.upWrites then E, form, tname = s.exprs[1], "assign", s.targets[1].name
            elseif s.k == "Return" and #s.exprs == 1 and not s.pairRet then E, form = s.exprs[1], "return" end
            if not (E and (E.k == "Binop" or E.k == "Unop" or E.k == "Paren")) then return nil end
            local roles, guards, ok, uses, hasCand = {}, {}, true, {}, false
            local function argNames(list)
                for _, a in ipairs(list) do
                    walk({ k = "Paren", a = a }, function(x)
                        if x.k == "Name" then
                            uses[x.name] = true
                            if x.decl and cand[x.decl] then ok = false end
                        end
                    end)
                end
            end
            local function leaves(e)
                local k = e.k
                if k == "Binop" then
                    if not (e.op == "+" or e.op == "-" or e.op == "*" or e.op == "/") then ok = false; return end
                    leaves(e.a); leaves(e.b)
                elseif k == "Unop" then if e.op ~= "-" then ok = false else leaves(e.a) end
                elseif k == "Paren" then leaves(e.a)
                elseif k == "Number" then
                elseif k == "Name" then
                    if not e.decl or e.decl.upWrites then ok = false; return end
                    uses[e.name] = true
                    if cand[e.decl] then hasCand = true
                    elseif not roles[e.decl] then
                        local known = annRole(e.decl)
                        if known then roles[e.decl] = known
                        else
                            roles[e.decl] = (guess and guess[e.decl]) and "cd" or "num"
                            guards[#guards + 1] = { name = e.name, role = roles[e.decl] }
                        end
                    end
                elseif vecElem(e) then
                    if e.key.k == "Name" then uses[e.key.name] = true; if cand[e.key.decl] then ok = false end end
                elseif pairCall(e) then
                    argNames(e.args)
                elseif isNewCall(e) then
                    for _, a in ipairs(e.args) do
                        if a.k == "Name" and a.decl and not a.decl.upWrites then
                            uses[a.name] = true
                            if cand[a.decl] then hasCand = true; if e.args[2] then ok = false end end
                        elseif a.k ~= "Number" and not isNumLit(a) then ok = false end
                    end
                else ok = false end
            end
            leaves(E)
            if form == "local" and uses[tname] then ok = false end
            -- (a candidate in a guarded statement: the fallback would name it)
            if hasCand and #guards > 0 then ok = false end
            if not ok then return nil end
            local saved = roleMode
            roleMode = roles
            local isCD = cdExpr(E)
            roleMode = saved
            if not isCD then return nil end
            return { E = E, form = form, tname = tname, roles = roles, guards = guards }
        end
        -- a receiver known to be a HighsCDouble (annotation, or provably)
        local function knownRecv(o)
            if o.k == "Name" and o.decl and not cand[o.decl] then return annRole(o.decl) == "cd" end
            return vecElem(o)
        end
        -- an argument computed with no guard (no local of unknown type on
        -- the left of an operator)
        local function unguardedArg(a)
            if not a then return true end
            guardNames = {}
            cdExpr(a)
            local need = #guardNames > 0
            guardNames = nil
            return not need
        end
        -- (a pair entry that cannot be made: left out, its callers keep the call)
        local function abandon()
            if fnode.pairOf then
                local pi = pairOfFn[fnode.pairOf]
                pi.dead = true
                replaceNode(pi.node, { k = "Do", body = {}, l = pi.node.l, endLine = pi.node.l })
                bump(f, "cdscalar: pair entry left out (locals limit)")
            end
        end
        -- the uses of each candidate, iterated to a fixed point
        local changed = true
        while changed do
            changed = false
            local ok = {}
            -- (`local x` with no value: nil until a HighsCDouble is assigned; the
            -- pair is nil, nil, and a use before that fails as it would; `local
            -- x = y`, y a local, would copy what is one table)
            for d in pairs(cand) do
                local init = declStat[d].exprs[1]
                ok[d] = (init == nil) or (cdExpr(init) and not bareName(init))
            end
            -- names inside a CD expression in an allowed position
            local allowed = {}
            -- the candidate operands of a HighsCDouble expression that is
            -- computed on pairs (an operand that is not such an expression is
            -- evaluated as it is: a candidate in it is not allowed)
            local markTree
            local function markOperand(e) if cdExpr(e) then markTree(e) end end
            markTree = function(e)
                local k = e.k
                if k == "Name" then if e.decl and cand[e.decl] then allowed[e] = true end; return end
                if k == "Paren" or k == "Unop" then markTree(e.a); return end
                if k == "Binop" then
                    if cdExpr(e.a) then markTree(e.a); markOperand(e.b) else markTree(e.b) end
                    return
                end
            end
            local function markArg(a)
                if a.k == "Name" and a.decl and cand[a.decl] then allowed[a] = true
                elseif isNegName(a) and cand[a.a.decl] then allowed[a.a] = true end
            end
            walk(fnode, function(n, p, fld, d2, fn)
                if n.k == "Local" and declStat[n.names[1]] == n and cand[n.names[1]] and ok[n.names[1]] then
                    if n.exprs[1] then markTree(n.exprs[1]) end
                elseif n.k == "Assign" then
                    -- x, y... = f(...), f with a pair entry, x a candidate
                    local multi = #n.targets > 1 and #n.exprs == 1 and fn == fnode and pairCall(n.exprs[1]) ~= nil
                    for i, t in ipairs(n.targets) do
                        if t.k == "Name" and t.decl and cand[t.decl] then
                            if #n.targets == 1 and #n.exprs == 1 and fn == fnode and cdExpr(n.exprs[1]) and not bareName(n.exprs[1]) then
                                allowed[t] = true
                                markTree(n.exprs[1])
                            elseif multi and i == 1 then
                                allowed[t] = true
                            else
                                ok[t.decl] = false
                            end
                        end
                    end
                    if fn == fnode and #n.targets == 1 and not (n.targets[1].k == "Name" and n.targets[1].decl and cand[n.targets[1].decl]) then
                        local plan = gexprPlan(n, nil)
                        if plan and #plan.guards == 0 then markTree(plan.E) end
                    end
                elseif n.k == "Local" and fn == fnode and not cand[n.names[1]] then
                    local plan = gexprPlan(n, nil)
                    if plan and #plan.guards == 0 then markTree(plan.E) end
                elseif n.k == "Return" and fn == fnode then
                    if n.pairRet then markTree(n.exprs[1])
                    else
                        local plan = gexprPlan(n, nil)
                        if plan and #plan.guards == 0 then markTree(plan.E) end
                    end
                elseif n.k == "CallStat" and n.call.k == "Method" and OPS[n.call.name] and n.call.form == "paren" then
                    local c = n.call
                    if c.obj.k == "Name" and c.obj.decl and cand[c.obj.decl] and fn == fnode
                        and ((c.name == "renormalize" and #c.args == 0) or (c.name ~= "renormalize" and #c.args == 1)) then
                        allowed[c.obj] = true
                        if c.args[1] then markOperand(c.args[1]) end
                    elseif knownRecv(c.obj) and fn == fnode and cdref
                        and ((c.name == "renormalize" and #c.args == 0) or (c.name ~= "renormalize" and #c.args == 1)) then
                        -- no guard on the receiver; candidates in the argument only
                        -- if it needs no guard either (there is no fallback then)
                        if c.args[1] and unguardedArg(c.args[1]) then markOperand(c.args[1]) end
                    end
                elseif n.k == "Method" and READS[n.name] and n.form == "paren" then
                    if n.obj.k == "Name" and n.obj.decl and cand[n.obj.decl] and fn == fnode then
                        local a = n.args[1]
                        if n.name == "double" and #n.args == 0 then allowed[n.obj] = true
                        elseif n.name ~= "double" and #n.args == 1 and (isNumLit(a) or (a.k == "Name" and a.decl and not a.decl.upWrites) or isNegName(a)) then
                            allowed[n.obj] = true
                            markArg(a)
                        end
                    end
                elseif n.k == "If" and fn == fnode and leftmostRead(n.conds[1]) then
                    local m = leftmostRead(n.conds[1])
                    markTree(m.obj)
                    local a = m.args[1]
                    if a then markArg(a) end
                elseif isDoubleCall(n) then
                    local a = n.args[1]
                    if a.k == "Name" and a.decl and cand[a.decl] and fn == fnode then allowed[a] = true end
                end
            end)
            -- every reference must be allowed
            walk(fnode, function(n, p, fld, d2, fn)
                if n.k == "Name" and n.decl and cand[n.decl] and not allowed[n] then ok[n.decl] = false end
            end)
            for d in pairs(cand) do
                if not ok[d] then cand[d] = nil; changed = true end
            end
        end
        local list = {}
        for d in pairs(cand) do list[#list + 1] = d end
        -- (in source order, so that the same source gives the same build)
        table.sort(list, function(a, b) return a.id < b.id end)
        if fnode.fs.maxActive + #list + 40 > 190 then abandon(); return end
        -- locals guessed to hold a HighsCDouble (a guess only chooses the guard:
        -- a wrong one runs the original statement): receivers of its methods,
        -- and locals assigned an arithmetic expression involving new(...) or
        -- another such local
        local cdGuess = {}
        walk(fnode, function(n)
            if n.k == "Method" and (OPS[n.name] or READS[n.name]) and n.obj.k == "Name" and n.obj.decl then cdGuess[n.obj.decl] = true end
        end)
        for _ = 1, 3 do
            walk(fnode, function(n)
                local function involves(e)
                    local found = false
                    walk({ k = "Paren", a = e }, function(x)
                        if isNewCall(x) or (x.k == "Name" and x.decl and (cdGuess[x.decl] or cand[x.decl])) then found = true end
                        if x.k == "Call" and not isNewCall(x) then return false end
                    end)
                    return found
                end
                if n.k == "Local" then
                    for i, d in ipairs(n.names) do
                        local e = n.exprs[i]
                        if e and (e.k == "Binop" or e.k == "Unop" or isNewCall(e)) and involves(e) then cdGuess[d] = true end
                    end
                elseif n.k == "Assign" then
                    for i, t in ipairs(n.targets) do
                        local e = n.exprs[i]
                        if e and t.k == "Name" and t.decl and (e.k == "Binop" or e.k == "Unop" or isNewCall(e)) and involves(e) then cdGuess[t.decl] = true end
                        -- y = x with y a guessed HighsCDouble: x too
                        if e and t.k == "Name" and t.decl and cdGuess[t.decl] and e.k == "Name" and e.decl then cdGuess[e.decl] = true end
                    end
                end
            end)
        end

        -- the pairs of locals
        local pairOf = {}
        for _, d in ipairs(list) do pairOf[d] = { hi = fresh(d.name .. "_hi"), lo = fresh(d.name .. "_lo") } end

        -- code generation: lines of Lua text with embedded expression nodes
        local function lowerStatement(s, l, guarded)
            local out = {}
            local embeds = {}
            local function emit(t) out[#out + 1] = t end
            local function embed(node)
                embeds[#embeds + 1] = node
                return "__EMBED" .. #embeds .. "__"
            end
            local function tmp(base) local n = fresh(base); emit("local " .. n); return n end
            -- an operand value: { num = name } (known number), { hi =, lo = } (known
            -- HighsCDouble pair), or { any = name } (evaluated, type unknown)
            local function two_sum(a, b) -- returns names x, y
                local x, z, y = fresh("x"), fresh("z"), fresh("y")
                emit(("local %s = %s + %s local %s = %s - %s local %s = (%s - (%s - %s)) + (%s - %s)"):format(x, a, b, z, x, a, y, a, x, z, b, z))
                return x, y
            end
            local function split(a)
                local c, x, y = fresh("c"), fresh("x"), fresh("y")
                emit(("local %s = 134217729 * %s local %s = %s - (%s - %s) local %s = %s - %s"):format(c, a, x, c, c, a, y, a, x))
                return x, y
            end
            local function two_product(a, b)
                local x = fresh("x")
                emit(("local %s = %s * %s"):format(x, a, b))
                local a1, a2 = split(a)
                local b1, b2 = split(b)
                local y = fresh("y")
                emit(("local %s = %s * %s - (((%s - %s * %s) - %s * %s) - %s * %s)"):format(y, a2, b2, x, a1, b1, a2, b1, a1, b2))
                return x, y
            end
            -- self += v on the pair S (names assignable), v a number name or a pair
            local function addNum(S, v)
                local x, y = two_sum(v, S.hi)
                emit(("%s = %s %s = %s + %s"):format(S.hi, x, S.lo, S.lo, y))
            end
            local function addPair(S, v)
                local x, y = two_sum(v.hi, S.hi)
                emit(("%s = %s %s = %s + %s %s = %s + %s"):format(S.hi, x, S.lo, S.lo, y, S.lo, S.lo, v.lo))
            end
            local function subNum(S, v)
                local m = fresh("m")
                emit(("local %s = -%s"):format(m, v))
                local x, y = two_sum(m, S.hi)
                emit(("%s = %s %s = %s + %s"):format(S.hi, x, S.lo, S.lo, y))
            end
            local function subPair(S, v)
                local m = fresh("m")
                emit(("local %s = -%s"):format(m, v.hi))
                local x, y = two_sum(m, S.hi)
                emit(("%s = %s %s = %s + %s %s = %s - %s"):format(S.hi, x, S.lo, S.lo, y, S.lo, S.lo, v.lo))
            end
            local function mulNum(S, v)
                local c = fresh("c")
                emit(("local %s = %s * %s"):format(c, S.lo, v))
                local x, y = two_product(S.hi, v)
                emit(("%s, %s = %s, %s"):format(S.hi, S.lo, x, y))
                addNum(S, c)
            end
            local function mulPair(S, v)
                local c1, c2 = fresh("c"), fresh("c")
                emit(("local %s = %s * %s local %s = %s * %s"):format(c1, S.hi, v.lo, c2, S.lo, v.hi))
                local x, y = two_product(S.hi, v.hi)
                emit(("%s, %s = %s, %s"):format(S.hi, S.lo, x, y))
                addNum(S, c1)
                addNum(S, c2)
            end
            -- new pairs (fresh locals)
            local function newPair()
                local p = { hi = fresh("hi"), lo = fresh("lo") }
                emit(("local %s, %s"):format(p.hi, p.lo))
                return p
            end
            local function plusNum(A, v) -- plus(a, v) with v a number
                local x, y = two_sum(A.hi, v)
                local R = newPair()
                emit(("%s = %s %s = %s + %s"):format(R.hi, x, R.lo, y, A.lo))
                return R
            end
            local function plusPair(A, v)
                local x, y = two_sum(A.hi, v.hi)
                local R = newPair()
                emit(("%s = %s %s = %s + %s + %s"):format(R.hi, x, R.lo, y, A.lo, v.lo))
                return R
            end
            local function minusNum(A, v)
                local m = fresh("m")
                emit(("local %s = -%s"):format(m, v))
                local x, y = two_sum(A.hi, m)
                local R = newPair()
                emit(("%s = %s %s = %s + %s"):format(R.hi, x, R.lo, y, A.lo))
                return R
            end
            local function minusPair(A, v)
                local m = fresh("m")
                emit(("local %s = -%s"):format(m, v.hi))
                local x, y = two_sum(A.hi, m)
                local R = newPair()
                emit(("%s = %s %s = %s + %s - %s"):format(R.hi, x, R.lo, y, A.lo, v.lo))
                return R
            end
            local function timesNum(A, v) -- times(a, v): res = new(two_product(a.hi, v)); res:add(a.lo * v)
                local x, y = two_product(A.hi, v)
                local R = newPair()
                emit(("%s = %s %s = %s"):format(R.hi, x, R.lo, y))
                local c = fresh("c")
                emit(("local %s = %s * %s"):format(c, A.lo, v))
                addNum(R, c)
                return R
            end
            local function timesPair(A, v)
                local x, y = two_product(A.hi, v.hi)
                local R = newPair()
                emit(("%s = %s %s = %s"):format(R.hi, x, R.lo, y))
                local c1 = fresh("c")
                emit(("local %s = %s * %s"):format(c1, A.lo, v.hi))
                addNum(R, c1)
                local c2 = fresh("c")
                emit(("local %s = %s * %s"):format(c2, A.hi, v.lo))
                addNum(R, c2)
                return R
            end
            -- self:div(v) on the pair S
            local function divNum(S, v)
                local D = newPair()
                emit(("%s = %s / %s %s = %s / %s"):format(D.hi, S.hi, v, D.lo, S.lo, v))
                local T = timesNum(D, v)
                local C = minusPair(T, S)
                emit(("%s = %s / %s %s = %s / %s"):format(C.hi, C.hi, v, C.lo, C.lo, v))
                local R = minusPair(D, C)
                emit(("%s, %s = %s, %s"):format(S.hi, S.lo, R.hi, R.lo))
            end
            local function divPair(S, v)
                local vd = fresh("vd")
                emit(("local %s = %s + %s"):format(vd, v.hi, v.lo))
                local D = newPair()
                emit(("%s = %s / %s %s = %s / %s"):format(D.hi, S.hi, vd, D.lo, S.lo, vd))
                local T = timesPair(D, v)
                local C = minusPair(T, S)
                emit(("%s = %s / %s %s = %s / %s"):format(C.hi, C.hi, vd, C.lo, C.lo, vd))
                local R = minusPair(D, C)
                emit(("%s, %s = %s, %s"):format(S.hi, S.lo, R.hi, R.lo))
            end
            -- an in-place operation on the pair S with an operand of any kind
            local function inPlace(S, op, v)
                local numF = op == "add" and addNum or op == "sub" and subNum or op == "mul" and mulNum or divNum
                local pairF = op == "add" and addPair or op == "sub" and subPair or op == "mul" and mulPair or divPair
                if v.num then numF(S, v.num)
                elseif v.hi then pairF(S, v)
                else
                    emit(("if type(%s) == \"number\" then"):format(v.any))
                    numF(S, v.any)
                    emit("else")
                    local P = { hi = fresh("vh"), lo = fresh("vl") }
                    emit(("local %s, %s = %s.hi, %s.lo"):format(P.hi, P.lo, v.any, v.any))
                    pairF(S, P)
                    emit("end")
                end
            end
            -- a binary operation A op v with A a pair, a new pair as result
            local function binary(A, op, v)
                local numF = op == "+" and plusNum or op == "-" and minusNum or timesNum
                local pairF = op == "+" and plusPair or op == "-" and minusPair or timesPair
                if op == "/" then
                    -- __div: res = new(a.hi, a.lo); res:div(b)
                    local R = newPair()
                    emit(("%s = %s %s = %s"):format(R.hi, A.hi, R.lo, A.lo))
                    inPlace(R, "div", v)
                    return R
                end
                if v.num then return numF(A, v.num) end
                if v.hi then return pairF(A, v) end
                local R = newPair()
                emit(("if type(%s) == \"number\" then"):format(v.any))
                local R1 = numF(A, v.any)
                emit(("%s, %s = %s, %s"):format(R.hi, R.lo, R1.hi, R1.lo))
                emit("else")
                local P = { hi = fresh("vh"), lo = fresh("vl") }
                emit(("local %s, %s = %s.hi, %s.lo"):format(P.hi, P.lo, v.any, v.any))
                local R2 = pairF(A, P)
                emit(("%s, %s = %s, %s"):format(R.hi, R.lo, R2.hi, R2.lo))
                emit("end")
                return R
            end
            -- an operand: evaluated in its turn
            local lowerCD
            local function operand(e)
                if e.k == "Name" and e.decl and not pairOf[e.decl] and roleOf(e.decl) == "num" then return { num = e.name } end
                if cdExpr(e) then return lowerCD(e) end
                if e.k == "Number" then return { num = e.raw } end
                local n = fresh("v")
                emit(("local %s = %s"):format(n, embed(e)))
                if isNumLit(e) then return { num = n } end
                return { any = n }
            end
            -- (--checked) the claim on a vector's element, where it is read
            local function checkElem(r, e)
                if opts.checked then
                    local d = e.obj.decl
                    emit(("__ilp.chk(%q, %q, \"HighsCDouble\", %s)"):format(d.annSite or "?", "element of " .. d.name, r))
                end
            end
            lowerCD = function(e)
                local k = e.k
                if k == "Name" then
                    if pairOf[e.decl] then return pairOf[e.decl] end
                    if roleOf(e.decl) == "cd" then return { hi = e.name .. ".hi", lo = e.name .. ".lo" } end
                    return nil
                end
                if vecElem(e) then
                    -- an element of a claimed vector, read in its turn
                    local r = fresh("e")
                    emit(("local %s = %s"):format(r, embed(e)))
                    checkElem(r, e)
                    return { hi = r .. ".hi", lo = r .. ".lo" }
                end
                local pc = k == "Call" and pairCall(e)
                if pc then
                    -- the pair entry: the call's arguments as they are
                    local h, lo = fresh("ph"), fresh("pl")
                    local argt = {}
                    for i, a in ipairs(e.args) do argt[i] = embed(a) end
                    emit(("local %s, %s = %s(%s)"):format(h, lo, pc.name, concat(argt, ", ")))
                    return { hi = h, lo = lo }
                end
                if k == "Paren" then return lowerCD(e.a) end
                if k == "Unop" then
                    local A = lowerCD(e.a)
                    local R = newPair()
                    emit(("%s = -%s %s = -%s"):format(R.hi, A.hi, R.lo, A.lo))
                    return R
                end
                if k == "Binop" then
                    if cdExpr(e.a) then
                        local A = lowerCD(e.a)
                        local v = operand(e.b)
                        return binary(A, e.op, v)
                    end
                    -- a number on the left (a literal, or a local under the guard
                    -- type(n) == "number"): the metamethod of the right one
                    local n = (e.a.k == "Name") and { num = e.a.name } or operand(e.a)
                    local B = lowerCD(e.b)
                    if e.op == "+" then return plusNum(B, n.num)
                    elseif e.op == "*" then return timesNum(B, n.num)
                    elseif e.op == "-" then
                        -- plus(new(-b.hi, -b.lo), a)
                        local N = newPair()
                        emit(("%s = -%s %s = -%s"):format(N.hi, B.hi, N.lo, B.lo))
                        return plusNum(N, n.num)
                    else
                        -- res = new(a, 0.0); res:div(b)
                        local R = newPair()
                        emit(("%s = %s %s = 0.0"):format(R.hi, n.num, R.lo))
                        divPair(R, B)
                        return R
                    end
                end
                -- HighsCDouble.new(a[, b])
                local a = e.args[1]
                if a.k == "Name" and a.decl and cand[a.decl] and not e.args[2] then
                    local A = pairOf[a.decl]
                    local R = newPair()
                    emit(("%s = %s %s = %s"):format(R.hi, A.hi, R.lo, A.lo))
                    return R
                end
                -- an argument known to be a number (a literal, a local claimed
                -- number): new(hi, lo) takes hi, and lo or 0.0
                local function numText(x)
                    if x.k == "Number" then return x.raw end
                    if x.k == "Name" and x.decl and not pairOf[x.decl] and roleOf(x.decl) == "num" then return x.name end
                    if x.k == "Unop" and x.op == "-" and (x.a.k == "Number" or x.a.k == "Name") then
                        local t = numText(x.a)
                        return t and ("(-" .. t .. ")")
                    end
                    return nil
                end
                local b = e.args[2]
                local at, bt = numText(a), b and numText(b)
                if at and (not b or bt) then
                    local R = newPair()
                    emit(("%s = %s %s = %s"):format(R.hi, at, R.lo, bt or "0.0"))
                    return R
                end
                -- (not for a local that may still be nil: new(nil) is 0)
                if a.k == "Name" and a.decl and not pairOf[a.decl] and not b and roleOf(a.decl) == "cd" and not a.decl.provCDLate then
                    -- the copy constructor
                    local R = newPair()
                    emit(("%s = %s.hi %s = %s.lo"):format(R.hi, a.name, R.lo, a.name))
                    return R
                end
                local an = fresh("a")
                emit(("local %s = %s"):format(an, embed(a)))
                local bn
                if e.args[2] then bn = fresh("b"); emit(("local %s = %s"):format(bn, embed(e.args[2]))) end
                local R = newPair()
                emit(("if type(%s) == \"table\" then %s = %s.hi %s = %s.lo else %s = %s or 0.0 %s = %s end"):format(
                    an, R.hi, an, R.lo, an, R.hi, an, R.lo, bn and (bn .. " or 0.0") or "0.0"))
                return R
            end

            if s.k == "ReadPrefix" then
                local R = lowerCD(s.expr)
                emit(("%s, %s = %s, %s"):format(s.pair.hi, s.pair.lo, R.hi, R.lo))
            elseif s.k == "GExpr" then
                -- the expression on pairs, the result made as new(hi, lo) makes it
                local R = lowerCD(s.expr)
                local made = ("setmetatable({ hi = %s, lo = %s }, %s)"):format(R.hi, R.lo, cdref)
                if s.form == "return" then
                    if s.checkRet then emit(("return __ilp.ret(%q, %q, %s)"):format(s.checkRet.site, s.checkRet.spec, made))
                    else emit("return " .. made) end
                else emit(("%s = %s"):format(s.target, made)) end
            elseif s.k == "Return" and s.pairRet then
                -- (in a pair entry) the first value on pairs, the others as they are
                local R = lowerCD(s.exprs[1])
                local vals = { R.hi, R.lo }
                for j = 2, #s.exprs do vals[#vals + 1] = embed(s.exprs[j]) end
                if s.checkRet then emit(("return __ilp.ret(%q, %q, %s)"):format(s.checkRet.site, s.checkRet.spec, concat(vals, ", ")))
                else emit("return " .. concat(vals, ", ")) end
            elseif s.k == "Assign" and #s.targets > 1 then
                -- x, y... = f(...): x's pair and the other values from f's pair entry
                local P = pairOf[s.targets[1].decl]
                local pc = pairCall(s.exprs[1])
                local tg = { P.hi, P.lo }
                for j = 2, #s.targets do tg[#tg + 1] = embed(s.targets[j]) end
                local argt = {}
                for j, a in ipairs(s.exprs[1].args) do argt[j] = embed(a) end
                emit(("%s = %s(%s)"):format(concat(tg, ", "), pc.name, concat(argt, ", ")))
            elseif s.k == "Local" and not s.exprs[1] then
                local P = pairOf[s.names[1]]
                return { k = "RawStat", l = l, pieces = { { "local", l, "name" }, { P.hi, l, "name" }, { ",", l }, { P.lo, l, "name" } } }
            elseif s.k == "Local" or s.k == "Assign" then
                local d = s.k == "Local" and s.names[1] or s.targets[1].decl
                local P = pairOf[d]
                local R = lowerCD(s.exprs[1])
                emit(("%s, %s = %s, %s"):format(P.hi, P.lo, R.hi, R.lo))
            else -- method statement
                local c = s.call
                local P = guarded and { hi = guarded.recv .. ".hi", lo = guarded.recv .. ".lo" } or pairOf[c.obj.decl]
                if c.name == "renormalize" then
                    local x, y = two_sum(P.hi, P.lo)
                    emit(("%s, %s = %s, %s"):format(P.hi, P.lo, x, y))
                elseif c.name == "set" then
                    local v = operand(c.args[1])
                    if v.num then emit(("%s, %s = %s, 0.0"):format(P.hi, P.lo, v.num))
                    elseif v.hi then emit(("%s, %s = %s, %s"):format(P.hi, P.lo, v.hi, v.lo))
                    else emit(("if type(%s) == \"number\" then %s, %s = %s, 0.0 else %s, %s = %s.hi, %s.lo end"):format(
                        v.any, P.hi, P.lo, v.any, P.hi, P.lo, v.any, v.any)) end
                else
                    local v = operand(c.args[1])
                    inPlace(P, c.name, v)
                end
            end
            -- text to pieces
            local text = "do " .. table.concat(out, " ") .. " end"
            if guarded then
                -- if the receiver is a HighsCDouble (and the guard's locals are
                -- numbers) the bodies above, else the statement as it was; a
                -- receiver known to be one (guarded.known) has no guard
                local conds = {}
                if not guarded.known then conds[1] = ("getmetatable(%s) == %s"):format(guarded.recv, guarded.cdref) end
                local seenG = {}
                for _, gname in ipairs(guarded.names) do
                    if not seenG[gname] then seenG[gname] = true; conds[#conds + 1] = ("type(%s) == \"number\""):format(gname) end
                end
                local orig = s.call
                if guarded.temp then
                    orig = { k = "Method", obj = { k = "Name", name = guarded.recv, l = l }, name = orig.name, nameLine = l,
                        args = orig.args, form = "paren", l = l, argLine = l, endLine = l }
                end
                if #conds > 0 then
                    text = "if " .. table.concat(conds, " and ") .. " then " .. text .. " else " .. embed(orig) .. " end"
                end
                if guarded.temp then
                    local chk = ""
                    if opts.checked and guarded.known and vecElem(s.call.obj) then
                        local d = s.call.obj.obj.decl
                        chk = ("__ilp.chk(%q, %q, \"HighsCDouble\", %s) "):format(d.annSite or "?", "element of " .. d.name, guarded.recv)
                    end
                    text = "do local " .. guarded.recv .. " = " .. embed(s.call.obj) .. " " .. chk .. text .. " end"
                end
            end
            if s.k == "Local" then
                text = "local " .. pairOf[s.names[1]].hi .. ", " .. pairOf[s.names[1]].lo .. " " .. text
            elseif s.k == "ReadPrefix" then
                text = "local " .. s.pair.hi .. ", " .. s.pair.lo .. " " .. text
            elseif s.k == "GExpr" then
                -- under the guard (each local of the expression a HighsCDouble or a
                -- number, as assumed above) the pairs, else the statement as it was
                local conds = {}
                for _, g in ipairs(s.guards) do
                    if g.role == "cd" then conds[#conds + 1] = ("getmetatable(%s) == %s"):format(g.name, cdref)
                    else conds[#conds + 1] = ("type(%s) == \"number\""):format(g.name) end
                end
                local fallback = s.form == "return" and ("return " .. embed(s.expr)) or (s.target .. " = " .. embed(s.expr))
                if s.form == "return" and s.checkRet then
                    fallback = ("return __ilp.ret(%q, %q, %s)"):format(s.checkRet.site, s.checkRet.spec, embed(s.expr))
                end
                if #conds == 0 then
                    text = text
                else
                    text = "if " .. table.concat(conds, " and ") .. " then " .. text .. " else " .. fallback .. " end"
                end
                if s.form == "local" then text = "local " .. s.target .. " " .. text end
            end
            local toks = lex(text, "(cdscalar)")
            local pieces = {}
            for _, t in ipairs(toks) do
                if t.t ~= "eof" then
                    local m = t.t == "name" and t.v:match("^__EMBED(%d+)__$")
                    if m then pieces[#pieces + 1] = { node = embeds[tonumber(m)] }
                    else
                        local ty = (t.t == "kw") and "name" or (t.v == "." and "op1dot" or t.t)
                        pieces[#pieces + 1] = { t.v, l, ty }
                    end
                end
            end
            return { k = "RawStat", l = l, pieces = pieces }
        end

        -- reads: x:double(), HighsCDouble.double(x), x:lt(e) ...
        local function dbl(e, l)
            if e.k == "Name" and e.decl and cand[e.decl] then
                local P = pairOf[e.decl]
                return { { "(", l }, { P.hi, l, "name" }, { "+", l, "op" }, { P.lo, l, "name" }, { ")", l } }
            end
            if e.k == "Number" then return { { e.raw, l, "num" } } end
            if isNumLit(e) then return { { "(", l }, { "-", l, "op" }, { e.a.raw, l, "num" }, { ")", l } } end
            -- double(-v) is -double(v) (the negation is exact)
            if isNegName(e) then
                local p = { { "(", l }, { "-", l, "op" } }
                append(p, dbl(e.a, l))
                p[#p + 1] = { ")", l }
                return p
            end
            local n = e.name
            -- a local known to be a number, or a HighsCDouble
            local role = annRole(e.decl)
            if role == "num" then return { { n, l, "name" } } end
            if role == "cd" then
                return { { "(", l }, { n, l, "name" }, { ".", l, "op1dot" }, { "hi", l, "name" }, { "+", l, "op" }, { n, l, "name" }, { ".", l, "op1dot" }, { "lo", l, "name" }, { ")", l } }
            end
            -- double(v) of a local of unknown type
            return { { "(", l }, { "type", l, "name" }, { "(", l }, { n, l, "name" }, { ")", l }, { "==", l, "op" }, { '"number"', l, "str" },
                { "and", l, "name" }, { n, l, "name" }, { "or", l, "name" }, { n, l, "name" }, { ".", l, "op1dot" }, { "hi", l, "name" },
                { "+", l, "op" }, { n, l, "name" }, { ".", l, "op1dot" }, { "lo", l, "name" }, { ")", l } }
        end
        local CMP = { lt = "<", le = "<=", gt = ">", ge = ">=", eq = "==", ne = "~=" }
        local function replaceReads() walk(fnode, function(n, p, fld, d2, fn)
            if fn ~= fnode then return end
            local l = n.l
            if n.k == "Method" and READS[n.name] and n.obj.k == "Name" and n.obj.decl and cand[n.obj.decl] then
                local pieces = { { "(", l } }
                append(pieces, dbl(n.obj, l))
                if n.name ~= "double" then
                    pieces[#pieces + 1] = { CMP[n.name], l, "op" }
                    append(pieces, dbl(n.args[1], l))
                end
                pieces[#pieces + 1] = { ")", l }
                replaceNode(n, { k = "Raw", l = l, pieces = pieces })
                bump(f, "cdscalar: read of a pair")
                return false
            elseif isDoubleCall(n) and n.args[1].k == "Name" and n.args[1].decl and cand[n.args[1].decl] then
                local pieces = dbl(n.args[1], l)
                replaceNode(n, { k = "Raw", l = l, pieces = pieces })
                bump(f, "cdscalar: read of a pair")
                return false
            elseif n.k == "Method" and READS[n.name] and n.form == "paren" and n.obj.k == "Name" and n.obj.decl and annRole(n.obj.decl) == "cd"
                and ((n.name == "double" and #n.args == 0) or (n.name ~= "double" and #n.args == 1 and pureArg(n.args[1])
                    and not (n.args[1].k == "Name" and cand[n.args[1].decl]) and not (isNegName(n.args[1]) and cand[n.args[1].a.decl]))) then
                -- x:le(v) ... on a local known to be a HighsCDouble: on its fields
                local pieces = { { "(", l } }
                append(pieces, dbl(n.obj, l))
                if n.name ~= "double" then
                    pieces[#pieces + 1] = { CMP[n.name], l, "op" }
                    append(pieces, dbl(n.args[1], l))
                end
                pieces[#pieces + 1] = { ")", l }
                replaceNode(n, { k = "Raw", l = l, pieces = pieces })
                bump(f, "cdscalar: read of a known HighsCDouble")
                return false
            elseif isDoubleCall(n) and n.args[1].k == "Name" and n.args[1].decl and annRole(n.args[1].decl) then
                local pieces = dbl(n.args[1], l)
                replaceNode(n, { k = "Raw", l = l, pieces = pieces })
                bump(f, "cdscalar: read of a known HighsCDouble or number")
                return false
            end
        end) end
        -- statements
        local blocks = {}
        walk(fnode, function(n, p, fld, d2, fn)
            if fn ~= fnode and n ~= fnode then return end
            local k = n.k
            if n == fnode then blocks[#blocks + 1] = n.body
            elseif k == "Do" or k == "While" or k == "Repeat" or k == "NumFor" or k == "GenFor" then blocks[#blocks + 1] = n.body
            elseif k == "If" then
                for _, b in ipairs(n.blocks) do blocks[#blocks + 1] = b end
                if n.elseBlock then blocks[#blocks + 1] = n.elseBlock end
            end
        end)
        -- all statements are generated first; the function is changed only if
        -- every one fits the locals limit
        local todo = {}
        local worst = 0
        for _, blist in ipairs(blocks) do
            for i, s in ipairs(blist) do
                local target
                if s.k == "Local" and #s.names == 1 and cand[s.names[1]] and declStat[s.names[1]] == s then target = true
                elseif s.k == "Assign" and #s.targets == 1 and s.targets[1].k == "Name" and s.targets[1].decl and cand[s.targets[1].decl] then target = true
                elseif s.k == "Assign" and #s.targets > 1 and #s.exprs == 1 and s.targets[1].k == "Name" and s.targets[1].decl
                    and cand[s.targets[1].decl] and pairCall(s.exprs[1]) then target = true
                elseif s.k == "Return" and s.pairRet then target = true
                elseif s.k == "CallStat" and s.call.k == "Method" and OPS[s.call.name] and s.call.obj.k == "Name" and s.call.obj.decl and cand[s.call.obj.decl] then target = true
                elseif cdref and s.k == "CallStat" and s.call.k == "Method" and OPS[s.call.name] and s.call.form == "paren"
                    and ((s.call.name == "renormalize" and #s.call.args == 0) or (s.call.name ~= "renormalize" and #s.call.args == 1)) then
                    -- any other receiver: guarded by its metatable (unless it is
                    -- known to be a HighsCDouble)
                    target = "guarded"
                end
                -- y = E, local y = E, return E: an arithmetic expression on locals,
                -- literals and HighsCDouble.new(...) of them, computed on pairs
                -- under a guard on the locals' types, the result made as an object
                if not target then
                    local plan = gexprPlan(s, cdGuess)
                    if plan then
                        roleMode = plan.roles
                        local before = counter
                        local new = lowerStatement({ k = "GExpr", expr = plan.E, form = plan.form, target = plan.tname, guards = plan.guards,
                            checkRet = s.checkRet }, s.l)
                        if counter - before > worst then worst = counter - before end
                        todo[#todo + 1] = { blist, i, new }
                        target = "done"
                        roleMode = nil
                        if opts.guards then
                            for _, g in ipairs(plan.guards) do
                                for _, pd in ipairs(fnode.params) do
                                    if pd.name == g.name then guardReport[#guardReport + 1] = f.path .. ":" .. s.l .. " parameter " .. g.name .. " (" .. g.role .. ")" end
                                end
                            end
                        end
                    end
                end
                if not target and s.k == "If" and leftmostRead(s.conds[1]) then
                    local before = counter
                    local m = leftmostRead(s.conds[1])
                    local P = { hi = fresh("rh"), lo = fresh("rl") }
                    local prefix = lowerStatement({ k = "ReadPrefix", expr = m.obj, pair = P }, s.l)
                    if counter - before > worst then worst = counter - before end
                    todo[#todo + 1] = { blist, i, { k = "Do", body = { prefix, s }, l = s.l, endLine = s.l },
                        read = m, pair = P }
                end
                if target == "guarded" then
                    local before = counter
                    guardNames = {}
                    if s.call.args[1] then cdExpr(s.call.args[1]) end
                    local o = s.call.obj
                    local g = { cdref = cdref, names = guardNames, known = knownRecv(o) }
                    if o.k == "Name" and o.decl and not o.decl.upWrites then g.recv = o.name
                    else g.recv = fresh("r"); g.temp = true end
                    local new = lowerStatement(s, s.l, g)
                    guardNames = nil
                    if opts.guards then
                        local gn = {}
                        if not g.known then gn[1] = o.k == "Name" and o.name or nil end
                        for _, x in ipairs(g.names) do gn[#gn + 1] = x end
                        for _, x in ipairs(gn) do
                            for _, pd in ipairs(fnode.params) do
                                if pd.name == x then guardReport[#guardReport + 1] = f.path .. ":" .. s.l .. " parameter " .. x end
                            end
                        end
                    end
                    if counter - before > worst then worst = counter - before end
                    todo[#todo + 1] = { blist, i, new, guarded = true }
                elseif target == true then
                    local before = counter
                    local new = lowerStatement(s, s.l)
                    -- names made for this statement: an upper bound of its locals
                    if counter - before > worst then worst = counter - before end
                    todo[#todo + 1] = { blist, i, new }
                end
            end
        end
        if fnode.fs.maxActive + #list + worst > 190 then
            bump(f, "cdscalar: function left as it is (locals limit)")
            abandon()
            return
        end
        replaceReads()
        for _, t in ipairs(todo) do
            if t.read then
                -- the read on the computed pair
                local m, P, l = t.read, t.pair, t.read.l
                local pieces = { { "(", l }, { "(", l }, { P.hi, l, "name" }, { "+", l, "op" }, { P.lo, l, "name" }, { ")", l } }
                if m.name ~= "double" then
                    pieces[#pieces + 1] = { CMP[m.name], l, "op" }
                    append(pieces, dbl(m.args[1], l))
                end
                pieces[#pieces + 1] = { ")", l }
                replaceNode(m, { k = "Raw", l = l, pieces = pieces })
                bump(f, "cdscalar: read of an expression computed on pairs")
            end
            t[1][t[2]] = t[3]
            bump(f, "cdscalar: statement on pairs")
        end
        bump(f, "cdscalar: HighsCDouble locals made pairs", #list)
    end)
end

local CD_OK = false
if opts.on.cdscalar or opts.cdFingerprint then
    local h, text = cdTextOk()
    if opts.cdFingerprint then print(h); print(text); os.exit(0) end
    CD_OK = h == CD_FINGERPRINT and not text:find("?", 1, true)
    if not CD_OK then print("build: src/util/HighsCDouble.lua is not the text cdscalar was written from (fingerprint " .. h .. "): cdscalar off") end
end

---------------------------------------------------------------------------
-- --checked: the annotations asserted where they are claimed (before the
-- transformations, which then work on the instrumented code)
---------------------------------------------------------------------------
local ILP_CHECK_TEXT = [[
local __ilp do
local getmetatable, rawget, type, select, tostring, error, pairs = getmetatable, rawget, type, select, tostring, error, pairs
local function is(ty, v)
if ty:sub(-1) == "?" then if v == nil then return true end ty = ty:sub(1, -2) end
if ty:sub(-2) == "[]" then return type(v) == "table" end
if ty == "number" then return type(v) == "number" end
if ty == "integer" then return type(v) == "number" and v % 1 == 0 end
if ty == "boolean" or ty == "string" or ty == "table" or ty == "function" then return type(v) == ty end
local C = LibILP.highs[ty]
local mt = getmetatable(v)
if mt == C then return C ~= nil end
if ty == "HighsCDouble" then return false end
while type(mt) == "table" do
local m2 = getmetatable(mt)
local idx = m2 and rawget(m2, "__index")
if idx == C then return C ~= nil end
mt = idx
end
return false
end
local function desc(v)
local t = type(v)
if t == "table" then
local mt = getmetatable(v)
if mt then for k, c in pairs(LibILP.highs) do if c == mt then return "a table of class " .. k end end end
return "a table" .. (mt and " with a metatable" or "")
end
return t .. " (" .. tostring(v) .. ")"
end
__ilp = {}
function __ilp.chk(site, what, ty, v)
if not is(ty, v) then error("annotation: " .. site .. ": " .. what .. " is " .. desc(v) .. ", claimed " .. ty, 2) end
end
function __ilp.ret(site, spec, ...)
local i = 0
for ty in spec:gmatch("[^,]+") do
i = i + 1
local v = (select(i, ...))
if not is(ty, v) then error("annotation: " .. site .. ": return value " .. i .. " is " .. desc(v) .. ", claimed " .. ty, 2) end
end
return ...
end
end
]]
local function chkStat(f, site, what, ty, d, l)
    return { k = "CallStat", l = l, call = ilpCall(f, "chk", { strNode(site, l), strNode(what, l), strNode(ty, l), { k = "Name", name = d.name, decl = d, l = l } }, l) }
end
local function retSpec(info)
    local t = {}
    for i, r in ipairs(info.returns) do t[i] = r.text end
    return concat(t, ",")
end
local function instrumentFile(f)
    local ast = f.ast
    local any = false
    declCount = declCount + 1
    ilpDecls[f] = { name = "__ilp", id = declCount, fs = ast.fs, line = 1, writes = 0, reads = 0 }
    -- every statement list, with its function
    local lists = {}
    walk(ast, function(node, parent, field, depth, fn)
        local k = node.k
        if k == "Function" then lists[#lists + 1] = { node.body, node }
        elseif k == "Do" or k == "While" or k == "Repeat" or k == "NumFor" or k == "GenFor" then lists[#lists + 1] = { node.body, fn }
        elseif k == "If" then
            for _, b in ipairs(node.blocks) do lists[#lists + 1] = { b, fn } end
            if node.elseBlock then lists[#lists + 1] = { node.elseBlock, fn } end
        end
    end)
    for _, bl in ipairs(lists) do
        local list, fn = bl[1], bl[2]
        for i = #list, 1, -1 do
            local s = list[i]
            local after = {}
            if s.k == "Local" then
                for _, d in ipairs(s.names) do
                    if d.ann then after[#after + 1] = chkStat(f, d.annSite, "local " .. d.name, d.ann.text, d, s.l) end
                end
            elseif s.k == "Assign" then
                for _, t in ipairs(s.targets) do
                    if t.k == "Name" and t.decl and t.decl.ann then
                        after[#after + 1] = chkStat(f, t.decl.annSite, (t.decl.isParam and "parameter " or "local ") .. t.decl.name .. " (assigned)", t.decl.ann.text, t.decl, s.l)
                    end
                end
            end
            for j = #after, 1, -1 do table.insert(list, i + 1, after[j]); any = true end
        end
    end
    walk(ast, function(node)
        if node.k ~= "Function" or not node.ann then return end
        local info = node.ann
        local l = node.l
        for j = #info.params, 1, -1 do
            local d = info.params[j]
            if d.ann then table.insert(node.body, 1, chkStat(f, info.site, "parameter " .. d.name, d.ann.text, d, l)); any = true end
        end
        if #info.returns > 0 then
            local spec = retSpec(info)
            walk(node, function(n2, p2, f2, d2, fn2)
                if n2.k == "Return" and fn2 == node then n2.checkRet = { site = info.site, spec = spec }; any = true end
            end)
            if not endsInReturn(node.body) then
                -- falling off the end returns no value
                node.body[#node.body + 1] = { k = "CallStat", l = node.endLine or l, call = ilpCall(f, "ret", { strNode(info.site, l), strNode(spec, l) }, node.endLine or l) }
            end
        end
    end)
    if any then
        local toks = lex(ILP_CHECK_TEXT, "(checked)")
        local pieces = {}
        for _, t in ipairs(toks) do
            if t.t ~= "eof" then pieces[#pieces + 1] = { t.v, 1, (t.t == "kw") and "name" or (t.v == "." and "op1dot" or t.t) } end
        end
        table.insert(ast.body, 1, { k = "RawStat", l = 1, pieces = pieces })
        ast.fs.maxActive = ast.fs.maxActive + 1
        bump(f, "checked: files with assertions")
    end
end

local function transformFile(f)
    local fi = f.index
    local ast = f.ast
    if opts.checked then instrumentFile(f) end
    if opts.on.cdscalar and CD_OK then cdscalarPass(f) end
    if opts.on.devirt or opts.on.inlinefn or opts.on.lambda then inferLocalClasses(f) end
    if opts.on.inlinefn or opts.on.lambda then inlineFnPass(f) end
    if opts.on.devirt then typePass(f) end
    if opts.on.hoist then hoistPass(f) end
    -- which helper (if any) a callee expression denotes
    local function helperOf(callee)
        if callee.k == "Index" and callee.dot and isHExpr(callee.obj) then
            local v = rawget(loadedH, callee.key.name)
            return helperFn[v] and fixedName(callee.key.name, fi) and helperFn[v]
        elseif callee.k == "Name" and callee.decl then
            local d = callee.decl
            if d.helper ~= nil then return d.helper end
            return false
        end
        return false
    end
    -- local aliases of helpers: local x = H.stdmax (never assigned again), and
    -- HighsVec's own local function isnan
    walk(ast, function(node, parent, field, depth)
        if node.k == "Local" then
            for i, d in ipairs(node.names) do
                local e = node.exprs[i]
                if e and d.writes == 0 and (i < #node.exprs or #node.names == #node.exprs) and e.k == "Index" and e.dot and isHExpr(e.obj) then
                    local v = rawget(loadedH, e.key.name)
                    if helperFn[v] and fixedName(e.key.name, fi) then d.helper = helperFn[v] end
                end
            end
        elseif node.k == "LocalFunction" and f.path == "src/util/HighsVec.lua" and node.decl.name == "isnan" and node.decl.writes == 0 and helperOk.isnan then
            node.decl.helper = "isnan"
        end
    end)

    -- inline
    if opts.on.inline then
        -- a call of isnan/stdmax/stdmin whose arguments are local names or
        -- literals, replaced by the function's expression; true if done
        local function inlineCall(node, how)
            local h = helperOf(node.f)
            if not h then return false end
            local l = node.l
            local args = node.args
            if (h == "isnan") and #args == 1 and args[1].k == "Name" and args[1].decl then
                local p = isnanPieces(args[1], l)
                replaceNode(node, { k = "Raw", l = l, pieces = p })
                bump(f, "inline isnan" .. (how or ""))
                return true
            elseif (h == "stdmax" or h == "stdmin") and #args == 2 and isSimpleArg(args[1]) and isSimpleArg(args[2]) then
                local a, b = args[1], args[2]
                local p = { { "(", l }, { "not", l, "name" }, { "(", l } }
                local parts = {}
                local na, nb = isnanPieces(a, l), isnanPieces(b, l)
                if na then parts[#parts + 1] = na end
                if nb then parts[#parts + 1] = nb end
                local cmp = { { "not", l, "name" }, { "(", l } }
                if h == "stdmax" then append(cmp, argPieces(a, l)); append(cmp, { { "<", l, "op" } }); append(cmp, argPieces(b, l))
                else append(cmp, argPieces(b, l)); append(cmp, { { "<", l, "op" } }); append(cmp, argPieces(a, l)) end
                append(cmp, { { ")", l } })
                parts[#parts + 1] = cmp
                for i, part in ipairs(parts) do
                    if i > 1 then append(p, { { "or", l, "name" } }) end
                    append(p, part)
                end
                append(p, { { ")", l }, { "and", l, "name" } })
                append(p, argPieces(b, l))
                append(p, { { "or", l, "name" } })
                append(p, argPieces(a, l))
                append(p, { { ")", l } })
                replaceNode(node, { k = "Raw", l = l, pieces = p })
                bump(f, "inline " .. h .. (how or ""))
                return true
            end
            return false
        end

        -- Calls with other arguments: where the call is the first thing a
        -- statement evaluates (nothing with an effect is evaluated before its
        -- arguments), its arguments that are not local names or literals are
        -- first given to new locals, in their order, in a statement just
        -- before; the call then is inlined as above. Statements: `local x = e`,
        -- `x = e` and `t.k = e` (t a local, k a literal or local), `return e`,
        -- the first condition of an `if`, the start value of a numeric `for`.
        -- evaluated earlier or later, the same value: a literal, or a local that
        -- no function nested in its own can assign (an expression can change a
        -- local only through such a closure)
        local function pureExpr(e)
            return (e.k == "Name" and e.decl ~= nil and not e.decl.upWrites) or e.k == "Number" or e.k == "String" or e.k == "Nil" or e.k == "True" or e.k == "False"
        end
        local function helperCall(e)
            if e.k ~= "Call" or e.form ~= "paren" then return nil end
            local h = helperOf(e.f)
            if (h == "isnan" and #e.args == 1) or ((h == "stdmax" or h == "stdmin") and #e.args == 2) then return e end
            return nil
        end
        local function leftmostCall(e)
            if e.k == "Call" then return helperCall(e) end
            if e.k == "Paren" or e.k == "Unop" then return leftmostCall(e.a) end
            if e.k == "Binop" then
                local c = leftmostCall(e.a)
                if c then return c end
                if e.op ~= "and" and e.op ~= "or" and pureExpr(e.a) then return leftmostCall(e.b) end
            end
            return nil
        end
        local taken = {}
        for w in f.src:gmatch("[%a_][%w_]*") do taken[w] = true end
        local tmpCount = 0
        local function tmpName()
            repeat tmpCount = tmpCount + 1 until not taken["_t" .. tmpCount]
            return "_t" .. tmpCount
        end
        local blocks = {}
        walk(ast, function(node, parent, field, depth, fn)
            local k = node.k
            if k == "Function" then blocks[#blocks + 1] = { node.body, node }
            elseif k == "Do" or k == "While" or k == "Repeat" or k == "NumFor" or k == "GenFor" then blocks[#blocks + 1] = { node.body, fn }
            elseif k == "If" then
                for _, b in ipairs(node.blocks) do blocks[#blocks + 1] = { b, fn } end
                if node.elseBlock then blocks[#blocks + 1] = { node.elseBlock, fn } end
            end
        end)
        local added = {} -- per function: locals added
        for _, bl in ipairs(blocks) do
            local list, fn = bl[1], bl[2]
            local i = 1
            while i <= #list do
                local s = list[i]
                local c
                if s.k == "Local" and #s.exprs == 1 and #s.names == 1 then c = leftmostCall(s.exprs[1])
                elseif s.k == "Assign" and #s.targets == 1 and #s.exprs == 1 then
                    local t = s.targets[1]
                    if (t.k == "Name" and t.decl) or (t.k == "Index" and pureExpr(t.obj) and t.obj.k == "Name" and (t.dot or pureExpr(t.key))) then
                        c = leftmostCall(s.exprs[1])
                    end
                elseif s.k == "Return" and #s.exprs == 1 then c = leftmostCall(s.exprs[1])
                elseif s.k == "If" then c = leftmostCall(s.conds[1])
                elseif s.k == "NumFor" then c = leftmostCall(s.start) end
                local hoisted = false
                if c then
                    -- the first argument that is not simple goes to a new local
                    local need = (c.args[1] and not isSimpleArg(c.args[1])) and 1 or ((c.args[2] and not isSimpleArg(c.args[2])) and 2 or nil)
                    -- the second argument moves before the first: the first must be
                    -- a value nothing in the second can change
                    if need == 2 and not pureExpr(c.args[1]) and not (c.args[1].k == "Unop" and c.args[1].a.k == "Number") then need = false end
                    if need and (fn.fs.maxActive + (added[fn] or 0)) < 190 then
                        -- arguments before `need` are simple, so evaluating the
                        -- argument early changes no order
                        local name = tmpName()
                        local d = { name = name, line = c.l, writes = 0, reads = 0 }
                        local arg = c.args[need]
                        table.insert(list, i, { k = "Local", names = { d }, exprs = { arg }, l = c.l, eqLine = c.l })
                        c.args[need] = { k = "Name", name = name, decl = d, l = c.l }
                        added[fn] = (added[fn] or 0) + 1
                        bump(f, "inline: argument given to a new local")
                        hoisted = true
                    elseif not need then
                        if inlineCall(c, " (after hoisting)") then hoisted = true end
                    end
                end
                if not hoisted then i = i + 1 end
            end
        end

        walk(ast, function(node, parent, field, depth)
            if node.k == "Call" and node.form == "paren" then
                if inlineCall(node) then return false end
            elseif node.k == "CallStat" and node.call.k == "Call" and node.call.form == "paren" then
                local c = node.call
                if helperOf(c.f) == "vecPush" and #c.args == 2 and c.args[1].k == "Name" and c.args[1].decl
                    and (isSimpleArg(c.args[2]) or c.args[2].k == "String" or c.args[2].k == "True" or c.args[2].k == "False" or c.args[2].k == "Nil") then
                    local l = node.l
                    local v = c.args[1].name
                    local x = c.args[2]
                    local xp
                    if x.k == "String" then xp = { { x.raw, l, "str" } }
                    elseif x.k == "True" then xp = { { "true", l, "name" } }
                    elseif x.k == "False" then xp = { { "false", l, "name" } }
                    elseif x.k == "Nil" then xp = { { "nil", l, "name" } }
                    else xp = argPieces(x, l) end
                    local p = { { v, l, "name" }, { "[", l }, { v, l, "name" }, { ".", l, "op1dot" }, { "n", l, "name" }, { "]", l }, { "=", l, "op" } }
                    append(p, xp)
                    append(p, { { v, l, "name" }, { ".", l, "op1dot" }, { "n", l, "name" }, { "=", l, "op" }, { v, l, "name" }, { ".", l, "op1dot" },
                        { "n", l, "name" }, { "+", l, "op" }, { "1", l, "num" } })
                    replaceNode(node, { k = "RawStat", l = l, pieces = p })
                    bump(f, "inline vecPush")
                end
            end
        end)
    end

    -- fold: H.x numbers, H.E.k and E.k
    if opts.on.fold then
        walk(ast, function(node, parent, field, depth)
            if node.k ~= "Index" or not node.dot then return end
            if node.isTarget then return end -- an assignment target stays
            if isHExpr(node.obj) then
                local name = node.key.name
                local v = rawget(loadedH, name)
                if type(v) == "number" and fixedName(name, fi) then
                    local nn = numberNode(v, node.l)
                    if nn then replaceNode(node, nn); bump(f, "fold H.constant"); return false end
                end
            elseif node.obj.k == "Index" and node.obj.dot and isHExpr(node.obj.obj) then
                local v = foldableField(node.obj.key.name, node.key.name, fi)
                if v then
                    local nn = numberNode(v, node.l)
                    if nn then replaceNode(node, nn); bump(f, "fold H.Enum.k"); return false end
                end
            elseif node.obj.k == "Name" and node.obj.decl and node.obj.decl.enumTable and depth >= 1 then
                local d = node.obj.decl
                local v = foldableField(d.enumName, node.key.name, fi)
                if v and rawget(loadedH, d.enumName) == d.enumTable then
                    local nn = numberNode(v, node.l)
                    if nn then replaceNode(node, nn); bump(f, "fold Enum.k (local alias)"); return false end
                end
            end
        end)
    end

    -- localise: H.x read inside a function body
    if opts.on.localise then
        local uses = {}     -- name -> count
        local sites = {}    -- list of { node, name, fn }
        walk(ast, function(node, parent, field, depth, fn)
            if node.k == "Index" and node.dot and depth >= 1 and not node.isTarget and isHExpr(node.obj)
                and node.obj.k == "Name" then
                local name = node.key.name
                local v = rawget(loadedH, name)
                -- numbers that fold are left to fold (when it is on)
                local folds = opts.on.fold and type(v) == "number" and numberRaw(v)
                if fixedName(name, fi) and not folds then
                    uses[name] = (uses[name] or 0) + 1
                    sites[#sites + 1] = { node = node, name = name, fn = fn }
                end
            end
        end)
        -- the names in use in the file (a new local must not shadow one)
        local taken = {}
        for w in f.src:gmatch("[%a_][%w_]*") do taken[w] = true end
        local localName = {}
        for name in pairs(uses) do
            local cand = "H_" .. name
            while taken[cand] do cand = "_" .. cand end
            localName[name] = cand
        end
        -- upvalue limits: per function, the names used in it or below
        local parentOf = {}
        walk(ast, function(node, parent, field, depth, fn)
            if node.k == "Function" and node ~= ast then parentOf[node] = fn end
        end)
        local enabled = {}
        for name in pairs(uses) do enabled[name] = true end
        while true do
            local perFn = {}
            for _, s in ipairs(sites) do
                if enabled[s.name] then
                    local g = s.fn
                    while g and g ~= ast do
                        perFn[g] = perFn[g] or {}
                        perFn[g][s.name] = true
                        g = parentOf[g]
                    end
                end
            end
            local worst, worstNames
            for g, names in pairs(perFn) do
                local c = 0
                for _ in pairs(names) do c = c + 1 end
                if g.fs.nupvals + c > 60 then worst = g; worstNames = names; break end
            end
            if not worst then break end
            local least, leastCount
            for name in pairs(worstNames) do
                if not leastCount or uses[name] < leastCount then least = name; leastCount = uses[name] end
            end
            enabled[least] = nil
            bump(f, "localise: dropped for the 60-upvalue limit")
        end
        -- main-chunk locals limit
        local list = {}
        for name in pairs(enabled) do list[#list + 1] = name end
        table.sort(list, function(a, b) return uses[a] > uses[b] or (uses[a] == uses[b] and a < b) end)
        local room = 180 - ast.fs.maxActive
        while #list > room do
            enabled[list[#list]] = nil
            list[#list] = nil
            bump(f, "localise: dropped for the 200-locals limit")
        end
        if #list > 0 then
            -- after `local H = LibILP.highs`
            local where
            for i, s in ipairs(ast.body) do
                if s.k == "Local" and #s.names == 1 and s.names[1].isH then where = i; break end
            end
            if not where then
                print("build: " .. f.path .. " has no `local H = LibILP.highs` at the top: nothing localised")
            else
                table.sort(list)
                local hName = ast.body[where].names[1].name
                local l = ast.body[where].l
                for _, s in ipairs(sites) do
                    if enabled[s.name] then
                        replaceNode(s.node, { k = "Name", name = localName[s.name], l = s.node.l })
                        bump(f, "localise H.x read")
                    end
                end
                -- one local statement per 50 names
                local pos = where
                for start = 1, #list, 50 do
                    local p = { { "local", l, "name" } }
                    local last = math.min(#list, start + 49)
                    for i = start, last do
                        if i > start then p[#p + 1] = { ",", l } end
                        p[#p + 1] = { localName[list[i]], l, "name" }
                    end
                    p[#p + 1] = { "=", l, "op" }
                    for i = start, last do
                        if i > start then p[#p + 1] = { ",", l } end
                        p[#p + 1] = { hName, l, "name" }; p[#p + 1] = { ".", l, "op1dot" }; p[#p + 1] = { list[i], l, "name" }
                    end
                    pos = pos + 1
                    table.insert(ast.body, pos, { k = "RawStat", l = l, pieces = p })
                end
                bump(f, "localise: file-level locals", #list)
            end
        end
    end
end

-- assignment targets must not be rewritten
for _, f in ipairs(files) do
    walk(f.ast, function(node)
        if node.k == "Assign" then for _, t in ipairs(node.targets) do t.isTarget = true end
        elseif node.k == "FunctionStat" then node.target.isTarget = true end
    end)
end

---------------------------------------------------------------------------
-- Output
---------------------------------------------------------------------------
local t1 = os.clock()
if opts.on.devirt or opts.on.hoist or opts.on.inlinefn or opts.on.lambda then prepareTypes() end
for _, f in ipairs(files) do
    if opts.on.localise or opts.on.fold or opts.on.inline or opts.on.devirt or opts.on.hoist or opts.on.inlinefn or opts.on.cdscalar or opts.on.lambda then transformFile(f) end
end
local outFiles = {}
local P2mod = opts.passes2 and dofile(TOOLS_DIR .. "/passes2.lua")
local passes2 = P2mod and P2mod.setup(opts.passes2, { lex = lex, parse = parse, printAst = printAst, walk = walk, strip = opts.on.strip, readFile = readFile,
    bump = function(p, w, n) bump({ path = p }, w, n) end, fixedName = fixedName,
    -- where the function H.name of the loaded library was defined: path, line
    hDefAt = function(name)
        local v = rawget(loadedH, name)
        if type(v) ~= "function" then return nil end
        local info = debug.getinfo(v, "S")
        if info.what ~= "Lua" then return nil end
        return info.source:sub(2), info.linedefined
    end })
local printed = {}
for i, f in ipairs(files) do printed[i] = { path = f.path, text = printAst(f.ast, opts.on.strip) } end
-- (the whole-program facts of passes2's xinline: every file's text, in TOC order)
if passes2 and P2mod.prepare then P2mod.prepare(printed) end
for i, f in ipairs(files) do
    local text = printed[i].text
    if passes2 then text = passes2(text, f.path) end
    local chunk, problem = loadstring(text, "@" .. opts.out .. "/" .. f.path)
    if not chunk then error("build: the output for " .. f.path .. " does not compile: " .. problem) end
    outFiles[#outFiles + 1] = { path = f.path, text = text }
end
os.execute("rm -rf '" .. opts.out .. "' && mkdir -p '" .. opts.out .. "'")
local dirs = {}
for _, of in ipairs(outFiles) do
    local dir = (opts.out .. "/" .. of.path):match("^(.*)/[^/]*$")
    if dir and not dirs[dir] then os.execute("mkdir -p '" .. dir .. "'"); dirs[dir] = true end
    writeFile(opts.out .. "/" .. of.path, of.text)
end
-- files under src/ that the TOC does not list: copied as they are (tests may
-- load them by name)
do
    local p = io.popen("find src -name '*.lua'")
    for path in p:lines() do
        if not fileByPath[path] then
            local dir = (opts.out .. "/" .. path):match("^(.*)/[^/]*$")
            if not dirs[dir] then os.execute("mkdir -p '" .. dir .. "'"); dirs[dir] = true end
            writeFile(opts.out .. "/" .. path, readFile(path))
        end
    end
    p:close()
end
writeFile(opts.out .. "/LibILP.toc", concat(tocLines, "\n") .. "\n")

local inBytes, outBytes = 0, 0
for i, f in ipairs(files) do inBytes = inBytes + #f.src; outBytes = outBytes + #outFiles[i].text end
local on = {}
for _, t in ipairs(ALL) do if opts.on[t] then on[#on + 1] = t end end
print(format("build: %d files to %s/ (%s), %.0f KiB -> %.0f KiB, %.2f s",
    #files, opts.out, #on > 0 and concat(on, ",") or "no transformation", inBytes / 1024, outBytes / 1024, os.clock() - clockStart))
if #unsafeDynamic > 0 then
    print("build: computed-key writes into H that may run after load (nothing localised or folded): " .. concat(unsafeDynamic, ", "))
end
if #hEscapes > 0 then print("build: H used as a value inside a function at " .. concat(hEscapes, ", ")) end
print(format("build: annotations: %d functions (%d parameters, %d return values), %d locals; %d claims agree with the C++ declarations, %d warnings%s",
    annCount.functions, annCount.params, annCount.returns, annCount.locals, annCount.checked, #annWarnings,
    opts.checked and "; asserted (--checked)" or ""))
if opts.guards then
    for _, g in ipairs(guardReport) do print("guard: " .. g) end
end
-- the whole-program facts decide how much is localised: a drop means they
-- were weakened (a stray file writing into H), the output stays correct but
-- slow. Recorded 2026-11-25 for the src of 23:38: 783.
local LOCALISED_EXPECTED = 783
if opts.on.localise then
    local n = stats["localise: file-level locals"] and stats["localise: file-level locals"].total or 0
    print(format("build: %d names localised (expected at least %d)", n, math.floor(LOCALISED_EXPECTED * 0.95)))
    if n < LOCALISED_EXPECTED * 0.95 then
        io.stderr:write(format("build: FAILED: only %d names localised, %d expected: something weakens the whole-program facts\n", n, LOCALISED_EXPECTED))
        os.exit(1)
    end
end
local keys = {}
for k in pairs(stats) do keys[#keys + 1] = k end
table.sort(keys)
for _, k in ipairs(keys) do
    print(format("  %-48s %7d", k, stats[k].total))
    if opts.report then
        local fl = {}
        for path, c in pairs(stats[k].files) do fl[#fl + 1] = { path, c } end
        table.sort(fl, function(a, b) return a[2] > b[2] end)
        for i = 1, math.min(#fl, 8) do print(format("      %6d  %s", fl[i][2], fl[i][1])) end
    end
end
