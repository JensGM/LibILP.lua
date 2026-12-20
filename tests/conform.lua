-- Checks that LibILP will run inside World of Warcraft (a plain Lua 5.1
-- interpreter, no JIT, no io/os/require/debug, one global table shared by
-- every addon). From the addon folder:
--
--   luajit tests/conform.lua [text]        the static checks and the load in the game's
--                                          environment (only files whose path contains text)
--   luajit tests/conform.lua --run [text]  runs the ported tests (those matching text) with
--                                          _G watched: undefined globals read and new globals
--                                          written by the library, H.tick() reached through a
--                                          C function or metamethod, bad string.format integers
--   luajit tests/conform.lua --report      both, over everything, and writes CONFORMANCE.md
--   luajit tests/conform.lua --report --no-run   the same without the test run
--
-- Times on the development machine (2026-11-24): the static checks and the
-- load take under a second for all of src/; --run takes as long as the
-- ported suite (about 14 minutes at that date) plus a few per cent.
--
-- Prints one line per finding, `file:line: kind: detail`, then a count per
-- kind, and exits with 1 if any finding is of a kind marked as an error.
--
-- What is checked, and how:
--  * Lua 5.1 syntax, by a tokenizer and a recursive-descent parser written
--    after Lua 5.1's llex.c and lparser.c (no Lua 5.1 is installed on the
--    development machine; if one is, `luac5.1 -p` is also run on each file).
--    LuaJIT accepts things Lua 5.1 refuses: goto and labels, `break` in the
--    middle of a block, empty statements, `\x \z \u` escapes, hexadecimal
--    floats, `LL`/`ULL`/`i` and binary literals, non-ASCII bytes in names.
--  * Every global read and written, with scopes resolved as Lua 5.1 resolves
--    them, classified: library functions the game does not have (guarded or
--    not), names that are not standard, writes other than `LibILP`. The
--    LuaJIT bytecode (jit.util) of each file is compared with the parser's
--    result, as a check on the checker.
--  * Per function, the most local variables active at once (Lua 5.1: 200)
--    and the upvalues (60); the parser's nesting depth (200 "syntax
--    levels"); files over 1 MB.
--  * The load of LibILP.toc in order, each chunk with setfenv into a copy of
--    the game's global environment, as the game loads the addon.

local VERSION_51 = _VERSION == "Lua 5.1"
local IS_JIT = rawget(_G, "jit") ~= nil
local byte, sub, find, format, gsub, rep = string.byte, string.sub, string.find, string.format, string.gsub, string.rep
local floor = math.floor
local unpack = rawget(_G, "unpack") or table.unpack
local clock = os.clock

local START = clock()
local ROOT_CHECK = io.open("LibILP.toc", "rb")
if not ROOT_CHECK then
    io.stderr:write("conform.lua: run it from the addon folder (where LibILP.toc is)\n")
    os.exit(2)
end
ROOT_CHECK:close()

---------------------------------------------------------------------------
-- Arguments
---------------------------------------------------------------------------
local mode, filter, noRun = "static", nil, false
do
    local i = 1
    while arg and arg[i] do
        local a = arg[i]
        if a == "--run" then mode = "run"
        elseif a == "--report" then mode = "report"
        elseif a == "--no-run" then noRun = true
        elseif a == "--help" or a == "-h" then
            print("usage: luajit tests/conform.lua [--run|--report] [filter]")
            os.exit(0)
        else filter = a end
        i = i + 1
    end
end

---------------------------------------------------------------------------
-- Kinds of finding, most serious first
---------------------------------------------------------------------------
local KINDS = {
    { "load-luajit", "error", "the file does not compile under LuaJIT either (the tests cannot load it)" },
    { "toc-missing", "error", "LibILP.toc lists a file that does not exist" },
    { "stripped-load", "error", "raises while loading in the game's environment" },
    { "luac51", "error", "refused by a real Lua 5.1 (luac -p)" },
    { "syntax", "error", "not Lua 5.1 syntax (the game refuses the whole file)" },
    { "goto", "error", "goto statement (Lua 5.1 has none)" },
    { "label", "error", "::label:: (Lua 5.1 has none)" },
    { "break-not-last", "error", "break that is not the last statement of its block" },
    { "empty-statement", "error", "a ';' with no statement before it" },
    { "ambiguous-call", "error", "'(' at the start of a line after an expression (Lua 5.1: ambiguous syntax)" },
    { "operator", "error", "operator Lua 5.1 lacks (// & | ~ << >>)" },
    { "number-literal", "error", "LuaJIT number literal (hex float, binary, LL/ULL/i)" },
    { "escape", "error", "string escape Lua 5.1 lacks (\\x \\z \\u): the string has other bytes in game" },
    { "long-nesting", "error", "[[ inside a [[...]] string or comment (Lua 5.1: nesting is deprecated, an error)" },
    { "non-ascii", "error", "byte above 127 outside strings and comments" },
    { "file-size", "error", "file over 1 MB" },
    { "limit-locals", "error", "more than 200 local variables active in one function" },
    { "limit-upvalues", "error", "more than 60 upvalues in one function" },
    { "limit-levels", "error", "nesting deeper than Lua 5.1's 200 syntax levels" },
    { "missing-api", "error", "library function the game does not have, unguarded" },
    { "api-arity", "error", "standard function called with arguments Lua 5.1 ignores" },
    { "format-spec", "error", "string.format conversion Lua 5.1 lacks" },
    { "nan-test", "error", "x ~= x / x == x as a NaN test: in game every comparison with a NaN is true" },
    { "stdlib-write", "error", "writes into a standard library table shared with every addon" },
    { "global-write", "error", "writes a global (only LibILP may be written)" },
    { "global-read", "error", "reads a global that is not standard (missing local, misspelt name?)" },
    { "load-global-write", "error", "wrote a new global while loading in the game's environment" },
    { "load-global-read", "error", "read an undefined global while loading in the game's environment" },
    { "run-global-write", "error", "wrote a new global while the tests ran" },
    { "run-global-read", "error", "read an undefined global while the tests ran" },
    { "run-yield-across-c", "error", "H.tick() (which may yield) reached through a C function, metamethod or for-iterator: Lua 5.1 cannot yield there" },
    { "run-format-int", "error", "string.format integer conversion given a non-integer or a value outside 32 bits" },
    { "run-unpack-size", "error", "unpack of more values than Lua 5.1's C stack takes (about 8000)" },
    { "limit-registers", "warning", "a call with so many arguments that Lua 5.1 may run out of its 250 registers" },
    { "limit-near", "warning", "within reach of a Lua 5.1 limit" },
    { "escape-unknown", "warning", "unknown string escape (Lua 5.1 keeps the letter, drops the backslash)" },
    { "hex-large", "warning", "hexadecimal literal above 0xFFFFFFFF (Lua 5.1 may read it through 32-bit strtoul)" },
    { "int-literal-53", "warning", "integer literal above 2^53 (not exact as a double)" },
    { "metamethod", "warning", "metamethod Lua 5.1 does not call for a table" },
    { "bom", "warning", "UTF-8 byte order mark" },
    { "not-in-toc", "warning", "file under src/ that LibILP.toc does not list: the game never loads it" },
    { "missing-api-guarded", "note", "library function the game does not have, behind a guard" },
    { "global-read-guarded", "note", "non-standard global read behind a guard" },
    { "pairs-order", "note", "pairs/next: the order differs between LuaJIT and Lua 5.1 (check results do not depend on it)" },
    { "print", "note", "print: in game this goes to the chat frame" },
    { "checker-mismatch", "note", "the parser and LuaJIT's bytecode disagree on a global (a checker bug, or LuaJIT-only syntax)" },
}
local KIND = {}
for rank, k in ipairs(KINDS) do KIND[k[1]] = { rank = rank, sev = k[2], title = k[3], name = k[1] } end
local SEV_RANK = { error = 1, warning = 2, note = 3 }

local findings = {}
local seen = {}
local function addFinding(file, line, kind, detail)
    assert(KIND[kind], kind)
    local key = file .. "\0" .. line .. "\0" .. kind .. "\0" .. detail
    if seen[key] then return end
    seen[key] = true
    findings[#findings + 1] = { file = file, line = line, kind = kind, detail = detail }
end

---------------------------------------------------------------------------
-- What the game has
---------------------------------------------------------------------------
local function set(text)
    local s = {}
    for w in text:gmatch("[%w_]+") do s[w] = true end
    return s
end
-- Globals of Lua 5.1 that the game keeps, and the WoW ones the library may use.
local STD_GLOBALS = set([[assert collectgarbage error _G getfenv getmetatable ipairs loadstring next pairs
    pcall print rawequal rawget rawset select setfenv setmetatable tonumber tostring type unpack xpcall
    _VERSION gcinfo LibILP LibStub CreateFrame debugprofilestop debugstack geterrorhandler]])
-- The standard tables, with what Lua 5.1 (and the game) puts in them.
local STDLIB = {
    string = set("byte char dump find format gfind gmatch gsub len lower match rep reverse sub upper"),
    table = set("concat insert maxn remove sort getn setn foreach foreachi"),
    math = set([[abs acos asin atan atan2 ceil cos cosh deg exp floor fmod frexp huge ldexp log log10 max
        min mod modf pi pow rad random randomseed sin sinh sqrt tan tanh]]),
    coroutine = set("create resume running status wrap yield"),
    bit = set("band bor bxor bnot lshift rshift arshift"),
}
-- Globals the game does not have at all.
local FORBIDDEN = set([[io os require debug package loadfile dofile load module newproxy ffi jit utf8 bit32]])
local METAMETHODS_51_IGNORES = set("__len __pairs __ipairs __gc __close __idiv __band __bor __bxor __shl __shr __bnot __name")
-- Standard functions whose extra arguments Lua 5.1 ignores (LuaJIT honours them).
local ARITY = { xpcall = 2, ["math.log"] = 1, ["math.atan"] = 1, ["string.rep"] = 2 }
local FORMAT_OK = set("c d i o u x X e E f g G q s")

---------------------------------------------------------------------------
-- Files
---------------------------------------------------------------------------
local function readFile(path)
    local f = io.open(path, "rb")
    if not f then return nil end
    local text = f:read("*a")
    f:close()
    return text
end

local tocFiles, inToc = {}, {}
for line in io.lines("LibILP.toc") do
    line = line:gsub("\r$", "")
    if not line:find("^%s*#") and line:find("%.lua%s*$") then
        local path = line:gsub("%s+$", ""):gsub("\\", "/")
        tocFiles[#tocFiles + 1] = path
        inToc[path] = true
    end
end
local allFiles, listed = {}, {}
for _, path in ipairs(tocFiles) do allFiles[#allFiles + 1] = path; listed[path] = true end
do
    local list = io.popen("find src -name '*.lua' | LC_ALL=C sort")
    for path in list:lines() do
        if not listed[path] then allFiles[#allFiles + 1] = path; listed[path] = true end
    end
    list:close()
end
-- A filter that names a file outside the list checks that file (for trying the checker out).
if filter and not listed[filter] and readFile(filter) then
    allFiles[#allFiles + 1] = filter
    listed[filter] = true
end
local function wanted(path) return not filter or path:find(filter, 1, true) ~= nil end
local function isLibSource(src)
    return src and (src:find("^src/") ~= nil or src == "LibILP.lua" or src:find("/src/") ~= nil or src:find("LibILP%.lua$") ~= nil)
end

---------------------------------------------------------------------------
-- Tokenizer (after Lua 5.1's llex.c)
---------------------------------------------------------------------------
local NAME, KW, NUM, STR, OP, EOF = 1, 2, 3, 4, 5, 0
local KEYWORDS = set("and break do else elseif end false for function if in local nil not or repeat return then true until while")
local ESC_OK = {}
for c in ("abfnrtv\\\"'"):gmatch(".") do ESC_OK[byte(c)] = true end
local SINGLE = {}
for c in ("+*%^#(){}];,"):gmatch(".") do SINGLE[byte(c)] = c end

local function countLines(s, i, j)
    local n = 0
    while true do
        local k = find(s, "\n", i, true)
        if not k or k > j then return n end
        n = n + 1
        i = k + 1
    end
end

local function lex(src, report)
    local tt, tv, tl = {}, {}, {}
    local n, pos, line, len = 0, 1, 1, #src
    local function push(ty, val, ln) n = n + 1; tt[n] = ty; tv[n] = val; tl[n] = ln or line end
    if sub(src, 1, 3) == "\239\187\191" then
        report(1, "bom", "the file starts with a UTF-8 byte order mark")
        pos = 4
    end
    if byte(src, pos) == 35 then
        report(1, "syntax", "first line starts with '#': only the stand-alone interpreter skips it")
        pos = find(src, "\n", pos, true) or len + 1
    end
    -- a long bracket whose content starts at i; returns the position after it and the content
    local function long(i, eqs, what)
        local close = "]" .. eqs .. "]"
        local s, e = find(src, close, i, true)
        if not s then
            report(line, "syntax", "unfinished long " .. what)
            return len + 1, sub(src, i)
        end
        if eqs == "" then
            local k = find(src, "[[", i, true)
            if k and k < s then
                report(line + countLines(src, i, k), "long-nesting", "'[[' inside a [[...]] " .. what .. " (use [=[ ... ]=])")
            end
        end
        line = line + countLines(src, i, s)
        return e + 1, sub(src, i, s - 1)
    end
    while pos <= len do
        local c = byte(src, pos)
        if c == 10 then
            line = line + 1; pos = pos + 1
        elseif c == 32 or c == 9 or c == 13 or c == 11 or c == 12 then
            pos = pos + 1
        elseif (c >= 97 and c <= 122) or (c >= 65 and c <= 90) or c == 95 then
            local _, e = find(src, "^[%w_]*", pos + 1)
            local word = sub(src, pos, e)
            pos = e + 1
            if KEYWORDS[word] then push(KW, word) else push(NAME, word) end
            local nb = byte(src, pos)
            if nb and nb >= 128 then
                local _, e2 = find(src, "^[\128-\255%w_]*", pos)
                report(line, "non-ascii", "name '" .. word .. "' continues with bytes above 127")
                pos = e2 + 1
            end
        elseif c == 45 then -- '-'
            if byte(src, pos + 1) == 45 then
                local s, e, eqs = find(src, "^%[(=*)%[", pos + 2)
                if s then pos = long(e + 1, eqs, "comment")
                else pos = find(src, "\n", pos + 2, true) or len + 1 end
            else
                push(OP, "-"); pos = pos + 1
            end
        elseif (c >= 48 and c <= 57) or (c == 46 and (byte(src, pos + 1) or 0) >= 48 and (byte(src, pos + 1) or 0) <= 57) then
            local lj
            local s, e = find(src, "^0[xX]%x*%.?%x*[pP][+-]?%d+", pos)
            if s then lj = "hexadecimal float"
            else
                s, e = find(src, "^0[bB][01]+", pos)
                if s then lj = "binary literal"
                else
                    s, e = find(src, "^0[xX]%x+%.%x*", pos)
                    if s then lj = "hexadecimal fraction" end
                end
            end
            if lj then
                local _, e2 = find(src, "^[uUlLi]*", e + 1)
                report(line, "number-literal", lj .. " " .. sub(src, pos, e2))
                push(NUM, "0")
                pos = e2 + 1
            else
                -- read_numeral of Lua 5.1: digits and dots, an exponent, then letters
                local _, q = find(src, "^[%d%.]*", pos)
                q = q + 1
                local cc = byte(src, q)
                if cc == 69 or cc == 101 then
                    q = q + 1
                    cc = byte(src, q)
                    if cc == 43 or cc == 45 then q = q + 1 end
                end
                local _, e3 = find(src, "^[%w_]*", q)
                local text = sub(src, pos, e3)
                pos = e3 + 1
                local hex = text:find("^0[xX]%x+$")
                local dec = text:find("^%d+%.?%d*$") or text:find("^%.%d+$")
                    or text:find("^%d+%.?%d*[eE][+-]?%d+$") or text:find("^%.%d+[eE][+-]?%d+$")
                if hex then
                    if #text > 10 and tonumber(text) > 4294967295 then
                        report(line, "hex-large", text)
                    end
                elseif dec then
                    if not text:find("[%.eE]") and tonumber(text) > 2 ^ 53
                        and format("%.0f", tonumber(text)) ~= text:gsub("^0+(%d)", "%1") then
                        report(line, "int-literal-53", text .. " is read as " .. format("%.0f", tonumber(text)))
                    end
                else
                    local base = text:match("^(.-)[uU]?[lL][lL]$") or text:match("^(.-)i$")
                    if base and (base:find("^0[xX]%x+$") or base:find("^%d+%.?%d*$")) then
                        report(line, "number-literal", "LuaJIT literal " .. text)
                    else
                        report(line, "syntax", "malformed number near '" .. text .. "'")
                    end
                end
                push(NUM, text)
            end
        elseif c == 34 or c == 39 then
            local startLine = line
            local i = pos + 1
            local pat = c == 34 and '[\\\n"]' or "[\\\n']"
            local content
            while true do
                local s = find(src, pat, i)
                if not s then
                    report(startLine, "syntax", "unfinished string")
                    content = sub(src, pos + 1); pos = len + 1
                    break
                end
                local ch = byte(src, s)
                if ch == c then
                    content = sub(src, pos + 1, s - 1); pos = s + 1
                    break
                elseif ch == 10 then
                    report(line, "syntax", "unfinished string")
                    content = sub(src, pos + 1, s - 1); pos = s
                    break
                else
                    local e = byte(src, s + 1)
                    if e == 10 then
                        line = line + 1; i = s + 2
                    elseif e == 13 then
                        line = line + 1; i = s + 2
                        if byte(src, i) == 10 then i = i + 1 end
                    elseif e and ESC_OK[e] then
                        i = s + 2
                    elseif e and e >= 48 and e <= 57 then
                        local _, de, digits = find(src, "^(%d%d?%d?)", s + 1)
                        if tonumber(digits) > 255 then report(line, "syntax", "escape sequence too large: \\" .. digits) end
                        i = de + 1
                    elseif e == 120 or e == 122 or e == 117 then
                        local _, e2 = find(src, e == 117 and "^u{%x*}" or (e == 120 and "^x%x?%x?" or "^z"), s + 1)
                        report(line, "escape", "\\" .. sub(src, s + 1, e2 or s + 1))
                        i = s + 2
                    elseif not e then
                        i = s + 1
                    else
                        report(line, "escape-unknown", "\\" .. string.char(e))
                        i = s + 2
                    end
                end
            end
            push(STR, content, startLine)
        elseif c == 91 then -- '['
            local s, e, eqs = find(src, "^%[(=*)%[", pos)
            if s then
                local startLine = line
                local content
                pos, content = long(e + 1, eqs, "string")
                push(STR, content, startLine)
            else
                if byte(src, pos + 1) == 61 then report(line, "syntax", "invalid long string delimiter") end
                push(OP, "["); pos = pos + 1
            end
        elseif c == 61 then
            if byte(src, pos + 1) == 61 then push(OP, "=="); pos = pos + 2 else push(OP, "="); pos = pos + 1 end
        elseif c == 60 or c == 62 then -- < >
            local nb = byte(src, pos + 1)
            local ch = c == 60 and "<" or ">"
            if nb == 61 then push(OP, ch .. "="); pos = pos + 2
            elseif nb == c then report(line, "operator", ch .. ch); push(OP, "+"); pos = pos + 2
            else push(OP, ch); pos = pos + 1 end
        elseif c == 126 then -- ~
            if byte(src, pos + 1) == 61 then push(OP, "~="); pos = pos + 2
            else report(line, "operator", "~"); push(OP, "+"); pos = pos + 1 end
        elseif c == 47 then -- /
            if byte(src, pos + 1) == 47 then report(line, "operator", "//"); push(OP, "/"); pos = pos + 2
            else push(OP, "/"); pos = pos + 1 end
        elseif c == 38 or c == 124 then
            report(line, "operator", string.char(c)); push(OP, "+"); pos = pos + 1
        elseif c == 58 then -- :
            if byte(src, pos + 1) == 58 then
                local s, e, name = find(src, "^::%s*([%a_][%w_]*)%s*::", pos)
                if s then
                    report(line, "label", "::" .. name .. "::")
                    line = line + countLines(src, s, e)
                    pos = e + 1
                else
                    push(OP, ":"); push(OP, ":"); pos = pos + 2
                end
            else
                push(OP, ":"); pos = pos + 1
            end
        elseif c == 46 then -- .
            if byte(src, pos + 1) == 46 then
                if byte(src, pos + 2) == 46 then push(OP, "..."); pos = pos + 3
                else push(OP, ".."); pos = pos + 2 end
            else
                push(OP, "."); pos = pos + 1
            end
        elseif SINGLE[c] then
            push(OP, SINGLE[c]); pos = pos + 1
        else
            if c >= 128 then
                local _, e = find(src, "^[\128-\255]+", pos)
                report(line, "non-ascii", "bytes above 127 outside a string or comment")
                pos = e + 1
            else
                report(line, "syntax", format("unexpected character '%s'", string.char(c)))
                pos = pos + 1
            end
        end
    end
    n = n + 1; tt[n] = EOF; tv[n] = "<eof>"; tl[n] = line
    return { t = tt, v = tv, l = tl, n = n }
end

---------------------------------------------------------------------------
-- Parser (after Lua 5.1's lparser.c): scopes, globals, limits
---------------------------------------------------------------------------
local BINARY = {
    ["+"] = { 6, 6 }, ["-"] = { 6, 6 }, ["*"] = { 7, 7 }, ["/"] = { 7, 7 }, ["%"] = { 7, 7 },
    ["^"] = { 10, 9 }, [".."] = { 5, 4 },
    ["=="] = { 3, 3 }, ["~="] = { 3, 3 }, ["<"] = { 3, 3 }, ["<="] = { 3, 3 }, [">"] = { 3, 3 }, [">="] = { 3, 3 },
    ["and"] = { 2, 2 }, ["or"] = { 1, 1 },
}
local UNARY_PRIORITY = 8
local MAX_LOCALS, MAX_UPVALUES, MAX_LEVELS = 200, 60, 200

-- R: { report(line, kind, detail), read(name, field, line, guard), write(name, line, viaG),
--      fieldWrite(root, field, line), call(name, nargs, line), rawRead(name), rawWrite(name), func(fs) }
local function parse(tk, R)
    local tt, tv, tl = tk.t, tk.v, tk.l
    local p, t, v = 1, tt[1], tv[1]
    local function nxt() p = p + 1; t = tt[p]; v = tv[p] end
    local function fail(msg) error({ conform = msg, line = tl[p] }, 0) end
    local function near()
        if t == EOF then return "<eof>" end
        if t == STR then return "<string>" end
        return tostring(v)
    end
    local function checkop(o)
        if t ~= OP or v ~= o then fail(format("'%s' expected near '%s'", o, near())) end
        nxt()
    end
    local function checkkw(k)
        if t ~= KW or v ~= k then fail(format("'%s' expected near '%s'", k, near())) end
        nxt()
    end
    local function checkmatch(what, kw, who, ln)
        if t ~= (kw and KW or OP) or v ~= what then
            if ln == tl[p] then fail(format("'%s' expected near '%s'", what, near())) end
            fail(format("'%s' expected (to close '%s' at line %d) near '%s'", what, who, ln, near()))
        end
        nxt()
    end
    local function checkname()
        if t ~= NAME then fail(format("<name> expected near '%s'", near())) end
        local n = v
        nxt()
        return n
    end
    local function blockFollow()
        return t == EOF or (t == KW and (v == "else" or v == "elseif" or v == "end" or v == "until"))
    end
    local function isSuffixAt(i)
        local ty, va = tt[i], tv[i]
        return ty == STR or (ty == OP and (va == "." or va == "[" or va == ":" or va == "(" or va == "{"))
    end

    -- syntax levels (enterlevel in chunk and subexpr)
    local level, maxLevel, maxLevelLine = 0, 0, 1
    local function enter()
        level = level + 1
        if level > maxLevel then maxLevel, maxLevelLine = level, tl[p] end
    end

    -- function states
    local fs
    local function openFunc(name, ln)
        fs = { parent = fs, vars = {}, nvars = 0, maxvars = 0, maxline = ln, nup = 0, upv = {}, upline = ln,
            line = ln, name = name, loops = 0, vararg = false }
    end
    local function closeFunc()
        local f = fs
        R.func(f)
        fs = f.parent
    end
    local function activate(var)
        local f = fs
        local n = f.nvars + 1
        f.nvars = n
        f.vars[n] = var
        if n > f.maxvars then f.maxvars = n; f.maxline = tl[p] end
    end
    local function resolve(f, name)
        local vars = f.vars
        for i = f.nvars, 1, -1 do
            local var = vars[i]
            if var.name == name then return var end
        end
        local parent = f.parent
        if parent then
            local var = resolve(parent, name)
            if var and not f.upv[var] then
                f.upv[var] = true
                f.nup = f.nup + 1
                if f.nup == MAX_UPVALUES + 1 then f.upline = tl[p] end
            end
            return var
        end
    end

    -- guards: sets of the names an enclosing condition tested
    local guards, ng, pcallDepth, orDepth = {}, 0, 0, 0
    local function rangeSet(i, j)
        local s = {}
        for k = i, j - 1 do
            local ty = tt[k]
            if ty == NAME or ty == STR then
                s[tv[k]] = true
                if ty == NAME and tt[k + 1] == OP and tv[k + 1] == "." and tt[k + 2] == NAME then
                    s[tv[k] .. "." .. tv[k + 2]] = true
                end
            end
        end
        return s
    end
    local function guarded(name, field)
        local path = STDLIB[name] and field and (name .. "." .. field)
        for k = ng, 1, -1 do
            local g = guards[k]
            if path then
                if g[path] then return "tested in a condition" end
            elseif g[name] then
                return "tested in a condition"
            end
        end
        if pcallDepth > 0 then return "inside pcall" end
        if orDepth > 0 then return "fallback after 'or'" end
    end
    local function gread(name, ln, field, viaG)
        R.rawRead(viaG and "_G" or name)
        R.read(name, field, ln, guarded(name, field))
    end

    local expr, explist, body, block, chunk, constructor, funcargs

    -- stmt: called at the start of a statement or for a further assignment target
    local function suffixedexp(stmt)
        local ln = tl[p]
        local kind, root, firstField, cname
        local depth = 0
        local pendingRead -- the root global's read, classified once it is known whether `root.field = ...` is a write
        if t == NAME then
            local name = v
            nxt()
            local var = resolve(fs, name)
            if var then
                if not isSuffixAt(p) then return "local", var end
                kind = "local"
                cname = var.alias
            else
                local viaG = false
                if name == "_G" then
                    if t == OP and v == "." and tt[p + 1] == NAME then
                        nxt(); name = v; nxt(); viaG = true
                    elseif t == OP and v == "[" and tt[p + 1] == STR and tt[p + 2] == OP and tv[p + 2] == "]" then
                        nxt(); name = v; nxt(); nxt(); viaG = true
                    end
                end
                if not isSuffixAt(p) then return "global", name, ln, viaG end
                local field
                if t == OP and (v == "." or v == ":") and tt[p + 1] == NAME then field = tv[p + 1]
                elseif t == OP and v == "[" and tt[p + 1] == STR and tt[p + 2] == OP and tv[p + 2] == "]" then field = tv[p + 1] end
                if stmt and field and t == OP and (v == "." or v == "[") then
                    pendingRead = { name, ln, field, viaG, guarded(name, field) }
                else
                    gread(name, ln, field, viaG)
                end
                kind, root, cname = "global", name, name
            end
        elseif t == OP and v == "(" then
            nxt()
            expr()
            checkmatch(")", false, "(", ln)
            kind = "paren"
        else
            fail(format("unexpected symbol near '%s'", near()))
        end
        local nsuffix = 0
        local lastCallee
        while true do
            if t == OP and v == "." then
                nxt()
                local f = checkname()
                if nsuffix == 0 and root then cname = root .. "." .. f; firstField = f else cname = nil end
                depth = depth + 1
                kind = "index"
            elseif t == OP and v == "[" then
                nxt()
                if nsuffix == 0 and root and tt[p] == STR and tt[p + 1] == OP and tv[p + 1] == "]" then firstField = tv[p] end
                expr()
                checkop("]")
                cname = nil
                depth = depth + 1
                kind = "index"
            elseif t == OP and v == ":" then
                nxt()
                checkname()
                funcargs(nil)
                cname = nil
                kind = "call"
            elseif (t == OP and (v == "(" or v == "{")) or t == STR then
                lastCallee = cname
                funcargs(cname)
                cname = nil
                kind = "call"
            else
                break
            end
            nsuffix = nsuffix + 1
            if pendingRead and nsuffix == 1 and not (t == OP and (v == "=" or v == ",")) then
                -- more follows: the field is read
                local r = pendingRead
                pendingRead = nil
                R.rawRead(r[4] and "_G" or r[1])
                R.read(r[1], r[3], r[2], r[5])
            end
        end
        if pendingRead then
            -- `root.field = ...` (or `root.field,` in a target list): only the root is read
            local r = pendingRead
            R.rawRead(r[4] and "_G" or r[1])
            R.read(r[1], nil, r[2], r[5])
        end
        if kind == "index" then return "index", root, depth, firstField end
        if kind == "call" then return "call", lastCallee end
        return kind
    end

    funcargs = function(cname)
        local ln = tl[p]
        local nargs = 0
        if t == STR then
            nargs = 1
            nxt()
        elseif t == OP and v == "{" then
            constructor()
            nargs = 1
        else
            if tl[p - 1] ~= ln then
                R.report(ln, "ambiguous-call", "'(' at the start of this line calls the expression on the line before")
            end
            nxt()
            if not (t == OP and v == ")") then
                local isP = cname == "pcall" or cname == "xpcall"
                if isP then pcallDepth = pcallDepth + 1 end
                if cname == "rawget" and tt[p] == NAME and tv[p] == "_G" and tt[p + 1] == OP and tv[p + 1] == ","
                    and tt[p + 2] == STR and tt[p + 3] == OP and tv[p + 3] == ")" then
                    R.rawget(tv[p + 2], ln)
                end
                nargs = explist()
                if isP then pcallDepth = pcallDepth - 1 end
            end
            checkmatch(")", false, "(", ln)
        end
        if cname then R.call(cname, nargs, ln) end
        if fs.nvars + nargs + 2 > 250 then
            R.report(ln, "limit-registers", format("call with %d arguments while %d locals are active", nargs, fs.nvars))
        end
    end

    local function simpleexp()
        if t == NUM or t == STR then
            nxt()
        elseif t == KW and (v == "nil" or v == "true" or v == "false") then
            nxt()
        elseif t == OP and v == "..." then
            if not fs.vararg then fail("cannot use '...' outside a vararg function near '...'") end
            nxt()
        elseif t == OP and v == "{" then
            constructor()
        elseif t == KW and v == "function" then
            local ln = tl[p]
            nxt()
            body("anonymous function", false, ln)
        else
            local kind, a, b, c = suffixedexp()
            if kind == "global" then gread(a, b, nil, c) end
        end
    end

    local function subexpr(limit)
        enter()
        local start = p
        if (t == KW and v == "not") or (t == OP and (v == "-" or v == "#")) then
            nxt()
            subexpr(UNARY_PRIORITY)
        else
            simpleexp()
        end
        local op = (t == OP or t == KW) and BINARY[v]
        while op and op[1] > limit do
            local which = v
            if which == "and" then ng = ng + 1; guards[ng] = rangeSet(start, p)
            elseif which == "or" then orDepth = orDepth + 1 end
            nxt()
            subexpr(op[2])
            if which == "and" then ng = ng - 1
            elseif which == "or" then orDepth = orDepth - 1 end
            op = (t == OP or t == KW) and BINARY[v]
        end
        level = level - 1
    end
    expr = function() subexpr(0) end
    explist = function()
        expr()
        local n = 1
        while t == OP and v == "," do nxt(); expr(); n = n + 1 end
        return n
    end

    constructor = function()
        local ln = tl[p]
        checkop("{")
        while not (t == OP and v == "}") do
            if t == NAME and tt[p + 1] == OP and tv[p + 1] == "=" then
                nxt(); nxt(); expr()
            elseif t == OP and v == "[" then
                nxt(); expr(); checkop("]"); checkop("="); expr()
            else
                expr()
            end
            if t == OP and (v == "," or v == ";") then nxt() else break end
        end
        checkmatch("}", false, "{", ln)
    end

    body = function(name, needself, ln)
        openFunc(name, ln)
        checkop("(")
        if needself then activate({ name = "self" }) end
        if not (t == OP and v == ")") then
            while true do
                if t == NAME then
                    activate({ name = v }); nxt()
                elseif t == OP and v == "..." then
                    nxt()
                    fs.vararg = true
                    activate({ name = "arg" }) -- LUA_COMPAT_VARARG: a vararg function has a local 'arg'
                    break
                else
                    fail(format("<name> expected near '%s'", near()))
                end
                if t == OP and v == "," then nxt() else break end
            end
        end
        checkop(")")
        chunk()
        checkmatch("end", true, "function", ln)
        closeFunc()
    end

    local statement
    chunk = function()
        enter()
        local savedG = ng
        local last
        while not blockFollow() do
            if t == OP and v == ";" then
                R.report(tl[p], "empty-statement", "';' with no statement before it")
                nxt()
            else
                local ln = tl[p]
                last = statement()
                if t == OP and v == ";" then nxt() end
                if last == "return" then break end
                if last == "break" then
                    if blockFollow() then break end
                    R.report(ln, "break-not-last", "statements follow 'break' in its block (write 'do break end')")
                end
            end
        end
        ng = savedG
        level = level - 1
        return last
    end
    block = function()
        local saved = fs.nvars
        local last = chunk()
        fs.nvars = saved
        return last
    end

    local function ifstat(ln)
        local sets, nsets = {}, 0
        local firstNot, thenLast
        repeat -- 'if' or 'elseif'
            nxt()
            local s = p
            expr()
            nsets = nsets + 1
            sets[nsets] = rangeSet(s, p)
            if nsets == 1 then firstNot = tt[s] == KW and tv[s] == "not" end
            checkkw("then")
            local base = ng
            for i = 1, nsets do ng = ng + 1; guards[ng] = sets[i] end
            local last = block()
            ng = base
            if nsets == 1 then thenLast = last end
        until not (t == KW and v == "elseif")
        if t == KW and v == "else" then
            nxt()
            local base = ng
            for i = 1, nsets do ng = ng + 1; guards[ng] = sets[i] end
            block()
            ng = base
        end
        checkmatch("end", true, "if", ln)
        -- `if not X then return end`: X is tested for the rest of the block
        if firstNot and (thenLast == "return" or thenLast == "error") then ng = ng + 1; guards[ng] = sets[1] end
    end

    local function forstat(ln)
        nxt()
        local n1 = checkname()
        local saved = fs.nvars
        if t == OP and v == "=" then
            nxt(); expr(); checkop(","); expr()
            if t == OP and v == "," then nxt(); expr() end
            checkkw("do")
            activate({ name = "(for index)" }); activate({ name = "(for limit)" }); activate({ name = "(for step)" })
            activate({ name = n1 })
        elseif (t == OP and v == ",") or (t == KW and v == "in") then
            local names = { n1 }
            while t == OP and v == "," do nxt(); names[#names + 1] = checkname() end
            checkkw("in")
            explist()
            checkkw("do")
            activate({ name = "(for generator)" }); activate({ name = "(for state)" }); activate({ name = "(for control)" })
            for _, nm in ipairs(names) do activate({ name = nm }) end
        else
            fail(format("'=' or 'in' expected near '%s'", near()))
        end
        fs.loops = fs.loops + 1
        block()
        fs.loops = fs.loops - 1
        fs.nvars = saved
        checkmatch("end", true, "for", ln)
    end

    local function funcstat(ln)
        nxt()
        local nln = tl[p]
        local name = checkname()
        local var = resolve(fs, name)
        local nfields, full, first = 0, name, nil
        while t == OP and v == "." do
            nxt()
            local f = checkname()
            first = first or f
            full = full .. "." .. f
            nfields = nfields + 1
        end
        local needself = false
        if t == OP and v == ":" then
            nxt()
            local f = checkname()
            first = first or f
            full = full .. ":" .. f
            nfields = nfields + 1
            needself = true
        end
        if not var then
            if nfields == 0 then
                R.write(name, nln, false)
            else
                R.rawRead(name)
                R.read(name, nil, nln, guarded(name, nil))
                if nfields == 1 then R.fieldWrite(name, first, nln) end
            end
        end
        body(full, needself, ln)
    end

    local function localstat()
        local vars = {}
        repeat
            vars[#vars + 1] = { name = checkname() }
        until not (t == OP and v == "," and (nxt() or true))
        if t == OP and v == "=" then
            nxt()
            -- an alias of a standard function: local log = math.log
            if #vars == 1 and tt[p] == NAME and not resolve(fs, tv[p]) then
                if tt[p + 1] == OP and tv[p + 1] == "." and tt[p + 2] == NAME and not isSuffixAt(p + 3) then
                    vars[1].alias = tv[p] .. "." .. tv[p + 2]
                elseif not isSuffixAt(p + 1) then
                    vars[1].alias = tv[p]
                end
            end
            explist()
        end
        for _, var in ipairs(vars) do activate(var) end
    end

    local function exprstat()
        local kind, a, b, c = suffixedexp(true)
        if t == OP and (v == "=" or v == ",") then
            local targets = { { kind, a, b, c } }
            while t == OP and v == "," do
                nxt()
                local k2, a2, b2, c2 = suffixedexp(true)
                targets[#targets + 1] = { k2, a2, b2, c2 }
            end
            for _, tg in ipairs(targets) do
                if tg[1] ~= "global" and tg[1] ~= "local" and tg[1] ~= "index" then fail(format("syntax error near '%s'", near())) end
            end
            checkop("=")
            explist()
            for _, tg in ipairs(targets) do
                if tg[1] == "global" then R.write(tg[2], tg[3], tg[4])
                elseif tg[1] == "index" and tg[2] and tg[3] == 1 and tg[4] then R.fieldWrite(tg[2], tg[4], tl[p - 1]) end
            end
            return
        end
        if kind ~= "call" then fail(format("syntax error near '%s'", near())) end
        if a == "error" then return "error" end
    end

    statement = function()
        local ln = tl[p]
        if t == KW then
            if v == "if" then
                ifstat(ln); return
            elseif v == "while" then
                nxt(); expr(); checkkw("do")
                fs.loops = fs.loops + 1
                block()
                fs.loops = fs.loops - 1
                checkmatch("end", true, "while", ln)
                return
            elseif v == "do" then
                nxt(); block(); checkmatch("end", true, "do", ln); return
            elseif v == "for" then
                forstat(ln); return
            elseif v == "repeat" then
                nxt()
                fs.loops = fs.loops + 1
                local saved = fs.nvars
                chunk()
                checkmatch("until", true, "repeat", ln)
                expr()
                fs.nvars = saved
                fs.loops = fs.loops - 1
                return
            elseif v == "function" then
                funcstat(ln); return
            elseif v == "local" then
                nxt()
                if t == KW and v == "function" then
                    nxt()
                    local name = checkname()
                    activate({ name = name })
                    body(name, false, ln)
                else
                    localstat()
                end
                return
            elseif v == "return" then
                nxt()
                if not blockFollow() and not (t == OP and v == ";") then explist() end
                return "return"
            elseif v == "break" then
                nxt()
                if fs.loops == 0 then fail("no loop to break") end
                return "break"
            end
        elseif t == NAME and v == "goto" and tt[p + 1] == NAME then
            R.report(ln, "goto", "goto " .. tv[p + 1])
            nxt(); nxt()
            return
        end
        return exprstat()
    end

    openFunc("main chunk", 1)
    fs.vararg = true
    local ok, problem = pcall(function()
        chunk()
        if t ~= EOF then fail(format("'<eof>' expected near '%s'", near())) end
    end)
    if ok then
        closeFunc()
    elseif type(problem) == "table" and problem.conform then
        R.report(problem.line, "syntax", problem.conform)
    else
        error(problem, 0)
    end
    if maxLevel > MAX_LEVELS then
        R.report(maxLevelLine, "limit-levels", format("%d nested syntax levels (Lua 5.1 allows %d)", maxLevel, MAX_LEVELS))
    elseif maxLevel > 160 then
        R.report(maxLevelLine, "limit-near", format("%d nested syntax levels (Lua 5.1 allows %d)", maxLevel, MAX_LEVELS))
    end
    return ok, maxLevel
end

local function isSuffixTok(ty, va)
    return ty == STR or (ty == OP and (va == "." or va == "[" or va == ":" or va == "(" or va == "{"))
end

-- Token-level checks: format strings, NaN tests, metamethods.
local function tokenChecks(tk, report)
    local tt, tv, tl = tk.t, tk.v, tk.l
    for i = 1, tk.n do
        local ty = tt[i]
        if ty == STR then
            local fmt = (tv[i - 1] == "(" and tt[i - 2] == NAME and tv[i - 2] == "format"
                    and tt[i + 1] == OP and (tv[i + 1] == "," or tv[i + 1] == ")"))
                or (tt[i + 1] == OP and tv[i + 1] == ":" and tv[i + 2] == "format")
                or (tt[i + 1] == OP and tv[i + 1] == ")" and tv[i + 2] == ":" and tv[i + 3] == "format" and tv[i - 1] == "(")
            if fmt then
                local s = tv[i]
                local k = 1
                while true do
                    local a = find(s, "%", k, true)
                    if not a then break end
                    if byte(s, a + 1) == 37 then
                        k = a + 2
                    else
                        local _, e, flags, width, prec, conv = find(s, "^([-+ #0]*)(%d*)%.?(%d*)(.?)", a + 1)
                        if not FORMAT_OK[conv] then
                            report(tl[i], "format-spec", format("'%%%s' in format \"%s\"", sub(s, a + 1, e), s))
                        elseif #flags > 5 or #width > 2 or #prec > 2 then
                            report(tl[i], "format-spec", format("'%%%s': flags, width or precision too long for Lua 5.1", sub(s, a + 1, e)))
                        end
                        k = e + 1
                    end
                end
            end
            if METAMETHODS_51_IGNORES[tv[i]] and tv[i - 1] == "[" then report(tl[i], "metamethod", tv[i]) end
        elseif ty == NAME and tt[i + 1] == OP and (tv[i + 1] == "~=" or tv[i + 1] == "==") and tt[i + 2] == NAME
            and tv[i + 2] == tv[i] and not (tt[i - 1] == OP and (tv[i - 1] == "." or tv[i - 1] == ":"))
            and not isSuffixTok(tt[i + 3], tv[i + 3])
            -- the form that works in both worlds: x ~= x or (x == 0 and x == 1)
            and not (tv[i + 3] == "or" and tv[i + 4] == "(" and tv[i + 5] == tv[i] and tv[i + 6] == "==") then
            -- measured in game: every comparison with a NaN operand is true, so x ~= x is never a NaN test
            report(tl[i], "nan-test", format("%s %s %s does not detect a NaN in game (use H.isnan)", tv[i], tv[i + 1], tv[i]))
        elseif ty == NAME and METAMETHODS_51_IGNORES[tv[i]] then
            if (tt[i - 1] == OP and tv[i - 1] == ".") or (tt[i + 1] == OP and tv[i + 1] == "=") then
                report(tl[i], "metamethod", tv[i])
            end
        end
    end
end

---------------------------------------------------------------------------
-- LuaJIT's view: compile, collect GGET/GSET from the bytecode
---------------------------------------------------------------------------
local jutil, OPNAME, band, rshift
if IS_JIT then
    local ok1, ju = pcall(require, "jit.util")
    local ok2, vmdef = pcall(require, "jit.vmdef")
    if ok1 and ok2 then
        jutil = ju
        OPNAME = {}
        local names = vmdef.bcnames
        for op = 0, #names / 6 - 1 do OPNAME[op] = (sub(names, op * 6 + 1, op * 6 + 6):gsub(" ", "")) end
        band, rshift = bit.band, bit.rshift
    end
end

local function bytecodeGlobals(fn, out)
    local info = jutil.funcinfo(fn)
    if info.upvalues and info.upvalues > (out.maxup or 0) then out.maxup = info.upvalues end
    local pc = 1
    while true do
        local ins = jutil.funcbc(fn, pc)
        if not ins then break end
        local op = OPNAME[band(ins, 0xff)]
        if op == "GGET" or op == "GSET" then
            local d = rshift(ins, 16)
            local name = jutil.funck(fn, -d - 1)
            local line = jutil.funcinfo(fn, pc).currentline
            local field
            if op == "GGET" then
                local nxtIns = jutil.funcbc(fn, pc + 1)
                if nxtIns and OPNAME[band(nxtIns, 0xff)] == "TGETS" and rshift(nxtIns, 24) == band(rshift(ins, 8), 0xff) then
                    field = jutil.funck(fn, -band(rshift(nxtIns, 16), 0xff) - 1)
                end
            end
            out[#out + 1] = { op = op, name = name, line = line, field = field }
        end
        pc = pc + 1
    end
    local n = -1
    while true do
        local k = jutil.funck(fn, n)
        if k == nil then break end
        if type(k) == "proto" then bytecodeGlobals(k, out) end
        n = n - 1
    end
end

---------------------------------------------------------------------------
-- A real Lua 5.1, if there is one
---------------------------------------------------------------------------
local LUAC51
do
    for _, candidate in ipairs({ "luac5.1", "luac-5.1", "luac51", "luac" }) do
        local h = io.popen("command -v " .. candidate .. " >/dev/null 2>&1 && " .. candidate .. " -v 2>&1")
        local out = h and h:read("*a") or ""
        if h then h:close() end
        if out:find("Lua 5%.1") then LUAC51 = candidate; break end
    end
end

---------------------------------------------------------------------------
-- The static checks of one file
---------------------------------------------------------------------------
local stats = {} -- per file: maxLocals, maxLocalsWhere, maxUp, maxUpWhere, levels
local function checkFile(path)
    local src = readFile(path)
    if not src then
        addFinding(path, 0, inToc[path] and "toc-missing" or "load-luajit", "cannot open the file")
        return
    end
    local function report(line, kind, detail) addFinding(path, line, kind, detail) end
    if not inToc[path] and path:find("^src/") then
        report(0, "not-in-toc", "not listed in LibILP.toc")
    end
    if #src > 1024 * 1024 then report(0, "file-size", format("%.2f MB", #src / 1048576)) end

    local st = { maxLocals = 0, maxUp = 0 }
    stats[path] = st
    local rawReads, rawWrites = {}, {}
    local R = {
        report = report,
        rawRead = function(name) rawReads[name] = true end,
        read = function(name, field, line, guard)
            local path2 = field and (name .. "." .. field) or name
            if FORBIDDEN[name] then
                if not guard and not field then guard = "bare name: a test of it, or an alias" end
                if guard then report(line, "missing-api-guarded", path2 .. " (" .. guard .. ")")
                else report(line, "missing-api", path2) end
            elseif STDLIB[name] then
                if field and not STDLIB[name][field] then
                    if guard then report(line, "missing-api-guarded", path2 .. " (" .. guard .. ")")
                    else report(line, "missing-api", path2) end
                end
            elseif STD_GLOBALS[name] then
                if name == "pairs" or name == "next" then report(line, "pairs-order", name)
                elseif name == "print" then report(line, "print", "print") end
            else
                if guard then report(line, "global-read-guarded", name .. " (" .. guard .. ")")
                else report(line, "global-read", name) end
            end
        end,
        write = function(name, line, viaG)
            if viaG then rawReads._G = true else rawWrites[name] = true end
            if not (name == "LibILP" and path == "LibILP.lua") then
                report(line, "global-write", name .. (viaG and " (through _G)" or ""))
            end
        end,
        fieldWrite = function(root, field, line)
            if root == "_G" then
                report(line, "global-write", field .. " (through _G)")
            elseif STDLIB[root] then
                report(line, "stdlib-write", root .. "." .. field)
            end
        end,
        rawget = function(name, line)
            if FORBIDDEN[name] then report(line, "missing-api-guarded", name .. " (read through rawget)") end
        end,
        call = function(name, nargs, line)
            local max = ARITY[name]
            if max and nargs > max then
                report(line, "api-arity", format("%s called with %d arguments; Lua 5.1 uses %d", name, nargs, max))
            end
        end,
        func = function(f)
            local where = format("%s (line %d)", f.name, f.line)
            if f.maxvars > st.maxLocals then st.maxLocals, st.maxLocalsWhere = f.maxvars, where end
            if f.nup > st.maxUp then st.maxUp, st.maxUpWhere = f.nup, where end
            if f.maxvars > MAX_LOCALS then
                report(f.maxline, "limit-locals", format("%s has %d locals active at once (Lua 5.1 allows %d)", where, f.maxvars, MAX_LOCALS))
            elseif f.maxvars > 180 then
                report(f.maxline, "limit-near", format("%s has %d locals active at once (Lua 5.1 allows %d)", where, f.maxvars, MAX_LOCALS))
            end
            if f.nup > MAX_UPVALUES then
                report(f.upline, "limit-upvalues", format("%s has %d upvalues (Lua 5.1 allows %d)", where, f.nup, MAX_UPVALUES))
            elseif f.nup > 50 then
                report(f.upline, "limit-near", format("%s has %d upvalues (Lua 5.1 allows %d)", where, f.nup, MAX_UPVALUES))
            end
        end,
    }

    local tk = lex(src, report)
    local parsed, levels = parse(tk, R)
    st.levels = levels
    tokenChecks(tk, report)

    if LUAC51 then
        local h = io.popen(LUAC51 .. " -p '" .. path .. "' 2>&1")
        local out = h:read("*a")
        h:close()
        if out ~= "" then
            local line, msg = out:match(":(%d+): ([^\n]*)")
            report(tonumber(line) or 0, "luac51", msg or out:gsub("\n.*", ""))
        end
    end

    -- LuaJIT compiles it?
    local chunk, problem = loadstring(src, "@" .. path)
    if not chunk then
        local line, msg = tostring(problem):match(":(%d+): (.*)")
        report(tonumber(line) or 0, "load-luajit", msg or tostring(problem))
        return
    end
    if not jutil then return end
    local bc = {}
    bytecodeGlobals(chunk, bc)
    if not parsed then
        -- the parser stopped at a syntax error: the bytecode is the only list of globals
        for _, g in ipairs(bc) do
            if g.op == "GSET" then R.write(g.name, g.line, false)
            else R.read(g.name, g.field, g.line, nil) end
        end
        return
    end
    local bcReads, bcWrites = {}, {}
    for _, g in ipairs(bc) do
        if g.op == "GSET" then
            if not bcWrites[g.name] then bcWrites[g.name] = g.line end
        elseif not bcReads[g.name] then
            bcReads[g.name] = g.line
        end
    end
    for name, line in pairs(bcReads) do
        if not rawReads[name] then report(line, "checker-mismatch", "LuaJIT reads global " .. name .. ", the parser did not see it") end
    end
    for name in pairs(rawReads) do
        if not bcReads[name] then report(0, "checker-mismatch", "the parser saw a read of global " .. name .. ", LuaJIT's bytecode has none") end
    end
    for name, line in pairs(bcWrites) do
        if not rawWrites[name] then report(line, "checker-mismatch", "LuaJIT writes global " .. name .. ", the parser did not see it") end
    end
    for name in pairs(rawWrites) do
        if not bcWrites[name] then report(0, "checker-mismatch", "the parser saw a write of global " .. name .. ", LuaJIT's bytecode has none") end
    end
end

---------------------------------------------------------------------------
-- The game's environment
---------------------------------------------------------------------------
local function gameEnvironment(onRead, onWrite)
    local env = {}
    for name in pairs(STD_GLOBALS) do
        if name ~= "LibILP" and name ~= "LibStub" and name ~= "_G" then env[name] = rawget(_G, name) end
    end
    env._VERSION = "Lua 5.1"
    env.CreateFrame = nil
    env.xpcall = function(f, handler) return xpcall(f, handler) end -- the game's xpcall takes no arguments for f
    env.loadstring = function(s, name)
        local f, problem = loadstring(s, name)
        if f then setfenv(f, env) end
        return f, problem
    end
    for lib, names in pairs(STDLIB) do
        local source = rawget(_G, lib)
        if source then
            local copy = {}
            for name in pairs(names) do copy[name] = source[name] end
            env[lib] = copy
        end
    end
    -- the game's bit library returns unsigned results (LuaJIT's are signed): tests/bit51.lua
    -- behaves as the game's does, and plain Lua 5.1 has no bit library at all
    local bitChunk = loadfile("tests/bit51.lua")
    if bitChunk then
        local holder = setmetatable({}, { __index = _G })
        setfenv(bitChunk, holder)
        bitChunk()
        if type(rawget(holder, "bit")) == "table" then env.bit = rawget(holder, "bit") end
    end
    local log, atan, srep = math.log, math.atan, string.rep
    env.math.log = function(x) return log(x) end
    env.math.atan = function(x) return atan(x) end
    env.string.rep = function(s, n) return srep(s, n) end
    env.debugprofilestop = function() return clock() * 1000 end
    env.debugstack = function() return "" end
    env.geterrorhandler = function() return function(message) print(message) end end
    env._G = env
    setmetatable(env, {
        __index = function(_, key) onRead(key) return nil end,
        __newindex = function(t, key, value) onWrite(key) rawset(t, key, value) end,
    })
    return env
end

local function strippedLoad()
    local current
    local function where()
        -- 1 where, 2 the callback, 3 the metamethod, 4 the code that read or wrote
        local info = debug.getinfo(4, "Sl")
        if info and isLibSource(info.short_src) then return info.short_src, info.currentline end
    end
    local env
    env = gameEnvironment(function(key)
        local src, line = where()
        if src then addFinding(src, line, "load-global-read", tostring(key)) end
    end, function(key)
        local src, line = where()
        if src and not (key == "LibILP" and src == "LibILP.lua") then addFinding(src, line, "load-global-write", tostring(key)) end
    end)
    local addonTable = {}
    local failed = {}
    for _, path in ipairs(tocFiles) do
        current = path
        local src = readFile(path)
        if src then
            local chunk, problem = loadstring(src, "@" .. path)
            if not chunk then
                local line, msg = tostring(problem):match(":(%d+): (.*)")
                addFinding(path, tonumber(line) or 0, "stripped-load", "does not compile: " .. (msg or tostring(problem)))
                failed[#failed + 1] = path
            else
                setfenv(chunk, env)
                local ok, err = xpcall(function() return chunk("LibILP", addonTable) end, function(message)
                    local info = debug.getinfo(2, "Sl")
                    return { message = tostring(message), trace = debug.traceback("", 2) }
                end)
                if not ok then
                    local msg = err.message
                    local file, line = msg:match("^([^:]+%.lua):(%d+):")
                    addFinding(path, tonumber(line) or 0, "stripped-load", msg:gsub("\n.*", ""))
                    failed[#failed + 1] = path
                end
            end
        end
    end
    local lib, names = rawget(env, "LibILP"), 0
    if type(lib) == "table" and type(lib.highs) == "table" then
        for _ in pairs(lib.highs) do names = names + 1 end
    end
    return failed, names
end

---------------------------------------------------------------------------
-- --run: the ported tests with _G watched
---------------------------------------------------------------------------
local runSummary
local function runTests(runFilter)
    local realPrint = print
    local function libFrame(level)
        local info = debug.getinfo(level + 1, "Sl")
        if info and isLibSource(info.short_src) then return info.short_src, info.currentline end
    end
    setmetatable(_G, {
        __index = function(_, key)
            local src, line = libFrame(2)
            if src then addFinding(src, line, "run-global-read", tostring(key)) end
            return nil
        end,
        __newindex = function(t, key, value)
            local src, line = libFrame(2)
            if src and not (key == "LibILP" and src == "LibILP.lua") then addFinding(src, line, "run-global-write", tostring(key)) end
            rawset(t, key, value)
        end,
    })

    -- string.format: integer conversions get integers within 32 bits
    local realFormat = string.format
    local specCache = {}
    string.format = function(fmt, ...)
        if type(fmt) == "string" then
            local specs = specCache[fmt]
            if specs == nil then
                specs = false
                local k, argi = 1, 0
                while true do
                    local a = find(fmt, "%", k, true)
                    if not a then break end
                    if byte(fmt, a + 1) == 37 then k = a + 2
                    else
                        local _, e, conv = find(fmt, "^[-+ #0]*%d*%.?%d*(.?)", a + 1)
                        argi = argi + 1
                        if conv == "d" or conv == "i" or conv == "x" or conv == "X" or conv == "o" or conv == "u" or conv == "c" then
                            specs = specs or {}
                            specs[#specs + 1] = argi
                        end
                        k = e + 1
                    end
                end
                specCache[fmt] = specs
            end
            if specs then
                for _, argi in ipairs(specs) do
                    local x = select(argi, ...)
                    if type(x) == "number" and (x ~= floor(x) or x >= 2 ^ 31 or x < -2 ^ 31) then
                        local src, line = libFrame(2)
                        if src then addFinding(src, line, "run-format-int", realFormat("%q given %.17g", fmt, x)) end
                    end
                end
            end
        end
        return realFormat(fmt, ...)
    end
    local realUnpack = unpack
    rawset(_G, "unpack", function(t, i, j)
        local count = (j or #t) - (i or 1) + 1
        if count > 7900 then
            local src, line = libFrame(2)
            if src then addFinding(src, line, "run-unpack-size", realFormat("unpack of %d values", count)) end
        end
        return realUnpack(t, i, j)
    end)

    -- the library, with H.tick watched
    dofile("LibILP.lua")
    local H = LibILP.highs
    local realTick = H.tick
    local tickCalls = 0
    local getinfo = debug.getinfo
    H.tick = function(...)
        tickCalls = tickCalls + 1
        if tickCalls <= 20000 or tickCalls % 97 == 0 then
            local level, pendingC, crossed = 2, nil, nil
            while true do
                local info = getinfo(level, "Sn")
                if not info then break end
                if info.what == "C" then
                    pendingC = pendingC or ("the C function " .. (info.name or "?"))
                elseif isLibSource(info.short_src) then
                    if pendingC then crossed = crossed or pendingC end
                    if info.namewhat == "metamethod" then crossed = crossed or ("the metamethod " .. tostring(info.name))
                    elseif info.namewhat == "for iterator" or info.name == "(for generator)" or info.name == "for iterator" then
                        crossed = crossed or "a for-in iterator function"
                    end
                else
                    break
                end
                if crossed then break end
                level = level + 1
            end
            if crossed then
                local site = getinfo(2, "Sl")
                addFinding(site.short_src, site.currentline, "run-yield-across-c", "H.tick() called inside " .. crossed)
            end
        end
        return realTick(...)
    end

    local catch = dofile("tests/catch.lua")
    local broken = 0
    local files = {}
    local list = io.popen("ls tests/ported/Test*.lua 2>/dev/null")
    for path in list:lines() do files[#files + 1] = path end
    list:close()
    -- the cases' own output is dropped; a case that takes long is named on stderr
    local lastPrint = clock()
    rawset(_G, "print", function(text)
        local now = clock()
        text = tostring(text)
        if now - lastPrint > 5 and not text:find("^%s") then
            io.stderr:write(format("  (%.0f s) %s\n", now - lastPrint, text:sub(1, 100)))
        end
        if not text:find("^%s") then lastPrint = now end
    end)
    for _, path in ipairs(files) do
        local want = not runFilter or path:find(runFilter, 1, true)
        if not want then
            local text = readFile(path)
            want = text and text:find(runFilter, 1, true) ~= nil
        end
        if want then
            local chunk = loadfile(path)
            local ok = chunk ~= nil
            if ok then ok = pcall(chunk) end
            if not ok then broken = broken + 1 end
        end
    end
    local ok, passed, failed, skipped = pcall(catch.run, runFilter)
    rawset(_G, "print", realPrint)
    string.format = realFormat
    rawset(_G, "unpack", realUnpack)
    setmetatable(_G, nil)
    if not ok then
        runSummary = "the test run raised: " .. tostring(passed)
    else
        runSummary = format("%d passed, %d failed, %d skipped, %d test files did not load; H.tick() called %d times",
            passed, failed, skipped, broken, tickCalls)
    end
end

---------------------------------------------------------------------------
-- Output
---------------------------------------------------------------------------
local function sortFindings(list)
    table.sort(list, function(a, b)
        if a.file ~= b.file then return a.file < b.file end
        local ra, rb = KIND[a.kind].rank, KIND[b.kind].rank
        if ra ~= rb then return ra < rb end
        if a.line ~= b.line then return a.line < b.line end
        return a.detail < b.detail
    end)
end

local function countsByKind()
    local counts = {}
    for _, f in ipairs(findings) do counts[f.kind] = (counts[f.kind] or 0) + 1 end
    return counts
end

local function printFindings(showNotes)
    sortFindings(findings)
    for _, f in ipairs(findings) do
        if showNotes or KIND[f.kind].sev ~= "note" then
            print(format("%s:%d: %s: %s", f.file, f.line, f.kind, f.detail))
        end
    end
end

local function printSummary(times)
    local counts = countsByKind()
    print("")
    print("Findings per kind:")
    local errors = 0
    for _, k in ipairs(KINDS) do
        local c = counts[k[1]]
        if c then
            print(format("  %-22s %-7s %6d  %s", k[1], k[2], c, k[3]))
            if k[2] == "error" then errors = errors + c end
        end
    end
    if errors == 0 then print("  no errors") end
    for _, tline in ipairs(times) do print(tline) end
    return errors
end

local function writeReport(times, failedLoads)
    sortFindings(findings)
    local out = {}
    local function w(s) out[#out + 1] = s end
    local counts = countsByKind()
    w("# LibILP conformance with the game's Lua")
    w("")
    w("Generated by `luajit tests/conform.lua --report` on " .. os.date("%Y-%m-%d %H:%M") .. ". Do not edit by hand.")
    w("")
    w("The game (interface 16001) runs a plain Lua 5.1 interpreter, without LuaJIT's extensions,")
    w("without `io`, `os`, `require`, `debug`, with one global table shared by every addon.")
    w("`tests/conform.lua` says how each kind below is found. Errors make the file, or the solve,")
    w("fail in game; warnings are worth a look; notes are listed for the owner to judge.")
    w("")
    w(LUAC51 and ("A real Lua 5.1 (`" .. LUAC51 .. "`) was used for `luac -p`.")
        or "No Lua 5.1 is installed here (`lua` is 5.5): Lua 5.1 syntax is checked by the script's own tokenizer and parser, written after Lua 5.1's `llex.c` and `lparser.c`.")
    w("")
    w("## Counts")
    w("")
    w("| kind | severity | count | meaning |")
    w("|---|---|---:|---|")
    for _, k in ipairs(KINDS) do
        if counts[k[1]] then w(format("| `%s` | %s | %d | %s |", k[1], k[2], counts[k[1]], k[3])) end
    end
    w("")
    for _, tline in ipairs(times) do w("- " .. tline) end
    if runSummary then w("- Test run under watch: " .. runSummary) end
    w("")
    w("## Closest to Lua 5.1's limits")
    w("")
    w("| file | most locals at once (200) | most upvalues (60) | syntax levels (200) |")
    w("|---|---:|---:|---:|")
    local ranked = {}
    for path, st in pairs(stats) do ranked[#ranked + 1] = { path = path, st = st } end
    local function score(st) return math.max(st.maxLocals / 200, st.maxUp / 60, (st.levels or 0) / 200) end
    table.sort(ranked, function(a, b) return score(a.st) > score(b.st) end)
    for i = 1, math.min(10, #ranked) do
        local st = ranked[i].st
        w(format("| `%s` | %d in %s | %d in %s | %d |", ranked[i].path, st.maxLocals, st.maxLocalsWhere or "-",
            st.maxUp, st.maxUpWhere or "-", st.levels or 0))
    end
    w("")
    w("## Files that do not load in the game's environment")
    w("")
    if #failedLoads == 0 then w("None: every file of LibILP.toc loads.") end
    for _, path in ipairs(failedLoads) do
        for _, f in ipairs(findings) do
            if f.file == path and f.kind == "stripped-load" then w(format("- `%s`: %s", path, f.detail)) end
        end
    end
    w("")
    -- files ordered by their most serious finding, then by how many errors
    local byFile, order = {}, {}
    for _, f in ipairs(findings) do
        local e = byFile[f.file]
        if not e then
            e = { file = f.file, list = {}, best = 1e9, errors = 0, sev = 9 }
            byFile[f.file] = e
            order[#order + 1] = e
        end
        e.list[#e.list + 1] = f
        local k = KIND[f.kind]
        if k.rank < e.best then e.best = k.rank end
        if SEV_RANK[k.sev] < e.sev then e.sev = SEV_RANK[k.sev] end
        if k.sev == "error" then e.errors = e.errors + 1 end
    end
    table.sort(order, function(a, b)
        if a.sev ~= b.sev then return a.sev < b.sev end
        if a.best ~= b.best then return a.best < b.best end
        if a.errors ~= b.errors then return a.errors > b.errors end
        return a.file < b.file
    end)
    w("## Findings by file")
    w("")
    w("Most serious first. `not-in-toc` is counted, not listed.")
    w("")
    local COUNT_ONLY = { ["not-in-toc"] = true }
    for _, e in ipairs(order) do
        local perKind, kindsOrder = {}, {}
        for _, f in ipairs(e.list) do
            if not perKind[f.kind] then perKind[f.kind] = 0; kindsOrder[#kindsOrder + 1] = f.kind end
            perKind[f.kind] = perKind[f.kind] + 1
        end
        local parts = {}
        for _, k in ipairs(kindsOrder) do parts[#parts + 1] = format("%s %d", k, perKind[k]) end
        w(format("### `%s`", e.file))
        w("")
        w(table.concat(parts, ", ") .. ".")
        local st = stats[e.file]
        if st and st.maxLocalsWhere then
            w(format(" Largest function: %d locals at once in %s; most upvalues: %d in %s; %d syntax levels.",
                st.maxLocals, st.maxLocalsWhere, st.maxUp, st.maxUpWhere or "-", st.levels or 0))
        end
        w("")
        local listedAny = false
        for _, f in ipairs(e.list) do
            if not COUNT_ONLY[f.kind] then
                if not listedAny then w("```"); listedAny = true end
                w(format("%s:%d: %s: %s", f.file, f.line, f.kind, f.detail))
            end
        end
        if listedAny then w("```") end
        w("")
    end
    local file = io.open("CONFORMANCE.md", "wb")
    file:write(table.concat(out, "\n"), "\n")
    file:close()
end

---------------------------------------------------------------------------
-- Main
---------------------------------------------------------------------------
local times = {}
local failedLoads = {}
if mode == "static" or mode == "report" then
    local t0 = clock()
    local n = 0
    for _, path in ipairs(allFiles) do
        if mode == "report" or wanted(path) then checkFile(path); n = n + 1 end
    end
    times[#times + 1] = format("Static checks of %d files: %.1f s.", n, clock() - t0)
    t0 = clock()
    local names
    failedLoads, names = strippedLoad()
    times[#times + 1] = format("Load of the %d files of LibILP.toc in the game's environment: %.1f s (%d failed; LibILP.highs then holds %d names).",
        #tocFiles, clock() - t0, #failedLoads, names)
    if mode == "static" and filter then
        local keep = {}
        for _, f in ipairs(findings) do if wanted(f.file) then keep[#keep + 1] = f end end
        findings = keep
    end
end
if mode == "run" or (mode == "report" and not noRun) then
    local t0 = clock()
    runTests(mode == "run" and filter or nil)
    times[#times + 1] = format("Ported tests under watch: %.1f s (%s).", clock() - t0, runSummary)
end
times[#times + 1] = format("Total: %.1f s.", clock() - START)

if mode == "report" then
    writeReport(times, failedLoads)
    local errors = printSummary(times)
    print("Wrote CONFORMANCE.md")
    os.exit(errors > 0 and 1 or 0)
else
    printFindings(true)
    local errors = printSummary(times)
    os.exit(errors > 0 and 1 or 0)
end
