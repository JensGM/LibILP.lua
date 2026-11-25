-- Reads HiGHS's C++ headers (reference/HiGHS/highs/**/*.h) and writes the
-- facts tools/build.lua uses for its type-driven transformations: for each
-- class or struct, its members with their declared types, classified as
-- scalar, vector (std::vector), object (a member of a class type, held by
-- value), ref (a pointer or reference to an object) or other, and its
-- methods. A tolerant scan of class bodies, not a C++ parser: what it cannot
-- read is left out, and a fact that is left out only makes the build do less.
--
--   lua-5.1 tools/cxxfacts.lua [out [sigs]]  (default tools/cxxfacts.out.lua,
--                                             tools/cxxsigs.out.lua)
--
-- It also writes the signatures of HiGHS's functions (sigs): every function
-- or method declared or defined in the headers and in the .cpp/.cc files,
-- with its class (from the class body it is declared in, or from `C::name`),
-- its return type and its parameters (name and type), for the check of the
-- source's type annotations (tools/build.lua). The same tolerant scan: a
-- signature it cannot read is left out, and the build then only warns.
local OUT = arg and arg[1] or "tools/cxxfacts.out.lua"
local SIGS_OUT = arg and arg[2] or "tools/cxxsigs.out.lua"
local ROOT = "reference/HiGHS/highs"

local function readFile(path)
    local f = io.open(path, "rb")
    if not f then return nil end
    local t = f:read("*a")
    f:close()
    return t
end

local SCALARS = {}
for w in ([[HighsInt HighsUInt int unsigned double float bool char size_t int8_t int16_t int32_t int64_t
    uint8_t uint16_t uint32_t uint64_t u8 u16 u32 u64 i8 i16 i32 i64 long short HighsCDouble std::string string
    HighsFloat]]):gmatch("%S+") do SCALARS[w] = true end

local ALIASES = {}   -- using X = Y<...>: X -> Y
local classes = {}   -- name -> { file, base, members = { name -> { kind, type, elem } }, methods = { name -> true } }
local enums = {}

local function clean(src)
    src = src:gsub("/%*.-%*/", " ")
    src = src:gsub("//[^\n]*", "")
    src = src:gsub("\\\n", " ")
    src = src:gsub("\n%s*#[^\n]*", "\n")
    src = src:gsub('"[^"\n]*"', '""')
    src = src:gsub("'[^'\n]*'", "''")
    return src
end

-- the position of the brace matching the one at i
local function matchBrace(s, i)
    local depth = 0
    for j = i, #s do
        local c = s:sub(j, j)
        if c == "{" then depth = depth + 1
        elseif c == "}" then
            depth = depth - 1
            if depth == 0 then return j end
        end
    end
    return #s
end

local function classify(ty)
    ty = ty:gsub("%f[%w]const%f[^%w]", ""):gsub("%f[%w]mutable%f[^%w]", ""):gsub("%f[%w]static%f[^%w]", "")
        :gsub("%f[%w]inline%f[^%w]", ""):gsub("%f[%w]constexpr%f[^%w]", ""):gsub("%s+", " "):gsub("^ ", ""):gsub(" $", "")
    if ty:find("[%*&]") then
        local base = ty:gsub("[%*&]", ""):gsub("%s+", ""):gsub("^.*::", "")
        return { kind = "ref", type = ty, class = base }
    end
    local elem = ty:match("^std::vector%s*<%s*(.-)%s*>$")
    if elem then return { kind = "vector", type = ty, elem = elem } end
    if ty:find("^std::") and not SCALARS[ty] then
        local inner = ty:match("^std::unique_ptr%s*<%s*(.-)%s*>$") or ty:match("^std::shared_ptr%s*<%s*(.-)%s*>$")
        if inner then return { kind = "ref", type = ty, class = inner:gsub("^.*::", "") } end
        return { kind = "other", type = ty }
    end
    local plain = ty:gsub("^.*::", "")
    if SCALARS[ty] or SCALARS[plain] or enums[plain] then return { kind = "scalar", type = ty } end
    if plain:find("^[%a_][%w_]*$") then return { kind = "object", type = ty, class = plain } end
    return { kind = "other", type = ty }
end

local pending = {} -- members whose class is decided once all files are read

local function scanBody(name, body, file)
    local cls = classes[name] or { file = file, members = {}, methods = {} }
    classes[name] = cls
    local i, n = 1, #body
    local stmt = {}
    local depthP = 0
    local function flush(withBody)
        local s = table.concat(stmt):gsub("%s+", " "):gsub("^ ", ""):gsub(" $", "")
        stmt = {}
        s = s:gsub("^public ?:", ""):gsub("^private ?:", ""):gsub("^protected ?:", ""):gsub("^ ", "")
        s = s:gsub("public ?: ?", ""):gsub("private ?: ?", ""):gsub("protected ?: ?", "")
        if s == "" then return end
        if s:find("^template") or s:find("^friend") or s:find("^using ") or s:find("^typedef ") or s:find("^enum") then return end
        if s:find("^class ") or s:find("^struct ") then return end
        local eq = s:find("=", 1, true)
        local par = s:find("(", 1, true)
        if par and (not eq or par < eq) then
            -- a method (or a constructor, an operator)
            local before = s:sub(1, par - 1)
            local mname = before:match("([%a_~][%w_]*)%s*$")
            if mname and not before:find("operator") then cls.methods[mname] = true end
            return
        end
        if s:find("^static ") then return end
        local decl = s
        if eq then decl = s:sub(1, eq - 1) end
        decl = decl:gsub("%b{}", ""):gsub("%b[]", ""):gsub("%s+$", "")
        -- several names: Type a, b, c
        local ty, names = decl:match("^(.-[%w_>%*&])%s+([%a_][%w_]*%s*[,%a_%w%s]*)$")
        if not ty then return end
        local first = true
        for nm in names:gmatch("[%a_][%w_]*") do
            if first then first = false end
            pending[#pending + 1] = { cls = cls, name = nm, type = ty }
        end
    end
    while i <= n do
        local c = body:sub(i, i)
        if c == "(" then depthP = depthP + 1; stmt[#stmt + 1] = c
        elseif c == ")" then depthP = depthP - 1; stmt[#stmt + 1] = c
        elseif c == "{" and depthP == 0 then
            local j = matchBrace(body, i)
            local sofar = table.concat(stmt)
            if sofar:find("%(") or sofar:find("^%s*enum") or sofar:find("class%s") or sofar:find("struct%s") or sofar:find("union") then
                -- a method body, nested type: the statement ends here
                stmt[#stmt + 1] = " "
                flush(true)
            else
                stmt[#stmt + 1] = body:sub(i, j) -- brace initialiser
            end
            i = j
        elseif c == ";" and depthP == 0 then flush(false)
        else stmt[#stmt + 1] = c end
        i = i + 1
    end
    flush(false)
end

local p = io.popen("find " .. ROOT .. " \\( -name '*.h' -o -name '*.hh' -o -name '*.hpp' \\) | LC_ALL=C sort")
local all = {}
for path in p:lines() do all[#all + 1] = path end
p:close()
local texts = {}
for _, path in ipairs(all) do
    texts[path] = clean(readFile(path) or "")
    for en in texts[path]:gmatch("enum%s+class%s+([%a_][%w_]*)") do enums[en] = true end
    for en in texts[path]:gmatch("enum%s+([%a_][%w_]*)%s*[{:]") do enums[en] = true end
    for alias in texts[path]:gmatch("using%s+([%a_][%w_]*)%s*=%s*[%w_:]*int") do SCALARS[alias] = true end
    for alias, target in texts[path]:gmatch("using%s+([%a_][%w_]*)%s*=%s*([%w_:]+)") do
        if not SCALARS[alias] then ALIASES[alias] = target:gsub("^.*::", "") end
    end
end
for _, path in ipairs(all) do
    local s = texts[path]
    local pos = 1
    while true do
        local a, b, kw, name, rest = s:find("%f[%w](%a+)%s+([%a_][%w_]*)%s*([^;{()=]*){", pos)
        if not a then break end
        local k2 = s:find("%f[%w]class%s", a + 1) or s:find("%f[%w]struct%s", a + 1)
        if kw ~= "class" and kw ~= "struct" and k2 and k2 < b then
            -- (template <typename T> class X {: start again at the keyword)
            pos = k2
        elseif kw == "class" or kw == "struct" then
            local close = matchBrace(s, b)
            local base = rest:match(":%s*public%s+([%w_:]+)") or rest:match(":%s*([%w_:]+)")
            scanBody(name, s:sub(b + 1, close - 1), path:sub(#ROOT + 2))
            if base then classes[name].base = base:gsub("^.*::", "") end
            pos = b + 1 -- nested classes are found by the scan too
        else
            pos = b + 1
        end
    end
end
for _, m in ipairs(pending) do
    local info = classify(m.type)
    if info.class and ALIASES[info.class] and classes[ALIASES[info.class]] then
        info.alias = info.class
        info.class = ALIASES[info.class]
        if info.kind == "other" then info.kind = "object" end
    end
    if info.kind == "object" and not classes[info.class] then info.kind = "other" end
    m.cls.members[m.name] = info
end

-- output, sorted
local names = {}
for name in pairs(classes) do names[#names + 1] = name end
table.sort(names)
local out = { "-- Written by tools/cxxfacts.lua from reference/HiGHS/highs/**/*.h: do not edit.", "return {" }
local counts = { scalar = 0, vector = 0, object = 0, ref = 0, other = 0 }
for _, name in ipairs(names) do
    local c = classes[name]
    out[#out + 1] = ("  [%q] = { file = %q,%s"):format(name, c.file, c.base and (" base = %q,"):format(c.base) or "")
    out[#out + 1] = "    members = {"
    local ms = {}
    for mn in pairs(c.members) do ms[#ms + 1] = mn end
    table.sort(ms)
    for _, mn in ipairs(ms) do
        local m = c.members[mn]
        counts[m.kind] = counts[m.kind] + 1
        out[#out + 1] = ("      [%q] = { kind = %q, type = %q%s },"):format(mn, m.kind, m.type,
            m.class and (", class = %q"):format(m.class) or (m.elem and (", elem = %q"):format(m.elem) or ""))
    end
    out[#out + 1] = "    },"
    local meth = {}
    for mn in pairs(c.methods) do meth[#meth + 1] = ("%q"):format(mn) end
    table.sort(meth)
    out[#out + 1] = "    methods = { " .. table.concat(meth, ", ") .. " },"
    out[#out + 1] = "  },"
end
out[#out + 1] = "}"
local f = assert(io.open(OUT, "wb"))
f:write(table.concat(out, "\n") .. "\n")
f:close()
print(("cxxfacts: %d headers, %d classes; members: %d scalar, %d vector, %d object, %d ref, %d other -> %s"):format(
    #all, #names, counts.scalar, counts.vector, counts.object, counts.ref, counts.other, OUT))

---------------------------------------------------------------------------
-- Function signatures, from the headers and the .cpp/.cc files
---------------------------------------------------------------------------
local sigs = {} -- name -> { { class =, file =, ret =, static =, params = { { name =, type = } } } }
local nsigs = 0
local NOT_TYPE = {}
for w in ("return if while for switch else new delete case do throw sizeof catch goto using typedef operator"):gmatch("%S+") do NOT_TYPE[w] = true end

local function trim(s) return (s:gsub("^%s+", ""):gsub("%s+$", "")) end

-- splits s at its top-level commas
local function splitTop(s)
    local parts, depth, start = {}, 0, 1
    for i = 1, #s do
        local c = s:sub(i, i)
        if c == "(" or c == "<" or c == "{" or c == "[" then depth = depth + 1
        elseif c == ")" or c == ">" or c == "}" or c == "]" then depth = depth - 1
        elseif c == "," and depth == 0 then parts[#parts + 1] = s:sub(start, i - 1); start = i + 1 end
    end
    parts[#parts + 1] = s:sub(start)
    return parts
end

-- stmt: a declaration or the head of a definition, up to its body
local function addSig(stmt, cls, file)
    stmt = stmt:gsub("%f[%w]template%s*%b<>", " ")
    stmt = stmt:gsub("^%s*public%s*:", ""):gsub("^%s*private%s*:", ""):gsub("^%s*protected%s*:", "")
    local p = stmt:find("(", 1, true)
    if not p then return end
    local before = stmt:sub(1, p - 1)
    local qname = before:match("([%w_:~]+)%s*$")
    if not qname or qname:find("operator") then return end
    local ret = trim(before:sub(1, #before - #before:match("[%w_:~]+%s*$")))
    local static = ret:find("%f[%w]static%f[^%w]") ~= nil
    ret = trim(ret:gsub("%f[%w]static%f[^%w]", ""):gsub("%f[%w]inline%f[^%w]", ""):gsub("%f[%w]virtual%f[^%w]", "")
        :gsub("%f[%w]explicit%f[^%w]", ""):gsub("%f[%w]constexpr%f[^%w]", ""):gsub("%f[%w]extern%f[^%w]", "")
        :gsub("%f[%w]friend%f[^%w]", ""):gsub("%s+", " "))
    if ret == "" or ret:find("[=;{}()]") then return end
    local first = ret:match("^[%a_][%w_]*")
    if not first or NOT_TYPE[first] then return end
    if not ret:find("^[%w_:<>,%*&%s]+$") then return end
    local name, class = qname, cls
    local q1, q2 = qname:match("^(.*)::([^:]+)$")
    if q1 then name = q2; class = q1:match("([%w_]+)$") end
    if not name:find("^[%a_][%w_]*$") then return end
    local plist = stmt:match("%b()", p)
    if not plist then return end
    local params = {}
    local inner = trim(plist:sub(2, -2))
    if inner ~= "" and inner ~= "void" then
        for _, part in ipairs(splitTop(inner)) do
            local eq = nil
            local depth = 0
            for i = 1, #part do
                local c = part:sub(i, i)
                if c == "(" or c == "<" or c == "{" then depth = depth + 1
                elseif c == ")" or c == ">" or c == "}" then depth = depth - 1
                elseif c == "=" and depth == 0 then eq = i; break end
            end
            if eq then part = part:sub(1, eq - 1) end
            part = trim(part)
            local arr = part:find("%[%s*%]%s*$")
            part = trim(part:gsub("%b[]", ""))
            local ty, pname = part:match("^(.-[%w_>%*&])%s*%f[%w_]([%a_][%w_]*)$")
            if not ty or ty:find("^%s*$") or ty == "const" then ty, pname = part, nil end
            if arr then ty = ty .. "*" end
            params[#params + 1] = { name = pname, type = trim(ty:gsub("%s+", " ")) }
        end
    end
    local list = sigs[name]
    if not list then list = {}; sigs[name] = list end
    list[#list + 1] = { class = class, file = file, ret = ret, static = static, params = params }
    nsigs = nsigs + 1
end

local function scanScope(s, cls, file)
    local i, n, start, depthP = 1, #s, 1, 0
    while i <= n do
        local c = s:sub(i, i)
        if c == "(" then depthP = depthP + 1
        elseif c == ")" then depthP = depthP - 1
        elseif c == "{" and depthP == 0 then
            local j = matchBrace(s, i)
            local stmt = s:sub(start, i - 1)
            local body = s:sub(i + 1, j - 1)
            if stmt:find("%f[%w]namespace%f[^%w][^;()]*$") or stmt:find('%f[%w]extern%s*""%s*$') then
                scanScope(body, cls, file)
            elseif not stmt:find("%(") and (stmt:find("%f[%w]class%s+[%a_]") or stmt:find("%f[%w]struct%s+[%a_]")) then
                -- (the last `class X` / `struct X`: template <class T> struct X)
                local cname
                for kw, nm in stmt:gmatch("%f[%w](%a+)%s+([%a_][%w_]*)") do
                    if kw == "class" or kw == "struct" then cname = nm end
                end
                if cname and not stmt:find("%f[%w]enum%f[^%w]") then scanScope(body, cname, file) end
            elseif stmt:find("%(") and not stmt:find("=%s*$") then
                addSig(stmt, cls, file)
            end
            -- (a definition `T f() {...}` ends the statement; so do class bodies
            -- `struct X {...};`, whose `;` then makes an empty statement)
            i = j
            start = j + 1
        elseif c == ";" and depthP == 0 then
            local stmt = s:sub(start, i - 1)
            if stmt:find("%(") then addSig(stmt, cls, file) end
            start = i + 1
        end
        i = i + 1
    end
end

do
    local p2 = io.popen("find " .. ROOT .. " \\( -name '*.h' -o -name '*.hh' -o -name '*.hpp' -o -name '*.cpp' -o -name '*.cc' \\) | LC_ALL=C sort")
    local nfiles = 0
    for path in p2:lines() do
        nfiles = nfiles + 1
        scanScope(texts[path] or clean(readFile(path) or ""), nil, path:sub(#ROOT + 2))
    end
    p2:close()
    local snames = {}
    for name in pairs(sigs) do snames[#snames + 1] = name end
    table.sort(snames)
    local so = { "-- Written by tools/cxxfacts.lua from reference/HiGHS/highs/**/*.{h,hh,hpp,cpp,cc}: do not edit.", "return {" }
    for _, name in ipairs(snames) do
        so[#so + 1] = ("  [%q] = {"):format(name)
        for _, sg in ipairs(sigs[name]) do
            local ps = {}
            for _, pa in ipairs(sg.params) do
                ps[#ps + 1] = pa.name and ("{ name = %q, type = %q }"):format(pa.name, pa.type) or ("{ type = %q }"):format(pa.type)
            end
            so[#so + 1] = ("    { %sfile = %q, ret = %q,%s params = { %s } },"):format(
                sg.class and ("class = %q, "):format(sg.class) or "", sg.file, sg.ret, sg.static and " static = true," or "",
                table.concat(ps, ", "))
        end
        so[#so + 1] = "  },"
    end
    so[#so + 1] = "}"
    local f2 = assert(io.open(SIGS_OUT, "wb"))
    f2:write(table.concat(so, "\n") .. "\n")
    f2:close()
    print(("cxxfacts: %d files, %d signatures of %d names -> %s"):format(nfiles, nsigs, #snames, SIGS_OUT))
end
