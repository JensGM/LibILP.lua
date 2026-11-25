-- Prints a solve's trace, to compare the source with a build of it
-- (tools/build.lua) line by line. From the addon folder:
--
--   lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/buildcheck.lua model.mps > src.txt
--   LIBILP_BUILD=build lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/buildcheck.lua model.mps > build.txt
--   diff src.txt build.txt
--
-- The port drops HiGHS's log, so the trace is made of what the callbacks
-- see: every MIP log line (kCallbackMipLogging: nodes, LP iterations, primal
-- and dual bound, gap), every improving solution, every MIP interrupt check
-- and every simplex interrupt check (iteration count, objective), all numbers
-- with 17 significant digits; then the final info record, the model status
-- and the solution vectors (each value to 17 digits). Nothing here depends on
-- the clock: two runs that do the same arithmetic print the same text.
local ROOT = os.getenv("LIBILP_BUILD")
if ROOT and ROOT ~= "" then ROOT = ROOT:gsub("/*$", "") .. "/" else ROOT = "" end
dofile(ROOT .. "LibILP.lua")
local H = LibILP.highs
H.loaded = {}
local function loadFile(name)
    if not H.loaded[name] then dofile(ROOT .. "src/" .. name .. ".lua"); H.loaded[name] = true end
end
loadFile("util/HighsVec")
H.readFile = function(path)
    local f = io.open(path, "rb")
    if not f then return nil end
    local t = f:read("*a")
    f:close()
    return t
end
for line in io.lines(ROOT .. "LibILP.toc") do
    local name = line:match("^src\\(.+)%.lua%s*$")
    if name then loadFile((name:gsub("\\", "/"))) end
end

local fmt = function(x)
    if type(x) == "number" then return ("%.17g"):format(x) end
    return tostring(x)
end
local out = {}
local function put(s) out[#out + 1] = s end

local h = LibILP.Highs.new()
h:setOptionValue("output_flag", false)
for i = 2, #arg do
    local name, value = arg[i]:match("^([^=]+)=(.*)$")
    if name then h:setOptionValue(name, tonumber(value) or (value == "true" and true) or (value == "false" and false) or value) end
end
assert(h:readModel(arg[1]) == 0, "cannot read " .. arg[1])
local names = { [1] = "simplex", [4] = "improving", [5] = "miplog", [6] = "mipcheck" }
h:setCallback(function(ctype, message, d)
    local n = names[ctype]
    if not n then return end
    if ctype == 1 then
        put(("%s it=%s obj=%s"):format(n, fmt(d.simplex_iteration_count), fmt(d.objective_function_value)))
    else
        put(("%s nodes=%s lpit=%s primal=%s dual=%s gap=%s obj=%s"):format(n, fmt(d.mip_node_count),
            fmt(d.mip_total_lp_iterations), fmt(d.mip_primal_bound), fmt(d.mip_dual_bound), fmt(d.mip_gap),
            fmt(d.objective_function_value)))
    end
end, nil)
for ctype in pairs(names) do h:startCallback(ctype) end
h:run()
put("status " .. fmt(h:getModelStatus()))
local info = h:getInfo()
local keys = {}
for k, v in pairs(info) do if type(v) == "number" then keys[#keys + 1] = k end end
table.sort(keys)
for _, k in ipairs(keys) do
    -- times differ from run to run
    if not k:find("time") then put(("info %s=%s"):format(k, fmt(info[k]))) end
end
local sol = h:getSolution()
for _, field in ipairs({ "col_value", "col_dual", "row_value", "row_dual" }) do
    local v = sol[field]
    if v and v.n then
        local parts = {}
        for j = 0, v.n - 1 do parts[#parts + 1] = fmt(v[j]) end
        put(field .. " " .. table.concat(parts, " "))
    end
end
io.write(table.concat(out, "\n"), "\n")
