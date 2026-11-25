-- Allocation of the vector helpers by caller, collector stopped. From the
-- addon folder:
--
--   lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/vecprof.lua model.mps [name=value ...]
--
-- Wraps H.vec, vecNew, vecResize, vecAssign, vecCopy and HighsCDouble.new
-- before the rest of the library loads (files keep local aliases), and prints,
-- per helper and caller line: calls, KiB counted by collectgarbage("count")
-- inside the helper, calls on a vector that was empty (n == 0) and the mean n.
-- Also MB per solve in total, measured around the run.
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
local count, getinfo = collectgarbage, debug.getinfo
local stats = {}
local PROF = os.getenv("VECPROF") ~= "0"
local UP = os.getenv("VECPROF_UP") == "1" -- key by the caller's caller too
local function wrap(tbl, name, nOf)
    local f = tbl[name]
    tbl[name] = function(...)
        local info = getinfo(2, "Sl")
        local key = name .. " " .. info.short_src .. ":" .. info.currentline
        if UP then
            local up = getinfo(3, "Sl")
            if up then key = key .. " < " .. up.short_src:match("[^/]*$") .. ":" .. up.currentline end
        end
        local s = stats[key]
        if not s then s = { 0, 0, 0, 0 }; stats[key] = s end
        local empty = nOf(...)
        local c0 = count("count")
        local r = f(...)
        local d = count("count") - c0
        s[1] = s[1] + 1; s[2] = s[2] + d
        if empty then s[3] = s[3] + 1 end
        s[4] = s[4] + ((type(r) == "table" and r.n) or 0)
        return r
    end
end
local function first(v) return v.n == 0 end
local function never() return false end
if PROF then
    wrap(H, "vec", never)
    wrap(H, "vecNew", never)
    wrap(H, "vecCopy", never)
    wrap(H, "vecResize", first)
    wrap(H, "vecAssign", first)
end
for line in io.lines(ROOT .. "LibILP.toc") do
    local name = line:match("^src\\(.+)%.lua%s*$")
    if name then
        loadFile((name:gsub("\\", "/")))
        if name == "util\\HighsCDouble" and PROF then
            wrap(H.HighsCDouble, "new", never)
            if os.getenv("VECPROF_CD") == "1" then -- the operators that return a new HighsCDouble
                for _, op in ipairs({ "__add", "__sub", "__mul", "__div", "__unm", "floor", "ceil", "abs", "round" }) do
                    wrap(H.HighsCDouble, op, never)
                end
            end
        end
        if name == "util\\HighsHashTree" and PROF then
            wrap(H.HighsHashTree, "new", never)
            if os.getenv("VECPROF_TREES") == "1" then -- every tree made, to count the ones left empty
                local trees, newTree = setmetatable({}, { __mode = "k" }), H.HighsHashTree.new
                H.HighsHashTree.new = function(...)
                    local t = newTree(...)
                    trees[t] = true
                    return t
                end
                H.vecprofTrees = trees
            end
        end
    end
end

-- model "bench": the in-game benchmark's model (Bench.lua), with its options
local h
if arg[1] == "bench" then
    dofile(ROOT .. "Bench.lua")
    h = LibILP.bench.buildModel()
else
    h = LibILP.Highs.new()
    h:setOptionValue("output_flag", false)
end
for i = 2, #arg do
    local name, value = arg[i]:match("^([^=]+)=(.*)$")
    if name then h:setOptionValue(name, tonumber(value) or (value == "true" and true) or (value == "false" and false) or value) end
end
if arg[1] ~= "bench" then assert(h:readModel(arg[1]) == 0, "cannot read " .. arg[1]) end
-- VECPROF_GC=run: the collector runs as usual (a timing; no allocation figure)
local gcRun = os.getenv("VECPROF_GC") == "run"
collectgarbage("collect")
if not gcRun then collectgarbage("stop") end
local c0, t0 = count("count"), os.clock()
h:run()
local total = count("count") - c0
local t = os.clock() - t0
local info = h:getInfo()
print(("solve: %s, %.2f s cpu, nodes %s, lpiter %s, obj %.17g"):format(
    gcRun and "collector running" or ("%.1f MB allocated"):format(total / 1024), t,
    tostring(info.mip_node_count), tostring(info.simplex_iteration_count), info.objective_function_value))
if H.vecprofTrees then
    local made, empty = 0, 0
    for t in pairs(H.vecprofTrees) do
        made = made + 1
        if t.root == nil then empty = empty + 1 end
    end
    print(("hash trees: %d made, %d empty at the end"):format(made, empty))
end
local rows = {}
for k, s in pairs(stats) do rows[#rows + 1] = { k, s } end
table.sort(rows, function(a, b) return a[2][2] > b[2][2] end)
print(("%-70s %9s %10s %6s %8s %8s"):format("helper caller", "calls", "KiB", "%", "empty", "mean n"))
for i = 1, math.min(#rows, tonumber(os.getenv("VECPROF_ROWS") or "60")) do
    local k, s = rows[i][1], rows[i][2]
    print(("%-70s %9d %10.0f %5.1f%% %8d %8.1f"):format(k, s[1], s[2], 100 * s[2] / total, s[3], s[4] / s[1]))
end
