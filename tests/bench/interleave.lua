-- Solves several models at once, interleaved in the coroutines of runAsync, and checks that each
-- solve's trace is the trace of the same model solved alone. Tuned code that keeps state at file
-- level or reuses tables across calls must not let one solve see another's: in the game two
-- solves run as jobs that switch at H.tick. From the addon folder:
--
--   lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/interleave.lua [MODE] SPEC SPEC ...
--   LIBILP_BUILD=build lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/interleave.lua ...
--
-- A SPEC is `bench` (Bench.lua's MIP, the one `/libilp bench` solves) or a model file, followed
-- by `+name=value` HiGHS options for it (for example tests/bench/models/planner_1.mps
-- +presolve=off). MODE is one of
--   step=K   (default step=1) the jobs take turns by job:step(0): each runs until its K-th call
--            of H.tick and gives the turn on, so the switches fall at fixed points (K = 1: at
--            every call of H.tick)
--   pump=S   LibILP.pump(S) until no job is left, every job with frameBudget S / 4 and
--            checkInterval 1: switches at the clock, as in the game
-- The trace of a solve is tests/bench/buildcheck.lua's (every MIP log line, improving solution,
-- MIP and simplex interrupt check, the final info record without its times and
-- primal_dual_integral, which is computed from the clock, the status and the solution vectors).
-- Prints one line per solve and "interleave: ok" or "interleave: DIFFERS"; exits 1 on a
-- difference.
--
-- A shared table can only be spoilt while two solves are in the same phase at once (both in
-- propagation, both in the feasibility jump, ...). Different models seldom are; the same model
-- twice with a different random_seed is in the same phases at nearly the same calls of H.tick
-- and still computes different values, so give such a pair too:
--   tests/bench/interleave.lua step=1 tests/bench/models/planner_1.mps \
--       tests/bench/models/planner_1.mps +random_seed=7 tests/bench/models/lot_small_s1.mps
-- (a planted H.tick between the fill and the reads of feasibilityjump.lua's file-level
-- constraintBounds is found by that run and not by planner_1 with lot_small_s1 alone).
dofile("tests/load.lua")()
local lib = LibILP
local H = lib.highs

local fmt = function(x)
    if type(x) == "number" then return ("%.17g"):format(x) end
    return tostring(x)
end

local mode, modeArg = "step", 1
local specs = {}
for _, a in ipairs(arg) do
    local m, v = a:match("^(step)=(%d+)$")
    if not m then m, v = a:match("^(pump)=([%d.e-]+)$") end
    if m then
        mode, modeArg = m, tonumber(v)
    elseif a:sub(1, 1) == "+" then
        local name, value = a:sub(2):match("^([^=]+)=(.*)$")
        local spec = assert(specs[#specs], "an option before any model: " .. a)
        spec.options[#spec.options + 1] = { name, tonumber(value) or (value == "true" and true) or
            (value == "false" and false) or value }
    else
        specs[#specs + 1] = { model = a, options = {} }
    end
end
assert(#specs >= 1, "usage: interleave.lua [step=K | pump=S] SPEC [+name=value ...] ...")

local benchLoaded = false
local function newSolve(spec)
    local h
    if spec.model == "bench" then
        if not benchLoaded then dofile("Bench.lua"); benchLoaded = true end
        h = lib.bench.buildModel()
    else
        h = lib.Highs.new()
        h:setOptionValue("output_flag", false)
    end
    for _, o in ipairs(spec.options) do h:setOptionValue(o[1], o[2]) end
    if spec.model ~= "bench" then assert(h:readModel(spec.model) == 0, "cannot read " .. spec.model) end
    local out = {}
    local names = { [1] = "simplex", [4] = "improving", [5] = "miplog", [6] = "mipcheck" }
    h:setCallback(function(ctype, message, d)
        local n = names[ctype]
        if not n then return end
        if ctype == 1 then
            out[#out + 1] = ("%s it=%s obj=%s"):format(n, fmt(d.simplex_iteration_count), fmt(d.objective_function_value))
        else
            out[#out + 1] = ("%s nodes=%s lpit=%s primal=%s dual=%s gap=%s obj=%s"):format(n,
                fmt(d.mip_node_count), fmt(d.mip_total_lp_iterations), fmt(d.mip_primal_bound),
                fmt(d.mip_dual_bound), fmt(d.mip_gap), fmt(d.objective_function_value))
        end
    end, nil)
    for ctype in pairs(names) do h:startCallback(ctype) end
    return h, out
end

local function finishTrace(h, out)
    out[#out + 1] = "status " .. fmt(h:getModelStatus())
    local info = h:getInfo()
    local keys = {}
    for k, v in pairs(info) do
        if type(v) == "number" and not k:find("time") and k ~= "primal_dual_integral" then keys[#keys + 1] = k end
    end
    table.sort(keys)
    for _, k in ipairs(keys) do out[#out + 1] = ("info %s=%s"):format(k, fmt(info[k])) end
    local sol = h:getSolution()
    for _, field in ipairs({ "col_value", "col_dual", "row_value", "row_dual" }) do
        local v = sol[field]
        if v and v.n then
            local parts = {}
            for j = 0, v.n - 1 do parts[#parts + 1] = fmt(v[j]) end
            out[#out + 1] = field .. " " .. table.concat(parts, " ")
        end
    end
    return table.concat(out, "\n")
end

-- each model alone, synchronously
local solo = {}
for i, spec in ipairs(specs) do
    local h, out = newSolve(spec)
    h:run()
    solo[i] = finishTrace(h, out)
end

-- all of them at once
local jobs, outs, highs, turns = {}, {}, {}, {}
for i, spec in ipairs(specs) do
    local h, out = newSolve(spec)
    highs[i], outs[i], turns[i] = h, out, 0
    local budget = (mode == "pump") and modeArg / 4 or 0
    jobs[i] = h:runAsync({
        frameBudget = budget,
        checkInterval = (mode == "step") and modeArg or 1,
        onProgress = function() turns[i] = turns[i] + 1 end,
        onError = function(message) error("solve " .. i .. " failed: " .. message, 0) end,
    })
end
if mode == "step" then
    local left = #jobs
    while left > 0 do
        left = 0
        for i = 1, #jobs do
            if jobs[i]:status() == "running" then
                jobs[i]:step(0)
                if jobs[i]:status() == "running" then left = left + 1 end
            end
        end
    end
else
    while lib.pump(modeArg) > 0 do end
end

local ok = true
for i, spec in ipairs(specs) do
    local status = jobs[i]:status()
    local trace = finishTrace(highs[i], outs[i])
    local same = status == "done" and trace == solo[i]
    if not same then ok = false end
    local _, lines = solo[i]:gsub("\n", "")
    print(("%-50s %s: %s (%d lines, %d turns given up)"):format(spec.model, mode .. "=" .. modeArg,
        same and "identical to its solo trace" or ("DIFFERS (job " .. status .. ")"), lines + 1, turns[i]))
end
print(ok and "interleave: ok" or "interleave: DIFFERS")
if not ok then os.exit(1) end
