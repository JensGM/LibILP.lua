-- Measures how long the solver runs between two calls of H.tick(), which is the only place a
-- frame-spread solve can hand the frame back (the game has no debug library and no hooks).
-- Run from lib_ilp, with LuaJIT's interpreter (the game has no JIT):
--
--   luajit -joff tests/tickgap.lua [flags] model.mps [model2.mps ...]
--
-- For each model: the solve time, the number of ticks, the longest gap between two ticks (and
-- where it ended), the gaps over 2, 16 and 50 ms. Then, over all models, a sampling profile of
-- the gaps over the threshold: a count hook (test tooling only) samples the running function
-- while a gap is open, and when a gap turns out to be long, its time is shared out among the
-- functions sampled in it. Two tables: by innermost port function ("self", the vector helpers
-- of util/HighsVec.lua and HighsCDouble count for their caller) and by every port function on
-- the stack ("inclusive"); and a third by each gap's owner, the innermost port function on the stack
-- in at least 80 % of the gap's samples (the function whose loop ran without a tick).
--
-- Flags:
--   --threshold=MS     gaps over this many milliseconds are profiled (default 5)
--   --noprof           no profile: the gap times are then undistorted by the hook
--   --count=N          the hook's instruction count (default 2000)
--   --rows=N           rows of each profile table (default 25)
--   --worst            sort the tables by the worst single gap instead of the total
--   --opt=name=value   an option for every model (repeatable), e.g. --opt=solver=ipm
--   --time=R           only time the solve, R times, with the default no-op H.tick (prints the best)
--   --async[=MS]       run through highs:runAsync and LibILP.pump(MS / 1000), default 8 ms:
--                      frames, longest frame, the share of frames over 16 ms
local H = dofile("tests/load.lua")()
local clock = os.clock
io.stdout:setvbuf("no")

local threshold, profile, count, rows, timeRuns, async = 0.005, true, 2000, 25, nil, false
local budget = 0.008
local sortWorst = false
local options, models = {}, {}
for _, a in ipairs(arg) do
    local v
    if a == "--noprof" then profile = false
    elseif a == "--async" then async = true
    elseif a == "--worst" then sortWorst = true
    elseif a:match("^%-%-async=") then async = true; budget = tonumber(a:match("=(.+)$")) / 1000
    else
        v = a:match("^%-%-threshold=(.+)$")
        if v then threshold = tonumber(v) / 1000 else
            v = a:match("^%-%-count=(.+)$")
            if v then count = tonumber(v) else
                v = a:match("^%-%-rows=(.+)$")
                if v then rows = tonumber(v) else
                    v = a:match("^%-%-time=(.+)$")
                    if v then timeRuns = tonumber(v) else
                        local name, value = a:match("^%-%-opt=([^=]+)=(.*)$")
                        if name then
                            if value == "true" then value = true
                            elseif value == "false" then value = false
                            elseif tonumber(value) then value = tonumber(value) end
                            options[#options + 1] = { name, value }
                        else
                            models[#models + 1] = a
                        end
                    end
                end
            end
        end
    end
end
if profile and (timeRuns or async) then profile = false end

local function newHighs(path)
    local h = LibILP.Highs.new()
    h:setOptionValue("output_flag", false)
    for _, o in ipairs(options) do h:setOptionValue(o[1], o[2]) end
    local t0 = clock()
    h:readModel(path)
    return h, clock() - t0
end

local function name(path) return path:match("[^/]+$") end

---------------------------------------------------------------------------------------------------
-- --time: the solve with the default H.tick, best of R runs
if timeRuns then
    for _, path in ipairs(models) do
        local best, all = math.huge, {}
        for _ = 1, timeRuns do
            local h = newHighs(path)
            collectgarbage()
            local t0 = clock()
            h:run()
            local t = clock() - t0
            all[#all + 1] = ("%.3f"):format(t)
            if t < best then best = t end
        end
        print(("%-20s best %.3f s  (%s)"):format(name(path), best, table.concat(all, " ")))
    end
    return
end

---------------------------------------------------------------------------------------------------
-- --async: the frame-spread run as an addon does it
if async then
    for _, path in ipairs(models) do
        local h = newHighs(path)
        local doneStatus
        -- (frameBudget as well: pump gives a job at most its frameBudget, default 8 ms)
        local job = h:runAsync({ frameBudget = budget, onDone = function(status) doneStatus = status end,
            onError = function(m) print("   error: " .. m:sub(1, 300)) end })
        local frames, longest, over16, over50, total = 0, 0, 0, 0, 0
        while true do
            local t0 = clock()
            local left = LibILP.pump(budget)
            local t = clock() - t0
            frames = frames + 1
            total = total + t
            if t > longest then longest = t end
            if t > 0.016 then over16 = over16 + 1 end
            if t > 0.05 then over50 = over50 + 1 end
            if left == 0 then break end
        end
        print(("%-20s async %.0f ms: %d frames, work %.2f s, longest frame %.1f ms, over 16 ms: %d (%.2f %%), over 50 ms: %d, status %s, model %s")
            :format(name(path), budget * 1000, frames, total, longest * 1000, over16, 100 * over16 / frames, over50,
                tostring(doneStatus), tostring(h:getModelStatus())))
    end
    return
end

---------------------------------------------------------------------------------------------------
-- The profile
local getinfo = debug.getinfo
local isPort = {}   -- func -> true if it is a port function (src/), false otherwise
local isHelper = {} -- func -> true for the vector and compensated-arithmetic helpers
local where = {}    -- func -> "file:line"
local function classify(f)
    local info = getinfo(f, "S")
    local src = info.source or ""
    local port = src:sub(1, 5) == "@src/" or src:find("^@.*/src/") ~= nil
    isPort[f] = port
    isHelper[f] = port and (src:find("HighsVec%.lua$") ~= nil or src:find("HighsCDouble%.lua$") ~= nil)
    where[f] = src:gsub("^@", ""):gsub("^.*/?src/", "") .. ":" .. tostring(info.linedefined)
end

local gapSelf, gapIncl, gapSamples = {}, {}, 0 -- the samples of the open gap
local gapLevel = {} -- func -> sum over the gap's samples of its (innermost) stack level
local stamp = 0
local seenAt = {}
local function hook()
    local self
    local level = 2
    stamp = stamp + 1
    while true do
        local info = getinfo(level, "f")
        if not info then break end
        local f = info.func
        local port = isPort[f]
        if port == nil then classify(f); port = isPort[f] end
        if port then
            if not self and not isHelper[f] then self = f end
            if seenAt[f] ~= stamp then
                seenAt[f] = stamp
                gapIncl[f] = (gapIncl[f] or 0) + 1
                gapLevel[f] = (gapLevel[f] or 0) + level
            end
        end
        level = level + 1
    end
    if self then gapSelf[self] = (gapSelf[self] or 0) + 1 end
    gapSamples = gapSamples + 1
end

local totSelf, worstSelf, totIncl, worstIncl, longGaps, longTime = {}, {}, {}, {}, 0, 0
local totOwner, worstOwner = {}, {} -- by the gap's owner: the innermost function in 80 % of its samples
local function closeGap(gap)
    if gapSamples == 0 then return end
    if gap > threshold then
        longGaps = longGaps + 1
        longTime = longTime + gap
        for f, c in pairs(gapSelf) do
            local t = gap * c / gapSamples
            totSelf[f] = (totSelf[f] or 0) + t
            if t > (worstSelf[f] or 0) then worstSelf[f] = t end
        end
        local owner, ownerLevel
        for f, c in pairs(gapIncl) do
            local t = gap * c / gapSamples
            totIncl[f] = (totIncl[f] or 0) + t
            if t > (worstIncl[f] or 0) then worstIncl[f] = t end
            if c >= 0.8 * gapSamples then
                local lv = gapLevel[f] / c
                if not owner or lv < ownerLevel then owner, ownerLevel = f, lv end
            end
        end
        if owner then
            totOwner[owner] = (totOwner[owner] or 0) + gap
            if gap > (worstOwner[owner] or 0) then worstOwner[owner] = gap end
        end
    end
    gapSelf, gapIncl, gapSamples, gapLevel = {}, {}, 0, {}
end

-- The function's name, from the line that defines it.
local lines = {}
local function functionName(f)
    local w = where[f]
    local file, line = w:match("^(.*):(%d+)$")
    line = tonumber(line)
    local text = lines[file]
    if text == nil then
        text = {}
        local fh = io.open("src/" .. file)
        if fh then for l in fh:lines() do text[#text + 1] = l end fh:close() end
        lines[file] = text
    end
    local l = text[line] or ""
    return l:match("function%s+([%w_%.:]+)") or l:match("([%w_%.]+)%s*=%s*function") or "(anonymous)"
end

local function printTable(title, tot, worst)
    local list = {}
    for f, t in pairs(tot) do list[#list + 1] = f end
    local key = sortWorst and worst or tot
    table.sort(list, function(a, b) return key[a] > key[b] end)
    print(("\n%s (gaps over %.1f ms: %d, %.2f s in all)"):format(title, threshold * 1000, longGaps, longTime))
    print(("  %-44s %-46s %9s %9s"):format("function", "file:line", "total ms", "worst ms"))
    for k = 1, math.min(rows, #list) do
        local f = list[k]
        print(("  %-44s %-46s %9.1f %9.2f"):format(functionName(f):sub(1, 44), where[f]:sub(1, 46),
            tot[f] * 1000, worst[f] * 1000))
    end
end

---------------------------------------------------------------------------------------------------
-- The gaps
for _, path in ipairs(models) do
    local h, readTime = newHighs(path)

    local last, ticks, worst, worstWhere = clock(), 0, 0, ""
    local over = { 0, 0, 0, 0 } -- over 2 ms, 5 ms, 16 ms, 50 ms
    local inGaps = 0
    H.tick = function()
        local now = clock()
        local gap = now - last
        ticks = ticks + 1
        if gap > 0.002 then
            over[1] = over[1] + 1
            if gap > 0.005 then over[2] = over[2] + 1 end
            if gap > 0.016 then over[3] = over[3] + 1 end
            if gap > 0.05 then over[4] = over[4] + 1 end
        end
        if profile then closeGap(gap) end
        if gap > worst then
            worst = gap
            worstWhere = debug.traceback("", 2):gsub("\n%s*%[C%].*", ""):gsub("\n%s*", " < "):sub(1, 420)
        end
        last = clock()
        inGaps = inGaps + (last - now)
        return false
    end
    if profile then debug.sethook(hook, "", count) end
    local start = clock()
    last = start
    local ok, problem = pcall(h.run, h)
    local total = clock() - start
    local tail = clock() - last
    if profile then
        debug.sethook()
        closeGap(tail)
    end
    H.tick = function() return false end
    if tail > worst then worst, worstWhere = tail, " (after the last tick)" end
    print(("%s: read %.2f s, solve %.2f s, ok %s, status %s, %d ticks"):format(name(path), readTime, total,
        tostring(ok), ok and tostring(h:getModelStatus()) or tostring(problem):sub(1, 120), ticks))
    print(("   longest gap %.1f ms; over 2 ms: %d, over 5 ms: %d, over 16 ms: %d, over 50 ms: %d; after the last tick %.1f ms")
        :format(worst * 1000, over[1], over[2], over[3], over[4], tail * 1000))
    print("   longest gap ended at:" .. worstWhere)
end

if profile then
    printTable("By innermost port function (self)", totSelf, worstSelf)
    printTable("By every port function on the stack (inclusive)", totIncl, worstIncl)
    printTable("By the gap's owner: the innermost port function on the stack in 80 % of the gap's samples,"
        .. "\nthe whole gap counted (the loop that ran without a tick)", totOwner, worstOwner)
end
