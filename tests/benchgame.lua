-- Runs Bench.lua (the in-game benchmark, `/libilp bench`) outside the game, through
-- LibILP.pump as the game's OnUpdate does, so that the two outputs compare line by line.
-- From the addon folder:
--
--   lua-5.1 -e "dofile('tests/bit51.lua')" tests/benchgame.lua [budget ms] [--ticks] [--gc]
--   luajit -joff -e "dofile('tests/bit51.lua')" tests/benchgame.lua [budget ms] [--ticks]
--
-- The clock is os.clock (CPU seconds); frames are calls of LibILP.pump, with no time between
-- them. --ticks also solves the model once synchronously with H.tick counting its calls (the
-- count the game reaches too, the solve being deterministic), and prints the count and the time.
dofile("tests/load.lua")()
dofile("Bench.lua")
local lib = LibILP
local H = lib.highs
io.stdout:setvbuf("no")

local budget, ticks, gc = 185, false, false
for _, a in ipairs(arg) do
    if a == "--ticks" then ticks = true elseif a == "--gc" then gc = true else budget = tonumber(a) or budget end
end

-- --gc runs `/libilp bench gc` instead: the solve at the collector's pause as it is, 200 and 400.
local pumps = 0
if gc then lib.bench.startGc(budget / 1000) else lib.bench.start(budget / 1000) end
while lib.pump() > 0 do pumps = pumps + 1 end
print(("pumps %d"):format(pumps))

if ticks then
    collectgarbage("collect")
    local highs = lib.bench.buildModel()
    local count = 0
    local saved = H.tick
    H.tick = function()
        count = count + 1
        return false
    end
    local t0 = os.clock()
    highs:run()
    local t = os.clock() - t0
    H.tick = saved
    local info = highs:getInfo()
    print(("sync: %.2f s, %d calls of H.tick (%.1f us apart), nodes %d, LP it %d, obj %.6g"):format(t, count,
        t / count * 1e6, info.mip_node_count, info.simplex_iteration_count, info.objective_function_value))
end
