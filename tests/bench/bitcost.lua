-- Per-call cost of the `bit` functions loaded in this interpreter, against a
-- call of a C function of the same shape (math.max with two numbers), which
-- stands for the game's built-in (C) bit library. From the addon folder:
--
--   lua-5.1 -e "dofile('tests/bit51.lua')" tests/bench/bitcost.lua [out.json]
--
-- Arguments: pseudo-random values in [0, 2^32) (as the hashes of the port
-- produce), shift counts 0..31. Each function is called N times in a loop;
-- the loop's own cost (calling a Lua function that returns its argument) is
-- measured too. Results in microseconds per call (os.clock: CPU time).
local N = 2000000
local clock = os.clock
local vals = {}
local seed = 12345
for i = 1, 1024 do
    seed = (seed * 1103515245 + 12345) % 2147483648
    vals[i] = (seed * 2 + i) % 4294967296
end

local function timeit(fn, two)
    local v = vals
    local t0 = clock()
    if two == "shift" then
        for i = 1, N do local k = i % 1024 + 1; fn(v[k], k % 32) end
    elseif two then
        for i = 1, N do local k = i % 1024 + 1; fn(v[k], v[1025 - k]) end
    else
        for i = 1, N do local k = i % 1024 + 1; fn(v[k]) end
    end
    return (clock() - t0) / N * 1e6
end

local out = { interpreter = _VERSION .. (rawget(_G, "jit") and (" " .. jit.version) or ""), N = N, per_call_us = {} }
local identity = function(a, b) return a end
out.empty_lua_call_us = timeit(identity, true)
out.c_call_us = timeit(math.max, true)
local shapes = { band = true, bor = true, bxor = true, lshift = "shift", rshift = "shift", arshift = "shift",
    bnot = false, tobit = false }
for name, shape in pairs(shapes) do
    if bit[name] then out.per_call_us[name] = timeit(bit[name], shape) end
end

local parts = {}
for k, v in pairs(out.per_call_us) do parts[#parts + 1] = string.format('"%s": %.6f', k, v) end
local text = string.format('{"interpreter": "%s", "N": %d, "empty_lua_call_us": %.6f, "c_call_us": %.6f, "per_call_us": {%s}}\n',
    out.interpreter, N, out.empty_lua_call_us, out.c_call_us, table.concat(parts, ", "))
io.write(text)
if arg and arg[1] then
    local fh = assert(io.open(arg[1], "wb"))
    fh:write(text)
    fh:close()
end
