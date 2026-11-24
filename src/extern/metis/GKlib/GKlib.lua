-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/GKlib/GKlib.h with gk_defs.h, gk_macros.h, gk_types.h, gk_struct.h,
-- gk_arch.h and gk_mangle.h, HiGHS 1.16.0 (GKlib of METIS 5.2.1, Apache 2.0 licence). MIT licence.
--
-- The constants and the macros of GKlib that METIS uses, as functions of H.metis. The
-- templates of gk_mkblas.h, gk_mkmemory.h, gk_mkpqueue.h and gk_mkrandom.h are instantiated in
-- libmetis/gklib.lua, where gklib.c instantiates them. gk_struct.h's structs are tables:
-- gk_mcore_t is made in mcore.lua, the key-value pairs are { key = , val = }, the priority
-- queue { nnodes = , maxnodes = , heap = , locator = }.
local H = LibILP.highs
local M = H.metis

local floor = math.floor

-- gk_defs.h: mopt_t types
M.GK_MOPT_MARK = 1
M.GK_MOPT_CORE = 2
M.GK_MOPT_HEAP = 3

-- gk_macros.h
function M.gk_max(a, b)
    if a >= b then return a end
    return b
end

function M.gk_min(a, b)
    if a >= b then return b end
    return a
end

-- gk_SWAP(a, b, tmp) and INC_DEC(a, b, val) change their arguments: they are written out where
-- they are used (a, b = b, a and a = a + val; b = b - val).

M.RAND_MAX = 2147483647 -- glibc's
M.ONEOVERRANDMAX = 1.0 / (M.RAND_MAX + 1.0)

-- RandomInRange(u, rng_state): returns the number and the new state.
function M.RandomInRange(u, rng_state)
    local r
    r, rng_state = M.gk_rand_r(rng_state)
    local x = M.ONEOVERRANDMAX * u * r
    return floor(x), rng_state -- (int), of a value >= 0
end

-- MAKECSR(i, n, a): the loop variable i is not needed after it.
function M.MAKECSR(n, a)
    for i = 1, n - 1 do a[i] = a[i] + a[i - 1] end
    for i = n, 1, -1 do a[i] = a[i - 1] end
    a[0] = 0
end

-- SHIFTCSR(i, n, a)
function M.SHIFTCSR(n, a)
    for i = n, 1, -1 do a[i] = a[i - 1] end
    a[0] = 0
end

-- GK_ERREXIT: prints and aborts. The port raises an error.
function M.GK_ERREXIT(message)
    error("METIS: " .. tostring(message), 2)
end
