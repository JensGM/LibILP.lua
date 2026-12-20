-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/GKlib/random.c, HiGHS 1.16.0 (GKlib of METIS 5.2.1, Apache 2.0
-- licence). MIT licence.
--
-- Various routines for providing portable 32 and 64 bit random number generators.
--
-- The state (unsigned rng_state, in ctrl_t) is passed in and returned with the number:
--   local r; r, ctrl.rng_state = gk_rand_r(ctrl.rng_state)
-- The multiplication wraps around modulo 2^32 as unsigned arithmetic does in C: the product
-- is formed exactly from 16-bit halves of the state, and the mask is bit.band.
local H = LibILP.highs
local M = H.metis

local band = bit.band

local TWO16 = 65536
local TWO32 = 4294967296
local MULT = 1103515245

-- Define function rand_r, which may not exist on certain machines
function M.gk_rand_r(rng_state)
    -- Linear congruential generator, with values from wikipedia
    -- ((*rng_state * 1103515245) + 12345) & 0x7fffffff, in unsigned 32-bit arithmetic
    local lo = rng_state % TWO16
    local hi = (rng_state - lo) / TWO16
    local product = ((hi * MULT) % TWO16) * TWO16 + lo * MULT -- exact, below 2^48
    local sum = (product + 12345) % TWO32
    local result = band(sum, 0x7fffffff)
    if result < 0 then result = result + TWO32 end -- (bit gives int32; the mask leaves it >= 0)
    rng_state = result
    return result, rng_state
end

-- generates a random number on [0, 2^64-1]-interval: returned as its high and low 32 bits
-- (H.u64 style), then the state
function M.gk_randint64(rng_state)
    local piece_1, piece_2
    piece_1, rng_state = M.gk_rand_r(rng_state) -- << 32
    piece_2, rng_state = M.gk_rand_r(rng_state)
    return piece_1, piece_2, rng_state
end

-- generates a random number on [0, 2^32-1]-interval
function M.gk_randint32(rng_state)
    local r
    r, rng_state = M.gk_rand_r(rng_state)
    return r, rng_state
end
