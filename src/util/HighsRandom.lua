-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsRandom.h, HiGHS 1.16.0. MIT licence.
--
-- Random number generators for HiGHS. The 64-bit state is kept as two 32-bit
-- halves (state_hi, state_lo) and all arithmetic is exact (see
-- util/HighsHash.lua), so a seed gives the same sequence as in HiGHS built
-- with 32-bit HighsInt (its default).
--
--   HighsRandom.new([seed])     HighsRandom(HighsUInt seed = 0)
--   r:integer()                 HighsInt integer()
--   r:integer(sup)              HighsInt integer(HighsInt sup)
--   r:integer(min, sup)         HighsInt integer(HighsInt min, HighsInt sup)
--   r:shuffle(data, N)          data is a zero-based table
local H = LibILP.highs

local HighsHashHelpers = H.HighsHashHelpers
local pair_hash = HighsHashHelpers.pair_hash
local log2i = HighsHashHelpers.log2i
local bxor = bit.bxor

local TWO32 = 4294967296

local pow2 = {}
for i = 0, 64 do pow2[i] = 2 ^ i end

local HighsRandom = {}
HighsRandom.__index = HighsRandom
H.HighsRandom = HighsRandom

-- Initialisations
function HighsRandom.new(seed)
    local self = setmetatable({ state_hi = 0, state_lo = 0 }, HighsRandom)
    self:initialise(seed)
    return self
end

-- (Re-)initialise the random number generator
function HighsRandom:initialise(seed)
    seed = (seed or 0) % TWO32
    local shi, slo = 0, seed
    repeat
        -- state = HighsHashHelpers::pair_hash<0>(static_cast<uint32_t>(state), state >> 32);
        shi, slo = pair_hash(0, slo, shi)
        -- state ^= (HighsHashHelpers::pair_hash<1>(state >> 32, seed) >> 32);
        local hi = pair_hash(1, shi, seed)
        slo = bxor(slo, hi) % TWO32
    until shi ~= 0 or slo ~= 0
    self.state_hi, self.state_lo = shi, slo
end

function HighsRandom:advance()
    -- advance state with simple xorshift the outputs are produced by applying
    -- strongly universal hash functions to the state so that the least
    -- significant bits are as well distributed as the most significant bits.
    -- (floor(x / 2^k) of a whole x is written (x - x % 2^k) / 2^k: the same
    -- value, exactly, without a call; the six bit.bxor stay)
    local hi, lo = self.state_hi, self.state_lo
    -- state ^= state >> 12;
    local h = hi % 4096
    lo = bxor(lo, (lo - lo % 4096) / 4096 + h * 1048576) % TWO32
    hi = bxor(hi, (hi - h) / 4096) % TWO32
    -- state ^= state << 25;
    local l = lo % 128
    hi = bxor(hi, (hi % 128) * 33554432 + (lo - l) / 128) % TWO32
    lo = bxor(lo, l * 33554432) % TWO32
    -- state ^= state >> 27;
    h = hi % 134217728
    lo = bxor(lo, (lo - lo % 134217728) / 134217728 + h * 32) % TWO32
    hi = bxor(hi, (hi - h) / 134217728) % TWO32
    self.state_hi, self.state_lo = hi, lo
end
-- (the draws below call it as a local function, not as a method: no code
-- replaces advance on a generator or a class)
local advance = HighsRandom.advance

-- the outputs tried for one state, in the order of the C++ (there is no 8)
local kTryOutput32 = { 0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26,
    27, 28, 29, 30, 31 }
local kTryOutput64 = { 0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15 }

-- uint32_t drawUniform(uint32_t sup, int nbits)
local function drawUniform32(self, sup, nbits)
    -- draw uniformly in interval [0,sup) where nbits is the maximal number of
    -- bits the results can have we draw random numbers with nbits many bits
    -- until we get one that is in the desired range we first use all available
    -- output functions for the same state before we advance the state again. We
    -- expect nbits to be at most 32 for this 32 bit version.
    local divisor = pow2[32 - nbits]
    while true do
        advance(self)
        local lo = self.state_lo
        local hi = self.state_hi

        for index = 1, 31 do
            -- val = static_cast<uint32_t>(pair_hash<n>(lo, hi) >> (64 - nbits))
            local h = pair_hash(kTryOutput32[index], lo, hi)
            local val = (h - h % divisor) / divisor -- floor(h / divisor)
            if val < sup then return val end
        end
    end
end

-- uint64_t drawUniform(uint64_t sup, int nbits): sup and the result are
-- numbers, so that this covers up to 53 bits
local function drawUniform64(self, sup, nbits)
    -- 64 bit version for drawUniform. If result fits in 32 bits use 32 bit
    -- version above so that it is only called when we actually need more than
    -- 32 bits
    if nbits <= 32 then return drawUniform32(self, sup, nbits) end

    while true do
        advance(self)
        local lo = self.state_lo
        local hi = self.state_hi

        for index = 1, 15 do
            local n = kTryOutput64[index]
            -- val = (pair_hash<2 * n>(lo, hi) >> (64 - nbits)) ^ (pair_hash<2 * n + 1>(lo, hi) >> 32);
            local ahi, alo = pair_hash(2 * n, lo, hi)
            local bhi = pair_hash(2 * n + 1, lo, hi)
            local shift = 64 - nbits -- 11 .. 31
            local p = pow2[shift]
            local a0 = ahi % p
            local vhi = (ahi - a0) / p -- floor(ahi / p)
            local vlo = (alo - alo % p) / p + a0 * pow2[32 - shift]
            vlo = bxor(vlo, bhi) % TWO32
            local val = vhi * TWO32 + vlo
            if val < sup then return val end
        end
    end
end

-- Return a random integer between 0 and 2147483647;
-- with sup, a random integer between [0,sup);
-- with min and sup, a random integer between [min,sup)
function HighsRandom:integer(min, sup)
    if min == nil then
        advance(self)
        -- use 31 bits of the 64 bit result
        local h = pair_hash(0, self.state_lo, self.state_hi)
        return (h - h % 2) / 2 -- floor(h / 2)
    end
    if sup ~= nil then return min + self:integer(sup - min) end
    sup = min
    if sup <= 1 then return 0 end
    local nbits = log2i(sup - 1) + 1
    return drawUniform64(self, sup, nbits)
end

-- Return a random fraction - real in (0, 1)
function HighsRandom:fraction()
    advance(self)
    -- 52 bit output is in interval [0,2^52-1]
    -- output = (pair_hash<0>(lo, hi) >> (64 - 52)) ^ (pair_hash<1>(lo, hi) >> (64 - 26))
    local ahi, alo = pair_hash(0, self.state_lo, self.state_hi)
    local bhi = pair_hash(1, self.state_lo, self.state_hi)
    local a0 = ahi % 4096
    local ohi = (ahi - a0) / 4096 -- floor(ahi / 4096), and so on
    local olo = (alo - alo % 4096) / 4096 + a0 * 1048576
    olo = bxor(olo, (bhi - bhi % 64) / 64) % TWO32
    local output = ohi * TWO32 + olo
    -- compute (1+output) / (2^52+1) which is strictly between 0 and 1
    return (1 + output) * 2.2204460492503125e-16
end

-- Return a random fraction - real in [0, 1]
function HighsRandom:closedFraction()
    advance(self)
    -- 53 bit result is in interval [0,2^53-1]
    -- output = (pair_hash<0>(lo, hi) >> (64 - 53)) ^ (pair_hash<1>(lo, hi) >> 32)
    local ahi, alo = pair_hash(0, self.state_lo, self.state_hi)
    local bhi = pair_hash(1, self.state_lo, self.state_hi)
    local a0 = ahi % 2048
    local ohi = (ahi - a0) / 2048 -- floor(ahi / 2048), and so on
    local olo = (alo - alo % 2048) / 2048 + a0 * 2097152
    olo = bxor(olo, bhi) % TWO32
    local output = ohi * TWO32 + olo
    -- compute output / (2^53-1) in double precision which is in the closed
    -- interval [0,1]
    return output * 1.1102230246251566e-16
end

-- Return a random real value in the interval [a,b]
function HighsRandom:real(a, b) return a + (b - a) * self:closedFraction() end

-- Return a random bit
function HighsRandom:bit()
    advance(self)
    return pair_hash(0, self.state_lo, self.state_hi) >= 2147483648
end

-- shuffle the given data array
function HighsRandom:shuffle(data, N)
    for i = N, 2, -1 do
        if i % 64 == 0 then H.tick() end -- (the port's yield point)
        local pos = self:integer(i)
        data[pos], data[i - 1] = data[i - 1], data[pos]
    end
end
