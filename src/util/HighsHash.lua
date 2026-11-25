-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsHash.h and HighsHash.cpp, HiGHS 1.16.0. MIT licence.
--
-- 64-bit integers. HiGHS's hash functions are arithmetic modulo 2^64, which a
-- Lua number (a double) cannot hold. A uint64_t is therefore carried as TWO
-- numbers, its high and its low 32 bits, each a whole double in [0, 2^32):
-- a function that takes a u64 takes `hi, lo`, one that returns a u64 returns
-- `hi, lo`. All of it is exact, so hash values are bit for bit those of HiGHS.
-- The helpers are in H.u64 (add, sub, mul, shl, shr, bxor, band, bor, lt, ...).
--
-- Keys. The C++ hashes the bytes of the key (memcpy), so the hash depends on
-- the key's type. In Lua:
--
--   HighsHashHelpers.hash(key)             a number: hashed as a HighsInt / int / uint32 (4 bytes)
--                                          a vector (table with n) of such: as std::vector<HighsInt>
--                                          a table { first = , second = }: as std::pair of two 4-byte integers
--   HighsHashHelpers.hash_u64(hi, lo)      a uint64_t / int64_t key (8 bytes)
--   HighsHashHelpers.hash_words(w, n)      any trivially copyable key of up to 64 bytes, given as its n 32-bit
--                                          words w[0 .. n-1] in memory order (a std::tuple of three ints is 3 words)
--   HighsHashHelpers.vector_hash(w, n)     the bytes of a vector given as n 32-bit words
--
-- A HighsHashTable or HighsHashTree whose key is not a number, a vector of
-- integers or such a pair is created with its own hash and equal functions.
--
-- Entries. An entry is a table { key_ = , value_ = } (HighsHashTableEntry)
-- with key() and value(). Where the C++ returns a pointer to the value
-- (find), the Lua returns the entry, or nil: `*table.find(k)` is
-- `table:find(k).value_`, and the value can be assigned through it.
local H = LibILP.highs

local bit = bit
local bxor, band, bor = bit.bxor, bit.band, bit.bor
local floor = math.floor
local vecNew = H.vecNew
local type, setmetatable, getmetatable, pairs = type, setmetatable, getmetatable, pairs

local TWO16 = 65536
local TWO29 = 536870912
local TWO31 = 2147483648
local TWO32 = 4294967296

local pow2 = {}
for i = 0, 64 do pow2[i] = 2 ^ i end

--------------------------------------------------------------------------
-- u64 arithmetic on (hi, lo) pairs
--------------------------------------------------------------------------
local u64 = {}
H.u64 = u64

-- the low 32 bits of the product of two 32-bit numbers
local function mullo32(a, b)
    local a0 = a % TWO16
    local a1 = (a - a0) / TWO16
    local b0 = b % TWO16
    local b1 = (b - b0) / TWO16
    return (a0 * b0 + ((a1 * b0 + a0 * b1) % TWO16) * TWO16) % TWO32
end

-- the full 64-bit product of two 32-bit numbers
local function mul32(a, b)
    local a0 = a % TWO16
    local a1 = (a - a0) / TWO16
    local b0 = b % TWO16
    local b1 = (b - b0) / TWO16
    local mid = a1 * b0 + a0 * b1
    local m0 = mid % TWO16
    local lo = a0 * b0 + m0 * TWO16
    local hi = a1 * b1 + (mid - m0) / TWO16
    if lo >= TWO32 then
        lo = lo - TWO32
        hi = hi + 1
    end
    return hi, lo
end

-- a * b modulo 2^64
local function mul64(ahi, alo, bhi, blo)
    local hi, lo = mul32(alo, blo)
    hi = (hi + mullo32(ahi, blo) + mullo32(alo, bhi)) % TWO32
    return hi, lo
end

-- a + b modulo 2^64
local function add64(ahi, alo, bhi, blo)
    local lo = alo + blo
    local hi = ahi + bhi
    if lo >= TWO32 then
        lo = lo - TWO32
        hi = hi + 1
    end
    if hi >= TWO32 then hi = hi - TWO32 end
    return hi, lo
end

-- a - b modulo 2^64
local function sub64(ahi, alo, bhi, blo)
    local lo = alo - blo
    local hi = ahi - bhi
    if lo < 0 then
        lo = lo + TWO32
        hi = hi - 1
    end
    if hi < 0 then hi = hi + TWO32 end
    return hi, lo
end

-- a >> n, 0 <= n <= 63
local function shr64(hi, lo, n)
    if n == 0 then return hi, lo end
    -- (floor(x / p) of a whole x and a power of two p is (x - x % p) / p, here
    -- and in the rest of the file: the same value, exactly, without a call)
    if n >= 32 then
        local p = pow2[n - 32]
        return 0, (hi - hi % p) / p
    end
    local p = pow2[n]
    local h = hi % p
    return (hi - h) / p, (lo - lo % p) / p + h * pow2[32 - n]
end

-- a << n modulo 2^64, 0 <= n <= 63
local function shl64(hi, lo, n)
    if n == 0 then return hi, lo end
    if n >= 32 then return (lo % pow2[64 - n]) * pow2[n - 32], 0 end
    local q = pow2[32 - n]
    local p = pow2[n]
    local l = lo % q
    return (hi % q) * p + (lo - l) / q, l * p
end

local function xor64(ahi, alo, bhi, blo) return bxor(ahi, bhi) % TWO32, bxor(alo, blo) % TWO32 end

local function and64(ahi, alo, bhi, blo) return band(ahi, bhi) % TWO32, band(alo, blo) % TWO32 end

local function or64(ahi, alo, bhi, blo) return bor(ahi, bhi) % TWO32, bor(alo, blo) % TWO32 end

local function lt64(ahi, alo, bhi, blo) return ahi < bhi or (ahi == bhi and alo < blo) end

u64.mullo32 = mullo32
u64.mul32 = mul32
u64.mul = mul64
u64.add = add64
u64.sub = sub64
u64.shr = shr64
u64.shl = shl64
u64.bxor = xor64
u64.band = and64
u64.bor = or64
u64.lt = lt64

-- a u64 from a whole number in [0, 2^53)
function u64.fromNumber(x)
    local lo = x % TWO32
    return (x - lo) / TWO32, lo
end

-- the number hi * 2^32 + lo: exact only below 2^53
function u64.toNumber(hi, lo) return hi * TWO32 + lo end

-- the 32-bit pattern of a (possibly negative) integer, as static_cast<uint32_t> gives it
local function toU32(x) return x % TWO32 end

u64.toU32 = toU32

--------------------------------------------------------------------------
-- HighsHashHelpers
--------------------------------------------------------------------------
local HighsHashHelpers = {}
H.HighsHashHelpers = HighsHashHelpers

-- static constexpr u64 c[]: chi[i], clo[i] are the halves of c[i]
local chi = {
    [0] = 0xc8497d2a, 0x80c8963b, 0x042d8680, 0x8a183895, 0xa94e9c75, 0x7e92251d, 0x07294165, 0x89b0f621,
    0x31900011, 0xa44540f8, 0xce7ffd37, 0x51c9d471, 0x758c2a67, 0xf91a20ab, 0xc2a06902, 0xd5bb18b7,
    0xd510adac, 0x571d069b, 0x60873b88, 0x780481cc, 0x7a485517, 0xb5d68b91, 0xa7e55716, 0x7b6d309b,
    0x04e77c3d, 0x4dbf099f, 0x5d70dca9, 0x9f8b5f0d, 0x293a74c9, 0xd09bdab6, 0xc05d47f3, 0x6b79e62b,
    0xa581106f, 0xf081b714, 0xfb27243d, 0x5211bf88, 0x9455e65c, 0x0dfaf673, 0x4ec98b3c, 0x007bfd4a,
    0x65c93061, 0x640816f1, 0x6dd4bab1, 0x34d9268c, 0x0b4d0c6b, 0x30aa965b, 0xc0ac1d0c, 0xc5e64509,
    0xd606b119, 0x0d3f05d2, 0x469a803c, 0xa4a44d17, 0xb9d9a120, 0x2e15af81, 0x10609ba2, 0xaa4191b6,
    0x333dd230, 0xdf6ec48f, 0x5ed20fce, 0x4c94924e, 0x5abe6ad9, 0xbe10136a, 0x53671115, 0x9f392fe4,
}
local clo = {
    [0] = 0x400d9551, 0xe3e4c2f3, 0xe260ae5b, 0xeeac1536, 0xf80ad6de, 0xec62835e, 0xcb671455, 0x2b0a4292,
    0xb96bf554, 0xeee2094f, 0x2e4c64fc, 0xbfe6a10f, 0x4483826f, 0xe63f8b02, 0x4a1fcc6f, 0x0c5dbd59,
    0x6d1ae289, 0x23050a79, 0x72933e06, 0x19670350, 0x60216885, 0x8231e6ca, 0x99aa5274, 0x2cfdcf01,
    0x474daeff, 0xd7247031, 0x01130beb, 0xf4182499, 0x686092da, 0x840f52b3, 0xab302263, 0x884b65d6,
    0xc980c34d, 0x5ea2293e, 0xd7c3f5ad, 0x60ea667f, 0xb2385e7f, 0x1b449b33, 0x6f5e68c7, 0x42ae936b,
    0xf8674518, 0x7127c5d1, 0x7b7c3a74, 0x256fa1ba, 0x5b50d7f4, 0xc9fadaff, 0x2771404d, 0xabb76ef2,
    0x90624a36, 0x42ce2fb7, 0xb276fe32, 0x7a3e23f4, 0xdcc1ca03, 0x65234a2e, 0x720573d4, 0x0368d1d5,
    0x0bc57762, 0x79fb402f, 0xf1b734fa, 0xc8be21ee, 0xd131e631, 0x522e602d, 0xc340e779, 0x3e2144da,
}
HighsHashHelpers.c_hi = chi
HighsHashHelpers.c_lo = clo

-- mersenne prime 2^61 - 1
local M61_HI, M61_LO = 0x1fffffff, 0xffffffff
function HighsHashHelpers.M61() return M61_HI, M61_LO end

-- log2i(uint32_t) and, for values below 2^53, log2i(uint64_t): n is a number.
-- integer log2 algorithm without floating point arithmetic. It uses an
-- unrolled loop and requires few instructions that can be well optimized.
-- (the lambda log2Iteration(p) of the C++ is written out)
function HighsHashHelpers.log2i(n)
    local x = 0

    -- (floor(n / p) for a power of two p is written (n - n % p) / p: the same
    -- value for every finite n, exactly, without a call)
    if n >= 4294967296 then
        x = x + 32
        n = (n - n % 4294967296) / 4294967296
    end
    if n >= 65536 then
        x = x + 16
        n = (n - n % 65536) / 65536
    end
    if n >= 256 then
        x = x + 8
        n = (n - n % 256) / 256
    end
    if n >= 16 then
        x = x + 4
        n = (n - n % 16) / 16
    end
    if n >= 4 then
        x = x + 2
        n = (n - n % 4) / 4
    end
    if n >= 2 then x = x + 1 end

    return x
end

local log2i = HighsHashHelpers.log2i

-- log2i(uint64_t) for a u64 given as its two halves
local function log2i64(hi, lo)
    if hi ~= 0 then return 32 + log2i(hi) end
    return log2i(lo)
end
HighsHashHelpers.log2i64 = log2i64

-- popcnt of a 32-bit number
-- (For speed in Lua: the bits of each byte counted by a table, the bytes
-- split off by exact division, where the bit-twiddling count took four
-- bit.band and six math.floor calls. x is a whole number in [0, 2^32).)
local bitsInByte = { [0] = 0 }
for b = 1, 255 do bitsInByte[b] = bitsInByte[(b - b % 2) / 2] + b % 2 end

local function popcnt32(x)
    local b0 = x % 256
    x = (x - b0) / 256
    local b1 = x % 256
    x = (x - b1) / 256
    local b2 = x % 256
    return bitsInByte[b0] + bitsInByte[b1] + bitsInByte[b2] + bitsInByte[(x - b2) / 256]
end

-- popcnt(uint64_t) for a u64 given as its two halves
local function popcnt(hi, lo) return popcnt32(hi) + popcnt32(lo) end
HighsHashHelpers.popcnt32 = popcnt32
HighsHashHelpers.popcnt = popcnt

-- compute a * b mod 2^61-1
local function multiply_modM61(a_hi, a_lo, b_hi, b_lo)
    local ahi = a_hi
    local bhi = b_hi
    local alo = a_lo
    local blo = b_lo

    -- The helpers' bodies are written out below, each with its operations
    -- in its order: mul32, add64, shr64(., 29), shl64(., 3), lt64, sub64.
    -- The 16-bit halves of the four operands, which every mul32 computes
    -- the same way, are computed once.
    local ahi0 = ahi % TWO16
    local ahi1 = (ahi - ahi0) / TWO16
    local alo0 = alo % TWO16
    local alo1 = (alo - alo0) / TWO16
    local bhi0 = bhi % TWO16
    local bhi1 = (bhi - bhi0) / TWO16
    local blo0 = blo % TWO16
    local blo1 = (blo - blo0) / TWO16
    local mid, m0, hi, lo

    -- compute the different order terms with adicities 2^64, 2^32, 2^0
    -- t64 = mul32(ahi, bhi)
    mid = ahi1 * bhi0 + ahi0 * bhi1
    m0 = mid % TWO16
    local t64lo = ahi0 * bhi0 + m0 * TWO16
    local t64hi = ahi1 * bhi1 + (mid - m0) / TWO16
    if t64lo >= TWO32 then
        t64lo = t64lo - TWO32
        t64hi = t64hi + 1
    end
    -- x = mul32(ahi, blo)
    mid = ahi1 * blo0 + ahi0 * blo1
    m0 = mid % TWO16
    local xlo = ahi0 * blo0 + m0 * TWO16
    local xhi = ahi1 * blo1 + (mid - m0) / TWO16
    if xlo >= TWO32 then
        xlo = xlo - TWO32
        xhi = xhi + 1
    end
    -- y = mul32(bhi, alo)
    mid = bhi1 * alo0 + bhi0 * alo1
    m0 = mid % TWO16
    local ylo = bhi0 * alo0 + m0 * TWO16
    local yhi = bhi1 * alo1 + (mid - m0) / TWO16
    if ylo >= TWO32 then
        ylo = ylo - TWO32
        yhi = yhi + 1
    end
    -- t32 = add64(x, y)
    local t32lo = xlo + ylo
    local t32hi = xhi + yhi
    if t32lo >= TWO32 then
        t32lo = t32lo - TWO32
        t32hi = t32hi + 1
    end
    if t32hi >= TWO32 then t32hi = t32hi - TWO32 end
    -- t0 = mul32(alo, blo)
    mid = alo1 * blo0 + alo0 * blo1
    m0 = mid % TWO16
    local t0lo = alo0 * blo0 + m0 * TWO16
    local t0hi = alo1 * blo1 + (mid - m0) / TWO16
    if t0lo >= TWO32 then
        t0lo = t0lo - TWO32
        t0hi = t0hi + 1
    end

    -- Partially reduce term_0 and term_32 modulo M61() individually to not deal
    -- with a possible carry bit (thanks @https://github.com/WTFHCN for catching
    -- the bug with this). We do not need to completely reduce by an additional
    -- check for the range of the resulting term as this is done in the end in
    -- any case and the reduced sizes do not cause troubles with the available
    -- 64 bits.
    -- term_0 = (term_0 & M61()) + (term_0 >> 61);
    -- t0 = add64(t0hi % TWO29, t0lo, 0, floor(t0hi / TWO29))
    -- (floor(x / 2^k) of a whole x >= 0 is written (x - x % 2^k) / 2^k here
    -- and below: the same value, exactly, without a call)
    local h0 = t0hi % TWO29
    lo = t0lo + (t0hi - h0) / TWO29
    hi = h0 + 0
    if lo >= TWO32 then
        lo = lo - TWO32
        hi = hi + 1
    end
    if hi >= TWO32 then hi = hi - TWO32 end
    t0hi, t0lo = hi, lo
    -- term_0 += ((term_32 >> 29) + (term_32 << 32)) & M61();
    -- s = shr64(t32, 29), with pow2[29] = TWO29 and pow2[32 - 29] = 8
    local s0 = t32hi % TWO29
    local shi, slo = (t32hi - s0) / TWO29, (t32lo - t32lo % TWO29) / TWO29 + s0 * 8
    -- s = add64(s, t32lo, 0)
    lo = slo + 0
    hi = shi + t32lo
    if lo >= TWO32 then
        lo = lo - TWO32
        hi = hi + 1
    end
    if hi >= TWO32 then hi = hi - TWO32 end
    shi, slo = hi, lo
    -- t0 = add64(t0, shi % TWO29, slo)
    lo = t0lo + slo
    hi = t0hi + shi % TWO29
    if lo >= TWO32 then
        lo = lo - TWO32
        hi = hi + 1
    end
    if hi >= TWO32 then hi = hi - TWO32 end
    t0hi, t0lo = hi, lo

    -- The lower 61 bits of term_0 are now the lower 61 bits of the result that
    -- we need. Now extract the upper 61 of the result so that we can compute
    -- the result of the multiplication modulo M61()
    -- u64 ab61 = (term_64 << 3) | (term_0 >> 61);
    -- ab = shl64(t64, 3), with pow2[32 - 3] = TWO29 and pow2[3] = 8
    -- (the | is a +: the low 3 bits of ablo are zero and t0 >> 61 < 8)
    local t64lo0 = t64lo % TWO29
    local abhi, ablo = (t64hi % TWO29) * 8 + (t64lo - t64lo0) / TWO29, t64lo0 * 8
    local t0hi0 = t0hi % TWO29
    ablo = ablo + (t0hi - t0hi0) / TWO29

    -- finally take the result modulo M61 which is computed by exploiting
    -- that M61 is a mersenne prime, particularly, if a * b = q * 2^61 + r
    -- then a * b = (q + r) (mod 2^61 - 1)
    -- r = add64(t0hi % TWO29, t0lo, ab)
    local rlo = t0lo + ablo
    local rhi = t0hi0 + abhi
    if rlo >= TWO32 then
        rlo = rlo - TWO32
        rhi = rhi + 1
    end
    if rhi >= TWO32 then rhi = rhi - TWO32 end
    -- if not lt64(r, M61) then r = sub64(r, M61) end
    if not (rhi < M61_HI or (rhi == M61_HI and rlo < M61_LO)) then
        lo = rlo - M61_LO
        hi = rhi - M61_HI
        if lo < 0 then
            lo = lo + TWO32
            hi = hi - 1
        end
        if hi < 0 then hi = hi + TWO32 end
        rhi, rlo = hi, lo
    end
    return rhi, rlo
end
HighsHashHelpers.multiply_modM61 = multiply_modM61

-- e is a number (the exponent need to be greater than zero). As in HiGHS, the square comes before
-- the test of the lowest bit, so that this is a^e only for some e (for e = 5 it is a^6): it is
-- used as a hash, and must give what HiGHS gives.
local function modexp_M61(a_hi, a_lo, e)
    local rhi, rlo = a_hi, a_lo

    while e ~= 1 do
        -- square
        rhi, rlo = multiply_modM61(rhi, rlo, rhi, rlo)

        -- multiply with a if exponent is odd
        if e % 2 == 1 then rhi, rlo = multiply_modM61(rhi, rlo, a_hi, a_lo) end

        -- shift to next bit
        e = (e - e % 2) / 2
    end

    return rhi, rlo
end
HighsHashHelpers.modexp_M61 = modexp_M61

-- mersenne prime 2^31 - 1
local M31 = 0x7fffffff
function HighsHashHelpers.M31() return M31 end

-- compute a * b mod 2^31-1 (a, b and the result are numbers)
local function multiply_modM31(a, b)
    local hi, lo = mul32(a, b)
    -- result = (result >> 31) + (result & M31());
    local l = lo % TWO31
    local result = (hi * 2 + (lo - l) / TWO31) + l
    if result >= M31 then result = result - M31 end
    return result
end
HighsHashHelpers.multiply_modM31 = multiply_modM31

local function modexp_M31(a, e)
    -- the exponent need to be greater than zero
    local result = a

    while e ~= 1 do
        -- square
        result = multiply_modM31(result, result)

        -- multiply with a if exponent is odd
        if e % 2 == 1 then result = multiply_modM31(result, a) end

        -- shift to next bit
        e = (e - e % 2) / 2
    end

    return result
end
HighsHashHelpers.modexp_M31 = modexp_M31

-- template <HighsInt k> static u64 pair_hash(u32 a, u32 b): k is the first argument
local function pair_hash(k, a, b)
    local i = 2 * k
    local xlo = a + clo[i]
    local xhi = chi[i]
    if xlo >= TWO32 then
        xlo = xlo - TWO32
        xhi = xhi + 1
        if xhi >= TWO32 then xhi = xhi - TWO32 end
    end
    local ylo = b + clo[i + 1]
    local yhi = chi[i + 1]
    if ylo >= TWO32 then
        ylo = ylo - TWO32
        yhi = yhi + 1
        if yhi >= TWO32 then yhi = yhi - TWO32 end
    end
    -- mul64, written out
    local a0 = xlo % TWO16
    local a1 = (xlo - a0) / TWO16
    local b0 = ylo % TWO16
    local b1 = (ylo - b0) / TWO16
    local mid = a1 * b0 + a0 * b1
    local m0 = mid % TWO16
    local lo = a0 * b0 + m0 * TWO16
    local hi = a1 * b1 + (mid - m0) / TWO16
    if lo >= TWO32 then
        lo = lo - TWO32
        hi = hi + 1
    end
    -- mullo32(xhi, ylo) and mullo32(xlo, yhi), written out; the halves of
    -- ylo (b0, b1) and of xlo (a0, a1) are those computed above
    local c0 = xhi % TWO16
    local c1 = (xhi - c0) / TWO16
    local m1 = (c0 * b0 + ((c1 * b0 + c0 * b1) % TWO16) * TWO16) % TWO32
    local d0 = yhi % TWO16
    local d1 = (yhi - d0) / TWO16
    local m2 = (a0 * d0 + ((a1 * d0 + a0 * d1) % TWO16) * TWO16) % TWO32
    return (hi + m1 + m2) % TWO32, lo
end
HighsHashHelpers.pair_hash = pair_hash

-- hash += x; hash = (hash >> 61) + (hash & M61()); if (hash >= M61()) hash -= M61();
local function addAndReduceM61(hhi, hlo, xhi, xlo)
    hhi, hlo = add64(hhi, hlo, xhi, xlo)
    local h = hhi % TWO29
    hhi, hlo = add64(0, (hhi - h) / TWO29, h, hlo)
    if not lt64(hhi, hlo, M61_HI, M61_LO) then hhi, hlo = sub64(hhi, hlo, M61_HI, M61_LO) end
    return hhi, hlo
end

-- The power of the random constant that sparse_combine and
-- sparse_inverse_combine take for an index (c[index % 64] restricted to 61
-- bits, raised by modexp_M61 to (index >> 6) + 1) depends on the index alone.
-- For speed in Lua it is kept once computed, for the indices 0 ..
-- POWER_MEMO_CAP - 1 (a plain array each for hi and lo, at most 2 x 32768
-- numbers, filled as indices come); any other index is computed every time.
-- A solve hashes the same rows and columns over and over (97 to 99 % of the
-- calls on the planner models and the in-game benchmark's model).
local POWER_MEMO_CAP = 32768
local powerHi, powerLo = {}, {}
local function indexPower(index)
    -- (the NaN test is H.isnan's, made before the range test)
    if not (index ~= index or (index == 0 and index == 1)) and index >= 0 and index < POWER_MEMO_CAP
        and index % 1 == 0 then
        local thi = powerHi[index]
        if thi ~= nil then return thi, powerLo[index] end
        local i = index % 64
        local tlo
        thi, tlo = modexp_M61(chi[i] % TWO29, clo[i], (index - i) / 64 + 1)
        powerHi[index], powerLo[index] = thi, tlo
        return thi, tlo
    end
    local i = index % 64
    return modexp_M61(chi[i] % TWO29, clo[i], (index - index % 64) / 64 + 1)
end

-- static void sparse_combine(u64& hash, HighsInt index, u64 value): the hash
-- is passed in and returned as two numbers. Called without a value, it is the
-- overload that is not taking a value and saves one multiplication call
-- (useful for sparse hashing of bit vectors).
function HighsHashHelpers.sparse_combine(hash_hi, hash_lo, index, value_hi, value_lo)
    -- we take each value of the sparse hash as coefficient for a polynomial
    -- of the finite field modulo the mersenne prime 2^61-1 where the monomial
    -- for a sparse entry has the degree of its index. We evaluate the
    -- polynomial at a random constant. This allows to compute the hashes of
    -- sparse vectors independently of each others nonzero contribution and
    -- therefore allows to use the order of best access patterns for cache
    -- performance. E.g. we can compute a strong hash value for parallel row and
    -- column detection and only need to loop over the nonzeros once in
    -- arbitrary order. This comes at the expense of more expensive hash
    -- calculations as it would be more efficient to evaluate the polynomial
    -- with horners scheme, but allows for parallelization and arbitrary order.
    -- Since we have 64 random constants available, we slightly improve
    -- the scheme by using a lower degree polynomial with 64 variables
    -- which we evaluate at the random vector of 64.

    -- make sure that the constant has at most 61 bits, as otherwise the modulo
    -- algorithm for multiplication mod M61 might not work properly due to
    -- overflow
    -- i = index % 64; a = c[i] & M61; degree = static_cast<u64>(index) >> 6 + 1
    -- (index is not negative); t = modexp_M61(a, degree)
    local thi, tlo = indexPower(index)
    if value_hi ~= nil then
        -- make sure input value is never zero and at most 61bits are used
        -- value = ((value << 1) & M61()) | 1;
        local vhi, vlo = shl64(value_hi, value_lo, 1)
        vhi = vhi % TWO29
        vlo = vlo + 1 -- the low bit is zero after the shift
        thi, tlo = multiply_modM61(vhi, vlo, thi, tlo)
    end
    return addAndReduceM61(hash_hi, hash_lo, thi, tlo)
end

-- sparse_combine in two halves, for a caller that combines many values with
-- the same index: sparse_power(index) returns the power t (hi, lo) for the
-- index (kept, as above), sparse_combine_power(hash_hi, hash_lo, thi, tlo,
-- value_hi, value_lo) the rest of sparse_combine with that t. Together they
-- compute what sparse_combine(hash_hi, hash_lo, index, value_hi, value_lo)
-- computes, the same operations in the same order (value_hi nil: the
-- overload without a value).
HighsHashHelpers.sparse_power = indexPower

function HighsHashHelpers.sparse_combine_power(hash_hi, hash_lo, thi, tlo, value_hi, value_lo)
    if value_hi ~= nil then
        local vhi, vlo = shl64(value_hi, value_lo, 1)
        vhi = vhi % TWO29
        vlo = vlo + 1 -- the low bit is zero after the shift
        thi, tlo = multiply_modM61(vhi, vlo, thi, tlo)
    end
    return addAndReduceM61(hash_hi, hash_lo, thi, tlo)
end

function HighsHashHelpers.sparse_inverse_combine(hash_hi, hash_lo, index, value_hi, value_lo)
    -- same hash algorithm as sparse_combine(), but for updating a hash value to
    -- the state before it was changed with a call to sparse_combine(). This is
    -- easily possible as the hash value just uses finite field arithmetic. We
    -- can simply add the additive inverse of the previous hash value. This is a
    -- very useful routine for symmetry detection. During partition refinement
    -- the hashes do not need to be recomputed but can be updated with this
    -- procedure.
    -- t = modexp_M61(c[index % 64] & M61, (index >> 6) + 1), as in sparse_combine
    local thi, tlo = indexPower(index)
    if value_hi ~= nil then
        -- make sure input value is never zero and at most 61bits are used
        local vhi, vlo = shl64(value_hi, value_lo, 1)
        vhi = vhi % TWO29
        vlo = vlo + 1
        thi, tlo = multiply_modM61(vhi, vlo, thi, tlo)
    end
    -- add the additive inverse (M61() - hashvalue) instead of the hash value
    -- itself
    thi, tlo = sub64(M61_HI, M61_LO, thi, tlo)
    return addAndReduceM61(hash_hi, hash_lo, thi, tlo)
end

-- value = (pair_hash<0>(static_cast<u32>(value), value >> 32) >> 33) | 1;
local function value31(value_hi, value_lo)
    local hi = pair_hash(0, value_lo, value_hi)
    local v = (hi - hi % 2) / 2
    if v % 2 == 0 then v = v + 1 end
    return v
end

-- static void sparse_combine32(u32& hash, HighsInt index, u64 value): the
-- hash (a number) is passed in and returned
function HighsHashHelpers.sparse_combine32(hash, index, value_hi, value_lo)
    -- make sure input value is never zero and at most 31bits are used
    local value = value31(value_hi, value_lo)

    -- make sure that the constant has at most 31 bits, as otherwise the modulo
    -- algorithm for multiplication mod M31 might not work properly due to
    -- overflow
    local a = clo[index % 64] % TWO31
    local degree = (index - index % 64) / 64 + 1

    local result = hash
    result = result + multiply_modM31(value, modexp_M31(a, degree))
    local r = result % TWO31
    result = (result - r) / TWO31 + r
    if result >= M31 then result = result - M31 end
    return result
end

function HighsHashHelpers.sparse_inverse_combine32(hash, index, value_hi, value_lo)
    -- make sure input value is never zero and at most 31bits are used
    local value = value31(value_hi, value_lo)

    local a = clo[index % 64] % TWO31
    local degree = (index - index % 64) / 64 + 1
    -- add the additive inverse (M31() - hashvalue) instead of the hash value
    -- itself
    local result = hash
    result = result + M31 - multiply_modM31(value, modexp_M31(a, degree))
    local r = result % TWO31
    result = (result - r) / TWO31 + r
    if result >= M31 then result = result - M31 end
    return result
end

local FIB_HI, FIB_LO = 0x9e3779b9, 0x7f4a7c15
function HighsHashHelpers.fibonacci_muliplier() return FIB_HI, FIB_LO end

-- static u64 vector_hash(const T* vals, size_t numvals): the bytes are given
-- as numWords 32-bit words, words[0 .. numWords - 1] (numWords = numvals for a
-- vector of HighsInt, 2 * numvals for 8-byte elements, low word first).
local function vector_hash(words, numWords)
    -- std::array<u32, 2> pair{};
    local pair0, pair1 = 0, 0
    local hhi, hlo = 0, 0
    local k = 0

    local dataptr = 0
    local dataend = numWords

    while dataptr ~= dataend do
        -- numBytes = min(dataend - dataptr, 256), in words here
        local numWordsChunk = dataend - dataptr
        if numWordsChunk > 64 then numWordsChunk = 64 end
        local numPairs = (numWordsChunk + 1 - (numWordsChunk + 1) % 2) / 2
        -- the last pair has 8 bytes, or 4 if the number of words is odd
        local lastPairWords = numWordsChunk - (numPairs - 1) * 2
        local c0hi, c0lo, c1hi, c1lo = 0, 0, 0, 0

        if numPairs == 32 then
            if hhi ~= 0 or hlo ~= 0 then
                -- make sure hash is reduced mod M61() before multiplying with the
                -- next random constant. For vectors at most 240 bytes we never
                -- get here and only use the fast pair hashing scheme
                -- for vectors with 240 bytes to 256 bytes we do have the one
                -- additional check for hash != 0 above which will return false
                -- and only for longer vectors we ever reduce modulo M61
                if not lt64(hhi, hlo, M61_HI, M61_LO) then hhi, hlo = sub64(hhi, hlo, M61_HI, M61_LO) end
                local i = k % 64
                k = k + 1
                hhi, hlo = multiply_modM61(hhi, hlo, chi[i] % TWO29, clo[i])
            end
        end

        -- the switch with fall through: cases numPairs down to 1
        for N = numPairs, 1, -1 do
            -- HIGHS_VECHASH_CASE_N(N, B): memcpy of B bytes into pair, which keeps
            -- its second word from the pair before when only 4 bytes are copied
            pair0 = words[dataptr]
            if N > 1 or lastPairWords == 2 then
                pair1 = words[dataptr + 1]
                dataptr = dataptr + 2
            else
                dataptr = dataptr + 1
            end
            local phi, plo = pair_hash(32 - N, pair0, pair1)
            if N % 2 == 0 then
                c0hi, c0lo = add64(c0hi, c0lo, phi, plo)
            else
                c1hi, c1lo = add64(c1hi, c1lo, phi, plo)
            end
        end

        -- hash += (chunkhash[0] >> 3) ^ (chunkhash[1] >> 32);
        local shi, slo = shr64(c0hi, c0lo, 3)
        slo = bxor(slo, c1hi) % TWO32
        hhi, hlo = add64(hhi, hlo, shi, slo)
    end

    return mul64(hhi, hlo, FIB_HI, FIB_LO)
end
HighsHashHelpers.vector_hash = vector_hash

-- static u64 hash(const T& val) for a trivially copyable T of sizeof(T) <= 64,
-- given as its n = ceil(sizeof(T) / 4) 32-bit words w[0 .. n - 1]; a missing
-- word of the last pair is zero, as in the C++. Larger T go to vector_hash.
local function hash_words(w, n)
    if n <= 2 then
        local b0, b1 = w[0], n > 1 and w[1] or 0
        -- return pair_hash<1>(bytes[0], bytes[1]) ^ pair_hash<0>(bytes[0], bytes[1]) >> 32;
        local hi, lo = pair_hash(1, b0, b1)
        local hi0 = pair_hash(0, b0, b1)
        return hi, bxor(lo, hi0) % TWO32
    end
    if n > 16 then return vector_hash(w, n) end
    -- numPairs pairs: the first floor(numPairs / 2) are summed on the left of
    -- the xor, the others on its right, shifted down by 32
    local numPairs = (n + 1 - (n + 1) % 2) / 2
    local numLeft = (numPairs - numPairs % 2) / 2
    local lhi, llo = 0, 0
    local rhi, rlo = 0, 0
    for k = 0, numPairs - 1 do
        local b0 = w[2 * k]
        local b1 = 2 * k + 1 < n and w[2 * k + 1] or 0
        local phi, plo = pair_hash(k, b0, b1)
        if k < numLeft then
            lhi, llo = add64(lhi, llo, phi, plo)
        else
            rhi, rlo = add64(rhi, rlo, phi, plo)
        end
    end
    return mul64(lhi, bxor(llo, rhi) % TWO32, FIB_HI, FIB_LO)
end
HighsHashHelpers.hash_words = hash_words

-- hash of a 4-byte integer (HighsInt, int, uint32_t)
--
-- (For speed in Lua the two pair_hash calls are written out: pair_hash(k,
-- b0, 0) is pair_hash's body with b = 0, where y = c[2k + 1] + 0 has no carry
-- (clo < 2^32), so y and its 16-bit halves are the constants below, and
-- only the halves of x are computed. The operations are pair_hash's.)
local Y1LO, Y1HI = clo[3], chi[3] -- k = 1
local Y1B0 = Y1LO % TWO16
local Y1B1 = (Y1LO - Y1B0) / TWO16
local Y1D0 = Y1HI % TWO16
local Y1D1 = (Y1HI - Y1D0) / TWO16
local Y0LO, Y0HI = clo[1], chi[1] -- k = 0
local Y0B0 = Y0LO % TWO16
local Y0B1 = (Y0LO - Y0B0) / TWO16
local Y0D0 = Y0HI % TWO16
local Y0D1 = (Y0HI - Y0D0) / TWO16
local X1LO, X1HI, X0LO, X0HI = clo[2], chi[2], clo[0], chi[0]

local function hashIntOf(v) -- v = val % 2^32
    -- hi, lo = pair_hash(1, v, 0)
    local xlo = v + X1LO
    local xhi = X1HI
    if xlo >= TWO32 then
        xlo = xlo - TWO32
        xhi = xhi + 1
        if xhi >= TWO32 then xhi = xhi - TWO32 end
    end
    local a0 = xlo % TWO16
    local a1 = (xlo - a0) / TWO16
    local mid = a1 * Y1B0 + a0 * Y1B1
    local m0 = mid % TWO16
    local lo = a0 * Y1B0 + m0 * TWO16
    local hi = a1 * Y1B1 + (mid - m0) / TWO16
    if lo >= TWO32 then
        lo = lo - TWO32
        hi = hi + 1
    end
    local c0 = xhi % TWO16
    local c1 = (xhi - c0) / TWO16
    local m1 = (c0 * Y1B0 + ((c1 * Y1B0 + c0 * Y1B1) % TWO16) * TWO16) % TWO32
    local m2 = (a0 * Y1D0 + ((a1 * Y1D0 + a0 * Y1D1) % TWO16) * TWO16) % TWO32
    local hi1, lo1 = (hi + m1 + m2) % TWO32, lo
    -- hi0 = pair_hash(0, v, 0)
    xlo = v + X0LO
    xhi = X0HI
    if xlo >= TWO32 then
        xlo = xlo - TWO32
        xhi = xhi + 1
        if xhi >= TWO32 then xhi = xhi - TWO32 end
    end
    a0 = xlo % TWO16
    a1 = (xlo - a0) / TWO16
    mid = a1 * Y0B0 + a0 * Y0B1
    m0 = mid % TWO16
    lo = a0 * Y0B0 + m0 * TWO16
    hi = a1 * Y0B1 + (mid - m0) / TWO16
    if lo >= TWO32 then hi = hi + 1 end
    c0 = xhi % TWO16
    c1 = (xhi - c0) / TWO16
    m1 = (c0 * Y0B0 + ((c1 * Y0B0 + c0 * Y0B1) % TWO16) * TWO16) % TWO32
    m2 = (a0 * Y0D0 + ((a1 * Y0D0 + a0 * Y0D1) % TWO16) * TWO16) % TWO32
    local hi0 = (hi + m1 + m2) % TWO32
    return hi1, bxor(lo1, hi0) % TWO32
end

-- The hash of an integer key is kept once computed, for keys 0 ..
-- HASH_MEMO_CAP - 1 (after the C++'s conversion to 32 bits; a plain array
-- each for hi and lo, at most 2 x 32768 numbers): the keys of the hash trees
-- and tables are row, column and clique indices, hashed again on every
-- lookup (97 to 99 % of the calls repeat a key on the planner models and the
-- in-game benchmark's model). Any other key is hashed every time.
local HASH_MEMO_CAP = 32768
local hashHi, hashLo = {}, {}
local function hash_int(val)
    local v = val % TWO32
    -- (the NaN test is H.isnan's, made before the range test)
    if not (v ~= v or (v == 0 and v == 1)) and v < HASH_MEMO_CAP and v % 1 == 0 then
        local hi = hashHi[v]
        if hi ~= nil then return hi, hashLo[v] end
        local lo
        hi, lo = hashIntOf(v)
        hashHi[v], hashLo[v] = hi, lo
        return hi, lo
    end
    return hashIntOf(v)
end
HighsHashHelpers.hash_int = hash_int

-- hash of an 8-byte integer (uint64_t, int64_t) given as its two halves
local function hash_u64(val_hi, val_lo)
    local hi, lo = pair_hash(1, val_lo, val_hi)
    local hi0 = pair_hash(0, val_lo, val_hi)
    return hi, bxor(lo, hi0) % TWO32
end
HighsHashHelpers.hash_u64 = hash_u64

local pairWords = {}
local vecWords = {}

-- static u64 hash(const T& val): see the top of the file for the key types
function HighsHashHelpers.hash(val)
    if type(val) == "number" then return hash_int(val) end
    local n = val.n
    if n ~= nil then
        -- template <typename T> static u64 hash(const std::vector<T>& val)
        for i = 0, n - 1 do vecWords[i] = val[i] % TWO32 end
        return vector_hash(vecWords, n)
    end
    pairWords[0] = val.first % TWO32
    pairWords[1] = val.second % TWO32
    return hash_words(pairWords, 2)
end

local hash = HighsHashHelpers.hash

-- static bool equal(const T& a, const T& b), for the same key types
function HighsHashHelpers.equal(a, b)
    if type(a) ~= "table" then return a == b end
    local n = a.n
    if n ~= nil then
        if n ~= b.n then return false end
        for i = 0, n - 1 do
            if a[i] ~= b[i] then return false end
        end
        return true
    end
    return a.first == b.first and a.second == b.second
end

local equal = HighsHashHelpers.equal

function HighsHashHelpers.golden_ratio_reciprocal() return 0.61803398874989484 end

-- static u32 double_hash_code(double val)
function HighsHashHelpers.double_hash_code(val)
    -- we multiply by some irrational number, so that the buckets in which we
    -- put the real numbers do not break on a power of two pattern. E.g.
    -- consider the use case for detecting parallel rows when we have two
    -- parallel rows scaled to have their largest coefficient 1.0 and another
    -- coefficient which is 0.5
    -- +- epsilon. Clearly we want to detect those rows as parallel and give
    -- them the same hash value for small enough epsilon. The exponent,
    -- however will switch to -2 for the value just below 0.5 and the hashcodes
    -- will differ. when multiplying with the reciprocal of the golden ratio the
    -- exact 0.5 will yield 0.30901699437494742 and 0.5 - 1e-9 will yield
    -- 0.3090169937569134 which has the same exponent and matches in the most
    -- significant bits. Hence it yields the same hashcode. Obviously there will
    -- now be different values which exhibit the same pattern as the 0.5 case,
    -- but they do not have a small denominator like 1/2 in their rational
    -- representation but are power of two multiples of the golden ratio and
    -- therefore irrational, which we do not expect in non-artificial input
    -- data.
    -- A NaN or infinite value (a NaN in the model): glibc's frexp gives
    -- exponent 0 and the cast of the non-finite mantissa is undefined in C++
    -- (0 on x86-64), so the code is 0; without this the bit operations below
    -- would be given a NaN.
    if not H.isfinite(val) then return 0 end
    local hashbits, exponent = math.frexp(val * 0.61803398874989484)

    -- some extra casts to be more verbose about what is happening.
    -- We want the exponent to use only 16bits so that the remaining 16 bits
    -- are used for the most significant bits of the mantissa and the sign bit.
    -- (u32)(u16)(i16)exponent
    local hashvalue = exponent % TWO16
    -- (u32)(u16)(i16)std::ldexp(hashbits, 15): the cast truncates towards zero
    local mantissa = math.ldexp(hashbits, 15)
    if mantissa >= 0 then
        mantissa = floor(mantissa)
    else
        mantissa = -floor(-mantissa)
    end
    hashvalue = hashvalue * TWO16 + mantissa % TWO16

    return hashvalue
end

-- struct HighsHasher, HighsVectorHasher, HighsVectorEqual: function objects in
-- the C++, plain functions here
H.HighsHasher = hash
H.HighsVectorHasher = hash
H.HighsVectorEqual = equal

--------------------------------------------------------------------------
-- HighsHashTableEntry
--------------------------------------------------------------------------
-- template <typename K, typename V = void> struct HighsHashTableEntry: with
-- V = void there is only the key, and value() is the key.
local HighsHashTableEntry = {}
HighsHashTableEntry.__index = HighsHashTableEntry
H.HighsHashTableEntry = HighsHashTableEntry

function HighsHashTableEntry.new(key, value) return setmetatable({ key_ = key, value_ = value }, HighsHashTableEntry) end

function HighsHashTableEntry:key() return self.key_ end

function HighsHashTableEntry:value()
    local value = self.value_
    if value == nil then return self.key_ end
    return value
end

-- The copy constructor of the entry: the key is shared (keys are not changed), a value that is
-- a table (a struct or a vector) is copied field by field, as the C++ copies the value.
function HighsHashTableEntry:copy()
    local value = self.value_
    if type(value) == "table" then
        local copy = {}
        for k, v in pairs(value) do copy[k] = v end
        value = setmetatable(copy, getmetatable(value))
    end
    return setmetatable({ key_ = self.key_, value_ = value }, HighsHashTableEntry)
end

-- forward(f): f(key) for an entry without value, f(key, value) for one with
-- (the entry itself is passed last, for a function that assigns the value)
function HighsHashTableEntry:forward(f) return f(self.key_, self.value_, self) end

--------------------------------------------------------------------------
-- HighsHashTable
--------------------------------------------------------------------------
-- template <typename K, typename V = void> class HighsHashTable: robin hood
-- hashing with the same slots and the same order of iteration as in HiGHS.
--
--   HighsHashTable.new()                         HighsHashTable<K, V>()
--   HighsHashTable.new(minCapacity)              HighsHashTable<K, V>(minCapacity)
--   HighsHashTable.new(minCapacity, { hash = f, equal = g, default = v })
--       f(key) returns hi, lo; g(a, b) returns a boolean; v is the value of an
--       entry made without one (V() in C++: 0 for a table of integers), or a
--       function that returns a fresh one (for a vector or a struct).
--   table:insert(key [, value])    returns false if the key is there
--   table:find(key)                the entry or nil       (a pointer to the value in C++)
--   table:index(key)               operator[]: the entry, made if it is not there; assign entry.value_
--   table:erase(key), table:clear(), table:size(), table:copy()
--   for entry in table:iter() do   the range-for: entries in the order of the slots
local HighsHashTable = {}
HighsHashTable.__index = HighsHashTable
H.HighsHashTable = HighsHashTable

local kMaxDistance = 127

local function makeEmptyTable(self, capacity)
    self.tableSizeMask = capacity - 1
    self.numHashShift = 64 - log2i(capacity)
    self.numElements = 0

    -- metadata is zero where a slot is free, entries[i] is nil there
    -- (made by vecNew, which sizes the table once, and without its n: the
    -- same entries as a loop setting metadata[i] = 0 for i = 0 .. capacity - 1)
    local metadata = vecNew(capacity, 0)
    metadata.n = nil
    self.metadata = metadata
    self.entries = {}
end

function HighsHashTable.new(minCapacity, functions)
    local self = setmetatable({ hash_ = hash, equal_ = equal }, HighsHashTable)
    if functions then
        self.hash_ = functions.hash or hash
        self.equal_ = functions.equal or equal
        self.default_ = functions.default
    end
    if minCapacity == nil then
        makeEmptyTable(self, 128)
    else
        -- u64{1} << (u64)std::ceil(std::log2(std::max(128.0, 8 * static_cast<double>(minCapacity) / 7)))
        local wanted = math.max(128.0, 8 * minCapacity / 7)
        local initCapacity = 128
        while initCapacity < wanted do initCapacity = initCapacity * 2 end
        makeEmptyTable(self, initCapacity)
    end
    return self
end

-- the copy constructor
function HighsHashTable:copy()
    local other = setmetatable({
        hash_ = self.hash_,
        equal_ = self.equal_,
        default_ = self.default_,
        tableSizeMask = self.tableSizeMask,
        numHashShift = self.numHashShift,
        numElements = self.numElements,
    }, HighsHashTable)
    local metadata, entries = {}, {}
    for i = 0, self.tableSizeMask do
        metadata[i] = self.metadata[i]
        local entry = self.entries[i]
        if entry ~= nil then entries[i] = entry:copy() end
    end
    other.metadata = metadata
    other.entries = entries
    return other
end

local function newValue(self)
    local default = self.default_
    if type(default) == "function" then return default() end
    return default
end

-- bool findPosition(const KeyType& key, u8& meta, u64& startPos, u64& maxPos, u64& pos) const:
-- returns found, meta, startPos, maxPos, pos
local function findPosition(self, key)
    local hhi, hlo = self.hash_(key)
    -- startPos = hash >> numHashShift (at most 2^53 slots)
    local shift = self.numHashShift
    local startPos
    if shift >= 32 then
        local p = pow2[shift - 32]
        startPos = (hhi - hhi % p) / p
    else
        local p = pow2[shift]
        startPos = hhi * pow2[32 - shift] + (hlo - hlo % p) / p
    end
    local tableSizeMask = self.tableSizeMask
    local capacity = tableSizeMask + 1
    local maxPos = (startPos + kMaxDistance) % capacity
    -- u8 toMetadata(u64 hash) const { return (hash >> numHashShift) | 0x80u; }
    local meta = startPos % 128 + 128

    local metadata = self.metadata
    local entryArray = self.entries
    local equal_ = self.equal_
    local pos = startPos
    repeat
        local m = metadata[pos]
        if m < 128 then return false, meta, startPos, maxPos, pos end
        if m == meta and equal_(key, entryArray[pos].key_) then return true, meta, startPos, maxPos, pos end

        local currentDistance = (pos - startPos) % capacity
        -- distanceFromIdealSlot(pos) is ((pos - metadata[pos])) & 0x7f
        if currentDistance > (pos - m) % 128 then return false, meta, startPos, maxPos, pos end

        pos = (pos + 1) % capacity
    until pos == maxPos

    return false, meta, startPos, maxPos, pos
end

local insertEntry

local function growTable(self)
    local oldEntries = self.entries
    local oldMetadata = self.metadata
    local oldCapactiy = self.tableSizeMask + 1

    makeEmptyTable(self, 2 * oldCapactiy)

    for i = 0, oldCapactiy - 1 do
        if oldMetadata[i] >= 128 then insertEntry(self, oldEntries[i]) end
    end
end

local function shrinkTable(self)
    local oldEntries = self.entries
    local oldMetadata = self.metadata
    local oldCapactiy = self.tableSizeMask + 1

    makeEmptyTable(self, oldCapactiy / 2)

    for i = 0, oldCapactiy - 1 do
        if oldMetadata[i] >= 128 then insertEntry(self, oldEntries[i]) end
    end
end

-- template <typename... Args> bool insert(Args&&... args), with the entry made
insertEntry = function(self, entry)
    local found, meta, startPos, maxPos, pos = findPosition(self, entry.key_)
    if found then return false end

    local capacity = self.tableSizeMask + 1
    if self.numElements == (capacity * 7 - capacity * 7 % 8) / 8 or pos == maxPos then
        growTable(self)
        return insertEntry(self, entry)
    end

    local entryArray = self.entries
    local metadata = self.metadata
    self.numElements = self.numElements + 1

    repeat
        local m = metadata[pos]
        if m < 128 then
            metadata[pos] = meta
            entryArray[pos] = entry
            return true
        end

        local currentDistance = (pos - startPos) % capacity
        local distanceOfCurrentOccupant = (pos - m) % 128
        if currentDistance > distanceOfCurrentOccupant then
            -- steal the position
            entry, entryArray[pos] = entryArray[pos], entry
            meta, metadata[pos] = m, meta

            startPos = (pos - distanceOfCurrentOccupant) % capacity
            maxPos = (startPos + kMaxDistance) % capacity
        end
        pos = (pos + 1) % capacity
    until pos == maxPos

    growTable(self)
    insertEntry(self, entry)
    return true
end

function HighsHashTable:insert(key, value)
    if value == nil then value = newValue(self) end
    return insertEntry(self, HighsHashTableEntry.new(key, value))
end

function HighsHashTable:clear()
    if self.numElements ~= 0 then
        -- the C++ keeps the arrays if the capacity is 128: the same state either way
        makeEmptyTable(self, 128)
    end
end

function HighsHashTable:find(key)
    local found, _, _, _, pos = findPosition(self, key)
    if found then return self.entries[pos] end

    return nil
end

-- ValueType& operator[](const KeyType& key): returns the entry
function HighsHashTable:index(key)
    local found, meta, startPos, maxPos, pos = findPosition(self, key)
    if found then return self.entries[pos] end

    local capacity = self.tableSizeMask + 1
    if self.numElements == (capacity * 7 - capacity * 7 % 8) / 8 or pos == maxPos then
        growTable(self)
        return self:index(key)
    end

    local entryArray = self.entries
    local metadata = self.metadata
    local entry = HighsHashTableEntry.new(key, newValue(self))
    -- the C++ returns the value at the slot where the new entry lands: that entry here
    local inserted = entry
    self.numElements = self.numElements + 1

    repeat
        local m = metadata[pos]
        if m < 128 then
            metadata[pos] = meta
            entryArray[pos] = entry
            return inserted
        end

        local currentDistance = (pos - startPos) % capacity
        local distanceOfCurrentOccupant = (pos - m) % 128
        if currentDistance > distanceOfCurrentOccupant then
            -- steal the position
            entry, entryArray[pos] = entryArray[pos], entry
            meta, metadata[pos] = m, meta

            startPos = (pos - distanceOfCurrentOccupant) % capacity
            maxPos = (startPos + kMaxDistance) % capacity
        end
        pos = (pos + 1) % capacity
    until pos == maxPos

    growTable(self)
    insertEntry(self, entry)
    return self:index(key)
end

function HighsHashTable:erase(key)
    local found, _, _, _, pos = findPosition(self, key)
    if not found then return false end
    -- delete element at position pos
    local entryArray = self.entries
    local metadata = self.metadata
    entryArray[pos] = nil
    metadata[pos] = 0

    -- retain at least a quarter of slots occupied, otherwise shrink the table
    -- if its not at its minimum size already
    self.numElements = self.numElements - 1
    local capacity = self.tableSizeMask + 1
    if capacity ~= 128 and self.numElements < capacity / 4 then
        shrinkTable(self)
        return true
    end

    -- shift elements after pos backwards
    while true do
        local shift = (pos + 1) % capacity
        local m = metadata[shift]
        if m < 128 then return true end

        local dist = (shift - m) % 128
        if dist == 0 then return true end

        entryArray[pos] = entryArray[shift]
        entryArray[shift] = nil
        metadata[pos] = m
        metadata[shift] = 0
        pos = shift
    end
end

function HighsHashTable:size() return self.numElements end

-- begin() .. end(): the entries in the order of the slots
function HighsHashTable:iter()
    local metadata = self.metadata
    local entries = self.entries
    local capacity = self.tableSizeMask + 1
    local pos = -1
    return function()
        pos = pos + 1
        while pos < capacity do
            if metadata[pos] >= 128 then return entries[pos] end
            pos = pos + 1
        end
        return nil
    end
end
