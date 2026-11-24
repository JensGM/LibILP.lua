-- NOT FROM HiGHS. Checks written for the port of package 1 (utilities and LP data), for what the
-- HiGHS tests of this package do not reach directly: the 64-bit arithmetic under the hash functions,
-- HighsHashTable, the deep levels of HighsHashTree, HighsRandom, HighsUtils, HighsMatrixUtils,
-- HighsSparseMatrix, HighsLp, HighsHessian and HighsModel. Results are compared with values worked
-- out by hand or with a dense reference computed in the test.
--
-- The expected hash values and random sequences marked "reference" were computed with an independent
-- implementation of the formulas of HighsHash.h and HighsRandom.h in exact (arbitrary precision)
-- integer arithmetic. They were not produced by running HiGHS.
local H = dofile("tests/load.lua")("lp_data/HConst", "lp_data/HighsStatus", "lp_data/HStruct", "util/HighsCDouble",
    "util/HighsHash", "util/HighsHashTree", "util/HighsRandom", "util/HighsIntegers", "util/HighsSort", "util/HSet",
    "util/HighsRbTree", "util/HighsUtils", "util/HighsMatrixUtils", "util/HighsSparseMatrix", "lp_data/HighsLp",
    "model/HighsHessian", "model/HighsModel")

local vec, vecNew, vecCopy, vecEqual, vecPush = H.vec, H.vecNew, H.vecCopy, H.vecEqual, H.vecPush
local HighsStatus, MatrixFormat = H.HighsStatus, H.MatrixFormat
local HighsSparseMatrix = H.HighsSparseMatrix
local kHighsInf = H.kHighsInf

--------------------------------------------------------------------------
-- helpers
--------------------------------------------------------------------------
local function hex(hi, lo) return ("%08x %08x"):format(hi, lo) end

-- a dense num_row x num_col matrix d[i][j] (zero-based) with about `density` of its entries nonzero
local function randomDense(random, num_row, num_col, density)
    local d = {}
    for i = 0, num_row - 1 do
        d[i] = {}
        for j = 0, num_col - 1 do
            if random:fraction() < density then
                d[i][j] = random:integer(-9, 10)
                if d[i][j] == 0 then d[i][j] = 0.5 end
            else
                d[i][j] = 0
            end
        end
    end
    return d
end

-- the column-wise HighsSparseMatrix of a dense matrix (rows in increasing order in each column)
local function fromDense(d, num_row, num_col)
    local m = HighsSparseMatrix.new()
    m.num_row_, m.num_col_ = num_row, num_col
    m.format_ = MatrixFormat.kColwise
    for j = 0, num_col - 1 do
        for i = 0, num_row - 1 do
            if d[i][j] ~= 0 then
                vecPush(m.index_, i)
                vecPush(m.value_, d[i][j])
            end
        end
        vecPush(m.start_, m.index_.n)
    end
    return m
end

-- the dense matrix of a HighsSparseMatrix in any format
local function toDense(m)
    local d = {}
    for i = 0, m.num_row_ - 1 do
        d[i] = {}
        for j = 0, m.num_col_ - 1 do d[i][j] = 0 end
    end
    if m:isColwise() then
        for j = 0, m.num_col_ - 1 do
            for k = m.start_[j], m.start_[j + 1] - 1 do d[m.index_[k]][j] = d[m.index_[k]][j] + m.value_[k] end
        end
    else
        for i = 0, m.num_row_ - 1 do
            for k = m.start_[i], m.start_[i + 1] - 1 do d[i][m.index_[k]] = d[i][m.index_[k]] + m.value_[k] end
        end
    end
    return d
end

local function denseEqual(a, b, num_row, num_col, tolerance)
    for i = 0, num_row - 1 do
        for j = 0, num_col - 1 do
            if math.abs(a[i][j] - b[i][j]) > (tolerance or 0) then return false end
        end
    end
    return true
end

local function matrixIs(m, d, num_row, num_col, tolerance)
    if m.num_row_ ~= num_row or m.num_col_ ~= num_col then return false end
    if m.start_.n ~= m:numVec() + 1 then return false end
    if m.index_.n ~= m:numNz() or m.value_.n ~= m:numNz() then return false end
    return denseEqual(toDense(m), d, num_row, num_col, tolerance)
end

local function randomVector(random, n)
    local v = vecNew(n, 0)
    for i = 0, n - 1 do v[i] = random:real(-3, 3) end
    return v
end

local function close(a, b, tolerance) return math.abs(a - b) <= (tolerance or 1e-12) * math.max(1, math.abs(b)) end

-- A hand-made table with the fields of HVector (util/HVectorBase.h), holding the dense vector `values`
local function handMadeHVector(size, values)
    local v = { size = size, count = 0, index = vecNew(size, 0), array = vecNew(size, 0), packFlag = false }
    if values then
        for i = 0, size - 1 do
            if values[i] ~= 0 then
                v.array[i] = values[i]
                v.index[v.count] = i
                v.count = v.count + 1
            end
        end
    end
    -- HVectorBase<Real>::tight(), for count >= 0
    function v.tight(self)
        local totalCount = 0
        for i = 0, self.count - 1 do
            local my_index = self.index[i]
            if math.abs(self.array[my_index]) >= H.kHighsTiny then
                self.index[totalCount] = my_index
                totalCount = totalCount + 1
            else
                self.array[my_index] = 0
            end
        end
        self.count = totalCount
    end
    return v
end

-- the dense vector an HVector-like table stands for, checking that its index lists its nonzeros
local function hvectorDense(v)
    local dense, listed = {}, {}
    for i = 0, v.size - 1 do dense[i] = 0 end
    for k = 0, v.count - 1 do
        local i = v.index[k]
        REQUIRE(not listed[i])
        listed[i] = true
        dense[i] = v.array[i]
    end
    for i = 0, v.size - 1 do
        if not listed[i] then REQUIRE(math.abs(v.array[i]) < 1e-13) end
    end
    return dense
end

--------------------------------------------------------------------------
-- HConst, HighsStatus, HStruct
--------------------------------------------------------------------------
TEST_CASE("package1: constants, enums and structs have the values of HiGHS", "[package1]", function()
    REQUIRE(H.kHighsInf == math.huge)
    REQUIRE(H.kHighsIInf == 2147483647)
    REQUIRE(H.kHighsTiny == 1e-14)
    REQUIRE(H.kHighsZero == 1e-50)
    REQUIRE(H.kHighsMacheps == 2 ^ -52)
    REQUIRE(H.HighsStatus.kError == -1 and H.HighsStatus.kOk == 0 and H.HighsStatus.kWarning == 1)
    REQUIRE(H.ObjSense.kMinimize == 1 and H.ObjSense.kMaximize == -1)
    REQUIRE(H.MatrixFormat.kColwise == 1 and H.MatrixFormat.kRowwise == 2 and H.MatrixFormat.kRowwisePartitioned == 3)
    REQUIRE(H.HessianFormat.kTriangular == 1 and H.HessianFormat.kSquare == 2)
    REQUIRE(H.HighsVarType.kContinuous == 0 and H.HighsVarType.kInteger == 1 and H.HighsVarType.kSemiContinuous == 2)
    REQUIRE(H.HighsVarType.kSemiInteger == 3 and H.HighsVarType.kImplicitInteger == 4)
    REQUIRE(H.HighsModelStatus.kNotset == 0 and H.HighsModelStatus.kOptimal == 7)
    REQUIRE(H.HighsModelStatus.kInfeasible == 8 and H.HighsModelStatus.kUnbounded == 10)
    REQUIRE(H.HighsModelStatus.kTimeLimit == 13 and H.HighsModelStatus.kHighsInterrupt == 19)
    REQUIRE(H.HighsModelStatus.kMax == H.HighsModelStatus.kHighsInterrupt)
    REQUIRE(H.HighsBasisStatus.kLower == 0 and H.HighsBasisStatus.kBasic == 1 and H.HighsBasisStatus.kNonbasic == 4)
    REQUIRE(H.HighsPresolveStatus.kNotPresolved == -1 and H.HighsPresolveStatus.kReduced == 3)
    REQUIRE(H.HighsPresolveStatus.kMatrixValueError == 11)
    REQUIRE(H.HighsDebugStatus.kNotChecked == -1 and H.HighsDebugStatus.kLogicalError == 6)
    -- the enumerators of a plain enum are fields of H and of the table of the enum
    REQUIRE(H.kSimplexScaleStrategyOff == 0 and H.SimplexScaleStrategy.kSimplexScaleStrategyMaxValue == 4)
    REQUIRE(H.kHighsOptionOff == -1 and H.kHighsOptionOn == 1)
    REQUIRE(H.kSolutionStatusFeasible == 2 and H.kBasisValidityValid == 1)
    REQUIRE(H.kPresolveRuleCount == 24 and H.kPresolveRuleWeaklyDominatedCol == 23)
    REQUIRE(H.kCallbackMipInterrupt == 6 and H.kNumCallbackType == 12)
    REQUIRE(H.kIisStrategyMax == 31 and H.kSubSolverSubMip == 14 and H.kToSubSolver == 15)
    REQUIRE(H.kHessianOracleCallTypeEntry == 0 and H.kHessianOracleCallTypeProduct == 2)
    REQUIRE(H.kPivotMarkowitz == 4 and H.kNoLink == -1)

    REQUIRE(H.highsStatusToString(HighsStatus.kWarning) == "Warning")
    REQUIRE(H.worseStatus(HighsStatus.kOk, HighsStatus.kWarning) == HighsStatus.kWarning)
    REQUIRE(H.worseStatus(HighsStatus.kError, HighsStatus.kWarning) == HighsStatus.kError)
    REQUIRE(H.worseStatus(HighsStatus.kOk, HighsStatus.kOk) == HighsStatus.kOk)
    REQUIRE(H.interpretCallStatus(nil, HighsStatus.kWarning, HighsStatus.kOk, "x") == HighsStatus.kWarning)

    local basis = H.HighsBasis.new()
    REQUIRE(basis.valid == false and basis.alien == true and basis.useful == false and basis.was_alien == true)
    REQUIRE(basis.debug_id == -1 and basis.debug_origin_name == "None" and basis.col_status.n == 0)
    local solution = H.HighsSolution.new()
    REQUIRE(solution.value_valid == false and solution.dual_valid == false and solution.row_dual.n == 0)
    local objective = H.HighsLinearObjective.new()
    REQUIRE(objective.abs_tolerance == -1 and objective.rel_tolerance == -1 and objective.priority == 0)
    REQUIRE(H.HessianOracle.new().multiplier_ == 1.0)
    -- two structs do not share their vectors
    REQUIRE(H.HighsSolution.new().col_value ~= solution.col_value)
end)

--------------------------------------------------------------------------
-- 64-bit arithmetic and the hash functions
--------------------------------------------------------------------------
TEST_CASE("package1: u64 arithmetic on two 32-bit halves is exact", "[package1]", function()
    local u64 = H.u64
    local F = 0xffffffff
    -- (2^64 - 1)^2 = 1 mod 2^64
    REQUIRE(hex(u64.mul(F, F, F, F)) == "00000000 00000001")
    -- 0x123456789abcdef0 * 0x0fedcba987654321 mod 2^64, by hand in exact arithmetic
    REQUIRE(hex(u64.mul(0x12345678, 0x9abcdef0, 0x0fedcba9, 0x87654321)) == "2236d88f e5618cf0")
    REQUIRE(hex(u64.mul32(F, F)) == "fffffffe 00000001")
    -- the low 32 bits of 0x89abcdef * 0x76543210 = 0x3fa2a4d4e5e0a4f0 (not exact as a double product)
    REQUIRE(u64.mullo32(0x89abcdef, 0x76543210) == 0xe5618cf0)
    REQUIRE(hex(u64.add(F, F, 0, 1)) == "00000000 00000000")
    REQUIRE(hex(u64.add(0, F, 0, 1)) == "00000001 00000000")
    REQUIRE(hex(u64.sub(0, 0, 0, 1)) == "ffffffff ffffffff")
    REQUIRE(hex(u64.sub(1, 0, 0, 1)) == "00000000 ffffffff")
    REQUIRE(hex(u64.shr(0x12345678, 0x9abcdef0, 4)) == "01234567 89abcdef")
    REQUIRE(hex(u64.shr(0x12345678, 0x9abcdef0, 36)) == "00000000 01234567")
    REQUIRE(hex(u64.shr(0x12345678, 0x9abcdef0, 0)) == "12345678 9abcdef0")
    REQUIRE(hex(u64.shr(0x12345678, 0x9abcdef0, 63)) == "00000000 00000000")
    REQUIRE(hex(u64.shl(0x12345678, 0x9abcdef0, 4)) == "23456789 abcdef00")
    REQUIRE(hex(u64.shl(0x12345678, 0x9abcdef0, 36)) == "abcdef00 00000000")
    REQUIRE(hex(u64.shl(0, 1, 63)) == "80000000 00000000")
    REQUIRE(hex(u64.bxor(F, 0x0f0f0f0f, 0xf0f0f0f0, F)) == "0f0f0f0f f0f0f0f0")
    REQUIRE(hex(u64.band(F, 0x0f0f0f0f, 0xf0f0f0f0, F)) == "f0f0f0f0 0f0f0f0f")
    REQUIRE(hex(u64.bor(0x80000000, 0, 0, 0x80000001)) == "80000000 80000001")
    REQUIRE(u64.lt(1, 0, 1, 1) and not u64.lt(1, 1, 1, 1) and u64.lt(0, F, 1, 0))
    REQUIRE(hex(u64.fromNumber(2 ^ 40 + 5)) == "00000100 00000005")
    REQUIRE(u64.toNumber(0x100, 5) == 2 ^ 40 + 5)
    REQUIRE(u64.toU32(-1) == F and u64.toU32(-12345) == 4294954951)

    -- against a schoolbook product in 16-bit limbs kept as separate numbers
    local random = H.HighsRandom.new(7)
    for _ = 1, 2000 do
        local a = { random:integer(65536), random:integer(65536), random:integer(65536), random:integer(65536) }
        local b = { random:integer(65536), random:integer(65536), random:integer(65536), random:integer(65536) }
        local limbs = { 0, 0, 0, 0 }
        for i = 1, 4 do
            local carry = 0
            for j = 1, 4 - i + 1 do
                local t = limbs[i + j - 1] + a[i] * b[j] + carry
                limbs[i + j - 1] = t % 65536
                carry = math.floor(t / 65536)
            end
        end
        local hi, lo = u64.mul(a[4] * 65536 + a[3], a[2] * 65536 + a[1], b[4] * 65536 + b[3], b[2] * 65536 + b[1])
        REQUIRE(hi == limbs[4] * 65536 + limbs[3])
        REQUIRE(lo == limbs[2] * 65536 + limbs[1])
    end
end)

TEST_CASE("package1: hash functions give the reference values", "[package1]", function()
    local HH, u64 = H.HighsHashHelpers, H.u64
    -- reference (see the head of the file)
    REQUIRE(hex(HH.hash(0)) == "1da24fc6 f339f4fd")
    REQUIRE(hex(HH.hash(1)) == "a7ba885c 433a3263")
    REQUIRE(hex(HH.hash(57501)) == "00003490 4286d4a2")
    REQUIRE(hex(HH.hash(-1)) == "82362c66 7d21df7b")
    REQUIRE(hex(HH.hash(-12345)) == "c24daeda 3c74ba9e")
    REQUIRE(hex(HH.hash(2147483647)) == "8ae021cb 6f33bef1")
    REQUIRE(hex(HH.hash_u64(0x12345678, 0x9abcdef0)) == "02b8371c af292b44")
    REQUIRE(hex(HH.hash({ first = 7, second = -3 })) == "ba23f6bf 46f5c3ca")
    REQUIRE(hex(HH.hash_words({ [0] = 5, 9, 77 }, 3)) == "c82487b4 834685c3")
    local expectedWords = { [1] = "fcf48496 3d11fe75", [2] = "b043d87b c14752d8", [3] = "fce4004b 78abde96",
        [4] = "324d46c8 63071801", [5] = "5a2be438 28e2ea79", [8] = "cdb611c1 6e7ce76c", [9] = "63b38fbb f6f558a2",
        [10] = "8e84ded1 f9b4cbcf", [15] = "8a504682 fc9d6bd3", [16] = "9034477c b709b05b" }
    for n, expected in pairs(expectedWords) do
        local w = {}
        for i = 0, n - 1 do w[i] = (1000003 * (i + 1) + 17) % 2 ^ 32 end
        REQUIRE(hex(HH.hash_words(w, n)) == expected, "hash_words " .. n)
    end
    local expectedVector = { [0] = "00000000 00000000", [1] = "04c4f281 58560f43", [2] = "10784c2e 85c7b973",
        [3] = "165bf1aa 46cb5c2b", [7] = "acfd6e1f 60ce33de", [60] = "1aad052c 95959999", [63] = "04b7aa76 e6a766dc",
        [64] = "64300038 6c39ff6f", [65] = "a18ab988 4797fd28", [128] = "b12025b9 413db497",
        [129] = "bc724da0 13710f74", [200] = "79fe3049 8b59f5aa", [1000] = "6d8f843a 6fd490f6" }
    for n, expected in pairs(expectedVector) do
        local v = vec()
        for i = 0, n - 1 do vecPush(v, (i * 7919) % 1009 - 300) end
        REQUIRE(hex(HH.hash(v)) == expected, "vector_hash " .. n)
    end

    -- sparse_combine and its inverse
    local FIBH, FIBL = HH.fibonacci_muliplier()
    local function value(i)
        local hi, lo = u64.mul(0, i, FIBH, FIBL)
        return u64.add(hi, lo, 0, 3)
    end
    local hh, hl = 0, 0
    local expected = { "1a026c27 c05f1538", "172d41f1 c36890b7", "05f09132 04cae581", "0a7a80db e13b7295",
        "13740ba9 1890fc2f", "06dc52eb 17563a78" }
    local indices = { 0, 5, 63, 64, 1000, 123456 }
    local before = {}
    for k, i in ipairs(indices) do
        before[k] = { hh, hl }
        hh, hl = HH.sparse_combine(hh, hl, i, value(i))
        REQUIRE(hex(hh, hl) == expected[k])
    end
    -- the inverse takes the last one out again
    REQUIRE(hex(HH.sparse_inverse_combine(hh, hl, 123456, value(123456))) == hex(before[6][1], before[6][2]))
    local nh, nl = HH.sparse_combine(hh, hl, 64)
    REQUIRE(hex(nh, nl) ~= hex(hh, hl))
    REQUIRE(hex(HH.sparse_inverse_combine(nh, nl, 64)) == hex(hh, hl))
    local h32 = 0
    local expected32 = { 200433560, 1868308082, 411214673, 966263052, 1056096209, 1004862119 }
    local before32
    for k, i in ipairs(indices) do
        before32 = h32
        h32 = HH.sparse_combine32(h32, i, value(i))
        REQUIRE(h32 == expected32[k])
    end
    REQUIRE(HH.sparse_inverse_combine32(h32, 123456, value(123456)) == before32)
    REQUIRE(hex(HH.multiply_modM61(0x12345678 % 0x20000000, 0x90abcdef, 0x0fedcba9, 0x87654321)) == "0b46a895 4c120470")
    REQUIRE(hex(HH.modexp_M61(0x02345678, 0x90abcdef, 1234567)) == "0ada9a8d c5db388a")
    -- 3^4 = 81 and 3^3 = 27. As in HiGHS, modexp squares before it looks at the lowest bit of the
    -- exponent, so that it is the power only for some exponents: for e = 5 it gives a^6.
    REQUIRE(hex(HH.modexp_M61(0, 3, 4)) == "00000000 00000051")
    REQUIRE(hex(HH.modexp_M61(0, 3, 1)) == "00000000 00000003")
    REQUIRE(HH.modexp_M31(3, 4) == 81 and HH.modexp_M31(3, 3) == 27 and HH.modexp_M31(3, 5) == 729)
    -- (p - 1)^2 = 1 mod p for the two Mersenne primes
    REQUIRE(HH.multiply_modM31(2 ^ 31 - 2, 2 ^ 31 - 2) == 1)
    REQUIRE(hex(HH.multiply_modM61(0x1fffffff, 0xfffffffe, 0x1fffffff, 0xfffffffe)) == "00000000 00000001")

    REQUIRE(HH.double_hash_code(0.5) == 4294922011)
    REQUIRE(HH.double_hash_code(0.5 - 1e-9) == 4294922011)
    REQUIRE(HH.double_hash_code(-3.25) == 180154)
    REQUIRE(HH.double_hash_code(1e-7) == 4293476956)
    REQUIRE(HH.double_hash_code(123456.789) == 1133187)
    REQUIRE(HH.double_hash_code(1.0) == 20251)

    REQUIRE(HH.popcnt(0xffffffff, 0xffffffff) == 64 and HH.popcnt(0x80000000, 1) == 2 and HH.popcnt(0, 0) == 0)
    REQUIRE(HH.popcnt(0x12345678, 0x9abcdef0) == 32)
    REQUIRE(HH.log2i64(0x00000100, 0) == 40 and HH.log2i64(0, 12345) == 13 and HH.log2i64(0x80000000, 0) == 63)
    REQUIRE(HH.equal(3, 3) and not HH.equal(3, 4))
    REQUIRE(HH.equal(vec(1, 2), vec(1, 2)) and not HH.equal(vec(1, 2), vec(1, 3)) and not HH.equal(vec(1), vec(1, 2)))
    REQUIRE(HH.equal({ first = 1, second = 2 }, { first = 1, second = 2 }))
    REQUIRE(not HH.equal({ first = 1, second = 2 }, { first = 2, second = 1 }))
end)

TEST_CASE("package1: HighsRandom gives the reference sequences and stays in range", "[package1]", function()
    local function list(n, f)
        local t = {}
        for i = 1, n do t[i] = f(i) end
        return table.concat(t, " ")
    end
    -- reference (see the head of the file)
    local r = H.HighsRandom.new()
    REQUIRE(list(6, function() return r:integer() end) == "949769484 1049131993 1409581922 258341421 2030578174 1591354841")
    local sups = { 1, 2, 3, 5, 10, 1000, 65536, 1000000007, 2147483647 }
    REQUIRE(list(9, function(i) return r:integer(sups[i]) end) == "0 0 1 0 3 69 25104 735347579 834501704")
    REQUIRE(list(4, function() return r:integer(-10, 25) end) == "-10 -5 10 10")
    REQUIRE(list(4, function() return ("%.17g"):format(r:fraction()) end) ==
        "0.90485434027063238 0.81422502822724874 0.16253813016510651 0.93230906036616501")
    REQUIRE(list(4, function() return ("%.17g"):format(r:closedFraction()) end) ==
        "0.37246913028977691 0.070761021836270754 0.39459190652873455 0.32017035589469434")
    REQUIRE(list(3, function() return ("%.17g"):format(r:real(-2.5, 7.25)) end) ==
        "2.8226361712270132 3.5656770297388327 1.5038107314413782")
    REQUIRE(list(20, function() return r:bit() and 1 or 0 end) == "0 1 0 0 1 1 1 1 1 1 1 0 0 1 1 1 1 0 1 0")
    local v = {}
    for i = 0, 19 do v[i] = i end
    r:shuffle(v, 20)
    REQUIRE(list(20, function(i) return v[i - 1] end) == "11 0 9 17 5 14 1 6 7 10 18 2 12 13 15 16 4 19 3 8")

    local s = H.HighsRandom.new(123456789)
    REQUIRE(list(6, function() return s:integer() end) == "1637582365 1606066769 1842952008 746461731 10945438 1331470151")
    -- initialise() starts the sequence again
    s:initialise(123456789)
    REQUIRE(s:integer() == 1637582365)
    s:initialise()
    REQUIRE(s:integer() == 949769484)

    -- ranges
    local t = H.HighsRandom.new(99)
    local seen = {}
    for _ = 1, 3000 do
        local x = t:integer(7)
        REQUIRE(x >= 0 and x < 7 and x == math.floor(x))
        seen[x] = true
        local y = t:integer(-3, 4)
        REQUIRE(y >= -3 and y < 4)
        local f = t:fraction()
        REQUIRE(f > 0 and f < 1)
        local c = t:closedFraction()
        REQUIRE(c >= 0 and c <= 1)
        -- more than 32 bits: the 64-bit draw
        local big = t:integer(2 ^ 40 + 12345)
        REQUIRE(big >= 0 and big < 2 ^ 40 + 12345 and big == math.floor(big))
        local i31 = t:integer()
        REQUIRE(i31 >= 0 and i31 <= 2147483647 and i31 == math.floor(i31))
    end
    for x = 0, 6 do REQUIRE(seen[x]) end
    REQUIRE(t:integer(1) == 0 and t:integer(0) == 0 and t:integer(-5) == 0)
    -- a large draw does use its high bits
    local high = false
    for _ = 1, 50 do
        if t:integer(2 ^ 45) >= 2 ^ 44 then high = true end
    end
    REQUIRE(high)
end)

--------------------------------------------------------------------------
-- HighsHashTable
--------------------------------------------------------------------------
TEST_CASE("package1: HighsHashTable behaves like a map", "[package1]", function()
    local random = H.HighsRandom.new(3)
    local tbl = H.HighsHashTable.new()
    local model, count = {}, 0
    local function check()
        REQUIRE(tbl:size() == count)
        local visited = 0
        for entry in tbl:iter() do
            visited = visited + 1
            REQUIRE(model[entry:key()] == entry.value_)
        end
        REQUIRE(visited == count)
    end
    for step = 1, 6000 do
        local key = random:integer(-400, 2000)
        local action = random:integer(10)
        if action < 6 then
            local inserted = tbl:insert(key, step)
            REQUIRE(inserted == (model[key] == nil))
            if inserted then
                model[key] = step
                count = count + 1
            end
        elseif action < 9 then
            local erased = tbl:erase(key)
            REQUIRE(erased == (model[key] ~= nil))
            if erased then
                model[key] = nil
                count = count - 1
            end
        else
            local entry = tbl:find(key)
            REQUIRE((entry ~= nil) == (model[key] ~= nil))
            if entry then REQUIRE(entry.value_ == model[key]) end
        end
        if step % 500 == 0 then check() end
    end
    check()
    REQUIRE(tbl.tableSizeMask + 1 > 128) -- it grew
    -- the copy is independent
    local other = tbl:copy()
    for key in pairs(model) do REQUIRE(other:find(key).value_ == model[key]) end
    local some = next(model)
    other:find(some).value_ = -1
    REQUIRE(tbl:find(some).value_ == model[some])
    REQUIRE(other:erase(some) and tbl:find(some) ~= nil)
    -- erasing everything shrinks the table back
    for key in pairs(model) do REQUIRE(tbl:erase(key)) end
    REQUIRE(tbl:size() == 0 and tbl.tableSizeMask + 1 == 128)
    REQUIRE(tbl:find(some) == nil)
    tbl:insert(5)
    tbl:clear()
    REQUIRE(tbl:size() == 0 and tbl:find(5) == nil)

    -- operator[] with a default value: a counter
    local counter = H.HighsHashTable.new(1000, { default = 0 })
    REQUIRE(counter.tableSizeMask + 1 == 2048)
    for i = 1, 3000 do
        local entry = counter:index(i % 37)
        entry.value_ = entry.value_ + 1
    end
    REQUIRE(counter:size() == 37)
    REQUIRE(counter:find(0).value_ == 81 and counter:find(1).value_ == 82 and counter:find(36).value_ == 81)
    -- a default made by a function is a fresh value for each entry
    local lists = H.HighsHashTable.new(nil, { default = function() return vec() end })
    vecPush(lists:index(1).value_, 10)
    vecPush(lists:index(2).value_, 20)
    vecPush(lists:index(1).value_, 11)
    REQUIRE(vecEqual(lists:find(1).value_, vec(10, 11)) and vecEqual(lists:find(2).value_, vec(20)))

    -- keys that are pairs and vectors
    local pairsTable = H.HighsHashTable.new()
    for a = 0, 20 do
        for b = 0, 20 do REQUIRE(pairsTable:insert({ first = a, second = b }, a * 100 + b)) end
    end
    REQUIRE(not pairsTable:insert({ first = 3, second = 4 }, 0))
    REQUIRE(pairsTable:size() == 441)
    REQUIRE(pairsTable:find({ first = 17, second = 5 }).value_ == 1705)
    REQUIRE(pairsTable:find({ first = 5, second = 21 }) == nil)
    local vectorTable = H.HighsHashTable.new()
    REQUIRE(vectorTable:insert(vec(1, 2, 3), "a") and vectorTable:insert(vec(1, 2), "b"))
    REQUIRE(not vectorTable:insert(vec(1, 2, 3), "c"))
    REQUIRE(vectorTable:find(vec(1, 2)).value_ == "b" and vectorTable:find(vec(3, 2, 1)) == nil)
    -- keys with their own hash and equality: a tuple of three integers
    local tuples = H.HighsHashTable.new(nil, {
        hash = function(key) return H.HighsHashHelpers.hash_words(key, 3) end,
        equal = function(a, b) return a[0] == b[0] and a[1] == b[1] and a[2] == b[2] end,
    })
    REQUIRE(tuples:insert({ [0] = 1, 2, 3 }) and not tuples:insert({ [0] = 1, 2, 3 }) and tuples:insert({ [0] = 3, 2, 1 }))
    REQUIRE(tuples:size() == 2)
end)

TEST_CASE("package1: HighsHashTable is laid out as the robin hood table of HiGHS", "[package1]", function()
    -- every entry sits at or after its ideal slot, no further than a free slot allows, and the
    -- metadata holds the low 7 bits of the ideal slot
    local tbl = H.HighsHashTable.new()
    for i = 0, 999 do tbl:insert(i * 7919 % 100003) end
    local capacity = tbl.tableSizeMask + 1
    REQUIRE(capacity == 2048 and tbl.numHashShift == 64 - 11)
    for pos = 0, capacity - 1 do
        local meta = tbl.metadata[pos]
        if meta >= 128 then
            local hi = H.HighsHashHelpers.hash(tbl.entries[pos].key_)
            local ideal = math.floor(hi / 2 ^ (32 - 11))
            REQUIRE(meta == ideal % 128 + 128)
            local distance = (pos - ideal) % capacity
            REQUIRE(distance < 127)
            -- no free slot between the ideal slot and the entry
            for d = 0, distance - 1 do REQUIRE(tbl.metadata[(ideal + d) % capacity] >= 128) end
        else
            REQUIRE(meta == 0 and tbl.entries[pos] == nil)
        end
    end
end)

--------------------------------------------------------------------------
-- HighsHashTree: deep levels
--------------------------------------------------------------------------
-- AS IN HiGHS: a branch node that loses its ONLY child becomes an empty leaf, not an empty node
-- (removeChildFromBranchNode merges its zero remaining children into a new leaf). A tree whose
-- hashes agree in a whole level can therefore have no entries and still say empty() == false.
-- With the hash of HiGHS a branch node with one child does not occur in practice. `collapses`
-- says whether the tree is expected to be empty once it has no entries.
local function checkTree(tree, model, count, collapses)
    local visited = 0
    tree:for_each(function(key, value)
        visited = visited + 1
        REQUIRE(model[key] ~= nil and model[key] == value)
    end)
    REQUIRE(visited == count)
    if count > 0 then
        REQUIRE(not tree:empty())
    elseif collapses then
        REQUIRE(tree:empty())
    end
end

local function exerciseTree(hash, steps, keyRange, seed)
    local collapses = hash == nil
    local functions = hash and { hash = hash } or nil
    local random = H.HighsRandom.new(seed)
    local tree = H.HighsHashTree.new(functions)
    local model, count = {}, 0
    for step = 1, steps do
        local key = random:integer(keyRange)
        local action = random:integer(10)
        if action < 6 then
            local entry, inserted = tree:insert_or_get(key, step)
            REQUIRE(inserted == (model[key] == nil))
            if inserted then
                model[key] = step
                count = count + 1
            end
            REQUIRE(entry.key_ == key and entry.value_ == model[key])
        elseif action < 9 then
            tree:erase(key)
            if model[key] ~= nil then
                model[key] = nil
                count = count - 1
            end
            REQUIRE(not tree:contains(key))
        else
            local entry = tree:find(key)
            REQUIRE((entry ~= nil) == (model[key] ~= nil))
            if entry then REQUIRE(entry:value() == model[key]) end
        end
        if step % 250 == 0 then checkTree(tree, model, count, collapses) end
    end
    checkTree(tree, model, count, collapses)
    for key = 0, keyRange - 1 do REQUIRE(tree:contains(key) == (model[key] ~= nil)) end

    -- a copy is equal and independent
    local copy = tree:copy()
    checkTree(copy, model, count, collapses)
    local some = next(model)
    if some ~= nil then
        copy:find(some).value_ = -7
        REQUIRE(tree:find(some).value_ == model[some])
        copy:erase(some)
        REQUIRE(tree:contains(some) and not copy:contains(some))
        -- the trees have every other key in common, and find_common returns an entry of the first
        if count > 1 then
            local common = tree:find_common(copy)
            REQUIRE(common ~= nil and common.key_ ~= some and model[common.key_] ~= nil)
            REQUIRE(common == tree:find(common.key_))
        end
        local single = H.HighsHashTree.new(functions)
        single:insert(some, 1)
        REQUIRE(tree:find_common(single).key_ == some and single:find_common(tree).key_ == some)
        REQUIRE(copy:find_common(single) == nil and single:find_common(copy) == nil)
    end
    -- for_each stops at, and returns, the first value that is not false or nil
    local calls = 0
    local result = tree:for_each(function(key)
        calls = calls + 1
        if calls == 3 then return key + 1000000 end
    end)
    if count >= 3 then
        REQUIRE(calls == 3 and result >= 1000000 and model[result - 1000000] ~= nil)
    else
        REQUIRE(result == nil and calls == count)
    end
    -- erase everything
    for key in pairs(model) do tree:erase(key) end
    checkTree(tree, {}, 0, collapses)
    if collapses then REQUIRE(tree.root == nil) end
    for key = 0, keyRange - 1 do REQUIRE(not tree:contains(key)) end
    return tree
end

TEST_CASE("package1: HighsHashTree with the hash of HiGHS", "[package1]", function()
    exerciseTree(nil, 20000, 6000, 11)
    exerciseTree(nil, 3000, 40, 12)
end)

TEST_CASE("package1: HighsHashTree with colliding hashes reaches branch nodes at every depth", "[package1]",
    function()
        local hash = H.HighsHashHelpers.hash
        -- the first 30 bits are the same for all keys: a chain of five levels, then leaves of all sizes
        exerciseTree(function(key)
            local hi, lo = hash(key)
            return 0xcafebabc + hi % 4, lo
        end, 12000, 3000, 23)
        -- only 2 bits per level differ
        exerciseTree(function(key)
            local hi, lo = hash(key)
            return H.u64.band(hi, lo, 0x0c30c30c, 0x30c30c30)
        end, 8000, 1500, 24)
        -- the first 48 bits are the same: one chain of branch nodes down to the last level, where
        -- no more than 54 keys meet in a leaf (more would make list leaves: see the next case)
        exerciseTree(function(key)
            local _, lo = hash(key)
            return 0x0badcafe, 0x12340000 + lo % 65536
        end, 6000, 50, 25)
    end)

TEST_CASE("package1: HighsHashTree list leaves at the last level", "[package1]", function()
    local Tree = H.HighsHashTree
    local T = Tree.Type
    -- All keys agree in the first 54 bits of their hash but for two bits of the last level, which
    -- depend on key % 4: one chain of nine branch nodes, then up to four list leaves.
    local functions = { hash = function(key) return 0xdeadbeef, 0x12340000 + (key % 4) * 1024 + 5 end }
    local tree = Tree.new(functions)
    local function count(t)
        local n = 0
        t:for_each(function() n = n + 1 end)
        return n
    end
    for key = 0, 54 do REQUIRE(tree:insert(key, key * 2)) end
    -- 55 keys do not fit a leaf: the tree is now a chain of branch nodes to the lists
    local node, depth = tree.root, 0
    while node.type == T.kBranchNode do
        node = node.children[0]
        depth = depth + 1
    end
    REQUIRE(depth == Tree.Constants.kMaxDepth and node.type == T.kListLeaf)
    for key = 55, 399 do REQUIRE(tree:insert(key, key * 2)) end
    for key = 0, 399 do
        REQUIRE(not tree:insert(key, -1))
        REQUIRE(tree:contains(key) and tree:find(key).value_ == key * 2)
    end
    REQUIRE(not tree:contains(400) and tree:find(-1) == nil and count(tree) == 400)
    local entry, inserted = tree:insert_or_get(123, -1)
    REQUIRE(not inserted and entry.value_ == 246)
    -- a copy, and the keys two trees have in common
    local copy = tree:copy()
    REQUIRE(count(copy) == 400 and copy:find(77).value_ == 154 and copy:find(77) ~= tree:find(77))
    local single = Tree.new(functions)
    single:insert(250)
    REQUIRE(tree:find_common(single).key_ == 250 and single:find_common(tree).key_ == 250)
    single:erase(250)
    single:insert(1000)
    REQUIRE(tree:find_common(single) == nil and single:find_common(tree) == nil)
    REQUIRE(tree:find_common(copy) ~= nil)
    -- for_each stops at the first value that is not false or nil
    local calls = 0
    REQUIRE(tree:for_each(function(key)
        calls = calls + 1
        return calls == 7 and "seven"
    end) == "seven" and calls == 7)

    -- Erasing keys that are not the last of their list (the last ones are 396 .. 399)
    for key = 0, 391 do
        tree:erase(key)
        REQUIRE(not tree:contains(key))
    end
    for key = 392, 399 do REQUIRE(tree:contains(key)) end
    REQUIRE(count(tree) == 8 and count(copy) == 400)
    tree:erase(5000) -- not there
    REQUIRE(count(tree) == 8)

    -- AS IN HiGHS: erase_recurse does not unlink the LAST node of a list that has other nodes (it
    -- only moves the next node into the erased one, and there is none): the count of the leaf goes
    -- down, but the key is still found. Distinct keys only meet in a list when their hashes agree in
    -- 54 bits, so this is out of reach in practice. The port keeps the behaviour of HiGHS 1.16.0.
    tree:erase(399)
    REQUIRE(tree:contains(399) and count(tree) == 8)

    -- A list with a single key is removed with it, and the branch above it loses the child
    local lonely = Tree.new(functions)
    for key = 0, 53 do lonely:insert(key * 4) end -- 54 keys with key % 4 == 0
    lonely:insert(1) -- the 55th bursts the leaf: a list of 54, and a list of one
    local parent = lonely.root
    for _ = 1, Tree.Constants.kMaxDepth - 1 do parent = parent.children[0] end
    REQUIRE(H.HighsHashHelpers.popcnt(parent.occHi, parent.occLo) == 2)
    REQUIRE(parent.children[0].type == T.kListLeaf and parent.children[0].count == 1)
    REQUIRE(parent.children[1].type == T.kListLeaf and parent.children[1].count == 54)
    lonely:erase(1)
    REQUIRE(not lonely:contains(1) and count(lonely) == 54)
    for key = 0, 53 do REQUIRE(lonely:contains(key * 4)) end
    -- erasing the head of a list moves the next node into it
    lonely:erase(lonely:for_each(function(key) return key + 1 end) - 1)
    REQUIRE(count(lonely) == 53)
    lonely:clear()
    REQUIRE(lonely:empty() and count(lonely) == 0)
end)

TEST_CASE("package1: HighsHashTree keeps the invariants of its leaves", "[package1]", function()
    local Tree = H.HighsHashTree
    local T = Tree.Type
    local capacity = { [T.kInnerLeafSizeClass1] = 6, [T.kInnerLeafSizeClass2] = 22, [T.kInnerLeafSizeClass3] = 38,
        [T.kInnerLeafSizeClass4] = 54 }
    local seenType = {}
    local function walk(tree, node, hashPos)
        local t = node.type
        seenType[t] = true
        if t == T.kBranchNode then
            local numChildren = H.HighsHashHelpers.popcnt(node.occHi, node.occLo)
            REQUIRE(numChildren >= 1)
            local total = 0
            -- the children are in decreasing order of their hash chunk
            local child = 0
            for chunk = 63, 0, -1 do
                local set
                if chunk >= 32 then
                    set = math.floor(node.occHi / 2 ^ (chunk - 32)) % 2 == 1
                else
                    set = math.floor(node.occLo / 2 ^ chunk) % 2 == 1
                end
                if set then
                    REQUIRE(node.children[child] ~= nil)
                    total = total + walk(tree, node.children[child], hashPos + 1)
                    child = child + 1
                end
            end
            REQUIRE(child == numChildren and node.children[child] == nil)
            return total
        elseif t == T.kListLeaf then
            REQUIRE(hashPos == Tree.Constants.kMaxDepth)
            local n, iter = 0, node.first
            while iter do
                n = n + 1
                iter = iter.next
            end
            REQUIRE(n == node.count)
            return n
        else
            REQUIRE(node.size >= 1 and node.size <= capacity[t])
            -- a leaf is as small as its number of entries allows, once it has shrunk or grown
            if t > T.kInnerLeafSizeClass1 then REQUIRE(node.size > capacity[t - 1]) end
            REQUIRE(node.hashes[node.size] == 0)
            for i = 0, node.size - 1 do
                local hi, lo = tree.hash_(node.entries[i].key_)
                REQUIRE(node.hashes[i] == Tree.get_hash_chunks16(hi, lo, hashPos))
                -- sorted by decreasing hash
                if i > 0 then REQUIRE(node.hashes[i - 1] >= node.hashes[i]) end
                local chunk = Tree.get_first_chunk16(node.hashes[i])
                REQUIRE(chunk == Tree.get_hash_chunk(hi, lo, hashPos))
            end
            return node.size
        end
    end
    local tree = Tree.new()
    local count = 0
    for i = 0, 4999 do
        if tree:insert(i * 31 % 100003) then count = count + 1 end
        if i % 500 == 499 then REQUIRE(walk(tree, tree.root, 0) == count) end
    end
    for i = 0, 4999 do
        if i % 5 ~= 0 then
            tree:erase(i * 31 % 100003)
            count = count - 1
        end
        if i % 500 == 499 then REQUIRE(walk(tree, tree.root, 0) == count) end
    end
    REQUIRE(count == 1000)
    REQUIRE(seenType[T.kBranchNode] and seenType[T.kInnerLeafSizeClass1] and seenType[T.kInnerLeafSizeClass2])
    -- the growth of one leaf through its four sizes into a branch node, and back
    local small = Tree.new()
    local types = {}
    for i = 1, 56 do
        small:insert(i)
        types[small.root.type] = true
    end
    REQUIRE(types[T.kInnerLeafSizeClass1] and types[T.kInnerLeafSizeClass2] and types[T.kInnerLeafSizeClass3])
    REQUIRE(types[T.kInnerLeafSizeClass4] and small.root.type == T.kBranchNode)
    for i = 1, 50 do small:erase(i) end
    REQUIRE(small.root.type ~= T.kBranchNode)
    REQUIRE(walk(small, small.root, 0) == 6)
    -- assign and move
    local a, b = Tree.new(), Tree.new()
    a:insert(1, "x")
    b:assign(a)
    REQUIRE(b:find(1).value_ == "x" and b:find(1) ~= a:find(1))
    local c = Tree.new()
    c:move(a)
    REQUIRE(a:empty() and c:contains(1))
    c:clear()
    REQUIRE(c:empty())
end)

--------------------------------------------------------------------------
-- HighsCDouble, HighsIntegers
--------------------------------------------------------------------------
TEST_CASE("package1: HighsCDouble keeps what a double loses", "[package1]", function()
    local C = H.HighsCDouble
    -- 1e16 + 1 - 1e16 is 0 in doubles
    REQUIRE((1e16 + 1) - 1e16 == 0)
    local x = C.new(1e16)
    x:add(1)
    x:sub(1e16)
    REQUIRE(x:double() == 1)
    REQUIRE(((C.new(1e16) + 1) - 1e16):double() == 1)
    REQUIRE((1 + C.new(1e16) - 1e16):double() == 1)
    REQUIRE((1e16 - (C.new(1e16) + 1)):double() == -1)
    -- (1 + 2^-30)^2 = 1 + 2^-29 + 2^-60 exactly
    local e = 2 ^ -30
    local p = C.new(1 + e) * (1 + e)
    REQUIRE(((p - 1) - 2 * e):double() == 2 ^ -60)
    local q = C.new(1 + e)
    q:mul(C.new(1 + e))
    REQUIRE(q == p and q:eq(p) and not q:ne(p))
    -- 1/3 to about 32 digits: 3 * (1/3) - 1 is far below the double rounding error
    local third = C.new(1) / 3
    REQUIRE(math.abs((third * 3 - 1):double()) < 1e-30)
    REQUIRE(third.lo ~= 0)
    local third2 = 1 / C.new(3)
    REQUIRE(third2.hi == third.hi and third2.lo == third.lo)
    local third3 = C.new(1)
    third3:div(C.new(3))
    REQUIRE(third3.hi == third.hi and third3.lo == third.lo)
    -- sqrt(2)^2 = 2
    local root = C.sqrt(C.new(2))
    REQUIRE(math.abs((root * root - 2):double()) < 1e-30)
    REQUIRE(C.sqrt(C.new(0)):double() == 0)
    -- a compensated sum against the exact value: sum of k * 0.1 for k = 1 .. 1000 is 50050
    local sum = C.new(0)
    local tenth = C.new(1) / 10
    for k = 1, 1000 do sum:add(tenth * k) end
    REQUIRE(math.abs((sum - 50050):double()) < 1e-25)
    -- comparisons, with numbers through the methods
    local a, b = C.new(1.5), C.new(2.5)
    REQUIRE(a < b and a <= b and not (b < a) and b > a and b >= a and a ~= b)
    REQUIRE(a:lt(2) and a:le(1.5) and a:gt(1) and a:ge(1.5) and a:eq(1.5) and a:ne(2))
    REQUIRE(C.min(a, b) == a and C.max(a, b) == b and rawequal(C.min(a, b), a))
    REQUIRE((-a):double() == -1.5 and C.abs(-a):double() == 1.5 and C.abs(a):double() == 1.5)
    REQUIRE(C.double(3.25) == 3.25 and C.double(a) == 1.5)
    -- floor, ceil, round on values a double cannot hold
    local big = C.new(2 ^ 60) + 0.75
    REQUIRE((C.floor(big) - 2 ^ 60):double() == 0)
    REQUIRE((C.ceil(big) - 2 ^ 60):double() == 1)
    REQUIRE((C.round(big) - 2 ^ 60):double() == 1)
    REQUIRE(C.floor(C.new(-2.5)):double() == -3 and C.ceil(C.new(-2.5)):double() == -2)
    REQUIRE(C.floor(C.new(2.5)):double() == 2 and C.ceil(C.new(2.5)):double() == 3)
    REQUIRE(C.round(C.new(2.5)):double() == 3 and C.round(C.new(-2.4)):double() == -2)
    REQUIRE(C.floor(C.new(0.3)):double() == 0 and C.floor(C.new(-0.3)):double() == -1)
    REQUIRE(C.ceil(C.new(0.3)):double() == 1 and C.ceil(C.new(-0.3)):double() == 0)
    REQUIRE(C.floor(C.new(7)):double() == 7 and C.ceil(C.new(7)):double() == 7)
    REQUIRE(C.ldexp(C.new(3), 4):double() == 48)
    -- renormalize keeps the value, new() copies
    local n = C.new(1, 1e-20) + 1e-20
    local value = n:double()
    n:renormalize()
    REQUIRE(n:double() == value)
    local copy = C.new(n)
    copy:add(1)
    REQUIRE(n:double() == value and copy:double() == value + 1)
    copy:set(5)
    REQUIRE(copy.hi == 5 and copy.lo == 0)
    copy:set(n)
    REQUIRE(copy.hi == n.hi and copy.lo == n.lo)
    -- two_product is exact: 134217729^2 = 2^54 + 2^28 + 1
    local hi, lo = C.two_product(134217729, 134217729)
    REQUIRE(hi == 2 ^ 54 + 2 ^ 28 and lo == 1)
end)

TEST_CASE("package1: HighsIntegers", "[package1]", function()
    local I = H.HighsIntegers
    REQUIRE(I.gcd(84, 36) == 12 and I.gcd(-84, 36) == 12 and I.gcd(0, 5) == 5 and I.gcd(5, 0) == 5 and I.gcd(17, 5) == 1)
    REQUIRE(I.gcd(2 ^ 40 * 3, 2 ^ 38 * 9) == 2 ^ 38 * 3)
    REQUIRE(I.mod(7, 3) == 1 and I.mod(-7, 3) == 2 and I.mod(-6, 3) == 0)
    REQUIRE(I.modDouble(7.5, 3) == 1 and I.modDouble(-7.5, 3) == 2)
    REQUIRE(I.nearestInteger(2.5) == 3 and I.nearestInteger(-2.5) == -3 and I.nearestInteger(2.4999) == 2)
    REQUIRE(I.nearestInteger(-0.4) == 0 and I.nearestInteger(0) == 0)
    REQUIRE(I.isIntegral(3.0000001, 1e-6) and not I.isIntegral(3.1, 1e-6) and I.isIntegral(-2.9999999, 1e-6))
    -- 3 * 5 = 15 = 1 mod 7; 7 * 5 = 35 = 1 mod 17
    REQUIRE(I.mod(I.modularInverse(3, 7) * 3, 7) == 1)
    REQUIRE(I.mod(I.modularInverse(-10, 17) * -10, 17) == 1)
    REQUIRE(I.modularInverse(5, 1) == 0)
    for m = 2, 40 do
        for a = 1, m - 1 do
            if I.gcd(a, m) == 1 then REQUIRE(I.mod(I.modularInverse(a, m) * a, m) == 1) end
        end
    end
    REQUIRE(I.denominator(0.75, 1e-9, 1000) == 4)
    REQUIRE(I.denominator(1 / 3, 1e-9, 1000) == 3)
    REQUIRE(I.denominator(22 / 7, 1e-9, 1000) == 7)
    REQUIRE(I.denominator(355 / 113, 1e-12, 1000) == 113)
    REQUIRE(I.integralScale(vec(0.5, 0.25, 3), 1e-6, 1e-9) == 4)
    REQUIRE(I.integralScale(vec(1 / 3, 1 / 7), 1e-6, 1e-9) == 21)
    REQUIRE(I.integralScale(vec(2, 4, 6), 1e-6, 1e-9) == 0.5)
    REQUIRE(I.integralScale(vec(), 1e-6, 1e-9) == 0)
    REQUIRE(I.integralScale({ [0] = 0.5, 0.25, 99 }, 2, 1e-6, 1e-9) == 4)
    -- no small common denominator
    REQUIRE(I.integralScale(vec(math.pi, 1), 1e-6, 1e-9) == 0)
    -- the scale does make the values integral
    local values = vec(6.4700675, 0.27425, 5.68625)
    local scale = I.integralScale(values, 1e-6, 1e-9)
    for i = 0, 2 do REQUIRE(I.isIntegral(values[i] * scale, 1e-6)) end
end)

--------------------------------------------------------------------------
-- HighsSort, HSet, HighsRbTree
--------------------------------------------------------------------------
TEST_CASE("package1: HighsSort beyond TestSort", "[package1]", function()
    local random = H.HighsRandom.new(5)
    for n = 0, 40 do
        local values, perm, original = {}, {}, {}
        for i = 1, n do
            values[i] = random:integer(20)
            original[i] = values[i]
            perm[i] = i
        end
        local alone = {}
        for i = 1, n do alone[i] = values[i] end
        H.maxheapsort(alone, n)
        H.maxheapsort(values, perm, n)
        for i = 1, n do
            REQUIRE(alone[i] == values[i])
            REQUIRE(original[perm[i]] == values[i])
            if i > 1 then REQUIRE(values[i - 1] <= values[i]) end
        end
    end
    REQUIRE(H.increasingSetOk(vec(1, 2, 5), 0, 5, true))
    REQUIRE(not H.increasingSetOk(vec(1, 2, 2), 0, 5, true))
    REQUIRE(H.increasingSetOk(vec(1, 2, 2), 0, 5, false))
    REQUIRE(not H.increasingSetOk(vec(1, 2, 6), 0, 5, true))
    REQUIRE(not H.increasingSetOk(vec(-1, 2), 0, 5, false))
    REQUIRE(H.increasingSetOk(vec(0, 2), 0, 5, true))
    -- no bounds when lower > upper
    REQUIRE(H.increasingSetOk(vec(-100, 2, 600), 1, 0, true))
    REQUIRE(not H.increasingSetOk(vec(3, 2), 1, 0, true))
    REQUIRE(H.increasingSetOk(vec(), 0, 5, true))
    REQUIRE(H.increasingSetOk(vec(0.1, 0.2), 0.1, 1, false) and H.increasingSetOk(vec(0.1, 0.2), 0.1, 1, true))
    REQUIRE(not H.increasingSetOk(vec(0.1, 0.2), 0.11, 1, false))
    REQUIRE(H.increasingSetOkDouble(vec(1, 2), 1, 2, true) and not H.increasingSetOkDouble(vec(1, 1), 1, 2, true))

    -- sortSetData with three data arrays, and the form for HighsVarType
    local set = vec(5, 1, 3)
    local s0, s1, s2 = {}, {}, {}
    H.sortSetData(3, set, { [0] = 50, 10, 30 }, { [0] = 51, 11, 31 }, { [0] = 52, 12, 32 }, s0, s1, s2)
    REQUIRE(vecEqual(set, vec(1, 3, 5)))
    REQUIRE(s0[0] == 10 and s0[1] == 30 and s0[2] == 50 and s1[0] == 11 and s2[2] == 52)
    set = vec(5, 1, 3)
    local types = {}
    H.sortSetData(3, set, { [0] = 2, 0, 1 }, types)
    REQUIRE(vecEqual(set, vec(1, 3, 5)) and types[0] == 0 and types[1] == 1 and types[2] == 2)
    H.sortSetData(0, set, nil, nil, nil, nil, nil, nil)

    -- the five largest of 200 values, in decreasing order
    local heap_v, heap_ix, all = vecNew(6, 0), vecNew(6, 0), {}
    local n = 0
    for i = 1, 200 do
        local value = random:fraction()
        all[i] = value
        n = H.addToDecreasingHeap(n, 5, heap_v, heap_ix, value, i)
    end
    REQUIRE(n == 5)
    H.sortDecreasingHeap(n, heap_v, heap_ix)
    table.sort(all, function(a, b) return a > b end)
    for i = 1, 5 do REQUIRE(heap_v[i] == all[i]) end
end)

TEST_CASE("package1: HSet against a model", "[package1]", function()
    local random = H.HighsRandom.new(6)
    local set = H.HSet.new()
    -- used before setup: add sets it up
    REQUIRE(not set:remove(3))
    REQUIRE(set:add(3) and set:in_(3) and set["in"](set, 3))
    local model, count = { [3] = true }, 1
    for _ = 1, 3000 do
        local entry = random:integer(60)
        if random:bit() then
            REQUIRE(set:add(entry) == (model[entry] == nil))
            if model[entry] == nil then
                model[entry] = true
                count = count + 1
            end
        else
            REQUIRE(set:remove(entry) == (model[entry] ~= nil))
            if model[entry] ~= nil then
                model[entry] = nil
                count = count - 1
            end
        end
        REQUIRE(set:count() == count)
    end
    REQUIRE(set:debug())
    local listed = {}
    for i = 0, set:count() - 1 do
        local entry = set:entry()[i]
        REQUIRE(model[entry] and not listed[entry])
        listed[entry] = true
    end
    for entry = 0, 59 do REQUIRE(set:in_(entry) == (model[entry] ~= nil)) end
    set:clear()
    REQUIRE(set:count() == 0 and not set:in_(3) and set:debug())
end)

TEST_CASE("package1: CacheMinRbTree with keys that are pairs", "[package1]", function()
    -- as HighsNodeQueue and HighsDomain use it: KeyType = std::pair<double, HighsInt>
    local Tree = setmetatable({}, { __index = H.CacheMinRbTree })
    Tree.__index = Tree
    local function new()
        local self = setmetatable({ root = -1, first_ = -1, nodes = {} }, Tree)
        H.CacheMinRbTree.init(self, self, "root", self, "first_")
        return self
    end
    function Tree:getRbTreeLinks(node) return self.nodes[node].links end
    function Tree:getKey(node) return self.nodes[node].key end
    function Tree:keyLess(a, b) return a[1] < b[1] or (a[1] == b[1] and a[2] < b[2]) end

    local random = H.HighsRandom.new(8)
    local tree = new()
    REQUIRE(tree:empty() and tree:first() == -1 and tree:last() == -1)
    local live = {}
    local numNodes = 0
    local function check()
        local sorted = {}
        for node in pairs(live) do sorted[#sorted + 1] = node end
        table.sort(sorted, function(a, b) return tree:keyLess(tree.nodes[a].key, tree.nodes[b].key) end)
        -- forwards
        local x, i = tree:first(), 0
        while x ~= -1 do
            i = i + 1
            REQUIRE(x == sorted[i])
            x = tree:successor(x)
        end
        REQUIRE(i == #sorted)
        -- backwards
        x, i = tree:last(), #sorted + 1
        while x ~= -1 do
            i = i - 1
            REQUIRE(x == sorted[i])
            x = tree:predecessor(x)
        end
        REQUIRE(i == 1)
        -- the cached minimum is the leftmost node
        REQUIRE(tree:first() == (sorted[1] or -1))
        REQUIRE(tree:first(tree.root) == tree:first())
        REQUIRE(tree:empty() == (#sorted == 0))
        if tree.root ~= -1 then REQUIRE(tree.nodes[tree.root].links:isBlack()) end
    end
    for step = 1, 1500 do
        if random:integer(3) > 0 or next(live) == nil then
            -- few different first components: the second one decides
            local node = numNodes
            numNodes = numNodes + 1
            tree.nodes[node] = { key = { random:integer(12) * 0.5, node }, links = H.RbTreeLinks.new() }
            tree:link(node)
            live[node] = true
        else
            local node = random:integer(numNodes)
            while not live[node] do node = (node + 1) % numNodes end
            local found, isThere = tree:find(tree.nodes[node].key)
            REQUIRE(isThere and found == node)
            tree:unlink(node)
            live[node] = nil
            local _, still = tree:find(tree.nodes[node].key)
            REQUIRE(not still)
        end
        if step % 50 == 0 then check() end
    end
    check()
    for node in pairs(live) do tree:unlink(node) end
    live = {}
    check()
end)

--------------------------------------------------------------------------
-- HighsUtils
--------------------------------------------------------------------------
-- the runs of deleted and kept indices that updateOutInIndex walks through
local function deletedByCollection(index_collection, dimension)
    local deleted = {}
    local from_k, to_k = H.limits(index_collection)
    if from_k > to_k then return deleted end
    local out_from, out_to, in_from
    local in_to, current = -1, 0
    for _ = from_k, to_k do
        out_from, out_to, in_from, in_to, current = H.updateOutInIndex(index_collection, out_from, out_to, in_from,
            in_to, current)
        for ix = out_from, out_to do deleted[ix] = true end
        for ix = in_from, in_to do REQUIRE(not deleted[ix]) end
        if out_to >= dimension - 1 or in_to >= dimension - 1 then break end
    end
    return deleted
end

TEST_CASE("package1: index collections", "[package1]", function()
    local ic = H.HighsIndexCollection.new()
    REQUIRE(not H.ok(ic))
    REQUIRE(H.create(ic, -1, 3, 10) == H.kIndexCollectionCreateIllegalInterval)
    REQUIRE(H.create(ic, 2, 10, 10) == H.kIndexCollectionCreateIllegalInterval)
    REQUIRE(H.create(ic, 2, 4, 10) == H.kIndexCollectionCreateOk)
    REQUIRE(H.ok(ic) and ic.is_interval_ and H.dataSize(ic) == 3)
    local from_k, to_k = H.limits(ic)
    REQUIRE(from_k == 2 and to_k == 4)
    local deleted = deletedByCollection(ic, 10)
    for ix = 0, 9 do REQUIRE((deleted[ix] == true) == (ix >= 2 and ix <= 4)) end

    ic = H.HighsIndexCollection.new()
    REQUIRE(H.create(ic, 4, { [0] = 1, 2, 5, 9 }, 10) == H.kIndexCollectionCreateOk)
    REQUIRE(H.ok(ic) and ic.is_set_ and H.dataSize(ic) == 4 and ic.set_.n == 4)
    from_k, to_k = H.limits(ic)
    REQUIRE(from_k == 0 and to_k == 3)
    deleted = deletedByCollection(ic, 10)
    for ix = 0, 9 do REQUIRE((deleted[ix] == true) == (ix == 1 or ix == 2 or ix == 5 or ix == 9)) end
    -- the first step takes the run 1..2 and keeps 3..4
    local out_from, out_to, in_from, in_to, current = H.updateOutInIndex(ic, nil, nil, nil, -1, 0)
    REQUIRE(out_from == 1 and out_to == 2 and in_from == 3 and in_to == 4 and current == 2)
    out_from, out_to, in_from, in_to, current = H.updateOutInIndex(ic, out_from, out_to, in_from, in_to, current)
    REQUIRE(out_from == 5 and out_to == 5 and in_from == 6 and in_to == 8 and current == 3)

    REQUIRE(H.create(H.HighsIndexCollection.new(), 3, { [0] = 1, 1, 2 }, 10) == H.kIndexCollectionCreateIllegalSetOrder)
    REQUIRE(H.create(H.HighsIndexCollection.new(), 3, { [0] = 2, 1, 3 }, 10) == H.kIndexCollectionCreateIllegalSetOrder)
    REQUIRE(H.create(H.HighsIndexCollection.new(), 2, { [0] = 1, 10 }, 10) == -2)
    REQUIRE(H.create(H.HighsIndexCollection.new(), 2, { [0] = -1, 3 }, 10) == -1)
    REQUIRE(H.create(H.HighsIndexCollection.new(), -1, {}, 10) == H.kIndexCollectionCreateIllegalSetSize)
    REQUIRE(H.create(H.HighsIndexCollection.new(), 0, {}, -1) == H.kIndexCollectionCreateIllegalSetDimension)

    ic = H.HighsIndexCollection.new()
    local mask = { [0] = 0, 1, 1, 0, 0, 1, 0, 0, 0, 1 }
    REQUIRE(H.create(ic, mask, 10) == H.kIndexCollectionCreateOk)
    REQUIRE(H.ok(ic) and ic.is_mask_ and H.dataSize(ic) == 10)
    from_k, to_k = H.limits(ic)
    REQUIRE(from_k == 0 and to_k == 9)
    deleted = deletedByCollection(ic, 10)
    for ix = 0, 9 do REQUIRE((deleted[ix] == true) == (mask[ix] == 1)) end
    REQUIRE(H.create(H.HighsIndexCollection.new(), mask, -1) == H.kIndexCollectionCreateIllegalMaskSize)
    -- a collection that is two things at once is not ok
    ic.is_set_ = true
    REQUIRE(not H.ok(ic))
end)

TEST_CASE("package1: HighsUtils, the rest", "[package1]", function()
    -- the transpose of [1 0 2; 0 3 0] (2 x 3), column-wise in, row-wise out
    local ARstart, ARindex, ARvalue = vec(), vec(), vec()
    H.highsSparseTranspose(2, 3, vec(0, 1, 2, 3), vec(0, 1, 0), vec(1, 3, 2), ARstart, ARindex, ARvalue)
    REQUIRE(vecEqual(ARstart, vec(0, 2, 3)) and vecEqual(ARindex, vec(0, 2, 1)) and vecEqual(ARvalue, vec(1, 2, 3)))

    REQUIRE(H.getNorm2(vec(3, 4)) == 25)
    REQUIRE(H.highs_isInfinity(kHighsInf) and not H.highs_isInfinity(1e300) and not H.highs_isInfinity(-kHighsInf))
    REQUIRE(H.highsRelativeDifference(10, 12) == 2 / 12 and H.highsRelativeDifference(0.1, 0.2) == 0.1)
    REQUIRE(H.nearestPowerOfTwoScale(1) == 1 and H.nearestPowerOfTwoScale(8) == 1 / 8)
    REQUIRE(H.nearestPowerOfTwoScale(0.25) == 4 and H.nearestPowerOfTwoScale(5) == 1 / 8)
    REQUIRE(H.nearestPowerOfTwoScale(-3) == 1 / 4)
    REQUIRE(H.termIsZero(0, -1, 1, 1e-9) and H.termIsZero(1e-10, -1, 1, 1e-9) and not H.termIsZero(1e-10, -100, 1, 1e-9))
    REQUIRE(not H.termIsZero(1e-8, 0, 0, 1e-9))
    REQUIRE(H.integerPercentage(1, 3) == 33 and H.integerPercentage(2, 3) == 67 and H.doublePercentage(1, 4) == 25)
    REQUIRE(H.highsPause(false) == false and H.highsPause(true, "x") == true)
    H.highsAssert(true, "fine")
    REQUIRE(not pcall(H.highsAssert, false, "broken"))
    REQUIRE(H.intUserDataNotNull(nil, nil, "x") == true and H.doubleUserDataNotNull(nil, {}, "x") == false)

    local fraction, intval = H.fractionality(2.75)
    REQUIRE(fraction == 0.25 and intval == 3)
    fraction, intval = H.fractionality(-2.5)
    REQUIRE(fraction == 0.5 and intval == -3)
    fraction, intval = H.fractionality(0.49999999999999994)
    REQUIRE(intval == 0)
    fraction, intval = H.fractionality(H.HighsCDouble.new(2 ^ 60) + 0.25)
    REQUIRE(fraction:double() == 0.25 and (intval - 2 ^ 60):double() == 0)

    local infeasibility, residual = H.infeasibility(0, -0.5, 1, 1e-7)
    REQUIRE(infeasibility == 0.5 and residual == 0.5)
    infeasibility, residual = H.infeasibility(0, 1.5, 1, 1e-7)
    REQUIRE(infeasibility == 0.5 and residual == 0.5)
    infeasibility, residual = H.infeasibility(0, 0.5, 1, 1e-7)
    REQUIRE(infeasibility == 0 and residual == 0)
    -- within the tolerance: no infeasibility, the residual is capped at the tolerance
    infeasibility, residual = H.infeasibility(0, -5e-8, 1, 1e-7)
    REQUIRE(infeasibility == 0 and residual == 5e-8)
    infeasibility, residual = H.infeasibility(0, -0.5, 1, 0)
    REQUIRE(infeasibility == 0.5 and residual == 0.5)

    -- value distribution with limits 1e-2, 1e-1, 1, 10 (and 100 from rounding the count)
    local distribution = H.HighsValueDistribution.new()
    REQUIRE(H.initialiseValueDistribution("d", "v", 1e-2, 10, 10, distribution))
    -- log(1000) / log(10) + 1 is just below 4 in doubles, and is truncated, as in HiGHS: 3 limits
    REQUIRE(distribution.num_count_ == 3 and distribution.limit_[0] == 1e-2 and distribution.limit_[1] == 1e-1)
    REQUIRE(distribution.limit_.n == 3 and distribution.count_.n == distribution.num_count_ + 1)
    for _, value in ipairs({ 0, 1, -1, 0.001, 0.05, -0.5, 5, 1e9 }) do
        REQUIRE(H.updateValueDistribution(value, distribution))
    end
    REQUIRE(distribution.num_zero_ == 1 and distribution.num_one_ == 2 and distribution.sum_count_ == 8)
    REQUIRE(distribution.count_[0] == 1 and distribution.count_[1] == 1 and distribution.count_[2] == 1)
    REQUIRE(distribution.count_[3] == 2) -- 5 and 1e9 are beyond the last limit
    REQUIRE(distribution.min_value_ == 0 and distribution.max_value_ == 1e9)
    REQUIRE(not H.initialiseValueDistribution("d", "v", 0, 10, 10, distribution))
    REQUIRE(not H.initialiseValueDistribution("d", "v", 10, 1, 10, distribution))
    REQUIRE(H.initialiseValueDistribution("d", "v", 1, 1, 10, distribution) and distribution.num_count_ == 1)

    -- regression through points on y = 2x + 1 and on y = 3 x^2
    local scatter = H.HighsScatterData.new()
    REQUIRE(not H.initialiseScatterData(0, scatter))
    REQUIRE(H.initialiseScatterData(20, scatter))
    REQUIRE(not H.updateScatterData(0, 1, scatter) and not H.updateScatterData(1, -1, scatter))
    local ok, predicted = H.predictFromScatterData(scatter, 3)
    REQUIRE(not ok and predicted == nil)
    for x = 1, 10 do REQUIRE(H.updateScatterData(x, 2 * x + 1, scatter)) end
    REQUIRE(H.regressScatterData(scatter) and scatter.have_regression_coeff_)
    REQUIRE(close(scatter.linear_coeff0_, 1, 1e-9) and close(scatter.linear_coeff1_, 2, 1e-9))
    ok, predicted = H.predictFromScatterData(scatter, 30)
    REQUIRE(ok and close(predicted, 61, 1e-9))
    REQUIRE(not H.computeScatterDataRegressionError(scatter)) -- not full yet
    local power = H.HighsScatterData.new()
    H.initialiseScatterData(8, power)
    for x = 1, 20 do H.updateScatterData(x, 3 * x * x, power) end -- wraps round
    REQUIRE(power.num_point_ == 20 and power.last_point_ == 3)
    REQUIRE(H.regressScatterData(power))
    REQUIRE(close(power.log_coeff0_, 3, 1e-9) and close(power.log_coeff1_, 2, 1e-9))
    ok, predicted = H.predictFromScatterData(power, 5, true)
    REQUIRE(ok and close(predicted, 75, 1e-9))
    REQUIRE(power.num_error_comparison_ == 1 and power.log_regression_error_ < 1e-8)
    REQUIRE(power.linear_regression_error_ > power.log_regression_error_ and power.num_better_log_ == 1)
end)

--------------------------------------------------------------------------
-- HighsMatrixUtils
--------------------------------------------------------------------------
TEST_CASE("package1: assessMatrix", "[package1]", function()
    local function matrix()
        -- [1 0 4; 2 3 0] column-wise: a 2 x 3 matrix
        return vec(0, 2, 3, 4), vec(0, 1, 1, 0), vec(1, 2, 3, 4)
    end
    local start, index, value = matrix()
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 1e-9, 1e15, false) == HighsStatus.kOk)
    REQUIRE(vecEqual(start, vec(0, 2, 3, 4)) and vecEqual(index, vec(0, 1, 1, 0)) and vecEqual(value, vec(1, 2, 3, 4)))
    -- the entry point without partition (that of HighsHessian)
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, start, index, value, 1e-9, 1e15, false) == HighsStatus.kOk)

    -- a small value is taken out with a warning, an explicit zero without one
    start, index, value = matrix()
    value[1] = 1e-12
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 1e-9, 1e15, false) ==
        HighsStatus.kWarning)
    REQUIRE(vecEqual(start, vec(0, 1, 2, 3)) and vecEqual(index, vec(0, 1, 0)) and vecEqual(value, vec(1, 3, 4)))
    start, index, value = matrix()
    value[2] = 0
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 1e-9, 1e15, false) == HighsStatus.kOk)
    REQUIRE(vecEqual(start, vec(0, 2, 2, 3)) and vecEqual(index, vec(0, 1, 0)) and vecEqual(value, vec(1, 2, 4)))
    -- a large value is an error
    start, index, value = matrix()
    value[3] = 1e15
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 1e-9, 1e15, false) ==
        HighsStatus.kError)
    -- an index out of range, a negative index
    start, index, value = matrix()
    index[2] = 2
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 1e-9, 1e15, false) ==
        HighsStatus.kError)
    start, index, value = matrix()
    index[0] = -1
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 1e-9, 1e15, false) ==
        HighsStatus.kError)
    -- a duplicate is an error, or is summed
    start, index, value = matrix()
    index[1] = 0
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 1e-9, 1e15, false) ==
        HighsStatus.kError)
    start, index, value = matrix()
    index[1] = 0
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 1e-9, 1e15, true) == HighsStatus.kOk)
    REQUIRE(vecEqual(start, vec(0, 1, 2, 3)) and vecEqual(index, vec(0, 1, 0)) and vecEqual(value, vec(3, 3, 4)))
    -- duplicates that cancel are summed and then dropped: 1 + -1 is an explicit zero
    start, index, value = matrix()
    index[1] = 0
    value[1] = -1
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 1e-9, 1e15, true) == HighsStatus.kOk)
    REQUIRE(vecEqual(start, vec(0, 0, 1, 2)) and vecEqual(index, vec(1, 0)) and vecEqual(value, vec(3, 4)))
    -- a small value followed by the same index is not a duplicate when duplicates are not summed
    start, index, value = matrix()
    index[1] = 0
    value[0] = 1e-12
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 1e-9, 1e15, false) ==
        HighsStatus.kWarning)
    REQUIRE(vecEqual(index, vec(0, 1, 0)) and vecEqual(value, vec(2, 3, 4)))
    -- starts: not beginning at 0, decreasing, beyond the number of nonzeros
    start, index, value = matrix()
    start[0] = 1
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 0, kHighsInf, false) ==
        HighsStatus.kError)
    start, index, value = matrix()
    start[1], start[2] = 3, 2
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 0, kHighsInf, false) ==
        HighsStatus.kError)
    -- vectors that are too short for the dimensions
    start, index, value = matrix()
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 4, false, start, vec(), index, value, 0, kHighsInf, false) ==
        HighsStatus.kError)
    index.n = 3
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 0, kHighsInf, false) ==
        HighsStatus.kError)
    -- dimensions that were not set
    start, index, value = matrix()
    REQUIRE(H.assessMatrix(nil, "Test", "m", 0, 0, false, start, vec(), index, value, 0, kHighsInf, false) ==
        HighsStatus.kError)
    -- vectors that are longer than needed are trimmed with a warning
    start, index, value = matrix()
    vecPush(start, 99)
    vecPush(index, 99)
    vecPush(value, 99)
    REQUIRE(H.assessMatrix(nil, "Test", "m", 2, 3, false, start, vec(), index, value, 0, kHighsInf, false) ==
        HighsStatus.kWarning)
    REQUIRE(start.n == 4 and index.n == 4 and value.n == 4)

    REQUIRE(H.legalMatrixDimensions(nil, "Test", "m", 3, false, vec(0, 2, 3, 4), vec(), vec(0, 1, 1, 0), vec(1, 2, 3, 4)))
    REQUIRE(not H.legalMatrixDimensions(nil, "Test", "m", -1, false, vec(0), vec(), vec(), vec()))
    REQUIRE(not H.legalMatrixDimensions(nil, "Test", "m", 3, true, vec(0, 2, 3, 4), vec(0, 0), vec(0, 1, 1, 0), vec(1, 2, 3, 4)))
    REQUIRE(not H.legalMatrixDimensions(nil, "Test", "m", 3, false, vec(0, 2, 3, -4), vec(), vec(), vec()))
    start, index, value = vec(0, 2, 3, 4, 7), vec(0, 1, 1, 0, 5, 5), vec(1, 2, 3, 4, 5)
    local p_end = vec(1, 2, 3, 9)
    REQUIRE(H.trimMatrixDimensions(nil, "Test", "m", 3, true, start, p_end, index, value) == HighsStatus.kWarning)
    REQUIRE(start.n == 4 and p_end.n == 3 and index.n == 4 and value.n == 4)
    REQUIRE(H.trimMatrixDimensions(nil, "Test", "m", 3, true, start, p_end, index, value) == HighsStatus.kOk)
end)

--------------------------------------------------------------------------
-- HighsSparseMatrix
--------------------------------------------------------------------------
TEST_CASE("package1: HighsSparseMatrix by hand", "[package1]", function()
    -- A = [1 0 2 0; 0 3 0 4; 5 0 0 6], 3 x 4
    local a = HighsSparseMatrix.new()
    REQUIRE(a:isColwise() and a.num_col_ == 0 and a.start_.n == 1 and a.start_[0] == 0 and a:numNz() == 0)
    REQUIRE(a:formatOk() and a.name_ == "")
    a.num_row_, a.num_col_ = 3, 4
    a.start_ = vec(0, 2, 3, 4, 6)
    a.index_ = vec(0, 2, 1, 0, 1, 2)
    a.value_ = vec(1, 5, 3, 2, 4, 6)
    REQUIRE(a:numNz() == 6 and a:numVec() == 4 and a:vecDim() == 3)

    local r = a:getRowwise()
    REQUIRE(r:isRowwise() and r.format_ == MatrixFormat.kRowwise and r:numVec() == 3 and r:vecDim() == 4)
    REQUIRE(vecEqual(r.start_, vec(0, 2, 4, 6)))
    REQUIRE(vecEqual(r.index_, vec(0, 2, 1, 3, 0, 3)))
    REQUIRE(vecEqual(r.value_, vec(1, 2, 3, 4, 5, 6)))
    REQUIRE(a:isColwise()) -- unchanged
    REQUIRE(not a:equal(r) and a:equivalent(r) and r:equivalent(a))
    local back = r:getColwise()
    REQUIRE(back:equal(a) and back == a)
    local created = HighsSparseMatrix.new()
    created:createRowwise(a)
    REQUIRE(created:equal(r))
    local createdBack = HighsSparseMatrix.new()
    createdBack:createColwise(r)
    REQUIRE(createdBack:equal(a))

    -- the copy is independent
    local copy = a:copy()
    copy.value_[0] = 100
    copy:ensureRowwise()
    REQUIRE(a.value_[0] == 1 and a:isColwise() and copy:isRowwise())
    copy:assign(a)
    REQUIRE(copy:equal(a) and copy.value_ ~= a.value_)
    copy:setFormat(MatrixFormat.kRowwise)
    REQUIRE(copy:equal(r))
    copy:setFormat(MatrixFormat.kColwise)
    REQUIRE(copy:equal(a))

    -- products with x = (1, 2, 3, 4) and y = (1, 2, 3)
    local x, y = vec(1, 2, 3, 4), vec(1, 2, 3)
    for _, m in ipairs({ a, r }) do
        local result = vec()
        m:product(result, x)
        REQUIRE(vecEqual(result, vec(7, 22, 29)))
        m:productQuad(result, x)
        REQUIRE(vecEqual(result, vec(7, 22, 29)))
        m:productTranspose(result, y)
        REQUIRE(vecEqual(result, vec(16, 6, 2, 26)))
        m:productTransposeQuad(result, y)
        REQUIRE(vecEqual(result, vec(16, 6, 2, 26)))
        local acc = vec(1, 1, 1)
        m:alphaProductPlusY(2, x, acc)
        REQUIRE(vecEqual(acc, vec(15, 45, 59)))
        acc = vec(1, 1, 1, 1)
        m:alphaProductPlusY(-1, y, acc, true)
        REQUIRE(vecEqual(acc, vec(-15, -5, -1, -25)))
        -- rows and columns
        local index, value = {}, {}
        REQUIRE(m:getRow(1, index, value) == 2 and index[0] == 1 and index[1] == 3 and value[0] == 3 and value[1] == 4)
        REQUIRE(m:getCol(3, index, value) == 2 and index[0] == 1 and index[1] == 2 and value[0] == 4 and value[1] == 6)
        REQUIRE(m:getCol(1, index, value) == 1 and index[0] == 1 and value[0] == 3)
        local min_value, max_value = m:range(kHighsInf, 0)
        REQUIRE(min_value == 1 and max_value == 6)
        local extreme, min_abs, max_abs = m:hasExtremeValues(1e-9, 1e15)
        REQUIRE(not extreme and min_abs == 1 and max_abs == 6)
        extreme = m:hasExtremeValues(1, 1e15)
        REQUIRE(extreme)
        REQUIRE(m:assessStart(nil) == HighsStatus.kOk and m:assessIndexBounds(nil) == HighsStatus.kOk)
        REQUIRE(m:legalDimensions(nil) and m:trimDimensions(nil) == HighsStatus.kOk)
    end

    -- the quad products keep what the plain ones lose: (1e16, 1, -1e16) . (1, 1, 1) = 1
    local wide = HighsSparseMatrix.new()
    wide.num_row_, wide.num_col_ = 1, 3
    wide.start_, wide.index_, wide.value_ = vec(0, 1, 2, 3), vec(0, 0, 0), vec(1e16, 1, -1e16)
    local result = vec()
    wide:product(result, vec(1, 1, 1))
    REQUIRE(result[0] == 0)
    wide:productQuad(result, vec(1, 1, 1))
    REQUIRE(result[0] == 1)
    local wideRow = wide:getRowwise()
    wideRow:productQuad(result, vec(1, 1, 1))
    REQUIRE(result[0] == 1)
    local tall = HighsSparseMatrix.new()
    tall.num_row_, tall.num_col_ = 3, 1
    tall.start_, tall.index_, tall.value_ = vec(0, 3), vec(0, 1, 2), vec(1e16, 1, -1e16)
    tall:productTransposeQuad(result, vec(1, 1, 1))
    REQUIRE(result[0] == 1)
    tall:getRowwise():productTransposeQuad(result, vec(1, 1, 1))
    REQUIRE(result[0] == 1)

    -- addVec, setEmptyColwise, exactResize, clear
    local e = HighsSparseMatrix.new()
    e:setEmptyColwise(2)
    REQUIRE(e.num_col_ == 2 and e.num_row_ == 0 and vecEqual(e.start_, vec(0, 0, 0)))
    e.num_row_ = 3
    e:addVec(2, { [0] = 0, 2 }, { [0] = 1.5, 2.5 }, 2)
    e:addVec(0, {}, {})
    e:addVec(1, { [0] = 1 }, { [0] = 7 })
    REQUIRE(e.num_col_ == 5 and vecEqual(e.start_, vec(0, 0, 0, 2, 2, 3)))
    REQUIRE(vecEqual(e.index_, vec(0, 2, 1)) and vecEqual(e.value_, vec(3, 5, 7)))
    vecPush(e.start_, 9)
    vecPush(e.index_, 9)
    e:exactResize()
    REQUIRE(e.start_.n == 6 and e.index_.n == 3 and e.value_.n == 3 and e.p_end_.n == 0)
    e.name_ = "named"
    e:clear()
    REQUIRE(e:equal(HighsSparseMatrix.new()) and e.name_ == "")

    -- assess through the matrix: small values go, duplicates are an error
    local small = a:copy()
    small.value_[2] = 1e-12
    REQUIRE(small:assess(nil, 1e-9, 1e15, false) == HighsStatus.kWarning)
    REQUIRE(small:numNz() == 5 and vecEqual(small.start_, vec(0, 2, 2, 3, 5)))
    local options = { small_matrix_value = 1e-9, large_matrix_value = 1e15, log_options = {} }
    small = a:copy()
    small.value_[2] = 1e-12
    REQUIRE(small:assessStructure(options) == HighsStatus.kOk and small:numNz() == 6)
    REQUIRE(small:assessExtremeValues("m", options) == HighsStatus.kWarning)
    REQUIRE(a:assessExtremeValues("m", options) == HighsStatus.kOk)
    REQUIRE(small:assess(options) == HighsStatus.kWarning and small:numNz() == 5)
    small.value_[0] = 1e20
    REQUIRE(small:assessExtremeValues("m", options) == HighsStatus.kError)
    local duplicate = a:copy()
    duplicate.index_[1] = 0
    REQUIRE(duplicate:assess(options) == HighsStatus.kError)
    local bad = a:copy()
    bad.index_[5] = 3
    REQUIRE(bad:assessIndexBounds(nil) == HighsStatus.kError and bad:assess(options, true) == HighsStatus.kError)
    bad = a:copy()
    bad.start_[2] = 1
    REQUIRE(bad:assessStart(nil) == HighsStatus.kError)

    -- scaling
    local s = a:copy()
    s:scaleCol(0, 2)
    s:scaleRow(1, 10)
    REQUIRE(vecEqual(s.value_, vec(2, 10, 30, 2, 40, 6)))
    local sr = r:copy()
    sr:scaleCol(0, 2)
    sr:scaleRow(1, 10)
    REQUIRE(sr:equivalent(s))
    local scale = H.HighsScale.new()
    scale.col, scale.row = vec(2, 4, 8, 16), vec(1, 0.5, 0.25)
    for _, m in ipairs({ a, r }) do
        local scaled = m:copy()
        scaled:applyScale(scale)
        local d = toDense(scaled)
        REQUIRE(d[0][0] == 2 and d[2][0] == 2.5 and d[1][1] == 6 and d[0][2] == 16 and d[1][3] == 32 and d[2][3] == 24)
        scaled:unapplyScale(scale)
        REQUIRE(scaled:equal(m))
        scaled:applyColScale(scale)
        scaled:applyRowScale(scale)
        local both = m:copy()
        both:applyScale(scale)
        REQUIRE(scaled:equal(both))
    end
    -- the largest entry of each column becomes about one, by a power of two
    local c = a:copy()
    local col_scale = {}
    c:considerColScaling(20, col_scale)
    REQUIRE(col_scale[0] == 0.25 and col_scale[1] == 0.25 and col_scale[2] == 0.5 and col_scale[3] == 0.125)
    REQUIRE(vecEqual(c.value_, vec(0.25, 1.25, 0.75, 1, 0.5, 0.75)))
    local rr = r:copy()
    local row_scale = {}
    rr:considerRowScaling(1, row_scale) -- the scale may only be between 1/2 and 2
    REQUIRE(row_scale[0] == 0.5 and row_scale[1] == 0.5 and row_scale[2] == 0.5)
    REQUIRE(vecEqual(rr.value_, vec(0.5, 1, 1.5, 2, 2.5, 3)))
    -- an empty column has scale 1
    local empty = HighsSparseMatrix.new()
    empty:setEmptyColwise(1)
    empty.num_row_ = 2
    empty:considerColScaling(20, col_scale)
    REQUIRE(col_scale[0] == 1)

    -- createSlice: columns 1..2
    local slice = HighsSparseMatrix.new()
    slice:createSlice(a, 1, 2)
    REQUIRE(slice.num_col_ == 2 and slice.num_row_ == 3 and vecEqual(slice.start_, vec(0, 1, 2)))
    REQUIRE(vecEqual(slice.index_, vec(1, 0)) and vecEqual(slice.value_, vec(3, 2)))

    -- computeDot and collectAj, with a slack column beyond num_col_
    REQUIRE(a:computeDot(vec(1, 2, 3), 0) == 16 and a:computeDot(vec(1, 2, 3), 3) == 26)
    REQUIRE(a:computeDot(vec(1, 2, 3), 4 + 1) == 2)
    local column = handMadeHVector(3)
    REQUIRE(a:computeDot(handMadeHVector(3, { [0] = 1, 2, 3 }), 3) == 26)
    a:collectAj(column, 0, 2)
    a:collectAj(column, 3, 1)
    a:collectAj(column, 4 + 1, -4) -- slack of row 1
    local dense = hvectorDense(column)
    REQUIRE(dense[0] == 2 and dense[1] == H.kHighsZero and dense[2] == 16 and column.count == 3)
    REQUIRE(column.array[1] == H.kHighsZero) -- cancelled: 4 - 4, kept in the index with the tiny marker
end)

TEST_CASE("package1: HighsSparseMatrix against a dense reference", "[package1]", function()
    local random = H.HighsRandom.new(31)
    for trial = 1, 60 do
        local num_row, num_col = random:integer(1, 9), random:integer(1, 9)
        local d = randomDense(random, num_row, num_col, 0.1 + 0.8 * random:fraction())
        local a = fromDense(d, num_row, num_col)
        REQUIRE(matrixIs(a, d, num_row, num_col))
        REQUIRE(a:assess(nil, 0, kHighsInf, false) == HighsStatus.kOk)

        -- column-wise to row-wise and back
        local r = a:copy()
        r:ensureRowwise()
        REQUIRE(r:isRowwise() and matrixIs(r, d, num_row, num_col) and r:numNz() == a:numNz())
        REQUIRE(r:assess(nil, 0, kHighsInf, false) == HighsStatus.kOk)
        for i = 0, num_row - 1 do
            for k = r.start_[i] + 1, r.start_[i + 1] - 1 do REQUIRE(r.index_[k - 1] < r.index_[k]) end
        end
        local back = r:copy()
        back:ensureColwise()
        REQUIRE(back:equal(a))
        REQUIRE(a:oppositeFormat():equal(r) and r:oppositeFormat():equal(a))

        -- products
        local x, y = randomVector(random, num_col), randomVector(random, num_row)
        local ax, aty = {}, {}
        for i = 0, num_row - 1 do
            ax[i] = 0
            for j = 0, num_col - 1 do ax[i] = ax[i] + d[i][j] * x[j] end
        end
        for j = 0, num_col - 1 do
            aty[j] = 0
            for i = 0, num_row - 1 do aty[j] = aty[j] + d[i][j] * y[i] end
        end
        for _, m in ipairs({ a, r }) do
            local result = vec()
            m:product(result, x)
            REQUIRE(result.n == num_row)
            for i = 0, num_row - 1 do REQUIRE(close(result[i], ax[i])) end
            m:productQuad(result, x)
            for i = 0, num_row - 1 do REQUIRE(close(result[i], ax[i])) end
            m:productTranspose(result, y)
            REQUIRE(result.n == num_col)
            for j = 0, num_col - 1 do REQUIRE(close(result[j], aty[j])) end
            m:productTransposeQuad(result, y)
            for j = 0, num_col - 1 do REQUIRE(close(result[j], aty[j])) end
            local acc = vecCopy(y)
            m:alphaProductPlusY(-2.5, x, acc)
            for i = 0, num_row - 1 do REQUIRE(close(acc[i], y[i] - 2.5 * ax[i])) end
            acc = vecCopy(x)
            m:alphaProductPlusY(0.5, y, acc, true)
            for j = 0, num_col - 1 do REQUIRE(close(acc[j], x[j] + 0.5 * aty[j])) end
            -- the product with an HVector that returns the nonzeros of the result
            local result_value, result_index = vec(), vec()
            m:productTransposeQuad(result_value, result_index, handMadeHVector(num_row, y))
            local got = {}
            for k = 0, result_index.n - 1 do
                REQUIRE(got[result_index[k]] == nil)
                got[result_index[k]] = result_value[k]
            end
            REQUIRE(result_value.n == result_index.n)
            for j = 0, num_col - 1 do
                if math.abs(aty[j]) > 1e-12 then
                    REQUIRE(got[j] ~= nil and close(got[j], aty[j]))
                else
                    REQUIRE(got[j] == nil)
                end
            end
            -- rows and columns
            local index, value = {}, {}
            for i = 0, num_row - 1 do
                local n = m:getRow(i, index, value)
                local row = {}
                for k = 0, n - 1 do row[index[k]] = value[k] end
                for j = 0, num_col - 1 do REQUIRE((row[j] or 0) == d[i][j]) end
            end
            for j = 0, num_col - 1 do
                local n = m:getCol(j, index, value)
                local col = {}
                for k = 0, n - 1 do col[index[k]] = value[k] end
                for i = 0, num_row - 1 do REQUIRE((col[i] or 0) == d[i][j]) end
                REQUIRE(a:computeDot(y, j) == a:computeDot({ array = y }, j))
                if m:isColwise() then REQUIRE(close(m:computeDot(y, j), aty[j])) end
            end
        end
    end
end)

TEST_CASE("package1: HighsSparseMatrix addCols and addRows against a dense reference", "[package1]", function()
    local random = H.HighsRandom.new(32)
    for trial = 1, 80 do
        local num_row, num_col = random:integer(1, 7), random:integer(1, 7)
        local num_new = random:integer(0, 5)
        local density = random:fraction()
        -- few or many new nonzeros, so that the matrix does and does not change its format
        local newDensity = (trial % 2 == 0) and 0.95 or 0.2 * random:fraction()
        for _, startFormat in ipairs({ MatrixFormat.kColwise, MatrixFormat.kRowwise }) do
            -- columns
            local d = randomDense(random, num_row, num_col, density)
            local extra = randomDense(random, num_row, math.max(num_new, 1), newDensity)
            local a = fromDense(d, num_row, num_col)
            a:setFormat(startFormat)
            local new_cols = fromDense(extra, num_row, num_new)
            local nz = a:numNz()
            a:addCols(new_cols)
            for i = 0, num_row - 1 do
                for j = 0, num_new - 1 do d[i][num_col + j] = extra[i][j] end
            end
            REQUIRE(matrixIs(a, d, num_row, num_col + num_new))
            REQUIRE(a:numNz() == nz + new_cols:numNz())
            REQUIRE(a:assess(nil, 0, kHighsInf, false) == HighsStatus.kOk)
            if startFormat == MatrixFormat.kRowwise and num_new > 0 then
                -- a row-wise matrix turns column-wise if more nonzeros are added than it has
                REQUIRE(a:isColwise() == (new_cols:numNz() > nz))
            end

            -- rows
            d = randomDense(random, num_row, num_col, density)
            extra = randomDense(random, math.max(num_new, 1), num_col, newDensity)
            a = fromDense(d, num_row, num_col)
            a:setFormat(startFormat)
            local new_rows = fromDense(extra, num_new, num_col)
            new_rows:ensureRowwise()
            nz = a:numNz()
            a:addRows(new_rows)
            for i = 0, num_new - 1 do d[num_row + i] = extra[i] end
            REQUIRE(matrixIs(a, d, num_row + num_new, num_col))
            REQUIRE(a:numNz() == nz + new_rows:numNz())
            REQUIRE(a:assess(nil, 0, kHighsInf, false) == HighsStatus.kOk)
            if startFormat == MatrixFormat.kColwise and num_new > 0 then
                REQUIRE(a:isRowwise() == (new_rows:numNz() > nz))
            end
        end
    end
    -- columns without nonzeros, to a matrix without rows
    local a = HighsSparseMatrix.new()
    local new_cols = HighsSparseMatrix.new()
    new_cols:setEmptyColwise(3)
    a:addCols(new_cols)
    REQUIRE(a.num_col_ == 3 and a.num_row_ == 0 and vecEqual(a.start_, vec(0, 0, 0, 0)))
    -- then rows with nonzeros
    local new_rows = fromDense({ [0] = { [0] = 1, 0, 2 }, { [0] = 0, 3, 0 } }, 2, 3)
    new_rows:ensureRowwise()
    a:addRows(new_rows)
    REQUIRE(matrixIs(a, { [0] = { [0] = 1, 0, 2 }, { [0] = 0, 3, 0 } }, 2, 3))
end)

TEST_CASE("package1: HighsSparseMatrix deleteCols and deleteRows against a dense reference", "[package1]", function()
    local random = H.HighsRandom.new(33)
    local function collection(kind, dimension)
        local ic = H.HighsIndexCollection.new()
        local deleted = {}
        if kind == 1 then
            local from = random:integer(dimension)
            local to = random:integer(from - 1, dimension) -- from - 1 is the empty interval
            REQUIRE(H.create(ic, from, to, dimension) == H.kIndexCollectionCreateOk)
            for ix = from, to do deleted[ix] = true end
        elseif kind == 2 then
            local set, n = {}, 0
            for ix = 0, dimension - 1 do
                if random:integer(3) == 0 then
                    set[n] = ix
                    n = n + 1
                    deleted[ix] = true
                end
            end
            if n == 0 then
                set[0], n = dimension - 1, 1
                deleted[dimension - 1] = true
            end
            REQUIRE(H.create(ic, n, set, dimension) == H.kIndexCollectionCreateOk)
        else
            local mask = {}
            for ix = 0, dimension - 1 do
                mask[ix] = random:integer(3) == 0 and 1 or 0
                if mask[ix] == 1 then deleted[ix] = true end
            end
            REQUIRE(H.create(ic, mask, dimension) == H.kIndexCollectionCreateOk)
        end
        return ic, deleted
    end
    for trial = 1, 150 do
        local num_row, num_col = random:integer(1, 9), random:integer(1, 9)
        local d = randomDense(random, num_row, num_col, 0.2 + 0.7 * random:fraction())
        local kind = trial % 3 + 1

        -- columns
        local a = fromDense(d, num_row, num_col)
        local ic, deleted = collection(kind, num_col)
        a:deleteCols(ic)
        local kept, new_num_col = {}, 0
        for i = 0, num_row - 1 do kept[i] = {} end
        for j = 0, num_col - 1 do
            if not deleted[j] then
                for i = 0, num_row - 1 do kept[i][new_num_col] = d[i][j] end
                new_num_col = new_num_col + 1
            end
        end
        REQUIRE(matrixIs(a, kept, num_row, new_num_col))
        REQUIRE(a:assess(nil, 0, kHighsInf, false) == HighsStatus.kOk)

        -- rows
        a = fromDense(d, num_row, num_col)
        ic, deleted = collection(kind, num_row)
        a:deleteRows(ic)
        kept = {}
        local new_num_row = 0
        for i = 0, num_row - 1 do
            if not deleted[i] then
                kept[new_num_row] = d[i]
                new_num_row = new_num_row + 1
            end
        end
        REQUIRE(matrixIs(a, kept, new_num_row, num_col))
        REQUIRE(a:assess(nil, 0, kHighsInf, false) == HighsStatus.kOk)
    end
    -- deleting every column leaves no entries and zero starts
    local a = fromDense({ [0] = { [0] = 1, 2 }, { [0] = 3, 4 } }, 2, 2)
    local all = H.HighsIndexCollection.new()
    H.create(all, 0, 1, 2)
    a:deleteCols(all)
    REQUIRE(a.num_col_ == 0 and a:numNz() == 0 and a.start_.n == 1 and a.index_.n == 0)
end)

TEST_CASE("package1: HighsSparseMatrix PRICE with a hand-made HVector", "[package1]", function()
    local random = H.HighsRandom.new(34)
    for trial = 1, 120 do
        local num_row, num_col = random:integer(1, 10), random:integer(1, 12)
        local d = randomDense(random, num_row, num_col, 0.1 + 0.6 * random:fraction())
        local a = fromDense(d, num_row, num_col)
        local r = a:getRowwise()
        -- a sparse row vector y, and y' A by the dense matrix
        local y = {}
        for i = 0, num_row - 1 do y[i] = (random:integer(3) == 0) and random:real(-2, 2) or 0 end
        local expected = {}
        for j = 0, num_col - 1 do
            expected[j] = 0
            for i = 0, num_row - 1 do expected[j] = expected[j] + y[i] * d[i][j] end
        end
        local function check(result, columns)
            local dense = hvectorDense(result)
            for j = 0, num_col - 1 do
                if columns == nil or columns[j] then
                    REQUIRE(close(dense[j], expected[j], 1e-11))
                else
                    REQUIRE(dense[j] == 0)
                end
            end
        end
        for _, quad in ipairs({ false, true }) do
            local column = handMadeHVector(num_row, y)
            local result = handMadeHVector(num_col)
            a:priceByColumn(quad, result, column)
            check(result)

            result = handMadeHVector(num_col)
            r:priceByRow(quad, result, column)
            check(result)
            REQUIRE(result.index.n == num_col)

            -- with the switch to the dense loop: at once, never, and on the way
            for _, densities in ipairs({ { 1, 0 }, { -kHighsInf, kHighsInf }, { 0, 0.3 }, { 0.05, 0.1 } }) do
                result = handMadeHVector(num_col)
                r:priceByRowWithSwitch(quad, result, column, densities[1], 0, densities[2])
                check(result)
            end

            -- the partitioned matrix prices the columns in the partition only
            local in_partition, partition = {}, {}
            for j = 0, num_col - 1 do
                in_partition[j] = random:integer(2)
                partition[j] = in_partition[j] == 1
            end
            local p = HighsSparseMatrix.new()
            p:createRowwisePartitioned(a, in_partition)
            REQUIRE(p.format_ == MatrixFormat.kRowwisePartitioned and p:isRowwise() and p.p_end_.n == num_row)
            REQUIRE(matrixIs(p, d, num_row, num_col) and p:debugPartitionOk(in_partition))
            REQUIRE(p:assess(nil, 0, kHighsInf, false) == HighsStatus.kOk)
            result = handMadeHVector(num_col)
            p:priceByRow(quad, result, column)
            check(result, partition)
            result = handMadeHVector(num_col)
            p:priceByRowWithSwitch(quad, result, column, 1, 0, 0)
            check(result, partition)

            -- update: one column enters the partition and one leaves it
            local var_in, var_out
            for j = 0, num_col - 1 do
                if partition[j] and not var_in then var_in = j end
                if not partition[j] and not var_out then var_out = j end
            end
            if var_in and var_out then
                -- var_in becomes basic (leaves the partition of nonbasic columns), var_out the reverse
                p:update(var_in, var_out, a)
                in_partition[var_in], in_partition[var_out] = 0, 1
                partition[var_in], partition[var_out] = false, true
                REQUIRE(matrixIs(p, d, num_row, num_col) and p:debugPartitionOk(in_partition))
                result = handMadeHVector(num_col)
                p:priceByRow(quad, result, column)
                check(result, partition)
                in_partition[var_in] = 1
                -- a wrong mask is noticed, if the column has entries at all
                REQUIRE(p:debugPartitionOk(in_partition) == (a.start_[var_in] == a.start_[var_in + 1]))
            end
            -- without a mask every column is in the partition
            local whole = HighsSparseMatrix.new()
            whole:createRowwisePartitioned(a)
            for i = 0, num_row - 1 do REQUIRE(whole.p_end_[i] == whole.start_[i + 1]) end
            result = handMadeHVector(num_col)
            whole:priceByRow(quad, result, column)
            check(result)
        end
    end
    -- quad precision PRICE keeps what the plain one loses: columns (1e16, 1, -1e16) priced with (1, 1, 1)
    local tall = HighsSparseMatrix.new()
    tall.num_row_, tall.num_col_ = 3, 2
    tall.start_, tall.index_, tall.value_ = vec(0, 3, 4), vec(0, 1, 2, 1), vec(1e16, 1, -1e16, 2)
    local ones = handMadeHVector(3, { [0] = 1, 1, 1 })
    local result = handMadeHVector(2)
    tall:priceByColumn(false, result, ones)
    REQUIRE(hvectorDense(result)[0] == 0 and hvectorDense(result)[1] == 2)
    result = handMadeHVector(2)
    tall:priceByColumn(true, result, ones)
    REQUIRE(hvectorDense(result)[0] == 1 and hvectorDense(result)[1] == 2)
    local wide = tall:getRowwise()
    result = handMadeHVector(2)
    wide:priceByRow(true, result, ones)
    REQUIRE(hvectorDense(result)[0] == 1 and hvectorDense(result)[1] == 2)
    result = handMadeHVector(2)
    wide:priceByRowWithSwitch(true, result, ones, 1, 0, 0)
    REQUIRE(hvectorDense(result)[0] == 1 and hvectorDense(result)[1] == 2)
end)

--------------------------------------------------------------------------
-- HighsLp
--------------------------------------------------------------------------
-- min x0 + 2 x1 + 3 x2 + 10   s.t.  1 <= x0 + x2 <= 5,  2 x1 - x2 = 4,  x0 in [0, 4], x1 >= 0 integer, x2 free
local function smallLp()
    local lp = H.HighsLp.new()
    lp.num_col_, lp.num_row_ = 3, 2
    lp.col_cost_ = vec(1, 2, 3)
    lp.col_lower_ = vec(0, 0, -kHighsInf)
    lp.col_upper_ = vec(4, kHighsInf, kHighsInf)
    lp.row_lower_ = vec(1, 4)
    lp.row_upper_ = vec(5, 4)
    lp.offset_ = 10
    lp.a_matrix_.num_col_, lp.a_matrix_.num_row_ = 3, 2
    lp.a_matrix_.start_ = vec(0, 1, 2, 4)
    lp.a_matrix_.index_ = vec(0, 1, 0, 1)
    lp.a_matrix_.value_ = vec(1, 2, 1, -1)
    lp.integrality_ = vec(H.HighsVarType.kContinuous, H.HighsVarType.kInteger, H.HighsVarType.kContinuous)
    lp.col_names_ = vec("x0", "x1", "x2")
    lp.row_names_ = vec("r0", "r1")
    lp.model_name_ = "small"
    return lp
end

TEST_CASE("package1: HighsLp", "[package1]", function()
    local empty = H.HighsLp.new()
    REQUIRE(empty.num_col_ == 0 and empty.num_row_ == 0 and empty:isEmpty() and not empty:isMip())
    REQUIRE(empty.sense_ == H.ObjSense.kMinimize and empty.offset_ == 0 and empty.cost_row_location_ == -1)
    REQUIRE(empty.a_matrix_.name_ == "HighsLp::a_matrix_" and empty.a_matrix_:isColwise() and empty:isColwise())
    REQUIRE(empty.scale_.strategy == H.kSimplexScaleStrategyOff and not empty.scale_.has_scaling)
    REQUIRE(empty.fme_obj_col_ == -1 and not empty.is_scaled_ and not empty.is_moved_ and not empty:hasMods())
    REQUIRE(empty:legalDimensions("empty", nil) and empty.mods_:isClear() and empty.col_hash_:size() == 0)

    local lp = smallLp()
    REQUIRE(not lp:isEmpty() and lp:isMip() and lp:numNz() == 4 and not lp:hasSemiVariables())
    REQUIRE(lp:legalDimensions("small", nil) and lp:okNames())
    REQUIRE(lp:objectiveValue(vec(1, 2, 3)) == 24)
    REQUIRE(lp:objectiveCDoubleValue(vec(1, 2, 3)):double() == 24)
    -- compensated: 1e16 + 1 - 1e16 + 10
    local wide = smallLp()
    wide.col_cost_ = vec(1e16, 1, -1e16)
    REQUIRE(wide:objectiveValue(vec(1, 1, 1)) == 11)
    REQUIRE(not lp:hasInfiniteCost(kHighsInf) and lp:hasInfiniteCost(3) and not lp:needsMods(kHighsInf))
    lp.integrality_[2] = H.HighsVarType.kSemiContinuous
    REQUIRE(lp:hasSemiVariables() and lp:needsMods(kHighsInf))
    lp.integrality_[2] = H.HighsVarType.kContinuous

    -- copies and equality
    local copy = lp:copy()
    REQUIRE(copy:equal(lp) and copy == lp and copy.col_cost_ ~= lp.col_cost_ and copy.a_matrix_ ~= rawget(lp, "x"))
    copy.col_cost_[0] = 9
    REQUIRE(lp.col_cost_[0] == 1 and not copy:equal(lp) and not copy:equalVectors(lp) and copy:equalNames(lp))
    copy = lp:copy()
    copy.col_names_[1] = "y"
    REQUIRE(not copy:equal(lp) and copy:equalButForNames(lp) and not copy:equalNames(lp))
    copy = lp:copy()
    copy.a_matrix_.value_[3] = 1
    REQUIRE(not copy:equal(lp) and copy:equalVectors(lp) and not copy:equalButForScalingAndNames(lp))
    copy = lp:copy()
    copy.scale_.cost = 2
    REQUIRE(not copy:equalButForNames(lp) and copy:equalButForScalingAndNames(lp) and not copy:equalScaling(lp))
    copy:assign(lp)
    REQUIRE(copy:equal(lp))

    -- formats
    copy:ensureRowwise()
    REQUIRE(copy:isRowwise() and not copy:equal(lp) and copy.a_matrix_:equivalent(lp.a_matrix_))
    copy:setFormat(MatrixFormat.kColwise)
    REQUIRE(copy:isColwise() and copy.a_matrix_:equal(lp.a_matrix_))
    copy:setMatrixDimensions()
    copy.num_col_ = 2
    REQUIRE(not copy:legalDimensions("wrong", nil)) -- the matrix still has three columns

    -- scaling: applied and taken back
    local scaled = lp:copy()
    scaled.scale_.has_scaling = true
    scaled.scale_.num_col, scaled.scale_.num_row = 3, 2
    scaled.scale_.col, scaled.scale_.row = vec(2, 4, 0.5), vec(0.25, 8)
    REQUIRE(scaled:legalDimensions("scaled", nil))
    scaled:applyScale()
    REQUIRE(scaled.is_scaled_)
    REQUIRE(vecEqual(scaled.col_cost_, vec(2, 8, 1.5)) and vecEqual(scaled.col_upper_, vec(2, kHighsInf, kHighsInf)))
    REQUIRE(vecEqual(scaled.row_lower_, vec(0.25, 32)) and vecEqual(scaled.row_upper_, vec(1.25, 32)))
    REQUIRE(vecEqual(scaled.a_matrix_.value_, vec(0.5, 64, 0.125, -4)))
    scaled:applyScale() -- a second time does nothing
    REQUIRE(vecEqual(scaled.col_cost_, vec(2, 8, 1.5)))
    -- the scaled LP has the same objective at the scaled point x / col_scale
    REQUIRE(scaled:objectiveValue(vec(1 / 2, 2 / 4, 3 / 0.5)) == 24)
    scaled:unapplyScale()
    REQUIRE(not scaled.is_scaled_ and scaled:equalButForScalingAndNames(lp))
    scaled:applyScale()
    scaled:clearScaling()
    REQUIRE(scaled:equalButForNames(lp) and scaled.scale_.col.n == 0)
    scaled.scale_.has_scaling = true
    REQUIRE(not scaled:legalDimensions("scaled", nil)) -- scaling without factors
    scaled:resetScale()
    REQUIRE(scaled:legalDimensions("scaled", nil))
    -- moveBackLpAndUnapplyScaling takes the other LP over
    local moved = lp:copy()
    moved.is_moved_ = true
    local source = lp:copy()
    source.col_cost_[0] = 5
    moved:moveBackLpAndUnapplyScaling(source)
    REQUIRE(moved.col_cost_[0] == 5 and moved.is_moved_ == false)

    -- deleting columns and rows, with names and integrality
    local ic = H.HighsIndexCollection.new()
    H.create(ic, 1, { [0] = 1 }, 3)
    local less = lp:copy()
    less:deleteCols(ic)
    REQUIRE(less.num_col_ == 2 and less.a_matrix_.num_col_ == 2 and less:legalDimensions("less", nil))
    REQUIRE(vecEqual(less.col_cost_, vec(1, 3)) and vecEqual(less.col_names_, vec("x0", "x2")))
    REQUIRE(vecEqual(less.integrality_, vec(0, 0)) and not less:isMip())
    REQUIRE(vecEqual(less.col_lower_, vec(0, -kHighsInf)) and vecEqual(less.col_upper_, vec(4, kHighsInf)))
    REQUIRE(vecEqual(less.a_matrix_.start_, vec(0, 1, 3)) and vecEqual(less.a_matrix_.value_, vec(1, 1, -1)))
    ic = H.HighsIndexCollection.new()
    H.create(ic, 0, 0, 2)
    less:deleteRows(ic)
    REQUIRE(less.num_row_ == 1 and less.a_matrix_.num_row_ == 1 and less:legalDimensions("less", nil))
    REQUIRE(vecEqual(less.row_lower_, vec(4)) and vecEqual(less.row_names_, vec("r1")))
    REQUIRE(vecEqual(less.a_matrix_.start_, vec(0, 0, 1)) and vecEqual(less.a_matrix_.index_, vec(0)))
    REQUIRE(vecEqual(less.a_matrix_.value_, vec(-1)))
    -- an empty interval deletes nothing
    ic = H.HighsIndexCollection.new()
    H.create(ic, 1, 0, 2)
    REQUIRE(lp:copy():deleteColsFromVectors(ic) == 3 and lp:copy():deleteRowsFromVectors(ic) == 2)
    -- a mask
    ic = H.HighsIndexCollection.new()
    H.create(ic, { [0] = 1, 0, 1 }, 3)
    less = lp:copy()
    less:deleteCols(ic)
    REQUIRE(less.num_col_ == 1 and vecEqual(less.col_names_, vec("x1")) and less:isMip())
    REQUIRE(vecEqual(less.a_matrix_.start_, vec(0, 1)) and vecEqual(less.a_matrix_.value_, vec(2)))

    -- trimDimensions and exactResize
    local long = lp:copy()
    vecPush(long.col_cost_, 7)
    vecPush(long.row_upper_, 7)
    vecPush(long.col_names_, "extra")
    vecPush(long.integrality_, 1)
    vecPush(long.a_matrix_.value_, 7)
    REQUIRE(long:legalDimensions("long", nil))
    REQUIRE(long:trimDimensions(nil) == HighsStatus.kWarning)
    REQUIRE(long:equal(lp) and long.a_matrix_.value_.n == 4 and long:trimDimensions(nil) == HighsStatus.kOk)
    vecPush(long.col_upper_, 7)
    vecPush(long.a_matrix_.index_, 7)
    long:exactResize()
    REQUIRE(long:equal(lp) and long.col_upper_.n == 3 and long.a_matrix_.index_.n == 4)
    local short = lp:copy()
    short.col_lower_.n = 2
    REQUIRE(not short:legalDimensions("short", nil))
    short = lp:copy()
    short.row_names_.n = 1
    REQUIRE(not short:legalDimensions("short", nil) and not short:okNames())
    short = lp:copy()
    short.col_names_[1] = "has space"
    REQUIRE(not short:okNames())
    short.col_names_[1] = ""
    REQUIRE(not short:okNames())
    short = lp:copy()
    short.num_row_ = -1
    REQUIRE(not short:legalDimensions("short", nil))
    short = lp:copy()
    short.a_matrix_.format_ = MatrixFormat.kRowwisePartitioned
    REQUIRE(not short:legalDimensions("short", nil))

    -- modifications are undone
    local mods = lp:copy()
    mods.integrality_ = vec(H.HighsVarType.kContinuous, H.HighsVarType.kInteger, H.HighsVarType.kSemiContinuous)
    mods.col_lower_[2], mods.col_upper_[2] = 0, 1e5
    local before = mods:copy()
    -- column 0, semi-continuous with zero lower bound, was made continuous; column 1 semi-integer made integer
    before.integrality_[0], before.integrality_[1] = H.HighsVarType.kSemiContinuous, H.HighsVarType.kSemiInteger
    vecPush(mods.mods_.save_non_semi_variable_index, 0)
    vecPush(mods.mods_.save_non_semi_variable_index, 1)
    -- column 2 had its lower bound relaxed and its upper bound tightened
    before.col_lower_[2], before.col_upper_[2] = 1, 1e7
    vecPush(mods.mods_.save_relaxed_semi_variable_lower_bound_index, 2)
    vecPush(mods.mods_.save_relaxed_semi_variable_lower_bound_value, 1)
    vecPush(mods.mods_.save_tightened_semi_variable_upper_bound_index, 2)
    vecPush(mods.mods_.save_tightened_semi_variable_upper_bound_value, 1e7)
    REQUIRE(mods:hasMods() and not mods.mods_:isClear())
    mods:unapplyMods()
    REQUIRE(not mods:hasMods() and mods.mods_:isClear() and mods:equal(before))
    REQUIRE(vecEqual(mods.integrality_, before.integrality_))
    -- an inconsistent semi-variable that was fixed
    vecPush(mods.mods_.save_inconsistent_semi_variable_index, 0)
    vecPush(mods.mods_.save_inconsistent_semi_variable_lower_bound_value, 3)
    vecPush(mods.mods_.save_inconsistent_semi_variable_upper_bound_value, 2)
    vecPush(mods.mods_.save_inconsistent_semi_variable_type, H.HighsVarType.kSemiInteger)
    mods:unapplyMods()
    REQUIRE(mods.col_lower_[0] == 3 and mods.col_upper_[0] == 2 and mods.integrality_[0] == H.HighsVarType.kSemiInteger)

    -- clear gives the empty LP back (but for the name of the matrix, as in HiGHS)
    lp:clear()
    empty.a_matrix_.name_ = ""
    REQUIRE(lp:equal(empty) and lp.a_matrix_.name_ == "" and lp.col_names_.n == 0 and lp.integrality_.n == 0)
    lp:setEmptyColwise(4)
    REQUIRE(lp.a_matrix_.num_col_ == 4 and lp.a_matrix_.start_.n == 5)
end)

TEST_CASE("package1: HighsNameHash", "[package1]", function()
    local hash = H.HighsNameHash.new()
    local names = vec("a", "b", "c", "b", "b", "a")
    hash:form(names)
    REQUIRE(hash:size() == 3 and hash:ok(names))
    -- a unique name has its index, a duplicated one minus the number of extra copies
    REQUIRE(hash.name2index.c == 2 and hash.name2index.a == -1 and hash.name2index.b == -2)
    REQUIRE(hash.name2index.z == nil)
    REQUIRE(hash:hasDuplicate(names) and hash:size() == 0)
    REQUIRE(not hash:hasDuplicate(vec("a", "b", "c")) and not hash:hasDuplicate(vec()))
    -- addName does nothing while the hash is not formed
    hash:addName(0, "x")
    REQUIRE(hash:size() == 0)
    names = vec("a", "b")
    hash:form(names)
    hash:addName(2, "c")
    REQUIRE(hash.name2index.c == 2 and hash:size() == 3)
    REQUIRE(not hash:addNameFindsDuplicate(3, "d") and hash:addNameFindsDuplicate(4, "a"))
    REQUIRE(hash.name2index.a == -1 and hash:addNameFindsDuplicate(5, "a") and hash.name2index.a == -2)
    REQUIRE(hash:ok(vec("a", "b", "c", "d", "a", "a")) and not hash:ok(vec("a", "b", "c", "d")))
    REQUIRE(not hash:ok(vec("a", "b", "c", "d", "a", "a", "e")))
    -- renaming: one of the three "a" becomes "e", then the unique "b" becomes "c"
    REQUIRE(not hash:updateFindsDuplicate(0, "a", "e"))
    REQUIRE(hash.name2index.a == -1 and hash.name2index.e == 0)
    REQUIRE(hash:updateFindsDuplicate(1, "b", "c"))
    REQUIRE(hash.name2index.b == nil and hash.name2index.c == -1)
    REQUIRE(hash:ok(vec("e", "c", "c", "d", "a", "a")))
    hash:clear()
    REQUIRE(hash:size() == 0)
end)

--------------------------------------------------------------------------
-- HighsHessian, HessianOracle, HighsModel
--------------------------------------------------------------------------
-- Q = [5 1 0 -1 2; 1 4 0 0 1; 0 0 3 -1 0; -1 0 -1 4 0; 2 1 0 0 5], as in TestHighsHessian
local Q = { [0] = { [0] = 5, 1, 0, -1, 2 }, { [0] = 1, 4, 0, 0, 1 }, { [0] = 0, 0, 3, -1, 0 }, { [0] = -1, 0, -1, 4, 0 },
    { [0] = 2, 1, 0, 0, 5 } }

local function triangularHessian()
    local hessian = H.HighsHessian.new()
    hessian.dim_ = 5
    hessian.format_ = H.HessianFormat.kTriangular
    hessian.start_ = vec(0, 4, 6, 8, 9, 10)
    hessian.index_ = vec(0, 1, 3, 4, 1, 4, 2, 3, 3, 4)
    hessian.value_ = vec(5, 1, -1, 2, 4, 1, 3, -1, 4, 5)
    return hessian
end

local function squareHessian()
    local hessian = H.HighsHessian.new()
    hessian.dim_ = 5
    hessian.format_ = H.HessianFormat.kSquare
    hessian.start_ = vec(0, 4, 7, 9, 12, 15)
    hessian.index_ = vec(0, 1, 3, 4, 0, 1, 4, 2, 3, 0, 2, 3, 0, 1, 4)
    hessian.value_ = vec(5, 1, -1, 2, 1, 4, 1, 3, -1, -1, -1, 4, 2, 1, 5)
    return hessian
end

TEST_CASE("package1: HighsHessian", "[package1]", function()
    local empty = H.HighsHessian.new()
    REQUIRE(empty.dim_ == 0 and empty:dim() == 0 and empty:isEmpty() and empty:empty() and empty:numNz() == 0)
    REQUIRE(empty.format_ == H.HessianFormat.kTriangular and empty:formatOk() and not empty:isOracle())
    REQUIRE(empty.name_ == "Hessian" and empty.start_.n == 1 and empty.start_[0] == 0)

    local triangular, square = triangularHessian(), squareHessian()
    REQUIRE(triangular:numNz() == 10 and square:numNz() == 15 and triangular:dim() == 5 and not triangular:isEmpty())
    REQUIRE(triangular:legalDimensions(nil) and square:legalDimensions(nil))
    local x = vec(1, -2, 3, 0.5, -1)
    local qx, xqx = {}, 0
    for i = 0, 4 do
        qx[i] = 0
        for j = 0, 4 do qx[i] = qx[i] + Q[i][j] * x[j] end
        xqx = xqx + x[i] * qx[i]
    end
    for _, hessian in ipairs({ triangular, square }) do
        local product = vec()
        hessian:product(x, product)
        REQUIRE(product.n == 5)
        for i = 0, 4 do REQUIRE(product[i] == qx[i]) end
        REQUIRE(hessian:objectiveValue(x) == 0.5 * xqx)
        local y = vec(1, 1, 1, 1, 1)
        hessian:alphaProductPlusY(2, x, y)
        for i = 0, 4 do REQUIRE(y[i] == 1 + 2 * qx[i]) end
        REQUIRE(not hessian:isDiagonal())
        REQUIRE(hessian:scaleOk(0, 1e-9, 1e15) and hessian:scaleOk(3, 1e-9, 1e15))
        REQUIRE(not hessian:scaleOk(60, 1e-9, 1e15) and not hessian:scaleOk(-40, 1e-9, 1e15))
    end
    REQUIRE(triangular:objectiveCDoubleValue(x):double() == 0.5 * xqx)
    -- diagonal() takes the first entry of the column: for the triangular format
    for i = 0, 4 do REQUIRE(triangular:diagonal(i) == Q[i][i] and triangular:diag(i) == Q[i][i]) end
    -- the triangular Hessian as a square one is the square Hessian
    local toSquare = triangular:toSquare()
    REQUIRE(toSquare.format_ == H.HessianFormat.kSquare and toSquare:numNz() == 15)
    local dense = {}
    for i = 0, 4 do
        dense[i] = {}
        for j = 0, 4 do dense[i][j] = 0 end
    end
    for j = 0, 4 do
        REQUIRE(toSquare.index_[toSquare.start_[j]] == j) -- the diagonal entry is first
        for k = toSquare.start_[j], toSquare.start_[j + 1] - 1 do dense[toSquare.index_[k]][j] = toSquare.value_[k] end
    end
    REQUIRE(denseEqual(dense, Q, 5, 5))
    REQUIRE(square:toSquare():equal(square) and square:toSquare() ~= rawget(square, "x"))
    -- copies
    local copy = triangular:copy()
    REQUIRE(copy:equal(triangular) and copy == triangular)
    copy.value_[0] = 6
    REQUIRE(not copy:equal(triangular) and triangular.value_[0] == 5)
    copy:assign(triangular)
    REQUIRE(copy:equal(triangular))
    -- a diagonal Hessian
    local diagonal = H.HighsHessian.new()
    diagonal.dim_ = 3
    diagonal.start_, diagonal.index_, diagonal.value_ = vec(0, 1, 2, 3), vec(0, 1, 2), vec(2, 0, 4)
    REQUIRE(diagonal:isDiagonal() and diagonal:objectiveValue(vec(1, 5, 2)) == 9)
    REQUIRE(not diagonal:scaleOk(0, 1e-9, 1e15)) -- the explicit zero is below the small value

    -- deleting columns 1 and 3 leaves the rows and columns 0, 2, 4: [5 0 2; 0 3 0; 2 0 5]
    local ic = H.HighsIndexCollection.new()
    H.create(ic, 2, { [0] = 1, 3 }, 5)
    local less = triangular:copy()
    less:deleteCols(ic)
    REQUIRE(less.dim_ == 3 and vecEqual(less.start_, vec(0, 2, 3, 4)))
    REQUIRE(vecEqual(less.index_, vec(0, 2, 1, 2)) and vecEqual(less.value_, vec(5, 2, 3, 5)))
    -- by mask, and an interval at the end
    ic = H.HighsIndexCollection.new()
    H.create(ic, { [0] = 0, 1, 0, 1, 0 }, 5)
    local byMask = triangular:copy()
    byMask:deleteCols(ic)
    REQUIRE(byMask:equal(less))
    ic = H.HighsIndexCollection.new()
    H.create(ic, 2, 4, 5)
    less = triangular:copy()
    less:deleteCols(ic)
    REQUIRE(less.dim_ == 2 and vecEqual(less.start_, vec(0, 2, 3)) and vecEqual(less.value_, vec(5, 1, 4)))
    -- deleting all that is nonzero clears the Hessian
    ic = H.HighsIndexCollection.new()
    H.create(ic, 0, 0, 3)
    local single = H.HighsHessian.new()
    single.dim_ = 3
    single.start_, single.index_, single.value_ = vec(0, 1, 2, 3), vec(0, 1, 2), vec(2, 0, 0)
    single:deleteCols(ic)
    REQUIRE(single.dim_ == 0 and single:numNz() == 0)

    -- exactResize and trimDimensions
    local long = triangular:copy()
    vecPush(long.start_, 99)
    vecPush(long.value_, 99)
    REQUIRE(long:trimDimensions(nil) == HighsStatus.kWarning and long.start_.n == 6 and long.value_.n == 10)
    vecPush(long.index_, 99)
    long:exactResize()
    REQUIRE(long:equal(triangular) and long.index_.n == 10)
    long:clear()
    REQUIRE(long:equal(empty))
end)

TEST_CASE("package1: HessianOracle", "[package1]", function()
    -- an oracle for Q that provides all three calls, or only the product
    local calls = {}
    local function oracleFor(matrix, dim, productOnly)
        return function(call_type, x_num_entries, x_index, x_value, hessian_x_index, hessian_x_value, data)
            calls[call_type] = (calls[call_type] or 0) + 1
            REQUIRE(data == "user data")
            if call_type == H.kHessianOracleCallTypeProduct then
                for i = 0, dim - 1 do hessian_x_value[i] = 0 end
                if x_index then
                    for k = 0, x_num_entries - 1 do
                        local j = x_index[k]
                        for i = 0, dim - 1 do hessian_x_value[i] = hessian_x_value[i] + matrix[i][j] * x_value[j] end
                    end
                elseif x_num_entries ~= 0 then
                    for j = 0, dim - 1 do
                        for i = 0, dim - 1 do hessian_x_value[i] = hessian_x_value[i] + matrix[i][j] * x_value[j] end
                    end
                end
                return 0
            end
            if productOnly then return 1 end
            if call_type == H.kHessianOracleCallTypeEntry then
                hessian_x_value[0] = matrix[hessian_x_index[0]][x_index[0]]
                return 0
            end
            local col, n = x_index[0], 0
            for i = 0, dim - 1 do
                if matrix[i][col] ~= 0 then
                    hessian_x_index[n] = i
                    hessian_x_value[n] = matrix[i][col]
                    n = n + 1
                end
            end
            return 0, n
        end
    end
    for _, productOnly in ipairs({ false, true }) do
        local hessian = H.HighsHessian.new()
        REQUIRE(hessian:checkOracle(nil, true) == HighsStatus.kError) -- no oracle
        hessian.oracle_.dim_ = 5
        hessian.oracle_.call_ = oracleFor(Q, 5, productOnly)
        hessian.oracle_.data_ = "user data"
        local oracle = hessian.oracle_
        REQUIRE(hessian:isOracle() and oracle:isValid() and oracle:hasProductCall())
        REQUIRE(hessian:dim() == 5 and hessian.dim_ == 0 and hessian:numNz() == 0 and not hessian:isEmpty())
        REQUIRE(oracle:entry(0, 3) == -1 and oracle:entry(4, 1) == 1 and oracle:diagonal(2) == 3)
        REQUIRE(hessian:diagonal(4) == 5)
        local index, value = vecNew(5, 0), vecNew(5, 0)
        local n = oracle:getPackedColumn(1, index, value)
        REQUIRE(n == 3 and index[0] == 0 and index[1] == 1 and index[2] == 4)
        REQUIRE(value[0] == 1 and value[1] == 4 and value[2] == 1)
        n = oracle:getScatteredColumn(3, index, value)
        REQUIRE(n == 3 and value[0] == -1 and value[1] == 0 and value[2] == -1 and value[3] == 4 and value[4] == 0)
        local x, product = vec(1, -2, 3, 0.5, -1), vec()
        hessian:product(x, product)
        local expected = vec()
        triangularHessian():product(x, expected)
        REQUIRE(vecEqual(product, expected))
        REQUIRE(hessian:objectiveValue(x) == triangularHessian():objectiveValue(x))
        -- a sparse product: only the entries listed in x_index count
        local sparse = vecNew(5, 0)
        oracle:product(2, { [0] = 1, 3 }, x, sparse)
        for i = 0, 4 do REQUIRE(sparse[i] == Q[i][1] * x[1] + Q[i][3] * x[3]) end
        REQUIRE(hessian:checkOracle(nil, false) == HighsStatus.kOk)
        REQUIRE(hessian:checkOracle(nil, true) == HighsStatus.kOk)
        -- the explicit Hessian formed from the oracle is the triangular one
        hessian:formFromOracle()
        REQUIRE(hessian.dim_ == 5 and hessian.format_ == H.HessianFormat.kTriangular)
        REQUIRE(hessian:equal(triangularHessian()))
        -- multiplier and shift: Q' = -Q + 0.5 I
        oracle.multiplier_, oracle.shift_ = -1, 0.5
        REQUIRE(oracle:entry(0, 3) == 1 and oracle:entry(2, 2) == -2.5)
        n = oracle:getPackedColumn(1, index, value)
        if productOnly then
            -- AS IN HiGHS: without a column call the column comes from product(), which scales and
            -- shifts, and getPackedColumn then scales and shifts again: -(-Q + 0.5 I) + 0.5 I
            REQUIRE(n == 3 and value[0] == 1 and value[1] == 4 and value[2] == 1)
        else
            REQUIRE(n == 3 and value[0] == -1 and value[1] == -3.5 and value[2] == -1)
        end
        local shifted = vecNew(5, 0)
        oracle:product(x, shifted)
        for i = 0, 4 do REQUIRE(shifted[i] == -expected[i] + 0.5 * x[i]) end
        -- copies share the callback, clear takes the oracle away
        local copy = hessian:copy()
        REQUIRE(copy:isOracle() and copy.oracle_ ~= oracle and copy.oracle_.shift_ == 0.5)
        hessian:clear()
        REQUIRE(not hessian:isOracle() and oracle.multiplier_ == 1 and oracle.shift_ == 0 and oracle.dim_ == 0)
        REQUIRE(not oracle:hasProductCall())
    end
    REQUIRE(calls[H.kHessianOracleCallTypeEntry] > 0 and calls[H.kHessianOracleCallTypeColumn] > 0)

    -- an asymmetric oracle fails the check; an asymmetry within the tolerance is a warning
    local asymmetric = {}
    for i = 0, 4 do
        asymmetric[i] = {}
        for j = 0, 4 do asymmetric[i][j] = Q[i][j] end
    end
    asymmetric[0][1] = 1.5
    local hessian = H.HighsHessian.new()
    hessian.oracle_.dim_, hessian.oracle_.call_, hessian.oracle_.data_ = 5, oracleFor(asymmetric, 5, false), "user data"
    REQUIRE(hessian:checkOracle(nil, false) == HighsStatus.kError and hessian:checkOracle(nil, true) == HighsStatus.kError)
    asymmetric[0][1] = 1 + 1e-12
    REQUIRE(hessian:checkOracle(nil, false) == HighsStatus.kWarning)
    -- an oracle whose product is wrong
    local wrong = oracleFor(Q, 5, false)
    hessian.oracle_.call_ = function(call_type, x_num_entries, x_index, x_value, hessian_x_index, hessian_x_value, data)
        local status, n = wrong(call_type, x_num_entries, x_index, x_value, hessian_x_index, hessian_x_value, data)
        if call_type == H.kHessianOracleCallTypeProduct and x_num_entries ~= 0 then
            hessian_x_value[2] = hessian_x_value[2] + 1
        end
        return status, n
    end
    REQUIRE(hessian:checkOracle(nil, false) == HighsStatus.kError)
end)

TEST_CASE("package1: HighsModel", "[package1]", function()
    local model = H.HighsModel.new()
    REQUIRE(model:isEmpty() and not model:isQp() and not model:isMip() and not model:hasMods())
    REQUIRE(model:lpHessianDimensionsCompatible(nil) == HighsStatus.kOk)
    model.lp_ = smallLp()
    REQUIRE(not model:isEmpty() and model:isMip() and not model:isQp() and not model:needsMods(kHighsInf))
    local x = vec(1, 2, 3)
    REQUIRE(model:objectiveValue(x) == 24)
    local gradient = vec()
    model:objectiveGradient(x, gradient)
    REQUIRE(vecEqual(gradient, vec(1, 2, 3)))
    -- with Q = [2 1 0; 1 4 0; 0 0 0] (triangular, with the explicit zero diagonal entry)
    model.hessian_.dim_ = 3
    model.hessian_.start_, model.hessian_.index_, model.hessian_.value_ = vec(0, 2, 3, 4), vec(0, 1, 1, 2), vec(2, 1, 4, 0)
    REQUIRE(model:isQp() and model:lpHessianDimensionsCompatible(nil) == HighsStatus.kOk)
    -- 0.5 x'Qx = 0.5 (2 + 2*2 + 16) = 11
    REQUIRE(model:objectiveValue(x) == 24 + 11)
    model:objectiveGradient(x, gradient)
    REQUIRE(vecEqual(gradient, vec(1 + 4, 2 + 9, 3)))
    local copy = model:copy()
    REQUIRE(copy:equal(model) and copy == model and copy.lp_ ~= rawget(model, "x"))
    copy.hessian_.value_[0] = 3
    REQUIRE(not copy:equal(model) and not copy:equalButForNames(model) and model.hessian_.value_[0] == 2)
    copy:assign(model)
    copy.lp_.row_names_[0] = "other"
    REQUIRE(not copy:equal(model) and copy:equalButForNames(model))
    -- a Hessian with more columns than the LP
    copy.lp_.num_col_ = 2
    REQUIRE(copy:lpHessianDimensionsCompatible(nil) == HighsStatus.kError)
    model:clear()
    REQUIRE(model:isEmpty() and not model:isQp())
end)

--------------------------------------------------------------------------
-- With the real HVector, when package 3 has it
--------------------------------------------------------------------------
TEST_CASE("package1: HighsSparseMatrix PRICE and collectAj with H.HVector", "[package1]", function()
    local file = io.open("src/util/HVector.lua")
    if not file then SKIP("pending: util/HVector (package 3)") end
    file:close()
    dofile("tests/load.lua")("util/HVector")
    local HVector = H.HVector
    local random = H.HighsRandom.new(35)
    for trial = 1, 60 do
        local num_row, num_col = random:integer(1, 10), random:integer(1, 12)
        local d = randomDense(random, num_row, num_col, 0.1 + 0.6 * random:fraction())
        local a = fromDense(d, num_row, num_col)
        local r = a:getRowwise()
        local column = HVector.new()
        column:setup(num_row)
        local expected = {}
        for j = 0, num_col - 1 do expected[j] = 0 end
        for i = 0, num_row - 1 do
            if random:integer(3) == 0 then
                local value = random:real(-2, 2)
                column.array[i] = value
                column.index[column.count] = i
                column.count = column.count + 1
                for j = 0, num_col - 1 do expected[j] = expected[j] + value * d[i][j] end
            end
        end
        local function check(result)
            REQUIRE(result.size == num_col and result.index.n == num_col)
            local dense = hvectorDense(result)
            for j = 0, num_col - 1 do REQUIRE(close(dense[j], expected[j], 1e-11)) end
        end
        for _, quad in ipairs({ false, true }) do
            local result = HVector.new()
            result:setup(num_col)
            a:priceByColumn(quad, result, column)
            check(result)
            result:clear()
            r:priceByRow(quad, result, column)
            check(result)
            result:clear()
            r:priceByRowWithSwitch(quad, result, column, 0.05, 0, 0.1)
            check(result)
            local result_value, result_index = vec(), vec()
            r:productTransposeQuad(result_value, result_index, column)
            for k = 0, result_index.n - 1 do REQUIRE(close(result_value[k], expected[result_index[k]], 1e-11)) end
        end
        -- collectAj builds the same combination of columns as the dense matrix gives
        local combination = HVector.new()
        combination:setup(num_row)
        local dense = {}
        for i = 0, num_row - 1 do dense[i] = 0 end
        for j = 0, num_col - 1 do
            local multiplier = random:integer(-2, 3)
            a:collectAj(combination, j, multiplier)
            for i = 0, num_row - 1 do dense[i] = dense[i] + multiplier * d[i][j] end
            REQUIRE(a:computeDot(column, j) == a:computeDot(column.array, j))
        end
        combination:tight()
        local got = hvectorDense(combination)
        for i = 0, num_row - 1 do REQUIRE(close(got[i], dense[i], 1e-11)) end
    end
end)

TEST_CASE("package1: copies of hash tables and trees copy the values", "[package1]", function()
    -- as HighsImplications keeps them: HighsHashTree<HighsInt, VarBound>, VarBound a struct of two doubles
    local tree = H.HighsHashTree.new()
    tree:insert(3, { coef = 1.5, constant = 2 })
    local treeCopy = tree:copy()
    treeCopy:find(3).value_.coef = 9
    REQUIRE(tree:find(3).value_.coef == 1.5 and treeCopy:find(3).value_.constant == 2)
    local tbl = H.HighsHashTable.new()
    tbl:insert({ first = 1, second = 2 }, vec(4, 5))
    local tblCopy = tbl:copy()
    vecPush(tblCopy:find({ first = 1, second = 2 }).value_, 6)
    REQUIRE(tbl:find({ first = 1, second = 2 }).value_.n == 2 and tblCopy:find({ first = 1, second = 2 }).value_.n == 3)
    -- an entry
    local entry = H.HighsHashTableEntry.new(7)
    REQUIRE(entry:key() == 7 and entry:value() == 7) -- without a value, value() is the key
    entry = H.HighsHashTableEntry.new(7, 0)
    REQUIRE(entry:value() == 0)
    REQUIRE(entry:forward(function(key, value, e) return key + value + (e == entry and 100 or 0) end) == 107)
end)
