-- Not from HiGHS: direct checks of HVector and HFactor (src/util/HVector.lua, src/util/HFactor.lua).
--
-- HiGHS's own test of the factorisation (check/TestFactor.cpp, ported as TestFactor.lua) drives
-- HFactor through the Highs class, which reads the model and finds the basis. Until that class is
-- ported, the checks HFactor has to pass are made here on HFactor itself:
--
--   * HVector: every operation against plain arithmetic;
--   * build() on random sparse nonsingular bases, then FTRAN and BTRAN checked by multiplying with
--     the dense basis matrix in the test;
--   * the hyper-sparse solves, on larger bases with very sparse right-hand sides;
--   * each update method over a chain of basis changes, against a fresh factorisation;
--   * several updates at once (the PAMI form of the Forrest-Tomlin update);
--   * refactorisation from the recorded pivots, getInvert / setInvert;
--   * rank deficient, incomplete and over-complete bases;
--   * the two cases of TestFactor.cpp that only need a matrix: Factor-get-set-invert on adlittle
--     (the matrix read here from the MPS file) and study-factor;
--   * a handful of bases with what HiGHS itself (highspy) made of them: the repaired basis, the
--     order of the basic variables after INVERT and FTRAN / BTRAN results, which the port has to
--     reproduce exactly;
--   * runs of basis changes that HiGHS's dual simplex made, replayed with the solver's own
--     sequence of calls: HiGHS's FTRAN / BTRAN results after the updates, again exactly, and in a
--     longer run the iterations at which HiGHS inverts, which its synthetic ticks decide.
--
-- Random data comes from the generator below, so every run sees the same problems. Set the
-- environment variable FACTOR_REPORT to have the largest residuals printed.
local H = dofile("tests/load.lua")("util/HVector", "util/HFactor")

local vec, vecNew, vecCopy, vecPush = H.vec, H.vecNew, H.vecCopy, H.vecPush
local HVector, HFactor = H.HVector, H.HFactor
local abs, max, min, floor = math.abs, math.max, math.min, math.floor

local kUpdateMethodFt, kUpdateMethodPf, kUpdateMethodMpf, kUpdateMethodApf = 1, 2, 3, 4

-- ---------------------------------------------------------------------------------------------
-- Support
-- ---------------------------------------------------------------------------------------------

-- The minimal standard generator of Park and Miller: exact in doubles.
local function Random(seed)
    local state = seed % 2147483647
    if state == 0 then state = 1 end
    local random = {}
    function random.fraction() -- in (0, 1)
        state = (state * 16807) % 2147483647
        return state / 2147483647
    end
    function random.integer(sup) -- 0 .. sup - 1
        return floor(random.fraction() * sup)
    end
    function random.value() -- magnitude in [0.05, 1], either sign
        local magnitude = 0.05 + 0.95 * random.fraction()
        if random.fraction() < 0.5 then return -magnitude end
        return magnitude
    end
    return random
end

-- The largest residuals seen, by kind
local worst = {}
local worst_order = {}
local function note(kind, value)
    if worst[kind] == nil then
        worst[kind] = 0
        worst_order[#worst_order + 1] = kind
    end
    if value > worst[kind] then worst[kind] = value end
end

-- A column-wise sparse matrix with the fields of HighsSparseMatrix that HFactor reads
local function newMatrix(num_row)
    return { num_row_ = num_row, num_col_ = 0, start_ = vec(0), index_ = vec(), value_ = vec() }
end

local function addCol(matrix, rows, values)
    for k = 1, #rows do
        vecPush(matrix.index_, rows[k])
        vecPush(matrix.value_, values[k])
    end
    vecPush(matrix.start_, matrix.index_.n)
    matrix.num_col_ = matrix.num_col_ + 1
    return matrix.num_col_ - 1
end

-- The entries of a variable's column: a structural column of the matrix, or the unit column of a logical
local function columnOf(matrix, var)
    local rows, values = {}, {}
    if var < matrix.num_col_ then
        for iEl = matrix.start_[var], matrix.start_[var + 1] - 1 do
            rows[#rows + 1] = matrix.index_[iEl]
            values[#values + 1] = matrix.value_[iEl]
        end
    else
        rows[1] = var - matrix.num_col_
        values[1] = 1
    end
    return rows, values
end

-- HighsSparseMatrix::collectAj and computeDot, which TestFactor.cpp uses
local function collectAj(matrix, column, use_col, multiplier)
    local rows, values = columnOf(matrix, use_col)
    for k = 1, #rows do
        local iRow = rows[k]
        local value0 = column.array[iRow]
        local value1 = value0 + multiplier * values[k]
        if value0 == 0 then
            column.index[column.count] = iRow
            column.count = column.count + 1
        end
        column.array[iRow] = (abs(value1) < 1e-14) and 1e-50 or value1
    end
end

local function computeDot(matrix, array, use_col)
    local rows, values = columnOf(matrix, use_col)
    local result = 0
    for k = 1, #rows do result = result + array[rows[k]] * values[k] end
    return result
end

-- The basis matrix as a dense array: entry (i, k) at [i * num_col + k], column k being the variable index[k]
local function denseBasis(matrix, index, num_basic)
    local m = matrix.num_row_
    local n = num_basic or m
    local B = {}
    for at = 0, m * n - 1 do B[at] = 0 end
    for k = 0, n - 1 do
        local rows, values = columnOf(matrix, index[k])
        for e = 1, #rows do
            local at = rows[e] * n + k
            B[at] = B[at] + values[e]
        end
    end
    return B
end

local function maxAbs(array, n)
    local largest = 0
    for i = 0, n - 1 do
        if abs(array[i]) > largest then largest = abs(array[i]) end
    end
    return largest
end

-- max |B x - b|, relative to max(1, |b|, |x|)
local function residualB(B, m, x, b)
    local largest = 0
    for i = 0, m - 1 do
        local sum = 0
        local at = i * m
        for k = 0, m - 1 do sum = sum + B[at + k] * x[k] end
        if abs(sum - b[i]) > largest then largest = abs(sum - b[i]) end
    end
    return largest / max(1, maxAbs(b, m), maxAbs(x, m))
end

-- max |B^T y - c|, relative to max(1, |c|, |y|)
local function residualBT(B, m, y, c)
    local largest = 0
    for k = 0, m - 1 do
        local sum = 0
        for i = 0, m - 1 do sum = sum + B[i * m + k] * y[i] end
        if abs(sum - c[k]) > largest then largest = abs(sum - c[k]) end
    end
    return largest / max(1, maxAbs(c, m), maxAbs(y, m))
end

-- A right-hand side with `count` nonzeros, as a zero-based array of m numbers
local function randomRhs(random, m, count)
    local values = {}
    for i = 0, m - 1 do values[i] = 0 end
    if count >= m then
        for i = 0, m - 1 do values[i] = 4 * random.value() end
    else
        local placed = 0
        while placed < count do
            local i = random.integer(m)
            if values[i] == 0 then
                values[i] = 4 * random.value()
                placed = placed + 1
            end
        end
    end
    return values
end

-- Puts a dense array into an HVector, with the indices of its nonzeros
local function setRhs(v, values, m)
    v:clear()
    for i = 0, m - 1 do
        if values[i] ~= 0 then
            v.array[i] = values[i]
            v.index[v.count] = i
            v.count = v.count + 1
        end
    end
end

-- What a solve must leave: indices in range, none twice, and every nonzero of the array listed
local function indexOk(v, m)
    if v.count < 0 or v.count > m then return false, "count " .. tostring(v.count) end
    local listed = {}
    for k = 0, v.count - 1 do
        local i = v.index[k]
        if type(i) ~= "number" or i < 0 or i >= m then return false, "index out of range" end
        if listed[i] then return false, "index " .. i .. " listed twice" end
        listed[i] = true
    end
    for i = 0, m - 1 do
        if v.array[i] ~= 0 and not listed[i] then return false, "nonzero " .. i .. " not listed" end
    end
    return true
end

local function shuffle(random, list, n) -- zero-based, in place
    for i = n - 1, 1, -1 do
        local j = random.integer(i + 1)
        list[i], list[j] = list[j], list[i]
    end
end

-- A random column: `count` entries in distinct rows, one of them (if strong_row is given) of
-- magnitude in [1, 2] in that row, the others of magnitude at most 1; in random order.
local function randomColumn(random, m, count, strong_row)
    local used, rows, values = {}, {}, {}
    if strong_row then
        used[strong_row] = true
        rows[1] = strong_row
        values[1] = (1 + random.fraction()) * (random.fraction() < 0.5 and -1 or 1)
    end
    count = min(count, m)
    while #rows < count do
        local i = random.integer(m)
        if not used[i] then
            used[i] = true
            rows[#rows + 1] = i
            values[#values + 1] = random.value()
        end
    end
    for i = #rows, 2, -1 do
        local j = 1 + random.integer(i)
        rows[i], rows[j] = rows[j], rows[i]
        values[i], values[j] = values[j], values[i]
    end
    return rows, values
end

-- A random matrix of m rows and m + extra_col columns with a basis that is nonsingular (for all
-- practical purposes): column j < m has a strong entry in row perm[j], and the basis takes, for
-- each row, either that column or the row's logical. `entries` is the average number of entries of
-- a column, `slack_fraction` the share of logicals in the basis, `unit_fraction` the share of the
-- first m columns that are singletons (half of them with the value 1, which HFactor treats as unit
-- columns). The basis comes back in random order.
local function randomBasis(random, m, extra_col, entries, slack_fraction, unit_fraction)
    local matrix = newMatrix(m)
    local perm = {}
    for i = 0, m - 1 do perm[i] = i end
    shuffle(random, perm, m)
    local spread = max(1, floor(2 * (entries - 1) + 1.5))
    for j = 0, m - 1 do
        if random.fraction() < (unit_fraction or 0) then
            addCol(matrix, { perm[j] }, { random.fraction() < 0.5 and 1 or 2.5 })
        else
            addCol(matrix, randomColumn(random, m, 1 + random.integer(spread), perm[j]))
        end
    end
    for _ = 1, extra_col do
        addCol(matrix, randomColumn(random, m, 1 + random.integer(spread)))
    end
    local basic_index = vecNew(m, 0)
    for j = 0, m - 1 do
        if random.fraction() < slack_fraction then
            basic_index[j] = matrix.num_col_ + perm[j]
        else
            basic_index[j] = j
        end
    end
    shuffle(random, basic_index, m)
    return matrix, basic_index
end

local function sameSet(a, b, n)
    local seen = {}
    for i = 0, n - 1 do seen[a[i]] = (seen[a[i]] or 0) + 1 end
    for i = 0, n - 1 do
        if not seen[b[i]] or seen[b[i]] == 0 then return false end
        seen[b[i]] = seen[b[i]] - 1
    end
    return true
end

-- FTRAN and BTRAN of sparse and dense right-hand sides, on the regular path (expected density 1)
-- and with the hyper-sparse path allowed (expected density 0), against the dense basis matrix.
local function checkSolves(factor, matrix, basic_index, random, label, tolerance)
    local m = matrix.num_row_
    local B = denseBasis(matrix, basic_index)
    local v = HVector.new()
    v:setup(m)
    local counts = { 1, 2, min(5, m), m }
    for _, count in ipairs(counts) do
        for _, expected_density in ipairs({ 1, 0 }) do
            local b = randomRhs(random, m, count)
            setRhs(v, b, m)
            factor:ftranCall(v, expected_density)
            local ok, why = indexOk(v, m)
            REQUIRE(ok, label .. " FTRAN: " .. tostring(why))
            local residual = residualB(B, m, v.array, b)
            note(label .. " FTRAN", residual)
            REQUIRE(residual <= tolerance, ("%s FTRAN residual %g (rhs of %d)"):format(label, residual, count))

            local c = randomRhs(random, m, count)
            setRhs(v, c, m)
            factor:btranCall(v, expected_density)
            ok, why = indexOk(v, m)
            REQUIRE(ok, label .. " BTRAN: " .. tostring(why))
            residual = residualBT(B, m, v.array, c)
            note(label .. " BTRAN", residual)
            REQUIRE(residual <= tolerance, ("%s BTRAN residual %g (rhs of %d)"):format(label, residual, count))
        end
    end
end

-- ---------------------------------------------------------------------------------------------
-- HVector
-- ---------------------------------------------------------------------------------------------

TEST_CASE("HVector: setup, clear and clearScalars", "[factor_direct][hvector]", function()
    local v = HVector.new()
    v:setup(10)
    REQUIRE(v.size == 10)
    REQUIRE(v.count == 0)
    REQUIRE(v.index.n == 10)
    REQUIRE(v.array.n == 10)
    REQUIRE(v.cwork.n == 10 + 6400)
    REQUIRE(v.iwork.n == 40)
    REQUIRE(v.packCount == 0)
    REQUIRE(v.packIndex.n == 10)
    REQUIRE(v.packValue.n == 10)
    REQUIRE(v.packFlag == false)
    REQUIRE(v.synthetic_tick == 0)
    REQUIRE(v.next == nil)
    for i = 0, 9 do REQUIRE(v.array[i] == 0) end
    for i = 0, 10 + 6400 - 1 do REQUIRE(v.cwork[i] == false) end
    for i = 0, 39 do REQUIRE(v.iwork[i] == 0) end

    -- A sparse clear only zeroes what the indices name: entry 7 is not listed and stays
    v.array[2], v.array[5], v.array[7] = 1.5, -2, 9
    v.index[0], v.index[1] = 2, 5
    v.count = 2
    v.packFlag = true
    v.synthetic_tick = 12
    v.next = v
    v:clear()
    REQUIRE(v.array[2] == 0)
    REQUIRE(v.array[5] == 0)
    REQUIRE(v.array[7] == 9)
    REQUIRE(v.count == 0)
    REQUIRE(v.packFlag == false)
    REQUIRE(v.synthetic_tick == 0)
    REQUIRE(v.next == nil)

    -- More than 30% of the entries listed: the whole array is zeroed
    v.array[1], v.array[3], v.array[4], v.array[6] = 1, 2, 3, 4
    v.index[0], v.index[1], v.index[2], v.index[3] = 1, 3, 4, 6
    v.count = 4
    v:clear()
    for i = 0, 9 do REQUIRE(v.array[i] == 0) end
    REQUIRE(v.count == 0)

    -- Exactly 30% listed is still a sparse clear
    v.array[0], v.array[1], v.array[2], v.array[9] = 1, 2, 3, 4
    v.index[0], v.index[1], v.index[2] = 0, 1, 2
    v.count = 3
    v:clear()
    REQUIRE(v.array[9] == 4)
    REQUIRE(v.array[0] == 0)

    -- No indices (count < 0): the whole array is zeroed
    v.count = -1
    v:clear()
    REQUIRE(v.array[9] == 0)
    REQUIRE(v.count == 0)

    -- clearScalars leaves the array alone
    v.array[4] = 3
    v.index[0] = 4
    v.count = 1
    v.packFlag = true
    v.synthetic_tick = 5
    v:clearScalars()
    REQUIRE(v.array[4] == 3)
    REQUIRE(v.count == 0)
    REQUIRE(v.packFlag == false)
    REQUIRE(v.synthetic_tick == 0)

    -- setup again with another size
    v:setup(4)
    REQUIRE(v.size == 4)
    REQUIRE(v.array.n == 4)
    for i = 0, 3 do REQUIRE(v.array[i] == 0) end
end)

TEST_CASE("HVector: tight", "[factor_direct][hvector]", function()
    local v = HVector.new()
    v:setup(8)
    local values = { [0] = 1, [1] = 5e-15, [2] = -3, [3] = -9.9e-15, [4] = 1e-14, [5] = 0, [6] = -1e-14, [7] = 2e-14 }
    local order = { 6, 1, 0, 3, 7, 4, 2 }
    for i = 0, 7 do v.array[i] = values[i] end
    for k = 1, #order do v.index[k - 1] = order[k] end
    v.count = #order
    v:tight()
    -- Entries below 1e-14 in magnitude go; those of exactly 1e-14 stay; the order of the rest is kept
    local expected = { 6, 0, 7, 4, 2 }
    REQUIRE(v.count == #expected)
    for k = 1, #expected do REQUIRE(v.index[k - 1] == expected[k]) end
    REQUIRE(v.array[1] == 0)
    REQUIRE(v.array[3] == 0)
    REQUIRE(v.array[0] == 1)
    REQUIRE(v.array[2] == -3)
    REQUIRE(v.array[4] == 1e-14)
    REQUIRE(v.array[6] == -1e-14)
    REQUIRE(v.array[7] == 2e-14)

    -- Without indices the whole array is passed through and the count stays as it is
    for i = 0, 7 do v.array[i] = values[i] end
    v.count = -1
    v:tight()
    REQUIRE(v.count == -1)
    for i = 0, 7 do
        local want = values[i]
        if abs(want) < 1e-14 then want = 0 end
        REQUIRE(v.array[i] == want)
    end
end)

TEST_CASE("HVector: pack", "[factor_direct][hvector]", function()
    local v = HVector.new()
    v:setup(6)
    v.array[4], v.array[1], v.array[3] = 2.5, -1, 7
    v.index[0], v.index[1], v.index[2] = 4, 1, 3
    v.count = 3
    -- Not flagged: nothing happens
    v.packCount = 99
    v:pack()
    REQUIRE(v.packCount == 99)
    v.packFlag = true
    v:pack()
    REQUIRE(v.packFlag == false)
    REQUIRE(v.packCount == 3)
    REQUIRE(v.packIndex[0] == 4)
    REQUIRE(v.packIndex[1] == 1)
    REQUIRE(v.packIndex[2] == 3)
    REQUIRE(v.packValue[0] == 2.5)
    REQUIRE(v.packValue[1] == -1)
    REQUIRE(v.packValue[2] == 7)
    -- The flag is spent: a second pack does not repack
    v.array[4] = 100
    v:pack()
    REQUIRE(v.packValue[0] == 2.5)
end)

TEST_CASE("HVector: reIndex", "[factor_direct][hvector]", function()
    local v = HVector.new()
    v:setup(20)
    -- Few nonzeros (at most 10% of the size): the indices are left as they are
    v.array[7], v.array[3] = 1, 2
    v.index[0], v.index[1] = 7, 3
    v.count = 2
    v:reIndex()
    REQUIRE(v.count == 2)
    REQUIRE(v.index[0] == 7)
    REQUIRE(v.index[1] == 3)
    -- More than that: found again from the array, in order
    v.array[15], v.array[0] = -4, 1e-50
    v.index[2] = 15
    v.count = 3
    v:reIndex()
    REQUIRE(v.count == 4)
    REQUIRE(v.index[0] == 0)
    REQUIRE(v.index[1] == 3)
    REQUIRE(v.index[2] == 7)
    REQUIRE(v.index[3] == 15)
    -- No indices: found from the array
    v.array[3] = 0
    v.count = -1
    v:reIndex()
    REQUIRE(v.count == 3)
    REQUIRE(v.index[0] == 0)
    REQUIRE(v.index[1] == 7)
    REQUIRE(v.index[2] == 15)
end)

TEST_CASE("HVector: copy, norm2, saxpy and isEqual", "[factor_direct][hvector]", function()
    local random = Random(11)
    local m = 50
    local x, y = HVector.new(), HVector.new()
    x:setup(m)
    y:setup(m)
    local xv, yv = randomRhs(random, m, 12), randomRhs(random, m, 9)
    setRhs(x, xv, m)
    setRhs(y, yv, m)

    -- norm2 is the sum of squares, taken in the order of the indices
    local sum = 0
    for k = 0, x.count - 1 do sum = sum + xv[x.index[k]] * xv[x.index[k]] end
    REQUIRE(x:norm2() == sum)
    REQUIRE(sum > 0)

    -- copy
    local z = HVector.new()
    z:setup(m)
    z.array[0] = 77
    z.index[0] = 0
    z.count = 1
    x.synthetic_tick = 42
    z:copy(x)
    REQUIRE(z.count == x.count)
    REQUIRE(z.synthetic_tick == 42)
    for i = 0, m - 1 do REQUIRE(z.array[i] == xv[i]) end
    for k = 0, x.count - 1 do REQUIRE(z.index[k] == x.index[k]) end

    -- isEqual compares size, count, the whole index and array, and the tick
    local w = HVector.new()
    w:setup(m)
    w:copy(x)
    REQUIRE(w:isEqual(z))
    w.synthetic_tick = 1
    REQUIRE_FALSE(w:isEqual(z))
    w.synthetic_tick = 42
    w.array[m - 1] = w.array[m - 1] + 1
    REQUIRE_FALSE(w:isEqual(z))
    w.array[m - 1] = z.array[m - 1]
    REQUIRE(w:isEqual(z))
    w.index[m - 1] = 3 -- past the count, but part of the vector of indices
    REQUIRE_FALSE(w:isEqual(z))
    local other_size = HVector.new()
    other_size:setup(m + 1)
    REQUIRE_FALSE(other_size:isEqual(z))

    -- saxpy: y := y + a x, new nonzeros appended to the indices
    local a = -0.37
    local count_before = y.count
    local expected_new = 0
    for k = 0, x.count - 1 do
        if yv[x.index[k]] == 0 then expected_new = expected_new + 1 end
    end
    y:saxpy(a, x)
    REQUIRE(y.count == count_before + expected_new)
    for i = 0, m - 1 do
        local want = yv[i]
        if xv[i] ~= 0 then want = yv[i] + a * xv[i] end
        REQUIRE(y.array[i] == want)
    end
    local ok = indexOk(y, m)
    REQUIRE(ok)

    -- saxpy: a result below 1e-14 in magnitude is stored as 1e-50, and stays listed
    local p, q = HVector.new(), HVector.new()
    p:setup(4)
    q:setup(4)
    p.array[1], p.array[2] = 3, 1
    p.index[0], p.index[1] = 1, 2
    p.count = 2
    q.array[1], q.array[3] = 1.5, 4
    q.index[0], q.index[1] = 1, 3
    q.count = 2
    p:saxpy(-2, q)
    REQUIRE(p.array[1] == 1e-50)
    REQUIRE(p.array[2] == 1)
    REQUIRE(p.array[3] == -8)
    REQUIRE(p.count == 3)
    REQUIRE(p.index[2] == 3)

    -- copy from a vector without indices copies nothing but the count and the tick (as in HiGHS)
    local r = HVector.new()
    r:setup(4)
    q.count = -1
    r:copy(q)
    REQUIRE(r.count == -1)
    REQUIRE(r.array[1] == 0)
end)

-- ---------------------------------------------------------------------------------------------
-- build, FTRAN, BTRAN
-- ---------------------------------------------------------------------------------------------

TEST_CASE("HFactor: build, FTRAN and BTRAN on random sparse bases", "[factor_direct]", function()
    local random = Random(20261124)
    local bases = 0
    for _, m in ipairs({ 1, 2, 3, 5, 8, 13, 30, 60, 120, 250 }) do
        for _, entries in ipairs({ 1.5, 3, 6, 0.3 * m }) do
            for _, slack_fraction in ipairs({ 0, 0.5, 0.9 }) do
                -- The dense kernels get expensive: keep those to the smaller sizes
                if not (entries > 6 and m > 60) and not (entries > m) then
                    local matrix, basic_index = randomBasis(random, m, m, entries, slack_fraction, 0.1)
                    local original = vecCopy(basic_index)
                    local factor = HFactor.new()
                    if bases % 2 == 0 then
                        factor:setup(matrix, basic_index)
                    else
                        factor:setup(matrix.num_col_, matrix.num_row_, matrix.start_, matrix.index_, matrix.value_,
                            basic_index)
                    end
                    local label = ("build m=%d entries=%g slack=%g"):format(m, entries, slack_fraction)
                    local rank_deficiency = factor:build()
                    REQUIRE(rank_deficiency == 0, label)
                    REQUIRE(factor.rank_deficiency == 0)
                    -- INVERT permutes the basic variables, and no more than that
                    REQUIRE(sameSet(original, basic_index, m), label)
                    local num_el = 0
                    for k = 0, m - 1 do num_el = num_el + #(columnOf(matrix, basic_index[k])) end
                    REQUIRE(factor.basis_matrix_num_el == num_el, label)
                    REQUIRE(factor.invert_num_el >= m)
                    REQUIRE(factor.build_synthetic_tick > 0)
                    checkSolves(factor, matrix, basic_index, random, "build", 1e-9)
                    bases = bases + 1
                end
            end
        end
    end
    REQUIRE(bases >= 80)
end)

TEST_CASE("HFactor: pivot thresholds", "[factor_direct]", function()
    local random = Random(77)
    for _, pivot_threshold in ipairs({ 8e-4, 0.1, 0.5 }) do
        for _ = 1, 4 do
            local m = 40
            local matrix, basic_index = randomBasis(random, m, 10, 4, 0.2, 0)
            local factor = HFactor.new()
            factor:setup(matrix, basic_index, pivot_threshold, 1e-10)
            REQUIRE(factor.pivot_threshold == pivot_threshold)
            REQUIRE(factor:build() == 0)
            checkSolves(factor, matrix, basic_index, random, "threshold", 1e-9)
        end
    end
end)

TEST_CASE("HFactor: FTRAN and BTRAN of a plain vector", "[factor_direct]", function()
    -- ftranCall and btranCall with a std::vector<double> (no indices, expected density 1)
    local random = Random(5150)
    for _, m in ipairs({ 1, 4, 25, 90 }) do
        for _, slack_fraction in ipairs({ 0, 0.8 }) do
            local matrix, basic_index = randomBasis(random, m, m, 3, slack_fraction, 0.1)
            local factor = HFactor.new()
            factor:setup(matrix, basic_index)
            REQUIRE(factor:build() == 0)
            local B = denseBasis(matrix, basic_index)
            for _, count in ipairs({ 1, m }) do
                local b = randomRhs(random, m, count)
                local x = { n = m }
                for i = 0, m - 1 do x[i] = b[i] end
                factor:ftranCall(x)
                REQUIRE(x.n == m)
                local residual = residualB(B, m, x, b)
                note("plain vector FTRAN", residual)
                REQUIRE(residual <= 1e-9)

                local c = randomRhs(random, m, count)
                local y = { n = m }
                for i = 0, m - 1 do y[i] = c[i] end
                factor:btranCall(y)
                residual = residualBT(B, m, y, c)
                note("plain vector BTRAN", residual)
                REQUIRE(residual <= 1e-9)
            end
        end
    end
end)

TEST_CASE("HFactor: hyper-sparse solves on larger bases", "[factor_direct]", function()
    local random = Random(4242)
    local kernels = 0
    for _, m in ipairs({ 300, 500, 800 }) do
        for _, slack_fraction in ipairs({ 0, 0.3, 0.8 }) do
            local matrix, basic_index = randomBasis(random, m, m, slack_fraction == 0 and 3 or 2.2, slack_fraction, 0.15)
            local factor = HFactor.new()
            factor:setup(matrix, basic_index)
            REQUIRE(factor:build() == 0)
            -- kernel_dim is the number of Markowitz pivots: the bases without logicals have many
            if factor.kernel_dim >= 40 then kernels = kernels + 1 end
            local B = denseBasis(matrix, basic_index)
            local hyper, regular = HVector.new(), HVector.new()
            hyper:setup(m)
            regular:setup(m)
            for trial = 1, 12 do
                local count = 1 + (trial % 3)
                -- FTRAN: density of the right-hand side well below kHyperCancel (0.05), and an expected
                -- density of 0, so that both the L and the U solve take the hyper-sparse path
                local b = randomRhs(random, m, count)
                setRhs(hyper, b, m)
                factor:ftranCall(hyper, 0)
                local ok, why = indexOk(hyper, m)
                REQUIRE(ok, tostring(why))
                local residual = residualB(B, m, hyper.array, b)
                note("hyper FTRAN", residual)
                REQUIRE(residual <= 1e-9)
                -- the regular path gives the same vector
                setRhs(regular, b, m)
                factor:ftranCall(regular, 1)
                local scale = max(1, maxAbs(regular.array, m))
                local difference = 0
                for i = 0, m - 1 do difference = max(difference, abs(hyper.array[i] - regular.array[i])) end
                note("hyper against regular FTRAN", difference / scale)
                REQUIRE(difference <= 1e-10 * scale)

                -- BTRAN
                local c = randomRhs(random, m, count)
                setRhs(hyper, c, m)
                factor:btranCall(hyper, 0)
                ok, why = indexOk(hyper, m)
                REQUIRE(ok, tostring(why))
                residual = residualBT(B, m, hyper.array, c)
                note("hyper BTRAN", residual)
                REQUIRE(residual <= 1e-9)
                setRhs(regular, c, m)
                factor:btranCall(regular, 1)
                scale = max(1, maxAbs(regular.array, m))
                difference = 0
                for i = 0, m - 1 do difference = max(difference, abs(hyper.array[i] - regular.array[i])) end
                note("hyper against regular BTRAN", difference / scale)
                REQUIRE(difference <= 1e-10 * scale)
            end
        end
    end
    REQUIRE(kernels >= 3)
end)

-- ---------------------------------------------------------------------------------------------
-- Updates
-- ---------------------------------------------------------------------------------------------

-- Solves with an updated factor against solves with a fresh factorisation of the same basis.
-- The fresh INVERT orders the basic variables its own way, so FTRAN results are matched by
-- variable, and BTRAN right-hand sides are laid out by variable.
local function compareWithFresh(factor, matrix, basic_index, random, label, tolerance)
    local m = matrix.num_row_
    local fresh_index = vecCopy(basic_index)
    local fresh = HFactor.new()
    fresh:setup(matrix, fresh_index)
    REQUIRE(fresh:build() == 0, label .. ": the new basis is singular")
    local position = {}
    for k = 0, m - 1 do position[fresh_index[k]] = k end
    local v, w = HVector.new(), HVector.new()
    v:setup(m)
    w:setup(m)
    for _, count in ipairs({ 1, 3, m }) do
        for _, expected_density in ipairs({ 1, 0 }) do
            local b = randomRhs(random, m, count)
            setRhs(v, b, m)
            factor:ftranCall(v, expected_density)
            local ok, why = indexOk(v, m)
            REQUIRE(ok, label .. " FTRAN: " .. tostring(why))
            setRhs(w, b, m)
            fresh:ftranCall(w, 1)
            local scale = max(1, maxAbs(w.array, m))
            local difference = 0
            for i = 0, m - 1 do
                difference = max(difference, abs(v.array[i] - w.array[position[basic_index[i]]]))
            end
            note(label .. " FTRAN against fresh", difference / scale)
            REQUIRE(difference <= tolerance * scale, ("%s FTRAN differs by %g"):format(label, difference / scale))

            local by_variable = {}
            local c = randomRhs(random, m, count)
            for i = 0, m - 1 do by_variable[basic_index[i]] = c[i] end
            setRhs(v, c, m)
            factor:btranCall(v, expected_density)
            ok, why = indexOk(v, m)
            REQUIRE(ok, label .. " BTRAN: " .. tostring(why))
            local c_fresh = {}
            for k = 0, m - 1 do c_fresh[k] = by_variable[fresh_index[k]] end
            setRhs(w, c_fresh, m)
            fresh:btranCall(w, 1)
            scale = max(1, maxAbs(w.array, m))
            difference = 0
            for i = 0, m - 1 do difference = max(difference, abs(v.array[i] - w.array[i])) end
            note(label .. " BTRAN against fresh", difference / scale)
            REQUIRE(difference <= tolerance * scale, ("%s BTRAN differs by %g"):format(label, difference / scale))
        end
    end
end

-- One basis change: a random nonbasic variable enters, and leaves in a row whose pivot is at least
-- half the largest entry of the entering column. Returns the entering variable and the row, with
-- col_aq = B^-1 a_q and row_ep = B^-T e_p computed for the update (packFlag set, as the simplex
-- solver does).
local function chooseChange(factor, matrix, basic_index, in_basis, random, col_aq, row_ep, expected_density)
    local m = matrix.num_row_
    for _ = 1, 1000 do
        local q = random.integer(matrix.num_col_ + m)
        if not in_basis[q] then
            col_aq:clear()
            col_aq.packFlag = true
            collectAj(matrix, col_aq, q, 1)
            factor:ftranCall(col_aq, expected_density)
            local largest = maxAbs(col_aq.array, m)
            if largest > 1e-3 then
                local candidates = {}
                for i = 0, m - 1 do
                    if abs(col_aq.array[i]) >= 0.5 * largest then candidates[#candidates + 1] = i end
                end
                local p = candidates[1 + random.integer(#candidates)]
                row_ep:clear()
                row_ep.count = 1
                row_ep.index[0] = p
                row_ep.array[p] = 1
                row_ep.packFlag = true
                factor:btranCall(row_ep, expected_density)
                return q, p
            end
        end
    end
    error("no basis change found")
end

local function updateChain(update_method, name, seed, m, num_update, tolerance)
    local random = Random(seed)
    local matrix, basic_index = randomBasis(random, m, m, 3, 0.7, 0.1)
    local num_col = matrix.num_col_
    local factor = HFactor.new()
    factor:setup(num_col, m, matrix.start_, matrix.index_, matrix.value_, basic_index,
        nil, nil, nil, nil, true, update_method)
    REQUIRE(factor.update_method == update_method)
    REQUIRE(factor:build() == 0)
    local in_basis = {}
    for i = 0, m - 1 do in_basis[basic_index[i]] = true end
    local col_aq, row_ep = HVector.new(), HVector.new()
    col_aq:setup(m)
    row_ep:setup(m)
    local no_hint = -12345
    local hint = no_hint
    local hinted = 0

    local function change(iteration)
        local expected_density = (iteration % 2 == 0) and 1 or 0
        local q, p = chooseChange(factor, matrix, basic_index, in_basis, random, col_aq, row_ep, expected_density)
        -- The pivot both ways: e_p.(B^-1 a_q) and (B^-T e_p).a_q
        local alpha = col_aq.array[p]
        local alpha_row = computeDot(matrix, row_ep.array, q)
        note(name .. " pivot both ways", abs(alpha - alpha_row) / abs(alpha))
        REQUIRE(abs(alpha - alpha_row) <= 1e-7 * abs(alpha), name .. ": the pivots disagree")
        hint = factor:update(col_aq, row_ep, p, hint)
        if hint ~= no_hint then
            REQUIRE(hint == 1)
            hinted = hinted + 1
            hint = no_hint
        end
        -- After the update: the APF update reads the leaving variable from basic_index
        in_basis[basic_index[p]] = nil
        basic_index[p] = q
        in_basis[q] = true
        REQUIRE(factor.refactor_info_.use == false)
        checkSolves(factor, matrix, basic_index, random, name .. " update", tolerance)
        compareWithFresh(factor, matrix, basic_index, random, name .. " update", tolerance)
    end

    for iteration = 1, num_update do change(iteration) end
    -- Only the product forms ask for a refactorisation from within the update
    if update_method == kUpdateMethodFt or update_method == kUpdateMethodApf then REQUIRE(hinted == 0) end

    -- INVERT after the chain, and on with a few more updates
    REQUIRE(factor:build() == 0)
    in_basis = {}
    for i = 0, m - 1 do in_basis[basic_index[i]] = true end
    checkSolves(factor, matrix, basic_index, random, name .. " reinvert", 1e-9)
    for iteration = 1, 10 do change(iteration) end
end

TEST_CASE("HFactor: Forrest-Tomlin update over a chain of basis changes", "[factor_direct]", function()
    updateChain(kUpdateMethodFt, "FT", 101, 60, 70, 1e-9)
    updateChain(kUpdateMethodFt, "FT", 102, 25, 120, 1e-9)
end)

TEST_CASE("HFactor: product form (PF) update over a chain of basis changes", "[factor_direct]", function()
    updateChain(kUpdateMethodPf, "PF", 201, 60, 70, 1e-9)
end)

TEST_CASE("HFactor: middle product form (MPF) update over a chain of basis changes", "[factor_direct]", function()
    updateChain(kUpdateMethodMpf, "MPF", 301, 60, 70, 1e-9)
end)

TEST_CASE("HFactor: alternate product form (APF) update over a chain of basis changes", "[factor_direct]", function()
    updateChain(kUpdateMethodApf, "APF", 401, 60, 70, 1e-9)
end)

TEST_CASE("HFactor: hyper-sparse solves after Forrest-Tomlin updates", "[factor_direct]", function()
    -- The updated U has pivots past num_row, which the hyper-sparse solve counts and walks
    local random = Random(909)
    local m = 400
    local matrix, basic_index = randomBasis(random, m, m, 2.2, 0.7, 0.1)
    local factor = HFactor.new()
    factor:setup(matrix, basic_index)
    REQUIRE(factor:build() == 0)
    local in_basis = {}
    for i = 0, m - 1 do in_basis[basic_index[i]] = true end
    local col_aq, row_ep = HVector.new(), HVector.new()
    col_aq:setup(m)
    row_ep:setup(m)
    local hint = 0
    for iteration = 1, 60 do
        local q, p = chooseChange(factor, matrix, basic_index, in_basis, random, col_aq, row_ep, 0)
        hint = factor:update(col_aq, row_ep, p, hint)
        in_basis[basic_index[p]] = nil
        basic_index[p] = q
        in_basis[q] = true
        if iteration % 10 == 0 then
            checkSolves(factor, matrix, basic_index, random, "hyper after FT", 1e-9)
        end
    end
    REQUIRE(hint == 0)
    compareWithFresh(factor, matrix, basic_index, random, "hyper after FT", 1e-9)
end)

TEST_CASE("HFactor: several updates at once (the PAMI form of the Forrest-Tomlin update)", "[factor_direct]", function()
    -- HFactor::update takes the linked list aq->next, ep->next of a group of basis changes whose
    -- vectors were all computed with the factor as it was before the group (their packed copies
    -- are the partial FTRAN and BTRAN results), and the rows as an array.
    local random = Random(606)
    local m = 50
    local matrix, basic_index = randomBasis(random, m, m, 3, 0.6, 0.1)
    local num_col = matrix.num_col_
    local factor = HFactor.new()
    factor:setup(matrix, basic_index)
    REQUIRE(factor:build() == 0)
    local in_basis = {}
    for i = 0, m - 1 do in_basis[basic_index[i]] = true end
    local scratch = HVector.new()
    scratch:setup(m)
    local groups = 0
    for round = 1, 14 do
        local size = 2 + (round % 3) -- 2, 3 or 4 changes at once
        -- Choose the group on a copy of the basis, with a fresh factorisation after each choice
        local tentative = vecCopy(basic_index)
        local tentative_in = {}
        for i = 0, m - 1 do tentative_in[tentative[i]] = true end
        local used_row = {}
        local entering, rows = {}, {}
        while #entering < size do
            local shadow_index = vecCopy(tentative)
            local shadow = HFactor.new()
            shadow:setup(matrix, shadow_index)
            REQUIRE(shadow:build() == 0)
            local position = {}
            for k = 0, m - 1 do position[shadow_index[k]] = k end
            local q = random.integer(num_col + m)
            if not tentative_in[q] then
                scratch:clear()
                collectAj(matrix, scratch, q, 1)
                shadow:ftranCall(scratch, 1)
                local largest = maxAbs(scratch.array, m)
                local candidates = {}
                for i = 0, m - 1 do
                    if not used_row[i] and abs(scratch.array[position[tentative[i]]]) >= 0.5 * largest then
                        candidates[#candidates + 1] = i
                    end
                end
                if largest > 1e-3 and #candidates > 0 then
                    local p = candidates[1 + random.integer(#candidates)]
                    used_row[p] = true
                    tentative_in[tentative[p]] = nil
                    tentative[p] = q
                    tentative_in[q] = true
                    entering[#entering + 1] = q
                    rows[#rows + 1] = p
                end
            end
        end
        -- The vectors of the whole group, with the factor as it is now
        local col_aq, row_ep = {}, {}
        for k = 1, size do
            col_aq[k], row_ep[k] = HVector.new(), HVector.new()
            col_aq[k]:setup(m)
            row_ep[k]:setup(m)
            col_aq[k].packFlag = true
            collectAj(matrix, col_aq[k], entering[k], 1)
            factor:ftranCall(col_aq[k], 1)
            row_ep[k].count = 1
            row_ep[k].index[0] = rows[k]
            row_ep[k].array[rows[k]] = 1
            row_ep[k].packFlag = true
            factor:btranCall(row_ep[k], 1)
        end
        for k = 1, size - 1 do
            col_aq[k].next = col_aq[k + 1]
            row_ep[k].next = row_ep[k + 1]
        end
        local iRow = vec()
        for k = 1, size do vecPush(iRow, rows[k]) end
        local hint = factor:update(col_aq[1], row_ep[1], iRow, 0)
        REQUIRE(hint == 0)
        for k = 1, size do
            in_basis[basic_index[rows[k]]] = nil
            basic_index[rows[k]] = entering[k]
            in_basis[entering[k]] = true
        end
        checkSolves(factor, matrix, basic_index, random, "FT several at once", 1e-9)
        compareWithFresh(factor, matrix, basic_index, random, "FT several at once", 1e-9)
        groups = groups + 1
    end
    REQUIRE(groups == 14)
end)

-- ---------------------------------------------------------------------------------------------
-- Refactorisation, getInvert / setInvert
-- ---------------------------------------------------------------------------------------------

TEST_CASE("HFactor: refactorisation from the recorded pivots", "[factor_direct]", function()
    local random = Random(3131)
    local kPivotMarkowitz = 4
    local with_kernel = 0
    for _, m in ipairs({ 3, 10, 40, 150, 400 }) do
        for _, slack_fraction in ipairs({ 0, 0.2, 0.9 }) do
            local matrix, basic_index = randomBasis(random, m, m, m >= 150 and 2.8 or 3.5, slack_fraction, 0.1)
            local factor = HFactor.new()
            factor:setup(matrix, basic_index)
            REQUIRE(factor:build() == 0)
            local info = factor.refactor_info_
            REQUIRE(info.use == false)
            REQUIRE(info.pivot_row.n == m)
            REQUIRE(info.pivot_var.n == m)
            REQUIRE(info.pivot_type.n == m)
            REQUIRE(info.build_synthetic_tick == factor.build_synthetic_tick)
            local markowitz = 0
            for k = 0, m - 1 do
                if info.pivot_type[k] == kPivotMarkowitz then markowitz = markowitz + 1 end
                -- INVERT leaves each variable in the position of its pivotal row
                REQUIRE(basic_index[info.pivot_row[k]] == info.pivot_var[k])
            end
            if markowitz > 0 then with_kernel = with_kernel + 1 end
            local order = vecCopy(basic_index)
            local tick = factor.build_synthetic_tick

            local v = HVector.new()
            v:setup(m)
            local b, c = randomRhs(random, m, m), randomRhs(random, m, m)
            setRhs(v, b, m)
            factor:ftranCall(v, 1)
            local x = vecCopy(v.array)
            setRhs(v, c, m)
            factor:btranCall(v, 1)
            local y = vecCopy(v.array)

            -- Now INVERT again from the record
            info.use = true
            REQUIRE(factor:build() == 0)
            REQUIRE(factor.refactor_info_.use == true) -- so rebuild() did the work
            REQUIRE(H.vecEqual(order, basic_index))
            REQUIRE(factor.build_synthetic_tick == tick)
            checkSolves(factor, matrix, basic_index, random, "refactor", 1e-9)
            setRhs(v, b, m)
            factor:ftranCall(v, 1)
            local difference = 0
            for i = 0, m - 1 do difference = max(difference, abs(v.array[i] - x[i])) end
            note("refactor against INVERT, FTRAN", difference / max(1, maxAbs(x, m)))
            REQUIRE(difference <= 1e-10 * max(1, maxAbs(x, m)))
            setRhs(v, c, m)
            factor:btranCall(v, 1)
            difference = 0
            for i = 0, m - 1 do difference = max(difference, abs(v.array[i] - y[i])) end
            note("refactor against INVERT, BTRAN", difference / max(1, maxAbs(y, m)))
            REQUIRE(difference <= 1e-10 * max(1, maxAbs(y, m)))
            -- hyper-sparse solves on the refactored L and U too
            setRhs(v, randomRhs(random, m, 1), m)
            factor:ftranCall(v, 0)
            REQUIRE(indexOk(v, m))

            -- An update makes the record stale: it is cleared
            if m > 1 then
                local in_basis = {}
                for i = 0, m - 1 do in_basis[basic_index[i]] = true end
                local col_aq, row_ep = HVector.new(), HVector.new()
                col_aq:setup(m)
                row_ep:setup(m)
                local q, p = chooseChange(factor, matrix, basic_index, in_basis, random, col_aq, row_ep, 1)
                factor:update(col_aq, row_ep, p, 0)
                basic_index[p] = q
                REQUIRE(factor.refactor_info_.use == false)
                REQUIRE(factor.refactor_info_.pivot_row.n == 0)
                REQUIRE(factor.refactor_info_.pivot_var.n == 0)
                REQUIRE(factor.refactor_info_.pivot_type.n == 0)
                checkSolves(factor, matrix, basic_index, random, "refactor then update", 1e-9)
            end
        end
    end
    REQUIRE(with_kernel >= 8)
end)

TEST_CASE("HFactor: getInvert and setInvert", "[factor_direct]", function()
    local random = Random(8088)
    local m = 45
    local matrix, basic_index = randomBasis(random, m, m, 3, 0.6, 0.1)
    local factor = HFactor.new()
    factor:setup(matrix, basic_index)
    REQUIRE(factor:build() == 0)
    local in_basis = {}
    for i = 0, m - 1 do in_basis[basic_index[i]] = true end
    local col_aq, row_ep = HVector.new(), HVector.new()
    col_aq:setup(m)
    row_ep:setup(m)
    local function change()
        local q, p = chooseChange(factor, matrix, basic_index, in_basis, random, col_aq, row_ep, 1)
        factor:update(col_aq, row_ep, p, 0)
        in_basis[basic_index[p]] = nil
        basic_index[p] = q
        in_basis[q] = true
    end
    for _ = 1, 8 do change() end
    local saved_basis = vecCopy(basic_index)
    local invert = factor:getInvert()
    -- The representation is a copy: later updates do not reach it
    local u_pivots = invert.u_pivot_index.n
    for _ = 1, 8 do change() end
    REQUIRE(invert.u_pivot_index.n == u_pivots)
    REQUIRE(factor:getInvert().u_pivot_index.n == u_pivots + 8)
    checkSolves(factor, matrix, basic_index, random, "getInvert", 1e-9)

    -- Back to the saved basis and its representation
    for i = 0, m - 1 do basic_index[i] = saved_basis[i] end
    in_basis = {}
    for i = 0, m - 1 do in_basis[basic_index[i]] = true end
    factor:setInvert(invert)
    checkSolves(factor, matrix, basic_index, random, "setInvert", 1e-9)
    compareWithFresh(factor, matrix, basic_index, random, "setInvert", 1e-9)
    -- and on from there
    for _ = 1, 8 do change() end
    checkSolves(factor, matrix, basic_index, random, "setInvert", 1e-9)
    compareWithFresh(factor, matrix, basic_index, random, "setInvert", 1e-9)

    local cleared = H.InvertibleRepresentation.new()
    REQUIRE(cleared.l_start.n == 0)
    invert:clear()
    REQUIRE(invert.l_start.n == 0)
    REQUIRE(invert.u_pivot_index.n == 0)
    REQUIRE(invert.pf_value.n == 0)
end)

-- ---------------------------------------------------------------------------------------------
-- Rank deficiency
-- ---------------------------------------------------------------------------------------------

TEST_CASE("HFactor: rank deficient bases, worked by hand", "[factor_direct]", function()
    -- The expected values follow HFactor.cpp step by step for these small bases; HiGHS itself
    -- (highspy, given each as an alien basis) repairs them with the same logicals.
    SECTION("the same logical twice", function()
        local matrix = newMatrix(3)
        addCol(matrix, { 0, 1 }, { 1, 1 })
        addCol(matrix, { 1, 2 }, { 1, 1 })
        local num_col = matrix.num_col_
        local basic_index = vec(num_col + 0, num_col + 0, num_col + 2)
        local factor = HFactor.new()
        factor:setup(matrix, basic_index)
        REQUIRE(factor:build() == 1)
        REQUIRE(factor.rank_deficiency == 1)
        REQUIRE(H.vecEqual(factor.row_with_no_pivot, vec(1)))
        REQUIRE(H.vecEqual(factor.col_with_no_pivot, vec(1)))
        REQUIRE(H.vecEqual(factor.var_with_no_pivot, vec(num_col + 0)))
        REQUIRE(H.vecEqual(basic_index, vec(num_col + 0, num_col + 1, num_col + 2)))
        -- the record of pivots is no use for a deficient basis
        REQUIRE(factor.refactor_info_.use == false)
        REQUIRE(factor.refactor_info_.pivot_row.n == 0)
    end)

    SECTION("an empty column", function()
        local matrix = newMatrix(3)
        addCol(matrix, {}, {})
        addCol(matrix, { 1 }, { 2 })
        local num_col = matrix.num_col_
        local basic_index = vec(0, 1, num_col + 2)
        local factor = HFactor.new()
        factor:setup(matrix, basic_index)
        REQUIRE(factor:build() == 1)
        REQUIRE(factor.rank_deficiency == 1)
        REQUIRE(H.vecEqual(factor.row_with_no_pivot, vec(0)))
        REQUIRE(H.vecEqual(factor.col_with_no_pivot, vec(0)))
        REQUIRE(H.vecEqual(factor.var_with_no_pivot, vec(0)))
        REQUIRE(H.vecEqual(basic_index, vec(num_col + 0, 1, num_col + 2)))
        checkSolves(factor, matrix, basic_index, Random(1), "deficient", 1e-12)
    end)

    SECTION("two equal columns in the kernel", function()
        -- Columns 0 and 1 are equal. Markowitz pivots on (column 3, row 2), then the singleton
        -- (column 2, row 3), then (column 1, row 0), which cancels column 0: row 1 is left without
        -- a pivot, basis position 0 (variable 0) without a row.
        local matrix = newMatrix(4)
        addCol(matrix, { 0, 1 }, { 1, 2 })
        addCol(matrix, { 0, 1 }, { 1, 2 })
        addCol(matrix, { 2, 3 }, { 1, 1 })
        addCol(matrix, { 2, 3 }, { 1, -1 })
        local num_col = matrix.num_col_
        local basic_index = vec(0, 1, 2, 3)
        local factor = HFactor.new()
        factor:setup(matrix, basic_index)
        REQUIRE(factor:build() == 1)
        REQUIRE(factor.rank_deficiency == 1)
        REQUIRE(H.vecEqual(factor.row_with_no_pivot, vec(1)))
        REQUIRE(H.vecEqual(factor.col_with_no_pivot, vec(0)))
        REQUIRE(H.vecEqual(factor.var_with_no_pivot, vec(0)))
        REQUIRE(H.vecEqual(basic_index, vec(1, num_col + 1, 3, 2)))
        checkSolves(factor, matrix, basic_index, Random(2), "deficient", 1e-12)
    end)

    SECTION("nothing but zero columns", function()
        local matrix = newMatrix(2)
        addCol(matrix, {}, {})
        addCol(matrix, {}, {})
        local num_col = matrix.num_col_
        local basic_index = vec(1, 0)
        local factor = HFactor.new()
        factor:setup(matrix, basic_index)
        REQUIRE(factor:build() == 2)
        REQUIRE(H.vecEqual(factor.row_with_no_pivot, vec(0, 1)))
        REQUIRE(H.vecEqual(factor.col_with_no_pivot, vec(0, 1)))
        REQUIRE(H.vecEqual(factor.var_with_no_pivot, vec(1, 0)))
        REQUIRE(H.vecEqual(basic_index, vec(num_col + 0, num_col + 1)))
    end)
end)

TEST_CASE("HFactor: rank deficient random bases", "[factor_direct]", function()
    local random = Random(1357)
    for trial = 1, 30 do
        local m = 6 + random.integer(40)
        local matrix, basic_index = randomBasis(random, m, 5, 3, 0.3, 0.1)
        -- Replace some structurals of the basis by columns that depend on what stays: an empty
        -- column, a multiple of a column that stays, or the sum of two columns that stay.
        local structural = {}
        for i = 0, m - 1 do
            if basic_index[i] < matrix.num_col_ then structural[#structural + 1] = i end
        end
        local wanted = min(#structural - 2, 1 + random.integer(4))
        if wanted >= 1 then
            local replace, replaced = {}, {}
            while #replace < wanted do
                local i = structural[1 + random.integer(#structural)]
                if not replaced[i] then
                    replaced[i] = true
                    replace[#replace + 1] = i
                end
            end
            local stays = {}
            for i = 0, m - 1 do
                if not replaced[i] then stays[#stays + 1] = basic_index[i] end
            end
            -- The matrix has to be complete before the factor is set up, and the logicals are
            -- numbered after its columns: so translate the logicals once the columns are added.
            local old_num_col = matrix.num_col_
            local new_columns = {}
            for k, i in ipairs(replace) do
                local kind = k % 3
                local rows, values = {}, {}
                if kind == 1 then
                    local source_rows, source_values = columnOf(matrix, stays[1 + random.integer(#stays)])
                    for e = 1, #source_rows do
                        rows[e] = source_rows[e]
                        values[e] = 2 * source_values[e]
                    end
                elseif kind == 2 then
                    local first = 1 + random.integer(#stays)
                    local second = 1 + random.integer(#stays)
                    local sum = {}
                    for _, var in ipairs({ stays[first], stays[second] }) do
                        local source_rows, source_values = columnOf(matrix, var)
                        for e = 1, #source_rows do
                            sum[source_rows[e]] = (sum[source_rows[e]] or 0) + source_values[e]
                        end
                    end
                    for row = 0, m - 1 do
                        if sum[row] and sum[row] ~= 0 then
                            rows[#rows + 1] = row
                            values[#values + 1] = sum[row]
                        end
                    end
                end
                new_columns[k] = { position = i, rows = rows, values = values }
            end
            for _, column in ipairs(new_columns) do
                basic_index[column.position] = addCol(matrix, column.rows, column.values)
            end
            local num_col = matrix.num_col_
            for i = 0, m - 1 do
                if not replaced[i] and basic_index[i] >= old_num_col then
                    basic_index[i] = basic_index[i] - old_num_col + num_col
                end
            end

            local original = vecCopy(basic_index)
            local factor = HFactor.new()
            factor:setup(matrix, basic_index)
            local rank_deficiency = factor:build()
            local label = ("trial %d (m=%d, %d dependent)"):format(trial, m, wanted)
            REQUIRE(rank_deficiency == wanted, label .. ": build() returned " .. tostring(rank_deficiency))
            REQUIRE(factor.rank_deficiency == wanted)
            REQUIRE(factor.row_with_no_pivot.n == wanted)
            REQUIRE(factor.col_with_no_pivot.n == wanted)
            REQUIRE(factor.var_with_no_pivot.n == wanted)
            local gone, came = {}, {}
            for k = 0, wanted - 1 do
                local row = factor.row_with_no_pivot[k]
                local position = factor.col_with_no_pivot[k]
                if k > 0 then
                    REQUIRE(row > factor.row_with_no_pivot[k - 1])
                    REQUIRE(position > factor.col_with_no_pivot[k - 1])
                end
                -- The variable that was in that position of the basis is the one without a pivot,
                -- and the logical of the row without a pivot stands in that row now
                REQUIRE(factor.var_with_no_pivot[k] == original[position], label)
                REQUIRE(basic_index[row] == num_col + row, label)
                gone[original[position]] = true
                came[num_col + row] = true
            end
            -- Every other variable is still basic, and nothing else came in
            local now = {}
            for i = 0, m - 1 do now[basic_index[i]] = true end
            for i = 0, m - 1 do
                if gone[original[i]] then
                    REQUIRE(not now[original[i]], label)
                else
                    REQUIRE(now[original[i]], label)
                end
                REQUIRE(came[basic_index[i]] or not gone[basic_index[i]], label)
            end
            -- What build() leaves is the factorisation of the repaired basis
            checkSolves(factor, matrix, basic_index, random, "repaired basis", 1e-9)
            local fresh_index = vecCopy(basic_index)
            local fresh = HFactor.new()
            fresh:setup(matrix, fresh_index)
            REQUIRE(fresh:build() == 0, label .. ": the repaired basis is singular")
        end
    end
end)

TEST_CASE("HFactor: fewer and more basic variables than rows (setupGeneral)", "[factor_direct]", function()
    local random = Random(2468)
    for trial = 1, 12 do
        local m = 8 + random.integer(30)
        local matrix, full = randomBasis(random, m, 6, 3, 0.4, 0.1)
        local num_col = matrix.num_col_

        -- Fewer: the first num_basic variables of a nonsingular basis are independent
        local num_basic = m - 1 - random.integer(4)
        local basic_index = vecNew(num_basic, 0)
        for i = 0, num_basic - 1 do basic_index[i] = full[i] end
        local original = vecCopy(basic_index)
        local factor = HFactor.new()
        factor:setupGeneral(matrix, num_basic, basic_index)
        REQUIRE(factor.num_basic == num_basic)
        REQUIRE(factor:build() == 0)
        REQUIRE(factor.rank_deficiency == m - num_basic)
        REQUIRE(factor.row_with_no_pivot.n == m - num_basic)
        REQUIRE(factor.var_with_no_pivot.n == m - num_basic)
        for k = 0, m - num_basic - 1 do
            REQUIRE(factor.var_with_no_pivot[k] == -1)
            REQUIRE(factor.col_with_no_pivot[k] == num_basic + k)
        end
        -- nothing to replace, and the incomplete basis is not reordered
        REQUIRE(H.vecEqual(original, basic_index))
        REQUIRE(factor.refactor_info_.use == false)

        -- Fewer, with one variable twice: that is one dependent column
        basic_index[num_basic - 1] = basic_index[0]
        original = vecCopy(basic_index)
        factor = HFactor.new()
        factor:setupGeneral(matrix, num_basic, basic_index)
        REQUIRE(factor:build() == 1)
        REQUIRE(factor.rank_deficiency == m - num_basic + 1)
        local dependent = 0
        for k = 0, factor.rank_deficiency - 1 do
            if factor.var_with_no_pivot[k] >= 0 then
                dependent = dependent + 1
                local position = factor.col_with_no_pivot[k]
                REQUIRE(factor.var_with_no_pivot[k] == original[0])
                REQUIRE(original[position] == original[0])
                REQUIRE(basic_index[position] == num_col + factor.row_with_no_pivot[k])
            end
        end
        REQUIRE(dependent == 1)

        -- More: a nonsingular basis and some further columns. As many variables as there are too
        -- many have no pivot; they end as (fictitious) logicals past the first num_row entries,
        -- which are a nonsingular basis that the factor represents.
        local excess = 1 + random.integer(4)
        num_basic = m + excess
        basic_index = vecNew(num_basic, 0)
        local taken = {}
        for i = 0, m - 1 do
            basic_index[i] = full[i]
            taken[full[i]] = true
        end
        local added = 0
        while added < excess do
            local var = random.integer(num_col + m)
            if not taken[var] then
                taken[var] = true
                basic_index[m + added] = var
                added = added + 1
            end
        end
        shuffle(random, basic_index, num_basic)
        original = vecCopy(basic_index)
        factor = HFactor.new()
        factor:setupGeneral(matrix, num_basic, basic_index)
        REQUIRE(factor:build() == excess)
        REQUIRE(factor.rank_deficiency == excess)
        REQUIRE(factor.var_with_no_pivot.n == excess)
        local was = {}
        for i = 0, num_basic - 1 do was[original[i]] = true end
        for k = 0, excess - 1 do
            REQUIRE(was[factor.var_with_no_pivot[k]])
            REQUIRE(factor.row_with_no_pivot[k] == m + k)
        end
        for i = m, num_basic - 1 do REQUIRE(basic_index[i] >= num_col) end
        for i = 0, m - 1 do REQUIRE(was[basic_index[i]]) end
        checkSolves(factor, matrix, basic_index, random, "more basic variables than rows", 1e-9)
    end
end)

-- ---------------------------------------------------------------------------------------------
-- The rest of the interface
-- ---------------------------------------------------------------------------------------------

TEST_CASE("HFactor: setup, thresholds, time limit and changes of the matrix", "[factor_direct]", function()
    local random = Random(999)
    local m = 12
    local matrix, basic_index = randomBasis(random, m, 4, 3, 0.5, 0)
    local factor = HFactor.new()
    REQUIRE(factor.num_row == 0)
    REQUIRE(factor.rank_deficiency == 0)
    REQUIRE(factor.a_matrix_valid == false)

    -- Nothing happens for an empty set of basic variables
    factor:setup(matrix, vec())
    REQUIRE(factor.num_row == 0)

    -- Defaults: threshold 0.1, tolerance 1e-10, the Forrest-Tomlin update
    factor:setup(matrix, basic_index)
    REQUIRE(factor.num_row == m)
    REQUIRE(factor.num_col == matrix.num_col_)
    REQUIRE(factor.num_basic == m)
    REQUIRE(factor.inv_num_row == 1 / m)
    REQUIRE(factor.pivot_threshold == 0.1)
    REQUIRE(factor.pivot_tolerance == 1e-10)
    REQUIRE(factor.update_method == kUpdateMethodFt)
    REQUIRE(factor.use_original_HFactor_logic == true)
    REQUIRE(factor.time_limit_ == math.huge)
    REQUIRE(factor.a_matrix_valid == true)
    REQUIRE(factor:getBaseIndex() == basic_index)
    REQUIRE(factor:getAstart() == matrix.start_)
    REQUIRE(factor:getAindex() == matrix.index_)
    REQUIRE(factor:getAvalue() == matrix.value_)
    REQUIRE(H.kUpdateMethodFt == 1)
    REQUIRE(H.kUpdateMethodPf == 2)
    REQUIRE(H.kUpdateMethodMpf == 3)
    REQUIRE(H.kUpdateMethodApf == 4)
    REQUIRE(H.kDefaultPivotThreshold == 0.1)
    REQUIRE(H.kDefaultPivotTolerance == 1e-10)

    -- The threshold and tolerance are brought into their limits
    factor:setup(matrix, basic_index, 10, 5)
    REQUIRE(factor.pivot_threshold == 0.5)
    REQUIRE(factor.pivot_tolerance == 1.0)
    factor:setup(matrix, basic_index, 1e-9, -1)
    REQUIRE(factor.pivot_threshold == 8e-4)
    REQUIRE(factor.pivot_tolerance == 0)

    factor:setup(matrix.num_col_, m, matrix.start_, matrix.index_, matrix.value_, basic_index,
        0.2, 1e-9, 0, nil, false, kUpdateMethodPf)
    REQUIRE(factor.pivot_threshold == 0.2)
    REQUIRE(factor.pivot_tolerance == 1e-9)
    REQUIRE(factor.update_method == kUpdateMethodPf)
    REQUIRE(factor.use_original_HFactor_logic == false)

    REQUIRE(factor:setPivotThreshold(0.3))
    REQUIRE(factor.pivot_threshold == 0.3)
    REQUIRE_FALSE(factor:setPivotThreshold(1e-5))
    REQUIRE_FALSE(factor:setPivotThreshold(0.6))
    REQUIRE(factor.pivot_threshold == 0.3)
    REQUIRE(factor:setPivotThreshold())
    REQUIRE(factor.pivot_threshold == 0.1)

    factor:setTimeLimit(5)
    REQUIRE(factor.time_limit_ == 5)
    factor:setTimeLimit(-1)
    REQUIRE(factor.time_limit_ == math.huge)

    factor:setDebugReport(true)
    REQUIRE(factor.debug_report_ == true)
    factor:setDebugReport(false)

    -- New (nonbasic) columns: the matrix the factor points to is no longer valid until set again,
    -- and the record for refactorisation is dropped. The logicals move up.
    factor:setup(matrix, basic_index)
    REQUIRE(factor:build() == 0)
    REQUIRE(factor.refactor_info_.pivot_row.n == m)
    local old_num_col = matrix.num_col_
    addCol(matrix, randomColumn(random, m, 3))
    addCol(matrix, randomColumn(random, m, 2))
    factor:addCols(2)
    REQUIRE(factor.num_col == old_num_col + 2)
    REQUIRE(factor.a_matrix_valid == false)
    REQUIRE(factor.refactor_info_.pivot_row.n == 0)
    for i = 0, m - 1 do
        if basic_index[i] >= old_num_col then basic_index[i] = basic_index[i] + 2 end
    end
    factor:setupMatrix(matrix)
    REQUIRE(factor.a_matrix_valid == true)
    REQUIRE(factor:build() == 0)
    checkSolves(factor, matrix, basic_index, random, "after addCols", 1e-9)

    factor:deleteNonbasicCols(2)
    REQUIRE(factor.num_col == old_num_col)
    REQUIRE(factor.a_matrix_valid == false)
    factor:setupMatrix(matrix.start_, matrix.index_, matrix.value_)
    REQUIRE(factor.a_matrix_valid == true)
    REQUIRE(factor:getAstart() == matrix.start_)

    -- One HFactor and one HVector set up again and again for problems of other sizes, with updates
    -- in between (TestFactor.cpp keeps its factor and vectors in globals)
    local col_aq, row_ep = HVector.new(), HVector.new()
    for _, size in ipairs({ 40, 7, 90, 3, 25 }) do
        local other, other_basis = randomBasis(random, size, size, 3, 0.3, 0.1)
        factor:setup(other, other_basis)
        REQUIRE(factor:build() == 0)
        col_aq:setup(size)
        row_ep:setup(size)
        local in_basis = {}
        for i = 0, size - 1 do in_basis[other_basis[i]] = true end
        for _ = 1, 4 do
            local q, p = chooseChange(factor, other, other_basis, in_basis, random, col_aq, row_ep, 1)
            factor:update(col_aq, row_ep, p, 0)
            in_basis[other_basis[p]] = nil
            other_basis[p] = q
            in_basis[q] = true
        end
        checkSolves(factor, other, other_basis, random, "set up again", 1e-9)
        compareWithFresh(factor, other, other_basis, random, "set up again", 1e-9)
    end
end)

TEST_CASE("HFactor: pivots below the tolerance are deferred", "[factor_direct]", function()
    -- A cancellation in the kernel leaves an entry of about 2e-12: above what counts as zero
    -- (1e-14), below the pivot tolerance (1e-10). It turns up as a singleton, is refused as a
    -- pivot, and its column ends without one.
    local nearly = 1 + 2e-12
    SECTION("the small entry is alone in its row", function()
        -- Pivot (column 1, row 0); column 0 is left with -2e-12 in row 1 and nothing else there.
        local matrix = newMatrix(2)
        addCol(matrix, { 0, 1 }, { 1, 1 })
        addCol(matrix, { 0, 1 }, { 1, nearly })
        local num_col = matrix.num_col_
        local basic_index = vec(0, 1)
        local factor = HFactor.new()
        factor:setup(matrix, basic_index)
        REQUIRE(factor:build() == 1)
        REQUIRE(H.vecEqual(factor.row_with_no_pivot, vec(1)))
        REQUIRE(H.vecEqual(factor.col_with_no_pivot, vec(0)))
        REQUIRE(H.vecEqual(factor.var_with_no_pivot, vec(0)))
        REQUIRE(H.vecEqual(basic_index, vec(1, num_col + 1)))
        checkSolves(factor, matrix, basic_index, Random(4), "deferred pivot", 1e-12)
    end)

    SECTION("the small entry shares its row", function()
        -- Pivot (column 1, row 0) again, but now row 1 also holds column 2: column 0 is zeroed
        -- (zeroCol) and the row goes back among the candidates.
        local matrix = newMatrix(5)
        addCol(matrix, { 0, 1 }, { 1, 1 })
        addCol(matrix, { 0, 1 }, { 1, nearly })
        addCol(matrix, { 1, 2, 3, 4 }, { 1, 1, 1, 1 })
        addCol(matrix, { 2, 3, 4 }, { 1, 2, 3 })
        addCol(matrix, { 2, 3, 4 }, { 1, -1, 1 })
        local num_col = matrix.num_col_
        local basic_index = vec(0, 1, 2, 3, 4)
        local factor = HFactor.new()
        factor:setup(matrix, basic_index)
        REQUIRE(factor:build() == 1)
        REQUIRE(factor.row_with_no_pivot.n == 1)
        REQUIRE(H.vecEqual(factor.col_with_no_pivot, vec(0)))
        REQUIRE(H.vecEqual(factor.var_with_no_pivot, vec(0)))
        -- (HiGHS itself, given this basis, also brings in the logical of row 2)
        local row = factor.row_with_no_pivot[0]
        REQUIRE(row == 2)
        REQUIRE(basic_index[row] == num_col + row)
        checkSolves(factor, matrix, basic_index, Random(5), "deferred pivot", 1e-12)
    end)

    SECTION("a zero pivot tolerance defers nothing", function()
        local matrix = newMatrix(2)
        addCol(matrix, { 0, 1 }, { 1, 1 })
        addCol(matrix, { 0, 1 }, { 1, nearly })
        local basic_index = vec(0, 1)
        local factor = HFactor.new()
        factor:setup(matrix, basic_index, 0.1, 0)
        REQUIRE(factor:build() == 0)
        checkSolves(factor, matrix, basic_index, Random(6), "tiny pivot", 1e-9)
    end)
end)

TEST_CASE("HFactor: refactorisation that meets a small pivot falls back on INVERT", "[factor_direct]", function()
    local random = Random(5775)
    local kPivotUnit, kPivotRowSingleton, kPivotColSingleton, kPivotMarkowitz = 1, 2, 3, 4
    local tried = { [kPivotRowSingleton] = 0, [kPivotColSingleton] = 0, [kPivotMarkowitz] = 0 }
    local units = 0
    for _ = 1, 12 do
        local m = 30
        local matrix, basic_index = randomBasis(random, m, 5, 3, 0.2, 0.2)
        local factor = HFactor.new()
        factor:setup(matrix, basic_index)
        REQUIRE(factor:build() == 0)
        local info = factor.refactor_info_

        -- A unit column recorded as such (HFactor::buildSimple records them as column singletons,
        -- "in case the matrix is re-factorized after scaling"; rebuild() knows both)
        for k = 0, m - 1 do
            local var = info.pivot_var[k]
            if info.pivot_type[k] == kPivotColSingleton and var < matrix.num_col_ then
                local rows, values = columnOf(matrix, var)
                if #rows == 1 and values[1] == 1 then
                    info.pivot_type[k] = kPivotUnit
                    units = units + 1
                end
            end
        end
        info.use = true
        REQUIRE(factor:build() == 0)
        REQUIRE(factor.refactor_info_.use == true)
        checkSolves(factor, matrix, basic_index, random, "refactor with unit columns", 1e-9)

        -- Now make one recorded pivot tiny, by scaling its column: rebuild() gives up, and build()
        -- factorises from scratch
        for _, kind in ipairs({ kPivotMarkowitz, kPivotRowSingleton, kPivotColSingleton }) do
            local at
            for k = 0, m - 1 do
                if info.pivot_type[k] == kind and info.pivot_var[k] < matrix.num_col_ then at = k end
            end
            if at then
                tried[kind] = tried[kind] + 1
                local var = info.pivot_var[at]
                local saved = {}
                for iEl = matrix.start_[var], matrix.start_[var + 1] - 1 do
                    saved[iEl] = matrix.value_[iEl]
                    matrix.value_[iEl] = matrix.value_[iEl] * 1e-13
                end
                local basis = vecCopy(basic_index)
                local scaled = HFactor.new()
                scaled:setup(matrix, basis)
                -- the record of the unscaled factorisation
                scaled.refactor_info_.use = true
                scaled.refactor_info_.build_synthetic_tick = info.build_synthetic_tick
                for k = 0, m - 1 do
                    vecPush(scaled.refactor_info_.pivot_row, info.pivot_row[k])
                    vecPush(scaled.refactor_info_.pivot_var, info.pivot_var[k])
                    vecPush(scaled.refactor_info_.pivot_type, info.pivot_type[k])
                end
                local rank_deficiency = scaled:build()
                -- INVERT from scratch has run: it clears the flag
                REQUIRE(scaled.refactor_info_.use == false)
                -- A column of entries below the pivot tolerance has no pivot, unless it is taken
                -- as a singleton before the kernel, where HiGHS asks nothing of the pivot
                REQUIRE((rank_deficiency == 0 or rank_deficiency == 1))
                if rank_deficiency == 1 then REQUIRE(scaled.var_with_no_pivot[0] == var) end
                checkSolves(scaled, matrix, basis, random, "refactor falling back", 1e-9)
                for iEl, value in pairs(saved) do matrix.value_[iEl] = value end
            end
        end
    end
    REQUIRE(units > 0)
    REQUIRE(tried[kPivotMarkowitz] > 0)
    REQUIRE(tried[kPivotRowSingleton] > 0)
    REQUIRE(tried[kPivotColSingleton] > 0)
end)

TEST_CASE("HFactor: the time limit of buildKernel, with a clock standing in for HighsTimer", "[factor_direct]", function()
    -- setTimeLimit only has an effect when there is an H.HighsTimer to read (HiGHS's own class,
    -- which is not ported). Here a clock that advances by a fixed step at each reading stands in,
    -- which makes the bail-out repeatable. buildKernel reads it once at its start and then every
    -- 100 pivots (more often once an interval took over a tenth of the limit).
    local random = Random(160)
    local m = 160
    local matrix = newMatrix(m)
    for _ = 1, m do addCol(matrix, randomColumn(random, m, m)) end -- dense: a kernel of 160
    local basic_index = vecNew(m, 0)
    for i = 0, m - 1 do basic_index[i] = i end

    local function clock(step)
        local Timer = {}
        Timer.__index = Timer
        function Timer.new() return setmetatable({ time = 0 }, Timer) end
        function Timer:start() self.time = 0 end
        function Timer:read()
            local now = self.time
            self.time = now + step
            return now
        end
        return Timer
    end

    local real_timer = H.HighsTimer
    local function build(step, time_limit)
        local basis = vecCopy(basic_index)
        local factor = HFactor.new()
        factor:setup(matrix, basis)
        if time_limit then factor:setTimeLimit(time_limit) end
        H.HighsTimer = clock(step)
        local result = factor:build()
        H.HighsTimer = real_timer
        return result, factor, basis
    end

    -- No limit: the clock is not looked at
    local result, factor, basis = build(1e6, nil)
    REQUIRE(result == 0)
    REQUIRE(factor.kernel_dim == m)
    REQUIRE(factor.min_time_bound_ == math.huge)
    REQUIRE(factor.max_time_bound_ == 0)
    checkSolves(factor, matrix, basis, random, "dense kernel", 1e-9)

    -- A limit that is not reached: the same factorisation, and the bounds on the time are recorded
    local result_limit, factor_limit, basis_limit = build(1, 1e9)
    REQUIRE(result_limit == 0)
    REQUIRE(H.vecEqual(basis, basis_limit))
    REQUIRE(H.vecEqual(factor.u_pivot_value, factor_limit.u_pivot_value))
    REQUIRE(factor_limit.min_time_bound_ >= 1)
    REQUIRE(factor_limit.min_time_bound_ < 1e9)
    REQUIRE(factor_limit.max_time_bound_ == factor_limit.min_time_bound_)

    -- The first look at the clock (after 100 pivots) is past the limit
    result = build(1, 0.5)
    REQUIRE(result == -1)
    REQUIRE(H.kBuildKernelReturnTimeout == -1)

    -- Each interval takes 15 against a limit of 100: the clock is read after 100 pivots, then
    -- every 10, then at every pivot, until it shows more than the limit
    result = build(15, 100)
    REQUIRE(result == -1)

    -- A negative limit is no limit
    local basis_none = vecCopy(basic_index)
    factor = HFactor.new()
    factor:setup(matrix, basis_none)
    factor:setTimeLimit(-5)
    H.HighsTimer = clock(1e6)
    local result_none = factor:build()
    H.HighsTimer = real_timer
    REQUIRE(result_none == 0)
end)

TEST_CASE("HFactor: addRows", "[factor_direct]", function()
    -- HFactor::addRows extends the factors for new rows whose logicals are basic. HiGHS itself
    -- never calls it (kExtendInvertWhenAddingRows is false, and the function asserts that it is
    -- true), and it is not finished there: the new rows of L are right as BTRAN uses them (row-wise,
    -- by pivotal row), but as FTRAN uses them (column-wise) each new entry is put in the column whose
    -- POSITION is the pivotal row's index, which is the right column only when INVERT pivoted on
    -- row i in its step i. The port follows HiGHS, so this checks BTRAN on any basis, and FTRAN on
    -- bases that INVERT pivots in row order (lower triangular ones).
    --
    -- addRows needs HighsSparseMatrix for the new rows of L; when that is not loaded, the little
    -- of it that addRows uses stands in here.
    local real_matrix, real_format = H.HighsSparseMatrix, H.MatrixFormat
    local stand_in = not real_matrix
    if stand_in then
        local Matrix = {}
        Matrix.__index = Matrix
        function Matrix.new()
            return setmetatable({ format_ = 1, num_col_ = 0, num_row_ = 0, start_ = vec(0), index_ = vec(),
                value_ = vec() }, Matrix)
        end
        function Matrix:getColwise()
            local columns = Matrix.new()
            columns.num_col_, columns.num_row_ = self.num_col_, self.num_row_
            local count = {}
            for iCol = 0, self.num_col_ do count[iCol] = 0 end
            for iEl = 0, self.index_.n - 1 do count[self.index_[iEl]] = count[self.index_[iEl]] + 1 end
            for iCol = 0, self.num_col_ - 1 do vecPush(columns.start_, columns.start_[iCol] + count[iCol]) end
            local put = {}
            for iCol = 0, self.num_col_ - 1 do put[iCol] = columns.start_[iCol] end
            for iRow = 0, self.num_row_ - 1 do
                for iEl = self.start_[iRow], self.start_[iRow + 1] - 1 do
                    local iCol = self.index_[iEl]
                    columns.index_[put[iCol]] = iRow
                    columns.value_[put[iCol]] = self.value_[iEl]
                    put[iCol] = put[iCol] + 1
                end
            end
            columns.index_.n, columns.value_.n = self.index_.n, self.index_.n
            return columns
        end
        H.HighsSparseMatrix = Matrix
        H.MatrixFormat = real_format or { kColwise = 1, kRowwise = 2, kRowwisePartitioned = 3 }
    end

    local random = Random(7117)

    -- Adds 1 to 4 random rows to the matrix and the factor, and checks solves with the extended
    -- factor against the extended basis matrix.
    local function extend(factor, matrix, basic_index, check_ftran, label)
        local m, num_col = matrix.num_row_, matrix.num_col_
        -- The new rows, row-wise over the structural columns
        local num_new_row = 1 + random.integer(4)
        local new_rows = { num_col_ = num_col, num_row_ = num_new_row, start_ = vec(0), index_ = vec(),
            value_ = vec() }
        local row_entries = {}
        for iRow = 0, num_new_row - 1 do
            local columns, values = randomColumn(random, num_col, 1 + random.integer(6))
            row_entries[iRow] = {}
            for e = 1, #columns do
                vecPush(new_rows.index_, columns[e])
                vecPush(new_rows.value_, values[e])
                row_entries[iRow][columns[e]] = values[e]
            end
            vecPush(new_rows.start_, new_rows.index_.n)
        end
        -- The extended matrix, column-wise, for the check
        local extended = newMatrix(m + num_new_row)
        for iCol = 0, num_col - 1 do
            local rows, values = columnOf(matrix, iCol)
            for iRow = 0, num_new_row - 1 do
                if row_entries[iRow][iCol] then
                    rows[#rows + 1] = m + iRow
                    values[#values + 1] = row_entries[iRow][iCol]
                end
            end
            addCol(extended, rows, values)
        end
        -- The logicals of the new rows are basic. (The old logicals keep their numbers.)
        for iRow = 0, num_new_row - 1 do vecPush(basic_index, num_col + m + iRow) end

        factor:addRows(new_rows)
        REQUIRE(factor.num_row == m + num_new_row)
        REQUIRE(factor.a_matrix_valid == false)
        REQUIRE(factor.refactor_info_.pivot_row.n == 0)
        factor:setupMatrix(extended)

        -- Solves on the regular path, with vectors of the new size
        local B = denseBasis(extended, basic_index)
        local size = m + num_new_row
        local v = HVector.new()
        v:setup(size)
        for _, count in ipairs({ 1, 3, size }) do
            local c = randomRhs(random, size, count)
            setRhs(v, c, size)
            factor:btranCall(v, 1)
            local residual = residualBT(B, size, v.array, c)
            note("addRows BTRAN", residual)
            REQUIRE(residual <= 1e-9, label .. ": BTRAN residual " .. residual)
            if check_ftran then
                local b = randomRhs(random, size, count)
                setRhs(v, b, size)
                factor:ftranCall(v, 1)
                residual = residualB(B, size, v.array, b)
                note("addRows FTRAN", residual)
                REQUIRE(residual <= 1e-9, label .. ": FTRAN residual " .. residual)
            end
        end
    end

    local function body()
        -- Any basis, after INVERT or after a few Forrest-Tomlin updates: BTRAN
        for _, m in ipairs({ 6, 25, 60 }) do
            for _, update_first in ipairs({ false, true }) do
                local matrix, basic_index = randomBasis(random, m, m, 3, 0.4, 0.1)
                local factor = HFactor.new()
                factor:setup(matrix, basic_index)
                REQUIRE(factor:build() == 0)
                if update_first then
                    local in_basis = {}
                    for i = 0, m - 1 do in_basis[basic_index[i]] = true end
                    local col_aq, row_ep = HVector.new(), HVector.new()
                    col_aq:setup(m)
                    row_ep:setup(m)
                    for _ = 1, 3 do
                        local q, p = chooseChange(factor, matrix, basic_index, in_basis, random, col_aq, row_ep, 1)
                        factor:update(col_aq, row_ep, p, 0)
                        in_basis[basic_index[p]] = nil
                        basic_index[p] = q
                        in_basis[q] = true
                    end
                end
                extend(factor, matrix, basic_index, false, "any basis")
            end
        end

        -- Lower triangular bases: INVERT takes column i and row i in its step i, as row
        -- singletons, and puts what is below the diagonal into L. FTRAN is right then, too.
        for _, m in ipairs({ 5, 20, 50 }) do
            local matrix = newMatrix(m)
            for j = 0, m - 1 do
                local rows, values = { j }, { (1.5 + random.fraction()) * (random.fraction() < 0.5 and -1 or 1) }
                for i = j + 1, m - 1 do
                    if random.fraction() < 3 / m then
                        rows[#rows + 1] = i
                        values[#values + 1] = random.value()
                    end
                end
                addCol(matrix, rows, values)
            end
            local basic_index = vecNew(m, 0)
            for i = 0, m - 1 do basic_index[i] = i end
            local factor = HFactor.new()
            factor:setup(matrix, basic_index)
            REQUIRE(factor:build() == 0)
            for i = 0, m - 1 do
                REQUIRE(factor.l_pivot_index[i] == i)
                REQUIRE(basic_index[i] == i)
            end
            REQUIRE(factor.l_index.n > 0)
            extend(factor, matrix, basic_index, true, "triangular basis")
            -- and once more on top of that
            local grown = newMatrix(factor.num_row)
            local start, index, value = factor:getAstart(), factor:getAindex(), factor:getAvalue()
            grown.num_col_, grown.start_, grown.index_, grown.value_ = m, start, index, value
            extend(factor, grown, basic_index, true, "triangular basis, again")
        end
    end

    -- (pcall only to take the stand-in away again whatever happens)
    local ok, problem = pcall(body)
    if stand_in then
        H.HighsSparseMatrix = real_matrix
        H.MatrixFormat = real_format
    end
    if not ok then error(problem, 0) end
end)

-- ---------------------------------------------------------------------------------------------
-- The cases of TestFactor.cpp that only need a matrix
-- ---------------------------------------------------------------------------------------------

-- The constraint matrix of an MPS file in fixed layout without spaces in names: enough for
-- check/instances/adlittle.mps. Rows and columns are numbered as they appear, as HiGHS does.
local function readMpsMatrix(path)
    local text = H.readFile(path)
    if not text then return nil end
    local section
    local row_index, num_row = {}, 0
    local columns, column_of = {}, {}
    for line in text:gmatch("[^\r\n]+") do
        if line:sub(1, 1) ~= " " then
            section = line:match("^(%S+)")
        elseif section == "ROWS" then
            local kind, name = line:match("^%s*(%S+)%s+(%S+)")
            if kind == "N" then
                row_index[name] = -1
            else
                row_index[name] = num_row
                num_row = num_row + 1
            end
        elseif section == "COLUMNS" then
            local fields = {}
            for field in line:gmatch("%S+") do fields[#fields + 1] = field end
            local column = column_of[fields[1]]
            if not column then
                column = { rows = {}, values = {} }
                column_of[fields[1]] = column
                columns[#columns + 1] = column
            end
            for at = 2, #fields, 2 do
                local row = row_index[fields[at]]
                if row >= 0 then
                    column.rows[#column.rows + 1] = row
                    column.values[#column.values + 1] = tonumber(fields[at + 1])
                end
            end
        end
    end
    local matrix = newMatrix(num_row)
    for _, column in ipairs(columns) do addCol(matrix, column.rows, column.values) end
    return matrix
end

TEST_CASE("HFactor: Factor-get-set-invert of TestFactor.cpp, directly on adlittle", "[factor_direct]", function()
    -- As the case of that name in TestFactor.lua, with the matrix read here instead of through the
    -- Highs class and the generator above instead of HighsRandom. The 74 basis changes are those of
    -- HiGHS's test (from the all-logical basis, with an INVERT before the 51st).
    local matrix = readMpsMatrix("tests/instances/adlittle.mps")
    REQUIRE(matrix ~= nil)
    local num_col, num_row = matrix.num_col_, matrix.num_row_
    REQUIRE(num_col == 97)
    REQUIRE(num_row == 56)
    REQUIRE(matrix.index_.n == 383)
    local variable_out = vec(97, 151, 124, 101, 138, 130, 102, 143, 146, 140, 142,
        116, 48, 1, 126, 134, 144, 117, 69, 3, 110, 101,
        31, 30, 56, 100, 139, 129, 128, 127, 53, 150, 114,
        131, 113, 111, 108, 136, 63, 120, 106, 112, 123, 59,
        45, 71, 141, 132, 135, 121, 4, 144, 26, 145, 137,
        98, 52, 6, 125, 134, 105, 27, 55, 147, 90, 103,
        64, 3, 99, 50, 58, 80, 117, 119)
    local variable_in = vec(1, 69, 76, 95, 75, 71, 48, 56, 3, 77, 80, 6, 50,
        55, 30, 31, 64, 53, 72, 101, 3, 134, 90, 51, 0, 2,
        61, 60, 59, 117, 52, 47, 63, 35, 38, 26, 41, 4, 144,
        25, 44, 29, 45, 32, 24, 5, 68, 66, 56, 94, 67, 91,
        27, 7, 58, 18, 69, 92, 31, 63, 12, 14, 6, 74, 30,
        11, 49, 79, 53, 81, 42, 82, 58, 1)
    local random = Random(1)
    local solution = vecNew(num_row, 0)
    local basic_set = vec()
    for iRow = 0, num_row - 1 do
        solution[iRow] = random.fraction()
        vecPush(basic_set, num_col + iRow)
    end
    local rhs, col_aq, row_ep = HVector.new(), HVector.new(), HVector.new()
    rhs:setup(num_row)
    col_aq:setup(num_row)
    row_ep:setup(num_row)
    local factor = HFactor.new()
    factor:setup(matrix, basic_set)
    REQUIRE(factor:build() == 0)
    local basis_change

    -- testSolve() of TestFactor.cpp; returns the largest of its four errors
    local function testSolve()
        local pick = Random(basis_change + 1000)
        local error_norm = 0
        local iCol = pick.integer(num_row)
        -- Sparse FTRAN: of a basic column, giving a unit vector
        rhs:clear()
        collectAj(matrix, rhs, basic_set[iCol], 1)
        factor:ftranCall(rhs, 1)
        for iRow = 0, num_row - 1 do
            error_norm = max(abs((iRow == iCol and 1 or 0) - rhs.array[iRow]), error_norm)
        end
        -- Sparse BTRAN: of a row of the basis matrix, giving a unit vector
        iCol = pick.integer(num_row)
        local unit = vecNew(num_row, 0)
        unit[iCol] = 1.0
        rhs:clear()
        for jCol = 0, num_row - 1 do
            rhs.array[jCol] = computeDot(matrix, unit, basic_set[jCol])
            if rhs.array[jCol] ~= 0 then
                rhs.index[rhs.count] = jCol
                rhs.count = rhs.count + 1
            end
        end
        factor:btranCall(rhs, 1)
        for iRow = 0, num_row - 1 do
            error_norm = max(abs((iRow == iCol and 1 or 0) - rhs.array[iRow]), error_norm)
        end
        -- Dense FTRAN: of B times the solution
        rhs:clear()
        for jCol = 0, num_row - 1 do collectAj(matrix, rhs, basic_set[jCol], solution[jCol]) end
        factor:ftranCall(rhs, 1)
        for iRow = 0, num_row - 1 do
            error_norm = max(abs(solution[iRow] - rhs.array[iRow]), error_norm)
        end
        -- Dense BTRAN: of B^T times the solution
        rhs:clear()
        for jCol = 0, num_row - 1 do
            rhs.array[jCol] = computeDot(matrix, solution, basic_set[jCol])
            if rhs.array[jCol] ~= 0 then
                rhs.index[rhs.count] = jCol
                rhs.count = rhs.count + 1
            end
        end
        factor:btranCall(rhs, 1)
        for iRow = 0, num_row - 1 do
            error_norm = max(abs(solution[iRow] - rhs.array[iRow]), error_norm)
        end
        note("adlittle solve error", error_norm)
        return error_norm
    end

    local function iterate(out, into)
        local row_out = -1
        for iRow = 0, num_row - 1 do
            if basic_set[iRow] == out then
                row_out = iRow
                break
            end
        end
        if row_out < 0 then return false, "variable " .. out .. " is not basic" end
        row_ep:clear()
        row_ep.count = 1
        row_ep.index[0] = row_out
        row_ep.array[row_out] = 1
        row_ep.packFlag = true
        factor:btranCall(row_ep, 1)

        col_aq:clear()
        col_aq.packFlag = true
        collectAj(matrix, col_aq, into, 1)
        factor:ftranCall(col_aq, 1)

        basic_set[row_out] = into
        local rebuild_reason = factor:update(col_aq, row_ep, row_out, 0)
        if rebuild_reason ~= 0 then return false, "rebuild asked for" end
        local error_norm = testSolve()
        -- HiGHS's test allows 1e-4 here
        return error_norm <= 1e-9, "solve error " .. error_norm
    end

    local from_basis_change = 0
    local to_basis_change = 65
    for change = from_basis_change, to_basis_change - 1 do
        basis_change = change
        if basis_change == 50 then REQUIRE(factor:build() == 0) end
        local ok, why = iterate(variable_out[basis_change], variable_in[basis_change])
        REQUIRE(ok, ("basis change %d: %s"):format(basis_change, tostring(why)))
    end

    local get_basic_set = vecCopy(basic_set)
    local invert = factor:getInvert()
    local invert_set = {}
    from_basis_change = to_basis_change
    to_basis_change = variable_out.n
    for change = from_basis_change, to_basis_change - 1 do
        basis_change = change
        local ok, why = iterate(variable_out[basis_change], variable_in[basis_change])
        REQUIRE(ok, ("basis change %d: %s"):format(basis_change, tostring(why)))
        invert_set[#invert_set + 1] = factor:getInvert()
    end
    basis_change = -1
    for iRow = 0, num_row - 1 do basic_set[iRow] = get_basic_set[iRow] end
    factor:setInvert(invert)
    REQUIRE(testSolve() <= 1e-9)

    for change = from_basis_change, to_basis_change - 1 do
        basis_change = change
        local ok, why = iterate(variable_out[basis_change], variable_in[basis_change])
        REQUIRE(ok, ("basis change %d again: %s"):format(basis_change, tostring(why)))
    end

    -- Factor-dense-tran of TestFactor.cpp solves with plain vectors after an INVERT of an optimal
    -- basis; here the basis reached above stands in for it.
    REQUIRE(factor:build() == 0)
    local B = denseBasis(matrix, basic_set)
    local x = { n = num_row }
    for iRow = 0, num_row - 1 do x[iRow] = 0 end
    for jCol = 0, num_row - 1 do
        local rows, values = columnOf(matrix, basic_set[jCol])
        for e = 1, #rows do x[rows[e]] = x[rows[e]] + solution[jCol] * values[e] end
    end
    local b = vecCopy(x)
    factor:ftranCall(x)
    local error_norm = 0
    for iRow = 0, num_row - 1 do error_norm = max(abs(solution[iRow] - x[iRow]), error_norm) end
    note("adlittle solve error", error_norm)
    REQUIRE(error_norm <= 1e-9)
    REQUIRE(residualB(B, num_row, x, b) <= 1e-9)
    local y = { n = num_row }
    for jCol = 0, num_row - 1 do y[jCol] = computeDot(matrix, solution, basic_set[jCol]) end
    factor:btranCall(y)
    error_norm = 0
    for iRow = 0, num_row - 1 do error_norm = max(abs(solution[iRow] - y[iRow]), error_norm) end
    note("adlittle solve error", error_norm)
    REQUIRE(error_norm <= 1e-9)
end)

TEST_CASE("HFactor: study-factor of TestFactor.cpp, directly", "[factor_direct]", function()
    -- As the case study-factor in TestFactor.lua, with collectAj and the generator of this file
    -- standing in for HighsSparseMatrix and HighsRandom. It also checks what HiGHS's comments say
    -- of the basis after each INVERT.
    local dim = 3
    local random = Random(3)
    local epsilon = 1e-9
    local kPivotTolerance = 1e-8
    local kNumericalTroubleTolerance = 1e-7

    local matrix = newMatrix(dim)
    matrix.num_col_ = 6
    matrix.start_ = vec(0, 2, 4, 6, 8, 10, 12)
    matrix.index_ = vec(0, 1, 1, 2, 0, 2, 0, 2, 0, 2, 0, 2)
    local almost_parallel_0 = 1 + epsilon * random.fraction()
    local almost_parallel_1 = 1 + epsilon * random.fraction()
    matrix.value_ = vec(1, 1, 1, 1, 1, 1, 1, 1, almost_parallel_0, almost_parallel_1, 1, -1)
    local kParallelTo2 = dim
    local kAlmostParallelTo2 = kParallelTo2 + 1
    local kOrthogonalTo2 = kAlmostParallelTo2 + 1
    local hat_a_q, pi_p, rhs = HVector.new(), HVector.new(), HVector.new()
    hat_a_q:setup(dim)
    pi_p:setup(dim)
    rhs:setup(dim)
    local basis = vec(0, 1, 2)
    local factor = HFactor.new()
    factor:setup(matrix, basis)

    local update_solve_synthetic_tick
    local invert_synthetic_tick
    local illegal_hint = -2147483647
    local hint = illegal_hint
    local last_rank_deficiency

    local function testInvert()
        local solution = vec()
        rhs:clear()
        for iCol = 0, dim - 1 do
            local value = random.fraction()
            vecPush(solution, value)
            local iVar = basis[iCol]
            if iVar < matrix.num_col_ then
                for iEl = matrix.start_[iVar], matrix.start_[iVar + 1] - 1 do
                    rhs.array[matrix.index_[iEl]] = rhs.array[matrix.index_[iEl]] + matrix.value_[iEl] * value
                end
            else
                rhs.array[iVar - matrix.num_col_] = rhs.array[iVar - matrix.num_col_] + value
            end
        end
        rhs.count = dim
        factor:ftranCall(rhs, 1)
        local error = 0
        for iCol = 0, dim - 1 do error = error + abs(rhs.array[iCol] - solution[iCol]) end
        return error
    end

    local function analyseFactor()
        return testInvert() < 1e-10
    end

    local function invert()
        last_rank_deficiency = factor:build()
        update_solve_synthetic_tick = 0
        invert_synthetic_tick = factor.build_synthetic_tick
    end

    local function updateOk(entering_column, leaving_row)
        hat_a_q:clear()
        collectAj(matrix, hat_a_q, entering_column, 1)
        hat_a_q.packFlag = true
        factor:ftranCall(hat_a_q, 1)
        update_solve_synthetic_tick = update_solve_synthetic_tick + hat_a_q.synthetic_tick

        pi_p:clear()
        pi_p.count = 1
        pi_p.index[0] = leaving_row
        pi_p.array[leaving_row] = 1
        pi_p.packFlag = true
        factor:btranCall(pi_p, 1)
        update_solve_synthetic_tick = update_solve_synthetic_tick + pi_p.synthetic_tick

        hint = factor:update(hat_a_q, pi_p, leaving_row, hint)
        REQUIRE(hint == illegal_hint)
        basis[leaving_row] = entering_column
        return analyseFactor()
    end

    local function replaceStructurals()
        -- Have to introduce logicals in this order to avoid singularity
        for iRow = dim - 1, 0, -1 do REQUIRE(updateOk(matrix.num_col_ + iRow, iRow)) end
    end

    local function replaceLogicals()
        for iRow = 0, dim - 1 do REQUIRE(updateOk(iRow, iRow)) end
    end

    invert()
    REQUIRE(last_rank_deficiency == 0)
    REQUIRE(testInvert() < 1e-12)

    replaceStructurals()
    replaceLogicals()
    replaceStructurals()
    replaceLogicals()

    if update_solve_synthetic_tick > invert_synthetic_tick then invert() end

    local ok_basis = vecCopy(basis)
    -- Column kParallelTo2 is the same as column 2, so replacing column
    -- 0 (or 1) - basis entry 2 (or 1) by kParallelTo2 yields a singular
    -- matrix
    local pivot_row = 2
    REQUIRE(basis[pivot_row] ~= 2)
    REQUIRE(not updateOk(kParallelTo2, pivot_row))

    -- Factor the singular basis
    invert()
    REQUIRE(last_rank_deficiency == 1)
    -- "After INVERT, basis is [3, 1, 8], where the 8 is the identity
    -- column variable replacing column 2 to ensure non-singularity"
    REQUIRE(H.vecEqual(basis, vec(3, 1, 8)))
    REQUIRE(H.vecEqual(factor.var_with_no_pivot, vec(2)))
    REQUIRE(H.vecEqual(factor.row_with_no_pivot, vec(2)))
    REQUIRE(testInvert() < 1e-12)
    -- "Recover the non-singular basis [2, 1, 0]"
    REQUIRE(H.vecEqual(ok_basis, vec(2, 1, 0)))
    for iRow = 0, dim - 1 do basis[iRow] = ok_basis[iRow] end
    invert()
    REQUIRE(last_rank_deficiency == 0)
    -- "After INVERT the basis is [0, 1, 2]"
    REQUIRE(H.vecEqual(basis, vec(0, 1, 2)))

    -- Column kAlmostParallelTo2 is almost the same as column 2, so
    -- replacing column 0 (or 1) - basis entry 0 (or 1) by kAlmostParallelTo2
    -- yields an ill-conditioned matrix
    pivot_row = 0
    REQUIRE(basis[pivot_row] ~= 2)
    REQUIRE(not updateOk(kAlmostParallelTo2, pivot_row))

    -- Column kOrthogonalTo2 is orthogonal to column 2 of the matrix, so
    -- using it to replace kAlmostParallelTo2 makes the basis matrix
    -- well-conditioned again.
    REQUIRE(updateOk(kOrthogonalTo2, pivot_row))
end)

-- ---------------------------------------------------------------------------------------------
-- Against HiGHS itself
-- ---------------------------------------------------------------------------------------------

-- What HiGHS 1.16.0 (highspy) made of these bases. Each was given to it as the (alien) basis of an
-- LP with zero costs and all variables and rows free, so that the basis is optimal as it stands:
--
--   h.setOptionValue("presolve", "off"); h.setOptionValue("simplex_scale_strategy", 0)
--   h.passModel(lp); h.setBasis(basis); h.run()        # no iterations
--   h.getBasicVariables()                              # `order`
--   h.getBasisSolve(rhs); h.getBasisTransposeSolve(rhs)    # `ftran`, `btran`
--
-- HiGHS first factorises the set of basic variables with HFactor in accommodateAlienBasis()
-- (lp_data/HighsSolution.cpp), which also accepts fewer or more variables than rows and replaces
-- dependent ones by logicals, and then the simplex solver inverts the repaired basis, taken in
-- increasing order of the variables. `basic` is the set that was given, `order` the basic
-- variables as INVERT left them, and the solves are FTRAN and BTRAN of `rhs` with that INVERT.
-- Matrix entries have two decimals, right-hand sides three; the results are printed in full.
local highs_cases = {
    { kind = "regular", num_row = 4, num_col = 6,
        start = { 0, 1, 2, 4, 5, 6, 8 },
        index = { 1, 2, 0, 2, 3, 0, 0, 2 },
        value = { 2.5, -1.67, 1.02, -0.67, 1.0, 0.53, 0.68, -0.83 },
        basic = { 0, 1, 3, 6 },
        order = { 6, 0, 1, 3 },
        solves = {
            { rhs = { 0.0, 0.0, 0.0, 1.5 },
                ftran = { 0.0, 0.0, 0.0, 1.5 },
                btran = { 0.0, 0.0, 0.0, 1.5 } },
            { rhs = { 3.531, -3.778, 1.467, -2.698 },
                ftran = { 3.531, -1.5112, -0.8784431137724552, -2.698 },
                btran = { 3.531, -1.5112, -0.8784431137724552, -2.698 } },
        } },
    { kind = "singular", num_row = 4, num_col = 7,
        start = { 0, 1, 2, 4, 7, 8, 10, 10 },
        index = { 3, 1, 3, 2, 0, 2, 3, 3, 3, 2 },
        value = { 2.5, 2.5, 0.31, -1.67, -1.95, 0.52, -0.09, 0.88, 0.75, 0.31 },
        basic = { 0, 3, 6, 8 },
        order = { 3, 8, 9, 0 },
        solves = {
            { rhs = { 0.0, 0.0, 1.5, 0.0 },
                ftran = { 0.0, 0.0, 1.5, 0.0 },
                btran = { 0.4, 0.0, 1.5, 0.0 } },
            { rhs = { -2.636, 2.87, 0.797, -1.223 },
                ftran = { 1.3517948717948718, 2.87, 0.09406666666666674, -0.44053538461538466 },
                btran = { 1.5869066666666667, 2.87, 0.797, -0.4892 } },
        } },
    { kind = "fewer", num_row = 4, num_col = 6,
        start = { 0, 1, 2, 5, 8, 11, 14 },
        index = { 3, 0, 0, 1, 2, 2, 0, 3, 1, 0, 3, 1, 2, 3 },
        value = { 1.0, 1.22, 0.43, -1.31, 0.86, -1.93, 0.82, 0.22, 0.17, -0.73, -0.42, -0.85, 0.45, 0.43 },
        basic = { 2, 3 },
        order = { 6, 2, 3, 9 },
        solves = {
            { rhs = { 0.0, 0.0, 0.0, 1.5 },
                ftran = { 0.0, 0.0, 0.0, 1.5 },
                btran = { 0.0, 0.11224933749950561, 0.17098445595854925, 1.5 } },
            { rhs = { -1.083, -1.646, -2.025, 3.399 },
                ftran = { -2.9427593639995253, 1.2564885496183205, 1.609108887394692, 3.0449960447731677 },
                btran = { -1.083, 1.5420865799153582, 0.9765388601036271, 3.399 } },
        } },
    { kind = "more", num_row = 4, num_col = 6,
        start = { 0, 1, 4, 5, 7, 10, 13 },
        index = { 0, 3, 2, 0, 3, 1, 2, 2, 0, 1, 0, 3, 1 },
        value = { 2.5, -0.81, 1.21, 0.81, 2.5, 1.89, 0.98, 0.58, 0.56, 0.53, -0.83, 0.3, -0.88 },
        basic = { 0, 1, 2, 3, 4, 8 },
        order = { 0, 3, 8, 1 },
        solves = {
            { rhs = { 0.0, 0.0, 1.5, 0.0 },
                ftran = { 0.0, 0.0, 1.5, 0.0 },
                btran = { 0.0, -0.7777777777777778, 1.5, 2.2407407407407405 } },
            { rhs = { -1.193, -2.403, 0.515, 0.269 },
                ftran = { -0.36960000000000004, -1.2714285714285716, 2.1628395061728396, -0.33209876543209876 },
                btran = { -0.4772, -1.5384656084656085, 0.515, -0.03997777777777787 } },
        } },
    { kind = "regular", num_row = 7, num_col = 10,
        start = { 0, 2, 7, 9, 10, 14, 19, 22, 26, 31, 32 },
        index = { 1, 0, 4, 3, 6, 2, 5, 5, 3, 5, 5, 6, 4, 1, 3, 2, 4, 5, 1, 4, 6, 1, 1, 4, 3, 2, 2, 4, 6, 3, 0, 2 },
        value = { 0.55, 1.88, 0.59, -0.09, 0.36, -1.69, -0.44, 0.78, 1.35, 2.5, -0.77, 0.08, -0.4, -1.93, 0.39,
            0.43, 1.62, 0.1, -0.69, -0.22, 1.12, 0.56, 0.88, -0.71, 0.31, 0.95, 0.64, -0.51, 0.43, 0.74, -0.8, -0.42 },
        basic = { 0, 1, 2, 3, 4, 5, 6 },
        order = { 0, 5, 1, 2, 6, 3, 4 },
        solves = {
            { rhs = { 0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 0.0 },
                ftran = { 0.0, 0.0, 0.0, 1.111111111111111, 0.0, -0.3466666666666666, 0.0 },
                btran = { -0.012050602073425504, 0.04119114890552718, -0.14611372599932704, 1.111111111111111,
                    -0.21116206074617838, 0.0, -0.06207383638504862 } },
            { rhs = { -3.69, -3.287, -0.489, -3.61, 1.232, -1.205, 2.715 },
                ftran = { -1.9627659574468086, 1.1696696150298145, 0.5869573576703079, -2.972848139015778,
                    2.139276419854956, 0.9167135095760864, 1.3463220125142272 },
                btran = { -1.7306058334783594, -0.7935655146557897, 0.1567018083494055, -2.395585185185185,
                    -1.8021381237534042, -0.48200000000000004, 1.1427913401620473 } },
        } },
    { kind = "singular", num_row = 7, num_col = 12,
        start = { 0, 5, 8, 10, 11, 12, 13, 17, 22, 24, 26, 26, 31 },
        index = { 5, 4, 2, 6, 1, 2, 3, 4, 1, 2, 3, 2, 6, 2, 4, 6, 0, 6, 2, 1, 4, 3, 3, 6, 3, 4, 5, 4, 2, 6, 1 },
        value = { 1.93, 0.29, 0.62, 0.72, -0.41, -0.29, 0.42, 1.52, 1.58, -0.65, 1.0, 2.5, 2.5, -0.84, 0.54, -0.79,
            -1.71, -0.76, 0.87, -0.19, -0.18, -0.56, -0.29, 0.2, -0.98, -0.19, 3.86, 0.58, 1.24, 1.44, -0.82 },
        basic = { 0, 2, 4, 5, 10, 11, 12 },
        order = { 12, 2, 4, 15, 16, 11, 5 },
        solves = {
            { rhs = { 0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 0.0 },
                ftran = { 0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 0.0 },
                btran = { 0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 0.0 } },
            { rhs = { -1.805, 3.784, 2.17, 3.132, -2.342, -2.445, -2.853 },
                ftran = { -1.805, 2.0661999081786577, 1.71938814192956, 3.132, -1.9746165803108808,
                    -0.633419689119171, -0.7763502590673576 },
                btran = { -1.805, 2.7520253164556965, 0.868, 3.132, -2.342, 0.45000745064602876, -1.1412 } },
        } },
    { kind = "fewer", num_row = 7, num_col = 10,
        start = { 0, 1, 3, 8, 10, 13, 18, 19, 24, 29, 30 },
        index = { 2, 6, 0, 4, 5, 6, 0, 2, 1, 6, 4, 5, 1, 0, 4, 5, 2, 1, 3, 6, 0, 1, 5, 4, 6, 0, 2, 1, 4, 0 },
        value = { 1.0, 0.73, 1.86, 0.08, -1.38, 0.31, -0.44, -0.89, 0.45, -1.45, -0.52, -0.08, 1.95, 0.84, -1.29,
            0.81, 0.98, 0.44, -1.4, -0.63, 0.11, 0.66, 0.66, -0.89, 0.43, 0.68, -0.75, -0.93, 0.84, -0.08 },
        basic = { 0, 1, 3, 4, 5, 13 },
        order = { 5, 3, 0, 13, 4, 15, 1 },
        solves = {
            { rhs = { 0.0, 0.0, 1.5, 0.0, 0.0, 0.0, 0.0 },
                ftran = { 0.0, 0.0, 1.5, 0.0, 0.0, 0.0, 0.0 },
                btran = { -0.039790301538872086, 0.32668019254288744, 1.5, 0.0, 1.225050722035828, 0.0,
                    0.10138350803055128 } },
            { rhs = { 1.675, -0.319, 1.562, -0.566, 0.802, -2.329, 0.512 },
                ftran = { -0.587441699786112, 0.2338336115346114, 2.13769286579039, -0.566, -0.08500039860752971,
                    -1.8599722550618518, 1.1658338859249107 },
                btran = { 0.19825442614008454, -0.07659722161280935, 1.562, -0.566, -1.471239581048035, -2.329,
                    0.1962284484649902 } },
        } },
    { kind = "more", num_row = 7, num_col = 10,
        start = { 0, 2, 6, 8, 11, 14, 17, 20, 24, 28, 31 },
        index = { 5, 3, 4, 3, 5, 1, 1, 5, 0, 6, 4, 2, 3, 5, 2, 3, 5, 1, 4, 6, 0, 4, 2, 3, 1, 5, 6, 2, 1, 2, 4 },
        value = { 1.62, -0.21, -1.5, -0.34, 0.68, 0.39, 1.15, -0.48, 1.64, -0.06, -0.34, 1.32, 0.44, 0.54, -0.46,
            1.09, 0.32, 0.11, 0.92, 1.2, 0.64, -0.92, -0.93, 0.89, 0.55, -0.71, -0.25, -0.77, 0.6, -0.88, -0.46 },
        basic = { 0, 1, 2, 4, 5, 6, 10, 12, 15 },
        order = { 10, 2, 12, 0, 1, 15, 6 },
        solves = {
            { rhs = { 1.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                ftran = { 1.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                btran = { 1.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 } },
            { rhs = { 0.509, -0.713, 2.529, 2.807, -2.609, -0.442, 2.836 },
                ftran = { 0.509, -1.9274921739130433, 2.529, -18.529557671957672, 3.188844444444444,
                    26.482272962870947, 2.3633333333333333 },
                btran = { 0.509, -0.8044869565217392, 2.529, -16.776380952380954, 5.132439740510697, -0.442,
                    -1.497792496710375 } },
        } },
    { kind = "regular", num_row = 10, num_col = 14,
        start = { 0, 5, 6, 11, 17, 23, 28, 34, 39, 44, 47, 52, 54, 57, 61 },
        index = { 1, 5, 8, 9, 4, 0, 1, 9, 0, 8, 7, 6, 3, 4, 2, 5, 0, 9, 6, 2, 4, 0, 3, 1, 4, 3, 0, 5, 6, 7, 8, 5,
            1, 4, 5, 1, 8, 7, 4, 7, 9, 8, 2, 3, 1, 4, 6, 3, 2, 8, 5, 1, 3, 1, 7, 9, 8, 5, 7, 2, 3 },
        value = { 0.47, -0.18, -0.36, 1.02, 0.65, 1.63, -1.78, -0.82, 0.64, 0.4, -0.09, 0.5, -0.8, 0.37, 1.06,
            -0.76, 0.48, 0.09, 0.91, -0.95, 0.06, -0.62, 1.01, 0.9, -1.98, -0.43, -0.11, 0.68, 0.86, 1.45, 0.65,
            0.7, 0.19, 0.51, -1.84, 0.14, -0.1, -0.55, -0.72, -0.94, 0.96, -1.88, 0.3, 0.16, -0.51, -0.33, -1.46,
            0.11, -0.52, 0.54, -0.97, -0.43, -0.23, -0.71, -0.65, -0.33, -0.25, -0.69, -0.82, -0.65, -0.25 },
        basic = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9 },
        order = { 1, 6, 3, 5, 4, 7, 9, 8, 0, 2 },
        solves = {
            { rhs = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.5, 0.0 },
                ftran = { 0.4232771835450457, -1.684895194487689, 3.390133402619768, 0.8868446370597991,
                    3.30330021954675, -1.803684373155548, 2.227438379341105, -1.5180206606918063,
                    0.921697653747037, -0.26813561912554706 },
                btran = { 0.0, -0.7327933778322206, -1.494985293705736, -1.8138961205837048, 0.06597983407015702,
                    0.014968793613112458, 0.24106251880224708, -0.49056163463609914, 0.921697653747037,
                    2.0941485623870935 } },
            { rhs = { -1.937, -1.695, -0.465, -2.492, 0.375, 0.458, -1.075, -2.847, 3.055, -2.417 },
                ftran = { -3.3552813033808357, -3.4942435191423082, -4.997457136068294, 0.04386573941796359,
                    -5.965933544062981, 0.15121201863405753, -6.751902410680716, -2.784441008758132,
                    3.587197491832428, 3.495053724750734 },
                btran = { -1.1883435582822086, 0.9024298457235882, -5.041101090444864, -5.240876169380573,
                    2.7157977744981903, -0.45764972336691445, -0.1927756759612554, -3.1185200402714033,
                    2.7022729390699913, 1.7215987519071 } },
        } },
}

TEST_CASE("HFactor: bases, order after INVERT and solves as HiGHS has them", "[factor_direct]", function()
    local kinds = {}
    for number, case in ipairs(highs_cases) do
        local m, num_col = case.num_row, case.num_col
        local label = ("case %d (%s)"):format(number, case.kind)
        local matrix = { num_row_ = m, num_col_ = num_col, start_ = H.vecFrom(case.start),
            index_ = H.vecFrom(case.index), value_ = H.vecFrom(case.value) }

        -- accommodateAlienBasis(): factorise what was given ...
        local basic_index = H.vecFrom(case.basic)
        local num_basic_variables = basic_index.n
        local factor = HFactor.new()
        factor:setupGeneral(matrix, num_basic_variables, basic_index)
        local rank_deficiency = factor:build()
        REQUIRE(rank_deficiency >= 0)
        if case.kind == "regular" then REQUIRE(rank_deficiency == 0) end
        if case.kind == "singular" then REQUIRE(rank_deficiency > 0) end
        -- ... keep at most the first num_row variables of basic_index, and complete them with the
        -- logicals of the rows without a pivot
        local repaired = {}
        local use_basic_variables = min(m, num_basic_variables)
        for iRow = 0, use_basic_variables - 1 do repaired[#repaired + 1] = basic_index[iRow] end
        for k = 0, m - use_basic_variables - 1 do
            repaired[#repaired + 1] = num_col + factor.row_with_no_pivot[rank_deficiency + k]
        end
        REQUIRE(#repaired == m)

        -- The simplex solver's INVERT of that basis
        table.sort(repaired)
        local basis = H.vecFrom(repaired)
        factor = HFactor.new()
        factor:setup(matrix, basis)
        REQUIRE(factor:build() == 0, label)
        REQUIRE(H.vecEqual(basis, H.vecFrom(case.order)), label .. ": the basic variables are not as in HiGHS")

        -- The same arithmetic in the same order gives the same doubles: compared exactly
        local v = HVector.new()
        v:setup(m)
        for _, solve in ipairs(case.solves) do
            local rhs = {}
            for i = 0, m - 1 do rhs[i] = solve.rhs[i + 1] end
            setRhs(v, rhs, m)
            factor:ftranCall(v, 1)
            for i = 0, m - 1 do
                REQUIRE(v.array[i] == solve.ftran[i + 1],
                    ("%s: FTRAN entry %d is %.17g, HiGHS has %.17g"):format(label, i, v.array[i], solve.ftran[i + 1]))
            end
            setRhs(v, rhs, m)
            factor:btranCall(v, 1)
            for i = 0, m - 1 do
                REQUIRE(v.array[i] == solve.btran[i + 1],
                    ("%s: BTRAN entry %d is %.17g, HiGHS has %.17g"):format(label, i, v.array[i], solve.btran[i + 1]))
            end
        end
        kinds[case.kind] = (kinds[case.kind] or 0) + 1
    end
    REQUIRE(kinds.regular >= 2)
    REQUIRE(kinds.singular >= 2)
    REQUIRE(kinds.fewer >= 2)
    REQUIRE(kinds.more >= 2)
end)

-- Basis changes that HiGHS 1.16.0 (highspy) made itself, and solves with its factor afterwards.
-- Each LP (minimise cost.x with 0 <= x <= 10 and rows bounded above by row_upper; the replay only
-- needs the matrix) was solved from the logical basis by the dual simplex with Dantzig pricing and
-- no scaling,
--
--   presolve off, simplex_scale_strategy 0, simplex_strategy 1, simplex_dual_edge_weight_strategy 0,
--
-- stopped by simplex_iteration_limit after 1, 2, ... iterations: getBasicVariables() after k and
-- after k + 1 iterations differ in one place, which is the row (`rows`) and the entering variable
-- (`entering`) of iteration k + 1. No INVERT happens on the way, so after the last iteration the
-- factor is that of the logical basis updated that many times, and `ftran` / `btran` are
-- getBasisSolve(rhs) / getBasisTransposeSolve(rhs) with it.
local highs_updates = {
      { num_row = 12, num_col = 24, status = "HighsModelStatus.kIterationLimit",
        start = { 0, 1, 4, 6, 8, 10, 12, 14, 15, 17, 18, 19, 22, 24, 27, 30, 32, 34, 37, 40, 43, 44, 47, 48, 50 },
        index = { 9, 1, 4, 7, 9, 11, 0, 11, 1, 4, 11, 10, 6, 9, 11, 1, 6, 1, 3, 11, 9, 6, 4, 7, 2, 0, 1, 6, 4, 7,
            4, 1, 11, 10, 8, 6, 4, 1, 2, 10, 9, 0, 8, 10, 11, 9, 10, 0, 6, 8 },
        value = { 0.98, -1.29, 1.95, -1.11, 1.11, -1.0, -0.2, -1.52, -1.97, 1.41, 0.28, -0.27, -0.1, -0.38, 0.12,
            1.95, 1.72, 0.41, -1.37, 1.03, 1.69, 1.28, 1.76, 1.02, 1.35, 0.49, 0.91, -1.77, 1.65, -1.77, 1.73,
            -1.84, -1.01, -1.58, -0.82, -1.17, 0.69, -0.78, -0.19, -1.22, -0.14, -1.21, 1.66, 1.94, 1.91, 1.43,
            -0.96, -0.95, 1.72, 0.11 },
        cost = { 0.598, -0.348, -0.519, 0.645, -0.77, -0.048, 0.116, 0.223, -0.709, 0.261, 0.001, 0.702, -0.943,
            0.914, -0.655, 0.627, 0.015, 0.671, -0.634, -0.357, -0.826, 0.557, 0.068, -0.59 },
        row_upper = { 1.77, 1.32, 1.8, 3.24, 2.75, 3.82, 1.31, 4.36, 4.93, 3.96, 3.97, 4.4 },
        rows = { 4, 6, 1, 8, 9, 4, 6, 10 },
        entering = { 4, 23, 14, 19, 2, 8, 25, 16 },
        order = { 24, 14, 26, 27, 8, 29, 25, 31, 19, 2, 16, 35 },
        solves = {
            { rhs = { 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                ftran = { 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                btran = { 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 } },
            { rhs = { -3.693, 2.279, 2.459, 2.541, 3.493, 1.065, 2.6, 0.343, 1.348, -3.442, 0.405, 3.923 },
                ftran = { -2.710421686746988, 2.1169696969696967, 2.459, 2.541, 3.690137420718815, 1.065,
                    -4.916767970401689, 4.090036363636363, 0.8120481927710843, -2.998480408118962,
                    -0.2563291139240506, 0.6656271868177468 },
                btran = { -3.693, 2.6000000000000005, 2.459, 2.541, 0.765616349541931, 1.065, -0.9168604651162788,
                    0.343, -1.843291164658635, 0.4333333333333332, -2.7640696202531645, 3.923 } },
        } },
      { num_row = 30, num_col = 60, status = "HighsModelStatus.kIterationLimit",
        start = { 0, 1, 2, 3, 5, 6, 7, 9, 12, 14, 17, 20, 22, 23, 25, 28, 29, 32, 34, 35, 38, 41, 44, 46, 49, 50,
            51, 52, 54, 55, 58, 60, 63, 66, 69, 70, 73, 76, 78, 80, 81, 82, 83, 86, 87, 90, 91, 94, 96, 99, 101,
            102, 103, 106, 107, 110, 111, 112, 114, 116, 119 },
        index = { 15, 6, 22, 27, 1, 13, 21, 3, 10, 4, 19, 10, 2, 27, 21, 3, 22, 23, 21, 24, 10, 18, 4, 12, 21, 20,
            26, 9, 5, 4, 2, 22, 7, 28, 20, 7, 0, 19, 22, 28, 6, 2, 24, 26, 13, 20, 22, 29, 17, 15, 29, 9, 14, 19,
            10, 19, 4, 20, 14, 11, 3, 1, 29, 21, 28, 22, 0, 29, 8, 11, 28, 8, 24, 19, 13, 11, 25, 1, 26, 27, 3, 11,
            12, 9, 11, 12, 25, 2, 26, 18, 5, 14, 22, 4, 4, 20, 22, 23, 0, 8, 4, 13, 10, 29, 22, 10, 21, 16, 1, 11,
            10, 3, 19, 12, 7, 20, 21, 28, 10 },
        value = { -1.31, 1.63, -0.29, 1.8, 1.99, 1.13, 1.25, -1.93, 1.9, 1.89, -0.14, 1.53, -1.41, 1.95, 0.72,
            -0.55, 0.49, -1.03, 1.12, 0.97, 1.55, -0.63, 1.29, 1.94, -0.87, 1.24, -0.73, 1.35, 1.18, 0.41, -0.1,
            0.71, 1.25, 1.68, -1.09, 0.43, 0.21, -0.85, -1.15, -0.78, 1.6, 0.28, 1.76, 0.47, -1.36, -0.18, -1.25,
            1.74, -0.16, -1.09, 0.5, -0.48, -1.43, -0.28, -1.31, 1.43, 0.51, -0.99, -1.67, -1.24, 1.93, -1.54,
            1.74, 0.61, 1.71, -0.86, 0.97, 1.21, -0.79, 1.34, -0.71, -1.66, 0.77, 1.64, 1.2, 1.06, -0.12, 0.64,
            0.64, -0.11, 1.74, 1.93, 1.16, -1.34, -1.76, -1.29, 0.1, 1.4, -0.62, -0.16, 1.86, -1.84, 1.43, 1.09,
            -1.48, 1.05, -1.26, 1.61, -0.2, 1.81, 1.89, 1.55, -0.83, 1.06, 0.66, -0.63, -1.96, -0.69, 1.87, 0.13,
            1.04, 1.03, 0.6, -2.0, 1.32, -0.54, -1.84, -1.22, 1.68 },
        cost = { -0.853, -0.359, 0.32, -0.911, 0.525, -0.998, -0.647, 0.751, -0.915, 0.738, -0.677, -0.235, -0.402,
            0.303, 0.265, -0.66, -0.476, -0.021, 0.824, -0.042, 0.3, 0.612, 0.355, 0.701, -0.239, 0.46, -0.802,
            -0.589, -0.875, 0.709, -0.652, -0.057, -0.339, -0.44, -0.734, -0.124, -0.013, 0.058, 0.355, 0.753,
            0.071, 0.096, -0.645, -0.247, -0.386, 0.408, -0.748, -0.053, -0.538, 0.785, -0.651, 0.149, -0.366,
            0.196, -0.954, 0.554, -0.425, -0.207, 0.189, 0.861 },
        row_upper = { 3.25, 3.1, 1.35, 1.66, 1.72, 4.42, 1.08, 4.25, 2.33, 4.08, 2.87, 4.66, 2.55, 1.66, 2.46,
            3.38, 1.59, 3.56, 4.36, 1.02, 4.92, 2.35, 3.32, 4.71, 3.51, 4.77, 3.95, 4.57, 4.08, 3.04 },
        rows = { 29, 1, 21, 13, 28, 10, 29, 6, 27, 24, 4, 2, 23, 22, 5, 21, 20, 7, 10, 20 },
        entering = { 33, 54, 13, 50, 32, 11, 31, 1, 8, 10, 12, 44, 48, 46, 15, 53, 58, 47, 51, 19 },
        order = { 60, 54, 44, 63, 12, 15, 1, 47, 68, 69, 51, 71, 72, 50, 74, 75, 76, 77, 78, 79, 19, 53, 46, 48,
            10, 85, 86, 8, 32, 31 },
        solves = {
            { rhs = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                ftran = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
                btran = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 } },
            { rhs = { 0.523, 0.706, -2.836, 0.445, -0.9, 0.87, 3.779, 1.699, 2.601, 1.213, -1.782, -3.401, 0.652,
                -3.13, -3.905, -3.258, 3.951, 1.748, -0.42, -0.808, -2.617, 0.212, 0.478, -3.627, -3.341, -1.946,
                -0.627, 3.013, 3.803, -3.585 },
                ftran = { -1.1980062722346405, -1.3192144569426516, -0.4695494505494507, 4.421465517241379,
                    -1.6519509807989323, 0.7372881355932204, 2.3184049079754603, -2.4923809523809526, 2.601, 1.213,
                    2.1469879518072292, -3.2295021205974552, 0.652, -2.019354838709677, -8.053789872935289, -3.258,
                    3.0407420247095707, 1.748, -0.49512791208791207, 2.5504883720930263, 3.9511627906976776,
                    -1.384195792623434, -2.2547771048561347, -4.456310430940642, -3.4443298969072167, -1.946,
                    -0.9181206593406595, 1.5451282051282051, 2.2239766081871344, -2.060344827586207 },
                btran = { 0.523, 2.0718288770053475, -2.351385714285714, 0.445, -0.6976744186046512,
                    0.7372881355932204, 2.3184049079754603, -7.938674418604652, 2.601, 1.213, 2.1469879518072292,
                    -3.401, 0.652, -2.019354838709677, -3.905, -3.258, 3.951, 1.748, -0.42, -0.808,
                    0.6347065337763063, -0.10816326530612244, -4.15855586274191, -5.442348066493668,
                    -9.098428506541877, -1.946, -0.627, -0.15510454212454206, 0.17112371337935217,
                    -0.7202491548343479 } },
        } },
}

TEST_CASE("HFactor: Forrest-Tomlin updates and solves as HiGHS has them", "[factor_direct]", function()
    -- The replay makes the calls that HiGHS's dual simplex makes for an iteration
    -- (HEkkDual::chooseRow, updateFtran and updatePivots): BTRAN of the unit vector of the row and
    -- FTRAN of the entering column, both with packFlag set and with the running average of the
    -- density of earlier results as the expected density (HEkk::updateOperationResultDensity), then
    -- UPDATE. The expected density decides between the regular and the hyper-sparse solve, whose
    -- results differ in the last bits, so an exact match also shows that the port takes the same
    -- path as HiGHS: with `follow_density` off (expected density 1, always the regular path) the
    -- second case does not come out exactly.
    local function replay(case, follow_density)
        local m, num_col = case.num_row, case.num_col
        local matrix = { num_row_ = m, num_col_ = num_col, start_ = H.vecFrom(case.start),
            index_ = H.vecFrom(case.index), value_ = H.vecFrom(case.value) }
        local basic_index = vecNew(m, 0)
        for iRow = 0, m - 1 do basic_index[iRow] = num_col + iRow end
        local factor = HFactor.new()
        factor:setup(matrix, basic_index)
        REQUIRE(factor:build() == 0)
        local row_ep, col_aq = HVector.new(), HVector.new()
        row_ep:setup(m)
        col_aq:setup(m)
        local kRunningAverageMultiplier = 0.05
        local row_ep_density, col_aq_density = 0, 0
        local inv_solver_num_row = 1.0 / m
        local hint = 0
        for k = 1, #case.rows do
            local row_out, variable_in = case.rows[k], case.entering[k]
            row_ep:clear()
            row_ep.count = 1
            row_ep.index[0] = row_out
            row_ep.array[row_out] = 1
            row_ep.packFlag = true
            factor:btranCall(row_ep, follow_density and row_ep_density or 1)
            row_ep_density = (1 - kRunningAverageMultiplier) * row_ep_density +
                kRunningAverageMultiplier * (row_ep.count * inv_solver_num_row)

            col_aq:clear()
            col_aq.packFlag = true
            collectAj(matrix, col_aq, variable_in, 1)
            factor:ftranCall(col_aq, follow_density and col_aq_density or 1)
            col_aq_density = (1 - kRunningAverageMultiplier) * col_aq_density +
                kRunningAverageMultiplier * (col_aq.count * inv_solver_num_row)

            basic_index[row_out] = variable_in
            hint = factor:update(col_aq, row_ep, row_out, hint)
        end
        REQUIRE(hint == 0)
        REQUIRE(H.vecEqual(basic_index, H.vecFrom(case.order)))

        local v = HVector.new()
        v:setup(m)
        local differing = 0
        for _, solve in ipairs(case.solves) do
            local rhs = {}
            for i = 0, m - 1 do rhs[i] = solve.rhs[i + 1] end
            setRhs(v, rhs, m)
            factor:ftranCall(v, 1)
            for i = 0, m - 1 do
                if v.array[i] ~= solve.ftran[i + 1] then differing = differing + 1 end
                REQUIRE(abs(v.array[i] - solve.ftran[i + 1]) <= 1e-12 * max(1, abs(solve.ftran[i + 1])))
            end
            setRhs(v, rhs, m)
            factor:btranCall(v, 1)
            for i = 0, m - 1 do
                if v.array[i] ~= solve.btran[i + 1] then differing = differing + 1 end
                REQUIRE(abs(v.array[i] - solve.btran[i + 1]) <= 1e-12 * max(1, abs(solve.btran[i + 1])))
            end
        end
        return differing
    end

    for number, case in ipairs(highs_updates) do
        REQUIRE(#case.rows >= 8)
        REQUIRE(replay(case, true) == 0, ("case %d: results differ from HiGHS in the last bits"):format(number))
    end
    -- The check has teeth: on the regular path throughout, the last bits of the second case differ
    REQUIRE(replay(highs_updates[2], false) > 0)
end)

-- A longer run of HiGHS's dual simplex, recorded as the runs above (a packing problem of 180 rows:
-- minimise a negative cost over 0 <= x <= 10 with rows bounded above), over 160 iterations.
-- `leaving` is the variable that left in each iteration, and `inverts` the iterations after which
-- HiGHS inverted: getBasicVariables() then shows the basic variables in a new order. HiGHS inverts
-- once at least 50 updates have been made and the synthetic ticks of the solves since INVERT have
-- reached those of INVERT (HEkk::updateFactor), which here happens after 50, 51 and 50 updates.
-- The solves at the end are given by the sum and the sum of squares of their entries, added up in
-- order: `unit` is the row of a unit right-hand side.
local highs_long_run = {
    num_row = 180, num_col = 270,
    start = { 0, 3, 7, 11, 13, 17, 21, 23, 26, 30, 34, 37, 40, 43, 46, 49, 51, 53, 57, 60, 62, 64, 66, 68, 71, 75,
            79, 81, 85, 89, 93, 97, 101, 103, 107, 109, 111, 114, 118, 120, 123, 126, 129, 132, 135, 137, 141, 143,
            146, 149, 153, 156, 159, 163, 166, 168, 171, 175, 178, 180, 183, 185, 189, 192, 194, 198, 200, 202,
            205, 209, 213, 217, 221, 223, 225, 227, 229, 233, 237, 240, 242, 245, 249, 252, 255, 259, 261, 263,
            266, 269, 273, 275, 279, 281, 284, 286, 288, 291, 293, 295, 297, 299, 303, 306, 308, 312, 314, 318,
            321, 323, 325, 328, 332, 336, 340, 344, 348, 351, 354, 356, 359, 361, 365, 367, 369, 372, 375, 379,
            382, 386, 390, 393, 395, 397, 400, 403, 406, 409, 412, 415, 419, 423, 425, 427, 431, 433, 436, 440,
            443, 446, 448, 452, 455, 458, 460, 462, 464, 466, 468, 470, 473, 477, 480, 482, 486, 489, 493, 495,
            497, 499, 502, 504, 508, 510, 513, 516, 518, 521, 524, 526, 530, 532, 534, 536, 538, 541, 545, 547,
            551, 553, 555, 557, 559, 561, 564, 568, 571, 575, 577, 579, 583, 585, 587, 589, 592, 594, 598, 600,
            604, 606, 609, 612, 615, 617, 619, 622, 625, 628, 630, 632, 635, 638, 641, 645, 648, 652, 655, 659,
            663, 665, 667, 671, 675, 679, 681, 684, 686, 690, 693, 697, 701, 705, 707, 709, 711, 715, 717, 721,
            723, 727, 729, 731, 735, 739, 743, 745, 749, 752, 754, 758, 762, 765, 768, 772, 775, 777, 781, 785,
            788, 791, 795 },
    index = { 61, 167, 21, 93, 158, 35, 157, 152, 51, 86, 176, 80, 102, 114, 105, 153, 2, 81, 95, 123, 148, 85, 88,
            70, 160, 15, 14, 131, 130, 166, 43, 84, 75, 145, 135, 14, 173, 112, 72, 179, 25, 140, 31, 7, 133, 89,
            84, 27, 26, 99, 114, 97, 120, 46, 60, 113, 51, 22, 42, 129, 151, 27, 126, 73, 98, 113, 148, 173, 3, 66,
            179, 4, 13, 25, 81, 48, 130, 61, 71, 83, 91, 160, 178, 77, 40, 153, 53, 6, 35, 77, 174, 34, 93, 66,
            146, 171, 0, 179, 148, 135, 51, 96, 142, 132, 149, 108, 125, 136, 170, 67, 140, 137, 66, 123, 41, 59,
            48, 15, 176, 123, 166, 29, 148, 35, 175, 146, 94, 103, 58, 109, 17, 19, 70, 104, 15, 121, 157, 173, 19,
            7, 141, 18, 58, 104, 173, 29, 124, 173, 130, 63, 18, 67, 19, 75, 52, 22, 74, 46, 103, 55, 146, 37, 35,
            78, 104, 157, 34, 90, 163, 47, 105, 33, 169, 115, 67, 77, 47, 23, 161, 50, 131, 51, 144, 156, 53, 53,
            168, 8, 107, 133, 76, 5, 158, 119, 32, 33, 93, 64, 89, 11, 143, 90, 17, 52, 150, 98, 126, 57, 142, 31,
            165, 109, 26, 137, 10, 126, 33, 105, 159, 80, 88, 112, 102, 35, 37, 131, 44, 61, 56, 43, 96, 16, 89,
            68, 34, 88, 158, 172, 159, 60, 145, 120, 37, 134, 45, 19, 143, 6, 126, 172, 123, 155, 134, 39, 179, 51,
            47, 79, 104, 150, 60, 70, 7, 142, 167, 69, 179, 18, 54, 166, 17, 176, 99, 156, 103, 165, 118, 142, 94,
            78, 150, 109, 108, 37, 151, 138, 103, 135, 87, 162, 69, 129, 143, 101, 19, 79, 140, 75, 71, 118, 15,
            147, 75, 117, 22, 129, 22, 86, 52, 79, 36, 85, 5, 24, 4, 27, 119, 65, 179, 128, 68, 17, 9, 127, 87, 51,
            76, 21, 80, 64, 76, 40, 93, 20, 24, 176, 143, 154, 105, 79, 65, 102, 53, 151, 149, 89, 50, 168, 147,
            129, 24, 149, 53, 68, 125, 155, 20, 147, 137, 60, 107, 95, 120, 40, 156, 13, 82, 117, 24, 14, 35, 46,
            162, 16, 34, 36, 6, 83, 104, 107, 4, 40, 0, 168, 144, 148, 91, 16, 130, 72, 56, 113, 48, 114, 45, 74,
            73, 4, 1, 38, 0, 95, 47, 66, 110, 71, 68, 5, 73, 82, 116, 17, 7, 16, 132, 48, 79, 138, 75, 71, 65, 175,
            139, 99, 74, 104, 68, 153, 73, 93, 120, 8, 81, 12, 133, 38, 15, 118, 114, 18, 163, 22, 3, 23, 144, 159,
            17, 110, 107, 22, 44, 111, 155, 47, 170, 113, 92, 144, 163, 124, 92, 98, 89, 138, 119, 43, 87, 77, 92,
            141, 23, 143, 88, 46, 39, 65, 137, 18, 125, 119, 116, 128, 170, 69, 28, 129, 49, 73, 110, 46, 62, 84,
            93, 123, 139, 43, 115, 22, 23, 140, 77, 135, 122, 26, 56, 163, 46, 160, 163, 112, 68, 162, 33, 35, 72,
            144, 120, 178, 42, 107, 127, 24, 131, 42, 83, 151, 101, 84, 179, 46, 12, 72, 59, 88, 111, 77, 61, 122,
            118, 29, 98, 58, 145, 153, 146, 11, 170, 97, 133, 96, 44, 119, 157, 3, 103, 159, 36, 162, 78, 141, 38,
            45, 132, 144, 6, 84, 47, 20, 154, 3, 23, 73, 166, 42, 78, 116, 88, 18, 83, 101, 51, 143, 166, 166, 178,
            77, 5, 52, 45, 123, 76, 23, 46, 83, 87, 178, 67, 60, 102, 43, 58, 20, 55, 139, 24, 117, 56, 179, 15,
            153, 71, 92, 146, 86, 126, 162, 157, 58, 159, 116, 174, 91, 44, 127, 169, 99, 96, 23, 172, 89, 89, 82,
            63, 27, 7, 164, 72, 48, 145, 140, 65, 108, 40, 27, 42, 45, 47, 76, 18, 117, 49, 38, 39, 14, 112, 23,
            147, 100, 46, 25, 61, 169, 153, 136, 96, 70, 170, 76, 61, 167, 92, 116, 94, 47, 174, 72, 145, 10, 126,
            94, 119, 159, 136, 39, 43, 41, 122, 104, 84, 158, 50, 59, 179, 11, 25, 157, 65, 160, 14, 173, 159, 131,
            50, 151, 40, 4, 30, 172, 137, 17, 145, 116, 98, 119, 134, 162, 93, 92, 21, 36, 23, 51, 82, 21, 161, 94,
            142, 170, 34, 9, 81, 13, 135, 117, 146, 6, 64, 146, 125, 147, 18, 169, 179, 109, 44, 101, 9, 42, 141,
            111, 25, 114, 149, 15, 162, 109, 175, 122, 146, 141, 65, 136, 85, 16, 168, 14, 166, 66, 1, 136, 45, 95,
            33, 150, 113, 10, 55, 42, 121, 111, 40, 169, 140, 50, 151, 132, 143, 98, 88, 137, 142, 10, 58, 60, 43 },
    value = { 1.8, 1.14, 0.98, 0.28, 0.74, 1.16, 0.91, -1.57, -0.71, 1.36, 0.86, 0.69, -1.39, 1.14, 1.95, 1.53,
            1.25, -0.43, -0.95, -0.15, 1.85, 0.69, 0.4, 0.99, 1.77, 1.37, 0.95, 1.63, 0.32, 1.07, 0.86, -1.15,
            1.52, 1.97, 1.92, -0.57, 1.92, 1.01, -0.22, 0.23, 1.46, 0.55, 0.57, 1.1, 0.18, -1.48, 1.02, 0.29, 0.15,
            1.37, 0.91, 1.3, 1.58, 1.17, 1.85, -1.92, -1.79, 1.68, 1.48, -0.82, 0.52, 0.4, 1.13, -1.45, 0.93, 0.54,
            -1.16, 1.34, 1.34, 0.22, 1.92, -1.65, 1.78, 1.36, 0.26, -1.85, -0.14, 0.7, 0.53, 1.55, 1.28, -0.61,
            1.1, 1.62, 0.37, 1.47, 0.35, 1.47, 0.76, 1.99, 1.54, 1.29, 1.67, 0.75, 0.62, -0.99, 1.79, 1.41, -1.29,
            -0.74, 1.85, 0.49, 0.66, 1.59, 1.11, 1.68, 1.24, 0.54, 0.89, 1.05, 0.55, 1.02, 1.19, 1.93, 1.34, 0.53,
            0.29, 0.66, -1.72, 1.07, 0.35, 1.32, 0.77, -1.32, 1.53, -1.78, 0.78, 0.74, 0.88, 0.47, 0.2, 0.69,
            -0.91, 1.34, 0.3, 0.35, 1.04, 0.2, 0.25, 1.73, 0.54, 0.19, -1.79, -1.54, 1.4, 1.61, -0.85, 0.9, 0.95,
            1.84, -0.36, 0.31, 1.1, 1.76, 0.4, 0.77, 0.15, 0.13, 1.41, 1.27, 0.59, 1.74, 0.57, 1.91, 0.4, -1.42,
            0.33, 0.17, 0.89, -0.11, 1.78, 1.52, 0.7, 0.65, -1.48, 0.18, 1.21, 0.94, 1.73, 0.18, 1.79, 1.55, 1.6,
            0.27, -0.61, 1.05, 1.89, 0.67, 0.86, 1.89, 0.6, 1.88, 1.93, 0.52, 1.83, 0.13, 0.99, 1.28, 0.45, -0.82,
            0.76, -1.81, 0.73, 1.55, 1.23, 1.99, 1.23, 1.85, 1.32, 1.39, -0.43, -0.71, -1.43, 1.61, 0.32, 1.94,
            0.61, -1.15, 0.78, 1.7, 0.36, 0.86, 0.45, 1.12, 1.24, 0.49, -1.11, 1.07, 0.77, 1.81, 1.41, 1.24, 0.52,
            0.82, -1.31, 1.96, 1.33, 1.18, 0.8, -0.69, 0.31, 0.58, 1.44, -0.4, 0.68, 1.07, 0.82, 0.7, 0.92, 0.11,
            0.38, 0.67, 1.4, 1.51, 0.54, 1.79, 0.33, 1.26, 0.43, -1.11, 0.94, 1.63, -1.5, 0.45, -0.67, 0.54, 1.83,
            0.39, 0.14, 1.45, -1.72, 0.27, -1.25, 0.65, -0.87, 0.69, 1.12, 0.63, -1.55, 0.23, 1.06, -0.57, 1.41,
            0.54, 1.79, 1.7, 1.37, 1.11, 0.31, -1.64, 0.41, -1.35, 1.1, 1.69, 1.13, 1.65, 1.15, 1.85, 1.89, 0.55,
            1.01, 1.56, 0.13, 1.73, 1.33, 0.16, 1.89, 1.65, 1.25, 0.8, 0.45, -0.51, 0.42, -1.99, 1.66, 0.12, 0.75,
            0.66, -0.81, 0.91, 0.56, 0.9, 0.34, 0.48, -0.1, -0.29, 1.98, -1.17, 0.52, -0.26, 1.19, 1.01, 1.48,
            0.69, 0.25, 1.33, 0.53, 1.96, -0.55, 1.49, 0.52, -1.95, 1.95, 1.13, 1.75, 0.57, 0.95, 0.41, -0.23, 0.8,
            1.97, 1.63, 0.65, 0.27, 1.4, 1.6, 0.11, 1.53, 1.09, 0.64, 1.52, -1.54, 0.45, 1.77, -0.18, 1.01, 0.56,
            0.69, 1.5, 0.94, -0.47, 0.92, 1.79, 1.75, 1.87, -0.18, 0.63, 1.08, 1.08, 1.46, 1.58, -1.41, 1.05, 1.58,
            1.1, 0.34, -1.69, 0.74, 1.56, 1.74, 0.66, 0.88, -1.51, 1.12, 1.13, 0.37, 0.59, 1.73, 0.13, 0.58, 0.81,
            0.26, 1.42, 0.51, 0.15, -0.41, 0.98, 0.35, -1.04, 0.35, 1.79, 0.21, 1.3, 1.04, 1.02, 0.68, 1.6, 0.69,
            1.25, 0.15, -1.65, 0.32, 1.58, 0.87, 0.32, 1.81, 1.48, 0.45, 0.52, 0.4, 1.65, 0.77, 0.49, 1.65, -1.78,
            0.93, 1.46, 0.92, 0.88, 0.17, 1.18, 1.82, 1.06, 0.89, 1.04, 1.84, 0.67, 1.46, 0.56, 0.19, 1.93, 1.82,
            1.77, 0.55, 0.21, 1.02, 0.58, 0.11, -1.92, 1.51, 0.78, -1.59, 1.43, -1.36, 1.66, 1.05, 1.61, 0.47,
            0.71, 1.5, 1.02, 0.34, 1.48, 0.17, -1.5, 1.17, 0.56, 1.31, 0.79, 1.59, 0.86, 0.32, -0.36, 1.53, 0.74,
            0.36, 0.31, 1.44, 1.21, 1.84, 0.31, 1.49, 1.47, 1.07, 1.4, 0.64, 0.2, 1.34, 0.92, -1.83, 0.95, 0.86,
            1.71, 1.61, 0.67, 0.26, 1.09, 0.29, 1.7, 0.97, 1.03, 0.76, -0.39, 0.24, 0.65, 0.18, 0.45, -0.11, 0.11,
            0.89, 1.1, -0.65, 1.76, -0.93, 1.14, 1.3, -0.58, 1.84, 0.32, 1.57, 1.96, 0.85, -1.07, 1.77, 1.05,
            -0.32, 1.5, 1.37, 0.6, 1.93, 0.88, 0.77, 1.3, 1.38, 0.66, 0.74, -1.41, 0.42, 1.38, 1.88, 0.41, 0.11,
            0.44, 1.25, 0.54, 0.89, 1.87, -0.5, 0.57, 1.45, 1.32, 1.13, 0.56, 1.51, 0.39, -0.98, 1.91, -1.78, 0.49,
            0.61, 1.99, 1.87, 0.74, 1.11, 1.83, 0.21, 1.78, 0.25, 0.14, 1.83, -0.34, 0.83, 1.36, 0.93, 0.92, 0.41,
            1.9, 1.07, 1.92, 0.11, -1.11, 0.41, 1.71, 1.4, 0.72, 0.48, 0.76, 0.1, 1.03, 1.52, 1.77, 0.81, 1.62,
            0.14, 0.34, 1.78, -1.12, 1.04, 0.82, 1.23, 0.46, -0.43, 1.68, 1.85, -0.44, 0.76, 1.28, 0.6, 1.66, 1.24,
            0.32, 0.96, 0.22, -1.39, 1.8, 1.27, 0.41, 0.53, 0.97, 1.09, 0.15, 1.32, 0.48, 0.93, 0.94, 0.4, 1.74,
            1.57, 0.27, 0.63, -1.89, 1.83, 0.59, 0.64, 0.41, -0.66, 0.5, 1.87, 1.34, 1.25, 1.61, 0.68, 1.43, 1.15,
            1.3, 1.69, -0.18, 1.85, 1.97, 1.46, 0.86, -1.95, 1.13, 1.41, 1.22, 0.83, 1.2, 1.19, -0.35, 0.35, 0.31,
            1.79, -0.76, 1.04, 0.44, 0.84, 1.31, 1.67, 1.46, 0.31, 1.78, -0.91, 0.52, 1.13, 1.94, 0.2, 0.11, 0.93,
            -1.9, 0.6, 0.67, 1.76, 0.93, 0.36, 1.98, 1.13, 1.56, -1.26, 0.48, 0.33, 1.73, 0.49, -1.78, 0.12, 0.69,
            1.81, -1.82, 1.82, 1.16, 1.29, 0.81, 1.56, 0.27, 0.45, 0.95, 1.19, 1.65, 0.46, 0.78, 1.53, 1.75, 0.99,
            1.63, 0.61, 0.7, 0.61, 1.79, 1.48, -1.69, 0.86, -0.11, 0.64, 0.56, 1.71, 1.9, 0.29, 1.35, -1.45, 0.87,
            0.31, -1.4, 0.36, 0.74, -1.34, 1.25, 0.35, 1.52, 1.76, 0.37, -0.38, 0.49, 0.1, 0.48, 0.63, 0.13, -0.88,
            0.31, 1.84, -1.35, 0.58, 0.21, 1.64, 0.59, 0.16, 0.65, 1.86, 1.89, 1.58, 0.42, 1.09, 0.53, 1.84, 1.71,
            0.34, 0.19, 1.98, 0.64, 1.08, 0.87, 1.59, 1.64, -0.82, 1.33, 0.19, 0.37, 1.14, 1.16, -1.87, 1.04, 0.99,
            1.39, 0.29, 1.88, 1.63, 1.97 },
    cost = { -0.381, -0.97, -0.301, -0.764, -0.268, -0.398, -0.999, -0.368, -0.713, -0.567, -0.563, -0.596, -0.354,
            -0.864, -0.272, -0.387, -0.216, -0.413, -0.526, -0.922, -0.503, -0.291, -0.407, -0.993, -0.25, -0.696,
            -0.502, -0.729, -0.471, -0.753, -0.598, -0.72, -0.921, -0.665, -0.314, -0.251, -0.957, -0.591, -0.355,
            -0.957, -0.663, -0.783, -0.905, -0.429, -0.485, -0.902, -0.308, -0.811, -0.278, -0.752, -0.762, -0.96,
            -0.875, -0.603, -0.358, -0.32, -0.623, -0.608, -0.257, -0.923, -0.606, -0.761, -0.376, -0.395, -0.21,
            -0.475, -0.413, -0.539, -0.502, -0.867, -0.913, -0.34, -0.517, -0.333, -0.731, -0.98, -0.361, -0.813,
            -0.44, -0.211, -0.811, -0.473, -0.336, -0.548, -0.385, -0.528, -0.557, -0.534, -0.671, -0.431, -0.276,
            -0.268, -0.285, -0.617, -0.488, -0.846, -0.604, -0.767, -0.984, -0.25, -0.214, -0.312, -0.509, -0.659,
            -0.795, -0.481, -0.972, -0.202, -0.869, -0.368, -0.9, -0.226, -0.972, -0.808, -0.992, -0.664, -0.342,
            -0.976, -0.553, -0.267, -0.684, -0.598, -0.579, -0.324, -0.298, -0.665, -0.562, -0.301, -0.552, -0.78,
            -0.772, -0.577, -0.515, -0.489, -0.38, -0.358, -0.557, -0.287, -0.78, -0.767, -0.689, -0.218, -0.491,
            -0.546, -0.275, -0.974, -0.805, -0.602, -0.764, -0.361, -0.384, -0.621, -0.795, -0.718, -0.205, -0.691,
            -0.927, -0.795, -0.942, -0.985, -0.379, -0.437, -0.638, -0.981, -0.495, -0.953, -0.88, -0.613, -0.7,
            -0.966, -0.827, -0.437, -0.877, -0.357, -0.496, -0.967, -0.878, -0.45, -0.432, -0.69, -0.874, -0.747,
            -0.949, -0.782, -0.857, -0.684, -0.49, -0.542, -0.592, -0.623, -0.871, -0.415, -0.255, -0.787, -0.417,
            -0.536, -0.294, -0.863, -0.419, -0.433, -0.843, -0.603, -0.422, -0.911, -0.529, -0.489, -0.972, -0.832,
            -0.798, -0.4, -0.851, -0.677, -0.864, -0.494, -0.825, -0.835, -0.51, -0.724, -0.824, -0.994, -0.936,
            -0.829, -0.309, -0.688, -0.748, -0.27, -0.57, -0.895, -0.924, -0.94, -0.274, -0.686, -0.892, -0.722,
            -0.456, -0.231, -0.936, -0.887, -0.723, -0.493, -0.863, -0.852, -0.78, -0.68, -0.455, -0.437, -0.486,
            -0.461, -0.616, -0.291, -0.777, -0.478, -0.328, -0.404, -0.511, -0.545, -0.826, -0.28, -0.378, -0.435,
            -0.341, -0.8, -0.287, -0.241, -0.645, -0.789, -0.86, -0.648, -0.461, -0.906 },
    row_upper = { 3.94, 2.92, 3.25, 4.74, 4.99, 4.72, 1.53, 2.31, 2.63, 1.68, 4.05, 1.24, 4.55, 3.34, 3.46, 2.66,
            4.75, 3.31, 4.59, 4.69, 3.77, 4.93, 2.96, 2.47, 4.38, 3.11, 2.24, 3.72, 2.9, 1.51, 4.35, 3.0, 4.89,
            3.13, 4.75, 2.16, 1.87, 3.11, 4.07, 4.3, 3.59, 1.5, 2.58, 1.14, 2.49, 4.78, 2.39, 3.8, 3.49, 1.57,
            3.75, 1.32, 1.74, 3.32, 1.51, 4.86, 2.7, 3.52, 4.86, 1.43, 5.0, 1.16, 3.4, 3.62, 4.94, 2.43, 4.79, 3.6,
            2.91, 1.68, 1.94, 2.46, 2.39, 2.49, 4.23, 2.5, 3.51, 1.15, 1.56, 3.84, 4.56, 2.25, 1.13, 1.93, 2.44,
            2.47, 3.25, 2.21, 3.59, 4.14, 4.13, 3.97, 3.34, 2.04, 4.37, 2.16, 4.44, 2.79, 3.52, 3.0, 3.62, 2.36,
            3.31, 3.95, 2.45, 3.4, 2.83, 2.88, 2.53, 3.19, 3.84, 1.69, 1.58, 4.29, 1.35, 4.17, 4.04, 1.87, 3.54,
            2.01, 4.53, 1.79, 1.46, 1.15, 3.87, 1.85, 2.26, 4.91, 3.94, 3.95, 3.3, 3.56, 1.04, 4.25, 2.32, 4.42,
            2.66, 4.65, 1.0, 4.92, 1.38, 3.04, 2.93, 4.95, 3.87, 4.93, 4.62, 2.7, 1.59, 1.58, 3.84, 4.81, 3.66,
            2.38, 3.39, 3.63, 2.01, 3.78, 1.8, 1.11, 1.26, 2.95, 3.78, 1.9, 2.59, 3.77, 2.05, 3.09, 3.41, 2.62,
            1.83, 3.77, 3.8, 1.76, 4.23, 3.62, 4.47, 4.12, 2.98, 3.86 },
    rows = { 46, 43, 22, 88, 166, 179, 153, 116, 79, 23, 93, 126, 173, 76, 104, 117, 77, 107, 25, 61, 136, 72, 137,
            15, 151, 4, 108, 142, 45, 37, 149, 131, 119, 112, 47, 19, 141, 78, 159, 157, 122, 155, 120, 17, 82, 29,
            123, 172, 12, 162, 40, 86, 103, 140, 9, 0, 33, 139, 132, 133, 158, 68, 168, 75, 70, 7, 64, 52, 113, 60,
            113, 114, 55, 150, 69, 169, 77, 36, 125, 143, 105, 47, 16, 161, 37, 148, 29, 120, 56, 125, 92, 83, 175,
            27, 77, 170, 137, 124, 31, 55, 144, 134, 59, 111, 110, 176, 3, 91, 130, 46, 104, 4, 96, 93, 22, 94,
            159, 85, 89, 156, 14, 56, 126, 10, 5, 168, 80, 79, 87, 8, 120, 44, 173, 7, 132, 104, 84, 51, 67, 172,
            27, 72, 40, 127, 67, 83, 46, 41, 114, 99, 172, 46, 113, 73, 94, 91, 84, 128, 18, 80 },
    entering = { 165, 167, 50, 6, 39, 237, 143, 162, 104, 203, 245, 232, 45, 110, 53, 224, 157, 176, 256, 25, 234,
            220, 36, 37, 266, 106, 93, 32, 193, 52, 117, 74, 233, 172, 151, 42, 47, 239, 126, 188, 170, 134, 210,
            108, 122, 89, 160, 217, 145, 171, 265, 211, 41, 169, 250, 30, 56, 166, 138, 187, 236, 107, 260, 147,
            43, 158, 252, 113, 21, 85, 17, 15, 73, 152, 96, 215, 35, 190, 64, 97, 55, 194, 125, 58, 264, 5, 22, 79,
            334, 204, 92, 432, 40, 219, 19, 249, 119, 153, 69, 80, 131, 83, 31, 121, 164, 38, 18, 129, 48, 353,
            229, 241, 62, 112, 189, 91, 213, 438, 78, 90, 124, 130, 20, 207, 403, 71, 181, 139, 205, 144, 310, 254,
            26, 402, 86, 63, 13, 21, 35, 297, 155, 400, 182, 337, 61, 284, 174, 146, 101, 141, 114, 209, 154, 380,
            364, 361, 354, 136, 123, 3 },
    leaving = { 316, 313, 292, 358, 436, 449, 423, 386, 349, 293, 363, 396, 443, 346, 374, 387, 347, 377, 295, 331,
            406, 342, 407, 285, 421, 274, 378, 412, 315, 307, 419, 401, 389, 382, 317, 289, 411, 348, 429, 427,
            392, 425, 390, 287, 352, 299, 393, 442, 282, 432, 310, 356, 373, 410, 279, 270, 303, 409, 402, 403,
            428, 338, 438, 345, 340, 277, 334, 322, 383, 330, 21, 384, 325, 420, 339, 439, 157, 306, 395, 413, 375,
            134, 286, 431, 52, 418, 39, 143, 326, 64, 362, 353, 445, 297, 35, 440, 160, 394, 301, 73, 414, 404,
            329, 381, 380, 446, 273, 361, 400, 165, 126, 106, 366, 245, 147, 364, 239, 355, 359, 426, 284, 171,
            232, 280, 275, 260, 350, 113, 357, 278, 79, 314, 22, 45, 138, 229, 354, 321, 337, 217, 219, 220, 265,
            397, 35, 204, 353, 311, 15, 369, 297, 124, 21, 343, 91, 129, 236, 398, 288, 71 },
    inverts = { 50, 101, 151 },
    order = { 30, 271, 272, 189, 241, 62, 276, 13, 144, 250, 264, 281, 145, 283, 284, 101, 125, 108, 123, 42, 290,
            291, 18, 203, 294, 256, 296, 19, 298, 47, 300, 69, 302, 56, 304, 305, 190, 80, 308, 309, 310, 37, 312,
            167, 254, 131, 209, 194, 318, 319, 320, 85, 50, 323, 324, 207, 130, 327, 328, 237, 17, 25, 332, 333,
            334, 335, 336, 337, 107, 96, 86, 341, 174, 380, 344, 104, 110, 169, 92, 139, 3, 351, 122, 26, 354, 6,
            211, 205, 181, 155, 360, 361, 152, 112, 364, 365, 187, 367, 368, 141, 370, 371, 372, 41, 43, 55, 376,
            61, 93, 379, 164, 182, 172, 154, 146, 385, 162, 224, 388, 233, 121, 391, 170, 36, 153, 252, 20, 176,
            136, 399, 400, 74, 402, 403, 83, 405, 234, 119, 408, 166, 266, 158, 32, 97, 193, 415, 416, 417, 5, 117,
            53, 114, 422, 210, 424, 151, 90, 188, 63, 213, 430, 58, 432, 433, 434, 435, 89, 437, 438, 215, 249,
            441, 78, 48, 444, 40, 38, 447, 448, 31 },
    solves = {
        {
            unit = 117,
            ftran_sum = -0.7246376811594202, ftran_squares = 6.826296996429321,
            btran_sum = 0.6969132197429113, btran_squares = 0.6189060641251392,
        },
        {
            rhs = { 0.07, 0.014, -3.541, -2.912, -2.831, -3.953, 3.931, -2.392, 1.984, 2.615, -0.643, -3.208,
                1.788, 3.282, 1.841, 1.969, -1.236, -2.916, -1.403, 2.212, -2.78, 2.662, 3.924, 3.578, 3.565,
                -3.278, -3.055, 1.428, 0.701, 0.835, 1.126, 0.848, -1.378, -3.28, -0.625, 2.992, -1.895, -0.509,
                -1.31, 0.43, 3.796, 0.271, -3.888, 1.598, 3.885, 0.353, -2.87, -3.012, 1.35, 1.752, -2.679, -3.208,
                -3.679, 0.987, 2.832, -2.322, 1.727, 0.668, -0.215, -0.137, 0.771, 0.992, 3.918, -0.122, -3.517,
                -2.55, 1.112, -0.422, -2.711, -3.532, -3.375, -0.476, 2.054, 2.286, -3.797, 2.478, 3.604, -3.927,
                -2.388, 3.58, -1.558, 1.795, -3.969, 2.498, 2.817, 2.713, -3.855, -2.829, 3.535, 3.188, 3.159,
                -1.936, -2.027, 0.263, -3.407, 2.844, -3.347, 1.563, -2.871, 2.243, -0.087, 3.863, -0.049, 3.19,
                -1.165, 2.181, 0.351, -2.05, -2.818, -3.492, -2.45, 0.649, -2.512, -2.262, 3.729, -0.241, 3.84,
                -3.678, -3.783, -0.172, -1.233, -2.678, -0.492, -3.004, -0.313, 1.593, -3.149, 2.36, 0.833, -1.461,
                -0.557, -0.001, 0.985, -3.909, -1.667, -2.993, 2.77, -1.076, -2.035, -2.387, 3.381, -2.438, -2.873,
                -3.656, 3.58, -2.666, -1.665, 3.516, -1.145, 2.943, -2.58, -0.099, -2.355, -1.572, 3.958, 0.354,
                0.53, 1.722, -3.959, 2.187, 0.199, -2.984, -2.195, -3.102, -1.594, 1.076, -3.49, -3.054, -1.601,
                -3.371, -0.821, 0.053, -2.194, 0.224, -0.159, 0.219, -1.002, -0.022, 2.712, -2.833 },
            ftran_sum = -41.79949281825869, ftran_squares = 3014.1510137111504,
            btran_sum = -18.057429306000497, btran_squares = 2855.50072432834,
        },
    },
}

TEST_CASE("HFactor: a run of updates and INVERTs as HiGHS has it, decided by the synthetic ticks", "[factor_direct]", function()
    -- As the replay above, but here the port decides when to INVERT, with HiGHS's rule and its own
    -- build_synthetic_tick and the synthetic_tick of the vectors (HEkkDual::updatePrimal adds those
    -- of col_aq and row_ep to the total). Every iteration has to find the leaving variable where
    -- HiGHS had it, so each INVERT has to come at the same time and leave the same order.
    local case = highs_long_run
    local m, num_col = case.num_row, case.num_col
    local matrix = { num_row_ = m, num_col_ = num_col, start_ = H.vecFrom(case.start),
        index_ = H.vecFrom(case.index), value_ = H.vecFrom(case.value) }
    local basic_index = vecNew(m, 0)
    for iRow = 0, m - 1 do basic_index[iRow] = num_col + iRow end
    local factor = HFactor.new()
    factor:setup(matrix, basic_index)
    REQUIRE(factor:build() == 0)
    local kRunningAverageMultiplier = 0.05
    local kSyntheticTickReinversionMinUpdateCount = 50
    REQUIRE(H.kSyntheticTickReinversionMinUpdateCount == kSyntheticTickReinversionMinUpdateCount)
    local build_synthetic_tick, total_synthetic_tick, update_count = factor.build_synthetic_tick, 0, 0
    local row_ep, col_aq = HVector.new(), HVector.new()
    row_ep:setup(m)
    col_aq:setup(m)
    local row_ep_density, col_aq_density = 0, 0
    local inv_solver_num_row = 1.0 / m
    local hint = 0
    local reinvert = false
    local inverts = {}
    for k = 1, #case.rows do
        if reinvert then
            REQUIRE(factor:build() == 0)
            build_synthetic_tick, total_synthetic_tick, update_count = factor.build_synthetic_tick, 0, 0
            reinvert = false
            inverts[#inverts + 1] = k - 1
        end
        local row_out, variable_in = case.rows[k], case.entering[k]
        REQUIRE(basic_index[row_out] == case.leaving[k],
            ("iteration %d: variable %d is in row %d, HiGHS has %d there"):format(k, basic_index[row_out], row_out,
                case.leaving[k]))
        row_ep:clear()
        row_ep.count = 1
        row_ep.index[0] = row_out
        row_ep.array[row_out] = 1
        row_ep.packFlag = true
        factor:btranCall(row_ep, row_ep_density)
        row_ep_density = (1 - kRunningAverageMultiplier) * row_ep_density +
            kRunningAverageMultiplier * (row_ep.count * inv_solver_num_row)

        col_aq:clear()
        col_aq.packFlag = true
        collectAj(matrix, col_aq, variable_in, 1)
        factor:ftranCall(col_aq, col_aq_density)
        col_aq_density = (1 - kRunningAverageMultiplier) * col_aq_density +
            kRunningAverageMultiplier * (col_aq.count * inv_solver_num_row)

        total_synthetic_tick = total_synthetic_tick + col_aq.synthetic_tick
        total_synthetic_tick = total_synthetic_tick + row_ep.synthetic_tick
        basic_index[row_out] = variable_in
        update_count = update_count + 1
        hint = factor:update(col_aq, row_ep, row_out, hint)
        local performed_min_updates = update_count >= kSyntheticTickReinversionMinUpdateCount
        if total_synthetic_tick >= build_synthetic_tick and performed_min_updates then reinvert = true end
    end
    REQUIRE(#inverts == #case.inverts)
    for at = 1, #inverts do REQUIRE(inverts[at] == case.inverts[at]) end
    REQUIRE(H.vecEqual(basic_index, H.vecFrom(case.order)))

    local v = HVector.new()
    v:setup(m)
    local function fingerprint(array)
        local sum, squares = 0, 0
        for i = 0, m - 1 do
            sum = sum + array[i]
            squares = squares + array[i] * array[i]
        end
        return sum, squares
    end
    for _, solve in ipairs(case.solves) do
        local rhs = {}
        for i = 0, m - 1 do rhs[i] = solve.rhs and solve.rhs[i + 1] or 0 end
        if solve.unit then rhs[solve.unit] = 1 end
        setRhs(v, rhs, m)
        factor:ftranCall(v, 1)
        local sum, squares = fingerprint(v.array)
        REQUIRE(sum == solve.ftran_sum, ("FTRAN sum %.17g, HiGHS has %.17g"):format(sum, solve.ftran_sum))
        REQUIRE(squares == solve.ftran_squares)
        setRhs(v, rhs, m)
        factor:btranCall(v, 1)
        sum, squares = fingerprint(v.array)
        REQUIRE(sum == solve.btran_sum, ("BTRAN sum %.17g, HiGHS has %.17g"):format(sum, solve.btran_sum))
        REQUIRE(squares == solve.btran_squares)
    end
end)

TEST_CASE("HFactor: the largest residuals seen (FACTOR_REPORT prints them)", "[factor_direct]", function()
    local all = 0
    for _, kind in ipairs(worst_order) do
        if worst[kind] > all then all = worst[kind] end
        if os.getenv("FACTOR_REPORT") then print(("        %-40s %.3g"):format(kind, worst[kind])) end
    end
    REQUIRE(#worst_order > 0)
    -- nothing anywhere near the tolerances that HiGHS's own test allows (1e-4)
    REQUIRE(all < 1e-6)
end)
