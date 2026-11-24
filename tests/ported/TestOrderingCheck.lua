-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: scaffolding for the libraries HiGHS bundles for its interior point solver
-- HiPO: the AMD and RCM fill-reducing orderings (src/extern/amd/, src/extern/rcm/) and the
-- reference BLAS (src/extern/blas/). HiGHS's tests reach this code only through HiPO
-- (TestHipo.lua, and the LP cases run with solver=hipo); until those run and pass, these checks
-- stand in for them. This file goes when TestHipo.lua passes.
--
-- AMD, on random sparse symmetric patterns of several sizes and on structured ones (2D grid
-- Laplacian, arrow, block diagonal, empty, dense):
--
--   * the result is a permutation;
--   * the Info array (status, n, nz, symmetry, nzdiag, nz in A+A', lnz, ndiv, the multiply-
--     subtract counts, dmax) agrees with a symbolic Cholesky factorisation of A(P,P) done here
--     plainly (AMD's counts are upper bounds; on these patterns they are exact or close);
--   * the ordering gives no more fill than the natural ordering on the grid and the arrow
--     matrix (whose optimal fill, n - 1, it must find);
--   * unsorted and duplicate entries give AMD_OK_BUT_JUMBLED, invalid inputs AMD_INVALID.
--
-- RCM: the result is a permutation of each component; the bandwidth it achieves is no larger
-- than the natural ordering's on the grid, and close to what scipy's reverse_cuthill_mckee
-- achieves on the same patterns (numbers embedded below, made by tests/.venv's scipy 1.18.1).
--
-- BLAS: each routine HiPO calls (and the other routines mycblas.h declares) against a plain
-- loop computation here, over the argument variants HiPO uses and the others BLAS defines:
-- order, uplo, trans, diag, side, increments (also negative), leading dimensions larger than
-- the matrix, offsets into a larger array, alpha and beta of 0 and 1.
--
-- Random numbers come from H.HighsRandom, so runs repeat.
local H = dofile("tests/load.lua")()

local FILES = {
    "extern/amd/SuiteSparse_config", "extern/amd/amd", "extern/amd/amd_defaults",
    "extern/amd/amd_control", "extern/amd/amd_info", "extern/amd/amd_valid",
    "extern/amd/amd_preprocess", "extern/amd/amd_aat", "extern/amd/amd_post_tree",
    "extern/amd/amd_postorder", "extern/amd/amd_2", "extern/amd/amd_1", "extern/amd/amd_order",
    "extern/rcm/rcm",
    "extern/blas/mycblas", "extern/blas/myblas",
}
local loaded, loadProblem = pcall(dofile("tests/load.lua"), unpack(FILES))

local vec, vecNew = H.vec, H.vecNew
local abs, max, min, floor, sqrt = math.abs, math.max, math.min, math.floor, math.sqrt

local A, R, B -- H.amd, H.rcm, H.blas once loaded
local function need()
    REQUIRE(loaded, "the orderings do not load: " .. tostring(loadProblem))
    A, R, B = H.amd, H.rcm, H.blas
    REQUIRE(A ~= nil and A.amd_order ~= nil, "H.amd.amd_order is not set")
    REQUIRE(R ~= nil and R.genrcm ~= nil, "H.rcm.genrcm is not set")
    REQUIRE(B ~= nil and B.cblas_dgemm ~= nil, "H.blas.cblas_dgemm is not set")
end

-- ---------------------------------------------------------------------------------------------
-- Patterns. A pattern is { n =, adj = { [i] = { [j] = true } } } of a symmetric matrix without
-- its diagonal; toCsc makes the column-wise arrays (both triangles, sorted, with the diagonal
-- if asked).
-- ---------------------------------------------------------------------------------------------

local function newPattern(n)
    local adj = {}
    for i = 0, n - 1 do adj[i] = {} end
    return { n = n, adj = adj }
end

local function link(pattern, i, j)
    if i ~= j then
        pattern.adj[i][j] = true
        pattern.adj[j][i] = true
    end
end

local function sortedKeys(set)
    local list = {}
    for key in pairs(set) do list[#list + 1] = key end
    table.sort(list)
    return list
end

local function toCsc(pattern, withDiagonal)
    local n = pattern.n
    local Ap, Ai = vecNew(n + 1, 0), vec()
    for j = 0, n - 1 do
        local rows = sortedKeys(pattern.adj[j])
        if withDiagonal then
            rows[#rows + 1] = j
            table.sort(rows)
        end
        for _, i in ipairs(rows) do H.vecPush(Ai, i) end
        Ap[j + 1] = Ai.n
    end
    return Ap, Ai
end

local function randomPattern(random, n, density)
    local pattern = newPattern(n)
    for j = 0, n - 1 do
        for i = j + 1, n - 1 do
            if random:fraction() < density then link(pattern, i, j) end
        end
    end
    return pattern
end

local function gridPattern(nx, ny)
    local pattern = newPattern(nx * ny)
    for y = 0, ny - 1 do
        for x = 0, nx - 1 do
            local k = x + nx * y
            if x + 1 < nx then link(pattern, k, k + 1) end
            if y + 1 < ny then link(pattern, k, k + nx) end
        end
    end
    return pattern
end

-- The hub is node 0: in the natural order it fills the whole matrix.
local function arrowPattern(n)
    local pattern = newPattern(n)
    for i = 1, n - 1 do link(pattern, 0, i) end
    return pattern
end

local function blockDiagonalPattern(random, sizes, density)
    local total = 0
    for _, size in ipairs(sizes) do total = total + size end
    local pattern = newPattern(total)
    local start = 0
    for _, size in ipairs(sizes) do
        for j = start, start + size - 1 do
            for i = j + 1, start + size - 1 do
                if random:fraction() < density then link(pattern, i, j) end
            end
        end
        start = start + size
    end
    return pattern
end

local function densePattern(n)
    local pattern = newPattern(n)
    for j = 0, n - 1 do
        for i = j + 1, n - 1 do link(pattern, i, j) end
    end
    return pattern
end

local function isPermutation(P, n)
    local seen = {}
    for k = 0, n - 1 do
        local i = P[k]
        if type(i) ~= "number" or i < 0 or i >= n or i ~= floor(i) or seen[i] then return false end
        seen[i] = true
    end
    return true
end

local function naturalOrder(n)
    local P = vecNew(n, 0)
    for k = 0, n - 1 do P[k] = k end
    return P
end

-- Symbolic Cholesky of A(P,P), plainly: column k of L (in the new order) is the rows below k of
-- column k of the matrix, together with the columns of L of k's children in the elimination
-- tree. Returns lnz (excluding the diagonal), sum of c*c and of c*(c+1)/2 over the column
-- counts c (the multiply-subtract pairs of LU and LDL'), and the largest column count with the
-- diagonal.
local function symbolicCholesky(pattern, P)
    local n = pattern.n
    local Pinv = {}
    for k = 0, n - 1 do Pinv[P[k]] = k end
    local struct = {}
    for k = 0, n - 1 do struct[k] = {} end
    for j = 0, n - 1 do
        for i in pairs(pattern.adj[j]) do
            local a, b = Pinv[i], Pinv[j]
            if a > b then struct[b][a] = true end
        end
    end
    local lnz, nmsLu, nmsLdl, dmax = 0, 0, 0, (n > 0) and 1 or 0
    for k = 0, n - 1 do
        local count, parent = 0, nil
        for r in pairs(struct[k]) do
            count = count + 1
            if not parent or r < parent then parent = r end
        end
        if parent then
            local into = struct[parent]
            for r in pairs(struct[k]) do
                if r ~= parent then into[r] = true end
            end
        end
        struct[k] = nil
        lnz = lnz + count
        nmsLu = nmsLu + count * count
        nmsLdl = nmsLdl + count * (count + 1) / 2
        dmax = max(dmax, count + 1)
    end
    return lnz, nmsLu, nmsLdl, dmax
end

local function bandwidth(pattern, perm)
    local n = pattern.n
    local Pinv = {}
    for k = 0, n - 1 do Pinv[perm[k]] = k end
    local band = 0
    for j = 0, n - 1 do
        for i in pairs(pattern.adj[j]) do band = max(band, abs(Pinv[i] - Pinv[j])) end
    end
    return band
end

-- Runs AMD with the default controls (or those given) and checks what is common to every
-- valid run. Returns P and Info.
local function runAmd(pattern, withDiagonal, control)
    local n = pattern.n
    local Ap, Ai = toCsc(pattern, withDiagonal)
    if not control then
        control = vecNew(A.AMD_CONTROL, 0)
        A.amd_defaults(control)
    end
    local info = vecNew(A.AMD_INFO, 0)
    local P = vecNew(n, -7)
    local status = A.amd_order(n, Ap, Ai, P, control, info)
    REQUIRE(status == A.AMD_OK, "status " .. tostring(status))
    CHECK(info[A.AMD_STATUS] == A.AMD_OK)
    CHECK(info[A.AMD_N] == n)
    REQUIRE(isPermutation(P, n), "not a permutation")
    if n > 0 then
        CHECK(info[A.AMD_NZ] == Ai.n)
        local nzdiag = withDiagonal and n or 0
        CHECK(info[A.AMD_NZDIAG] == nzdiag)
        CHECK(info[A.AMD_SYMMETRY] == 1)
        CHECK(info[A.AMD_NZ_A_PLUS_AT] == Ai.n - nzdiag)
    end
    return P, info
end

-- Info's estimates against the symbolic factorisation (no dense rows): upper bounds, and within
-- `slack` (relative) of the true counts.
local worstLnz = 0
local function checkEstimates(pattern, P, info, slack)
    local lnz, nmsLu, nmsLdl, dmax = symbolicCholesky(pattern, P)
    CHECK(info[A.AMD_NDENSE] == 0)
    CHECK(info[A.AMD_LNZ] >= lnz, ("lnz %g < true %g"):format(info[A.AMD_LNZ], lnz))
    CHECK(info[A.AMD_LNZ] <= lnz * (1 + slack), ("lnz %g, true %g"):format(info[A.AMD_LNZ], lnz))
    CHECK(info[A.AMD_NDIV] == info[A.AMD_LNZ])
    CHECK(info[A.AMD_NMULTSUBS_LU] >= nmsLu)
    CHECK(info[A.AMD_NMULTSUBS_LU] <= nmsLu * (1 + 2 * slack) + 1e-9)
    CHECK(info[A.AMD_NMULTSUBS_LDL] >= nmsLdl)
    CHECK(info[A.AMD_NMULTSUBS_LDL] <= nmsLdl * (1 + 2 * slack) + 1e-9)
    CHECK(info[A.AMD_DMAX] >= dmax)
    if lnz > 0 then worstLnz = max(worstLnz, info[A.AMD_LNZ] / lnz - 1) end
    return lnz
end

-- ---------------------------------------------------------------------------------------------
-- AMD
-- ---------------------------------------------------------------------------------------------

TEST_CASE("amd-defaults-and-constants", "[ordering_check]", function()
    need()
    CHECK(A.AMD_CONTROL == 5 and A.AMD_INFO == 20)
    CHECK(A.AMD_OK == 0 and A.AMD_OUT_OF_MEMORY == -1 and A.AMD_INVALID == -2 and A.AMD_OK_BUT_JUMBLED == 1)
    CHECK(A.AMD_DENSE == 0 and A.AMD_AGGRESSIVE == 1 and A.AMD_LNZ == 9 and A.AMD_DMAX == 13)
    local control = vecNew(A.AMD_CONTROL, 99)
    A.amd_defaults(control)
    CHECK(control[A.AMD_DENSE] == 10 and control[A.AMD_AGGRESSIVE] == 1)
    CHECK(control[2] == 0 and control[3] == 0 and control[4] == 0)
    A.amd_defaults(nil)
    -- the printing routines print nothing in the port and must not fail
    A.amd_control(control)
    A.amd_control(nil)
    A.amd_info(vecNew(A.AMD_INFO, 0))
    A.amd_info(nil)
end)

TEST_CASE("amd-random-symmetric", "[ordering_check]", function()
    need()
    local random = H.HighsRandom.new(11)
    local runs = 0
    for _, spec in ipairs({ { 1, 0.5 }, { 2, 1 }, { 5, 0.4 }, { 12, 0.3 }, { 30, 0.1 }, { 30, 0.3 },
        { 60, 0.05 }, { 100, 0.03 }, { 150, 0.02 }, { 200, 0.015 }, { 300, 0.01 } }) do
        for rep = 1, 3 do
            local pattern = randomPattern(random, spec[1], spec[2])
            local withDiagonal = rep ~= 2
            local P, info = runAmd(pattern, withDiagonal)
            checkEstimates(pattern, P, info, 0.25)
            runs = runs + 1
        end
    end
    CHECK(runs == 33)
end)

TEST_CASE("amd-grid-laplacian", "[ordering_check]", function()
    need()
    for _, size in ipairs({ { 2, 2 }, { 3, 7 }, { 8, 8 }, { 15, 15 }, { 25, 20 } }) do
        local pattern = gridPattern(size[1], size[2])
        local P, info = runAmd(pattern, true)
        local lnz = checkEstimates(pattern, P, info, 0.25)
        local natural = symbolicCholesky(pattern, naturalOrder(pattern.n))
        CHECK(lnz <= natural, ("grid %dx%d: amd fill %d, natural %d"):format(size[1], size[2], lnz, natural))
    end
end)

TEST_CASE("amd-arrow", "[ordering_check]", function()
    need()
    -- The hub has n - 1 entries; it is "dense" when that is more than max(16, 10 sqrt(n)),
    -- that is from n = 100 on, and is then placed last.
    for _, n in ipairs({ 3, 10, 17, 50, 120, 400 }) do
        local pattern = arrowPattern(n)
        local P, info = runAmd(pattern, true)
        local lnz = symbolicCholesky(pattern, P)
        local natural = symbolicCholesky(pattern, naturalOrder(n))
        CHECK(natural == n * (n - 1) / 2)
        CHECK(lnz == n - 1, ("arrow %d: amd fill %d"):format(n, lnz))
        CHECK(lnz <= natural)
        if n - 1 > max(16, floor(10 * sqrt(n))) then
            CHECK(info[A.AMD_NDENSE] == 1)
            CHECK(P[n - 1] == 0, "the dense hub is not last")
        else
            CHECK(info[A.AMD_NDENSE] == 0)
            CHECK(info[A.AMD_LNZ] == n - 1)
        end
    end
end)

TEST_CASE("amd-block-diagonal-empty-dense", "[ordering_check]", function()
    need()
    local random = H.HighsRandom.new(5)
    local pattern = blockDiagonalPattern(random, { 10, 1, 25, 4, 40 }, 0.2)
    local P, info = runAmd(pattern, true)
    local lnz = checkEstimates(pattern, P, info, 0.25)
    CHECK(lnz <= symbolicCholesky(pattern, naturalOrder(pattern.n)))

    -- empty: no entries at all, or only the diagonal
    for _, withDiagonal in ipairs({ false, true }) do
        local empty = newPattern(9)
        P, info = runAmd(empty, withDiagonal)
        CHECK(info[A.AMD_LNZ] == 0 and info[A.AMD_NMULTSUBS_LU] == 0 and info[A.AMD_DMAX] == 1)
    end

    -- dense, below the "dense" threshold (n - 1 <= 10 sqrt(n)): full fill, exactly counted
    for _, n in ipairs({ 2, 6, 40 }) do
        local dense = densePattern(n)
        P, info = runAmd(dense, true)
        CHECK(info[A.AMD_LNZ] == n * (n - 1) / 2)
        CHECK(info[A.AMD_DMAX] == n)
        CHECK(info[A.AMD_NDENSE] == 0)
        CHECK(symbolicCholesky(dense, P) == n * (n - 1) / 2)
    end
    -- n = 0: nothing to do
    local status = A.amd_order(0, vec(0), vec(), vec(), nil, nil)
    CHECK(status == A.AMD_OK)
end)

TEST_CASE("amd-controls", "[ordering_check]", function()
    need()
    local random = H.HighsRandom.new(23)
    local pattern = randomPattern(random, 80, 0.06)
    -- no Control array: the defaults
    local Ap, Ai = toCsc(pattern, true)
    local P1 = vecNew(80, 0)
    CHECK(A.amd_order(80, Ap, Ai, P1, nil, nil) == A.AMD_OK)
    local control = vecNew(A.AMD_CONTROL, 0)
    A.amd_defaults(control)
    local P2 = runAmd(pattern, true, control)
    CHECK(H.vecEqual(P1, P2))
    -- without aggressive absorption: still a permutation, estimates still upper bounds
    control[A.AMD_AGGRESSIVE] = 0
    local P3, info3 = runAmd(pattern, true, control)
    checkEstimates(pattern, P3, info3, 0.25)
    -- dense rows: add three hubs to a sparse pattern and lower the threshold; they come last
    local hubbed = randomPattern(random, 60, 0.03)
    for _, hub in ipairs({ 7, 30, 52 }) do
        for i = 0, 59 do
            if random:fraction() < 0.7 then link(hubbed, hub, i) end
        end
    end
    control[A.AMD_AGGRESSIVE] = 1
    control[A.AMD_DENSE] = 1.0 -- dense if more than max(16, sqrt(60)) entries
    local P4, info4 = runAmd(hubbed, true, control)
    CHECK(info4[A.AMD_NDENSE] == 3)
    local last = {}
    for k = 57, 59 do last[P4[k]] = true end
    CHECK(last[7] and last[30] and last[52], "dense rows are not last")
    -- negative: only rows with n - 2 or more entries are dense
    control[A.AMD_DENSE] = -1
    local _, info5 = runAmd(hubbed, true, control)
    CHECK(info5[A.AMD_NDENSE] == 0)
end)

TEST_CASE("amd-garbage-collection", "[ordering_check]", function()
    need()
    -- amd_1 with the least workspace it allows (slen = nz(A+A') + 7n, where amd_order gives
    -- nz(A+A') / 5 more) compresses Iw more often; the compression keeps every list in its
    -- order, so the ordering and the statistics are the same.
    local random = H.HighsRandom.new(31)
    local compressions = 0
    for _, spec in ipairs({ { 40, 0.15 }, { 90, 0.06 }, { 150, 0.03 }, { 200, 0.04 } }) do
        local n = spec[1]
        local pattern = randomPattern(random, n, spec[2])
        local P, info = runAmd(pattern, true)
        local Ap, Ai = toCsc(pattern, true)
        local Len, Pinv, P2 = vecNew(n, 0), vecNew(n, 0), vecNew(n, 0)
        local info2 = vecNew(A.AMD_INFO, 0)
        local nzaat = A.amd_aat(n, Ap, Ai, Len, P2, info2)
        CHECK(nzaat == info[A.AMD_NZ_A_PLUS_AT])
        A.amd_1(n, Ap, Ai, P2, Pinv, Len, nzaat + 7 * n, nil, nil, info2)
        CHECK(H.vecEqual(P, P2), "another ordering with less workspace")
        CHECK(info2[A.AMD_NCMPA] >= info[A.AMD_NCMPA])
        for _, field in ipairs({ A.AMD_LNZ, A.AMD_NMULTSUBS_LU, A.AMD_DMAX }) do
            CHECK(info2[field] == info[field])
        end
        -- Pinv is the inverse of P
        for k = 0, n - 1 do CHECK(Pinv[P2[k]] == k) end
        compressions = compressions + info2[A.AMD_NCMPA]
    end
    CHECK(compressions > 0, "no garbage collection happened")
end)

TEST_CASE("amd-unsymmetric-and-jumbled", "[ordering_check]", function()
    need()
    local random = H.HighsRandom.new(3)
    for _, n in ipairs({ 6, 25, 70 }) do
        -- an unsymmetric pattern: entries (i, j) drawn independently, diagonal sometimes
        local cols, count, matched, offdiag, diag = {}, 0, 0, 0, 0
        for j = 0, n - 1 do cols[j] = {} end
        for j = 0, n - 1 do
            for i = 0, n - 1 do
                if random:fraction() < 4 / n then cols[j][i] = true end
            end
        end
        local sym = newPattern(n)
        for j = 0, n - 1 do
            for i in pairs(cols[j]) do
                if i == j then
                    diag = diag + 1
                else
                    offdiag = offdiag + 1
                    if cols[i][j] then matched = matched + 1 end
                    link(sym, i, j)
                end
                count = count + 1
            end
        end
        local nzaat = 0
        for j = 0, n - 1 do for _ in pairs(sym.adj[j]) do nzaat = nzaat + 1 end end
        for _, jumbled in ipairs({ false, true }) do
            local Ap, Ai = vecNew(n + 1, 0), vec()
            for j = 0, n - 1 do
                local rows = sortedKeys(cols[j])
                if jumbled then
                    -- reverse, and repeat the first entry
                    local reversed = {}
                    for index = #rows, 1, -1 do reversed[#reversed + 1] = rows[index] end
                    if #rows > 0 then reversed[#reversed + 1] = rows[#rows] end
                    rows = reversed
                end
                for _, i in ipairs(rows) do H.vecPush(Ai, i) end
                Ap[j + 1] = Ai.n
            end
            local expected = A.AMD_OK
            if jumbled then
                for j = 0, n - 1 do
                    if Ap[j + 1] - Ap[j] >= 1 then expected = A.AMD_OK_BUT_JUMBLED end
                end
            end
            CHECK(A.amd_valid(n, n, Ap, Ai) == expected)
            local info = vecNew(A.AMD_INFO, 0)
            local P = vecNew(n, 0)
            local status = A.amd_order(n, Ap, Ai, P, nil, info)
            CHECK(status == expected)
            CHECK(info[A.AMD_STATUS] == expected)
            CHECK(isPermutation(P, n))
            -- amd_aat counts the entries of the matrix it orders: duplicates removed
            CHECK(info[A.AMD_NZ] == count)
            CHECK(info[A.AMD_NZDIAG] == diag)
            CHECK(info[A.AMD_NZ_A_PLUS_AT] == nzaat)
            local symmetry = (offdiag == 0) and 1 or matched / offdiag
            CHECK(Approx(info[A.AMD_SYMMETRY], symmetry, 1e-12, 1e-12),
                ("symmetry %g, expected %g"):format(info[A.AMD_SYMMETRY], symmetry))
            -- the ordering of A is that of A + A'
            local lnz = symbolicCholesky(sym, P)
            CHECK(info[A.AMD_LNZ] >= lnz)
        end
    end
end)

TEST_CASE("amd-invalid-inputs", "[ordering_check]", function()
    need()
    local function order(n, Ap, Ai, P)
        local info = vecNew(A.AMD_INFO, 0)
        local status = A.amd_order(n, Ap, Ai, P, nil, info)
        CHECK(info[A.AMD_STATUS] == status)
        return status
    end
    -- a valid 3x3 for reference
    CHECK(order(3, vec(0, 2, 4, 6), vec(0, 1, 0, 1, 1, 2), vecNew(3, 0)) == A.AMD_OK)
    CHECK(order(3, vec(0, 2, 4, 6), vec(0, 1, 0, 1, 2, 1), vecNew(3, 0)) == A.AMD_OK_BUT_JUMBLED)
    CHECK(order(3, vec(0, 2, 4, 6), vec(0, 1, 0, 0, 1, 2), vecNew(3, 0)) == A.AMD_OK_BUT_JUMBLED)
    CHECK(order(-1, vec(0), vec(), vec()) == A.AMD_INVALID)
    CHECK(order(3, nil, vec(0), vecNew(3, 0)) == A.AMD_INVALID)
    CHECK(order(3, vec(0, 1, 1, 1), nil, vecNew(3, 0)) == A.AMD_INVALID)
    CHECK(order(3, vec(0, 1, 1, 1), vec(0), nil) == A.AMD_INVALID)
    CHECK(order(3, vec(1, 2, 3, 4), vec(0, 1, 2, 0), vecNew(3, 0)) == A.AMD_INVALID) -- Ap[0] ~= 0
    CHECK(order(3, vec(0, 2, 1, 3), vec(0, 1, 2), vecNew(3, 0)) == A.AMD_INVALID) -- Ap decreasing
    CHECK(order(3, vec(0, 1, 2, -1), vec(0, 1), vecNew(3, 0)) == A.AMD_INVALID) -- nz < 0
    CHECK(order(3, vec(0, 1, 2, 3), vec(0, 3, 2), vecNew(3, 0)) == A.AMD_INVALID) -- row index too big
    CHECK(order(3, vec(0, 1, 2, 3), vec(0, -1, 2), vecNew(3, 0)) == A.AMD_INVALID) -- negative row index
    CHECK(A.amd_valid(2, 3, vec(0, 1, 2, 3), vec(0, 1, 1)) == A.AMD_OK)
    CHECK(A.amd_valid(2, 3, vec(0, 1, 2, 3), vec(0, 1, 2)) == A.AMD_INVALID)
    CHECK(A.amd_valid(-1, 3, vec(0, 0, 0, 0), vec()) == A.AMD_INVALID)
end)

-- ---------------------------------------------------------------------------------------------
-- RCM
-- ---------------------------------------------------------------------------------------------

local function runRcm(pattern)
    local n = pattern.n
    local Ap, Ai = toCsc(pattern, false)
    local perm = vecNew(n, -7)
    local status = R.genrcm(n, Ap[n], Ap, Ai, perm)
    REQUIRE(status == 0, "genrcm status " .. tostring(status))
    REQUIRE(isPermutation(perm, n), "not a permutation")
    -- RCM orders by connected components: each component takes a contiguous range
    return perm
end

-- Bandwidths scipy.sparse.csgraph.reverse_cuthill_mckee (scipy 1.18.1, tests/.venv) achieves on
-- the patterns below. Made by running this file with ORDERING_DUMP=<file> (it writes each
-- pattern as "name n Ap... Ai...") and then, in tests/.venv's Python:
--
--   for line in open(dump):
--       parts = line.split(); name, n = parts[0], int(parts[1]); nums = list(map(int, parts[2:]))
--       m = csc_matrix((np.ones(len(nums) - n - 1), nums[n + 1:], nums[:n + 1]), shape=(n, n))
--       perm = reverse_cuthill_mckee(m, symmetric_mode=True)
--       pinv = np.empty(n, dtype=int); pinv[perm] = np.arange(n); coo = m.tocoo()
--       print(name, int(np.max(np.abs(pinv[coo.row] - pinv[coo.col]))))
--
-- The port's genrcm (sparsepak's, with a pseudo-peripheral root) gives 10, 7, 20, 16, 45, 80,
-- 15 on them; scipy starts from a node of minimum degree, so the two differ a little.
local SCIPY_BANDWIDTH = {
    grid_10x10 = 10, grid_30x7 = 8, grid_20x20 = 20, random_50 = 18, random_120 = 51,
    random_300 = 83, blocks = 14,
}

local function rcmPatterns()
    local random = H.HighsRandom.new(17)
    return {
        { "grid_10x10", gridPattern(10, 10) },
        { "grid_30x7", gridPattern(30, 7) },
        { "grid_20x20", gridPattern(20, 20) },
        { "random_50", randomPattern(random, 50, 0.06) },
        { "random_120", randomPattern(random, 120, 0.025) },
        { "random_300", randomPattern(random, 300, 0.008) },
        { "blocks", blockDiagonalPattern(random, { 12, 1, 30, 3, 20 }, 0.15) },
    }
end

TEST_CASE("rcm-grid-and-scipy", "[ordering_check]", function()
    need()
    local dump = rawget(_G, "os") and os.getenv("ORDERING_DUMP")
    local file = dump and io.open(dump, "w")
    for _, entry in ipairs(rcmPatterns()) do
        local name, pattern = entry[1], entry[2]
        local perm = runRcm(pattern)
        local band = bandwidth(pattern, perm)
        local natural = bandwidth(pattern, naturalOrder(pattern.n))
        if name:find("^grid") then
            CHECK(band <= natural, ("%s: rcm bandwidth %d, natural %d"):format(name, band, natural))
        end
        local scipy = SCIPY_BANDWIDTH[name]
        CHECK(scipy ~= nil, name .. ": no scipy number")
        if scipy then
            CHECK(band <= floor(1.25 * scipy) + 1, ("%s: rcm bandwidth %d, scipy %d"):format(name, band, scipy))
        end
        if os.getenv("ORDERING_REPORT") then
            print(("    %s: n %d, bandwidth rcm %d, scipy %s, natural %d"):format(name, pattern.n, band,
                tostring(scipy), natural))
        end
        if file then
            local Ap, Ai = toCsc(pattern, false)
            local parts = { name, tostring(pattern.n) }
            for k = 0, pattern.n do parts[#parts + 1] = tostring(Ap[k]) end
            for k = 0, Ai.n - 1 do parts[#parts + 1] = tostring(Ai[k]) end
            file:write(table.concat(parts, " "), "\n")
        end
    end
    if file then file:close() end
end)

TEST_CASE("rcm-components-and-small", "[ordering_check]", function()
    need()
    -- n = 0 and n = 1
    CHECK(R.genrcm(0, 0, vec(0), vec(), vec()) == 0)
    local perm = vecNew(1, -1)
    CHECK(R.genrcm(1, 0, vec(0, 0), vec(), perm) == 0)
    CHECK(perm[0] == 0)
    -- a path given in a scrambled numbering is ordered as a path: bandwidth 1
    local random = H.HighsRandom.new(2)
    local order = {}
    for k = 0, 39 do order[k] = k end
    random:shuffle(order, 40)
    local path = newPattern(40)
    for k = 0, 38 do link(path, order[k], order[k + 1]) end
    CHECK(bandwidth(path, runRcm(path)) == 1)
    -- several components and isolated nodes: each component is contiguous in the order
    local pattern = newPattern(30)
    for k = 0, 8 do link(pattern, 3 * k, 3 * k + 3) end    -- 0, 3, ..., 27
    for k = 0, 8 do link(pattern, 3 * k + 1, 3 * k + 4) end -- 1, 4, ..., 28
    -- 2, 5, ... are isolated
    perm = runRcm(pattern)
    local Pinv = {}
    for k = 0, 29 do Pinv[perm[k]] = k end
    local function range(first)
        local lo, hi = math.huge, -math.huge
        for k = first, 29, 3 do lo, hi = min(lo, Pinv[k]), max(hi, Pinv[k]) end
        return lo, hi
    end
    local lo0, hi0 = range(0)
    local lo1, hi1 = range(1)
    CHECK(hi0 - lo0 == 9 and hi1 - lo1 == 9)
    CHECK(bandwidth(pattern, perm) == 1)
    -- random patterns of several sizes: permutations, bandwidth no worse than a random order's
    for _, spec in ipairs({ { 2, 1 }, { 7, 0.3 }, { 64, 0.05 }, { 200, 0.01 } }) do
        local p = randomPattern(random, spec[1], spec[2])
        local rcmBand = bandwidth(p, runRcm(p))
        CHECK(rcmBand <= max(1, bandwidth(p, naturalOrder(p.n))))
    end
end)

-- ---------------------------------------------------------------------------------------------
-- BLAS, against plain loops. Matrices are column-major arrays a[off + i + j * ld] (row-major:
-- a[off + i * ld + j]); vectors x[off + k * inc] for inc > 0 and x[off + (n - 1 - k) * |inc|]
-- for inc < 0, as BLAS defines them.
-- ---------------------------------------------------------------------------------------------

local function randomArray(random, size)
    local a = vecNew(size, 0)
    for k = 0, size - 1 do a[k] = random:real(-1, 1) end
    return a
end

local function vindex(off, k, n, inc)
    if inc > 0 then return off + k * inc end
    return off + (n - 1 - k) * (-inc)
end

local function mindex(order, off, i, j, ld)
    if order == "C" then return off + i + j * ld end
    return off + i * ld + j
end

local function close(a, b, scale)
    return abs(a - b) <= 1e-12 * (scale or 1) * max(1, abs(a), abs(b))
end

local function sameArray(a, b, scale)
    if a.n ~= b.n then return false end
    for k = 0, a.n - 1 do
        local x, y = a[k], b[k]
        local bothNaN = LibILP.highs.isnan(x) and LibILP.highs.isnan(y)
        if not (x == y or bothNaN or close(x, y, scale)) then return false, k, x, y end
    end
    return true
end

local function ORDER(o) return o == "C" and B.CblasColMajor or B.CblasRowMajor end
local function TRANS(t) return t == "N" and B.CblasNoTrans or B.CblasTrans end
local function UPLO(u) return u == "U" and B.CblasUpper or B.CblasLower end
local function DIAG(d) return d == "N" and B.CblasNonUnit or B.CblasUnit end
local function SIDE(s) return s == "L" and B.CblasLeft or B.CblasRight end

TEST_CASE("blas-constants", "[ordering_check]", function()
    need()
    CHECK(B.CblasRowMajor == 101 and B.CblasColMajor == 102)
    CHECK(B.CblasNoTrans == 111 and B.CblasTrans == 112 and B.CblasConjTrans == 113)
    CHECK(B.CblasUpper == 121 and B.CblasLower == 122)
    CHECK(B.CblasNonUnit == 131 and B.CblasUnit == 132)
    CHECK(B.CblasLeft == 141 and B.CblasRight == 142)
    CHECK(B.highs_openblas_set_num_threads(1) == -1)
    CHECK(B.highs_openblas_set_num_threads(0) == -1)
end)

TEST_CASE("blas-level1", "[ordering_check]", function()
    need()
    local random = H.HighsRandom.new(41)
    for _, n in ipairs({ 0, 1, 5, 17 }) do
        for _, incs in ipairs({ { 1, 1 }, { 3, 1 }, { 1, 4 }, { 2, 5 }, { -1, 1 }, { 2, -3 }, { -2, -1 } }) do
            local incx, incy = incs[1], incs[2]
            local offx, offy = 3, 2
            local size = 4 + 6 * max(n, 1)
            for _, alpha in ipairs({ 0, 1, -0.75 }) do
                local x, y = randomArray(random, size), randomArray(random, size)
                -- daxpy: y += alpha x
                local yy = H.vecCopy(y)
                for k = 0, n - 1 do
                    local iy = vindex(offy, k, n, incy)
                    yy[iy] = yy[iy] + alpha * x[vindex(offx, k, n, incx)]
                end
                local x0 = H.vecCopy(x)
                B.cblas_daxpy(n, alpha, x, offx, incx, y, offy, incy)
                CHECK(sameArray(y, yy), ("daxpy n %d inc %d %d alpha %g"):format(n, incx, incy, alpha))
                CHECK(H.vecEqual(x, x0))
                -- dscal: x *= alpha (nothing for incx <= 0, as in the reference BLAS)
                local xx = H.vecCopy(x)
                if incx > 0 then
                    for k = 0, n - 1 do xx[offx + k * incx] = alpha * xx[offx + k * incx] end
                end
                B.cblas_dscal(n, alpha, x, offx, incx)
                CHECK(sameArray(x, xx), ("dscal n %d inc %d alpha %g"):format(n, incx, alpha))
            end
            -- dcopy: y = x
            local x, y = randomArray(random, size), randomArray(random, size)
            local yy = H.vecCopy(y)
            for k = 0, n - 1 do yy[vindex(offy, k, n, incy)] = x[vindex(offx, k, n, incx)] end
            B.cblas_dcopy(n, x, offx, incx, y, offy, incy)
            CHECK(H.vecEqual(y, yy), ("dcopy n %d inc %d %d"):format(n, incx, incy))
            -- dswap
            x, y = randomArray(random, size), randomArray(random, size)
            local xx = H.vecCopy(x)
            yy = H.vecCopy(y)
            for k = 0, n - 1 do
                local ix, iy = vindex(offx, k, n, incx), vindex(offy, k, n, incy)
                xx[ix], yy[iy] = y[iy], x[ix]
            end
            B.cblas_dswap(n, x, offx, incx, y, offy, incy)
            CHECK(H.vecEqual(x, xx) and H.vecEqual(y, yy), ("dswap n %d inc %d %d"):format(n, incx, incy))
        end
    end
    -- within one array, as Swaps.cpp does (rows and columns of the same matrix); and offset nil
    local a = vec(1, 2, 3, 4, 5, 6)
    B.cblas_dswap(2, a, 0, 1, a, 3, 1)
    CHECK(H.vecEqual(a, vec(4, 5, 3, 1, 2, 6)))
    B.cblas_dscal(3, 2, a, nil, 2)
    CHECK(H.vecEqual(a, vec(8, 5, 6, 1, 4, 6)))
end)

TEST_CASE("blas-dgemv-dger", "[ordering_check]", function()
    need()
    local random = H.HighsRandom.new(43)
    for _, order in ipairs({ "C", "R" }) do
        for _, trans in ipairs({ "N", "T" }) do
            for _, dims in ipairs({ { 0, 3 }, { 3, 0 }, { 1, 1 }, { 4, 7 }, { 9, 2 } }) do
                for _, scal in ipairs({ { 1, 0 }, { -1, 1 }, { 0.5, -2 }, { 0, 1 }, { 0, 0.3 } }) do
                    for _, incs in ipairs({ { 1, 1 }, { 2, -1 } }) do
                        local m, n = dims[1], dims[2]
                        local alpha, beta = scal[1], scal[2]
                        local incx, incy = incs[1], incs[2]
                        local ld = (order == "C" and max(m, 1) or max(n, 1)) + 2
                        local offa, offx, offy = 5, 1, 3
                        local a = randomArray(random, offa + ld * (max(m, n) + 1))
                        local lenx = (trans == "N") and n or m
                        local leny = (trans == "N") and m or n
                        local x = randomArray(random, offx + 3 * (lenx + 1))
                        local y = randomArray(random, offy + 3 * (leny + 1))
                        if beta == 0 then
                            for k = 0, leny - 1 do y[vindex(offy, k, leny, incy)] = 0 / 0 end
                        end
                        local yy = H.vecCopy(y)
                        if m > 0 and n > 0 and not (alpha == 0 and beta == 1) then
                            for k = 0, leny - 1 do
                                local sum = 0
                                for l = 0, lenx - 1 do
                                    local aij = (trans == "N") and a[mindex(order, offa, k, l, ld)] or
                                        a[mindex(order, offa, l, k, ld)]
                                    sum = sum + aij * x[vindex(offx, l, lenx, incx)]
                                end
                                local iy = vindex(offy, k, leny, incy)
                                yy[iy] = (beta == 0 and 0 or beta * yy[iy]) + alpha * sum
                            end
                        end
                        B.cblas_dgemv(ORDER(order), TRANS(trans), m, n, alpha, a, offa, ld, x, offx, incx, beta,
                            y, offy, incy)
                        CHECK(sameArray(y, yy, 10),
                            ("dgemv %s %s %dx%d alpha %g beta %g inc %d %d"):format(order, trans, m, n, alpha,
                                beta, incx, incy))
                    end
                end
            end
        end
        -- dger: A += alpha x y'
        for _, dims in ipairs({ { 0, 2 }, { 1, 1 }, { 5, 3 }, { 2, 6 } }) do
            for _, alpha in ipairs({ -1, 0, 0.25 }) do
                for _, incs in ipairs({ { 1, 1 }, { 3, 2 }, { -1, 1 }, { 1, -2 } }) do
                    local m, n = dims[1], dims[2]
                    local incx, incy = incs[1], incs[2]
                    local ld = (order == "C" and max(m, 1) or max(n, 1)) + 1
                    local offa = 2
                    local a = randomArray(random, offa + ld * (max(m, n) + 1))
                    local x = randomArray(random, 3 * (m + 1) + 1)
                    local y = randomArray(random, 3 * (n + 1) + 1)
                    local aa = H.vecCopy(a)
                    for j = 0, n - 1 do
                        for i = 0, m - 1 do
                            local ia = mindex(order, offa, i, j, ld)
                            aa[ia] = aa[ia] + alpha * x[vindex(1, i, m, incx)] * y[vindex(0, j, n, incy)]
                        end
                    end
                    B.cblas_dger(ORDER(order), m, n, alpha, x, 1, incx, y, 0, incy, a, offa, ld)
                    CHECK(sameArray(a, aa), ("dger %s %dx%d alpha %g"):format(order, m, n, alpha))
                end
            end
        end
    end
end)

-- The triangle of a (n x n, at off with leading dimension ld) as a full matrix t[i][j] (one-
-- based tables), with the unit diagonal if asked.
local function triangle(order, uplo, diag, n, a, off, ld)
    local t = {}
    for i = 0, n - 1 do
        t[i] = {}
        for j = 0, n - 1 do
            local inside
            if uplo == "U" then inside = i <= j else inside = i >= j end
            local value = inside and a[mindex(order, off, i, j, ld)] or 0
            if i == j and diag == "U" then value = 1 end
            t[i][j] = value
        end
    end
    return t
end

-- A well-conditioned triangle: a strong diagonal.
local function randomTriangular(random, size, order, n, off, ld)
    local a = randomArray(random, size)
    for i = 0, n - 1 do
        local k = mindex(order, off, i, i, ld)
        a[k] = (a[k] >= 0 and 1 or -1) * (2 + abs(a[k]))
    end
    return a
end

-- x := op(t) * x with a plain loop, then checks that solving gives back the start.
TEST_CASE("blas-dtrsv-dtpsv", "[ordering_check]", function()
    need()
    local random = H.HighsRandom.new(47)
    for _, order in ipairs({ "C", "R" }) do
        for _, uplo in ipairs({ "U", "L" }) do
            for _, trans in ipairs({ "N", "T" }) do
                for _, diag in ipairs({ "N", "U" }) do
                    for _, n in ipairs({ 0, 1, 2, 6, 13 }) do
                        for _, incx in ipairs({ 1, 2, -1 }) do
                            local ld, offa, offx = n + 3, 4, 2
                            local a = randomTriangular(random, offa + ld * (n + 1), order, n, offa, ld)
                            local t = triangle(order, uplo, diag, n, a, offa, ld)
                            local solution = {}
                            for k = 0, n - 1 do solution[k] = random:real(-1, 1) end
                            local x = randomArray(random, offx + 2 * (n + 1))
                            local xx = H.vecCopy(x)
                            for i = 0, n - 1 do
                                local sum = 0
                                for j = 0, n - 1 do
                                    sum = sum + ((trans == "N") and t[i][j] or t[j][i]) * solution[j]
                                end
                                x[vindex(offx, i, n, incx)] = sum
                                xx[vindex(offx, i, n, incx)] = solution[i]
                            end
                            -- the packed form: the triangle by columns (column-major) or rows
                            local ap, offp = vec(0, 0), 2
                            for jj = 0, n - 1 do
                                if order == "C" then
                                    local i0, i1 = (uplo == "U") and 0 or jj, (uplo == "U") and jj or n - 1
                                    for i = i0, i1 do H.vecPush(ap, a[mindex(order, offa, i, jj, ld)]) end
                                else
                                    local j0, j1 = (uplo == "U") and jj or 0, (uplo == "U") and n - 1 or jj
                                    for j = j0, j1 do H.vecPush(ap, a[mindex(order, offa, jj, j, ld)]) end
                                end
                            end
                            local xp = H.vecCopy(x)
                            local a0 = H.vecCopy(a)
                            B.cblas_dtrsv(ORDER(order), UPLO(uplo), TRANS(trans), DIAG(diag), n, a, offa, ld, x,
                                offx, incx)
                            CHECK(sameArray(x, xx, 100),
                                ("dtrsv %s %s %s %s n %d inc %d"):format(order, uplo, trans, diag, n, incx))
                            CHECK(H.vecEqual(a, a0))
                            B.cblas_dtpsv(ORDER(order), UPLO(uplo), TRANS(trans), DIAG(diag), n, ap, offp, xp,
                                offx, incx)
                            CHECK(sameArray(xp, xx, 100),
                                ("dtpsv %s %s %s %s n %d inc %d"):format(order, uplo, trans, diag, n, incx))
                        end
                    end
                end
            end
        end
    end
end)

TEST_CASE("blas-dgemm-dsyrk", "[ordering_check]", function()
    need()
    local random = H.HighsRandom.new(53)
    local function op(order, trans, a, off, ld, i, j)
        if trans == "N" then return a[mindex(order, off, i, j, ld)] end
        return a[mindex(order, off, j, i, ld)]
    end
    for _, order in ipairs({ "C", "R" }) do
        for _, ta in ipairs({ "N", "T" }) do
            for _, tb in ipairs({ "N", "T" }) do
                for _, dims in ipairs({ { 0, 2, 2 }, { 2, 0, 3 }, { 3, 2, 0 }, { 1, 1, 1 }, { 4, 5, 3 }, { 7, 3, 6 } }) do
                    for _, scal in ipairs({ { -1, 1 }, { 1, 0 }, { 0.5, -0.5 }, { 0, 0 }, { 0, 2 } }) do
                        local m, n, k = dims[1], dims[2], dims[3]
                        local alpha, beta = scal[1], scal[2]
                        -- shapes of the stored A (m x k or k x m) and B (k x n or n x k)
                        local ra, ca = (ta == "N") and m or k, (ta == "N") and k or m
                        local rb, cb = (tb == "N") and k or n, (tb == "N") and n or k
                        local lda = ((order == "C") and max(ra, 1) or max(ca, 1)) + 1
                        local ldb = ((order == "C") and max(rb, 1) or max(cb, 1)) + 2
                        local ldc = ((order == "C") and max(m, 1) or max(n, 1)) + 3
                        local offa, offb, offc = 1, 2, 3
                        local a = randomArray(random, offa + lda * (max(ra, ca) + 1))
                        local b = randomArray(random, offb + ldb * (max(rb, cb) + 1))
                        local c = randomArray(random, offc + ldc * (max(m, n) + 1))
                        if beta == 0 then
                            for i = 0, m - 1 do
                                for j = 0, n - 1 do c[mindex(order, offc, i, j, ldc)] = 0 / 0 end
                            end
                        end
                        local cc = H.vecCopy(c)
                        if m > 0 and n > 0 and not ((alpha == 0 or k == 0) and beta == 1) then
                            for i = 0, m - 1 do
                                for j = 0, n - 1 do
                                    local sum = 0
                                    for l = 0, k - 1 do
                                        sum = sum + op(order, ta, a, offa, lda, i, l) * op(order, tb, b, offb, ldb, l, j)
                                    end
                                    local ic = mindex(order, offc, i, j, ldc)
                                    cc[ic] = (beta == 0 and 0 or beta * cc[ic]) + alpha * sum
                                end
                            end
                        end
                        B.cblas_dgemm(ORDER(order), TRANS(ta), TRANS(tb), m, n, k, alpha, a, offa, lda, b, offb, ldb,
                            beta, c, offc, ldc)
                        CHECK(sameArray(c, cc, 10),
                            ("dgemm %s %s %s %dx%dx%d alpha %g beta %g"):format(order, ta, tb, m, n, k, alpha, beta))
                    end
                end
            end
        end
        -- dsyrk: C := alpha op(A) op(A)' + beta C, only the triangle uplo of C
        for _, uplo in ipairs({ "U", "L" }) do
            for _, trans in ipairs({ "N", "T" }) do
                for _, dims in ipairs({ { 0, 2 }, { 3, 0 }, { 1, 1 }, { 5, 3 }, { 4, 8 } }) do
                    for _, scal in ipairs({ { -1, 1 }, { 1, 0 }, { 0.5, 2 }, { 0, 0.5 } }) do
                        local n, k = dims[1], dims[2]
                        local alpha, beta = scal[1], scal[2]
                        local ra, ca = (trans == "N") and n or k, (trans == "N") and k or n
                        local lda = ((order == "C") and max(ra, 1) or max(ca, 1)) + 1
                        local ldc = max(n, 1) + 2
                        local offa, offc = 3, 1
                        local a = randomArray(random, offa + lda * (max(ra, ca) + 1))
                        local c = randomArray(random, offc + ldc * (n + 1))
                        local cc = H.vecCopy(c)
                        if n > 0 and not ((alpha == 0 or k == 0) and beta == 1) then
                            for i = 0, n - 1 do
                                for j = 0, n - 1 do
                                    if (uplo == "U" and i <= j) or (uplo == "L" and i >= j) then
                                        local sum = 0
                                        for l = 0, k - 1 do
                                            sum = sum + op(order, trans, a, offa, lda, i, l) * op(order, trans, a, offa, lda, j, l)
                                        end
                                        local ic = mindex(order, offc, i, j, ldc)
                                        cc[ic] = (beta == 0 and 0 or beta * cc[ic]) + alpha * sum
                                    end
                                end
                            end
                        end
                        B.cblas_dsyrk(ORDER(order), UPLO(uplo), TRANS(trans), n, k, alpha, a, offa, lda, beta, c, offc,
                            ldc)
                        CHECK(sameArray(c, cc, 10),
                            ("dsyrk %s %s %s n %d k %d alpha %g beta %g"):format(order, uplo, trans, n, k, alpha, beta))
                    end
                end
            end
        end
    end
end)

TEST_CASE("blas-dtrsm", "[ordering_check]", function()
    need()
    local random = H.HighsRandom.new(59)
    for _, order in ipairs({ "C", "R" }) do
        for _, side in ipairs({ "L", "R" }) do
            for _, uplo in ipairs({ "U", "L" }) do
                for _, trans in ipairs({ "N", "T" }) do
                    for _, diag in ipairs({ "N", "U" }) do
                        for _, dims in ipairs({ { 0, 3 }, { 3, 0 }, { 1, 1 }, { 4, 6 }, { 7, 2 } }) do
                            for _, alpha in ipairs({ 1, -0.5, 0 }) do
                                local m, n = dims[1], dims[2]
                                local na = (side == "L") and m or n
                                local lda, ldb = na + 2, ((order == "C") and max(m, 1) or max(n, 1)) + 1
                                local offa, offb = 2, 3
                                local a = randomTriangular(random, offa + lda * (na + 1), order, na, offa, lda)
                                local t = triangle(order, uplo, diag, na, a, offa, lda)
                                -- choose X, set B = op(T) X / alpha (or X op(T) / alpha); then
                                -- the solve must give X. With alpha 0, B becomes 0.
                                local X = {}
                                for i = 0, m - 1 do
                                    X[i] = {}
                                    for j = 0, n - 1 do X[i][j] = random:real(-1, 1) end
                                end
                                local b = randomArray(random, offb + ldb * (max(m, n) + 1))
                                local bb = H.vecCopy(b)
                                for i = 0, m - 1 do
                                    for j = 0, n - 1 do
                                        local sum = 0
                                        if side == "L" then
                                            for l = 0, m - 1 do
                                                sum = sum + ((trans == "N") and t[i][l] or t[l][i]) * X[l][j]
                                            end
                                        else
                                            for l = 0, n - 1 do
                                                sum = sum + X[i][l] * ((trans == "N") and t[l][j] or t[j][l])
                                            end
                                        end
                                        local ib = mindex(order, offb, i, j, ldb)
                                        if alpha == 0 then
                                            b[ib] = sum
                                            bb[ib] = 0
                                        else
                                            b[ib] = sum / alpha
                                            bb[ib] = X[i][j]
                                        end
                                    end
                                end
                                B.cblas_dtrsm(ORDER(order), SIDE(side), UPLO(uplo), TRANS(trans), DIAG(diag), m, n,
                                    alpha, a, offa, lda, b, offb, ldb)
                                CHECK(sameArray(b, bb, 100),
                                    ("dtrsm %s %s %s %s %s %dx%d alpha %g"):format(order, side, uplo, trans, diag, m,
                                        n, alpha))
                            end
                        end
                    end
                end
            end
        end
    end
end)

TEST_CASE("blas-hipo-kernels", "[ordering_check]", function()
    need()
    -- The calls of HiPO's dense factorisation (DenseFactKernel.cpp, DenseFactHybrid.cpp,
    -- HybridSolveHandler.cpp, Swaps.cpp), column-major, on a symmetric positive definite
    -- matrix: an unblocked LDL' by dcopy/dscal/dger on rows, then the solves by dtrsv/dgemv,
    -- against the dense solution.
    local random = H.HighsRandom.new(61)
    local n, lda = 9, 11
    local Afull = vecNew(lda * n, 0)
    local M = {}
    for i = 0, n - 1 do
        M[i] = {}
        for j = 0, n - 1 do M[i][j] = random:real(-1, 1) end
    end
    for i = 0, n - 1 do
        for j = 0, n - 1 do
            local sum = (i == j) and n or 0
            for l = 0, n - 1 do sum = sum + M[i][l] * M[j][l] end
            Afull[i + j * lda] = sum
        end
    end
    local A0 = H.vecCopy(Afull)
    -- right-looking LDL' on the upper triangle, row j scaled, as DenseFactKernel does with 1x1
    -- pivots: A = U' D U with U unit upper triangular (stored in the strict upper triangle).
    local a = Afull
    local temp = vecNew(n, 0)
    for j = 0, n - 1 do
        local Ajj = a[j + j * lda]
        local Mr = n - j - 1
        if Mr > 0 then
            B.cblas_dcopy(Mr, a, j + (j + 1) * lda, lda, temp, 0, 1)
            B.cblas_dscal(Mr, 1.0 / Ajj, a, j + (j + 1) * lda, lda)
            B.cblas_dger(B.CblasColMajor, Mr, Mr, -1.0, temp, 0, 1, a, j + (j + 1) * lda, lda, a,
                j + 1 + (j + 1) * lda, lda)
        end
    end
    -- U' D U = A0
    for i = 0, n - 1 do
        for j = i, n - 1 do
            local sum = 0
            for l = 0, min(i, j) do
                local uli = (l == i) and 1 or a[l + i * lda]
                local ulj = (l == j) and 1 or a[l + j * lda]
                sum = sum + uli * a[l + l * lda] * ulj
            end
            CHECK(close(sum, A0[i + j * lda], 1e3), ("LDL' (%d,%d)"):format(i, j))
        end
    end
    -- solve A x = rhs: U' y = rhs (dtrsv U T U), D z = y, U x = z (dtrsv U N U)
    local x = vecNew(n + 2, 0)
    local rhs = {}
    for i = 0, n - 1 do
        rhs[i] = random:real(-1, 1)
        x[i + 2] = rhs[i]
    end
    B.cblas_dtrsv(B.CblasColMajor, B.CblasUpper, B.CblasTrans, B.CblasUnit, n, a, 0, lda, x, 2, 1)
    for i = 0, n - 1 do x[i + 2] = x[i + 2] / a[i + i * lda] end
    B.cblas_dtrsv(B.CblasColMajor, B.CblasUpper, B.CblasNoTrans, B.CblasUnit, n, a, 0, lda, x, 2, 1)
    -- residual by dgemv: r = A0 x - rhs
    local r = vecNew(n, 0)
    for i = 0, n - 1 do r[i] = -rhs[i] end
    B.cblas_dgemv(B.CblasColMajor, B.CblasNoTrans, n, n, 1.0, A0, 0, lda, x, 2, 1, 1.0, r, 0, 1)
    local worst = 0
    for i = 0, n - 1 do worst = max(worst, abs(r[i])) end
    CHECK(worst < 1e-12, "residual " .. worst)
    -- dtrsm L U T U then dgemm T N as in DenseFactHybrid (D jb x jb, R jb x M, Q col x row)
    local jb, Mc = 4, 5
    local D = randomTriangular(random, jb * jb, "C", jb, 0, jb)
    local Rm = randomArray(random, jb * Mc)
    local R0 = H.vecCopy(Rm)
    B.cblas_dtrsm(B.CblasColMajor, B.CblasLeft, B.CblasUpper, B.CblasTrans, B.CblasUnit, jb, Mc, 1.0, D, 0, jb, Rm, 0, jb)
    -- U' Rm = R0
    for i = 0, jb - 1 do
        for j = 0, Mc - 1 do
            local sum = 0
            for l = 0, i do sum = sum + ((l == i) and 1 or D[l + i * jb]) * Rm[l + j * jb] end
            CHECK(close(sum, R0[i + j * jb], 100))
        end
    end
    local Q = vecNew(Mc * Mc, 0)
    B.cblas_dgemm(B.CblasColMajor, B.CblasTrans, B.CblasNoTrans, Mc, Mc, jb, -1.0, Rm, 0, jb, R0, 0, jb, 0.0, Q, 0, Mc)
    for i = 0, Mc - 1 do
        for j = 0, Mc - 1 do
            local sum = 0
            for l = 0, jb - 1 do sum = sum + Rm[l + i * jb] * R0[l + j * jb] end
            CHECK(close(Q[i + j * Mc], -sum))
        end
    end
end)

if rawget(_G, "os") and os.getenv("ORDERING_REPORT") then
    TEST_CASE("amd-report", "[ordering_check]", function()
        print(("    worst relative excess of AMD's lnz over the true fill: %.4f"):format(worstLnz))
    end)
end
