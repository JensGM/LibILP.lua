-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: scaffolding for METIS (src/extern/metis/), the nested dissection ordering
-- that HiPO uses. HiGHS's tests reach METIS only through HiPO (TestHipo.lua, and the LP cases
-- run with solver=hipo); until those run and pass, these checks stand in for them. This file
-- goes when the HiPO tests pass.
--
-- METIS_NodeND is run on graphs of several kinds and sizes: 2D and 3D grids, random sparse
-- graphs, a path, a star, a complete graph, a disconnected graph, a graph with one vertex, an
-- edgeless graph, graphs whose vertices come in identical groups (compression), and with the
-- options that select the other code paths. On each:
--
--   * perm and iperm are permutations of 0 .. n-1 and inverse to each other;
--   * the run is repeatable: the same input gives the same output (METIS seeds its own
--     generator, 4321 by default, as in the C code);
--   * on the grids, the number of nonzeros of the Cholesky factor in that order (a symbolic
--     factorisation done here, plainly, along the elimination tree) is well below the natural
--     ordering's, and within a factor FILL_FACTOR of geometric nested dissection, computed
--     here too (see "The bound" below).
--
-- Also: the status codes for invalid options, and METIS_SetDefaultOptions.
--
-- The bound. George's nested dissection of a k x k grid (cut by a grid line through the middle,
-- recursively, separators ordered last) gives nnz(L) = 31/4 n log2 k + O(n), the best order
-- of growth there is for 2D grids; by planes for a k x k x k grid it gives O(n^(4/3)), also the
-- best possible. METIS finds its separators by multilevel bisection rather than geometry, and
-- orders the leaves by minimum degree, which on grids is about as good: published comparisons
-- put METIS's fill on regular grids at or somewhat below geometric dissection. The tests
-- compute the geometric dissection on the same grid and require METIS's fill to be at most
-- FILL_FACTOR = 1.5 times it, and at most NATURAL_SHARE of the natural (row by row) ordering's.
-- Set METIS_REPORT to print the fill numbers.
local H = dofile("tests/load.lua")()

local FILES = {
    "extern/metis/metis",
    "extern/metis/GKlib/GKlib", "extern/metis/GKlib/memory", "extern/metis/GKlib/error",
    "extern/metis/GKlib/random", "extern/metis/GKlib/mcore",
    "extern/metis/libmetis/metislib", "extern/metis/libmetis/gklib", "extern/metis/libmetis/sort",
    "extern/metis/libmetis/wspace", "extern/metis/libmetis/options", "extern/metis/libmetis/auxapi",
    "extern/metis/libmetis/graph", "extern/metis/libmetis/util", "extern/metis/libmetis/mcutil",
    "extern/metis/libmetis/bucketsort", "extern/metis/libmetis/coarsen",
    "extern/metis/libmetis/compress", "extern/metis/libmetis/contig", "extern/metis/libmetis/refine",
    "extern/metis/libmetis/balance", "extern/metis/libmetis/fm", "extern/metis/libmetis/initpart",
    "extern/metis/libmetis/separator", "extern/metis/libmetis/sfm", "extern/metis/libmetis/srefine",
    "extern/metis/libmetis/mmd", "extern/metis/libmetis/ometis",
}
local loaded, loadProblem = pcall(dofile("tests/load.lua"), unpack(FILES))

local vec, vecNew = H.vec, H.vecNew
local floor = math.floor

local REPORT = os.getenv("METIS_REPORT")
local FILL_FACTOR = 1.5
local NATURAL_SHARE = 0.75

local M -- H.metis, once loaded
local function need()
    REQUIRE(loaded, "METIS does not load: " .. tostring(loadProblem))
    M = H.metis
    REQUIRE(M ~= nil, "H.metis is not set")
    REQUIRE(type(M.METIS_NodeND) == "function", "H.metis.METIS_NodeND is not there")
end

-- ---------------------------------------------------------------------------------------------
-- Graphs: n, xadj, adjncy (H.vec, zero-based, symmetric, no self-loops), from edge lists
-- ---------------------------------------------------------------------------------------------

-- adj[i] is a Lua list (1-based) of neighbours; duplicates are removed, order kept.
local function fromAdj(n, adj)
    local xadj, adjncy = vecNew(n + 1, 0), vec()
    for i = 0, n - 1 do
        local seen = {}
        for _, j in ipairs(adj[i]) do
            if j ~= i and not seen[j] then
                seen[j] = true
                adjncy[adjncy.n] = j
                adjncy.n = adjncy.n + 1
            end
        end
        xadj[i + 1] = adjncy.n
    end
    return n, xadj, adjncy
end

local function emptyAdj(n)
    local adj = {}
    for i = 0, n - 1 do adj[i] = {} end
    return adj
end

local function addEdge(adj, i, j)
    adj[i][#adj[i] + 1] = j
    adj[j][#adj[j] + 1] = i
end

local function grid2d(a, b)
    local adj = emptyAdj(a * b)
    for y = 0, b - 1 do
        for x = 0, a - 1 do
            local v = y * a + x
            if x + 1 < a then addEdge(adj, v, v + 1) end
            if y + 1 < b then addEdge(adj, v, v + a) end
        end
    end
    return fromAdj(a * b, adj)
end

local function grid3d(a, b, c)
    local adj = emptyAdj(a * b * c)
    for z = 0, c - 1 do
        for y = 0, b - 1 do
            for x = 0, a - 1 do
                local v = (z * b + y) * a + x
                if x + 1 < a then addEdge(adj, v, v + 1) end
                if y + 1 < b then addEdge(adj, v, v + a) end
                if z + 1 < c then addEdge(adj, v, v + a * b) end
            end
        end
    end
    return fromAdj(a * b * c, adj)
end

local function randomGraph(seed, n, edges)
    local rng = H.HighsRandom.new(seed)
    local adj = emptyAdj(n)
    for _ = 1, edges do
        local i, j = rng:integer(n), rng:integer(n)
        if i ~= j then addEdge(adj, i, j) end
    end
    return fromAdj(n, adj)
end

local function path(n)
    local adj = emptyAdj(n)
    for i = 0, n - 2 do addEdge(adj, i, i + 1) end
    return fromAdj(n, adj)
end

local function star(n) -- vertex 0 is the hub
    local adj = emptyAdj(n)
    for i = 1, n - 1 do addEdge(adj, 0, i) end
    return fromAdj(n, adj)
end

local function complete(n)
    local adj = emptyAdj(n)
    for i = 0, n - 1 do
        for j = i + 1, n - 1 do addEdge(adj, i, j) end
    end
    return fromAdj(n, adj)
end

-- Several pieces side by side: a 12 x 12 grid, a path of 150, a random graph of 200, a
-- triangle, and 7 isolated vertices, with the vertex numbers of the pieces interleaved.
local function disconnected()
    local pieces = {}
    local function piece(n, xadj, adjncy) pieces[#pieces + 1] = { n = n, xadj = xadj, adjncy = adjncy } end
    piece(grid2d(12, 12))
    piece(path(150))
    piece(randomGraph(7, 200, 500))
    piece(complete(3))
    for _ = 1, 7 do piece(1, vec(0, 0), vec()) end
    local total = 0
    for _, p in ipairs(pieces) do total = total + p.n end
    -- vertex v of piece p goes to place(p, v): a fixed shuffle of all places
    local rng = H.HighsRandom.new(99)
    local order = {}
    for i = 0, total - 1 do order[i] = i end
    rng:shuffle(order, total)
    local adj, base = emptyAdj(total), 0
    for _, p in ipairs(pieces) do
        for v = 0, p.n - 1 do
            for k = p.xadj[v], p.xadj[v + 1] - 1 do
                local w = p.adjncy[k]
                local a, b = order[base + v], order[base + w]
                adj[a][#adj[a] + 1] = b
            end
        end
        base = base + p.n
    end
    return fromAdj(total, adj)
end

-- Every vertex of a k x k grid replaced by `twins` vertices with the same neighbours (and
-- adjacent to each other): METIS compresses them back into one.
local function twinGrid(k, twins)
    local n0, xadj0, adjncy0 = grid2d(k, k)
    local n = n0 * twins
    local adj = emptyAdj(n)
    for v = 0, n0 - 1 do
        for t = 0, twins - 1 do
            local a = v * twins + t
            for s = 0, twins - 1 do
                if s ~= t then adj[a][#adj[a] + 1] = v * twins + s end
            end
            for e = xadj0[v], xadj0[v + 1] - 1 do
                for s = 0, twins - 1 do adj[a][#adj[a] + 1] = adjncy0[e] * twins + s end
            end
        end
    end
    return fromAdj(n, adj)
end

-- ---------------------------------------------------------------------------------------------
-- Checks
-- ---------------------------------------------------------------------------------------------

local function isPermutation(p, n)
    local seen = {}
    for i = 0, n - 1 do
        local v = p[i]
        if type(v) ~= "number" or v ~= floor(v) or v < 0 or v >= n or seen[v] then return false end
        seen[v] = true
    end
    return true
end

local function inverseOk(perm, iperm, n)
    for i = 0, n - 1 do
        if perm[iperm[i]] ~= i then return false end
    end
    return true
end

-- nnz(L), diagonal included, of the Cholesky factor of a matrix with the graph's pattern in the
-- order perm (perm[new] = old, iperm[old] = new): column k of L holds the neighbours of perm[k]
-- ordered after k and the columns of its children in the elimination tree, less k itself.
local function fill(n, xadj, adjncy, perm, iperm)
    local stamp, children, struct = {}, {}, {}
    local nnz = n
    for k = 0, n - 1 do
        local list, count, parent = {}, 0, n
        stamp[k] = k
        local old = perm[k]
        for e = xadj[old], xadj[old + 1] - 1 do
            local j = iperm[adjncy[e]]
            if j > k and stamp[j] ~= k then
                stamp[j] = k
                count = count + 1
                list[count] = j
                if j < parent then parent = j end
            end
        end
        local kids = children[k]
        if kids then
            for _, c in ipairs(kids) do
                for _, j in ipairs(struct[c]) do
                    if stamp[j] ~= k then
                        stamp[j] = k
                        count = count + 1
                        list[count] = j
                        if j < parent then parent = j end
                    end
                end
                struct[c] = nil
            end
            children[k] = nil
        end
        struct[k] = list
        nnz = nnz + count
        if parent < n then
            children[parent] = children[parent] or {}
            local cp = children[parent]
            cp[#cp + 1] = k
        end
    end
    return nnz
end

local function identity(n)
    local p = vecNew(n, 0)
    for i = 0, n - 1 do p[i] = i end
    return p
end

-- Geometric nested dissection of an a x b x c grid (c = 1 for 2D): cut the longest side
-- through its middle, order the two halves, then the cut; blocks of at most 2 in every
-- direction in natural order. Returns perm (perm[new] = old) and iperm.
local function geometricND(a, b, c)
    local n = a * b * c
    local perm, iperm, next = vecNew(n, 0), vecNew(n, 0), 0
    local function number(x, y, z)
        local v = (z * b + y) * a + x
        perm[next] = v
        iperm[v] = next
        next = next + 1
    end
    local function block(x0, x1, y0, y1, z0, z1)
        for z = z0, z1 do for y = y0, y1 do for x = x0, x1 do number(x, y, z) end end end
    end
    local function dissect(x0, x1, y0, y1, z0, z1)
        local dx, dy, dz = x1 - x0 + 1, y1 - y0 + 1, z1 - z0 + 1
        if dx <= 0 or dy <= 0 or dz <= 0 then return end
        if dx <= 2 and dy <= 2 and dz <= 2 then return block(x0, x1, y0, y1, z0, z1) end
        if dx >= dy and dx >= dz then
            local m = x0 + floor((dx - 1) / 2)
            dissect(x0, m - 1, y0, y1, z0, z1)
            dissect(m + 1, x1, y0, y1, z0, z1)
            block(m, m, y0, y1, z0, z1)
        elseif dy >= dz then
            local m = y0 + floor((dy - 1) / 2)
            dissect(x0, x1, y0, m - 1, z0, z1)
            dissect(x0, x1, m + 1, y1, z0, z1)
            block(x0, x1, m, m, z0, z1)
        else
            local m = z0 + floor((dz - 1) / 2)
            dissect(x0, x1, y0, y1, z0, m - 1)
            dissect(x0, x1, y0, y1, m + 1, z1)
            block(x0, x1, y0, y1, m, m)
        end
    end
    dissect(0, a - 1, 0, b - 1, 0, c - 1)
    return perm, iperm
end

-- Runs METIS_NodeND; returns status, perm, iperm.
local function nodeND(n, xadj, adjncy, vwgt, options)
    local perm, iperm = vecNew(n, -1), vecNew(n, -1)
    local status = M.METIS_NodeND(n, xadj, adjncy, vwgt, options, perm, iperm)
    return status, perm, iperm
end

local function sameVec(a, b, n)
    for i = 0, n - 1 do
        if a[i] ~= b[i] then return false end
    end
    return true
end

-- The common checks: status OK, permutations, inverse, repeatable. Returns perm, iperm.
local function checkOrdering(name, n, xadj, adjncy, vwgt, options)
    local status, perm, iperm = nodeND(n, xadj, adjncy, vwgt, options)
    REQUIRE(status == M.METIS_OK, name .. ": status " .. tostring(status))
    REQUIRE(isPermutation(perm, n), name .. ": perm is not a permutation")
    REQUIRE(isPermutation(iperm, n), name .. ": iperm is not a permutation")
    CHECK(inverseOk(perm, iperm, n), name .. ": perm and iperm are not inverse")
    local status2, perm2, iperm2 = nodeND(n, xadj, adjncy, vwgt, options)
    CHECK(status2 == M.METIS_OK and sameVec(perm, perm2, n) and sameVec(iperm, iperm2, n),
        name .. ": a second run gives another order")
    return perm, iperm
end

local fillNumbers = {}
local function checkGridFill(name, a, b, c, options)
    local n, xadj, adjncy
    if c == 1 then n, xadj, adjncy = grid2d(a, b) else n, xadj, adjncy = grid3d(a, b, c) end
    local clock = os.clock()
    local perm, iperm = checkOrdering(name, n, xadj, adjncy, nil, options)
    local seconds = os.clock() - clock
    local metis = fill(n, xadj, adjncy, perm, iperm)
    local id = identity(n)
    local natural = fill(n, xadj, adjncy, id, id)
    local gp, gi = geometricND(a, b, c)
    local geometric = fill(n, xadj, adjncy, gp, gi)
    local line = ("%s: n %d, nnz(L) METIS %d, geometric ND %d (ratio %.3f), natural %d (ratio %.3f), %.2f s for two runs")
        :format(name, n, metis, geometric, metis / geometric, natural, metis / natural, seconds)
    fillNumbers[#fillNumbers + 1] = line
    if REPORT then print("        " .. line) end
    CHECK(metis <= FILL_FACTOR * geometric, line)
    CHECK(metis <= NATURAL_SHARE * natural, line)
end

local function options(set)
    local o = vecNew(13, 0)
    REQUIRE(M.METIS_SetDefaultOptions(o) == M.METIS_OK)
    for k, v in pairs(set or {}) do o[M[k]] = v end
    return o
end

-- ---------------------------------------------------------------------------------------------
-- Cases
-- ---------------------------------------------------------------------------------------------

TEST_CASE("METIS check: constants and default options", "[metis_check]", function()
    need()
    CHECK(M.METIS_OK == 1 and M.METIS_ERROR_INPUT == -2 and M.METIS_ERROR_MEMORY == -3 and M.METIS_ERROR == -4)
    CHECK(M.METIS_NOPTIONS == 13)
    CHECK(M.METIS_OPTION_CTYPE == 0 and M.METIS_OPTION_SEED == 5 and M.METIS_OPTION_NO2HOP == 12)
    local o = vecNew(13, 7)
    CHECK(M.METIS_SetDefaultOptions(o) == M.METIS_OK)
    local all = true
    for i = 0, 12 do all = all and o[i] == -1 end
    CHECK(all, "SetDefaultOptions sets every option to -1")
    CHECK(M.Highs_METIS_NodeND == M.METIS_NodeND and M.Highs_METIS_SetDefaultOptions == M.METIS_SetDefaultOptions)
end)

TEST_CASE("METIS check: the random number generator and the sort", "[metis_check]", function()
    need()
    -- gk_rand_r: ((state * 1103515245) + 12345) & 0x7fffffff in unsigned 32-bit arithmetic;
    -- the expected numbers are that formula in exact integer arithmetic (Python).
    local expected = {
        [4321] = { 875687430, 241982663, 1901220596, 1913379357, 988734610, 1011351139 },
        [0] = { 12345, 1406932606, 654583775, 1449466924, 229283573, 1109335178 },
        [4294967295] = { 1043980748, 288979989, 646343466, 1751031067, 571035320, 1849869457 },
    }
    for seed, list in pairs(expected) do
        local state, same = seed, true
        for _, want in ipairs(list) do
            local r
            r, state = M.gk_rand_r(state)
            same = same and r == want and state == want
        end
        CHECK(same, "gk_rand_r from " .. seed)
    end
    -- a negative seed is taken modulo 2^32, as the conversion to unsigned does
    local o = options({ METIS_OPTION_SEED = -7 })
    local ctrl = M.SetupCtrl(M.METIS_OP_OMETIS, o, 1, 3, nil, nil)
    CHECK(ctrl.rng_state == 4294967289)
    CHECK(M.SetupCtrl(M.METIS_OP_OMETIS, nil, 1, 3, nil, nil).rng_state == 4321)
    -- ikvsorti is std::sort by key, which is not stable: the order of equal keys is
    -- libstdc++'s (GCC 16 gave this order for these 40 pairs, key i at value i).
    local keys = { 0, 0, 2, 0, 1, 3, 0, 2, 4, 0, 3, 0, 0, 4, 1, 0, 0, 2, 0, 1, 3, 0, 2, 4, 0, 3, 0, 0,
        4, 1, 0, 0, 2, 0, 1, 3, 0, 2, 4, 0 }
    local want = { 1, 39, 36, 33, 31, 30, 27, 26, 24, 21, 18, 16, 15, 0, 12, 11, 3, 9, 6, 14, 34, 4,
        29, 19, 7, 22, 32, 17, 2, 37, 25, 20, 5, 10, 35, 13, 23, 38, 28, 8 }
    local kv = M.ikvmalloc(40)
    for i = 0, 39 do kv[i].key, kv[i].val = keys[i + 1], i end
    M.ikvsorti(40, kv)
    local same = true
    for i = 0, 39 do same = same and kv[i].val == want[i + 1] end
    CHECK(same, "ikvsorti orders ties as libstdc++'s std::sort")
    -- real_t rounds to the nearest float, ties to even
    CHECK(M.real_t(0.1) == 0.100000001490116119384765625)
    CHECK(M.real_t(1 + 2 ^ -24) == 1 and M.real_t(1 + 3 * 2 ^ -24) == 1 + 2 ^ -22)
    CHECK(M.real_t(-(1 + 3 * 2 ^ -24)) == -(1 + 2 ^ -22))
end)

TEST_CASE("METIS check: the input is not changed", "[metis_check]", function()
    need()
    local n, xadj, adjncy = twinGrid(15, 2)
    local x2, a2 = H.vecCopy(xadj), H.vecCopy(adjncy)
    local vwgt = vecNew(n, 2)
    checkOrdering("twin grid 15x15x2", n, xadj, adjncy, vwgt)
    CHECK(H.vecEqual(xadj, x2) and H.vecEqual(adjncy, a2), "xadj and adjncy are as they were")
    local o = options({ METIS_OPTION_SEED = 3 })
    local o2 = H.vecCopy(o)
    n, xadj, adjncy = grid2d(30, 30)
    x2, a2 = H.vecCopy(xadj), H.vecCopy(adjncy)
    checkOrdering("grid 30x30", n, xadj, adjncy, nil, o)
    CHECK(H.vecEqual(xadj, x2) and H.vecEqual(adjncy, a2) and H.vecEqual(o, o2), "xadj, adjncy, options unchanged")
end)

TEST_CASE("METIS check: 2D grids", "[metis_check]", function()
    need()
    checkGridFill("grid 40x40", 40, 40, 1)
    checkGridFill("grid 30x60", 30, 60, 1)
    checkGridFill("grid 75x75", 75, 75, 1) -- more than 5000 vertices: MlevelNodeBisectionL2 coarsens 4 levels first
end)

TEST_CASE("METIS check: 3D grids", "[metis_check]", function()
    need()
    checkGridFill("grid 12x12x12", 12, 12, 12)
    checkGridFill("grid 18x18x18", 18, 18, 18)
end)

TEST_CASE("METIS check: grids with the options HiPO sets", "[metis_check]", function()
    need()
    -- FactorHighs.cpp: default options, then a seed, dbglvl 0 and no2hop 1
    checkGridFill("grid 40x40, HiPO options", 40, 40, 1,
        options({ METIS_OPTION_SEED = 3, METIS_OPTION_DBGLVL = 0, METIS_OPTION_NO2HOP = 1 }))
    checkGridFill("grid 12x12x12, HiPO options", 12, 12, 12,
        options({ METIS_OPTION_SEED = 0, METIS_OPTION_DBGLVL = 0, METIS_OPTION_NO2HOP = 1 }))
end)

TEST_CASE("METIS check: random sparse graphs", "[metis_check]", function()
    need()
    for _, spec in ipairs({ { 1, 50, 80 }, { 2, 300, 900 }, { 3, 1000, 2500 }, { 4, 2500, 10000 } }) do
        local n, xadj, adjncy = randomGraph(spec[1], spec[2], spec[3])
        local name = ("random graph n=%d"):format(n)
        local perm, iperm = checkOrdering(name, n, xadj, adjncy)
        -- the order is good for something: no worse than the natural order of a random numbering
        local id = identity(n)
        CHECK(fill(n, xadj, adjncy, perm, iperm) <= fill(n, xadj, adjncy, id, id), name .. ": more fill than natural")
    end
end)

TEST_CASE("METIS check: path, star, complete graph", "[metis_check]", function()
    need()
    for _, n in ipairs({ 2, 3, 10, 200 }) do
        local pn, px, pa = path(n)
        local perm, iperm = checkOrdering("path " .. n, pn, px, pa)
        -- A path can be ordered without fill (2n - 1), but MMD's multiple elimination (delta 1)
        -- takes every other vertex of a path in one sweep, each joining its two neighbours, so
        -- the fill is about n; a bad order (the middle first, outwards) gives n^2/4.
        local f = fill(pn, px, pa, perm, iperm)
        CHECK(f <= 3 * n, ("path %d: nnz(L) %d, more than 3n"):format(n, f))
    end
    for _, n in ipairs({ 2, 5, 50, 500 }) do
        local sn, sx, sa = star(n)
        local perm, iperm = checkOrdering("star " .. n, sn, sx, sa)
        CHECK(fill(sn, sx, sa, perm, iperm) == 2 * n - 1, "star " .. n .. ": the hub must come last")
    end
    for _, n in ipairs({ 1, 2, 5, 40 }) do
        local cn, cx, ca = complete(n)
        checkOrdering("complete " .. n, cn, cx, ca)
    end
end)

TEST_CASE("METIS check: disconnected graph, one vertex, edgeless graphs", "[metis_check]", function()
    need()
    local n, xadj, adjncy = disconnected()
    checkOrdering("disconnected", n, xadj, adjncy)
    checkOrdering("disconnected, ccorder", n, xadj, adjncy, nil, options({ METIS_OPTION_CCORDER = 1 }))
    checkOrdering("one vertex", 1, vec(0, 0), vec())
    for _, size in ipairs({ 2, 9, 10, 130, 1000 }) do
        local e = vecNew(size + 1, 0)
        checkOrdering("edgeless " .. size, size, e, vec())
    end
end)

TEST_CASE("METIS check: no vertices", "[metis_check]", function()
    need()
    -- The C code divides by the number of vertices (Match_RM: xadj[nvtxs]/nvtxs) and traps on
    -- an empty graph; the port raises an error there instead of returning.
    local ok = pcall(M.METIS_NodeND, 0, vec(0), vec(), nil, nil, vec(), vec())
    CHECK(not ok, "an empty graph is an integer division by zero, as in C")
end)

TEST_CASE("METIS check: compression, pruning, weights", "[metis_check]", function()
    need()
    -- 3 twins per vertex: compressed 3 to 1, so nseps becomes 2; with 34 x 34 the compressed
    -- graph has more than 1000 vertices, so MlevelNodeBisectionMultiple runs two bisections.
    local n, xadj, adjncy = twinGrid(34, 3)
    local perm, iperm = checkOrdering("twin grid 34x34x3", n, xadj, adjncy)
    -- twins are numbered next to each other (CompressGraph's groups stay together)
    local together = true
    for v = 0, n / 3 - 1 do
        local a, b, c = iperm[3 * v], iperm[3 * v + 1], iperm[3 * v + 2]
        if math.max(a, b, c) - math.min(a, b, c) ~= 2 then together = false end
    end
    CHECK(together, "the vertices of a compressed group are ordered together")
    checkOrdering("twin grid, no compression", n, xadj, adjncy, nil, options({ METIS_OPTION_COMPRESS = 0 }))
    -- pruning: the hub of a star with a grid around it
    local gn, gx, ga = grid2d(20, 20)
    local adj = emptyAdj(gn + 1)
    for v = 0, gn - 1 do
        for e = gx[v], gx[v + 1] - 1 do adj[v][#adj[v] + 1] = ga[e] end
        addEdge(adj, v, gn)
    end
    local hn, hx, ha = fromAdj(gn + 1, adj)
    local hp = checkOrdering("grid with hub, pfactor", hn, hx, ha, nil, options({ METIS_OPTION_PFACTOR = 30 }))
    CHECK(hp[hn - 1] == gn, "the pruned hub is ordered last")
    -- vertex weights
    local wn, wx, wa = grid2d(25, 25)
    local vwgt = vecNew(wn, 1)
    for i = 0, wn - 1 do vwgt[i] = 1 + (i % 7) end
    checkOrdering("grid with vertex weights", wn, wx, wa, vwgt)
end)

TEST_CASE("METIS check: the other schemes", "[metis_check]", function()
    need()
    local n, xadj, adjncy = grid2d(36, 36)
    checkOrdering("CTYPE_RM", n, xadj, adjncy, nil, options({ METIS_OPTION_CTYPE = M.METIS_CTYPE_RM }))
    checkOrdering("IPTYPE_NODE", n, xadj, adjncy, nil, options({ METIS_OPTION_IPTYPE = M.METIS_IPTYPE_NODE }))
    checkOrdering("RTYPE_SEP2SIDED", n, xadj, adjncy, nil, options({ METIS_OPTION_RTYPE = M.METIS_RTYPE_SEP2SIDED }))
    checkOrdering("NSEPS 3, NITER 3, UFACTOR 30", n, xadj, adjncy, nil,
        options({ METIS_OPTION_NSEPS = 3, METIS_OPTION_NITER = 3, METIS_OPTION_UFACTOR = 30 }))
    checkOrdering("DROPEDGES", n, xadj, adjncy, nil, options({ METIS_OPTION_DROPEDGES = 1 }))
    local rn, rx, ra = randomGraph(11, 3000, 9000)
    checkOrdering("random 3000, 2-hop matching", rn, rx, ra)
    checkOrdering("random 3000, no 2-hop matching", rn, rx, ra, nil, options({ METIS_OPTION_NO2HOP = 1 }))
    -- options = nil is the defaults
    local _, p1 = nodeND(n, xadj, adjncy, nil, nil)
    local _, p2 = nodeND(n, xadj, adjncy, nil, options())
    CHECK(sameVec(p1, p2, n), "options = nil and the default options give the same order")
    -- the seed is used
    local _, p3 = nodeND(n, xadj, adjncy, nil, options({ METIS_OPTION_SEED = 12345 }))
    CHECK(not sameVec(p1, p3, n), "another seed gives another order")
end)

TEST_CASE("METIS check: status codes for invalid options", "[metis_check]", function()
    need()
    local n, xadj, adjncy = grid2d(5, 5)
    local bad = {
        { "METIS_OPTION_CTYPE", 2 }, { "METIS_OPTION_IPTYPE", 2 }, { "METIS_OPTION_RTYPE", 2 },
        { "METIS_OPTION_NSEPS", 0 }, { "METIS_OPTION_NITER", 0 }, { "METIS_OPTION_UFACTOR", 0 },
        { "METIS_OPTION_COMPRESS", 2 }, { "METIS_OPTION_CCORDER", 2 }, { "METIS_OPTION_PFACTOR", -5 },
        { "METIS_OPTION_CTYPE", -2 }, { "METIS_OPTION_NITER", -3 },
    }
    for _, b in ipairs(bad) do
        local o = options({ [b[1]] = b[2] })
        local status, perm = nodeND(n, xadj, adjncy, nil, o)
        CHECK(status == M.METIS_ERROR_INPUT, ("%s = %d: status %s"):format(b[1], b[2], tostring(status)))
        CHECK(perm[0] == -1, b[1] .. ": perm is left alone")
    end
end)

TEST_CASE("METIS check: fill numbers", "[metis_check]", function()
    need()
    for _, line in ipairs(fillNumbers) do print("        " .. line) end
end)
