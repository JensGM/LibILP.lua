-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: checks the symmetry detection (presolve/HighsSymmetry.lua)
-- on its own, before the MIP solver can reach it, on small integer programs
-- built by hand whose symmetry group is known.
--
-- For each model HighsSymmetryDetection is run through loadModelAsGraph,
-- initializeDetection and run, as HighsMipSolverData::startSymmetryDetection
-- does. Then:
--   - every generator left in HighsSymmetries (permutationColumns ->
--     permutations) and every swap of two columns of a full orbitope that was
--     found is checked to be an automorphism of the model: the columns
--     permuted by it have the same cost, bounds and integrality as their
--     images, and each row, with its columns renamed, is a row of the model
--     (same bounds, same coefficients), so that the permutation maps the
--     constraint set onto itself;
--   - the orbits of the group they generate are the known orbits;
--   - a model without symmetry gives no generator.
-- It goes when TestSymmetry.lua and TestMipSolver.lua run and pass.
local H = dofile("tests/load.lua")()

-- util/HighsDisjointSets.lua (package 6) is written by another part of the
-- port. While it is not on disk, this test has a stand-in of its own,
-- HighsDisjointSets<false> as util/HighsDisjointSets.h has it, kept inside
-- this test (it is not put into H for other tests).
local disjointSetsFile = io.open("src/util/HighsDisjointSets.lua")
if disjointSetsFile then
    disjointSetsFile:close()
    dofile("tests/load.lua")("util/HighsDisjointSets")
end
local standIn
if not H.HighsDisjointSets then
    local D = {}
    D.__index = D
    function D.new() return setmetatable({ sizes = H.vec(), sets = H.vec(), linkCompressionStack = H.vec() }, D) end
    function D:reset(numItems)
        H.vecAssign(self.sizes, numItems, 1)
        H.vecResize(self.sets, numItems)
        for i = 0, numItems - 1 do self.sets[i] = i end
    end
    function D:getSet(item)
        local sets = self.sets
        local repr = sets[item]
        if repr ~= sets[repr] then
            repeat
                H.vecPush(self.linkCompressionStack, item)
                item = repr
                repr = sets[repr]
            until repr == sets[repr]
            repeat
                sets[H.vecPop(self.linkCompressionStack)] = repr
            until self.linkCompressionStack.n == 0
            sets[item] = repr
        end
        return repr
    end
    function D:getSetSize(set) return self.sizes[set] end
    function D:merge(item1, item2)
        local repr1, repr2 = self:getSet(item1), self:getSet(item2)
        if repr1 == repr2 then return end
        if self.sizes[repr1] > self.sizes[repr2] then
            self.sets[repr2] = repr1
            self.sizes[repr1] = self.sizes[repr1] + self.sizes[repr2]
        else
            self.sets[repr1] = repr2
            self.sizes[repr2] = self.sizes[repr2] + self.sizes[repr1]
        end
    end
    standIn = D
end

dofile("tests/load.lua")("presolve/HighsSymmetry")

local inf = H.kHighsInf
local kInteger = H.HighsVarType.kInteger
local kContinuous = H.HighsVarType.kContinuous

-- A HighsLp from columns given as { cost, lower, upper, integrality, { [row] = value, ... } }
-- and rows given as { lower, upper }.
local function buildLp(cols, rows)
    local lp = H.HighsLp.new()
    lp.num_col_ = #cols
    lp.num_row_ = #rows
    lp.col_cost_ = H.vec()
    lp.col_lower_ = H.vec()
    lp.col_upper_ = H.vec()
    lp.integrality_ = H.vec()
    lp.row_lower_ = H.vec()
    lp.row_upper_ = H.vec()
    local start, index, value = H.vec(0), H.vec(), H.vec()
    for _, col in ipairs(cols) do
        H.vecPush(lp.col_cost_, col[1])
        H.vecPush(lp.col_lower_, col[2])
        H.vecPush(lp.col_upper_, col[3])
        H.vecPush(lp.integrality_, col[4])
        local entries = {}
        for row, val in pairs(col[5]) do entries[#entries + 1] = row end
        table.sort(entries)
        for _, row in ipairs(entries) do
            H.vecPush(index, row)
            H.vecPush(value, col[5][row])
        end
        H.vecPush(start, index.n)
    end
    for _, row in ipairs(rows) do
        H.vecPush(lp.row_lower_, row[1])
        H.vecPush(lp.row_upper_, row[2])
    end
    lp.a_matrix_.start_ = start
    lp.a_matrix_.index_ = index
    lp.a_matrix_.value_ = value
    lp.a_matrix_.num_col_ = #cols
    lp.a_matrix_.num_row_ = #rows
    return lp
end

-- The rows of the model as strings, each with its columns renamed by sigma
-- (a Lua table col -> image; nil is the identity).
local function rowKeys(lp, sigma)
    local rows = {}
    for i = 0, lp.num_row_ - 1 do rows[i] = {} end
    for j = 0, lp.num_col_ - 1 do
        local image = sigma and sigma[j] or j
        for k = lp.a_matrix_.start_[j], lp.a_matrix_.start_[j + 1] - 1 do
            local list = rows[lp.a_matrix_.index_[k]]
            list[#list + 1] = { image, lp.a_matrix_.value_[k] }
        end
    end
    local keys = {}
    for i = 0, lp.num_row_ - 1 do
        local list = rows[i]
        table.sort(list, function(a, b) return a[1] < b[1] end)
        local parts = { ("%.17g|%.17g"):format(lp.row_lower_[i], lp.row_upper_[i]) }
        for _, e in ipairs(list) do parts[#parts + 1] = ("%d:%.17g"):format(e[1], e[2]) end
        keys[i] = table.concat(parts, " ")
    end
    return keys
end

-- Is sigma (col -> image, a permutation of the columns) an automorphism of
-- the model? Returns true, or false and the reason.
local function isAutomorphism(lp, sigma)
    local seen = {}
    for j = 0, lp.num_col_ - 1 do
        local image = sigma[j] or j
        if image < 0 or image >= lp.num_col_ or seen[image] then return false, "not a permutation" end
        seen[image] = true
        if lp.col_cost_[j] ~= lp.col_cost_[image] or lp.col_lower_[j] ~= lp.col_lower_[image]
            or lp.col_upper_[j] ~= lp.col_upper_[image] or lp.integrality_[j] ~= lp.integrality_[image] then
            return false, ("column %d and its image %d differ"):format(j, image)
        end
    end
    -- the matching row permutation: each renamed row must be matched by a
    -- distinct row of the model
    local count = {}
    for _, key in pairs(rowKeys(lp)) do count[key] = (count[key] or 0) + 1 end
    for i, key in pairs(rowKeys(lp, sigma)) do
        if not count[key] or count[key] == 0 then return false, ("row %d has no image"):format(i) end
        count[key] = count[key] - 1
    end
    return true
end

-- Runs the detection. Returns the symmetries, or nil if initializeDetection
-- found nothing to search (every vertex is told apart by refinement).
local function detect(lp)
    local detection = H.HighsSymmetryDetection.new()
    detection:loadModelAsGraph(lp, 1e-8)
    if not detection:initializeDetection() then return nil end
    local symmetries = H.HighsSymmetries.new()
    if standIn then H.HighsDisjointSets = standIn end
    local ok, problem = pcall(detection.run, detection, symmetries)
    if standIn then H.HighsDisjointSets = nil end
    if not ok then error(problem, 0) end
    return symmetries
end

-- The generators: those left as permutations, and the swaps of adjacent
-- columns of each orbitope. Each is a Lua table col -> image.
local function generators(symmetries)
    local gens = {}
    local len = symmetries.permutationColumns.n
    for p = 0, symmetries.numPerms - 1 do
        local sigma = {}
        for k = 0, len - 1 do sigma[symmetries.permutationColumns[k]] = symmetries.permutations[p * len + k] end
        gens[#gens + 1] = sigma
    end
    for o = 0, symmetries.orbitopes.n - 1 do
        local orb = symmetries.orbitopes[o]
        for j = 0, orb.rowLength - 2 do
            local sigma = {}
            for i = 0, orb.numRows - 1 do
                sigma[orb(i, j)] = orb(i, j + 1)
                sigma[orb(i, j + 1)] = orb(i, j)
            end
            gens[#gens + 1] = sigma
        end
    end
    return gens
end

-- The orbits of the group the generators make, as a sorted list of sorted
-- lists of columns (orbits of one column left out).
local function orbits(numCol, gens)
    local parent = {}
    for j = 0, numCol - 1 do parent[j] = j end
    local function find(j)
        while parent[j] ~= j do j = parent[j] end
        return j
    end
    for _, sigma in ipairs(gens) do
        for j, image in pairs(sigma) do
            local a, b = find(j), find(image)
            if a ~= b then parent[math.max(a, b)] = math.min(a, b) end
        end
    end
    local byRoot = {}
    for j = 0, numCol - 1 do
        local r = find(j)
        byRoot[r] = byRoot[r] or {}
        table.insert(byRoot[r], j)
    end
    local list = {}
    for _, orbit in pairs(byRoot) do
        if #orbit > 1 then list[#list + 1] = orbit end
    end
    table.sort(list, function(a, b) return a[1] < b[1] end)
    return list
end

local function orbitsString(list)
    local parts = {}
    for _, orbit in ipairs(list) do parts[#parts + 1] = "{" .. table.concat(orbit, ",") .. "}" end
    return table.concat(parts, " ")
end

-- Checks every generator and that the orbits are the expected ones.
local function checkSymmetries(lp, symmetries, expectedOrbits)
    REQUIRE(symmetries ~= nil, "no symmetry found")
    local gens = generators(symmetries)
    REQUIRE(#gens > 0, "no generator")
    for g, sigma in ipairs(gens) do
        local ok, why = isAutomorphism(lp, sigma)
        CHECK(ok, ("generator %d: %s"):format(g, tostring(why)))
    end
    local found = orbitsString(orbits(lp.num_col_, gens))
    CHECK(found == orbitsString(expectedOrbits), "orbits " .. found)
    CHECK(symmetries.numGenerators >= symmetries.numPerms)
end

local function binary(cost, entries) return { cost, 0, 1, kInteger, entries } end

TEST_CASE("symmetry-oracle: identical binary columns", "[symmetry_oracle]", function()
    -- max x0 + x1 + x2 + 2 x3, x0 + x1 + x2 + x3 <= 2, x0 + x1 + x2 <= 1, binary
    local lp = buildLp({
        binary(-1, { [0] = 1, [1] = 1 }),
        binary(-1, { [0] = 1, [1] = 1 }),
        binary(-1, { [0] = 1, [1] = 1 }),
        binary(-2, { [0] = 1 }),
    }, { { -inf, 2 }, { -inf, 1 } })
    checkSymmetries(lp, detect(lp), { { 0, 1, 2 } })
end)

TEST_CASE("symmetry-oracle: identical general integer columns", "[symmetry_oracle]", function()
    -- x0, x1, x2 in [0, 5] integer, x3 continuous: x0 + x1 + x2 + x3 <= 7, x0 + x1 + x2 >= 1
    local lp = buildLp({
        { 1, 0, 5, kInteger, { [0] = 1, [1] = 1 } },
        { 1, 0, 5, kInteger, { [0] = 1, [1] = 1 } },
        { 1, 0, 5, kInteger, { [0] = 1, [1] = 1 } },
        { 3, 0, inf, kContinuous, { [0] = 1 } },
    }, { { -inf, 7 }, { 1, inf } })
    -- HiGHS searches the tree only below branchings on binary columns: after
    -- the first leaf, run() backtracks to the deepest node whose target cell
    -- holds binary columns, here the root, so the search ends there and
    -- finds no generator although x0, x1, x2 are interchangeable.
    local symmetries = detect(lp)
    REQUIRE(symmetries ~= nil)
    CHECK(symmetries.numGenerators == 0)
    CHECK(symmetries.numPerms == 0)
    CHECK(symmetries.orbitopes.n == 0)
end)

TEST_CASE("symmetry-oracle: identical binary columns next to general integers", "[symmetry_oracle]", function()
    -- the binary columns x0, x1 are interchangeable, and so are the integer columns x2, x3
    local lp = buildLp({
        binary(1, { [0] = 1, [1] = 1 }),
        binary(1, { [0] = 1, [1] = 1 }),
        { 2, 0, 4, kInteger, { [0] = 1, [2] = 1 } },
        { 2, 0, 4, kInteger, { [0] = 1, [2] = 1 } },
    }, { { -inf, 5 }, { 1, inf }, { -inf, 6 } })
    local symmetries = detect(lp)
    REQUIRE(symmetries ~= nil)
    local gens = generators(symmetries)
    for g, sigma in ipairs(gens) do
        local ok, why = isAutomorphism(lp, sigma)
        CHECK(ok, ("generator %d: %s"):format(g, tostring(why)))
    end
    -- the orbit of the binaries is found; that of the integers only if a
    -- branching on a binary column leads to it
    local found = orbitsString(orbits(lp.num_col_, gens))
    CHECK(found == "{0,1}" or found == "{0,1} {2,3}", "orbits " .. found)
end)

TEST_CASE("symmetry-oracle: bin packing with identical bins", "[symmetry_oracle]", function()
    -- 3 items of weights 2, 3, 4 into 3 bins of capacity 5:
    -- x[i][b] (column 3 i + b), y[b] (column 9 + b)
    -- sum_b x[i][b] = 1 (rows 0..2), sum_i w_i x[i][b] - 5 y[b] <= 0 (rows 3..5), min sum y
    local weights = { 2, 3, 4 }
    local cols = {}
    for i = 0, 2 do
        for b = 0, 2 do cols[#cols + 1] = binary(0, { [i] = 1, [3 + b] = weights[i + 1] }) end
    end
    for b = 0, 2 do cols[#cols + 1] = binary(1, { [3 + b] = -5 }) end
    local lp = buildLp(cols, { { 1, 1 }, { 1, 1 }, { 1, 1 }, { -inf, 0 }, { -inf, 0 }, { -inf, 0 } })
    local symmetries = detect(lp)
    checkSymmetries(lp, symmetries, { { 0, 1, 2 }, { 3, 4, 5 }, { 6, 7, 8 }, { 9, 10, 11 } })
    -- the bins are a full orbitope: 4 rows (three items and the bin) of 3 columns
    REQUIRE(symmetries.orbitopes.n == 1)
    CHECK(symmetries.orbitopes[0].numRows == 4)
    CHECK(symmetries.orbitopes[0].rowLength == 3)
end)

TEST_CASE("symmetry-oracle: colouring a path with three colours", "[symmetry_oracle]", function()
    -- path 0 - 1 - 2, colours 0..2: x[v][c] (column 3 v + c), w[c] (column 9 + c)
    -- sum_c x[v][c] = 1 (rows 0..2); x[u][c] + x[v][c] - w[c] <= 0 for each edge and colour (rows 3..8)
    local cols = {}
    local edges = { { 0, 1 }, { 1, 2 } }
    local function edgeRow(e, c) return 3 + 3 * (e - 1) + c end
    for v = 0, 2 do
        for c = 0, 2 do
            local entries = { [v] = 1 }
            for e, edge in ipairs(edges) do
                if edge[1] == v or edge[2] == v then entries[edgeRow(e, c)] = 1 end
            end
            cols[#cols + 1] = binary(0, entries)
        end
    end
    for c = 0, 2 do
        local entries = {}
        for e = 1, 2 do entries[edgeRow(e, c)] = -1 end
        cols[#cols + 1] = binary(1, entries)
    end
    local rows = { { 1, 1 }, { 1, 1 }, { 1, 1 } }
    for _ = 1, 6 do rows[#rows + 1] = { -inf, 0 } end
    local lp = buildLp(cols, rows)
    -- the colours are interchangeable and the path can be reversed (vertex 0 with vertex 2)
    checkSymmetries(lp, detect(lp), { { 0, 1, 2, 6, 7, 8 }, { 3, 4, 5 }, { 9, 10, 11 } })
end)

TEST_CASE("symmetry-oracle: the assignment model of TestSymmetry", "[symmetry_oracle]", function()
    -- 3 tasks with costs 1, 2, 3 on 4 identical machines (buildAssignmentModel of TestSymmetry.cpp)
    local cols = {}
    for i = 0, 2 do
        for j = 0, 3 do cols[#cols + 1] = binary(i + 1, { [i] = 1, [3 + j] = 1 }) end
    end
    local lp = buildLp(cols, { { 1, 1 }, { 1, 1 }, { 1, 1 }, { -inf, 1 }, { -inf, 1 }, { -inf, 1 }, { -inf, 1 } })
    for i = 0, 2 do lp.row_upper_[i] = 1 end
    local symmetries = detect(lp)
    checkSymmetries(lp, symmetries, { { 0, 1, 2, 3 }, { 4, 5, 6, 7 }, { 8, 9, 10, 11 } })
    REQUIRE(symmetries.orbitopes.n == 1)
    CHECK(symmetries.orbitopes[0].numRows == 3)
    CHECK(symmetries.orbitopes[0].rowLength == 4)
    CHECK(symmetries.numGenerators == 3)
end)

TEST_CASE("symmetry-oracle: a model without symmetry", "[symmetry_oracle]", function()
    -- two columns with the same cost and bounds told apart only by their coefficients
    local lp = buildLp({
        binary(1, { [0] = 1, [1] = 2 }),
        binary(1, { [0] = 1, [1] = 3 }),
        binary(1, { [0] = 1, [1] = 4 }),
        { 2, 0, 10, kInteger, { [0] = 1 } },
    }, { { -inf, 4 }, { 1, inf } })
    local symmetries = detect(lp)
    if symmetries then
        CHECK(symmetries.numGenerators == 0)
        CHECK(symmetries.numPerms == 0)
        CHECK(symmetries.orbitopes.n == 0)
    end
    -- and a model whose columns are equal in all but cost
    local lp2 = buildLp({
        binary(1, { [0] = 1 }),
        binary(2, { [0] = 1 }),
        binary(3, { [0] = 1 }),
    }, { { -inf, 2 } })
    local symmetries2 = detect(lp2)
    if symmetries2 then CHECK(symmetries2.numGenerators == 0) end
    -- (detect returns nil when refinement alone tells every column apart)
    CHECK(symmetries == nil or symmetries.numGenerators == 0)
    CHECK(symmetries2 == nil or symmetries2.numGenerators == 0)
end)

TEST_CASE("symmetry-oracle: a 4-cycle of identical rows", "[symmetry_oracle]", function()
    -- vertex cover of the cycle 0 - 1 - 2 - 3 - 0: x_u + x_v >= 1, min sum x
    -- the dihedral group of order 8 acts on the columns: one orbit of four
    local cols = {}
    local edges = { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 } }
    for v = 0, 3 do
        local entries = {}
        for e, edge in ipairs(edges) do
            if edge[1] == v or edge[2] == v then entries[e - 1] = 1 end
        end
        cols[#cols + 1] = binary(1, entries)
    end
    local lp = buildLp(cols, { { 1, inf }, { 1, inf }, { 1, inf }, { 1, inf } })
    local symmetries = detect(lp)
    checkSymmetries(lp, symmetries, { { 0, 1, 2, 3 } })
    CHECK(symmetries.orbitopes.n == 0)
end)
