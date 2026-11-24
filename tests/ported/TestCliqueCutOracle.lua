-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: the port's own check of HighsCliqueTable, HighsImplications,
-- HighsLpAggregator, HighsTransformedLp and HighsCutGeneration (package 7)
-- against brute-force enumeration, for what no HiGHS case reaches yet.
--
-- Small 0-1 (and small mixed-integer) programs are built by hand, with a
-- mipsolver-shaped table that has exactly the members the five classes read
-- (a stand-in for HighsMipSolver, HighsMipSolverData, HighsDomain,
-- HighsLpRelaxation and HighsCutPool, which are other packages). Then:
--   (a) every clique the table holds or derives is valid: no feasible point
--       has two of its literals true; every fixing, substitution and variable
--       bound it derives holds at every feasible point; clique merging, removal
--       and the queries (haveCommonClique, findCommonCliqueId, cliquePartition,
--       cliqueCover) agree with a plain reimplementation over lists;
--   (b) every cut HighsCutGeneration produces is satisfied by every feasible
--       integer point of the system it was derived from, and is violated by
--       the fractional point it was asked to separate when the code says so.
local H = dofile("tests/load.lua")()
-- the five files are not in LibILP.toc yet: loaded by name, after the library
-- (HighsDomainChange gives H.HighsBoundType; it may not be in the TOC yet either)
pcall(function() dofile("tests/load.lua")("mip/HighsDomainChange") end)
for _, name in ipairs({ "mip/HighsCliqueTable", "mip/HighsImplications", "mip/HighsLpAggregator",
    "mip/HighsTransformedLp", "mip/HighsCutGeneration" }) do
    dofile("tests/load.lua")(name) -- (once: nothing happens when the TOC has loaded it)
end

local kHighsInf = H.kHighsInf
local vec, vecFrom = H.vec, H.vecFrom

--------------------------------------------------------------------------
-- a deterministic random generator for the instances
--------------------------------------------------------------------------
local function Lcg(seed)
    local state = seed % 2147483647
    if state == 0 then state = 1 end
    local self = {}
    function self.next() -- in [0, 1)
        state = (state * 16807) % 2147483647
        return state / 2147483647
    end
    function self.int(lo, hi) return lo + math.floor(self.next() * (hi - lo + 1)) end
    return self
end

--------------------------------------------------------------------------
-- the mipsolver-shaped table
--------------------------------------------------------------------------
-- spec: { ncol, lower = {}, upper = {}, integral = {} (booleans), rows = { { inds = {}, vals = {}, lower, upper } },
--         sol = {} (the LP point), objective = {} }  -- plain one-based Lua lists, converted here
local function FakeDomain(mipsolver, lower, upper)
    local dom = { col_lower_ = vecFrom(lower), col_upper_ = vecFrom(upper), infeasible_ = false, stack = vec(),
        mipsolver = mipsolver }
    function dom:infeasible() return self.infeasible_ end

    function dom:markInfeasible() self.infeasible_ = true end

    function dom:isFixed(col) return self.col_lower_[col] == self.col_upper_[col] end

    function dom:isBinary(col)
        return self.mipsolver:isColIntegral(col) and self.col_lower_[col] == 0.0 and self.col_upper_[col] == 1.0
    end

    function dom:isFixedToVal(col, val) return self:isFixed(col) and self.col_lower_[col] == val end

    function dom:changeBound(boundtype, col, val, reason)
        local kLower = 0
        if boundtype == kLower then
            if val > self.col_lower_[col] then
                self.col_lower_[col] = val
                H.vecPush(self.stack, { column = col, boundval = val, boundtype = 0 })
            end
        else
            if val < self.col_upper_[col] then
                self.col_upper_[col] = val
                H.vecPush(self.stack, { column = col, boundval = val, boundtype = 1 })
            end
        end
        if self.col_lower_[col] > self.col_upper_[col] + 1e-6 then self.infeasible_ = true end
    end

    function dom:fixCol(col, val)
        self:changeBound(0, col, val)
        self:changeBound(1, col, val)
    end

    function dom:propagate() end

    function dom:getDomainChangeStack() return self.stack end

    function dom:feastol() return 1e-6 end

    function dom:epsilon() return 1e-9 end

    function dom:numModelNonzeros() return self.mipsolver:numNonzero() end

    function dom:getObjectiveLowerBound() return -kHighsInf end

    function dom:variableType(col) return self.mipsolver:isColIntegral(col) and 1 or 0 end

    -- no tightening: the cut stays as it is, which is valid
    function dom:tightenCoefficients(inds, vals, len, rhs) return rhs end

    return dom
end

local function FakeCutPool()
    local pool = { cuts = {} }
    function pool:getNumCuts() return #self.cuts end

    function pool:addCut(mipsolver, inds, vals, len, rhs, integral, propagate, extractCliques, isConflict)
        local cut = { inds = {}, vals = {}, rhs = rhs, integral = integral, isConflict = isConflict }
        for i = 0, len - 1 do
            cut.inds[#cut.inds + 1] = inds[i]
            cut.vals[#cut.vals + 1] = vals[i]
        end
        self.cuts[#self.cuts + 1] = cut
        return #self.cuts - 1
    end

    return pool
end

local function makeMip(spec)
    local ncol = spec.ncol
    local mip = { options_mip_ = { small_matrix_value = 1e-9, random_seed = 0 } }
    local integral = spec.integral
    function mip:isColIntegral(col) return integral[col + 1] == true end

    function mip:isColContinuous(col) return integral[col + 1] ~= true end

    function mip:variableType(col) return integral[col + 1] and 1 or 0 end

    function mip:numCol() return ncol end

    function mip:numRow() return #spec.rows end

    local ARstart, ARindex, ARvalue = vec(0), vec(), vec()
    for _, row in ipairs(spec.rows) do
        for k = 1, #row.inds do
            H.vecPush(ARindex, row.inds[k])
            H.vecPush(ARvalue, row.vals[k])
        end
        H.vecPush(ARstart, ARindex.n)
    end
    function mip:numNonzero() return ARindex.n end

    function mip:rowUpper(i) return spec.rows[i + 1].upper end

    function mip:rowLower(i) return spec.rows[i + 1].lower end

    local rowsVec = vec()
    for i = 0, #spec.rows - 1 do H.vecPush(rowsVec, i) end
    local integral_cols, continuous_cols = vec(), vec()
    for j = 0, ncol - 1 do
        if integral[j + 1] then H.vecPush(integral_cols, j) else H.vecPush(continuous_cols, j) end
    end
    local data = {
        feastol = 1e-6,
        epsilon = 1e-9,
        ARstart_ = ARstart,
        ARindex_ = ARindex,
        ARvalue_ = ARvalue,
        integral_cols = integral_cols,
        continuous_cols = continuous_cols,
        numCliqueEntriesAfterPresolve = 0,
        numCliqueEntriesAfterFirstPresolve = 0,
        total_lp_iterations = 0,
        pruned_treeweight = H.HighsCDouble.new(0.0),
        postSolveStack = {
            getNonCutRows = function() return rowsVec end,
            isColLinearlyTransformable = function() return true end,
        },
        nodequeue = {
            empty = function() return true end,
            numNodesUp = function() return 0 end,
            numNodesDown = function() return 0 end,
        },
        objectiveFunction = { getNumBinariesInObjective = function() return 0 end },
    }
    function data:getDomain() return self.domain end

    function data:parallelLockActive() return false end

    mip.mipdata_ = data
    data.domain = FakeDomain(mip, spec.lower, spec.upper)
    data.cliquetable = H.HighsCliqueTable.new(ncol)
    data.implications = H.HighsImplications.new(mip)
    return mip
end

-- the LP relaxation as HighsTransformedLp, HighsLpAggregator and HighsCutGeneration read it
local function FakeLpRelaxation(mip, spec)
    local lp = { mip = mip }
    local ncol, nrow = spec.ncol, #spec.rows
    local col_value, row_value, col_dual = vecFrom(spec.sol), vec(), H.vecNew(ncol, 0.0)
    for _, row in ipairs(spec.rows) do
        local act = 0
        for k = 1, #row.inds do act = act + row.vals[k] * spec.sol[row.inds[k] + 1] end
        H.vecPush(row_value, act)
    end
    local solution = { col_value = col_value, row_value = row_value, col_dual = col_dual }
    local theLp = { num_col_ = ncol, num_row_ = nrow }
    local solver = { getSolution = function() return solution end, getLp = function() return theLp end }
    function lp:getMipSolver() return self.mip end

    function lp:getLpSolver() return solver end

    function lp:getLp() return theLp end

    function lp:getSolution() return solution end

    function lp:getNumLpIterations() return 0 end

    function lp:numCols() return ncol end

    function lp:numRows() return nrow end

    function lp:isColIntegral(col)
        if col < ncol then return self.mip:isColIntegral(col) end
        return false
    end

    function lp:slackLower(row) return spec.rows[row + 1].lower end

    function lp:slackUpper(row) return spec.rows[row + 1].upper end

    function lp:getRow(row)
        local r = spec.rows[row + 1]
        return #r.inds, vecFrom(r.inds), vecFrom(r.vals)
    end

    return lp
end

--------------------------------------------------------------------------
-- brute force
--------------------------------------------------------------------------
-- calls f(x) for every point x (a plain one-based list) of the integer box
-- that satisfies the given rows (all rows of the spec when rows is nil);
-- continuous columns are not enumerated here (see the cut checks)
local function forEachFeasible(spec, f, rows)
    rows = rows or spec.rows
    local x = {}
    local function rec(j)
        if j > spec.ncol then
            for _, row in ipairs(rows) do
                local act = 0
                for k = 1, #row.inds do act = act + row.vals[k] * x[row.inds[k] + 1] end
                if act > row.upper + 1e-9 or act < row.lower - 1e-9 then return end
            end
            f(x)
            return
        end
        for v = spec.lower[j], spec.upper[j] do
            x[j] = v
            rec(j + 1)
        end
    end
    rec(1)
end

local function literalTrue(x, v) return x[v.col + 1] == v.val end

-- the cliques the table holds, as plain lists of literals
local function heldCliques(ct)
    local list = {}
    for id = 0, ct.cliques.n - 1 do
        local c = ct.cliques[id]
        if c.start ~= -1 then
            local lits = {}
            for k = c.start, c["end"] - 1 do lits[#lits + 1] = ct.cliqueentries[k] end
            list[#list + 1] = { id = id, lits = lits, equality = c.equality }
        end
    end
    return list
end

local function checkCliquesValid(spec, mip, points)
    local ct = mip.mipdata_.cliquetable
    local dom = mip.mipdata_.domain
    for _, clq in ipairs(heldCliques(ct)) do
        for _, x in ipairs(points) do
            local count = 0
            for _, v in ipairs(clq.lits) do
                if literalTrue(x, v) then count = count + 1 end
            end
            if count > 1 then return false, "clique " .. clq.id .. " has " .. count .. " literals true" end
            if clq.equality and count ~= 1 then
                -- an equality clique: exactly one literal true at every point that is still feasible
                local fixedOk = true
                for j = 0, spec.ncol - 1 do
                    if x[j + 1] < dom.col_lower_[j] or x[j + 1] > dom.col_upper_[j] then fixedOk = false end
                end
                if fixedOk then return false, "equality clique " .. clq.id .. " has " .. count .. " literals true" end
            end
        end
    end
    -- fixings: every feasible point is within the bounds derived
    for _, x in ipairs(points) do
        for j = 0, spec.ncol - 1 do
            if x[j + 1] < dom.col_lower_[j] - 1e-9 or x[j + 1] > dom.col_upper_[j] + 1e-9 then
                return false, "fixing of column " .. j .. " cuts off a feasible point"
            end
        end
    end
    -- substitutions: x_substcol equals the replacement literal
    local substs = ct:getSubstitutions()
    for s = 0, substs.n - 1 do
        local subst = substs[s]
        for _, x in ipairs(points) do
            local lit = subst.replace.val == 1 and x[subst.replace.col + 1] or 1 - x[subst.replace.col + 1]
            if x[subst.substcol + 1] ~= lit then return false, "substitution of column " .. subst.substcol end
        end
    end
    -- variable bounds of the implications
    local impl = mip.mipdata_.implications
    for col = 0, spec.ncol - 1 do
        local bad
        impl:getVubs(col):for_each(function(vubcol, vub)
            for _, x in ipairs(points) do
                if x[col + 1] > vub.coef * x[vubcol + 1] + vub.constant + 1e-6 then bad = "vub of column " .. col end
            end
        end)
        impl:getVlbs(col):for_each(function(vlbcol, vlb)
            for _, x in ipairs(points) do
                if x[col + 1] < vlb.coef * x[vlbcol + 1] + vlb.constant - 1e-6 then bad = "vlb of column " .. col end
            end
        end)
        if bad then return false, bad end
    end
    return true
end

-- the plain reimplementation of the queries: v1 and v2 share a held clique
-- (a column the table has fixed and deleted keeps its literals in the stored
-- cliques, but is unlinked from them: it has no neighbours)
local function plainCommon(ct, v1, v2)
    if v1.col == v2.col then return false end
    if ct.colDeleted[v1.col] or ct.colDeleted[v2.col] then return false end
    for _, clq in ipairs(heldCliques(ct)) do
        local has1, has2 = false, false
        for _, v in ipairs(clq.lits) do
            if v.col == v1.col and v.val == v1.val then has1 = true end
            if v.col == v2.col and v.val == v2.val then has2 = true end
        end
        if has1 and has2 then return true end
    end
    return false
end

local function checkQueries(ct, ncol)
    local CliqueVar = H.HighsCliqueTable.CliqueVar
    local held = heldCliques(ct)
    for c1 = 0, ncol - 1 do
        for v1 = 0, 1 do
            -- numCliques(v) is the number of held cliques with the literal
            local count = 0
            for _, clq in ipairs(held) do
                for _, v in ipairs(clq.lits) do
                    if v.col == c1 and v.val == v1 then count = count + 1 end
                end
            end
            if ct:numCliques(CliqueVar.new(c1, v1)) ~= count then
                return false, ("numCliques(%d, %d) is %d, the lists say %d"):format(c1, v1,
                    ct:numCliques(CliqueVar.new(c1, v1)), count)
            end
            for c2 = 0, ncol - 1 do
                for v2 = 0, 1 do
                    local a, b = CliqueVar.new(c1, v1), CliqueVar.new(c2, v2)
                    local want = plainCommon(ct, a, b)
                    if ct:haveCommonClique(a, b) ~= want then
                        return false, ("haveCommonClique((%d,%d), (%d,%d))"):format(c1, v1, c2, v2)
                    end
                    if c1 ~= c2 then
                        local id = ct:findCommonCliqueId(a, b)
                        if want ~= (id ~= -1) then return false, "findCommonCliqueId disagrees" end
                        if id ~= -1 then
                            local c = ct.cliques[id]
                            local has1, has2 = false, false
                            for k = c.start, c["end"] - 1 do
                                local v = ct.cliqueentries[k]
                                if v == a then has1 = true end
                                if v == b then has2 = true end
                            end
                            if not (has1 and has2) then return false, "findCommonCliqueId names a clique without both" end
                        end
                    end
                end
            end
        end
    end
    local active = 0
    for _ in ipairs(held) do active = active + 1 end
    if ct:numCliques() ~= active then return false, "numCliques()" end
    return true
end

local function randomPackingSpec(rng, ncol, nrow, withGeneral)
    local spec = { ncol = ncol, lower = {}, upper = {}, integral = {}, rows = {}, sol = {} }
    for j = 1, ncol do
        spec.lower[j], spec.upper[j], spec.integral[j] = 0, 1, true
    end
    if withGeneral then spec.upper[ncol] = 3 end
    for _ = 1, nrow do
        local row = { inds = {}, vals = {}, lower = -kHighsInf }
        local used = {}
        local len = rng.int(2, math.min(ncol, 6))
        local total = 0
        while #row.inds < len do
            local j = rng.int(0, ncol - 1)
            if not used[j] then
                used[j] = true
                row.inds[#row.inds + 1] = j
                local a = rng.int(1, 6)
                if rng.next() < 0.25 then a = -a end
                row.vals[#row.vals + 1] = a
                if a > 0 then total = total + a * spec.upper[j + 1] end
            end
        end
        row.upper = rng.int(1, math.max(1, math.floor(total * 0.6)))
        if rng.next() < 0.15 then row.lower = row.upper end -- an equation now and then
        spec.rows[#spec.rows + 1] = row
    end
    return spec
end

local function collectPoints(spec)
    local points = {}
    forEachFeasible(spec, function(x)
        local copy = {}
        for j = 1, #x do copy[j] = x[j] end
        points[#points + 1] = copy
    end)
    return points
end

--------------------------------------------------------------------------
-- (a) the clique table
--------------------------------------------------------------------------
TEST_CASE("oracle-clique-add-remove-queries", "[oracle_clique]", function()
    -- random sequences of doAddClique / removeClique (with duplicate size-two
    -- cliques and repeated literals) against the plain lists
    local CliqueVar = H.HighsCliqueTable.CliqueVar
    for seed = 1, 40 do
        local rng = Lcg(seed)
        local ncol = rng.int(3, 7)
        local ct = H.HighsCliqueTable.new(ncol)
        for _ = 1, 30 do
            local held = heldCliques(ct)
            if #held > 0 and rng.next() < 0.35 then
                ct:removeClique(held[rng.int(1, #held)].id)
            else
                local len = rng.int(2, math.min(ncol, 4))
                local clq, used = vec(), {}
                while clq.n < len do
                    local col = rng.int(0, ncol - 1)
                    if not used[col] then
                        used[col] = true
                        H.vecPush(clq, CliqueVar.new(col, rng.int(0, 1)))
                    end
                end
                ct:doAddClique(clq, clq.n, rng.next() < 0.2)
            end
            local ok, problem = checkQueries(ct, ncol)
            REQUIRE(ok, ("seed %d: %s"):format(seed, tostring(problem)))
        end
    end
end)

TEST_CASE("oracle-clique-extraction-valid", "[oracle_clique]", function()
    local tried, withCliques = 0, 0
    for seed = 1, 60 do
        local rng = Lcg(1000 + seed)
        local ncol = rng.int(4, 9)
        local spec = randomPackingSpec(rng, ncol, rng.int(1, 4), seed % 3 == 0)
        local points = collectPoints(spec)
        if #points > 0 then
            tried = tried + 1
            local mip = makeMip(spec)
            local ct = mip.mipdata_.cliquetable
            ct:extractCliques(mip)
            if mip.mipdata_.domain:infeasible() then
                REQUIRE(false, ("seed %d: infeasible, but there are %d feasible points"):format(seed, #points))
            end
            if ct:numCliques() > 0 then withCliques = withCliques + 1 end
            local ok, problem = checkCliquesValid(spec, mip, points)
            REQUIRE(ok, ("seed %d after extractCliques: %s"):format(seed, tostring(problem)))
            ok, problem = checkQueries(ct, ncol)
            REQUIRE(ok, ("seed %d after extractCliques: %s"):format(seed, tostring(problem)))

            ct:runCliqueMerging(mip.mipdata_.domain)
            REQUIRE(not mip.mipdata_.domain:infeasible(), ("seed %d: merging made it infeasible"):format(seed))
            ok, problem = checkCliquesValid(spec, mip, points)
            REQUIRE(ok, ("seed %d after runCliqueMerging: %s"):format(seed, tostring(problem)))
            ok, problem = checkQueries(ct, ncol)
            REQUIRE(ok, ("seed %d after runCliqueMerging: %s"):format(seed, tostring(problem)))

            ct:cleanupFixed(mip.mipdata_.domain)
            ok, problem = checkCliquesValid(spec, mip, points)
            REQUIRE(ok, ("seed %d after cleanupFixed: %s"):format(seed, tostring(problem)))
        end
    end
    REQUIRE(tried > 30)
    REQUIRE(withCliques > 10)
end)

TEST_CASE("oracle-clique-rebuild-and-buildFrom", "[oracle_clique]", function()
    -- rebuild (with the identity as the column map) and buildFrom keep every
    -- edge between columns that stay binary, and add none
    local CliqueVar = H.HighsCliqueTable.CliqueVar
    for seed = 1, 40 do
        local rng = Lcg(4000 + seed)
        local ncol = rng.int(4, 9)
        local spec = randomPackingSpec(rng, ncol, rng.int(2, 5), false)
        local points = collectPoints(spec)
        local mip = makeMip(spec)
        local ct = mip.mipdata_.cliquetable
        ct:extractCliques(mip)
        local dom = mip.mipdata_.domain
        local function edges(table)
            local e = {}
            for c1 = 0, ncol - 1 do
                for c2 = c1 + 1, ncol - 1 do
                    for v1 = 0, 1 do
                        for v2 = 0, 1 do
                            if not table.colDeleted[c1] and not table.colDeleted[c2] and dom:isBinary(c1) and
                                dom:isBinary(c2) and table:getSubstitution(c1) == nil and
                                table:getSubstitution(c2) == nil then
                                e[#e + 1] = table:haveCommonClique(CliqueVar.new(c1, v1), CliqueVar.new(c2, v2))
                            else
                                e[#e + 1] = "-"
                            end
                        end
                    end
                end
            end
            return e
        end
        local before = edges(ct)
        local copyInit = H.HighsCliqueTable.new(ncol)
        copyInit:buildFrom({ col_lower_ = dom.col_lower_, col_upper_ = dom.col_upper_ }, ct)
        local identity = H.vecNew(ncol, 0)
        for j = 0, ncol - 1 do identity[j] = j end
        ct:rebuild(ncol, mip.mipdata_.postSolveStack, dom, identity, H.vecNew(#spec.rows, 0))
        local afterRebuild = edges(ct)
        for k = 1, #before do
            if before[k] ~= "-" then
                REQUIRE(afterRebuild[k] == before[k], ("seed %d: rebuild changed edge %d"):format(seed, k))
            end
        end
        local ok, problem = checkCliquesValid(spec, mip, points)
        REQUIRE(ok, ("seed %d after rebuild: %s"):format(seed, tostring(problem)))
        ok, problem = checkQueries(ct, ncol)
        REQUIRE(ok, ("seed %d after rebuild: %s"):format(seed, tostring(problem)))
        ok, problem = checkQueries(copyInit, ncol)
        REQUIRE(ok, ("seed %d after buildFrom: %s"):format(seed, tostring(problem)))
    end
end)

TEST_CASE("oracle-clique-partition-and-cover", "[oracle_clique]", function()
    local CliqueVar = H.HighsCliqueTable.CliqueVar
    for seed = 1, 40 do
        local rng = Lcg(2000 + seed)
        local ncol = rng.int(4, 9)
        local spec = randomPackingSpec(rng, ncol, rng.int(2, 5), false)
        local mip = makeMip(spec)
        local ct = mip.mipdata_.cliquetable
        ct:extractCliques(mip)
        local function freshVars()
            local vars = vec()
            for j = 0, ncol - 1 do
                if not mip.mipdata_.domain:isFixed(j) and ct:getSubstitution(j) == nil then
                    H.vecPush(vars, CliqueVar.new(j, rng.int(0, 1)))
                end
            end
            return vars
        end
        local function sameMultiset(a, b)
            local count = {}
            for i = 0, a.n - 1 do count[a[i]:index()] = (count[a[i]:index()] or 0) + 1 end
            for i = 0, b.n - 1 do count[b[i]:index()] = (count[b[i]:index()] or 0) - 1 end
            for _, c in pairs(count) do if c ~= 0 then return false end end
            return true
        end
        local function checkParts(vars, partitionStart, what)
            REQUIRE(partitionStart[0] == 0 and partitionStart[partitionStart.n - 1] == vars.n, what .. ": the bounds")
            for p = 0, partitionStart.n - 2 do
                for i = partitionStart[p], partitionStart[p + 1] - 1 do
                    for k = i + 1, partitionStart[p + 1] - 1 do
                        REQUIRE(plainCommon(ct, vars[i], vars[k]),
                            ("seed %d %s: part %d is not a clique"):format(seed, what, p))
                    end
                end
            end
        end

        local vars = freshVars()
        local before = H.vecCopy(vars)
        local partitionStart = vec()
        ct:cliquePartition(vars, partitionStart)
        REQUIRE(sameMultiset(before, vars), "cliquePartition must permute")
        checkParts(vars, partitionStart, "cliquePartition")

        vars = freshVars()
        before = H.vecCopy(vars)
        local objective = H.vecNew(ncol, 0.0)
        for j = 0, ncol - 1 do objective[j] = rng.int(-5, 5) end
        partitionStart = vec()
        ct:cliquePartition(objective, vars, partitionStart)
        REQUIRE(sameMultiset(before, vars), "cliquePartition(objective) must permute")
        checkParts(vars, partitionStart, "cliquePartition(objective)")

        vars = freshVars()
        local cover = vec()
        ct:cliqueCover(vars, cover)
        for c = 0, cover.n - 1 do
            local clq = cover[c]
            for i = 0, clq.n - 1 do
                for k = i + 1, clq.n - 1 do
                    REQUIRE(plainCommon(ct, clq[i], clq[k]), ("seed %d: cover clique %d"):format(seed, c))
                end
            end
        end
    end
end)

TEST_CASE("oracle-clique-separation", "[oracle_clique]", function()
    -- separateCliques: every clique cut is valid for the feasible points and
    -- violated by the fractional point
    local found = 0
    for seed = 1, 60 do
        local rng = Lcg(3000 + seed)
        local ncol = rng.int(4, 9)
        local spec = randomPackingSpec(rng, ncol, rng.int(2, 5), false)
        local points = collectPoints(spec)
        local mip = makeMip(spec)
        local ct = mip.mipdata_.cliquetable
        ct:extractCliques(mip)
        if not mip.mipdata_.domain:infeasible() then
            local sol = H.vecNew(ncol, 0.0)
            for j = 0, ncol - 1 do sol[j] = rng.next() end
            local cutpool = FakeCutPool()
            mip.numNonzero = function() return 10 end
            ct:separateCliques(mip, sol, cutpool, 1e-6, ct:getRandgen(), 0)
            for _, cut in ipairs(cutpool.cuts) do
                found = found + 1
                local act = 0
                for k = 1, #cut.inds do act = act + cut.vals[k] * sol[cut.inds[k]] end
                REQUIRE(act > cut.rhs + 1e-6, ("seed %d: clique cut not violated"):format(seed))
                for _, x in ipairs(points) do
                    local a = 0
                    for k = 1, #cut.inds do a = a + cut.vals[k] * x[cut.inds[k] + 1] end
                    REQUIRE(a <= cut.rhs + 1e-9, ("seed %d: clique cut cuts off a feasible point"):format(seed))
                end
            end
            local ok, problem = checkCliquesValid(spec, mip, points)
            REQUIRE(ok, ("seed %d after separateCliques: %s"):format(seed, tostring(problem)))
        end
    end
    REQUIRE(found > 5)
end)

TEST_CASE("oracle-clique-equality-vertex-infeasible", "[oracle_clique]", function()
    -- the two cases of TestMipSolver.cpp (MIP-equality-clique-fixing-to-*),
    -- with the stand-in domain: fixing all but one member of an equality
    -- clique fixes the last one
    local CliqueVar = H.HighsCliqueTable.CliqueVar
    for _, val in ipairs({ 1, 0 }) do
        local spec = { ncol = 5, lower = { 0, 0, 0, 0, 0 }, upper = { 1, 1, 1, 1, 1 },
            integral = { true, true, true, true, true }, rows = {}, sol = {} }
        local mip = makeMip(spec)
        local ct = mip.mipdata_.cliquetable
        local dom = mip.mipdata_.domain
        local clique = vec()
        for j = 0, 4 do H.vecPush(clique, CliqueVar.new(j, val)) end
        ct:doAddClique(clique, 5, true)
        for i = 0, 3 do
            dom:fixCol(i, 1 - val)
            ct:vertexInfeasible(dom, i, val)
        end
        REQUIRE(dom:isFixed(4))
        REQUIRE(dom.col_lower_[4] == val)
    end
end)

--------------------------------------------------------------------------
-- (b) cut generation
--------------------------------------------------------------------------
-- the feasible points of the system for the cut check: integer columns are
-- enumerated; a continuous column (at most one) is checked at both ends of
-- its feasible interval, where the linear cut is largest
local function cutValidAt(spec, rows, cut)
    local cont
    for j = 1, spec.ncol do if not spec.integral[j] then cont = j end end
    local worst = -kHighsInf
    local x = {}
    local function evalCut()
        local a = 0
        for k = 1, #cut.inds do a = a + cut.vals[k] * x[cut.inds[k] + 1] end
        return a
    end
    local function rec(j)
        if j > spec.ncol then
            local lo, hi = 0, 0
            if cont then
                lo, hi = spec.lower[cont], spec.upper[cont]
                x[cont] = 0
            end
            for _, row in ipairs(rows) do
                local act, c = 0, 0
                for k = 1, #row.inds do
                    if cont and row.inds[k] + 1 == cont then
                        c = row.vals[k]
                    else
                        act = act + row.vals[k] * x[row.inds[k] + 1]
                    end
                end
                if c == 0 then
                    if act > row.upper + 1e-9 or act < row.lower - 1e-9 then return end
                else
                    -- row.lower <= act + c * xc <= row.upper
                    local a1, a2 = (row.upper - act) / c, (row.lower - act) / c
                    if c > 0 then
                        hi = math.min(hi, a1)
                        if row.lower > -kHighsInf then lo = math.max(lo, a2) end
                    else
                        lo = math.max(lo, a1)
                        if row.lower > -kHighsInf then hi = math.min(hi, a2) end
                    end
                end
            end
            if cont then
                if lo > hi + 1e-9 then return end
                x[cont] = lo
                worst = math.max(worst, evalCut() - cut.rhs)
                x[cont] = hi
                worst = math.max(worst, evalCut() - cut.rhs)
            else
                worst = math.max(worst, evalCut() - cut.rhs)
            end
            return
        end
        if spec.integral[j] then
            for v = spec.lower[j], spec.upper[j] do
                x[j] = v
                rec(j + 1)
            end
        else
            rec(j + 1)
        end
    end
    rec(1)
    return worst
end

-- a random system with an LP point that is feasible and makes the rows tight
local function randomCutSpec(rng, kind)
    local ncol = rng.int(3, 7)
    local spec = { ncol = ncol, lower = {}, upper = {}, integral = {}, rows = {}, sol = {} }
    for j = 1, ncol do
        spec.lower[j], spec.integral[j] = 0, true
        spec.upper[j] = 1
        if kind == "general" and rng.next() < 0.5 then spec.upper[j] = rng.int(2, 4) end
        spec.sol[j] = rng.next() * spec.upper[j]
        if rng.next() < 0.3 then spec.sol[j] = spec.upper[j] end
        if rng.next() < 0.2 then spec.sol[j] = 0 end
    end
    if kind == "mixed" then
        -- the last column continuous in [0, 6], bounded through a VUB row x <= 6 y on column 0
        spec.integral[ncol] = false
        spec.upper[ncol] = 6
        spec.sol[ncol] = rng.next() * 6 * spec.sol[1]
    end
    local nrow = rng.int(1, 2)
    for _ = 1, nrow do
        local row = { inds = {}, vals = {}, lower = -kHighsInf }
        local act = 0
        for j = 1, ncol do
            if rng.next() < 0.8 then
                local a = rng.int(1, 9)
                if rng.next() < 0.25 then a = -a end
                if kind == "mixed" and j == ncol then a = -rng.int(1, 3) end
                row.inds[#row.inds + 1] = j - 1
                row.vals[#row.vals + 1] = a
                act = act + a * spec.sol[j]
            end
        end
        if #row.inds >= 2 then
            row.upper = act
            spec.rows[#spec.rows + 1] = row
        end
    end
    if kind == "mixed" then
        spec.rows[#spec.rows + 1] = { inds = { ncol - 1, 0 }, vals = { 1, -6 }, lower = -kHighsInf, upper = 0 }
    end
    if #spec.rows == 0 then return nil end
    return spec
end

local function runCutCase(seed, kind, mode)
    local rng = Lcg(seed)
    local spec = randomCutSpec(rng, kind)
    if not spec then return "skip" end
    local mip = makeMip(spec)
    if kind == "mixed" then
        mip.mipdata_.implications:addVUB(spec.ncol - 1, 0, 6.0, 0.0)
    end
    local lprel = FakeLpRelaxation(mip, spec)
    local cutpool = FakeCutPool()
    local translp = H.HighsTransformedLp.new(lprel, mip.mipdata_.implications, mip.mipdata_.domain)
    local cutgen = H.HighsCutGeneration.new(lprel, cutpool)
    local inds, vals, rhs = vec(), vec(), 0
    local rows
    if mode == "single" then
        local r = spec.rows[1]
        inds, vals, rhs = vecFrom(r.inds), vecFrom(r.vals), r.upper
        rows = { r }
        -- the variable bound given to the implications is a row of the system
        if kind == "mixed" then rows[2] = spec.rows[#spec.rows] end
    else
        local agg = H.HighsLpAggregator.new(lprel)
        for r = 0, #spec.rows - 1 do agg:addRow(r, rng.int(1, 3)) end
        agg:getCurrentAggregation(inds, vals, false)
        rhs = 0
        rows = spec.rows
    end
    local found
    found, rhs = cutgen:generateCut(translp, inds, vals, rhs)
    if not found then return "none" end
    local cut = cutpool.cuts[#cutpool.cuts]
    REQUIRE(cut ~= nil, "generateCut said true but added nothing")
    -- violated at the LP point
    local act = 0
    for k = 1, #cut.inds do act = act + cut.vals[k] * spec.sol[cut.inds[k] + 1] end
    REQUIRE(act - cut.rhs > 1e-6, ("seed %d %s %s: the cut is not violated (%g)"):format(seed, kind, mode, act - cut.rhs))
    -- valid at every feasible point of the system it came from
    local worst = cutValidAt(spec, rows, cut)
    REQUIRE(worst <= 1e-6, ("seed %d %s %s: the cut cuts off a feasible point by %g"):format(seed, kind, mode, worst))
    -- the returned row is the cut
    REQUIRE(inds.n == #cut.inds and rhs == cut.rhs, "generateCut returns the cut it added")
    return "cut"
end

for _, kind in ipairs({ "binary", "general", "mixed" }) do
    for _, mode in ipairs({ "single", "aggregated" }) do
        TEST_CASE(("oracle-cut-generation-%s-%s"):format(kind, mode), "[oracle_cut]", function()
            local cuts = 0
            for seed = 1, 150 do
                if runCutCase(seed * 7 + 11, kind, mode) == "cut" then cuts = cuts + 1 end
            end
            REQUIRE(cuts >= 5, ("only %d violated cuts found"):format(cuts))
        end)
    end
end

TEST_CASE("oracle-cut-finalize-and-conflict", "[oracle_cut]", function()
    -- finalizeAndAddCut keeps a valid cut valid; generateConflict derives a
    -- valid inequality from a valid proof
    local finalized, conflicts = 0, 0
    for seed = 1, 120 do
        local rng = Lcg(5000 + seed)
        local spec = randomCutSpec(rng, seed % 2 == 0 and "general" or "binary")
        if spec then
            local mip = makeMip(spec)
            local lprel = FakeLpRelaxation(mip, spec)
            local row = spec.rows[1]

            -- finalizeAndAddCut on the row itself scaled by a random factor
            local cutpool = FakeCutPool()
            local cutgen = H.HighsCutGeneration.new(lprel, cutpool)
            local f = rng.int(1, 5) / 3
            local inds, vals = vecFrom(row.inds), vec()
            for k = 1, #row.vals do H.vecPush(vals, row.vals[k] * f) end
            local ok, rhs = cutgen:finalizeAndAddCut(mip.mipdata_.domain, inds, vals, row.upper * f - 0.5)
            if ok then
                finalized = finalized + 1
                local cut = cutpool.cuts[#cutpool.cuts]
                -- the input was row - 0.5 (tighter than valid): only check it is no tighter than the input relaxed
                local worst = cutValidAt(spec, { { inds = row.inds, vals = row.vals, lower = -kHighsInf,
                    upper = row.upper - 0.5 / f } }, cut)
                REQUIRE(worst <= 1e-6, ("seed %d: finalizeAndAddCut made the cut invalid (%g)"):format(seed, worst))
            end

            -- generateConflict: the proof is the row; the local domain fixes the
            -- columns with positive coefficient to their upper bound
            cutpool = FakeCutPool()
            cutgen = H.HighsCutGeneration.new(lprel, cutpool)
            local lower, upper = {}, {}
            for j = 1, spec.ncol do lower[j], upper[j] = spec.lower[j], spec.upper[j] end
            for k = 1, #row.inds do
                local j = row.inds[k] + 1
                if row.vals[k] > 0 then lower[j] = spec.upper[j] else upper[j] = spec.lower[j] end
            end
            local localdom = FakeDomain(mip, lower, upper)
            local pinds, pvals = vecFrom(row.inds), vecFrom(row.vals)
            local okc = cutgen:generateConflict(localdom, mip.mipdata_.domain, pinds, pvals, row.upper)
            if okc then
                conflicts = conflicts + 1
                local cut = cutpool.cuts[#cutpool.cuts]
                REQUIRE(cut.isConflict == true)
                local worst = cutValidAt(spec, { row }, cut)
                REQUIRE(worst <= 1e-6, ("seed %d: the conflict cuts off a feasible point (%g)"):format(seed, worst))
            end
        end
    end
    REQUIRE(conflicts >= 1)
end)
