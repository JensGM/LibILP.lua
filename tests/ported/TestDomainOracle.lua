-- Not from HiGHS: the port's own check of HighsDomain (package 7), which no
-- HiGHS case reaches before the MIP solver exists.
--
-- The domain is driven through a hand-built table shaped like a
-- HighsMipSolver: model_ is a real H.HighsLp, mipdata_ holds exactly what
-- HighsDomain, HighsCutPool and HighsConflictPool read (feastol, epsilon,
-- upper_limit, the row-wise copy ARstart_/ARindex_/ARvalue_, ...); the
-- classes of other packages it calls (clique table, implications, node
-- queue, debug solution, pseudocosts) are stand-ins that do nothing.
--
-- Small pure integer programs are solved by enumerating their integer points,
-- and every result of the domain is checked against that enumeration:
--   - a bound the domain derives never cuts off a feasible point;
--   - infeasibility is reported only when no point exists;
--   - backtracking restores the bounds exactly;
--   - a conflict found by conflict analysis is satisfied by no feasible point.
local H = dofile("tests/load.lua")()
-- package 7 is not in LibILP.toc yet: its files are loaded by name
dofile("tests/load.lua")("util/HighsSplay", "mip/HighsDomainChange", "mip/HighsDynamicRowMatrix", "mip/HighsCutPool",
    "mip/HighsConflictPool", "mip/HighsObjectiveFunction", "mip/HighsDomain")

local vec, vecNew, vecPush = H.vec, H.vecNew, H.vecPush
local inf = H.kHighsInf
local kLower, kUpper = H.HighsBoundType.kLower, H.HighsBoundType.kUpper
local Reason = H.HighsDomain.Reason

-- does nothing, whatever is called on it
local nothing = setmetatable({}, { __index = function() return function() end end })

-- the MIP of the dense matrix A (rows of Lua lists), all columns integer
local function makeMip(A, rowLower, rowUpper, colLower, colUpper, cost)
    local numRow, numCol = #A, #colLower
    local lp = H.HighsLp.new()
    lp.num_col_, lp.num_row_ = numCol, numRow
    lp.col_lower_ = H.vecFrom(colLower)
    lp.col_upper_ = H.vecFrom(colUpper)
    lp.row_lower_ = H.vecFrom(rowLower)
    lp.row_upper_ = H.vecFrom(rowUpper)
    lp.col_cost_ = cost and H.vecFrom(cost) or vecNew(numCol, 0)
    lp.integrality_ = vecNew(numCol, H.HighsVarType.kInteger)
    local m = lp.a_matrix_
    m.num_col_, m.num_row_ = numCol, numRow
    m.start_, m.index_, m.value_ = vec(0), vec(), vec()
    for j = 1, numCol do
        for i = 1, numRow do
            if A[i][j] ~= 0 then
                vecPush(m.index_, i - 1)
                vecPush(m.value_, A[i][j])
            end
        end
        vecPush(m.start_, m.index_.n)
    end

    local mipsolver = { model_ = lp, submip = false }
    function mipsolver:numCol() return self.model_.num_col_ end
    function mipsolver:numRow() return self.model_.num_row_ end
    function mipsolver:numNonzero() return self.model_.a_matrix_:numNz() end
    function mipsolver:rowLower(i) return self.model_.row_lower_[i] end
    function mipsolver:rowUpper(i) return self.model_.row_upper_[i] end
    function mipsolver:variableType(i) return self.model_.integrality_[i] end
    function mipsolver:isColIntegral(i) return self.model_.integrality_[i] ~= H.HighsVarType.kContinuous end
    function mipsolver:isColContinuous(i) return self.model_.integrality_[i] == H.HighsVarType.kContinuous end

    local mipdata = {
        feastol = 1e-6,
        epsilon = 1e-9,
        upper_limit = inf,
        ARstart_ = vec(), ARindex_ = vec(), ARvalue_ = vec(),
        integral_cols = vec(),
        detectSymmetries = false,
        debugSolution = nothing,
        cliquetable = nothing,
        implications = nothing,
        nodequeue = { numNodesUp = function() return 0 end, numNodesDown = function() return 0 end },
    }
    H.highsSparseTranspose(numRow, numCol, m.start_, m.index_, m.value_, mipdata.ARstart_, mipdata.ARindex_,
        mipdata.ARvalue_)
    for j = 0, numCol - 1 do vecPush(mipdata.integral_cols, j) end
    function mipdata:getDomain() return self.domain end
    function mipdata:getCutPool() return self.cutpool end
    function mipdata:getConflictPool() return self.conflictPool end
    function mipdata:parallelLockActive() return false end
    function mipdata:getRow(row)
        local start = self.ARstart_[row]
        return self.ARstart_[row + 1] - start, self.ARindex_, self.ARvalue_, start
    end
    mipsolver.mipdata_ = mipdata
    return mipsolver
end

-- the feasible integer points of the MIP (within the model's bounds) that
-- also satisfy keep(x), x a Lua list
local function feasiblePoints(mipsolver, keep)
    local lp = mipsolver.model_
    local n = lp.num_col_
    local points = {}
    local x = {}
    local function rec(j)
        if j > n then
            for i = 0, lp.num_row_ - 1 do
                local act = 0
                for k = 1, n do
                    -- the row from the column-wise matrix
                    local m = lp.a_matrix_
                    for p = m.start_[k - 1], m.start_[k] - 1 do
                        if m.index_[p] == i then act = act + m.value_[p] * x[k] end
                    end
                end
                if act < lp.row_lower_[i] - 1e-9 or act > lp.row_upper_[i] + 1e-9 then return end
            end
            if keep and not keep(x) then return end
            local copy = {}
            for k = 1, n do copy[k] = x[k] end
            points[#points + 1] = copy
            return
        end
        for v = lp.col_lower_[j - 1], lp.col_upper_[j - 1] do
            x[j] = v
            rec(j + 1)
        end
    end
    rec(1)
    return points
end

-- the domain's bounds keep every point, and it is infeasible only without points
local function checkSound(domain, points, what)
    if domain:infeasible() then
        CHECK(#points == 0, what .. ": infeasible, but a point exists")
        return
    end
    for _, x in ipairs(points) do
        for j = 1, #x do
            if x[j] < domain.col_lower_[j - 1] - 1e-9 or x[j] > domain.col_upper_[j - 1] + 1e-9 then
                CHECK(false, ("%s: point cut off at column %d: %g not in [%g, %g]"):format(what, j - 1, x[j],
                    domain.col_lower_[j - 1], domain.col_upper_[j - 1]))
                return
            end
        end
    end
end

-- the activities kept by the domain are those computed from scratch
local function checkActivities(domain, mipsolver, what)
    local md = mipsolver.mipdata_
    for i = 0, mipsolver:numRow() - 1 do
        local ninf, act = domain:computeMinActivity(md.ARstart_[i], md.ARstart_[i + 1], md.ARindex_, md.ARvalue_)
        CHECK(ninf == domain.activitymininf_[i], what .. ": min activity infinities")
        if ninf == 0 then CHECK(math.abs(act:double() - domain.activitymin_[i]:double()) <= 1e-9, what .. ": min activity") end
        ninf, act = domain:computeMaxActivity(md.ARstart_[i], md.ARstart_[i + 1], md.ARindex_, md.ARvalue_)
        CHECK(ninf == domain.activitymaxinf_[i], what .. ": max activity infinities")
        if ninf == 0 then CHECK(math.abs(act:double() - domain.activitymax_[i]:double()) <= 1e-9, what .. ": max activity") end
    end
end

local function snapshot(domain)
    return H.vecCopy(domain.col_lower_), H.vecCopy(domain.col_upper_)
end

local function sameBounds(domain, lower, upper)
    return H.vecEqual(domain.col_lower_, lower) and H.vecEqual(domain.col_upper_, upper)
end

-- a random small pure integer program
local function randomMip(rng, withCost)
    local numCol = rng:integer(2, 5)
    local numRow = rng:integer(1, 4)
    local colLower, colUpper, cost = {}, {}, {}
    for j = 1, numCol do
        colLower[j] = rng:integer(-2, 1)
        colUpper[j] = colLower[j] + rng:integer(0, 4)
        cost[j] = rng:integer(-3, 4)
    end
    local A, rowLower, rowUpper = {}, {}, {}
    for i = 1, numRow do
        A[i] = {}
        local act = 0
        for j = 1, numCol do
            A[i][j] = rng:integer(0, 3) == 0 and 0 or rng:integer(-3, 4)
            act = act + A[i][j] * (colLower[j] + rng:integer(0, colUpper[j] - colLower[j] + 1))
        end
        local kind = rng:integer(0, 4)
        rowLower[i] = (kind == 0 or kind == 2) and act - rng:integer(0, 3) or -inf
        rowUpper[i] = (kind == 1 or kind == 2) and act + rng:integer(0, 3) or inf
        if kind == 3 then rowLower[i], rowUpper[i] = act, act end
        if rng:integer(0, 6) == 0 then rowUpper[i] = act - rng:integer(1, 8) end -- maybe infeasible
    end
    return makeMip(A, rowLower, rowUpper, colLower, colUpper, withCost and cost or nil)
end

local function newGlobalDomain(mipsolver)
    local domain = H.HighsDomain.new(mipsolver)
    mipsolver.mipdata_.domain = domain
    domain:computeRowActivities()
    return domain
end

-- adds three random cuts that hold at every point: a x <= max over the points
local function addValidCuts(rng, mipsolver, cutpool, points)
    if #points == 0 then return end
    for _ = 1, 3 do
        local cinds, cvals = vec(), vec()
        for j = 0, mipsolver:numCol() - 1 do
            local a = rng:integer(-2, 3)
            if a ~= 0 then
                vecPush(cinds, j)
                vecPush(cvals, a)
            end
        end
        if cinds.n > 0 then
            local rhs = -inf
            for _, x in ipairs(points) do
                local act = 0
                for k = 0, cinds.n - 1 do act = act + cvals[k] * x[cinds[k] + 1] end
                rhs = math.max(rhs, act)
            end
            cutpool:addCut(mipsolver, cinds, cvals, cinds.n, rhs, true, true, false)
        end
    end
end

-- the points that also satisfy the bound changes made so far (and keep(x) if given)
local function pointsWithin(mipsolver, changes, keep)
    return feasiblePoints(mipsolver, function(x)
        for _, c in ipairs(changes) do
            local v = x[c.column + 1]
            if c.boundtype == kLower and v < c.boundval then return false end
            if c.boundtype == kUpper and v > c.boundval then return false end
        end
        return not keep or keep(x)
    end)
end

TEST_CASE("domain-propagation-known", "[domain_oracle]", function()
    -- x0 + x1 <= 1, binaries: fixing x0 to 1 fixes x1 to 0
    local mipsolver = makeMip({ { 1, 1 } }, { -inf }, { 1 }, { 0, 0 }, { 1, 1 })
    local domain = newGlobalDomain(mipsolver)
    REQUIRE(domain:propagate() == false or not domain:infeasible())
    domain:changeBound(kLower, 0, 1.0, Reason.branching())
    domain:propagate()
    REQUIRE_FALSE(domain:infeasible())
    CHECK(domain.col_upper_[1] == 0)
    CHECK(domain:getDomainChangeStack().n == 2)
    CHECK(domain:getDomainChangeReason()[1].type == Reason.kModelRowUpper)
    -- undone exactly
    local back = domain:backtrack()
    CHECK(back.column == 0 and back.boundtype == kLower and back.boundval == 1)
    CHECK(domain.col_lower_[0] == 0 and domain.col_upper_[1] == 1)
    CHECK(domain:getDomainChangeStack().n == 0)

    -- 2 x0 + 3 x1 >= 7 with x in [0, 2]: x1 >= 1 and, from x1 <= 2, x0 >= 1
    mipsolver = makeMip({ { 2, 3 } }, { 7 }, { inf }, { 0, 0 }, { 2, 2 })
    domain = newGlobalDomain(mipsolver)
    domain:propagate()
    REQUIRE_FALSE(domain:infeasible())
    CHECK(domain.col_lower_[0] == 1)
    CHECK(domain.col_lower_[1] == 1)

    -- x0 + x1 >= 3 with binaries: infeasible
    mipsolver = makeMip({ { 1, 1 } }, { 3 }, { inf }, { 0, 0 }, { 1, 1 })
    domain = newGlobalDomain(mipsolver)
    domain:propagate()
    CHECK(domain:infeasible() or (domain.col_lower_[0] > domain.col_upper_[0]))
end)

TEST_CASE("domain-propagation-sound", "[domain_oracle]", function()
    local rng = H.HighsRandom.new(11)
    for instance = 1, 300 do
        local mipsolver = randomMip(rng)
        local domain = newGlobalDomain(mipsolver)
        domain:propagate()
        checkSound(domain, feasiblePoints(mipsolver), "instance " .. instance)
        if not domain:infeasible() then checkActivities(domain, mipsolver, "instance " .. instance) end
    end
end)

-- branches on random columns, checks every node, and backtracks
local function dive(rng, mipsolver, domain, changes, depth, what, keep)
    if depth == 0 or domain:infeasible() then return end
    local before_lower, before_upper = snapshot(domain)
    local stackSize = domain:getNumDomainChanges()
    local col = rng:integer(0, mipsolver:numCol())
    if domain:isFixed(col) then return end
    local lb, ub = domain.col_lower_[col], domain.col_upper_[col]
    local v = lb + rng:integer(0, ub - lb)
    local change
    if rng:bit() == 1 then
        change = H.HighsDomainChange.new(v, col, kUpper)
    else
        change = H.HighsDomainChange.new(v + 1, col, kLower)
    end
    domain:changeBound(change, Reason.branching())
    if not domain:infeasible() then domain:propagate() end
    changes[#changes + 1] = change
    checkSound(domain, pointsWithin(mipsolver, changes, keep), what .. " depth " .. #changes)

    dive(rng, mipsolver, domain, changes, depth - 1, what, keep)

    local back = domain:backtrack()
    CHECK(back:equal(change), what .. ": backtrack returns the branching")
    CHECK_FALSE(domain:infeasible(), what .. ": infeasible after backtrack")
    CHECK(sameBounds(domain, before_lower, before_upper), what .. ": bounds restored exactly")
    CHECK(domain:getNumDomainChanges() == stackSize, what .. ": stack restored")
    checkActivities(domain, mipsolver, what .. " after backtrack")
    changes[#changes] = nil
end

TEST_CASE("domain-branch-backtrack", "[domain_oracle]", function()
    local rng = H.HighsRandom.new(5)
    for instance = 1, 150 do
        local mipsolver = randomMip(rng)
        local global = newGlobalDomain(mipsolver)
        local model_lower, model_upper = snapshot(global)
        global:propagate()
        if not global:infeasible() then
            local global_lower, global_upper = snapshot(global)
            local localdom = global:copy()
            for _ = 1, 3 do dive(rng, mipsolver, localdom, {}, 4, "instance " .. instance) end
            -- the global domain is not touched by the local one
            CHECK(sameBounds(global, global_lower, global_upper), "global domain unchanged")
            -- backtrackToGlobal undoes the whole stack, the copied global
            -- propagation too: back to the model's bounds
            localdom:changeBound(kUpper, 0, localdom.col_lower_[0], Reason.branching())
            localdom:propagate()
            localdom:backtrackToGlobal()
            CHECK(sameBounds(localdom, model_lower, model_upper), "backtrackToGlobal restores the bounds")
            CHECK(localdom:getNumDomainChanges() == 0)
            checkActivities(localdom, mipsolver, "after backtrackToGlobal")
            localdom:destroy()
        end
    end
end)

TEST_CASE("domain-cutpool-propagation", "[domain_oracle]", function()
    -- the cut x0 + x1 <= 1 on three binaries with the row x0 + x1 + x2 <= 3
    local mipsolver = makeMip({ { 1, 1, 1 } }, { -inf }, { 3 }, { 0, 0, 0 }, { 1, 1, 1 })
    local cutpool = H.HighsCutPool.new(3, 10, 100, 0)
    mipsolver.mipdata_.cutpool = cutpool
    local domain = newGlobalDomain(mipsolver)
    domain:addCutpool(cutpool)
    CHECK(cutpool.propagationDomains.n == 1)
    local inds, vals = vec(1, 0), vec(1.0, 1.0)
    local cut = cutpool:addCut(mipsolver, inds, vals, 2, 1.0, true, true, false)
    REQUIRE(cut == 0)
    CHECK(inds[0] == 0 and inds[1] == 1) -- sorted in place
    -- a duplicate is refused
    CHECK(cutpool:addCut(mipsolver, vec(0, 1), vec(2.0, 2.0), 2, 2.0, true, true, false) == -1)
    local len, cutinds, cutvals, offset = cutpool:getCut(cut)
    CHECK(len == 2 and cutinds[offset] == 0 and cutvals[offset + 1] == 1.0)
    domain:changeBound(kLower, 1, 1.0, Reason.branching())
    domain:propagate()
    REQUIRE_FALSE(domain:infeasible())
    CHECK(domain.col_upper_[0] == 0)
    CHECK(domain:getDomainChangeReason()[1].type == 0) -- Reason::cut(0, 0)
    CHECK(domain:getMinCutActivity(cutpool, cut) == 1)
    domain:backtrack()
    CHECK(domain.col_upper_[0] == 1)

    -- random valid cuts keep the propagation sound
    local rng = H.HighsRandom.new(17)
    for instance = 1, 100 do
        mipsolver = randomMip(rng)
        local points = feasiblePoints(mipsolver)
        cutpool = H.HighsCutPool.new(mipsolver:numCol(), 10, 100, 0)
        mipsolver.mipdata_.cutpool = cutpool
        domain = newGlobalDomain(mipsolver)
        domain:addCutpool(cutpool)
        addValidCuts(rng, mipsolver, cutpool, points)
        domain:propagate()
        checkSound(domain, points, "cuts, instance " .. instance)
        if not domain:infeasible() then
            local localdom = domain:copy()
            CHECK(cutpool.propagationDomains.n == 2)
            dive(rng, mipsolver, localdom, {}, 4, "cuts, instance " .. instance)
            localdom:destroy()
            CHECK(cutpool.propagationDomains.n == 1)
        end
    end
end)

TEST_CASE("domain-conflictpool-propagation", "[domain_oracle]", function()
    -- the conflict {x0 >= 1, x1 >= 1}: not both
    local mipsolver = makeMip({ { 1, 1, 1 } }, { -inf }, { 3 }, { 0, 0, 0 }, { 1, 1, 1 })
    local conflictPool = H.HighsConflictPool.new(10, 100)
    mipsolver.mipdata_.conflictPool = conflictPool
    local domain = newGlobalDomain(mipsolver)
    domain:addConflictPool(conflictPool)
    conflictPool:addConflictFromOtherPool(vec(H.HighsDomainChange.new(1.0, 0, kLower),
        H.HighsDomainChange.new(1.0, 1, kLower)), 2)
    domain:changeBound(kLower, 0, 1.0, Reason.branching())
    domain:propagate()
    REQUIRE_FALSE(domain:infeasible())
    CHECK(domain.col_upper_[1] == 0)
    CHECK(domain:getDomainChangeReason()[1].type == 0) -- Reason::cut(numCutpools + 0, 0)
    domain:backtrack()
    CHECK(domain.col_upper_[1] == 1)
    -- both at once: infeasible
    domain:changeBound(kLower, 0, 1.0, Reason.branching())
    domain:changeBound(kLower, 1, 1.0, Reason.branching())
    domain:propagate()
    CHECK(domain:infeasible())
    domain:backtrack()
    domain:backtrack()
    CHECK_FALSE(domain:infeasible())
    CHECK(domain.col_lower_[0] == 0 and domain.col_lower_[1] == 0)
    -- a deleted conflict no longer propagates
    conflictPool:removeConflict(0)
    domain:changeBound(kLower, 0, 1.0, Reason.branching())
    domain:propagate()
    CHECK(domain.col_upper_[1] == 1)
end)

TEST_CASE("domain-objective-propagation", "[domain_oracle]", function()
    local rng = H.HighsRandom.new(23)
    for instance = 1, 200 do
        local mipsolver = randomMip(rng, true)
        local points = feasiblePoints(mipsolver)
        local cost = mipsolver.model_.col_cost_
        local function objective(x)
            local obj = 0
            for j = 1, #x do obj = obj + cost[j - 1] * x[j] end
            return obj
        end
        local best = inf
        for _, x in ipairs(points) do best = math.min(best, objective(x)) end
        -- a cutoff at or a little above the best point (costs are whole numbers)
        local upper = best == inf and rng:integer(-5, 5) + 0.5 or best + rng:integer(0, 3) + 0.5
        mipsolver.mipdata_.upper_limit = upper
        mipsolver.mipdata_.objectiveFunction = H.HighsObjectiveFunction.new(mipsolver)
        local domain = newGlobalDomain(mipsolver)
        domain:setupObjectivePropagation()
        domain:propagate()
        local kept = {}
        for _, x in ipairs(points) do
            if objective(x) <= upper then kept[#kept + 1] = x end
        end
        checkSound(domain, kept, "objective, instance " .. instance)
        if not domain:infeasible() then
            local lb = domain:getObjectiveLowerBound()
            for _, x in ipairs(kept) do
                local inside = true
                for j = 1, #x do
                    inside = inside and x[j] >= domain.col_lower_[j - 1] and x[j] <= domain.col_upper_[j - 1]
                end
                if inside then CHECK(objective(x) >= lb - 1e-9, "objective lower bound") end
            end
            local localdom = domain:copy()
            dive(rng, mipsolver, localdom, {}, 3, "objective, instance " .. instance,
                function(x) return objective(x) <= upper end)
            localdom:destroy()
        end
    end
end)

TEST_CASE("domain-conflict-analysis", "[domain_oracle]", function()
    local rng = H.HighsRandom.new(31)
    local pseudocost = nothing
    local analysed, found = 0, 0
    for instance = 1, 600 do
        local mipsolver = randomMip(rng)
        local points = feasiblePoints(mipsolver)
        local conflictPool = H.HighsConflictPool.new(10, 1000)
        mipsolver.mipdata_.conflictPool = conflictPool
        local global = newGlobalDomain(mipsolver)
        -- valid cuts on half of the instances, so that cuts are reasons too
        if instance % 2 == 0 then
            local cutpool = H.HighsCutPool.new(mipsolver:numCol(), 10, 100, 0)
            mipsolver.mipdata_.cutpool = cutpool
            global:addCutpool(cutpool)
            addValidCuts(rng, mipsolver, cutpool, points)
        end
        global:addConflictPool(conflictPool)
        global:propagate()
        if not global:infeasible() then
            local localdom = global:copy()
            -- branch until infeasible; half of the branchings take their value
            -- from the global bounds, so that they may contradict what the
            -- local propagation derived
            for _ = 1, 8 do
                local col = rng:integer(0, mipsolver:numCol())
                local dom = rng:bit() == 1 and global or localdom
                if not dom:isFixed(col) then
                    local lb, ub = dom.col_lower_[col], dom.col_upper_[col]
                    local v = lb + rng:integer(0, ub - lb)
                    if rng:bit() == 1 then
                        localdom:changeBound(kUpper, col, v, Reason.branching())
                    else
                        localdom:changeBound(kLower, col, v + 1, Reason.branching())
                    end
                    if not localdom:infeasible() then localdom:propagate() end
                    if localdom:infeasible() then break end
                end
            end
            -- still feasible: contradict a bound that the local domain derived
            if not localdom:infeasible() then
                for col = 0, mipsolver:numCol() - 1 do
                    if localdom.col_lower_[col] > global.col_lower_[col] then
                        localdom:changeBound(kUpper, col, localdom.col_lower_[col] - 1, Reason.branching())
                        break
                    elseif localdom.col_upper_[col] < global.col_upper_[col] then
                        localdom:changeBound(kLower, col, localdom.col_upper_[col] + 1, Reason.branching())
                        break
                    end
                end
            end
            if localdom:infeasible() then
                analysed = analysed + 1
                local before = conflictPool:getNumConflicts()
                localdom:conflictAnalysis(conflictPool, global, pseudocost)
                found = found + conflictPool:getNumConflicts() - before
                -- every conflict excludes every feasible point
                local ranges = conflictPool:getConflictRanges()
                local entries = conflictPool:getConflictEntryVector()
                for c = 0, ranges.n - 1 do
                    if ranges[c].first ~= -1 then
                        for _, x in ipairs(points) do
                            local all = true
                            for k = ranges[c].first, ranges[c].second - 1 do
                                local e = entries[k]
                                local v = x[e.column + 1]
                                if (e.boundtype == kLower and v < e.boundval) or (e.boundtype == kUpper and v > e.boundval) then
                                    all = false
                                end
                            end
                            CHECK_FALSE(all, ("instance %d: conflict %d holds at a feasible point"):format(instance, c))
                        end
                    end
                end
                localdom:backtrackToGlobal()
                CHECK_FALSE(localdom:infeasible())
            end
            localdom:destroy()
            -- the conflicts propagate soundly in a fresh copy of the global domain
            local again = global:copy()
            again:propagate()
            checkSound(again, points, "conflicts, instance " .. instance)
            again:destroy()
        end
    end
    -- the analysis did run and found conflicts
    CHECK(analysed > 20, "analysed " .. analysed)
    CHECK(found > 0, "found " .. found)
end)

TEST_CASE("domain-copy-assign", "[domain_oracle]", function()
    local mipsolver = makeMip({ { 1, 1, 1 } }, { -inf }, { 2 }, { 0, 0, 0 }, { 1, 1, 1 })
    local cutpool = H.HighsCutPool.new(3, 10, 100, 0)
    local conflictPool = H.HighsConflictPool.new(10, 100)
    mipsolver.mipdata_.cutpool = cutpool
    mipsolver.mipdata_.conflictPool = conflictPool
    local global = newGlobalDomain(mipsolver)
    global:addCutpool(cutpool)
    global:addConflictPool(conflictPool)
    local a = global:copy()
    local b = global:copy()
    CHECK(cutpool.propagationDomains.n == 3 and conflictPool.propagationDomains.n == 3)
    a:changeBound(kLower, 0, 1.0, Reason.branching())
    a:changeBound(kLower, 1, 1.0, Reason.branching())
    a:propagate()
    CHECK(a.col_upper_[2] == 0)
    CHECK(global.col_upper_[2] == 1)
    -- b = a
    b:assign(a)
    CHECK(b.col_upper_[2] == 0 and b:getNumDomainChanges() == a:getNumDomainChanges())
    CHECK(cutpool.propagationDomains.n == 3 and conflictPool.propagationDomains.n == 3)
    CHECK(b.cutpoolpropagation[0].domain == b and b.conflictPoolPropagation[0].domain == b)
    b:backtrack()
    CHECK(b.col_lower_[1] == 0 and a.col_lower_[1] == 1)
    a:destroy()
    b:destroy()
    CHECK(cutpool.propagationDomains.n == 1 and conflictPool.propagationDomains.n == 1)
end)
