-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsPrimalHeuristics.cpp and HighsPrimalHeuristics.h, HiGHS 1.16.0. MIT licence.
--
-- The primal heuristics of the MIP solver: RENS, RINS, root reduced cost,
-- the feasibility pump, central rounding, randomized rounding, shifting,
-- ZI round, and the sub-MIP solve they share.
--
--   H.HighsPrimalHeuristics.new(mipsolver)
--   ok, maxfixingrate, targetdepth = heuristics:subMipShouldRetry(worker, heur, fixingrate,
--       maxfixingrate, targetdepth)     (the double& and HighsInt& are passed in and returned)
--   heuristics:solveSubMip(worker, lp, basis, fixingRate, colLower, colUpper, maxleaves,
--       maxnodes, stallnodes)            (colLower and colUpper are copied, as C++ takes them by value)
--
-- Differences in form:
--   - What the C++ writes through the int64_t& of worker.getHeurLpIterations()
--     is written to worker.heur_stats.lp_iterations (mip/HighsMipWorker.lua).
--   - A HighsDomain copied by value (`HighsDomain localdom = worker.getGlobalDomain()`)
--     is dom:copy(), and dom:destroy() is called where the C++ object goes out
--     of scope (mip/HighsDomain.lua); for a HighsSearch made here that is
--     HighsSearch:destroy() if the class has one, otherwise the destroy() of
--     its local domain, which is what ~HighsSearch does.
--   - `goto retry` in RENS and RINS is a loop around the part from the label.
--   - pdqsort is a stable sort: the orders of the sorts in setupIntCols, RENS
--     and RINS are total (they end on a hash or the column); that of the
--     lurking bounds in rootReducedCost (by the cutoff bound) is not, and
--     bounds of equal cutoff stay in the order getLurkingBounds gives them.
--     std::partition in RINS is the algorithm of libstdc++ for bidirectional
--     iterators.
--   - HighsHashHelpers::hash(uint64_t) is HighsHashHelpers.hash_u64 of its
--     two halves.
--   - The std::unordered_set of reference points in the feasibility pump is a
--     Lua table keyed by the points written as strings (they are integers).
--   - The std::unordered_map shift_iterations_set of shifting is a Lua table.
--   - getInfeasibleRows returns tuples with std::get<0..2> at [0], [1], [2]
--     (mip/HighsMipSolverData.lua).
--   - The profiling (mipsolver.profiling_: solveCall, start, stop, running,
--     setSubMip, the printf of sub_solver_) is dropped; setProfiling is still
--     called with what mipsolver.profiling_ holds. mipsolver.timer_ reads 0
--     when there is no timer.
--   - fractionality(x, &rounded) is H.fractionality(x), which returns both.
local H = LibILP.highs

local vec, vecNew, vecPush, vecClear, vecResize, vecCopy = H.vec, H.vecNew, H.vecPush, H.vecClear, H.vecResize,
    H.vecCopy
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local HighsCDouble = H.HighsCDouble
local HighsVarType = H.HighsVarType
local HighsModelStatus = H.HighsModelStatus
local ObjSense = H.ObjSense
local hash_u64 = H.HighsHashHelpers.hash_u64
local fractionality = H.fractionality
local math_abs, math_max, math_floor, math_ceil = math.abs, math.max, math.floor, math.ceil
local stdmin, stdmax = H.stdmin, H.stdmax
local setmetatable, rawequal = setmetatable, rawequal
local table_sort, table_concat = table.sort, table.concat

local TWO32 = 4294967296

-- a name of another part of the port, read when it is used
local function need(name)
    local found = H[name]
    if found == nil then H.notPorted(name) end
    return found
end

local function reasonBranching()
    local HighsDomain = H.HighsDomain
    if not HighsDomain or not HighsDomain.Reason or not HighsDomain.Reason.branching then
        H.notPorted("HighsDomain::Reason::branching")
    end
    return HighsDomain.Reason.branching()
end

local function lpStatus()
    local HighsLpRelaxation = H.HighsLpRelaxation
    if not HighsLpRelaxation or not HighsLpRelaxation.Status then H.notPorted("HighsLpRelaxation::Status") end
    return HighsLpRelaxation.Status
end

-- timer_.read(): a timer that is not there reads 0
local function timerRead(timer)
    if timer then return timer:read() end
    return 0
end

-- worker.getHeurLpIterations() += value
local function addHeurLpIterations(worker, value)
    worker.heur_stats.lp_iterations = worker.heur_stats.lp_iterations + value
end

-- ~HighsSearch where the C++ object goes out of scope: it destroys the
-- search's local domain (HighsSearch:destroy() if the class has one)
local function releaseSearch(heur)
    if heur.destroy then
        heur:destroy()
    else
        local localdom = heur:getLocalDomain()
        if localdom.destroy then localdom:destroy() end
    end
end

-- a stable sort of v[first .. last - 1] by less
local function sortRange(v, first, last, less)
    local list = {}
    for i = first, last - 1 do list[#list + 1] = { v[i], i } end
    table_sort(list, function(a, b)
        if less(a[1], b[1]) then return true end
        if less(b[1], a[1]) then return false end
        return a[2] < b[2]
    end)
    for k = 1, #list do v[first + k - 1] = list[k][1] end
end

-- std::partition(v.begin() + first, v.begin() + last, pred) of libstdc++
local function partitionRange(v, first, last, pred)
    while true do
        while true do
            if first == last then return first end
            if pred(v[first]) then
                first = first + 1
            else
                break
            end
        end
        last = last - 1
        while true do
            if first == last then return first end
            if not pred(v[last]) then
                last = last - 1
            else
                break
            end
        end
        v[first], v[last] = v[last], v[first]
        first = first + 1
    end
end

-- intcols.erase(std::remove_if(..., isFixed in the global domain), end)
local function removeFixed(intcols, globaldom)
    local out = 0
    for k = 0, intcols.n - 1 do
        local i = intcols[k]
        if not globaldom:isFixed(i) then
            intcols[out] = i
            out = out + 1
        end
    end
    vecResize(intcols, out)
end

-- HighsHashHelpers::hash((uint64_t(col) << 32) + size)
local function hashColSize(col, size) return hash_u64(col % TWO32, size) end

local HighsPrimalHeuristics = {}
HighsPrimalHeuristics.__index = HighsPrimalHeuristics
H.HighsPrimalHeuristics = HighsPrimalHeuristics

function HighsPrimalHeuristics.new(mipsolver)
    return setmetatable({
        mipsolver = mipsolver,
        intcols = vec(),
        successObservations = 0.0,
        numSuccessObservations = 0,
        infeasObservations = 0.0,
        numInfeasObservations = 0,
        randgen = need("HighsRandom").new(mipsolver.options_mip_.random_seed),
    }, HighsPrimalHeuristics)
end

function HighsPrimalHeuristics:subMipShouldRetry(worker, heur, fixingrate, maxfixingrate, targetdepth)
    local mipdata = self.mipsolver.mipdata_
    local new_lp_iterations = worker:getHeurLpIterations() + heur:getLocalLpIterations()
    if new_lp_iterations + mipdata.heuristic_lp_iterations >
        100000 + math_floor((mipdata.total_lp_iterations - mipdata.heuristic_lp_iterations - mipdata.sb_lp_iterations) / 2) then
        worker.heur_stats.lp_iterations = new_lp_iterations
        return false, maxfixingrate, targetdepth
    end

    targetdepth = math_floor(heur:getCurrentDepth() / 2)
    if targetdepth <= 1 or worker.search_ptr_:checkLimits() then
        worker.heur_stats.lp_iterations = new_lp_iterations
        return false, maxfixingrate, targetdepth
    end
    maxfixingrate = fixingrate * 0.5
    return true, maxfixingrate, targetdepth
end

function HighsPrimalHeuristics:setupIntCols()
    local mipdata = self.mipsolver.mipdata_
    self.intcols = vecCopy(mipdata.integer_cols)
    local intcols = self.intcols
    local feastol = mipdata.feastol
    local uplocks, downlocks = mipdata.uplocks, mipdata.downlocks
    local cliquetable = mipdata.cliquetable

    sortRange(intcols, 0, intcols.n, function(c1, c2)
        local lockScore1 = (feastol + uplocks[c1]) * (feastol + downlocks[c1])

        local lockScore2 = (feastol + uplocks[c2]) * (feastol + downlocks[c2])

        if lockScore1 > lockScore2 then return true end
        if lockScore2 > lockScore1 then return false end

        local cliqueScore1 = (feastol + cliquetable:getNumImplications(c1, 1)) *
            (feastol + cliquetable:getNumImplications(c1, 0))

        local cliqueScore2 = (feastol + cliquetable:getNumImplications(c2, 1)) *
            (feastol + cliquetable:getNumImplications(c2, 0))

        -- std::make_tuple(cliqueScore1, hash(uint64_t(c1)), c1) > std::make_tuple(cliqueScore2, hash(uint64_t(c2)), c2)
        if cliqueScore1 ~= cliqueScore2 then return cliqueScore1 > cliqueScore2 end
        local h1hi, h1lo = hash_u64(0, c1)
        local h2hi, h2lo = hash_u64(0, c2)
        if h1hi ~= h2hi then return h1hi > h2hi end
        if h1lo ~= h2lo then return h1lo > h2lo end
        return c1 > c2
    end)
end

function HighsPrimalHeuristics:solveSubMip(worker, lp, basis, fixingRate, colLower, colUpper, maxleaves, maxnodes,
                                           stallnodes)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local submipoptions = mipsolver.options_mip_:copy()
    local submip = lp:copy()

    -- set bounds and restore integrality of the lp relaxation copy
    submip.col_lower_ = vecCopy(colLower)
    submip.col_upper_ = vecCopy(colUpper)
    submip.integrality_ = vecCopy(mipsolver.model_.integrality_)
    submip.offset_ = 0

    -- set limits
    submipoptions.mip_max_leaves = maxleaves
    submipoptions.output_flag = false

    local allow_submip_log = true
    if allow_submip_log and lp.num_col_ == -54 and lp.num_row_ == -172 then
        submipoptions.output_flag = true
        -- (the printf for profiling_->sub_solver_ is dropped)
    end

    submipoptions.mip_max_nodes = maxnodes
    submipoptions.mip_max_stall_nodes = stallnodes
    submipoptions.mip_pscost_minreliable = 0
    submipoptions.time_limit = submipoptions.time_limit - timerRead(mipsolver.timer_)
    submipoptions.objective_bound = worker.upper_limit

    if not mipsolver.submip then
        local curr_abs_gap = worker.upper_limit - mipdata.lower_bound

        if curr_abs_gap == kHighsInf then
            curr_abs_gap = math_abs(mipdata.lower_bound)
            if curr_abs_gap == kHighsInf then curr_abs_gap = 0.0 end
        end

        submipoptions.mip_rel_gap = 0.0
        submipoptions.mip_abs_gap = mipdata.feastol * stdmax(curr_abs_gap, 1000.0)
    end

    -- check if only root presolve is allowed
    if submipoptions.mip_root_presolve_only then
        submipoptions.presolve = H.kHighsOffString
    else
        submipoptions.presolve = H.kHighsOnString
    end
    submipoptions.mip_detect_symmetry = false
    submipoptions.mip_heuristic_effort = 0.8
    -- setup solver and run it

    local solution = need("HighsSolution").new()
    solution.value_valid = false
    solution.dual_valid = false
    -- (profiling_->start(kMipClockSubMipSolve) and solveCall("MIP", submip): dropped)
    -- Create HighsMipSolver instance for sub-MIP
    local submipsolver = need("HighsMipSolver").new(mipsolver.callback_, submipoptions, submip, solution, true,
        mipsolver.submip_level + 1)
    -- Initialise termination_status_ and propagate any terminator to
    -- the sub-MIP
    submipsolver:initialiseTerminator(mipsolver)
    submipsolver.rootbasis = basis
    local pscostinit = need("HighsPseudocostInitialization").new(worker:getPseudocost(), 1)
    submipsolver.pscostinit = pscostinit
    submipsolver.clqtableinit = mipdata.cliquetable
    submipsolver.implicinit = mipdata.implications
    -- Solve the sub-MIP
    --
    -- Copy the pointer to global sub-solver data into the sub-MIP
    -- solver
    submipsolver:setProfiling(mipsolver.profiling_)
    -- (stopping and restarting the solve timer around the sub-MIP, and the
    -- sub-solver profiling records: dropped)
    submipsolver:run()
    worker:updateHeurStatsMaxSubMipLevel(submipsolver.max_submip_level + 1)
    -- 22/07/25: Seems impossible for submipsolver.mipdata_ to be a null
    -- pointer after calling HighsMipSolver::run(), and assert isn't
    -- triggered for anything in ctest, but use direct test of
    -- submipsolver.termination_status_, rather than
    -- submipsolver.mipdata_.terminatorTerminated()
    -- (the printf when submipsolver.mipdata_ is nullptr is dropped)
    if submipsolver.termination_status_ ~= HighsModelStatus.kNotset then
        worker:setHeurTerminationStatus(submipsolver.termination_status_)
        return false
    end
    if submipsolver.mipdata_ then
        local numUnfixed = mipdata.integral_cols.n + mipdata.continuous_cols.n
        local adjustmentfactor = ((1 - fixingRate) * mipdata.integral_cols.n + mipdata.continuous_cols.n) /
            stdmax(1.0, numUnfixed)
        -- (double)mipsolver.orig_model_->a_matrix_.value_.size();
        local adjusted_lp_iterations = math_floor(adjustmentfactor * submipsolver.mipdata_.total_lp_iterations)
        worker:updateHeurStatsLpIters(adjusted_lp_iterations, submipsolver.mipdata_.total_repair_lp,
            submipsolver.mipdata_.total_repair_lp_feasible, submipsolver.mipdata_.total_repair_lp_iterations)
        -- Warning: This will not be deterministic if sub-mips are run in parallel
        if mipsolver.submip then
            mipdata.num_nodes = mipdata.num_nodes + math_max(1, math_floor(adjustmentfactor * submipsolver.node_count_))
        end
    end

    if submipsolver.modelstatus_ == HighsModelStatus.kInfeasible then
        worker:updateHeurStatsInfeasObservations(fixingRate)
    end
    if submipsolver.node_count_ <= 1 and submipsolver.modelstatus_ == HighsModelStatus.kInfeasible then
        return false
    end
    local oldUpperLimit = worker.upper_limit
    if submipsolver.modelstatus_ ~= HighsModelStatus.kInfeasible and submipsolver.solution_.n ~= 0 then
        self:trySolution(submipsolver.solution_, need("kSolutionSourceSubMip"), worker)
    end

    if worker.upper_limit < oldUpperLimit then
        -- remember fixing rate as good
        worker:updateHeurStatsSuccessObservations(fixingRate)
    end

    return true
end

function HighsPrimalHeuristics:determineTargetFixingRate(worker)
    local lowFixingRate = 0.6
    local highFixingRate = 0.6

    local randgen = self.mipsolver.mipdata_:parallelLockActive() and worker.randgen or self.randgen

    if self:getNumInfeasObservations(worker) ~= 0 then
        local infeasRate = self:getInfeasObservations(worker) / self:getNumInfeasObservations(worker)
        highFixingRate = 0.9 * infeasRate
        lowFixingRate = stdmin(lowFixingRate, highFixingRate)
    end

    if self:getNumSuccessObservations(worker) ~= 0 then
        local successFixingRate = self:getSuccessObservations(worker) / self:getNumSuccessObservations(worker)
        lowFixingRate = stdmin(lowFixingRate, 0.9 * successFixingRate)
        highFixingRate = stdmax(successFixingRate * 1.1, highFixingRate)
    end

    local fixingRate = randgen:real(lowFixingRate, highFixingRate)
    -- if (!mipsolver.submip) printf("fixing rate: %.2f\n", 100.0 * fixingRate);
    return fixingRate
end

--------------------------------------------------------------------------
-- class HeuristicNeighbourhood (local to HighsPrimalHeuristics.cpp)
--------------------------------------------------------------------------
local HeuristicNeighbourhood = {}
HeuristicNeighbourhood.__index = HeuristicNeighbourhood
HighsPrimalHeuristics.HeuristicNeighbourhood = HeuristicNeighbourhood

function HeuristicNeighbourhood.new(mipsolver, localdom)
    local self = setmetatable({
        localdom = localdom,
        numFixed = 0,
        fixedCols = H.HighsHashTable.new(),
        startCheckedChanges = localdom:getDomainChangeStack().n,
        nCheckedChanges = 0,
        numTotal = 0,
    }, HeuristicNeighbourhood)
    self.nCheckedChanges = self.startCheckedChanges
    local integral_cols = mipsolver.mipdata_.integral_cols
    for k = 0, integral_cols.n - 1 do
        local i = integral_cols[k]
        if localdom.col_lower_[i] == localdom.col_upper_[i] then self.numFixed = self.numFixed + 1 end
    end

    self.numTotal = integral_cols.n - self.numFixed
    return self
end

function HeuristicNeighbourhood:getFixingRate()
    local localdom = self.localdom
    while self.nCheckedChanges < localdom:getDomainChangeStack().n do
        local col = localdom:getDomainChangeStack()[self.nCheckedChanges].column
        self.nCheckedChanges = self.nCheckedChanges + 1
        if localdom:variableType(col) ~= HighsVarType.kContinuous then
            if localdom:isFixed(col) then self.fixedCols:insert(col) end
        end
    end

    if self.numTotal ~= 0 then return self.fixedCols:size() / self.numTotal end
    return 0.0
end

function HeuristicNeighbourhood:backtracked()
    self.nCheckedChanges = self.startCheckedChanges
    if self.fixedCols:size() ~= 0 then self.fixedCols:clear() end
end

function HighsPrimalHeuristics:rootReducedCost(worker)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local lurkingBounds = mipdata.redcostfixing:getLurkingBounds(mipsolver, worker:getGlobalDomain())
    if 10 * lurkingBounds.n < mipdata.integral_cols.n then return end
    sortRange(lurkingBounds, 0, lurkingBounds.n, function(a, b) return a.first > b.first end)

    local localdom = worker:getGlobalDomain():copy()

    local neighbourhood = HeuristicNeighbourhood.new(mipsolver, localdom)

    local currCutoff = kHighsInf
    local lower_bound = mipdata.lower_bound + mipdata.feastol

    for k = 0, lurkingBounds.n - 1 do
        local domchg = lurkingBounds[k]
        currCutoff = domchg.first

        if currCutoff <= lower_bound then break end

        if not localdom:isActive(domchg.second) then
            localdom:changeBound(domchg.second)

            while true do
                localdom:propagate()
                if localdom:infeasible() then
                    localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(),
                        worker:getPseudocost())

                    mipdata:updateLowerBound(stdmax(mipdata.lower_bound, currCutoff))

                    localdom:backtrack()
                    if localdom:getBranchDepth() == 0 then break end
                    neighbourhood:backtracked()
                else
                    break
                end
            end
            local fixingRate = neighbourhood:getFixingRate()
            if fixingRate >= 0.5 then break end
            -- double gap = (currCutoff - mipsolver.mipdata_->lower_bound) /
            --             std::max(std::abs(mipsolver.mipdata_->lower_bound), 1.0);
            -- if (gap < 0.001) break;
        end
    end

    local fixingRate = neighbourhood:getFixingRate()
    if fixingRate < 0.3 then
        localdom:destroy()
        return
    end

    self:solveSubMip(worker, mipsolver.model_, mipdata.firstrootbasis, fixingRate, localdom.col_lower_,
        localdom.col_upper_,
        500, -- std::max(50, int(0.05 * (mipsolver.mipdata_->num_leaves))),
        200 + math_floor(mipdata.num_nodes / 20), 12)
    localdom:destroy()
end

local function calcFixVal(rootchange, fracval, cost)
    -- reinforce direction of this solution away from root
    -- solution if the change is at least 0.4
    -- otherwise take the direction where the objective gets worse
    -- if objective is zero round to nearest integer
    if rootchange >= 0.4 then
        return math_ceil(fracval)
    elseif rootchange <= -0.4 then
        return math_floor(fracval)
    elseif cost > 0.0 then
        return math_ceil(fracval)
    elseif cost < 0.0 then
        return math_floor(fracval)
    else
        return math_floor(fracval + 0.5)
    end
end
HighsPrimalHeuristics.calcFixVal = calcFixVal

local kDepthFirstNodeLimit = 1000
HighsPrimalHeuristics.kDepthFirstNodeLimit = kDepthFirstNodeLimit

-- the order of the fractional integers by the distance to the value they are
-- fixed to, then the hash: a < b
local function fixValLess(getFixVal, size)
    return function(a, b)
        local da = math_abs(getFixVal(a.first, a.second) - a.second)
        local db = math_abs(getFixVal(b.first, b.second) - b.second)
        if da ~= db then return da < db end
        local hahi, halo = hashColSize(a.first, size)
        local hbhi, hblo = hashColSize(b.first, size)
        if hahi ~= hbhi then return hahi < hbhi end
        return halo < hblo
    end
end

-- the LP relaxation of a heuristic dive: a copy of the worker's
local function makeHeurLp(self, worker, heur)
    local mipsolver = self.mipsolver
    local heurlp = need("HighsLpRelaxation").new(worker:getLpRelaxation())
    heurlp:setMipWorker(worker)
    heurlp:setProfiling(mipsolver.profiling_)
    -- only use the global upper limit as LP limit so that dual proofs are valid
    heurlp:setObjectiveLimit(worker.upper_limit)
    heurlp:setAdjustSymmetricBranchingCol(false)
    heur:setLpRelaxation(heurlp)
    return heurlp
end

function HighsPrimalHeuristics:RENS(worker, tmp)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    -- return if domain is infeasible
    if worker:getGlobalDomain():infeasible() then return end

    local pscost = worker:getPseudocost():copy()
    local heur = need("HighsSearch").new(worker, pscost)

    local localdom = heur:getLocalDomain()
    heur:setHeuristic(true)

    local intcols
    if mipdata:parallelLockActive() then
        intcols = vecCopy(self.intcols)
    else
        intcols = self.intcols
    end
    removeFixed(intcols, worker:getGlobalDomain())

    -- LP relaxation instantiation
    local heurlp = makeHeurLp(self, worker, heur)

    heurlp:getLpSolver():changeColsBounds(0, mipsolver:numCol() - 1, localdom.col_lower_, localdom.col_upper_)
    localdom:clearChangedCols()
    heur:createNewNode()

    -- determine the initial number of unfixed variables fixing rate to decide if
    -- the problem is restricted enough to be considered for solving a submip
    local maxfixingrate = self:determineTargetFixingRate(worker)
    local fixingrate = 0.0
    local stop = false
    -- heurlp.setIterationLimit(2 * mipsolver.mipdata_->maxrootlpiters);
    local targetdepth = 1
    local nbacktracks = -1
    local neighbourhood = HeuristicNeighbourhood.new(mipsolver, localdom)
    local feastol = mipdata.feastol
    while true do -- retry:
        nbacktracks = nbacktracks + 1
        neighbourhood:backtracked()
        if heur:getCurrentDepth() > targetdepth then
            if not heur:backtrackUntilDepth(targetdepth) then
                addHeurLpIterations(worker, heur:getLocalLpIterations())
                releaseSearch(heur)
                return
            end
        end

        while true do
            heur:evaluateNode()
            local continueDive = false
            if heur:currentNodePruned() then
                nbacktracks = nbacktracks + 1
                if worker:getGlobalDomain():infeasible() then
                    addHeurLpIterations(worker, heur:getLocalLpIterations())
                    releaseSearch(heur)
                    return
                end

                if not heur:backtrack() then break end
                neighbourhood:backtracked()
                continueDive = true
            end

            if not continueDive then
                fixingrate = neighbourhood:getFixingRate()
                if fixingrate >= maxfixingrate then break end
                if stop then break end
                if nbacktracks >= 10 then break end

                local numBranched = 0
                local stopFixingRate = stdmin(1.0 - (1.0 - neighbourhood:getFixingRate()) * 0.9, maxfixingrate)
                local relaxationsol = heurlp:getSolution().col_value
                for k = 0, intcols.n - 1 do
                    local i = intcols[k]
                    if localdom.col_lower_[i] ~= localdom.col_upper_[i] then
                        local downval = math_floor(relaxationsol[i] + feastol)
                        local upval = math_ceil(relaxationsol[i] - feastol)

                        downval = stdmin(downval, localdom.col_upper_[i])
                        upval = stdmax(upval, localdom.col_lower_[i])
                        local infeasible = false
                        if localdom.col_lower_[i] < downval then
                            numBranched = numBranched + 1
                            heur:branchUpwards(i, downval, downval - 0.5)
                            localdom:propagate()
                            if localdom:infeasible() then
                                localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(),
                                    worker:getPseudocost())
                                infeasible = true
                            end
                        end
                        if infeasible then break end
                        if localdom.col_upper_[i] > upval then
                            numBranched = numBranched + 1
                            heur:branchDownwards(i, upval, upval + 0.5)
                            localdom:propagate()
                            if localdom:infeasible() then
                                localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(),
                                    worker:getPseudocost())
                                break
                            end
                        end

                        if neighbourhood:getFixingRate() >= stopFixingRate then break end
                    end
                end

                if numBranched == 0 then
                    local function getFixVal(col, fracval)
                        -- reinforce direction of this solution away from root
                        -- solution if the change is at least 0.4
                        -- otherwise take the direction where the objective gets worse
                        -- if objective is zero round to nearest integer
                        local rootchange = 0.0
                        if mipdata.rootlpsol.n ~= 0 then rootchange = fracval - mipdata.rootlpsol[col] end
                        local fixval = calcFixVal(rootchange, fracval, mipsolver.model_.col_cost_[col])
                        -- make sure we do not set an infeasible domain
                        fixval = stdmin(localdom.col_upper_[col], fixval)
                        fixval = stdmax(localdom.col_lower_[col], fixval)
                        return fixval
                    end

                    local fracints = heurlp:getFractionalIntegers()
                    sortRange(fracints, 0, fracints.n, fixValLess(getFixVal, fracints.n))

                    local change = 0.0
                    -- select a set of fractional variables to fix
                    for k = 0, fracints.n - 1 do
                        local fracint = fracints[k]
                        local fixval = getFixVal(fracint.first, fracint.second)

                        local infeasible = false
                        if localdom.col_lower_[fracint.first] < fixval then
                            numBranched = numBranched + 1
                            heur:branchUpwards(fracint.first, fixval, fracint.second)
                            localdom:propagate()
                            if localdom:infeasible() then
                                localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(),
                                    worker:getPseudocost())
                                infeasible = true
                            else
                                fixingrate = neighbourhood:getFixingRate()
                            end
                        end
                        if infeasible then break end

                        if localdom.col_upper_[fracint.first] > fixval then
                            numBranched = numBranched + 1
                            heur:branchDownwards(fracint.first, fixval, fracint.second)
                            localdom:propagate()
                            if localdom:infeasible() then
                                localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(),
                                    worker:getPseudocost())
                                break
                            end

                            fixingrate = neighbourhood:getFixingRate()
                        end

                        if fixingrate >= maxfixingrate then break end

                        change = change + math_abs(fixval - fracint.second)
                        if change >= 0.5 then break end
                    end
                end

                if numBranched == 0 then break end
                heurlp:flushDomain(localdom)
            end
        end

        -- if there is no node left it means we backtracked to the global domain and
        -- the subproblem was solved with the dive
        if not heur:hasNode() then
            addHeurLpIterations(worker, heur:getLocalLpIterations())
            releaseSearch(heur)
            return
        end
        -- determine the fixing rate to decide if the problem is restricted enough to
        -- be considered for solving a submip

        fixingrate = neighbourhood:getFixingRate()
        if fixingrate < 0.1 or (mipsolver.submip and mipdata.numImprovingSols ~= 0) then
            -- heur.childselrule = ChildSelectionRule::kBestCost;
            heur:setMinReliable(0)
            heur:solveDepthFirst(10, kDepthFirstNodeLimit)
            addHeurLpIterations(worker, heur:getLocalLpIterations())
            if mipsolver.submip then mipdata.num_nodes = mipdata.num_nodes + heur:getLocalNodes() end
            -- lpiterations += heur.lpiterations;
            -- pseudocost = heur.pseudocost;
            releaseSearch(heur)
            return
        end

        heurlp:removeObsoleteRows(false)
        local node_reduction_factor = 1
        if mipdata:parallelLockActive() then node_reduction_factor = math_max(1, math_floor(mipdata.workers.n / 4)) end
        local solve_sub_mip_return = self:solveSubMip(worker, heurlp:getLp(), heurlp:getLpSolver():getBasis(),
            fixingrate, localdom.col_lower_, localdom.col_upper_,
            500, -- std::max(50, int(0.05 * (mipsolver.mipdata_->num_leaves))),
            200 + math_floor(mipdata.num_nodes / (node_reduction_factor * 20)), 12)
        if worker:terminatorTerminated() then
            releaseSearch(heur)
            return
        end
        if not solve_sub_mip_return then
            local retry
            retry, maxfixingrate, targetdepth = self:subMipShouldRetry(worker, heur, fixingrate, maxfixingrate,
                targetdepth)
            if not retry then
                releaseSearch(heur)
                return
            end
            -- goto retry
        else
            addHeurLpIterations(worker, heur:getLocalLpIterations())
            releaseSearch(heur)
            return
        end
    end
end

function HighsPrimalHeuristics:RINS(worker, relaxationsol)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    -- return if domain is infeasible
    if worker:getGlobalDomain():infeasible() then return end

    if relaxationsol.n ~= mipsolver:numCol() then return end

    local intcols
    if mipdata:parallelLockActive() then
        intcols = vecCopy(self.intcols)
    else
        intcols = self.intcols
    end
    removeFixed(intcols, worker:getGlobalDomain())

    local pscost = worker:getPseudocost():copy()
    local heur = need("HighsSearch").new(worker, pscost)

    local localdom = heur:getLocalDomain()
    heur:setHeuristic(true)

    -- LP relaxation instantiation
    local heurlp = makeHeurLp(self, worker, heur)

    heurlp:getLpSolver():changeColsBounds(0, mipsolver:numCol() - 1, localdom.col_lower_, localdom.col_upper_)
    localdom:clearChangedCols()
    heur:createNewNode()

    -- determine the initial number of unfixed variables fixing rate to decide if
    -- the problem is restricted enough to be considered for solving a submip
    local maxfixingrate = self:determineTargetFixingRate(worker)
    local minfixingrate = 0.25
    local fixingrate = 0.0
    local stop = false
    local nbacktracks = -1
    local targetdepth = 1
    local neighbourhood = HeuristicNeighbourhood.new(mipsolver, localdom)
    local feastol = mipdata.feastol
    while true do -- retry:
        nbacktracks = nbacktracks + 1
        neighbourhood:backtracked()
        if heur:getCurrentDepth() > targetdepth then
            if not heur:backtrackUntilDepth(targetdepth) then
                addHeurLpIterations(worker, heur:getLocalLpIterations())
                releaseSearch(heur)
                return
            end
        end

        while true do
            heur:evaluateNode()
            local continueDive = false
            if heur:currentNodePruned() then
                nbacktracks = nbacktracks + 1
                -- printf("backtrack1\n");
                if worker:getGlobalDomain():infeasible() then
                    addHeurLpIterations(worker, heur:getLocalLpIterations())
                    releaseSearch(heur)
                    return
                end

                if not heur:backtrack() then break end
                neighbourhood:backtracked()
                continueDive = true
            end

            if not continueDive then
                fixingrate = neighbourhood:getFixingRate()

                if stop then break end
                if fixingrate >= maxfixingrate then break end
                if nbacktracks >= 10 then break end

                local fracints = heurlp:getFractionalIntegers()

                -- partition the fractional variables to consider which ones should we fix
                -- in this dive first if there is an incumbent, we dive towards the RINS
                -- neighbourhood
                local fixcandend = partitionRange(fracints, 0, fracints.n, function(fracvar)
                    return math_abs(relaxationsol[fracvar.first] - mipdata.incumbent[fracvar.first]) <= feastol
                end)

                local fixtolpsol = true

                local function getFixVal(col, fracval)
                    local fixval
                    if fixtolpsol then
                        -- RINS neighbourhood (with extension)
                        fixval = math_floor(relaxationsol[col] + 0.5)
                    else
                        -- reinforce direction of this solution away from root
                        -- solution if the change is at least 0.4
                        -- otherwise take the direction where the objective gets worse
                        -- if objective is zero round to nearest integer
                        fixval = calcFixVal(fracval - mipdata.rootlpsol[col], fracval, mipsolver.model_.col_cost_[col])
                    end
                    -- make sure we do not set an infeasible domain
                    fixval = stdmin(localdom.col_upper_[col], fixval)
                    fixval = stdmax(localdom.col_lower_[col], fixval)
                    return fixval
                end

                -- no candidates left to fix for getting to the neighbourhood, therefore we
                -- switch to a different diving strategy until the minimal fixing rate is
                -- reached
                local numBranched = 0
                local stopDive = false
                local flushed = false
                if fixcandend == 0 then
                    fixingrate = neighbourhood:getFixingRate()
                    local stopFixingRate = stdmin(maxfixingrate, 1.0 - (1.0 - fixingrate) * 0.9)
                    local currlpsol = heurlp:getSolution().col_value
                    for k = 0, intcols.n - 1 do
                        local i = intcols[k]
                        if localdom.col_lower_[i] ~= localdom.col_upper_[i] then
                            if math_abs(currlpsol[i] - mipdata.incumbent[i]) <= feastol then
                                local fixval = H.HighsIntegers.nearestInteger(currlpsol[i])
                                local infeasible = false
                                if localdom.col_lower_[i] < fixval then
                                    numBranched = numBranched + 1
                                    heur:branchUpwards(i, fixval, fixval - 0.5)
                                    localdom:propagate()
                                    if localdom:infeasible() then
                                        localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(),
                                            worker:getPseudocost())
                                        infeasible = true
                                    else
                                        fixingrate = neighbourhood:getFixingRate()
                                    end
                                end
                                if infeasible then break end
                                if localdom.col_upper_[i] > fixval then
                                    numBranched = numBranched + 1
                                    heur:branchDownwards(i, fixval, fixval + 0.5)
                                    localdom:propagate()
                                    if localdom:infeasible() then
                                        localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(),
                                            worker:getPseudocost())
                                        break
                                    end

                                    fixingrate = neighbourhood:getFixingRate()
                                end

                                if fixingrate >= stopFixingRate then break end
                            end
                        end
                    end

                    if numBranched ~= 0 then
                        heurlp:flushDomain(localdom)
                        flushed = true -- continue
                    elseif fixingrate >= minfixingrate then
                        stopDive = true -- if the RINS neighbourhood achieved a high enough fixing rate
                        -- by itself we stop here
                    else
                        fixcandend = fracints.n
                        -- now sort the variables by their distance towards the value they will
                        -- be fixed to
                        fixtolpsol = false
                    end
                end

                if stopDive then break end

                if not flushed then
                    -- now sort the variables by their distance towards the value they will be
                    -- fixed to
                    sortRange(fracints, 0, fixcandend, fixValLess(getFixVal, fracints.n))

                    local change = 0.0
                    -- select a set of fractional variables to fix
                    for k = 0, fixcandend - 1 do
                        local fracint = fracints[k]
                        local fixval = getFixVal(fracint.first, fracint.second)

                        local infeasible = false
                        if localdom.col_lower_[fracint.first] < fixval then
                            numBranched = numBranched + 1
                            heur:branchUpwards(fracint.first, fixval, fracint.second)
                            if localdom:infeasible() then
                                localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(),
                                    worker:getPseudocost())
                                infeasible = true
                            else
                                fixingrate = neighbourhood:getFixingRate()
                            end
                        end
                        if infeasible then break end

                        if localdom.col_upper_[fracint.first] > fixval then
                            numBranched = numBranched + 1
                            heur:branchDownwards(fracint.first, fixval, fracint.second)
                            if localdom:infeasible() then
                                localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(),
                                    worker:getPseudocost())
                                break
                            end

                            fixingrate = neighbourhood:getFixingRate()
                        end

                        if fixingrate >= maxfixingrate then break end

                        change = change + math_abs(fixval - fracint.second)
                        if change >= 0.5 then break end
                    end

                    if numBranched == 0 then break end

                    heurlp:flushDomain(localdom)
                end
            end
        end

        -- if there is no node left it means we backtracked to the global domain and
        -- the subproblem was solved with the dive
        if not heur:hasNode() then
            addHeurLpIterations(worker, heur:getLocalLpIterations())
            releaseSearch(heur)
            return
        end
        -- determine the fixing rate to decide if the problem is restricted enough
        -- to be considered for solving a submip

        fixingrate = neighbourhood:getFixingRate()
        if fixingrate < 0.1 or (mipsolver.submip and mipdata.numImprovingSols ~= 0) then
            -- heur.childselrule = ChildSelectionRule::kBestCost;
            heur:setMinReliable(0)
            heur:solveDepthFirst(10, kDepthFirstNodeLimit)
            addHeurLpIterations(worker, heur:getLocalLpIterations())
            if mipsolver.submip then mipdata.num_nodes = mipdata.num_nodes + heur:getLocalNodes() end
            -- lpiterations += heur.lpiterations;
            -- pseudocost = heur.pseudocost;
            releaseSearch(heur)
            return
        end

        heurlp:removeObsoleteRows(false)
        local node_reduction_factor = 1
        if mipdata:parallelLockActive() then node_reduction_factor = math_max(1, math_floor(mipdata.workers.n / 4)) end
        local solve_sub_mip_return = self:solveSubMip(worker, heurlp:getLp(), heurlp:getLpSolver():getBasis(),
            fixingrate, localdom.col_lower_, localdom.col_upper_,
            500, -- std::max(50, int(0.05 * (mipsolver.mipdata_->num_leaves))),
            200 + math_floor(mipdata.num_nodes / (node_reduction_factor * 20)), 12)
        if worker:terminatorTerminated() then
            releaseSearch(heur)
            return
        end
        if not solve_sub_mip_return then
            local retry
            retry, maxfixingrate, targetdepth = self:subMipShouldRetry(worker, heur, fixingrate, maxfixingrate,
                targetdepth)
            if not retry then
                releaseSearch(heur)
                return
            end
            -- goto retry
        else
            addHeurLpIterations(worker, heur:getLocalLpIterations())
            releaseSearch(heur)
            return
        end
    end
end

-- the LP of the model with the bounds of localdom, as tryRoundedPoint and
-- randomizedRounding set it up
local function makeRoundingLp(self, worker, localdom, numintcols, origin)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    -- LP relaxation instantiation
    local lprelax = need("HighsLpRelaxation").new(mipsolver)
    lprelax:setMipWorker(worker)
    lprelax:setProfiling(mipsolver.profiling_)
    lprelax:loadModel()
    lprelax:setIterationLimit(math_max(10000, 2 * mipdata.firstrootlpiters))
    lprelax:getLpSolver():changeColsBounds(0, mipsolver:numCol() - 1, localdom.col_lower_, localdom.col_upper_)

    -- check if only root presolve is allowed
    if mipsolver.options_mip_.mip_root_presolve_only then
        lprelax:getLpSolver():setOptionValue("presolve", H.kHighsOffString)
    end
    if not mipsolver.options_mip_.mip_root_presolve_only and math_floor((5 * numintcols) / mipsolver:numCol()) >= 1 then
        -- LP to solve is very much smaller, so use presolve rather than
        -- the root basis
        lprelax:getLpSolver():setOptionValue("presolve", H.kHighsOnString)
    else
        lprelax:getLpSolver():setBasis(mipdata.firstrootbasis, origin)
    end
    return lprelax
end

function HighsPrimalHeuristics:tryRoundedPoint(worker, point, solution_source)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local localdom = worker:getGlobalDomain():copy()
    local integerFeasible = true

    local intcols = self.intcols
    local numintcols = intcols.n
    for i = 0, numintcols - 1 do
        local col = intcols[i]
        local intval = point[col]
        -- check if solution value of integer-constrained variable is actually
        -- integral
        local frac, rounded = fractionality(intval)
        local feasible = frac <= mipdata.feastol
        integerFeasible = integerFeasible and feasible
        if feasible then
            -- use rounded solution value and check against bounds
            intval = rounded
            intval = stdmin(localdom.col_upper_[col], intval)
            intval = stdmax(localdom.col_lower_[col], intval)

            localdom:fixCol(col, intval, reasonBranching())
            if localdom:infeasible() then
                localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(), worker:getPseudocost())
                localdom:destroy()
                return false
            end
            localdom:propagate()
            if localdom:infeasible() then
                localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(), worker:getPseudocost())
                localdom:destroy()
                return false
            end
        end
    end

    if numintcols ~= mipsolver:numCol() then
        local lprelax = makeRoundingLp(self, worker, localdom, numintcols, "HighsPrimalHeuristics::tryRoundedPoint")

        local st = lprelax:resolveLp()

        if st == lpStatus().kInfeasible then
            local inds = vec()
            local vals = vec()
            local ok, rhs = lprelax:computeDualInfProof(worker:getGlobalDomain(), inds, vals)
            if ok then
                local cutGen = need("HighsCutGeneration").new(lprelax, worker:getCutPool())
                cutGen:generateConflict(localdom, worker:getGlobalDomain(), inds, vals, rhs)
            end
            localdom:destroy()
            return false
        elseif need("HighsLpRelaxation").unscaledPrimalFeasible(st) then
            local lpsol = lprelax:getLpSolver():getSolution().col_value
            if not integerFeasible then
                -- there may be fractional integer variables -> try ziRound heuristic
                self:ziRound(worker, lpsol)
                localdom:destroy()
                return self:trySolution(lpsol, solution_source, worker)
            else
                -- all integer variables are fixed -> add incumbent
                self:addIncumbent(lpsol, lprelax:getObjective(), solution_source, worker)
                localdom:destroy()
                return true
            end
        end
    end

    local result = self:trySolution(localdom.col_lower_, solution_source, worker)
    localdom:destroy()
    return result
end

function HighsPrimalHeuristics:linesearchRounding(worker, point1, point2, solution_source)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local feastol = mipdata.feastol
    local uplocks, downlocks = mipdata.uplocks, mipdata.downlocks
    local intcols = self.intcols

    local numintcols = intcols.n
    local roundedpoint = vecNew(mipsolver:numCol(), 0.0)

    local alpha = 0.0

    while alpha < 1.0 do
        local nextalpha = 1.0
        local reachedpoint2 = true
        -- printf("trying alpha = %g\n", alpha);
        for i = 0, numintcols - 1 do
            local col = intcols[i]
            if uplocks[col] == 0 then
                roundedpoint[col] = math_ceil(stdmax(point1[col], point2[col]) - feastol)
            elseif downlocks[col] == 0 then
                roundedpoint[col] = math_floor(stdmin(point1[col], point2[col]) + feastol)
            else
                local convexcomb = (1.0 - alpha) * point1[col] + alpha * point2[col]
                local intpoint2 = math_floor(point2[col] + 0.5)
                roundedpoint[col] = math_floor(convexcomb + 0.5)

                if roundedpoint[col] ~= intpoint2 then
                    reachedpoint2 = false
                    local tmpalpha = (roundedpoint[col] + 0.5 + feastol - point1[col]) /
                        math_abs(point2[col] - point1[col])
                    if tmpalpha < nextalpha and tmpalpha > alpha + 1e-2 then nextalpha = tmpalpha end
                end
            end
        end

        if self:tryRoundedPoint(worker, roundedpoint, solution_source) then return true end

        if reachedpoint2 then return false end

        alpha = nextalpha
    end

    return false
end

function HighsPrimalHeuristics:randomizedRounding(worker, relaxationsol)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    if relaxationsol.n ~= mipsolver:numCol() then return end

    local localdom = worker:getGlobalDomain():copy()
    local randgen = mipdata:parallelLockActive() and worker.randgen or self.randgen
    local feastol = mipdata.feastol
    local intcols = self.intcols

    for k = 0, intcols.n - 1 do
        local i = intcols[k]
        local intval
        if mipdata.uplocks[i] == 0 then
            intval = math_ceil(relaxationsol[i] - feastol)
        elseif mipdata.downlocks[i] == 0 then
            intval = math_floor(relaxationsol[i] + feastol)
        else
            intval = math_floor(relaxationsol[i] + randgen:real(0.1, 0.9))
        end

        intval = stdmin(localdom.col_upper_[i], intval)
        intval = stdmax(localdom.col_lower_[i], intval)

        localdom:fixCol(i, intval, reasonBranching())
        if localdom:infeasible() then
            localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(), worker:getPseudocost())
            localdom:destroy()
            return
        end
        localdom:propagate()
        if localdom:infeasible() then
            localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(), worker:getPseudocost())
            localdom:destroy()
            return
        end
    end

    if mipdata.integer_cols.n ~= mipsolver:numCol() then
        local lprelax = makeRoundingLp(self, worker, localdom, intcols.n, "HighsPrimalHeuristics::randomizedRounding")

        local st = lprelax:resolveLp()

        if st == lpStatus().kInfeasible then
            local inds = vec()
            local vals = vec()
            local ok, rhs = lprelax:computeDualInfProof(worker:getGlobalDomain(), inds, vals)
            if ok then
                local cutGen = need("HighsCutGeneration").new(lprelax, worker:getCutPool())
                cutGen:generateConflict(localdom, worker:getGlobalDomain(), inds, vals, rhs)
            end
        elseif need("HighsLpRelaxation").unscaledPrimalFeasible(st) then
            self:addIncumbent(lprelax:getLpSolver():getSolution().col_value, lprelax:getObjective(),
                need("kSolutionSourceRandomizedRounding"), worker)
        end
    else
        self:trySolution(localdom.col_lower_, need("kSolutionSourceRandomizedRounding"), worker)
    end
    localdom:destroy()
end

function HighsPrimalHeuristics:shifting(worker, relaxationsol)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    if relaxationsol.n ~= mipsolver:numCol() then return end

    local feastol = mipdata.feastol
    local current_relax_solution = vecCopy(relaxationsol)
    local t = 0
    local currentLp = mipsolver.model_
    -- LP relaxation instantiation
    local lprelax = need("HighsLpRelaxation").new(worker:getLpRelaxation())
    lprelax:setMipWorker(worker)
    lprelax:setProfiling(mipsolver.profiling_)
    local randgen = mipdata:parallelLockActive() and worker.randgen or self.randgen
    -- std::vector<std::pair<HighsInt, double>> current_fractional_integers = lprelax.getFractionalIntegers();
    local current_fractional_integers = vec()
    do
        local fracints = lprelax:getFractionalIntegers()
        for k = 0, fracints.n - 1 do
            vecPush(current_fractional_integers, { first = fracints[k].first, second = fracints[k].second })
        end
    end
    local current_infeasible_rows = mipdata:getInfeasibleRows(current_relax_solution)
    local previous_infeasible_rows_size = current_infeasible_rows.n
    local hasInfeasibleConstraints = current_infeasible_rows.n ~= 0
    local iterationsWithoutReductions = 0
    local maxIterationsWithoutReductions = 5
    local shift_iterations_set = {}

    -- the position of the pair with first == k, or -1 (end())
    local function findPairByIndex(v, k)
        for p = 0, v.n - 1 do
            if v[p].first == k then return p end
        end
        return -1
    end

    -- erase the entry at position p of a vector
    local function erase(v, p)
        for q = p, v.n - 2 do v[q] = v[q + 1] end
        v[v.n - 1] = nil
        v.n = v.n - 1
    end

    local ARstart_, ARindex_, ARvalue_ = mipdata.ARstart_, mipdata.ARindex_, mipdata.ARvalue_
    local isMaximization = mipsolver.orig_model_.sense_ == ObjSense.kMaximize

    while (current_fractional_integers.n > 0 or hasInfeasibleConstraints) and
        iterationsWithoutReductions <= maxIterationsWithoutReductions and t <= mipdata.integer_cols.n do
        t = t + 1
        local fractionalIntegersReduced = false
        iterationsWithoutReductions = iterationsWithoutReductions + 1
        if hasInfeasibleConstraints then
            -- find an infeasible row that has a non-zero coefficient a(row,col) where
            -- col in currentFractInt
            local fractionalIntegerFound = false
            local rIndex = 0
            while not fractionalIntegerFound and rIndex ~= current_infeasible_rows.n do
                local r = current_infeasible_rows[rIndex][0]
                local start = ARstart_[r]
                local end_ = ARstart_[r + 1]
                for jInd = start, end_ - 1 do
                    local it = findPairByIndex(current_fractional_integers, ARindex_[jInd])
                    fractionalIntegerFound = it ~= -1
                    if fractionalIntegerFound then break end
                end
                rIndex = rIndex + 1
            end
            local row_index = rIndex - 1
            if not fractionalIntegerFound then
                -- otherwise select a random infeasible row
                row_index = randgen:integer(current_infeasible_rows.n)
            end

            local row = current_infeasible_rows[row_index][0]
            local row_sense = current_infeasible_rows[row_index][1]
            local infeasibility = current_infeasible_rows[row_index][2]
            local score_min = kHighsInf
            local j_min = kHighsIInf
            local x_j_min = kHighsInf
            local aij_min = 0.0
            local moveValueUp = false
            local start = ARstart_[row]
            local end_ = ARstart_[row + 1]

            -- lambda for finding best shift
            local function repair(col, direction, row_sense_, numLocks, coef, cost, isMaximization_, isInteger,
                                  isAtBound)
                if (row_sense_ < 0 or direction * coef > 0) and (row_sense_ > 0 or direction * coef < 0) then
                    return
                end

                -- skip variables at bounds
                if isAtBound then return end

                -- search for column
                local it = findPairByIndex(current_fractional_integers, col)

                -- add data
                local found = it ~= -1

                local score = kHighsInf
                if found then
                    score = -1.0 + 1.0 / (numLocks + 1)
                else
                    local shifts = shift_iterations_set[col]
                    if shifts == nil or shifts.n == 0 then
                        score = direction * (isMaximization_ and -cost or cost)
                    else
                        score = 0.0
                        for s = 0, shifts.n - 1 do
                            local shift = shifts[s]
                            if direction * shift > 0 then score = score + 1.1 ^ (direction * shift - t) end
                        end
                    end
                    if isInteger then score = score + 1 end
                end

                if score < score_min then
                    score_min = score
                    j_min = col
                    aij_min = coef
                    x_j_min = current_relax_solution[col]
                    moveValueUp = direction > 0
                end
            end

            for jInd = start, end_ - 1 do
                local j = ARindex_[jInd]

                -- skip fixed variables
                if currentLp.col_lower_[j] ~= currentLp.col_upper_[j] then
                    -- repair with up-rounding
                    repair(j, 1, row_sense, mipdata.downlocks[j], ARvalue_[jInd], currentLp.col_cost_[j],
                        isMaximization, currentLp.integrality_[j] == HighsVarType.kInteger,
                        math_abs(currentLp.col_upper_[j] - current_relax_solution[j]) <= feastol)

                    -- repair with down-rounding
                    repair(j, -1, row_sense, mipdata.uplocks[j], ARvalue_[jInd], currentLp.col_cost_[j],
                        isMaximization, currentLp.integrality_[j] == HighsVarType.kInteger,
                        math_abs(current_relax_solution[j] - currentLp.col_lower_[j]) <= feastol)
                end
            end

            if j_min ~= kHighsIInf then
                -- Update current_fractional_integers
                local it = findPairByIndex(current_fractional_integers, j_min)
                if it ~= -1 then
                    erase(current_fractional_integers, it)
                    fractionalIntegersReduced = true
                end
                -- Update current_relax_solution and shift_iterations_set (for not
                -- fractional integers)
                if moveValueUp then
                    if fractionalIntegersReduced then
                        current_relax_solution[j_min] = math_ceil(x_j_min - feastol)
                    else
                        if currentLp.integrality_[j_min] == HighsVarType.kInteger then
                            -- variable is integer and not at the upper bound, so increment
                            -- by 1.
                            current_relax_solution[j_min] = x_j_min + 1.0
                        else
                            current_relax_solution[j_min] = stdmin(x_j_min + infeasibility / math_abs(aij_min),
                                currentLp.col_upper_[j_min] + feastol)
                        end
                        shift_iterations_set[j_min] = shift_iterations_set[j_min] or vec()
                        vecPush(shift_iterations_set[j_min], t)
                    end
                else
                    if fractionalIntegersReduced then
                        current_relax_solution[j_min] = math_floor(x_j_min + feastol)
                    else
                        if currentLp.integrality_[j_min] == HighsVarType.kInteger then
                            -- variable is integer and not at the lower bound, so decrement
                            -- by 1.
                            current_relax_solution[j_min] = x_j_min - 1.0
                        else
                            current_relax_solution[j_min] = stdmax(x_j_min - infeasibility / math_abs(aij_min),
                                currentLp.col_lower_[j_min] - feastol)
                        end

                        shift_iterations_set[j_min] = shift_iterations_set[j_min] or vec()
                        vecPush(shift_iterations_set[j_min], -t)
                    end
                end
            end
        else
            local xi_max = -1
            local delta_c_min = kHighsInf
            local pind_j_min = kHighsIInf
            local j_min = kHighsIInf
            local x_j_min = kHighsInf
            local sigma = 0
            for i = 0, current_fractional_integers.n - 1 do
                local it = current_fractional_integers[i]
                local col = it.first

                local function isBetter(col_, xi, roundedval, direction)
                    local c_min = currentLp.col_cost_[col_] * (roundedval - it.second)
                    if xi > xi_max or (xi == xi_max and c_min < delta_c_min) then
                        xi_max = xi
                        delta_c_min = c_min
                        pind_j_min = i
                        j_min = col_
                        x_j_min = roundedval
                        sigma = direction
                    end
                end

                isBetter(col, mipdata.uplocks[col], math_floor(it.second + feastol), -1)
                isBetter(col, mipdata.downlocks[col], math_ceil(it.second - feastol), 1)
            end
            if sigma ~= 0 then current_relax_solution[j_min] = x_j_min end
            if pind_j_min ~= kHighsIInf then
                erase(current_fractional_integers, pind_j_min)
                fractionalIntegersReduced = true
            end
        end
        current_infeasible_rows = mipdata:getInfeasibleRows(current_relax_solution)
        hasInfeasibleConstraints = current_infeasible_rows.n ~= 0
        if current_infeasible_rows.n < previous_infeasible_rows_size or fractionalIntegersReduced then
            iterationsWithoutReductions = 0
        end
        previous_infeasible_rows_size = current_infeasible_rows.n
    end
    -- re-check for feasibility and add incumbent
    if hasInfeasibleConstraints then
        self:tryRoundedPoint(worker, current_relax_solution, need("kSolutionSourceShifting"))
    else
        if current_fractional_integers.n > 0 then
            self:ziRound(worker, current_relax_solution)
        else
            self:trySolution(current_relax_solution, need("kSolutionSourceShifting"), worker)
        end
    end
end

function HighsPrimalHeuristics:ziRound(worker, relaxationsol)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    -- if (mipsolver.submip) return;
    if relaxationsol.n ~= mipsolver:numCol() then return end

    local current_relax_solution = vecCopy(relaxationsol)
    local feastol = mipdata.feastol

    local function zi(x) return stdmin(math_ceil(x - feastol) - x, x - math_floor(x + feastol)) end

    -- auto localdom = mipsolver.mipdata_->getDomain();

    local intcols = self.intcols
    local zi_total = HighsCDouble.new(0.0)
    for k = 0, intcols.n - 1 do zi_total:add(zi(current_relax_solution[intcols[k]])) end

    if zi_total:le(feastol) then return end

    local currentLp = mipsolver.model_

    local rowActivities = vecNew(currentLp.num_row_, 0.0)
    local XrowLower = vecNew(currentLp.num_row_, 0.0)
    local XrowUpper = vecNew(currentLp.num_row_, 0.0)

    local loop_count = 0
    local max_loop_count = 5
    local previous_zi_total = HighsCDouble.new(0.0)
    local improvement_in_feasibility = HighsCDouble.new(kHighsInf)

    local a_start, a_index, a_value = currentLp.a_matrix_.start_, currentLp.a_matrix_.index_,
        currentLp.a_matrix_.value_

    while zi_total:gt(feastol) and improvement_in_feasibility:gt(feastol) and loop_count <= max_loop_count do
        previous_zi_total = HighsCDouble.new(zi_total)
        loop_count = loop_count + 1

        if currentLp.num_row_ > 0 then H.getLpRowBounds(currentLp, 0, currentLp.num_row_ - 1, XrowLower, XrowUpper) end

        for k = 0, intcols.n - 1 do
            local j = intcols[k]
            local relax_solution = current_relax_solution[j]
            if not (fractionality(relax_solution) <= feastol) then
                H.vecAssign(rowActivities, currentLp.num_row_, 0.0)
                H.calculateRowValuesQuad(currentLp, current_relax_solution, rowActivities)

                local min_row_ratio_for_upper = kHighsInf
                local min_row_ratio_for_lower = kHighsInf

                for el = a_start[j], a_start[j + 1] - 1 do
                    local i = a_index[el]
                    local aij = a_value[el]

                    local slack_upper = XrowUpper[i] - rowActivities[i]
                    local slack_lower = rowActivities[i] - XrowLower[i]
                    min_row_ratio_for_upper = stdmin(min_row_ratio_for_upper,
                        (aij > 0 and slack_upper or -slack_lower) / aij)
                    min_row_ratio_for_lower = stdmin(min_row_ratio_for_lower,
                        (aij > 0 and slack_lower or -slack_upper) / aij)
                end

                local upper_bound = stdmin(currentLp.col_upper_[j] - relax_solution, min_row_ratio_for_upper)
                local lower_bound = stdmin(relax_solution - currentLp.col_lower_[j], min_row_ratio_for_lower)

                local function performUpdates(col, change)
                    local old_relax_solution = current_relax_solution[col]
                    current_relax_solution[col] = current_relax_solution[col] + change
                    zi_total = zi_total - zi(old_relax_solution) + zi(current_relax_solution[col])
                end

                if math_abs(zi(relax_solution + upper_bound) - zi(relax_solution - lower_bound)) <= feastol and
                    zi(relax_solution + upper_bound) < zi(relax_solution) then
                    local XcolCost = currentLp.col_cost_[j]
                    local ubObjChangeSmaller = XcolCost * (relax_solution + upper_bound) <=
                        XcolCost * (relax_solution - lower_bound)
                    local isMinimization = currentLp.sense_ == ObjSense.kMinimize
                    if (isMinimization and ubObjChangeSmaller) or (not isMinimization and not ubObjChangeSmaller) then
                        performUpdates(j, upper_bound)
                    else
                        performUpdates(j, -lower_bound)
                    end
                elseif zi(relax_solution + upper_bound) < zi(relax_solution - lower_bound) and
                    zi(relax_solution + upper_bound) < zi(relax_solution) then
                    performUpdates(j, upper_bound)
                elseif zi(relax_solution + upper_bound) > zi(relax_solution - lower_bound) and
                    zi(relax_solution - lower_bound) < zi(relax_solution) then
                    performUpdates(j, -lower_bound)
                end
            end
        end
        improvement_in_feasibility = previous_zi_total - zi_total
    end
    -- re-check for feasibility and add incumbent
    self:trySolution(current_relax_solution, need("kSolutionSourceZiRound"), worker)
end

function HighsPrimalHeuristics:feasibilityPump(worker)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    -- LP relaxation instantiation
    local lprelax = need("HighsLpRelaxation").new(worker:getLpRelaxation())
    lprelax:setMipWorker(worker)
    lprelax:setProfiling(mipsolver.profiling_)
    -- std::unordered_set<std::vector<HighsInt>, HighsVectorHasher, HighsVectorEqual>
    local referencepoints = {}
    local function emplace(point)
        local key = table_concat(point, ",", 0, point.n - 1)
        if point.n == 0 then key = "" end
        if referencepoints[key] then return false end
        referencepoints[key] = true
        return true
    end
    local roundedsol
    local status = lprelax:resolveLp()
    addHeurLpIterations(worker, lprelax:getNumLpIterations())

    local randgen = mipdata:parallelLockActive() and worker.randgen or self.randgen

    local integer_cols = mipdata.integer_cols
    local mask = vecNew(mipsolver:numCol(), 1)
    local cost = vecNew(mipsolver:numCol(), 0.0)

    lprelax:getLpSolver():setOptionValue("simplex_strategy", H.kSimplexStrategyPrimal)
    lprelax:setObjectiveLimit()
    lprelax:getLpSolver():setOptionValue("primal_simplex_bound_perturbation_multiplier", 0.0)

    -- setIterationLimit(HighsInt) of the double 5 * avgrootlpiters
    lprelax:setIterationLimit(math_floor(5 * mipdata.avgrootlpiters))

    while lprelax:getFractionalIntegers().n ~= 0 do
        local lpsol = lprelax:getLpSolver():getSolution().col_value
        roundedsol = vecCopy(lprelax:getLpSolver():getSolution().col_value)

        local referencepoint = vec()

        local localdom = worker:getGlobalDomain():copy()
        for k = 0, integer_cols.n - 1 do
            local i = integer_cols[k]
            local intval = math_floor(roundedsol[i] + randgen:real(0.4, 0.6))
            intval = stdmax(intval, localdom.col_lower_[i])
            intval = stdmin(intval, localdom.col_upper_[i])
            roundedsol[i] = intval
            vecPush(referencepoint, intval)
            if not localdom:infeasible() then
                localdom:fixCol(i, intval, reasonBranching())
                if localdom:infeasible() then
                    localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(),
                        worker:getPseudocost())
                else
                    localdom:propagate()
                    if localdom:infeasible() then
                        localdom:conflictAnalysis(worker:getConflictPool(), worker:getGlobalDomain(),
                            worker:getPseudocost())
                    end
                end
            end
        end
        localdom:destroy()

        local havecycle = not emplace(referencepoint)
        local k = 0
        while havecycle and k < 2 do
            for _ = 0, 9 do
                local flippos = randgen:integer(integer_cols.n)
                local col = integer_cols[flippos]
                if roundedsol[col] > lpsol[col] then
                    roundedsol[col] = math_floor(lpsol[col])
                elseif roundedsol[col] < lpsol[col] then
                    roundedsol[col] = math_ceil(lpsol[col])
                elseif roundedsol[col] < worker:getGlobalDomain().col_upper_[col] then
                    roundedsol[col] = worker:getGlobalDomain().col_upper_[col]
                else
                    roundedsol[col] = worker:getGlobalDomain().col_lower_[col]
                end

                -- (HighsInt)roundedsol[col]: a bound may be infinite, a value is truncated
                local r = roundedsol[col]
                if r >= 0 then r = math_floor(r) else r = -math_floor(-r) end
                referencepoint[flippos] = r
            end
            havecycle = not emplace(referencepoint)
            k = k + 1
        end

        if havecycle then return end

        if self:linesearchRounding(worker, lpsol, roundedsol, need("kSolutionSourceFeasibilityPump")) then return end

        if lprelax:getNumLpIterations() >= 1000 + mipdata.avgrootlpiters * 5 then break end

        for kk = 0, integer_cols.n - 1 do
            local i = integer_cols[kk]

            if mipdata.uplocks[i] == 0 or mipdata.downlocks[i] == 0 then
                cost[i] = 0.0
            elseif lpsol[i] > roundedsol[i] - mipdata.feastol then
                cost[i] = -1.0 + randgen:real(-1e-4, 1e-4)
            else
                cost[i] = 1.0 + randgen:real(-1e-4, 1e-4)
            end
        end

        lprelax:getLpSolver():changeColsCost(mask, cost)
        local niters = -lprelax:getNumLpIterations()
        status = lprelax:resolveLp()
        niters = niters + lprelax:getNumLpIterations()
        if niters == 0 then break end
        addHeurLpIterations(worker, niters)
    end

    if lprelax:getFractionalIntegers().n == 0 and need("HighsLpRelaxation").unscaledPrimalFeasible(status) then
        self:addIncumbent(lprelax:getLpSolver():getSolution().col_value, lprelax:getObjective(),
            need("kSolutionSourceFeasibilityPump"), worker)
    end
end

function HighsPrimalHeuristics:centralRounding(worker)
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    if mipdata.analyticCenter.n ~= mipsolver:numCol() then return end

    if mipdata.firstlpsol.n ~= 0 then
        self:linesearchRounding(worker, mipdata.firstlpsol, mipdata.analyticCenter,
            need("kSolutionSourceCentralRounding"))
    elseif mipdata.rootlpsol.n ~= 0 then
        self:linesearchRounding(worker, mipdata.rootlpsol, mipdata.analyticCenter,
            need("kSolutionSourceCentralRounding"))
    else
        self:linesearchRounding(worker, mipdata.analyticCenter, mipdata.analyticCenter,
            need("kSolutionSourceCentralRounding"))
    end
end

-- (HighsPrimalHeuristics::clique() is inside #if 0 in HiGHS)

function HighsPrimalHeuristics:addIncumbent(sol, solobj, solution_source, worker)
    if self.mipsolver.mipdata_:parallelLockActive() then
        return worker:addIncumbent(sol, solobj, solution_source)
    else
        return self.mipsolver.mipdata_:addIncumbent(sol, solobj, solution_source)
    end
end

function HighsPrimalHeuristics:trySolution(solution, solution_source, worker)
    if self.mipsolver.mipdata_:parallelLockActive() then
        return worker:trySolution(solution, solution_source)
    else
        return self.mipsolver.mipdata_:trySolution(solution, solution_source)
    end
end

function HighsPrimalHeuristics:getNumSuccessObservations(worker)
    return self.numSuccessObservations + worker:getHeurNumSuccessObservations()
end

function HighsPrimalHeuristics:getNumInfeasObservations(worker)
    return self.numInfeasObservations + worker:getHeurNumInfeasObservations()
end

function HighsPrimalHeuristics:getSuccessObservations(worker)
    return self.successObservations + worker:getHeurSuccessObservations()
end

function HighsPrimalHeuristics:getInfeasObservations(worker)
    return self.infeasObservations + worker:getHeurInfeasObservations()
end

function HighsPrimalHeuristics:flushStatistics(mipsolver, worker)
    local total_repair_lp, total_repair_lp_feasible, total_repair_lp_iterations, lp_iterations, successObservations,
    numSuccessObservations, infeasObservations, numInfeasObservations, max_submip_level, termination_status =
        worker:getHeurStatsValues()

    local mipdata = mipsolver.mipdata_
    mipdata.total_repair_lp = mipdata.total_repair_lp + total_repair_lp
    mipdata.total_repair_lp_feasible = mipdata.total_repair_lp_feasible + total_repair_lp_feasible
    mipdata.total_repair_lp_iterations = mipdata.total_repair_lp_iterations + total_repair_lp_iterations
    mipdata.heuristic_lp_iterations = mipdata.heuristic_lp_iterations + lp_iterations
    mipdata.total_lp_iterations = mipdata.total_lp_iterations + lp_iterations
    mipsolver.max_submip_level = math_max(mipsolver.max_submip_level, max_submip_level)
    if termination_status ~= HighsModelStatus.kNotset and mipsolver.termination_status_ == HighsModelStatus.kNotset then
        mipsolver.termination_status_ = termination_status
    end
    self.successObservations = self.successObservations + successObservations
    self.numSuccessObservations = self.numSuccessObservations + numSuccessObservations
    self.infeasObservations = self.infeasObservations + infeasObservations
    self.numInfeasObservations = self.numInfeasObservations + numInfeasObservations
    worker:resetHeurStats()
end

function HighsPrimalHeuristics:getHeuristicRandom(sup) return self.randgen:integer(sup) end
