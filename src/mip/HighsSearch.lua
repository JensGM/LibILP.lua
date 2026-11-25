-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsSearch.cpp and HighsSearch.h, HiGHS 1.16.0. MIT licence.
--
-- The tree search of the MIP solver: the stack of nodes of the current dive,
-- node evaluation, the choice of the branching variable with reliability
-- (strong) branching, branching, backtracking and plunging, and the conflicts
-- found on the way.
--
-- Calling conventions of this file:
--   H.HighsSearch.new(mipworker, pseudocost)
--   H.HighsSearch.ChildSelectionRule.kRootSol ..., H.HighsSearch.NodeResult.kOpen ...   the enum classes
--   H.HighsSearch.NodeData.new([parentlb [, parentestimate [, parentBasis [, stabilizerOrbits]]]])
--   checkSol(sol)                       returns objective, integerfeasible
--   selectBranchingCandidate(maxSbIters, downNodeLb, upNodeLb)   returns candidate, downNodeLb, upNodeLb
--   getParentNodeData()                 the NodeData table or nil
--   getLocalNodes(), getLocalLeaves()   return the counts (int64_t& in C++): a caller that changes
--                                       them writes search.nnodes, search.nleaves
--   backtrack([recoverBasis]), dive([nodeLim]), solveDepthFirst([maxbacktracks [, maxnodes]]),
--   checkLimits([nodeOffset]), addIncumbent(sol, solobj, solution_source [, print_display_line]):
--       the C++ defaults for what is left out
--   std::shared_ptr<const HighsBasis>, std::shared_ptr<const StabilizerOrbits>: the tables, shared;
--       nil for nullptr; std::move of one sets the field it came from to nil
--   treeweight                          a HighsCDouble
-- The Playground of the LP relaxation is destroyed (playground:destroy()) on
-- every way out of selectBranchingCandidate, where the C++ object goes out of
-- scope. The domain change of a node (branchingdecision) is passed to
-- HighsDomain::changeBound as a copy, since the node changes it afterwards.
local H = LibILP.highs

local vec, vecPush, vecPop, vecClear, vecCopy, vecNew = H.vec, H.vecPush, H.vecPop, H.vecClear, H.vecCopy, H.vecNew
local HighsCDouble = H.HighsCDouble
local HighsHashTable = H.HighsHashTable
local HighsRandom = H.HighsRandom
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local math_abs, math_min, math_floor, math_ceil, math_ldexp = math.abs, math.min, math.floor, math.ceil, math.ldexp
local stdmin, stdmax = H.stdmin, H.stdmax
local setmetatable, type = setmetatable, type

local HighsModelStatus = H.HighsModelStatus

-- enum class HighsBoundType { kLower, kUpper } (mip/HighsDomainChange.lua)
local kLower = 0
local kUpper = 1

-- A name of another part of the port, read when it is needed.
local function need(name)
    local value = H[name]
    if value == nil then H.notPorted(name) end
    return value
end

-- mipsolver.timer_.read(): 0 without a timer
local function mipTimerRead(mipsolver)
    local timer = mipsolver.timer_
    if timer == nil then return 0 end
    return timer:read()
end

-- static_cast<HighsInt>(x) / int(x): truncation towards zero
local function trunc(x)
    if x >= 0 then return math_floor(x) end
    return -math_floor(-x)
end

local HighsSearch = {}
HighsSearch.__index = HighsSearch
H.HighsSearch = HighsSearch

-- enum class ChildSelectionRule
local ChildSelectionRule = {
    kUp = 0,
    kDown = 1,
    kRootSol = 2,
    kObj = 3,
    kRandom = 4,
    kBestCost = 5,
    kWorstCost = 6,
    kDisjunction = 7,
    kHybridInferenceCost = 8,
}
HighsSearch.ChildSelectionRule = ChildSelectionRule

-- enum class NodeResult
local NodeResult = {
    kBoundExceeding = 0,
    kDomainInfeasible = 1,
    kLpInfeasible = 2,
    kBranched = 3,
    kSubOptimal = 4,
    kOpen = 5,
}
HighsSearch.NodeResult = NodeResult

-- enum ReliableFlags
local kUpReliable = 1
local kDownReliable = 2
local kReliable = 3 -- kDownReliable | kUpReliable
HighsSearch.ReliableFlags = { kUpReliable = kUpReliable, kDownReliable = kDownReliable, kReliable = kReliable }
HighsSearch.kUpReliable = kUpReliable
HighsSearch.kDownReliable = kDownReliable
HighsSearch.kReliable = kReliable

--------------------------------------------------------------------------
-- struct NodeData
--------------------------------------------------------------------------
local NodeData = {}
NodeData.__index = NodeData
HighsSearch.NodeData = NodeData

function NodeData.new(parentlb, parentestimate, parentBasis, stabilizerOrbits)
    if parentlb == nil then parentlb = -kHighsInf end
    if parentestimate == nil then parentestimate = -kHighsInf end
    return setmetatable({
        lower_bound = parentlb,
        estimate = parentestimate,
        branching_point = 0.0,
        -- we store the lp objective separately to the lower bound since the lower
        -- bound could be above the LP objective when cuts age out or below when the
        -- LP is unscaled dual infeasible and it is not set. We still want to use
        -- the objective for pseudocost updates and tiebreaking of best bound node
        -- selection
        lp_objective = -kHighsInf,
        other_child_lb = parentlb,
        nodeBasis = parentBasis,
        stabilizerOrbits = stabilizerOrbits,
        branchingdecision = H.HighsDomainChange.new(0.0, -1, kLower),
        domgchgStackPos = -1,
        skipDepthCount = 0,
        opensubtrees = 2,
    }, NodeData)
end

--------------------------------------------------------------------------
-- HighsSearch
--------------------------------------------------------------------------
function HighsSearch.new(mipworker, pseudocost)
    local mipsolver = mipworker:getMipSolver()
    local self = setmetatable({
        mipworker = mipworker,
        mipsolver = mipsolver,
        lp = nil,
        localdom = mipworker:getGlobalDomain():copy(),
        pseudocost = pseudocost,
        random = HighsRandom.new(),
        nnodes = 0,
        nleaves = 0,
        lpiterations = 0,
        heurlpiterations = 0,
        sblpiterations = 0,
        upper_limit = kHighsInf,
        treeweight = HighsCDouble.new(0.0),
        inds = vec(),
        vals = vec(),
        depthoffset = 0,
        inbranching = false,
        inheuristic = false,
        countTreeWeight = true,
        childselrule = ChildSelectionRule.kRootSol,
        subrootsol = vec(),
        nodestack = vec(),
        stabilizerOrbitWorkspace = need("StabilizerOrbitWorkspace").new(),
        reliableatnode = HighsHashTable.new(nil, { default = 0 }),
    }, HighsSearch)
    self.childselrule = mipsolver.submip and ChildSelectionRule.kHybridInferenceCost or ChildSelectionRule.kRootSol
    -- the infeasibility flag is overwritten and lost when setDomainChangeStack is
    -- called. therefore, assert that localdom is not infeasible here.
    self.localdom:setDomainChangeStack(vec())
    return self
end

function HighsSearch:branchingVarReliableAtNodeFlags(col)
    local it = self.reliableatnode:find(col)
    if it == nil then return 0 end
    return it:value()
end

function HighsSearch:branchingVarReliableAtNode(col)
    local it = self.reliableatnode:find(col)
    if it == nil or it:value() ~= kReliable then return false end

    return true
end

function HighsSearch:markBranchingVarUpReliableAtNode(col)
    local entry = self.reliableatnode:index(col)
    entry.value_ = bit.bor(entry.value_, kUpReliable)
end

function HighsSearch:markBranchingVarDownReliableAtNode(col)
    local entry = self.reliableatnode:index(col)
    entry.value_ = bit.bor(entry.value_, kDownReliable)
end

-- double checkSol(const std::vector<double>& sol, bool& integerfeasible) const:
-- returns objval, integerfeasible
function HighsSearch:checkSol(sol)
    local mipsolver = self.mipsolver
    local objval = HighsCDouble.new(0.0)
    local integerfeasible = true
    local fractionality = H.fractionality
    for i = 0, mipsolver:numCol() - 1 do
        objval:add(HighsCDouble.new(sol[i]) * mipsolver:colCost(i))

        if integerfeasible and mipsolver:isColInteger(i) then
            if fractionality(sol[i]) > self:getFeasTol() then integerfeasible = false end
        end
    end

    return objval:double(), integerfeasible
end

function HighsSearch:orbitsValidInChildNode(branchChg)
    local branchCol = branchChg.column
    -- if the variable is integral or we are in an up branch the stabilizer only
    -- stays valid if the column has been stabilized
    local currNode = self.nodestack[self.nodestack.n - 1]
    if not currNode.stabilizerOrbits or currNode.stabilizerOrbits.orbitCols.n == 0 or
        currNode.stabilizerOrbits:isStabilized(branchCol) then
        return true
    end

    -- a down branch stays valid if the variable is binary
    if branchChg.boundtype == kUpper and self.localdom:isGlobalBinary(branchChg.column) then return true end

    return false
end

function HighsSearch:getCutoffBound() return stdmin(self:getUpperLimit(), self.upper_limit) end

local function Reason_unspecified()
    return need("HighsDomain").Reason.unspecified()
end

function HighsSearch:setRINSNeighbourhood(basesol, relaxsol)
    local mipsolver = self.mipsolver
    local localdom = self.localdom
    for i = 0, mipsolver:numCol() - 1 do
        if mipsolver:isColInteger(i) and localdom.col_lower_[i] ~= localdom.col_upper_[i] then
            local intval = math_floor(basesol[i] + 0.5)
            if math_abs(relaxsol[i] - intval) < self:getFeasTol() then
                if localdom.col_lower_[i] < intval then
                    localdom:changeBound(kLower, i, stdmin(intval, localdom.col_upper_[i]), Reason_unspecified())
                end
                if localdom.col_upper_[i] > intval then
                    localdom:changeBound(kUpper, i, stdmax(intval, localdom.col_lower_[i]), Reason_unspecified())
                end
            end
        end
    end
end

function HighsSearch:setRENSNeighbourhood(lpsol)
    local mipsolver = self.mipsolver
    local localdom = self.localdom
    for i = 0, mipsolver:numCol() - 1 do
        if mipsolver:isColInteger(i) and localdom.col_lower_[i] ~= localdom.col_upper_[i] then
            local downval = math_floor(lpsol[i] + self:getFeasTol())
            local upval = math_ceil(lpsol[i] - self:getFeasTol())

            if localdom.col_lower_[i] < downval then
                localdom:changeBound(kLower, i, stdmin(downval, localdom.col_upper_[i]), Reason_unspecified())
                if localdom:infeasible() then return end
            end
            if localdom.col_upper_[i] > upval then
                localdom:changeBound(kUpper, i, stdmax(upval, localdom.col_lower_[i]), Reason_unspecified())
                if localdom:infeasible() then return end
            end
        end
    end
end

function HighsSearch:setLpRelaxation(lp) self.lp = lp end

function HighsSearch:createNewNode()
    local nodestack = self.nodestack
    vecPush(nodestack, NodeData.new())
    nodestack[nodestack.n - 1].domgchgStackPos = self.localdom:getDomainChangeStack().n
end

function HighsSearch:cutoffNode() self.nodestack[self.nodestack.n - 1].opensubtrees = 0 end

function HighsSearch:setMinReliable(minreliable) self.pseudocost:setMinReliable(minreliable) end

function HighsSearch:branchDownwards(col, newub, branchpoint) self:openChildNode(col, newub, branchpoint, kUpper) end

function HighsSearch:branchUpwards(col, newlb, branchpoint) self:openChildNode(col, newlb, branchpoint, kLower) end

function HighsSearch:openChildNode(col, boundval, branchpoint, boundtype)
    local nodestack = self.nodestack
    local currnode = nodestack[nodestack.n - 1]

    currnode.opensubtrees = 1
    currnode.branching_point = branchpoint
    currnode.branchingdecision.column = col
    currnode.branchingdecision.boundval = boundval
    currnode.branchingdecision.boundtype = boundtype

    local domchgPos = self.localdom:getDomainChangeStack().n
    local passStabilizerToChildNode = self:orbitsValidInChildNode(currnode.branchingdecision)
    self.localdom:changeBound(currnode.branchingdecision:copy())
    vecPush(nodestack, NodeData.new(currnode.lower_bound, currnode.estimate, currnode.nodeBasis,
        passStabilizerToChildNode and currnode.stabilizerOrbits or nil))
    nodestack[nodestack.n - 1].domgchgStackPos = domchgPos
end

function HighsSearch:flipBranchingDecision(currnode)
    local fallbackbranch = currnode.branchingdecision.boundval == currnode.branching_point
    if currnode.branchingdecision.boundtype == kLower then
        currnode.branchingdecision.boundtype = kUpper
        currnode.branchingdecision.boundval = math_floor(currnode.branchingdecision.boundval - 0.5)
    else
        currnode.branchingdecision.boundtype = kLower
        currnode.branchingdecision.boundval = math_ceil(currnode.branchingdecision.boundval + 0.5)
    end

    if fallbackbranch then currnode.branching_point = currnode.branchingdecision.boundval end
end

function HighsSearch:setHeuristic(inheuristic)
    self.inheuristic = inheuristic
    if inheuristic then self.childselrule = ChildSelectionRule.kHybridInferenceCost end
end

function HighsSearch:addBoundExceedingConflict()
    if self:getUpperLimit() ~= kHighsInf then
        local inds, vals = self.inds, self.vals
        local ok, rhs = self.lp:computeDualProof(self:getDomain(), self:getUpperLimit(), inds, vals)
        if ok then
            if self:getDomain():infeasible() then return end
            self.localdom:conflictAnalysis(inds, vals, inds.n, rhs, self:getConflictPool(),
                self.mipworker:getGlobalDomain(), self.pseudocost)

            local cutGen = need("HighsCutGeneration").new(self.lp, self:getCutPool())
            self.mipsolver.mipdata_.debugSolution:checkCut(inds, vals, inds.n, rhs)
            cutGen:generateConflict(self.localdom, self.mipworker:getGlobalDomain(), inds, vals, rhs)
        end
    end
end

function HighsSearch:addInfeasibleConflict()
    local lp = self.lp
    if lp:getLpSolver():getModelStatus() == HighsModelStatus.kObjectiveBound then lp:performAging() end

    local inds, vals = self.inds, self.vals
    local ok, rhs = lp:computeDualInfProof(self:getDomain(), inds, vals)
    if ok then
        if self:getDomain():infeasible() then return end
        self.localdom:conflictAnalysis(inds, vals, inds.n, rhs, self:getConflictPool(),
            self.mipworker:getGlobalDomain(), self.pseudocost)

        local cutGen = need("HighsCutGeneration").new(lp, self:getCutPool())
        self.mipsolver.mipdata_.debugSolution:checkCut(inds, vals, inds.n, rhs)
        cutGen:generateConflict(self.localdom, self.mipworker:getGlobalDomain(), inds, vals, rhs)
    end
end

-- std::pair<double, double> operator< (lexicographic)
local function pairLess(a1, a2, b1, b2) return a1 < b1 or (not (b1 < a1) and a2 < b2) end

-- HighsInt selectBranchingCandidate(int64_t maxSbIters, double& downNodeLb, double& upNodeLb):
-- returns the candidate, downNodeLb, upNodeLb
function HighsSearch:selectBranchingCandidate(maxSbIters, downNodeLb, upNodeLb)
    local lp = self.lp
    local localdom = self.localdom
    local pseudocost = self.pseudocost
    local mipsolver = self.mipsolver
    local mipworker = self.mipworker
    local HighsLpRelaxation = H.HighsLpRelaxation
    local LpStatus = HighsLpRelaxation.Status

    local fracints = lp:getFractionalIntegers()
    local numfrac = fracints.n

    local upscore = vecNew(numfrac, kHighsInf)
    local downscore = vecNew(numfrac, kHighsInf)
    local upbound = vecNew(numfrac, self:getCurrentLowerBound())
    local downbound = vecNew(numfrac, self:getCurrentLowerBound())

    local upscorereliable = vecNew(numfrac, false)
    local downscorereliable = vecNew(numfrac, false)

    -- initialize up and down scores of variables that have a
    -- reliable pseudocost so that they do not get evaluated
    for k = 0, numfrac - 1 do
        local col = fracints[k].first
        local fracval = fracints[k].second

        -- (the error messages for a fractional value outside the local
        -- domain by more than the feasibility tolerance are dropped)

        if pseudocost:isReliable(col) then
            upscore[k] = pseudocost:getPseudocostUp(col, fracval)
            downscore[k] = pseudocost:getPseudocostDown(col, fracval)
            upscorereliable[k] = true
            downscorereliable[k] = true
        else
            local flags = self:branchingVarReliableAtNodeFlags(col)
            if bit.band(flags, kUpReliable) ~= 0 then
                upscore[k] = pseudocost:getPseudocostUp(col, fracval)
                upscorereliable[k] = true
            end

            if bit.band(flags, kDownReliable) ~= 0 then
                downscore[k] = pseudocost:getPseudocostDown(col, fracval)
                downscorereliable[k] = true
            end
        end
    end

    -- std::iota(evalqueue.begin(), evalqueue.end(), 0)
    local evalqueue = vec()
    for k = 0, numfrac - 1 do evalqueue[k] = k end
    evalqueue.n = numfrac

    local function numNodesUp(k) return self:getNodeQueue():numNodesUp(fracints[k].first) end

    local function numNodesDown(k) return self:getNodeQueue():numNodesDown(fracints[k].first) end

    local minScore = self:getFeasTol()

    local function selectBestScore(finalSelection)
        local best = -1
        local bestscore = -1.0
        local bestnodes = -1.0
        local bestnumnodes = 0

        local oldminscore = minScore
        for q = 0, evalqueue.n - 1 do
            local k = evalqueue[q]
            local score

            if upscore[k] <= oldminscore then upscorereliable[k] = true end
            if downscore[k] <= oldminscore then downscorereliable[k] = true end

            local s = 1e-3 * stdmin(upscorereliable[k] and upscore[k] or 0, downscorereliable[k] and downscore[k] or 0)
            minScore = stdmax(s, minScore)

            if upscore[k] <= oldminscore or downscore[k] <= oldminscore then
                score = pseudocost:getScore(fracints[k].first, stdmin(upscore[k], oldminscore),
                    stdmin(downscore[k], oldminscore))
            else
                if upscore[k] == kHighsInf or downscore[k] == kHighsInf then
                    if finalSelection then
                        score = pseudocost:getScore(fracints[k].first, fracints[k].second)
                    else
                        score = kHighsInf
                    end
                else
                    score = pseudocost:getScore(fracints[k].first, upscore[k], downscore[k])
                end
            end

            local upnodes = numNodesUp(k)
            local downnodes = numNodesDown(k)
            local nodes = 0
            local numnodes = upnodes + downnodes
            if upnodes ~= 0 or downnodes ~= 0 then nodes = (downnodes / numnodes) * (upnodes / numnodes) end
            if score > bestscore or
                (score > bestscore - self:getFeasTol() and pairLess(bestnodes, bestnumnodes, nodes, numnodes)) then
                bestscore = score
                best = k
                bestnodes = nodes
                bestnumnodes = numnodes
            end
        end

        return best
    end

    local playground = lp:playground()

    while true do
        local mustStop = self:getStrongBranchingLpIterations() >= maxSbIters or self:checkLimits()

        local candidate = selectBestScore(mustStop)

        if (upscorereliable[candidate] and downscorereliable[candidate]) or mustStop then
            downNodeLb = downbound[candidate]
            upNodeLb = upbound[candidate]
            playground:destroy()
            return candidate, downNodeLb, upNodeLb
        end

        lp:setObjectiveLimit(self:getUpperLimit())

        local col = fracints[candidate].first
        local fracval = fracints[candidate].second
        local upval = math_ceil(fracval)
        local downval = math_floor(fracval)

        local function analyzeSolution(objdelta, sol)
            local numChangedCols = localdom:getChangedCols().n
            local domchgStackSize = localdom:getDomainChangeStack().n

            for k = 0, numfrac - 1 do
                repeat
                    if fracints[k].first == col then break end
                    local fcol = fracints[k].first
                    local otherfracval = fracints[k].second
                    local otherdownval = math_floor(fracints[k].second)
                    local otherupval = math_ceil(fracints[k].second)
                    if sol[fcol] <= otherdownval + self:getFeasTol() then
                        if localdom.col_upper_[fcol] > otherdownval + self:getFeasTol() then
                            localdom:changeBound(kUpper, fcol, otherdownval)
                            if localdom:infeasible() then
                                localdom:conflictAnalysis(self:getConflictPool(), mipworker:getGlobalDomain(),
                                    pseudocost)
                                localdom:backtrack()
                                localdom:clearChangedCols(numChangedCols)
                                break
                            end
                            localdom:propagate()
                            if localdom:infeasible() then
                                localdom:conflictAnalysis(self:getConflictPool(), mipworker:getGlobalDomain(),
                                    pseudocost)
                                localdom:backtrack()
                                localdom:clearChangedCols(numChangedCols)
                                break
                            end

                            local domchgstack = localdom:getDomainChangeStack()
                            local newStackSize = domchgstack.n

                            local solutionValid = true
                            for j = domchgStackSize + 1, newStackSize - 1 do
                                if domchgstack[j].boundtype == kLower then
                                    if domchgstack[j].boundval > sol[domchgstack[j].column] + self:getFeasTol() then
                                        solutionValid = false
                                        break
                                    end
                                else
                                    if domchgstack[j].boundval < sol[domchgstack[j].column] - self:getFeasTol() then
                                        solutionValid = false
                                        break
                                    end
                                end
                            end

                            localdom:backtrack()
                            localdom:clearChangedCols(numChangedCols)
                            if not solutionValid then break end
                        end

                        if objdelta <= self:getFeasTol() then
                            pseudocost:addObservation(fcol, otherdownval - otherfracval, objdelta)
                            self:markBranchingVarDownReliableAtNode(fcol)
                        end

                        downscore[k] = stdmin(downscore[k], objdelta)
                    elseif sol[fcol] >= otherupval - self:getFeasTol() then
                        if localdom.col_lower_[fcol] < otherupval - self:getFeasTol() then
                            localdom:changeBound(kLower, fcol, otherupval)

                            if localdom:infeasible() then
                                localdom:conflictAnalysis(self:getConflictPool(), mipworker:getGlobalDomain(),
                                    pseudocost)
                                localdom:backtrack()
                                localdom:clearChangedCols(numChangedCols)
                                break
                            end
                            localdom:propagate()
                            if localdom:infeasible() then
                                localdom:conflictAnalysis(self:getConflictPool(), mipworker:getGlobalDomain(),
                                    pseudocost)
                                localdom:backtrack()
                                localdom:clearChangedCols(numChangedCols)
                                break
                            end

                            local domchgstack = localdom:getDomainChangeStack()
                            local newStackSize = domchgstack.n

                            local solutionValid = true
                            for j = domchgStackSize + 1, newStackSize - 1 do
                                if domchgstack[j].boundtype == kLower then
                                    if domchgstack[j].boundval > sol[domchgstack[j].column] + self:getFeasTol() then
                                        solutionValid = false
                                        break
                                    end
                                else
                                    if domchgstack[j].boundval < sol[domchgstack[j].column] - self:getFeasTol() then
                                        solutionValid = false
                                        break
                                    end
                                end
                            end

                            localdom:backtrack()
                            localdom:clearChangedCols(numChangedCols)

                            if not solutionValid then break end
                        end

                        if objdelta <= self:getFeasTol() then
                            pseudocost:addObservation(fcol, otherupval - otherfracval, objdelta)
                            self:markBranchingVarUpReliableAtNode(fcol)
                        end

                        upscore[k] = stdmin(upscore[k], objdelta)
                    end
                until true
            end
        end

        local function strongBranch(upbranch)
            local nodestack = self.nodestack
            local inferences = -localdom:getDomainChangeStack().n - 1
            local boundtype = upbranch and kLower or kUpper
            local boundval = upbranch and upval or downval
            local domchg = H.HighsDomainChange.new(boundval, col, boundtype)

            local orbitalFixing = nodestack[nodestack.n - 1].stabilizerOrbits and self:orbitsValidInChildNode(domchg)
            localdom:changeBound(domchg)
            localdom:propagate()

            if not localdom:infeasible() then
                if orbitalFixing then
                    nodestack[nodestack.n - 1].stabilizerOrbits:orbitalFixing(localdom)
                else
                    self:getSymmetries():propagateOrbitopes(localdom)
                end
            end

            inferences = inferences + localdom:getDomainChangeStack().n
            if localdom:infeasible() then
                localdom:conflictAnalysis(self:getConflictPool(), mipworker:getGlobalDomain(), pseudocost)
                pseudocost:addCutoffObservation(col, upbranch)
                localdom:backtrack()
                localdom:clearChangedCols()

                if upbranch then
                    self:branchDownwards(col, downval, fracval)
                else
                    self:branchUpwards(col, upval, fracval)
                end
                nodestack[nodestack.n - 2].opensubtrees = 0
                nodestack[nodestack.n - 2].skipDepthCount = 1
                self.depthoffset = self.depthoffset - 1

                return true
            end

            pseudocost:addInferenceObservation(col, inferences, upbranch)

            local numiters = lp:getNumLpIterations()
            local status = playground:solveLp(localdom)
            numiters = lp:getNumLpIterations() - numiters
            self.lpiterations = self.lpiterations + numiters
            self.sblpiterations = self.sblpiterations + numiters

            if HighsLpRelaxation.scaledOptimal(status) then
                lp:performAging()

                local delta = upbranch and upval - fracval or downval - fracval
                local sol = lp:getSolution().col_value
                local solobj, integerfeasible = self:checkSol(sol)

                local objdelta = stdmax(solobj - lp:getObjective(), 0.0)
                if objdelta <= self:getEpsilon() then objdelta = 0.0 end

                if upbranch then
                    upscore[candidate] = objdelta
                    upscorereliable[candidate] = true
                    self:markBranchingVarUpReliableAtNode(col)
                else
                    downscore[candidate] = objdelta
                    downscorereliable[candidate] = true
                    self:markBranchingVarDownReliableAtNode(col)
                end
                pseudocost:addObservation(col, delta, objdelta)
                analyzeSolution(objdelta, sol)

                if HighsLpRelaxation.unscaledPrimalFeasible(status) and integerfeasible then
                    local cutoffbnd = self:getCutoffBound()
                    self:addIncumbent(lp:getLpSolver():getSolution().col_value, solobj,
                        self.inheuristic and need("kSolutionSourceHeuristic") or need("kSolutionSourceBranching"))

                    if self:getUpperLimit() < cutoffbnd then lp:setObjectiveLimit(self:getUpperLimit()) end
                end

                if HighsLpRelaxation.unscaledDualFeasible(status) then
                    if upbranch then
                        upbound[candidate] = solobj
                    else
                        downbound[candidate] = solobj
                    end
                    if solobj > mipworker:getOptimalityLimit() then
                        self:addBoundExceedingConflict()

                        local pruned = solobj > self:getCutoffBound()
                        if pruned then
                            mipsolver.mipdata_.debugSolution:nodePruned(localdom, self:getCutoffBound())
                        end

                        localdom:backtrack()
                        lp:flushDomain(localdom)

                        if upbranch then
                            self:branchDownwards(col, downval, fracval)
                        else
                            self:branchUpwards(col, upval, fracval)
                        end
                        nodestack[nodestack.n - 2].opensubtrees = pruned and 0 or 1
                        nodestack[nodestack.n - 2].other_child_lb = solobj
                        nodestack[nodestack.n - 2].skipDepthCount = 1
                        self.depthoffset = self.depthoffset - 1

                        return true
                    end
                elseif solobj > self:getCutoffBound() then
                    self:addBoundExceedingConflict()
                    localdom:propagate()
                    local infeas = localdom:infeasible()
                    if infeas then
                        localdom:backtrack()
                        lp:flushDomain(localdom)

                        if upbranch then
                            self:branchDownwards(col, downval, fracval)
                        else
                            self:branchUpwards(col, upval, fracval)
                        end
                        nodestack[nodestack.n - 2].opensubtrees = 0
                        nodestack[nodestack.n - 2].skipDepthCount = 1
                        self.depthoffset = self.depthoffset - 1

                        return true
                    end
                end
            elseif status == LpStatus.kInfeasible then
                mipsolver.mipdata_.debugSolution:nodePruned(localdom, self:getCutoffBound())
                self:addInfeasibleConflict()
                pseudocost:addCutoffObservation(col, upbranch)
                localdom:backtrack()
                lp:flushDomain(localdom)

                if upbranch then
                    self:branchDownwards(col, downval, fracval)
                else
                    self:branchUpwards(col, upval, fracval)
                end
                nodestack[nodestack.n - 2].opensubtrees = 0
                nodestack[nodestack.n - 2].skipDepthCount = 1
                self.depthoffset = self.depthoffset - 1

                return true
            else
                -- printf("todo2\n");
                -- in case of an LP error we set the score of this variable to zero to
                -- avoid choosing it as branching candidate if possible
                downscore[candidate] = 0.0
                upscore[candidate] = 0.0
                downscorereliable[candidate] = true
                upscorereliable[candidate] = true
                self:markBranchingVarUpReliableAtNode(col)
                self:markBranchingVarDownReliableAtNode(col)
            end

            localdom:backtrack()
            lp:flushDomain(localdom)
            return false
        end

        if not downscorereliable[candidate] and
            (upscorereliable[candidate] or
                not pairLess(downscore[candidate], pseudocost:getAvgInferencesDown(col), upscore[candidate],
                    pseudocost:getAvgInferencesUp(col))) then
            -- evaluate down branch
            if strongBranch(false) then
                playground:destroy()
                return -1, downNodeLb, upNodeLb
            end
        else
            -- evaluate up branch
            if strongBranch(true) then
                playground:destroy()
                return -1, downNodeLb, upNodeLb
            end
        end
    end
end

-- void evalUnreliableBranchCands(): declared in HighsSearch.h, defined nowhere in HiGHS 1.16.0
function HighsSearch:evalUnreliableBranchCands() H.notPorted("HighsSearch::evalUnreliableBranchCands") end

function HighsSearch:getParentNodeData()
    local nodestack = self.nodestack
    if nodestack.n <= 1 then return nil end

    return nodestack[nodestack.n - 2]
end

function HighsSearch:stashNodeToProcessed(lb, estimate, depth)
    local branchPositions = vec()
    local domchgStack = self.localdom:getReducedDomainChangeStack(branchPositions)
    local OpenNode = H.HighsNodeQueue.OpenNode
    vecPush(self.mipworker.processedNodes, {
        first = OpenNode.new(domchgStack, branchPositions, lb, estimate, depth),
        second = self.countTreeWeight,
    })
end

function HighsSearch:stashCurrentNode()
    local localdom = self.localdom
    local nodestack = self.nodestack
    local oldchangedcols = localdom:getChangedCols().n
    local prune = nodestack[nodestack.n - 1].lower_bound > self:getCutoffBound()
    if not prune then
        localdom:propagate()
        localdom:clearChangedCols(oldchangedcols)
        prune = localdom:infeasible()
        if prune then
            localdom:conflictAnalysis(self:getConflictPool(), self.mipworker:getGlobalDomain(), self.pseudocost)
        end
    end
    if not prune then
        self:stashNodeToProcessed(stdmax(nodestack[nodestack.n - 1].lower_bound, localdom:getObjectiveLowerBound()),
            nodestack[nodestack.n - 1].estimate, self:getCurrentDepth())
    else
        self.mipsolver.mipdata_.debugSolution:nodePruned(localdom, self:getCutoffBound())
        if self.countTreeWeight then self.treeweight:add(math_ldexp(1.0, 1 - self:getCurrentDepth())) end
    end
    nodestack[nodestack.n - 1].opensubtrees = 0
end

function HighsSearch:stashOpenNodes()
    local nodestack = self.nodestack
    if nodestack.n == 0 then return end
    local localdom = self.localdom

    -- get the basis of the node highest up in the tree
    local basis
    for i = 0, nodestack.n - 1 do
        local nodeData = nodestack[i]
        if nodeData.nodeBasis then
            basis = nodeData.nodeBasis
            nodeData.nodeBasis = nil
            break
        end
    end

    if nodestack[nodestack.n - 1].opensubtrees == 0 then self:backtrack(false) end

    while nodestack.n ~= 0 do
        H.tick() -- (the port's yield point)
        local oldchangedcols = localdom:getChangedCols().n
        local prune = nodestack[nodestack.n - 1].lower_bound > self:getCutoffBound()
        if not prune then
            localdom:propagate()
            localdom:clearChangedCols(oldchangedcols)
            prune = localdom:infeasible()
            if prune then
                localdom:conflictAnalysis(self:getConflictPool(), self.mipworker:getGlobalDomain(), self.pseudocost)
            end
        end
        if not prune then
            self:stashNodeToProcessed(
                stdmax(nodestack[nodestack.n - 1].lower_bound, localdom:getObjectiveLowerBound()),
                nodestack[nodestack.n - 1].estimate, self:getCurrentDepth())
        else
            self.mipsolver.mipdata_.debugSolution:nodePruned(localdom, self:getCutoffBound())
            if self.countTreeWeight then self.treeweight:add(math_ldexp(1.0, 1 - self:getCurrentDepth())) end
        end
        nodestack[nodestack.n - 1].opensubtrees = 0
        self:backtrack(false)
    end

    self.lp:flushDomain(localdom)
    if basis then
        if basis.row_status.n == self.lp:numRows() then self.lp:setStoredBasis(basis) end
        self.lp:recoverBasis()
    end
end

function HighsSearch:flushStatistics(mipsolver)
    local mipdata = mipsolver.mipdata_
    mipdata.num_nodes = mipdata.num_nodes + self.nnodes
    mipdata.num_leaves = mipdata.num_leaves + self.nleaves
    -- pruned_treeweight is a HighsCDouble
    if type(mipdata.pruned_treeweight) == "table" then
        mipdata.pruned_treeweight:add(self.treeweight)
    else
        mipdata.pruned_treeweight = mipdata.pruned_treeweight + self.treeweight:double()
    end
    mipdata.total_lp_iterations = mipdata.total_lp_iterations + self.lpiterations
    mipdata.heuristic_lp_iterations = mipdata.heuristic_lp_iterations + self.heurlpiterations
    mipdata.sb_lp_iterations = mipdata.sb_lp_iterations + self.sblpiterations
    self:resetStatistics()
end

function HighsSearch:resetStatistics()
    self.nnodes = 0
    self.nleaves = 0
    self.treeweight:set(0)
    self.lpiterations = 0
    self.heurlpiterations = 0
    self.sblpiterations = 0
end

function HighsSearch:getHeuristicLpIterations()
    return self.heurlpiterations + self.mipsolver.mipdata_.heuristic_lp_iterations
end

function HighsSearch:getTotalLpIterations() return self.lpiterations + self.mipsolver.mipdata_.total_lp_iterations end

function HighsSearch:getLocalLpIterations() return self.lpiterations end

-- int64_t& getLocalNodes(): the value (see the head of this file)
function HighsSearch:getLocalNodes() return self.nnodes end

-- int64_t& getLocalLeaves(): the value (see the head of this file)
function HighsSearch:getLocalLeaves() return self.nleaves end

function HighsSearch:getStrongBranchingLpIterations()
    return self.sblpiterations + self.mipsolver.mipdata_.sb_lp_iterations
end

function HighsSearch:hasNode() return self.nodestack.n ~= 0 end

function HighsSearch:currentNodePruned() return self.nodestack[self.nodestack.n - 1].opensubtrees == 0 end

function HighsSearch:getCurrentEstimate() return self.nodestack[self.nodestack.n - 1].estimate end

function HighsSearch:getCurrentLowerBound() return self.nodestack[self.nodestack.n - 1].lower_bound end

function HighsSearch:getCurrentDepth() return self.nodestack.n + self.depthoffset end

function HighsSearch:resetLocalDomain()
    self.lp:resetToGlobalDomain(self:getDomain())
    -- localdom = getDomain(): the copy assignment
    self.localdom:assign(self:getDomain())
end

-- void installNode(HighsNodeQueue::OpenNode&& node)
function HighsSearch:installNode(node)
    local localdom = self.localdom
    local mipdata = self.mipsolver.mipdata_
    localdom:setDomainChangeStack(node.domchgstack, node.branchings)
    local globalSymmetriesValid = true
    if mipdata.globalOrbits then
        -- if global orbits have been computed we check whether they are still valid
        -- in this node
        local domchgstack = localdom:getDomainChangeStack()
        local branchingPositions = localdom:getBranchingPositions()
        for k = 0, branchingPositions.n - 1 do
            local i = branchingPositions[k]
            local col = domchgstack[i].column
            if self:getSymmetries().columnPosition[col] ~= -1 then
                if not self:getDomain():isBinary(col) or
                    (domchgstack[i].boundtype == kLower and domchgstack[i].boundval == 1.0) then
                    globalSymmetriesValid = false
                    break
                end
            end
        end
    end
    vecPush(self.nodestack, NodeData.new(node.lower_bound, node.estimate, nil,
        globalSymmetriesValid and mipdata.globalOrbits or nil))
    vecClear(self.subrootsol)
    self.depthoffset = node.depth - 1
end

function HighsSearch:evaluateNode()
    local HighsLpRelaxation = H.HighsLpRelaxation
    local LpStatus = HighsLpRelaxation.Status
    local nodestack = self.nodestack
    local localdom = self.localdom
    local pseudocost = self.pseudocost
    local mipworker = self.mipworker
    local mipsolver = self.mipsolver
    local currnode = nodestack[nodestack.n - 1]
    local parent = self:getParentNodeData()

    if not self.inheuristic and currnode.lower_bound > mipworker:getOptimalityLimit() then
        return NodeResult.kSubOptimal
    end

    localdom:propagate()
    H.tick() -- (the port's yield point)

    if not self.inheuristic and not localdom:infeasible() then
        if self:getSymmetries().numPerms > 0 and not currnode.stabilizerOrbits and
            (parent == nil or not parent.stabilizerOrbits or parent.stabilizerOrbits.orbitCols.n ~= 0) then
            currnode.stabilizerOrbits = self:getSymmetries():computeStabilizerOrbits(localdom,
                self.stabilizerOrbitWorkspace)
        end

        if currnode.stabilizerOrbits then
            currnode.stabilizerOrbits:orbitalFixing(localdom)
        else
            self:getSymmetries():propagateOrbitopes(localdom)
        end
    end
    if parent ~= nil then
        local inferences = localdom:getDomainChangeStack().n - (currnode.domgchgStackPos + 1)

        pseudocost:addInferenceObservation(parent.branchingdecision.column, inferences,
            parent.branchingdecision.boundtype == kLower)
    end

    local result = NodeResult.kOpen

    -- the cutoff observation for the parent's branching, where the node turned out infeasible
    local function addParentCutoffObservation()
        if parent ~= nil and parent.lp_objective ~= -kHighsInf and
            parent.branching_point ~= parent.branchingdecision.boundval then
            local upbranch = parent.branchingdecision.boundtype == kLower
            pseudocost:addCutoffObservation(parent.branchingdecision.column, upbranch)
        end
    end

    if localdom:infeasible() then
        result = NodeResult.kDomainInfeasible
        localdom:clearChangedCols()
        addParentCutoffObservation()

        localdom:conflictAnalysis(self:getConflictPool(), mipworker:getGlobalDomain(), pseudocost)
    else
        local lp = self.lp
        H.tick() -- (the port's yield point)
        lp:flushDomain(localdom)
        lp:setObjectiveLimit(self:getUpperLimit())

        local oldnumiters = lp:getNumLpIterations()
        local status = lp:resolveLp(localdom)
        self.lpiterations = self.lpiterations + (lp:getNumLpIterations() - oldnumiters)
        H.tick() -- (the port's yield point)

        currnode.lower_bound = stdmax(localdom:getObjectiveLowerBound(), currnode.lower_bound)

        if localdom:infeasible() then
            result = NodeResult.kDomainInfeasible
            localdom:clearChangedCols()
            addParentCutoffObservation()

            localdom:conflictAnalysis(self:getConflictPool(), mipworker:getGlobalDomain(), pseudocost)
        elseif HighsLpRelaxation.scaledOptimal(status) then
            lp:storeBasis()
            lp:performAging()

            currnode.nodeBasis = lp:getStoredBasis()
            currnode.estimate = lp:computeBestEstimate(pseudocost)
            currnode.lp_objective = lp:getObjective()

            if parent ~= nil and parent.lp_objective ~= -kHighsInf and
                parent.branching_point ~= parent.branchingdecision.boundval then
                local delta = parent.branchingdecision.boundval - parent.branching_point
                local objdelta = stdmax(0.0, currnode.lp_objective - parent.lp_objective)

                pseudocost:addObservation(parent.branchingdecision.column, delta, objdelta)
            end

            if HighsLpRelaxation.unscaledPrimalFeasible(status) then
                if lp:getFractionalIntegers().n == 0 then
                    local cutoffbnd = self:getCutoffBound()
                    self:addIncumbent(lp:getLpSolver():getSolution().col_value, lp:getObjective(),
                        self.inheuristic and need("kSolutionSourceHeuristic") or need("kSolutionSourceEvaluateNode"))
                    if self:getUpperLimit() < cutoffbnd then lp:setObjectiveLimit(self:getUpperLimit()) end

                    if HighsLpRelaxation.unscaledDualFeasible(status) then
                        self:addBoundExceedingConflict()
                        result = NodeResult.kBoundExceeding
                    end
                end
            end

            if result == NodeResult.kOpen then
                if HighsLpRelaxation.unscaledDualFeasible(status) then
                    currnode.lower_bound = stdmax(currnode.lp_objective, currnode.lower_bound)

                    if currnode.lower_bound > self:getCutoffBound() then
                        result = NodeResult.kBoundExceeding
                        self:addBoundExceedingConflict()
                    elseif self:getUpperLimit() ~= kHighsInf then
                        if not self.inheuristic then
                            local gap = self:getUpperLimit() - lp:getObjective()
                            lp:computeBasicDegenerateDuals(gap + stdmax(10 * self:getFeasTol(), self:getEpsilon() * gap),
                                localdom, self:getDomain(), self:getConflictPool(), mipworker:getPseudocost(), true)
                        end
                        need("HighsRedcostFixing").propagateRedCost(mipsolver, localdom, mipworker:getGlobalDomain(), lp,
                            self:getConflictPool(), mipworker:getPseudocost(), self:getUpperLimit())
                        localdom:propagate()
                        if localdom:infeasible() then
                            result = NodeResult.kDomainInfeasible
                            localdom:clearChangedCols()
                            addParentCutoffObservation()

                            localdom:conflictAnalysis(self:getConflictPool(), mipworker:getGlobalDomain(), pseudocost)
                        elseif localdom:getChangedCols().n ~= 0 then
                            return self:evaluateNode()
                        end
                    else
                        if not self.inheuristic then
                            lp:computeBasicDegenerateDuals(kHighsInf, localdom, self:getDomain(),
                                self:getConflictPool(), mipworker:getPseudocost(), true)
                            localdom:propagate()
                            if localdom:infeasible() then
                                result = NodeResult.kDomainInfeasible
                                localdom:clearChangedCols()
                                addParentCutoffObservation()

                                localdom:conflictAnalysis(self:getConflictPool(), mipworker:getGlobalDomain(),
                                    pseudocost)
                            elseif localdom:getChangedCols().n ~= 0 then
                                return self:evaluateNode()
                            end
                        end
                    end
                elseif lp:getObjective() > self:getCutoffBound() then
                    -- the LP is not solved to dual feasibility due to scaling/numerics
                    -- therefore we compute a conflict constraint as if the LP was bound
                    -- exceeding and propagate the local domain again. The lp relaxation
                    -- class will take care to consider the dual multipliers with an
                    -- increased zero tolerance due to the dual infeasibility when
                    -- computing the proof conBoundExceedingstraint.
                    self:addBoundExceedingConflict()
                    localdom:propagate()
                    if localdom:infeasible() then result = NodeResult.kBoundExceeding end
                end
            end
        elseif status == LpStatus.kInfeasible then
            if lp:getLpSolver():getModelStatus() == HighsModelStatus.kObjectiveBound then
                result = NodeResult.kBoundExceeding
            else
                result = NodeResult.kLpInfeasible
            end
            self:addInfeasibleConflict()
            addParentCutoffObservation()
        end
    end

    if result ~= NodeResult.kOpen then
        mipsolver.mipdata_.debugSolution:nodePruned(localdom, self:getCutoffBound())
        self.treeweight:add(math_ldexp(1.0, 1 - self:getCurrentDepth()))
        currnode.opensubtrees = 0
    elseif not self.inheuristic then
        if currnode.lower_bound > mipworker:getOptimalityLimit() then
            result = NodeResult.kSubOptimal
            self:addBoundExceedingConflict()
        end
    end

    return result
end

function HighsSearch:branch()
    local HighsLpRelaxation = H.HighsLpRelaxation
    local nodestack = self.nodestack
    local localdom = self.localdom
    local pseudocost = self.pseudocost
    local mipsolver = self.mipsolver

    nodestack[nodestack.n - 1].branchingdecision.column = -1
    self.inbranching = true

    local minrel = pseudocost:getMinReliable()
    local childLb = self:getCurrentLowerBound()
    local result = NodeResult.kOpen
    while nodestack[nodestack.n - 1].opensubtrees == 2 and HighsLpRelaxation.scaledOptimal(self.lp:getStatus()) and
        self.lp:getFractionalIntegers().n ~= 0 do
        local sbmaxiters = 0
        if minrel > 0 then
            local sbiters = self:getStrongBranchingLpIterations()
            sbmaxiters = 100000 + math_floor((self:getTotalLpIterations() - self:getHeuristicLpIterations() -
                self:getStrongBranchingLpIterations()) / 2)
            if mipsolver.mipdata_.numRestarts <= 2 then sbmaxiters = math_floor(sbmaxiters / 4) end
            if sbiters > sbmaxiters then
                pseudocost:setMinReliable(0)
            elseif sbiters > math_floor(sbmaxiters / 2) then
                local reductionratio = (sbiters - math_floor(sbmaxiters / 2)) /
                    (sbmaxiters - math_floor(sbmaxiters / 2))

                local minrelreduced = trunc(minrel - reductionratio * (minrel - 1))
                pseudocost:setMinReliable(math_min(minrel, minrelreduced))
            end
        end

        local degeneracyFac = self.lp:computeLPDegneracy(localdom)
        pseudocost:setDegeneracyFactor(degeneracyFac)
        if degeneracyFac >= 10.0 then pseudocost:setMinReliable(0) end
        -- if (!mipsolver.submip)
        --  printf("selecting branching cand with minrel=%d\n",
        --         pseudocost.getMinReliable());
        local downNodeLb = self:getCurrentLowerBound()
        local upNodeLb = self:getCurrentLowerBound()
        local branchcand
        branchcand, downNodeLb, upNodeLb = self:selectBranchingCandidate(sbmaxiters, downNodeLb, upNodeLb)
        -- if (!mipsolver.submip)
        --   printf("branching cand returned as %d\n", branchcand);
        local currnode = nodestack[nodestack.n - 1]
        childLb = currnode.lower_bound
        if branchcand ~= -1 then
            local branching = self.lp:getFractionalIntegers()[branchcand]
            local branching_first, branching_second = branching.first, branching.second
            currnode.branchingdecision.column = branching_first
            currnode.branching_point = branching_second

            local col = branching_first

            local childselrule = self.childselrule
            if childselrule == ChildSelectionRule.kUp then
                currnode.branchingdecision.boundtype = kLower
                currnode.branchingdecision.boundval = math_ceil(currnode.branching_point)
                currnode.other_child_lb = downNodeLb
                childLb = upNodeLb
            elseif childselrule == ChildSelectionRule.kDown then
                currnode.branchingdecision.boundtype = kUpper
                currnode.branchingdecision.boundval = math_floor(currnode.branching_point)
                currnode.other_child_lb = upNodeLb
                childLb = downNodeLb
            elseif childselrule == ChildSelectionRule.kRootSol then
                local downPrio = pseudocost:getAvgInferencesDown(col) + self:getEpsilon()
                local upPrio = pseudocost:getAvgInferencesUp(col) + self:getEpsilon()
                local downVal = math_floor(currnode.branching_point)
                local upVal = math_ceil(currnode.branching_point)
                if self.subrootsol.n ~= 0 then
                    local rootsol = self.subrootsol[col]
                    if rootsol < downVal then
                        rootsol = downVal
                    elseif rootsol > upVal then
                        rootsol = upVal
                    end

                    upPrio = upPrio * (1.0 + (currnode.branching_point - rootsol))
                    downPrio = downPrio * (1.0 + (rootsol - currnode.branching_point))
                else
                    if currnode.lp_objective ~= -kHighsInf then
                        self.subrootsol = vecCopy(self.lp:getSolution().col_value)
                    end
                    if self:getRootLpSol().n ~= 0 then
                        local rootsol = self:getRootLpSol()[col]
                        if rootsol < downVal then
                            rootsol = downVal
                        elseif rootsol > upVal then
                            rootsol = upVal
                        end

                        upPrio = upPrio * (1.0 + (currnode.branching_point - rootsol))
                        downPrio = downPrio * (1.0 + (rootsol - currnode.branching_point))
                    end
                end
                if upPrio + self:getEpsilon() >= downPrio then
                    currnode.branchingdecision.boundtype = kLower
                    currnode.branchingdecision.boundval = upVal
                    currnode.other_child_lb = downNodeLb
                    childLb = upNodeLb
                else
                    currnode.branchingdecision.boundtype = kUpper
                    currnode.branchingdecision.boundval = downVal
                    currnode.other_child_lb = upNodeLb
                    childLb = downNodeLb
                end
            elseif childselrule == ChildSelectionRule.kObj then
                if mipsolver:colCost(col) >= 0 then
                    currnode.branchingdecision.boundtype = kLower
                    currnode.branchingdecision.boundval = math_ceil(currnode.branching_point)
                    currnode.other_child_lb = downNodeLb
                    childLb = upNodeLb
                else
                    currnode.branchingdecision.boundtype = kUpper
                    currnode.branchingdecision.boundval = math_floor(currnode.branching_point)
                    currnode.other_child_lb = upNodeLb
                    childLb = downNodeLb
                end
            elseif childselrule == ChildSelectionRule.kRandom then
                if self.random:bit() then
                    currnode.branchingdecision.boundtype = kLower
                    currnode.branchingdecision.boundval = math_ceil(currnode.branching_point)
                    currnode.other_child_lb = downNodeLb
                    childLb = upNodeLb
                else
                    currnode.branchingdecision.boundtype = kUpper
                    currnode.branchingdecision.boundval = math_floor(currnode.branching_point)
                    currnode.other_child_lb = upNodeLb
                    childLb = downNodeLb
                end
            elseif childselrule == ChildSelectionRule.kBestCost then
                if pseudocost:getPseudocostUp(col, currnode.branching_point, self:getFeasTol()) >
                    pseudocost:getPseudocostDown(col, currnode.branching_point, self:getFeasTol()) then
                    currnode.branchingdecision.boundtype = kUpper
                    currnode.branchingdecision.boundval = math_floor(currnode.branching_point)
                    currnode.other_child_lb = upNodeLb
                    childLb = downNodeLb
                else
                    currnode.branchingdecision.boundtype = kLower
                    currnode.branchingdecision.boundval = math_ceil(currnode.branching_point)
                    currnode.other_child_lb = downNodeLb
                    childLb = upNodeLb
                end
            elseif childselrule == ChildSelectionRule.kWorstCost then
                if pseudocost:getPseudocostUp(col, currnode.branching_point) >=
                    pseudocost:getPseudocostDown(col, currnode.branching_point) then
                    currnode.branchingdecision.boundtype = kLower
                    currnode.branchingdecision.boundval = math_ceil(currnode.branching_point)
                    currnode.other_child_lb = downNodeLb
                    childLb = upNodeLb
                else
                    currnode.branchingdecision.boundtype = kUpper
                    currnode.branchingdecision.boundval = math_floor(currnode.branching_point)
                    currnode.other_child_lb = upNodeLb
                    childLb = downNodeLb
                end
            elseif childselrule == ChildSelectionRule.kDisjunction then
                local numnodesup
                local numnodesdown
                numnodesup = self:getNodeQueue():numNodesUp(col)
                numnodesdown = self:getNodeQueue():numNodesDown(col)
                if numnodesup > numnodesdown then
                    currnode.branchingdecision.boundtype = kLower
                    currnode.branchingdecision.boundval = math_ceil(currnode.branching_point)
                    currnode.other_child_lb = downNodeLb
                    childLb = upNodeLb
                elseif numnodesdown > numnodesup then
                    currnode.branchingdecision.boundtype = kUpper
                    currnode.branchingdecision.boundval = math_floor(currnode.branching_point)
                    currnode.other_child_lb = upNodeLb
                    childLb = downNodeLb
                else
                    if mipsolver:colCost(col) >= 0 then
                        currnode.branchingdecision.boundtype = kLower
                        currnode.branchingdecision.boundval = math_ceil(currnode.branching_point)
                        currnode.other_child_lb = downNodeLb
                        childLb = upNodeLb
                    else
                        currnode.branchingdecision.boundtype = kUpper
                        currnode.branchingdecision.boundval = math_floor(currnode.branching_point)
                        currnode.other_child_lb = upNodeLb
                        childLb = downNodeLb
                    end
                end
            elseif childselrule == ChildSelectionRule.kHybridInferenceCost then
                local upVal = math_ceil(currnode.branching_point)
                local downVal = math_floor(currnode.branching_point)
                local upScore = (1 + pseudocost:getAvgInferencesUp(col)) /
                    pseudocost:getPseudocostUp(col, currnode.branching_point, self:getFeasTol())
                local downScore = (1 + pseudocost:getAvgInferencesDown(col)) /
                    pseudocost:getPseudocostDown(col, currnode.branching_point, self:getFeasTol())

                if upScore >= downScore then
                    currnode.branchingdecision.boundtype = kLower
                    currnode.branchingdecision.boundval = upVal
                    currnode.other_child_lb = downNodeLb
                    childLb = upNodeLb
                else
                    currnode.branchingdecision.boundtype = kUpper
                    currnode.branchingdecision.boundval = downVal
                    currnode.other_child_lb = upNodeLb
                    childLb = downNodeLb
                end
            end
            result = NodeResult.kBranched
            break
        end

        result = self:evaluateNode()
        if result == NodeResult.kSubOptimal then break end
    end
    self.inbranching = false
    local currnode = nodestack[nodestack.n - 1]
    pseudocost:setMinReliable(minrel)
    pseudocost:setDegeneracyFactor(1.0)

    if currnode.opensubtrees ~= 2 or result == NodeResult.kSubOptimal then return result end

    if currnode.branchingdecision.column == -1 then
        local bestscore = -1.0
        -- solution branching failed, so choose any integer variable to branch
        -- on in case we have a different solution status could happen due to a
        -- fail in the LP solution process
        pseudocost:setDegeneracyFactor(1e6)

        local integralCols = self:getIntegralCols()
        for k = 0, integralCols.n - 1 do
            local i = integralCols[k]
            if not (localdom.col_upper_[i] - localdom.col_lower_[i] < 0.5) then
                local fracval
                if localdom.col_lower_[i] ~= -kHighsInf and localdom.col_upper_[i] ~= kHighsInf then
                    fracval = math_floor(0.5 * (localdom.col_lower_[i] + localdom.col_upper_[i] + 0.5)) + 0.5
                elseif localdom.col_lower_[i] ~= -kHighsInf then
                    fracval = localdom.col_lower_[i] + 0.5
                elseif localdom.col_upper_[i] ~= kHighsInf then
                    fracval = localdom.col_upper_[i] - 0.5
                else
                    fracval = 0.5
                end

                local score = pseudocost:getScore(i, fracval)

                if score > bestscore then
                    bestscore = score
                    local branchUpwards
                    local cost
                    if HighsLpRelaxation.unscaledDualFeasible(self.lp:getStatus()) then
                        cost = self.lp:getSolution().col_dual[i]
                    else
                        cost = mipsolver:colCost(i)
                    end
                    if math_abs(cost) > self:getFeasTol() and self:getCutoffBound() < kHighsInf then
                        -- branch in direction of worsening cost first in case the column has
                        -- cost and we do have an upper bound
                        branchUpwards = cost > 0
                    elseif pseudocost:getAvgInferencesUp(i) > pseudocost:getAvgInferencesDown(i) + self:getFeasTol() then
                        -- column does not have (reduced) cost above tolerance so branch in
                        -- direction of more inferences
                        branchUpwards = true
                    elseif pseudocost:getAvgInferencesUp(i) < pseudocost:getAvgInferencesDown(i) - self:getFeasTol() then
                        branchUpwards = false
                    else
                        -- number of inferences give a tie, so we branch in the direction that
                        -- does have a less recent domain change to avoid branching the same
                        -- integer column into the same direction over and over
                        local _, colLowerPos = localdom:getColLowerPos(i, localdom:getNumDomainChanges())
                        local _, colUpperPos = localdom:getColUpperPos(i, localdom:getNumDomainChanges())
                        branchUpwards = colLowerPos <= colUpperPos
                    end
                    if branchUpwards then
                        local upval = math_ceil(fracval)
                        currnode.branching_point = upval
                        currnode.branchingdecision.boundtype = kLower
                        currnode.branchingdecision.column = i
                        currnode.branchingdecision.boundval = upval
                    else
                        local downval = math_floor(fracval)
                        currnode.branching_point = downval
                        currnode.branchingdecision.boundtype = kUpper
                        currnode.branchingdecision.column = i
                        currnode.branchingdecision.boundval = downval
                    end
                end
            end
        end

        pseudocost:setDegeneracyFactor(1)
    end

    if currnode.branchingdecision.column == -1 then
        if self.lp:getStatus() == HighsLpRelaxation.Status.kOptimal then
            -- if the LP was solved to optimality and all columns are fixed, then this
            -- particular assignment is not feasible or has a worse objective in the
            -- original space, otherwise the node would not be open. Hence we prune
            -- this particular assignment
            currnode.opensubtrees = 0
            result = NodeResult.kLpInfeasible
            return result
        end
        self.lp:setIterationLimit()

        -- create a fresh LP only with model rows since all integer columns are
        -- fixed, the cutting planes are not required and the LP could not be solved
        -- so we want to make it as easy as possible
        --
        -- LP relaxation instantiation
        local lpCopy = HighsLpRelaxation.new(mipsolver)
        lpCopy:setProfiling(mipsolver.profiling_)
        lpCopy:loadModel()
        lpCopy:getLpSolver():changeColsBounds(0, mipsolver:numCol() - 1, localdom.col_lower_, localdom.col_upper_)
        -- temporarily use the fresh LP for the HighsSearch class
        local tmpLp = lpCopy
        tmpLp, self.lp = self.lp, tmpLp

        -- reevaluate the node with LP presolve enabled
        self.lp:getLpSolver():setOptionValue("presolve", H.kHighsOnString)
        result = self:evaluateNode()

        if result == NodeResult.kOpen then
            -- LP still not solved, reevaluate with primal simplex
            self.lp:getLpSolver():clearSolver()
            self.lp:getLpSolver():setOptionValue("simplex_strategy", H.kSimplexStrategyPrimal)
            result = self:evaluateNode()
            self.lp:getLpSolver():setOptionValue("simplex_strategy", H.kSimplexStrategyDual)
            if result == NodeResult.kOpen then
                -- LP still not solved, reevaluate with IPM instead of simplex
                self.lp:getLpSolver():clearSolver()
                self.lp:getLpSolver():setOptionValue("solver", "ipm")
                result = self:evaluateNode()

                if result == NodeResult.kOpen then
                    -- (the warning "Failed to solve node with all integer columns
                    -- fixed. Declaring node infeasible." is dropped)
                    -- LP still not solved, give up and declare as infeasible
                    currnode.opensubtrees = 0
                    result = NodeResult.kLpInfeasible
                end
            end
        end

        -- restore old lp relaxation
        tmpLp, self.lp = self.lp, tmpLp

        return result
    end

    -- finally open a new node with the branching decision added
    -- and remember that we have one open subtree left
    local domchgPos = localdom:getDomainChangeStack().n

    local passStabilizerToChildNode = self:orbitsValidInChildNode(currnode.branchingdecision)
    localdom:changeBound(currnode.branchingdecision:copy())
    currnode.opensubtrees = 1
    vecPush(nodestack, NodeData.new(stdmax(childLb, currnode.lower_bound), currnode.estimate, currnode.nodeBasis,
        passStabilizerToChildNode and currnode.stabilizerOrbits or nil))
    nodestack[nodestack.n - 1].domgchgStackPos = domchgPos

    return NodeResult.kBranched
end

-- bool backtrack(bool recoverBasis = true): backtrack one level in DFS manner
function HighsSearch:backtrack(recoverBasis)
    if recoverBasis == nil then recoverBasis = true end
    local nodestack = self.nodestack
    local localdom = self.localdom
    if nodestack.n == 0 then return false end
    while true do
        while nodestack[nodestack.n - 1].opensubtrees == 0 do
            self.countTreeWeight = true
            self.depthoffset = self.depthoffset + nodestack[nodestack.n - 1].skipDepthCount
            if nodestack.n == 1 then
                if recoverBasis and nodestack[nodestack.n - 1].nodeBasis then
                    self.lp:setStoredBasis(nodestack[nodestack.n - 1].nodeBasis)
                    nodestack[nodestack.n - 1].nodeBasis = nil
                end
                vecPop(nodestack)
                localdom:backtrackToGlobal()
                self.lp:flushDomain(localdom)
                if recoverBasis then self.lp:recoverBasis() end
                return false
            end

            vecPop(nodestack)
            localdom:backtrack()

            if nodestack[nodestack.n - 1].opensubtrees ~= 0 then
                self.countTreeWeight = nodestack[nodestack.n - 1].skipDepthCount == 0
                -- repropagate the node, as it may have become infeasible due to
                -- conflicts
                local oldNumDomchgs = localdom:getNumDomainChanges()
                local oldNumChangedCols = localdom:getChangedCols().n
                localdom:propagate()
                if not localdom:infeasible() and oldNumDomchgs ~= localdom:getNumDomainChanges() then
                    if nodestack[nodestack.n - 1].stabilizerOrbits then
                        nodestack[nodestack.n - 1].stabilizerOrbits:orbitalFixing(localdom)
                    else
                        self:getSymmetries():propagateOrbitopes(localdom)
                    end
                end
                if localdom:infeasible() then
                    localdom:clearChangedCols(oldNumChangedCols)
                    if self.countTreeWeight then self.treeweight:add(math_ldexp(1.0, -self:getCurrentDepth())) end
                    nodestack[nodestack.n - 1].opensubtrees = 0
                end
            end
        end

        local currnode = nodestack[nodestack.n - 1]

        currnode.opensubtrees = 0
        self:flipBranchingDecision(currnode)
        local domchgPos = localdom:getDomainChangeStack().n

        local numChangedCols = localdom:getChangedCols().n
        local passStabilizerToChildNode = self:orbitsValidInChildNode(currnode.branchingdecision)
        localdom:changeBound(currnode.branchingdecision:copy())
        local nodelb = stdmax(currnode.lower_bound, currnode.other_child_lb)
        local prune = nodelb > self:getCutoffBound() or localdom:infeasible()
        if not prune then
            localdom:propagate()
            prune = localdom:infeasible()
            if prune then
                localdom:conflictAnalysis(self:getConflictPool(), self.mipworker:getGlobalDomain(), self.pseudocost)
            end
        end
        if not prune then
            self:getSymmetries():propagateOrbitopes(localdom)
            prune = localdom:infeasible()
        end
        if not prune and passStabilizerToChildNode and currnode.stabilizerOrbits then
            currnode.stabilizerOrbits:orbitalFixing(localdom)
            prune = localdom:infeasible()
        end
        if prune then
            localdom:backtrack()
            localdom:clearChangedCols(numChangedCols)
            if self.countTreeWeight then self.treeweight:add(math_ldexp(1.0, -self:getCurrentDepth())) end
        else
            vecPush(nodestack, NodeData.new(nodelb, currnode.estimate, currnode.nodeBasis,
                passStabilizerToChildNode and currnode.stabilizerOrbits or nil))

            self.lp:flushDomain(localdom)
            nodestack[nodestack.n - 1].domgchgStackPos = domchgPos
            break
        end
    end

    if recoverBasis and nodestack[nodestack.n - 1].nodeBasis then
        self.lp:setStoredBasis(nodestack[nodestack.n - 1].nodeBasis)
        self.lp:recoverBasis()
    end

    return true
end

-- bool backtrackPlunge(): backtrack until the next node (DFS manner) that can
-- be worthwhile to continue the plunge. Put unpromising nodes to workers
-- processedNodes
function HighsSearch:backtrackPlunge()
    local nodestack = self.nodestack
    local localdom = self.localdom

    if nodestack.n == 0 then return false end

    while true do
        while nodestack[nodestack.n - 1].opensubtrees == 0 do
            self.countTreeWeight = true
            self.depthoffset = self.depthoffset + nodestack[nodestack.n - 1].skipDepthCount

            if nodestack.n == 1 then
                if nodestack[nodestack.n - 1].nodeBasis then
                    self.lp:setStoredBasis(nodestack[nodestack.n - 1].nodeBasis)
                    nodestack[nodestack.n - 1].nodeBasis = nil
                end
                vecPop(nodestack)
                localdom:backtrackToGlobal()
                self.lp:flushDomain(localdom)
                self.lp:recoverBasis()
                return false
            end

            vecPop(nodestack)
            localdom:backtrack()

            if nodestack[nodestack.n - 1].opensubtrees ~= 0 then
                self.countTreeWeight = nodestack[nodestack.n - 1].skipDepthCount == 0
                -- repropagate the node, as it may have become infeasible due to
                -- conflicts
                local oldNumDomchgs = localdom:getNumDomainChanges()
                local oldNumChangedCols = localdom:getChangedCols().n
                localdom:propagate()
                if not localdom:infeasible() and oldNumDomchgs ~= localdom:getNumDomainChanges() then
                    if nodestack[nodestack.n - 1].stabilizerOrbits then
                        nodestack[nodestack.n - 1].stabilizerOrbits:orbitalFixing(localdom)
                    else
                        self:getSymmetries():propagateOrbitopes(localdom)
                    end
                end
                if localdom:infeasible() then
                    localdom:clearChangedCols(oldNumChangedCols)
                    if self.countTreeWeight then self.treeweight:add(math_ldexp(1.0, -self:getCurrentDepth())) end
                    nodestack[nodestack.n - 1].opensubtrees = 0
                end
            end
        end

        local currnode = nodestack[nodestack.n - 1]

        currnode.opensubtrees = 0
        self:flipBranchingDecision(currnode)

        local domchgPos = localdom:getDomainChangeStack().n
        local numChangedCols = localdom:getChangedCols().n
        local passStabilizerToChildNode = self:orbitsValidInChildNode(currnode.branchingdecision)
        localdom:changeBound(currnode.branchingdecision:copy())
        local nodelb = stdmax(currnode.lower_bound, currnode.other_child_lb)
        local prune = nodelb > self:getCutoffBound() or localdom:infeasible()
        if not prune then
            localdom:propagate()
            prune = localdom:infeasible()
            if prune then
                localdom:conflictAnalysis(self:getConflictPool(), self.mipworker:getGlobalDomain(), self.pseudocost)
            end
        end
        if not prune then
            self:getSymmetries():propagateOrbitopes(localdom)
            prune = localdom:infeasible()
        end
        if not prune and passStabilizerToChildNode and currnode.stabilizerOrbits then
            currnode.stabilizerOrbits:orbitalFixing(localdom)
            prune = localdom:infeasible()
        end
        if prune then
            localdom:backtrack()
            localdom:clearChangedCols(numChangedCols)
            if self.countTreeWeight then self.treeweight:add(math_ldexp(1.0, -self:getCurrentDepth())) end
        else
            nodelb = stdmax(nodelb, localdom:getObjectiveLowerBound())
            local nodeToQueue = nodelb > self.mipworker:getOptimalityLimit()

            if nodeToQueue then
                -- if (!mipsolver.submip) printf("node goes to queue\n");
                self:stashNodeToProcessed(nodelb, nodestack[nodestack.n - 1].estimate, self:getCurrentDepth() + 1)
                localdom:backtrack()
                localdom:clearChangedCols(numChangedCols)
            else
                vecPush(nodestack, NodeData.new(nodelb, currnode.estimate, currnode.nodeBasis,
                    passStabilizerToChildNode and currnode.stabilizerOrbits or nil))

                self.lp:flushDomain(localdom)
                nodestack[nodestack.n - 1].domgchgStackPos = domchgPos
                break
            end
        end
    end

    if nodestack[nodestack.n - 1].nodeBasis then
        self.lp:setStoredBasis(nodestack[nodestack.n - 1].nodeBasis)
        self.lp:recoverBasis()
    end

    return true
end

-- bool backtrackUntilDepth(HighsInt targetDepth): for heuristics. Will discard
-- nodes above targetDepth regardless of their status
function HighsSearch:backtrackUntilDepth(targetDepth)
    local nodestack = self.nodestack
    local localdom = self.localdom
    if nodestack.n == 0 then return false end
    if self:getCurrentDepth() >= targetDepth then nodestack[nodestack.n - 1].opensubtrees = 0 end

    while nodestack[nodestack.n - 1].opensubtrees == 0 do
        self.depthoffset = self.depthoffset + nodestack[nodestack.n - 1].skipDepthCount
        vecPop(nodestack)

        localdom:backtrack()
        if nodestack.n == 0 then
            self.lp:flushDomain(localdom)
            return false
        end

        if self:getCurrentDepth() >= targetDepth then nodestack[nodestack.n - 1].opensubtrees = 0 end
    end

    local currnode = nodestack[nodestack.n - 1]
    currnode.opensubtrees = 0
    self:flipBranchingDecision(currnode)

    local domchgPos = localdom:getDomainChangeStack().n
    local passStabilizerToChildNode = self:orbitsValidInChildNode(currnode.branchingdecision)
    localdom:changeBound(currnode.branchingdecision:copy())
    vecPush(nodestack, NodeData.new(currnode.lower_bound, currnode.estimate, currnode.nodeBasis,
        passStabilizerToChildNode and currnode.stabilizerOrbits or nil))

    self.lp:flushDomain(localdom)
    nodestack[nodestack.n - 1].domgchgStackPos = domchgPos
    if nodestack[nodestack.n - 1].nodeBasis and
        nodestack[nodestack.n - 1].nodeBasis.row_status.n == self.lp:getLp().num_row_ then
        self.lp:setStoredBasis(nodestack[nodestack.n - 1].nodeBasis)
    end
    self.lp:recoverBasis()

    return true
end

-- void printDisplayLine(char first, bool header = false): declared in HighsSearch.h, defined
-- nowhere in HiGHS 1.16.0 (the display line is HighsMipSolverData::printDisplayLine)
function HighsSearch:printDisplayLine(first, header) H.notPorted("HighsSearch::printDisplayLine") end

-- NodeResult dive(int64_t nodeLim = std::numeric_limits<int64_t>::max())
function HighsSearch:dive(nodeLim)
    if nodeLim == nil then nodeLim = math.huge end
    self.reliableatnode:clear()

    while true do
        self.nnodes = self.nnodes + 1
        local result = self:evaluateNode()

        if self:checkLimits(self.nnodes) then return result end

        if result ~= NodeResult.kOpen then return result end

        result = self:branch()
        if result ~= NodeResult.kBranched then return result end
        if self.nnodes >= nodeLim then return result end
    end
end

function HighsSearch:getLocalDomain() return self.localdom end

function HighsSearch:getPseudoCost() return self.pseudocost end

-- void solveDepthFirst(int64_t maxbacktracks = 1, int64_t maxnodes = std::numeric_limits<int64_t>::max())
function HighsSearch:solveDepthFirst(maxbacktracks, maxnodes)
    if maxbacktracks == nil then maxbacktracks = 1 end
    if maxnodes == nil then maxnodes = math.huge end
    repeat
        if maxbacktracks == 0 then break end

        local result = self:dive(maxnodes)
        -- if a limit was reached the result might be open
        if result == NodeResult.kOpen then break end
        if self.nnodes >= maxnodes then break end

        maxbacktracks = maxbacktracks - 1
    until not self:backtrack()
end

function HighsSearch:getFeasTol() return self.mipsolver.mipdata_.feastol end

function HighsSearch:getUpperLimit()
    local mipdata = self.mipsolver.mipdata_
    if not mipdata:parallelLockActive() then
        return mipdata.upper_limit
    else
        return self.mipworker.upper_limit
    end
end

function HighsSearch:getEpsilon() return self.mipsolver.mipdata_.epsilon end

function HighsSearch:getRootLpSol() return self.mipsolver.mipdata_.rootlpsol end

function HighsSearch:getIntegralCols() return self.mipsolver.mipdata_.integral_cols end

function HighsSearch:getDomain() return self.mipworker:getGlobalDomain() end

function HighsSearch:getConflictPool() return self.mipworker:getConflictPool() end

function HighsSearch:getCutPool() return self.mipworker:getCutPool() end

function HighsSearch:getNodeQueue() return self.mipsolver.mipdata_.nodequeue end

function HighsSearch:checkLimits(nodeOffset)
    if nodeOffset == nil then nodeOffset = 0 end
    local mipdata = self.mipsolver.mipdata_
    if mipdata:parallelLockActive() then return self:checkLocalLimits() end
    return mipdata:checkLimits(nodeOffset)
end

function HighsSearch:checkLocalLimits()
    local mipsolver = self.mipsolver
    local mipdata = mipsolver.mipdata_
    local mipworker = self.mipworker
    local options = mipsolver.options_mip_
    if mipdata:terminatorActive() then
        if mipdata:terminatorTerminated() then return true end
    end

    -- worker_lp_iterations_stop.load(std::memory_order_relaxed): the atomic is a number
    local stop = mipdata.worker_lp_iterations_stop
    if stop <= self.lpiterations then return true end

    if not mipsolver.submip and mipworker.upper_bound < kHighsInf and options.objective_target > -kHighsInf then
        local internal_target = mipsolver.orig_model_.sense_ * options.objective_target - mipsolver.model_.offset_
        if mipworker.upper_bound < internal_target then return true end
    end

    if options.mip_max_nodes ~= kHighsIInf and mipdata.num_nodes + self.nnodes >= options.mip_max_nodes then
        return true
    end

    if options.mip_max_leaves ~= kHighsIInf and mipdata.num_leaves + self.nleaves >= options.mip_max_leaves then
        return true
    end

    if options.time_limit < kHighsInf and mipTimerRead(mipsolver) >= options.time_limit then return true end

    return false
end

function HighsSearch:getSymmetries() return self.mipsolver.mipdata_.symmetries end

function HighsSearch:addIncumbent(sol, solobj, solution_source, print_display_line)
    if print_display_line == nil then print_display_line = true end
    local mipdata = self.mipsolver.mipdata_
    if mipdata:parallelLockActive() then
        return self.mipworker:addIncumbent(sol, solobj, solution_source)
    else
        return mipdata:addIncumbent(sol, solobj, solution_source, print_display_line)
    end
end
