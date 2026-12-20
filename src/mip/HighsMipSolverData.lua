-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsMipSolverData.cpp and HighsMipSolverData.h, HiGHS 1.16.0. MIT licence.
--
-- The data of a MIP solve: H.HighsMipSolverData.new(mipsolver), made by HighsMipSolver:run().
-- Also the struct HighsPrimaDualIntegral and the enum MipSolutionSource (H.MipSolutionSource, and
-- each enumerator bare: H.kSolutionSourceNone, ...). The members of HighsTerminator that this .cpp
-- defines are in mip/HighsMipSolver.lua with their struct.
--
-- Members keep their names and meaning. The std::deque members (lps, cutpools, conflictpools,
-- domains, pseudocosts, workers) are vectors; getDomain(), getLp(), getCutPool(),
-- getConflictPool() and getPseudoCost() return entry 0. pruned_treeweight is a HighsCDouble,
-- changed in place (:set, :add). globalOrbits (a std::shared_ptr) is a table or nil.
-- worker_lp_iterations_stop (std::atomic<int64_t>) is a plain number; its "max" is math.huge.
-- rowintegral holds booleans.
--
-- Calling conventions of this file:
--   gap, lb, ub = limitsToGap(use_lower_bound, use_upper_bound)
--   dual_bound, primal_bound, mip_rel_gap = limitsToBounds()
--   rowlen, rowinds, rowvals, start = getRow(row): rowinds and rowvals are ARindex_ and ARvalue_
--       themselves (the C++ returns pointers into them), the row being at start .. start + rowlen - 1
--   getInfeasibleRows(solution) returns a vector of tuples, each a table with std::get<0..2> at
--       [0] (row), [1] (+1 or -1) and [2] (the difference)
--   result, ncuts, status = rootSeparationRound(worker, sepa, ncuts, status)
--   symData = startSymmetryDetection(taskGroup, symData); symData = finishSymmetryDetection(...)
--   (std::unique_ptr<SymmetryDetectionData>& is passed in and returned; nil is the null pointer)
--
-- Classes and functions of other files are read from H when they are called; one that is not
-- there raises "not ported: <name>".
--
-- Differences from HiGHS in this file:
--   * One thread: highs::parallel::TaskGroup is a local stand-in with the semantics of HiGHS on
--     one thread: spawn() queues the task, sync() runs the task spawned last, taskWait() runs them
--     all, cancel() drops them, and a group that goes out of scope drops what it still holds. So
--     the analytic centre and the symmetry detection run where the solver synchronises with them.
--   * checkLimits() calls H.tick(); when it returns true (the solve was cancelled), the model
--     status becomes kInterrupt and the limit counts as reached.
--   * The profiling clocks and the "MIP-Timing" lines are dropped (PORTING.md, "No output");
--     timer_ is read through mipsolver.timer_ if there is one, otherwise the clock reads 0.
--   * The #ifdef HIGHS_DEBUGSOL blocks are left out (the macro is not set).
--   * `goto try_again` and `goto restart` are loops.
--   * assert is dropped; highsLogDev calls are dropped, highsLogUser calls are kept; the printf of
--     reportOriginalPresolvedCol goes to H.stdout.
--   * The thread counts in the "Solving MIP model with" line are 1.
local H = LibILP.highs

local HighsModelStatus = H.HighsModelStatus
local HighsPresolveStatus = H.HighsPresolveStatus
local HighsVarType = H.HighsVarType
local HighsLogType = H.HighsLogType
local HighsBasisStatus = H.HighsBasisStatus
local HighsCDouble = H.HighsCDouble
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf
local kHighsIInf = H.kHighsIInf
local vec, vecNew, vecPush, vecClear, vecCopy, vecResize, vecAssign =
    H.vec, H.vecNew, H.vecPush, H.vecClear, H.vecCopy, H.vecResize, H.vecAssign
local math_abs, math_max, math_min, math_floor, math_ceil, math_sqrt, math_log, math_frexp, math_ldexp =
    math.abs, math.max, math.min, math.floor, math.ceil, math.sqrt, math.log, math.frexp, math.ldexp
local stdmin, stdmax = H.stdmin, H.stdmax
local string_format, string_sub = string.format, string.sub
local setmetatable, type = setmetatable, type

-- std::numeric_limits<int64_t>::max(), the "no stop" value of worker_lp_iterations_stop: it is
-- only compared (==, ~=, <, <=) with LP iteration counts and with itself, so an infinity behaves
-- the same (a double cannot hold 2^63 - 1)
local kInt64Max = math.huge

-- A class or function of a file that may not be written yet, by its name in H
local function need(name)
    local found = H[name]
    if found == nil then H.notPorted(name) end
    return found
end

local function highsLogUser(...) return need("highsLogUser")(...) end

local function fractionality(value) return (need("fractionality")(value)) end

-- HighsLpRelaxation::Status and the static members of HighsLpRelaxation, read when needed
local function LpRelaxation() return need("HighsLpRelaxation") end
local function LpStatus() return need("HighsLpRelaxation").Status end
local function Reason() return need("HighsDomain").Reason end

local function timerRead(timer, i_clock)
    if timer then return timer:read(i_clock) end
    return 0
end

local function timerStart(timer, i_clock)
    if timer then timer:start(i_clock) end
end

local function timerStop(timer, i_clock)
    if timer then timer:stop(i_clock) end
end

-- std::vector<T> to = from, where `to` is a table that others may hold
local function vecSet(to, from)
    local n = from.n
    for index = 0, n - 1 do to[index] = from[index] end
    to.n = n
end

-- std::log2, exact for a power of two
local function log2(value)
    local mantissa, exponent = math_frexp(value)
    return math_log(2 * mantissa) / math_log(2) + (exponent - 1)
end

local function log10(value)
    local math_log10 = math.log10
    if math_log10 then return math_log10(value) end
    return math_log(value) / math_log(10)
end

-- conversion of a double to an integer, as C++ truncates
local function trunc(value)
    if value >= 0 then return math_floor(value) end
    return math_ceil(value)
end

-- std::round: halves away from zero
local function round(value)
    if value >= 0 then return math_floor(value + 0.5) end
    return -math_floor(-value + 0.5)
end

-- std::nextafter(x, -kHighsInf)
local function nextafterDown(x)
    if H.isnan(x) or x == -kHighsInf then return x end
    if x == kHighsInf then return 1.7976931348623157e308 end
    if x == 0 then return -4.9406564584124654e-324 end
    local mantissa, exponent = math_frexp(x)
    local ulp
    if x > 0 and mantissa == 0.5 then
        ulp = math_ldexp(1, exponent - 54)
    else
        ulp = math_ldexp(1, exponent - 53)
    end
    if ulp < 4.9406564584124654e-324 then ulp = 4.9406564584124654e-324 end
    return x - ulp
end

--------------------------------------------------------------------------
-- highs::parallel::TaskGroup on one thread
--------------------------------------------------------------------------
local TaskGroup = {}
TaskGroup.__index = TaskGroup

function TaskGroup.new() return setmetatable({ tasks = {}, n = 0 }, TaskGroup) end

function TaskGroup:spawn(f)
    self.n = self.n + 1
    self.tasks[self.n] = f
end

-- runs the task spawned last, unless it was cancelled
function TaskGroup:sync()
    local n = self.n
    if n == 0 then return end
    local f = self.tasks[n]
    self.tasks[n] = nil
    self.n = n - 1
    if f then f() end
end

function TaskGroup:taskWait()
    while self.n > 0 do self:sync() end
end

function TaskGroup:cancel()
    for i = 1, self.n do self.tasks[i] = false end
end

--------------------------------------------------------------------------
-- struct HighsPrimaDualIntegral
--------------------------------------------------------------------------
local HighsPrimaDualIntegral = {}
HighsPrimaDualIntegral.__index = HighsPrimaDualIntegral
H.HighsPrimaDualIntegral = HighsPrimaDualIntegral

-- (the C++ leaves the members uninitialised)
function HighsPrimaDualIntegral.new()
    return setmetatable({ value = 0, prev_lb = 0, prev_ub = 0, prev_gap = 0, prev_time = 0 }, HighsPrimaDualIntegral)
end

function HighsPrimaDualIntegral:initialise() self.value = -kHighsInf end

--------------------------------------------------------------------------
-- enum MipSolutionSource : int
--------------------------------------------------------------------------
H.MipSolutionSource = {
    kSolutionSourceNone = -1,
    kSolutionSourceMin = -1,
    --  kSolutionSourceInitial, // 0
    kSolutionSourceBranching = 0, -- B
    kSolutionSourceCentralRounding = 1, -- C
    kSolutionSourceFeasibilityPump = 2, -- F
    kSolutionSourceHeuristic = 3, -- H
    kSolutionSourceShifting = 4, -- I
    kSolutionSourceFeasibilityJump = 5, -- J
    kSolutionSourceSubMip = 6, -- L
    kSolutionSourceEmptyMip = 7, -- P
    kSolutionSourceRandomizedRounding = 8, -- R
    kSolutionSourceSolveLp = 9, -- S
    kSolutionSourceEvaluateNode = 10, -- T
    kSolutionSourceUnbounded = 11, -- U
    kSolutionSourceUserSolution = 12, -- X
    kSolutionSourceHighsSolution = 13, -- Y
    kSolutionSourceZiRound = 14, -- Z
    kSolutionSourceTrivialL = 15, -- l
    kSolutionSourceTrivialP = 16, -- p
    kSolutionSourceTrivialU = 17, -- u
    kSolutionSourceTrivialZ = 18, -- z
    kSolutionSourceCleanup = 19,
    kSolutionSourceCount = 20,
}
for key, value in pairs(H.MipSolutionSource) do H[key] = value end

local kSolutionSourceNone = H.kSolutionSourceNone
local kSolutionSourceBranching = H.kSolutionSourceBranching
local kSolutionSourceCentralRounding = H.kSolutionSourceCentralRounding
local kSolutionSourceFeasibilityPump = H.kSolutionSourceFeasibilityPump
local kSolutionSourceHeuristic = H.kSolutionSourceHeuristic
local kSolutionSourceShifting = H.kSolutionSourceShifting
local kSolutionSourceFeasibilityJump = H.kSolutionSourceFeasibilityJump
local kSolutionSourceSubMip = H.kSolutionSourceSubMip
local kSolutionSourceEmptyMip = H.kSolutionSourceEmptyMip
local kSolutionSourceRandomizedRounding = H.kSolutionSourceRandomizedRounding
local kSolutionSourceSolveLp = H.kSolutionSourceSolveLp
local kSolutionSourceEvaluateNode = H.kSolutionSourceEvaluateNode
local kSolutionSourceUnbounded = H.kSolutionSourceUnbounded
local kSolutionSourceUserSolution = H.kSolutionSourceUserSolution
local kSolutionSourceHighsSolution = H.kSolutionSourceHighsSolution
local kSolutionSourceZiRound = H.kSolutionSourceZiRound
local kSolutionSourceTrivialL = H.kSolutionSourceTrivialL
local kSolutionSourceTrivialP = H.kSolutionSourceTrivialP
local kSolutionSourceTrivialU = H.kSolutionSourceTrivialU
local kSolutionSourceTrivialZ = H.kSolutionSourceTrivialZ
local kSolutionSourceCleanup = H.kSolutionSourceCleanup
local kSolutionSourceCount = H.kSolutionSourceCount

--------------------------------------------------------------------------
-- struct HighsMipSolverData
--------------------------------------------------------------------------
-- (a table that a file loaded before this one may already have given methods to, such as
-- feasibilityJump of mip/HighsFeasibilityJump, is kept)
local HighsMipSolverData = H.HighsMipSolverData or {}
HighsMipSolverData.__index = HighsMipSolverData
H.HighsMipSolverData = HighsMipSolverData

-- struct SymmetryDetectionData
local SymmetryDetectionData = {}
SymmetryDetectionData.__index = SymmetryDetectionData
HighsMipSolverData.SymmetryDetectionData = SymmetryDetectionData

function SymmetryDetectionData.new()
    return setmetatable({
        symDetection = need("HighsSymmetryDetection").new(),
        symmetries = need("HighsSymmetries").new(),
        detectionTime = 0.0,
    }, SymmetryDetectionData)
end

function HighsMipSolverData.new(mipsolver)
    local options_mip_ = mipsolver.options_mip_
    local self = setmetatable({}, HighsMipSolverData)
    -- (the members in the order of their declaration, as C++ initialises them)
    self.mipsolver = mipsolver

    self.lps = vec()
    self.cutpools = vec()
    self.conflictpools = vec()
    self.domains = vec()
    self.pseudocosts = vec(need("HighsPseudocost").new())
    self.workers = vec()
    self.parallel_lock = false
    self.worker_lp_iterations_stop = kInt64Max

    self.heuristics = need("HighsPrimalHeuristics").new(mipsolver)
    self.cliquetable = need("HighsCliqueTable").new(mipsolver:numCol())
    self.implications = need("HighsImplications").new(mipsolver)
    self.redcostfixing = need("HighsRedcostFixing").new()
    self.objectiveFunction = need("HighsObjectiveFunction").new(mipsolver)
    self.postSolveStack = need("HighsPostsolveStack").new()
    self.presolve_status = HighsPresolveStatus.kNotSet
    self.presolvedModel = H.HighsLp.new()
    self.cliquesExtracted = false
    self.rowMatrixSet = false
    self.analyticCenterComputed = false
    self.analyticCenterStatus = HighsModelStatus.kNotset
    self.detectSymmetries = false
    self.numRestarts = 0
    self.numRestartsRoot = 0
    self.numCliqueEntriesAfterPresolve = 0
    self.numCliqueEntriesAfterFirstPresolve = 0

    self.ARstart_ = vec()
    self.ARindex_ = vec()
    self.ARvalue_ = vec()
    self.maxAbsRowCoef = vec()
    self.rowintegral = vec()
    self.uplocks = vec()
    self.downlocks = vec()
    self.integer_cols = vec()
    self.implint_cols = vec()
    self.integral_cols = vec()
    self.continuous_cols = vec()

    self.symmetries = need("HighsSymmetries").new()
    self.globalOrbits = nil

    self.feastol = 0.0
    self.epsilon = 0.0
    self.heuristic_effort = 0.0
    self.dispfreq = 0
    self.analyticCenter = vec()
    self.firstlpsol = vec()
    self.rootlpsol = vec()
    self.firstlpsolobj = -kHighsInf
    self.firstrootbasis = H.HighsBasis.new()
    self.rootlpsolobj = -kHighsInf
    self.numintegercols = 0
    self.maxTreeSizeLog2 = 0

    self.pruned_treeweight = HighsCDouble.new(0)
    self.avgrootlpiters = 0.0
    self.disptime = 0.0
    self.last_disptime = 0.0
    self.firstrootlpiters = 0
    self.num_nodes = 0
    self.num_leaves = 0
    self.num_leaves_before_run = 0
    self.num_nodes_before_run = 0
    self.total_repair_lp = 0
    self.total_repair_lp_feasible = 0
    self.total_repair_lp_iterations = 0
    self.total_lp_iterations = 0
    self.heuristic_lp_iterations = 0
    self.sepa_lp_iterations = 0
    self.sb_lp_iterations = 0
    self.total_lp_iterations_before_run = 0
    self.heuristic_lp_iterations_before_run = 0
    self.sepa_lp_iterations_before_run = 0
    self.sb_lp_iterations_before_run = 0
    self.num_disp_lines = 0

    self.numImprovingSols = 0
    self.lower_bound = -kHighsInf
    self.upper_bound = kHighsInf
    self.upper_limit = kHighsInf
    self.optimality_limit = kHighsInf
    self.incumbent = vec()

    self.nodequeue = need("HighsNodeQueue").new()

    self.primal_dual_integral = HighsPrimaDualIntegral.new()

    self.debugSolution = need("HighsDebugSol").new(mipsolver)

    -- the body of the constructor
    vecPush(self.lps, need("HighsLpRelaxation").new(mipsolver))
    vecPush(self.domains, need("HighsDomain").new(mipsolver))
    vecPush(self.conflictpools,
        need("HighsConflictPool").new(5 * options_mip_.mip_pool_age_limit, options_mip_.mip_pool_soft_limit))
    vecPush(self.cutpools, need("HighsCutPool").new(mipsolver:numCol(), options_mip_.mip_pool_age_limit,
        options_mip_.mip_pool_soft_limit, 0))
    self:getDomain():addCutpool(self:getCutPool())
    self:getDomain():addConflictPool(self:getConflictPool())
    self.cliquetable:setAllowParallel(not mipsolver.submip)
    self.worker_lp_iterations_stop = kInt64Max
    return self
end

function HighsMipSolverData:solutionSourceToString(solution_source, code)
    if code == nil then code = true end
    if solution_source == kSolutionSourceNone then
        if code then return " " end
        return "None"
        --  } else if (solution_source == kSolutionSourceInitial) {
        --    if (code) return "0";
        --    return "Initial";
    elseif solution_source == kSolutionSourceBranching then
        if code then return "B" end
        return "Branching"
    elseif solution_source == kSolutionSourceCentralRounding then
        if code then return "C" end
        return "Central rounding"
    elseif solution_source == kSolutionSourceFeasibilityPump then
        if code then return "F" end
        return "Feasibility pump"
    elseif solution_source == kSolutionSourceHeuristic then
        if code then return "H" end
        return "Heuristic"
    elseif solution_source == kSolutionSourceShifting then
        if code then return "I" end
        return "Shifting"
    elseif solution_source == kSolutionSourceFeasibilityJump then
        if code then return "J" end
        return "Feasibility jump"
    elseif solution_source == kSolutionSourceSubMip then
        if code then return "L" end
        return "Sub-MIP"
    elseif solution_source == kSolutionSourceEmptyMip then
        if code then return "P" end
        return "Empty MIP"
    elseif solution_source == kSolutionSourceRandomizedRounding then
        if code then return "R" end
        return "Randomized rounding"
    elseif solution_source == kSolutionSourceSolveLp then
        if code then return "S" end
        return "Solve LP"
    elseif solution_source == kSolutionSourceEvaluateNode then
        if code then return "T" end
        return "Evaluate node"
    elseif solution_source == kSolutionSourceUnbounded then
        if code then return "U" end
        return "Unbounded"
    elseif solution_source == kSolutionSourceUserSolution then
        if code then return "X" end
        return "User solution"
    elseif solution_source == kSolutionSourceHighsSolution then
        if code then return "Y" end
        return "HiGHS solution"
    elseif solution_source == kSolutionSourceZiRound then
        if code then return "Z" end
        return "ZI Round"
    elseif solution_source == kSolutionSourceTrivialZ then
        if code then return "z" end
        return "Trivial zero"
    elseif solution_source == kSolutionSourceTrivialL then
        if code then return "l" end
        return "Trivial lower"
    elseif solution_source == kSolutionSourceTrivialU then
        if code then return "u" end
        return "Trivial upper"
    elseif solution_source == kSolutionSourceTrivialP then
        if code then return "p" end
        return "Trivial point"
    elseif solution_source == kSolutionSourceCleanup then
        if code then return " " end
        return ""
    else
        H.stdout:write(string_format("HighsMipSolverData::solutionSourceToString: Unknown source = %d\n",
            solution_source))
        if code then return "*" end
        return "None"
    end
end

function HighsMipSolverData:checkSolution(solution)
    local mipsolver = self.mipsolver
    local feastol = self.feastol
    local ARstart_, ARindex_, ARvalue_ = self.ARstart_, self.ARindex_, self.ARvalue_
    for i = 0, mipsolver:numCol() - 1 do
        if solution[i] < mipsolver.model_.col_lower_[i] - feastol then return false end
        if solution[i] > mipsolver.model_.col_upper_[i] + feastol then return false end
        if mipsolver:isColInteger(i) and fractionality(solution[i]) > feastol then return false end
    end

    for i = 0, mipsolver:numRow() - 1 do
        local rowactivity = 0.0

        local start = ARstart_[i]
        local finish = ARstart_[i + 1]

        for j = start, finish - 1 do rowactivity = rowactivity + solution[ARindex_[j]] * ARvalue_[j] end

        if rowactivity > mipsolver:rowUpper(i) + feastol then return false end
        if rowactivity < mipsolver:rowLower(i) - feastol then return false end
    end

    return true
end

-- std::vector<std::tuple<HighsInt, HighsInt, double>> getInfeasibleRows(solution): each tuple is
-- a table with its entries at [0], [1] and [2]
function HighsMipSolverData:getInfeasibleRows(solution)
    local mipsolver = self.mipsolver
    local feastol = self.feastol
    local ARstart_, ARindex_, ARvalue_ = self.ARstart_, self.ARindex_, self.ARvalue_
    local infeasibleRows = vec()
    local term = HighsCDouble.new(0)
    for i = 0, mipsolver:numRow() - 1 do
        local start = ARstart_[i]
        local finish = ARstart_[i + 1]

        local row_activity_quad = HighsCDouble.new(0.0)
        for j = start, finish - 1 do
            term:set(solution[ARindex_[j]])
            term:mul(ARvalue_[j])
            row_activity_quad:add(term)
        end

        local row_activity = row_activity_quad:double()
        if row_activity > mipsolver:rowUpper(i) + feastol then
            local difference = math_abs(row_activity - mipsolver:rowUpper(i))
            vecPush(infeasibleRows, { [0] = i, [1] = 1, [2] = difference })
        end
        if row_activity < mipsolver:rowLower(i) - feastol then
            local difference = math_abs(mipsolver:rowLower(i) - row_activity)
            vecPush(infeasibleRows, { [0] = i, [1] = -1, [2] = difference })
        end
    end
    return infeasibleRows
end

function HighsMipSolverData:trySolution(solution, solution_source)
    if solution_source == nil then solution_source = kSolutionSourceNone end
    local mipsolver = self.mipsolver
    if solution.n ~= mipsolver:numCol() then return false end
    local feastol = self.feastol
    local ARstart_, ARindex_, ARvalue_ = self.ARstart_, self.ARindex_, self.ARvalue_

    local obj = HighsCDouble.new(0)
    local term = HighsCDouble.new(0)

    for i = 0, mipsolver:numCol() - 1 do
        if solution[i] < mipsolver.model_.col_lower_[i] - feastol then return false end
        if solution[i] > mipsolver.model_.col_upper_[i] + feastol then return false end
        if mipsolver:isColInteger(i) and fractionality(solution[i]) > feastol then return false end

        term:set(mipsolver:colCost(i))
        term:mul(solution[i])
        obj:add(term)
    end

    for i = 0, mipsolver:numRow() - 1 do
        local rowactivity = 0.0

        local start = ARstart_[i]
        local finish = ARstart_[i + 1]

        for j = start, finish - 1 do rowactivity = rowactivity + solution[ARindex_[j]] * ARvalue_[j] end

        if rowactivity > mipsolver:rowUpper(i) + feastol then return false end
        if rowactivity < mipsolver:rowLower(i) - feastol then return false end
    end

    return self:addIncumbent(solution, obj:double(), solution_source)
end

function HighsMipSolverData:solutionRowFeasible(solution)
    local mipsolver = self.mipsolver
    local feastol = self.feastol
    local ARstart_, ARindex_, ARvalue_ = self.ARstart_, self.ARindex_, self.ARvalue_
    local term = HighsCDouble.new(0)
    for i = 0, mipsolver:numRow() - 1 do
        local c_double_rowactivity = HighsCDouble.new(0.0)

        local start = ARstart_[i]
        local finish = ARstart_[i + 1]

        for j = start, finish - 1 do
            term:set(solution[ARindex_[j]])
            term:mul(ARvalue_[j])
            c_double_rowactivity:add(term)
        end

        local rowactivity = c_double_rowactivity:double()
        -- An infinite column value makes the HighsCDouble activity a NaN; both
        -- C++ tests are then false and the row passes. Tested first, as the
        -- game's Lua compares a NaN as true.
        if not H.isnan(rowactivity) then
            if rowactivity > mipsolver:rowUpper(i) + feastol then return false end
            if rowactivity < mipsolver:rowLower(i) - feastol then return false end
        end
    end
    return true
end

-- HighsModelStatus feasibilityJump() is defined in HighsFeasibilityJump.cpp, so in
-- mip/HighsFeasibilityJump.lua; until that file defines it, it is not ported
if not HighsMipSolverData.feasibilityJump then
    function HighsMipSolverData:feasibilityJump() H.notPorted("HighsMipSolverData::feasibilityJump") end
end

function HighsMipSolverData:trivialHeuristics()
    local mipsolver = self.mipsolver
    if self.continuous_cols.n > 0 then return HighsModelStatus.kNotset end
    local num_try_heuristic = 4
    local heuristic_source = vec(kSolutionSourceTrivialZ, kSolutionSourceTrivialL, kSolutionSourceTrivialU,
        kSolutionSourceTrivialP)

    local col_lower = vecCopy(mipsolver.model_.col_lower_)
    local col_upper = vecCopy(mipsolver.model_.col_upper_)
    local row_lower = mipsolver.model_.row_lower_
    local row_upper = mipsolver.model_.row_upper_
    local matrix = mipsolver.model_.a_matrix_
    -- Determine the following properties, according to which some
    -- trivial heuristics are duplicated or fail immediately
    local all_integer_lower_non_positive = true
    local all_integer_lower_zero = true
    local all_integer_lower_finite = true
    local all_integer_upper_finite = true
    for integer_col = 0, self.numintegercols - 1 do
        local iCol = self.integer_cols[integer_col]
        -- Round bounds in to nearest integer
        col_lower[iCol] = math_ceil(col_lower[iCol])
        col_upper[iCol] = math_floor(col_upper[iCol])
        -- (the two std::isnan tests first, so that no NaN is compared)
        local legal_bounds = not H.isnan(col_lower[iCol]) and not H.isnan(col_upper[iCol]) and
            col_lower[iCol] <= col_upper[iCol] and col_lower[iCol] < kHighsInf and col_upper[iCol] > -kHighsInf
        if not legal_bounds then
            highsLogUser(mipsolver.options_mip_.log_options, HighsLogType.kInfo,
                "HighsMipSolverData::trivialHeuristics() has detected " ..
                "infeasible/illegal bounds [%g, %g] for column %d: MIP is " .. "infeasible\n",
                col_lower[iCol], col_upper[iCol], iCol)
            return HighsModelStatus.kInfeasible
        end
        -- If bounds are inconsistent then MIP is infeasible
        if col_lower[iCol] > col_upper[iCol] then return HighsModelStatus.kInfeasible end

        if col_lower[iCol] > 0 then all_integer_lower_non_positive = false end
        if col_lower[iCol] ~= 0 then all_integer_lower_zero = false end
        if col_lower[iCol] <= -kHighsInf then all_integer_lower_finite = false end
        if col_upper[iCol] >= kHighsInf then all_integer_upper_finite = false end
        -- Only continue if one of the properties still holds
        if not (all_integer_lower_non_positive or all_integer_lower_zero or all_integer_upper_finite) then break end
    end
    local all_integer_boxed = all_integer_lower_finite and all_integer_upper_finite
    local feasibility_tolerance = mipsolver.options_mip_.mip_feasibility_tolerance
    -- Loop through the trivial heuristics
    local solution = vecNew(mipsolver:numCol(), 0)
    for try_heuristic = 0, num_try_heuristic - 1 do
        local skip = false -- continue
        if try_heuristic == 0 then
            -- First heuristic is to see whether all-zero for integer
            -- variables is feasible
            --
            -- If there is a positive lower bound then the heuristic fails
            if not all_integer_lower_non_positive then
                skip = true
            else
                -- Determine whether a zero row activity is feasible
                local heuristic_failed = false
                for iRow = 0, mipsolver:numRow() - 1 do
                    if row_lower[iRow] > feasibility_tolerance or row_upper[iRow] < -feasibility_tolerance then
                        heuristic_failed = true
                        break
                    end
                end
                if heuristic_failed then
                    skip = true
                else
                    vecAssign(solution, mipsolver:numCol(), 0)
                end
            end
        elseif try_heuristic == 1 then
            -- Second heuristic is to see whether all-lower for integer
            -- variables (if distinct from all-zero) is feasible
            if all_integer_lower_zero then
                skip = true
            elseif not self:solutionRowFeasible(col_lower) then
                -- Trivially feasible for columns
                skip = true
            else
                solution = vecCopy(col_lower)
            end
        elseif try_heuristic == 2 then
            -- Third heuristic is to see whether all-upper for integer
            -- variables is feasible
            --
            -- If there is an infinite upper bound then the heuristic fails
            if not all_integer_upper_finite then
                skip = true
            elseif not self:solutionRowFeasible(col_upper) then
                -- Trivially feasible for columns
                skip = true
            else
                solution = vecCopy(col_upper)
            end
        elseif try_heuristic == 3 then
            -- Fourth heuristic is to see whether the "lock point" is feasible
            if not all_integer_boxed then
                skip = true
            else
                for integer_col = 0, self.numintegercols - 1 do
                    local iCol = self.integer_cols[integer_col]
                    local num_positive_values = 0
                    local num_negative_values = 0
                    for iEl = matrix.start_[iCol], matrix.start_[iCol + 1] - 1 do
                        if matrix.value_[iEl] > 0 then
                            num_positive_values = num_positive_values + 1
                        else
                            num_negative_values = num_negative_values + 1
                        end
                    end
                    solution[iCol] = num_positive_values > num_negative_values and col_lower[iCol] or col_upper[iCol]
                end
                -- Trivially feasible for columns
                if not self:solutionRowFeasible(solution) then skip = true end
            end
        end

        if not skip then
            local cdouble_obj = HighsCDouble.new(0.0)
            local term = HighsCDouble.new(0)
            for iCol = 0, mipsolver:numCol() - 1 do
                term:set(mipsolver:colCost(iCol))
                term:mul(solution[iCol])
                cdouble_obj:add(term)
            end
            local obj = cdouble_obj:double()
            local new_incumbent = self:addIncumbent(solution, obj, heuristic_source[try_heuristic])
            local _ = new_incumbent -- (reported when lc_report is set in the C++)
        end
    end
    return HighsModelStatus.kNotset
end

function HighsMipSolverData:startAnalyticCenterComputation(taskGroup)
    local mipsolver = self.mipsolver
    taskGroup:spawn(function()
        -- first check if the analytic centre computation should be cancelled, e.g.
        -- due to early return in the root node evaluation
        --
        -- Highs instantiation
        local ipm = need("Highs").new()
        if mipsolver.profiling_ then ipm:setProfiling(mipsolver.profiling_) end
        ipm:setOptionValue("output_flag", false)
        -- (const std::vector<double>& sol = ipm.getSolution().col_value: read below)
        -- Don't use presolve - because this can lead to postsolve putting
        -- integer variables onto bounds. This is not just a "less good"
        -- AC. It can have implications leading to erroneous fixing of
        -- variables and a suboptimal solution declared as optimal.
        ipm:setOptionValue("presolve", H.kHighsOffString)
        -- Determine the solver
        local mip_ipm_solver = mipsolver.options_mip_.mip_ipm_solver
        -- HiPO does not have centring yet, so use IPX
        local use_hipo = false
        local ipm_solver = use_hipo and H.kHipoString or H.kIpxString
        ipm:setOptionValue("solver", ipm_solver)
        ipm:setOptionValue("ipm_iteration_limit", 200)
        ipm:setOptionValue("run_crossover", H.kHighsOffString)
        ipm:setOptionValue("run_centring", true)
        local lpmodel = mipsolver.model_:copy()
        vecAssign(lpmodel.col_cost_, lpmodel.num_col_, 0.0)
        vecClear(lpmodel.integrality_)
        ipm:passModel(lpmodel)
        -- (dump_ipm_lp and ipm_logging are false)
        ipm:optimizeLp()
        if use_hipo and mip_ipm_solver == H.kHighsChooseString and
            ipm:getSolution().col_value.n ~= mipsolver:numCol() then
            -- HiPO has failed to get a solution, so try IPX
            ipm:setOptionValue("solver", H.kIpxString)
            ipm:optimizeLp()
        end
        local sol = ipm:getSolution().col_value
        if sol.n ~= mipsolver:numCol() then return end
        self.analyticCenterStatus = ipm:getModelStatus()
        -- The model status only indicates that the LP is solved, which is
        -- true for any feasible point since the costs are zero. Fixing
        -- variables in finishAnalyticCenterComputation requires the point to
        -- be centred, so only accept an optimal status if centring succeeded
        if ipm:getInfo().centring_status ~= H.kCentringStatusSuccess then
            self.analyticCenterStatus = HighsModelStatus.kUnknown
        end
        self.analyticCenter = vecCopy(sol)
    end)
end

function HighsMipSolverData:finishAnalyticCenterComputation(taskGroup)
    local mipsolver = self.mipsolver
    taskGroup:sync()
    self.analyticCenterComputed = true
    -- Disable fixings if presolve=off as it possible to produce valid analytic
    -- centers close to a bound when adding sets of equalities and redundant
    -- constraints
    if self.analyticCenterStatus == HighsModelStatus.kOptimal and
        mipsolver.options_mip_.presolve ~= H.kHighsOffString then
        local nfixed = 0
        local nintfixed = 0
        local domain = mipsolver.mipdata_:getDomain()
        for i = 0, mipsolver:numCol() - 1 do
            local boundRange = domain.col_upper_[i] - domain.col_lower_[i]
            if boundRange ~= 0.0 then
                local tolerance = (mipsolver.mipdata_.feastol / 10) * stdmin(boundRange, 1.0)

                if self.analyticCenter[i] <= mipsolver.model_.col_lower_[i] + tolerance then
                    domain:changeBound(H.HighsBoundType.kUpper, i, mipsolver.model_.col_lower_[i],
                        Reason().unspecified())
                    if domain:infeasible() then return end
                    nfixed = nfixed + 1
                    if mipsolver:isColInteger(i) then nintfixed = nintfixed + 1 end
                elseif self.analyticCenter[i] >= mipsolver.model_.col_upper_[i] - tolerance then
                    domain:changeBound(H.HighsBoundType.kLower, i, mipsolver.model_.col_upper_[i],
                        Reason().unspecified())
                    if domain:infeasible() then return end
                    nfixed = nfixed + 1
                    if mipsolver:isColInteger(i) then nintfixed = nintfixed + 1 end
                end
            end
        end
        -- (the number fixed is reported to the development log)
        domain:propagate()
        if domain:infeasible() then return end
    end
end

-- void startSymmetryDetection(taskGroup, std::unique_ptr<SymmetryDetectionData>& symData):
-- returns symData
function HighsMipSolverData:startSymmetryDetection(taskGroup, symData)
    local mipsolver = self.mipsolver
    symData = SymmetryDetectionData.new()
    symData.symDetection:loadModelAsGraph(mipsolver.mipdata_.presolvedModel, mipsolver.options_mip_.small_matrix_value)
    self.detectSymmetries = symData.symDetection:initializeDetection()

    if self.detectSymmetries then
        local data = symData
        taskGroup:spawn(function()
            local getWallTime = H.getWallTime
            local startTime = getWallTime and getWallTime() or 0
            -- (the C++ passes &mipsolver.timer_ too)
            data.symDetection:run(data.symmetries, mipsolver.options_mip_.time_limit)
            data.detectionTime = (getWallTime and getWallTime() or 0) - startTime
        end)
    else
        symData = nil
    end
    return symData
end

-- void finishSymmetryDetection(taskGroup, std::unique_ptr<SymmetryDetectionData>& symData):
-- returns symData (nil: it is reset)
function HighsMipSolverData:finishSymmetryDetection(taskGroup, symData)
    local mipsolver = self.mipsolver
    local log_options = mipsolver.options_mip_.log_options
    taskGroup:sync()

    self.symmetries = symData.symmetries
    local symmetry_time = mipsolver.options_mip_.timeless_log and "" or
        need("highsFormatToString")(" %.1fs", symData.detectionTime)
    highsLogUser(log_options, HighsLogType.kInfo, "\nSymmetry detection completed in%s\n", symmetry_time)

    local symmetries = self.symmetries
    if symmetries.numGenerators == 0 then
        self.detectSymmetries = false
        highsLogUser(log_options, HighsLogType.kInfo, "No symmetry present\n\n")
    elseif symmetries.orbitopes.n == 0 then
        highsLogUser(log_options, HighsLogType.kInfo, "Found %d generator(s)\n\n", symmetries.numGenerators)
    else
        if symmetries.numPerms ~= 0 then
            highsLogUser(log_options, HighsLogType.kInfo,
                "Found %d generator(s) and %d full orbitope(s) acting on %d " .. "columns\n\n",
                symmetries.numPerms, symmetries.orbitopes.n, symmetries.columnToOrbitope:size())
        else
            highsLogUser(log_options, HighsLogType.kInfo, "Found %d full orbitope(s) acting on %d columns\n\n",
                symmetries.orbitopes.n, symmetries.columnToOrbitope:size())
        end
    end
    symData = nil

    for k = 0, symmetries.orbitopes.n - 1 do
        symmetries.orbitopes[k]:determineOrbitopeType(self.cliquetable)
    end

    if symmetries.numPerms ~= 0 then
        local workspace = need("StabilizerOrbitWorkspace").new()
        self.globalOrbits = symmetries:computeStabilizerOrbits(self:getDomain(), workspace)
    end
    return symData
end

-- double limitsToGap(use_lower_bound, use_upper_bound, double& lb, double& ub): returns gap, lb, ub
function HighsMipSolverData:limitsToGap(use_lower_bound, use_upper_bound)
    local offset = self.mipsolver.model_.offset_
    local lb = use_lower_bound + offset
    if math_abs(lb) <= self.epsilon then lb = 0 end
    local ub = kHighsInf
    local gap = kHighsInf
    if use_upper_bound ~= kHighsInf then
        ub = use_upper_bound + offset
        if math_abs(ub) <= self.epsilon then ub = 0 end
        lb = stdmin(ub, lb)
        if ub == 0.0 then
            gap = lb == 0.0 and 0.0 or kHighsInf
        else
            gap = (ub - lb) / math_abs(ub)
        end
    end
    return gap, lb, ub
end

function HighsMipSolverData:computeNewUpperLimit(ub, mip_abs_gap, mip_rel_gap)
    local mipsolver = self.mipsolver
    local objectiveFunction = self.objectiveFunction
    local new_upper_limit
    if objectiveFunction:isIntegral() then
        new_upper_limit = math_floor(objectiveFunction:integralScale() * ub - 0.5) / objectiveFunction:integralScale()

        if mip_rel_gap ~= 0.0 then
            new_upper_limit = stdmin(new_upper_limit,
                ub - math_ceil(mip_rel_gap * math_abs(ub + mipsolver.model_.offset_) *
                    objectiveFunction:integralScale() - mipsolver.mipdata_.epsilon) / objectiveFunction:integralScale())
        end

        if mip_abs_gap ~= 0.0 then
            new_upper_limit = stdmin(new_upper_limit,
                ub - math_ceil(mip_abs_gap * objectiveFunction:integralScale() - mipsolver.mipdata_.epsilon) /
                objectiveFunction:integralScale())
        end

        -- add feasibility tolerance so that the next best integer feasible solution
        -- is definitely included in the remaining search
        new_upper_limit = new_upper_limit + self.feastol
    else
        new_upper_limit = stdmin(ub - self.feastol, nextafterDown(ub))

        if mip_rel_gap ~= 0.0 then
            new_upper_limit = stdmin(new_upper_limit, ub - mip_rel_gap * math_abs(ub + mipsolver.model_.offset_))
        end

        if mip_abs_gap ~= 0.0 then new_upper_limit = stdmin(new_upper_limit, ub - mip_abs_gap) end
    end

    return new_upper_limit
end

function HighsMipSolverData:moreHeuristicsAllowed()
    -- in the beginning of the search and in sub-MIP heuristics we only allow
    -- what is proportionally for the currently spent effort plus an initial
    -- offset. This is because in a sub-MIP we usually do a truncated search and
    -- therefore should not extrapolate the time we spent for heuristics as in
    -- the other case. Moreover, since we estimate the total effort for
    -- exploring the tree based on the weight of the already pruned nodes, the
    -- estimated effort the is not expected to be a good prediction in the
    -- beginning.
    local pruned_treeweight = self.pruned_treeweight:double()
    if self.mipsolver.submip then
        return self.heuristic_lp_iterations < self.total_lp_iterations * self.heuristic_effort
    elseif pruned_treeweight < 1e-3 and self.num_leaves - self.num_leaves_before_run < 10 and
        self.num_nodes - self.num_nodes_before_run < 1000 then
        -- in the main MIP solver allow an initial offset of 10000 heuristic LP
        -- iterations
        if self.heuristic_lp_iterations < self.total_lp_iterations * self.heuristic_effort + 10000 then
            return true
        end
    elseif self.heuristic_lp_iterations <
        100000 + math_floor((self.total_lp_iterations - self.heuristic_lp_iterations - self.sb_lp_iterations) / 2) then
        -- compute the node LP iterations in the current run as only those should be
        -- used when estimating the total required LP iterations to complete the
        -- search
        local heur_iters_curr_run = self.heuristic_lp_iterations - self.heuristic_lp_iterations_before_run
        local sb_iters_curr_run = self.sb_lp_iterations - self.sb_lp_iterations_before_run
        local node_iters_curr_run = self.total_lp_iterations - self.total_lp_iterations_before_run -
            heur_iters_curr_run - sb_iters_curr_run
        -- now estimate the total fraction of LP iterations that we have spent on
        -- heuristics by assuming the node iterations of the current run will
        -- grow proportional to the pruned weight of the current tree and the
        -- iterations spent for anything else are just added as an offset
        local total_heuristic_effort_estim = self.heuristic_lp_iterations /
            ((self.total_lp_iterations - node_iters_curr_run) +
                node_iters_curr_run / stdmax(0.01, pruned_treeweight))
        -- since heuristics help most in the beginning of the search, we want to
        -- spent the time we have for heuristics in the first 80% of the tree
        -- exploration. Additionally we want to spent the proportional effort
        -- of heuristics that is allowed in the first 30% of tree exploration as
        -- fast as possible, which is why we have the max(0.3/0.8,...).
        -- Hence, in the first 30% of the tree exploration we allow to spent all
        -- effort available for heuristics in that part of the search as early as
        -- possible, whereas after that we allow the part that is proportionally
        -- adequate when we want to spent all available time in the first 80%.
        if total_heuristic_effort_estim <
            stdmax(0.3 / 0.8, stdmin(pruned_treeweight, 0.8) / 0.8) * self.heuristic_effort then
            return true
        end
    end

    return false
end

-- erase(remove_if(v, isFixed), end) for one vector
local function removeFixed(v, domain)
    local count = 0
    for k = 0, v.n - 1 do
        local col = v[k]
        if not domain:isFixed(col) then
            v[count] = col
            count = count + 1
        end
    end
    for k = count, v.n - 1 do v[k] = nil end
    v.n = count
end

function HighsMipSolverData:removeFixedIndices()
    removeFixed(self.integral_cols, self:getDomain())
    removeFixed(self.integer_cols, self:getDomain())
    removeFixed(self.implint_cols, self:getDomain())
    removeFixed(self.continuous_cols, self:getDomain())
end

function HighsMipSolverData:init()
    local mipsolver = self.mipsolver
    local options_mip_ = mipsolver.options_mip_
    self.postSolveStack:initializeIndexMaps(mipsolver:numRow(), mipsolver:numCol())
    mipsolver.orig_model_ = mipsolver.model_
    self.feastol = options_mip_.mip_feasibility_tolerance
    self.epsilon = options_mip_.small_matrix_value
    if mipsolver.clqtableinit then self.cliquetable:buildFrom(mipsolver.orig_model_, mipsolver.clqtableinit) end
    -- highs::parallel::num_threads() is 1
    self.cliquetable:setMinEntriesForParallelism(kHighsIInf)
    if mipsolver.implicinit then self.implications:buildFrom(mipsolver.implicinit) end
    self.heuristic_effort = options_mip_.mip_heuristic_effort
    self.detectSymmetries = options_mip_.mip_detect_symmetry

    self.firstlpsolobj = -kHighsInf
    self.rootlpsolobj = -kHighsInf
    self.analyticCenterComputed = false
    self.analyticCenterStatus = HighsModelStatus.kNotset
    self.maxTreeSizeLog2 = 0
    self.numRestarts = 0
    self.numRestartsRoot = 0
    self.numImprovingSols = 0
    self.pruned_treeweight:set(0)
    self.avgrootlpiters = 0
    self.num_nodes = 0
    self.num_nodes_before_run = 0
    self.num_leaves = 0
    self.num_leaves_before_run = 0
    self.total_repair_lp = 0
    self.total_repair_lp_feasible = 0
    self.total_repair_lp_iterations = 0
    self.total_lp_iterations = 0
    self.heuristic_lp_iterations = 0
    self.sepa_lp_iterations = 0
    self.sb_lp_iterations = 0
    self.total_lp_iterations_before_run = 0
    self.heuristic_lp_iterations_before_run = 0
    self.sepa_lp_iterations_before_run = 0
    self.sb_lp_iterations_before_run = 0
    self.num_disp_lines = 0
    self.numCliqueEntriesAfterPresolve = 0
    self.numCliqueEntriesAfterFirstPresolve = 0
    self.cliquesExtracted = false
    self.rowMatrixSet = false
    self.lower_bound = -kHighsInf
    self.upper_bound = kHighsInf
    self.upper_limit = options_mip_.objective_bound
    self.optimality_limit = options_mip_.objective_bound
    self.worker_lp_iterations_stop = kInt64Max
    self.primal_dual_integral:initialise()
    -- The P-D integral is measured from the start of the MIP solver
    self.primal_dual_integral.prev_time = timerRead(mipsolver.timer_)

    if options_mip_.mip_report_level == 0 then
        self.dispfreq = 0
    elseif options_mip_.mip_report_level == 1 then
        self.dispfreq = 2000
    else
        self.dispfreq = 100
    end
end

function HighsMipSolverData:runMipPresolve(presolve_reduction_limit)
    local mipsolver = self.mipsolver
    local timer_ = mipsolver.timer_
    timerStart(timer_, timer_ and timer_.presolve_clock)
    local presolve = need("HPresolve").new()
    presolve:setInput(mipsolver, presolve_reduction_limit)
    mipsolver.modelstatus_ = presolve:run(self.postSolveStack)
    self.presolve_status = presolve:getPresolveStatus()
    timerStop(timer_, timer_ and timer_.presolve_clock)

    if presolve:failed() then return end
    -- Report the final presolve reductions unless this is a restart
    if mipsolver.options_mip_.presolve ~= H.kHighsOffString and self.numRestarts == 0 then
        need("reportPresolveReductions")(mipsolver.options_mip_.log_options, self.presolve_status,
            mipsolver.orig_model_, mipsolver.model_)
    end
end

function HighsMipSolverData:checkAddSolution()
    local mipsolver = self.mipsolver
    local options_mip_ = mipsolver.options_mip_
    -- Run when (re-)starting the MIP solver
    if mipsolver.solution_objective_ ~= kHighsInf then
        -- Assigning new incumbent
        self.incumbent = self.postSolveStack:getReducedPrimalSolution(mipsolver.solution_)
        -- return the objective value in the transformed space
        local solobj = mipsolver.solution_objective_ * mipsolver.orig_model_.sense_ - mipsolver.model_.offset_
        local feasible = mipsolver.bound_violation_ <= options_mip_.mip_feasibility_tolerance and
            mipsolver.integrality_violation_ <= options_mip_.mip_feasibility_tolerance and
            mipsolver.row_violation_ <= options_mip_.mip_feasibility_tolerance
        if self.numRestarts == 0 then
            -- Perform logging and checking of the MIP start solution
            if feasible then
                highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
                    "\nMIP start solution is feasible: objective value is %.12g\n", mipsolver.solution_objective_)
            else
                -- The initial solution shouldn't be infeasible in the
                -- original space, since it's tested externally
                highsLogUser(options_mip_.log_options, HighsLogType.kWarning,
                    "\nMIP start solution is infeasible: objective value is " .. "%.12g with violations:" ..
                    " variable bound = %.4g; constraint bound = %.4g; " .. "integrality = %.4g\n",
                    mipsolver.solution_objective_, mipsolver.bound_violation_, mipsolver.row_violation_,
                    mipsolver.integrality_violation_)
            end
            -- Since the supplied solution (mipsolver.solution_) may not
            -- correspond to postsolve applied to incumbent (#3510), compute
            -- the objective locally using incumbent, saving the value of
            -- mipsolver.solution_objective_ to identify changes
            local previous_mipsolver_solution_objective = mipsolver.solution_objective_
            local mipsolver_solution_objective = mipsolver.model_:objectiveCDoubleValue(self.incumbent):double()
            mipsolver.solution_objective_ = mipsolver.orig_model_.sense_ * mipsolver_solution_objective
            local has_start_solution_objective_difference =
                math_abs(mipsolver.solution_objective_ - previous_mipsolver_solution_objective) /
                (1 + math_abs(previous_mipsolver_solution_objective)) > options_mip_.mip_feasibility_tolerance
            -- This affects solobj - which is use used to determine bounds
            -- etc (without the objective offset)
            solobj = mipsolver_solution_objective - mipsolver.model_.offset_
            if has_start_solution_objective_difference then
                local reduced = self.postSolveStack:numReductions() > 0
                highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
                    "MIP start solution is %s%s: objective value is %.12g\n", feasible and "feasible" or "infeasible",
                    reduced and " in the reduced space" or "", mipsolver.solution_objective_)
            end
        end
        if feasible and solobj < self.upper_bound then
            local prev_upper_bound = self.upper_bound

            self.upper_bound = solobj

            local bound_change = self.upper_bound ~= prev_upper_bound
            if not mipsolver.submip and bound_change then
                self:updatePrimalDualIntegral(self.lower_bound, self.lower_bound, prev_upper_bound, self.upper_bound)
            end

            local new_upper_limit = self:computeNewUpperLimit(solobj, 0.0, 0.0)

            self:saveReportMipSolution(new_upper_limit)
            if new_upper_limit < self.upper_limit then
                self.upper_limit = new_upper_limit
                self.optimality_limit = self:computeNewUpperLimit(solobj, options_mip_.mip_abs_gap,
                    options_mip_.mip_rel_gap)
                self.nodequeue:setOptimalityLimit(self.optimality_limit)
            end
        end
        local callback_ = mipsolver.callback_
        if not mipsolver.submip and feasible and callback_.user_callback and callback_.active[H.kCallbackMipSolution] then
            callback_:clearHighsCallbackOutput()
            vecSet(callback_.data_out.mip_solution, mipsolver.solution_)
            local interrupt = self:interruptFromCallbackWithData(H.kCallbackMipSolution, mipsolver.solution_objective_,
                "Feasible solution")
            local _ = interrupt
        end
    end
end

function HighsMipSolverData:runSetup()
    local mipsolver = self.mipsolver
    local options_mip_ = mipsolver.options_mip_
    local model = mipsolver.model_

    -- Indicate that the first LP has not been solved
    self:getLp():setSolvedFirstLp(false)

    self.last_disptime = -kHighsInf
    self.disptime = 0

    -- Transform the reference of the objective limit and lower/upper
    -- bounds from the original model to the current model, undoing the
    -- transformation done before restart so that the offset change due
    -- to presolve is incorporated. Bound changes are transitory, so no
    -- real gap change, and no update to P-D integral is necessary
    self.upper_limit = self.upper_limit - mipsolver.model_.offset_
    self.optimality_limit = self.optimality_limit - mipsolver.model_.offset_

    self.lower_bound = self.lower_bound - mipsolver.model_.offset_
    self.upper_bound = self.upper_bound - mipsolver.model_.offset_

    self:checkAddSolution()

    if mipsolver:numCol() == 0 then self:addIncumbent(vec(), 0, kSolutionSourceEmptyMip) end

    -- (copy assignments into the members, which others hold)
    self.redcostfixing:assign(need("HighsRedcostFixing").new())
    -- getPseudoCost() = HighsPseudocost(mipsolver)
    self:getPseudoCost():assign(need("HighsPseudocost").new(mipsolver))
    self.nodequeue:setNumCol(mipsolver:numCol())
    self.nodequeue:setOptimalityLimit(self.optimality_limit)

    vecClear(self.continuous_cols)
    vecClear(self.integer_cols)
    vecClear(self.implint_cols)
    vecClear(self.integral_cols)

    local ARstart_, ARindex_, ARvalue_ = self.ARstart_, self.ARindex_, self.ARvalue_
    self.rowMatrixSet = false
    if not self.rowMatrixSet then
        self.rowMatrixSet = true
        need("highsSparseTranspose")(model.num_row_, model.num_col_, model.a_matrix_.start_, model.a_matrix_.index_,
            model.a_matrix_.value_, ARstart_, ARindex_, ARvalue_)
        -- (re-)initialize number of uplocks and downlocks
        vecAssign(self.uplocks, model.num_col_, 0)
        vecAssign(self.downlocks, model.num_col_, 0)
        local uplocks, downlocks = self.uplocks, self.downlocks
        for i = 0, model.num_col_ - 1 do
            local start = model.a_matrix_.start_[i]
            local finish = model.a_matrix_.start_[i + 1]
            for j = start, finish - 1 do
                local row = model.a_matrix_.index_[j]

                if model.row_lower_[row] ~= -kHighsInf then
                    if model.a_matrix_.value_[j] < 0 then
                        uplocks[i] = uplocks[i] + 1
                    else
                        downlocks[i] = downlocks[i] + 1
                    end
                end
                if model.row_upper_[row] ~= kHighsInf then
                    if model.a_matrix_.value_[j] < 0 then
                        downlocks[i] = downlocks[i] + 1
                    else
                        uplocks[i] = uplocks[i] + 1
                    end
                end
            end
        end
    end

    vecResize(self.rowintegral, mipsolver:numRow(), false)

    -- compute the maximal absolute coefficients to filter propagation
    vecResize(self.maxAbsRowCoef, mipsolver:numRow(), 0)
    local presolvedModel = self.presolvedModel
    local feastol, epsilon = self.feastol, self.epsilon
    for i = 0, mipsolver:numRow() - 1 do
        local maxabsval = 0.0

        local start = ARstart_[i]
        local finish = ARstart_[i + 1]
        local integral = true
        for j = start, finish - 1 do
            integral = integral and mipsolver:isColIntegral(ARindex_[j]) and fractionality(ARvalue_[j]) <= epsilon

            maxabsval = stdmax(maxabsval, math_abs(ARvalue_[j]))
        end

        if integral then
            if presolvedModel.row_lower_[i] ~= -kHighsInf then
                presolvedModel.row_lower_[i] = math_ceil(presolvedModel.row_lower_[i] - feastol)
            end

            if presolvedModel.row_upper_[i] ~= kHighsInf then
                presolvedModel.row_upper_[i] = math_floor(presolvedModel.row_upper_[i] + feastol)
            end
        end

        self.rowintegral[i] = integral
        self.maxAbsRowCoef[i] = maxabsval
    end

    -- compute row activities and propagate all rows once
    self.objectiveFunction:setupCliquePartition(self:getDomain(), self.cliquetable)
    self:getDomain():setupObjectivePropagation()
    self:getDomain():computeRowActivities()
    self:getDomain():propagate()
    if self:getDomain():infeasible() then
        mipsolver.modelstatus_ = HighsModelStatus.kInfeasible

        self:updateLowerBound(kHighsInf)

        self.pruned_treeweight:set(1.0)
        return
    end

    if model.num_col_ == 0 then
        mipsolver.modelstatus_ = HighsModelStatus.kOptimal
        return
    end

    if self:checkLimits() then return end
    -- extract cliques if they have not been extracted before

    local changedCols = self:getDomain():getChangedCols()
    for k = 0, changedCols.n - 1 do
        if k % 16 == 15 then H.tick() end -- (the port's yield point)
        self.implications:cleanupVarbounds(changedCols[k])
    end
    self:getDomain():clearChangedCols()

    self:getLp():getLpSolver():setOptionValue("presolve", H.kHighsOffString)

    self:checkObjIntegrality()
    vecClear(self.rootlpsol)
    vecClear(self.firstlpsol)
    local num_binary = 0
    local num_domain_fixed = 0
    self.maxTreeSizeLog2 = 0
    for i = 0, mipsolver:numCol() - 1 do
        local var_type = mipsolver:variableType(i)
        if var_type == HighsVarType.kContinuous then
            if self:getDomain():isFixed(i) then
                num_domain_fixed = num_domain_fixed + 1
            else
                vecPush(self.continuous_cols, i)
            end
        elseif var_type == HighsVarType.kImplicitInteger then
            if self:getDomain():isFixed(i) then
                num_domain_fixed = num_domain_fixed + 1
            else
                vecPush(self.implint_cols, i)
                vecPush(self.integral_cols, i)
            end
        elseif var_type == HighsVarType.kInteger then
            if self:getDomain():isFixed(i) then
                num_domain_fixed = num_domain_fixed + 1
                if fractionality(self:getDomain().col_lower_[i]) > feastol then
                    -- integer variable is fixed to a fractional value -> infeasible
                    mipsolver.modelstatus_ = HighsModelStatus.kInfeasible

                    self:updateLowerBound(kHighsInf)

                    self.pruned_treeweight:set(1.0)
                    return
                end
            else
                vecPush(self.integer_cols, i)
                vecPush(self.integral_cols, i)
                self.maxTreeSizeLog2 = self.maxTreeSizeLog2 +
                    trunc(math_ceil(log2(stdmin(1024.0, 1.0 + mipsolver.model_.col_upper_[i] -
                        mipsolver.model_.col_lower_[i]))))
                -- (the C++ counts with a bitwise and of the two conditions)
                if mipsolver.model_.col_lower_[i] == 0.0 and mipsolver.model_.col_upper_[i] == 1.0 then
                    num_binary = num_binary + 1
                end
            end
        elseif var_type == HighsVarType.kSemiContinuous or var_type == HighsVarType.kSemiInteger then
            highsLogUser(options_mip_.log_options, HighsLogType.kError,
                "Semicontinuous or semiinteger variables should have been " ..
                "reformulated away before HighsMipSolverData::runSetup() " .. "is called.")
            error("Unexpected variable type")
        end
    end

    self:basisTransfer()

    self.numintegercols = self.integer_cols.n
    self.detectSymmetries = self.detectSymmetries and num_binary > 0
    self.numCliqueEntriesAfterPresolve = self.cliquetable:getNumEntries()
    local num_col = mipsolver:numCol()
    local num_general_integer = self.numintegercols - num_binary
    local num_implied_integer = self.implint_cols.n
    local num_continuous = self.continuous_cols.n
    if self.numRestarts == 0 then
        self.numCliqueEntriesAfterFirstPresolve = self.cliquetable:getNumEntries()
        highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
            "\nSolving MIP model with:\n" ..
            "   %d row%s\n" ..
            "   %d col%s (" ..
            "%d binary, " ..
            "%d integer, " ..
            "%d implied int., " ..
            "%d continuous, " ..
            "%d domain fixed)\n" ..
            "   %d nonzero%s\n" ..
            "   Thread count: " ..
            "%d available cores, " ..
            "%d logical processors, " ..
            "using up to %d workers " ..
            "across %d threads.\n",
            mipsolver:numRow(), mipsolver:numRow() == 1 and "" or "s", num_col, num_col == 1 and "" or "s",
            num_binary, num_general_integer, num_implied_integer, num_continuous, num_domain_fixed,
            mipsolver:numNonzero(), mipsolver:numNonzero() == 1 and "" or "s",
            1, 1, mipsolver:getMaxNumWorkers(), 1)
    else
        highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
            "Model after restart has " ..
            "%d row%s, " ..
            "%d col%s (" ..
            "%d bin., " ..
            "%d int., " ..
            "%d impl., " ..
            "%d cont., " ..
            "%d dom.fix.), and " ..
            "%d nonzero%s\n",
            mipsolver:numRow(), mipsolver:numRow() == 1 and "" or "s", num_col, num_col == 1 and "" or "s",
            num_binary, num_general_integer, num_implied_integer, num_continuous, num_domain_fixed,
            mipsolver:numNonzero(), mipsolver:numNonzero() == 1 and "" or "s")
    end

    self.heuristics:setupIntCols()

    if self.upper_limit == kHighsInf then self.analyticCenterComputed = false end
    self.analyticCenterStatus = HighsModelStatus.kNotset
    vecClear(self.analyticCenter)

    self.symmetries:clear()

    if self.numRestarts ~= 0 then highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "\n") end
end

function HighsMipSolverData:transformNewIntegerFeasibleSolution(sol, possibly_store_as_new_incumbent)
    if possibly_store_as_new_incumbent == nil then possibly_store_as_new_incumbent = true end
    local mipsolver = self.mipsolver
    local options_mip_ = mipsolver.options_mip_
    local solution = H.HighsSolution.new()
    solution.col_value = vecCopy(sol)
    solution.value_valid = true
    -- Perform primal postsolve to get the original column values
    local report_col = -kHighsIInf
    self:reportOriginalPresolvedCol(report_col, sol)
    self.postSolveStack:undoPrimal(options_mip_, solution, report_col)
    -- Determine the row values, as they aren't computed in primal
    -- postsolve
    local return_status = need("calculateRowValuesQuad")(mipsolver.orig_model_, solution)
    local _ = return_status
    local allow_try_again = true
    local violation, mipsolver_quad_objective_value, feasible
    local bound_violation_, row_violation_, integrality_violation_, mipsolver_objective_value
    -- try_again:
    while true do
        -- compute the objective value in the original space
        violation = H.MipViolation.new()
        mipsolver_quad_objective_value = HighsCDouble.new(0)
        feasible = mipsolver:solutionFeasible(mipsolver.orig_model_, solution.col_value, solution.row_value, violation,
            mipsolver_quad_objective_value)
        bound_violation_, row_violation_, integrality_violation_ = violation:copy()
        mipsolver_objective_value = mipsolver_quad_objective_value:double()
        local try_again = false
        if not feasible and allow_try_again then
            -- (a commented-out printf of the violations)
            local fixedModel = mipsolver.orig_model_:copy()
            vecClear(fixedModel.integrality_)
            for i = 0, mipsolver.orig_model_.num_col_ - 1 do
                if mipsolver.orig_model_.integrality_[i] == HighsVarType.kInteger then
                    local solval = round(solution.col_value[i])
                    fixedModel.col_lower_[i] = stdmax(fixedModel.col_lower_[i], solval)
                    fixedModel.col_upper_[i] = stdmin(fixedModel.col_upper_[i], solval)
                end
            end
            self.total_repair_lp = self.total_repair_lp + 1
            local time_available = stdmax(options_mip_.time_limit - timerRead(mipsolver.timer_), 0.1)
            -- Highs instantiation
            local tmpSolver = need("Highs").new()
            if mipsolver.profiling_ then tmpSolver:setProfiling(mipsolver.profiling_) end
            -- (debug_report is false)
            tmpSolver:setOptionValue("output_flag", false)
            tmpSolver:setOptionValue("time_limit", time_available)
            -- Set primal feasibility tolerance for LP solves according to
            -- mip_feasibility_tolerance. Interestingly, dual feasibility
            -- tolerance not set to smaller tolerance as in
            -- HighsLpRelaxationconstructor.
            local mip_primal_feasibility_tolerance = options_mip_.mip_feasibility_tolerance
            tmpSolver:setOptionValue("primal_feasibility_tolerance", mip_primal_feasibility_tolerance)
            -- check if only root presolve is allowed
            local use_presolve = not options_mip_.mip_root_presolve_only
            local presolve = use_presolve and H.kHighsChooseString or H.kHighsOffString
            tmpSolver:setOptionValue("presolve", presolve)
            tmpSolver:passModel(fixedModel)
            -- Until a good decision can be made on whether to use simplex,
            -- HiPO or IPX to solve an LP without a basis, use simplex
            tmpSolver:setOptionValue("solver", H.kSimplexString)
            tmpSolver:optimizeLp()
            if use_presolve and tmpSolver:getModelStatus() == HighsModelStatus.kSolveError then
                tmpSolver:setOptionValue("presolve", H.kHighsOffString)
                tmpSolver:optimizeLp()
            end
            self.total_repair_lp_iterations = self.total_repair_lp_iterations +
                tmpSolver:getInfo().simplex_iteration_count
            if tmpSolver:getInfo().primal_solution_status == H.kSolutionStatusFeasible then
                self.total_repair_lp_feasible = self.total_repair_lp_feasible + 1
                solution = tmpSolver:getSolution():copy()
                need("calculateRowValuesQuad")(mipsolver.orig_model_, solution.col_value, solution.row_value)
                allow_try_again = false
                try_again = true
            end
        end
        if not try_again then break end
    end

    local transformed_solobj = (mipsolver.orig_model_.sense_ * mipsolver_quad_objective_value -
        mipsolver.model_.offset_):double()

    -- Possible MIP solution callback
    local callback_ = mipsolver.callback_
    if not mipsolver.submip and feasible and callback_.user_callback and callback_.active[H.kCallbackMipSolution] then
        callback_:clearHighsCallbackOutput()
        vecSet(callback_.data_out.mip_solution, solution.col_value)
        local interrupt = self:interruptFromCallbackWithData(H.kCallbackMipSolution, mipsolver_objective_value,
            "Feasible solution")
        local _ = interrupt
    end

    -- Catch the case where the repaired solution now has worse objective
    -- than the current stored solution
    if transformed_solobj >= self.upper_bound and sol.n ~= 0 then return transformed_solobj end

    if possibly_store_as_new_incumbent then
        -- Store the solution as incumbent in the original space if there
        -- is no solution or if it is feasible
        if feasible then
            -- store
            mipsolver.row_violation_ = row_violation_
            mipsolver.bound_violation_ = bound_violation_
            mipsolver.integrality_violation_ = integrality_violation_
            mipsolver.solution_ = solution.col_value
            mipsolver.solution_objective_ = mipsolver_objective_value
        else
            local currentFeasible = mipsolver.solution_objective_ ~= kHighsInf and
                mipsolver.bound_violation_ <= options_mip_.mip_feasibility_tolerance and
                mipsolver.integrality_violation_ <= options_mip_.mip_feasibility_tolerance and
                mipsolver.row_violation_ <= options_mip_.mip_feasibility_tolerance
            violation:log(options_mip_.log_options, mipsolver_objective_value, "Solution")
            if not currentFeasible then
                -- if the current incumbent is non existent or also not feasible we
                -- still store the new one
                mipsolver.row_violation_ = row_violation_
                mipsolver.bound_violation_ = bound_violation_
                mipsolver.integrality_violation_ = integrality_violation_
                mipsolver.solution_ = solution.col_value
                mipsolver.solution_objective_ = mipsolver_objective_value
            end

            -- return infinity so that it is not used for bounding
            return kHighsInf
        end
    end

    -- return the objective value in the transformed space
    return transformed_solobj
end

function HighsMipSolverData:percentageInactiveIntegers()
    -- Without integer columns C++ computes 0 / 0 here, a NaN, and every
    -- caller's `>= limit` or `> 0` is then false; 0 gives the same answers
    -- without comparing a NaN, which the game's Lua does not do reliably.
    -- (The restart vote of HighsMipSolver, which does arithmetic with it, runs
    -- only in the tree search, which needs integer columns.)
    if self.numintegercols == 0 then return 0 end
    return 100.0 * (1.0 - (self.integer_cols.n - self.cliquetable:getSubstitutions().n) / self.numintegercols)
end

function HighsMipSolverData:performRestart()
    local mipsolver = self.mipsolver
    local options_mip_ = mipsolver.options_mip_
    local postSolveStack = self.postSolveStack
    local root_basis = H.HighsBasis.new()
    local pscostinit = need("HighsPseudocostInitialization").new(self:getPseudoCost(),
        options_mip_.mip_pscost_minreliable, postSolveStack)

    mipsolver.pscostinit = pscostinit
    self.numRestarts = self.numRestarts + 1
    self.num_leaves_before_run = self.num_leaves
    self.num_nodes_before_run = self.num_nodes
    self.total_lp_iterations_before_run = self.total_lp_iterations
    self.heuristic_lp_iterations_before_run = self.heuristic_lp_iterations
    self.sepa_lp_iterations_before_run = self.sepa_lp_iterations
    self.sb_lp_iterations_before_run = self.sb_lp_iterations
    local numLpRows = self:getLp():getLp().num_row_
    local numModelRows = mipsolver:numRow()
    local numCuts = numLpRows - numModelRows
    postSolveStack:appendCutsToModel(numCuts)
    local presolvedModel = self.presolvedModel
    local integrality = presolvedModel.integrality_
    local offset = presolvedModel.offset_
    presolvedModel:assign(self:getLp():getLp())
    presolvedModel.offset_ = offset
    presolvedModel.integrality_ = integrality

    local basis = self.firstrootbasis
    if basis.valid then
        -- if we have a basis after solving the root LP, we expand it to the
        -- original space so that it can be used for constructing a starting basis
        -- for the presolved model after the restart
        vecResize(root_basis.col_status, postSolveStack:getNextColIndex(), 0)
        vecResize(root_basis.row_status, postSolveStack:getNextRowIndex(), HighsBasisStatus.kBasic)
        root_basis.valid = true
        root_basis.useful = true

        for i = 0, basis.col_status.n - 1 do
            root_basis.col_status[postSolveStack:getOrigColIndex(i)] = basis.col_status[i]
        end

        for i = 0, basis.row_status.n - 1 do
            root_basis.row_status[postSolveStack:getOrigRowIndex(i)] = basis.row_status[i]
        end

        mipsolver.rootbasis = root_basis
    end

    -- Transform the reference of the objective limit and lower/upper
    -- bounds to the original model, since offset will generally change
    -- in presolve. Bound changes are transitory, so no real gap change,
    -- and no update to P-D integral is necessary
    self.upper_limit = self.upper_limit + mipsolver.model_.offset_
    self.optimality_limit = self.optimality_limit + mipsolver.model_.offset_

    self.upper_bound = self.upper_bound + mipsolver.model_.offset_
    self.lower_bound = self.lower_bound + mipsolver.model_.offset_

    -- remove the current incumbent. Any incumbent is already transformed into the
    -- original space and kept there
    vecClear(self.incumbent)
    self.pruned_treeweight:set(0)
    self.nodequeue:clear()
    self.globalOrbits = nil

    -- Need to be able to set presolve reduction limit separately when
    -- restarting - so that bugs in presolve restart can be investigated
    -- independently (see #1553)
    --
    -- However, when restarting, presolve is (naturally) applied to the
    -- presolved problem, so have to control the number of _further_
    -- presolve reductions
    --
    -- The number of further presolve reductions must be positive,
    -- otherwise the MIP solver cycles, hence
    -- restart_presolve_reduction_limit cannot be zero
    --
    -- Although postSolveStack.numReductions() is size_t, it makes no
    -- sense to use presolve_reduction_limit when the number of
    -- reductions is vast
    local num_reductions = postSolveStack:numReductions()
    local restart_presolve_reduction_limit = options_mip_.restart_presolve_reduction_limit
    local further_presolve_reduction_limit = restart_presolve_reduction_limit >= 0 and
        num_reductions + restart_presolve_reduction_limit or -1
    self:runMipPresolve(further_presolve_reduction_limit)

    if mipsolver.modelstatus_ ~= HighsModelStatus.kNotset then
        -- transform the objective limit to the current model
        self.upper_limit = self.upper_limit - mipsolver.model_.offset_
        self.optimality_limit = self.optimality_limit - mipsolver.model_.offset_

        if mipsolver.modelstatus_ == HighsModelStatus.kOptimal then
            mipsolver.mipdata_.upper_bound = 0
            mipsolver.mipdata_:transformNewIntegerFeasibleSolution(vec())
        else
            self.upper_bound = self.upper_bound - mipsolver.model_.offset_
        end

        -- lower_bound still relates to the original model, and the offset
        -- is never applied, since MIP solving is complete, and
        -- lower_bound is set to upper_bound, so apply the offset now, so
        -- that housekeeping in updatePrimalDualIntegral is correct
        self.lower_bound = self.lower_bound - mipsolver.model_.offset_

        -- There must be a gap change, since it's now zero, so always call
        -- updatePrimalDualIntegral (unless solving a sub-MIP)
        --
        -- Surely there must be a lower bound change
        self:updateLowerBound(self.upper_bound, true, mipsolver.modelstatus_ ~= HighsModelStatus.kOptimal)
        if mipsolver.solution_objective_ ~= kHighsInf and mipsolver.modelstatus_ == HighsModelStatus.kInfeasible then
            mipsolver.modelstatus_ = HighsModelStatus.kOptimal
        end
        return
    end
    -- Bounds are currently in the original space since presolve will have
    -- changed offset_
    self:runSetup()
    if mipsolver:terminate() then return end

    postSolveStack:removeCutsFromModel(numCuts)

    -- HighsNodeQueue oldNodeQueue;
    -- std::swap(nodequeue, oldNodeQueue);

    -- Ensure master worker is pointing to the correct cut and conflict pools
    if self.workers.n ~= 0 then
        local worker = self.workers[0]
        worker:setCutPool(self:getCutPool())
        worker:setConflictPool(self:getConflictPool())
        worker:setGlobalDomain(self:getDomain())
        worker:setPseudocost(self:getPseudoCost())
        worker.upper_bound = self.upper_bound
        worker.upper_limit = self.upper_limit
        worker.optimality_limit = self.optimality_limit
    end

    -- remove the pointer into the stack-space of this function
    if mipsolver.rootbasis == root_basis then mipsolver.rootbasis = nil end
    mipsolver.pscostinit = nil
end

function HighsMipSolverData:basisTransfer()
    local mipsolver = self.mipsolver
    -- if a root basis is given, construct a basis for the root LP from
    -- in the reduced problem space after presolving
    if mipsolver.rootbasis then
        local numRow = mipsolver:numRow()
        local numCol = mipsolver:numCol()
        local firstrootbasis = self.firstrootbasis
        vecAssign(firstrootbasis.col_status, numCol, HighsBasisStatus.kNonbasic)
        vecAssign(firstrootbasis.row_status, numRow, HighsBasisStatus.kNonbasic)
        firstrootbasis.valid = true
        firstrootbasis.alien = true
        firstrootbasis.useful = true

        local origRows = self.postSolveStack:getOrigRows()
        for k = 0, origRows.n - 1 do
            local i = origRows[k]
            local status = mipsolver.rootbasis.row_status[self.postSolveStack:getOrigRowIndex(i)]
            firstrootbasis.row_status[i] = status
        end

        local origCols = self.postSolveStack:getOrigCols()
        for k = 0, origCols.n - 1 do
            local i = origCols[k]
            local status = mipsolver.rootbasis.col_status[self.postSolveStack:getOrigColIndex(i)]
            firstrootbasis.col_status[i] = status
        end
    end
end

function HighsMipSolverData:getSolution() return self.incumbent end

function HighsMipSolverData:addIncumbent(sol, solobj, solution_source, print_display_line, is_user_solution)
    if print_display_line == nil then print_display_line = true end
    if is_user_solution == nil then is_user_solution = false end
    local mipsolver = self.mipsolver
    local options_mip_ = mipsolver.options_mip_
    local callback_ = mipsolver.callback_
    local execute_mip_solution_callback = not is_user_solution and not mipsolver.submip and
        (callback_.user_callback and callback_.active[H.kCallbackMipSolution] or false)
    -- Determine whether the potential new incumbent should be
    -- transformed
    --
    -- Happens if solobj improves on the upper bound or the MIP solution
    -- callback is active
    -- (a NaN objective, from a trivial heuristic's infinite column value:
    -- C++'s `<` is false; tested first, as the game's Lua compares a NaN as
    -- true)
    local possibly_store_as_new_incumbent = not H.isnan(solobj) and solobj < self.upper_bound
    local get_transformed_solution = possibly_store_as_new_incumbent or execute_mip_solution_callback
    -- Get the transformed objective and solution if required
    local transformed_solobj = get_transformed_solution and
        self:transformNewIntegerFeasibleSolution(sol, possibly_store_as_new_incumbent) or 0
    -- (highs_solution_report is false)
    if possibly_store_as_new_incumbent then
        solobj = transformed_solobj
        if solobj >= self.upper_bound then return false end

        local prev_upper_bound = self.upper_bound

        self.upper_bound = solobj
        for w = 0, self.workers.n - 1 do self.workers[w].upper_bound = self.upper_bound end

        local bound_change = self.upper_bound ~= prev_upper_bound
        if not mipsolver.submip and bound_change then
            self:updatePrimalDualIntegral(self.lower_bound, self.lower_bound, prev_upper_bound, self.upper_bound)
        end

        -- Assigning new incumbent
        self.incumbent = vecCopy(sol)
        local new_upper_limit = self:computeNewUpperLimit(solobj, 0.0, 0.0)

        if not is_user_solution and not mipsolver.submip then self:saveReportMipSolution(new_upper_limit) end
        if new_upper_limit < self.upper_limit then
            self.numImprovingSols = self.numImprovingSols + 1
            self.upper_limit = new_upper_limit
            self.optimality_limit = self:computeNewUpperLimit(solobj, options_mip_.mip_abs_gap, options_mip_.mip_rel_gap)
            self.nodequeue:setOptimalityLimit(self.optimality_limit)
            for w = 0, self.workers.n - 1 do
                self.workers[w].upper_limit = self.upper_limit
                self.workers[w].optimality_limit = self.optimality_limit
            end
            self.debugSolution:newIncumbentFound()
            self:getDomain():propagate()
            if not self:getDomain():infeasible() then self.redcostfixing:propagateRootRedcost(mipsolver) end

            -- Two calls to printDisplayLine added for completeness,
            -- ensuring that when the root node has an integer solution, a
            -- logging line is issued

            if self:getDomain():infeasible() then
                self.pruned_treeweight:set(1.0)
                self.nodequeue:clear()
                if print_display_line then self:printDisplayLine(solution_source) end -- Added for completeness
                return true
            end
            self.cliquetable:extractObjCliques(mipsolver)
            if self:getDomain():infeasible() then
                self.pruned_treeweight:set(1.0)
                self.nodequeue:clear()
                if print_display_line then self:printDisplayLine(solution_source) end -- Added for completeness
                return true
            end
            self.pruned_treeweight:add(self.nodequeue:performBounding(self.upper_limit))
            self:printDisplayLine(solution_source)
        end
    elseif self.incumbent.n == 0 then
        -- Assigning new incumbent
        self.incumbent = vecCopy(sol)
    end

    return true
end

-- static std::array<char, 22> convertToPrintString(int64_t val)
local function convertToPrintStringInt(val)
    local printString
    local l = log10(stdmax(1.0, val))
    local case = trunc(l)
    if case >= 0 and case <= 5 then
        printString = string_format("%d", val)
    elseif case >= 6 and case <= 8 then
        printString = string_format("%dk", math_floor(val / 1000))
    else
        printString = string_format("%dm", math_floor(val / 1000000))
    end
    return string_sub(printString, 1, 21)
end

-- static std::array<char, 22> convertToPrintString(double val, const char* trailingStr = "")
local function convertToPrintStringDouble(val, trailingStr)
    if trailingStr == nil then trailingStr = "" end
    local printString
    local l = math_abs(val) == kHighsInf and 0.0 or log10(stdmax(1e-6, math_abs(val)))
    local case = trunc(l)
    if case >= 0 and case <= 3 then
        printString = string_format("%.10g%s", val, trailingStr)
    elseif case == 4 then
        printString = string_format("%.11g%s", val, trailingStr)
    elseif case == 5 then
        printString = string_format("%.12g%s", val, trailingStr)
    elseif case >= 6 and case <= 10 then
        printString = string_format("%.13g%s", val, trailingStr)
    else
        printString = string_format("%.9g%s", val, trailingStr)
    end
    return string_sub(printString, 1, 21)
end

function HighsMipSolverData:printSolutionSourceKey()
    local log_options = self.mipsolver.options_mip_.log_options
    -- Last MipSolutionSource enum is kSolutionSourceCleanup - which is
    -- not a solution source, but used to force the last logging line to
    -- be printed
    local last_enum = kSolutionSourceCount - 1
    -- Set the index of the last solution source to be printed in each
    -- line of the key. Four or five can be printed, depending on the
    -- lengths of the solution source strings in that line
    local limits = vec(4, 9, 14, last_enum)

    local ss = {}
    for k = 0, limits[0] - 1 do
        if k == 0 then
            ss[#ss + 1] = "\nSrc: "
        else
            ss[#ss + 1] = "; "
        end
        ss[#ss + 1] = self:solutionSourceToString(k) .. " => " .. self:solutionSourceToString(k, false)
    end
    highsLogUser(log_options, HighsLogType.kInfo, "%s;\n", table.concat(ss))
    local to_line = limits.n - 1
    for line = 0, to_line - 1 do
        ss = {}
        for k = limits[line], limits[line + 1] - 1 do
            if k == limits[line] then
                ss[#ss + 1] = "     "
            else
                ss[#ss + 1] = "; "
            end
            ss[#ss + 1] = self:solutionSourceToString(k) .. " => " .. self:solutionSourceToString(k, false)
        end
        highsLogUser(log_options, HighsLogType.kInfo, "%s%s\n", table.concat(ss), line < to_line - 1 and ";" or "")
    end
end

function HighsMipSolverData:printDisplayLine(solution_source)
    if solution_source == nil then solution_source = kSolutionSourceNone end
    -- MIP logging method
    --
    -- Note that if the original problem is a maximization, the cost
    -- coefficients are negated so that the MIP solver only solves a
    -- minimization. Hence, in preparing to print the display line, the
    -- dual bound (lb) is always less than the primal bound (ub). When
    -- printed, the sense of the optimization is applied so that the
    -- values printed correspond to the original objective.
    local mipsolver = self.mipsolver
    local options_mip_ = mipsolver.options_mip_
    local log_options = options_mip_.log_options

    -- No point in computing all the logging values if logging is off
    local output_flag = log_options.output_flag
    if not output_flag then return end

    local timeless_log = options_mip_.timeless_log
    self.disptime = timeless_log and self.disptime + 1 or timerRead(mipsolver.timer_)
    if solution_source == kSolutionSourceNone and
        self.disptime - self.last_disptime < options_mip_.mip_min_logging_interval then
        return
    end
    self.last_disptime = self.disptime
    local time_string = timeless_log and "" or need("highsFormatToString")(" %7.1fs", self.disptime)

    if self.num_disp_lines % 20 == 0 then
        if self.num_disp_lines == 0 then self:printSolutionSourceKey() end
        local work_string0 = timeless_log and "   Work" or "      Work      "
        local work_string1 = timeless_log and "LpIters" or "LpIters     Time"
        highsLogUser(log_options, HighsLogType.kInfo,
            "\n        Nodes      |    B&B Tree     |            Objective Bounds              |  Dynamic Constraints | %s\n" ..
            "Src  Proc. InQueue |  Leaves   Expl. | BestBound       BestSol              Gap |   Cuts   InLp Confl. | %s\n\n",
            work_string0, work_string1)
    end

    self.num_disp_lines = self.num_disp_lines + 1

    local print_nodes = convertToPrintStringInt(self.num_nodes)
    local queue_nodes = convertToPrintStringInt(self.nodequeue:numActiveNodes())
    local print_leaves = convertToPrintStringInt(self.num_leaves - self.num_leaves_before_run)

    local explored = 100 * self.pruned_treeweight:double()

    local gap, lb, ub = self:limitsToGap(self.lower_bound, self.upper_bound)
    gap = gap * 1e2
    if options_mip_.objective_bound < ub then ub = options_mip_.objective_bound end

    local print_lp_iters = convertToPrintStringInt(self.total_lp_iterations)
    local dynamic_constraints_in_lp = self:getLp():numRows() > 0 and
        self:getLp():numRows() - self:getLp():getNumModelRows() or 0
    local sense = mipsolver.orig_model_.sense_
    if self.upper_bound ~= kHighsInf then
        local gap_string
        if gap >= 9999. then
            gap_string = "Large"
        else
            gap_string = string_sub(string_format("%.2f%%", gap), 1, 21)
        end

        local ub_string
        if options_mip_.objective_bound < ub then
            ub_string = convertToPrintStringDouble(sense * ub, "*")
        else
            ub_string = convertToPrintStringDouble(sense * ub)
        end

        local lb_string = convertToPrintStringDouble(sense * lb)

        highsLogUser(log_options, HighsLogType.kInfo,
            " %s %7s %7s   %7s %6.2f%%   %-15s %-15s %8s   %6d %6d %6d   %7s%s\n",
            self:solutionSourceToString(solution_source), print_nodes, queue_nodes, print_leaves, explored, lb_string,
            ub_string, gap_string, self:getCutPool():getNumCuts(), dynamic_constraints_in_lp,
            self:getConflictPool():getNumConflicts(), print_lp_iters, time_string)
    else
        local ub_string
        if options_mip_.objective_bound < ub then
            ub_string = convertToPrintStringDouble(sense * ub, "*")
        else
            ub_string = convertToPrintStringDouble(sense * ub)
        end

        local lb_string = convertToPrintStringDouble(sense * lb)

        highsLogUser(log_options, HighsLogType.kInfo,
            " %s %7s %7s   %7s %6.2f%%   %-15s %-15s %8.2f   %6d %6d %6d   %7s%s\n",
            self:solutionSourceToString(solution_source), print_nodes, queue_nodes, print_leaves, explored, lb_string,
            ub_string, gap, self:getCutPool():getNumCuts(), dynamic_constraints_in_lp,
            self:getConflictPool():getNumConflicts(), print_lp_iters, time_string)
    end
    -- (a debug build checks that limitsToBounds yields the same values for the dual_bound,
    -- primal_bound (modulo optimization sense) and mip_rel_gap)

    -- Possibly interrupt from MIP logging callback
    mipsolver.callback_:clearHighsCallbackOutput()
    local interrupt = self:interruptFromCallbackWithData(H.kCallbackMipLogging, mipsolver.solution_objective_,
        "MIP logging")
    local _ = interrupt
end

-- bool rootSeparationRound(HighsMipWorker& worker, HighsSeparation& sepa, HighsInt& ncuts,
--     HighsLpRelaxation::Status& status): returns the result, ncuts and status
function HighsMipSolverData:rootSeparationRound(worker, sepa, ncuts, status)
    local mipsolver = self.mipsolver
    local tmpLpIters = -self:getLp():getNumLpIterations()
    ncuts, status = sepa:separationRound(self:getDomain(), status)
    tmpLpIters = tmpLpIters + self:getLp():getNumLpIterations()
    self.avgrootlpiters = self:getLp():getAvgSolveIters()
    self.total_lp_iterations = self.total_lp_iterations + tmpLpIters
    self.sepa_lp_iterations = self.sepa_lp_iterations + tmpLpIters

    status = self:evaluateRootLp(worker)
    if status == LpStatus().kInfeasible then return true, ncuts, status end

    local solvals = self:getLp():getLpSolver():getSolution().col_value

    if mipsolver.submip or self.incumbent.n == 0 then
        self.heuristics:randomizedRounding(worker, solvals)
        if mipsolver.options_mip_.mip_heuristic_run_shifting then self.heuristics:shifting(worker, solvals) end
        self.heuristics:flushStatistics(mipsolver, worker)
        status = self:evaluateRootLp(worker)
        if status == LpStatus().kInfeasible then return true, ncuts, status end
    end

    return false, ncuts, status
end

function HighsMipSolverData:evaluateRootLp(worker)
    local mipsolver = self.mipsolver
    local Status = LpStatus()
    while true do
        self:getDomain():propagate()

        if self.globalOrbits and not self:getDomain():infeasible() then
            self.globalOrbits:orbitalFixing(self:getDomain())
        end

        if self:getDomain():infeasible() then
            self:updateLowerBound(stdmin(kHighsInf, self.upper_bound))
            self.pruned_treeweight:set(1.0)
            self.num_nodes = self.num_nodes + 1
            self.num_leaves = self.num_leaves + 1
            return Status.kInfeasible
        end

        local lpBoundsChanged = false
        if self:getDomain():getChangedCols().n ~= 0 then
            lpBoundsChanged = true
            self:removeFixedIndices()
            self:getLp():flushDomain(self:getDomain())
        end

        local lpWasSolved = false
        local status
        if lpBoundsChanged or self:getLp():getLpSolver():getModelStatus() == HighsModelStatus.kNotset then
            local lpIters = -self:getLp():getNumLpIterations()
            status = self:getLp():resolveLp(self:getDomain())
            lpIters = lpIters + self:getLp():getNumLpIterations()
            self.total_lp_iterations = self.total_lp_iterations + lpIters
            self.avgrootlpiters = self:getLp():getAvgSolveIters()
            lpWasSolved = true

            if status == Status.kUnbounded then
                if mipsolver.solution_.n == 0 then
                    mipsolver.modelstatus_ = HighsModelStatus.kUnboundedOrInfeasible
                else
                    mipsolver.modelstatus_ = HighsModelStatus.kUnbounded
                end

                self.pruned_treeweight:set(1.0)
                self.num_nodes = self.num_nodes + 1
                self.num_leaves = self.num_leaves + 1
                return status
            end

            if status == Status.kOptimal and self:getLp():getFractionalIntegers().n == 0 and
                self:addIncumbent(self:getLp():getLpSolver():getSolution().col_value, self:getLp():getObjective(),
                    kSolutionSourceEvaluateNode) then
                mipsolver.modelstatus_ = HighsModelStatus.kOptimal
                self:updateLowerBound(self.upper_bound)
                self.pruned_treeweight:set(1.0)
                self.num_nodes = self.num_nodes + 1
                self.num_leaves = self.num_leaves + 1
                return Status.kInfeasible
            end

            if status == Status.kOptimal and mipsolver.options_mip_.mip_heuristic_run_zi_round then
                self.heuristics:ziRound(worker, self:getLp():getLpSolver():getSolution().col_value)
            end
        else
            status = self:getLp():getStatus()
        end

        if status == Status.kInfeasible then
            self:updateLowerBound(stdmin(kHighsInf, self.upper_bound))
            self.pruned_treeweight:set(1.0)
            self.num_nodes = self.num_nodes + 1
            self.num_leaves = self.num_leaves + 1
            return status
        end

        if LpRelaxation().unscaledDualFeasible(self:getLp():getStatus()) then
            self:updateLowerBound(stdmax(self:getLp():getObjective(), self.lower_bound))

            if lpWasSolved then
                self.redcostfixing:addRootRedcost(mipsolver, self:getLp():getLpSolver():getSolution().col_dual,
                    self:getLp():getObjective())
                if self.upper_limit ~= kHighsInf then self.redcostfixing:propagateRootRedcost(mipsolver) end
            end
        end

        if self.lower_bound > self.optimality_limit then
            self.pruned_treeweight:set(1.0)
            self.num_nodes = self.num_nodes + 1
            self.num_leaves = self.num_leaves + 1
            return Status.kInfeasible
        end

        if self:getDomain():getChangedCols().n == 0 then return status end
    end
end

-- (static void clockOff(HighsProfiling* profiling) stops the clocks of evaluateRootNode: dropped)

function HighsMipSolverData:evaluateRootNode(worker)
    local mipsolver = self.mipsolver
    local options_mip_ = mipsolver.options_mip_
    local compute_analytic_centre = true
    local maxSepaRounds = mipsolver.submip and 5 or kHighsIInf
    if self.numRestarts == 0 then
        maxSepaRounds = math_min(trunc(2 * math_sqrt(self.maxTreeSizeLog2)), maxSepaRounds)
    end
    local symData = nil
    local tg = TaskGroup.new()

    local scaledOptimal = function(status) return LpRelaxation().scaledOptimal(status) end

    -- One pass from the label restart: to the end of the function; returns true for `goto restart`
    local function pass()
        local Status = LpStatus()
        if self.detectSymmetries then symData = self:startSymmetryDetection(tg, symData) end
        if compute_analytic_centre and not self.analyticCenterComputed then
            self:startAnalyticCenterComputation(tg)
        end

        -- lp.getLpSolver().setOptionValue(
        --     "dual_simplex_cost_perturbation_multiplier", 10.0);
        self:getLp():setIterationLimit()
        self:getLp():loadModel()
        self:getDomain():clearChangedCols()
        self:getLp():setObjectiveLimit(self.upper_limit)

        self:updateLowerBound(stdmax(self.lower_bound, self:getDomain():getObjectiveLowerBound()))

        self:printDisplayLine()

        -- Possibly query existence of an external solution
        if not mipsolver.submip then
            mipsolver.mipdata_:queryExternalSolution(mipsolver.solution_objective_,
                H.kExternalMipSolutionQueryOriginEvaluateRootNode0)
        end

        -- check if only root presolve is allowed
        if self.firstrootbasis.valid then
            self:getLp():getLpSolver():setBasis(self.firstrootbasis, "HighsMipSolverData::evaluateRootNode")
        elseif options_mip_.mip_root_presolve_only then
            self:getLp():getLpSolver():setOptionValue("presolve", H.kHighsOffString)
        else
            self:getLp():getLpSolver():setOptionValue("presolve", H.kHighsOnString)
        end
        if options_mip_.highs_debug_level ~= 0 then
            self:getLp():getLpSolver():setOptionValue("output_flag", options_mip_.output_flag)
        end
        --  lp.getLpSolver().setOptionValue("log_dev_level", kHighsLogDevLevelInfo);
        --  lp.getLpSolver().setOptionValue("log_file",
        --  mipsolver.options_mip_->log_file);

        local status = self:evaluateRootLp(worker)
        if self.numRestarts == 0 then self.firstrootlpiters = self.total_lp_iterations end

        self:getLp():getLpSolver():setOptionValue("output_flag", false)
        self:getLp():getLpSolver():setOptionValue("presolve", H.kHighsOffString)
        self:getLp():getLpSolver():setOptionValue("parallel", H.kHighsOffString)

        if status == Status.kInfeasible or status == Status.kUnbounded then return false end

        self.firstlpsol = vecCopy(self:getLp():getSolution().col_value)
        self.firstlpsolobj = self:getLp():getObjective()
        self.rootlpsolobj = self.firstlpsolobj

        if self:getLp():getLpSolver():getBasis().valid and self:getLp():numRows() == mipsolver:numRow() then
            self.firstrootbasis = self:getLp():getLpSolver():getBasis():copy()
        else
            -- the root basis is later expected to be consistent for the model without
            -- cuts so set it to the slack basis if the current basis already includes
            -- cuts, e.g. due to a restart
            vecAssign(self.firstrootbasis.col_status, mipsolver:numCol(), HighsBasisStatus.kNonbasic)
            vecAssign(self.firstrootbasis.row_status, mipsolver:numRow(), HighsBasisStatus.kBasic)
            self.firstrootbasis.valid = true
            self.firstrootbasis.useful = true
        end

        if self:getCutPool():getNumCuts() ~= 0 then
            local cutset = need("HighsCutSet").new()
            self:getCutPool():separateLpCutsAfterRestart(cutset)
            self:getLp():addCuts(cutset)
            status = self:evaluateRootLp(worker)
            self:getLp():removeObsoleteRows()
            if status == Status.kInfeasible then return false end
        end

        self:getLp():setIterationLimit(math_max(10000, trunc(10 * self.avgrootlpiters)))

        -- make sure first line after solving root LP is printed
        self.last_disptime = -kHighsInf
        self.disptime = 0

        if options_mip_.mip_heuristic_run_zi_round then self.heuristics:ziRound(worker, self.firstlpsol) end
        self.heuristics:randomizedRounding(worker, self.firstlpsol)
        if options_mip_.mip_heuristic_run_shifting then self.heuristics:shifting(worker, self.firstlpsol) end

        self.heuristics:flushStatistics(mipsolver, worker)

        status = self:evaluateRootLp(worker)
        if status == Status.kInfeasible then return false end

        self.rootlpsolobj = self.firstlpsolobj
        self:removeFixedIndices()
        if options_mip_.mip_allow_restart and options_mip_.presolve ~= H.kHighsOffString then
            local fixingRate = self:percentageInactiveIntegers()
            if fixingRate >= 10.0 then
                tg:cancel()
                highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
                    "\n%.1f%% inactive integer columns, restarting\n", fixingRate)
                tg:taskWait()
                self:performRestart()
                self.numRestartsRoot = self.numRestartsRoot + 1
                if mipsolver.modelstatus_ == HighsModelStatus.kNotset then return true end

                return false
            end
        end

        -- begin separation
        local avgdirection = vecNew(mipsolver:numCol(), 0)
        local curdirection = vecNew(mipsolver:numCol(), 0)

        local stall = 0
        local smoothprogress = 0.0
        -- In C++ the progress measure below becomes a NaN when a direction
        -- has norm 0 (1 / sqrt(0) times 0), and avgdirection, and so every
        -- later progress, stays NaN or infinite; its comparison is then false.
        -- The game's Lua compares a NaN as true, so these flags stand for the
        -- NaNs: directionNaN for avgdirection, smoothNaN for smoothprogress.
        local directionNaN, smoothNaN = false, false
        local nseparounds = 0
        local sepa = need("HighsSeparation").new(worker)
        sepa:setLpRelaxation(self:getLp())

        while scaledOptimal(status) and self:getLp():getFractionalIntegers().n ~= 0 and stall < 3 do
            self:printDisplayLine()

            if self:checkLimits() then return false end

            if nseparounds == maxSepaRounds then break end

            self:removeFixedIndices()

            local leave = false
            if not mipsolver.submip and options_mip_.presolve ~= H.kHighsOffString then
                local fixingRate = self:percentageInactiveIntegers()
                if fixingRate >= 10.0 then
                    stall = -1
                    leave = true
                end
            end
            if leave then break end

            nseparounds = nseparounds + 1

            local ncuts
            local root_separation_round_result
            root_separation_round_result, ncuts, status = self:rootSeparationRound(worker, sepa, ncuts, status)
            if root_separation_round_result then return false end
            if nseparounds >= 5 and not mipsolver.submip and not self.analyticCenterComputed and
                compute_analytic_centre then
                if self:checkLimits() then return false end
                self:finishAnalyticCenterComputation(tg)

                self.heuristics:centralRounding(worker)

                self.heuristics:flushStatistics(mipsolver, worker)

                if self:checkLimits() then return false end
                status = self:evaluateRootLp(worker)
                if status == Status.kInfeasible then return false end
            end

            local sqrnorm = HighsCDouble.new(0.0)
            local solvals = self:getLp():getSolution().col_value

            for i = 0, mipsolver:numCol() - 1 do
                curdirection[i] = self.firstlpsol[i] - solvals[i]

                -- if (mip.integrality_[i] == 2 && lp.getObjective() > firstobj &&
                --    std::abs(curdirection[i]) > 1e-6)
                --  pseudocost.addObservation(i, -curdirection[i],
                --                            lp.getObjective() - firstobj);

                sqrnorm:add(curdirection[i] * curdirection[i])
            end
            -- #if 1
            if sqrnorm:double() == 0 then directionNaN = true end
            local progress, progressNaN = 0, directionNaN
            if not directionNaN then
                local scale = (1.0 / HighsCDouble.sqrt(sqrnorm)):double()
                sqrnorm:set(0.0)
                local dotproduct = HighsCDouble.new(0.0)
                for i = 0, mipsolver:numCol() - 1 do
                    avgdirection[i] = (scale * curdirection[i] - avgdirection[i]) / nseparounds
                    sqrnorm:add(avgdirection[i] * avgdirection[i])
                    dotproduct:add(avgdirection[i] * curdirection[i])
                end
                -- #endif

                -- (0 / sqrt(0) is a NaN too)
                if sqrnorm:double() == 0 then
                    progressNaN = true
                else
                    progress = (dotproduct / HighsCDouble.sqrt(sqrnorm)):double()
                end
            end

            if nseparounds == 1 then
                smoothprogress = progress
                smoothNaN = progressNaN
            elseif progressNaN or smoothNaN then
                -- nextprogress is a NaN: C++'s test below is false
                stall = 0
                smoothNaN = true
            else
                local alpha = 1.0 / 3.0
                local nextprogress = (1.0 - alpha) * smoothprogress + alpha * progress

                if nextprogress < smoothprogress * 1.01 and
                    (self:getLp():getObjective() - self.firstlpsolobj) <=
                    (self.rootlpsolobj - self.firstlpsolobj) * 1.001 then
                    stall = stall + 1
                else
                    stall = 0
                end
                smoothprogress = nextprogress
            end

            self.rootlpsolobj = self:getLp():getObjective()
            self:getLp():setIterationLimit(math_max(10000, trunc(10 * self.avgrootlpiters)))
            if ncuts == 0 then break end

            -- Possibly query existence of an external solution
            if not mipsolver.submip then
                mipsolver.mipdata_:queryExternalSolution(mipsolver.solution_objective_,
                    H.kExternalMipSolutionQueryOriginEvaluateRootNode1)
            end
        end

        self:getLp():setIterationLimit()
        status = self:evaluateRootLp(worker)
        if status == Status.kInfeasible then return false end

        self.rootlpsol = vecCopy(self:getLp():getLpSolver():getSolution().col_value)
        self.rootlpsolobj = self:getLp():getObjective()
        self:getLp():setIterationLimit(math_max(10000, trunc(10 * self.avgrootlpiters)))

        if options_mip_.mip_heuristic_run_zi_round then
            self.heuristics:ziRound(worker, self.firstlpsol)
            self.heuristics:flushStatistics(mipsolver, worker)
        end
        if options_mip_.mip_heuristic_run_shifting then
            self.heuristics:shifting(worker, self.rootlpsol)
            self.heuristics:flushStatistics(mipsolver, worker)
        end

        if not self.analyticCenterComputed and compute_analytic_centre then
            if self:checkLimits() then return false end

            self:finishAnalyticCenterComputation(tg)

            self.heuristics:centralRounding(worker)

            self.heuristics:flushStatistics(mipsolver, worker)

            -- if there are new global bound changes we re-evaluate the LP and do one
            -- more separation round
            if self:checkLimits() then return false end
            local separate = self:getDomain():getChangedCols().n ~= 0
            status = self:evaluateRootLp(worker)
            if status == Status.kInfeasible then return false end
            if separate and scaledOptimal(status) then
                local ncuts
                local root_separation_round_result
                root_separation_round_result, ncuts, status = self:rootSeparationRound(worker, sepa, ncuts, status)
                if root_separation_round_result then return false end
                nseparounds = nseparounds + 1
                self:printDisplayLine()
            end
        end

        self:printDisplayLine()
        -- Possibly query existence of an external solution
        if not mipsolver.submip then
            mipsolver.mipdata_:queryExternalSolution(mipsolver.solution_objective_,
                H.kExternalMipSolutionQueryOriginEvaluateRootNode2)
        end

        -- Possible cut extraction callback
        if not mipsolver.submip and mipsolver.callback_.user_callback and
            mipsolver.callback_:callbackActive(H.kCallbackMipGetCutPool) then
            mipsolver:callbackGetCutPool()
        end
        if self:checkLimits() then return false end

        repeat
            if self.rootlpsol.n == 0 then break end
            if self.upper_limit ~= kHighsInf and not self:moreHeuristicsAllowed() then break end

            if options_mip_.mip_heuristic_run_root_reduced_cost then
                self.heuristics:rootReducedCost(worker)
                self.heuristics:flushStatistics(mipsolver, worker)
            end

            if self:checkLimits() then return false end

            -- if there are new global bound changes we re-evaluate the LP and do one
            -- more separation round
            local separate = self:getDomain():getChangedCols().n ~= 0
            status = self:evaluateRootLp(worker)
            if status == Status.kInfeasible then return false end
            if separate and scaledOptimal(status) then
                local ncuts
                local root_separation_round_result
                root_separation_round_result, ncuts, status = self:rootSeparationRound(worker, sepa, ncuts, status)
                if root_separation_round_result then return false end
                nseparounds = nseparounds + 1
                self:printDisplayLine()
            end

            if self.upper_limit ~= kHighsInf and not self:moreHeuristicsAllowed() then break end

            if self:checkLimits() then return false end
            if options_mip_.mip_heuristic_run_rens then
                self.heuristics:RENS(worker, self.rootlpsol)
                self.heuristics:flushStatistics(mipsolver, worker)
            end

            if self:checkLimits() then return false end
            -- if there are new global bound changes we re-evaluate the LP and do one
            -- more separation round
            separate = self:getDomain():getChangedCols().n ~= 0
            status = self:evaluateRootLp(worker)
            if status == Status.kInfeasible then return false end
            if separate and scaledOptimal(status) then
                local ncuts
                local root_separation_round_result
                root_separation_round_result, ncuts, status = self:rootSeparationRound(worker, sepa, ncuts, status)
                if root_separation_round_result then return false end
                nseparounds = nseparounds + 1

                self:printDisplayLine()
                -- Possibly query existence of an external solution
                if not mipsolver.submip then
                    mipsolver.mipdata_:queryExternalSolution(mipsolver.solution_objective_,
                        H.kExternalMipSolutionQueryOriginEvaluateRootNode3)
                end
            end

            if self.upper_limit ~= kHighsInf or mipsolver.submip then break end

            if self:checkLimits() then return false end
            self.heuristics:feasibilityPump(worker)
            self.heuristics:flushStatistics(mipsolver, worker)

            if self:checkLimits() then return false end
            status = self:evaluateRootLp(worker)
            if status == Status.kInfeasible then return false end
        until true

        if self.lower_bound > self.upper_limit then
            mipsolver.modelstatus_ = HighsModelStatus.kOptimal
            self.pruned_treeweight:set(1.0)
            self.num_nodes = self.num_nodes + 1
            self.num_leaves = self.num_leaves + 1
            return false
        end

        -- if there are new global bound changes we re-evaluate the LP and do one
        -- more separation round
        local separate = self:getDomain():getChangedCols().n ~= 0
        status = self:evaluateRootLp(worker)
        if status == Status.kInfeasible then return false end
        if separate and scaledOptimal(status) then
            local ncuts
            local root_separation_round_result
            root_separation_round_result, ncuts, status = self:rootSeparationRound(worker, sepa, ncuts, status)
            if root_separation_round_result then return false end
            nseparounds = nseparounds + 1
            self:printDisplayLine()
        end

        -- Possibly query existence of an external solution
        if not mipsolver.submip then
            mipsolver.mipdata_:queryExternalSolution(mipsolver.solution_objective_,
                H.kExternalMipSolutionQueryOriginEvaluateRootNode4)
        end

        self:removeFixedIndices()
        if self:getLp():getLpSolver():getBasis().valid then self:getLp():removeObsoleteRows() end
        self.rootlpsolobj = self:getLp():getObjective()

        self:printDisplayLine()

        if self.lower_bound <= self.upper_limit then
            if not mipsolver.submip and options_mip_.mip_allow_restart and options_mip_.presolve ~= H.kHighsOffString then
                if not self.analyticCenterComputed and compute_analytic_centre then
                    self:finishAnalyticCenterComputation(tg)
                end
                local fixingRate = self:percentageInactiveIntegers()
                if fixingRate >= 2.5 + 7.5 * (mipsolver.submip and 1 or 0) or
                    (not mipsolver.submip and fixingRate > 0 and self.numRestarts == 0) then
                    tg:cancel()
                    highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
                        "\n%.1f%% inactive integer columns, restarting\n", fixingRate)
                    if stall ~= -1 then maxSepaRounds = math_min(maxSepaRounds, nseparounds) end
                    tg:taskWait()
                    self:performRestart()
                    if mipsolver:terminate() then return false end
                    self.numRestartsRoot = self.numRestartsRoot + 1
                    if mipsolver.modelstatus_ == HighsModelStatus.kNotset then return true end
                    return false
                end
            end

            if self.detectSymmetries then
                symData = self:finishSymmetryDetection(tg, symData)
                status = self:evaluateRootLp(worker)
                if status == Status.kInfeasible then return false end
            end

            -- add the root node to the nodequeue to initialize the search
            self.nodequeue:emplaceNode(vec(), vec(), self.lower_bound,
                self:getLp():computeBestEstimate(worker:getPseudocost()), 1)
        end
        -- End of HighsMipSolverData::evaluateRootNode()
        return false
    end

    -- restart:
    while pass() do end
    -- ~TaskGroup(): what is still spawned is cancelled
    tg:cancel()
    tg:taskWait()
end

function HighsMipSolverData:checkLimits(nodeOffset)
    if nodeOffset == nil then nodeOffset = 0 end
    local mipsolver = self.mipsolver
    local options = mipsolver.options_mip_

    -- This MIP instance may have been terminated
    if self:terminatorActive() then
        if self:terminatorTerminated() then return true end
    end

    -- Possible user interrupt
    if not mipsolver.submip and not self:parallelLockActive() and mipsolver.callback_.user_callback then
        mipsolver.callback_:clearHighsCallbackOutput()
        if self:interruptFromCallbackWithData(H.kCallbackMipInterrupt, mipsolver.solution_objective_,
                "MIP check limits") then
            if mipsolver.modelstatus_ == HighsModelStatus.kNotset then
                mipsolver.modelstatus_ = HighsModelStatus.kInterrupt
            end
            return true
        end
    end
    -- The port's own interrupt: the run spread over frames may have been cancelled
    if H.tick() then
        if mipsolver.modelstatus_ == HighsModelStatus.kNotset then
            mipsolver.modelstatus_ = HighsModelStatus.kInterrupt
        end
        return true
    end
    -- Possible termination due to objective being at least as good as
    -- the target value
    if not mipsolver.submip and mipsolver.solution_objective_ < kHighsInf and options.objective_target > -kHighsInf then
        -- Note:
        --
        -- Whether the sense is ObjSense::kMinimize or
        -- ObjSense::kMaximize, the undefined value of
        -- mipsolver.solution_objective_ is kHighsInf, and the default
        -- target value is -kHighsInf, so had to rule out these cases in
        -- the conditional statement above.
        --
        -- mipsolver.solution_objective_ is the actual objective of the
        -- MIP - including the offset, and independent of objective sense
        --
        -- The target is reached if the objective is below (above) the
        -- target value when minimizing (maximizing).
        local int_sense = self.mipsolver.orig_model_.sense_
        local reached_objective_target = int_sense * mipsolver.solution_objective_ < int_sense * options.objective_target
        if reached_objective_target then
            if mipsolver.modelstatus_ == HighsModelStatus.kNotset then
                mipsolver.modelstatus_ = HighsModelStatus.kObjectiveTarget
            end
            return true
        end
    end

    if options.mip_max_nodes ~= kHighsIInf and self.num_nodes + nodeOffset >= options.mip_max_nodes then
        if mipsolver.modelstatus_ == HighsModelStatus.kNotset then
            mipsolver.modelstatus_ = HighsModelStatus.kSolutionLimit
        end
        return true
    end

    if options.mip_max_leaves ~= kHighsIInf and self.num_leaves >= options.mip_max_leaves then
        if mipsolver.modelstatus_ == HighsModelStatus.kNotset then
            mipsolver.modelstatus_ = HighsModelStatus.kSolutionLimit
        end
        return true
    end

    if options.mip_max_improving_sols ~= kHighsIInf and self.numImprovingSols >= options.mip_max_improving_sols then
        if mipsolver.modelstatus_ == HighsModelStatus.kNotset then
            mipsolver.modelstatus_ = HighsModelStatus.kSolutionLimit
        end
        return true
    end

    --  const double time = mipsolver.timer_.read();
    --  printf("checkLimits: time = %g\n", time);
    if options.time_limit < kHighsInf and timerRead(mipsolver.timer_) >= options.time_limit then
        if mipsolver.modelstatus_ == HighsModelStatus.kNotset then
            mipsolver.modelstatus_ = HighsModelStatus.kTimeLimit
        end
        return true
    end

    return false
end

function HighsMipSolverData:checkObjIntegrality()
    self.objectiveFunction:checkIntegrality(self.epsilon)
    if self.objectiveFunction:isIntegral() and self.numRestarts == 0 then
        highsLogUser(self.mipsolver.options_mip_.log_options, HighsLogType.kInfo,
            "Objective function is integral with scale %g\n", self.objectiveFunction:integralScale())
    end
end

function HighsMipSolverData:setupDomainPropagation()
    local mipsolver = self.mipsolver
    local model = mipsolver.model_
    local ARstart_, ARindex_, ARvalue_ = self.ARstart_, self.ARindex_, self.ARvalue_
    need("highsSparseTranspose")(model.num_row_, model.num_col_, model.a_matrix_.start_, model.a_matrix_.index_,
        model.a_matrix_.value_, ARstart_, ARindex_, ARvalue_)
    H.tick() -- (the port's yield point)

    -- getPseudoCost() = HighsPseudocost(mipsolver): a copy assignment into the member
    self:getPseudoCost():assign(need("HighsPseudocost").new(mipsolver))
    H.tick() -- (the port's yield point)

    -- compute the maximal absolute coefficients to filter propagation
    vecResize(self.maxAbsRowCoef, mipsolver:numRow(), 0)
    for i = 0, mipsolver:numRow() - 1 do
        if i % 128 == 127 then H.tick() end -- (the port's yield point)
        local maxabsval = 0.0

        local start = ARstart_[i]
        local finish = ARstart_[i + 1]
        for j = start, finish - 1 do maxabsval = stdmax(maxabsval, math_abs(ARvalue_[j])) end

        self.maxAbsRowCoef[i] = maxabsval
    end

    -- getDomain() = HighsDomain(mipsolver): a copy assignment into the member
    -- (HighsDomain has a user-declared copy assignment, so no move); the
    -- temporary then goes out of scope
    local tmpDomain = need("HighsDomain").new(mipsolver)
    H.tick() -- (the port's yield point)
    self:getDomain():assign(tmpDomain)
    tmpDomain:destroy()
    H.tick() -- (the port's yield point)
    self:getDomain():computeRowActivities()
end

function HighsMipSolverData:saveReportMipSolution(new_upper_limit)
    local mipsolver = self.mipsolver
    local non_improving = new_upper_limit >= self.upper_limit
    if mipsolver.submip then return end
    if non_improving then return end

    local callback_ = mipsolver.callback_
    if callback_.user_callback then
        if callback_.active[H.kCallbackMipImprovingSolution] then
            callback_:clearHighsCallbackOutput()
            vecSet(callback_.data_out.mip_solution, mipsolver.solution_)
            local interrupt = self:interruptFromCallbackWithData(H.kCallbackMipImprovingSolution,
                mipsolver.solution_objective_, "Improving solution")
            local _ = interrupt
        end
    end

    if mipsolver.options_mip_.mip_improving_solution_save then
        local record = H.HighsObjectiveSolution.new()
        record.objective = mipsolver.solution_objective_
        record.col_value = vecCopy(mipsolver.solution_)
        vecPush(mipsolver.saved_objective_and_solution_, record)
    end
    local file = mipsolver.improving_solution_file_
    if file then
        need("writeLpObjective")(file, mipsolver.options_mip_.log_options, mipsolver.orig_model_, mipsolver.solution_)
        need("writePrimalSolution")(file, mipsolver.options_mip_.log_options, mipsolver.orig_model_,
            mipsolver.solution_, mipsolver.options_mip_.mip_improving_solution_report_sparse)
    end
end

-- void limitsToBounds(double& dual_bound, double& primal_bound, double& mip_rel_gap) const:
-- returns dual_bound, primal_bound, mip_rel_gap
function HighsMipSolverData:limitsToBounds()
    local mip_rel_gap, dual_bound, primal_bound = self:limitsToGap(self.lower_bound, self.upper_bound)
    primal_bound = stdmin(self.mipsolver.options_mip_.objective_bound, primal_bound)
    -- Adjust objective sense in case of maximization problem
    if self.mipsolver.orig_model_.sense_ == ObjSense.kMaximize then
        dual_bound = -dual_bound
        primal_bound = -primal_bound
    end
    return dual_bound, primal_bound, mip_rel_gap
end

function HighsMipSolverData:updateLowerBound(new_lower_bound, check_bound_change, check_prev_data)
    if check_bound_change == nil then check_bound_change = true end
    if check_prev_data == nil then check_prev_data = true end
    -- Update lower bound
    local prev_lower_bound = self.lower_bound
    self.lower_bound = new_lower_bound
    if not self.mipsolver.submip and self.lower_bound ~= prev_lower_bound then
        self:updatePrimalDualIntegral(prev_lower_bound, self.lower_bound, self.upper_bound, self.upper_bound,
            check_bound_change, check_prev_data)
    end
end

-- Interface to callbackAction, with mipsolver_objective_value since
-- incumbent value (mipsolver.solution_objective_) is not right for
-- callback_type = kCallbackMipSolution

function HighsMipSolverData:setCallbackDataOut(mipsolver_objective_value)
    local mipsolver = self.mipsolver
    local dual_bound, primal_bound, mip_rel_gap = self:limitsToBounds()
    local data_out = mipsolver.callback_.data_out
    data_out.running_time = timerRead(mipsolver.timer_)
    data_out.objective_function_value = mipsolver_objective_value
    data_out.mip_node_count = mipsolver.mipdata_.num_nodes
    data_out.mip_total_lp_iterations = mipsolver.mipdata_.total_lp_iterations
    data_out.mip_primal_bound = primal_bound
    data_out.mip_dual_bound = dual_bound
    data_out.mip_gap = mip_rel_gap
    -- (the port's own: the share of the tree explored, as printDisplayLine reads it, for the
    -- progress of a job in src/Interface.lua; HiGHS's HighsCallbackOutput has no such field)
    data_out.mip_explored = mipsolver.mipdata_.pruned_treeweight:double()
end

function HighsMipSolverData:interruptFromCallbackWithData(callback_type, mipsolver_objective_value, message)
    if message == nil then message = "" end
    local mipsolver = self.mipsolver
    if not mipsolver.callback_:callbackActive(callback_type) then return false end
    self:setCallbackDataOut(mipsolver_objective_value)
    return mipsolver.callback_:callbackAction(callback_type, message)
end

function HighsMipSolverData:queryExternalSolution(mipsolver_objective_value, external_solution_query_origin)
    local mipsolver = self.mipsolver
    local callback = mipsolver.callback_
    local use_callback = callback.user_callback and callback.active[H.kCallbackMipUserSolution]
    if use_callback then
        self:setCallbackDataOut(mipsolver_objective_value)
        callback.data_out.external_solution_query_origin = external_solution_query_origin
        callback:clearHighsCallbackInput()

        local interrupt = callback:callbackAction(H.kCallbackMipUserSolution, "MIP User solution")
        local _ = interrupt
        if callback.data_in.user_has_solution then
            -- Objective is assumed to be original_offset +
            -- (original_c)^T(original_x), but MIP solver bounds are based on the
            -- reduced objective (reduced_c)^T(reduced_x)
            --
            -- Now, original_sense*[reduced_offset + (reduced_c)^T(reduced_x)] is an
            -- objective in the original space, so
            --
            -- f0 + c0^Tx0 = s*(f1 + c1^Tx1)
            --
            -- where 0 => original; 1 => reduced
            --
            -- This allows the reduced objective value to be deduced as
            --
            -- c1^Tx1 = s*(f0 + c0^Tx0) - f1
            --
            -- (reduced_c)^T(reduced_x) = original_sense*[original_offset +
            -- (original_c)^T(original_x) - reduced_offset]
            local user_solution = callback.data_in.user_solution
            local violation = H.MipViolation.new()
            local user_solution_quad_objective_value = HighsCDouble.new(0)
            local feasible = mipsolver:solutionFeasible(mipsolver.orig_model_, user_solution, nil, violation,
                user_solution_quad_objective_value)
            local bound_violation_, row_violation_, integrality_violation_ = violation:copy()
            local _ = bound_violation_ or row_violation_ or integrality_violation_
            if not feasible then
                violation:log(mipsolver.options_mip_.log_options, user_solution_quad_objective_value:double(),
                    "User-supplied solution")
                return
            end
            local reduced_user_solution = self.postSolveStack:getReducedPrimalSolution(user_solution)
            local reduced_user_solution_objective_value = (mipsolver.orig_model_.sense_ *
                user_solution_quad_objective_value - mipsolver.model_.offset_):double()
            local print_display_line = true
            local is_user_solution = true
            self:addIncumbent(reduced_user_solution, reduced_user_solution_objective_value, kSolutionSourceUserSolution,
                print_display_line, is_user_solution)
        end
    end
end

function HighsMipSolverData:terminatorConcurrency() return self.mipsolver.terminator_.num_instance end

function HighsMipSolverData:terminatorActive() return self:terminatorConcurrency() > 0 end

function HighsMipSolverData:terminatorMyInstance() return self.mipsolver.terminator_.my_instance end

function HighsMipSolverData:terminatorTerminate()
    self.mipsolver.terminator_:terminate()
end

function HighsMipSolverData:terminatorTerminated()
    local mipsolver = self.mipsolver
    if self:terminatorActive() then mipsolver.termination_status_ = mipsolver.terminator_:terminationStatus() end
    return mipsolver.termination_status_ ~= HighsModelStatus.kNotset
end

function HighsMipSolverData:terminatorReport()
    if self:terminatorActive() then
        self.mipsolver.terminator_:report(self.mipsolver.options_mip_.log_options)
    end
end

function HighsMipSolverData:parallelLockActive()
    return self.parallel_lock and self:hasMultipleWorkers()
end

function HighsMipSolverData:updateWorkerEarlyTermination(worker)
    -- (the compare-and-exchange loop of the atomic is a plain minimum on one thread)
    local current = self.worker_lp_iterations_stop
    local candidate = worker.search_ptr_.lpiterations
    if candidate < current then self.worker_lp_iterations_stop = candidate end
    worker.early_termination = true
end

function HighsMipSolverData:hasMultipleWorkers() return self.workers.n > 1 end

function HighsMipSolverData:getDomain() return self.domains[0] end

function HighsMipSolverData:getConflictPool() return self.conflictpools[0] end

function HighsMipSolverData:getCutPool() return self.cutpools[0] end

function HighsMipSolverData:getLp() return self.lps[0] end

function HighsMipSolverData:getPseudoCost() return self.pseudocosts[0] end

-- void getRow(HighsInt row, HighsInt& rowlen, const HighsInt*& rowinds, const double*& rowvals):
-- returns rowlen, ARindex_, ARvalue_ and start, the row being at start .. start + rowlen - 1
function HighsMipSolverData:getRow(row)
    local start = self.ARstart_[row]
    local rowlen = self.ARstart_[row + 1] - start
    return rowlen, self.ARindex_, self.ARvalue_, start
end

function HighsMipSolverData:reportOriginalPresolvedCol(original_col, presolved_solution)
    local mipsolver = self.mipsolver
    if original_col < 0 or original_col >= mipsolver.orig_model_.num_col_ then return end
    -- Find this column in the presolved model
    local presolved_col = self.postSolveStack:getPresolvedColumnIndex(original_col)
    local orig_model_ = mipsolver.orig_model_
    local stdout = H.stdout
    stdout:write(string_format("Original col = %d (%s) [%g, %g] %s", original_col,
        tostring(orig_model_.col_names_[original_col]), orig_model_.col_lower_[original_col],
        orig_model_.col_upper_[original_col],
        orig_model_.integrality_[original_col] == HighsVarType.kContinuous and "Continuous" or "Discrete"))
    if presolved_col > 0 then
        local model_ = mipsolver.model_
        stdout:write(string_format("; Presolved col = %d (%s) [%g, %g] %s has value %g\n", presolved_col,
            tostring(model_.col_names_[presolved_col]), model_.col_lower_[presolved_col],
            model_.col_upper_[presolved_col],
            model_.integrality_[presolved_col] == HighsVarType.kContinuous and "Continuous" or "Discrete",
            presolved_solution[presolved_col]))
    else
        stdout:write("; Not in presolved model\n")
    end
end

local function possInfRelDiff(v0, v1, den)
    local rel_diff
    if math_abs(v0) == kHighsInf then
        if math_abs(v1) == kHighsInf then
            rel_diff = 0
        else
            rel_diff = kHighsInf
        end
    else
        if math_abs(v1) == kHighsInf then
            rel_diff = kHighsInf
        else
            rel_diff = math_abs(v1 - v0) / stdmax(1.0, math_abs(den))
        end
    end
    return rel_diff
end

function HighsMipSolverData:updatePrimalDualIntegral(from_lower_bound, to_lower_bound, from_upper_bound,
                                                     to_upper_bound, check_bound_change, check_prev_data)
    if check_bound_change == nil then check_bound_change = true end
    if check_prev_data == nil then check_prev_data = true end
    -- Parameters to updatePrimalDualIntegral are lower and upper bounds
    -- before/after a change
    --
    -- updatePrimalDualIntegral should only be called when there is a
    -- change in one of the bounds, except when the final update is
    -- made, in which case the bounds must NOT have changed. By default,
    -- a check for some bound change is made, unless check_bound_change
    -- is false, in which case there is a check for unchanged bounds.
    --
    local pdi = self.primal_dual_integral
    -- HighsPrimaDualIntegral struct contains the following data
    --
    -- * value: Current value of the P-D integral
    --
    -- * prev_lb: Value of lb that was computed from to_lower_bound in
    --   the previous call. Used as a check that the value of lb
    --   computed from from_lower_bound in this call is equal - to
    --   within bound_change_tolerance. If not true, then a change in lb
    --   has been missed. Only for checking/debugging
    --
    -- * prev_ub: Ditto for upper_bound. Only for checking/debugging
    --
    -- * prev_gap: Ditto for gap. Only for checking/debugging
    --
    -- * prev_time: Used to determine the time spent at the previous gap

    local from_gap, from_lb, from_ub = self:limitsToGap(from_lower_bound, from_upper_bound)
    local to_gap, to_lb, to_ub = self:limitsToGap(to_lower_bound, to_upper_bound)

    local lb_difference = possInfRelDiff(from_lb, to_lb, to_lb)
    local ub_difference = possInfRelDiff(from_ub, to_ub, to_ub)
    local bound_change_tolerance = 0
    local bound_change = lb_difference > bound_change_tolerance or ub_difference > bound_change_tolerance
    local _ = bound_change -- (checked by asserts, according to check_bound_change)

    if pdi.value <= -kHighsInf then
        -- First call, so zero the P-D integral and no housekeeping to
        -- test
        pdi.value = 0
        pdi.prev_gap = 1.0
    elseif check_prev_data then
        -- updatePrimalDualIntegral has been called previously, so can
        -- test housekeeping, except after restart
        --
        -- (the housekeeping tests, that the previous saved lower/upper bounds and gap are very
        -- close to the "from" lower/upper bounds and corresponding gap, are asserts)
    end
    -- Update the P-D integral using the gap capped at 1, so an infinite
    -- gap (no incumbent, no lower bound, or gap bigger than 1)
    -- contributes 1
    local time = timerRead(self.mipsolver.timer_)
    local time_diff = time - pdi.prev_time
    pdi.value = pdi.value + time_diff * stdmin(pdi.prev_gap, 1.0)
    pdi.prev_time = time
    pdi.prev_lb = to_lb
    pdi.prev_ub = to_ub
    pdi.prev_gap = to_gap
end
