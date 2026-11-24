-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsMipSolver.cpp and HighsMipSolver.h, HiGHS 1.16.0. MIT licence.
--
-- The MIP solver: H.HighsMipSolver.new(callback, options, lp, solution [, submip [, submip_level]]).
-- Also the structs HighsTerminator and MipViolation, and the free function getGapString.
--
-- Members keep their names and meaning: callback_, options_mip_, model_, orig_model_, modelstatus_,
-- solution_, solution_objective_, bound_violation_, ..., mipdata_ (a HighsMipSolverData, made by
-- run() and runMipPresolve()), submip, submip_level, rootbasis, pscostinit, clqtableinit,
-- implicinit, termination_status_, terminator_, timer_, profiling_.
--
-- Calling conventions of this file:
--   solutionFeasible(lp, col_value, pass_row_value, violation, obj): violation (a MipViolation) and
--       obj (a HighsCDouble) are changed in place, as the references of the C++; returns feasible
--       and obj (a new HighsCDouble if obj was nil). pass_row_value may be nil.
--   violation:copy() returns bound_violation, row_violation, integrality_violation.
--   initialiseTerminator([num_instance_ [, my_instance_ [, record_]]]) or
--   initialiseTerminator(mip_solver), told apart by the type of the first argument; record_ is the
--       vector of HighsModelStatus (zero-based) that HighsModelStatus* points into.
--   runTask(f, tg, parallel_lock, force_serial [, indices]): f(i) for each index, in order (one
--       thread); tg is not used.
--   getGapString(gap_, primal_bound_, options_mip_) (H.getGapString) returns a Lua string.
--
-- Classes of other files are read from H when they are called (HighsMipSolverData, HighsMipWorker,
-- HighsCutPool, HighsConflictPool, HighsPseudocost, HighsDomain, HighsSearch, HighsLpRelaxation,
-- HighsNodeQueue, HighsTimer); one that is not there raises "not ported: <name>".
--
-- Differences from HiGHS in this file:
--   * One thread: getMaxNumWorkers() is 1 (highs::parallel::num_threads() is 1), and runTask runs
--     the tasks in order.
--   * The profiling clocks (profiling_->start/stop of the Mip clocks) and the "MIP-Timing" lines
--     are dropped (PORTING.md, "No output"); setProfiling keeps the pointer, which may be nil.
--   * timer_ is a H.HighsTimer if that class exists, otherwise nil, and then reads 0.
--   * The #ifdef HIGHS_DEBUGSOL blocks are left out (the macro is not set; HighsDebugSol is the
--     empty struct of a build without it).
--   * The improving solution file is opened with H.fopen.
--   * `goto restart` is a loop around the part of run() from the label to the end of the search.
--   * assert is dropped; highsLogDev calls are dropped, highsLogUser calls are kept.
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
local vec, vecNew, vecPush, vecPop, vecClear, vecCopy, vecResize =
    H.vec, H.vecNew, H.vecPush, H.vecPop, H.vecClear, H.vecCopy, H.vecResize
local math_abs, math_max, math_min, math_floor, math_ceil, math_ldexp =
    math.abs, math.max, math.min, math.floor, math.ceil, math.ldexp
local stdmax, stdmin = H.stdmax, H.stdmin
local setmetatable, type = setmetatable, type

-- std::numeric_limits<int64_t>::max(), used as "no limit" (a dive's node limit, the LP
-- iterations at which a worker stops): only compared with ==, ~=, <, <= and >= against counts
-- and against itself, so an infinity behaves the same (a double cannot hold 2^63 - 1), as in
-- HighsSearch.lua and HighsCliqueTable.lua
local kInt64Max = math.huge

-- A class or function of a file that may not be written yet, by its name in H
local function need(name)
    local found = H[name]
    if found == nil then H.notPorted(name) end
    return found
end

local function highsLogUser(...) return need("highsLogUser")(...) end

-- timer_.start(), stop(), read(): a timer that is not there reads 0
local function timerStart(timer, i_clock)
    if timer then timer:start(i_clock) end
end

local function timerStop(timer, i_clock)
    if timer then timer:stop(i_clock) end
end

local function timerRead(timer, i_clock)
    if timer then return timer:read(i_clock) end
    return 0
end

-- std::vector<T> to = from, where `to` is a table that others may hold
local function vecSet(to, from)
    local n = from.n
    for index = 0, n - 1 do to[index] = from[index] end
    to.n = n
end

--------------------------------------------------------------------------
-- struct HighsTerminator
--------------------------------------------------------------------------
local HighsTerminator = {}
HighsTerminator.__index = HighsTerminator
H.HighsTerminator = HighsTerminator

-- (the C++ leaves the members uninitialised)
function HighsTerminator.new()
    local self = setmetatable({ num_instance = 0, my_instance = H.kNoThreadInstance, record = nil }, HighsTerminator)
    return self
end

-- The member functions are defined in HighsMipSolverData.cpp; they are here with their struct.
function HighsTerminator:clear()
    self.num_instance = 0
    self.my_instance = H.kNoThreadInstance
    self.record = nil
end

function HighsTerminator:initialise(num_instance_, my_instance_, record_)
    self:clear()
    self.num_instance = num_instance_
    self.my_instance = my_instance_
    self.record = record_
end

function HighsTerminator:concurrency() return self.num_instance end

function HighsTerminator:terminate()
    self.record[self.my_instance] = HighsModelStatus.kHighsInterrupt
end

-- bool terminated() const is declared in HighsMipSolver.h and defined nowhere in HiGHS 1.16.0

function HighsTerminator:terminationStatus()
    for instance = 0, self.num_instance - 1 do
        if self.record[instance] ~= HighsModelStatus.kNotset then return self.record[instance] end
    end
    return HighsModelStatus.kNotset
end

function HighsTerminator:report(log_options)
    highsLogUser(log_options, HighsLogType.kInfo, "\nTerminator:        ")
    for instance = 0, self.num_instance - 1 do
        highsLogUser(log_options, HighsLogType.kInfo, " %20d", self.record[instance])
    end
    highsLogUser(log_options, HighsLogType.kInfo, "\n")
end

--------------------------------------------------------------------------
-- struct MipViolation
--------------------------------------------------------------------------
local MipViolation = {}
MipViolation.__index = MipViolation
H.MipViolation = MipViolation

-- (the C++ leaves the members uninitialised until clear())
function MipViolation.new()
    local self = setmetatable({}, MipViolation)
    self:clear()
    return self
end

function MipViolation:clear()
    self.bound_violation = 0
    self.integrality_violation = 0
    self.row_violation = 0
    self.num_bound_violations = 0
    self.num_integrality_violations = 0
    self.num_row_violations = 0
    self.col_of_max_bound_violation = -1
    self.col_of_max_integrality_violation = -1
    self.row_of_max_row_violation = -1
end

-- void copy(double& bound_violation_, double& row_violation_, double& integrality_violation_) const
function MipViolation:copy()
    return self.bound_violation, self.row_violation, self.integrality_violation
end

function MipViolation:log(log_options, objective_value, source)
    if (log_options.log_dev_level or 0) > 0 then
        -- (highsLogDev, dropped)
    else
        highsLogUser(log_options, HighsLogType.kWarning,
            "%s with objective %g has untransformed violations: " ..
            "variable bound = %.4g; constraint bound = %.4g; integrality = %.4g\n",
            source, objective_value, self.bound_violation, self.row_violation, self.integrality_violation)
    end
end

--------------------------------------------------------------------------
-- class HighsMipSolver
--------------------------------------------------------------------------
local HighsMipSolver = {}
HighsMipSolver.__index = HighsMipSolver
-- (src/Shells.lua holds a shell of this name until this file is loaded)
H.HighsMipSolver = HighsMipSolver

function HighsMipSolver.new(callback, options, lp, solution, submip, submip_level)
    if submip == nil then submip = false end
    if submip_level == nil then submip_level = 0 end
    local HighsTimer = H.HighsTimer
    local self = setmetatable({
        callback_ = callback,
        options_mip_ = options,
        model_ = lp,
        orig_model_ = lp,
        modelstatus_ = HighsModelStatus.kNotset,
        solution_ = vec(),
        solution_objective_ = kHighsInf,
        bound_violation_ = 0,
        integrality_violation_ = 0,
        row_violation_ = 0,
        -- The following are only to return data to HiGHS, and are set in
        -- HighsMipSolver::cleanupSolve
        dual_bound_ = 0,
        primal_bound_ = 0,
        gap_ = 0,
        node_count_ = 0,
        total_lp_iterations_ = 0,
        primal_dual_integral_ = 0,

        improving_solution_file_ = nil,
        saved_objective_and_solution_ = vec(),

        submip = submip,
        submip_level = submip_level,
        max_submip_level = 0,
        rootbasis = nil,
        pscostinit = nil,
        clqtableinit = nil,
        implicinit = nil,

        mipdata_ = nil,

        termination_status_ = HighsModelStatus.kNotset,
        terminator_ = HighsTerminator.new(),

        timer_ = HighsTimer and HighsTimer.new() or nil,
        profiling_ = nil,
    }, HighsMipSolver)
    if self.timer_ and self.timer_.setPrintfFlag then
        self.timer_:setPrintfFlag(options.output_flag, options.log_to_console)
    end
    self.max_submip_level = 0
    -- Initialise empty terminator
    self:initialiseTerminator()
    if solution.value_valid then
        -- (in a debug build, assessLpPrimalSolution validates the solution)
        --
        -- Original comment: "Initial solution can be infeasible, but need
        -- to set values for violation and objective"
        --
        -- The initial solution shouldn't be infeasible in the original
        -- space, since it's tested externally, but logging of
        -- infeasibility has been added to
        -- HighsMipSolverData::checkAddSolution()
        local violation = MipViolation.new()
        local quad_solution_objective_ = HighsCDouble.new(0)
        self:solutionFeasible(self.orig_model_, solution.col_value, solution.row_value, violation,
            quad_solution_objective_)
        self.bound_violation_, self.row_violation_, self.integrality_violation_ = violation:copy()
        self.solution_objective_ = quad_solution_objective_:double()
        self.solution_ = vecCopy(solution.col_value)
    end
    return self
end

function HighsMipSolver:numCol() return self.model_.num_col_ end

function HighsMipSolver:numRow() return self.model_.num_row_ end

function HighsMipSolver:numNonzero() return self.model_.a_matrix_:numNz() end

-- colCost() returns the vector (the C++ returns a pointer to its data), colCost(col) the entry;
-- the same for rowLower, rowUpper and variableType
function HighsMipSolver:colCost(col)
    if col == nil then return self.model_.col_cost_ end
    return self.model_.col_cost_[col]
end

function HighsMipSolver:rowLower(col)
    if col == nil then return self.model_.row_lower_ end
    return self.model_.row_lower_[col]
end

function HighsMipSolver:rowUpper(col)
    if col == nil then return self.model_.row_upper_ end
    return self.model_.row_upper_[col]
end

function HighsMipSolver:variableType(col)
    if col == nil then return self.model_.integrality_ end
    return self.model_.integrality_[col]
end

function HighsMipSolver:isColIntegral(col)
    return self.model_.integrality_[col] ~= HighsVarType.kContinuous
end

function HighsMipSolver:isColInteger(col)
    return self.model_.integrality_[col] == HighsVarType.kInteger
end

function HighsMipSolver:isColContinuous(col)
    return self.model_.integrality_[col] == HighsVarType.kContinuous
end

-- template <class F> void runTask(F&& f, highs::parallel::TaskGroup& tg, bool parallel_lock,
--     bool force_serial, const std::vector<HighsInt>& indices = std::vector<HighsInt>(1, 0))
function HighsMipSolver:runTask(f, tg, parallel_lock, force_serial, indices)
    if indices == nil then indices = vec(0) end
    if indices.n == 0 then return end
    self:setParallelLock(parallel_lock)
    -- (with more than one index and no force_serial, HiGHS spawns the tasks and waits for them; one
    -- thread runs them in order)
    for k = 0, indices.n - 1 do
        f(indices[k])
    end
    self:setParallelLock(false)
end

function HighsMipSolver:setModel(model)
    self.model_ = model
    self.solution_objective_ = kHighsInf
end

function HighsMipSolver:run()
    self.modelstatus_ = HighsModelStatus.kNotset
    self.max_submip_level = math_max(self.submip_level, self.max_submip_level)
    -- Start the timer local to HighsMipSolver - independent of the
    -- timer passed from Highs as a pointer that's used in
    -- HighsProfiling
    timerStart(self.timer_)
    self.improving_solution_file_ = nil
    local options_mip_ = self.options_mip_
    if not self.submip and options_mip_.mip_improving_solution_file ~= "" then
        self.improving_solution_file_ = H.fopen(options_mip_.mip_improving_solution_file, "w")
    end

    self.mipdata_ = need("HighsMipSolverData").new(self)
    local mipdata_ = self.mipdata_
    for iLp = 0, mipdata_.lps.n - 1 do
        mipdata_.lps[iLp]:setProfiling(self.profiling_)
    end
    -- (the profiling clocks kPresolveTime, kMipClockInit, ... are dropped)
    mipdata_:init()
    mipdata_:runMipPresolve(options_mip_.presolve_reduction_limit)
    if self.modelstatus_ == HighsModelStatus.kNotset then
        -- Time limit has been reached (in presolve)
        if mipdata_.presolve_status == HighsPresolveStatus.kTimeout then
            -- I think this is a legacy timeout check dataing from before there was
            -- a timeout in presolve
            --
            -- || timer_.read() >= options_mip_->time_limit
            self.modelstatus_ = HighsModelStatus.kTimeLimit
        elseif mipdata_.presolve_status == HighsPresolveStatus.kOutOfMemory or
            mipdata_.presolve_status == HighsPresolveStatus.kException or
            mipdata_.presolve_status == HighsPresolveStatus.kMatrixValueError then
            -- Handle failures in presolve
            if mipdata_.presolve_status == HighsPresolveStatus.kOutOfMemory then
                self.modelstatus_ = HighsModelStatus.kMemoryLimit
            else
                self.modelstatus_ = HighsModelStatus.kPresolveError
            end
        end
    end
    if self.modelstatus_ ~= HighsModelStatus.kNotset then
        local presolveStatus = self.modelstatus_
        if presolveStatus == HighsModelStatus.kInfeasible and self.solution_objective_ ~= kHighsInf and
            self.bound_violation_ <= options_mip_.mip_feasibility_tolerance and
            self.integrality_violation_ <= options_mip_.mip_feasibility_tolerance and
            self.row_violation_ <= options_mip_.mip_feasibility_tolerance then
            presolveStatus = HighsModelStatus.kOptimal
        end
        highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "Presolve: %s\n",
            need("utilModelStatusToString")(presolveStatus))
        if self.modelstatus_ == HighsModelStatus.kOptimal then
            -- Model has been reduced to empty in presolve, so optimality
            -- has been deduced
            mipdata_.lower_bound = 0
            mipdata_.upper_bound = 0
            local solution_objective = mipdata_:transformNewIntegerFeasibleSolution(vec())
            if solution_objective == kHighsInf then
                -- Solution is not feasible (due to an error in presolve) so
                -- don't return a model status of HighsModelStatus::kOptimal!
                self.modelstatus_ = HighsModelStatus.kSolveError
            else
                -- Set solution_objective = -kHighsInf, which ensures that the
                -- incumbent is viewed as an improving solution in
                -- saveReportMipSolution
                solution_objective = -kHighsInf
            end
            -- Pass solution_objective as new_upper_limit
            mipdata_:saveReportMipSolution(solution_objective)
        end
        self:cleanupSolve()
        return
    end

    mipdata_:runSetup()

    if mipdata_:getDomain():infeasible() then
        self:cleanupSolve()
        return
    end
    -- Initialise master worker.
    vecPush(mipdata_.workers, need("HighsMipWorker").new(self, mipdata_:getLp(), mipdata_:getDomain(),
        mipdata_:getCutPool(), mipdata_:getConflictPool(), mipdata_:getPseudoCost()))

    local master_worker = mipdata_.workers[0]

    -- HighsSearch::NodeResult::kSubOptimal, HighsLpRelaxation::Status, HighsDomain::Reason, read
    -- when they are needed
    local function kSubOptimal() return need("HighsSearch").NodeResult.kSubOptimal end
    local function LpStatus() return need("HighsLpRelaxation").Status end
    local function Reason() return need("HighsDomain").Reason end

    -- restart: (`goto restart` sets this and leaves the search loop)
    local restart = true
    while restart do
        restart = false
        if self.modelstatus_ == HighsModelStatus.kNotset then
            -- Check limits have not been reached before evaluating root node
            if mipdata_:checkLimits() then
                self:cleanupSolve()
                return
            end
            -- Possibly query existence of an external solution
            if not self.submip then
                mipdata_:queryExternalSolution(self.solution_objective_, H.kExternalMipSolutionQueryOriginAfterSetup)
            end

            -- Apply the trivial heuristics
            local returned_model_status = mipdata_:trivialHeuristics()
            if self.modelstatus_ == HighsModelStatus.kNotset and returned_model_status == HighsModelStatus.kInfeasible then
                -- trivialHeuristics can spot trivial infeasibility, so act on it
                self.modelstatus_ = returned_model_status
                self:cleanupSolve()
                return
            end
            -- Apply the feasibility jump heuristic (if enabled)
            if options_mip_.mip_heuristic_run_feasibility_jump then
                local returned_model_status = mipdata_:feasibilityJump()
                if self.modelstatus_ == HighsModelStatus.kNotset and
                    returned_model_status == HighsModelStatus.kInfeasible then
                    -- feasibilityJump can spot trivial infeasibility, so act on it
                    self.modelstatus_ = returned_model_status
                    self:cleanupSolve()
                    return
                end
            end
            -- End of pre-root-node heuristics
            mipdata_:evaluateRootNode(master_worker)
            if self:terminate() then
                self.modelstatus_ = self:terminationStatus()
                self:cleanupSolve()
                return
            end
            -- age 5 times to remove stored but never violated cuts after root
            -- separation
            mipdata_:getCutPool():performAging()
            mipdata_:getCutPool():performAging()
            mipdata_:getCutPool():performAging()
            mipdata_:getCutPool():performAging()
            mipdata_:getCutPool():performAging()
        end
        if mipdata_.nodequeue:empty() or mipdata_:checkLimits() then
            self:cleanupSolve()
            return
        end

        mipdata_:updateLowerBound(mipdata_.nodequeue:getBestLowerBound())
        mipdata_:printDisplayLine()

        local max_num_workers = self:getMaxNumWorkers()
        local num_workers = 1
        local tg = nil -- highs::parallel::TaskGroup tg (one thread: not used)

        local function destroyOldWorkers()
            if mipdata_.workers.n <= 1 then return end
            while mipdata_.domains.n > 1 do vecPop(mipdata_.domains) end
            while mipdata_.lps.n > 1 do vecPop(mipdata_.lps) end
            while mipdata_.pseudocosts.n > 1 do vecPop(mipdata_.pseudocosts) end
            while mipdata_.workers.n > 1 do vecPop(mipdata_.workers) end
            while mipdata_.cutpools.n > 1 do vecPop(mipdata_.cutpools) end
            while mipdata_.conflictpools.n > 1 do vecPop(mipdata_.conflictpools) end
        end

        local function back(v) return v[v.n - 1] end

        local function createNewWorkers(num_new_workers)
            if num_new_workers <= 0 then return end
            local HighsCutPool = need("HighsCutPool")
            local HighsConflictPool = need("HighsConflictPool")
            local HighsPseudocost = need("HighsPseudocost")
            local HighsMipWorker = need("HighsMipWorker")
            -- Remove all cuts from non-global pool for copied LP
            vecPush(mipdata_.lps, mipdata_:getLp():copy())
            -- Have to set the global sub-solver call time pointer here for
            -- new worker 0, since
            -- HighsLpRelaxation::removeWorkerSpecificRows(); solves an LP
            back(mipdata_.lps):setProfiling(self.profiling_)
            back(mipdata_.lps):removeWorkerSpecificRows()
            for i = 0, num_new_workers - 1 do
                if i ~= 0 then
                    vecPush(mipdata_.lps, back(mipdata_.lps):copy())
                    back(mipdata_.lps):setProfiling(self.profiling_)
                end
                vecPush(mipdata_.domains, mipdata_:getDomain():copy())
                vecPush(mipdata_.cutpools, HighsCutPool.new(self:numCol(), options_mip_.mip_pool_age_limit,
                    options_mip_.mip_pool_soft_limit, mipdata_.cutpools.n))
                vecPush(mipdata_.conflictpools,
                    HighsConflictPool.new(5 * options_mip_.mip_pool_age_limit, options_mip_.mip_pool_soft_limit))
                back(mipdata_.domains):addCutpool(back(mipdata_.cutpools))
                back(mipdata_.domains):addConflictPool(back(mipdata_.conflictpools))
                vecPush(mipdata_.pseudocosts, HighsPseudocost.new(self))
                vecPush(mipdata_.workers, HighsMipWorker.new(self, back(mipdata_.lps), back(mipdata_.domains),
                    back(mipdata_.cutpools), back(mipdata_.conflictpools), back(mipdata_.pseudocosts)))
                back(mipdata_.lps):setMipWorker(back(mipdata_.workers))
                back(mipdata_.lps):notifyCutPoolsLpCopied(1)
                back(mipdata_.workers).randgen:initialise(options_mip_.random_seed + mipdata_.workers.n - 1)
                mipdata_.debugSolution:registerDomain(back(mipdata_.workers).search_ptr_:getLocalDomain())
            end
        end

        -- Use case: Change pointers in master worker to local copies of global info
        local function constructAdditionalWorkerData(worker)
            local HighsCutPool = need("HighsCutPool")
            local HighsConflictPool = need("HighsConflictPool")
            local HighsPseudocost = need("HighsPseudocost")
            vecPush(mipdata_.cutpools, HighsCutPool.new(self:numCol(), options_mip_.mip_pool_age_limit,
                options_mip_.mip_pool_soft_limit, 1))
            worker:setCutPool(back(mipdata_.cutpools))
            vecPush(mipdata_.conflictpools,
                HighsConflictPool.new(5 * options_mip_.mip_pool_age_limit, options_mip_.mip_pool_soft_limit))
            worker:setConflictPool(back(mipdata_.conflictpools))
            vecPush(mipdata_.domains, mipdata_:getDomain():copy())
            worker:setGlobalDomain(back(mipdata_.domains))
            worker:getGlobalDomain():addCutpool(worker:getCutPool())
            worker:getGlobalDomain():addConflictPool(worker:getConflictPool())
            vecPush(mipdata_.pseudocosts, HighsPseudocost.new(self))
            worker:setPseudocost(back(mipdata_.pseudocosts))
            worker:getLpRelaxation():setMipWorker(worker)
            worker:resetSearch()
            worker:resetSepa()
        end

        local function syncSolutions()
            -- Note: Upper bound / limit of workers updated via addIncumbent
            for w = 0, mipdata_.workers.n - 1 do
                local worker = mipdata_.workers[w]
                local solutions_ = worker.solutions_
                for s = 0, solutions_.n - 1 do
                    local sol = solutions_[s]
                    -- std::get<0>(sol), std::get<1>(sol), std::get<2>(sol)
                    mipdata_:addIncumbent(sol[0], sol[1], sol[2])
                end
                vecClear(worker.solutions_)
            end
        end

        local function syncPools(indices)
            if not mipdata_:hasMultipleWorkers() or mipdata_:parallelLockActive() then return end
            for k = 0, indices.n - 1 do
                local i = indices[k]
                mipdata_.workers[i]:getConflictPool():syncConflictPool(mipdata_:getConflictPool())
                mipdata_.workers[i]:getCutPool():syncCutPool(self, mipdata_:getCutPool())
            end
            mipdata_:getCutPool():performAging()
            mipdata_:getConflictPool():performAging()
        end

        local function syncGlobalDomain(indices)
            if not mipdata_:hasMultipleWorkers() then return end
            for k = 0, indices.n - 1 do
                local worker = mipdata_.workers[indices[k]]
                local domchgstack = worker:getGlobalDomain():getDomainChangeStack()
                for d = 0, domchgstack.n - 1 do
                    local domchg = domchgstack[d]
                    if (domchg.boundtype == H.HighsBoundType.kLower and
                            domchg.boundval > mipdata_:getDomain().col_lower_[domchg.column]) or
                        (domchg.boundtype == H.HighsBoundType.kUpper and
                            domchg.boundval < mipdata_:getDomain().col_upper_[domchg.column]) then
                        mipdata_:getDomain():changeBound(domchg, Reason().unspecified())
                    end
                end
            end
        end

        local function doResetWorkerDomain(i)
            local worker = mipdata_.workers[i]
            local domchgstack = mipdata_:getDomain():getDomainChangeStack()
            for d = 0, domchgstack.n - 1 do
                worker:getGlobalDomain():changeBound(domchgstack[d], Reason().unspecified())
                if worker:getGlobalDomain():infeasible() then return end
            end
            worker:getGlobalDomain():setDomainChangeStack(vec())
            -- Warning: Resetting local domain cannot be done in parallel (changes
            -- propagationDomains of main pool)
            worker.search_ptr_:resetLocalDomain()
            worker:getGlobalDomain():clearChangedCols()
        end

        local function resetGlobalDomain(force, resetWorkers)
            -- if global propagation found bound changes, we update the domain
            if mipdata_:getDomain():getChangedCols().n ~= 0 or force then
                mipdata_.cliquetable:cleanupFixed(mipdata_:getDomain())
                if mipdata_:hasMultipleWorkers() and resetWorkers then
                    -- Sync worker domains here. cleanupFixed might have found extra changes
                    local indices = vecNew(num_workers, 0)
                    for k = 0, num_workers - 1 do indices[k] = k end
                    self:runTask(doResetWorkerDomain, tg, false, true, indices)
                end
                local changedCols = mipdata_:getDomain():getChangedCols()
                for k = 0, changedCols.n - 1 do
                    if k % 16 == 15 then H.tick() end -- (the port's yield point)
                    mipdata_.implications:cleanupVarbounds(changedCols[k])
                end

                mipdata_:getDomain():setDomainChangeStack(vec())
                if not mipdata_:hasMultipleWorkers() then master_worker.search_ptr_:resetLocalDomain() end
                mipdata_:getDomain():clearChangedCols()
                mipdata_:removeFixedIndices()
            end
        end

        local function syncGlobalPseudoCost()
            if not mipdata_:hasMultipleWorkers() then return end
            for w = 0, mipdata_.workers.n - 1 do
                mipdata_:getPseudoCost():flushPseudoCost(mipdata_.workers[w]:getPseudocost())
            end
        end

        local function resetWorkerPseudoCosts(indices)
            if not mipdata_:hasMultipleWorkers() then return end
            local function doResetWorkerPseudoCost(i)
                mipdata_:getPseudoCost():syncPseudoCost(mipdata_.workers[i]:getPseudocost())
            end
            self:runTask(doResetWorkerPseudoCost, tg, false, false, indices)
        end

        master_worker:resetSearch()
        master_worker:resetSepa()
        master_worker.upper_bound = mipdata_.upper_bound
        master_worker.upper_limit = mipdata_.upper_limit
        master_worker.optimality_limit = mipdata_.optimality_limit
        destroyOldWorkers()
        mipdata_.debugSolution:registerDomain(master_worker.search_ptr_:getLocalDomain())

        -- Maximum node processing budget for each worker in a batch during parallel
        local kMaxNodesPerWorker = 100
        local maxNodesPerWorkerLim = max_num_workers > 1 and kMaxNodesPerWorker or 10000
        local numStallNodes = 0
        local lastLbLeave = 0
        local numQueueLeaves = 0
        local numHugeTreeEstim = 0
        local numNodesLastCheck = mipdata_.num_nodes
        local nextCheck = mipdata_.num_nodes
        local treeweightLastCheck = 0.0
        local upperLimLastCheck = mipdata_.upper_limit
        local lowerBoundLastCheck = mipdata_.lower_bound

        -- enum class RestartVote { kNoCheck, kNoHugeTree, kHugeTree, kWouldRestart };
        local kNoCheck, kNoHugeTree, kHugeTree, kWouldRestart = 0, 1, 2, 3

        local function nodesInstalled()
            for w = 0, mipdata_.workers.n - 1 do
                if mipdata_.workers[w].search_ptr_:hasNode() then return true end
            end
            return false
        end

        local function checkRestart(worker, numWorkerVotes, currTreeWeight)
            local nNodes = worker.search_ptr_.nnodes + mipdata_.num_nodes
            if not self.submip and nNodes >= nextCheck and options_mip_.mip_allow_restart then
                local nTreeRestarts = mipdata_.numRestarts - mipdata_.numRestartsRoot
                local treeWeight = currTreeWeight + mipdata_.pruned_treeweight
                local currNodeEstim = numNodesLastCheck - mipdata_.num_nodes_before_run +
                    (nNodes - numNodesLastCheck) * (1.0 - treeWeight):double() /
                    stdmax((treeWeight - treeweightLastCheck):double(), mipdata_.epsilon)

                local doRestart = false

                local activeIntegerRatio = 1.0 - mipdata_:percentageInactiveIntegers() / 100.0
                activeIntegerRatio = activeIntegerRatio * activeIntegerRatio
                local hugeTree = false

                if not doRestart then
                    local gapReduction = 1.0
                    if worker.upper_limit ~= kHighsInf then
                        local oldGap = upperLimLastCheck - lowerBoundLastCheck
                        local newGap = worker.upper_limit - mipdata_.lower_bound
                        gapReduction = oldGap / newGap
                    end

                    -- (0 / 0 or inf / inf when both gaps are closed or both
                    -- infinite: a NaN, for which C++'s `<` is false; tested
                    -- first, as the game's Lua compares a NaN as true)
                    if not H.isnan(gapReduction) and gapReduction < 1.0 + (0.05 / activeIntegerRatio) and
                        currNodeEstim >= activeIntegerRatio * 20 * (nNodes - mipdata_.num_nodes_before_run) then
                        hugeTree = true
                    else
                        numWorkerVotes = -kHighsIInf
                    end

                    local minHugeTreeOffset = math_floor((mipdata_.num_leaves + worker.search_ptr_.nleaves -
                        mipdata_.num_leaves_before_run) / 1000)
                    local minHugeTreeEstim = H.HighsIntegers.nearestInteger(activeIntegerRatio *
                        (10 + minHugeTreeOffset) * (1.5 ^ nTreeRestarts))

                    doRestart = numHugeTreeEstim + numWorkerVotes >= minHugeTreeEstim
                end

                if doRestart then return kWouldRestart end
                if hugeTree then return kHugeTree end
                return kNoHugeTree
            end
            return kNoCheck
        end

        local function performRestart()
            highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "\nRestarting search from the root node\n")
            mipdata_:performRestart()
        end

        local function checkWorkerRestartVotes(votes)
            local numVoters = 0
            local numHugeTreeVotes = 0
            local numRestartVotes = 0
            for k = 0, votes.n - 1 do
                local vote = votes[k]
                if vote ~= kNoCheck then
                    numVoters = numVoters + 1
                    if vote == kWouldRestart then
                        numRestartVotes = numRestartVotes + 1
                    elseif vote == kHugeTree then
                        numHugeTreeVotes = numHugeTreeVotes + 1
                    end
                end
            end
            local forcedRestart = false
            if options_mip_.mip_allow_restart and numVoters >= 2 and numRestartVotes / numVoters >= 0.25 then
                forcedRestart = true
            end
            -- Force a restart if enough individual workers vote for it
            if forcedRestart then
                performRestart()
                return true
            end
            -- Using joint information after workers are synced, query a restart
            local vote = checkRestart(master_worker, math_floor((numRestartVotes + numHugeTreeVotes + 2) / 2),
                master_worker.search_ptr_.treeweight)
            if vote == kWouldRestart then
                performRestart()
                return true
            end

            -- Update the appropriate values in case of no restart
            if vote == kHugeTree then
                nextCheck = mipdata_.num_nodes + 100
                numHugeTreeEstim = numHugeTreeEstim + math_floor((numRestartVotes + numHugeTreeVotes + 2) / 2)
            elseif vote == kNoHugeTree then
                numHugeTreeEstim = 0
                treeweightLastCheck = HighsCDouble.double(mipdata_.pruned_treeweight)
                numNodesLastCheck = mipdata_.num_nodes
                upperLimLastCheck = mipdata_.upper_limit
                lowerBoundLastCheck = mipdata_.lower_bound
            end
            return false
        end

        local function getSearchIndicesWithNoNodes(indices, restarts)
            vecClear(indices)
            for k = 0, restarts.n - 1 do restarts[k] = kNoCheck end
            local num_search_workers = math_min(num_workers, mipdata_.nodequeue:numActiveNodes())

            for i = 0, num_search_workers - 1 do
                vecPush(indices, i)
                mipdata_.workers[i]:setAllowHeuristics(true)
            end
        end

        local function prepareNodes(indices)
            local numNodesPerWorker = (indices.n > 1 and mipdata_.nodequeue:numActiveNodes() >= 2 * indices.n) and 2
                or 1
            for j = 0, numNodesPerWorker - 1 do
                for k = 0, indices.n - 1 do
                    local i = indices[k]
                    if (indices.n == 1 and numQueueLeaves - lastLbLeave >= 10) or
                        (indices.n > 1 and i == 0 and j == 0) then
                        vecPush(mipdata_.workers[i].preparedNodes, mipdata_.nodequeue:popBestBoundNode())
                        lastLbLeave = numQueueLeaves
                    else
                        local bestBoundNodeStackSize = mipdata_.nodequeue:getBestBoundDomchgStackSize()
                        local bestBoundNodeLb = mipdata_.nodequeue:getBestLowerBound()
                        vecPush(mipdata_.workers[i].preparedNodes, mipdata_.nodequeue:popBestNode())
                        local nextNode = back(mipdata_.workers[i].preparedNodes)
                        if nextNode.lower_bound == bestBoundNodeLb and nextNode.domchgstack.n == bestBoundNodeStackSize then
                            lastLbLeave = numQueueLeaves
                        end
                    end
                    numQueueLeaves = numQueueLeaves + 1
                end
            end
        end

        local function evaluateNode(i)
            local worker = mipdata_.workers[i]
            if worker.search_ptr_:evaluateNode() == kSubOptimal() then
                worker.search_ptr_:stashCurrentNode()
                return true
            end
            return false
        end

        local function assignEarlyTermination(worker)
            if worker:getGlobalDomain():infeasible() or mipdata_.lower_bound > worker:getOptimalityLimit() then
                mipdata_:updateWorkerEarlyTermination(worker)
            end
        end

        -- bool pruneNode(const HighsInt i, bool& infeasible): returns pruned, infeasible
        local function pruneNode(i, infeasible)
            local pruned = false
            local search = mipdata_.workers[i].search_ptr_
            if search:currentNodePruned() then
                search:backtrack()
                mipdata_.workers[i]:getGlobalDomain():propagate()
                pruned = true
                -- ++getLocalNodes(); ++getLocalLeaves(): the references are to nnodes and nleaves
                search.nnodes = search.nnodes + 1
                search.nleaves = search.nleaves + 1
                if mipdata_.workers[i]:getGlobalDomain():infeasible() then
                    assignEarlyTermination(mipdata_.workers[i])
                    infeasible = true
                end
            end
            return pruned, infeasible
        end

        -- void separateAndStoreBasis(const HighsInt i, bool& infeasible): returns infeasible
        local function separateAndStoreBasis(i, infeasible)
            local worker = mipdata_.workers[i]
            if options_mip_.mip_allow_cut_separation_at_nodes then
                worker.sepa_ptr_:separate(worker.search_ptr_:getLocalDomain())
            else
                worker:getCutPool():performAging()
            end

            if worker:getGlobalDomain():infeasible() then
                worker.search_ptr_:cutoffNode()
                worker.search_ptr_:stashOpenNodes()
                assignEarlyTermination(worker)
                infeasible = true
                return infeasible
            end

            if worker:getLpRelaxation():getStatus() ~= LpStatus().kError and
                worker:getLpRelaxation():getStatus() ~= LpStatus().kNotSet then
                worker:getLpRelaxation():storeBasis()
            end

            -- std::shared_ptr<const HighsBasis>: the basis or nil
            local basis = worker:getLpRelaxation():getStoredBasis()
            if not basis or not need("isBasisConsistent")(worker:getLpRelaxation():getLp(), basis) then
                local b = mipdata_.firstrootbasis:copy()
                vecResize(b.row_status, worker:getLpRelaxation():numRows(), HighsBasisStatus.kBasic)
                basis = b
                worker:getLpRelaxation():setStoredBasis(basis)
            end
            return infeasible
        end

        local function backtrackPlunge(i)
            local worker = mipdata_.workers[i]
            local backtrack_plunge = worker.search_ptr_:backtrackPlunge()

            if not backtrack_plunge then return true end

            if worker:getConflictPool():getNumConflicts() > options_mip_.mip_pool_soft_limit then
                worker:getConflictPool():performAging()
            end
            return false
        end

        -- bool runHeuristics(const HighsInt i, bool& infeasible): returns the result, infeasible
        local function runHeuristics(i, infeasible)
            local worker = mipdata_.workers[i]
            local evaluate_node_result = worker.search_ptr_:evaluateNode()

            if evaluate_node_result == kSubOptimal() then return true, infeasible end

            if worker.search_ptr_:currentNodePruned() then
                -- ++getLocalLeaves()
                worker.search_ptr_.nleaves = worker.search_ptr_.nleaves + 1
                return false, infeasible
            end

            if mipdata_.incumbent.n == 0 then
                mipdata_.heuristics:randomizedRounding(worker,
                    worker:getLpRelaxation():getLpSolver():getSolution().col_value)
            end
            if mipdata_.incumbent.n == 0 then
                if options_mip_.mip_heuristic_run_rens then
                    mipdata_.heuristics:RENS(worker, worker:getLpRelaxation():getLpSolver():getSolution().col_value)
                end
            else
                if options_mip_.mip_heuristic_run_rins then
                    mipdata_.heuristics:RINS(worker, worker:getLpRelaxation():getLpSolver():getSolution().col_value)
                end
            end

            if worker:getGlobalDomain():infeasible() then infeasible = true end
            return false, infeasible
        end

        local function dive(i, nodeLim)
            local worker = mipdata_.workers[i]
            local diveNodeLim = nodeLim == kHighsIInf and kInt64Max or worker.search_ptr_.nnodes + nodeLim
            if not worker.search_ptr_:currentNodePruned() then
                local search_dive_result = worker.search_ptr_:dive(diveNodeLim)
                if search_dive_result == kSubOptimal() then return true end
                -- getLocalLeaves()++
                worker.search_ptr_.nleaves = worker.search_ptr_.nleaves + 1
            end
            return nodeLim ~= kHighsIInf and worker.search_ptr_.nnodes >= diveNodeLim
        end

        local function processNodes(indices, restarts, stallNodes, skip_separation, nodeLim, plungeLimit, avgiter)
            local function processWorkerNodes(i)
                local worker = mipdata_.workers[i]
                local search = worker.search_ptr_
                worker.prepNodeIdx = 0
                local total_nodes_explored = 0
                local considerHeuristics = true
                local stop = false
                while worker.prepNodeIdx ~= worker.preparedNodes.n do
                    local nodes_explored = 0
                    local lastLocalNodeCount = search:getLocalNodes()
                    search:installNode(worker.preparedNodes[worker.prepNodeIdx])
                    worker.prepNodeIdx = worker.prepNodeIdx + 1
                    if search:getCurrentEstimate() >= worker.upper_limit then
                        stallNodes[i] = stallNodes[i] + 1
                    end
                    local leave = false -- break out of the loop over the prepared nodes
                    local nextNode = false -- continue with the next prepared node
                    if not skip_separation then
                        evaluateNode(i)
                        assignEarlyTermination(worker)
                        local pruned
                        pruned, stop = pruneNode(i, stop)
                        if pruned then
                            total_nodes_explored = total_nodes_explored + 1
                            if worker.early_termination then stop = true end
                            if stop or total_nodes_explored >= nodeLim then
                                leave = true
                            else
                                nextNode = true
                            end
                        elseif stop or search:checkLimits() then
                            stop = true
                            leave = true
                        else
                            if not mipdata_:parallelLockActive() then mipdata_:printDisplayLine() end
                            stop = separateAndStoreBasis(i, stop)
                            if stop then leave = true end
                        end
                    end
                    if leave then break end
                    if not nextNode then
                        worker:getConflictPool():performAging()
                        -- HighsInt iterlimit = 10 * std::max(avgiter, mipdata_->avgrootlpiters);
                        local iterlimit = math_floor(10 * stdmax(avgiter, mipdata_.avgrootlpiters))
                        iterlimit = math_max(10000, iterlimit, math_floor((3 * mipdata_.firstrootlpiters) / 2))
                        worker:getLpRelaxation():setIterationLimit(iterlimit)
                        while true do
                            if considerHeuristics and (skip_separation or nodeLim == maxNodesPerWorkerLim) and
                                worker:getAllowHeuristics() and mipdata_:moreHeuristicsAllowed() then
                                local result
                                result, stop = runHeuristics(i, stop)
                                if result then break end
                                if stop then break end
                            end
                            considerHeuristics = false
                            if worker:getGlobalDomain():infeasible() then
                                stop = true
                                break
                            end
                            if dive(i, nodeLim) then break end
                            if search:checkLimits(search:getLocalNodes()) then
                                stop = true
                                break
                            end

                            nodes_explored = nodes_explored + search:getLocalNodes() - lastLocalNodeCount
                            lastLocalNodeCount = search:getLocalNodes()
                            if nodes_explored >= plungeLimit then break end
                            if backtrackPlunge(i) then break end
                            if not mipdata_:parallelLockActive() then
                                search:flushStatistics(self)
                                mipdata_:printDisplayLine()
                                lastLocalNodeCount = 0
                            end
                        end
                        nodes_explored = nodes_explored + search:getLocalNodes() - lastLocalNodeCount
                        lastLocalNodeCount = search:getLocalNodes()
                        total_nodes_explored = total_nodes_explored + nodes_explored
                        assignEarlyTermination(worker)
                        if worker.early_termination then stop = true end
                        search:stashOpenNodes()
                        if total_nodes_explored >= nodeLim or stop then break end
                    end
                end
                if search:hasNode() then search:stashOpenNodes() end
                for j = worker.prepNodeIdx, worker.preparedNodes.n - 1 do
                    vecPush(worker.processedNodes, { first = worker.preparedNodes[j], second = search.countTreeWeight })
                end
                vecClear(worker.preparedNodes)
                worker.prepNodeIdx = 0
                if nodeLim == maxNodesPerWorkerLim then
                    -- Need to spoof tree weight
                    local currTreeWeight = HighsCDouble.new(search.treeweight)
                    for k = 0, worker.processedNodes.n - 1 do
                        local node_treeweight_pair = worker.processedNodes[k]
                        if node_treeweight_pair.second and
                            node_treeweight_pair.first.lower_bound > worker.optimality_limit then
                            currTreeWeight:add(math_ldexp(1.0, 1 - node_treeweight_pair.first.depth))
                        end
                    end
                    restarts[i] = checkRestart(worker, 1, currTreeWeight)
                end
            end
            self:runTask(processWorkerNodes, tg, true, false, indices)
        end

        local function syncSepaStats(worker)
            local cliquetable = mipdata_.cliquetable
            -- getNumNeighbourhoodQueries() += ...: the reference is to numNeighbourhoodQueries
            cliquetable.numNeighbourhoodQueries = cliquetable.numNeighbourhoodQueries +
                worker:getNumNeighbourhoodQueries()
            mipdata_.sepa_lp_iterations = mipdata_.sepa_lp_iterations + worker:getSepaLpIterations()
            mipdata_.total_lp_iterations = mipdata_.total_lp_iterations + worker:getSepaLpIterations()
            worker:resetSepaStats()
        end

        -- Main solve loop
        local search_indices = vec(0)
        local workerRestartVotes = vecNew(self:getMaxNumWorkers(), kNoCheck)
        local stallNodesPerWorker = vecNew(self:getMaxNumWorkers(), 0)
        local root_node = true -- Don't separate the root node again
        local nodeLim = max_num_workers > 1 and 1 or maxNodesPerWorkerLim -- ramp-up
        while not mipdata_.nodequeue:empty() do
            -- Possibly query existence of an external solution
            if not self.submip then
                mipdata_:queryExternalSolution(self.solution_objective_, H.kExternalMipSolutionQueryOriginBeforeDive)
            end

            -- Update global pseudo-cost with worker information
            syncGlobalPseudoCost()

            -- Get new candidate worker search indices
            getSearchIndicesWithNoNodes(search_indices, workerRestartVotes)

            -- Only update worker's pseudo-costs that have been assigned a node
            resetWorkerPseudoCosts(search_indices)

            -- Assign nodes to workers
            local limit_reached = false
            if root_node then
                vecPush(master_worker.preparedNodes, mipdata_.nodequeue:popBestBoundNode())
            else
                prepareNodes(search_indices)
            end

            if nodeLim ~= maxNodesPerWorkerLim then
                if num_workers >= max_num_workers then nodeLim = math_max(20, 2 * nodeLim) end
                if nodeLim >= maxNodesPerWorkerLim then nodeLim = maxNodesPerWorkerLim end
            end

            -- Process nodes (separation / heuristics / dives)
            processNodes(search_indices, workerRestartVotes, stallNodesPerWorker, root_node, nodeLim, 100,
                mipdata_:getLp():getAvgSolveIters())

            root_node = false

            -- Check if one worker sent an early global termination signal
            local early_termination_lp_iterations = mipdata_.worker_lp_iterations_stop
            local early_terminated_worker = -1
            if early_termination_lp_iterations ~= kInt64Max then
                for k = 0, search_indices.n - 1 do
                    local i = search_indices[k]
                    if mipdata_.workers[i].early_termination and
                        mipdata_.workers[i].search_ptr_.lpiterations == early_termination_lp_iterations then
                        early_terminated_worker = i
                        break
                    end
                end
                if early_terminated_worker == -1 then
                    mipdata_.worker_lp_iterations_stop = kInt64Max
                    for k = 0, search_indices.n - 1 do
                        mipdata_.workers[search_indices[k]].early_termination = false
                    end
                else
                    -- Clear all buffered solve information from workers that are not
                    -- the earliest to terminate
                    for k = 0, search_indices.n - 1 do
                        local i = search_indices[k]
                        if i ~= early_terminated_worker then
                            local worker = mipdata_.workers[i]
                            vecClear(worker.processedNodes)
                            worker.search_ptr_:resetStatistics()
                            worker:resetHeurStats()
                            worker:resetSepaStats()
                            vecClear(worker.solutions_)
                        end
                    end
                    vecClear(search_indices)
                    vecPush(search_indices, early_terminated_worker)
                end
            end

            -- Sync statistics, check infeasibility, and flush nodes from worker queues
            local infeasible = false
            for k = 0, search_indices.n - 1 do
                local worker = mipdata_.workers[search_indices[k]]
                if worker:getGlobalDomain():infeasible() then infeasible = true end
                for p = 0, worker.processedNodes.n - 1 do
                    if p % 16 == 15 then H.tick() end -- (the port's yield point)
                    local node_treeweight_pair = worker.processedNodes[p]
                    local node = node_treeweight_pair.first
                    local tmpTreeWeight = mipdata_.nodequeue:emplaceNode(node.domchgstack, node.branchings,
                        node.lower_bound, node.estimate, node.depth)
                    if node_treeweight_pair.second then worker.search_ptr_.treeweight:add(tmpTreeWeight) end
                end
                vecClear(worker.processedNodes)
                worker.search_ptr_:flushStatistics(self)
                syncSepaStats(worker)
                mipdata_.heuristics:flushStatistics(self, worker)
            end

            if infeasible then
                mipdata_.nodequeue:clear()
                mipdata_.pruned_treeweight:set(1.0)
                mipdata_:updateLowerBound(stdmin(kHighsInf, mipdata_.upper_bound))
                break
            end

            syncSolutions()

            if early_terminated_worker == -1 then
                mipdata_:updateLowerBound(stdmin(mipdata_.upper_bound, mipdata_.nodequeue:getBestLowerBound()))
            end

            limit_reached = mipdata_:checkLimits()
            if limit_reached or early_terminated_worker ~= -1 then
                mipdata_:printDisplayLine()
                break
            end

            for k = 0, search_indices.n - 1 do
                local i = search_indices[k]
                if stallNodesPerWorker[i] == 0 then
                    numStallNodes = 0
                else
                    numStallNodes = numStallNodes + stallNodesPerWorker[i]
                end
                stallNodesPerWorker[i] = 0
                if options_mip_.mip_max_stall_nodes ~= kHighsIInf and
                    numStallNodes >= math_max(1, options_mip_.mip_max_stall_nodes) then
                    limit_reached = true
                    self.modelstatus_ = HighsModelStatus.kSolutionLimit
                    break
                end
            end
            if limit_reached then break end

            -- Sync global information
            syncPools(search_indices)
            syncGlobalDomain(search_indices)
            mipdata_:getDomain():propagate()

            mipdata_.pruned_treeweight:add(mipdata_.nodequeue:pruneInfeasibleNodes(mipdata_:getDomain(),
                mipdata_.feastol))

            if mipdata_:getDomain():infeasible() then
                mipdata_.nodequeue:clear()
                mipdata_.pruned_treeweight:set(1.0)
                mipdata_:updateLowerBound(stdmin(kHighsInf, mipdata_.upper_bound))
                mipdata_:printDisplayLine()
                break
            end

            mipdata_:updateLowerBound(stdmin(mipdata_.upper_bound, mipdata_.nodequeue:getBestLowerBound()))
            mipdata_:printDisplayLine()

            if mipdata_.nodequeue:empty() then break end

            -- Reset global domain and sync worker's global domains.
            local spawn_more_workers = num_workers < max_num_workers and mipdata_.nodequeue:numNodes() > num_workers
            resetGlobalDomain(spawn_more_workers, mipdata_:hasMultipleWorkers())

            for w = 0, mipdata_.workers.n - 1 do
                if mipdata_.workers[w]:getGlobalDomain():infeasible() then
                    infeasible = true
                    break
                end
            end
            if infeasible then
                mipdata_.nodequeue:clear()
                mipdata_.pruned_treeweight:set(1.0)
                mipdata_:updateLowerBound(stdmin(kHighsInf, mipdata_.upper_bound))
                mipdata_:printDisplayLine()
                break
            end

            if nodeLim == maxNodesPerWorkerLim and checkWorkerRestartVotes(workerRestartVotes) then
                -- goto restart
                restart = true
                break
            end

            if spawn_more_workers then
                local new_max_num_workers = math_min(mipdata_.nodequeue:numNodes(), max_num_workers)
                mipdata_:getPseudoCost():removeChanged()
                if num_workers == 1 then constructAdditionalWorkerData(master_worker) end
                createNewWorkers(new_max_num_workers - num_workers)
                num_workers = new_max_num_workers
            end
        end
        local _ = nodesInstalled -- (only used in an assert)
    end
    -- (the lambdas are local to one pass of the loop above; syncSolutions is repeated here)
    for w = 0, mipdata_.workers.n - 1 do
        local worker = mipdata_.workers[w]
        local solutions_ = worker.solutions_
        for s = 0, solutions_.n - 1 do
            local sol = solutions_[s]
            mipdata_:addIncumbent(sol[0], sol[1], sol[2])
        end
        vecClear(worker.solutions_)
    end

    self:cleanupSolve()
end

function HighsMipSolver:cleanupSolve()
    local mipdata_ = self.mipdata_
    local options_mip_ = self.options_mip_
    if mipdata_:terminatorActive() then
        if mipdata_:terminatorTerminated() then
            -- Indicate that this instance has been interrupted
            self.modelstatus_ = HighsModelStatus.kHighsInterrupt
        elseif not self.submip then
            -- When sub-MIPs call cleanupSolve(), they generally don't have
            -- a termination criterion for the whole MIP solver
            --
            -- Possibly allow sub-MIPs to terminate if the time limit is
            -- reached
            --
            -- No other instance has terminated, so terminate
            mipdata_:terminatorTerminate()
        end
    end

    -- Force a final logging line
    mipdata_:printDisplayLine(H.kSolutionSourceCleanup)
    -- (the solve clock is stopped here)
    -- Need to complete the calculation of P-D integral, checking for NO
    -- gap change
    mipdata_:updatePrimalDualIntegral(mipdata_.lower_bound, mipdata_.lower_bound, mipdata_.upper_bound,
        mipdata_.upper_bound, false)

    local havesolution = self.solution_objective_ ~= kHighsInf
    local feasible
    if havesolution then
        feasible = self.bound_violation_ <= options_mip_.mip_feasibility_tolerance and
            self.integrality_violation_ <= options_mip_.mip_feasibility_tolerance and
            self.row_violation_ <= options_mip_.mip_feasibility_tolerance
        if feasible and mipdata_.upper_bound == kHighsInf then
            mipdata_:checkAddSolution()
            if self.modelstatus_ == HighsModelStatus.kInfeasible and mipdata_.upper_bound ~= kHighsInf then
                mipdata_.lower_bound = mipdata_.upper_bound
            end
        end
    else
        feasible = false
    end

    self.dual_bound_ = mipdata_.lower_bound
    if mipdata_.objectiveFunction:isIntegral() then
        local rounded_lower_bound = math_ceil(mipdata_.lower_bound * mipdata_.objectiveFunction:integralScale() -
            mipdata_.feastol) / mipdata_.objectiveFunction:integralScale()
        self.dual_bound_ = stdmax(self.dual_bound_, rounded_lower_bound)
    end
    self.dual_bound_ = self.dual_bound_ + self.model_.offset_
    self.primal_bound_ = mipdata_.upper_bound + self.model_.offset_
    self.node_count_ = mipdata_.num_nodes
    self.total_lp_iterations_ = mipdata_.total_lp_iterations
    self.dual_bound_ = stdmin(self.dual_bound_, self.primal_bound_)
    self.primal_dual_integral_ = mipdata_.primal_dual_integral.value

    -- adjust objective sense in case of maximization problem
    if self.orig_model_.sense_ == ObjSense.kMaximize then
        self.dual_bound_ = -self.dual_bound_
        self.primal_bound_ = -self.primal_bound_
    end

    if self.modelstatus_ == HighsModelStatus.kNotset or self.modelstatus_ == HighsModelStatus.kInfeasible then
        if feasible and havesolution then
            self.modelstatus_ = HighsModelStatus.kOptimal
        else
            self.modelstatus_ = HighsModelStatus.kInfeasible
        end
    end

    timerStop(self.timer_)

    self.gap_ = math_abs(self.primal_bound_ - self.dual_bound_)
    if self.primal_bound_ == 0.0 then
        self.gap_ = self.dual_bound_ == 0.0 and 0.0 or kHighsInf
    elseif self.primal_bound_ ~= kHighsInf then
        self.gap_ = math_abs(self.primal_bound_ - self.dual_bound_) / math_abs(self.primal_bound_)
    else
        self.gap_ = kHighsInf
    end

    if options_mip_.output_flag then
        -- solutionstatus is only used in solvingReport, but depends on
        -- values of havesolution and feasible that are local to
        -- HighsMipSolver::cleanupSolve
        local solutionstatus = havesolution and (feasible and "feasible" or "infeasible") or "-"
        self:solvingReport(solutionstatus)
    end

    if self.improving_solution_file_ ~= nil then self.improving_solution_file_:close() end
end

function HighsMipSolver:solvingReport(solutionstatus)
    local options_mip_ = self.options_mip_
    local mipdata_ = self.mipdata_
    local gapString = H.getGapString(self.gap_, self.primal_bound_, options_mip_)

    local timeless_log = options_mip_.timeless_log
    highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "\nSolving report\n")
    if #self.orig_model_.model_name_ > 0 then
        highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "  Model             %s\n",
            self.orig_model_.model_name_)
    end
    highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "  Status            %s\n",
        need("utilModelStatusToString")(self.modelstatus_))
    if self.modelstatus_ ~= HighsModelStatus.kSolveError and self.modelstatus_ ~= HighsModelStatus.kMemoryLimit and
        self.modelstatus_ ~= HighsModelStatus.kPresolveError then
        highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
            "  Primal bound      %.12g\n" .. "  Dual bound        %.12g\n" .. "  Gap               %s\n",
            self.primal_bound_, self.dual_bound_, gapString)
        if not timeless_log then
            highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "  P-D integral      %.2f\n",
                mipdata_.primal_dual_integral.value)
        end
    end
    highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "  Solution status   %s\n", solutionstatus)
    if solutionstatus ~= "-" then
        highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "                    %.12g (objective)\n",
            self.solution_objective_)
        if self.bound_violation_ ~= 0 then
            highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
                "                    %.12g (variable bound violation)\n", self.bound_violation_)
        end
        if self.row_violation_ ~= 0 then
            highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
                "                    %.12g (constraint bound violation)\n", self.row_violation_)
        end
        if self.integrality_violation_ ~= 0 then
            highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
                "                    %.12g (integrality violation)\n", self.integrality_violation_)
        end
    end
    if not timeless_log then
        local total = timerRead(self.timer_)
        highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "  Timing            %.2f\n", total)
        -- (the presolve, solve and postsolve times of the profiling clocks are dropped)
    end
    highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
        "  Max sub-MIP depth %d\n" .. "  Nodes             %d\n", self.max_submip_level, mipdata_.num_nodes)
    if mipdata_.total_repair_lp ~= 0 then
        highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
            "  Repair LPs        %d (%d feasible; %d iterations)\n", mipdata_.total_repair_lp,
            mipdata_.total_repair_lp_feasible, mipdata_.total_repair_lp_iterations)
    else
        highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "  Repair LPs        0\n")
    end
    highsLogUser(options_mip_.log_options, HighsLogType.kInfo, "  LP iterations     %d\n",
        mipdata_.total_lp_iterations)
    if mipdata_.total_lp_iterations ~= 0 then
        highsLogUser(options_mip_.log_options, HighsLogType.kInfo,
            "                    %d (strong br.)\n" .. "                    %d (separation)\n" ..
            "                    %d (heuristics)\n", mipdata_.sb_lp_iterations, mipdata_.sepa_lp_iterations,
            mipdata_.heuristic_lp_iterations)
    end
end

-- Only called in Highs::runPresolve
function HighsMipSolver:runMipPresolve(presolve_reduction_limit)
    self.mipdata_ = need("HighsMipSolverData").new(self)
    self.mipdata_:init()
    self.mipdata_:runMipPresolve(presolve_reduction_limit)
end

function HighsMipSolver:getPresolvedModel() return self.mipdata_.presolvedModel end

function HighsMipSolver:getPresolveStatus() return self.mipdata_.presolve_status end

-- presolve::HighsPostsolveStack getPostsolveStack() const: returned by value, so a copy
function HighsMipSolver:getPostsolveStack()
    local postSolveStack = self.mipdata_.postSolveStack
    if postSolveStack.copy then return postSolveStack:copy() end
    return postSolveStack
end

function HighsMipSolver:callbackGetCutPool()
    local callback_ = self.callback_
    callback_:clearHighsCallbackOutput()
    local data_out = callback_.data_out

    local cut_matrix = H.HighsSparseMatrix.new()
    data_out.cutpool_num_col, data_out.cutpool_num_cut =
        self.mipdata_:getLp():getCutPool(data_out.cutpool_lower, data_out.cutpool_upper, cut_matrix)

    -- take ownership
    data_out.cutpool_start = cut_matrix.start_
    data_out.cutpool_index = cut_matrix.index_
    data_out.cutpool_value = cut_matrix.value_

    local interrupt = self.mipdata_:interruptFromCallbackWithData(H.kCallbackMipGetCutPool, self.solution_objective_,
        "MIP cut pool")
    local _ = interrupt
end

-- std::array<char, 128> getGapString(const double gap_, const double primal_bound_,
--     const HighsOptions* options_mip_): a Lua string of at most 127 characters
function H.getGapString(gap_, primal_bound_, options_mip_)
    local gapString
    if gap_ == kHighsInf then
        gapString = "inf"
    else
        local gapValString = need("highsGapToString")(gap_)
        local gapTol = options_mip_.mip_rel_gap

        if options_mip_.mip_abs_gap > options_mip_.mip_feasibility_tolerance then
            gapTol = primal_bound_ == 0.0 and kHighsInf or
                stdmax(gapTol, options_mip_.mip_abs_gap / math_abs(primal_bound_))
        end

        if gapTol == 0.0 then
            gapString = string.format("%s%%", gapValString)
        elseif gapTol ~= kHighsInf then
            local gapTolString = need("highsGapToString")(gapTol)
            gapString = string.format("%s%% (tolerance: %s%%)", gapValString, gapTolString)
        else
            gapString = string.format("%s%% (tolerance: inf)", gapValString)
        end
    end
    return string.sub(gapString, 1, 127)
end

function HighsMipSolver:solutionFeasible(lp, col_value, pass_row_value, violation, obj)
    violation:clear()
    local mip_feasibility_tolerance = self.options_mip_.mip_feasibility_tolerance

    if obj == nil then obj = HighsCDouble.new(0) end
    obj:set(lp.offset_)

    -- Update violation record: the lambdas updateViolation and updatePrimalViolation with the
    -- references (num, max_v, max_index) given by the names of the fields of violation
    local function updateViolation(v, index, num, max_v, max_index)
        if v <= 0 then return end
        if v > mip_feasibility_tolerance then violation[num] = violation[num] + 1 end
        if v > violation[max_v] then
            violation[max_v] = v
            violation[max_index] = index
        end
    end

    local function updatePrimalViolation(value, lower, upper, index, num, max_v, max_index)
        local primal_infeasibility
        if value < lower - mip_feasibility_tolerance then
            primal_infeasibility = lower - value
        elseif value > upper + mip_feasibility_tolerance then
            primal_infeasibility = value - upper
        else
            return
        end
        updateViolation(primal_infeasibility, index, num, max_v, max_index)
    end

    local function updatePrimalViolationCol(value, index)
        updatePrimalViolation(value, lp.col_lower_[index], lp.col_upper_[index], index, "num_bound_violations",
            "bound_violation", "col_of_max_bound_violation")
    end

    local function updatePrimalViolationRow(value, index)
        updatePrimalViolation(value, lp.row_lower_[index], lp.row_upper_[index], index, "num_row_violations",
            "row_violation", "row_of_max_row_violation")
    end

    local fractionality = need("fractionality")
    local term = HighsCDouble.new(0)
    -- Check column integrality and feasibility
    for i = 0, lp.num_col_ - 1 do
        local value = col_value[i]
        -- obj += static_cast<HighsCDouble>(lp->col_cost_[i]) * value;
        term:set(lp.col_cost_[i])
        term:mul(value)
        obj:add(term)
        if lp.integrality_[i] == HighsVarType.kInteger then
            updateViolation((fractionality(value)), i, "num_integrality_violations", "integrality_violation",
                "col_of_max_integrality_violation")
        end
        updatePrimalViolationCol(value, i)
    end

    -- Check row feasibility if there is a positive number of rows
    --
    -- If there are no rows and pass_row_value is nullptr, then
    -- row_value_p is also nullptr since row_value is not resized
    if lp.num_row_ > 0 then
        local row_value = vec()
        if pass_row_value then
            -- (the size is checked in a developer build)
        else
            need("calculateRowValuesQuad")(lp, col_value, row_value)
        end
        local row_value_p = pass_row_value or row_value

        for i = 0, lp.num_row_ - 1 do updatePrimalViolationRow(row_value_p[i], i) end
    end

    local feasible = violation.bound_violation <= mip_feasibility_tolerance and
        violation.integrality_violation <= mip_feasibility_tolerance and
        violation.row_violation <= mip_feasibility_tolerance
    return feasible, obj
end

function HighsMipSolver:initialiseTerminatorRecord(num_instance)
    local record = vecNew(num_instance, HighsModelStatus.kNotset)
    return record
end

-- initialiseTerminator(HighsInt num_instance_ = 0, HighsInt my_instance_ = kNoThreadInstance,
--     HighsModelStatus* record_ = nullptr) and initialiseTerminator(const HighsMipSolver& mip_solver)
function HighsMipSolver:initialiseTerminator(num_instance_, my_instance_, record_)
    if type(num_instance_) == "table" then
        local mip_solver = num_instance_
        self.terminator_:clear()
        if not mip_solver.mipdata_:terminatorActive() then return end
        self:initialiseTerminator(mip_solver.mipdata_:terminatorConcurrency(),
            mip_solver.mipdata_:terminatorMyInstance(), mip_solver.terminator_.record)
        return
    end
    if num_instance_ == nil then num_instance_ = 0 end
    if my_instance_ == nil then my_instance_ = H.kNoThreadInstance end
    self.termination_status_ = HighsModelStatus.kNotset
    self.terminator_:clear()
    self.terminator_:initialise(num_instance_, my_instance_, record_)
end

function HighsMipSolver:terminate() return self.termination_status_ ~= HighsModelStatus.kNotset end

function HighsMipSolver:terminationStatus() return self.termination_status_ end

function HighsMipSolver:setParallelLock(lock)
    local mipdata_ = self.mipdata_
    if not mipdata_:hasMultipleWorkers() then return end
    mipdata_.parallel_lock = lock
    for k = 0, mipdata_.conflictpools.n - 1 do
        mipdata_.conflictpools[k]:setAgeLock(lock)
    end
    mipdata_.cliquetable:setAllowParallel(not lock and not self.submip)
end

function HighsMipSolver:setProfiling(profiling)
    self.profiling_ = profiling
end

function HighsMipSolver:getMaxNumWorkers()
    if self.options_mip_.parallel == H.kHighsOffString or self.submip then return 1 end
    -- highs::parallel::num_threads(): the port runs on one thread
    return 1
end
