-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/parallel/HighsParallel.h, HighsMutex.h, HighsSpinMutex.h and
-- HighsCombinable.h, HiGHS 1.16.0. MIT licence.
--
-- The parallel layer of HiGHS on the one "thread" the port has (PORTING.md,
-- Scope: where HiGHS spawns tasks, they run in order). The names are HiGHS's,
-- so that code written against them works:
--
--   highs::parallel::X           H.parallel.X  (the namespace highs is flattened)
--     num_threads()              1
--     thread_num()               0
--     available_core_count()     1
--     initialize_scheduler(n)    nothing to do
--     spawn(f), sync()           on the deque of this worker, see below
--     TaskGroup                  H.parallel.TaskGroup.new(); tg:spawn(f), tg:sync(),
--                                tg:taskWait(), tg:cancel(), tg:destroy() (~TaskGroup)
--     for_each(start, end, f, grainSize)   f(start, end) on sub-ranges, in HiGHS's order
--     mutex                      H.HighsMutex
--   HighsMutex, HighsSpinMutex   H.HighsMutex.new(), H.HighsSpinMutex.new(): lock() and
--                                try_lock() take the lock, unlock() frees it
--   HighsCombinable<T>           H.HighsCombinable.new(construct), H.makeHighsCombinable(construct):
--                                local(), clear(), combine_each(f), combine(f), destroy()
--   HighsTaskExecutor            H.HighsTaskExecutor: getThisWorkerDeque(),
--                                getNumWorkerThreads(), initialize(n), shutdown(blocking)
--
-- The order is that of HiGHS run with one thread, which is not "each task
-- when it is spawned": spawn() puts the task on the worker's deque, and it
-- runs when sync() (or taskWait()) takes it off again, the task spawned last
-- first, unless it was cancelled. So
--
--   tg:spawn(A); B(); tg:sync()       runs B, then A, as HiGHS does.
--
-- The deque holds HighsSchedulerConstants::kTaskArraySize (8192) tasks; a
-- task spawned on a full deque runs at once, as in HiGHS. There is one deque
-- (the worker deque of the main thread), shared by every TaskGroup, so nested
-- groups take their tasks off it in the order HiGHS does.
--
-- Lua has no destructor. ~TaskGroup() cancels the tasks that are still on the
-- deque and waits for them (the cancelled ones do not run): the code that
-- owns a TaskGroup calls tg:destroy() where the C++ object goes out of scope,
-- or a spawned task that nobody synced stays on the deque. ~HighsCombinable()
-- is combinable:destroy(), which clears it.
--
-- Not carried over: the work stealing, the sleeping and waking of workers and
-- the atomics of HighsTaskExecutor and HighsSplitDeque (Scope: the scheduler on
-- OS threads), and the root-task interrupt (checkInterrupt() throws only for a
-- task stolen by another worker, so on one thread it does nothing). A mutex
-- cannot be contended on one thread: lock() on a mutex that is already locked
-- is a deadlock in HiGHS and raises an error here.
local H = LibILP.highs

local setmetatable, error = setmetatable, error
local math_floor = math.floor

-- HighsSchedulerConstants::kTaskArraySize
local kTaskArraySize = 8192

--------------------------------------------------------------------------
-- The deque of the one worker (what HiGHS's HighsSplitDeque does on one
-- thread: push, pop, cancelTask, the head)
--------------------------------------------------------------------------
local HighsSplitDeque = {}
HighsSplitDeque.__index = HighsSplitDeque

local function newDeque()
    return setmetatable({
        head = 0,         -- ownerData.head
        taskArray = {},   -- the callables, at 0 .. head - 1
        cancelled = {},   -- HighsTask::cancel() sets the cancel flag
        rootTask = nil,
    }, HighsSplitDeque)
end

function HighsSplitDeque:getOwnerId() return 0 end

function HighsSplitDeque:getNumWorkers() return 1 end

function HighsSplitDeque:getCurrentHead() return self.head end

function HighsSplitDeque:checkInterrupt() end

function HighsSplitDeque:cancelTask(taskIndex)
    -- assert(taskIndex < head); assert(taskIndex >= 0)
    self.cancelled[taskIndex] = true
end

function HighsSplitDeque:setRootTask(newRoot)
    local prevRoot = self.rootTask
    self.rootTask = newRoot
    return prevRoot
end

function HighsSplitDeque:push(f)
    if self.head >= kTaskArraySize then
        -- task queue is full, execute task directly
        self.head = self.head + 1
        f()
        return
    end
    self.taskArray[self.head] = f
    self.cancelled[self.head] = false
    self.head = self.head + 1
end

-- pop() and running what it returns: the status kEmpty (nothing to do),
-- kOverflown (the task ran when it was spawned) or kWork (run it, if it is
-- not cancelled). No task is ever stolen.
function HighsSplitDeque:popAndRun()
    if self.head == 0 then return end -- kEmpty (assert(false) in HiGHS)
    if self.head > kTaskArraySize then
        -- task queue was full and the overflown tasks have
        -- been directly executed
        self.head = self.head - 1
        return
    end
    self.head = self.head - 1
    local index = self.head
    local f = self.taskArray[index]
    local cancelled = self.cancelled[index]
    self.taskArray[index] = nil
    self.cancelled[index] = nil
    -- HighsTask::run(): run task as owner, if not cancelled
    if not cancelled then f() end
end

function HighsSplitDeque:yield() end

function HighsSplitDeque:wait() end

function HighsSplitDeque:notify() end

function HighsSplitDeque:getWorkerById(id) return self end

--------------------------------------------------------------------------
-- HighsTaskExecutor: the static functions that solver code calls
--------------------------------------------------------------------------
local HighsTaskExecutor = {}
H.HighsTaskExecutor = HighsTaskExecutor

local workerDeque = newDeque()

function HighsTaskExecutor.getThisWorkerDeque() return workerDeque end

function HighsTaskExecutor.getNumWorkerThreads() return workerDeque:getNumWorkers() end

-- The executor has one worker whatever numThreads says
function HighsTaskExecutor.initialize(numThreads) end

-- can be called on main or worker threads
-- blocking ignored unless called on main thread
function HighsTaskExecutor.shutdown(blocking)
    -- (HiGHS stops the worker threads and disposes of the executor; the next
    -- use makes a new one, with an empty deque)
    workerDeque = newDeque()
end

--------------------------------------------------------------------------
-- namespace highs::parallel
--------------------------------------------------------------------------
local parallel = H.parallel or {}
H.parallel = parallel

-- Returns the number of physical cores available to this process,
-- respecting the OS affinity mask. (One, for the port.)
function parallel.available_core_count() return 1 end

function parallel.initialize_scheduler(numThreads)
    if numThreads == nil then numThreads = 0 end
    if numThreads == 0 then numThreads = parallel.available_core_count() end
    HighsTaskExecutor.initialize(numThreads)
end

function parallel.num_threads() return HighsTaskExecutor.getThisWorkerDeque():getNumWorkers() end

function parallel.thread_num() return HighsTaskExecutor.getThisWorkerDeque():getOwnerId() end

-- spawn(f) and spawn(localDeque, f)
function parallel.spawn(localDeque, f)
    if f == nil then
        f = localDeque
        localDeque = HighsTaskExecutor.getThisWorkerDeque()
    end
    localDeque:push(f)
end

-- sync() and sync(localDeque)
function parallel.sync(localDeque)
    if localDeque == nil then localDeque = HighsTaskExecutor.getThisWorkerDeque() end
    localDeque:popAndRun()
end

local TaskGroup = {}
TaskGroup.__index = TaskGroup
parallel.TaskGroup = TaskGroup

function TaskGroup.new()
    local deque = HighsTaskExecutor.getThisWorkerDeque()
    return setmetatable({ workerDeque = deque, dequeHead = deque:getCurrentHead() }, TaskGroup)
end

function TaskGroup:spawn(f) parallel.spawn(self.workerDeque, f) end

function TaskGroup:sync()
    -- assert(workerDeque->getCurrentHead() > dequeHead)
    parallel.sync(self.workerDeque)
end

function TaskGroup:taskWait()
    while self.workerDeque:getCurrentHead() > self.dequeHead do parallel.sync(self.workerDeque) end
end

function TaskGroup:cancel()
    for i = self.dequeHead, self.workerDeque:getCurrentHead() - 1 do
        -- (a task past the end of the task array ran when it was spawned)
        if i < kTaskArraySize then self.workerDeque:cancelTask(i) end
    end
end

-- ~TaskGroup()
function TaskGroup:destroy()
    self:cancel()
    -- Setting the rootTask to null ensures that taskWait does not throw
    -- exceptions, so that all tasks can be successfully completed before
    -- destroying the object.
    local prevRoot = self.workerDeque:setRootTask(nil)
    self:taskWait()
    -- Reinstate the original rootTask and potentially throw exception.
    self.workerDeque:setRootTask(prevRoot)
    self.workerDeque:checkInterrupt()
end

-- for_each(start, end, f, grainSize): f(start, end) for sub-ranges that
-- together are [start, end)
local function for_each(start, end_, f, grainSize)
    if grainSize == nil then grainSize = 1 end
    if end_ - start <= grainSize then
        f(start, end_)
    else
        local tg = TaskGroup.new()
        repeat
            local split = math_floor((start + end_) / 2) -- (start + end) >> 1
            local split_end = end_
            tg:spawn(function() for_each(split, split_end, f, grainSize) end)
            end_ = split
        until not (end_ - start > grainSize)
        f(start, end_)
        tg:taskWait()
        tg:destroy()
    end
end
parallel.for_each = for_each

--------------------------------------------------------------------------
-- HighsSpinMutex and HighsMutex
--------------------------------------------------------------------------
local HighsSpinMutex = {}
HighsSpinMutex.__index = HighsSpinMutex
H.HighsSpinMutex = HighsSpinMutex

function HighsSpinMutex.new() return setmetatable({ flag = false }, HighsSpinMutex) end

function HighsSpinMutex.yieldProcessor() end

function HighsSpinMutex:try_lock()
    local was = self.flag
    self.flag = true
    return not was
end

function HighsSpinMutex:lock()
    -- (HiGHS spins until another thread unlocks: on one thread that never happens)
    if not self:try_lock() then error("HighsSpinMutex: lock() on a locked mutex (deadlock on one thread)", 2) end
end

function HighsSpinMutex:unlock() self.flag = false end

local HighsMutex = {}
HighsMutex.__index = HighsMutex
H.HighsMutex = HighsMutex
parallel.mutex = HighsMutex

function HighsMutex.new() return setmetatable({ state = 0 }, HighsMutex) end

function HighsMutex:try_lock()
    if self.state ~= 0 then return false end
    self.state = 1
    return true
end

function HighsMutex:lock()
    -- First try to acquire the lock directly to have a fast path for
    -- uncontended access
    if self:try_lock() then return end
    -- (HiGHS then spins, yields to the scheduler and waits to be notified by
    -- the worker that holds the lock: on one thread that is a deadlock)
    error("HighsMutex: lock() on a locked mutex (deadlock on one thread)", 2)
end

function HighsMutex:unlock()
    -- (prevState is 1 on one thread: there is no next worker to notify)
    self.state = 0
end

--------------------------------------------------------------------------
-- HighsCombinable<T>: one copy of T per thread, so one copy here
--------------------------------------------------------------------------
local HighsCombinable = {}
HighsCombinable.__index = HighsCombinable
H.HighsCombinable = HighsCombinable

-- HighsCombinable() constructs T() for a thread's copy; Lua has no T(), so
-- the constructor function is needed unless local() is never called.
function HighsCombinable.new(fConstruct)
    local self = setmetatable({
        construct_ = fConstruct,
        numThreads = HighsTaskExecutor.getNumWorkerThreads(),
        threadCopies_ = {},
    }, HighsCombinable)
    for i = 0, self.numThreads - 1 do self.threadCopies_[i] = { initialized_ = false, data_ = nil } end
    return self
end

function H.makeHighsCombinable(fconstruct) return HighsCombinable.new(fconstruct) end

function HighsCombinable:clear()
    for i = 0, self.numThreads - 1 do
        local copy = self.threadCopies_[i]
        if copy.initialized_ then
            copy.initialized_ = false
            copy.data_ = nil
        end
    end
end

-- T& local(): `local` is a keyword of Lua, so the method is
-- combinable:local_() (also reachable as combinable["local"](combinable))
function HighsCombinable:local_()
    local threadId = HighsTaskExecutor.getThisWorkerDeque():getOwnerId()
    local copy = self.threadCopies_[threadId]
    if not copy.initialized_ then
        copy.initialized_ = true
        copy.data_ = self.construct_()
    end
    return copy.data_
end
HighsCombinable["local"] = HighsCombinable.local_

function HighsCombinable:combine_each(combine)
    for i = 0, self.numThreads - 1 do
        local copy = self.threadCopies_[i]
        if copy.initialized_ then combine(copy.data_) end
    end
end

-- T combined starts as T() in HiGHS; here as nil, which is what comes back
-- when no thread made a copy.
function HighsCombinable:combine(combine)
    local combined = nil
    local i = 0
    while i < self.numThreads do
        local copy = self.threadCopies_[i]
        if copy.initialized_ then
            combined = copy.data_
            break
        end
        i = i + 1
    end
    i = i + 1
    while i < self.numThreads do
        local copy = self.threadCopies_[i]
        if copy.initialized_ then
            combined = combine(combined, copy.data_)
            break
        end
        i = i + 1
    end
    return combined
end

-- ~HighsCombinable()
function HighsCombinable:destroy()
    if self.threadCopies_ then self:clear() end
end
