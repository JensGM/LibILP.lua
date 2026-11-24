-- From check/TestHighsParallel.cpp, HiGHS 1.16.0. MIT licence.
--
-- Not applicable (see PORTING.md, Scope): the file tests HiGHS's task scheduler
-- on OS threads (highs::parallel, work stealing, cancelling tasks, the number
-- of cores, thread affinity). The port runs on one thread; where HiGHS spawns
-- tasks, they run in order. Every case is kept by name and skipped.
--
-- In the original, "MatrixMultOmp" and "FibonacciTasksOmp" are inside #if 0,
-- and "AffinityReducedCoreCount" is there twice: once for Windows and once for
-- Linux.
dofile("tests/load.lua")()

local reason = "the task scheduler on OS threads: the port runs on one thread"

TEST_CASE("MatrixMultHighs", "[parallel]", function() SKIP(reason) end)

TEST_CASE("FibonacciTasksHighs", "[parallel]", function() SKIP(reason) end)

-- #if 0
TEST_CASE("MatrixMultOmp", "[parallel]", function() SKIP(reason) end)

TEST_CASE("FibonacciTasksOmp", "[parallel]", function() SKIP(reason) end)
-- #endif

TEST_CASE("CancelNestedTasks", "[parallel]", function() SKIP(reason) end)

TEST_CASE("AvailableCoreCount", "[parallel]", function() SKIP(reason) end)

-- #if defined(_WIN32) || defined(_WIN64)
TEST_CASE("AffinityReducedCoreCount", "[parallel]", function() SKIP(reason) end)
-- #elif defined(__linux__)
TEST_CASE("AffinityReducedCoreCount", "[parallel]", function() SKIP(reason) end)
-- #endif

TEST_CASE("ParallelSchedulerIsPerThread", "[parallel]", function() SKIP(reason) end)
