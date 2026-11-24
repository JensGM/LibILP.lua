-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsTimer.h, HiGHS 1.16.0. MIT licence.
--
-- Profiling facility for computational components in HiGHS: the run clock
-- (clock 0, "Run HiGHS") and the named clocks that clock_def adds.
--
-- The clock. The game has no os.clock: HighsTimer:getWallTime() returns
-- H.getWallTime(), a hook giving seconds, which the test support sets from
-- os.clock and the game from debugprofilestop() / 1000. The hook is read at
-- every call, so it can be set or swapped at any time. Without it the time is
-- 0 (as HiGHS with kNoClockCalls), every clock reads 0 and time_limit never
-- fires.
--
-- Calling conventions:
--   * local timer = H.HighsTimer.new(); timer:start(), timer:stop(), timer:read()
--     work on the run clock (the C++ default argument i_clock = 0);
--     timer:start(timer.solve_clock) on a named one.
--   * The members keep their names: num_clock, clock_num_call, clock_start,
--     clock_time, clock_names (vectors), presolve_clock, solve_clock,
--     postsolve_clock, printf_flag, initial_clock_start.
--   * The reports (writeAllClocks, report, reportOnTolerance) print nothing
--     (PORTING.md, "No output"); report and reportOnTolerance return what
--     HiGHS returns, whether there was something to report. The messages that
--     start, stop and read print about a clock in the wrong state are dropped;
--     so are the asserts.
--   * HighsClockScope(clocks, clock, active) is H.HighsClockScope.new(clocks,
--     clock, active): it starts the clock, and scope:close() is the destructor
--     that stops it (Lua has no destructor: the caller calls close() on every
--     way out of the scope).
--
-- Kept from HiGHS: resetHighsTimer() clears clock_num_call, clock_start and
-- clock_names but not clock_time, so after it the vector clock_time is longer
-- than the others and the new clocks read the entries that clock_def appends.
local H = LibILP.highs

local vec, vecPush, vecClear = H.vec, H.vecPush, H.vecClear
local setmetatable = setmetatable

H.check_clock = -46
H.simplex_no_basis_clock = 8
H.hipo_analytic_centre_clock = 9
H.ipx_analytic_centre_clock = 10
H.kNoClockCalls = false

local HighsTimer = {}
HighsTimer.__index = HighsTimer
H.HighsTimer = HighsTimer

function HighsTimer.new()
    local self = setmetatable({
        -- Dummy positive start time for clocks - so they can be checked as
        -- having been stopped
        initial_clock_start = 1.0,

        num_clock = 0,
        clock_num_call = vec(),
        clock_start = vec(),
        clock_time = vec(),
        clock_names = vec(),
        -- Fundamental clocks
        presolve_clock = 0,
        solve_clock = 0,
        postsolve_clock = 0,
        printf_flag = true,
    }, HighsTimer)
    self.num_clock = 0
    local i_clock = self:clock_def("Run HiGHS")
    -- assert(i_clock == 0)

    self.presolve_clock = self:clock_def("Presolve")
    self.solve_clock = self:clock_def("Solve")
    self.postsolve_clock = self:clock_def("Postsolve")
    self.printf_flag = true
    return self
end

-- Set the printf flag
function HighsTimer:setPrintfFlag(output_flag, log_to_console)
    if output_flag then
        self.printf_flag = log_to_console
    else
        self.printf_flag = false
    end
end

-- Define a clock
function HighsTimer:clock_def(name)
    local i_clock = self.num_clock
    vecPush(self.clock_num_call, 0)
    vecPush(self.clock_start, self.initial_clock_start)
    vecPush(self.clock_time, 0)
    vecPush(self.clock_names, name)
    self.num_clock = self.num_clock + 1
    return i_clock
end

-- Reset a HighsTimer instance to its state after the constructor
function HighsTimer:resetHighsTimer()
    self.num_clock = 0
    vecClear(self.clock_num_call)
    vecClear(self.clock_start)
    vecClear(self.clock_names)
    -- (clock_time is not cleared, as in HiGHS)
    local i_clock = self:clock_def("Run HiGHS")
    -- assert(i_clock == 0)
    self.presolve_clock = self:clock_def("Presolve")
    self.solve_clock = self:clock_def("Solve")
    self.postsolve_clock = self:clock_def("Postsolve")
    self.printf_flag = true
end

-- Zero the data for all clocks
function HighsTimer:zeroAllClocks()
    for i = 0, self.num_clock - 1 do
        self.clock_num_call[i] = 0
        self.clock_start[i] = self.initial_clock_start
        self.clock_time[i] = 0
    end
end

-- write all clocks (a report: prints nothing)
function HighsTimer:writeAllClocks() end

-- Start a clock
function HighsTimer:start(i_clock)
    if i_clock == nil then i_clock = 0 end
    -- (HiGHS checks that the clock has been stopped, and says so if it has
    -- not, except for the analytic centre clocks)
    -- Set the start to be the negation of the WallTick to check that
    -- the clock's been started when it's next stopped
    self.clock_start[i_clock] = -self:getWallTime()
end

-- Stop a clock
function HighsTimer:stop(i_clock)
    if i_clock == nil then i_clock = 0 end
    -- (HiGHS checks that the clock has been started, and says so if it has not)
    local wall_time = self:getWallTime()
    local callClockTimes = wall_time + self.clock_start[i_clock]
    self.clock_time[i_clock] = self.clock_time[i_clock] + callClockTimes
    self.clock_num_call[i_clock] = self.clock_num_call[i_clock] + 1
    -- Set the start to be the WallTick to check that the clock's been
    -- stopped when it's next started
    self.clock_start[i_clock] = wall_time
end

-- Read the time of a clock
function HighsTimer:read(i_clock)
    if i_clock == nil then i_clock = 0 end
    local read_time
    if self.clock_start[i_clock] < 0 then
        -- The clock's been started, so find the current time
        local wall_time = self:getWallTime()
        read_time = self.clock_time[i_clock] + wall_time + self.clock_start[i_clock]
    else
        -- The clock is currently stopped, so read the current time
        read_time = self.clock_time[i_clock]
    end
    return read_time
end

-- Return whether a clock is running
function HighsTimer:running(i_clock)
    if i_clock == nil then i_clock = 0 end
    return self.clock_start[i_clock] < 0
end

-- Return number of calls to a clock
function HighsTimer:numCall(i_clock)
    if i_clock == nil then i_clock = 0 end
    return self.clock_num_call[i_clock]
end

-- Add number of calls and time to a clock
function HighsTimer:add(i_clock, num_call, time)
    if time == nil then time = 0 end
    self.clock_num_call[i_clock] = self.clock_num_call[i_clock] + num_call
    self.clock_time[i_clock] = self.clock_time[i_clock] + time
end

-- Report timing information for the clock indices in the list
function HighsTimer:report(grep_stamp, clock_list, ideal_sum_time)
    if ideal_sum_time == nil then ideal_sum_time = 0 end
    local tolerance_percent_report = 1.0
    return self:reportOnTolerance(grep_stamp, clock_list, ideal_sum_time, tolerance_percent_report)
end

-- The checks and the decision whether there is something to report are
-- HiGHS's; the lines it would print are dropped.
function HighsTimer:reportOnTolerance(grep_stamp, clock_list, ideal_sum_time, tolerance_percent_report)
    if ideal_sum_time == nil then ideal_sum_time = 0 end
    if tolerance_percent_report == nil then tolerance_percent_report = 0 end
    local num_clock_list_entries = clock_list.n
    local current_run_highs_time = self:read()
    local non_null_report = false
    if not self.printf_flag then return non_null_report end
    -- Check validity of the clock list and check no clocks are still
    -- running, determine whether there are any times to report and
    -- determine the total clock times
    local sum_calls = 0
    local sum_clock_times = 0
    for i = 0, num_clock_list_entries - 1 do
        local iClock = clock_list[i]
        sum_calls = sum_calls + self.clock_num_call[iClock]
        sum_clock_times = sum_clock_times + self.clock_time[iClock]
    end
    if sum_calls == 0 then return non_null_report end
    if sum_clock_times < 0 then return non_null_report end

    local max_percent_sum_clock_times = 0
    for i = 0, num_clock_list_entries - 1 do
        local iClock = clock_list[i]
        local percent_sum_clock_times = 100.0 * self.clock_time[iClock] / sum_clock_times
        if percent_sum_clock_times > max_percent_sum_clock_times then
            max_percent_sum_clock_times = percent_sum_clock_times
        end
    end
    if max_percent_sum_clock_times < tolerance_percent_report then return non_null_report end

    non_null_report = true
    -- (the report of one line per clock, the sum and the total: dropped)
    local _ = current_run_highs_time
    return non_null_report
end

-- Return the current wall-clock time: the hook H.getWallTime, or 0 without it
function HighsTimer:getWallTime()
    local getWallTime = H.getWallTime
    if H.kNoClockCalls or getWallTime == nil then return 0 end
    return getWallTime()
end

-- Starts a clock and stops it when the scope is left, on every exit. The clock
-- is only used if active is true. Clocks must provide start(clock) and
-- stop(clock)
local HighsClockScope = {}
HighsClockScope.__index = HighsClockScope
H.HighsClockScope = HighsClockScope

function HighsClockScope.new(clocks, clock, active)
    if active == nil then active = true end
    local self = setmetatable({ clocks_ = clocks, clock_ = clock, active_ = active }, HighsClockScope)
    if self.active_ then self.clocks_:start(self.clock_) end
    return self
end

-- ~HighsClockScope()
function HighsClockScope:close()
    if self.active_ then self.clocks_:stop(self.clock_) end
end
