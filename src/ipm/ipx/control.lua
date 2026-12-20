-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/control.cc and control.h, HiGHS 1.16.0. MIT licence.
--
-- Class Control handles
-- (1) accessing user parameters,
-- (2) solver output,
-- (3) solver interruption.
--
-- Output is dropped in the port (PORTING.md, "No output"): hLog, hDebug and
-- hIntervalLog do nothing but what they do to the interval timer, Debug(level)
-- returns true or false instead of a stream (true if the debug level asks for
-- output), and multistream.h, the Format helpers and Textline are not ported;
-- the callers do not build the strings they would print. The log file of
-- OpenLogfile is not opened (no io in the game).
--
-- InterruptCheck also calls H.tick() (the run spread over frames): a cancelled
-- run is a user interrupt. The check of the task scheduler for an interrupt
-- (HighsTaskExecutor) is not there: the port runs on one thread.
-- Needs ipx_status, ipx_internal and timer.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable

local Control = {}
Control.__index = Control
Ipx.Control = Control

function Control.new()
    return setmetatable({
        parameters_ = Ipx.Parameters.new(),
        callback_ = nil,
        timer_ = Ipx.Timer.new(), -- total runtime
        interval_ = Ipx.Timer.new(), -- time since last interval log
    }, Control)
end

-- Returns IPX_ERROR_* if interrupt is requested, 0 otherwise.
function Control:InterruptCheck(ipm_iteration_count)
    if ipm_iteration_count == nil then ipm_iteration_count = -1 end
    -- (HighsTaskExecutor::getThisWorkerDeque()->checkInterrupt(): one thread, no scheduler)
    if H.tick() then return H.IPX_ERROR_user_interrupt end
    local parameters_ = self.parameters_
    if parameters_.time_limit >= 0.0 and parameters_.time_limit < self:Elapsed() then
        return H.IPX_ERROR_time_interrupt
    end
    -- The pointer callback_ should not be null, since that indicates
    -- that it's not been set
    local callback_ = self.callback_
    if callback_ then
        if callback_.user_callback and callback_.active[H.kCallbackIpmInterrupt] then
            callback_:clearHighsCallbackOutput()
            callback_.data_out.ipm_iteration_count = ipm_iteration_count
            if callback_:callbackAction(H.kCallbackIpmInterrupt, "IPM interrupt") then
                return H.IPX_ERROR_user_interrupt
            end
        end
    end
    return 0
end

-- (the log text is not built: output is dropped)
function Control:hLog()
    -- Reset interval-based logging since something has been logged
    self.interval_:Reset()
end

function Control:hIntervalLog()
    if self.parameters_.print_interval >= 0.0 and self.interval_:Elapsed() >= self.parameters_.print_interval then
        self.interval_:Reset()
    end
end

function Control:hDebug() end

-- true where the original returns the output stream, false for the dummy stream
function Control:Debug(level)
    if level == nil then level = 1 end
    return self.parameters_.debug >= level
end

function Control:ResetPrintInterval() self.interval_:Reset() end

-- total runtime
function Control:Elapsed() return self.timer_.offset_ + self.timer_:Elapsed() end

function Control:dualize() return self.parameters_.dualize end
function Control:scale() return self.parameters_.scale end
function Control:ipm_maxiter() return self.parameters_.ipm_maxiter end
function Control:ipm_feasibility_tol() return self.parameters_.ipm_feasibility_tol end
function Control:ipm_optimality_tol() return self.parameters_.ipm_optimality_tol end
function Control:ipm_drop_primal() return self.parameters_.ipm_drop_primal end
function Control:ipm_drop_dual() return self.parameters_.ipm_drop_dual end
function Control:kkt_tol() return self.parameters_.kkt_tol end
function Control:crash_basis() return self.parameters_.crash_basis end
function Control:dependency_tol() return self.parameters_.dependency_tol end
function Control:volume_tol() return self.parameters_.volume_tol end
function Control:rows_per_slice() return self.parameters_.rows_per_slice end
function Control:maxskip_updates() return self.parameters_.maxskip_updates end
function Control:lu_kernel() return self.parameters_.lu_kernel end
function Control:lu_pivottol() return self.parameters_.lu_pivottol end
function Control:run_crossover() return self.parameters_.run_crossover end
function Control:start_crossover_tol() return self.parameters_.start_crossover_tol end
function Control:pfeasibility_tol() return self.parameters_.pfeasibility_tol end
function Control:dfeasibility_tol() return self.parameters_.dfeasibility_tol end
function Control:switchiter() return self.parameters_.switchiter end
function Control:stop_at_switch() return self.parameters_.stop_at_switch end
function Control:update_heuristic() return self.parameters_.update_heuristic end
function Control:maxpasses() return self.parameters_.maxpasses end
function Control:reportBasisData() return self.parameters_.analyse_basis_data end
function Control:runCentring() return self.parameters_.run_centring end
function Control:maxCentringSteps() return self.parameters_.max_centring_steps end
function Control:centringRatioTolerance() return self.parameters_.centring_ratio_tolerance end
function Control:centringRatioReduction() return self.parameters_.centring_ratio_reduction end
function Control:centringAlphaScaling() return self.parameters_.centring_alpha_scaling end
function Control:badProductsTolerance() return self.parameters_.bad_products_tolerance end
function Control:timelessLog() return self.parameters_.timeless_log end
function Control:timeLimit() return self.parameters_.time_limit end
function Control:setTimerOffset(offset) self.timer_.offset_ = offset end

-- parameters() returns them; parameters(new_parameters) copies them in
function Control:parameters(new_parameters)
    if new_parameters == nil then return self.parameters_ end
    self.parameters_ = Ipx.Parameters.new(new_parameters)
    self:MakeStream()
end

function Control:callback(callback) self.callback_ = callback end

-- Opens the log file defined in parameters.logfile, if any. (Not in the port.)
function Control:OpenLogfile() self:MakeStream() end

-- Closes an opened log file, if any.
function Control:CloseLogfile() self:MakeStream() end

-- Resets the total runtime counter.
function Control:ResetTimer() self.timer_:Reset() end

-- composes output_ (there is no output)
function Control:MakeStream() end
