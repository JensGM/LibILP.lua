-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/Control.cpp and Control.h, HiGHS 1.16.0. MIT licence.
--
-- Interface to Highs timer and callback: Hipo.Control.new().
-- The timer is a HighsTimer, read as timer:read(), or nil while there is none.
-- interruptCheck calls H.tick() where HiGHS checks the task executor for an
-- interrupt; a cancelled solve (H.tick() true) is a user interrupt.
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local Control = {}
Control.__index = Control
Hipo.Control = Control

function Control.new()
    return setmetatable({ callback_ = nil, timer_ = nil, options_ = nil }, Control)
end

function Control:setCallback(callback) self.callback_ = callback end
function Control:setTimer(timer) self.timer_ = timer end
function Control:setOptions(options) self.options_ = options end

function Control:callback() return self.callback_ end

function Control:elapsed() return self.timer_ and self.timer_:read() or -1.0 end

function Control:interruptCheck(ipm_iteration_count)
    if ipm_iteration_count == nil then ipm_iteration_count = -1 end
    -- HighsTaskExecutor::getThisWorkerDeque()->checkInterrupt();
    if H.tick() then return Hipo.kStatusUserInterrupt end

    local options_ = self.options_
    if options_ and options_.time_limit >= 0 and self:elapsed() > options_.time_limit then
        return Hipo.kStatusTimeLimit
    end

    local callback_ = self.callback_
    if callback_ then
        if callback_.user_callback and callback_.active[H.kCallbackIpmInterrupt] then
            callback_:clearHighsCallbackOutput()
            callback_.data_out.ipm_iteration_count = ipm_iteration_count
            if callback_:callbackAction(H.kCallbackIpmInterrupt, "IPM interrupt") then
                return Hipo.kStatusUserInterrupt
            end
        end
    end

    return 0
end
