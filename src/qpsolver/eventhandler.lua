-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/eventhandler.hpp, HiGHS 1.16.0. MIT licence.
--
-- Eventhandler<T>: a list of functions, each called with the argument of
-- fire(args). The type parameter does not appear in Lua. eventhandler:copy()
-- is the copy constructor (the copy has the same subscribers).
local H = LibILP.highs

local vec, vecPush, vecCopy = H.vec, H.vecPush, H.vecCopy

local Eventhandler = {}
Eventhandler.__index = Eventhandler
H.Eventhandler = Eventhandler

function Eventhandler.new()
    return setmetatable({ subscribers = vec() }, Eventhandler)
end

function Eventhandler:copy()
    return setmetatable({ subscribers = vecCopy(self.subscribers) }, Eventhandler)
end

function Eventhandler:subscribe(subscriber)
    vecPush(self.subscribers, subscriber)
end

function Eventhandler:fire(args)
    local subscribers = self.subscribers
    for i = 0, subscribers.n - 1 do
        subscribers[i](args)
    end
end
