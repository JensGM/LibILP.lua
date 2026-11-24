-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/DataCollector.cpp and DataCollector.h, HiGHS 1.16.0. MIT licence.
--
-- HiGHS collects this data only when built with HIPO_COLLECT_EXPENSIVE_DATA
-- or HIPO_TIMING_LEVEL > 0, which its build does not do; the port is that
-- build: the record of iterations is kept, and every collecting and printing
-- function does nothing. There is one thread, so there is no mutex.
local H = LibILP.highs
local Hipo = H.Hipo

local vecNew, vecPush = H.vecNew, H.vecPush

-- data of one factorisation (empty without HIPO_COLLECT_EXPENSIVE_DATA)
local IterData = {}
IterData.__index = IterData
Hipo.IterData = IterData
function IterData.new() return setmetatable({}, IterData) end

local DataCollector = {}
DataCollector.__index = DataCollector
Hipo.DataCollector = DataCollector

function DataCollector.new()
    local self = setmetatable({
        times_ = vecNew(Hipo.kTimeSize, 0.0),
        blas_calls_ = vecNew(Hipo.kTimeBlasEnd - Hipo.kTimeBlasStart + 1, 0),
        iter_data_record_ = { n = 0 },
    }, DataCollector)
    return self
end

function DataCollector:append()
    -- add an empty IterData object to the record
    vecPush(self.iter_data_record_, IterData.new())
end

function DataCollector:back()
    -- access most recent record of data
    if self.iter_data_record_.n == 0 then self:append() end
    return self.iter_data_record_[self.iter_data_record_.n - 1]
end

-- Data-collecting functions: nothing is collected (see the top of the file)
function DataCollector:sumTime(i, t) end
function DataCollector:countRegPiv() end
function DataCollector:countSwap() end
function DataCollector:count2x2() end
function DataCollector:setWrongSign(p) end
function DataCollector:setMaxReg(new_reg) end
function DataCollector:setExtremeEntries(minD, maxD, minoffD, maxoffD) end
function DataCollector:setNorms(norm1, maxdiag) end

-- Printing: nothing to print in this build
function DataCollector:printTimes(logger) end
function DataCollector:printIter(logger) end
