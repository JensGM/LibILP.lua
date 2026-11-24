-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/IpmData.cpp and IpmData.h, HiGHS 1.16.0. MIT licence.
--
-- structs to collect data during the ipm iterations: Hipo.IpmIterData.new(),
-- Hipo.IpmData.new() with record (a vector of IpmIterData), append() and back().
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local IpmIterData = {}
IpmIterData.__index = IpmIterData
Hipo.IpmIterData = IpmIterData

function IpmIterData.new()
    return setmetatable({
        sigma_aff = 0.0,
        sigma = 0.0,
        correctors = 0,
        num_solves = 0,
        min_theta = 0.0,
        max_theta = 0.0,
        min_prod = 0.0,
        max_prod = 0.0,
        num_small_prod = 0,
        num_large_prod = 0,
        omega = 0.0,
        factorisation_used = 0,
    }, IpmIterData)
end

local IpmData = {}
IpmData.__index = IpmData
Hipo.IpmData = IpmData

function IpmData.new() return setmetatable({ record = H.vec() }, IpmData) end

function IpmData:append() H.vecPush(self.record, IpmIterData.new()) end
function IpmData:back() return self.record[self.record.n - 1] end
