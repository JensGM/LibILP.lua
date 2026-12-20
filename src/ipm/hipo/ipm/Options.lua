-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/Options.h, HiGHS 1.16.0. MIT licence.
--
-- Hipo.Options.new(); options:copy() and options:assign(other) for the C++
-- copy (options_orig_ = options_). The enum class ParallelTechnique is
-- namespace hipo's in lp_data/HConst.h, H.hipo.ParallelTechnique in the port;
-- it is also Hipo.ParallelTechnique. parallel is indexed by its values,
-- 0 .. kCount - 1. log_options is the HighsLogOptions table (a pointer).
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local bit_band = bit.band

local ParallelTechnique = H.hipo.ParallelTechnique
Hipo.ParallelTechnique = ParallelTechnique

local ParallelType = { kOff = 0, kChoose = 1, kOn = 2 }
Hipo.ParallelType = ParallelType

local Options = {}
Options.__index = Options
Hipo.Options = Options

function Options.new()
    local parallel = {}
    for i = 0, ParallelTechnique.kCount - 1 do parallel[i] = ParallelType.kOff end
    return setmetatable({
        -- Solver options
        nla = H.kHighsChooseString,
        crossover = H.kHighsOffString,
        ordering = H.kHighsChooseString,
        factor = H.kHighsChooseString,

        -- Ipm parameters
        max_iter = Hipo.kMaxIterDefault,
        feasibility_tol = Hipo.kIpmTolDefault,
        optimality_tol = Hipo.kIpmTolDefault,
        crossover_tol = Hipo.kIpmTolDefault,
        refine_with_ipx = true,
        time_limit = -1.0,
        block_size = 0,
        random_seed = 0,
        -- (uninitialised in C++; every entry is set by chooseAllowedParallelism)
        parallel = parallel,

        -- Logging
        display = true,
        timeless_log = false,
        log_options = nil,
    }, Options)
end

function Options:assign(other)
    for key, value in pairs(other) do
        if key ~= "parallel" then self[key] = value end
    end
    local parallel = self.parallel
    for i = 0, ParallelTechnique.kCount - 1 do parallel[i] = other.parallel[i] end
    return self
end

function Options:copy() return Options.new():assign(self) end

-- static_cast<bool>(parallel[bit]): kChoose and kOn are true
function Options:getParallel(bit)
    return self.parallel[bit] ~= ParallelType.kOff
end

function Options:setParallel(bit, type)
    self.parallel[bit] = type
end

function Options:chooseParallel(bit, default_behaviour)
    local type_default = default_behaviour and ParallelType.kOn or ParallelType.kOff
    if self.parallel[bit] == ParallelType.kChoose then self:setParallel(bit, type_default) end
end

-- option & (1 << bit)
function Hipo.testParallelBit(option, bit) return bit_band(option, 2 ^ bit) ~= 0 end
