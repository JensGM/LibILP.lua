-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/FactorHighsSettings.h, HiGHS 1.16.0. MIT licence.
--
-- The switches: HIPO_COLLECT_EXPENSIVE_DATA is not defined and
-- HIPO_TIMING_LEVEL is 0, as in HiGHS's build, so DataCollector records
-- nothing.
local H = LibILP.highs
local Hipo = H.Hipo

Hipo.HIPO_TIMING_LEVEL = 0

Hipo.kBlockSize = 128

-- supernode amalgamation
Hipo.kStartThreshRelax = 256
Hipo.kUpperRatioRelax = 0.02
Hipo.kLowerRatioRelax = 0.01
Hipo.kMaxIterRelax = 20
Hipo.kSnSizeRelax = 16
Hipo.kSpopsWeightSn = 50.0

-- dense factorisation
Hipo.kAlphaBK = 0.01 -- (sqrt(17.0) + 1.0) / 8.0;
Hipo.kBlockGrainSize = 1
Hipo.kBlockParallelThreshold = 5

Hipo.kMinConsecutiveSums = 1

-- regularisation
Hipo.kDynamicDiagCoeff = 1e-24

-- parallel solve
Hipo.kLargeTaskRelativeThresh = 0.01
Hipo.kLargeTaskAbsoluteThres = 1e3
Hipo.kParallelDiagTargetNumTasks = 32

local Regul = {}
Regul.__index = Regul
Hipo.Regul = Regul

function Regul.new() return setmetatable({ primal = 0.0, dual = 0.0 }, Regul) end
