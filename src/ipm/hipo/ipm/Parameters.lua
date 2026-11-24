-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/Parameters.h, HiGHS 1.16.0. MIT licence.
--
-- The constants are fields of H.Hipo; struct Regularisation is
-- Hipo.Regularisation.new().
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

-- parameters for termination
Hipo.kMaxIterDefault = 200
Hipo.kIpmTolDefault = 1e-8
Hipo.kMaxBadIter = 5
Hipo.kDivergeTol = 1e3

-- parameters for correctors
Hipo.kGammaCorrector = 0.1
Hipo.kSigmaAffine = 0.01
Hipo.kMaxCorrectors = 10
Hipo.kMccIncreaseAlpha = 0.1
Hipo.kMccIncreaseMin = 0.1
Hipo.kSmallProduct = 1e-3
Hipo.kLargeProduct = 1e3

-- parameters for choice of AS or NE
Hipo.kSystemSpopsWeight = 30.0
Hipo.kSystemRatioOpsThresh = 10.0
Hipo.kSystemRatioSnThresh = 1.5
Hipo.kSystemSymbNzMult = 5.0

-- parameters for choice of parallelism
Hipo.kParallelLargeFlopsThresh = 1e7
Hipo.kParallelLargeSpeedupThresh = 1
Hipo.kParallelLargeSnThresh = 20.0
Hipo.kParallelSmallSnThresh = 5.0
Hipo.kParallelMinNumberSn = 10
Hipo.kParallelLargeStorageGB = 20.0
Hipo.kParallelMaxTreeDepth = 1000

-- parameters for choice of ordering
Hipo.kOrderingFlopsThresh = 1.2

-- parameters for choice of factorisation
Hipo.kUplookFlopsThresh = 1e6
Hipo.kUplookNzPerColLower = 10
Hipo.kUplookNzPerColUpper = 25
Hipo.kUplookSpopsRatioLower = 20
Hipo.kUplookSpopsRatioUpper = 100

-- parameters for skipping AS or NE
Hipo.kSkipSystemNzBoundsRatio = 50.0

-- parameters for iterative refinement
Hipo.kRefineMaxIter = 3
Hipo.kRefineTol = 1e-12

-- parameters for scaling
Hipo.kScalingSmallCoeff = 1e-4
Hipo.kScalingLargeCoeff = 1e4
Hipo.kScalingSmallBoundDiff = 1e-3

-- parameters for free variables
Hipo.kFreeVarsInitialBound = 1e4
Hipo.kFreeVarsCloseRatio = 0.5

-- parameters for parallel NE
Hipo.kParallelNEStructTasks = 50 -- 32 < . <= 64
Hipo.kParallelNEValuesTasks = 100 -- 64 < . <= 128
Hipo.kParallelNEnzPerColThresh = 10
Hipo.kParallelNEnzPerRowThresh = 30
Hipo.kParallelNEsizeThresh = 1e4

-- parameters for parallel solve
Hipo.kParallelSolveMinSize = 1e4
Hipo.kParallelForwardMinSpeedup = 2
Hipo.kParallelBackwardMinSpeedup = 1.2

-- static regularisation
local Regularisation = {}
Regularisation.__index = Regularisation
Hipo.Regularisation = Regularisation

function Regularisation.new()
    return setmetatable({ primal = 1e-12, dual = 1e-10 }, Regularisation)
end

-- regul_ = Regularisation{}: the members are reset in place, since others hold the table
function Regularisation:assign(other)
    self.primal = other.primal
    self.dual = other.dual
    return self
end
