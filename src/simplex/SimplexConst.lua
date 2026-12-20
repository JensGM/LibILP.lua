-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/SimplexConst.h, HiGHS 1.16.0. MIT licence.
--
-- Constants for HiGHS simplex solvers.
--
-- The enumerators of an `enum class` are fields of a table named as the enum
-- (H.SimplexAlgorithm.kDual). The enumerators of a plain enum, which the C++
-- writes bare (kSimplexStrategyDual, kSolvePhase1, kRebuildReasonNo), are
-- both: H.kSimplexStrategyDual and H.SimplexStrategy.kSimplexStrategyDual.
local H = LibILP.highs

-- Declares a plain enum: its enumerators are also fields of H.
local function enum(name, values)
    H[name] = values
    for key, value in pairs(values) do H[key] = value end
end

H.SimplexAlgorithm = { kNone = 0, kPrimal = 1, kDual = 2 }

enum("SimplexStrategy", {
    kSimplexStrategyMin = 0,
    kSimplexStrategyChoose = 0,
    kSimplexStrategyDual = 1,
    kSimplexStrategyDualPlain = 1,
    kSimplexStrategyDualTasks = 2,
    kSimplexStrategyDualMulti = 3,
    kSimplexStrategyPrimal = 4,
    kSimplexStrategyMax = 4,
    kSimplexStrategyNum = 5,
})

enum("SimplexUnscaledSolutionStrategy", {
    kSimplexUnscaledSolutionStrategyMin = 0,
    kSimplexUnscaledSolutionStrategyNone = 0,
    kSimplexUnscaledSolutionStrategyRefine = 1,
    kSimplexUnscaledSolutionStrategyDirect = 2,
    kSimplexUnscaledSolutionStrategyMax = 2,
    kSimplexUnscaledSolutionStrategyNum = 3,
})

enum("SimplexSolvePhase", {
    kSolvePhaseMin = -3,
    kSolvePhaseError = -3,
    kSolvePhaseExit = -2,
    kSolvePhaseUnknown = -1,
    kSolvePhaseOptimal = 0,
    kSolvePhase1 = 1,
    kSolvePhase2 = 2,
    kSolvePhasePrimalInfeasibleCleanup = 3,
    kSolvePhaseOptimalCleanup = 4,
    kSolvePhaseTabooBasis = 5,
    kSolvePhaseMax = 5,
})

enum("SimplexCrashStrategy", {
    kSimplexCrashStrategyMin = 0,
    kSimplexCrashStrategyOff = 0,
    kSimplexCrashStrategyLtssfK = 1,
    kSimplexCrashStrategyLtssf = 1,
    kSimplexCrashStrategyBixby = 2,
    kSimplexCrashStrategyLtssfPri = 3,
    kSimplexCrashStrategyLtsfK = 4,
    kSimplexCrashStrategyLtsfPri = 5,
    kSimplexCrashStrategyLtsf = 6,
    kSimplexCrashStrategyBixbyNoNonzeroColCosts = 7,
    kSimplexCrashStrategyBasic = 8,
    kSimplexCrashStrategyTestSing = 9,
    kSimplexCrashStrategyMax = 9,
})

enum("SimplexEdgeWeightStrategy", {
    kSimplexEdgeWeightStrategyMin = -1,
    kSimplexEdgeWeightStrategyChoose = -1,
    kSimplexEdgeWeightStrategyDantzig = 0,
    kSimplexEdgeWeightStrategyDevex = 1,
    kSimplexEdgeWeightStrategySteepestEdge = 2,
    kSimplexEdgeWeightStrategyMax = 2,
})

enum("SimplexPriceStrategy", {
    kSimplexPriceStrategyMin = 0,
    kSimplexPriceStrategyCol = 0,
    kSimplexPriceStrategyRow = 1,
    kSimplexPriceStrategyRowSwitch = 2,
    kSimplexPriceStrategyRowSwitchColSwitch = 3,
    kSimplexPriceStrategyMax = 3,
})

enum("SimplexPivotalRowRefinementStrategy", {
    kSimplexInfeasibilityProofRefinementMin = 0,
    kSimplexInfeasibilityProofRefinementNo = 0,
    kSimplexInfeasibilityProofRefinementUnscaledLp = 1,
    kSimplexInfeasibilityProofRefinementAlsoScaledLp = 2,
    kSimplexInfeasibilityProofRefinementMax = 2,
})

enum("SimplexPrimalCorrectionStrategy", {
    kSimplexPrimalCorrectionStrategyNone = 0,
    kSimplexPrimalCorrectionStrategyInRebuild = 1,
    kSimplexPrimalCorrectionStrategyAlways = 2,
    --  kSimplexPrimalCorrectionStrategyRefined
})

-- Not an enum class since rebuild_reason is used in so many places
enum("RebuildReason", {
    kRebuildReasonCleanup = -1,
    kRebuildReasonNo = 0,
    kRebuildReasonUpdateLimitReached = 1,
    kRebuildReasonSyntheticClockSaysInvert = 2,
    kRebuildReasonPossiblyOptimal = 3,
    kRebuildReasonPossiblyPhase1Feasible = 4,
    kRebuildReasonPossiblyPrimalUnbounded = 5,
    kRebuildReasonPossiblyDualUnbounded = 6,
    kRebuildReasonPossiblySingularBasis = 7,
    kRebuildReasonPrimalInfeasibleInPrimalSimplex = 8,
    kRebuildReasonChooseColumnFail = 9,
    kRebuildReasonForceRefactor = 10,
    kRebuildReasonExcessivePrimalValue = 11,
    kRebuildReasonCount = 12,
})

enum("SimplexNlaOperation", {
    kSimplexNlaNull = -1,
    kSimplexNlaBtranFull = 0,
    kSimplexNlaPriceFull = 1,
    kSimplexNlaBtranBasicFeasibilityChange = 2,
    kSimplexNlaPriceBasicFeasibilityChange = 3,
    kSimplexNlaBtranEp = 4,
    kSimplexNlaPriceAp = 5,
    kSimplexNlaFtran = 6,
    kSimplexNlaFtranBfrt = 7,
    kSimplexNlaFtranDse = 8,
    kSimplexNlaBtranPse = 9,
    kNumSimplexNlaOperation = 10,
})

H.EdgeWeightMode = { kDantzig = 0, kDevex = 1, kSteepestEdge = 2, kCount = 3 }

H.kDualTasksMinConcurrency = 3
H.kDualMultiMinConcurrency = 1 -- 2;

-- Simplex nonbasicFlag status for columns and rows. Don't use enum
-- class since they are used as HighsInt to replace conditional
-- statements by multiplication
H.kNonbasicFlagTrue = 1 -- Nonbasic
H.kNonbasicFlagFalse = 0 -- Basic
H.kIllegalFlagValue = -99 -- Used to see whether valid flag value has been set

-- Simplex nonbasicMove status for columns and rows. Don't use enum
-- class since they are used in conditional statements
H.kNonbasicMoveUp = 1 -- Free to move (only) up
H.kNonbasicMoveDn = -1 -- Free to move (only) down
H.kNonbasicMoveZe = 0 -- Fixed or free to move up and down
H.kIllegalMoveValue = -99 -- Used to see whether valid move value has been set

-- Threshold for accepting updated DSE weight
H.kAcceptDseWeightThreshold = 0.25

H.kMinDualSteepestEdgeWeight = 1e-4

H.kNoRowSought = -2
H.kNoRowChosen = -1

H.kNoRayIndex = -1
H.kNoRaySign = 0

-- Switch to use code to check that, unless the basis supplied by the
-- MIP solver was alien, the simplex solver starts from dual
-- feasibility.
H.kDebugMipNodeDualFeasible = false

H.LpAction = {
    kScale = 0,
    kNewCosts = 1,
    kNewBounds = 2,
    kNewBasis = 3,
    kNewCols = 4,
    kNewRows = 5,
    kDelCols = 6,
    kDelNonbasicCols = 7,
    kDelRows = 8,
    kDelRowsBasisOk = 9,
    kScaledCol = 10,
    kScaledRow = 11,
    kBacktracking = 12,
}

H.BadBasisChangeReason = { kAll = 0, kSingular = 1, kCycling = 2, kFailedInfeasibilityProof = 3 }

H.kAllowedNumBadDevexWeight = 3
H.kBadDevexWeightFactor = 3

--
-- Relation between HiGHS basis and Simplex basis
--
-- Data structures
-- ===============
--
-- HiGHS basis consists of vectors
--
-- * col_status[numCol]
-- * row_status[numRow]
--
-- Simplex basis consists of vectors
--
-- * nonbasicMove[numTot]
-- * basicIndex[numRow]
-- * nonbasicFlag[numTot]
--
-- where nonbasicFlag is duplicate information but is used to identify
-- whether a particular variable is basic or nonbasic.
--
-- Basic variables
-- ===============
--
-- Highs: *_status value of BASIC
--
-- <=>
--
-- Simplex: nonbasicFlag value of kNonbasicFlagFalse
--
-- Nonbasic variables
-- ==================
--
-- Relations complicated by the fact that
--
-- * HiGHS   rows have bounds [ l,  u]
-- * Simplex rows have bounds [-u, -l]
--
-- Nonbasic columns
-- ================
--
-- Highs: col_status value of LOWER - at lower bound
-- <=>
-- Simplex: nonbasicMove value of kNonbasicMoveUp - [l, Inf] column free to
-- move up and negative dual
--
-- Highs: col_status value of ZERO - at zero
-- =>
-- Simplex: nonbasicMove value of kNonbasicMoveZe - free variable treated
-- specially in simplex
--
-- Highs: col_status value of UPPER - at upper bound
-- =>
-- Simplex: Either
-- * nonbasicMove value of kNonbasicMoveDn - [-Inf, u] column free to move down
-- and positive dual
-- * nonbasicMove value of kNonbasicMoveZe - [   l, u] column ?? and free dual
--
-- Simplex: nonbasicMove value of kNonbasicMoveDn - [-Inf, u] column free to
-- move down and positive dual
-- =>
-- Highs: col_status value of UPPER - at upper bound
--
-- Simplex: nonbasicMove value of kNonbasicMoveZe - [l, u] column ?? and free
-- dual
-- =>
-- Highs: Either
-- * col_status value of UPPER - at upper bound
-- * col_status value of ZERO - at zero
--
-- Nonbasic rows
-- =============
--
