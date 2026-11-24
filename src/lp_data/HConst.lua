-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HConst.h, HiGHS 1.16.0. MIT licence.
--
-- Constants are fields of H (H.kHighsInf). The enumerators of an `enum class`
-- are fields of a table named as the enum (H.HighsVarType.kInteger). The
-- enumerators of a plain (unscoped) enum, which the C++ writes without the
-- enum's name (kSimplexScaleStrategyOff), are both: H.kSimplexScaleStrategyOff
-- and H.SimplexScaleStrategy.kSimplexScaleStrategyOff.
local H = LibILP.highs

-- Declares a plain enum: its enumerators are also fields of H.
local function enum(name, values)
    H[name] = values
    for key, value in pairs(values) do H[key] = value end
end

H.kHighsCopyrightStatement = "Copyright (c) 2026 under MIT licence terms"

-- std::numeric_limits<size_t>::max() is 2^64 - 1, which a double cannot hold: 2^64 stands for it
H.kHighsSize_tInf = 18446744073709551616
H.kHighsIInf = 2147483647
H.kHighsIInf32 = 2147483647
H.kHighsInf = math.huge
H.kHighsUndefined = H.kHighsInf
H.kHighsTiny = 1e-14
H.kHighsMacheps = math.ldexp(1, -52)
-- 2^52: doubles of larger magnitude cannot represent fractional parts
H.kHighsInvMacheps = 1 / H.kHighsMacheps
H.kHighsZero = 1e-50
H.kHighsOffString = "off"
H.kHighsChooseString = "choose"
H.kHighsOnString = "on"
H.kHighsSparseString = "sparse"
H.kHighsPartialString = "partial"
H.kHighsMaxStringLength = 512
H.kSimplexConcurrencyLimit = 8
H.kRunningAverageMultiplier = 0.05

H.kExcessivelySmallObjectiveCoefficient = 1e-4
H.kExcessivelyLargeObjectiveCoefficient = 1e6
H.kExcessivelySmallBoundValue = 1e-4
H.kExcessivelyLargeBoundValue = 1e6
H.kExcessivelyLargeIntegerBoundValue = 1e5

H.kNoThreadInstance = -1
H.kAllowDeveloperAssert = false
H.kExtendInvertWhenAddingRows = false

H.HighsLogType = { kInfo = 1, kDetailed = 2, kVerbose = 3, kWarning = 4, kError = 5 }

enum("SimplexScaleStrategy", {
    kSimplexScaleStrategyMin = 0,
    kSimplexScaleStrategyOff = 0,
    kSimplexScaleStrategyChoose = 1,
    kSimplexScaleStrategyEquilibration = 2,
    kSimplexScaleStrategyForcedEquilibration = 3,
    kSimplexScaleStrategyMaxValue = 4,
    kSimplexScaleStrategyMaxValue015 = 4,
    kSimplexScaleStrategyMaxValue0157 = 4,
    kSimplexScaleStrategyMax = 4,
})

enum("HighsDebugLevel", {
    kHighsDebugLevelNone = 0,
    kHighsDebugLevelCheap = 1,
    kHighsDebugLevelCostly = 2,
    kHighsDebugLevelExpensive = 3,
    kHighsDebugLevelMin = 0,
    kHighsDebugLevelMax = 3,
})

H.HighsDebugStatus = {
    kNotChecked = -1,
    kOk = 0,
    kSmallError = 1,
    kWarning = 2,
    kLargeError = 3,
    kError = 4,
    kExcessiveError = 5,
    kLogicalError = 6,
}

enum("HighsAnalysisLevel", {
    kHighsAnalysisLevelNone = 0,
    kHighsAnalysisLevelModelData = 1,
    kHighsAnalysisLevelSolverSummaryData = 2,
    kHighsAnalysisLevelSolverRuntimeData = 4,
    kHighsAnalysisLevelSolverTime = 8,
    kHighsAnalysisLevelNlaData = 16,
    kHighsAnalysisLevelNlaTime = 32,
    kHighsAnalysisLevelMipData = 64,
    kHighsAnalysisLevelMipTime = 128,
    kHighsAnalysisLevelPresolveTime = 256,
    kHighsAnalysisLevelMin = 0,
    kHighsAnalysisLevelMax = 1 + 2 + 4 + 8 + 16 + 32 + 64 + 128 + 256,
})

H.HighsVarType = {
    kContinuous = 0,
    kInteger = 1,
    kSemiContinuous = 2,
    kSemiInteger = 3,
    kImplicitInteger = 4,
}

H.HighsOptionType = { kBool = 0, kInt = 1, kDouble = 2, kString = 3 }

H.HighsInfoType = { kInt64 = -1, kInt = 1, kDouble = 2 }

H.HighsRunDataType = { kInt64 = -1, kInt = 1, kDouble = 2 }

enum("OptionOffChooseOn", {
    kHighsOptionOff = -1,
    kHighsOptionChoose = 0,
    kHighsOptionOn = 1,
})

enum("IpxDualizeStrategy", {
    kIpxDualizeStrategyOff = -1,
    kIpxDualizeStrategyChoose = 0,
    kIpxDualizeStrategyOn = 1,
    kIpxDualizeStrategyLukas = 2,
    kIpxDualizeStrategyFilippo = 3,
    kIpxDualizeStrategyMin = -1,
    kIpxDualizeStrategyMax = 3,
})

-- SCIP/HiGHS Objective sense
H.ObjSense = { kMinimize = 1, kMaximize = -1 }

H.MatrixFormat = { kColwise = 1, kRowwise = 2, kRowwisePartitioned = 3 }

H.HessianFormat = { kTriangular = 1, kSquare = 2 }

enum("SolutionStatus", {
    kSolutionStatusNone = 0,
    kSolutionStatusInfeasible = 1,
    kSolutionStatusFeasible = 2,
    kSolutionStatusMin = 0,
    kSolutionStatusMax = 2,
})

enum("BasisValidity", {
    kBasisValidityInvalid = 0,
    kBasisValidityValid = 1,
    kBasisValidityMin = 0,
    kBasisValidityMax = 1,
})

enum("CentringStatus", {
    kCentringStatusNone = 0,
    kCentringStatusFailed = 1,
    kCentringStatusSuccess = 2,
    kCentringStatusMin = 0,
    kCentringStatusMax = 2,
})

H.kHighsBasisFileV1 = "v1" -- Deprecated
H.kHighsBasisFileV2 = "v2"

enum("SolutionStyle", {
    kSolutionStyleOldRaw = -1,
    kSolutionStyleRaw = 0,
    kSolutionStylePretty = 1,
    kSolutionStyleGlpsolRaw = 2,
    kSolutionStyleGlpsolPretty = 3,
    kSolutionStyleSparse = 4,
    kSolutionStylePartial = 5,
    kSolutionStyleMin = -1,
    kSolutionStyleMax = 5,
})

enum("GlpsolCostRowLocation", {
    kGlpsolCostRowLocationLast = -2,
    kGlpsolCostRowLocationNone = -1,
    kGlpsolCostRowLocationNoneIfEmpty = 0,
    kGlpsolCostRowLocationMin = -2,
})

H.kHighsFilenameDefault = ""
H.kHighsMinimalColNamePrefix = "c"
H.kHighsMinimalrowNamePrefix = "r"
H.kHighsUniqueColNamePrefix = "c_ekk"
H.kHighsUniquerowNamePrefix = "r_ekk"

H.HighsPresolveStatus = {
    kNotPresolved = -1,
    kNotReduced = 0,
    kInfeasible = 1,
    kUnboundedOrInfeasible = 2,
    kReduced = 3,
    kReducedToEmpty = 4,
    kTimeout = 5,
    kNullError = 6, -- V2.0: Delete since it's not used!
    kOptionsError = 7, -- V2.0: Delete since it's not used!
    kNotSet = 8,
    kOutOfMemory = 9, -- V2.0: Move above kNotSet
    kException = 10, -- V2.0: Move above kNotSet
    kMatrixValueError = 11,
}

H.HighsPostsolveStatus = { -- V2.0: Delete if not used!
    kNotPresolved = -1,
    kNoPrimalSolutionError = 0,
    kSolutionRecovered = 1,
    kBasisError = 2,
}

H.HighsModelStatus = {
    -- NB Add new status values to the end so that int cast of status
    -- values is unchanged, since enums are not preserved in some
    -- interfaces
    kNotset = 0,
    kLoadError = 1, -- V2.0: Delete since it's not used!
    kModelError = 2,
    kPresolveError = 3,
    kSolveError = 4,
    kPostsolveError = 5, -- V2.0: Delete if not used! Add to documentation if used
    kModelEmpty = 6,
    kOptimal = 7,
    kInfeasible = 8,
    kUnboundedOrInfeasible = 9,
    kUnbounded = 10,
    kObjectiveBound = 11,
    kObjectiveTarget = 12,
    kTimeLimit = 13,
    kIterationLimit = 14,
    kUnknown = 15,
    kSolutionLimit = 16,
    kInterrupt = 17,
    kMemoryLimit = 18,
    kHighsInterrupt = 19,
    kMin = 0,
    kMax = 19,
}

enum("HighsCallbackType", {
    kCallbackMin = 0,
    kCallbackLogging = 0,
    kCallbackSimplexInterrupt = 1,
    kCallbackIpmInterrupt = 2,
    kCallbackMipSolution = 3,
    kCallbackMipImprovingSolution = 4,
    kCallbackMipLogging = 5,
    kCallbackMipInterrupt = 6,
    kCallbackMipGetCutPool = 7,
    kCallbackMipDefineLazyConstraints = 8,
    kCallbackMipUserSolution = 9,
    kCallbackQpFirstFeasiblePoint = 10,
    kCallbackQpInterrupt = 11,
    kCallbackMax = 11,
    kNumCallbackType = 12,
})

-- SCIP/CPLEX-like HiGHS basis status for columns and rows.
H.HighsBasisStatus = {
    kLower = 0, -- (slack) variable is at its lower bound [including fixed variables]
    kBasic = 1, -- (slack) variable is basic
    kUpper = 2, -- (slack) variable is at its upper bound
    kZero = 3, -- free variable is nonbasic and set to zero
    kNonbasic = 4, -- nonbasic with no specific bound information - useful for users and postsolve
}

-- Types of presolve modes
enum("PresolveMode", {
    kPresolveModeMin = 0,
    kPresolveModeDefault = 0,
    kPresolveModeInitialSweep = 1,
    kPresolveModeLight = 2,
    kPresolveModeFull = 3,
    kPresolveModeMax = 3,
})

-- Types of presolve rules
enum("PresolveRuleType", {
    kPresolveRuleIllegal = -1,
    kPresolveRuleMin = 0,
    kPresolveRuleEmptyRow = 0,
    kPresolveRuleSingletonRow = 1,
    kPresolveRuleRedundantRow = 2,
    kPresolveRuleEmptyCol = 3,
    kPresolveRuleFixedCol = 4,
    kPresolveRuleDominatedCol = 5,
    kPresolveRuleForcingRow = 6,
    kPresolveRuleForcingCol = 7,
    kPresolveRuleFreeColSubstitution = 8,
    kPresolveRuleDoubletonEquation = 9,
    kPresolveRuleDependentEquations = 10,
    kPresolveRuleDependentFreeCols = 11,
    kPresolveRuleAggregator = 12,
    kPresolveRuleParallelRowsAndCols = 13,
    kPresolveRuleSparsify = 14,
    kPresolveRuleProbing = 15,
    kPresolveRuleEnumeration = 16,
    kPresolveRuleDualFixing = 17,
    kPresolveRuleZeroCostSingleton = 18,
    kPresolveRuleColStuffing = 19,
    kPresolveRuleDualFixProbing = 20,
    kPresolveRuleInitialSweep = 21,
    kPresolveRuleFourierMotzkin = 22,
    kPresolveRuleWeaklyDominatedCol = 23,
    kPresolveRuleMax = 23,
    kPresolveRuleLastAllowOff = 23,
    kPresolveRuleCount = 24,
})

enum("IisStrategy", {
    kIisStrategyMin = 0,
    kIisStrategyLight = 0,
    kIisStrategyFromRay = 1,
    kIisStrategyFromLp = 2,
    kIisStrategyIrreducible = 4,
    kIisStrategyColPriority = 8,
    kIisStrategyRelaxation = 16,
    kIisStrategyDefault = 0,
    kIisStrategyMax = 1 + 2 + 4 + 8 + 16,
})

enum("IisStatus", {
    kIisStatusMin = -1,
    kIisStatusNotInConflict = -1,
    kIisStatusMaybeInConflict = 0,
    kIisStatusInConflict = 1,
    kIisStatusMax = 1,
})

enum("HessianOracleCallType", {
    kHessianOracleCallTypeMin = 0,
    kHessianOracleCallTypeEntry = 0,
    kHessianOracleCallTypeColumn = 1,
    kHessianOracleCallTypeProduct = 2,
    kHessianOracleCallTypeMax = 2,
})

enum("MipChooseSubMipRecord", {
    kMipRecord = -1,
    kChooseRecord = 0,
    kSubMipRecord = 1,
})

enum("PresolveSolvePostsolveIndex", {
    kPresolveTime = 0,
    kSolveTime = 1,
    kPostsolveTime = 2,
    kToPresolveSolvePostsolve = 3,
})

enum("SubSolverIndex", {
    kFromSubSolver = 3,
    kSubSolverMip = 3,
    kSubSolverDuSimplexBasis = 4,
    kSubSolverDuSimplexNoBasis = 5,
    kSubSolverPrSimplexBasis = 6,
    kSubSolverPrSimplexNoBasis = 7,
    kSubSolverHipo = 8,
    kSubSolverIpx = 9,
    kSubSolverHipoAc = 10,
    kSubSolverIpxAc = 11,
    kSubSolverPdlp = 12,
    kSubSolverQpAsm = 13,
    kSubSolverSubMip = 14,
    kLastSubSolver = 14,
    kToSubSolver = 15,
})

-- Minimum and default KKT tolerance
H.kMinimumKktTolerance = 1e-10
H.kDefaultKktTolerance = 1e-7
-- Minimum and default MIP tolerance
H.kMinimumMipTolerance = 1e-10
H.kDefaultMipTolerance = 1e-6
-- Minimum and default IPM optimality tolerance
H.kMinimumIpmTolerance = 1e-12
H.kDefaultIpmTolerance = 1e-1 * H.kDefaultKktTolerance

-- Default QP Hessian regularization value
H.kHessianRegularizationValue = 1e-7

-- Default and max allowed power-of-two matrix scale factor
H.kDefaultAllowedMatrixPow2Scale = 20
H.kMaxAllowedMatrixPow2Scale = 30

-- Illegal values of num/max/sum infeasibility - used to indicate that true
-- values aren't known
H.kHighsIllegalInfeasibilityMeasure = H.kHighsInf
H.kHighsIllegalInfeasibilityCount = -1

-- Illegal values of num/max/sum residual - used to indicate that true
-- values aren't known
H.kHighsIllegalResidualMeasure = H.kHighsInf
H.kHighsIllegalResidualCount = -1

-- Illegal values for HighsError - used to indicate that true
-- values aren't known
H.kHighsIllegalErrorValue = H.kHighsInf
H.kHighsIllegalErrorIndex = -1

-- Illegal values for complementarity violations used to indicate that true
-- values aren't known
H.kHighsIllegalComplementarityViolation = H.kHighsInf
H.kHighsIllegalComplementarityCount = -1

H.kHighsIllegalDoubleMeasure = -H.kHighsInf
H.kHighsIllegalIntMeasure = -1

-- Tolerance on asymmetry in square Hessians
H.kSquareHessianAsymmetryTolerance = 1e-10

-- Maximum upper bound on semi-variables
H.kMaxSemiVariableUpper = 1e5

-- Limit on primal values being realistic
H.kExcessivePrimalValue = 1e25

-- Tolerance values for highsDoubleToString
H.kModelValueToStringTolerance = 1e-15
H.kRangingValueToStringTolerance = 1e-13
H.kHighsSolutionValueToStringTolerance = 1e-13
H.kGlpsolSolutionValueToStringTolerance = 1e-12

-- Termination link in linked lists
H.kNoLink = -1

H.kPivotIllegal = -1
H.kPivotLogical = 0
H.kPivotUnit = 1
H.kPivotRowSingleton = 2
H.kPivotColSingleton = 3
H.kPivotMarkowitz = 4

-- For converting general LPs to form for PDLP
--
-- Requires non-conforming names for cuPDLP-C
enum("ConstraintType", { EQ = 0, LEQ = 1, GEQ = 2, BOUND = 3, FREE = 4 })

-- Mask for switching off PDLP features
enum("PdlpFeaturesOff", {
    kPdlpAllFeaturesOn = 0,
    kPdlpScalingOff = 1,
    kPdlpRestartOff = 2,
    kPdlpAdaptiveStepSizeOff = 4,
    kPdlpAllFeaturesOff = 1 + 2 + 4,
})

enum("PdlpScalingBit", {
    kPdlpScalingMin = 0,
    kPdlpScalingRuiz = 1,
    kPdlpScalingL2 = 2,
    kPdlpScalingPC = 4,
    kPdlpScalingMax = 1 + 2 + 4,
})

enum("PdlpStepSizeStrategy", {
    kPdlpStepSizeStrategyFixed = 0,
    kPdlpStepSizeStrategyMin = 0,
    kPdlpStepSizeStrategyAdaptive = 1,
    kPdlpStepSizeStrategyMalitskyPock = 2,
    kPdlpStepSizeStrategyPid = 3,
    kPdlpStepSizeStrategyMax = 3,
})

enum("PdlpRestartStrategy", {
    kPdlpRestartStrategyOff = 0,
    kPdlpRestartStrategyMin = 0,
    kPdlpRestartStrategyFixed = 1,
    kPdlpRestartStrategyAdaptive = 2,
    kPdlpRestartStrategyHalpern = 3,
    kPdlpRestartStrategyMax = 3,
})

-- namespace hipo { enum class ParallelTechnique }
H.hipo = H.hipo or {}
H.hipo.ParallelTechnique = {
    kMin = 0,
    kAnalyse = 0,
    kOrderNE = 1,
    kOrderAS = 2,
    kNEStruct = 3,
    kNEValues = 4,
    kTree = 5,
    kNode = 6,
    kForwardSolve = 7,
    kDiagonalSolve = 8,
    kBackwardSolve = 9,
    kCount = 10,
    kMaxSum = 1023,
}
