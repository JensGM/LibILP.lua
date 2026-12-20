-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/SimplexTimer.h, HiGHS 1.16.0. MIT licence.
--
-- Indices of the simplex clocks (the plain enum iClockSimplex:
-- H.SimplexTotalClock and H.iClockSimplex.SimplexTotalClock) and the class
-- SimplexTimer, which defines them in a HighsTimerClock
-- (lp_data/HighsAnalysis). simplex/HighsSimplexAnalysis has no clocks, so the
-- solvers do not use this class; it is here for code written from the C++.
-- The reports call HighsTimer:reportOnTolerance, which prints nothing, and
-- the line of reportChuzc4ClockList is dropped.
local H = LibILP.highs

local vec, vecResize = H.vec, H.vecResize

-- Clocks for profiling the dual simplex solver
local iClockSimplex = {}
H.iClockSimplex = iClockSimplex
local names = {
    "SimplexTotalClock",     --!< Total time for simplex
    "SimplexIzDseWtClock",       --!< Total time to initialise DSE weights
    "SimplexDualPhase1Clock",    --!< Total time for dual simplex phase 1
    "SimplexDualPhase2Clock",    --!< Total time for dual simplex phase 2
    "SimplexPrimalPhase1Clock",  --!< Total time for primal simplex phase 1
    "SimplexPrimalPhase2Clock",  --!< Total time for primal simplex phase 2
    "Group1Clock",               --!< Group for SIP

    "IterateClock",               --!< Top level timing of HDual::solvePhase1() and HDual::solvePhase2()
    "IterateDualRebuildClock",    --!< Second level timing of dual rebuild()
    "IteratePrimalRebuildClock",  --!< Second level timing of primal rebuild()
    "IterateChuzrClock",          --!< Second level timing of CHUZR
    "IterateChuzcClock",          --!< Second level timing of CHUZC
    "IterateFtranClock",          --!< Second level timing of FTRAN
    "IterateVerifyClock",         --!< Second level timing of numerical check
    "IterateDualClock",           --!< Second level timing of dual update
    "IteratePrimalClock",         --!< Second level timing of primal update
    "IterateDevexIzClock",        --!< Second level timing of initialise Devex
    "IteratePivotsClock",         --!< Second level timing of pivoting

    "initialiseSimplexLpBasisAndFactorClock",  --!< initialise Simplex LP, its basis and factor
    "ScaleClock",                              --!< Scale
    "CrashClock",                              --!< Crash
    "BasisConditionClock",                     --!< Basis condition estimation
    "matrixSetupClock",                        --!< HMatrix setup
    "setNonbasicMoveClock",                    --!< set nonbasicMove
    "allocateSimplexArraysClock",              --!< allocate simplex arrays
    "initialiseSimplexCostBoundsClock",  --!< initialise simplex cost and bounds

    "DseIzClock",        --!< DSE weight initialisation
    "InvertClock",       --!< Invert in dual rebuild()
    "PermWtClock",       --!< Permutation of SED weights each side of INVERT in dual rebuild()
    "ComputeDualClock",  --!< Computation of dual values in dual rebuild()
    "CorrectDualClock",  --!< Correction of dual values in dual rebuild()
    "CollectPrIfsClock",   --!< Identification of primal infeasibilities in dual rebuild()
    "ComputePrIfsClock",   --!< Computation of num/max/sum of primal infeasibilities
    "ComputeDuIfsClock",   --!< Computation of num/max/sum of dual infeasibilities
    "ComputePrimalClock",  --!< Computation of primal values in dual rebuild()
    "ComputeDuObjClock",  --!< Computation of dual objective value in dual rebuild()
    "ComputePrObjClock",  --!< Computation of primalal objective value in primal rebuild()
    "ReportRebuildClock",          --!< Reporting of log line in dual rebuild()
    "ChuzrDualClock",              --!< CHUZR - Dual
    "Chuzr1Clock",                 --!< CHUZR - Primal stage 1
    "Chuzr2Clock",                 --!< CHUZR - Primal stage 2
    "ChuzcPrimalClock",            --!< CHUZC - Primal
    "ChuzcHyperInitialiselClock",  --!< CHUZC - Hyper-sparse initialisation
    "ChuzcHyperBasicFeasibilityChangeClock",  --!< CHUZC - Hyper-sparse after phase 1 basic feasibility changes
    "ChuzcHyperDualClock",  --!< CHUZC - Hyper-sparse after dual update
    "ChuzcHyperClock",      --!< CHUZC - Hyper-sparse
    "Chuzc0Clock",          --!< CHUZC - Dual stage 0
    "PriceChuzc1Clock",     --!< PRICE + CHUZC - Dual stage 1: parallel
    "Chuzc1Clock",          --!< CHUZC - Dual stage 1
    "Chuzc2Clock",          --!< CHUZC - Dual stage 2
    "Chuzc3Clock",          --!< CHUZC - Dual stage 3
    "Chuzc4Clock",          --!< CHUZC - Dual stage 4

    "Chuzc4a0Clock",  --!< CHUZC - Dual stage 4a0
    "Chuzc4a1Clock",  --!< CHUZC - Dual stage 4a1
    "Chuzc4bClock",   --!< CHUZC - Dual stage 4b
    "Chuzc4cClock",   --!< CHUZC - Dual stage 4c
    "Chuzc4dClock",   --!< CHUZC - Dual stage 4d
    "Chuzc4eClock",   --!< CHUZC - Dual stage 4e

    "Chuzc5Clock",   --!< CHUZC - Dual stage 5
    "DevexWtClock",  --!< Calculation of Devex weight of entering variable
    "BtranClock",    --!< BTRAN - row p of inverse
    "BtranBasicFeasibilityChangeClock",       --!< BTRAN - primal simplex phase 1
    "BtranFullClock",                         --!< BTRAN - full RHS
    "PriceClock",                             --!< PRICE - row p of tableau
    "PriceBasicFeasibilityChangeClock",       --!< PRICE - primal simplex phase 1
    "PriceFullClock",                         --!< PRICE - full
    "FtranClock",                             --!< FTRAN - pivotal column
    "FtranDseClock",                          --!< FTRAN for DSE weights
    "BtranPseClock",                          --!< BTRAN for PSE weights
    "FtranMixParClock",                       --!< FTRAN for PAMI - parallel
    "FtranMixFinalClock",                     --!< FTRAN for PAMI - final
    "FtranBfrtClock",                         --!< FTRAN for BFRT
    "UpdateRowClock",                         --!< Update of dual values
    "UpdateDualClock",                        --!< Update of dual values
    "UpdateDualBasicFeasibilityChangeClock",  --!< Update of dual values in primal phase 1
    "UpdatePrimalClock",                      --!< Update of primal values
    "DevexIzClock",            --!< Initialisation of new Devex framework
    "DevexUpdateWeightClock",  --!< Update Devex weights
    "DseUpdateWeightClock",    --!< Update DSE weights
    "UpdatePivotsClock",       --!< Update indices of basic and nonbasic after basis change
    "UpdateFactorClock",       --!< Update the representation of B^{-1}
    "UpdateMatrixClock",  --!< Update the row-wise copy of the constraint matrix for nonbasic columns
    "UpdateRowEpClock",   --!< Update the tableau rows in PAMI

    "SimplexNumClock",  --!< Number of simplex clocks
}
for index, name in ipairs(names) do
    iClockSimplex[name] = index - 1
    H[name] = index - 1
end
local E = iClockSimplex

local SimplexTimer = {}
SimplexTimer.__index = SimplexTimer
H.SimplexTimer = SimplexTimer

function SimplexTimer.new() return setmetatable({}, SimplexTimer) end

-- The clocks in the order in which HiGHS defines them, with their names
local clock_defs = {
    { E.SimplexTotalClock, "Simplex total" },
    { E.SimplexIzDseWtClock, "Iz DSE Wt" },
    { E.SimplexDualPhase1Clock, "Dual Phase 1" },
    { E.SimplexDualPhase2Clock, "Dual Phase 2" },
    { E.SimplexPrimalPhase1Clock, "Primal Phase 1" },
    { E.SimplexPrimalPhase2Clock, "Primal Phase 2" },
    { E.Group1Clock, "GROUP1" },
    { E.IterateClock, "ITERATE" },
    { E.IterateDualRebuildClock, "DUAL REBUILD" },
    { E.IteratePrimalRebuildClock, "PRIMAL REBUILD" },
    { E.IterateChuzrClock, "CHUZR" },
    { E.IterateChuzcClock, "CHUZC" },
    { E.IterateFtranClock, "FTRAN" },
    { E.IterateVerifyClock, "VERIFY" },
    { E.IterateDualClock, "DUAL" },
    { E.IteratePrimalClock, "PRIMAL" },
    { E.IterateDevexIzClock, "DEVEX_IZ" },
    { E.IteratePivotsClock, "PIVOTS" },
    { E.initialiseSimplexLpBasisAndFactorClock, "IZ_SIMPLEX_LP_DEF" },
    { E.allocateSimplexArraysClock, "ALLOC_SIMPLEX_ARRS" },
    { E.initialiseSimplexCostBoundsClock, "IZ_SIMPLEX_CO_BD" },
    { E.ScaleClock, "SCALE" },
    { E.CrashClock, "CRASH" },
    { E.BasisConditionClock, "BASIS_CONDITION" },
    { E.matrixSetupClock, "MATRIX_SETUP" },
    { E.setNonbasicMoveClock, "SET_NONBASICMOVE" },
    { E.DseIzClock, "DSE_IZ" },
    { E.InvertClock, "INVERT" },
    { E.PermWtClock, "PERM_WT" },
    { E.ComputeDualClock, "COMPUTE_DUAL" },
    { E.CorrectDualClock, "CORRECT_DUAL" },
    { E.ComputePrimalClock, "COMPUTE_PRIMAL" },
    { E.CollectPrIfsClock, "COLLECT_PR_IFS" },
    { E.ComputePrIfsClock, "COMPUTE_PR_IFS" },
    { E.ComputeDuIfsClock, "COMPUTE_DU_IFS" },
    { E.ComputeDuObjClock, "COMPUTE_DU_OBJ" },
    { E.ComputePrObjClock, "COMPUTE_PR_OBJ" },
    { E.ReportRebuildClock, "REPORT_REBUILD" },
    { E.ChuzrDualClock, "CHUZR_DUAL" },
    { E.Chuzr1Clock, "CHUZR1" },
    { E.Chuzr2Clock, "CHUZR2" },
    { E.ChuzcPrimalClock, "CHUZC_PRIMAL" },
    { E.ChuzcHyperInitialiselClock, "CHUZC_HYPER_IZ" },
    { E.ChuzcHyperBasicFeasibilityChangeClock, "CHUZC_HYPER_FEAS" },
    { E.ChuzcHyperDualClock, "CHUZC_HYPER_DUAL" },
    { E.ChuzcHyperClock, "CHUZC_HYPER" },
    { E.Chuzc0Clock, "CHUZC0" },
    { E.PriceChuzc1Clock, "PRICE_CHUZC1" },
    { E.Chuzc1Clock, "CHUZC1" },
    { E.Chuzc2Clock, "CHUZC2" },
    { E.Chuzc3Clock, "CHUZC3" },
    { E.Chuzc4Clock, "CHUZC4" },
    { E.Chuzc4a0Clock, "CHUZC4a0" },
    { E.Chuzc4a1Clock, "CHUZC4a1" },
    { E.Chuzc4bClock, "CHUZC4b" },
    { E.Chuzc4cClock, "CHUZC4c" },
    { E.Chuzc4dClock, "CHUZC4d" },
    { E.Chuzc4eClock, "CHUZC4e" },
    { E.Chuzc5Clock, "CHUZC5" },
    { E.DevexWtClock, "DEVEX_WT" },
    { E.BtranClock, "BTRAN" },
    { E.BtranBasicFeasibilityChangeClock, "BTRAN_FEAS" },
    { E.BtranFullClock, "BTRAN_FULL" },
    { E.PriceClock, "PRICE" },
    { E.PriceBasicFeasibilityChangeClock, "PRICE_FEAS" },
    { E.PriceFullClock, "PRICE_FULL" },
    { E.FtranClock, "FTRAN" },
    { E.FtranDseClock, "FTRAN_DSE" },
    { E.BtranPseClock, "BTRAN_PSE" },
    { E.FtranMixParClock, "FTRAN_MIX_PAR" },
    { E.FtranMixFinalClock, "FTRAN_MIX_FINAL" },
    { E.FtranBfrtClock, "FTRAN_BFRT" },
    { E.UpdateRowClock, "UPDATE_ROW" },
    { E.UpdateDualClock, "UPDATE_DUAL" },
    { E.UpdateDualBasicFeasibilityChangeClock, "UPDATE_DUAL_FEAS" },
    { E.UpdatePrimalClock, "UPDATE_PRIMAL" },
    { E.DevexIzClock, "DEVEX_IZ" },
    { E.DevexUpdateWeightClock, "UPDATE_DVX_WEIGHT" },
    { E.DseUpdateWeightClock, "UPDATE_DSE_WEIGHT" },
    { E.UpdatePivotsClock, "UPDATE_PIVOTS" },
    { E.UpdateFactorClock, "UPDATE_FACTOR" },
    { E.UpdateMatrixClock, "UPDATE_MATRIX" },
    { E.UpdateRowEpClock, "UPDATE_ROW_EP" },
}

function SimplexTimer:initialiseSimplexClocks(simplex_timer_clock)
    local timer_pointer = simplex_timer_clock.timer_pointer_
    local clock = simplex_timer_clock.clock_
    vecResize(clock, E.SimplexNumClock)
    for k = 1, #clock_defs do
        local def = clock_defs[k]
        clock[def[1]] = timer_pointer:clock_def(def[2])
    end
end

function SimplexTimer:reportSimplexClockList(grepStamp, simplex_clock_list, simplex_timer_clock,
                                             tolerance_percent_report_)
    if tolerance_percent_report_ == nil then tolerance_percent_report_ = -1 end
    local timer_pointer = simplex_timer_clock.timer_pointer_
    local clock = simplex_timer_clock.clock_
    local simplex_clock_list_size = simplex_clock_list.n
    local clockList = vec()
    vecResize(clockList, simplex_clock_list_size)
    for en = 0, simplex_clock_list_size - 1 do
        clockList[en] = clock[simplex_clock_list[en]]
    end
    local ideal_sum_time = timer_pointer.clock_time[clock[E.SimplexTotalClock]]
    local tolerance_percent_report = tolerance_percent_report_ >= 0 and tolerance_percent_report_ or 1e-8
    return timer_pointer:reportOnTolerance(grepStamp, clockList, ideal_sum_time, tolerance_percent_report)
end

function SimplexTimer:reportChuzc4ClockList(simplex_clock_list, simplex_timer_clock)
    local timer_pointer = simplex_timer_clock.timer_pointer_
    local clock = simplex_timer_clock.clock_
    local simplex_clock_list_size = simplex_clock_list.n
    local clockList = vec()
    vecResize(clockList, simplex_clock_list_size)
    for en = 0, simplex_clock_list_size - 1 do
        clockList[en] = clock[simplex_clock_list[en]]
    end
    local ideal_sum_time = timer_pointer:read(clock[E.Chuzc4Clock])
    -- (printf "reportChuzc4ClockList: ideal_sum_time = %g\n": dropped)
    timer_pointer:reportOnTolerance("CHUZC4:", clockList, ideal_sum_time, 1e-8)
end

function SimplexTimer:reportSimplexTotalClock(simplex_timer_clock)
    local simplex_clock_list = vec(E.SimplexTotalClock)
    self:reportSimplexClockList("SimplexTotal", simplex_clock_list, simplex_timer_clock)
end

function SimplexTimer:reportSimplexPhasesClock(simplex_timer_clock)
    local simplex_clock_list = vec(
        E.SimplexIzDseWtClock, E.SimplexDualPhase1Clock, E.SimplexDualPhase2Clock,
        E.SimplexPrimalPhase2Clock)
    self:reportSimplexClockList("SimplexPhases", simplex_clock_list, simplex_timer_clock)
end

function SimplexTimer:reportDualSimplexIterateClock(simplex_timer_clock)
    local simplex_clock_list = vec(E.IterateClock)
    self:reportSimplexClockList("SimplexIterate", simplex_clock_list, simplex_timer_clock)
end

function SimplexTimer:reportDualSimplexOuterClock(simplex_timer_clock)
    local simplex_clock_list = vec(
        E.IterateDualRebuildClock, E.IterateChuzrClock, E.IterateChuzcClock,
        E.IterateFtranClock, E.IterateVerifyClock, E.IterateDualClock,
        E.IteratePrimalClock, E.IterateDevexIzClock, E.IteratePivotsClock)
    self:reportSimplexClockList("SimplexOuter", simplex_clock_list, simplex_timer_clock)
end

function SimplexTimer:reportSimplexInnerClock(simplex_timer_clock, tolerance_percent_report_)
    if tolerance_percent_report_ == nil then tolerance_percent_report_ = -1 end
    local simplex_clock_list = vec(
        E.initialiseSimplexLpBasisAndFactorClock,
        E.allocateSimplexArraysClock,
        E.initialiseSimplexCostBoundsClock,
        E.setNonbasicMoveClock,
        E.DevexIzClock,
        E.DseIzClock,
        E.ComputeDualClock,
        E.CorrectDualClock,
        E.ComputePrimalClock,
        E.CollectPrIfsClock,
        E.ComputePrIfsClock,
        E.ComputeDuIfsClock,
        E.ComputeDuObjClock,
        E.ComputePrObjClock,
        E.InvertClock,
        E.ReportRebuildClock,
        E.PermWtClock,
        E.ChuzcPrimalClock,
        E.ChuzcHyperInitialiselClock,
        E.ChuzcHyperBasicFeasibilityChangeClock,
        E.ChuzcHyperDualClock,
        E.ChuzcHyperClock,
        E.Chuzc0Clock,
        E.Chuzc1Clock,
        E.Chuzc2Clock,
        E.Chuzc3Clock,
        E.Chuzc4Clock,
        E.Chuzc5Clock,
        E.FtranClock,
        E.ChuzrDualClock,
        E.Chuzr1Clock,
        E.Chuzr2Clock,
        E.BtranClock,
        E.PriceClock,
        E.BtranBasicFeasibilityChangeClock,
        E.PriceBasicFeasibilityChangeClock,
        E.UpdateDualBasicFeasibilityChangeClock,
        E.FtranBfrtClock,
        E.FtranDseClock,
        E.BtranPseClock,
        E.BtranFullClock,
        E.PriceFullClock,
        E.DevexWtClock,
        E.DevexUpdateWeightClock,
        E.DseUpdateWeightClock,
        E.UpdatePrimalClock,
        E.UpdateDualClock,
        E.UpdatePivotsClock,
        E.UpdateFactorClock,
        E.UpdateMatrixClock)
    return self:reportSimplexClockList("SimplexInner", simplex_clock_list, simplex_timer_clock,
        tolerance_percent_report_)
end

function SimplexTimer:reportSimplexChuzc4Clock(simplex_timer_clock)
    local simplex_clock_list = vec(E.Chuzc4a0Clock, E.Chuzc4a1Clock,
        E.Chuzc4bClock, E.Chuzc4cClock,
        E.Chuzc4dClock, E.Chuzc4eClock)
    self:reportChuzc4ClockList(simplex_clock_list, simplex_timer_clock)
end

function SimplexTimer:reportSimplexMultiInnerClock(simplex_timer_clock)
    local simplex_clock_list = vec(
        E.ScaleClock,
        E.CrashClock,
        E.BasisConditionClock,
        E.DseIzClock,
        E.InvertClock,
        E.PermWtClock,
        E.ComputeDualClock,
        E.CorrectDualClock,
        E.ComputePrimalClock,
        E.CollectPrIfsClock,
        E.ComputePrIfsClock,
        E.ComputeDuIfsClock,
        E.ComputeDuObjClock,
        E.ComputePrObjClock,
        E.ReportRebuildClock,
        E.ChuzrDualClock,
        E.Chuzr1Clock,
        E.Chuzr2Clock,
        E.BtranClock,
        E.BtranBasicFeasibilityChangeClock,
        E.BtranFullClock,
        E.PriceClock,
        E.PriceBasicFeasibilityChangeClock,
        E.PriceFullClock,
        E.ChuzcPrimalClock,
        E.ChuzcHyperInitialiselClock,
        E.ChuzcHyperClock,
        E.Chuzc0Clock,
        E.PriceChuzc1Clock,
        E.Chuzc1Clock,
        E.Chuzc2Clock,
        E.Chuzc3Clock,
        E.Chuzc4Clock,
        E.Chuzc5Clock,
        E.DevexWtClock,
        E.FtranClock,
        E.FtranBfrtClock,
        E.FtranDseClock,
        E.BtranPseClock,
        E.FtranMixParClock,
        E.FtranMixFinalClock,
        E.UpdateRowClock,
        E.UpdateDualClock,
        E.UpdateDualBasicFeasibilityChangeClock,
        E.UpdatePrimalClock,
        E.DevexUpdateWeightClock,
        E.DseUpdateWeightClock,
        E.DevexIzClock,
        E.UpdatePivotsClock,
        E.UpdateFactorClock,
        E.UpdateMatrixClock)
    self:reportSimplexClockList("SimplexMultiInner", simplex_clock_list, simplex_timer_clock)
end
