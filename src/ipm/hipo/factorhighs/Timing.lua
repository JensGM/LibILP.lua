-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/Timing.h, HiGHS 1.16.0. MIT licence.
--
-- enum TimeItems: Hipo.TimeItems.kTimeAnalyse and Hipo.kTimeAnalyse. The
-- HIPO_CLOCK_* macros do nothing at HIPO_TIMING_LEVEL 0 and are dropped.
local H = LibILP.highs
local Hipo = H.Hipo

local names = {
    "kTimeAnalyse", "kTimeAnalyseTree", "kTimeAnalyseCount", "kTimeAnalysePattern", "kTimeAnalyseSn",
    "kTimeAnalyseReorder", "kTimeAnalyseRelInd", "kTimeFactorise", "kTimeFactorisePrepare",
    "kTimeFactoriseAssembleOriginal", "kTimeFactoriseAssembleChildrenFrontal",
    "kTimeFactoriseAssembleChildrenClique", "kTimeFactoriseDenseFact", "kTimeDenseFact_main",
    "kTimeDenseFact_schur", "kTimeDenseFact_kernel", "kTimeDenseFact_convert", "kTimeDenseFact_pivoting",
    "kTimeFactoriseTerminate", "kTimeSolve", "kTimeSolvePrepare", "kTimeSolveSolve", "kTimeSolveSolve_dense",
    "kTimeSolveSolve_sparse", "kTimeSolveSolve_swap",
}
local TimeItems = {}
for index, name in ipairs(names) do TimeItems[name] = index - 1 end
TimeItems.kTimeBlasStart = #names
local blas = {
    "kTimeBlas_copy", "kTimeBlas_axpy", "kTimeBlas_scal", "kTimeBlas_swap", "kTimeBlas_gemv", "kTimeBlas_trsv",
    "kTimeBlas_tpsv", "kTimeBlas_ger", "kTimeBlas_trsm", "kTimeBlas_syrk", "kTimeBlas_gemm",
}
for index, name in ipairs(blas) do TimeItems[name] = TimeItems.kTimeBlasStart + index - 1 end
TimeItems.kTimeBlasEnd = TimeItems.kTimeBlas_gemm
TimeItems.kTimeSize = TimeItems.kTimeBlasEnd + 1

Hipo.TimeItems = TimeItems
for name, value in pairs(TimeItems) do Hipo[name] = value end
