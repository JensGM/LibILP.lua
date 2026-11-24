-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HSimplexDebug.cpp and HSimplexDebug.h, HiGHS 1.16.0. MIT licence.
--
-- Debug checks for the simplex solvers: free functions, fields of H. The
-- highsLogDev lines are dropped (PORTING.md, "No output"), as are the
-- asserts; the statuses are HiGHS's.
--
-- Calling conventions:
--   * workDataNorm, workDualNorm = H.debugDualChuzcFailNorms(workCount, workData, numVar, workDual):
--     the two double& are returned, in the order of the parameter list.
--   * workData is a vector of pairs { first = index, second = value };
--     workDual a zero-based table of numVar values.
--   * H.debugNonbasicFlagConsistent(options, lp, basis) is the free function;
--     HEkk has its own method of that name (simplex/HEkkDebug.lua).
local H = LibILP.highs

local HighsDebugStatus = H.HighsDebugStatus
local math_sqrt = math.sqrt

function H.debugDualChuzcFailNorms(workCount, workData, numVar, workDual)
    local workDataNorm = 0
    for i = 0, workCount - 1 do
        local value = workData[i].second
        workDataNorm = workDataNorm + value * value
    end
    workDataNorm = math_sqrt(workDataNorm)
    local workDualNorm = 0
    for iVar = 0, numVar - 1 do
        local value = workDual[iVar]
        workDualNorm = workDualNorm + value * value
    end
    workDualNorm = math_sqrt(workDualNorm)
    return workDataNorm, workDualNorm
end

function H.debugDualChuzcFailQuad0(options, workCount, workData, numVar, workDual, selectTheta, remainTheta, force)
    if force == nil then force = false end
    -- Non-trivially expensive assessment of CHUZC failure
    if options.highs_debug_level < H.kHighsDebugLevelCostly and not force then
        return HighsDebugStatus.kNotChecked
    end
    -- ("DualChuzC:     No change in loop 2 so return error")
    local workDataNorm, workDualNorm = H.debugDualChuzcFailNorms(workCount, workData, numVar, workDual)
    -- ("DualChuzC:     workCount = ...; selectTheta=...; remainTheta=..." and
    -- "DualChuzC:     workDataNorm = ...; workDualNorm = ...")
    local _ = workDataNorm + workDualNorm
    return HighsDebugStatus.kOk
end

function H.debugDualChuzcFailQuad1(options, workCount, workData, numVar, workDual, selectTheta, force)
    if force == nil then force = false end
    -- Non-trivially expensive assessment of CHUZC failure
    if options.highs_debug_level < H.kHighsDebugLevelCostly and not force then
        return HighsDebugStatus.kNotChecked
    end
    -- ("DualChuzC:     No group identified in quad search so return error")
    local workDataNorm, workDualNorm = H.debugDualChuzcFailNorms(workCount, workData, numVar, workDual)
    -- ("DualChuzC:     workCount = ...; selectTheta=..." and the norms)
    local _ = workDataNorm + workDualNorm
    return HighsDebugStatus.kOk
end

function H.debugDualChuzcFailHeap(options, workCount, workData, numVar, workDual, selectTheta, force)
    if force == nil then force = false end
    -- Non-trivially expensive assessment of CHUZC failure
    if options.highs_debug_level < H.kHighsDebugLevelCostly and not force then
        return HighsDebugStatus.kNotChecked
    end
    -- ("DualChuzC:     No entries in heap so return error")
    local workDataNorm, workDualNorm = H.debugDualChuzcFailNorms(workCount, workData, numVar, workDual)
    -- ("DualChuzC:     workCount = ...; selectTheta=..." and the norms)
    local _ = workDataNorm + workDualNorm
    return HighsDebugStatus.kOk
end

function H.debugNonbasicFlagConsistent(options, lp, basis)
    if options.highs_debug_level < H.kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    local numTot = lp.num_col_ + lp.num_row_
    local right_size = basis.nonbasicFlag_.n == numTot
    if not right_size then
        -- ("nonbasicFlag size error")
        return_status = HighsDebugStatus.kLogicalError
    end
    local num_basic_variables = 0
    for var = 0, numTot - 1 do
        if basis.nonbasicFlag_[var] == H.kNonbasicFlagFalse then
            num_basic_variables = num_basic_variables + 1
        end
        -- (else assert(basis.nonbasicFlag_[var] == kNonbasicFlagTrue))
    end
    local right_num_basic_variables = num_basic_variables == lp.num_row_
    if not right_num_basic_variables then
        -- ("nonbasicFlag has %d, not %d basic variables")
        return_status = HighsDebugStatus.kLogicalError
    end
    return return_status
end
