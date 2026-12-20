-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsInfoDebug.cpp and HighsInfoDebug.h, HiGHS 1.16.0. MIT licence.
--
--   debug_status = H.debugInfo(options, lp, basis, solution, info, model_status)
--   debug_status = H.debugNoInfo(info)
--
-- highsLogDev and printf calls are dropped, assert is dropped (PORTING.md).
local H = LibILP.highs

local HighsDebugStatus = H.HighsDebugStatus
local HighsModelStatus = H.HighsModelStatus
local HighsInfoType = H.HighsInfoType

-- The cases of the switch in debugInfo
local no_info_status = {
    [HighsModelStatus.kNotset] = true,
    [HighsModelStatus.kLoadError] = true,
    [HighsModelStatus.kModelError] = true,
    [HighsModelStatus.kPresolveError] = true,
    [HighsModelStatus.kSolveError] = true,
    [HighsModelStatus.kPostsolveError] = true,
    [HighsModelStatus.kModelEmpty] = true,
    [HighsModelStatus.kMemoryLimit] = true,
}
local info_status = {
    [HighsModelStatus.kOptimal] = true,
    [HighsModelStatus.kInfeasible] = true,
    [HighsModelStatus.kUnbounded] = true,
    [HighsModelStatus.kObjectiveBound] = true,
    [HighsModelStatus.kObjectiveTarget] = true,
    [HighsModelStatus.kUnboundedOrInfeasible] = true,
    [HighsModelStatus.kTimeLimit] = true,
    [HighsModelStatus.kIterationLimit] = true,
    [HighsModelStatus.kSolutionLimit] = true,
    [HighsModelStatus.kInterrupt] = true,
    [HighsModelStatus.kHighsInterrupt] = true,
    [HighsModelStatus.kUnknown] = true,
}

function H.debugInfo(options, lp, basis, solution, info, model_status)
    if options.highs_debug_level < H.kHighsDebugLevelCheap then return HighsDebugStatus.kNotChecked end
    local return_status = HighsDebugStatus.kOk
    local call_status

    local have_info = info.valid
    local have_primal_solution = solution.value_valid
    local have_dual_solution = solution.dual_valid
    local have_basis = basis.valid
    if no_info_status[model_status] then
        -- Should have no info, so check this and return
        call_status = H.debugNoInfo(info)
        if call_status ~= HighsDebugStatus.kOk then return_status = call_status end
        return return_status
    elseif info_status[model_status] then
        -- Should have info
        if have_primal_solution then
            if info.num_primal_infeasibilities < 0 then
                return HighsDebugStatus.kLogicalError
            elseif info.num_primal_infeasibilities == 0 then
                if info.primal_solution_status ~= H.kSolutionStatusFeasible then
                    return HighsDebugStatus.kLogicalError
                end
            else
                if info.primal_solution_status ~= H.kSolutionStatusInfeasible then
                    return HighsDebugStatus.kLogicalError
                end
            end
        else
            if info.primal_solution_status ~= H.kSolutionStatusNone then
                return HighsDebugStatus.kLogicalError
            end
        end
        if have_dual_solution then
            if info.num_dual_infeasibilities < 0 then
                return HighsDebugStatus.kLogicalError
            elseif info.num_dual_infeasibilities == 0 then
                if info.dual_solution_status ~= H.kSolutionStatusFeasible then
                    return HighsDebugStatus.kLogicalError
                end
            else
                if info.dual_solution_status ~= H.kSolutionStatusInfeasible then
                    return HighsDebugStatus.kLogicalError
                end
            end
        else
            if info.dual_solution_status ~= H.kSolutionStatusNone then
                return HighsDebugStatus.kLogicalError
            end
        end
    else
        -- All cases should have been considered so assert on reaching here
    end

    return return_status
end

function H.debugNoInfo(info)
    local no_info = H.HighsInfo.new()
    no_info:invalidate()
    local error_found = false
    local info_records = info.records
    local no_info_records = no_info.records
    local num_info = info_records.n
    for index = 0, num_info - 1 do
        local type = info_records[index].type
        -- (HiGHS compares the record with itself here and prints any difference: never one)
        if type == HighsInfoType.kInt64 or type == HighsInfoType.kInt or type == HighsInfoType.kDouble then
            error_found = (info_records[index]:get() ~= no_info_records[index]:get()) or error_found
        end
    end
    error_found = (info.valid ~= no_info.valid) or error_found
    if error_found then return HighsDebugStatus.kLogicalError end
    return HighsDebugStatus.kOk
end
