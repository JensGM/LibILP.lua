-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/Status.h, HiGHS 1.16.0. MIT licence.
--
-- The namespace hipo:: is H.Hipo. The plain enums Error and Status are
-- reachable both ways: Hipo.kErrorModel and Hipo.Error.kErrorModel.
-- The IPX_STATUS_* macros (ipm/ipx/ipx_status) are read when called.
local H = LibILP.highs

-- src/Shells.lua may have left a shell (a table with `new`) in H.Hipo
if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local function enum(name, members)
    local enumeration = {}
    for _, member in ipairs(members) do
        enumeration[member[1]] = member[2]
        Hipo[member[1]] = member[2]
    end
    Hipo[name] = enumeration
end

enum("Error", {
    { "kOk", 0 },
    { "kErrorModel", 1 },
    { "kErrorOverflow", 2 },
    { "kErrorAnalyse", 3 },
    { "kErrorFactorise", 4 },
    { "kErrorSolve", 5 },
    { "kErrorIpx", 6 },
    { "kErrorNan", 7 },
    { "kErrorNegativeComponent", 8 },
    { "kErrorInvalidPointer", 9 },
    { "kErrorFailedAllocation", 10 },
})

enum("Status", {
    { "kStatusTypeStopped", 100 },
    { "kStatusNotSet", 101 },
    { "kStatusNoProgress", 102 },
    { "kStatusMaxIter", 103 },
    { "kStatusTimeLimit", 104 },
    { "kStatusUserInterrupt", 105 },

    { "kStatusTypeFailed", 106 },
    { "kStatusError", 107 },
    { "kStatusUnknown", 108 },

    { "kStatusTypeSolved", 109 },
    { "kStatusImprecise", 110 },
    { "kStatusPrimalInfeasible", 111 },
    { "kStatusDualInfeasible", 112 },
    { "kStatusOptimal", 113 },
})

function Hipo.IpxToHipoStatus(ipx_status)
    local status_map = {
        [H.IPX_STATUS_not_run] = Hipo.kStatusNotSet,
        [H.IPX_STATUS_no_progress] = Hipo.kStatusNoProgress,
        [H.IPX_STATUS_iter_limit] = Hipo.kStatusMaxIter,
        [H.IPX_STATUS_time_limit] = Hipo.kStatusTimeLimit,
        [H.IPX_STATUS_user_interrupt] = Hipo.kStatusUserInterrupt,
        [H.IPX_STATUS_failed] = Hipo.kStatusError,
        [H.IPX_STATUS_imprecise] = Hipo.kStatusImprecise,
        [H.IPX_STATUS_primal_infeas] = Hipo.kStatusPrimalInfeasible,
        [H.IPX_STATUS_dual_infeas] = Hipo.kStatusDualInfeasible,
        [H.IPX_STATUS_optimal] = Hipo.kStatusOptimal,
    }

    local found = status_map[ipx_status]
    if found ~= nil then return found end
    return Hipo.kStatusUnknown
end

local error_strings = {
    [Hipo.kErrorModel] = "Error with model",
    [Hipo.kErrorOverflow] = "Integer overflow",
    [Hipo.kErrorAnalyse] = "Error in analyse phase",
    [Hipo.kErrorFactorise] = "Error in factorise phase",
    [Hipo.kErrorSolve] = "Error in solve phase",
    [Hipo.kErrorIpx] = "Error in IPX",
    [Hipo.kErrorNan] = "NaN detected",
    [Hipo.kErrorNegativeComponent] = "Negative component detected",
    [Hipo.kErrorInvalidPointer] = "Invalid pointer",
    [Hipo.kErrorFailedAllocation] = "Failed allocation",
}

function Hipo.errorString(error)
    local found = error_strings[error]
    if found ~= nil then return found end
    return "Unknown error"
end

local status_strings = {
    [Hipo.kStatusNotSet] = "Not run",
    [Hipo.kStatusNoProgress] = "No progress",
    [Hipo.kStatusMaxIter] = "Reached maximum iterations",
    [Hipo.kStatusTimeLimit] = "Time limit",
    [Hipo.kStatusUserInterrupt] = "User interrupt",
    [Hipo.kStatusError] = "Internal error",
    [Hipo.kStatusImprecise] = "Imprecise solution",
    [Hipo.kStatusPrimalInfeasible] = "Primal infeasible",
    [Hipo.kStatusDualInfeasible] = "Dual infeasible",
    [Hipo.kStatusOptimal] = "Optimal",
}

function Hipo.statusString(status)
    local found = status_strings[status]
    if found ~= nil then return found end
    return "Unknown status"
end
