-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/info.cc and info.h, HiGHS 1.16.0. MIT licence.
--
-- The formatted output of Info (operator<<) is not ported: output is dropped.
local H = LibILP.highs

H.Ipx = H.Ipx or {}

-- Returns a text representation of each status code.
function H.Ipx.StatusString(status)
    local status_name = {
        [H.IPX_STATUS_not_run] = "not run",
        [H.IPX_STATUS_solved] = "solved",
        [H.IPX_STATUS_stopped] = "stopped",
        [H.IPX_STATUS_no_model] = "no model",
        [H.IPX_STATUS_out_of_memory] = "out of memory",
        [H.IPX_STATUS_internal_error] = "internal error",
        [H.IPX_STATUS_optimal] = "optimal",
        [H.IPX_STATUS_imprecise] = "imprecise",
        [H.IPX_STATUS_primal_infeas] = "primal infeas",
        [H.IPX_STATUS_dual_infeas] = "dual infeas",
        [H.IPX_STATUS_time_limit] = "time limit",
        [H.IPX_STATUS_iter_limit] = "iter limit",
        [H.IPX_STATUS_no_progress] = "no progress",
        [H.IPX_STATUS_failed] = "failed",
        [H.IPX_STATUS_debug] = "debug",
    }
    return status_name[status] or "unknown"
end
