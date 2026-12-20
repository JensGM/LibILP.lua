-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsStatus.cpp and HighsStatus.h, HiGHS 1.16.0. MIT licence.
local H = LibILP.highs

H.HighsStatus = { kError = -1, kOk = 0, kWarning = 1 }
local HighsStatus = H.HighsStatus

-- Return a string representation of HighsStatus.
function H.highsStatusToString(status)
    if status == HighsStatus.kOk then
        return "OK"
    elseif status == HighsStatus.kWarning then
        return "Warning"
    elseif status == HighsStatus.kError then
        return "Error"
    else
        return "Unrecognised HiGHS status"
    end
end

-- Return the maximum of two HighsStatus
function H.worseStatus(status0, status1)
    local return_status = HighsStatus.kError
    if status0 == HighsStatus.kError or status1 == HighsStatus.kError then
        return_status = HighsStatus.kError
    elseif status0 == HighsStatus.kWarning or status1 == HighsStatus.kWarning then
        return_status = HighsStatus.kWarning
    else
        return_status = HighsStatus.kOk
    end
    return return_status
end

-- Return the maximum of two HighsStatus and possibly report on
-- call_status not being HighsStatus::kOk (the report is dropped)
function H.interpretCallStatus(log_options, call_status, from_return_status, message)
    local to_return_status
    to_return_status = H.worseStatus(call_status, from_return_status)
    return to_return_status
end
