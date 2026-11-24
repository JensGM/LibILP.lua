-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsDebug.cpp and HighsDebug.h, HiGHS 1.16.0. MIT licence.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsDebugStatus = H.HighsDebugStatus
local math_max = math.max

function H.debugDebugToHighsStatus(debug_status)
    if debug_status == HighsDebugStatus.kNotChecked or debug_status == HighsDebugStatus.kOk or
        debug_status == HighsDebugStatus.kSmallError then
        return HighsStatus.kOk
    elseif debug_status == HighsDebugStatus.kWarning or debug_status == HighsDebugStatus.kLargeError then
        return HighsStatus.kWarning
    elseif debug_status == HighsDebugStatus.kError or debug_status == HighsDebugStatus.kExcessiveError or
        debug_status == HighsDebugStatus.kLogicalError then
        return HighsStatus.kError
    else
        return HighsStatus.kOk
    end
end

function H.debugWorseStatus(status0, status1) return math_max(status0, status1) end

-- bool debugVectorRightSize(const std::vector<double>& v, const HighsInt right_size);
-- bool debugVectorRightSize(const std::vector<HighsInt>& v, const HighsInt right_size);
-- (the original also asserts that the size is right, in a debug build)
function H.debugVectorRightSize(v, right_size)
    local v_size = v.n
    local is_right_size = v_size == right_size
    return is_right_size
end
