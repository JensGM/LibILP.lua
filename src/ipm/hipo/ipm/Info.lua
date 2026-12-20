-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/Info.h, HiGHS 1.16.0. MIT licence.
--
-- Hipo.Info.new(); info:copy() for the C++ copy (const hipo::Info hipo_info =
-- hipo.getInfo()). ipx_info is an ipx::Info, H.Ipx.Info.new() (ipm/ipx/ipx_info),
-- read when an Info is made. The members that C++ leaves uninitialised are 0.
-- times is kept for the layout; the port does not measure times (PORTING.md).
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local items = {
    -- matrix
    "kMatrixStructureTime_NE",
    "kMatrixStructureTime_AS",
    "kMatrixValuesTime",
    -- analyse
    "kAnalyseTime",
    "kAnalyseTime_NE",
    "kAnalyseTime_AS",
    -- factorise
    "kFactoriseTime",
    -- solve
    "kSolveTime",
    "kInsertSplitTime",
    "kRefinementResTime",
    "kRefinementOmegaTime",
    -- ipm phases
    "kInitialiseTime",
    "kPrepareTime",
    "kPredictorTime",
    "kCorrectorsTime",
    "kStepTime",
    --
    "kSolve2x2Time",
    "kRecoverTime",
    "kRefineTime",
    "kResidualsTime",
    --
    "KTimeProfileItemCount",
}
local TimeProfileItem = {}
for index, name in ipairs(items) do
    TimeProfileItem[name] = index - 1
    Hipo[name] = index - 1
end
Hipo.TimeProfileItem = TimeProfileItem

local Info = {}
Info.__index = Info
Hipo.Info = Info

function Info.new()
    local IpxInfo = H.Ipx and H.Ipx.Info
    if not IpxInfo then H.notPorted("ipx::Info") end
    local times = {}
    for i = 0, Hipo.KTimeProfileItemCount - 1 do times[i] = 0.0 end
    return setmetatable({
        -- Size of problem, as seen by the solver
        m_solver = 0,
        n_solver = 0,

        -- Size of original problem
        m_original = 0,
        n_original = 0,

        -- Status of solver, see IpmStatus.h
        status = Hipo.kStatusNotSet,
        error = Hipo.kOk,

        -- residuals and objectives of final solution
        p_res_rel = 0,
        p_res_abs = 0,
        d_res_rel = 0,
        d_res_abs = 0,
        p_obj = 0,
        d_obj = 0,
        pd_gap = 0,

        -- Number of ipm iterations performed
        ipm_iter = 0,

        -- True if ipx was invoked, whether to refine solution or for crossover
        ipx_used = false,

        -- Info from ipx
        ipx_info = IpxInfo.new(),

        -- Number of correctors used
        correctors = 0,

        -- Counters
        factor_number = 0,
        solve_number = 0,

        times = times,
    }, Info)
end

function Info:copy()
    local info = setmetatable({}, Info)
    for key, value in pairs(self) do info[key] = value end
    info.ipx_info = self.ipx_info:copy()
    local times = {}
    for i = 0, Hipo.KTimeProfileItemCount - 1 do times[i] = self.times[i] end
    info.times = times
    return info
end

-- info_ = Info{}: the members are reset in place, since others hold the table
function Info:assign(other)
    for key, value in pairs(other) do self[key] = value end
    return self
end
