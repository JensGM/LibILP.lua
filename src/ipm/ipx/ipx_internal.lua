-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/ipx_internal.h, HiGHS 1.16.0. MIT licence.
--
-- ipx::Info is H.Ipx.Info.new() (every member zero), ipx::Parameters is
-- H.Ipx.Parameters.new() (the defaults) or H.Ipx.Parameters.new(p) (a copy of
-- p, the constructor from ipx_parameters). Both have :copy() and :assign(x).
-- ipx::Vector (std::valarray<double>) is a vector of src/util/HighsVec.lua.
-- Needs ipx_info and ipx_parameters.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable

local info_fields = Ipx.ipx_info.fields
local parameter_fields = Ipx.ipx_parameters.fields

local Info = {}
Info.__index = Info
Ipx.Info = Info

function Info.new()
    local self = setmetatable({}, Info)
    -- std::memset(this, 0, sizeof(Info))
    for k = 1, #info_fields do self[info_fields[k]] = 0 end
    return self
end

function Info:assign(other)
    for k = 1, #info_fields do self[info_fields[k]] = other[info_fields[k]] end
    return self
end

function Info:copy() return setmetatable({}, Info):assign(self) end

local Parameters = {}
Parameters.__index = Parameters
-- assigned unconditionally: src/Shells.lua may have put a shell here
Ipx.Parameters = Parameters

function Parameters.new(p)
    local self = setmetatable({}, Parameters)
    if p then return self:assign(p) end
    self.display = 1
    self.logfile = nil
    self.print_interval = 60.0
    self.analyse_basis_data = false
    self.time_limit = -1.0
    self.dualize = -1
    self.scale = 1
    self.ipm_maxiter = 300
    self.ipm_feasibility_tol = 1e-6
    self.ipm_optimality_tol = 1e-8
    self.ipm_drop_primal = 1e-9
    self.ipm_drop_dual = 1e-9
    self.kkt_tol = 0.3
    self.crash_basis = 1
    self.dependency_tol = 1e-6
    self.volume_tol = 2.0
    self.rows_per_slice = 10000
    self.maxskip_updates = 10
    self.lu_kernel = 0
    self.lu_pivottol = 0.0625
    self.run_crossover = 1
    self.start_crossover_tol = 1e-8
    self.pfeasibility_tol = 1e-7
    self.dfeasibility_tol = 1e-7
    self.debug = 0
    self.switchiter = -1
    self.stop_at_switch = 0
    self.update_heuristic = 1
    self.maxpasses = -1
    self.run_centring = 0
    self.max_centring_steps = 5
    self.centring_ratio_tolerance = 100.0
    self.centring_ratio_reduction = 1.5
    self.centring_alpha_scaling = 0.5
    self.bad_products_tolerance = 3
    self.highs_logging = false
    self.timeless_log = false
    self.log_options = nil
    return self
end

function Parameters:assign(other)
    for k = 1, #parameter_fields do self[parameter_fields[k]] = other[parameter_fields[k]] end
    return self
end

function Parameters:copy() return setmetatable({}, Parameters):assign(self) end

-- A vector is treated sparse if it has no more than kHypersparseThreshold * dim
-- nonzeros.
Ipx.kHypersparseThreshold = 0.1

-- When LU factorization is used for rank detection, columns of the active
-- submatrix whose maximum entry is <= kLuDependencyTol are removed immediately
-- without choosing a pivot.
Ipx.kLuDependencyTol = 1e-3

-- A fresh LU factorization is considered unstable if
--   ||b-Bx|| / (||b||+||B||*||x||) > kLuStabilityThreshold,
-- where x=B\b is computed from the LU factors, b has components +/- 1 that are
-- chosen to make x large, and ||.|| is the 1-norm. An unstable factorization
-- triggers tightening of the pivot tolerance and refactorization.
Ipx.kLuStabilityThreshold = 1e-12

-- A Forrest-Tomlin LU update is declared numerically unstable if the relative
-- error in the new diagonal entry of U is larger than kFtDiagErrorTol.
Ipx.kFtDiagErrorTol = 1e-8
