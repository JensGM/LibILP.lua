-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/ipx_parameters.h, HiGHS 1.16.0. MIT licence.
--
-- struct ipx_parameters: H.Ipx.ipx_parameters.fields lists its members in
-- order. The struct ipx::Parameters of ipx_internal.h, which gives them their
-- default values, is H.Ipx.Parameters.new(). logfile is a file name (ignored:
-- the port writes no files); log_options is a reference, not copied.
local H = LibILP.highs

H.Ipx = H.Ipx or {}

H.Ipx.ipx_parameters = {
    fields = {
        -- Solver control
        "display", "logfile", "print_interval", "time_limit", "analyse_basis_data",
        -- Preprocessing
        "dualize", "scale",
        -- Interior point method
        "ipm_maxiter", "ipm_feasibility_tol", "ipm_optimality_tol", "ipm_drop_primal", "ipm_drop_dual",
        -- Linear solver
        "kkt_tol",
        -- Basis construction in IPM
        "crash_basis", "dependency_tol", "volume_tol", "rows_per_slice", "maxskip_updates",
        -- LU factorization
        "lu_kernel", "lu_pivottol",
        -- Crossover
        "run_crossover", "start_crossover_tol", "pfeasibility_tol", "dfeasibility_tol",
        -- Debugging
        "debug", "switchiter", "stop_at_switch", "update_heuristic", "maxpasses",
        -- Centring
        "run_centring", "max_centring_steps", "centring_ratio_tolerance", "centring_ratio_reduction",
        "centring_alpha_scaling", "bad_products_tolerance",
        -- HiGHS logging parameters
        "highs_logging", "timeless_log", "log_options",
    },
}
