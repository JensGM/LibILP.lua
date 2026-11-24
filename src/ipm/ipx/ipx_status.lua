-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/ipx_status.h and ipx_config.h, HiGHS 1.16.0. MIT licence.
--
-- The macros are bare in H, as the ported tests use them: H.IPX_STATUS_solved.
-- (ipx_config.h only defines the integer type ipxint, which is a Lua number.)
local H = LibILP.highs

H.Ipx = H.Ipx or {}

local macros = {
    -- for status
    IPX_STATUS_not_run = 0,
    IPX_STATUS_solved = 1000,
    IPX_STATUS_stopped = 1005,
    IPX_STATUS_no_model = 1006,
    IPX_STATUS_out_of_memory = 1003,
    IPX_STATUS_internal_error = 1004,

    -- for status_ipm and status_crossover
    IPX_STATUS_optimal = 1,
    IPX_STATUS_imprecise = 2,
    IPX_STATUS_primal_infeas = 3,
    IPX_STATUS_dual_infeas = 4,
    IPX_STATUS_user_interrupt = 5,
    IPX_STATUS_time_limit = 6,
    IPX_STATUS_iter_limit = 7,
    IPX_STATUS_no_progress = 8,
    IPX_STATUS_failed = 9,
    IPX_STATUS_debug = 10,

    -- error flags for invalid input
    IPX_ERROR_argument_null = 102,
    IPX_ERROR_invalid_dimension = 103,
    IPX_ERROR_invalid_matrix = 104,
    IPX_ERROR_invalid_vector = 105,
    IPX_ERROR_invalid_basis = 107,

    -- error flags CR method
    IPX_ERROR_cr_iter_limit = 201,
    IPX_ERROR_cr_matrix_not_posdef = 202,
    IPX_ERROR_cr_precond_not_posdef = 203,
    IPX_ERROR_cr_no_progress = 204,
    IPX_ERROR_cr_inf_or_nan = 205,

    -- error flags basis factorization
    IPX_ERROR_basis_singular = 301,
    IPX_ERROR_basis_almost_singular = 302,
    IPX_ERROR_basis_update_singular = 303,
    IPX_ERROR_basis_repair_overflow = 304,
    IPX_ERROR_basis_repair_search = 305,
    IPX_ERROR_basis_too_ill_conditioned = 306,

    IPX_ERROR_lapack_chol = 401,
    IPX_ERROR_not_implemented = 901,
    IPX_ERROR_user_interrupt = 998,
    IPX_ERROR_time_interrupt = 999,

    IPX_basic = 0,
    IPX_nonbasic = -1,
    IPX_nonbasic_lb = -1,
    IPX_nonbasic_ub = -2,
    IPX_superbasic = -3,
}
for name, value in pairs(macros) do H[name] = value end
