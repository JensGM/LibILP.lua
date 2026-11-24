-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/ipx_info.h, HiGHS 1.16.0. MIT licence.
--
-- struct ipx_info: H.Ipx.ipx_info.fields lists its members in order. The
-- struct ipx::Info of ipx_internal.h (all members zero) is H.Ipx.Info.new().
local H = LibILP.highs

H.Ipx = H.Ipx or {}

H.Ipx.ipx_info = {
    fields = {
        "status", "status_ipm", "status_crossover", "errflag",
        -- dimension of LP model as given by user
        "num_var", "num_constr", "num_entries",
        -- dimension of constraint matrix in solver (including slack columns)
        "num_rows_solver", "num_cols_solver", "num_entries_solver",
        "dualized", -- dualized model?
        "dense_cols", -- # columns classified "dense"
        "centring_tried", -- centring steps tried?
        "centring_success", -- centring steps successful?
        -- reductions in IPM
        "dependent_rows", -- # dependent rows (to eq constr) removed
        "dependent_cols", -- # dependent cols (to free vars) removed
        "rows_inconsistent", -- dependent rows inconsistent?
        "cols_inconsistent", -- dependent cols inconsistent?
        "primal_dropped", -- # primal variables dropped to bound
        "dual_dropped", -- # dual variables dropped to zero
        -- interior solution
        "abs_presidual", -- max violation A*x+s=rhs, x-xl=lb, x+xu=ub
        "abs_dresidual", -- max violation A'y+zl-zu=obj
        "rel_presidual", -- relative primal residual
        "rel_dresidual", -- relative dual residual
        "pobjval", -- primal objective
        "dobjval", -- dual objective
        "rel_objgap", -- relative gap between primal and dual obj
        "complementarity", -- zl'xl + zu'xu + y'slack
        "normx", -- infnorm(x)
        "normy", -- infnorm(y)
        "normz", -- infnorm(zl,zu)
        -- basic solution
        "objval", -- (primal) objective
        "primal_infeas", -- max violation of lb <= x <= ub
        "dual_infeas", -- max violation of sign condition on (y,z)
        -- operation counts
        "iter", -- # interior point iterations
        "kktiter1", -- # linear solver iterations before switch
        "kktiter2", -- # linear solver iterations after switch
        "basis_repairs", -- # basis repairs after crash, < 0 discarded
        "updates_start", -- # basis updates for starting basis
        "updates_ipm", -- # basis updates in IPM
        "updates_crossover", -- # basis updates in crossover
        -- major computation times
        "time_total", "time_ipm1", "time_ipm2", "time_starting_basis", "time_crossover",
        -- profiling linear solver
        "time_kkt_factorize", "time_kkt_solve", "time_maxvol", "time_cr1", "time_cr1_AAt",
        "time_cr1_pre", "time_cr2", "time_cr2_NNt", "time_cr2_B", "time_cr2_Bt",
        -- profiling basis factorization
        "ftran_sparse", -- fraction of FTRAN solutions sparse
        "btran_sparse", -- fraction of BTRAN solutions sparse
        "time_ftran", "time_btran", "time_lu_invert", "time_lu_update",
        "mean_fill", -- geom. mean of LU fill factors
        "max_fill", -- max LU fill factor
        "time_symb_invert",
        -- analysis of algorithm maxvolume
        "maxvol_updates", -- # basis updates
        "maxvol_skipped", -- # columns computed but basis not updated
        "maxvol_passes", -- # passes over tableau matrix
        "tbl_nnz", -- nnz in tbl matrix computed
        "tbl_max", -- max entry in tbl matrix computed
        "frobnorm_squared", -- Frobnorm^2 of tbl matrix computed
        "lambdamax", -- max eigenval of transformed normal matrix
        "volume_increase", -- base-2 log of volume(new)/volume(old)
    },
}
