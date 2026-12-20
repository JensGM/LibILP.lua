-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/basiclu_factorize.c and basiclu_factorize.h, HiGHS 1.16.0.
-- MIT licence. BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
--   status = basiclu.basiclu_factorize(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx,
--                                      Bbegin, Bend, Bi, Bx, c0ntinue)
--
-- Factorize the matrix B (column j in Bi[Bbegin[j] .. Bend[j]-1], Bx[...]) into its LU
-- factors. All arguments are zero-based tables; c0ntinue is a number (0 to start, nonzero to
-- continue after BASICLU_REALLOCATE, false or nil count as 0). The lengths of Li/Lx, Ui/Ux,
-- Wi/Wx are xstore[BASICLU_MEMORYL], [BASICLU_MEMORYU], [BASICLU_MEMORYW]; on
-- BASICLU_REALLOCATE the caller grows them by at least xstore[BASICLU_ADD_MEMORYL/U/W], sets
-- the new lengths and calls again with c0ntinue nonzero. The arguments, parameters and info
-- entries are described in full in basiclu_factorize.h.
--
-- The C jumps into the sequence of the four parts with `goto` from a switch on this.task; here
-- each part runs when this.task is at or before it (NO_TASK < SINGLETONS < SETUP_BUMP <
-- FACTORIZE_BUMP < BUILD_FACTORS).
local H = LibILP.highs
local basiclu = H.basiclu

local lu_load, lu_save, lu_reset = basiclu.lu_load, basiclu.lu_save, basiclu.lu_reset
local lu_singletons, lu_setup_bump = basiclu.lu_singletons, basiclu.lu_setup_bump
local lu_factorize_bump, lu_build_factors = basiclu.lu_factorize_bump, basiclu.lu_build_factors
local lu_condest, lu_residual_test = basiclu.lu_condest, basiclu.lu_residual_test
local BASICLU_OK = basiclu.BASICLU_OK
local BASICLU_ERROR_argument_missing = basiclu.BASICLU_ERROR_argument_missing
local BASICLU_ERROR_invalid_call = basiclu.BASICLU_ERROR_invalid_call
local BASICLU_WARNING_singular_matrix = basiclu.BASICLU_WARNING_singular_matrix
local NO_TASK, SINGLETONS, SETUP_BUMP = basiclu.NO_TASK, basiclu.SINGLETONS, basiclu.SETUP_BUMP
local FACTORIZE_BUMP, BUILD_FACTORS = basiclu.FACTORIZE_BUMP, basiclu.BUILD_FACTORS

function basiclu.basiclu_factorize(istore, xstore, Li, Lx, Ui, Ux, Wi, Wx, Bbegin, Bend, Bi, Bx, c0ntinue)
    local this = {}
    local status
    local factor_cost

    status = lu_load(this, istore, xstore, Li, Lx, Ui, Ux, Wi, Wx)
    if status ~= BASICLU_OK then
        return status
    end

    if not (Li and Lx and Ui and Ux and Wi and Wx and Bbegin and Bend and Bi and Bx) then
        status = BASICLU_ERROR_argument_missing
        return lu_save(this, istore, xstore, status)
    end
    if not c0ntinue or c0ntinue == 0 then
        lu_reset(this)
        this.task = SINGLETONS
    end

    -- continue factorization
    local task = this.task
    if task ~= SINGLETONS and task ~= SETUP_BUMP and task ~= FACTORIZE_BUMP and task ~= BUILD_FACTORS then
        status = BASICLU_ERROR_invalid_call
        return lu_save(this, istore, xstore, status)
    end

    --
    -- Each of the following four parts of the factorization calls a routine
    -- lu_do_something() which may request reallocation. In this case return
    -- to the caller immediately, keeping the entry point in this.task.
    --

    -- singletons:
    if task <= SINGLETONS then
        this.task = SINGLETONS
        status = lu_singletons(this, Bbegin, Bend, Bi, Bx)
        if status ~= BASICLU_OK then
            return lu_save(this, istore, xstore, status)
        end
    end

    -- setup_bump:
    if task <= SETUP_BUMP then
        this.task = SETUP_BUMP
        status = lu_setup_bump(this, Bbegin, Bend, Bi, Bx)
        if status ~= BASICLU_OK then
            return lu_save(this, istore, xstore, status)
        end
    end

    -- factorize_bump:
    if task <= FACTORIZE_BUMP then
        this.task = FACTORIZE_BUMP
        status = lu_factorize_bump(this)
        if status ~= BASICLU_OK then
            return lu_save(this, istore, xstore, status)
        end
    end

    -- build_factors:
    this.task = BUILD_FACTORS
    status = lu_build_factors(this)
    if status ~= BASICLU_OK then
        return lu_save(this, istore, xstore, status)
    end

    -- factorization successfully finished
    this.task               = NO_TASK
    this.nupdate            =  0 -- make factorization valid
    this.ftran_for_update   = -1
    this.btran_for_update   = -1
    this.nfactorize         = this.nfactorize + 1

    this.condestL, this.normL, this.normestLinv = lu_condest(this.m, istore, this.Lbegin, this.Lindex,
        this.Lvalue, nil, 0, istore, this.p, 0, xstore, this.work1)
    this.condestU, this.normU, this.normestUinv = lu_condest(this.m, istore, this.Ubegin, this.Uindex,
        this.Uvalue, xstore, this.row_pivot, istore, this.p, 1, xstore, this.work1)

    -- measure numerical stability of the factorization
    lu_residual_test(this, Bbegin, Bend, Bi, Bx)

    --
    -- factor_cost is a deterministic measure of the factorization cost.
    -- The parameters have been adjusted such that (on my computer)
    -- 1e-6 * factor_cost =~ time_factorize.
    --
    -- update_cost measures the accumulated cost of updates/solves compared
    -- to the last factorization. It is computed from
    --
    --   update_cost = update_cost_numer / update_cost_denom.
    --
    -- update_cost_denom is fixed here.
    -- update_cost_numer is zero here and increased by solves/updates.
    --
    factor_cost =
        0.04 * this.m +
        0.07 * this.matrix_nz +
        0.20 * this.bump_nz +
        0.20 * this.nsearch_pivot +
        0.008 * this.factor_flops

    this.update_cost_denom = factor_cost * 250

    if this.rank < this.m then
        status = BASICLU_WARNING_singular_matrix
    end

    -- return_to_caller:
    return lu_save(this, istore, xstore, status)
end
