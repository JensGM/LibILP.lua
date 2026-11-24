-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_internal.c and lu_internal.h, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- Functions to load/save/reset struct lu objects
--
-- struct lu
--
--    This data structure provides access to istore, xstore.
--
--    lu_* routines do not access istore, xstore directly. Instead, they operate
--    on a struct lu object. Scalar quantities stored in istore, xstore are copied
--    to a struct lu object by lu_load() and copied back by lu_save(). Subarrays
--    of istore, xstore and the user arrays Li, Lx, Ui, Ux, Wi, Wx are aliased by
--    pointers in struct lu.
--
-- In the port struct lu is a plain table with the C field names, made by lu_load. It also
-- holds this.istore and this.xstore; its pointers into them are offsets (see basiclu.lua):
--
--    /* user parameters, not modified */
--    Lmem, Umem, Wmem, droptol, abstol, reltol, nzbias, maxsearch, pad, stretch,
--    compress_thres, sparse_thres, search_rows, basiclu_time_start, basiclu_time_limit
--
--    /* user readable */
--    m, addmemL, addmemU, addmemW, nupdate, nforrest, nfactorize, nupdate_total,
--    nforrest_total, nsymperm_total, Lnz (nz in L excluding diagonal), Unz (nz in U excluding
--    diagonal), Rnz (nz in update etas excluding diagonal), min_pivot, max_pivot, max_eta,
--    update_cost_numer, update_cost_denom, time_factorize, time_solve, time_update,
--    time_factorize_total, time_solve_total, time_update_total, Lflops, Uflops, Rflops,
--    condestL, condestU, normL, normU, normestLinv, normestUinv, onenorm, infnorm (1-norm and
--    inf-norm of matrix after fresh factorization with dependent cols replaced), residual_test
--    (computed by lu_residual_test()), matrix_nz (nz in basis matrix when factorized), rank
--    (rank of basis matrix when factorized), bump_size, bump_nz, nsearch_pivot (# rows/cols
--    searched for pivot), nexpand (# rows/cols expanded in factorize), ngarbage (# garbage
--    collections in factorize), factor_flops (# flops in factorize), time_singletons,
--    time_search_pivot, time_elim_pivot, pivot_error (error estimate for pivot in last update)
--
--    /* private */
--    task (the part of factorization in progress), pivot_row (chosen pivot row), pivot_col
--    (chosen pivot column), ftran_for_update (>= 0 if FTRAN prepared for update),
--    btran_for_update (>= 0 if BTRAN prepared for update), marker (see @marked, below),
--    pivotlen (length of @pivotcol, @pivotrow; <= 2*m), rankdef (# columns removed from active
--    submatrix because maximum was 0 or < abstol), min_colnz (colcount lists 1..min_colnz-1
--    are empty), min_rownz (rowcount lists 1..min_rownz-1 are empty)
--
--    /* aliases to user arrays */
--    Lindex, Uindex, Windex, Lvalue, Uvalue, Wvalue
--
--    /*
--     * pointers into istore
--     *
--     * When two declaration lists are on one line, then the arrays from the
--     * second list share memory with the array from the first list. The arrays
--     * from the first lists are used during factorization, the arrays from the
--     * second lists are used during solves/updates.
--     */
--
--    /* documented in lu_singletons.c, lu_setup_bump.c, lu_build_factors.c */
--    colcount_flink;     pivotcol;
--    colcount_blink;     pivotrow;
--    rowcount_flink;     Rbegin, eta_row;
--    rowcount_blink;     iwork1;
--    Wbegin;             Lbegin;    /* + Wbegin reused */
--    Wend;               Ltbegin;   /* + Wend   reused */
--    Wflink;             Ltbegin_p; /* + Wflink reused */
--    Wblink;             p;         /* + Wblink reused */
--    pinv;               pmap;
--    qinv;               qmap;
--    Lbegin_p;           /* Lbegin_p reused */
--    Ubegin;             /* Ubegin   reused */
--
--    iwork0;             marked;
--    /* iwork0: size m workspace, zeroed */
--    /* marked: size m workspace, 0 <= marked[i] <= @marker */
--
--    /* pointers into xstore */
--    work0;              /* size m workspace, zeroed */
--    work1;              /* size m workspace, uninitialized */
--    col_pivot;          /* pivot elements by column index */
--    row_pivot;          /* pivot elements by row index */
local H = LibILP.highs
local basiclu = H.basiclu

local trunc, fmin = basiclu.trunc, basiclu.fmin
local LU_INT_MAX = basiclu.LU_INT_MAX
local BASICLU_HASH = basiclu.BASICLU_HASH
local BASICLU_OK = basiclu.BASICLU_OK
local BASICLU_ERROR_invalid_store = basiclu.BASICLU_ERROR_invalid_store
local NO_TASK = basiclu.NO_TASK

-- The indices into xstore, in one table (as locals they would be more upvalues than a Lua
-- function may have): the public ones of basiclu.lua, and the private entries in xstore.
local B = {}
for name, value in pairs(basiclu) do
    if type(value) == "number" and name:find("^BASICLU_") then B[name] = value end
end
B.BASICLU_TASK = 256
B.BASICLU_FTCOLUMN_IN = 257
B.BASICLU_FTCOLUMN_OUT = 258
B.BASICLU_PIVOT_ROW = 259
B.BASICLU_PIVOT_COL = 260
B.BASICLU_MIN_COLNZ = 262
B.BASICLU_MIN_ROWNZ = 263
B.BASICLU_MARKER = 266
B.BASICLU_UPDATE_COST_NUMER = 267
B.BASICLU_UPDATE_COST_DENOM = 268
B.BASICLU_PIVOTLEN = 269

-- ==========================================================================
-- lu_load
--
-- Initialize @this from @istore, @xstore if these are a valid BASICLU
-- instance. The remaining arguments are copied only and can be NULL.
--
-- Return BASICLU_OK or BASICLU_ERROR_invalid_store
-- ==========================================================================

function basiclu.lu_load(this, istore, xstore, Li, Lx, Ui, Ux, Wi, Wx)
    local m, iptr, xptr

    if not istore or istore[0] ~= BASICLU_HASH or
        not xstore or xstore[0] ~= BASICLU_HASH then
        return BASICLU_ERROR_invalid_store
    end

    -- Not in the C: the tables the offsets below point into.
    this.istore = istore
    this.xstore = xstore

    -- user parameters
    this.Lmem                  = trunc(xstore[B.BASICLU_MEMORYL])
    this.Umem                  = trunc(xstore[B.BASICLU_MEMORYU])
    this.Wmem                  = trunc(xstore[B.BASICLU_MEMORYW])
    this.droptol               = xstore[B.BASICLU_DROP_TOLERANCE]
    this.abstol                = xstore[B.BASICLU_ABS_PIVOT_TOLERANCE]
    this.reltol                = xstore[B.BASICLU_REL_PIVOT_TOLERANCE]
    this.reltol                = fmin(this.reltol, 1.0)
    this.nzbias                = trunc(xstore[B.BASICLU_BIAS_NONZEROS])
    this.maxsearch             = trunc(xstore[B.BASICLU_MAXN_SEARCH_PIVOT])
    this.pad                   = trunc(xstore[B.BASICLU_PAD])
    this.stretch               = xstore[B.BASICLU_STRETCH]
    this.compress_thres        = xstore[B.BASICLU_COMPRESSION_THRESHOLD]
    this.sparse_thres          = xstore[B.BASICLU_SPARSE_THRESHOLD]
    this.search_rows           = xstore[B.BASICLU_SEARCH_ROWS] ~= 0 and 1 or 0
    this.basiclu_time_start    = xstore[B.BASICLU_TIME_START]
    this.basiclu_time_limit    = xstore[B.BASICLU_TIME_LIMIT]

    -- user readable
    m                          = trunc(xstore[B.BASICLU_DIM])
    this.m                     = m
    this.addmemL               = 0
    this.addmemU               = 0
    this.addmemW               = 0

    this.nupdate               = trunc(xstore[B.BASICLU_NUPDATE])
    this.nforrest              = trunc(xstore[B.BASICLU_NFORREST])
    this.nfactorize            = trunc(xstore[B.BASICLU_NFACTORIZE])
    this.nupdate_total         = trunc(xstore[B.BASICLU_NUPDATE_TOTAL])
    this.nforrest_total        = trunc(xstore[B.BASICLU_NFORREST_TOTAL])
    this.nsymperm_total        = trunc(xstore[B.BASICLU_NSYMPERM_TOTAL])
    this.Lnz                   = trunc(xstore[B.BASICLU_LNZ])
    this.Unz                   = trunc(xstore[B.BASICLU_UNZ])
    this.Rnz                   = trunc(xstore[B.BASICLU_RNZ])
    this.min_pivot             = xstore[B.BASICLU_MIN_PIVOT]
    this.max_pivot             = xstore[B.BASICLU_MAX_PIVOT]
    this.max_eta               = xstore[B.BASICLU_MAX_ETA]
    this.update_cost_numer     = xstore[B.BASICLU_UPDATE_COST_NUMER]
    this.update_cost_denom     = xstore[B.BASICLU_UPDATE_COST_DENOM]
    this.time_factorize        = xstore[B.BASICLU_TIME_FACTORIZE]
    this.time_solve            = xstore[B.BASICLU_TIME_SOLVE]
    this.time_update           = xstore[B.BASICLU_TIME_UPDATE]
    this.time_factorize_total  = xstore[B.BASICLU_TIME_FACTORIZE_TOTAL]
    this.time_solve_total      = xstore[B.BASICLU_TIME_SOLVE_TOTAL]
    this.time_update_total     = xstore[B.BASICLU_TIME_UPDATE_TOTAL]
    this.Lflops                = trunc(xstore[B.BASICLU_LFLOPS])
    this.Uflops                = trunc(xstore[B.BASICLU_UFLOPS])
    this.Rflops                = trunc(xstore[B.BASICLU_RFLOPS])
    this.condestL              = xstore[B.BASICLU_CONDEST_L]
    this.condestU              = xstore[B.BASICLU_CONDEST_U]
    this.normL                 = xstore[B.BASICLU_NORM_L]
    this.normU                 = xstore[B.BASICLU_NORM_U]
    this.normestLinv           = xstore[B.BASICLU_NORMEST_LINV]
    this.normestUinv           = xstore[B.BASICLU_NORMEST_UINV]
    this.onenorm               = xstore[B.BASICLU_MATRIX_ONENORM]
    this.infnorm               = xstore[B.BASICLU_MATRIX_INFNORM]
    this.residual_test         = xstore[B.BASICLU_RESIDUAL_TEST]

    this.matrix_nz             = trunc(xstore[B.BASICLU_MATRIX_NZ])
    this.rank                  = trunc(xstore[B.BASICLU_RANK])
    this.bump_size             = trunc(xstore[B.BASICLU_BUMP_SIZE])
    this.bump_nz               = trunc(xstore[B.BASICLU_BUMP_NZ])
    this.nsearch_pivot         = trunc(xstore[B.BASICLU_NSEARCH_PIVOT])
    this.nexpand               = trunc(xstore[B.BASICLU_NEXPAND])
    this.ngarbage              = trunc(xstore[B.BASICLU_NGARBAGE])
    this.factor_flops          = trunc(xstore[B.BASICLU_FACTOR_FLOPS])
    this.time_singletons       = xstore[B.BASICLU_TIME_SINGLETONS]
    this.time_search_pivot     = xstore[B.BASICLU_TIME_SEARCH_PIVOT]
    this.time_elim_pivot       = xstore[B.BASICLU_TIME_ELIM_PIVOT]

    this.pivot_error           = xstore[B.BASICLU_PIVOT_ERROR]

    -- private
    this.task                  = trunc(xstore[B.BASICLU_TASK])
    this.pivot_row             = trunc(xstore[B.BASICLU_PIVOT_ROW])
    this.pivot_col             = trunc(xstore[B.BASICLU_PIVOT_COL])
    this.ftran_for_update      = trunc(xstore[B.BASICLU_FTCOLUMN_IN])
    this.btran_for_update      = trunc(xstore[B.BASICLU_FTCOLUMN_OUT])
    this.marker                = trunc(xstore[B.BASICLU_MARKER])
    this.pivotlen              = trunc(xstore[B.BASICLU_PIVOTLEN])
    this.rankdef               = trunc(xstore[B.BASICLU_RANKDEF])
    this.min_colnz             = trunc(xstore[B.BASICLU_MIN_COLNZ])
    this.min_rownz             = trunc(xstore[B.BASICLU_MIN_ROWNZ])

    -- aliases to user arrays
    this.Lindex = Li; this.Lvalue = Lx
    this.Uindex = Ui; this.Uvalue = Ux
    this.Windex = Wi; this.Wvalue = Wx

    -- partition istore for factorize
    iptr = 1
    this.colcount_flink        = iptr; iptr = iptr + 2 * m + 2
    this.colcount_blink        = iptr; iptr = iptr + 2 * m + 2
    this.rowcount_flink        = iptr; iptr = iptr + 2 * m + 2
    this.rowcount_blink        = iptr; iptr = iptr + 2 * m + 2
    this.Wbegin                = iptr; iptr = iptr + 2 * m + 1
    this.Wend                  = iptr; iptr = iptr + 2 * m + 1
    this.Wflink                = iptr; iptr = iptr + 2 * m + 1
    this.Wblink                = iptr; iptr = iptr + 2 * m + 1
    this.pinv                  = iptr; iptr = iptr + m
    this.qinv                  = iptr; iptr = iptr + m
    this.Lbegin_p              = iptr; iptr = iptr + m + 1
    this.Ubegin                = iptr; iptr = iptr + m + 1
    this.iwork0                = iptr; iptr = iptr + m

    -- share istore memory for solve/update
    this.pivotcol              = this.colcount_flink
    this.pivotrow              = this.colcount_blink
    this.Rbegin                = this.rowcount_flink
    this.eta_row               = this.rowcount_flink + m + 1
    this.iwork1                = this.rowcount_blink
    this.Lbegin                = this.Wbegin + m + 1
    this.Ltbegin               = this.Wend + m + 1
    this.Ltbegin_p             = this.Wflink + m + 1
    this.p                     = this.Wblink + m + 1
    this.pmap                  = this.pinv
    this.qmap                  = this.qinv
    this.marked                = this.iwork0

    -- partition xstore for factorize and update
    xptr = 512
    this.work0                 = xptr; xptr = xptr + m
    this.work1                 = xptr; xptr = xptr + m
    this.col_pivot             = xptr; xptr = xptr + m
    this.row_pivot             = xptr; xptr = xptr + m

    --
    -- Reset @marked if increasing @marker by four causes overflow.
    --
    if this.marker > LU_INT_MAX - 4 then
        local marked = this.marked
        for i = 0, m - 1 do istore[marked + i] = 0 end
        this.marker = 0
    end

    --
    -- One past the final position in @Wend must hold the file size.
    -- The file has 2*m lines while factorizing and m lines otherwise.
    --
    if this.nupdate >= 0 then
        istore[this.Wend + m] = this.Wmem
    else
        istore[this.Wend + 2 * m] = this.Wmem
    end

    return BASICLU_OK
end

-- ==========================================================================
-- lu_save
--
-- Copy scalar entries (except for user parameters) from @this to @istore,
-- @xstore. Store status code.
--
-- Return @status
-- ==========================================================================

function basiclu.lu_save(this, istore, xstore, status)
    -- user readable
    xstore[B.BASICLU_STATUS]                  = status
    xstore[B.BASICLU_ADD_MEMORYL]             = this.addmemL
    xstore[B.BASICLU_ADD_MEMORYU]             = this.addmemU
    xstore[B.BASICLU_ADD_MEMORYW]             = this.addmemW

    xstore[B.BASICLU_NUPDATE]                 = this.nupdate
    xstore[B.BASICLU_NFORREST]                = this.nforrest
    xstore[B.BASICLU_NFACTORIZE]              = this.nfactorize
    xstore[B.BASICLU_NUPDATE_TOTAL]           = this.nupdate_total
    xstore[B.BASICLU_NFORREST_TOTAL]          = this.nforrest_total
    xstore[B.BASICLU_NSYMPERM_TOTAL]          = this.nsymperm_total
    xstore[B.BASICLU_LNZ]                     = this.Lnz
    xstore[B.BASICLU_UNZ]                     = this.Unz
    xstore[B.BASICLU_RNZ]                     = this.Rnz
    xstore[B.BASICLU_MIN_PIVOT]               = this.min_pivot
    xstore[B.BASICLU_MAX_PIVOT]               = this.max_pivot
    xstore[B.BASICLU_MAX_ETA]                 = this.max_eta
    xstore[B.BASICLU_UPDATE_COST_NUMER]       = this.update_cost_numer
    xstore[B.BASICLU_UPDATE_COST_DENOM]       = this.update_cost_denom
    xstore[B.BASICLU_UPDATE_COST]             =
        this.update_cost_numer / this.update_cost_denom
    xstore[B.BASICLU_TIME_FACTORIZE]          = this.time_factorize
    xstore[B.BASICLU_TIME_SOLVE]              = this.time_solve
    xstore[B.BASICLU_TIME_UPDATE]             = this.time_update
    xstore[B.BASICLU_TIME_FACTORIZE_TOTAL]    = this.time_factorize_total
    xstore[B.BASICLU_TIME_SOLVE_TOTAL]        = this.time_solve_total
    xstore[B.BASICLU_TIME_UPDATE_TOTAL]       = this.time_update_total
    xstore[B.BASICLU_LFLOPS]                  = this.Lflops
    xstore[B.BASICLU_UFLOPS]                  = this.Uflops
    xstore[B.BASICLU_RFLOPS]                  = this.Rflops
    xstore[B.BASICLU_CONDEST_L]               = this.condestL
    xstore[B.BASICLU_CONDEST_U]               = this.condestU
    xstore[B.BASICLU_NORM_L]                  = this.normL
    xstore[B.BASICLU_NORM_U]                  = this.normU
    xstore[B.BASICLU_NORMEST_LINV]            = this.normestLinv
    xstore[B.BASICLU_NORMEST_UINV]            = this.normestUinv
    xstore[B.BASICLU_MATRIX_ONENORM]          = this.onenorm
    xstore[B.BASICLU_MATRIX_INFNORM]          = this.infnorm
    xstore[B.BASICLU_RESIDUAL_TEST]           = this.residual_test

    xstore[B.BASICLU_MATRIX_NZ]               = this.matrix_nz
    xstore[B.BASICLU_RANK]                    = this.rank
    xstore[B.BASICLU_BUMP_SIZE]               = this.bump_size
    xstore[B.BASICLU_BUMP_NZ]                 = this.bump_nz
    xstore[B.BASICLU_NSEARCH_PIVOT]           = this.nsearch_pivot
    xstore[B.BASICLU_NEXPAND]                 = this.nexpand
    xstore[B.BASICLU_NGARBAGE]                = this.ngarbage
    xstore[B.BASICLU_FACTOR_FLOPS]            = this.factor_flops
    xstore[B.BASICLU_TIME_SINGLETONS]         = this.time_singletons
    xstore[B.BASICLU_TIME_SEARCH_PIVOT]       = this.time_search_pivot
    xstore[B.BASICLU_TIME_ELIM_PIVOT]         = this.time_elim_pivot

    xstore[B.BASICLU_PIVOT_ERROR]             = this.pivot_error

    -- private
    xstore[B.BASICLU_TASK]                    = this.task
    xstore[B.BASICLU_PIVOT_ROW]               = this.pivot_row
    xstore[B.BASICLU_PIVOT_COL]               = this.pivot_col
    xstore[B.BASICLU_FTCOLUMN_IN]             = this.ftran_for_update
    xstore[B.BASICLU_FTCOLUMN_OUT]            = this.btran_for_update
    xstore[B.BASICLU_MARKER]                  = this.marker
    xstore[B.BASICLU_PIVOTLEN]                = this.pivotlen
    xstore[B.BASICLU_RANKDEF]                 = this.rankdef
    xstore[B.BASICLU_MIN_COLNZ]               = this.min_colnz
    xstore[B.BASICLU_MIN_ROWNZ]               = this.min_rownz

    return status
end

-- ==========================================================================
-- lu_reset
--
-- Reset @this for a new factorization. Invalidate current factorization.
-- ==========================================================================

function basiclu.lu_reset(this)
    -- user readable
    this.nupdate = -1 -- invalidate factorization
    this.nforrest = 0
    this.Lnz = 0
    this.Unz = 0
    this.Rnz = 0
    this.min_pivot = 0
    this.max_pivot = 0
    this.max_eta = 0
    this.update_cost_numer = 0
    this.update_cost_denom = 1
    this.time_factorize = 0
    this.time_solve = 0
    this.time_update = 0
    this.Lflops = 0
    this.Uflops = 0
    this.Rflops = 0
    this.condestL = 0
    this.condestU = 0
    this.normL = 0
    this.normU = 0
    this.normestLinv = 0
    this.normestUinv = 0
    this.onenorm = 0
    this.infnorm = 0
    this.residual_test = 0

    this.matrix_nz = 0
    this.rank = 0
    this.bump_size = 0
    this.bump_nz = 0
    this.nsearch_pivot = 0
    this.nexpand = 0
    this.ngarbage = 0
    this.factor_flops = 0
    this.time_singletons = 0
    this.time_search_pivot = 0
    this.time_elim_pivot = 0

    this.pivot_error = 0

    -- private
    this.task = NO_TASK
    this.pivot_row = -1
    this.pivot_col = -1
    this.ftran_for_update = -1
    this.btran_for_update = -1
    this.marker = 0
    this.pivotlen = 0
    this.rankdef = 0
    this.min_colnz = 1
    this.min_rownz = 1

    --
    -- One past the final position in @Wend must hold the file size.
    -- The file has 2*m lines during factorization.
    --
    this.istore[this.Wend + 2 * this.m] = this.Wmem

    --
    -- The integer workspace iwork0 must be zeroed for a new factorization.
    -- The double workspace work0 actually needs only be zeroed once in the
    -- initialization of xstore. However, it is easier and more consistent
    -- to do that here as well.
    --
    -- (The C zeroes work0 with m*sizeof(lu_int) bytes, the first half of it; all of it here.)
    local istore, xstore = this.istore, this.xstore
    local iwork0, work0 = this.iwork0, this.work0
    for i = 0, this.m - 1 do
        istore[iwork0 + i] = 0
        xstore[work0 + i] = 0
    end
end

-- double luTime(): the wall clock in seconds, through H.getWallTime() when the port has one,
-- otherwise 0 (then the time limit only stops a run when it is negative). It is read where
-- BASICLU checks its time limit, and that is where a long factorisation lets the game breathe:
-- H.tick() is called, its result ignored (as in HFactor; cancelling is the caller's to see).
function basiclu.luTime()
    H.tick()
    local clock = H.getWallTime
    if clock then return clock() end
    return 0
end
