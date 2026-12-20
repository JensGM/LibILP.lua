-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_initialize.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
local H = LibILP.highs
local basiclu = H.basiclu

local lu_load, lu_reset, lu_save = basiclu.lu_load, basiclu.lu_reset, basiclu.lu_save
local BASICLU_HASH = basiclu.BASICLU_HASH
local BASICLU_OK = basiclu.BASICLU_OK

--
-- lu_initialize()
--
-- Make @istore, @xstore a BASICLU instance. Set parameters to defaults and
-- initialize global counters. Reset instance for a fresh factorization.
--
function basiclu.lu_initialize(m, istore, xstore)
    local this = {}

    -- set constant entries
    istore[0]                                       = BASICLU_HASH
    xstore[0]                                       = BASICLU_HASH
    xstore[basiclu.BASICLU_DIM]                     = m

    -- set default parameters
    xstore[basiclu.BASICLU_MEMORYL]                 = 0
    xstore[basiclu.BASICLU_MEMORYU]                 = 0
    xstore[basiclu.BASICLU_MEMORYW]                 = 0
    xstore[basiclu.BASICLU_DROP_TOLERANCE]          = 1e-20
    xstore[basiclu.BASICLU_ABS_PIVOT_TOLERANCE]     = 1e-14
    xstore[basiclu.BASICLU_REL_PIVOT_TOLERANCE]     = 0.1
    xstore[basiclu.BASICLU_BIAS_NONZEROS]           = 1
    xstore[basiclu.BASICLU_MAXN_SEARCH_PIVOT]       = 3
    xstore[basiclu.BASICLU_PAD]                     = 4
    xstore[basiclu.BASICLU_STRETCH]                 = 0.3
    xstore[basiclu.BASICLU_COMPRESSION_THRESHOLD]   = 0.5
    xstore[basiclu.BASICLU_SPARSE_THRESHOLD]        = 0.05
    xstore[basiclu.BASICLU_REMOVE_COLUMNS]          = 0
    xstore[basiclu.BASICLU_SEARCH_ROWS]             = 1
    xstore[basiclu.BASICLU_TIME_START]              = 0
    xstore[basiclu.BASICLU_TIME_LIMIT]              = basiclu.LU_DOUBLE_INFINITY

    -- initialize global counters
    xstore[basiclu.BASICLU_NFACTORIZE]              = 0
    xstore[basiclu.BASICLU_NUPDATE_TOTAL]           = 0
    xstore[basiclu.BASICLU_NFORREST_TOTAL]          = 0
    xstore[basiclu.BASICLU_NSYMPERM_TOTAL]          = 0
    xstore[basiclu.BASICLU_TIME_FACTORIZE_TOTAL]    = 0
    xstore[basiclu.BASICLU_TIME_SOLVE_TOTAL]        = 0
    xstore[basiclu.BASICLU_TIME_UPDATE_TOTAL]       = 0

    -- lu_reset() and lu_save() initializes the remaining slots
    lu_load(this, istore, xstore, nil, nil, nil, nil, nil, nil)
    lu_reset(this)
    lu_save(this, istore, xstore, BASICLU_OK)
end
