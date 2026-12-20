-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/basiclu_initialize.c and basiclu_initialize.h, HiGHS 1.16.0.
-- MIT licence. BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
--   status = basiclu.basiclu_initialize(m, istore, xstore)
--
-- Initialize istore, xstore to a BASICLU instance for matrices of dimension m. istore and
-- xstore are zero-based tables of length BASICLU_SIZE_ISTORE_1 + BASICLU_SIZE_ISTORE_M * m
-- and BASICLU_SIZE_XSTORE_1 + BASICLU_SIZE_XSTORE_M * m, all entries set (zero will do).
-- The full description of the arguments and of the entries of xstore kept up to date is in
-- basiclu_initialize.h.
local H = LibILP.highs
local basiclu = H.basiclu

local lu_initialize = basiclu.lu_initialize

function basiclu.basiclu_initialize(m, istore, xstore)
    if not istore or not xstore then
        return basiclu.BASICLU_ERROR_argument_missing
    end
    if m <= 0 then
        return basiclu.BASICLU_ERROR_invalid_argument
    end

    lu_initialize(m, istore, xstore)
    return basiclu.BASICLU_OK
end
