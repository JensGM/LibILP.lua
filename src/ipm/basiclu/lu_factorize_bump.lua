-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_factorize_bump.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2019 ERGO-Code.
--
-- Bump factorization driver routine
local H = LibILP.highs
local basiclu = H.basiclu

local luTime = basiclu.luTime
local lu_markowitz, lu_pivot = basiclu.lu_markowitz, basiclu.lu_pivot
local lu_list_remove = basiclu.lu_list_remove
local BASICLU_OK = basiclu.BASICLU_OK
local BASICLU_WARNING_timeout = basiclu.BASICLU_WARNING_timeout

function basiclu.lu_factorize_bump(this)
    local I                 = this.istore
    local m                 = this.m
    local colcount_flink    = this.colcount_flink
    local colcount_blink    = this.colcount_blink
    local pinv              = this.pinv
    local qinv              = this.qinv
    local status = BASICLU_OK

    while this.rank + this.rankdef < m do
        --
        -- Find pivot element. Markowitz search need not be called if the
        -- previous call to lu_pivot() returned for reallocation. In this case
        -- this->pivot_col is valid.
        --
        if this.pivot_col < 0 then
            lu_markowitz(this)
        end

        if this.pivot_row < 0 then
            -- Eliminate empty column without choosing a pivot.
            lu_list_remove(I, colcount_flink, I, colcount_blink, this.pivot_col)
            this.pivot_col = -1
            this.rankdef = this.rankdef + 1
        else
            -- Eliminate pivot. This may require reallocation.
            status = lu_pivot(this)
            if status ~= BASICLU_OK then
                break
            end
            I[pinv + this.pivot_row] = this.rank
            I[qinv + this.pivot_col] = this.rank
            this.pivot_col = -1
            this.pivot_row = -1
            this.rank = this.rank + 1
        end
        -- Check for time-out every 20 passes
        if (this.rank + this.rankdef) % 20 == 0 and
            luTime() - this.basiclu_time_start > this.basiclu_time_limit then
            return BASICLU_WARNING_timeout
        end
    end
    return status
end
