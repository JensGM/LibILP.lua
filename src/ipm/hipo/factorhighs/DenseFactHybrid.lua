-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/DenseFactHybrid.cpp (declared in DenseFact.h), HiGHS 1.16.0. MIT licence.
--
-- Pointers are a table and an offset (see CallAndTimeBlas.lua); a null pointer
-- is a nil table:
--   denseFactFH(format, n, k, A, A_offset, B, B_offset, pivot_sign, pivot_sign_offset,
--               thresh, totalreg, totalreg_offset, swaps, swaps_offset,
--               pivot_2x2, pivot_2x2_offset, data, options)
--   denseFactFP2FH(A, A_offset, nrow, ncol, nb, data)
-- format is the one-letter string "P" or "H".
--
-- Names:
-- denseFact:
-- - K : factorisation kernel for diagonal blocks
-- - F : blocked factorisation in full format
-- - FP: blocked factorisation in format FP
-- - FH : blocked factorisation in "hybrid formats"
--
-- Formats used:
-- - F : Full format
-- - P : lower Packed format
-- - FP: lower Packed format with Full diagonal blocks
-- - H : lower-blocked-Hybrid format
-- - FH: lower-blocked-Hybrid format with Full diagonal blocks
--
-- F, P do not use blocks. FP, H, FH use blocks.
-- Blocks are always blocks of columns.
-- F, P store by columns.
-- FP stores by columns within the blocks. H, FH store by rows within the blocks.
local H = LibILP.highs
local Hipo = H.Hipo

local vecNew = H.vecNew
local math_abs, math_min = math.abs, math.min

-- C++ integer division of two Int (truncates toward zero)
local function idiv(a, b)
    local q = a / b
    if q >= 0 then return math.floor(q) end
    return math.ceil(q)
end

local cmax = H.stdmax -- (NaN-safe in the game: util/HighsVec)

-- Factorisation with "hybrid formats".

function Hipo.denseFactFH(format, n, k, A, Ao, B, Bo, pivot_sign, pso, thresh, totalreg, tro, swaps, so, pivot_2x2,
                          p2o, data, options)
    -- ===========================================================================
    -- Partial blocked factorisation
    -- Matrix A is in format FH
    -- Matrix B is in format FP, if format == 'P'
    --                       FH, if format == 'H'
    -- BLAS calls: dcopy, dscal, daxpy, dgemm, dtrsm
    -- ===========================================================================
    local callAndTime_dtrsm, callAndTime_dcopy, callAndTime_dscal, callAndTime_daxpy, callAndTime_dgemm =
        Hipo.callAndTime_dtrsm, Hipo.callAndTime_dcopy, Hipo.callAndTime_dscal, Hipo.callAndTime_daxpy,
        Hipo.callAndTime_dgemm
    local dgemmParallel = Hipo.dgemmParallel

    -- check input
    if n < 0 or k < 0 or not A or (k < n and not B) then return Hipo.kRetInvalidInput end

    -- quick return
    if n == 0 then return Hipo.kRetOk end

    local nb = options.nb

    -- number of blocks of columns
    local n_blocks = idiv(k - 1, nb) + 1

    -- start of diagonal blocks
    local diag_start = vecNew(n_blocks, 0)
    Hipo.getDiagStart(n, k, nb, n_blocks, diag_start)

    -- size of blocks
    local diag_size = nb * nb
    local full_size = nb * nb

    -- buffer for copy of block column
    local T = vecNew(n * nb, 0.0)

    -- number of rows/columns in the Schur complement
    local ns = n - k

    -- number of blocks in Schur complement
    local s_blocks = idiv(ns - 1, nb) + 1

    -- buffer for full-format of block of columns of Schur complement
    local schur_buf = { n = 0 }
    if format == "P" then schur_buf = vecNew(ns * nb, 0.0) end

    -- ===========================================================================
    -- LOOP OVER BLOCKS
    -- ===========================================================================
    for j = 0, n_blocks - 1 do
        H.tick() -- (the port's yield point)
        -- j is the index of the block column

        -- jb is the number of columns
        local jb = math_min(nb, k - nb * j)

        -- size of current block could be smaller than diag_size and full_size
        local this_diag_size = jb * jb
        local this_full_size = nb * jb

        -- diagonal block j
        local D = Ao + diag_start[j]

        -- number of rows left below block j
        local M = n - nb * j - jb

        -- block of columns below diagonal block j
        local R_pos = diag_start[j] + this_diag_size
        local R = Ao + R_pos

        -- ===========================================================================
        -- FACTORISE DIAGONAL BLOCK
        -- ===========================================================================
        local max_in_R = -1.0
        if jb == 1 then
            for i = 0, M * jb - 1 do
                max_in_R = cmax(max_in_R, math_abs(A[R + i]))
            end
        end

        local regul_current = tro + j * nb
        -- std::vector<Int> pivot_sign_current: a copy of the signs of the block
        local pivot_sign_current = vecNew(jb, 0)
        for i = 0, jb - 1 do pivot_sign_current[i] = pivot_sign[pso + j * nb + i] end
        local swaps_current = so + j * nb
        local pivot_2x2_current = p2o + j * nb
        local info = Hipo.denseFactK("U", jb, A, D, jb, pivot_sign_current, 0, thresh, totalreg, regul_current,
            swaps, swaps_current, pivot_2x2, pivot_2x2_current, data, options)
        if info ~= 0 then return info end

        if options.pivoting then
            -- swap columns in R
            Hipo.applySwaps(swaps, swaps_current, M, jb, A, R, data)

            -- unswap regularisation, to keep it with original ordering
            Hipo.permuteWithSwaps(totalreg, regul_current, swaps, swaps_current, jb, true)
        end

        if M > 0 then
            -- ===========================================================================
            -- SOLVE COLUMNS
            -- ===========================================================================
            -- solve block R with D
            callAndTime_dtrsm("L", "U", "T", "U", jb, M, 1.0, A, D, jb, A, R, jb, data)

            -- make copy of partially solved columns
            callAndTime_dcopy(jb * M, A, R, 1, T, 0, 1, data)

            -- solve block R with pivots
            local step = 1
            local col = 0
            while col < jb do
                if pivot_2x2[pivot_2x2_current + col] == 0.0 then
                    -- 1x1 pivots
                    step = 1
                    callAndTime_dscal(M, A[D + col + jb * col], A, R + col, jb, data)
                else
                    -- 2x2 pivots
                    step = 2

                    -- columns affected
                    local c1 = R + col
                    local c2 = R + col + 1

                    -- inverse of 2x2 pivot
                    local i_d1 = A[D + col + jb * col]
                    local i_d2 = A[D + col + 1 + jb * (col + 1)]
                    local i_off = pivot_2x2[pivot_2x2_current + col]

                    -- copy of original col1
                    local c1_temp = vecNew(M, 0.0)
                    callAndTime_dcopy(M, A, c1, jb, c1_temp, 0, 1, data)

                    -- solve col and col+1
                    callAndTime_dscal(M, i_d1, A, c1, jb, data)
                    callAndTime_daxpy(M, i_off, A, c2, jb, A, c1, jb, data)
                    callAndTime_dscal(M, i_d2, A, c2, jb, data)
                    callAndTime_daxpy(M, i_off, c1_temp, 0, 1, A, c2, jb, data)
                end
                col = col + step
            end

            -- ===========================================================================
            -- UPDATE FRONTAL
            -- ===========================================================================
            local offset = 0

            -- go through remaining blocks of columns
            for jj = j + 1, n_blocks - 1 do
                H.tick() -- (the port's yield point)
                -- number of columns in block jj
                local col_jj = math_min(nb, k - nb * jj)

                -- number of rows in block jj
                local row_jj = n - nb * jj

                local P = offset
                local Q = Ao + diag_start[jj]
                local Rjj = R + offset

                -- perform gemm (potentially) in parallel
                if options.parallel_node then
                    dgemmParallel(T, P, A, Rjj, A, Q, col_jj, jb, row_jj, nb, 1.0, data)
                else
                    callAndTime_dgemm("T", "N", col_jj, row_jj, jb, -1.0, T, P, jb, A, Rjj, jb, 1.0, A, Q, col_jj,
                        data)
                end

                offset = offset + jb * col_jj
            end

            -- ===========================================================================
            -- UPDATE SCHUR COMPLEMENT
            -- ===========================================================================
            if k < n then
                local B_offset = 0

                -- go through blocks of columns of the Schur complement
                for sb = 0, s_blocks - 1 do
                    -- number of rows of the block
                    local nrow = ns - nb * sb

                    -- number of columns of the block
                    local ncol = math_min(nb, nrow)

                    local P = offset
                    local Qt, Q
                    if format == "P" then
                        Qt, Q = schur_buf, 0
                    else
                        Qt, Q = B, Bo + B_offset
                    end
                    local Rjj = R + offset

                    -- beta is 0 to avoid initialising schur_buf if format=='P'
                    local beta = format == "P" and 0.0 or 1.0

                    -- perform gemm (potentially) in parallel
                    if options.parallel_node then
                        dgemmParallel(T, P, A, Rjj, Qt, Q, ncol, jb, nrow, nb, beta, data)
                    else
                        callAndTime_dgemm("T", "N", ncol, nrow, jb, -1.0, T, P, jb, A, Rjj, jb, beta, Qt, Q, ncol,
                            data)
                    end

                    if format == "P" then
                        -- schur_buf contains Schur complement in hybrid format (with full
                        -- diagonal blocks). Store it by columns in B (with full diagonal
                        -- blocks).
                        for buf_row = 0, nrow - 1 do
                            local N = ncol
                            callAndTime_daxpy(N, 1.0, schur_buf, buf_row * ncol, 1, B, Bo + B_offset + buf_row,
                                nrow, data)
                        end
                    end

                    B_offset = B_offset + nrow * ncol
                    offset = offset + jb * ncol
                end
            end
        end
    end

    return Hipo.kRetOk
end

function Hipo.denseFactFP2FH(A, Ao, nrow, ncol, nb, data)
    -- ===========================================================================
    -- Packed to Hybrid conversion
    -- Matrix A on  input is in format FP
    -- Matrix A on output is in format FH
    -- BLAS calls: dcopy
    -- ===========================================================================
    local callAndTime_dcopy = Hipo.callAndTime_dcopy

    local buf = vecNew(nrow * nb, 0.0)

    local startAtoBuf = 0
    local startBuftoA = 0

    for k = 0, idiv(ncol - 1, nb) do
        -- Number of columns in the block. Can be smaller than nb for last block.
        local block_size = math_min(nb, ncol - k * nb)

        -- Number of rows in the block
        local row_size = nrow - k * nb

        -- Copy block into buf
        callAndTime_dcopy(row_size * block_size, A, Ao + startAtoBuf, 1, buf, 0, 1, data)
        startAtoBuf = startAtoBuf + row_size * block_size

        -- Copy columns back into A, row by row.
        -- One call of dcopy_ for each row of the block of columns.
        for i = 0, row_size - 1 do
            local N = block_size
            callAndTime_dcopy(N, buf, i, row_size, A, Ao + startBuftoA, 1, data)
            startBuftoA = startBuftoA + N
        end
    end

    return Hipo.kRetOk
end
