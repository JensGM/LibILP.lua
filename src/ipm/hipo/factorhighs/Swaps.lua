-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/Swaps.cpp and Swaps.h, HiGHS 1.16.0. MIT licence.
--
-- Pointers are a table and an offset (see CallAndTimeBlas.lua):
--   permuteWithSwaps(x, x_offset, swaps, swaps_offset, n [, reverse])
--   swapCols(uplo, n, A, A_offset, lda, i, j, swaps, swaps_offset, sign, sign_offset, data)
--   applySwaps(swaps, swaps_offset, nrow, ncol, R, R_offset, data)
local H = LibILP.highs
local Hipo = H.Hipo

function Hipo.permuteWithSwaps(x, xo, swaps, so, n, reverse)
    -- Apply swaps to vector x of length n

    if not reverse then
        -- apply the swaps in forward order
        for i = 0, n - 1 do
            local si = swaps[so + i]
            if si ~= i then x[xo + i], x[xo + si] = x[xo + si], x[xo + i] end
        end
    else
        -- apply the swaps in backward order
        for i = n - 1, 0, -1 do
            local si = swaps[so + i]
            if si ~= i then x[xo + i], x[xo + si] = x[xo + si], x[xo + i] end
        end
    end
end

function Hipo.swapCols(uplo, n, A, Ao, lda, i, j, swaps, so, sign, sgo, data)
    -- Exchange rows/cols i and j of symmetric matrix A
    local callAndTime_dswap = Hipo.callAndTime_dswap

    -- make sure that i < j
    if i == j then return end
    if i > j then i, j = j, i end

    -- swap diagonal elements
    A[Ao + i + i * lda], A[Ao + j + j * lda] = A[Ao + j + j * lda], A[Ao + i + i * lda]

    -- swap rest of rows/cols
    if uplo == "L" then
        callAndTime_dswap(i, A, Ao + i, lda, A, Ao + j, lda, data)
        callAndTime_dswap(n - j - 1, A, Ao + j + 1 + i * lda, 1, A, Ao + j + 1 + j * lda, 1, data)
        callAndTime_dswap(j - i - 1, A, Ao + i + 1 + i * lda, 1, A, Ao + j + (i + 1) * lda, lda, data)
    else
        callAndTime_dswap(i, A, Ao + i * lda, 1, A, Ao + j * lda, 1, data)
        callAndTime_dswap(n - j - 1, A, Ao + i + (j + 1) * lda, lda, A, Ao + j + (j + 1) * lda, lda, data)
        callAndTime_dswap(j - i - 1, A, Ao + i + (i + 1) * lda, lda, A, Ao + i + 1 + j * lda, 1, data)
    end

    -- swap pivot sign
    sign[sgo + i], sign[sgo + j] = sign[sgo + j], sign[sgo + i]

    -- keep track of order of swaps
    swaps[so + i] = j

    data:countSwap()
end

function Hipo.applySwaps(swaps, so, nrow, ncol, R, Ro, data)
    -- apply the column swaps to block R
    for i = 0, ncol - 1 do
        if swaps[so + i] ~= i then
            -- swap col i and col swaps[i]
            Hipo.callAndTime_dswap(nrow, R, Ro + i, ncol, R, Ro + swaps[so + i], ncol, data)
        end
    end
end
