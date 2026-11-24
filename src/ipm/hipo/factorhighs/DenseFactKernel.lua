-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/DenseFactKernel.cpp (declared in DenseFact.h), HiGHS 1.16.0. MIT licence.
--
-- Pointers are a table and an offset (see CallAndTimeBlas.lua):
--   denseFactK(uplo, n, A, A_offset, lda, pivot_sign, pivot_sign_offset, thresh,
--              totalreg, totalreg_offset, swaps, swaps_offset, pivot_2x2, pivot_2x2_offset,
--              data, options)
-- A null pointer is a nil table.
local H = LibILP.highs
local Hipo = H.Hipo

local math_abs = math.abs

-- std::max and std::min, which keep the first argument when a comparison
-- fails (NaN)
local cmax = H.stdmax -- (NaN-safe in the game: util/HighsVec)

-- Dense Factorisation kernel

local function maxInCol(j, n, m, A, Ao, lda)
    -- Given the symemtric matrix A, of size nxn, accessed with leading dimension
    -- lda, in upper triangular format, ignoring rows 0:j-1, find the maximum in
    -- row/col m.
    -- Returns {r, maxval} as two values.

    local maxval = -1.0
    local r = -1
    -- scan column m, rows j:m-1
    for row = j, m - 1 do
        local val = math_abs(A[Ao + row + lda * m])
        if val > maxval then
            maxval = val
            r = row
        end
    end
    -- scan row m, columns m+1:n
    for col = m + 1, n - 1 do
        local val = math_abs(A[Ao + m + lda * col])
        if val > maxval then
            maxval = val
            r = col
        end
    end
    return r, maxval
end

-- staticReg(double& pivot, Int sign, options, double& totalreg): returns the
-- new pivot and totalreg
local function staticReg(pivot, sign, options, totalreg)
    -- apply static regularisation

    local old_pivot = pivot
    if sign == 0 then sign = pivot > 0 and 1 or -1 end
    if sign > 0 then
        pivot = pivot + options.reg_p
    else
        pivot = pivot - options.reg_d
    end
    totalreg = pivot - old_pivot
    return pivot, totalreg
end

local function blockBunchKaufman(j, n, A, Ao, lda, swaps, so, sign, sgo, thresh, options, totalreg, tro, data)
    -- Perform Bunch-Kaufman pivoting within a block of the supernode (see Schenk,
    -- Gartner, ETNA 2006).
    -- It works only for upper triangular A.
    -- Return true if 2x2 pivot should be used, false otherwise.
    -- Swap of columns may be performed.
    -- Regularisation of pivot may be performed.
    local swapCols = Hipo.swapCols

    local flag_2x2 = false

    -- Find largest diagonal entry in the residual part of the block
    local ind_max_diag = -1
    local max_diag = -1.0
    for i = j, n - 1 do
        local val = math_abs(A[Ao + i + lda * i])
        if val > max_diag then
            max_diag = val
            ind_max_diag = i
        end
    end

    -- put column with max pivot as first column
    swapCols("U", n, A, Ao, lda, j, ind_max_diag, swaps, so, sign, sgo, data)

    -- Max in column j of diagonal block
    local r, gamma_j = maxInCol(j, n, j, A, Ao, lda)
    local sign_j = sign[sgo + j] ~= 0 and sign[sgo + j] or (A[Ao + j + lda * j] > 0 and 1 or -1)
    local Ajj = sign_j > 0 and A[Ao + j + lda * j] + options.reg_d or A[Ao + j + lda * j] - options.reg_p

    local jj = Ao + j + lda * j
    if cmax(math_abs(Ajj), gamma_j) <= thresh or sign_j * Ajj < 0 or j == n - 1 then
        -- Must accept current pivot
        local old_pivot = A[jj]
        A[jj], totalreg[tro + j] = staticReg(A[jj], sign_j, options, totalreg[tro + j])

        if sign_j * A[jj] < 0 then
            data:setWrongSign(A[jj])
            -- A[j + lda * j] = sign_j * thresh;
        end

        if cmax(math_abs(Ajj), gamma_j) < thresh then
            -- perturbe pivot
            A[jj] = sign_j * thresh
            data:countRegPiv()
        end
        totalreg[tro + j] = A[jj] - old_pivot
        data:setMaxReg(math_abs(totalreg[tro + j]))
    else
        -- Max in column r of diagonal block
        local _, gamma_r = maxInCol(j, n, r, A, Ao, lda)
        local rr = Ao + r + lda * r
        local sign_r = sign[sgo + r] ~= 0 and sign[sgo + r] or (A[rr] > 0 and 1 or -1)
        local Arr = sign_r > 0 and A[rr] + options.reg_p or A[rr] - options.reg_d

        if math_abs(Ajj) >= Hipo.kAlphaBK * gamma_j or
            math_abs(Ajj) * gamma_r >= Hipo.kAlphaBK * gamma_j * gamma_j then
            -- Accept current pivot
            A[jj], totalreg[tro + j] = staticReg(A[jj], sign_j, options, totalreg[tro + j])

            if sign_j * A[jj] < 0 then data:setWrongSign(A[jj]) end
        elseif math_abs(Arr) >= Hipo.kAlphaBK * gamma_r then
            -- Use pivot r

            swapCols("U", n, A, Ao, lda, j, r, swaps, so, sign, sgo, data)
            A[jj], totalreg[tro + j] = staticReg(A[jj], sign_j, options, totalreg[tro + j])

            if sign_j * A[jj] < 0 then data:setWrongSign(A[jj]) end
        else
            -- Use 2x2 pivot (j,r)

            local j1 = Ao + j + 1 + lda * (j + 1)
            local sign_jp1 = sign[sgo + j + 1] ~= 0 and sign[sgo + j + 1] or (A[j1] > 0 and 1 or -1)
            swapCols("U", n, A, Ao, lda, j + 1, r, swaps, so, sign, sgo, data)
            flag_2x2 = true
            A[jj], totalreg[tro + j] = staticReg(A[jj], sign_j, options, totalreg[tro + j])
            A[j1], totalreg[tro + j + 1] = staticReg(A[j1], sign_jp1, options, totalreg[tro + j + 1])

            if sign_j * A[jj] < 0 then data:setWrongSign(A[jj]) end
            if sign_jp1 * A[j1] < 0 then data:setWrongSign(A[j1]) end
        end
    end

    return flag_2x2
end

function Hipo.denseFactK(uplo, n, A, Ao, lda, pivot_sign, pso, thresh, totalreg, tro, swaps, so, pivot_2x2, p2o,
                         data, options)
    -- ===========================================================================
    -- Factorisation kernel
    -- Matrix A is in format F
    -- BLAS calls: dscal, dcopy, dger
    -- ===========================================================================
    local callAndTime_dcopy, callAndTime_dscal, callAndTime_daxpy, callAndTime_dger =
        Hipo.callAndTime_dcopy, Hipo.callAndTime_dscal, Hipo.callAndTime_daxpy, Hipo.callAndTime_dger

    -- check input
    if n < 0 or not A or lda < n then return Hipo.kRetInvalidInput end

    -- quick return
    if n == 0 then return Hipo.kRetOk end

    if uplo == "L" then
        -- assert(1 == 0) in HiGHS: only 'U' is implemented
    else
        if not swaps or not pivot_2x2 then return Hipo.kRetInvalidInput end

        -- initialise order of pivots
        for i = 0, n - 1 do swaps[so + i] = i end

        -- allocate space for copy of col(s)
        local temp = H.vecNew(n - 1, 0.0)
        local temp2 = H.vecNew(n - 1, 0.0)

        local step = 1

        local j = 0
        local work = 0 -- (for the port's yield point: the entries the rank-1 updates touched)
        while j < n do
            work = work + (n - j) * (n - j)
            if work >= 16384 then
                work = 0
                H.tick() -- (the port's yield point)
            end
            local flag_2x2 = false

            if options.pivoting then
                flag_2x2 = blockBunchKaufman(j, n, A, Ao, lda, swaps, so, pivot_sign, pso, thresh, options,
                    totalreg, tro, data)
            end

            -- cannot do 2x2 pivoting on last column

            if not flag_2x2 then
                -- 1x1 pivots
                step = 1

                -- diagonal element
                local Ajj = A[Ao + j + lda * j]

                if H.isnan(Ajj) then return Hipo.kRetInvalidPivot end

                -- add regularisation
                Ajj, totalreg[tro + j] = staticReg(Ajj, pivot_sign[pso + j], options, totalreg[tro + j])

                if not options.pivoting then
                    -- add static regularisation
                    Ajj, totalreg[tro + j] = staticReg(Ajj, pivot_sign[pso + j], options, totalreg[tro + j])
                    data:setMaxReg(math_abs(totalreg[tro + j]))
                end

                -- save reciprocal of pivot
                A[Ao + j + lda * j] = 1.0 / Ajj

                local M = n - j - 1
                if M > 0 then
                    -- make copy of row
                    callAndTime_dcopy(M, A, Ao + j + (j + 1) * lda, lda, temp, 0, 1, data)

                    -- scale row j
                    callAndTime_dscal(M, 1.0 / Ajj, A, Ao + j + (j + 1) * lda, lda, data)

                    -- update rest of the matrix
                    callAndTime_dger(M, M, -1.0, temp, 0, 1, A, Ao + j + (j + 1) * lda, lda, A,
                        Ao + j + 1 + (j + 1) * lda, lda, data)
                end
            else
                -- 2x2 pivots
                step = 2

                -- diagonal pivot elements
                local d1 = A[Ao + j + lda * j]
                local d2 = A[Ao + j + 1 + lda * (j + 1)]

                if H.isnan(d1) or H.isnan(d2) then return Hipo.kRetInvalidPivot end

                -- off-diagonal pivot element
                local offd = A[Ao + j + lda * (j + 1)]
                A[Ao + j + lda * (j + 1)] = 0.0

                -- compute coefficients of 2x2 inverse
                local denom = d1 * d2 - offd * offd
                local i_d1 = d2 / denom
                local i_d2 = d1 / denom
                local i_off = -offd / denom

                -- save them in place of pivots
                A[Ao + j + lda * j] = i_d1
                A[Ao + j + 1 + lda * (j + 1)] = i_d2
                pivot_2x2[p2o + j] = i_off

                local M = n - j - 2
                if M > 0 then
                    local r1 = Ao + j + (j + 2) * lda
                    local r2 = Ao + j + 1 + (j + 2) * lda

                    -- make a copy of first row
                    callAndTime_dcopy(M, A, r1, lda, temp, 0, 1, data)

                    -- make a copy of second row
                    callAndTime_dcopy(M, A, r2, lda, temp2, 0, 1, data)

                    -- solve rows j,j+1
                    callAndTime_dscal(M, i_d1, A, r1, lda, data)
                    callAndTime_daxpy(M, i_off, temp2, 0, 1, A, r1, lda, data)
                    callAndTime_dscal(M, i_d2, A, r2, lda, data)
                    callAndTime_daxpy(M, i_off, temp, 0, 1, A, r2, lda, data)

                    -- update rest of the matrix
                    callAndTime_dger(M, M, -1.0, temp, 0, 1, A, r1, lda, A, Ao + j + 2 + (j + 2) * lda, lda, data)
                    callAndTime_dger(M, M, -1.0, temp2, 0, 1, A, r2, lda, A, Ao + j + 2 + (j + 2) * lda, lda, data)
                end

                data:count2x2()
            end
            j = j + step
        end
    end

    return Hipo.kRetOk
end
