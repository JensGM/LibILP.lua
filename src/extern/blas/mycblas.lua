-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/blas/mycblas.h, HiGHS 1.16.0. MIT licence.
--
-- The CBLAS routines HiPO calls. HiGHS declares them here (after the Netlib CBLAS) and links a
-- native BLAS (OpenBLAS, Apple Accelerate, ...); there is no native BLAS in the game, so the
-- routines are written out in Lua, following the Netlib reference BLAS (the Fortran routines,
-- for column-major storage) and the Netlib CBLAS wrappers (row-major storage is the
-- column-major call on the transpose).
--
-- Every array argument is an H.vec followed by the offset of its first entry, because HiPO
-- passes pointers into the middle of arrays (&A[j + (j + 1) * lda]): the C argument `x` is the
-- two arguments `x, xoff` (nil is 0). Indices are zero-based from the offset:
-- A(i,j) is a[aoff + i + j * lda] in column-major order. Increments may be negative, with the
-- BLAS meaning (the vector then starts at x[xoff + (1 - n) * incx]).
--
--   H.blas.cblas_daxpy(n, alpha, x, xoff, incx, y, yoff, incy)          y := alpha x + y
--   H.blas.cblas_dcopy(n, x, xoff, incx, y, yoff, incy)                 y := x
--   H.blas.cblas_dscal(n, alpha, x, xoff, incx)                         x := alpha x
--   H.blas.cblas_dswap(n, x, xoff, incx, y, yoff, incy)                 x <-> y
--   H.blas.cblas_dgemv(order, trans, m, n, alpha, a, aoff, lda, x, xoff, incx, beta, y, yoff, incy)
--   H.blas.cblas_dtpsv(order, uplo, trans, diag, n, ap, apoff, x, xoff, incx)
--   H.blas.cblas_dtrsv(order, uplo, trans, diag, n, a, aoff, lda, x, xoff, incx)
--   H.blas.cblas_dger(order, m, n, alpha, x, xoff, incx, y, yoff, incy, a, aoff, lda)
--   H.blas.cblas_dgemm(order, transa, transb, m, n, k, alpha, a, aoff, lda, b, boff, ldb, beta, c, coff, ldc)
--   H.blas.cblas_dsyrk(order, uplo, trans, n, k, alpha, a, aoff, lda, beta, c, coff, ldc)
--   H.blas.cblas_dtrsm(order, side, uplo, transa, diag, m, n, alpha, a, aoff, lda, b, boff, ldb)
--
-- The enums are fields of H.blas with their CBLAS values (H.blas.CblasColMajor, ...), and also
-- tables named as the enums (H.blas.CBLAS_ORDER.CblasColMajor). CblasConjTrans is CblasTrans
-- for real matrices.
--
-- Not kept from the reference: the argument checks (xerbla), which report a wrong argument and
-- do nothing; and the tests that skip a column when an entry of x, y or B is zero in dgemv,
-- dger, dgemm and dsyrk (they change results only when the matrix holds an infinity or a NaN).
-- The tests in the triangular solves are kept.
local H = LibILP.highs

H.blas = H.blas or {}
local blas = H.blas

local CBLAS_ORDER = { CblasRowMajor = 101, CblasColMajor = 102 }
local CBLAS_TRANSPOSE = { CblasNoTrans = 111, CblasTrans = 112, CblasConjTrans = 113 }
local CBLAS_UPLO = { CblasUpper = 121, CblasLower = 122 }
local CBLAS_DIAG = { CblasNonUnit = 131, CblasUnit = 132 }
local CBLAS_SIDE = { CblasLeft = 141, CblasRight = 142 }
blas.CBLAS_ORDER, blas.CBLAS_TRANSPOSE, blas.CBLAS_UPLO, blas.CBLAS_DIAG, blas.CBLAS_SIDE =
    CBLAS_ORDER, CBLAS_TRANSPOSE, CBLAS_UPLO, CBLAS_DIAG, CBLAS_SIDE
for _, enum in ipairs({ CBLAS_ORDER, CBLAS_TRANSPOSE, CBLAS_UPLO, CBLAS_DIAG, CBLAS_SIDE }) do
    for name, value in pairs(enum) do blas[name] = value end
end

local CblasRowMajor = CBLAS_ORDER.CblasRowMajor
local CblasNoTrans = CBLAS_TRANSPOSE.CblasNoTrans
local CblasUpper = CBLAS_UPLO.CblasUpper
local CblasUnit = CBLAS_DIAG.CblasUnit
local CblasLeft = CBLAS_SIDE.CblasLeft

-- the first entry of a vector of n entries with increment inc, relative to its offset
local function start(n, inc)
    if inc < 0 then return (1 - n) * inc end
    return 0
end

-- ---------------------------------------------------------------------------------------------
-- level 1
-- ---------------------------------------------------------------------------------------------

function blas.cblas_daxpy(n, alpha, x, xoff, incx, y, yoff, incy)
    if n <= 0 then return end
    if alpha == 0 then return end
    local ix, iy = (xoff or 0) + start(n, incx), (yoff or 0) + start(n, incy)
    for _ = 1, n do
        y[iy] = y[iy] + alpha * x[ix]
        ix = ix + incx
        iy = iy + incy
    end
end

function blas.cblas_dcopy(n, x, xoff, incx, y, yoff, incy)
    if n <= 0 then return end
    local ix, iy = (xoff or 0) + start(n, incx), (yoff or 0) + start(n, incy)
    for _ = 1, n do
        y[iy] = x[ix]
        ix = ix + incx
        iy = iy + incy
    end
end

function blas.cblas_dscal(n, alpha, x, xoff, incx)
    if n <= 0 or incx <= 0 then return end
    local ix = xoff or 0
    for _ = 1, n do
        x[ix] = alpha * x[ix]
        ix = ix + incx
    end
end

function blas.cblas_dswap(n, x, xoff, incx, y, yoff, incy)
    if n <= 0 then return end
    local ix, iy = (xoff or 0) + start(n, incx), (yoff or 0) + start(n, incy)
    for _ = 1, n do
        local temp = x[ix]
        x[ix] = y[iy]
        y[iy] = temp
        ix = ix + incx
        iy = iy + incy
    end
end

-- ---------------------------------------------------------------------------------------------
-- level 2 (the column-major routines of the reference BLAS, then the CBLAS wrappers)
-- ---------------------------------------------------------------------------------------------

-- y := alpha*A*x + beta*y (notrans) or alpha*A'*x + beta*y; A is m by n
local function dgemv(notrans, m, n, alpha, a, ao, lda, x, xo, incx, beta, y, yo, incy)
    if m == 0 or n == 0 or (alpha == 0 and beta == 1) then return end
    local lenx, leny
    if notrans then
        lenx, leny = n, m
    else
        lenx, leny = m, n
    end
    local kx, ky = xo + start(lenx, incx), yo + start(leny, incy)
    -- First form y := beta*y.
    if beta ~= 1 then
        local iy = ky
        if beta == 0 then
            for _ = 1, leny do
                y[iy] = 0
                iy = iy + incy
            end
        else
            for _ = 1, leny do
                y[iy] = beta * y[iy]
                iy = iy + incy
            end
        end
    end
    if alpha == 0 then return end
    if notrans then
        -- Form y := alpha*A*x + y.
        local jx = kx
        for j = 0, n - 1 do
            local temp = alpha * x[jx]
            local iy = ky
            local col = ao + j * lda
            for i = 0, m - 1 do
                y[iy] = y[iy] + temp * a[col + i]
                iy = iy + incy
            end
            jx = jx + incx
        end
    else
        -- Form y := alpha*A'*x + y.
        local jy = ky
        for j = 0, n - 1 do
            local temp = 0
            local ix = kx
            local col = ao + j * lda
            for i = 0, m - 1 do
                temp = temp + a[col + i] * x[ix]
                ix = ix + incx
            end
            y[jy] = y[jy] + alpha * temp
            jy = jy + incy
        end
    end
end

function blas.cblas_dgemv(order, trans, m, n, alpha, a, aoff, lda, x, xoff, incx, beta, y, yoff, incy)
    local notrans = trans == CblasNoTrans
    if order == CblasRowMajor then
        -- the row-major A is the column-major A' (n by m)
        dgemv(not notrans, n, m, alpha, a, aoff or 0, lda, x, xoff or 0, incx, beta, y, yoff or 0, incy)
    else
        dgemv(notrans, m, n, alpha, a, aoff or 0, lda, x, xoff or 0, incx, beta, y, yoff or 0, incy)
    end
end

-- solves A*x = b (notrans) or A'*x = b; A is n by n, upper or lower triangular
local function dtrsv(upper, notrans, nounit, n, a, ao, lda, x, xo, incx)
    if n == 0 then return end
    local kx = xo + start(n, incx)
    if notrans then
        -- Form x := inv( A )*x.
        if upper then
            for j = n - 1, 0, -1 do
                local jx = kx + j * incx
                if x[jx] ~= 0 then
                    local col = ao + j * lda
                    if nounit then x[jx] = x[jx] / a[col + j] end
                    local temp = x[jx]
                    for i = j - 1, 0, -1 do
                        local ix = kx + i * incx
                        x[ix] = x[ix] - temp * a[col + i]
                    end
                end
            end
        else
            for j = 0, n - 1 do
                local jx = kx + j * incx
                if x[jx] ~= 0 then
                    local col = ao + j * lda
                    if nounit then x[jx] = x[jx] / a[col + j] end
                    local temp = x[jx]
                    for i = j + 1, n - 1 do
                        local ix = kx + i * incx
                        x[ix] = x[ix] - temp * a[col + i]
                    end
                end
            end
        end
    else
        -- Form x := inv( A' )*x.
        if upper then
            for j = 0, n - 1 do
                local jx = kx + j * incx
                local col = ao + j * lda
                local temp = x[jx]
                for i = 0, j - 1 do
                    temp = temp - a[col + i] * x[kx + i * incx]
                end
                if nounit then temp = temp / a[col + j] end
                x[jx] = temp
            end
        else
            for j = n - 1, 0, -1 do
                local jx = kx + j * incx
                local col = ao + j * lda
                local temp = x[jx]
                for i = n - 1, j + 1, -1 do
                    temp = temp - a[col + i] * x[kx + i * incx]
                end
                if nounit then temp = temp / a[col + j] end
                x[jx] = temp
            end
        end
    end
end

function blas.cblas_dtrsv(order, uplo, trans, diag, n, a, aoff, lda, x, xoff, incx)
    local upper, notrans, nounit = uplo == CblasUpper, trans == CblasNoTrans, diag ~= CblasUnit
    if order == CblasRowMajor then
        -- the row-major triangle is the column-major transpose: the other triangle, the other op
        upper, notrans = not upper, not notrans
    end
    dtrsv(upper, notrans, nounit, n, a, aoff or 0, lda, x, xoff or 0, incx)
end

-- as dtrsv, with A packed by columns: the upper triangle column by column (A(i,j) at
-- i + j*(j+1)/2), or the lower one (A(i,j) at i - j + j*(2n-j+1)/2)
local function dtpsv(upper, notrans, nounit, n, ap, po, x, xo, incx)
    if n == 0 then return end
    local kx = xo + start(n, incx)
    if notrans then
        -- Form x := inv( A )*x.
        if upper then
            local kk = po + n * (n + 1) / 2 - 1 -- the diagonal entry of column j
            for j = n - 1, 0, -1 do
                local jx = kx + j * incx
                if x[jx] ~= 0 then
                    if nounit then x[jx] = x[jx] / ap[kk] end
                    local temp = x[jx]
                    local k = kk - 1
                    for i = j - 1, 0, -1 do
                        local ix = kx + i * incx
                        x[ix] = x[ix] - temp * ap[k]
                        k = k - 1
                    end
                end
                kk = kk - (j + 1)
            end
        else
            local kk = po
            for j = 0, n - 1 do
                local jx = kx + j * incx
                if x[jx] ~= 0 then
                    if nounit then x[jx] = x[jx] / ap[kk] end
                    local temp = x[jx]
                    local k = kk + 1
                    for i = j + 1, n - 1 do
                        local ix = kx + i * incx
                        x[ix] = x[ix] - temp * ap[k]
                        k = k + 1
                    end
                end
                kk = kk + (n - j)
            end
        end
    else
        -- Form x := inv( A' )*x.
        if upper then
            local kk = po -- the first entry of column j
            for j = 0, n - 1 do
                local jx = kx + j * incx
                local temp = x[jx]
                local k = kk
                for i = 0, j - 1 do
                    temp = temp - ap[k] * x[kx + i * incx]
                    k = k + 1
                end
                if nounit then temp = temp / ap[kk + j] end
                x[jx] = temp
                kk = kk + (j + 1)
            end
        else
            local kk = po + n * (n + 1) / 2 - 1 -- the last entry of column j
            for j = n - 1, 0, -1 do
                local jx = kx + j * incx
                local temp = x[jx]
                local k = kk
                for i = n - 1, j + 1, -1 do
                    temp = temp - ap[k] * x[kx + i * incx]
                    k = k - 1
                end
                if nounit then temp = temp / ap[kk - n + 1 + j] end
                x[jx] = temp
                kk = kk - (n - j)
            end
        end
    end
end

function blas.cblas_dtpsv(order, uplo, trans, diag, n, ap, apoff, x, xoff, incx)
    local upper, notrans, nounit = uplo == CblasUpper, trans == CblasNoTrans, diag ~= CblasUnit
    if order == CblasRowMajor then
        -- a triangle packed by rows is the other triangle of the transpose packed by columns
        upper, notrans = not upper, not notrans
    end
    dtpsv(upper, notrans, nounit, n, ap, apoff or 0, x, xoff or 0, incx)
end

-- A := alpha*x*y' + A; A is m by n
local function dger(m, n, alpha, x, xo, incx, y, yo, incy, a, ao, lda)
    if m == 0 or n == 0 or alpha == 0 then return end
    local kx, jy = xo + start(m, incx), yo + start(n, incy)
    for j = 0, n - 1 do
        local temp = alpha * y[jy]
        local ix = kx
        local col = ao + j * lda
        for i = 0, m - 1 do
            a[col + i] = a[col + i] + x[ix] * temp
            ix = ix + incx
        end
        jy = jy + incy
    end
end

function blas.cblas_dger(order, m, n, alpha, x, xoff, incx, y, yoff, incy, a, aoff, lda)
    if order == CblasRowMajor then
        -- A' := alpha*y*x' + A'
        dger(n, m, alpha, y, yoff or 0, incy, x, xoff or 0, incx, a, aoff or 0, lda)
    else
        dger(m, n, alpha, x, xoff or 0, incx, y, yoff or 0, incy, a, aoff or 0, lda)
    end
end

-- ---------------------------------------------------------------------------------------------
-- level 3
-- ---------------------------------------------------------------------------------------------

-- C := alpha*op( A )*op( B ) + beta*C; op( A ) is m by k, op( B ) k by n, C m by n
local function dgemm(nota, notb, m, n, k, alpha, a, ao, lda, b, bo, ldb, beta, c, co, ldc)
    if m == 0 or n == 0 or ((alpha == 0 or k == 0) and beta == 1) then return end
    -- And if alpha.eq.zero.
    if alpha == 0 then
        for j = 0, n - 1 do
            local col = co + j * ldc
            for i = 0, m - 1 do
                if beta == 0 then c[col + i] = 0 else c[col + i] = beta * c[col + i] end
            end
        end
        return
    end
    local work = 0 -- (for the port's yield point: the products done since the last tick)
    if notb then
        if nota then
            -- Form C := alpha*A*B + beta*C.
            for j = 0, n - 1 do
                work = work + m * k
                if work >= 32768 then work = 0; H.tick() end -- (the port's yield point)
                local ccol = co + j * ldc
                if beta == 0 then
                    for i = 0, m - 1 do c[ccol + i] = 0 end
                elseif beta ~= 1 then
                    for i = 0, m - 1 do c[ccol + i] = beta * c[ccol + i] end
                end
                for l = 0, k - 1 do
                    local temp = alpha * b[bo + l + j * ldb]
                    local acol = ao + l * lda
                    for i = 0, m - 1 do
                        c[ccol + i] = c[ccol + i] + temp * a[acol + i]
                    end
                end
            end
        else
            -- Form C := alpha*A'*B + beta*C
            for j = 0, n - 1 do
                work = work + m * k
                if work >= 32768 then work = 0; H.tick() end -- (the port's yield point)
                local bcol, ccol = bo + j * ldb, co + j * ldc
                for i = 0, m - 1 do
                    local temp = 0
                    local acol = ao + i * lda
                    for l = 0, k - 1 do
                        temp = temp + a[acol + l] * b[bcol + l]
                    end
                    if beta == 0 then
                        c[ccol + i] = alpha * temp
                    else
                        c[ccol + i] = alpha * temp + beta * c[ccol + i]
                    end
                end
            end
        end
    else
        if nota then
            -- Form C := alpha*A*B' + beta*C
            for j = 0, n - 1 do
                work = work + m * k
                if work >= 32768 then work = 0; H.tick() end -- (the port's yield point)
                local ccol = co + j * ldc
                if beta == 0 then
                    for i = 0, m - 1 do c[ccol + i] = 0 end
                elseif beta ~= 1 then
                    for i = 0, m - 1 do c[ccol + i] = beta * c[ccol + i] end
                end
                for l = 0, k - 1 do
                    local temp = alpha * b[bo + j + l * ldb]
                    local acol = ao + l * lda
                    for i = 0, m - 1 do
                        c[ccol + i] = c[ccol + i] + temp * a[acol + i]
                    end
                end
            end
        else
            -- Form C := alpha*A'*B' + beta*C
            for j = 0, n - 1 do
                work = work + m * k
                if work >= 32768 then work = 0; H.tick() end -- (the port's yield point)
                local ccol = co + j * ldc
                for i = 0, m - 1 do
                    local temp = 0
                    local acol = ao + i * lda
                    for l = 0, k - 1 do
                        temp = temp + a[acol + l] * b[bo + j + l * ldb]
                    end
                    if beta == 0 then
                        c[ccol + i] = alpha * temp
                    else
                        c[ccol + i] = alpha * temp + beta * c[ccol + i]
                    end
                end
            end
        end
    end
end

function blas.cblas_dgemm(order, transa, transb, m, n, k, alpha, a, aoff, lda, b, boff, ldb, beta, c, coff, ldc)
    local nota, notb = transa == CblasNoTrans, transb == CblasNoTrans
    if order == CblasRowMajor then
        -- C' := alpha*op( B )'*op( A )' + beta*C'
        dgemm(notb, nota, n, m, k, alpha, b, boff or 0, ldb, a, aoff or 0, lda, beta, c, coff or 0, ldc)
    else
        dgemm(nota, notb, m, n, k, alpha, a, aoff or 0, lda, b, boff or 0, ldb, beta, c, coff or 0, ldc)
    end
end

-- C := alpha*A*A' + beta*C (notrans; A is n by k) or alpha*A'*A + beta*C (A is k by n), on the
-- upper or lower triangle of C only
local function dsyrk(upper, notrans, n, k, alpha, a, ao, lda, beta, c, co, ldc)
    if n == 0 or ((alpha == 0 or k == 0) and beta == 1) then return end
    -- And when alpha.eq.zero.
    if alpha == 0 then
        for j = 0, n - 1 do
            local col = co + j * ldc
            local i0, i1 = 0, j
            if not upper then i0, i1 = j, n - 1 end
            for i = i0, i1 do
                if beta == 0 then c[col + i] = 0 else c[col + i] = beta * c[col + i] end
            end
        end
        return
    end
    for j = 0, n - 1 do
        local ccol = co + j * ldc
        local i0, i1 = 0, j
        if not upper then i0, i1 = j, n - 1 end
        if notrans then
            -- Form C := alpha*A*A' + beta*C.
            if beta == 0 then
                for i = i0, i1 do c[ccol + i] = 0 end
            elseif beta ~= 1 then
                for i = i0, i1 do c[ccol + i] = beta * c[ccol + i] end
            end
            for l = 0, k - 1 do
                local acol = ao + l * lda
                local temp = alpha * a[acol + j]
                for i = i0, i1 do
                    c[ccol + i] = c[ccol + i] + temp * a[acol + i]
                end
            end
        else
            -- Form C := alpha*A'*A + beta*C.
            local jcol = ao + j * lda
            for i = i0, i1 do
                local temp = 0
                local icol = ao + i * lda
                for l = 0, k - 1 do
                    temp = temp + a[icol + l] * a[jcol + l]
                end
                if beta == 0 then
                    c[ccol + i] = alpha * temp
                else
                    c[ccol + i] = alpha * temp + beta * c[ccol + i]
                end
            end
        end
    end
end

function blas.cblas_dsyrk(order, uplo, trans, n, k, alpha, a, aoff, lda, beta, c, coff, ldc)
    local upper, notrans = uplo == CblasUpper, trans == CblasNoTrans
    if order == CblasRowMajor then
        upper, notrans = not upper, not notrans
    end
    dsyrk(upper, notrans, n, k, alpha, a, aoff or 0, lda, beta, c, coff or 0, ldc)
end

-- B := alpha*inv( op( A ) )*B (left) or alpha*B*inv( op( A ) ) (right); B is m by n, A is
-- triangular, m by m (left) or n by n (right)
local function dtrsm(lside, upper, nota, nounit, m, n, alpha, a, ao, lda, b, bo, ldb)
    if m == 0 or n == 0 then return end
    -- And when alpha.eq.zero.
    if alpha == 0 then
        for j = 0, n - 1 do
            local col = bo + j * ldb
            for i = 0, m - 1 do b[col + i] = 0 end
        end
        return
    end
    local work = 0 -- (for the port's yield point: the products done since the last tick)
    if lside then
        if nota then
            -- Form B := alpha*inv( A )*B.
            for j = 0, n - 1 do
                work = work + m * m
                if work >= 65536 then work = 0; H.tick() end -- (the port's yield point)
                local bcol = bo + j * ldb
                if alpha ~= 1 then
                    for i = 0, m - 1 do b[bcol + i] = alpha * b[bcol + i] end
                end
                if upper then
                    for k = m - 1, 0, -1 do
                        if b[bcol + k] ~= 0 then
                            local acol = ao + k * lda
                            if nounit then b[bcol + k] = b[bcol + k] / a[acol + k] end
                            for i = 0, k - 1 do
                                b[bcol + i] = b[bcol + i] - b[bcol + k] * a[acol + i]
                            end
                        end
                    end
                else
                    for k = 0, m - 1 do
                        if b[bcol + k] ~= 0 then
                            local acol = ao + k * lda
                            if nounit then b[bcol + k] = b[bcol + k] / a[acol + k] end
                            for i = k + 1, m - 1 do
                                b[bcol + i] = b[bcol + i] - b[bcol + k] * a[acol + i]
                            end
                        end
                    end
                end
            end
        else
            -- Form B := alpha*inv( A' )*B.
            for j = 0, n - 1 do
                work = work + m * m
                if work >= 65536 then work = 0; H.tick() end -- (the port's yield point)
                local bcol = bo + j * ldb
                if upper then
                    for i = 0, m - 1 do
                        local acol = ao + i * lda
                        local temp = alpha * b[bcol + i]
                        for k = 0, i - 1 do
                            temp = temp - a[acol + k] * b[bcol + k]
                        end
                        if nounit then temp = temp / a[acol + i] end
                        b[bcol + i] = temp
                    end
                else
                    for i = m - 1, 0, -1 do
                        local acol = ao + i * lda
                        local temp = alpha * b[bcol + i]
                        for k = i + 1, m - 1 do
                            temp = temp - a[acol + k] * b[bcol + k]
                        end
                        if nounit then temp = temp / a[acol + i] end
                        b[bcol + i] = temp
                    end
                end
            end
        end
    else
        if nota then
            -- Form B := alpha*B*inv( A ).
            local j0, j1, step = 0, n - 1, 1
            if not upper then j0, j1, step = n - 1, 0, -1 end
            for j = j0, j1, step do
                work = work + m * n
                if work >= 32768 then work = 0; H.tick() end -- (the port's yield point)
                local bcol = bo + j * ldb
                local acol = ao + j * lda
                if alpha ~= 1 then
                    for i = 0, m - 1 do b[bcol + i] = alpha * b[bcol + i] end
                end
                local k0, k1 = 0, j - 1
                if not upper then k0, k1 = j + 1, n - 1 end
                for k = k0, k1 do
                    local akj = a[acol + k]
                    if akj ~= 0 then
                        local kcol = bo + k * ldb
                        for i = 0, m - 1 do
                            b[bcol + i] = b[bcol + i] - akj * b[kcol + i]
                        end
                    end
                end
                if nounit then
                    local temp = 1 / a[acol + j]
                    for i = 0, m - 1 do b[bcol + i] = temp * b[bcol + i] end
                end
            end
        else
            -- Form B := alpha*B*inv( A' ).
            local k0, k1, step = n - 1, 0, -1
            if not upper then k0, k1, step = 0, n - 1, 1 end
            for k = k0, k1, step do
                local kcol = bo + k * ldb
                local acol = ao + k * lda
                if nounit then
                    local temp = 1 / a[acol + k]
                    for i = 0, m - 1 do b[kcol + i] = temp * b[kcol + i] end
                end
                local j0, j1 = 0, k - 1
                if not upper then j0, j1 = k + 1, n - 1 end
                for j = j0, j1 do
                    local temp = a[acol + j]
                    if temp ~= 0 then
                        local bcol = bo + j * ldb
                        for i = 0, m - 1 do
                            b[bcol + i] = b[bcol + i] - temp * b[kcol + i]
                        end
                    end
                end
                if alpha ~= 1 then
                    for i = 0, m - 1 do b[kcol + i] = alpha * b[kcol + i] end
                end
            end
        end
    end
end

function blas.cblas_dtrsm(order, side, uplo, transa, diag, m, n, alpha, a, aoff, lda, b, boff, ldb)
    local lside, upper, nota, nounit = side == CblasLeft, uplo == CblasUpper, transa == CblasNoTrans,
        diag ~= CblasUnit
    if order == CblasRowMajor then
        -- B' := alpha*inv( op( A )' )*B' (or the other side): the other side, the other triangle
        dtrsm(not lside, not upper, nota, nounit, n, m, alpha, a, aoff or 0, lda, b, boff or 0, ldb)
    else
        dtrsm(lside, upper, nota, nounit, m, n, alpha, a, aoff or 0, lda, b, boff or 0, ldb)
    end
end
