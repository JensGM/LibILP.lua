-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/CallAndTimeBlas.cpp and CallAndTimeBlas.h, HiGHS 1.16.0. MIT licence.
--
-- Every BLAS call of FactorHighs goes through this file. HiGHS calls
-- HighsExtras::blas::<routine>, the CBLAS routines of extern/blas; here that
-- is H.blas.cblas_<routine> (src/extern/blas/mycblas.lua), read when the call
-- is made (H.notPorted if missing).
--
-- A C pointer is a table and an offset: where C passes &A[k], Lua passes A, k.
-- So callAndTime_daxpy(n, da, dx, incx, dy, incy, data) is
-- callAndTime_daxpy(n, da, dx, dx_offset, incx, dy, dy_offset, incy, data),
-- and H.blas.cblas_daxpy is called as (n, da, dx, dx_offset, incx, dy, dy_offset, incy);
-- the level 2 and 3 routines take the CBLAS order first (CblasColMajor) and
-- the CBLAS enumerators for trans, uplo, diag and side, as numbers.
-- The char arguments (trans, uplo, diag, side) are one-letter strings.
local H = LibILP.highs
local Hipo = H.Hipo

-- enum values of extern/blas/mycblas.h
local CblasColMajor = 102
local CblasNoTrans, CblasTrans = 111, 112
local CblasUpper, CblasLower = 121, 122
local CblasNonUnit, CblasUnit = 131, 132
local CblasLeft, CblasRight = 141, 142

-- macros to interface with CBlas
local function TRANS(x) if x == "N" then return CblasNoTrans end return CblasTrans end
local function UPLO(x) if x == "U" then return CblasUpper end return CblasLower end
local function DIAG(x) if x == "N" then return CblasNonUnit end return CblasUnit end
local function SIDE(x) if x == "L" then return CblasLeft end return CblasRight end

-- HighsExtras::blas::<name>, which is cblas_<name> of extern/blas/mycblas.h,
-- read at call time
local function blas(name)
    local lib = H.blas
    local fn = lib and lib["cblas_" .. name]
    if not fn then H.notPorted("blas::" .. name) end
    return fn
end

-- level 1

function Hipo.callAndTime_daxpy(n, da, dx, dx_offset, incx, dy, dy_offset, incy, data)
    blas("daxpy")(n, da, dx, dx_offset, incx, dy, dy_offset, incy)
end

function Hipo.callAndTime_dcopy(n, dx, dx_offset, incx, dy, dy_offset, incy, data)
    blas("dcopy")(n, dx, dx_offset, incx, dy, dy_offset, incy)
end

function Hipo.callAndTime_dscal(n, da, dx, dx_offset, incx, data)
    blas("dscal")(n, da, dx, dx_offset, incx)
end

function Hipo.callAndTime_dswap(n, dx, dx_offset, incx, dy, dy_offset, incy, data)
    blas("dswap")(n, dx, dx_offset, incx, dy, dy_offset, incy)
end

-- level 2

function Hipo.callAndTime_dgemv(trans, m, n, alpha, A, A_offset, lda, x, x_offset, incx, beta, y, y_offset,
                                incy, data)
    blas("dgemv")(CblasColMajor, TRANS(trans), m, n, alpha, A, A_offset, lda, x, x_offset, incx, beta, y,
        y_offset, incy)
end

function Hipo.callAndTime_dtpsv(uplo, trans, diag, n, ap, ap_offset, x, x_offset, incx, data)
    blas("dtpsv")(CblasColMajor, UPLO(uplo), TRANS(trans), DIAG(diag), n, ap, ap_offset, x, x_offset, incx)
end

function Hipo.callAndTime_dtrsv(uplo, trans, diag, n, A, A_offset, lda, x, x_offset, incx, data)
    blas("dtrsv")(CblasColMajor, UPLO(uplo), TRANS(trans), DIAG(diag), n, A, A_offset, lda, x, x_offset, incx)
end

function Hipo.callAndTime_dger(m, n, alpha, x, x_offset, incx, y, y_offset, incy, A, A_offset, lda, data)
    blas("dger")(CblasColMajor, m, n, alpha, x, x_offset, incx, y, y_offset, incy, A, A_offset, lda)
end

-- level 3

function Hipo.callAndTime_dgemm(transa, transb, m, n, k, alpha, A, A_offset, lda, B, B_offset, ldb, beta, C,
                                C_offset, ldc, data)
    blas("dgemm")(CblasColMajor, TRANS(transa), TRANS(transb), m, n, k, alpha, A, A_offset, lda, B, B_offset,
        ldb, beta, C, C_offset, ldc)
end

function Hipo.callAndTime_dsyrk(uplo, trans, n, k, alpha, A, A_offset, lda, beta, C, C_offset, ldc, data)
    blas("dsyrk")(CblasColMajor, UPLO(uplo), TRANS(trans), n, k, alpha, A, A_offset, lda, beta, C, C_offset, ldc)
end

function Hipo.callAndTime_dtrsm(side, uplo, trans, diag, m, n, alpha, A, A_offset, lda, B, B_offset, ldb, data)
    blas("dtrsm")(CblasColMajor, SIDE(side), UPLO(uplo), TRANS(trans), DIAG(diag), m, n, alpha, A, A_offset, lda,
        B, B_offset, ldb)
end
