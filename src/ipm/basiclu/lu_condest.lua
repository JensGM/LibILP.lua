-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_condest.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- LINPACK condition number estimate
--
-- Ubegin, pivot, perm and work are each a table and an offset (they live in istore and
-- xstore): (Ub, Ubegin), (Pv, pivot; nil for NULL), (Pm, perm; nil for NULL), (Wk, work). Ui and
-- Ux are user arrays. `int upper` is a number (0 or 1).
local H = LibILP.highs
local basiclu = H.basiclu

local abs = math.abs
local fmax = basiclu.fmax

--
-- lu_normest()
--
-- Given m-by-m matrix U such that U[perm,perm] is triangular,
-- estimate 1-norm of U^{-1} by computing
--
--   U'x = b, Uy = x, normest = max{norm(y)_1/norm(x)_1, norm(x)_inf},
--
-- where the entries of b are +/-1 chosen dynamically to make x large.
-- The method is described in [1].
--
-- @Ubegin, @Ui, @Ux matrix U in compressed column format without pivots,
--                   columns are terminated by a negative index
-- @pivot pivot elements by column index of U; NULL if unit pivots
-- @perm permutation to triangular form; NULL if identity
-- @upper nonzero if permuted matrix is upper triangular; zero if lower
-- @work size m workspace, uninitialized on entry/return
--
-- Return: estimate for 1-norm of U^{-1}
--
-- [1] I. Duff, A. Erisman, J. Reid, "Direct Methods for Sparse Matrices"
--
local function lu_normest(m, Ub, Ubegin, Ui, Ux, Pv, pivot, Pm, perm, upper, Wk, work)
    local i, j, kbeg, kend, kinc, p
    local x1norm, xinfnorm, y1norm, temp

    x1norm = 0
    xinfnorm = 0
    if upper ~= 0 then
        kbeg = 0; kend = m; kinc = 1
    else
        kbeg = m - 1; kend = -1; kinc = -1
    end
    local k = kbeg
    while k ~= kend do
        if Pm then j = Pm[perm + k] else j = k end
        temp = 0
        p = Ub[Ubegin + j]
        i = Ui[p]
        while i >= 0 do
            temp = temp - Wk[work + i] * Ux[p]
            p = p + 1
            i = Ui[p]
        end
        if temp >= 0 then temp = temp + 1 else temp = temp - 1 end -- choose b[i] = 1 or b[i] = -1
        if Pv then temp = temp / Pv[pivot + j] end
        Wk[work + j] = temp
        x1norm = x1norm + abs(temp)
        xinfnorm = fmax(xinfnorm, abs(temp))
        k = k + kinc
    end

    y1norm = 0
    if upper ~= 0 then
        kbeg = m - 1; kend = -1; kinc = -1
    else
        kbeg = 0; kend = m; kinc = 1
    end
    k = kbeg
    while k ~= kend do
        if Pm then j = Pm[perm + k] else j = k end
        if Pv then Wk[work + j] = Wk[work + j] / Pv[pivot + j] end
        temp = Wk[work + j]
        p = Ub[Ubegin + j]
        i = Ui[p]
        while i >= 0 do
            Wk[work + i] = Wk[work + i] - temp * Ux[p]
            p = p + 1
            i = Ui[p]
        end
        y1norm = y1norm + abs(temp)
        k = k + kinc
    end

    return fmax(y1norm / x1norm, xinfnorm)
end
basiclu.lu_normest = lu_normest

--
-- lu_condest()
--
-- Given m-by-m matrix U such that U[perm,perm] is upper triangular,
-- return estimate for 1-norm condition number of U.
-- If @norm is not NULL, it holds the 1-norm of the matrix on return.
-- If @norminv is not NULL, it holds the estimated 1-norm of the inverse on
-- return.
--
-- The other function arguments are the same as in lu_normest().
--
-- In the port norm and norminv are returned: condest, norm, norminv = lu_condest(...).
function basiclu.lu_condest(m, Ub, Ubegin, Ui, Ux, Pv, pivot, Pm, perm, upper, Wk, work)
    local p
    local Unorm, Uinvnorm

    -- compute 1-norm of U
    Unorm = 0
    for j = 0, m - 1 do
        local colsum
        if Pv then colsum = abs(Pv[pivot + j]) else colsum = 1 end
        p = Ub[Ubegin + j]
        while Ui[p] >= 0 do
            colsum = colsum + abs(Ux[p])
            p = p + 1
        end
        Unorm = fmax(Unorm, colsum)
    end

    -- estimate 1-norm of U^{-1}
    Uinvnorm = lu_normest(m, Ub, Ubegin, Ui, Ux, Pv, pivot, Pm, perm, upper, Wk, work)

    return Unorm * Uinvnorm, Unorm, Uinvnorm
end
