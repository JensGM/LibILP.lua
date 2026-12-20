-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/auxiliary/KrylovMethods.cpp and KrylovMethods.h, HiGHS 1.16.0. MIT licence.
--
-- AbstractMatrix is an interface: any table with a method apply(x), which
-- changes the vector x in place. Hipo.AbstractMatrix is there as the base for
-- such classes (its apply raises).
local H = LibILP.highs
local Hipo = H.Hipo

local vecNew, vecCopy, vecPush = H.vecNew, H.vecCopy, H.vecPush
local math_abs, math_sqrt = math.abs, math.sqrt

local vectorAdd, vectorScale, dotProd, norm2, isNanVector =
    Hipo.vectorAdd, Hipo.vectorScale, Hipo.dotProd, Hipo.norm2, Hipo.isNanVector

-- Abstract class for matrices inside of a Krylov method
local AbstractMatrix = {}
AbstractMatrix.__index = AbstractMatrix
Hipo.AbstractMatrix = AbstractMatrix
function AbstractMatrix:apply(x) H.notPorted("AbstractMatrix::apply (pure virtual)") end

-- applyRotation(x, y, c, s) returns the new x, y
local function applyRotation(x, y, c, s)
    local t = c * x + s * y
    y = -s * x + c * y
    x = t
    return x, y
end
-- getRotation(x, y) returns c, s
local function getRotation(x, y)
    local c, s
    if y == 0.0 then
        c = 1.0
        s = 0.0
    elseif math_abs(y) > math_abs(x) then
        local t = x / y
        s = 1.0 / math_sqrt(1.0 + t * t)
        c = t * s
    else
        local t = y / x
        c = 1.0 / math_sqrt(1.0 + t * t)
        s = t * c
    end
    return c, s
end
local function update(x, k, Hm, ldh, s, V)
    -- Solve H * y = s
    local y = vecCopy(s)
    for i = k, 0, -1 do
        y[i] = y[i] / Hm[i + ldh * i]
        for j = i - 1, 0, -1 do
            y[j] = y[j] - Hm[j + ldh * i] * y[i]
        end
    end
    -- x += V * y
    for j = 0, k do vectorAdd(x, 1.0, V[j], y[j]) end
end

function Hipo.Gmres(M, P, b, x, tol, maxit)
    -- Attempt to solve M * x = b using GMRES, with the preconditioner P.
    -- Return the number of iterations taken.
    --
    -- Based on Netlib implementation and Kelley "Iterative Methods for Linear and
    -- Nonlinear Equations":
    -- https://www.netlib.org/templates/cpp/gmres.h
    -- https://www.netlib.org/templates/templates.pdf
    -- https://en.wikipedia.org/wiki/Generalized_minimal_residual_method#Example_code

    -- sizes
    local n = x.n
    local m = maxit

    -- vectors
    local V = { n = 0 }

    -- Hessenberg matrix
    local Hm = vecNew((m + 1) * m, 0.0)
    local ldh = m + 1

    -- Givens rotations
    local sn = vecNew(m + 1, 0.0)
    local cs = vecNew(m + 1, 0.0)

    -- workspace
    local w = vecNew(n, 0.0)

    -- preconditioned residual P^-1 * (b - M * x)
    local r = vecCopy(x)
    M:apply(r)
    vectorAdd(r, -1.0, b, 1.0)
    if P then P:apply(r) end
    local beta = norm2(r)

    -- preconditioned rhs P^-1 * b
    w = vecCopy(b)
    if P then P:apply(w) end
    local normb = norm2(w)

    if normb == 0.0 then normb = 1.0 end
    if beta <= tol then return 0 end

    vecPush(V, vecCopy(r))
    vectorScale(V[0], 1.0 / beta)

    -- s = beta * e1
    local s = vecNew(m + 1, 0.0)
    s[0] = beta

    -- main loop
    local i = 0
    while i < maxit do
        -- Arnoldi
        w = vecCopy(V[i])
        M:apply(w)
        if P then P:apply(w) end
        vecPush(V, vecCopy(w))
        local back = V[V.n - 1]
        for k = 0, i do
            Hm[k + ldh * i] = dotProd(back, V[k])
            vectorAdd(back, 1.0, V[k], -Hm[k + ldh * i])
        end
        Hm[i + 1 + ldh * i] = norm2(back)

        -- re-orthogonalize
        for k = 0, i do
            local temp = dotProd(back, V[k])
            Hm[k + ldh * i] = Hm[k + ldh * i] + temp
            vectorAdd(back, 1.0, V[k], -temp)
        end
        Hm[i + 1 + ldh * i] = norm2(back)

        -- normalize
        vectorScale(back, 1.0 / Hm[i + 1 + ldh * i])

        -- apply Givens rotations
        for k = 0, i - 1 do
            Hm[k + ldh * i], Hm[k + 1 + ldh * i] = applyRotation(Hm[k + ldh * i], Hm[k + 1 + ldh * i], cs[k], sn[k])
        end

        -- get latest rotation and apply it also to s
        cs[i], sn[i] = getRotation(Hm[i + ldh * i], Hm[i + 1 + ldh * i])
        Hm[i + ldh * i], Hm[i + 1 + ldh * i] = applyRotation(Hm[i + ldh * i], Hm[i + 1 + ldh * i], cs[i], sn[i])
        s[i], s[i + 1] = applyRotation(s[i], s[i + 1], cs[i], sn[i])

        -- check termination
        if math_abs(s[i + 1]) < tol then break end
        i = i + 1
    end

    -- compute solution
    -- (when the loop runs to maxit, HiGHS reads H and s one past their end
    -- here; the port then raises on the missing entry)
    update(x, i, Hm, ldh, s, V)

    return i + 1
end

function Hipo.Cg(M, P, b, x, tol, maxit)
    -- Attempt to solve M * x = b using CG, with the preconditioner P.
    -- Return the number of iterations taken.

    local n = b.n

    local w = vecNew(n, 0.0)

    local r = vecCopy(x)
    M:apply(r)
    vectorAdd(r, -1.0, b, 1.0)

    local z = vecCopy(r)
    if P then P:apply(z) end

    local p = vecCopy(z)

    local rho_old = dotProd(r, z)
    local rho_new
    local norm_b = norm2(b)

    local iter = 0
    while iter < maxit do
        w = vecCopy(p)
        M:apply(w)
        local alpha = rho_old / dotProd(p, w)
        vectorAdd(x, 1.0, p, alpha)
        vectorAdd(r, 1.0, w, -alpha)

        z = vecCopy(r)
        if P then P:apply(z) end
        rho_new = dotProd(r, z)

        if norm2(r) < tol * norm_b then break end

        vectorAdd(p, rho_new / rho_old, z, 1.0)
        rho_old = rho_new
        iter = iter + 1

        if isNanVector(x) then
            break
        end
    end

    return iter
end
