-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/lu_factorization.cc and lu_factorization.h, HiGHS 1.16.0. MIT licence.
--
-- Interface class for LU factorization. Implementations perform the
-- factorization and immediately return the factors. They do not preserve any
-- memory in their object. A derived class sets LuFactorization as the
-- __index of its metatable and defines _Factorize.
--
--   lu:Factorize(dim, Bbegin, Bend, Bi, Bx, pivottol, strict_abs_pivottol,
--                L, U, rowperm, colperm, dependent_cols)
-- L and U are SparseMatrix objects, rowperm, colperm and dependent_cols
-- vectors, all filled in place.
-- Needs sparse_matrix and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local vecNew = H.vecNew
local max = Ipx.max

local LuFactorization = {}
LuFactorization.__index = LuFactorization
Ipx.LuFactorization = LuFactorization

-- Returns the matrix which in exact arithmetic would be L*U.
-- @Bbegin, @Bend, @Bi, @Bx: was the input to LU factorization
-- @rowperm, @colperm, @dependent_cols: was the output from LU factorization
local function PermutedMatrix(Bbegin, Bend, Bi, Bx, rowperm, colperm, dependent_cols)
    local dim = rowperm.n
    local permuted_row = Ipx.InversePerm(rowperm)
    local dependent = vecNew(dim, false)
    for t = 0, dependent_cols.n - 1 do dependent[dependent_cols[t]] = true end
    local B = Ipx.SparseMatrix.new(dim, 0)
    for k = 0, dim - 1 do
        if dependent[k] then
            B:push_back(k, 1.0)
        else
            local j = colperm[k]
            for p = Bbegin[j], Bend[j] - 1 do B:push_back(permuted_row[Bi[p]], Bx[p]) end
        end
        B:add_column()
    end
    return B
end

-- Given a strict lower triangular matrix L and an upper triangular matrix U,
-- chooses rhs entries +/-1 such that (L+I)\rhs becomes large. Computes
-- lhs = U\(L+I)\rhs.
local function SolveForward(L, U, rhs, lhs)
    local dim = rhs.n
    for i = 0, lhs.n - 1 do lhs[i] = 0.0 end
    for i = 0, dim - 1 do
        rhs[i] = lhs[i] >= 0.0 and 1.0 or -1.0
        lhs[i] = lhs[i] + rhs[i]
        Ipx.ScatterColumn(L, i, -lhs[i], lhs)
    end
    Ipx.TriangularSolve(U, lhs, "n", "upper", 0)
end

-- Given a strict lower triangular matrix L and an upper triangular matrix U,
-- chooses rhs entries +/-1 such that U'\rhs becomes large. Computes
-- lhs = (L+I)'\U'\rhs.
local function SolveBackward(L, U, rhs, lhs)
    local dim = rhs.n
    for i = 0, lhs.n - 1 do lhs[i] = 0.0 end
    for j = 0, dim - 1 do
        lhs[j] = lhs[j] - Ipx.DotColumn(U, j, lhs)
        rhs[j] = lhs[j] >= 0.0 and 1.0 or -1.0
        lhs[j] = lhs[j] + rhs[j]
        local p = U:end_(j) - 1
        lhs[j] = lhs[j] / U:value(p)
    end
    Ipx.TriangularSolve(L, lhs, "t", "lower", 1)
end

-- Returns a stability measure for the factorization L*U=B. Considering a linear
-- system Bx=b, the solution x computed via LU factorization is "close to" the
-- exact solution if the scaled residual
--
--   norm(b-Bx) / (norm(b) + norm(B)*norm(x))
--
-- is small (see [1, Section 4.7]). We compute the scaled residual in 1-norm for
-- two right-hand sides b1 and b1 and associated x1=B\b1 and x2=B'\b2, and use
-- the maximum of the two residuals as stability measure for the factorization.
-- This is exactly the method implemented in BASICLU.
--
-- [1] I.S. Duff, A.M. Erisman, J.K. Reid, "Direct Methods for Sparse Matrices",
--     second edition (2017).
local function StabilityEstimate(Bbegin, Bend, Bi, Bx, L, U, rowperm, colperm, dependent_cols)
    local dim = rowperm.n
    local rhs, lhs = vecNew(dim, 0.0), vecNew(dim, 0.0)

    -- Compute 1-norm and infinity-norm of B.
    local B = PermutedMatrix(Bbegin, Bend, Bi, Bx, rowperm, colperm, dependent_cols)
    local onenorm = Ipx.Onenorm(B)
    local infnorm = Ipx.Infnorm(B)

    SolveForward(L, U, rhs, lhs) -- builds some rhs and computes lhs = B\rhs
    local norm_ftran = Ipx.Onenorm(lhs)
    Ipx.MultiplyAdd(B, lhs, -1.0, rhs, "N") -- overwrites rhs by residual
    local norm_ftran_res = Ipx.Onenorm(rhs)

    SolveBackward(L, U, rhs, lhs) -- builds some rhs and computes lhs = B'\rhs
    local norm_btran = Ipx.Onenorm(lhs)
    Ipx.MultiplyAdd(B, lhs, -1.0, rhs, "T") -- overwrites rhs by residual
    local norm_btran_res = Ipx.Onenorm(rhs)

    return max(norm_ftran_res / (dim + onenorm * norm_ftran), norm_btran_res / (dim + infnorm * norm_btran))
end

-- Computes the factorization
--
--   B[rowperm,colperm] = (L+I)*U
--
-- into a strict lower triangular matrix L and an upper triangular matrix U.
-- If B is singular, the dependent columns are replaced by unit columns in
-- the product (L+I)*U.
function LuFactorization:Factorize(dim, Bbegin, Bend, Bi, Bx, pivottol, strict_abs_pivottol,
                                   L, U, rowperm, colperm, dependent_cols)
    self:_Factorize(dim, Bbegin, Bend, Bi, Bx, pivottol, strict_abs_pivottol, L, U, rowperm, colperm, dependent_cols)
    self.stability_ = StabilityEstimate(Bbegin, Bend, Bi, Bx, L, U, rowperm, colperm, dependent_cols)
end

-- Returns a stability measure for the factorization computed in the last
-- call to Factorize(). 0.0 means ultimately stable; a value >> machine
-- precision means that the factorization was numerically unstable, i.e.
-- the relative pivot tolerance was too small.
function LuFactorization:stability() return self.stability_ or 0.0 end
