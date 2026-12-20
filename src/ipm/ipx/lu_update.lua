-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/lu_update.cc and lu_update.h, HiGHS 1.16.0. MIT licence.
--
-- Interface class for LU factorization + update implementations. A derived
-- class sets LuUpdate as the __index of its metatable, keeps updates_ = 0 in
-- its object and defines the methods whose names begin with an underscore.
--
-- Overloads told apart by the number of arguments:
--   lu:FtranForUpdate(nz, bi, bx) and lu:FtranForUpdate(nz, bi, bx, lhs)
--   lu:BtranForUpdate(j) and lu:BtranForUpdate(j, lhs)
--   lu:pivottol() and lu:pivottol(new_pivottol)
-- bi and bx are vectors whose entries 0 .. nz-1 are the sparse right-hand
-- side (the callers copy what C++ passes as a pointer into AI). The arrays
-- that GetFactors fills (rowperm, colperm) are vectors or nil.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx

local LuUpdate = {}
LuUpdate.__index = LuUpdate
Ipx.LuUpdate = LuUpdate

-- Factorizes matrix given in compressed column format (4-array notation).
-- Returns
-- 0 OK
-- 1 OK, but the factorization is numerically unstable; suggests tightening
--   the pivot tolerance (see below) and to refactorize.
-- 2 OK, but singularities occurred and were replaced by unit columns.
-- 3 = 1 and 2
function LuUpdate:Factorize(Bbegin, Bend, Bi, Bx, strict_abs_pivottol)
    self.updates_ = 0
    return self:_Factorize(Bbegin, Bend, Bi, Bx, strict_abs_pivottol)
end

-- Exports LU factors. The method can only be called after a fresh
-- factorization. It returns L, U and permutations such that
--
--   B[rowperm,colperm] = (L+I)*U,
--
-- where B is the matrix given to Factorize() after replacing dependent
-- columns by unit columns. Any of the arguments can be NULL.
function LuUpdate:GetFactors(L, U, rowperm, colperm, dependent_cols)
    self:_GetFactors(L, U, rowperm, colperm, dependent_cols)
end

-- Solves linear system with dense right-hand side and solution.
-- @rhs, @lhs: size dim vectors, may refer to the same object.
-- @trans: 't' or 'T' for transposed system
function LuUpdate:SolveDense(rhs, lhs, trans) self:_SolveDense(rhs, lhs, trans) end

-- Solves B*x=b in preparation for replacing a column of B by b.
function LuUpdate:FtranForUpdate(nz, bi, bx, lhs)
    if lhs == nil then
        self:_FtranForUpdate(nz, bi, bx)
    else
        self:_FtranForUpdate(nz, bi, bx, lhs)
    end
end

-- Solves B'*y=ej in preparation for replacing column j of B.
function LuUpdate:BtranForUpdate(p, lhs)
    if lhs == nil then
        self:_BtranForUpdate(p)
    else
        self:_BtranForUpdate(p, lhs)
    end
end

-- Updates factorization. The column to be replaced was defined in the last
-- call to BtranForUpdate(). The new column was given in the last call to
-- FtranForUpdate().
-- @pivot: p-th entry of B^{-1}*b, if column p of B is to be replaced by b.
-- Returns: < 0 if the updated matrix is (numerically) singular.
--          > 0 if the updated factorization looks numerically unstable.
--            0 otherwise
function LuUpdate:Update(pivot)
    self.updates_ = self.updates_ + 1
    return self:_Update(pivot)
end

-- Returns true if refactorization is required or recommended for memory
-- or speed. No stability test is done.
function LuUpdate:NeedFreshFactorization() return self:_NeedFreshFactorization() end

-- Returns (nnz(L)+nnz(U))/nnz(B) from the last factorization.
function LuUpdate:fill_factor() return self:_fill_factor() end

-- Gets/sets the tolerance for partial threshold pivoting in Factorize().
function LuUpdate:pivottol(new_pivottol)
    if new_pivottol == nil then return self:_pivottol() end
    self:_pivottol(new_pivottol)
end

function LuUpdate:timeStart(new_time_start) self:_timeStart(new_time_start) end
function LuUpdate:timeLimit(new_time_limit) self:_timeLimit(new_time_limit) end

-- Returns the number of updates since the last factorization.
function LuUpdate:updates() return self.updates_ end
