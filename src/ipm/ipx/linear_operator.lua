-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/linear_operator.cc and linear_operator.h, HiGHS 1.16.0. MIT licence.
--
-- Interface of a linear operator: a derived class sets LinearOperator as the
-- __index of its metatable and defines _Apply(rhs, lhs, want_dot).
--
--   local rhs_dot_lhs = op:Apply(rhs, lhs, want_dot)
-- Computes lhs = F(rhs), where F is a linear function. The double* rhs_dot_lhs
-- of the original is returned: when want_dot is true (where C++ passes a
-- pointer), dot(rhs,lhs) is returned, otherwise nil. The implementation can
-- assume that rhs and lhs do not refer to the same object.
local H = LibILP.highs

H.Ipx = H.Ipx or {}

local LinearOperator = {}
LinearOperator.__index = LinearOperator
H.Ipx.LinearOperator = LinearOperator

function LinearOperator:Apply(rhs, lhs, want_dot)
    return self:_Apply(rhs, lhs, want_dot)
end
