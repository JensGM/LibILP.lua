-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/ipx_c.cc and ipx_c.h, HiGHS 1.16.0. MIT licence.
--
-- The C interface of IPX: each function calls its equivalent method of
-- LpSolver for the object @self (an H.Ipx.LpSolver). The functions are fields
-- of H under their C names.
local H = LibILP.highs

function H.ipx_load_model(self, num_var, obj, lb, ub, num_constr, Ap, Ai, Ax, rhs, constr_type)
    local offset = 0
    return self:LoadModel(num_var, offset, obj, lb, ub, num_constr, Ap, Ai, Ax, rhs, constr_type)
end

function H.ipx_load_ipm_starting_point(self, x, xl, xu, slack, y, zl, zu)
    return self:LoadIPMStartingPoint(x, xl, xu, slack, y, zl, zu)
end

function H.ipx_solve(self) return self:Solve() end

function H.ipx_get_info(self) return self:GetInfo() end

function H.ipx_get_interior_solution(self, x, xl, xu, slack, y, zl, zu)
    return self:GetInteriorSolution(x, xl, xu, slack, y, zl, zu)
end

function H.ipx_get_basic_solution(self, x, slack, y, z, cbasis, vbasis)
    return self:GetBasicSolution(x, slack, y, z, cbasis, vbasis)
end

function H.ipx_get_parameters(self) return self:GetParameters() end

function H.ipx_set_parameters(self, new_parameters) self:SetParameters(new_parameters) end

function H.ipx_clear_model(self) self:ClearModel() end

function H.ipx_get_basis(self, cbasis, vbasis) return self:GetBasis(cbasis, vbasis) end

function H.ipx_get_iterate(self, x, y, zl, zu, xl, xu) return self:GetIterate(x, y, zl, zu, xl, xu) end

function H.ipx_get_kktmatrix(self, AIp, AIi, AIx, g) return self:GetKKTMatrix(AIp, AIi, AIx, g) end

function H.ipx_symbolic_invert(self, rowcounts, colcounts) return self:SymbolicInvert(rowcounts, colcounts) end
