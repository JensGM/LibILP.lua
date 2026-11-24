-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/instance.hpp, HiGHS 1.16.0. MIT licence.
--
-- Instance: the QP  min c'x + x'Qx/2 + offset  subject to
-- con_lo <= Ax <= con_up and var_lo <= x <= var_up.
-- instance:copy() is the copy constructor and assignment, which C++ uses
-- wherever an Instance is passed or stored by value.
local H = LibILP.highs

local vec, vecCopy = H.vec, H.vecCopy

local SumNum = {}
SumNum.__index = SumNum
H.SumNum = SumNum

function SumNum.new() return setmetatable({ sum = 0.0, num = 0 }, SumNum) end

local Instance = {}
Instance.__index = Instance
H.Instance = Instance

function Instance.new(nv, nc)
    if nv == nil then nv = 0 end
    if nc == nil then nc = 0 end
    return setmetatable({
        sense = 1, -- Minimization
        num_var = nv,
        num_con = nc,
        offset = 0,
        c = H.QpVector.new(nv),
        Q = H.Matrix.new(nv, nv),
        con_lo = vec(),
        con_up = vec(),
        A = H.Matrix.new(nc, nv),
        var_lo = vec(),
        var_up = vec(),
    }, Instance)
end

function Instance:copy()
    return setmetatable({
        sense = self.sense,
        num_var = self.num_var,
        num_con = self.num_con,
        offset = self.offset,
        c = self.c:copy(),
        Q = self.Q:copy(),
        con_lo = vecCopy(self.con_lo),
        con_up = vecCopy(self.con_up),
        A = self.A:copy(),
        var_lo = vecCopy(self.var_lo),
        var_up = vecCopy(self.var_up),
    }, Instance)
end

function Instance:objval(x)
    return self.c * x + 0.5 * (self.Q:vec_mat(x) * x) + self.offset
end

function Instance:isEquality(iVar)
    if iVar < self.num_con then
        return self.con_lo[iVar] == self.con_up[iVar]
    end
    return self.var_lo[iVar - self.num_con] == self.var_up[iVar - self.num_con]
end

function Instance:sumnumprimalinfeasibilities(x, rowactivity)
    local res = SumNum.new()
    local con_lo, con_up = self.con_lo, self.con_up
    for row = 0, self.num_con - 1 do
        if rowactivity.value[row] < con_lo[row] then
            res.sum = res.sum + (con_lo[row] - rowactivity.value[row])
            res.num = res.num + 1
        elseif rowactivity.value[row] > con_up[row] then
            res.sum = res.sum + (rowactivity.value[row] - con_up[row])
            res.num = res.num + 1
        end
    end
    local var_lo, var_up = self.var_lo, self.var_up
    for var = 0, self.num_var - 1 do
        if x.value[var] < var_lo[var] then
            res.sum = res.sum + (var_lo[var] - x.value[var])
            res.num = res.num + 1
        elseif x.value[var] > var_up[var] then
            res.sum = res.sum + (x.value[var] - var_up[var])
            res.num = res.num + 1
        end
    end
    return res
end
