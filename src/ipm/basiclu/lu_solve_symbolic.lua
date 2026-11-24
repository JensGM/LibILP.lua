-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_solve_symbolic.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- Symbolic solve with triangular matrix
local H = LibILP.highs
local basiclu = H.basiclu

local lu_dfs = basiclu.lu_dfs

--
-- lu_solve_symbolic()
--
-- The pattern of the right-hand side is given in irhs[0..nrhs-1]. The
-- pattern of the solution is returned in ilhs[top..m-1] in topological
-- order, top is the function return value.
--
-- When end is not NULL, then the pattern of column j of the matrix must be
-- given in index[begin[j]..end[j]-1]. When end is NULL, then each column must
-- be terminated by a negative index.
--
-- The method is due to J. Gilbert and T. Peierls, "Sparse partial pivoting
-- in time proportional to arithmetic operations", (1988).
--
-- Each pointer argument but index is a table and an offset: begin (Bg, begin), end (En, end_;
-- En nil for NULL), irhs (Ir, irhs), ilhs (Il, ilhs), pstack (Ps, pstack; size m workspace),
-- marked (Mk, marked; marked[i] != M on entry).
function basiclu.lu_solve_symbolic(m, Bg, begin, En, end_, index, nrhs, Ir, irhs, Il, ilhs, Ps, pstack,
                                   Mk, marked, M)
    local i
    local top = m

    for n = 0, nrhs - 1 do
        i = Ir[irhs + n]
        if Mk[marked + i] ~= M then
            top = lu_dfs(i, Bg, begin, En, end_, index, top, Il, ilhs, Ps, pstack, Mk, marked, M)
        end
    end

    return top
end
