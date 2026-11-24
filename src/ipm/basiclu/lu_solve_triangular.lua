-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/lu_solve_triangular.c, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
local H = LibILP.highs
local basiclu = H.basiclu

local abs = math.abs

--
-- lu_solve_triangular() - substitution with triangular matrix
--
-- The symbolic nonzero pattern of the solution must be given in topological
-- order in pattern_symb[0..nz_symb-1]. On return pattern[0..nz-1] holds the
-- nonzero pattern of the solution after dropping numerical zeros; nz is
-- returned. pattern and pattern_symb can point to the same array.
--
-- Entries in the solution that are less than or equal to droptol are set to
-- zero. When droptol is zero or negative, then no entries will be set to zero.
--
-- Note: The nonzero pattern of the solution never includes zeros. That means,
--       even if droptol is negative, the output pattern is not identical to
--       the symbolic pattern when exact cancellation happens.
--
-- The pivot elements must be stored separately to the matrix. When pivot is
-- NULL, then the pivot elements are assumed to be 1. The matrix is given in
-- parallel arrays index, value. When end is not NULL, column j has elements
--
--   index[begin[j]..end[j]-1], value[begin[j]..end[j]-1].
--
-- When end is NULL, then each column must be terminated by a negative index.
--
-- In the port each pointer argument but index and value is a table and an offset:
-- pattern_symb (Ps, pattern_symb), begin (Bg, begin), end (En, end_; nil for NULL),
-- pivot (Pv, pivot; nil for NULL), lhs (Lh, lhs; the solution overwrites the RHS),
-- pattern (Pt, pattern). `lu_int *flops` (add flop count) is passed in and returned:
--
--   nz, flops = lu_solve_triangular(nz_symb, Ps, pattern_symb, Bg, begin, En, end_, index, value,
--                                   Pv, pivot, droptol, Lh, lhs, Pt, pattern, flops)
function basiclu.lu_solve_triangular(nz_symb, Ps, pattern_symb, Bg, begin, En, end_, index, value, Pv,
                                     pivot, droptol, Lh, lhs, Pt, pattern, flops)
    local i, ipivot, pos, x
    local nz, flop_count = 0, 0

    if Pv and En then
        for n = 0, nz_symb - 1 do
            ipivot = Ps[pattern_symb + n]
            if Lh[lhs + ipivot] ~= 0 then
                x = Lh[lhs + ipivot] / Pv[pivot + ipivot]
                Lh[lhs + ipivot] = x
                flop_count = flop_count + 1
                for pos = Bg[begin + ipivot], En[end_ + ipivot] - 1 do
                    i = index[pos]
                    Lh[lhs + i] = Lh[lhs + i] - x * value[pos]
                    flop_count = flop_count + 1
                end
                if abs(x) > droptol then
                    Pt[pattern + nz] = ipivot
                    nz = nz + 1
                else
                    Lh[lhs + ipivot] = 0.0
                end
            end
        end
    elseif Pv then
        for n = 0, nz_symb - 1 do
            ipivot = Ps[pattern_symb + n]
            if Lh[lhs + ipivot] ~= 0 then
                x = Lh[lhs + ipivot] / Pv[pivot + ipivot]
                Lh[lhs + ipivot] = x
                flop_count = flop_count + 1
                pos = Bg[begin + ipivot]
                i = index[pos]
                while i >= 0 do
                    Lh[lhs + i] = Lh[lhs + i] - x * value[pos]
                    flop_count = flop_count + 1
                    pos = pos + 1
                    i = index[pos]
                end
                if abs(x) > droptol then
                    Pt[pattern + nz] = ipivot
                    nz = nz + 1
                else
                    Lh[lhs + ipivot] = 0.0
                end
            end
        end
    elseif En then
        for n = 0, nz_symb - 1 do
            ipivot = Ps[pattern_symb + n]
            if Lh[lhs + ipivot] ~= 0 then
                x = Lh[lhs + ipivot]
                for pos = Bg[begin + ipivot], En[end_ + ipivot] - 1 do
                    i = index[pos]
                    Lh[lhs + i] = Lh[lhs + i] - x * value[pos]
                    flop_count = flop_count + 1
                end
                if abs(x) > droptol then
                    Pt[pattern + nz] = ipivot
                    nz = nz + 1
                else
                    Lh[lhs + ipivot] = 0.0
                end
            end
        end
    else
        for n = 0, nz_symb - 1 do
            ipivot = Ps[pattern_symb + n]
            if Lh[lhs + ipivot] ~= 0 then
                x = Lh[lhs + ipivot]
                pos = Bg[begin + ipivot]
                i = index[pos]
                while i >= 0 do
                    Lh[lhs + i] = Lh[lhs + i] - x * value[pos]
                    flop_count = flop_count + 1
                    pos = pos + 1
                    i = index[pos]
                end
                if abs(x) > droptol then
                    Pt[pattern + nz] = ipivot
                    nz = nz + 1
                else
                    Lh[lhs + ipivot] = 0.0
                end
            end
        end
    end

    flops = flops + flop_count
    return nz, flops
end
