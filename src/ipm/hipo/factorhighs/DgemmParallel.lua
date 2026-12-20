-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/DgemmParallel.cpp and DgemmParallel.h, HiGHS 1.16.0. MIT licence.
--
-- Pointers are a table and an offset (see CallAndTimeBlas.lua):
--   dgemmParalleliser.new(P, P_offset, R, R_offset, Q, Q_offset, col, jb, data)
--   dgemmParallel(P, P_offset, R, R_offset, Q, Q_offset, col, jb, row, nb, beta, data)
-- One thread: the parallel loop of HiGHS (highs::parallel::for_each over the
-- rows) is one call over all the rows.
local H = LibILP.highs
local Hipo = H.Hipo

local dgemmParalleliser = {}
dgemmParalleliser.__index = dgemmParalleliser
Hipo.dgemmParalleliser = dgemmParalleliser

function dgemmParalleliser.new(P, Po, R, Ro, Q, Qo, col, jb, data)
    return setmetatable({ P_ = P, P_offset_ = Po, R_ = R, R_offset_ = Ro, Q_ = Q, Q_offset_ = Qo, col_ = col,
        jb_ = jb, data_ = data }, dgemmParalleliser)
end

function dgemmParalleliser:run(start, end_, beta)
    Hipo.callAndTime_dgemm("T", "N", self.col_, end_ - start, self.jb_, -1.0, self.P_, self.P_offset_, self.jb_,
        self.R_, self.R_offset_ + start * self.jb_, self.jb_, beta, self.Q_, self.Q_offset_ + start * self.col_,
        self.col_, self.data_)
end

function Hipo.dgemmParallel(P, Po, R, Ro, Q, Qo, col, jb, row, nb, beta, data)
    -- if there is enough work to be done, parallelise
    if col >= math.floor(nb / 2) and jb >= math.floor(nb / 2) and row >= Hipo.kBlockParallelThreshold * nb then
        local gemmP = dgemmParalleliser.new(P, Po, R, Ro, Q, Qo, col, jb, data)

        -- highs::parallel::for_each(0, row, ..., kBlockGrainSize * jb): in order
        gemmP:run(0, row, beta)
    else
        Hipo.callAndTime_dgemm("T", "N", col, row, jb, -1.0, P, Po, jb, R, Ro, jb, beta, Q, Qo, col, data)
    end
end
