-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/FormatHandler.cpp and FormatHandler.h, HiGHS 1.16.0. MIT licence.
--
-- Interface class to handle different formats of dense matrices during the
-- factorise phase.
-- Any implementation of a specific format needs to define:
-- - initFrontal: to initialise the frontal matrix with the correct number of
--                elements; the entries should be set to zero.
-- - initClique: to initialise the clique matrix with the correct number of
--                elements; the entries should be left uninitialised.
-- - assembleFrontal: to set a specific entry of frontal (used to assemble the
--                original matrix)
-- - assembleFrontalMultiple: to sum a given number of consecutive entries into
--                frontal (used to assemble the child supernodes)
-- - assembleClique: to sum the contributions of a given child supernode into
--                clique.
-- - denseFactorise: to perform the dense partial factorisation of frontal,
--                storing the Schur complement in clique.
--
-- FormatHandler.init(self, S, sn, frontal, clique_ptr, clique_ptr_offset, FH_opt)
-- sets the fields of a derived object (the constructor of the base class);
-- clique_ptr is a table and an offset, or nil.
-- terminate(clique, total_reg, swaps, pivot_2x2) moves the local copies into
-- the vectors given, replacing their contents.
local H = LibILP.highs
local Hipo = H.Hipo

local vecNew = H.vecNew

-- dst = std::move(src)
local function moveInto(dst, src)
    for i = 0, src.n - 1 do dst[i] = src[i] end
    for i = src.n, dst.n - 1 do dst[i] = nil end
    dst.n = src.n
end

local FormatHandler = {}
FormatHandler.__index = FormatHandler
Hipo.FormatHandler = FormatHandler

Hipo.extra_space_frontal = 10

function FormatHandler.init(self, S, sn, frontal, clique_ptr, clique_ptr_offset, FH_opt)
    -- symbolic object
    self.S_ = S
    -- supernode being processed
    self.sn_ = sn
    -- size of the supernode
    self.sn_size_ = S:snStart(sn + 1) - S:snStart(sn)
    -- size of the front
    self.ldf_ = S:ptr(sn + 1) - S:ptr(sn)
    -- size of the clique
    self.ldc_ = self.ldf_ - self.sn_size_

    self.FH_opt_ = FH_opt

    -- local copies to be moved at the end
    self.frontal_ = frontal
    self.clique_ = { n = 0 }
    self.clique_ptr_ = clique_ptr
    self.clique_ptr_offset_ = clique_ptr_offset or 0
    self.local_reg_ = vecNew(self.sn_size_, 0.0)
    self.swaps_ = vecNew(self.sn_size_, 0)
    self.pivot_2x2_ = vecNew(self.sn_size_, 0.0)
    return self
end

function FormatHandler:terminate(clique, total_reg, swaps, pivot_2x2)
    -- Move local copies of data into their final position.
    -- In this way, the shared objects sn_columns_ and schur_contribution_ are
    -- accessed only here, while a local copy is used for the assembly and dense
    -- factorisation. This should avoid the problem of false sharing.

    moveInto(clique, self.clique_)
    moveInto(swaps, self.swaps_)
    moveInto(pivot_2x2, self.pivot_2x2_)
    self.clique_, self.swaps_, self.pivot_2x2_ = { n = 0 }, { n = 0 }, { n = 0 }

    -- Move local regularisation into total regularisation.
    local start = self.S_:snStart(self.sn_)
    for i = 0, self.sn_size_ - 1 do
        total_reg[start + i] = self.local_reg_[i]
    end
end

-- =================================================================
-- Pure virtual functions.
-- These need to be defined by any derived class.
-- =================================================================
function FormatHandler:initFrontal() H.notPorted("FormatHandler::initFrontal (pure virtual)") end
function FormatHandler:initClique() H.notPorted("FormatHandler::initClique (pure virtual)") end
function FormatHandler:assembleFrontal(i, j, val) H.notPorted("FormatHandler::assembleFrontal (pure virtual)") end
function FormatHandler:assembleChild(child_sn, child, child_offset)
    H.notPorted("FormatHandler::assembleChild (pure virtual)")
end
function FormatHandler:denseFactorise(reg_thresh) H.notPorted("FormatHandler::denseFactorise (pure virtual)") end

-- =================================================================
-- Virtual functions.
-- These may be overridden by derived classes, if needed.
-- =================================================================
function FormatHandler:extremeEntries() end
