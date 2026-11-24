-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/wspace.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- Functions dealing with memory allocation and workspace management. The workspace hands out
-- new tables (see GKlib/mcore.lua); the ?wspacemalloc functions return { n = n }, and
-- ikvwspacemalloc n key-value tables.
local H = LibILP.highs
local M = H.metis

-- This function allocates memory for the workspace
function M.AllocateWorkSpace(ctrl, graph)
    local coresize
    -- switch (ctrl->optype): default
    coresize = 4 * (graph.nvtxs + 1) * M.SIZEOF_IDX_T +
        5 * (ctrl.nparts + 1) * graph.ncon * M.SIZEOF_IDX_T +
        5 * (ctrl.nparts + 1) * graph.ncon * M.SIZEOF_REAL_T

    ctrl.mcore = M.gk_mcoreCreate(coresize)
end

-- This function frees the workspace
function M.FreeWorkSpace(ctrl)
    ctrl.mcore = M.gk_mcoreDestroy(ctrl.mcore, bit.band(ctrl.dbglvl, M.METIS_DBG_INFO))
end

-- This function allocate space from the workspace/heap
function M.wspacemalloc(ctrl, nbytes)
    return M.gk_mcoreMalloc(ctrl.mcore, nbytes)
end

-- This function sets a marker in the stack of malloc ops to be used subsequently for freeing
-- purposes
function M.wspacepush(ctrl)
    M.gk_mcorePush(ctrl.mcore)
end

-- This function frees all mops since the last push
function M.wspacepop(ctrl)
    M.gk_mcorePop(ctrl.mcore)
end

-- This function allocate space from the core
function M.iwspacemalloc(ctrl, n)
    local ptr = M.wspacemalloc(ctrl, n * M.SIZEOF_IDX_T)
    ptr.n = n
    return ptr
end

-- This function allocate space from the core
function M.rwspacemalloc(ctrl, n)
    local ptr = M.wspacemalloc(ctrl, n * M.SIZEOF_REAL_T)
    ptr.n = n
    return ptr
end

-- This function allocate space from the core
function M.ikvwspacemalloc(ctrl, n)
    local ptr = M.wspacemalloc(ctrl, n * M.SIZEOF_IKV_T)
    ptr.n = n
    for i = 0, n - 1 do ptr[i] = { key = 0, val = 0 } end
    return ptr
end
