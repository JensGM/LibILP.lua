-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/metislib.h with defs.h, macros.h, struct.h, gklib_defs.h,
-- proto.h, metis_mangle.h and stdheaders.h, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- The constants and macros of libmetis. The structs of struct.h are tables with the C field
-- names:
--
--   graph_t: made by CreateGraph (graph.lua); nvtxs, nedges, ncon, xadj, vwgt, vsize, adjncy,
--     adjwgt, xadj_orig, adjncy_orig, tvwgt, invtvwgt, free_xadj, ..., cmap, label, mincut,
--     minvol, where, pwgts, nbnd, bndptr, bndind, id, ed, nrinfo, droppedewgt, coarser, finer.
--     nrinfo is an array of nrinfo_t, each { edegrees = { [0] = , [1] = } }.
--   ctrl_t: made by SetupCtrl (options.lua); optype, dbglvl, ctype, iptype, rtype, CoarsenTo,
--     no2hop, nseps, ufactor, compress, ccorder, seed, niter, dropedges, maxvwgt, ncon, nparts,
--     pfactor, ubfactors, tpwgts, pijbm, cfactor, mcore, rng_state.
--
-- The renaming macros of metis_mangle.h (Balance2Way -> Highs_metis_Balance2Way, ...) only
-- keep the C symbols apart from another METIS; the Lua functions have the plain names.
local H = LibILP.highs
local M = H.metis

-- defs.h
M.METISTITLE = "METIS 5.2.1 Copyright 1998-22, Regents of the University of Minnesota\n"

M.HTLENGTH = 8191 -- ((1<<13)-1)

M.INIT_MAXNAD = 200 -- Initial number of maximum number of adjacent domains.

M.UNMATCHED = -1

M.LARGENIPARTS = 7 -- Number of random initial partitions
M.SMALLNIPARTS = 5 -- Number of random initial partitions

M.COARSEN_FRACTION = 0.85 -- Node reduction between successive coarsening levels

M.COMPRESSION_FRACTION = 0.85

M.MMDSWITCH = 120

M.OMETIS_DEFAULT_UFACTOR = 200

-- macros.h

-- gets the appropriate option value
function M.GETOPTION(options, idx, defval)
    if options == nil or options[idx] == -1 then return defval end
    return options[idx]
end

-- converts a user provided ufactor into a real ubfactor (a double; it becomes real_t where it
-- is stored)
function M.I2RUBFACTOR(ufactor)
    return 1.0 + 0.001 * ufactor
end

-- WCOREPUSH and WCOREPOP are wspacepush(ctrl) and wspacepop(ctrl), written out.

-- These macros insert and remove nodes from a Direct Access list. They change n, so the new n
-- is returned: n = ListInsert(n, lind, lptr, i).
function M.ListInsert(n, lind, lptr, i)
    lind[n] = i
    lptr[i] = n
    return n + 1
end

function M.ListDelete(n, lind, lptr, i)
    n = n - 1
    lind[lptr[i]] = lind[n]
    lptr[lind[n]] = lptr[i]
    lptr[i] = -1
    return n
end

-- These macros insert and remove nodes from the boundary list
M.BNDInsert = M.ListInsert
M.BNDDelete = M.ListDelete

-- sizeof() of the C types, for the byte counts of the workspace
M.SIZEOF_IDX_T = 4
M.SIZEOF_REAL_T = 4
M.SIZEOF_IKV_T = 8
M.SIZEOF_RKV_T = 8
M.SIZEOF_POINTER = 8
