-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/libmetis/options.c, HiGHS 1.16.0 (METIS 5.2.1, Apache 2.0 licence).
-- MIT licence.
--
-- This file contains various routines for dealing with options and ctrl_t. PrintCtrl prints
-- nothing (no output in the port). FreeCtrl(&ctrl) returns nil for the caller to assign.
local H = LibILP.highs
local M = H.metis

local real_t = M.real_t
local GETOPTION = M.GETOPTION

-- This function creates and sets the run parameters (ctrl_t)
function M.SetupCtrl(optype, options, ncon, nparts, tpwgts, ubvec)
    local ctrl = {
        -- memset((void *)ctrl, 0, sizeof(ctrl_t))
        optype = 0, dbglvl = 0, ctype = 0, iptype = 0, rtype = 0, CoarsenTo = 0, no2hop = 0,
        nseps = 0, ufactor = 0, compress = 0, ccorder = 0, seed = 0, niter = 0, dropedges = 0,
        maxvwgt = nil, ncon = 0, nparts = 0, pfactor = 0, ubfactors = nil, tpwgts = nil,
        pijbm = nil, cfactor = 0, mcore = nil, rng_state = 0,
    }

    if optype == M.METIS_OP_OMETIS then
        ctrl.rtype = GETOPTION(options, M.METIS_OPTION_RTYPE, M.METIS_RTYPE_SEP1SIDED)
        ctrl.iptype = GETOPTION(options, M.METIS_OPTION_IPTYPE, M.METIS_IPTYPE_EDGE)
        ctrl.nseps = GETOPTION(options, M.METIS_OPTION_NSEPS, 1)
        ctrl.niter = GETOPTION(options, M.METIS_OPTION_NITER, 10)
        ctrl.ufactor = GETOPTION(options, M.METIS_OPTION_UFACTOR, M.OMETIS_DEFAULT_UFACTOR)
        ctrl.compress = GETOPTION(options, M.METIS_OPTION_COMPRESS, 1)
        ctrl.ccorder = GETOPTION(options, M.METIS_OPTION_CCORDER, 0)
        ctrl.pfactor = real_t(0.1 * GETOPTION(options, M.METIS_OPTION_PFACTOR, 0))
        ctrl.CoarsenTo = 100
    else
        M.GK_ERREXIT("Unknown optype of " .. tostring(optype))
    end

    -- common options
    ctrl.ctype = GETOPTION(options, M.METIS_OPTION_CTYPE, M.METIS_CTYPE_SHEM)
    ctrl.no2hop = GETOPTION(options, M.METIS_OPTION_NO2HOP, 0)
    ctrl.seed = GETOPTION(options, M.METIS_OPTION_SEED, -1)
    ctrl.dbglvl = GETOPTION(options, M.METIS_OPTION_DBGLVL, 0)
    ctrl.dropedges = GETOPTION(options, M.METIS_OPTION_DROPEDGES, 0)

    -- set non-option information
    ctrl.optype = optype
    ctrl.ncon = ncon
    ctrl.nparts = nparts
    ctrl.maxvwgt = M.ismalloc(ncon, 0)
    -- (unsigned) of an idx_t: a negative seed is taken modulo 2^32
    ctrl.rng_state = (ctrl.seed == -1 and 4321 or ctrl.seed % 4294967296)

    -- setup the ubfactors
    ctrl.ubfactors = M.rsmalloc(ctrl.ncon, M.I2RUBFACTOR(ctrl.ufactor))
    if ubvec then
        M.rcopy(ctrl.ncon, ubvec, ctrl.ubfactors)
    end
    for i = 0, ctrl.ncon - 1 do
        ctrl.ubfactors[i] = real_t(ctrl.ubfactors[i] + 0.0000499)
    end

    -- Allocate memory for balance multipliers. Note that for PMETIS/OMETIS routines the memory
    -- allocated is more than required as balance multipliers for 2 parts is sufficient.
    ctrl.pijbm = M.rmalloc(nparts * ncon)

    if bit.band(ctrl.dbglvl, M.METIS_DBG_INFO) ~= 0 then M.PrintCtrl(ctrl) end

    if M.CheckParams(ctrl) == 0 then
        ctrl = M.FreeCtrl(ctrl)
        return nil
    else
        return ctrl
    end
end

-- Computes the per-partition/constraint balance multipliers
function M.Setup2WayBalMultipliers(ctrl, graph, tpwgts)
    for i = 0, 1 do
        for j = 0, graph.ncon - 1 do
            ctrl.pijbm[i * graph.ncon + j] = real_t(graph.invtvwgt[j] / tpwgts[i * graph.ncon + j])
        end
    end
end

-- This function prints the various control fields
function M.PrintCtrl(ctrl)
end

-- This function checks the validity of user-supplied parameters
function M.CheckParams(ctrl)
    if ctrl.optype == M.METIS_OP_OMETIS then
        if ctrl.ctype ~= M.METIS_CTYPE_RM and ctrl.ctype ~= M.METIS_CTYPE_SHEM then
            return 0 -- Input Error: Incorrect coarsening scheme.
        end
        if ctrl.iptype ~= M.METIS_IPTYPE_EDGE and ctrl.iptype ~= M.METIS_IPTYPE_NODE then
            return 0 -- Input Error: Incorrect initial partitioning scheme.
        end
        if ctrl.rtype ~= M.METIS_RTYPE_SEP1SIDED and ctrl.rtype ~= M.METIS_RTYPE_SEP2SIDED then
            return 0 -- Input Error: Incorrect refinement scheme.
        end
        if ctrl.nseps <= 0 then
            return 0 -- Input Error: Incorrect nseps.
        end
        if ctrl.niter <= 0 then
            return 0 -- Input Error: Incorrect niter.
        end
        if ctrl.ufactor <= 0 then
            return 0 -- Input Error: Incorrect ufactor.
        end
        if ctrl.nparts ~= 3 then
            return 0 -- Input Error: Incorrect nparts.
        end
        if ctrl.ncon ~= 1 then
            return 0 -- Input Error: Incorrect ncon.
        end
        if ctrl.compress ~= 0 and ctrl.compress ~= 1 then
            return 0 -- Input Error: Incorrect compress.
        end
        if ctrl.ccorder ~= 0 and ctrl.ccorder ~= 1 then
            return 0 -- Input Error: Incorrect ccorder.
        end
        if ctrl.pfactor < 0.0 then
            return 0 -- Input Error: Incorrect pfactor.
        end
        for i = 0, ctrl.ncon - 1 do
            if ctrl.ubfactors[i] <= 1.0 then
                return 0 -- Input Error: Incorrect ubfactor for constraint i.
            end
        end
    else
        return 0 -- Input Error: Incorrect optype
    end

    return 1
end

-- This function frees the memory associated with a ctrl_t
function M.FreeCtrl(ctrl)
    M.FreeWorkSpace(ctrl)
    ctrl.tpwgts = M.gk_free(ctrl.tpwgts)
    ctrl.pijbm = M.gk_free(ctrl.pijbm)
    ctrl.ubfactors = M.gk_free(ctrl.ubfactors)
    ctrl.maxvwgt = M.gk_free(ctrl.maxvwgt)
    return nil
end
