-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from extern/metis/GKlib/mcore.c, HiGHS 1.16.0 (GKlib of METIS 5.2.1, Apache 2.0
-- licence). MIT licence.
--
-- Functions dealing with creating and allocating mcores.
--
-- The bookkeeping of the C is kept (core size and position, the stack of malloc operations),
-- but every allocation is a new Lua table, whether the C serves it from the core or the heap:
-- gk_mcoreMalloc returns {}, and freeing drops the references. The core itself is not
-- allocated. gk_mcoreDestroy(&mcore) returns nil for the caller to assign.
local H = LibILP.highs
local M = H.metis

-- This function creates an mcore
function M.gk_mcoreCreate(coresize)
    local mcore = {
        coresize = coresize,
        corecpos = 0,
        core = nil, -- (coresize == 0 ? NULL : malloc(mcore->coresize)): not needed in Lua
        -- allocate the memory for keeping track of malloc ops
        nmops = 2048,
        cmop = 0,
        mops = {},
    }
    return mcore
end

-- This function destroys an mcore.
function M.gk_mcoreDestroy(mcore, showstats)
    if mcore == nil then return nil end
    mcore.core = nil
    mcore.mops = nil
    return nil
end

-- This function allocate space from the core/heap
function M.gk_mcoreMalloc(mcore, nbytes)
    local ptr
    -- pad to make pointers 8-byte aligned
    nbytes = nbytes + (nbytes % 8 == 0 and 0 or 8 - nbytes % 8)
    if mcore.corecpos + nbytes < mcore.coresize then
        -- service this request from the core
        ptr = {}
        mcore.corecpos = mcore.corecpos + nbytes
        M.gk_mcoreAdd(mcore, M.GK_MOPT_CORE, nbytes, ptr)
    else
        -- service this request from the heap
        ptr = {}
        M.gk_mcoreAdd(mcore, M.GK_MOPT_HEAP, nbytes, ptr)
    end
    return ptr
end

-- This function sets a marker in the stack of malloc ops to be used subsequently for freeing
-- purposes
function M.gk_mcorePush(mcore)
    M.gk_mcoreAdd(mcore, M.GK_MOPT_MARK, 0, nil)
end

-- This function frees all mops since the last push
function M.gk_mcorePop(mcore)
    while mcore.cmop > 0 do
        mcore.cmop = mcore.cmop - 1
        local mop = mcore.mops[mcore.cmop]
        local t = mop.type
        if t == M.GK_MOPT_MARK then -- push marker
            break -- goto DONE
        elseif t == M.GK_MOPT_CORE then -- core free
            if mcore.corecpos < mop.nbytes then
                M.GK_ERREXIT("Internal Error: wspace's core is about to be over-freed")
            end
            mcore.corecpos = mcore.corecpos - mop.nbytes
            mop.ptr = nil
        elseif t == M.GK_MOPT_HEAP then -- heap free
            mop.ptr = nil
        else
            M.GK_ERREXIT("Unknown mop type of " .. tostring(t))
        end
    end
end

-- Adds a memory allocation at the end of the list.
function M.gk_mcoreAdd(mcore, type, nbytes, ptr)
    if mcore.cmop == mcore.nmops then
        mcore.nmops = mcore.nmops * 2
    end
    local mop = mcore.mops[mcore.cmop]
    if mop == nil then
        mop = {}
        mcore.mops[mcore.cmop] = mop
    end
    mop.type = type
    mop.nbytes = nbytes
    mop.ptr = ptr
    mcore.cmop = mcore.cmop + 1
end

-- This function deletes the mop associated with the supplied pointer. The mop has to be a heap
-- allocation, otherwise it fails violently.
function M.gk_mcoreDel(mcore, ptr)
    for i = mcore.cmop - 1, 0, -1 do
        local mop = mcore.mops[i]
        if mop.type == M.GK_MOPT_MARK then
            M.GK_ERREXIT("Could not find pointer in mcore")
        end
        if mop.ptr == ptr then
            if mop.type ~= M.GK_MOPT_HEAP then
                M.GK_ERREXIT("Trying to delete a non-HEAP mop.")
            end
            mcore.cmop = mcore.cmop - 1
            local last = mcore.mops[mcore.cmop]
            mop.type, mop.nbytes, mop.ptr = last.type, last.nbytes, last.ptr
            return
        end
    end
    M.GK_ERREXIT("mcoreDel should never have been here!")
end
