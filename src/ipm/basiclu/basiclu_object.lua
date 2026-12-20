-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/basiclu/basiclu_object.c, basiclu_object.h and the headers
-- basiclu_obj_initialize.h, basiclu_obj_factorize.h, basiclu_obj_get_factors.h,
-- basiclu_obj_solve_dense.h, basiclu_obj_solve_sparse.h, basiclu_obj_solve_for_update.h,
-- basiclu_obj_update.h, basiclu_obj_free.h, HiGHS 1.16.0. MIT licence.
-- BASICLU is Copyright (C) 2016-2018 ERGO-Code.
--
-- struct basiclu_object is a table the caller makes ({}) and passes to
-- basiclu_obj_initialize(obj, m), which sets its fields:
--
--     istore, xstore           the BASICLU instance (H.vec tables)
--     Li, Ui, Wi, Lx, Ux, Wx   the factor arrays (H.vec tables, grown in place)
--     lhs, ilhs, nzlhs         the solution after solve_sparse() and solve_for_update()
--     realloc_factor           arrays are reallocated for max(realloc_factor, 1.0) times the
--                              required size. Default: 1.5
--
-- User code should only access xstore (read/write: parameters and info values), lhs, ilhs,
-- nzlhs (read only) and realloc_factor (read/write).
--
-- Calls (each returns the status; see the headers named above):
--
--     basiclu_obj_initialize(obj, m)
--     basiclu_obj_factorize(obj, Bbegin, Bend, Bi, Bx)
--     basiclu_obj_get_factors(obj, rowperm, colperm, Lcolptr, Lrowidx, Lvalue, Ucolptr, Urowidx, Uvalue)
--     basiclu_obj_solve_dense(obj, rhs, lhs, trans)
--     basiclu_obj_solve_sparse(obj, nzrhs, irhs, xrhs, trans)
--     basiclu_obj_solve_for_update(obj, nzrhs, irhs, xrhs, trans, want_solution)
--     basiclu_obj_update(obj, xtbl)
--     basiclu_obj_free(obj)                 (returns nothing)
--
-- want_solution is a number (nonzero to compute the solution); true and false are accepted.
-- Memory: malloc and realloc become H.vecNew and H.vecResize (new entries zero), which cannot
-- fail, so BASICLU_ERROR_out_of_memory is never returned; free() drops the tables.
local H = LibILP.highs
local basiclu = H.basiclu

local vecNew, vecResize = H.vecNew, H.vecResize
local trunc, fmax = basiclu.trunc, basiclu.fmax
local lu_initialize = basiclu.lu_initialize
local basiclu_factorize = basiclu.basiclu_factorize
local basiclu_get_factors = basiclu.basiclu_get_factors
local basiclu_solve_dense = basiclu.basiclu_solve_dense
local basiclu_solve_sparse = basiclu.basiclu_solve_sparse
local basiclu_solve_for_update = basiclu.basiclu_solve_for_update
local basiclu_update = basiclu.basiclu_update

local BASICLU_OK = basiclu.BASICLU_OK
local BASICLU_REALLOCATE = basiclu.BASICLU_REALLOCATE
local BASICLU_ERROR_argument_missing = basiclu.BASICLU_ERROR_argument_missing
local BASICLU_ERROR_invalid_argument = basiclu.BASICLU_ERROR_invalid_argument
local BASICLU_ERROR_invalid_object = basiclu.BASICLU_ERROR_invalid_object
local BASICLU_MEMORYL = basiclu.BASICLU_MEMORYL
local BASICLU_MEMORYU = basiclu.BASICLU_MEMORYU
local BASICLU_MEMORYW = basiclu.BASICLU_MEMORYW
local BASICLU_ADD_MEMORYL = basiclu.BASICLU_ADD_MEMORYL
local BASICLU_ADD_MEMORYU = basiclu.BASICLU_ADD_MEMORYU
local BASICLU_ADD_MEMORYW = basiclu.BASICLU_ADD_MEMORYW
local BASICLU_DIM = basiclu.BASICLU_DIM
local BASICLU_SPARSE_THRESHOLD = basiclu.BASICLU_SPARSE_THRESHOLD

--
-- lu_reallocix() - reallocate two arrays
--
-- @nz new number of elements per array
-- @p_Ai location of pointer to integer memory
-- @p_Ax location of pointer to floating point memory
--
-- If a reallocation fails, then do not overwrite the old pointer.
--
-- Return: BASICLU_OK or BASICLU_ERROR_out_of_memory
--
-- (The arrays are resized in place: Ai and Ax are the tables.)
local function lu_reallocix(nz, Ai, Ax)
    vecResize(Ai, nz, 0)
    vecResize(Ax, nz, 0)
    return BASICLU_OK
end

--
-- lu_realloc_obj()
--
-- reallocate Li,Lx and/or Ui,Ux and/or Wi,Wx as requested in xstore
--
-- Return: BASICLU_OK or BASICLU_ERROR_out_of_memory
--
local function lu_realloc_obj(obj)
    local xstore = obj.xstore
    local addmemL = trunc(xstore[BASICLU_ADD_MEMORYL])
    local addmemU = trunc(xstore[BASICLU_ADD_MEMORYU])
    local addmemW = trunc(xstore[BASICLU_ADD_MEMORYW])
    local realloc_factor = fmax(1.0, obj.realloc_factor)
    local nelem
    local status = BASICLU_OK

    if status == BASICLU_OK and addmemL > 0 then
        nelem = trunc(xstore[BASICLU_MEMORYL] + addmemL)
        nelem = trunc(nelem * realloc_factor)
        status = lu_reallocix(nelem, obj.Li, obj.Lx)
        if status == BASICLU_OK then
            xstore[BASICLU_MEMORYL] = nelem
        end
    end
    if status == BASICLU_OK and addmemU > 0 then
        nelem = trunc(xstore[BASICLU_MEMORYU] + addmemU)
        nelem = trunc(nelem * realloc_factor)
        status = lu_reallocix(nelem, obj.Ui, obj.Ux)
        if status == BASICLU_OK then
            xstore[BASICLU_MEMORYU] = nelem
        end
    end
    if status == BASICLU_OK and addmemW > 0 then
        nelem = trunc(xstore[BASICLU_MEMORYW] + addmemW)
        nelem = trunc(nelem * realloc_factor)
        status = lu_reallocix(nelem, obj.Wi, obj.Wx)
        if status == BASICLU_OK then
            xstore[BASICLU_MEMORYW] = nelem
        end
    end
    return status
end

--
-- isvalid() - test if @obj is an allocated BASICLU object
--
local function isvalid(obj)
    return obj and obj.istore and obj.xstore
end

--
-- lu_clear_lhs() - reset contents of lhs to zero
--
local function lu_clear_lhs(obj)
    local m = trunc(obj.xstore[BASICLU_DIM])
    local nzsparse = trunc(obj.xstore[BASICLU_SPARSE_THRESHOLD] * m)
    local nz = obj.nzlhs

    if nz ~= 0 then
        if nz <= nzsparse then
            for p = 0, nz - 1 do
                obj.lhs[obj.ilhs[p]] = 0
            end
        else
            local lhs = obj.lhs
            for i = 0, m - 1 do lhs[i] = 0 end
        end
        obj.nzlhs = 0
    end
end

--
-- basiclu_obj_initialize()
--
function basiclu.basiclu_obj_initialize(obj, m)
    local imemsize, xmemsize, fmemsize

    if not obj then
        return BASICLU_ERROR_argument_missing
    end
    if m < 0 then
        return BASICLU_ERROR_invalid_argument
    end

    if m == 0 then
        obj.istore = nil
        obj.xstore = nil
        obj.Li = nil
        obj.Lx = nil
        obj.Ui = nil
        obj.Ux = nil
        obj.Wi = nil
        obj.Wx = nil
        obj.lhs = nil
        obj.ilhs = nil
        obj.nzlhs = 0
        return BASICLU_OK
    end

    imemsize = basiclu.BASICLU_SIZE_ISTORE_1 + basiclu.BASICLU_SIZE_ISTORE_M * m
    xmemsize = basiclu.BASICLU_SIZE_XSTORE_1 + basiclu.BASICLU_SIZE_XSTORE_M * m
    fmemsize = m -- initial length of Li, Lx, Ui, Ux, Wi, Wx

    -- malloc: the new arrays are zero
    obj.istore = vecNew(imemsize, 0)
    obj.xstore = vecNew(xmemsize, 0)
    obj.Li = vecNew(fmemsize, 0)
    obj.Lx = vecNew(fmemsize, 0)
    obj.Ui = vecNew(fmemsize, 0)
    obj.Ux = vecNew(fmemsize, 0)
    obj.Wi = vecNew(fmemsize, 0)
    obj.Wx = vecNew(fmemsize, 0)
    obj.lhs = vecNew(m, 0)
    obj.ilhs = vecNew(m, 0)
    obj.nzlhs = 0
    obj.realloc_factor = 1.5

    lu_initialize(m, obj.istore, obj.xstore)
    obj.xstore[BASICLU_MEMORYL] = fmemsize
    obj.xstore[BASICLU_MEMORYU] = fmemsize
    obj.xstore[BASICLU_MEMORYW] = fmemsize
    return BASICLU_OK
end

--
-- basiclu_obj_free()
--
function basiclu.basiclu_obj_free(obj)
    if obj then
        obj.istore = nil
        obj.xstore = nil
        obj.Li = nil
        obj.Lx = nil
        obj.Ui = nil
        obj.Ux = nil
        obj.Wi = nil
        obj.Wx = nil
        obj.lhs = nil
        obj.ilhs = nil
        obj.nzlhs = -1
    end
end

--
-- basiclu_obj_factorize()
--
function basiclu.basiclu_obj_factorize(obj, Bbegin, Bend, Bi, Bx)
    local status

    if not isvalid(obj) then
        return BASICLU_ERROR_invalid_object
    end

    status = basiclu_factorize(obj.istore, obj.xstore, obj.Li, obj.Lx, obj.Ui, obj.Ux, obj.Wi, obj.Wx,
        Bbegin, Bend, Bi, Bx, 0)

    while status == BASICLU_REALLOCATE do
        status = lu_realloc_obj(obj)
        if status ~= BASICLU_OK then
            break
        end
        status = basiclu_factorize(obj.istore, obj.xstore, obj.Li, obj.Lx, obj.Ui, obj.Ux, obj.Wi, obj.Wx,
            Bbegin, Bend, Bi, Bx, 1)
    end

    return status
end

--
-- basiclu_obj_get_factors()
--
function basiclu.basiclu_obj_get_factors(obj, rowperm, colperm, Lcolptr, Lrowidx, Lvalue, Ucolptr, Urowidx,
                                         Uvalue)
    if not isvalid(obj) then
        return BASICLU_ERROR_invalid_object
    end

    return basiclu_get_factors(obj.istore, obj.xstore, obj.Li, obj.Lx, obj.Ui, obj.Ux, obj.Wi, obj.Wx,
        rowperm, colperm, Lcolptr, Lrowidx, Lvalue, Ucolptr, Urowidx, Uvalue)
end

--
-- basiclu_obj_solve_dense()
--
function basiclu.basiclu_obj_solve_dense(obj, rhs, lhs, trans)
    if not isvalid(obj) then
        return BASICLU_ERROR_invalid_object
    end

    return basiclu_solve_dense(obj.istore, obj.xstore, obj.Li, obj.Lx, obj.Ui, obj.Ux, obj.Wi, obj.Wx,
        rhs, lhs, trans)
end

--
-- basiclu_obj_solve_sparse()
--
function basiclu.basiclu_obj_solve_sparse(obj, nzrhs, irhs, xrhs, trans)
    if not isvalid(obj) then
        return BASICLU_ERROR_invalid_object
    end

    lu_clear_lhs(obj)
    local status, nzlhs = basiclu_solve_sparse(obj.istore, obj.xstore, obj.Li, obj.Lx, obj.Ui, obj.Ux,
        obj.Wi, obj.Wx, nzrhs, irhs, xrhs, obj.ilhs, obj.lhs, trans)
    if nzlhs then obj.nzlhs = nzlhs end -- &obj->nzlhs
    return status
end

--
-- basiclu_obj_solve_for_update()
--
function basiclu.basiclu_obj_solve_for_update(obj, nzrhs, irhs, xrhs, trans, want_solution)
    local status = BASICLU_OK

    if not isvalid(obj) then
        return BASICLU_ERROR_invalid_object
    end

    -- want_solution ? &obj->nzlhs : NULL; without it the solution is not computed, which here
    -- is said by leaving out ilhs and lhs
    local want = want_solution and want_solution ~= 0
    lu_clear_lhs(obj)
    while status == BASICLU_OK do
        local nzlhs
        status, nzlhs = basiclu_solve_for_update(obj.istore, obj.xstore, obj.Li, obj.Lx, obj.Ui, obj.Ux,
            obj.Wi, obj.Wx, nzrhs, irhs, xrhs, want and obj.ilhs or nil, want and obj.lhs or nil, trans)
        if nzlhs then obj.nzlhs = nzlhs end
        if status ~= BASICLU_REALLOCATE then
            break
        end
        status = lu_realloc_obj(obj)
    end

    return status
end

--
-- basiclu_obj_update()
--
function basiclu.basiclu_obj_update(obj, xtbl)
    local status = BASICLU_OK

    if not isvalid(obj) then
        return BASICLU_ERROR_invalid_object
    end

    while status == BASICLU_OK do
        status = basiclu_update(obj.istore, obj.xstore, obj.Li, obj.Lx, obj.Ui, obj.Ux, obj.Wi, obj.Wx, xtbl)
        if status ~= BASICLU_REALLOCATE then
            break
        end
        status = lu_realloc_obj(obj)
    end

    return status
end
