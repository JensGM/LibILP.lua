-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/basiclu_kernel.cc and basiclu_kernel.h, HiGHS 1.16.0. MIT licence.
--
-- BasicLuKernel: an LuFactorization by BASICLU's object interface, used with
-- ForrestTomlin when the parameter lu_kernel is positive. BASICLU is H.basiclu
-- (src/ipm/basiclu/), read when called; its constants are taken from
-- H.basiclu, or from H where it puts them there.
-- Needs lu_factorization and sparse_matrix.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local vecClear, vecPush, vecResize = H.vecClear, H.vecPush, H.vecResize

local function BLU(name)
    local basiclu = H.basiclu
    local value = basiclu and basiclu[name]
    if value == nil then value = H[name] end
    if value == nil then H.notPorted("BASICLU: " .. name) end
    return value
end
Ipx.BLU = BLU

local BasicLuKernel = setmetatable({}, { __index = Ipx.LuFactorization })
BasicLuKernel.__index = BasicLuKernel
Ipx.BasicLuKernel = BasicLuKernel

function BasicLuKernel.new()
    return setmetatable({ stability_ = 0.0 }, BasicLuKernel)
end

function BasicLuKernel:_Factorize(dim, Bbegin, Bend, Bi, Bx, pivottol, strict_abs_pivottol,
                                  L, U, rowperm, colperm, dependent_cols)
    -- (struct BasicLuHelper, which frees the object when it goes out of scope)
    local obj = {}
    local err = BLU("basiclu_obj_initialize")(obj, dim)
    if err == BLU("BASICLU_ERROR_out_of_memory") then error("std::bad_alloc") end
    if err ~= BLU("BASICLU_OK") then error("basiclu_obj_initialize failed") end
    obj.xstore[BLU("BASICLU_REL_PIVOT_TOLERANCE")] = pivottol
    if strict_abs_pivottol then
        obj.xstore[BLU("BASICLU_ABS_PIVOT_TOLERANCE")] = Ipx.kLuDependencyTol
        obj.xstore[BLU("BASICLU_REMOVE_COLUMNS")] = 1
    end
    err = BLU("basiclu_obj_factorize")(obj, Bbegin, Bend, Bi, Bx)
    if err == BLU("BASICLU_ERROR_out_of_memory") then error("std::bad_alloc") end
    if err ~= BLU("BASICLU_OK") and err ~= BLU("BASICLU_WARNING_singular_matrix") then
        error("basiclu_obj_factorize failed")
    end
    -- Extract factors. Dependent columns are at the end of the BASICLU pivot
    -- sequence.
    local rank = obj.xstore[BLU("BASICLU_RANK")]
    vecClear(dependent_cols)
    for k = rank, dim - 1 do vecPush(dependent_cols, k) end
    L:resize(dim, dim, dim + obj.xstore[BLU("BASICLU_LNZ")])
    U:resize(dim, dim, dim + obj.xstore[BLU("BASICLU_UNZ")])
    vecResize(rowperm, dim, 0)
    vecResize(colperm, dim, 0)
    err = BLU("basiclu_obj_get_factors")(obj, rowperm, colperm, L:colptr(), L:rowidx(), L:values(),
        U:colptr(), U:rowidx(), U:values())
    if err ~= BLU("BASICLU_OK") then error("basiclu_obj_get_factors failed") end
    -- Remove unit diagonal from L.
    Ipx.RemoveDiagonal(L, nil)
    BLU("basiclu_obj_free")(obj)
end
