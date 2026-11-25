-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/basiclu_wrapper.cc and basiclu_wrapper.h, HiGHS 1.16.0. MIT licence.
--
-- BasicLu: the LuUpdate of IPX by BASICLU (H.basiclu, src/ipm/basiclu/,
-- read when called), the default (parameter lu_kernel <= 0).
--
-- The progress log of the factorization (logFactorization) and the debug
-- output are dropped. basiclu_wallclock() is H.getWallTime() if it is there,
-- else 0.
-- Needs lu_update, basiclu_kernel (for its lookup of BASICLU's names) and
-- sparse_matrix.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local math_floor = math.floor
local vec, vecNew, vecResize, vecClear, vecPush = H.vec, H.vecNew, H.vecResize, H.vecClear, H.vecPush
local BLU = Ipx.BLU

local BasicLu = setmetatable({}, { __index = Ipx.LuUpdate })
BasicLu.__index = BasicLu
Ipx.BasicLu = BasicLu

-- When memory is reallocated, allocate for kReallocFactor*required amount.
BasicLu.kReallocFactor = 1.5

function Ipx.basiclu_wallclock()
    local getWallTime = H.getWallTime
    return getWallTime and getWallTime() or 0
end

function BasicLu.new(control, dim)
    local self = setmetatable({ control_ = control, updates_ = 0 }, BasicLu)
    local size = BLU("BASICLU_SIZE_ISTORE_1") + BLU("BASICLU_SIZE_ISTORE_M") * dim
    self.istore_ = vecNew(size, 0)
    self.xstore_ = vecNew(size, 0.0)
    local status = BLU("basiclu_initialize")(dim, self.istore_, self.xstore_)
    if status ~= BLU("BASICLU_OK") then
        -- throw std::logic_error("basiclu_initialize failed") (dim 0: a model
        -- whose rows were all free). The port has no exceptions: the error is
        -- recorded in the control, the callers up to LpSolver::Solve return at
        -- once, and solveLpIpx hands it to the catch of solveLp.
        control.exception_ = "basiclu_initialize failed"
        return nil
    end
    -- Set initial size of BASICLU work arrays to 1 element, so that data()
    -- does not return NULL (not sure if it would if size is 0).
    self.Li_ = vecNew(1, 0)
    self.Lx_ = vecNew(1, 0.0)
    self.Ui_ = vecNew(1, 0)
    self.Ux_ = vecNew(1, 0.0)
    self.Wi_ = vecNew(1, 0)
    self.Wx_ = vecNew(1, 0.0)
    local xstore_ = self.xstore_
    xstore_[BLU("BASICLU_MEMORYL")] = 1
    xstore_[BLU("BASICLU_MEMORYU")] = 1
    xstore_[BLU("BASICLU_MEMORYW")] = 1
    self.fill_factor_ = 0.0
    return self
end

function BasicLu:_Factorize(Bbegin, Bend, Bi, Bx, strict_abs_pivottol)
    local xstore_ = self.xstore_
    local status
    if strict_abs_pivottol then
        xstore_[BLU("BASICLU_REMOVE_COLUMNS")] = 1
        xstore_[BLU("BASICLU_ABS_PIVOT_TOLERANCE")] = Ipx.kLuDependencyTol
    else
        xstore_[BLU("BASICLU_REMOVE_COLUMNS")] = 0
        xstore_[BLU("BASICLU_ABS_PIVOT_TOLERANCE")] = 1e-14 -- BASICLU default
    end
    local basiclu_factorize = BLU("basiclu_factorize")
    local BASICLU_REALLOCATE = BLU("BASICLU_REALLOCATE")
    local ncall = 0
    while true do
        status = basiclu_factorize(self.istore_, xstore_, self.Li_, self.Lx_, self.Ui_, self.Ux_, self.Wi_, self.Wx_,
            Bbegin, Bend, Bi, Bx, ncall)
        -- (logFactorization: the progress log is dropped)
        if status ~= BASICLU_REALLOCATE then break end
        self:Reallocate()
        ncall = ncall + 1
    end
    if status == BLU("BASICLU_WARNING_timeout") then return H.IPX_ERROR_time_interrupt end
    if status ~= BLU("BASICLU_OK") and status ~= BLU("BASICLU_WARNING_singular_matrix") then
        error("basiclu_factorize failed")
    end

    local matrix_nz = xstore_[BLU("BASICLU_MATRIX_NZ")]
    local lnz = xstore_[BLU("BASICLU_LNZ")]
    local unz = xstore_[BLU("BASICLU_UNZ")]
    local dim = xstore_[BLU("BASICLU_DIM")]
    self.fill_factor_ = 1.0 * (lnz + unz + dim) / matrix_nz
    local stability = xstore_[BLU("BASICLU_RESIDUAL_TEST")]
    -- (debug output of normLinv, normUinv and stability)
    local ret = 0
    if stability > Ipx.kLuStabilityThreshold then ret = ret + 1 end
    if status == BLU("BASICLU_WARNING_singular_matrix") then ret = ret + 2 end
    return ret
end

function BasicLu:_GetFactors(L, U, rowperm, colperm, dependent_cols)
    local xstore_ = self.xstore_
    local Lbegin, Ubegin, Lindex, Uindex, Lvalue, Uvalue
    local dim = xstore_[BLU("BASICLU_DIM")]
    if L then
        local lnz = xstore_[BLU("BASICLU_LNZ")]
        L:resize(dim, dim, dim + lnz)
        Lbegin = L:colptr()
        Lindex = L:rowidx()
        Lvalue = L:values()
    end
    if U then
        local unz = xstore_[BLU("BASICLU_UNZ")]
        U:resize(dim, dim, dim + unz)
        Ubegin = U:colptr()
        Uindex = U:rowidx()
        Uvalue = U:values()
    end
    local status = BLU("basiclu_get_factors")(self.istore_, xstore_, self.Li_, self.Lx_, self.Ui_, self.Ux_,
        self.Wi_, self.Wx_, rowperm, colperm, Lbegin, Lindex, Lvalue, Ubegin, Uindex, Uvalue)
    if status ~= BLU("BASICLU_OK") then error("basiclu_get_factors failed") end
    if L then
        -- Remove unit diagonal from L.
        Ipx.RemoveDiagonal(L, nil)
    end
    if dependent_cols then
        -- Dependent columns are at the end of the BASICLU pivot sequence.
        local rank = xstore_[BLU("BASICLU_RANK")]
        vecClear(dependent_cols)
        for k = rank, dim - 1 do vecPush(dependent_cols, k) end
    end
end

function BasicLu:_SolveDense(rhs, lhs, trans)
    local status = BLU("basiclu_solve_dense")(self.istore_, self.xstore_, self.Li_, self.Lx_, self.Ui_, self.Ux_,
        self.Wi_, self.Wx_, rhs, lhs, trans)
    if status ~= BLU("BASICLU_OK") then error("basiclu_solve_dense failed") end
end

-- basiclu_solve_for_update with its loop over reallocations. Returns status
-- and nzlhs. (H.basiclu's form has no p_nzlhs argument: it computes the
-- solution when ilhs and xlhs are given and returns nzlhs after the status.)
function BasicLu:SolveForUpdateLoop(nzrhs, bi, bx, ilhs, xlhs, trans)
    local basiclu_solve_for_update = BLU("basiclu_solve_for_update")
    local BASICLU_REALLOCATE = BLU("BASICLU_REALLOCATE")
    local status, nzlhs
    while true do
        status, nzlhs = basiclu_solve_for_update(self.istore_, self.xstore_, self.Li_, self.Lx_, self.Ui_, self.Ux_,
            self.Wi_, self.Wx_, nzrhs, bi, bx, ilhs, xlhs, trans)
        if status ~= BASICLU_REALLOCATE then break end
        self:Reallocate()
    end
    return status, nzlhs
end

function BasicLu:_FtranForUpdate(nzrhs, bi, bx, lhs)
    if lhs == nil then
        local status = self:SolveForUpdateLoop(nzrhs, bi, bx, nil, nil, "N")
        if status ~= BLU("BASICLU_OK") then error("basiclu_solve_for_update (ftran without lhs) failed") end
        return
    end
    lhs:set_to_zero()
    local status, nzlhs = self:SolveForUpdateLoop(nzrhs, bi, bx, lhs:pattern(), lhs:elements(), "N")
    if status ~= BLU("BASICLU_OK") then error("basiclu_solve_for_update (ftran with lhs) failed") end
    lhs:set_nnz(nzlhs)
end

function BasicLu:_BtranForUpdate(j, lhs)
    if lhs == nil then
        local status = self:SolveForUpdateLoop(0, vec(j), nil, nil, nil, "T")
        if status ~= BLU("BASICLU_OK") then error("basiclu_solve_for_update (btran without lhs) failed") end
        return
    end
    lhs:set_to_zero()
    local status, nzlhs = self:SolveForUpdateLoop(0, vec(j), nil, lhs:pattern(), lhs:elements(), "T")
    if status ~= BLU("BASICLU_OK") then error("basiclu_solve_for_update (btran with lhs) failed") end
    lhs:set_nnz(nzlhs)
end

function BasicLu:_Update(pivot)
    local xstore_ = self.xstore_
    local basiclu_update = BLU("basiclu_update")
    local BASICLU_REALLOCATE = BLU("BASICLU_REALLOCATE")
    local status
    while true do
        status = basiclu_update(self.istore_, xstore_, self.Li_, self.Lx_, self.Ui_, self.Ux_, self.Wi_, self.Wx_,
            pivot)
        if status ~= BASICLU_REALLOCATE then break end
        self:Reallocate()
    end
    if status ~= BLU("BASICLU_OK") and status ~= BLU("BASICLU_ERROR_singular_update") then
        error("basiclu_update failed")
    end
    if status == BLU("BASICLU_ERROR_singular_update") then return -1 end
    -- (debug output if a new eta entry is large)
    -- stability check
    local pivot_error = xstore_[BLU("BASICLU_PIVOT_ERROR")]
    if pivot_error > Ipx.kFtDiagErrorTol then return 1 end
    return 0
end

function BasicLu:_NeedFreshFactorization()
    local xstore_ = self.xstore_
    local dim = xstore_[BLU("BASICLU_DIM")]
    local nforrest = xstore_[BLU("BASICLU_NFORREST")]
    local update_cost = xstore_[BLU("BASICLU_UPDATE_COST")]
    return nforrest == dim or update_cost > 1.0
end

function BasicLu:_fill_factor() return self.fill_factor_ end

function BasicLu:_pivottol(new_pivottol)
    if new_pivottol == nil then return self.xstore_[BLU("BASICLU_REL_PIVOT_TOLERANCE")] end
    self.xstore_[BLU("BASICLU_REL_PIVOT_TOLERANCE")] = new_pivottol
end

function BasicLu:_timeStart(new_time_start) self.xstore_[BLU("BASICLU_TIME_START")] = new_time_start end
function BasicLu:_timeLimit(new_time_limit) self.xstore_[BLU("BASICLU_TIME_LIMIT")] = new_time_limit end

-- Reallocates (Li,Lx), (Ui,Ux) and/or (Wi,Wx) as requested by BASICLU.
-- (The vectors are resized in place, so BASICLU keeps the same tables.)
function BasicLu:Reallocate()
    local xstore_ = self.xstore_
    local kReallocFactor = BasicLu.kReallocFactor
    if xstore_[BLU("BASICLU_ADD_MEMORYL")] > 0 then
        local new_size = xstore_[BLU("BASICLU_MEMORYL")] + xstore_[BLU("BASICLU_ADD_MEMORYL")]
        new_size = math_floor(new_size * kReallocFactor)
        vecResize(self.Li_, new_size, 0)
        vecResize(self.Lx_, new_size, 0.0)
        xstore_[BLU("BASICLU_MEMORYL")] = new_size
    end
    if xstore_[BLU("BASICLU_ADD_MEMORYU")] > 0 then
        local new_size = xstore_[BLU("BASICLU_MEMORYU")] + xstore_[BLU("BASICLU_ADD_MEMORYU")]
        new_size = math_floor(new_size * kReallocFactor)
        vecResize(self.Ui_, new_size, 0)
        vecResize(self.Ux_, new_size, 0.0)
        xstore_[BLU("BASICLU_MEMORYU")] = new_size
    end
    if xstore_[BLU("BASICLU_ADD_MEMORYW")] > 0 then
        local new_size = xstore_[BLU("BASICLU_MEMORYW")] + xstore_[BLU("BASICLU_ADD_MEMORYW")]
        new_size = math_floor(new_size * kReallocFactor)
        vecResize(self.Wi_, new_size, 0)
        vecResize(self.Wx_, new_size, 0.0)
        xstore_[BLU("BASICLU_MEMORYW")] = new_size
    end
end
