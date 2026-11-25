-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/Model.cpp and Model.h, HiGHS 1.16.0. MIT licence.
--
-- Optimization problem:
-- min  c^T * x + 1/2 x^T * Q * x
-- s.t. A * x = b
--      x - xl = lower
--      x + xu = upper
--      xl, xu >= 0
--
-- A is of size num_con x num_var, stored in CSC format using ptr, rows, vals.
--
-- See Schork, Gondzio "Implementation of an interior point method with basis
-- preconditioning", Math. Prog. Comput. 12, 2020
--
-- Hipo.Model.new(). The members keep their names (n_, m_, A_, ...); the
-- preprocessing actions of PreProcess read and write them. constraints are
-- one-character strings. Called as in C++: model:init(lp, Q) returns the
-- status; model:postprocess(x, xl, xu, slack, y, zl, zu, it) fills the vectors
-- in place. print and printDense only write (no output in the port).
-- fillInIpxData (ipm/IpxWrapper) is read when init and loadIntoIpx are called.
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local kHighsInf = H.kHighsInf
local vec, vecNew, vecResize, vecCopy = H.vec, H.vecNew, H.vecResize, H.vecCopy
local math_abs = math.abs
local huge = math.huge

-- std::max and std::min, which differ from math.max and math.min when one argument is nan
local math_max, math_min = H.stdmax, H.stdmin -- (NaN-safe in the game: util/HighsVec)

local isfinite = H.isfinite -- (NaN-safe in the game: util/HighsVec)

local function need(name)
    local found = H[name]
    if not found then H.notPorted(name) end
    return found
end

local Model = {}
Model.__index = Model
Hipo.Model = Model

function Model.new()
    return setmetatable({
        -- data of original problem
        n_orig_ = 0,
        m_orig_ = 0,
        lp_orig_ = nil,
        offset_ = 0,
        sense_ = H.ObjSense.kMinimize,
        rhs_orig_ = vec(),
        constraints_orig_ = vec(),

        -- data of reformulated problem
        n_ = 0,
        m_ = 0,
        c_ = vec(),
        b_ = vec(),
        lower_ = vec(),
        upper_ = vec(),
        A_ = H.HighsSparseMatrix.new(),
        Q_ = H.HighsHessian.new(),
        constraints_ = vec(),

        AS_nz_ = 0,
        NE_nz_lb_ = 0,
        NE_nz_ub_ = 0,

        colscale_ = vec(),
        rowscale_ = vec(),

        norm_unscaled_rhs_ = 0,
        norm_scaled_rhs_ = 0,
        norm_unscaled_obj_ = 0,
        norm_scaled_obj_ = 0,

        ready_ = false,

        preprocessor_ = Hipo.Preprocessor.new(),

        -- norms of rows and cols of A
        one_norm_cols_ = vec(),
        one_norm_rows_ = vec(),
        inf_norm_cols_ = vec(),
        inf_norm_rows_ = vec(),

        free_variables_ = vec(),

        best_lower_ = vec(),
        best_upper_ = vec(),
    }, Model)
end

function Model:init(lp, Q)
    local A_ = self.A_
    local n, m, offset = need("fillInIpxData")(lp, self.c_, self.lower_, self.upper_, A_.start_, A_.index_,
        A_.value_, self.b_, self.constraints_)
    H.tick() -- (the port's yield point; also between the steps below)
    self.n_, self.m_, self.offset_ = n, m, offset
    self.rhs_orig_ = vecCopy(self.b_)
    self.constraints_orig_ = vecCopy(self.constraints_)
    self.Q_:assign(Q)
    if self:qp() then H.completeHessian(self.n_, self.Q_) end
    self.sense_ = lp.sense_

    if self:checkData() ~= 0 then return Hipo.kErrorModel end

    self.lp_orig_ = lp
    self.n_orig_ = self.n_
    self.m_orig_ = self.m_
    A_.num_col_ = self.n_
    A_.num_row_ = self.m_

    H.tick()
    self:preprocess()
    H.tick()

    self:nzBounds()
    H.tick()
    self:computeNorms()
    H.tick()

    -- double transpose to sort indices of each column
    self.A_:ensureRowwise()
    H.tick()
    self.A_:ensureColwise()
    H.tick()

    if self:checkData() ~= 0 then return Hipo.kErrorModel end

    self.ready_ = true

    return 0
end

function Model:nzBounds()
    -- compute lower and upper bounds for the number of nonzeros in normal
    -- equations.
    local A_ = self.A_
    local mark = vecNew(self.m_, false)
    self.NE_nz_lb_ = A_.num_row_
    self.NE_nz_ub_ = A_.num_row_
    for col = 0, A_.num_col_ - 1 do
        local used = 0
        local unused = 0
        for el = A_.start_[col], A_.start_[col + 1] - 1 do
            local row = A_.index_[el]
            if mark[row] then
                used = used + 1
            else
                mark[row] = true
                unused = unused + 1
            end
        end

        self.NE_nz_ub_ = self.NE_nz_ub_ + (used + unused) * (used + unused - 1) / 2
        self.NE_nz_lb_ = self.NE_nz_lb_ + unused * (unused - 1) / 2 + used * unused
    end
    self.NE_nz_ub_ = math_min(self.NE_nz_ub_, A_.num_row_ * (A_.num_row_ + 1) / 2)

    self.AS_nz_ = A_:numNz() + A_.num_row_ + (self:qp() and self.Q_:numNz() or A_.num_col_)
end

function Model:checkData()
    -- Check if model provided by the user is ok.
    -- Return kErrorModel if something is wrong.
    local n_, m_ = self.n_, self.m_
    local c_, b_, lower_, upper_, constraints_, A_ = self.c_, self.b_, self.lower_, self.upper_, self.constraints_,
        self.A_

    -- Dimensions are valid
    if n_ <= 0 or m_ < 0 then return Hipo.kErrorModel end

    -- Vectors are of correct size
    if c_.n ~= n_ or b_.n ~= m_ or lower_.n ~= n_ or upper_.n ~= n_ or constraints_.n ~= m_ or
        A_.start_.n ~= n_ + 1 or A_.index_.n ~= A_.start_[A_.start_.n - 1] or
        A_.value_.n ~= A_.start_[A_.start_.n - 1] then
        return Hipo.kErrorModel
    end

    -- Hessian is ok, for QPs only
    if self:qp() and (self.Q_.dim_ ~= n_ or self.Q_.format_ ~= H.HessianFormat.kTriangular) then
        return Hipo.kErrorModel
    end

    -- Vectors are valid
    for i = 0, n_ - 1 do
        if not isfinite(c_[i]) then return Hipo.kErrorModel end
    end
    for i = 0, m_ - 1 do
        if not isfinite(b_[i]) then return Hipo.kErrorModel end
    end
    for i = 0, n_ - 1 do
        if not isfinite(lower_[i]) and lower_[i] ~= -huge then return Hipo.kErrorModel end
        if not isfinite(upper_[i]) and upper_[i] ~= huge then return Hipo.kErrorModel end
        if lower_[i] > upper_[i] then return Hipo.kErrorModel end
    end
    for i = 0, m_ - 1 do
        if constraints_[i] ~= "<" and constraints_[i] ~= "=" and constraints_[i] ~= ">" then
            return Hipo.kErrorModel
        end
    end

    -- Matrix is valid
    for i = 0, A_.start_[n_] - 1 do
        if not isfinite(A_.value_[i]) then return Hipo.kErrorModel end
    end

    return 0
end

function Model:preprocess() self.preprocessor_:apply(self) end

function Model:postprocess(x, xl, xu, slack, y, zl, zu, it)
    local point = Hipo.PreprocessorPoint.new(x, xl, xu, slack, y, zl, zu)
    self.preprocessor_:undo(point, self, it)
end

function Model:computeNorms()
    local infNorm = Hipo.infNorm
    local n_, m_ = self.n_, self.m_
    local c_, b_, lower_, upper_, A_ = self.c_, self.b_, self.lower_, self.upper_, self.A_

    self.norm_scaled_obj_ = infNorm(c_)

    self.norm_unscaled_obj_ = 0.0
    for i = 0, n_ - 1 do
        local val = math_abs(c_[i])
        if self:scaled() then val = val / self:colScale(i) end
        self.norm_unscaled_obj_ = math_max(self.norm_unscaled_obj_, val)
    end

    self.norm_scaled_rhs_ = infNorm(b_)
    for i = 0, lower_.n - 1 do
        local d = lower_[i]
        if isfinite(d) then self.norm_scaled_rhs_ = math_max(self.norm_scaled_rhs_, math_abs(d)) end
    end
    for i = 0, upper_.n - 1 do
        local d = upper_[i]
        if isfinite(d) then self.norm_scaled_rhs_ = math_max(self.norm_scaled_rhs_, math_abs(d)) end
    end

    self.norm_unscaled_rhs_ = 0.0
    for i = 0, m_ - 1 do
        local val = math_abs(b_[i])
        if self:scaled() then val = val / self:rowScale(i) end
        self.norm_unscaled_rhs_ = math_max(self.norm_unscaled_rhs_, val)
    end
    for i = 0, n_ - 1 do
        if isfinite(lower_[i]) then
            local val = math_abs(lower_[i])
            if self:scaled() then val = val * self:colScale(i) end
            self.norm_unscaled_rhs_ = math_max(self.norm_unscaled_rhs_, val)
        end
        if isfinite(upper_[i]) then
            local val = math_abs(upper_[i])
            if self:scaled() then val = val * self:colScale(i) end
            self.norm_unscaled_rhs_ = math_max(self.norm_unscaled_rhs_, val)
        end
    end

    -- norms of rows and cols of A
    local one_norm_cols_, one_norm_rows_ = self.one_norm_cols_, self.one_norm_rows_
    local inf_norm_cols_, inf_norm_rows_ = self.inf_norm_cols_, self.inf_norm_rows_
    vecResize(one_norm_cols_, n_)
    vecResize(one_norm_rows_, m_)
    vecResize(inf_norm_cols_, n_)
    vecResize(inf_norm_rows_, m_)
    for col = 0, n_ - 1 do
        for el = A_.start_[col], A_.start_[col + 1] - 1 do
            local row = A_.index_[el]
            local val = A_.value_[el]
            one_norm_cols_[col] = one_norm_cols_[col] + math_abs(val)
            one_norm_rows_[row] = one_norm_rows_[row] + math_abs(val)
            inf_norm_rows_[row] = math_max(inf_norm_rows_[row], math_abs(val))
            inf_norm_cols_[col] = math_max(inf_norm_cols_[col], math_abs(val))
        end
    end
end

-- (only writes a report)
function Model:print(logger) end

function Model:normScaledRhs() return self.norm_scaled_rhs_ end
function Model:normScaledObj() return self.norm_scaled_obj_ end
function Model:normUnscaledObj() return self.norm_unscaled_obj_ end
function Model:normUnscaledRhs() return self.norm_unscaled_rhs_ end

function Model:hasLb(j) return isfinite(self.lower_[j]) end
function Model:hasUb(j) return isfinite(self.upper_[j]) end

function Model:m() return self.m_ end
function Model:n() return self.n_ end
function Model:n_orig() return self.n_orig_ end
function Model:m_orig() return self.m_orig_ end
function Model:lpOrig() return self.lp_orig_ end
function Model:rhsOrig() return self.rhs_orig_ end
function Model:constraintsOrig() return self.constraints_orig_ end
function Model:qp() return not self.Q_:empty() end
function Model:nonSeparableQp() return self:qp() and not self.Q_:isDiagonal() end
function Model:sense() return self.sense_ end
function Model:A() return self.A_ end
function Model:Q() return self.Q_ end
function Model:b() return self.b_ end
function Model:c() return self.c_ end
function Model:lb(i) return self.lower_[i] end
function Model:ub(i) return self.upper_[i] end
function Model:constraint(i) return self.constraints_[i] end
function Model:colScale(i) return self:scaled() and self.colscale_[i] or 1.0 end
function Model:rowScale(i) return self:scaled() and self.rowscale_[i] or 1.0 end
function Model:ready() return self.ready_ end
function Model:scaled() return self.colscale_.n > 0 end
function Model:offset() return self.offset_ end
function Model:oneNormRows(i) return self.one_norm_rows_[i] end
function Model:oneNormCols(i) return self.one_norm_cols_[i] end
function Model:infNormRows(i) return self.inf_norm_rows_[i] end
function Model:infNormCols(i) return self.inf_norm_cols_[i] end
function Model:nzAS() return self.AS_nz_ end
function Model:nzNElb() return self.NE_nz_lb_ end
function Model:nzNEub() return self.NE_nz_ub_ end
function Model:freeVars() return self.free_variables_ end

function Model:loadIntoIpx(lps)
    local ipx_b, ipx_c, ipx_lower, ipx_upper, ipx_A_vals = vec(), vec(), vec(), vec(), vec()
    local ipx_A_ptr, ipx_A_rows = vec(), vec()
    local ipx_constraints = vec()

    if not self.lp_orig_ then return Hipo.kErrorInvalidPointer end

    local ipx_n, ipx_m, ipx_offset = need("fillInIpxData")(self.lp_orig_, ipx_c, ipx_lower, ipx_upper, ipx_A_ptr,
        ipx_A_rows, ipx_A_vals, ipx_b, ipx_constraints)

    local load_status = lps:LoadModel(ipx_n, ipx_offset, ipx_c, ipx_lower, ipx_upper, ipx_m, ipx_A_ptr, ipx_A_rows,
        ipx_A_vals, ipx_b, ipx_constraints)

    return load_status
end

-- (only writes to stdout)
function Model:printDense() end

function Model:adjustFreeVars(x, xl, xu, logger)
    local lower_, upper_ = self.lower_, self.upper_
    local free_variables_ = self.free_variables_
    for k = 0, free_variables_.n - 1 do
        local i = free_variables_[k]
        if x[i] < lower_[i] * Hipo.kFreeVarsCloseRatio then
            -- getting close to lower bound
            local new_lower = x[i] / Hipo.kFreeVarsCloseRatio
            lower_[i] = new_lower
            xl[i] = x[i] - lower_[i]
        end
        if x[i] > upper_[i] * Hipo.kFreeVarsCloseRatio then
            -- getting close to upper bound
            local new_upper = x[i] / Hipo.kFreeVarsCloseRatio
            upper_[i] = new_upper
            xu[i] = upper_[i] - x[i]
        end
    end
end

function Model:saveBounds()
    local free_variables_ = self.free_variables_
    vecResize(self.best_lower_, free_variables_.n)
    vecResize(self.best_upper_, free_variables_.n)
    local next = 0
    for k = 0, free_variables_.n - 1 do
        local i = free_variables_[k]
        self.best_lower_[next] = self.lower_[i]
        self.best_upper_[next] = self.upper_[i]
        next = next + 1
    end
end

function Model:resetBounds()
    local free_variables_ = self.free_variables_
    local next = 0
    for k = 0, free_variables_.n - 1 do
        local i = free_variables_[k]
        self.lower_[i] = self.best_lower_[next]
        self.upper_[i] = self.best_upper_[next]
        next = next + 1
    end
end
