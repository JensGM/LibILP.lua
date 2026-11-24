-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/model.cc and model.h, HiGHS 1.16.0. MIT licence.
--
-- Model provides the interface between an LP model given by the user,
--
--   minimize   obj'x                                                    (1)
--   subject to A*x {=,<,>} rhs, lbuser <= x <= ubuser,
--
-- and the computational form used by the solver,
--
--   minimize   c'x
--   subject to AI*x = b,                              (dual: y)
--              x-xl = lb, xl >= 0,                    (dual: zl >= 0)
--              x+xu = ub, xu >= 0.                    (dual: zu >= 0)
--
-- The matrix AI has m >= 0 rows and n+m columns, where n > 0 is the number of
-- "structural" variables. The last m columns of AI form the identity matrix.
-- The last m components of c do not need to be zero (can happen when the model
-- was dualized in preprocessing). Entries of -lb and ub can be infinity.
--
-- The user model is translated into computational form in two steps:
-- (a) scaling, which consists of
--     - applying an automatic scaling algorithm to A (optional), and
--     - "flipping" variables for which lbuser[j] is infinite but ubuser[j] is
--        finite by multiplying the column of A by -1.
-- (b) dualization if appropriate
--
-- Calling conventions of this file: the arrays (const double*, const Int*) are
-- vectors, nil where C++ passes NULL; constr_type is a vector of one-character
-- strings; the accessors b(), c(), lb(), ub() return the vector and b(i),
-- c(j), lb(j), ub(j) an entry; the two ScalePoint overloads are told apart by
-- the number of arguments. The log output of Load is not built.
-- Needs control, sparse_matrix and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local abs, huge, frexp, ldexp, math_floor = math.abs, math.huge, math.frexp, math.ldexp, math.floor
local INFINITY = huge
local table_sort = table.sort
local vec, vecNew, vecCopy, vecPush, vecClear, vecResize = H.vec, H.vecNew, H.vecCopy, H.vecPush, H.vecClear,
    H.vecResize
local isfinite, max, min = Ipx.isfinite, Ipx.max, Ipx.min
local isinf = H.isinf -- (NaN-safe in the game: util/HighsVec)

local Model = {}
Model.__index = Model
Ipx.Model = Model

-- Constructs an empty model.
function Model.new()
    local self = setmetatable({}, Model)
    -- Computational form model.
    self.dualized_ = false -- model was dualized in preprocessing?
    self.num_rows_ = 0 -- # rows of AI
    self.num_cols_ = 0 -- # structural columns of AI
    self.num_dense_cols_ = 0 -- # columns classified as dense
    self.nz_dense_ = 0 -- minimum # nonzeros in a dense column
    self.AI_ = Ipx.SparseMatrix.new() -- matrix AI columnwise
    self.AIt_ = Ipx.SparseMatrix.new() -- matrix AI rowwise
    self.b_ = vec()
    self.c_ = vec()
    self.lb_ = vec()
    self.ub_ = vec()
    self.norm_bounds_ = 0.0 -- infinity norm of [b;lb;ub]
    self.norm_c_ = 0.0 -- infinity norm of c

    -- User model after scaling. The data members are first initialized by
    -- CopyInput() and the vectors and matrix are then modified by ScaleModel().
    self.num_constr_ = 0 -- # constraints
    self.num_eqconstr_ = 0 -- # equality constraints
    self.num_var_ = 0 -- # variables
    self.num_free_var_ = 0 -- # free variables
    self.num_entries_ = 0 -- # entries in input matrix
    self.boxed_vars_ = vec() -- indices of boxed variables
    self.constr_type_ = vec()
    self.norm_obj_ = 0.0 -- Infnorm(obj) as given by user
    self.norm_rhs_ = 0.0 -- Infnorm(rhs,lb,ub) as given by user
    self.offset_ = 0
    self.scaled_obj_ = vec()
    self.scaled_rhs_ = vec()
    self.scaled_lbuser_ = vec()
    self.scaled_ubuser_ = vec()
    self.A_ = Ipx.SparseMatrix.new() -- is cleared after preprocessing

    -- Data from ScaleModel() that is required by ScaleBack*().
    self.flipped_vars_ = vec()
    self.colscale_ = vec()
    self.rowscale_ = vec()
    return self
end

-- Initializes a Model object from the form (1).
-- @num_constr: number of rows of A
-- @num_var: number of columns of A
-- @Ap, @Ai, @Ax: matrix A in CSC format, 0-based indexing
-- @rhs: array of size num_constr
-- @constr_type: array of size num_constr with entries '=', '<' or '>'
-- @obj: array of size num_var
-- @lbuser: array of size num_var, entries can be -INFINITY
-- @ubuser: array of size num_var, entries can be +INFINITY
-- If the input is invalid an error code is returned and the Model object
-- becomes empty.
function Model:Load(control, num_constr, num_var, Ap, Ai, Ax, rhs, constr_type, offset, obj, lbuser, ubuser)
    self:clear()
    local errflag = self:CopyInput(num_constr, num_var, Ap, Ai, Ax, rhs, constr_type, offset, obj, lbuser, ubuser)
    if errflag ~= 0 then return errflag end
    control:hLog() -- (Input: the numbers of variables, constraints and entries)
    self:PrintCoefficientRange(control)

    H.tick() -- (the port's yield point; also between the steps below)
    self:ScaleModel(control)
    H.tick()

    -- Make an automatic decision for dualization if not specified by user.
    local dualize = control:dualize()
    -- dualize = -2 => Possibly dualize - Filippo style
    -- dualize = -1 => Possibly dualize - Lukas style
    -- dualize = 0 => No dualization
    -- dualize = 1 => Perform dualization
    local dualize_lukas = num_constr > 2 * num_var
    local dualize_filippo = self:filippoDualizationTest()
    if dualize == -1 then
        dualize = dualize_lukas and 1 or 0
    elseif dualize == -2 then
        dualize = dualize_filippo and 1 or 0
    end
    if dualize ~= 0 then
        self:LoadDual()
    else
        self:LoadPrimal()
    end
    H.tick()

    self.A_:clear()
    self.AIt_ = Ipx.Transpose(self.AI_)
    H.tick()
    self:FindDenseColumns()
    self.norm_c_ = Ipx.Infnorm(self.c_)
    self.norm_bounds_ = Ipx.Infnorm(self.b_)
    local lb_, ub_ = self.lb_, self.ub_
    for j = 0, lb_.n - 1 do
        local x = lb_[j]
        if isfinite(x) then self.norm_bounds_ = max(self.norm_bounds_, abs(x)) end
    end
    for j = 0, ub_.n - 1 do
        local x = ub_[j]
        if isfinite(x) then self.norm_bounds_ = max(self.norm_bounds_, abs(x)) end
    end

    self:PrintPreprocessingLog(control)
    return 0
end

-- Performs Filippo's test for deciding dualization
function Model:filippoDualizationTest() return false end

-- Writes statistics of input data and preprocessing to @info.
function Model:GetInfo(info)
    info.num_var = self.num_var_
    info.num_constr = self.num_constr_
    info.num_entries = self.num_entries_
    info.num_rows_solver = self.num_rows_
    info.num_cols_solver = self.num_cols_ + self.num_rows_ -- including slack columns
    info.num_entries_solver = self.AI_:entries()
    info.dualized = self.dualized_ and 1 or 0
    info.dense_cols = self:num_dense_cols()
end

-- Returns true if the model is empty.
function Model:empty() return self:cols() == 0 end

-- Returns the number of rows of AI.
function Model:rows() return self.num_rows_ end

-- Returns the number of structural columns of AI (i.e. without the
-- rightmost identity matrix).
function Model:cols() return self.num_cols_ end

-- Returns the number of columns classified as dense.
function Model:num_dense_cols() return self.num_dense_cols_ end

-- Returns true if column j is classified as dense (0 <= j < n+m).
function Model:IsDenseColumn(j) return self.AI_:entries(j) >= self.nz_dense_ end

-- Returns true if the user model was dualized in preprocessing.
function Model:dualized() return self.dualized_ end

-- Returns a reference to the matrix AI in CSC and CSR format.
function Model:AI() return self.AI_ end
function Model:AIt() return self.AIt_ end

-- Returns the offset
function Model:offset() return self.offset_ end

-- Returns a reference to a model vector, or with an index an entry of it.
function Model:b(i) if i == nil then return self.b_ end return self.b_[i] end
function Model:c(j) if j == nil then return self.c_ end return self.c_[j] end
function Model:lb(j) if j == nil then return self.lb_ end return self.lb_[j] end
function Model:ub(j) if j == nil then return self.ub_ end return self.ub_[j] end

-- Returns the infinity norm of [b; lb; ub], ignoring infinite entries.
function Model:norm_bounds() return self.norm_bounds_ end

-- Returns the infinity norm of c.
function Model:norm_c() return self.norm_c_ end

-- Deallocates all memory; the object becomes empty.
function Model:clear()
    -- clear computational form model
    self.dualized_ = false
    self.num_rows_ = 0
    self.num_cols_ = 0
    self.num_dense_cols_ = 0
    self.nz_dense_ = 0
    self.AI_:clear()
    self.AIt_:clear()
    vecClear(self.b_)
    vecClear(self.c_)
    vecClear(self.lb_)
    vecClear(self.ub_)
    self.norm_bounds_ = 0.0
    self.norm_c_ = 0.0

    -- clear user model
    self.num_constr_ = 0
    self.num_eqconstr_ = 0
    self.num_var_ = 0
    self.num_free_var_ = 0
    self.num_entries_ = 0
    vecClear(self.boxed_vars_)
    vecClear(self.constr_type_)
    self.norm_obj_ = 0.0
    self.norm_rhs_ = 0.0
    vecClear(self.scaled_obj_)
    vecClear(self.scaled_rhs_)
    vecClear(self.scaled_lbuser_)
    vecClear(self.scaled_ubuser_)
    self.A_:clear()

    vecClear(self.flipped_vars_)
    vecClear(self.colscale_)
    vecClear(self.rowscale_)
end

local function copyInto(src, n, dst, dst_offset)
    dst_offset = dst_offset or 0
    for k = 0, n - 1 do dst[dst_offset + k] = src[k] end
end

local function fromArray(src, n)
    local v = vecNew(n, 0.0)
    for k = 0, n - 1 do v[k] = src[k] end
    return v
end

-- Transforms point from user model to solver model. Each of the pointer
-- arguments can be NULL, in which case its components are assumed 0.0.
function Model:PresolveStartingPoint(x_user, slack_user, y_user, z_user, x_solver, y_solver, z_solver)
    local x_temp = vecNew(self.num_var_, 0.0)
    local slack_temp = vecNew(self.num_constr_, 0.0)
    local y_temp = vecNew(self.num_constr_, 0.0)
    local z_temp = vecNew(self.num_var_, 0.0)
    if x_user then copyInto(x_user, self.num_var_, x_temp) end
    if slack_user then copyInto(slack_user, self.num_constr_, slack_temp) end
    if y_user then copyInto(y_user, self.num_constr_, y_temp) end
    if z_user then copyInto(z_user, self.num_var_, z_temp) end
    self:ScalePoint(x_temp, slack_temp, y_temp, z_temp)
    self:DualizeBasicSolution(x_temp, slack_temp, y_temp, z_temp, x_solver, y_solver, z_solver)
end

-- Performs the inverse operations to PostsolveInteriorSolution().
-- The user vectors must all be given and must satisfy the sign conditions
-- given in the reference documentation. Otherwise an error code will be
-- returned. At the moment PresolveIPMStartingPoint() is not implemented
-- for the case that the model was dualized in preprocessing.
function Model:PresolveIPMStartingPoint(x_user, xl_user, xu_user, slack_user, y_user, zl_user, zu_user,
                                        x_solver, xl_solver, xu_solver, y_solver, zl_solver, zu_solver)
    if not x_user or not xl_user or not xu_user or not slack_user or not y_user or not zl_user or not zu_user then
        return H.IPX_ERROR_argument_null
    end
    if self.dualized_ then return H.IPX_ERROR_not_implemented end
    local num_var_, num_constr_ = self.num_var_, self.num_constr_

    -- Copy user point into workspace and apply model scaling.
    local x_temp = fromArray(x_user, num_var_)
    local xl_temp = fromArray(xl_user, num_var_)
    local xu_temp = fromArray(xu_user, num_var_)
    local slack_temp = fromArray(slack_user, num_constr_)
    local y_temp = fromArray(y_user, num_constr_)
    local zl_temp = fromArray(zl_user, num_var_)
    local zu_temp = fromArray(zu_user, num_var_)
    self:ScalePoint(x_temp, xl_temp, xu_temp, slack_temp, y_temp, zl_temp, zu_temp)

    local scaled_lbuser_, scaled_ubuser_, constr_type_ = self.scaled_lbuser_, self.scaled_ubuser_, self.constr_type_
    -- Check that point is compatible with bounds.
    for j = 0, num_var_ - 1 do
        if not isfinite(x_temp[j]) then return H.IPX_ERROR_invalid_vector end
    end
    for j = 0, num_var_ - 1 do
        if not (xl_temp[j] >= 0.0) or (scaled_lbuser_[j] == -INFINITY and xl_temp[j] ~= INFINITY) or
            (scaled_lbuser_[j] ~= -INFINITY and xl_temp[j] == INFINITY) then
            return H.IPX_ERROR_invalid_vector
        end
    end
    for j = 0, num_var_ - 1 do
        if not (xu_temp[j] >= 0.0) or (scaled_ubuser_[j] == INFINITY and xu_temp[j] ~= INFINITY) or
            (scaled_ubuser_[j] ~= INFINITY and xu_temp[j] == INFINITY) then
            return H.IPX_ERROR_invalid_vector
        end
    end
    for i = 0, num_constr_ - 1 do
        if not isfinite(slack_temp[i]) or (constr_type_[i] == "=" and not (slack_temp[i] == 0.0)) or
            (constr_type_[i] == "<" and not (slack_temp[i] >= 0.0)) or
            (constr_type_[i] == ">" and not (slack_temp[i] <= 0.0)) then
            return H.IPX_ERROR_invalid_vector
        end
    end
    for i = 0, num_constr_ - 1 do
        if not isfinite(y_temp[i]) or (constr_type_[i] == "<" and not (y_temp[i] <= 0.0)) or
            (constr_type_[i] == ">" and not (y_temp[i] >= 0.0)) then
            return H.IPX_ERROR_invalid_vector
        end
    end
    for j = 0, num_var_ - 1 do
        if not (zl_temp[j] >= 0.0 and zl_temp[j] < INFINITY) or (scaled_lbuser_[j] == -INFINITY and zl_temp[j] ~= 0.0) then
            return H.IPX_ERROR_invalid_vector
        end
    end
    for j = 0, num_var_ - 1 do
        if not (zu_temp[j] >= 0.0 and zu_temp[j] < INFINITY) or (scaled_ubuser_[j] == INFINITY and zu_temp[j] ~= 0.0) then
            return H.IPX_ERROR_invalid_vector
        end
    end

    self:DualizeIPMStartingPoint(x_temp, xl_temp, xu_temp, slack_temp, y_temp, zl_temp, zu_temp,
        x_solver, xl_solver, xu_solver, y_solver, zl_solver, zu_solver)
    return 0
end

-- Given an IPM iterate, recovers the solution to the user model (see the
-- reference documentation). Each of the pointer arguments can be NULL, in
-- which case the quantity is not returned.
function Model:PostsolveInteriorSolution(x_solver, xl_solver, xu_solver, y_solver, zl_solver, zu_solver,
                                         x_user, xl_user, xu_user, slack_user, y_user, zl_user, zu_user)
    local num_var_, num_constr_ = self.num_var_, self.num_constr_
    local x_temp = vecNew(num_var_, 0.0)
    local xl_temp = vecNew(num_var_, 0.0)
    local xu_temp = vecNew(num_var_, 0.0)
    local slack_temp = vecNew(num_constr_, 0.0)
    local y_temp = vecNew(num_constr_, 0.0)
    local zl_temp = vecNew(num_var_, 0.0)
    local zu_temp = vecNew(num_var_, 0.0)
    self:DualizeBackInteriorSolution(x_solver, xl_solver, xu_solver, y_solver, zl_solver, zu_solver,
        x_temp, xl_temp, xu_temp, slack_temp, y_temp, zl_temp, zu_temp)
    self:ScaleBackInteriorSolution(x_temp, xl_temp, xu_temp, slack_temp, y_temp, zl_temp, zu_temp)
    if x_user then copyInto(x_temp, num_var_, x_user) end
    if xl_user then copyInto(xl_temp, num_var_, xl_user) end
    if xu_user then copyInto(xu_temp, num_var_, xu_user) end
    if slack_user then copyInto(slack_temp, num_constr_, slack_user) end
    if y_user then copyInto(y_temp, num_constr_, y_user) end
    if zl_user then copyInto(zl_temp, num_var_, zl_user) end
    if zu_user then copyInto(zu_temp, num_var_, zu_user) end
end

-- Evaluates the solution to the user model obtained from postsolving the
-- IPM iterate. The following info members are set:
-- abs_presidual, abs_dresidual, rel_presidual, rel_dresidual,
-- pobjval, dobjval, rel_objgap, complementarity, normx, normy, normx.
function Model:EvaluateInteriorSolution(x_solver, xl_solver, xu_solver, y_solver, zl_solver, zu_solver, info)
    local num_var_, num_constr_ = self.num_var_, self.num_constr_
    local scaled_lbuser_, scaled_ubuser_ = self.scaled_lbuser_, self.scaled_ubuser_
    -- Build solution to scaled user model.
    local x = vecNew(num_var_, 0.0)
    local xl = vecNew(num_var_, 0.0)
    local xu = vecNew(num_var_, 0.0)
    local slack = vecNew(num_constr_, 0.0)
    local y = vecNew(num_constr_, 0.0)
    local zl = vecNew(num_var_, 0.0)
    local zu = vecNew(num_var_, 0.0)
    self:DualizeBackInteriorSolution(x_solver, xl_solver, xu_solver, y_solver, zl_solver, zu_solver,
        x, xl, xu, slack, y, zl, zu)

    -- Build residuals for scaled model.
    -- rl = lb-x+xl
    local rl = vecNew(num_var_, 0.0)
    for j = 0, num_var_ - 1 do
        if isfinite(scaled_lbuser_[j]) then rl[j] = scaled_lbuser_[j] - x[j] + xl[j] end
    end
    -- ru = ub-x-xu
    local ru = vecNew(num_var_, 0.0)
    for j = 0, num_var_ - 1 do
        if isfinite(scaled_ubuser_[j]) then ru[j] = scaled_ubuser_[j] - x[j] - xu[j] end
    end
    -- rb = rhs-slack-A*x
    -- Add rhs at the end to avoid losing digits when x is huge.
    local rb = vecNew(num_constr_, 0.0)
    self:MultiplyWithScaledMatrix(x, -1.0, rb, "N")
    for i = 0, num_constr_ - 1 do rb[i] = rb[i] - slack[i] end
    for i = 0, num_constr_ - 1 do rb[i] = rb[i] + self.scaled_rhs_[i] end
    -- rc = obj-zl+zu-A'y
    -- Add obj at the end to avoid losing digits when y, z are huge.
    local rc = vecNew(num_var_, 0.0)
    self:MultiplyWithScaledMatrix(y, -1.0, rc, "T")
    for j = 0, num_var_ - 1 do rc[j] = rc[j] - (zl[j] - zu[j]) end
    for j = 0, num_var_ - 1 do rc[j] = rc[j] + self.scaled_obj_[j] end

    self:ScaleBackResiduals(rb, rc, rl, ru)
    local presidual = Ipx.Infnorm(rb)
    presidual = max(presidual, Ipx.Infnorm(rl))
    presidual = max(presidual, Ipx.Infnorm(ru))
    local dresidual = Ipx.Infnorm(rc)

    local pobjective = self.offset_ + Ipx.Dot(self.scaled_obj_, x)
    local dobjective = self.offset_ + Ipx.Dot(self.scaled_rhs_, y)
    for j = 0, num_var_ - 1 do
        if isfinite(scaled_lbuser_[j]) then dobjective = dobjective + scaled_lbuser_[j] * zl[j] end
        if isfinite(scaled_ubuser_[j]) then dobjective = dobjective - scaled_ubuser_[j] * zu[j] end
    end
    local objective_gap = (pobjective - dobjective) / (1.0 + 0.5 * abs(pobjective + dobjective))

    local complementarity = 0.0
    for j = 0, num_var_ - 1 do
        if isfinite(scaled_lbuser_[j]) then complementarity = complementarity + xl[j] * zl[j] end
        if isfinite(scaled_ubuser_[j]) then complementarity = complementarity + xu[j] * zu[j] end
    end
    for i = 0, num_constr_ - 1 do complementarity = complementarity - y[i] * slack[i] end

    -- For computing the norms of the user variables, we have to scale back.
    self:ScaleBackInteriorSolution(x, xl, xu, slack, y, zl, zu)

    info.abs_presidual = presidual
    info.abs_dresidual = dresidual
    info.rel_presidual = presidual / (1.0 + self.norm_rhs_)
    info.rel_dresidual = dresidual / (1.0 + self.norm_obj_)
    info.pobjval = pobjective
    info.dobjval = dobjective
    info.rel_objgap = objective_gap
    info.complementarity = complementarity
    info.normx = Ipx.Infnorm(x)
    info.normy = Ipx.Infnorm(y)
    info.normz = max(Ipx.Infnorm(zl), Ipx.Infnorm(zu))
end

-- Given a basic solution to the solver model, recovers the basic solution
-- to the user model. Each of the pointer arguments can be NULL.
function Model:PostsolveBasicSolution(x_solver, y_solver, z_solver, basic_status_solver,
                                      x_user, slack_user, y_user, z_user)
    local num_var_, num_constr_ = self.num_var_, self.num_constr_
    local x_temp = vecNew(num_var_, 0.0)
    local slack_temp = vecNew(num_constr_, 0.0)
    local y_temp = vecNew(num_constr_, 0.0)
    local z_temp = vecNew(num_var_, 0.0)
    local cbasis_temp = vecNew(num_constr_, 0)
    local vbasis_temp = vecNew(num_var_, 0)
    self:DualizeBackBasicSolution(x_solver, y_solver, z_solver, x_temp, slack_temp, y_temp, z_temp)
    self:DualizeBackBasis(basic_status_solver, cbasis_temp, vbasis_temp)
    self:CorrectScaledBasicSolution(x_temp, slack_temp, y_temp, z_temp, cbasis_temp, vbasis_temp)
    self:ScaleBackBasicSolution(x_temp, slack_temp, y_temp, z_temp)
    if x_user then copyInto(x_temp, num_var_, x_user) end
    if slack_user then copyInto(slack_temp, num_constr_, slack_user) end
    if y_user then copyInto(y_temp, num_constr_, y_user) end
    if z_user then copyInto(z_temp, num_var_, z_user) end
end

-- Evaluates the solution to the user model obtained from postsolving the
-- basic solution from the solver. The following info members are set:
-- primal_infeas, dual_infeas, objval
function Model:EvaluateBasicSolution(x_solver, y_solver, z_solver, basic_status_solver, info)
    local num_var_, num_constr_ = self.num_var_, self.num_constr_
    local scaled_lbuser_, scaled_ubuser_, constr_type_ = self.scaled_lbuser_, self.scaled_ubuser_, self.constr_type_
    -- Build basic solution to scaled user model.
    local x = vecNew(num_var_, 0.0)
    local slack = vecNew(num_constr_, 0.0)
    local y = vecNew(num_constr_, 0.0)
    local z = vecNew(num_var_, 0.0)
    local cbasis = vecNew(num_constr_, 0)
    local vbasis = vecNew(num_var_, 0)
    self:DualizeBackBasicSolution(x_solver, y_solver, z_solver, x, slack, y, z)
    self:DualizeBackBasis(basic_status_solver, cbasis, vbasis)
    self:CorrectScaledBasicSolution(x, slack, y, z, cbasis, vbasis)
    local pobj = Ipx.Dot(self.scaled_obj_, x)

    -- Build infeasibilities in scaled user model.
    local xinfeas = vecNew(num_var_, 0.0)
    local sinfeas = vecNew(num_constr_, 0.0)
    local yinfeas = vecNew(num_constr_, 0.0)
    local zinfeas = vecNew(num_var_, 0.0)
    for j = 0, num_var_ - 1 do
        if x[j] < scaled_lbuser_[j] then xinfeas[j] = x[j] - scaled_lbuser_[j] end
        if x[j] > scaled_ubuser_[j] then xinfeas[j] = x[j] - scaled_ubuser_[j] end
        if vbasis[j] ~= H.IPX_nonbasic_lb and z[j] > 0.0 then zinfeas[j] = z[j] end
        if vbasis[j] ~= H.IPX_nonbasic_ub and z[j] < 0.0 then zinfeas[j] = z[j] end
    end
    for i = 0, num_constr_ - 1 do
        if constr_type_[i] == "<" then
            if slack[i] < 0.0 then sinfeas[i] = slack[i] end
            if y[i] > 0.0 then yinfeas[i] = y[i] end
        end
        if constr_type_[i] == ">" then
            if slack[i] > 0.0 then sinfeas[i] = slack[i] end
            if y[i] < 0.0 then yinfeas[i] = y[i] end
        end
    end

    -- Scale back basic solution and infeasibilities.
    self:ScaleBackBasicSolution(x, slack, y, z)
    self:ScaleBackBasicSolution(xinfeas, sinfeas, yinfeas, zinfeas)

    info.primal_infeas = max(Ipx.Infnorm(xinfeas), Ipx.Infnorm(sinfeas))
    info.dual_infeas = max(Ipx.Infnorm(zinfeas), Ipx.Infnorm(yinfeas))
    info.objval = pobj
end

-- Given a basic status for each variable in the solver model, recovers the
-- basic statuses for constraints and variables in the user model. Each
-- of the pointer arguments can be NULL.
function Model:PostsolveBasis(basic_status_solver, cbasis_user, vbasis_user)
    local cbasis_temp = vecNew(self.num_constr_, 0)
    local vbasis_temp = vecNew(self.num_var_, 0)
    self:DualizeBackBasis(basic_status_solver, cbasis_temp, vbasis_temp)
    self:ScaleBackBasis(cbasis_temp, vbasis_temp)
    if cbasis_user then copyInto(cbasis_temp, self.num_constr_, cbasis_user) end
    if vbasis_user then copyInto(vbasis_temp, self.num_var_, vbasis_user) end
end

-- Checks if the vectors are valid LP data vectors. Returns 0 if OK and a
-- negative value if a vector is invalid.
local function CheckVectors(m, n, rhs, constr_type, obj, lb, ub)
    for i = 0, m - 1 do
        if not isfinite(rhs[i]) then return -1 end
    end
    for j = 0, n - 1 do
        if not isfinite(obj[j]) then return -2 end
    end
    for j = 0, n - 1 do
        if not isfinite(lb[j]) and lb[j] ~= -INFINITY then return -3 end
        if not isfinite(ub[j]) and ub[j] ~= INFINITY then return -3 end
        if lb[j] > ub[j] then return -3 end
    end
    for i = 0, m - 1 do
        local t = constr_type[i]
        if t ~= "=" and t ~= "<" and t ~= ">" then return -4 end
    end
    return 0
end

-- Checks if A is a valid m-by-n matrix in CSC format. Returns 0 if OK and a
-- negative value otherwise.
local function CheckMatrix(m, n, Ap, Ai, Ax)
    if Ap[0] ~= 0 then return -5 end
    for j = 0, n - 1 do
        if Ap[j] > Ap[j + 1] then return -5 end
    end
    for p = 0, Ap[n] - 1 do
        if not isfinite(Ax[p]) then return -6 end
    end
    -- Test for out of bound indices and duplicates.
    local marked = vecNew(m, -1)
    for j = 0, n - 1 do
        for p = Ap[j], Ap[j + 1] - 1 do
            local i = Ai[p]
            if i < 0 or i >= m then return -7 end
            if marked[i] == j then return -8 end
            marked[i] = j
        end
    end
    return 0
end

-- Checks that the input is valid, and if so copies into the members below
-- (see "User model after scaling"). If the input is invalid, an error code
-- is returned and the object remains unchanged.
function Model:CopyInput(num_constr, num_var, Ap, Ai, Ax, rhs, constr_type, offset, obj, lbuser, ubuser)
    if not (Ap and Ai and Ax and rhs and constr_type and obj and lbuser and ubuser) then
        return H.IPX_ERROR_argument_null
    end
    if num_constr < 0 or num_var <= 0 then return H.IPX_ERROR_invalid_dimension end
    if CheckVectors(num_constr, num_var, rhs, constr_type, obj, lbuser, ubuser) ~= 0 then
        return H.IPX_ERROR_invalid_vector
    end
    if CheckMatrix(num_constr, num_var, Ap, Ai, Ax) ~= 0 then return H.IPX_ERROR_invalid_matrix end
    self.num_constr_ = num_constr
    local num_eqconstr = 0
    for i = 0, num_constr - 1 do
        if constr_type[i] == "=" then num_eqconstr = num_eqconstr + 1 end
    end
    self.num_eqconstr_ = num_eqconstr
    self.num_var_ = num_var
    self.num_entries_ = Ap[num_var]
    self.num_free_var_ = 0
    vecClear(self.boxed_vars_)
    for j = 0, num_var - 1 do
        if isinf(lbuser[j]) and isinf(ubuser[j]) then self.num_free_var_ = self.num_free_var_ + 1 end
        if isfinite(lbuser[j]) and isfinite(ubuser[j]) then vecPush(self.boxed_vars_, j) end
    end
    self.constr_type_ = fromArray(constr_type, num_constr)
    self.offset_ = offset
    self.scaled_obj_ = fromArray(obj, num_var)
    self.scaled_rhs_ = fromArray(rhs, num_constr)
    self.scaled_lbuser_ = fromArray(lbuser, num_var)
    self.scaled_ubuser_ = fromArray(ubuser, num_var)
    self.A_:LoadFromArrays(num_constr, num_var, Ap, Ap, Ai, Ax, 1) -- (Ap, Ap+1)
    self.norm_obj_ = Ipx.Infnorm(self.scaled_obj_)
    self.norm_rhs_ = Ipx.Infnorm(self.scaled_rhs_)
    for j = 0, num_var - 1 do
        local x = self.scaled_lbuser_[j]
        if isfinite(x) then self.norm_rhs_ = max(self.norm_rhs_, abs(x)) end
    end
    for j = 0, num_var - 1 do
        local x = self.scaled_ubuser_[j]
        if isfinite(x) then self.norm_rhs_ = max(self.norm_rhs_, abs(x)) end
    end
    return 0
end

-- Scales A_, scaled_obj_, scaled_rhs_, scaled_lbuser_ and scaled_ubuser_
-- according to parameter control.scale(). The scaling factors are stored in
-- colscale_ and rowscale_. If all factors are 1.0 (either because scaling
-- was turned off or because the algorithm did nothing), rowscale_ and
-- colscale_ have size 0.
-- In any case, variables for which lbuser is infinite but ubbuser is finite
-- are "flipped" and their indices are kept in flipped_vars_.
function Model:ScaleModel(control)
    local scaled_lbuser_, scaled_ubuser_, scaled_obj_ = self.scaled_lbuser_, self.scaled_ubuser_, self.scaled_obj_
    vecClear(self.flipped_vars_)
    for j = 0, self.num_var_ - 1 do
        if isfinite(scaled_ubuser_[j]) and isinf(scaled_lbuser_[j]) then
            scaled_lbuser_[j] = -scaled_ubuser_[j]
            scaled_ubuser_[j] = INFINITY
            Ipx.ScaleColumn(self.A_, j, -1.0)
            scaled_obj_[j] = scaled_obj_[j] * -1.0
            vecPush(self.flipped_vars_, j)
        end
    end
    vecClear(self.colscale_)
    vecClear(self.rowscale_)

    -- Choose scaling method.
    if control:scale() >= 1 then self:EquilibrateMatrix() end

    -- Apply scaling to vectors.
    local colscale_, rowscale_ = self.colscale_, self.rowscale_
    if colscale_.n > 0 then
        for j = 0, colscale_.n - 1 do
            scaled_obj_[j] = scaled_obj_[j] * colscale_[j]
            scaled_lbuser_[j] = scaled_lbuser_[j] / colscale_[j]
            scaled_ubuser_[j] = scaled_ubuser_[j] / colscale_[j]
        end
    end
    if rowscale_.n > 0 then
        local scaled_rhs_ = self.scaled_rhs_
        for i = 0, rowscale_.n - 1 do scaled_rhs_[i] = scaled_rhs_[i] * rowscale_[i] end
    end
end

-- Builds computational form without dualization. In Julia notation:
-- num_rows = nc
-- num_cols = nv
-- AI       = [A eye(nc)]
-- b        = rhs
-- c        = [obj    ; zeros(nc)                      ]
-- lb       = [lbuser ; constr_type_ .== '>' ? -Inf : 0]
-- ub       = [ubuser ; constr_type_ .== '<' ? +Inf : 0]
-- dualized = false
function Model:LoadPrimal()
    local num_constr_, num_var_ = self.num_constr_, self.num_var_
    self.num_rows_ = num_constr_
    self.num_cols_ = num_var_
    self.dualized_ = false

    -- Copy A and append identity matrix.
    self.AI_ = self.A_:copy()
    local AI_ = self.AI_
    for i = 0, num_constr_ - 1 do
        AI_:push_back(i, 1.0)
        AI_:add_column()
    end

    -- Copy vectors and set bounds on slack variables.
    self.b_ = vecCopy(self.scaled_rhs_)
    self.c_ = vecNew(num_var_ + num_constr_, 0.0)
    copyInto(self.scaled_obj_, num_var_, self.c_)
    self.lb_ = vecNew(self.num_rows_ + self.num_cols_, 0.0)
    copyInto(self.scaled_lbuser_, num_var_, self.lb_)
    self.ub_ = vecNew(self.num_rows_ + self.num_cols_, 0.0)
    copyInto(self.scaled_ubuser_, num_var_, self.ub_)
    local lb_, ub_, constr_type_ = self.lb_, self.ub_, self.constr_type_
    for i = 0, num_constr_ - 1 do
        local t = constr_type_[i]
        if t == "=" then
            lb_[num_var_ + i] = 0.0
            ub_[num_var_ + i] = 0.0
        elseif t == "<" then
            lb_[num_var_ + i] = 0.0
            ub_[num_var_ + i] = INFINITY
        elseif t == ">" then
            lb_[num_var_ + i] = -INFINITY
            ub_[num_var_ + i] = 0.0
        end
    end
end

-- Builds computational form with dualization. In Julia notation:
-- num_rows = nv
-- num_cols = nc + nb
-- AI       = [A' -eye(nv)[:,jboxed] eye(nv)]
-- b        = obj
-- c        = [-rhs                          ; ubuser[jb]  ; -lbuser     ]
-- lb       = [constr_type .== '>' ? 0 : -Inf; zeros(nb)   ; zeros(nv)   ]
-- ub       = [constr_type .== '<' ? 0 : +Inf; Inf*ones(nb); Inf*ones(nv)]
-- dualized = true
-- Here nc = num_constr, nv = num_var, nb is the number of boxed variables
-- and jboxed are their indices. Every variable with a finite upper bound
-- must have a finite lower bound (this is ensured after scaling). If a
-- variable j of the input LP is a free variable, then the j-th slack
-- variable of the model gets a zero upper bound (i.e. it is fixed at zero)
-- and its objective coefficient is set to zero.
function Model:LoadDual()
    local num_constr_, num_var_ = self.num_constr_, self.num_var_
    local scaled_lbuser_, scaled_ubuser_ = self.scaled_lbuser_, self.scaled_ubuser_
    self.num_rows_ = num_var_
    self.num_cols_ = num_constr_ + self.boxed_vars_.n
    self.dualized_ = true
    local num_rows_, num_cols_ = self.num_rows_, self.num_cols_

    -- Build AI.
    self.AI_ = Ipx.Transpose(self.A_)
    local AI_ = self.AI_
    for j = 0, num_var_ - 1 do
        if isfinite(scaled_ubuser_[j]) then
            AI_:push_back(j, -1.0)
            AI_:add_column()
        end
    end
    for i = 0, num_rows_ - 1 do
        AI_:push_back(i, 1.0)
        AI_:add_column()
    end

    -- Build vectors.
    self.b_ = vecCopy(self.scaled_obj_)
    self.c_ = vecNew(num_cols_ + num_rows_, 0.0)
    local c_ = self.c_
    local put = 0
    for i = 0, num_constr_ - 1 do
        c_[put] = -self.scaled_rhs_[i]
        put = put + 1
    end
    for j = 0, num_var_ - 1 do
        local x = scaled_ubuser_[j]
        if isfinite(x) then
            c_[put] = x
            put = put + 1
        end
    end
    for j = 0, num_var_ - 1 do
        local x = scaled_lbuser_[j]
        -- If x is negative infinity, then the variable will be fixed and we can
        -- give it any (finite) cost.
        c_[put] = isfinite(x) and -x or 0.0
        put = put + 1
    end
    self.lb_ = vecNew(num_cols_ + num_rows_, 0.0)
    self.ub_ = vecNew(num_cols_ + num_rows_, 0.0)
    local lb_, ub_, constr_type_ = self.lb_, self.ub_, self.constr_type_
    for i = 0, num_constr_ - 1 do
        local t = constr_type_[i]
        if t == "=" then
            lb_[i] = -INFINITY
            ub_[i] = INFINITY
        elseif t == "<" then
            lb_[i] = -INFINITY
            ub_[i] = 0.0
        elseif t == ">" then
            lb_[i] = 0.0
            ub_[i] = INFINITY
        end
    end
    for j = num_constr_, num_cols_ - 1 do
        lb_[j] = 0.0
        ub_[j] = INFINITY
    end
    for j = 0, num_var_ - 1 do
        lb_[num_cols_ + j] = 0.0
        ub_[num_cols_ + j] = isfinite(scaled_lbuser_[j]) and INFINITY or 0.0
    end
end

-- C's integer division, which truncates toward zero
local function idiv(a, b)
    local q = a / b
    if q >= 0 then return math_floor(q) end
    return -math_floor(-q)
end

-- Returns a power-of-2 factor s such that s*2^exp becomes closer to the
-- interval [2^expmin, 2^expmax].
local function EquilibrationFactor(expmin, expmax, exp)
    if exp < expmin then return ldexp(1.0, idiv(expmin - exp + 1, 2)) end
    if exp > expmax then return ldexp(1.0, -idiv(exp - expmax + 1, 2)) end
    return 1.0
end

-- std::frexp's exponent (0 for a zero)
local function frexp_exp(x)
    local _, exp = frexp(x)
    return exp
end

-- Recursively equilibrates A_ in infinity norm using the algorithm from
-- [1]. The scaling factors are truncated to powers of 2. Terminates when
-- the entries of A_ are within the range [0.5,8).
-- [1] P. A. Knight, D. Ruiz, B. Ucar, "A symmetry preserving algorithm for
--     matrix scaling", SIAM J. Matrix Anal., 35(3), 2014.
function Model:EquilibrateMatrix()
    local A_ = self.A_
    local m = A_:rows()
    local n = A_:cols()
    local Ap = A_:colptr()
    local Ai = A_:rowidx()
    local Ax = A_:values()

    vecClear(self.colscale_)
    vecClear(self.rowscale_)

    -- The absolute value of each nonzero entry of AI can be written as x*2^exp
    -- with x in the range [0.5,1). We consider AI well scaled if each entry is
    -- such that expmin <= exp <= expmax for parameters expmin and expmax.
    -- If AI is not well scaled, a recursive row and column equilibration is
    -- applied. In each iteration, the scaling factors are roughly 1/sqrt(max),
    -- where max is the maximum row or column entry. However, the factors are
    -- truncated to powers of 2, so that no round-off errors occur.

    local expmin = 0
    local expmax = 3
    local maxround = 10

    -- Quick return if entries are within the target range.
    local out_of_range = false
    for p = 0, Ap[n] - 1 do
        local exp = frexp_exp(abs(Ax[p]))
        if exp < expmin or exp > expmax then
            out_of_range = true
            break
        end
    end
    if not out_of_range then return end

    self.colscale_ = vecNew(n, 1.0)
    self.rowscale_ = vecNew(m, 1.0)
    local colscale_, rowscale_ = self.colscale_, self.rowscale_
    local colmax, rowmax = vecNew(n, 0.0), vecNew(m, 0.0)

    for round = 0, maxround - 1 do
        H.tick() -- (the port's yield point; also before the rescaling below)
        -- Compute infinity norm of each row and column.
        for i = 0, m - 1 do rowmax[i] = 0.0 end
        for j = 0, n - 1 do
            colmax[j] = 0.0
            for p = Ap[j], Ap[j + 1] - 1 do
                local i = Ai[p]
                local xa = abs(Ax[p])
                colmax[j] = max(colmax[j], xa)
                rowmax[i] = max(rowmax[i], xa)
            end
        end
        -- Replace rowmax and colmax entries by scaling factors from this round.
        local out_of_range = false
        for i = 0, m - 1 do
            local exp = frexp_exp(rowmax[i])
            rowmax[i] = EquilibrationFactor(expmin, expmax, exp)
            if rowmax[i] ~= 1.0 then
                out_of_range = true
                rowscale_[i] = rowscale_[i] * rowmax[i]
            end
        end
        for j = 0, n - 1 do
            local exp = frexp_exp(colmax[j])
            colmax[j] = EquilibrationFactor(expmin, expmax, exp)
            if colmax[j] ~= 1.0 then
                out_of_range = true
                colscale_[j] = colscale_[j] * colmax[j]
            end
        end
        if not out_of_range then break end
        H.tick()
        -- Rescale A.
        for j = 0, n - 1 do
            for p = Ap[j], Ap[j + 1] - 1 do
                Ax[p] = Ax[p] * colmax[j] -- column scaling
                Ax[p] = Ax[p] * rowmax[Ai[p]] -- row scaling
            end
        end
    end
end

-- Initializes num_dense_cols_ and nz_dense_. We classify the maximum #
-- columns as "dense" which have more than 40 nonzeros and more than 10
-- times the # nonzeros than any column that is not "dense". If this yields
-- more than 1000 dense columns, then no columns are classified as dense.
function Model:FindDenseColumns()
    local num_cols_ = self.num_cols_
    self.num_dense_cols_ = 0
    self.nz_dense_ = self:rows() + 1

    local colcount = {}
    local AIp = self.AI_.colptr_
    for j = 0, num_cols_ - 1 do colcount[j + 1] = AIp[j + 1] - AIp[j] end
    table_sort(colcount)

    for j = 1, num_cols_ - 1 do
        if colcount[j + 1] > max(40, 10 * colcount[j]) then
            -- j is the first dense column
            self.num_dense_cols_ = num_cols_ - j
            self.nz_dense_ = colcount[j + 1]
            break
        end
    end

    if self.num_dense_cols_ > 1000 then
        self.num_dense_cols_ = 0
        self.nz_dense_ = self:rows() + 1
    end
end

-- Prints the coefficient ranges of input data via control.hLog(). (The
-- ranges are not computed: output is dropped.)
function Model:PrintCoefficientRange(control)
    control:hLog()
end

-- Prints preprocessing operations via control.hLog(). (Not built.)
function Model:PrintPreprocessingLog(control)
    control:hLog()
end

-- Applies the operations from ScaleModel() to a primal-dual point:
-- ScalePoint(x, slack, y, z) or ScalePoint(x, xl, xu, slack, y, zl, zu).
function Model:ScalePoint(x, a, b, c, d, e, f)
    local colscale_, rowscale_, flipped_vars_ = self.colscale_, self.rowscale_, self.flipped_vars_
    if d == nil then
        local slack, y, z = a, b, c
        if colscale_.n > 0 then
            for j = 0, colscale_.n - 1 do
                x[j] = x[j] / colscale_[j]
                z[j] = z[j] * colscale_[j]
            end
        end
        if rowscale_.n > 0 then
            for i = 0, rowscale_.n - 1 do
                y[i] = y[i] / rowscale_[i]
                slack[i] = slack[i] * rowscale_[i]
            end
        end
        for k = 0, flipped_vars_.n - 1 do
            local j = flipped_vars_[k]
            x[j] = x[j] * -1.0
            z[j] = z[j] * -1.0
        end
        return
    end
    local xl, xu, slack, y, zl, zu = a, b, c, d, e, f
    if colscale_.n > 0 then
        for j = 0, colscale_.n - 1 do
            local s = colscale_[j]
            x[j] = x[j] / s
            xl[j] = xl[j] / s
            xu[j] = xu[j] / s
            zl[j] = zl[j] * s
            zu[j] = zu[j] * s
        end
    end
    if rowscale_.n > 0 then
        for i = 0, rowscale_.n - 1 do
            y[i] = y[i] / rowscale_[i]
            slack[i] = slack[i] * rowscale_[i]
        end
    end
    for k = 0, flipped_vars_.n - 1 do
        local j = flipped_vars_[k]
        x[j] = x[j] * -1.0
        xl[j] = xu[j]
        xu[j] = INFINITY
        zl[j] = zu[j]
        zu[j] = 0.0
    end
end

-- ScaleBack*() do the reverse operation of ScaleModel().
function Model:ScaleBackInteriorSolution(x, xl, xu, slack, y, zl, zu)
    local colscale_, rowscale_, flipped_vars_ = self.colscale_, self.rowscale_, self.flipped_vars_
    if colscale_.n > 0 then
        for j = 0, colscale_.n - 1 do
            local s = colscale_[j]
            x[j] = x[j] * s
            xl[j] = xl[j] * s
            xu[j] = xu[j] * s
            zl[j] = zl[j] / s
            zu[j] = zu[j] / s
        end
    end
    if rowscale_.n > 0 then
        for i = 0, rowscale_.n - 1 do
            y[i] = y[i] * rowscale_[i]
            slack[i] = slack[i] / rowscale_[i]
        end
    end
    for k = 0, flipped_vars_.n - 1 do
        local j = flipped_vars_[k]
        x[j] = x[j] * -1.0
        xu[j] = xl[j]
        xl[j] = INFINITY
        zu[j] = zl[j]
        zl[j] = 0.0
    end
end

function Model:ScaleBackResiduals(rb, rc, rl, ru)
    local colscale_, rowscale_, flipped_vars_ = self.colscale_, self.rowscale_, self.flipped_vars_
    if colscale_.n > 0 then
        for j = 0, colscale_.n - 1 do
            local s = colscale_[j]
            rc[j] = rc[j] / s
            rl[j] = rl[j] * s
            ru[j] = ru[j] * s
        end
    end
    if rowscale_.n > 0 then
        for i = 0, rowscale_.n - 1 do rb[i] = rb[i] / rowscale_[i] end
    end
    for k = 0, flipped_vars_.n - 1 do
        local j = flipped_vars_[k]
        rc[j] = rc[j] * -1.0
        ru[j] = -rl[j]
        rl[j] = 0.0
    end
end

function Model:ScaleBackBasicSolution(x, slack, y, z)
    local colscale_, rowscale_, flipped_vars_ = self.colscale_, self.rowscale_, self.flipped_vars_
    if colscale_.n > 0 then
        for j = 0, colscale_.n - 1 do
            x[j] = x[j] * colscale_[j]
            z[j] = z[j] / colscale_[j]
        end
    end
    if rowscale_.n > 0 then
        for i = 0, rowscale_.n - 1 do
            y[i] = y[i] * rowscale_[i]
            slack[i] = slack[i] / rowscale_[i]
        end
    end
    for k = 0, flipped_vars_.n - 1 do
        local j = flipped_vars_[k]
        x[j] = x[j] * -1.0
        z[j] = z[j] * -1.0
    end
end

function Model:ScaleBackBasis(cbasis, vbasis)
    local flipped_vars_ = self.flipped_vars_
    for k = 0, flipped_vars_.n - 1 do
        local j = flipped_vars_[k]
        if vbasis[j] == H.IPX_nonbasic_lb then vbasis[j] = H.IPX_nonbasic_ub end
    end
end

-- Applies the operations of LoadPrimal() or LoadDual() to a primal-dual
-- point.
function Model:DualizeBasicSolution(x_user, slack_user, y_user, z_user, x_solver, y_solver, z_solver)
    local m = self:rows()
    local n = self:cols()
    local num_constr_, num_var_, boxed_vars_ = self.num_constr_, self.num_var_, self.boxed_vars_

    if self.dualized_ then
        -- Build dual solver variables from primal user variables.
        for i = 0, x_user.n - 1 do y_solver[i] = -x_user[i] end
        for i = 0, num_constr_ - 1 do z_solver[i] = -slack_user[i] end
        for k = 0, boxed_vars_.n - 1 do
            local j = boxed_vars_[k]
            z_solver[num_constr_ + k] = self:c(num_constr_ + k) + y_solver[j]
        end
        for i = 0, m - 1 do z_solver[n + i] = self:c(n + i) - y_solver[i] end

        -- Build primal solver variables from dual user variables.
        copyInto(y_user, num_constr_, x_solver)
        copyInto(z_user, num_var_, x_solver, n)
        for k = 0, boxed_vars_.n - 1 do
            local j = boxed_vars_[k]
            if x_solver[n + j] < 0.0 then
                -- j is a boxed variable and z_user[j] < 0
                x_solver[num_constr_ + k] = -x_solver[n + j]
                x_solver[n + j] = 0.0
            else
                x_solver[num_constr_ + k] = 0.0
            end
        end
    else
        copyInto(x_user, n, x_solver)
        copyInto(slack_user, m, x_solver, n)
        copyInto(y_user, m, y_solver)
        copyInto(z_user, n, z_solver)
        for i = 0, m - 1 do z_solver[n + i] = self:c(n + i) - y_solver[i] end
    end
end

-- Applies the operations of LoadPrimal() or LoadDual() to a primal-dual
-- point. Currently only implemented for dualized_ == false.
function Model:DualizeIPMStartingPoint(x_user, xl_user, xu_user, slack_user, y_user, zl_user, zu_user,
                                       x_solver, xl_solver, xu_solver, y_solver, zl_solver, zu_solver)
    local m = self:rows()
    local n = self:cols()
    local num_constr_, num_var_ = self.num_constr_, self.num_var_

    if self.dualized_ then
        -- Not implemented. (assert(false) in the original)
        return
    end
    copyInto(x_user, num_var_, x_solver)
    copyInto(slack_user, num_constr_, x_solver, n)
    copyInto(xl_user, num_var_, xl_solver)
    copyInto(xu_user, num_var_, xu_solver)
    copyInto(y_user, num_constr_, y_solver)
    copyInto(zl_user, num_var_, zl_solver)
    copyInto(zu_user, num_var_, zu_solver)

    local constr_type_ = self.constr_type_
    for i = 0, m - 1 do
        local t = constr_type_[i]
        if t == "=" then
            -- For a fixed slack variable xl, xu, zl and zu won't be used
            -- by the IPM. Just put them to zero.
            xl_solver[n + i] = 0.0
            xu_solver[n + i] = 0.0
            zl_solver[n + i] = 0.0
            zu_solver[n + i] = 0.0
        elseif t == "<" then
            xl_solver[n + i] = slack_user[i]
            xu_solver[n + i] = INFINITY
            zl_solver[n + i] = -y_user[i]
            zu_solver[n + i] = 0.0
        elseif t == ">" then
            xl_solver[n + i] = INFINITY
            xu_solver[n + i] = -slack_user[i]
            zl_solver[n + i] = 0.0
            zu_solver[n + i] = y_user[i]
        end
    end
end

-- DualizeBack*() do the reverse operations of LoadPrimal() or LoadDual().
-- Given the solution from the solver, they recover the solution to the
-- scaled user model.
function Model:DualizeBackInteriorSolution(x_solver, xl_solver, xu_solver, y_solver, zl_solver, zu_solver,
                                           x_user, xl_user, xu_user, slack_user, y_user, zl_user, zu_user)
    local m = self:rows()
    local n = self:cols()
    local num_constr_, num_var_, boxed_vars_ = self.num_constr_, self.num_var_, self.boxed_vars_
    local constr_type_, scaled_lbuser_ = self.constr_type_, self.scaled_lbuser_

    if self.dualized_ then
        for i = 0, y_solver.n - 1 do x_user[i] = -y_solver[i] end

        -- If the solution from the solver would be exact, we could copy the
        -- first num_constr_ entries from x_solver into y_user. However, to
        -- satisfy the sign condition on y_user even if the solution is not
        -- exact, we have to use the xl_solver and xu_solver entries for
        -- inequality constraints.
        for i = 0, num_constr_ - 1 do
            local t = constr_type_[i]
            if t == "=" then
                y_user[i] = x_solver[i]
            elseif t == "<" then
                y_user[i] = -xu_solver[i]
            elseif t == ">" then
                y_user[i] = xl_solver[i]
            end
        end

        -- Dual variables associated with lbuser <= x in the scaled user model
        -- are the slack variables from the solver. For an exact solution we
        -- would have x_solver[n+1:n+m] == xl_solver[n+1:n+m]. Using xl_solver
        -- guarantees that zl_user >= 0 in any case. If variable j has no lower
        -- bound in the scaled user model (i.e. is free), then the j-th slack
        -- variable was fixed at zero in the solver model, but the IPM solution
        -- may not satisfy this. Hence we must set zl_user[j] = 0 explicitly.
        for j = 0, num_var_ - 1 do zl_user[j] = xl_solver[n + j] end
        for j = 0, num_var_ - 1 do
            if not isfinite(scaled_lbuser_[j]) then zl_user[j] = 0.0 end
        end

        -- Dual variables associated with x <= ubuser in the scaled user model
        -- are the primal variables that were added for boxed variables in the
        -- solver model.
        for j = 0, zu_user.n - 1 do zu_user[j] = 0.0 end
        local k = num_constr_
        for t = 0, boxed_vars_.n - 1 do
            zu_user[boxed_vars_[t]] = xl_solver[k]
            k = k + 1
        end

        -- xl in the scaled user model is zl[n+1:n+m] in the solver model or
        -- infinity.
        for i = 0, m - 1 do
            if isfinite(scaled_lbuser_[i]) then
                xl_user[i] = zl_solver[n + i]
            else
                xl_user[i] = INFINITY
            end
        end

        -- xu in the scaled user model are the entries in zl for columns of the
        -- negative identity matrix (that were added for boxed variables).
        for j = 0, xu_user.n - 1 do xu_user[j] = INFINITY end
        k = num_constr_
        for t = 0, boxed_vars_.n - 1 do
            xu_user[boxed_vars_[t]] = zl_solver[k]
            k = k + 1
        end

        for i = 0, num_constr_ - 1 do
            local t = constr_type_[i]
            if t == "=" then
                slack_user[i] = 0.0
            elseif t == "<" then
                slack_user[i] = zu_solver[i]
            elseif t == ">" then
                slack_user[i] = -zl_solver[i]
            end
        end
    else
        copyInto(x_solver, num_var_, x_user)

        -- Instead of copying y_solver into y_user, we use the entries from
        -- zl_solver and zu_solver for inequality constraints, so that the sign
        -- condition on y_user is satisfied.
        for i = 0, m - 1 do
            local t = constr_type_[i]
            if t == "=" then
                y_user[i] = y_solver[i]
            elseif t == "<" then
                y_user[i] = -zl_solver[n + i]
            elseif t == ">" then
                y_user[i] = zu_solver[n + i]
            end
        end
        copyInto(zl_solver, num_var_, zl_user)
        copyInto(zu_solver, num_var_, zu_user)
        copyInto(xl_solver, num_var_, xl_user)
        copyInto(xu_solver, num_var_, xu_user)

        -- If the solution would be exact, slack_user were given by the entries
        -- of x_solver corresponding to slack columns. To satisfy the sign
        -- condition in any case, we build the slack for inequality constraints
        -- from xl_solver and xu_solver and set the slack for equality
        -- constraints to zero.
        for i = 0, m - 1 do
            local t = constr_type_[i]
            if t == "=" then
                slack_user[i] = 0.0
            elseif t == "<" then
                slack_user[i] = xl_solver[n + i]
            elseif t == ">" then
                slack_user[i] = -xu_solver[n + i]
            end
        end
    end
end

function Model:DualizeBackBasicSolution(x_solver, y_solver, z_solver, x_user, slack_user, y_user, z_user)
    local m = self:rows()
    local n = self:cols()
    local num_constr_, num_var_, boxed_vars_ = self.num_constr_, self.num_var_, self.boxed_vars_

    if self.dualized_ then
        for i = 0, y_solver.n - 1 do x_user[i] = -y_solver[i] end
        for i = 0, num_constr_ - 1 do slack_user[i] = -z_solver[i] end
        copyInto(x_solver, num_constr_, y_user)
        for j = 0, num_var_ - 1 do z_user[j] = x_solver[n + j] end
        local k = num_constr_
        for t = 0, boxed_vars_.n - 1 do
            local j = boxed_vars_[t]
            z_user[j] = z_user[j] - x_solver[k]
            k = k + 1
        end
    else
        copyInto(x_solver, num_var_, x_user)
        for i = 0, num_constr_ - 1 do slack_user[i] = x_solver[n + i] end
        copyInto(y_solver, num_constr_, y_user)
        copyInto(z_solver, num_var_, z_user)
    end
end

function Model:DualizeBackBasis(basic_status_solver, cbasis_user, vbasis_user)
    local n = self:cols()
    local num_constr_, num_var_, boxed_vars_ = self.num_constr_, self.num_var_, self.boxed_vars_
    local IPX_basic, IPX_nonbasic = H.IPX_basic, H.IPX_nonbasic

    if self.dualized_ then
        for i = 0, num_constr_ - 1 do
            if basic_status_solver[i] == IPX_basic then
                cbasis_user[i] = IPX_nonbasic
            else
                cbasis_user[i] = IPX_basic
            end
        end
        for j = 0, num_var_ - 1 do
            -- slack cannot be superbasic
            if basic_status_solver[n + j] == 0 then
                vbasis_user[j] = isfinite(self.scaled_lbuser_[j]) and H.IPX_nonbasic_lb or H.IPX_superbasic
            else
                vbasis_user[j] = IPX_basic
            end
        end
        local k = num_constr_
        for t = 0, boxed_vars_.n - 1 do
            local j = boxed_vars_[t]
            local status = basic_status_solver[k]
            k = k + 1
            if status == IPX_basic then vbasis_user[j] = H.IPX_nonbasic_ub end
        end
    else
        for i = 0, num_constr_ - 1 do
            -- slack cannot be superbasic
            if basic_status_solver[n + i] == IPX_basic then
                cbasis_user[i] = IPX_basic
            else
                cbasis_user[i] = IPX_nonbasic
            end
        end
        for j = 0, num_var_ - 1 do vbasis_user[j] = basic_status_solver[j] end
    end
end

function Model:CorrectScaledBasicSolution(x, slack, y, z, cbasis, vbasis)
    local scaled_lbuser_, scaled_ubuser_ = self.scaled_lbuser_, self.scaled_ubuser_
    for j = 0, self.num_var_ - 1 do
        if vbasis[j] == H.IPX_nonbasic_lb then x[j] = scaled_lbuser_[j] end
        if vbasis[j] == H.IPX_nonbasic_ub then x[j] = scaled_ubuser_[j] end
        if vbasis[j] == H.IPX_basic then z[j] = 0.0 end
    end
    for i = 0, self.num_constr_ - 1 do
        if cbasis[i] == H.IPX_nonbasic then slack[i] = 0.0 end
        if cbasis[i] == H.IPX_basic then y[i] = 0.0 end
    end
end

-- Performs lhs += alpha*A*rhs or lhs += alpha*A'rhs, where A is the user
-- matrix after scaling. This matrix is not stored explicitly, but is used
-- implicitly through AI.
-- @trans: 't' or 'T' for multiplication with A'.
function Model:MultiplyWithScaledMatrix(rhs, alpha, lhs, trans)
    local AI_ = self.AI_
    local DotColumn, ScatterColumn = Ipx.DotColumn, Ipx.ScatterColumn
    if trans == "t" or trans == "T" then
        if self:dualized() then
            for i = 0, self.num_constr_ - 1 do ScatterColumn(AI_, i, alpha * rhs[i], lhs) end
        else
            for j = 0, self.num_var_ - 1 do lhs[j] = lhs[j] + alpha * DotColumn(AI_, j, rhs) end
        end
    else
        if self:dualized() then
            for i = 0, self.num_constr_ - 1 do lhs[i] = lhs[i] + alpha * DotColumn(AI_, i, rhs) end
        else
            for j = 0, self.num_var_ - 1 do ScatterColumn(AI_, j, alpha * rhs[j], lhs) end
        end
    end
end

-- Returns the maximum violation of lb <= x <= ub.
function Ipx.PrimalInfeasibility(model, x)
    local lb = model:lb()
    local ub = model:ub()
    local infeas = 0.0
    for j = 0, x.n - 1 do
        infeas = max(infeas, lb[j] - x[j])
        infeas = max(infeas, x[j] - ub[j])
    end
    return infeas
end

-- Returns the maximum violation of the dual feasibility condition
--   z[j] <= 0 if x[j] > lb[j],
--   z[j] >= 0 if x[j] < ub[j].
-- Note that dual feasibility implies complementarity, i.e.
--   x[j] == lb[j] || x[j] == ub[j] || z[j] == 0.
function Ipx.DualInfeasibility(model, x, z)
    local lb = model:lb()
    local ub = model:ub()
    local infeas = 0.0
    for j = 0, x.n - 1 do
        if x[j] > lb[j] then infeas = max(infeas, z[j]) end
        if x[j] < ub[j] then infeas = max(infeas, -z[j]) end
    end
    return infeas
end

-- Returns the maximum violation of Ax=b.
function Ipx.PrimalResidual(model, x)
    local AIt = model:AIt()
    local b = model:b()
    local res = 0.0
    for i = 0, b.n - 1 do
        local r = b[i] - Ipx.DotColumn(AIt, i, x)
        res = max(res, abs(r))
    end
    return res
end

-- Returns the maximum violation of A'y+z=c.
function Ipx.DualResidual(model, y, z)
    local AI = model:AI()
    local c = model:c()
    local res = 0.0
    for j = 0, c.n - 1 do
        local r = c[j] - z[j] - Ipx.DotColumn(AI, j, y)
        res = max(res, abs(r))
    end
    return res
end
