-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/PreProcess.cpp and PreProcess.h, HiGHS 1.16.0. MIT licence.
--
-- The preprocessing of HiPO, as a stack of actions: Hipo.Preprocessor.new()
-- with apply(model), undo(point, model, it) and print(log_stream).
-- The actions are Hipo.PreprocessEmptyRows, PreprocessFixedVars,
-- PreprocessScaling, PreprocessFormulation and PreprocessFreeVars, each with
-- new(), apply, undo and print. They read and write the members of the Model
-- (n_, m_, A_, b_, ...), whose friends they are in C++.
--
-- PreprocessorPoint holds references to seven vectors of the caller:
-- Hipo.PreprocessorPoint.new(x, xl, xu, slack, y, zl, zu) keeps the tables, and
-- an assignment to one of them (point.y = std::move(new_y)) replaces the
-- contents of the caller's table. The print functions write nothing (no output
-- in the port).
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local kHighsInf = H.kHighsInf
local vecNew, vecAssign, vecResize, vecPush, vecCopy, vecClear = H.vecNew, H.vecAssign, H.vecResize, H.vecPush,
    H.vecCopy, H.vecClear
local math_abs, math_sqrt, math_frexp, math_ldexp = math.abs, math.sqrt, math.frexp, math.ldexp
local huge = math.huge

-- std::max and std::min, which differ from math.max and math.min when one argument is nan
local math_max, math_min = H.stdmax, H.stdmin -- (NaN-safe in the game: util/HighsVec)
local setmetatable = setmetatable

-- (NaN-safe in the game: util/HighsVec)
local isfinite, isinf, isnan = H.isfinite, H.isinf, H.isnan

-- dst = std::move(src), where dst is a table that others hold
local function moveInto(dst, src)
    local n = src.n
    for i = 0, n - 1 do dst[i] = src[i] end
    for i = n, dst.n - 1 do dst[i] = nil end
    dst.n = n
end

local PreprocessorPoint = {}
PreprocessorPoint.__index = PreprocessorPoint
Hipo.PreprocessorPoint = PreprocessorPoint

function PreprocessorPoint.new(x, xl, xu, slack, y, zl, zu)
    return setmetatable({ x = x, xl = xl, xu = xu, slack = slack, y = y, zl = zl, zu = zu }, PreprocessorPoint)
end

-- (assert only)
function PreprocessorPoint:assertConsistency(n, m) end

local function action()
    local class = {}
    class.__index = class
    class.new = function() return setmetatable({ n_pre = 0, m_pre = 0, n_post = 0, m_post = 0 }, class) end
    return class
end

-- =========================================================================
-- PreprocessEmptyRows
-- =========================================================================

local PreprocessEmptyRows = action()
Hipo.PreprocessEmptyRows = PreprocessEmptyRows

function PreprocessEmptyRows.new()
    return setmetatable({ n_pre = 0, m_pre = 0, n_post = 0, m_post = 0, rows_shift = H.vec(), b_pre = H.vec(),
        empty_rows = 0 }, PreprocessEmptyRows)
end

function PreprocessEmptyRows:apply(model)
    local n = model.n_
    local m = model.m_
    local A = model.A_
    local b = model.b_
    local constraints = model.constraints_

    self.n_pre = n
    self.m_pre = m
    self.b_pre = vecCopy(b)

    -- find empty rows
    local entries_per_row = vecNew(m, 0)
    for col = 0, n - 1 do
        for el = A.start_[col], A.start_[col + 1] - 1 do
            local row = A.index_[el]
            entries_per_row[row] = entries_per_row[row] + 1
        end
    end

    self.empty_rows = 0
    for i = 0, m - 1 do
        if entries_per_row[i] == 0 then self.empty_rows = self.empty_rows + 1 end
    end

    if self.empty_rows > 0 then
        local rows_shift = self.rows_shift
        vecAssign(rows_shift, m, 0)
        for i = 0, m - 1 do
            if entries_per_row[i] == 0 then
                -- count how many empty rows there are before a given row
                for j = i + 1, m - 1 do rows_shift[j] = rows_shift[j] + 1 end
                rows_shift[i] = -1
            end
        end

        -- shift each row index by the number of empty rows before it
        for col = 0, n - 1 do
            for el = A.start_[col], A.start_[col + 1] - 1 do
                local row = A.index_[el]
                A.index_[el] = A.index_[el] - rows_shift[row]
            end
        end
        A.num_row_ = A.num_row_ - self.empty_rows

        -- shift entries in b and constraints
        for i = 0, m - 1 do
            -- ignore entries to be removed
            if rows_shift[i] ~= -1 then
                local shifted_pos = i - rows_shift[i]
                b[shifted_pos] = b[i]
                constraints[shifted_pos] = constraints[i]
            end
        end
        vecResize(b, A.num_row_)
        vecResize(constraints, A.num_row_)

        m = A.num_row_
        model.m_ = m
    end

    self.n_post = n
    self.m_post = m
end

function PreprocessEmptyRows:undo(point, model, it)
    point:assertConsistency(self.n_post, self.m_post)
    if self.empty_rows > 0 then
        -- Add Lagrange multiplier for empty rows that were removed
        -- Add slack for constraints that were removed

        local m_pre = self.m_pre
        local rows_shift = self.rows_shift
        local new_y = vecNew(m_pre, 0.0)
        local new_slack = vecNew(m_pre, 0.0)

        -- position to read from y and slack
        local pos = 0

        for i = 0, m_pre - 1 do
            if rows_shift[i] == -1 then
                -- empty row
                new_slack[i] = self.b_pre[i]
            else
                -- re-align value of y and slack, considering empty rows
                new_y[pos + rows_shift[i]] = point.y[pos]
                new_slack[pos + rows_shift[i]] = point.slack[pos]
                pos = pos + 1
            end
        end

        moveInto(point.y, new_y)
        moveInto(point.slack, new_slack)
    end
    point:assertConsistency(self.n_pre, self.m_pre)
end

function PreprocessEmptyRows:print(stream) end

-- =========================================================================
-- PreprocessFixedVars
-- =========================================================================

local PreprocessFixedVars = action()
Hipo.PreprocessFixedVars = PreprocessFixedVars

-- information about the columns that get removed
local FixedVarsData = {}
FixedVarsData.__index = FixedVarsData
PreprocessFixedVars.FixedVarsData = FixedVarsData

function FixedVarsData.new()
    return setmetatable({ c = 0, indA = H.vec(), indQ = H.vec(), valA = H.vec(), valQ = H.vec() }, FixedVarsData)
end

function PreprocessFixedVars.new()
    return setmetatable({ n_pre = 0, m_pre = 0, n_post = 0, m_post = 0, fixed_vars = 0, fixed_at = H.vec(),
        -- std::map<Int, FixedVarsData>
        data = {} }, PreprocessFixedVars)
end

function PreprocessFixedVars:apply(model)
    local n = model.n_
    local m = model.m_
    local A = model.A_
    local b = model.b_
    local c = model.c_
    local lower = model.lower_
    local upper = model.upper_
    local Q = model.Q_
    local data = self.data

    self.n_pre = n
    self.m_pre = m

    -- See "Preprocessing for quadratic programming", Gould, Toint, Math Program
    self.fixed_vars = 0
    for j = 0, n - 1 do
        if lower[j] == upper[j] then self.fixed_vars = self.fixed_vars + 1 end
        if not data[j] then data[j] = FixedVarsData.new() end
        data[j].c = c[j]
    end

    -- cannot remove all variables
    if self.fixed_vars == n then self.fixed_vars = 0 end

    if self.fixed_vars > 0 then
        local fixed_at = self.fixed_at
        vecAssign(fixed_at, n, kHighsInf)
        local index_to_remove = H.vec()
        for j = 0, n - 1 do
            if lower[j] == upper[j] then
                fixed_at[j] = lower[j]
                vecPush(index_to_remove, j)
                local xcol = fixed_at[j]

                local dataj = data[j]

                model.offset_ = model.offset_ + dataj.c * xcol
                if model:qp() then model.offset_ = model.offset_ + 0.5 * Q:diag(j) * xcol * xcol end

                for el = A.start_[j], A.start_[j + 1] - 1 do
                    local row = A.index_[el]
                    local val = A.value_[el]
                    b[row] = b[row] - val * xcol

                    vecPush(dataj.indA, row)
                    vecPush(dataj.valA, val)
                end

                if model:qp() then
                    for colQ = 0, j - 1 do
                        for el = Q.start_[colQ], Q.start_[colQ + 1] - 1 do
                            local rowQ = Q.index_[el]
                            if rowQ == j then
                                c[colQ] = c[colQ] + Q.value_[el] * xcol

                                vecPush(dataj.indQ, colQ)
                                vecPush(dataj.valQ, Q.value_[el])
                            end
                        end
                    end
                    for el = Q.start_[j], Q.start_[j + 1] - 1 do
                        local rowQ = Q.index_[el]
                        c[rowQ] = c[rowQ] + Q.value_[el] * xcol

                        vecPush(dataj.indQ, rowQ)
                        vecPush(dataj.valQ, Q.value_[el])
                    end
                end
            end
        end

        local index_collection = H.HighsIndexCollection.new()
        H.create(index_collection, index_to_remove.n, index_to_remove, n)
        A:deleteCols(index_collection)
        if model:qp() then Q:deleteCols(index_collection) end

        local next = 0
        local copy_to = 0
        for i = 0, n - 1 do
            if next < index_to_remove.n and i == index_to_remove[next] then
                next = next + 1
            else
                c[copy_to] = c[i]
                lower[copy_to] = lower[i]
                upper[copy_to] = upper[i]
                copy_to = copy_to + 1
            end
        end

        n = n - self.fixed_vars
        model.n_ = n
        vecResize(c, n)
        vecResize(lower, n)
        vecResize(upper, n)
    end

    self.n_post = n
    self.m_post = m
end

function PreprocessFixedVars:undo(point, model, it)
    point:assertConsistency(self.n_post, self.m_post)

    if self.fixed_vars > 0 then
        -- Add primal and dual variables for fixed variables

        local n_pre = self.n_pre
        local fixed_at = self.fixed_at
        local new_x = vecNew(n_pre, 0.0)
        local new_xl = vecNew(n_pre, 0.0)
        local new_xu = vecNew(n_pre, 0.0)
        local new_zl = vecNew(n_pre, 0.0)
        local new_zu = vecNew(n_pre, 0.0)

        local pos = 0
        for j = 0, n_pre - 1 do
            if isfinite(fixed_at[j]) then
                new_x[j] = fixed_at[j]
                new_xl[j] = 0.0
                new_xu[j] = 0.0
            else
                new_x[j] = point.x[pos]
                new_xl[j] = point.xl[pos]
                new_xu[j] = point.xu[pos]
                new_zl[j] = point.zl[pos]
                new_zu[j] = point.zu[pos]
                pos = pos + 1
            end
        end

        for j = 0, n_pre - 1 do
            if isfinite(fixed_at[j]) then
                -- compute dual variables so that they are dual feasible
                -- z = c - A^T * y + Q * x
                -- need to do this after all x have been computed, due to Q*x term
                local dataj = self.data[j]
                local z = dataj.c
                for i = 0, dataj.indA.n - 1 do
                    local row = dataj.indA[i]
                    local val = dataj.valA[i]
                    z = z - val * point.y[row]
                end
                if model:qp() then
                    for i = 0, dataj.indQ.n - 1 do
                        local row = dataj.indQ[i]
                        local val = dataj.valQ[i]
                        z = z + val * new_x[row]
                    end
                end

                if z >= 0.0 then
                    new_zl[j] = z
                    new_zu[j] = 0.0
                else
                    new_zl[j] = 0.0
                    new_zu[j] = -z
                end
            end
        end

        moveInto(point.x, new_x)
        moveInto(point.xl, new_xl)
        moveInto(point.xu, new_xu)
        moveInto(point.zl, new_zl)
        moveInto(point.zu, new_zu)
    end

    point:assertConsistency(self.n_pre, self.m_pre)
end

function PreprocessFixedVars:print(stream) end

-- =========================================================================
-- PreprocessScaling
-- =========================================================================

local function roundToPowerOf2(d)
    -- d = x * 2^exp, d\in[0.5,1)
    local x, exp = math_frexp(d)

    -- d is already exact power of 2
    if x == 0.5 then return d end

    -- return 1*2^exp
    return math_ldexp(1.0, exp)
end

local PreprocessScaling = action()
Hipo.PreprocessScaling = PreprocessScaling

function PreprocessScaling.new()
    return setmetatable({ n_pre = 0, m_pre = 0, n_post = 0, m_post = 0, scaled = false }, PreprocessScaling)
end

function PreprocessScaling:apply(model)
    local n = model.n_
    local m = model.m_
    local A = model.A_
    local b = model.b_
    local c = model.c_
    local lower = model.lower_
    local upper = model.upper_
    local Q = model.Q_

    local colscale = model.colscale_
    local rowscale = model.rowscale_

    self.n_pre = n
    self.m_pre = m
    self.n_post = n
    self.m_post = m

    -- *********************************************************************
    -- Compute scaling
    -- *********************************************************************
    -- Transformation:
    -- A -> R * A * C
    -- b -> R * b
    -- c -> C * c
    -- x -> C^-1 * x
    -- y -> R^-1 * y
    -- z -> C * z
    -- Q -> C * Q * C
    -- where R is row scaling, C is col scaling.

    vecAssign(colscale, n, 1.0)
    vecAssign(rowscale, m, 1.0)

    local start_, index_, value_ = A.start_, A.index_, A.value_

    local function colScaling()
        -- infinity norm of columns
        local norm_cols = vecNew(n, 0)
        for col = 0, n - 1 do
            if col % 64 == 63 then H.tick() end -- (the port's yield point)
            for el = start_[col], start_[col + 1] - 1 do
                local row = index_[el]
                local value = value_[el]
                value = value * colscale[col]
                value = value * rowscale[row]
                norm_cols[col] = math_max(norm_cols[col], math_abs(value))
            end
        end

        -- apply col scaling
        for i = 0, n - 1 do
            local coeff = 1.0 / math_sqrt(norm_cols[i])

            -- use geomean of norm scaling and scaling that makes diagonal of Q equal
            -- to 1
            if model:qp() then
                local Qii = Q:diag(i) * colscale[i] * colscale[i]
                coeff = math_sqrt(coeff * 1.0 / math_sqrt(math_abs(Qii)))
            end

            -- if bounds interval is too small, use geomean of norm scaling
            -- and maximum scaling allowed by bounds
            if isfinite(lower[i]) and isfinite(upper[i]) then
                local l = lower[i] / colscale[i]
                local u = upper[i] / colscale[i]
                local diff = math_abs(u - l)

                if diff / coeff < Hipo.kScalingSmallBoundDiff then
                    coeff = math_sqrt(coeff * diff / Hipo.kScalingSmallBoundDiff)
                end
            end

            if not isinf(coeff) and not isnan(coeff) then colscale[i] = colscale[i] * coeff end

            colscale[i] = math_max(colscale[i], Hipo.kScalingSmallCoeff)
            colscale[i] = math_min(colscale[i], Hipo.kScalingLargeCoeff)
        end
    end
    local function rowScaling()
        -- infinity norm of rows
        local norm_rows = vecNew(m, 0)
        for col = 0, n - 1 do
            if col % 64 == 63 then H.tick() end -- (the port's yield point)
            for el = start_[col], start_[col + 1] - 1 do
                local row = index_[el]
                local value = value_[el]
                value = value * colscale[col]
                value = value * rowscale[row]
                norm_rows[row] = math_max(norm_rows[row], math_abs(value))
            end
        end

        -- apply row scaling
        for i = 0, m - 1 do
            if norm_rows[i] > 0.0 then rowscale[i] = rowscale[i] * (1.0 / math_sqrt(norm_rows[i])) end
            rowscale[i] = math_max(rowscale[i], Hipo.kScalingSmallCoeff)
            rowscale[i] = math_min(rowscale[i], Hipo.kScalingLargeCoeff)
        end
    end

    local num_passes = 10
    for pass = 0, num_passes - 1 do
        rowScaling()
        colScaling()
    end

    local scaling_failed = Hipo.isInfVector(colscale) or Hipo.isNanVector(colscale) or
        Hipo.isInfVector(rowscale) or Hipo.isNanVector(rowscale)
    if scaling_failed then
        vecClear(colscale)
        vecClear(rowscale)
        return
    end

    self.scaled = true

    -- *********************************************************************
    -- Adjust scaling
    -- *********************************************************************

    for i = 0, n - 1 do
        colscale[i] = math_max(colscale[i], Hipo.kScalingSmallCoeff)
        colscale[i] = math_min(colscale[i], Hipo.kScalingLargeCoeff)
        colscale[i] = roundToPowerOf2(colscale[i])
    end
    for i = 0, m - 1 do
        rowscale[i] = math_max(rowscale[i], Hipo.kScalingSmallCoeff)
        rowscale[i] = math_min(rowscale[i], Hipo.kScalingLargeCoeff)
        rowscale[i] = roundToPowerOf2(rowscale[i])
    end

    -- *********************************************************************
    -- Apply scaling
    -- *********************************************************************

    -- Column has been scaled up by colscale_[col], so cost is scaled up and
    -- bounds are scaled down
    for col = 0, n - 1 do
        c[col] = c[col] * colscale[col]
        lower[col] = lower[col] / colscale[col]
        upper[col] = upper[col] / colscale[col]
    end

    -- Row has been scaled up by rowscale_[row], so b is scaled up
    for row = 0, m - 1 do b[row] = b[row] * rowscale[row] end

    -- Each entry of the matrix is scaled by the corresponding row and col
    -- factor
    for col = 0, n - 1 do
        for el = start_[col], start_[col + 1] - 1 do
            local row = index_[el]
            value_[el] = value_[el] * rowscale[row]
            value_[el] = value_[el] * colscale[col]
        end
    end

    if model:qp() then
        for col = 0, Q.dim_ - 1 do
            for el = Q.start_[col], Q.start_[col + 1] - 1 do
                local row = Q.index_[el]
                Q.value_[el] = Q.value_[el] * colscale[row]
                Q.value_[el] = Q.value_[el] * colscale[col]
            end
        end
    end
end

function PreprocessScaling:undo(point, model, it)
    point:assertConsistency(self.n_post, self.m_post)
    if model:scaled() then
        local colscale = model.colscale_
        local rowscale = model.rowscale_

        for i = 0, self.n_post - 1 do
            point.x[i] = point.x[i] * colscale[i]
            point.xl[i] = point.xl[i] * colscale[i]
            point.xu[i] = point.xu[i] * colscale[i]
            point.zl[i] = point.zl[i] / colscale[i]
            point.zu[i] = point.zu[i] / colscale[i]
        end
        for i = 0, self.m_post - 1 do
            point.y[i] = point.y[i] * rowscale[i]
            point.slack[i] = point.slack[i] / rowscale[i]
        end

        -- set variables that were ignored
        for i = 0, self.n_post - 1 do
            if not model:hasLb(i) then
                point.xl[i] = kHighsInf
                point.zl[i] = 0.0
            end
            if not model:hasUb(i) then
                point.xu[i] = kHighsInf
                point.zu[i] = 0.0
            end
        end
        local free_vars = model:freeVars()
        for k = 0, free_vars.n - 1 do
            local i = free_vars[k]
            point.xl[i] = kHighsInf
            point.zl[i] = 0.0
            point.xu[i] = kHighsInf
            point.zu[i] = 0.0
        end
    end
    point:assertConsistency(self.n_pre, self.m_pre)
end

function PreprocessScaling:print(stream) end

-- =========================================================================
-- PreprocessFormulation
-- =========================================================================

local PreprocessFormulation = action()
Hipo.PreprocessFormulation = PreprocessFormulation

function PreprocessFormulation:apply(model)
    local n = model.n_
    local m = model.m_
    local A = model.A_
    local c = model.c_
    local lower = model.lower_
    local upper = model.upper_
    local constraints = model.constraints_
    local Q = model.Q_

    self.n_pre = n
    self.m_pre = m

    for i = 0, m - 1 do
        if constraints[i] ~= "=" then
            -- inequality constraint, add slack variable

            n = n + 1

            -- lower/upper bound for new slack
            if constraints[i] == ">" then
                vecPush(lower, -kHighsInf)
                vecPush(upper, 0.0)
            else
                vecPush(lower, 0.0)
                vecPush(upper, kHighsInf)
            end

            -- cost for new slack
            vecPush(c, 0.0)

            -- add column of identity to A_
            local temp_ind = H.vec(i)
            local temp_val = H.vec(1.0)
            A:addVec(1, temp_ind, temp_val)

            -- set scaling to 1
            if model:scaled() then vecPush(model.colscale_, 1.0) end
        end
    end
    model.n_ = n

    if model:qp() then H.completeHessian(n, Q) end

    self.n_post = n
    self.m_post = m
end

function PreprocessFormulation:undo(point, model, it)
    it:assertConsistency(self.n_post, self.m_post)

    local n_pre, m_pre = self.n_pre, self.m_pre

    -- Copy x, xl, xu, zl, zu without slacks
    local function firstEntries(dst, src)
        for i = 0, n_pre - 1 do dst[i] = src[i] end
        for i = n_pre, dst.n - 1 do dst[i] = nil end
        dst.n = n_pre
    end
    firstEntries(point.x, it.x)
    firstEntries(point.xl, it.xl)
    firstEntries(point.xu, it.xu)
    firstEntries(point.zl, it.zl)
    firstEntries(point.zu, it.zu)

    -- force unused entries to have correct value
    for i = 0, n_pre - 1 do
        if not model:hasLb(i) then
            point.xl[i] = kHighsInf
            point.zl[i] = 0.0
        end
        if not model:hasUb(i) then
            point.xu[i] = kHighsInf
            point.zu[i] = 0.0
        end
    end
    local free_vars = model:freeVars()
    for k = 0, free_vars.n - 1 do
        local i = free_vars[k]
        point.xl[i] = kHighsInf
        point.zl[i] = 0.0
        point.xu[i] = kHighsInf
        point.zu[i] = 0.0
    end

    -- For the Lagrange multipliers, use slacks from zl and zu, to get correct
    -- sign. NB: there is no explicit slack stored for equality constraints.
    vecResize(point.y, m_pre)
    local slack_pos = 0
    for i = 0, m_pre - 1 do
        local constraint = model:constraint(i)
        if constraint == "=" then
            point.y[i] = it.y[i]
        elseif constraint == ">" then
            point.y[i] = it.zu[n_pre + slack_pos]
            slack_pos = slack_pos + 1
        elseif constraint == "<" then
            point.y[i] = -it.zl[n_pre + slack_pos]
            slack_pos = slack_pos + 1
        end
    end

    -- For x-slacks, use slacks from xl and xu, to get correct sign.
    -- NB: there is no explicit slack stored for equality constraints.
    vecResize(point.slack, m_pre)
    slack_pos = 0
    for i = 0, m_pre - 1 do
        local constraint = model:constraint(i)
        if constraint == "=" then
            point.slack[i] = 0.0
        elseif constraint == ">" then
            point.slack[i] = -it.xu[n_pre + slack_pos]
            slack_pos = slack_pos + 1
        elseif constraint == "<" then
            point.slack[i] = it.xl[n_pre + slack_pos]
            slack_pos = slack_pos + 1
        end
    end
    point:assertConsistency(n_pre, m_pre)
end

function PreprocessFormulation:print(stream) end

-- =========================================================================
-- PreprocessFreeVars
-- =========================================================================

local PreprocessFreeVars = action()
Hipo.PreprocessFreeVars = PreprocessFreeVars

function PreprocessFreeVars.new()
    return setmetatable({ n_pre = 0, m_pre = 0, n_post = 0, m_post = 0, free_vars_count = 0 }, PreprocessFreeVars)
end

function PreprocessFreeVars:apply(model)
    local n = model.n_
    local lower = model.lower_
    local upper = model.upper_
    local free_variables = model.free_variables_

    vecClear(free_variables)
    for i = 0, n - 1 do
        if not isfinite(lower[i]) and not isfinite(upper[i]) and lower[i] ~= upper[i] then
            -- free variable
            vecPush(free_variables, i)
            self.free_vars_count = self.free_vars_count + 1
            lower[i] = -Hipo.kFreeVarsInitialBound
            upper[i] = Hipo.kFreeVarsInitialBound
        end
    end
end

function PreprocessFreeVars:undo(point, model, it) end

function PreprocessFreeVars:print(stream) end

-- =========================================================================
-- Preprocessor
-- =========================================================================

local Preprocessor = {}
Preprocessor.__index = Preprocessor
Hipo.Preprocessor = Preprocessor

function Preprocessor.new() return setmetatable({ stack = H.vec() }, Preprocessor) end

-- APPLY_ACTION(T)
local function applyAction(self, T, model)
    vecPush(self.stack, T.new())
    self.stack[self.stack.n - 1]:apply(model)
end

function Preprocessor:apply(model)
    -- Remove fixed variables before removing empty rows, because removing columns
    -- may create empty rows

    applyAction(self, PreprocessFixedVars, model)
    applyAction(self, PreprocessEmptyRows, model)
    applyAction(self, PreprocessScaling, model)
    applyAction(self, PreprocessFormulation, model)
    applyAction(self, PreprocessFreeVars, model)
end

function Preprocessor:undo(point, model, it)
    for k = self.stack.n - 1, 0, -1 do
        self.stack[k]:undo(point, model, it)
    end
end

function Preprocessor:print(log_stream)
    for k = 0, self.stack.n - 1 do
        self.stack[k]:print(log_stream)
    end
end
