-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/crossover.cc and crossover.h, HiGHS 1.16.0. MIT licence.
--
-- Crossover: the push phases that turn an interior point into a basic
-- solution.
--
-- The overloads of PushPrimal and PushDual whose arguments are both arrays
-- of numbers cannot be told apart in Lua; the second of each pair has a
-- suffix naming the difference:
--   cr:PushPrimal(basis, x, variables, fixed_at_bound, info)   fixed_at_bound a vector of booleans or nil
--   cr:PushPrimalFromZ(basis, x, variables, z, info)           (the overload taking const Vector& z)
--   cr:PushDual(basis, y, z, variables, sign_restrict, info)    sign_restrict a vector of numbers
--   cr:PushDualFromX(basis, y, z, variables, x, info)           (the overload taking const Vector& x)
-- The std::logic_error of the original are Lua errors. Log and debug output
-- are dropped.
-- Needs basis, control, indexed_vector, model and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local abs, huge = math.abs, math.huge
local band = bit.band
local vec, vecNew, vecPush = H.vec, H.vecNew, H.vecPush
local max, min, isfinite = Ipx.max, Ipx.min, Ipx.isfinite
local isinf = H.isinf -- (NaN-safe in the game: util/HighsVec)

local Crossover = {}
Crossover.__index = Crossover
Ipx.Crossover = Crossover

Crossover.kPivotZeroTol = 1e-5
local kPivotZeroTol = Crossover.kPivotZeroTol

function Crossover.new(control)
    return setmetatable({
        control_ = control,
        primal_pushes_ = 0,
        dual_pushes_ = 0,
        primal_pivots_ = 0,
        dual_pivots_ = 0,
        time_primal_ = 0.0,
        time_dual_ = 0.0,
    }, Crossover)
end

function Crossover:primal_pushes() return self.primal_pushes_ end
function Crossover:dual_pushes() return self.dual_pushes_ end
function Crossover:primal_pivots() return self.primal_pivots_ end
function Crossover:dual_pivots() return self.dual_pivots_ end
function Crossover:time_primal() return self.time_primal_ end
function Crossover:time_dual() return self.time_dual_ end

-- Runs the dual push phase and then the primal push phase for all
-- superbasic variables, in the order of @weights.
function Crossover:PushAll(basis, x, y, z, weights, info)
    local model = basis:model()
    local m = model:rows()
    local n = model:cols()
    local lb = model:lb()
    local ub = model:ub()
    local perm = Ipx.Sortperm(n + m, weights, false)

    self.control_:hLog() -- (Primal and dual residual before push phase)

    -- Run dual push phase.
    local dual_superbasics = vec()
    for p = 0, perm.n - 1 do
        local j = perm[p]
        if basis:IsBasic(j) and z[j] ~= 0.0 then vecPush(dual_superbasics, j) end
    end
    self.control_:hLog() -- (Number of dual pushes required)
    self:PushDualFromX(basis, y, z, dual_superbasics, x, info)
    if info.status_crossover ~= H.IPX_STATUS_optimal then return end

    -- Run primal push phase. Because z[j]==0 for all basic variables, none of
    -- the primal variables is fixed at its bound.
    local primal_superbasics = vec()
    for p = perm.n, 1, -1 do
        local j = perm[p - 1]
        if basis:IsNonbasic(j) and x[j] ~= lb[j] and x[j] ~= ub[j] and
            not (isinf(lb[j]) and isinf(ub[j]) and x[j] == 0.0) then
            vecPush(primal_superbasics, j)
        end
    end
    self.control_:hLog() -- (Number of primal pushes required)
    self:PushPrimal(basis, x, primal_superbasics, nil, info)
    if info.status_crossover ~= H.IPX_STATUS_optimal then return end

    -- (debug output: primal and dual residual after push phase)
    info.status_crossover = H.IPX_STATUS_optimal
end

-- Pushes the primal variables in @variables (nonbasic) to a bound.
function Crossover:PushPrimal(basis, x, variables, fixed_at_bound, info)
    local control_ = self.control_
    local timer = Ipx.Timer.new()
    local model = basis:model()
    local m = model:rows()
    local n = model:cols()
    local lb = model:lb()
    local ub = model:ub()
    local ftran = Ipx.IndexedVector.new(m)
    local feastol = model:dualized() and control_:dfeasibility_tol() or control_:pfeasibility_tol()
    self.primal_pushes_ = 0
    self.primal_pivots_ = 0

    -- Check that variables are nonbasic and that x satisfies bound condition.
    for k = 0, variables.n - 1 do
        if not basis:IsNonbasic(variables[k]) then error("invalid variable in Crossover::PushPrimal") end
    end
    for j = 0, n + m - 1 do
        if x[j] < lb[j] or x[j] > ub[j] then error("bound condition violated in Crossover::PushPrimal") end
        if fixed_at_bound and fixed_at_bound[j] and x[j] ~= lb[j] and x[j] ~= ub[j] then
            error("bound condition violated in Crossover::PushPrimal")
        end
    end

    -- Maintain a copy of primal basic variables and their bounds for faster
    -- ratio test. Fixed-at-bound variables are handled by setting their bounds
    -- equal.
    local xbasic = Ipx.CopyBasic(x, basis)
    local lbbasic = Ipx.CopyBasic(lb, basis)
    local ubbasic = Ipx.CopyBasic(ub, basis)
    if fixed_at_bound then
        for p = 0, m - 1 do
            local j = basis:at(p)
            if fixed_at_bound[j] then
                lbbasic[p] = x[j]
                ubbasic[p] = x[j]
            end
        end
    end

    control_:ResetPrintInterval()
    local next = 0
    while next < variables.n do
        info.errflag = control_:InterruptCheck()
        if info.errflag ~= 0 then break end

        local jn = variables[next]
        if x[jn] == lb[jn] or x[jn] == ub[jn] or (x[jn] == 0.0 and isinf(lb[jn]) and isinf(ub[jn])) then
            -- nothing to do
            next = next + 1
        else
            -- Choose bound to push to. If the variable has two finite bounds, move
            -- to the nearer. If it has none, move to zero.
            local move_to = 0.0
            if isfinite(lb[jn]) and isfinite(ub[jn]) then
                move_to = (x[jn] - lb[jn] <= ub[jn] - x[jn]) and lb[jn] or ub[jn]
            elseif isfinite(lb[jn]) then
                move_to = lb[jn]
            elseif isfinite(ub[jn]) then
                move_to = ub[jn]
            end

            -- A full step is such that x[jn]-step is at its bound.
            local step = x[jn] - move_to

            basis:SolveForUpdate(jn, ftran)
            local pblock, block_at_lb = self:PrimalRatioTest(xbasic, ftran, lbbasic, ubbasic, step, feastol)
            local jb = pblock >= 0 and basis:at(pblock) or -1

            -- If step was blocked, update basis and compute step size.
            local retry, stop = false, false
            if pblock >= 0 then
                local pivot = ftran.elements_[pblock]
                -- (debug output if |pivot| < 1e-4)
                local exchanged
                info.errflag, exchanged = basis:ExchangeIfStable(jb, jn, pivot, -1)
                if info.errflag == H.IPX_ERROR_user_interrupt or info.errflag == H.IPX_ERROR_time_interrupt then
                    stop = true
                elseif info.errflag ~= 0 then
                    -- (debug output: Minimum singular value of basis matrix)
                    stop = true
                elseif not exchanged then
                    retry = true -- factorization was unstable, try again
                else
                    self.primal_pivots_ = self.primal_pivots_ + 1
                    -- We must use lbbasic[pblock] and ubbasic[pblock] (and not lb[jb]
                    -- and ub[jb]) so that step is 0.0 if a fixed-at-bound variable
                    -- blocked.
                    if block_at_lb then
                        step = (lbbasic[pblock] - xbasic[pblock]) / ftran.elements_[pblock]
                    else
                        step = (ubbasic[pblock] - xbasic[pblock]) / ftran.elements_[pblock]
                    end
                end
            end
            if stop then break end
            if not retry then
                -- Update solution.
                if step ~= 0.0 then
                    Ipx.for_each_nonzero(ftran, function(p, pivot)
                        xbasic[p] = xbasic[p] + step * pivot
                        xbasic[p] = max(xbasic[p], lbbasic[p])
                        xbasic[p] = min(xbasic[p], ubbasic[p])
                    end)
                    x[jn] = x[jn] - step
                end
                if pblock >= 0 then
                    -- make clean
                    x[jb] = block_at_lb and lbbasic[pblock] or ubbasic[pblock]
                    -- Update copy of basic variables and bounds. Note: jn cannot be
                    -- a fixed-at-bound variable since it was pushed to a bound.
                    xbasic[pblock] = x[jn]
                    lbbasic[pblock] = lb[jn]
                    ubbasic[pblock] = ub[jn]
                else
                    x[jn] = move_to -- make clean
                end

                self.primal_pushes_ = self.primal_pushes_ + 1
                next = next + 1
                control_:hIntervalLog() -- (primal pushes remaining)
            end
        end
    end
    for p = 0, m - 1 do x[basis:at(p)] = xbasic[p] end

    -- Set status flag.
    if info.errflag == H.IPX_ERROR_user_interrupt then
        info.errflag = 0
        info.status_ipm = H.IPX_STATUS_user_interrupt
    elseif info.errflag == H.IPX_ERROR_time_interrupt then
        info.errflag = 0
        info.status_crossover = H.IPX_STATUS_time_limit
    elseif info.errflag ~= 0 then
        info.status_crossover = H.IPX_STATUS_failed
    else
        info.status_crossover = H.IPX_STATUS_optimal
    end
    self.time_primal_ = timer:Elapsed()
end

-- void PushPrimal(Basis*, Vector& x, const std::vector<Int>&, const Vector& z, Info*)
function Crossover:PushPrimalFromZ(basis, x, variables, z, info)
    local bound_restrict = vecNew(z.n, false)
    for j = 0, z.n - 1 do bound_restrict[j] = z[j] ~= 0.0 end
    self:PushPrimal(basis, x, variables, bound_restrict, info)
end

-- Pushes the dual variables of @variables (basic) to zero.
function Crossover:PushDual(basis, y, z, variables, sign_restrict, info)
    local control_ = self.control_
    local timer = Ipx.Timer.new()
    local model = basis:model()
    local m = model:rows()
    local n = model:cols()
    local btran, row = Ipx.IndexedVector.new(m), Ipx.IndexedVector.new(n + m)
    local feastol = model:dualized() and control_:pfeasibility_tol() or control_:dfeasibility_tol()
    self.dual_pushes_ = 0
    self.dual_pivots_ = 0

    -- Check that variables are basic and that z satisfies sign condition.
    for k = 0, variables.n - 1 do
        if not basis:IsBasic(variables[k]) then error("invalid variable in Crossover::PushDual") end
    end
    for j = 0, n + m - 1 do
        if (band(sign_restrict[j], 1) ~= 0 and z[j] < 0.0) or (band(sign_restrict[j], 2) ~= 0 and z[j] > 0.0) then
            error("sign condition violated in Crossover::PushDual")
        end
    end

    control_:ResetPrintInterval()
    local next = 0
    while next < variables.n do
        info.errflag = control_:InterruptCheck()
        if info.errflag ~= 0 then break end

        local jb = variables[next]
        if z[jb] == 0.0 then
            -- nothing to do
            next = next + 1
        else
            -- The update operation applied below is
            -- y := y + step*btran, z := z - step*row, z[jb] := z[jb] - step,
            -- where row is the tableau row for variable jb. In exact arithmetic
            -- this leaves A'y+z unchanged.
            basis:TableauRow(jb, btran, row)
            local step = z[jb]
            local jn = self:DualRatioTest(z, row, sign_restrict, step, feastol)

            -- If step was blocked, update basis and compute step size.
            local retry, stop = false, false
            if jn >= 0 then
                local pivot = row.elements_[jn]
                -- (debug output if |pivot| < 1e-4)
                local exchanged
                info.errflag, exchanged = basis:ExchangeIfStable(jb, jn, pivot, 1)
                if info.errflag == H.IPX_ERROR_user_interrupt or info.errflag == H.IPX_ERROR_time_interrupt then
                    stop = true
                elseif info.errflag ~= 0 then
                    -- (debug output: Minimum singular value of basis matrix)
                    stop = true
                elseif not exchanged then
                    retry = true -- factorization was unstable, try again
                else
                    self.dual_pivots_ = self.dual_pivots_ + 1
                    step = z[jn] / row.elements_[jn]
                    -- (Update must move z[jb] toward zero: asserted in the original.)
                end
            end
            if stop then break end
            if not retry then
                -- Update solution.
                if step ~= 0.0 then
                    Ipx.for_each_nonzero(btran, function(i, x) y[i] = y[i] + step * x end)
                    Ipx.for_each_nonzero(row, function(j, pivot)
                        z[j] = z[j] - step * pivot
                        if band(sign_restrict[j], 1) ~= 0 then z[j] = max(z[j], 0.0) end
                        if band(sign_restrict[j], 2) ~= 0 then z[j] = min(z[j], 0.0) end
                    end)
                    z[jb] = z[jb] - step
                end
                if jn >= 0 then z[jn] = 0.0 end -- make clean

                self.dual_pushes_ = self.dual_pushes_ + 1
                next = next + 1
                control_:hIntervalLog() -- (dual pushes remaining)
            end
        end
    end

    -- Set status flag.
    if info.errflag == H.IPX_ERROR_user_interrupt then
        info.errflag = 0
        info.status_ipm = H.IPX_STATUS_user_interrupt
    elseif info.errflag == H.IPX_ERROR_time_interrupt then
        info.errflag = 0
        info.status_crossover = H.IPX_STATUS_time_limit
    elseif info.errflag ~= 0 then
        info.status_crossover = H.IPX_STATUS_failed
    else
        info.status_crossover = H.IPX_STATUS_optimal
    end
    self.time_dual_ = timer:Elapsed()
end

-- void PushDual(Basis*, Vector& y, Vector& z, const std::vector<Int>&, const Vector& x, Info*)
function Crossover:PushDualFromX(basis, y, z, variables, x, info)
    local model = basis:model()
    local m = model:rows()
    local n = model:cols()
    local lb = model:lb()
    local ub = model:ub()

    local sign_restrict = vecNew(n + m, 0)
    for j = 0, sign_restrict.n - 1 do
        if x[j] ~= ub[j] then sign_restrict[j] = sign_restrict[j] + 1 end
        if x[j] ~= lb[j] then sign_restrict[j] = sign_restrict[j] + 2 end
    end
    self:PushDual(basis, y, z, variables, sign_restrict, info)
end

-- Returns pblock and block_at_lb (bool* block_at_lb of the original).
function Crossover:PrimalRatioTest(xbasic, ftran, lbbasic, ubbasic, step, feastol)
    local pblock = -1 -- return value
    local block_at_lb = true

    -- First pass: determine maximum step size exploiting feasibility tol.
    Ipx.for_each_nonzero(ftran, function(p, pivot)
        if abs(pivot) > kPivotZeroTol then
            -- test block at lower bound
            if xbasic[p] + step * pivot < lbbasic[p] - feastol then
                step = (lbbasic[p] - xbasic[p] - feastol) / pivot
                pblock = p
                block_at_lb = true
            end
            -- test block at upper bound
            if xbasic[p] + step * pivot > ubbasic[p] + feastol then
                step = (ubbasic[p] - xbasic[p] + feastol) / pivot
                pblock = p
                block_at_lb = false
            end
        end
    end)

    -- If the step was not blocked, we are done.
    if pblock < 0 then return pblock, block_at_lb end

    -- Second pass: choose maximum pivot among all that block within step.
    pblock = -1
    local max_pivot = kPivotZeroTol
    Ipx.for_each_nonzero(ftran, function(p, pivot)
        if abs(pivot) > max_pivot then
            -- test block at lower bound
            if step * pivot < 0.0 then
                local step_p = (lbbasic[p] - xbasic[p]) / pivot
                if abs(step_p) <= abs(step) then
                    pblock = p
                    block_at_lb = true
                    max_pivot = abs(pivot)
                end
            end
            -- test block at upper bound
            if step * pivot > 0.0 then
                local step_p = (ubbasic[p] - xbasic[p]) / pivot
                if abs(step_p) <= abs(step) then
                    pblock = p
                    block_at_lb = false
                    max_pivot = abs(pivot)
                end
            end
        end
    end)
    return pblock, block_at_lb
end

function Crossover:DualRatioTest(z, row, sign_restrict, step, feastol)
    local jblock = -1 -- return value

    -- First pass: determine maximum step size exploiting feasibility tol.
    Ipx.for_each_nonzero(row, function(j, pivot)
        if abs(pivot) > kPivotZeroTol then
            if band(sign_restrict[j], 1) ~= 0 and z[j] - step * pivot < -feastol then
                step = (z[j] + feastol) / pivot
                jblock = j
            end
            if band(sign_restrict[j], 2) ~= 0 and z[j] - step * pivot > feastol then
                step = (z[j] - feastol) / pivot
                jblock = j
            end
        end
    end)

    -- If step was not block, we are done.
    if jblock < 0 then return jblock end

    -- Second pass: choose maximum pivot among all that block within step.
    jblock = -1
    local max_pivot = kPivotZeroTol
    Ipx.for_each_nonzero(row, function(j, pivot)
        if abs(pivot) > max_pivot and abs(z[j] / pivot) <= abs(step) then
            if band(sign_restrict[j], 1) ~= 0 and step * pivot > 0.0 then
                jblock = j
                max_pivot = abs(pivot)
            end
            if band(sign_restrict[j], 2) ~= 0 and step * pivot < 0.0 then
                jblock = j
                max_pivot = abs(pivot)
            end
        end
    end)
    return jblock
end
