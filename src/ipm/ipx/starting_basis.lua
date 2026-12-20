-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/starting_basis.cc and starting_basis.h, HiGHS 1.16.0. MIT licence.
--
-- Constructs a basis with the following properties:
--
-- If lb[j]=-inf and ub[j]=inf, then the variable becomes either
-- - basic with status BASIC_FREE, or
-- - nonbasic with status NONBASIC_FIXED.                         (1)
--
-- If lb[j]==ub[j] and j is a slack variable, then it becomes either
-- - basic with status BASIC_FREE, or                             (2)
-- - nonbasic with status NONBASIC_FIXED.
--
-- If lb[j]==ub[j] and j is not a slack variable, then it becomes
-- - nonbasic with status NONBASIC_FIXED.
--
-- All other variables get status BASIC or NONBASIC.
--
-- In case (1) the columns corresponding to free variables are linearly
-- dependent. In case (2) the rows to equality constraints are linearly
-- dependent. In each case the dependent variables are moved to zero without
-- altering the primal or dual residual.
--
-- The method calls ConstructBasisFromWeights() using the interior point
-- scaling factors as column weights. If a variable gets status BASIC_FREE or
-- NONBASIC_FIXED, then its state in @iterate is changed accordingly to free or
-- fixed. On return info->errflag is nonzero if an error occurred.
--
-- (AssertConsistency of the original only asserts: not ported.)
-- Needs basis, iterate and timer.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local huge = math.huge
local vec, vecNew, vecPush = H.vec, H.vecNew, H.vecPush
local isinf = H.isinf -- (NaN-safe in the game: util/HighsVec)

local function PostprocessDependencies(iterate, basis, info)
    local model = iterate:model()
    local m = model:rows()
    local n = model:cols()
    local AI = model:AI()
    local lb = model:lb()
    local ub = model:ub()
    local x = iterate:x()
    local y = iterate:y()
    local dependent_rows, dependent_cols = vec(), vec()
    local dx, dy = vecNew(n + m, 0.0), vecNew(m, 0.0)

    -- Postprocess linearly dependent columns. If a free variable could not be
    -- made basic, then the variable is redundant and can be fixed at an
    -- arbitrary value. We fix it at zero and adapt the basic variables to keep
    -- AI*x unchanged.
    if info.dependent_cols > 0 then
        local dxbasic = vecNew(m, 0.0)
        for j = 0, n - 1 do
            if isinf(lb[j]) and isinf(ub[j]) and basis:IsNonbasic(j) then
                dx[j] = -x[j]
                Ipx.ScatterColumn(AI, j, x[j], dxbasic)
                vecPush(dependent_cols, j)
            end
        end
        basis:SolveDense(dxbasic, dxbasic, "N")
        for p = 0, m - 1 do dx[basis:at(p)] = dxbasic[p] end
    end

    -- Postprocess linearly dependent rows. If the slack variable to an equality
    -- constraint cannot be made nonbasic, then the constraint is redundant. We
    -- move its dual variable y[i] to zero without altering A'*y and make the
    -- constraint "implied" (i.e. the slack variable is treated as free by the
    -- interior point solver).
    if info.dependent_rows > 0 then
        for p = 0, m - 1 do
            local j = basis:at(p)
            -- The starting basis is constructed such that structural variables
            -- with weight zero will always be nonbasic.
            if j >= n and lb[j] == ub[j] then
                dy[p] = -y[j - n]
                vecPush(dependent_rows, j - n)
            end
        end
        basis:SolveDense(dy, dy, "T")
        for k = 0, dependent_rows.n - 1 do
            local i = dependent_rows[k]
            dy[i] = -y[i] -- would be already in exact arithmetic
        end
    end

    -- Now adjust the iterate.
    iterate:Update(1.0, dx, nil, nil, 1.0, dy, nil, nil)

    for k = 0, dependent_cols.n - 1 do iterate:make_fixed(dependent_cols[k], 0.0) end
    for k = 0, dependent_rows.n - 1 do
        iterate:make_implied_eq(n + dependent_rows[k]) -- sets zl[n+i] = zu[n+i] = 0
    end
end

function Ipx.StartingBasis(iterate, basis, info)
    local model = iterate:model()
    local m = model:rows()
    local n = model:cols()
    local lb = model:lb()
    local ub = model:ub()
    local colscale = vecNew(n + m, 0.0)
    info.errflag = 0
    local timer = Ipx.Timer.new()

    -- Construct starting basis. The column weights for the crash procedure are
    -- the interior point scaling factors from the current iterate, except that
    -- fixed variables get weight zero.
    for j = 0, n + m - 1 do
        colscale[j] = iterate:ScalingFactor(j)
        if lb[j] == ub[j] then colscale[j] = 0.0 end
    end
    basis:ConstructBasisFromWeights(colscale, info)
    if info.errflag ~= 0 then return end

    -- Change status of free variables either to BASIC_FREE or NONBASIC_FIXED.
    -- Change status of fixed variables either to NONBASIC_FIXED or BASIC_FREE.
    for j = 0, n + m - 1 do
        if colscale[j] == 0.0 or isinf(colscale[j]) then
            if basis:IsBasic(j) then
                basis:FreeBasicVariable(j)
            else
                basis:FixNonbasicVariable(j)
            end
        end
    end

    -- Variables with equal lower and upper bounds can be removed from the
    -- interior point solve if their basic status is NONBASIC_FIXED. Setting
    -- x[j] to its bound alters the residual in AI*x=b; this can be ignored
    -- because the iterate has not been primal feasible if x[j] was
    -- significantly away from its bound.
    for j = 0, n + m - 1 do
        if lb[j] == ub[j] and basis:StatusOf(j) == Ipx.Basis.NONBASIC_FIXED then iterate:make_fixed(j, lb[j]) end
    end

    -- Linearly dependent rows and columns require adjusting the iterate.
    PostprocessDependencies(iterate, basis, info)

    info.time_starting_basis = info.time_starting_basis + timer:Elapsed()
end
