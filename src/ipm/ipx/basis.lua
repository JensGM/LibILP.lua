-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/basis.cc and basis.h, HiGHS 1.16.0. MIT licence.
--
-- A Basis object is associated with a model. It manages an ordered set of m
-- column indices such that AI[:,basis] is nonsingular, where AI is the
-- m-by-(n+m) matrix of the model. The class provides the usual simplex-type
-- linear algebra operations.
--
-- Calling conventions of this file:
--   basis:at(p)                          operator[](p)
--   H.Ipx.Basis.NONBASIC_FIXED, NONBASIC, BASIC, BASIC_FREE   enum BasicStatus
--   basis:SolveForUpdate(j, lhs) and basis:SolveForUpdate(j)
--   local err, exchanged = basis:ExchangeIfStable(jb, jn, tableau_entry, sys)
--   bool& interrupt and Int* num_dropped (may be NULL) are returned:
--     interrupt = basis:CrashBasis(colweights, interrupt)
--     interrupt = basis:Repair(info, interrupt)
--     num_dropped, interrupt = basis:CrashFactorize(num_dropped, interrupt)
--     num_dropped, interrupt = basis:CrashExchange(jb, jn, tableau_entry, sys, num_dropped, interrupt)
--   (a nil num_dropped is the null pointer, and stays nil)
-- The arrays given to the LU factorization through a pointer into AI (the
-- right-hand side of FTRAN) are copied into vectors of their own. Log and
-- debug output are dropped; reportBasisData prints nothing.
-- Needs model, indexed_vector, lu_update, basiclu_wrapper, basiclu_kernel,
-- forrest_tomlin, guess_basis, power_method, symbolic_invert, timer and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local abs, sqrt, huge, pow = math.abs, math.sqrt, math.huge, math.pow
local INFINITY = huge
local vec, vecNew, vecPush, vecPop, vecCopy = H.vec, H.vecNew, H.vecPush, H.vecPop, H.vecCopy
local max = Ipx.max
local isfinite = Ipx.isfinite
local isinf = H.isinf -- (NaN-safe in the game: util/HighsVec)

local Basis = {}
Basis.__index = Basis
Ipx.Basis = Basis

-- enum BasicStatus
Basis.NONBASIC_FIXED = -2
Basis.NONBASIC = -1
Basis.BASIC = 0
Basis.BASIC_FREE = 1
local NONBASIC_FIXED, NONBASIC, BASIC, BASIC_FREE = -2, -1, 0, 1

-- Basis repair terminates when the maximum absolute entry in inverse(B)
-- is smaller than kBasisRepairThreshold. At most kMaxBasisRepair repair
-- operations are performed.
Basis.kBasisRepairThreshold = 1e5
Basis.kMaxBasisRepair = 200

local function luTime() return Ipx.basiclu_wallclock() end
Ipx.luTime = luTime

-- Constructor initializes to slack basis. The object stores a reference to
-- a model, which must be valid as long as the basis is used. No data from
-- model is copied.
function Basis.new(control, model)
    local self = setmetatable({
        control_ = control,
        model_ = model,
        basis_ = vec(), -- m column indices of AI
        -- For 0 <= j < n+m, map2basis_[j] is one of the following:
        --  -2:            variable is NONBASIC_FIXED
        --  -1:            variable is NONBASIC
        --   0 <= p < m:   variable is BASIC and at position p in the basis
        --   m <= p < 2*m: variable is BASIC_FREE and at position p-m in the basis
        map2basis_ = vec(),
        lu_ = nil, -- LU factorization of basis matrix
        factorization_is_fresh_ = false, -- true if LU factorization not updated
        num_factorizations_ = 0, -- # LU factorizations
        num_updates_ = 0, -- # basis updates
        num_ftran_ = 0, -- # FTRAN operations, excluding partial
        num_btran_ = 0, -- # BTRAN operations, excluding partial
        num_ftran_sparse_ = 0, -- # ... with sparse solution
        num_btran_sparse_ = 0, -- # ... with sparse solution
        time_ftran_ = 0.0, -- time for FTRAN ops, including partial
        time_btran_ = 0.0, -- time for BTRAN ops, including partial
        time_update_ = 0.0, -- time for LU updates
        time_factorize_ = 0.0, -- time for LU factorizations
        fill_factors_ = vec(), -- fill factors from LU factorizations
        sum_ftran_density_ = 0.0,
        sum_btran_density_ = 0.0,
        -- (the column of AI handed to FTRAN, which C++ passes as a pointer into AI)
        bi_ = vec(),
        bx_ = vec(),
    }, Basis)
    local m = model:rows()
    local n = model:cols()
    H.vecResize(self.basis_, m, 0)
    H.vecResize(self.map2basis_, n + m, 0)
    if control:lu_kernel() <= 0 then
        self.lu_ = Ipx.BasicLu.new(control, m)
        if control.exception_ then return self end -- (BasicLu threw: see basiclu_wrapper.lua)
    else
        local lu = Ipx.BasicLuKernel.new()
        self.lu_ = Ipx.ForrestTomlin.new(control, m, lu)
    end
    self.lu_:pivottol(control:lu_pivottol())
    self:SetToSlackBasis()
    return self
end

-- Returns the index of the variable at position p in the basis.
function Basis:at(p) return self.basis_[p] end

-- Returns status of variable j.
function Basis:StatusOf(j)
    local m = self.model_:rows()
    local p = self.map2basis_[j]
    if p < 0 then
        return p == -1 and NONBASIC or NONBASIC_FIXED
    else
        return p < m and BASIC or BASIC_FREE
    end
end

-- If variable j is basic, then returns its position in the basis.
-- Otherwise returns -1.
function Basis:PositionOf(j)
    local m = self.model_:rows()
    local p = self.map2basis_[j]
    if p < 0 then return -1 end
    if p < m then return p end
    return p - m
end

-- Returns true if variable j is in the basis.
function Basis:IsBasic(j) return self.map2basis_[j] >= 0 end

-- Returns true if variable j is not in the basis.
function Basis:IsNonbasic(j) return self.map2basis_[j] < 0 end

-- Switches status of variable j to NONBASIC_FIXED. The variable must not be
-- in the basis.
function Basis:FixNonbasicVariable(j)
    if self:StatusOf(j) == NONBASIC_FIXED then return end
    self.map2basis_[j] = -2
end

-- Switches status of variable j to BASIC_FREE. The variable must be in the
-- basis.
function Basis:FreeBasicVariable(j)
    local m = self.model_:rows()
    if self:StatusOf(j) == BASIC_FREE then return end
    self.map2basis_[j] = self.map2basis_[j] + m
end

-- Switches status from NONBASIC_FIXED to NONBASIC for all variables.
function Basis:UnfixVariables()
    local m = self.model_:rows()
    local n = self.model_:cols()
    local map2basis_ = self.map2basis_
    for j = 0, n + m - 1 do
        if map2basis_[j] == -2 then map2basis_[j] = -1 end
    end
end

-- Switches status from BASIC_FREE to BASIC for all variables.
function Basis:UnfreeVariables()
    local m = self.model_:rows()
    local n = self.model_:cols()
    local map2basis_ = self.map2basis_
    for j = 0, n + m - 1 do
        if map2basis_[j] >= m then map2basis_[j] = map2basis_[j] - m end
    end
end

-- Sets the basis to the slack basis.
function Basis:SetToSlackBasis()
    local m = self.model_:rows()
    local n = self.model_:cols()
    local basis_, map2basis_ = self.basis_, self.map2basis_
    for i = 0, m - 1 do basis_[i] = n + i end
    for j = 0, n - 1 do map2basis_[j] = -1 end
    for i = 0, m - 1 do map2basis_[n + i] = i end
    local allow_timeout = false
    self:Factorize(allow_timeout)
    -- factorization of slack basis cannot fail other than out of memory
end

-- Factorizes the current basis matrix from scratch. If nonsingular, a
-- stability check is performed afterwards and the factorization is repeated
-- with a tighter pivot tolerance if the LU factors were unstable.
-- Returns: IPX_ERROR_basis_singular if the factorization was singular and
--          slack columns have been inserted into the basis.
--          0 otherwise.
function Basis:Factorize(allow_timeout)
    if allow_timeout == nil then allow_timeout = true end
    -- Factorize the basis, where allow_timeout is false for a slack
    -- basis
    local control_, lu_ = self.control_, self.lu_
    local m = self.model_:rows()
    local AI = self.model_:AI()
    local timer = Ipx.Timer.new()

    -- Build column pointers for passing to LU factorization.
    local begin, end_ = vecNew(m, 0), vecNew(m, 0)
    local AIp = AI.colptr_
    local basis_ = self.basis_
    for i = 0, m - 1 do
        begin[i] = AIp[basis_[i]]
        end_[i] = AIp[basis_[i] + 1]
    end
    control_:hIntervalLog() -- (Start factorization: nonzeros in basis)

    local err = 0 -- return code
    while true do
        local highs_time_limit = control_:timeLimit()
        lu_:timeStart(luTime())
        local basiclu_time_limit = INFINITY
        if allow_timeout and highs_time_limit < INFINITY then
            basiclu_time_limit = highs_time_limit - control_:Elapsed()
            if basiclu_time_limit <= 0 then return H.IPX_ERROR_time_interrupt end
        end
        lu_:timeLimit(basiclu_time_limit)
        local flag = lu_:Factorize(begin, end_, AI:rowidx(), AI:values(), false)
        if flag == H.IPX_ERROR_time_interrupt then return flag end
        self.num_factorizations_ = self.num_factorizations_ + 1
        vecPush(self.fill_factors_, lu_:fill_factor())
        local unstable = flag == 1 or flag == 3
        if flag >= 2 then
            self:AdaptToSingularFactorization()
            err = H.IPX_ERROR_basis_singular
            break
        end
        -- The factorization was numerically unstable and the pivot
        -- tolerance could be tightened. Repeat.
        if not (unstable and self:TightenLuPivotTol()) then
            -- (if unstable: debug output, the instability is ignored)
            break
        end
    end
    self.time_factorize_ = self.time_factorize_ + timer:Elapsed()
    self.factorization_is_fresh_ = true
    control_:hIntervalLog() -- (Finish factorization: fill factor)
    return err
end

-- Returns true if the LU factorization has not been updated.
function Basis:FactorizationIsFresh() return self.factorization_is_fresh_ end

-- Extracts L, U and permutations such that
--
--   B[rowperm,colperm] = (L+I)*U,
--
-- where B is the current basis matrix, L is strictly lower triangular and
-- U is upper triangular. All arguments can be NULL.
function Basis:GetLuFactors(L, U, rowperm, colperm)
    self.lu_:GetFactors(L, U, rowperm, colperm, nil)
end

-- Solves linear system with dense right-hand side.
-- @rhs and @lhs may refer to the same object.
function Basis:SolveDense(rhs, lhs, trans) self.lu_:SolveDense(rhs, lhs, trans) end

-- Copies column j of AI into bi_ and bx_ (the pointers AI.rowidx() + begin
-- and AI.values() + begin of the original).
function Basis:ColumnForFtran(j)
    local AI = self.model_:AI()
    local begin = AI.colptr_[j]
    local end_ = AI.colptr_[j + 1]
    local nz = end_ - begin
    local bi, bx = self.bi_, self.bx_
    local Ai, Ax = AI.rowidx_, AI.values_
    for k = 0, nz - 1 do
        bi[k] = Ai[begin + k]
        bx[k] = Ax[begin + k]
    end
    bi.n, bx.n = nz, nz
    return nz, bi, bx
end

-- Solves linear system in preparation for update.
-- @j:   column index defining the linear system to be solved.
--       If j is basic then BTRAN is computed. RHS is the unit vector
--       corresponding to position of j in the basis.
--       If j is nonbasic then FTRAN is computed. RHS is AI[:,j].
-- @lhs: returns the solution to the linear system if given.
function Basis:SolveForUpdate(j, lhs)
    local p = self:PositionOf(j)
    local timer = Ipx.Timer.new()
    if lhs == nil then
        if p < 0 then
            local nz, bi, bx = self:ColumnForFtran(j)
            self.lu_:FtranForUpdate(nz, bi, bx)
            self.time_ftran_ = self.time_ftran_ + timer:Elapsed()
        else
            self.lu_:BtranForUpdate(p)
            self.time_btran_ = self.time_btran_ + timer:Elapsed()
        end
        return
    end
    local dim = self.model_:rows()
    if p < 0 then -- ftran
        local nz, bi, bx = self:ColumnForFtran(j)
        self.lu_:FtranForUpdate(nz, bi, bx, lhs)
        self.num_ftran_ = self.num_ftran_ + 1
        local density = (1.0 * lhs:nnz()) / dim
        self.sum_ftran_density_ = self.sum_ftran_density_ + density
        if lhs:sparse() then self.num_ftran_sparse_ = self.num_ftran_sparse_ + 1 end
        self.time_ftran_ = self.time_ftran_ + timer:Elapsed()
    else -- btran
        self.lu_:BtranForUpdate(p, lhs)
        self.num_btran_ = self.num_btran_ + 1
        local density = (1.0 * lhs:nnz()) / dim
        self.sum_btran_density_ = self.sum_btran_density_ + density
        if lhs:sparse() then self.num_btran_sparse_ = self.num_btran_sparse_ + 1 end
        self.time_btran_ = self.time_btran_ + timer:Elapsed()
    end
end

-- Computes a row of the (simplex) tableau matrix and performs BTRAN in
-- preparation for an update.
-- @jb:    basic variable. When jb is at position p in the basis, then row p
--         of the tableau matrix is computed.
-- @btran: BTRAN solution
-- @row:   returns the tableau row. Basic variables have value zero.
-- @ignore_fixed: If true, then the tableau row entry of variables with
--                status NONBASIC_FIXED is set to zero.
-- The method chooses between a sparse-vector*sparse-matrix and a
-- dense-vector*sparse-matrix operation. Accordingly the pattern of row is
-- or is not set up.
function Basis:TableauRow(jb, btran, row, ignore_fixed)
    ignore_fixed = ignore_fixed or false
    local m = self.model_:rows()
    local n = self.model_:cols()
    local map2basis_ = self.map2basis_
    self:SolveForUpdate(jb, btran)
    local btran_x = btran.elements_
    local row_x = row.elements_

    -- Estimate if tableau row is sparse.
    local is_sparse = btran:sparse()
    if is_sparse then
        local AIt = self.model_:AIt()
        local ATp = AIt.colptr_
        local bi = btran:pattern()
        local nz = 0
        for k = 0, btran:nnz() - 1 do
            local i = bi[k]
            nz = nz + ATp[i + 1] - ATp[i]
        end
        nz = math.floor(nz / 2) -- guess for overlap
        if nz > Ipx.kHypersparseThreshold * n then is_sparse = false end
    end

    if is_sparse then
        -- sparse vector * sparse matrix: accesses A rowwise
        local AIt = self.model_:AIt()
        local ATp = AIt.colptr_
        local Ati = AIt:rowidx()
        local Atx = AIt:values()
        local bi = btran:pattern()
        row:set_to_zero()
        local row_pattern = row:pattern()
        local nz = 0
        for k = 0, btran:nnz() - 1 do
            local i = bi[k]
            local temp = btran_x[i]
            local begin = ATp[i]
            local end_ = ATp[i + 1]
            for p = begin, end_ - 1 do
                local j = Ati[p]
                if map2basis_[j] == -1 or (map2basis_[j] == -2 and not ignore_fixed) then
                    map2basis_[j] = map2basis_[j] - 2 -- mark column
                    row_pattern[nz] = j
                    nz = nz + 1
                end
                if map2basis_[j] < -2 then -- marked column
                    row_x[j] = row_x[j] + temp * Atx[p]
                end
            end
        end
        for k = 0, nz - 1 do -- reset marked
            local j = row_pattern[k]
            map2basis_[j] = map2basis_[j] + 2
        end
        row:set_nnz(nz)
    else
        -- dense vector * sparse matrix: accesses A columnwise
        local AI = self.model_:AI()
        local AIp = AI.colptr_
        local Ai = AI:rowidx()
        local Ax = AI:values()
        for j = 0, n + m - 1 do
            local result = 0.0
            if map2basis_[j] == -1 or (map2basis_[j] == -2 and not ignore_fixed) then
                local begin = AIp[j]
                local end_ = AIp[j + 1]
                for p = begin, end_ - 1 do result = result + Ax[p] * btran_x[Ai[p]] end
            end
            row_x[j] = result
        end
        row:InvalidatePattern()
    end
end

-- Exchanges basic variable jb with nonbasic variable jn if the update to
-- the factorization is stable. In detail, the following steps are done:
--
-- (1)  Updates the LU factorization.
-- (2a) If the LU update was stable, updates the basis.
-- (2b) If the LU update was unstable, keeps the basis unchanged and
--      refactorizes, possibly after tightening the LU pivot tolerance.
--
-- Returns the error code and exchanged (true if the basis exchange was performed).
function Basis:ExchangeIfStable(jb, jn, tableau_entry, sys)
    if sys > 0 then self:SolveForUpdate(jn) end -- forward system needs to be solved
    if sys < 0 then self:SolveForUpdate(jb) end -- transposed system needs to be solved

    -- Update factorization.
    local exchanged = false
    local timer = Ipx.Timer.new()
    local err = self.lu_:Update(tableau_entry)
    self.time_update_ = self.time_update_ + timer:Elapsed()
    if err ~= 0 then
        if self:FactorizationIsFresh() and not self:TightenLuPivotTol() then
            return H.IPX_ERROR_basis_too_ill_conditioned, exchanged
        end
        -- (debug output: stability check forced refactorization)
        return self:Factorize(), exchanged -- refactorizes the old basis
    end

    -- Update basis.
    local ib = self:PositionOf(jb)
    self.basis_[ib] = jn
    self.map2basis_[jn] = ib -- status now BASIC
    self.map2basis_[jb] = -1 -- status now NONBASIC
    self.num_updates_ = self.num_updates_ + 1
    self.factorization_is_fresh_ = false
    exchanged = true

    if self.lu_:NeedFreshFactorization() then return self:Factorize(), exchanged end
    return 0, exchanged
end

-- Computes x[basic], y and z[nonbasic] such that Ax=b and A'y+z=c.
-- @x vector of size n+m. On entry the nonbasic components of x must be set.
-- @y vector of size m, undefined on entry.
-- @z vector of size n+m. On entry the basic components of z must be set.
-- On return the remaining components have been computed.
function Basis:ComputeBasicSolution(x, y, z)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local b = self.model_:b()
    local c = self.model_:c()
    local AI = self.model_:AI()
    local basis_ = self.basis_

    -- Compute x[basic] so that Ax=b. Use y as workspace.
    for i = 0, b.n - 1 do y[i] = b[i] end
    y.n = b.n
    for j = 0, n + m - 1 do
        if self:IsNonbasic(j) then Ipx.ScatterColumn(AI, j, -x[j], y) end
    end
    self:SolveDense(y, y, "N")
    for p = 0, m - 1 do x[basis_[p]] = y[p] end

    -- Compute y and z[nonbasic] so that AI'y+z=c.
    for p = 0, m - 1 do y[p] = c[basis_[p]] - z[basis_[p]] end
    self:SolveDense(y, y, "T")
    for j = 0, n + m - 1 do
        if self:IsNonbasic(j) then z[j] = c[j] - Ipx.DotColumn(AI, j, y) end
    end
end

-- Constructs a (nonsingular) basis. Given a nonnegative weight for each
-- column of AI, columns with larger weight are preferably chosen as basic
-- columns. Columns with infinite weight will always become basic unless the
-- basis matrix would become singular. Columns with zero weight will always
-- become nonbasic unless (for a slack column) they are required to form a
-- nonsingular basis.
--
-- If parameter crash_basis is nonzero, a crash procedure is used.
-- Otherwise the method starts with the slack basis and pivots columns with
-- zero or infinite weight out of or into the basis one at a time.
--
-- @colweights: vector of length n+m with nonnegative entries
function Basis:ConstructBasisFromWeights(colscale, info)
    info.errflag = 0
    info.dependent_rows = 0
    info.dependent_cols = 0

    if self.control_:crash_basis() ~= 0 then
        local interrupt = false
        interrupt = self:CrashBasis(colscale, interrupt)
        if interrupt then
            info.errflag = H.IPX_ERROR_time_interrupt
            return
        end
        -- (debug output: Minimum singular value of crash basis, MinSingularValue())
        interrupt = self:Repair(info, interrupt)
        if interrupt then
            info.errflag = H.IPX_ERROR_time_interrupt
            return
        end
        if info.basis_repairs < 0 then
            self.control_:hLog() -- (discarding crash basis)
            self:SetToSlackBasis()
        elseif info.basis_repairs > 0 then
            -- (debug output: Minimum singular value of repaired crash basis)
        end
    else
        self:SetToSlackBasis()
    end
    self:PivotFreeVariablesIntoBasis(colscale, info)
    if info.errflag ~= 0 then return end
    self:PivotFixedVariablesOutOfBasis(colscale, info)
    if info.errflag ~= 0 then return end
end

-- Estimates the smallest singular value of the basis matrix.
function Basis:MinSingularValue()
    local m = self.model_:rows()
    local v = vecNew(m, 0.0)

    -- Computes maximum eigenvalue of inverse(B*B').
    local lambda = Ipx.PowerMethod(function(x, fx)
        self:SolveDense(x, fx, "N")
        self:SolveDense(fx, fx, "T")
    end, v)
    return sqrt(1.0 / lambda)
end

-- Computes the # structural nonzero entries per row and column of
-- inverse(B).
-- @rowcounts, @colcounts: either NULL or size m array
function Basis:SymbolicInvert(rowcounts, colcounts)
    Ipx.SymbolicInvert(self.model_, self.basis_, rowcounts, colcounts)
end

-- Computes the structural density of inverse(B).
function Basis:DensityInverse()
    local m = self.model_:rows()
    local rowcounts = vecNew(m, 0)
    self:SymbolicInvert(rowcounts, nil)
    -- Accumulating rowcounts would result in overflow for large LPs.
    local density = 0.0
    for i = 0, m - 1 do density = density + 1.0 * rowcounts[i] / m end
    return density / m
end

-- Returns the associated Model.
function Basis:model() return self.model_ end

-- Returns statistics.
function Basis:factorizations() return self.num_factorizations_ end -- # LU factorizations
function Basis:updates_total() return self.num_updates_ end -- total # basis updates
function Basis:frac_ftran_sparse() return 1.0 * self.num_ftran_sparse_ / self.num_ftran_ end
function Basis:frac_btran_sparse() return 1.0 * self.num_btran_sparse_ / self.num_btran_ end
function Basis:time_factorize() return self.time_factorize_ end
function Basis:time_ftran() return self.time_ftran_ end
function Basis:time_btran() return self.time_btran_ end
function Basis:time_update() return self.time_update_ end

-- geom. mean of LU fill factors
function Basis:mean_fill()
    local fill_factors_ = self.fill_factors_
    if fill_factors_.n == 0 then return 0.0 end
    local mean = 1.0
    local num_factors = fill_factors_.n
    for k = 0, num_factors - 1 do mean = mean * pow(fill_factors_[k], 1.0 / num_factors) end
    return mean
end

-- max LU fill factor
function Basis:max_fill()
    local fill_factors_ = self.fill_factors_
    if fill_factors_.n == 0 then return 0.0 end
    local fmax = fill_factors_[0]
    for k = 1, fill_factors_.n - 1 do
        if fmax < fill_factors_[k] then fmax = fill_factors_[k] end
    end
    return fmax
end

-- (prints the basis data in HiGHS: no output in the port)
function Basis:reportBasisData() end

-- Adjusts basis_ and map2basis_ after a singular factorization. Must be
-- called exactly once after the factorization. Returns the # slack
-- variables inserted into the basis (0 if the factorization was
-- nonsingular).
function Basis:AdaptToSingularFactorization()
    local m = self.model_:rows()
    local n = self.model_:cols()
    local rowperm, colperm, dependent_cols = vecNew(m, 0), vecNew(m, 0), vec()
    local basis_, map2basis_ = self.basis_, self.map2basis_

    self.lu_:GetFactors(nil, nil, rowperm, colperm, dependent_cols)
    for t = 0, dependent_cols.n - 1 do
        local k = dependent_cols[t]
        -- Column p of the basis matrix was replaced by the i-th unit
        -- column. Insert the corresponding slack variable jn into
        -- position p of the basis.
        local p = colperm[k]
        local i = rowperm[k]
        local jb = basis_[p]
        local jn = n + i
        basis_[p] = jn
        map2basis_[jn] = p -- now BASIC at position p
        if jb >= 0 then map2basis_[jb] = -1 end -- now NONBASIC
    end
    return dependent_cols.n
end

-- If possible, tightens the pivot tolerance for subsequent LU
-- factorizations. Returns true if the tolerance was tightened.
function Basis:TightenLuPivotTol()
    local lu_ = self.lu_
    local tol = lu_:pivottol()
    if tol <= 0.05 then
        lu_:pivottol(0.1)
    elseif tol <= 0.25 then
        lu_:pivottol(0.3)
    elseif tol <= 0.5 then
        lu_:pivottol(0.9)
    else
        return false
    end
    self.control_:hLog() -- (LU pivot tolerance tightened)
    return true
end

-- "Crashes" a basis with preference for variables with larger weight.
-- On return the object has been initialized to a basis that is nonsingular
-- in exact arithmetic. The condition number of the basis matrix can be
-- unacceptably high, however.
function Basis:CrashBasis(colweights, interrupt)
    -- Make a guess for a basis. Then use LU factorization with a strict
    -- absolute pivot tolerance to remove dependent columns. This is not a
    -- rank revealing factorization, but it detects many dependencies in
    -- practice.
    local cols_guessed
    cols_guessed, interrupt = Ipx.GuessBasis(self.control_, self.model_, colweights, interrupt)
    if interrupt then return interrupt end

    -- Initialize the Basis object and factorize the (partial) basis. If
    -- basis_[p] is negative, the p-th column of the basis matrix is zero,
    -- and a slack column will be inserted by CrashFactorize().
    local basis_, map2basis_ = self.basis_, self.map2basis_
    for k = 0, basis_.n - 1 do basis_[k] = -1 end
    for k = 0, map2basis_.n - 1 do map2basis_[k] = -1 end
    for k = 0, cols_guessed.n - 1 do
        basis_[k] = cols_guessed[k]
        map2basis_[basis_[k]] = k
    end
    local num_dropped = 0
    num_dropped, interrupt = self:CrashFactorize(num_dropped, interrupt)
    if interrupt then return interrupt end
    -- (debug output: Number of columns dropped from guessed basis)
    return interrupt
end

-- Rook search for a large entry in inverse(B). If successful, returns p, i, x
-- where x is the entry at position (p,i) of inverse(B). Notice that p
-- corresponds to a column of B and i corresponds to a row of B. If overflow
-- occurs, returns -1, -1, INFINITY. See [1] for a discussion of the algorithm.
--
-- [1] N.J. Higham and S.D. Relton, "Estimating the Largest Elements of a
--     Matrix", MIMS EPrint 2015.116, University of Manchester (2015).
local function InverseSearch(basis, work)
    local m = work.n
    local inverse_max = 0.0

    for i = 0, m - 1 do work[i] = 1.0 / (i + 1) end

    while true do
        basis:SolveDense(work, work, "N")
        if not Ipx.AllFinite(work) then break end
        local pmax = Ipx.FindMaxAbs(work)
        for i = 0, m - 1 do work[i] = 0.0 end
        work[pmax] = 1.0
        basis:SolveDense(work, work, "T")
        if not Ipx.AllFinite(work) then break end
        local imax = Ipx.FindMaxAbs(work)
        local inverse_entry = work[imax]
        if abs(inverse_entry) <= 2.0 * inverse_max then return pmax, imax, inverse_entry end
        inverse_max = abs(inverse_entry)
        for i = 0, m - 1 do work[i] = 0.0 end
        work[imax] = 1.0
    end
    return -1, -1, INFINITY -- failure
end

-- Repairs singularities in the basis matrix by replacing basic columns by
-- slack columns. The status of slack variables that enter the basis becomes
-- BASIC and the status of variables that leave the basis becomes NONBASIC.
-- On return info->basis_repairs >= 0 if repaired successfully, < 0 if
-- failed.
function Basis:Repair(info, interrupt)
    local m = self.model_:rows()
    local n = self.model_:cols()
    local work = vecNew(m, 0.0)
    info.basis_repairs = 0

    while true do
        local pmax, imax, pivot = InverseSearch(self, work)
        if pmax < 0 or imax < 0 or not isfinite(pivot) then
            info.basis_repairs = -1
            break
        end
        if abs(pivot) < Basis.kBasisRepairThreshold then break end
        local jb = self.basis_[pmax]
        local jn = n + imax
        if not self:IsNonbasic(jn) then
            info.basis_repairs = -2
            break
        end
        if info.basis_repairs >= Basis.kMaxBasisRepair then
            info.basis_repairs = -3
            break
        end
        self:SolveForUpdate(jb)
        self:SolveForUpdate(jn)
        local _
        _, interrupt = self:CrashExchange(jb, jn, pivot, 0, nil, interrupt)
        if interrupt then return interrupt end

        info.basis_repairs = info.basis_repairs + 1
        -- (debug output: basis repair)
    end
    return interrupt
end

-- Factorizes the basis matrix using a strict absolute pivot tolerance (if
-- supported by the LU implementation). Does not perform the stability check
-- that Factorize() does.
-- @num_dropped: if not NULL, returns the # columns that were dropped from
--               the basis matrix and replaced by unit columns.
function Basis:CrashFactorize(num_dropped, interrupt)
    local control_, lu_ = self.control_, self.lu_
    local m = self.model_:rows()
    local AI = self.model_:AI()
    local AIp = AI.colptr_
    local basis_ = self.basis_
    local timer = Ipx.Timer.new()

    -- Build column pointers for passing to LU factorization. A negative index
    -- in basis_ means an empty slot. This option is kept for use by the crash
    -- procedure, if an incomplete basis was constructed. The zero column in the
    -- basis matrix causes a singularity in the LU factorization, so that the
    -- empty slot will be replaced by a slack variable below.
    local begin, end_ = vecNew(m, 0), vecNew(m, 0)
    for i = 0, m - 1 do
        if basis_[i] >= 0 then
            begin[i] = AIp[basis_[i]]
            end_[i] = AIp[basis_[i] + 1]
        else
            begin[i] = 0
            end_[i] = 0
        end
    end
    local highs_time_limit = control_:timeLimit()
    lu_:timeStart(luTime())
    local basiclu_time_limit = INFINITY
    if highs_time_limit < INFINITY then
        basiclu_time_limit = highs_time_limit - control_:Elapsed()
        if basiclu_time_limit <= 0 then
            interrupt = true
            return num_dropped, interrupt
        end
    end
    lu_:timeLimit(basiclu_time_limit)
    local flag = lu_:Factorize(begin, end_, AI:rowidx(), AI:values(), true)
    if flag == H.IPX_ERROR_time_interrupt then
        interrupt = true
        return num_dropped, interrupt
    end
    self.num_factorizations_ = self.num_factorizations_ + 1
    vecPush(self.fill_factors_, lu_:fill_factor())
    local ndropped = 0
    if flag >= 2 then ndropped = self:AdaptToSingularFactorization() end
    if num_dropped then num_dropped = ndropped end

    self.time_factorize_ = self.time_factorize_ + timer:Elapsed()
    self.factorization_is_fresh_ = true
    return num_dropped, interrupt
end

-- Similar to ExchangeIfStable() but is guaranteed to exchange jb and jn.
-- If refactorization is required (either for speed or because the LU
-- update was unstable) calls CrashFactorize() on the new basis.
-- @num_dropped: is passed to CrashFactorize() if called; otherwise is set
--               to 0 if not NULL.
function Basis:CrashExchange(jb, jn, tableau_entry, sys, num_dropped, interrupt)
    if sys > 0 then self:SolveForUpdate(jn) end -- forward system needs to be solved
    if sys < 0 then self:SolveForUpdate(jb) end -- transposed system needs to be solved

    -- Update basis.
    local ib = self:PositionOf(jb)
    self.basis_[ib] = jn
    self.map2basis_[jn] = ib -- status now BASIC
    self.map2basis_[jb] = -1 -- status now NONBASIC
    self.num_updates_ = self.num_updates_ + 1
    self.factorization_is_fresh_ = false

    -- Update factorization.
    if num_dropped then num_dropped = 0 end
    local timer = Ipx.Timer.new()
    local err = self.lu_:Update(tableau_entry)
    self.time_update_ = self.time_update_ + timer:Elapsed()
    if err ~= 0 or self.lu_:NeedFreshFactorization() then
        -- (debug output: refactorization required in CrashExchange())
        num_dropped, interrupt = self:CrashFactorize(num_dropped, interrupt)
        if interrupt then return num_dropped, interrupt end
    end
    return num_dropped, interrupt
end

-- Pivots free variables into the basis if they can replace a nonfree
-- basic variable. A variable is "free" if its weight is infinite. If a free
-- variable cannot be pivoted into the basis, then its column is linearly
-- dependent on columns of free basic variables. info->dependent_cols
-- reports the # such variables.
function Basis:PivotFreeVariablesIntoBasis(colweights, info)
    local control_ = self.control_
    local m = self.model_:rows()
    local n = self.model_:cols()
    local basis_, map2basis_ = self.basis_, self.map2basis_
    local ftran = Ipx.IndexedVector.new(m)
    local dependency_tol = max(0.0, control_:dependency_tol())
    info.errflag = 0
    info.dependent_cols = 0
    local stability_pivots = 0

    -- Maintain stack of free nonbasic variables.
    local remaining = vec()
    for j = 0, n + m - 1 do
        if isinf(colweights[j]) and map2basis_[j] < 0 then vecPush(remaining, j) end
    end
    -- (debug output: Number of free variables nonbasic)

    control_:ResetPrintInterval()
    while remaining.n > 0 do
        local jn = remaining[remaining.n - 1]
        info.errflag = control_:InterruptCheck()
        if info.errflag ~= 0 then return end

        self:SolveForUpdate(jn, ftran)
        local pmax = -1
        local pmax_nonfree = -1
        local fmax = 0.0
        local fmax_nonfree = 0.0
        Ipx.for_each_nonzero(ftran, function(p, f)
            f = abs(f)
            if f > fmax then
                fmax = f
                pmax = p
            end
            if not isinf(colweights[basis_[p]]) then
                if f > fmax_nonfree then
                    fmax_nonfree = f
                    pmax_nonfree = p
                end
            end
        end)

        local retry = false
        if fmax > 4.0 and fmax_nonfree < 1.0 then
            local jb = basis_[pmax]
            local exchanged
            info.errflag, exchanged = self:ExchangeIfStable(jb, jn, ftran.elements_[pmax], -1)
            if info.errflag ~= 0 then return end
            if not exchanged then
                retry = true -- factorization was unstable, try again
            else
                vecPop(remaining)
                vecPush(remaining, jb)
                info.updates_start = info.updates_start + 1
                stability_pivots = stability_pivots + 1
            end
        else
            if fmax_nonfree <= dependency_tol then
                -- jn cannot be pivoted into the basis. If we do not have an
                -- unbounded primal ray yet, then test if column jn yields one.
                -- Compute the change in the primal objective that is caused by
                -- a unit increase of x[jn] with corresponding adjustment of
                -- free basic variables.
                if info.cols_inconsistent == 0 or info.cols_inconsistent == false then
                    local c = self.model_:c()
                    local delta_obj = c[jn]
                    Ipx.for_each_nonzero(ftran, function(p, f)
                        local j = basis_[p]
                        if isinf(colweights[j]) then delta_obj = delta_obj - c[j] * f end
                    end)
                    if abs(delta_obj) > dependency_tol then
                        -- (debug output: Unbounded primal ray with objective change)
                        info.cols_inconsistent = 1
                    end
                end
                info.dependent_cols = info.dependent_cols + 1
                vecPop(remaining)
            else
                local jb = basis_[pmax_nonfree]
                local exchanged
                info.errflag, exchanged = self:ExchangeIfStable(jb, jn, ftran.elements_[pmax_nonfree], -1)
                if info.errflag ~= 0 then return end
                if not exchanged then
                    retry = true -- factorization was unstable, try again
                else
                    vecPop(remaining)
                    info.updates_start = info.updates_start + 1
                end
            end
        end
        if not retry then
            control_:hIntervalLog() -- (free variables remaining)
        end
    end
    -- (debug output: Number of free variables swapped for stability)
end

-- Pivots fixed variables out of the basis if they can be replaced by a
-- nonfixed variable. A variable is "fixed" if its weight is zero. If a
-- fixed variable cannot be pivoted out of the basis, then
-- the rows of AI without that variable are linearly dependent.
-- info->dependent_rows reports the # such variables.
function Basis:PivotFixedVariablesOutOfBasis(colweights, info)
    local control_ = self.control_
    local m = self.model_:rows()
    local n = self.model_:cols()
    local AI = self.model_:AI()
    local lb = self.model_:lb()
    local ub = self.model_:ub()
    local map2basis_ = self.map2basis_
    local btran, row = Ipx.IndexedVector.new(m), Ipx.IndexedVector.new(n + m)
    local dependency_tol = max(0.0, control_:dependency_tol())
    info.errflag = 0
    info.dependent_rows = 0
    local stability_pivots = 0

    -- Build model right-hand side after subtracting fixed columns.
    -- Needed for dual unboundedness test.
    local b_minus_fixed_columns = vecCopy(self.model_:b())
    for j = 0, n + m - 1 do
        if lb[j] == ub[j] and lb[j] ~= 0.0 then Ipx.ScatterColumn(AI, j, -lb[j], b_minus_fixed_columns) end
    end

    -- Maintain stack of fixed basic variables.
    -- (Structural variables with zero weight must not be in the crash basis: an assert.)
    local remaining = vec()
    for j = n, n + m - 1 do
        if colweights[j] == 0.0 and map2basis_[j] >= 0 then vecPush(remaining, j) end
    end
    -- (debug output: Number of fixed variables basic)

    control_:ResetPrintInterval()
    while remaining.n > 0 do
        local jb = remaining[remaining.n - 1]
        info.errflag = control_:InterruptCheck()
        if info.errflag ~= 0 then return end

        self:TableauRow(jb, btran, row)
        local row_x = row.elements_
        local jmax = -1
        local jmax_nonfixed = -1
        local rmax = 0.0
        local rmax_nonfixed = 0.0
        Ipx.for_each_nonzero(row, function(j, r)
            -- Ignore structural variables with zero weight.
            if j >= n or colweights[j] ~= 0.0 then
                r = abs(r)
                if r > rmax then
                    rmax = r
                    jmax = j
                end
                if colweights[j] ~= 0.0 then
                    if r > rmax_nonfixed then
                        rmax_nonfixed = r
                        jmax_nonfixed = j
                    end
                end
            end
        end)

        local retry = false
        if rmax > 4.0 and rmax_nonfixed < 1.0 then
            local exchanged
            info.errflag, exchanged = self:ExchangeIfStable(jb, jmax, row_x[jmax], 1)
            if info.errflag ~= 0 then return end
            if not exchanged then
                retry = true -- factorization was unstable, try again
            else
                vecPop(remaining)
                vecPush(remaining, jmax)
                info.updates_start = info.updates_start + 1
                stability_pivots = stability_pivots + 1
            end
        else
            if rmax_nonfixed <= dependency_tol then
                -- jb cannot be pivoted out of the basis. If we do not have an
                -- unbounded dual ray yet, then test if row jb-n yields one.
                -- Compute the change in the dual objective that is caused by a
                -- unit increase of y[jb-n] with corresponding adjustment of the
                -- remaining y[i].
                if info.rows_inconsistent == 0 or info.rows_inconsistent == false then
                    -- Fix for #280 replaces this line by next
                    -- double delta_obj = Dot(btran, model_.b());
                    local delta_obj = Ipx.Dot(btran, b_minus_fixed_columns)
                    if abs(delta_obj) > dependency_tol then
                        -- (debug output: Unbounded dual ray with objective change)
                        info.rows_inconsistent = 1
                    end
                end
                info.dependent_rows = info.dependent_rows + 1
                vecPop(remaining)
            else
                -- jb can be exchanged by a non-fixed variable.
                -- Among all numerically stable pivots, choose the one that
                -- maximizes volume of the basis matrix.
                local jmax_scaled = -1
                local rmax_scaled = 0.0
                Ipx.for_each_nonzero(row, function(j, r)
                    r = abs(r)
                    local rscaled = r * colweights[j]
                    if r >= 0.1 * rmax_nonfixed and rscaled > rmax_scaled then
                        rmax_scaled = rscaled
                        jmax_scaled = j
                    end
                end)
                local exchanged
                local pivot = row_x[jmax_scaled]
                info.errflag, exchanged = self:ExchangeIfStable(jb, jmax_scaled, pivot, 1)
                if info.errflag ~= 0 then return end
                if not exchanged then
                    retry = true -- factorization was unstable, try again
                else
                    vecPop(remaining)
                    info.updates_start = info.updates_start + 1
                end
            end
        end
        if not retry then
            control_:hIntervalLog() -- (fixed variables remaining)
        end
    end
    -- (debug output: Number of fixed variables swapped for stability)
end

-- Returns x[basis] (in Matlab notation).
function Ipx.CopyBasic(x, basis)
    local m = basis:model():rows()
    local xbasic = vecNew(m, 0.0)
    for p = 0, m - 1 do xbasic[p] = x[basis.basis_[p]] end
    return xbasic
end
