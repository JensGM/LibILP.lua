-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: scaffolding for BASICLU (src/ipm/basiclu/), the sparse LU factorisation and
-- update that IPX uses. HiGHS's tests reach BASICLU only through IPX (TestIpx.lua, and the LP
-- cases run with solver=ipm); until those run and pass, these checks stand in for them. This
-- file goes when TestIpx.lua passes.
--
-- On random sparse square matrices (several sizes and densities, with singleton rows and
-- columns, with a dense bump, structurally and numerically singular) the factorisation is
-- checked against dense Gaussian elimination done here:
--
--   * dense and sparse solves, forward and transposed (residual relative to the right-hand side);
--   * rank and dependent columns of singular matrices (BASICLU replaces each dependent column
--     by a unit column; the matrix so changed must be nonsingular and is what is factorised);
--   * get_factors: P*B*Q = L*U to rounding;
--   * chains of column replacements (solve_for_update, update) with solves after each, and
--     against a fresh factorisation of the updated matrix;
--   * the status codes for bad arguments;
--   * the reallocation requests (BASICLU_REALLOCATE), honoured by the caller and through
--     basiclu_object.
--
-- Both interfaces are driven: the plain one (istore, xstore, Li, Lx, Ui, Ux, Wi, Wx) as
-- ipx::BasicLu calls it, and basiclu_object as ipx::BasicLuKernel calls it. Random numbers come
-- from H.HighsRandom, so runs repeat. Set BASICLU_REPORT to print the largest residuals.
local H = dofile("tests/load.lua")()

local FILES = {
    "ipm/basiclu/basiclu", "ipm/basiclu/lu_def", "ipm/basiclu/lu_list", "ipm/basiclu/lu_file",
    "ipm/basiclu/lu_internal", "ipm/basiclu/lu_initialize", "ipm/basiclu/lu_dfs",
    "ipm/basiclu/lu_solve_symbolic", "ipm/basiclu/lu_solve_triangular", "ipm/basiclu/lu_garbage_perm",
    "ipm/basiclu/lu_singletons", "ipm/basiclu/lu_setup_bump", "ipm/basiclu/lu_markowitz",
    "ipm/basiclu/lu_pivot", "ipm/basiclu/lu_factorize_bump", "ipm/basiclu/lu_build_factors",
    "ipm/basiclu/lu_condest", "ipm/basiclu/lu_matrix_norm", "ipm/basiclu/lu_residual_test",
    "ipm/basiclu/lu_solve_dense", "ipm/basiclu/lu_solve_sparse", "ipm/basiclu/lu_solve_for_update",
    "ipm/basiclu/lu_update", "ipm/basiclu/basiclu_initialize", "ipm/basiclu/basiclu_factorize",
    "ipm/basiclu/basiclu_get_factors", "ipm/basiclu/basiclu_solve_dense",
    "ipm/basiclu/basiclu_solve_sparse", "ipm/basiclu/basiclu_solve_for_update",
    "ipm/basiclu/basiclu_update", "ipm/basiclu/basiclu_object",
}
local loaded, loadProblem = pcall(dofile("tests/load.lua"), unpack(FILES))

local vec, vecNew, vecResize = H.vec, H.vecNew, H.vecResize
local abs, max, min, floor = math.abs, math.max, math.min, math.floor

local B -- H.basiclu, once loaded
local function need()
    REQUIRE(loaded, "BASICLU does not load: " .. tostring(loadProblem))
    B = H.basiclu
    REQUIRE(B ~= nil, "H.basiclu is not set")
end

-- ---------------------------------------------------------------------------------------------
-- Support: residual bookkeeping, random matrices, dense linear algebra
-- ---------------------------------------------------------------------------------------------

local worst, worstOrder = {}, {}
local function note(kind, value)
    if worst[kind] == nil then
        worst[kind] = 0
        worstOrder[#worstOrder + 1] = kind
    end
    if value > worst[kind] then worst[kind] = value end
end

local TOL_RESIDUAL = 1e-12 -- residual relative to |B| |x| + |b| (IPX's kLuStabilityThreshold)
local TOL_RESIDUAL_UPDATED = 1e-10 -- the same after Forrest-Tomlin updates, whose error grows
local TOL_FACTORS = 1e-12  -- |L*U - P*B*Q| relative to |L| |U|
local TOL_AGREE = 1e-8     -- two solutions of the same system, relative to their size

-- A dense m x m matrix by columns: D[j][i], zero-based, every entry set.
local function denseZero(m)
    local D = {}
    for j = 0, m - 1 do
        local col = {}
        for i = 0, m - 1 do col[i] = 0 end
        D[j] = col
    end
    return D
end

local function denseCopy(D, m)
    local C = {}
    for j = 0, m - 1 do
        local col = {}
        for i = 0, m - 1 do col[i] = D[j][i] end
        C[j] = col
    end
    return C
end

local function randomValue(rng) -- magnitude in [0.1, 1], either sign
    local x = 0.1 + 0.9 * rng:fraction()
    if rng:bit() then return -x end
    return x
end

local function permutation(rng, m)
    local p = {}
    for i = 0, m - 1 do p[i] = i end
    rng:shuffle(p, m)
    return p
end

-- Random sparse matrix made nonsingular (almost surely) by a permuted diagonal of larger entries.
local function genRandom(rng, m, density)
    local D = denseZero(m)
    for j = 0, m - 1 do
        for i = 0, m - 1 do
            if rng:fraction() < density then D[j][i] = randomValue(rng) end
        end
    end
    local p = permutation(rng, m)
    for j = 0, m - 1 do
        local x = 1 + rng:fraction()
        if rng:bit() then x = -x end
        D[j][p[j]] = x
    end
    return D
end

-- [ U_A  X   X ]   upper triangular A gives singleton columns, lower triangular C singleton rows,
-- [ 0   Bp   Y ]   Bp is the bump (dense or sparse); then rows and columns are permuted.
-- [ 0    0  L_C]
local function genStructured(rng, m, a, c, bumpDensity, offDensity)
    local b = m - a - c
    local T = denseZero(m)
    local function diag() local x = 1 + rng:fraction(); if rng:bit() then return -x end return x end
    for k = 0, a - 1 do -- U_A
        T[k][k] = diag()
        for i = 0, k - 1 do if rng:fraction() < offDensity then T[k][i] = randomValue(rng) end end
    end
    for j = a, m - 1 do -- X over the bump and C columns
        for i = 0, a - 1 do if rng:fraction() < offDensity then T[j][i] = randomValue(rng) end end
    end
    for j = a, a + b - 1 do -- the bump, with a diagonal so that it is nonsingular
        for i = a, a + b - 1 do if rng:fraction() < bumpDensity then T[j][i] = randomValue(rng) end end
        T[j][j] = diag()
    end
    for j = a + b, m - 1 do -- Y: bump rows in C columns, at least one entry per column
        local any = false
        for i = a, a + b - 1 do
            if rng:fraction() < offDensity then T[j][i] = randomValue(rng); any = true end
        end
        if not any and b > 0 then T[j][a + rng:integer(b)] = randomValue(rng) end
    end
    for k = a + b, m - 1 do -- L_C
        T[k][k] = diag()
        for i = k + 1, m - 1 do if rng:fraction() < offDensity then T[k][i] = randomValue(rng) end end
    end
    local p, q = permutation(rng, m), permutation(rng, m)
    local D = denseZero(m)
    for j = 0, m - 1 do
        for i = 0, m - 1 do D[q[j]][p[i]] = T[j][i] end
    end
    return D
end

-- Sparse column storage of D, with the entries of each column in random order and junk between
-- columns (Bend[j] < Bbegin[j + 1]): BASICLU must read only Bbegin[j] .. Bend[j] - 1.
local function toSparse(rng, D, m)
    local A = { begin = vecNew(m, 0), ["end"] = vecNew(m, 0), index = vec(), value = vec() }
    local put = 0
    for j = 0, m - 1 do
        local rows = {}
        for i = 0, m - 1 do if D[j][i] ~= 0 then rows[#rows + 1] = i end end
        for k = #rows, 2, -1 do
            local l = 1 + rng:integer(k)
            rows[k], rows[l] = rows[l], rows[k]
        end
        A.begin[j] = put
        for k = 1, #rows do
            A.index[put] = rows[k]; A.value[put] = D[j][rows[k]]; put = put + 1
        end
        A["end"][j] = put
        for _ = 1, rng:integer(3) do
            A.index[put] = -5; A.value[put] = 0 / 0; put = put + 1
        end
    end
    A.index.n, A.value.n = put, put
    return A
end

local function nnz(D, m)
    local count = 0
    for j = 0, m - 1 do for i = 0, m - 1 do if D[j][i] ~= 0 then count = count + 1 end end end
    return count
end

local function matvec(D, m, x, trans)
    local y = {}
    if trans then
        for j = 0, m - 1 do
            local s = 0
            for i = 0, m - 1 do s = s + D[j][i] * x[i] end
            y[j] = s
        end
    else
        for i = 0, m - 1 do y[i] = 0 end
        for j = 0, m - 1 do
            local xj = x[j]
            if xj ~= 0 then for i = 0, m - 1 do y[i] = y[i] + D[j][i] * xj end end
        end
    end
    return y
end

local function normInf(x, m)
    local s = 0
    for i = 0, m - 1 do s = max(s, abs(x[i])) end
    return s
end

local function matNormInf(D, m) -- max row sum
    local s = 0
    for i = 0, m - 1 do
        local r = 0
        for j = 0, m - 1 do r = r + abs(D[j][i]) end
        s = max(s, r)
    end
    return s
end

-- |D x - b| / (|D| |x| + |b|), or with D' for trans
local function residual(D, m, x, b, trans)
    local y = matvec(D, m, x, trans)
    local r = 0
    for i = 0, m - 1 do r = max(r, abs(y[i] - b[i])) end
    local normD
    if trans then
        normD = 0 -- the inf-norm of D' is the 1-norm of D
        for j = 0, m - 1 do
            local s = 0
            for i = 0, m - 1 do s = s + abs(D[j][i]) end
            normD = max(normD, s)
        end
    else
        normD = matNormInf(D, m)
    end
    return r / (normD * normInf(x, m) + normInf(b, m))
end

-- Dense solve by Gaussian elimination with partial pivoting: D x = b, or D' x = b.
local function denseSolve(D, m, b, trans)
    local A = {} -- row-major copy: A[i][j]
    for i = 0, m - 1 do
        local row = {}
        for j = 0, m - 1 do row[j] = trans and D[i][j] or D[j][i] end
        A[i] = row
    end
    local x = {}
    for i = 0, m - 1 do x[i] = b[i] end
    for k = 0, m - 1 do
        local p, best = k, abs(A[k][k])
        for i = k + 1, m - 1 do if abs(A[i][k]) > best then p, best = i, abs(A[i][k]) end end
        assert(best > 0, "dense solve: singular")
        A[k], A[p] = A[p], A[k]
        x[k], x[p] = x[p], x[k]
        local rowk = A[k]
        for i = k + 1, m - 1 do
            local rowi = A[i]
            local f = rowi[k] / rowk[k]
            if f ~= 0 then
                for j = k, m - 1 do rowi[j] = rowi[j] - f * rowk[j] end
                x[i] = x[i] - f * x[k]
            end
        end
    end
    for k = m - 1, 0, -1 do
        local s = x[k]
        for j = k + 1, m - 1 do s = s - A[k][j] * x[j] end
        x[k] = s / A[k][k]
    end
    return x
end

-- Rank of the columns cols[1..] of D, by elimination with complete pivoting.
local function denseRank(D, m, cols)
    local n = #cols
    local A = {}
    local scale = 0
    for c = 1, n do
        local col = {}
        for i = 0, m - 1 do col[i] = D[cols[c]][i]; scale = max(scale, abs(col[i])) end
        A[c] = col
    end
    if scale == 0 then return 0 end
    local rowUsed, rank = {}, 0
    local colUsed = {}
    while true do
        local bi, bc, best = -1, -1, 0
        for c = 1, n do
            if not colUsed[c] then
                for i = 0, m - 1 do
                    if not rowUsed[i] and abs(A[c][i]) > best then bi, bc, best = i, c, abs(A[c][i]) end
                end
            end
        end
        if best <= 1e-9 * scale then return rank end
        rank = rank + 1
        rowUsed[bi], colUsed[bc] = true, true
        local pc = A[bc]
        for c = 1, n do
            if not colUsed[c] then
                local f = A[c][bi] / pc[bi]
                if f ~= 0 then for i = 0, m - 1 do A[c][i] = A[c][i] - f * pc[i] end end
            end
        end
    end
end

local function allCols(m)
    local cols = {}
    for j = 0, m - 1 do cols[#cols + 1] = j end
    return cols
end

-- ---------------------------------------------------------------------------------------------
-- The two interfaces behind one set of calls
-- ---------------------------------------------------------------------------------------------

-- The plain interface, driven as ipx::BasicLu (ipm/ipx/basiclu_wrapper.cc) drives it: arrays of
-- length 1 to start with, grown on BASICLU_REALLOCATE by `factor` times what is asked for.
local Plain = {}
Plain.__index = Plain

function Plain.new(m, factor)
    local self = setmetatable({ m = m, factor = factor or 1.5, reallocs = 0 }, Plain)
    self.istore = vecNew(B.BASICLU_SIZE_ISTORE_1 + B.BASICLU_SIZE_ISTORE_M * m, 0)
    self.xstore = vecNew(B.BASICLU_SIZE_XSTORE_1 + B.BASICLU_SIZE_XSTORE_M * m, 0)
    self.status = B.basiclu_initialize(m, self.istore, self.xstore)
    self.Li, self.Lx, self.Ui, self.Ux, self.Wi, self.Wx =
        vecNew(1, 0), vecNew(1, 0), vecNew(1, 0), vecNew(1, 0), vecNew(1, 0), vecNew(1, 0)
    self.xstore[B.BASICLU_MEMORYL] = 1
    self.xstore[B.BASICLU_MEMORYU] = 1
    self.xstore[B.BASICLU_MEMORYW] = 1
    return self
end

function Plain:reallocate()
    local x = self.xstore
    self.reallocs = self.reallocs + 1
    -- the caller must be asked for at least one array, with a positive amount
    REQUIRE(x[B.BASICLU_ADD_MEMORYL] > 0 or x[B.BASICLU_ADD_MEMORYU] > 0 or x[B.BASICLU_ADD_MEMORYW] > 0)
    if x[B.BASICLU_ADD_MEMORYL] > 0 then
        local size = floor((x[B.BASICLU_MEMORYL] + x[B.BASICLU_ADD_MEMORYL]) * self.factor)
        vecResize(self.Li, size, 0); vecResize(self.Lx, size, 0)
        x[B.BASICLU_MEMORYL] = size
    end
    if x[B.BASICLU_ADD_MEMORYU] > 0 then
        local size = floor((x[B.BASICLU_MEMORYU] + x[B.BASICLU_ADD_MEMORYU]) * self.factor)
        vecResize(self.Ui, size, 0); vecResize(self.Ux, size, 0)
        x[B.BASICLU_MEMORYU] = size
    end
    if x[B.BASICLU_ADD_MEMORYW] > 0 then
        local size = floor((x[B.BASICLU_MEMORYW] + x[B.BASICLU_ADD_MEMORYW]) * self.factor)
        vecResize(self.Wi, size, 0); vecResize(self.Wx, size, 0)
        x[B.BASICLU_MEMORYW] = size
    end
end

function Plain:factorize(A)
    local status
    local ncall = 0
    while true do
        status = B.basiclu_factorize(self.istore, self.xstore, self.Li, self.Lx, self.Ui, self.Ux,
            self.Wi, self.Wx, A.begin, A["end"], A.index, A.value, ncall)
        if status ~= B.BASICLU_REALLOCATE then break end
        self:reallocate()
        ncall = ncall + 1
    end
    return status
end

function Plain:solveDense(rhs, trans)
    local lhs = vecNew(self.m, 0)
    local status = B.basiclu_solve_dense(self.istore, self.xstore, self.Li, self.Lx, self.Ui, self.Ux,
        self.Wi, self.Wx, rhs, lhs, trans)
    return status, lhs
end

-- returns status, lhs (dense), ilhs, nzlhs
function Plain:solveSparse(nzrhs, irhs, xrhs, trans)
    local lhs, ilhs = vecNew(self.m, 0), vecNew(self.m, 0)
    local status, nzlhs = B.basiclu_solve_sparse(self.istore, self.xstore, self.Li, self.Lx, self.Ui,
        self.Ux, self.Wi, self.Wx, nzrhs, irhs, xrhs, ilhs, lhs, trans)
    return status, lhs, ilhs, nzlhs
end

function Plain:solveForUpdate(nzrhs, irhs, xrhs, trans, want)
    local lhs, ilhs, status, nzlhs
    if want then lhs, ilhs = vecNew(self.m, 0), vecNew(self.m, 0) end
    while true do
        if want then for i = 0, self.m - 1 do lhs[i] = 0 end end
        status, nzlhs = B.basiclu_solve_for_update(self.istore, self.xstore, self.Li, self.Lx, self.Ui,
            self.Ux, self.Wi, self.Wx, nzrhs, irhs, xrhs, ilhs, lhs, trans)
        if status ~= B.BASICLU_REALLOCATE then break end
        self:reallocate()
    end
    return status, lhs, ilhs, nzlhs
end

function Plain:update(xtbl)
    local status
    while true do
        status = B.basiclu_update(self.istore, self.xstore, self.Li, self.Lx, self.Ui, self.Ux, self.Wi,
            self.Wx, xtbl)
        if status ~= B.BASICLU_REALLOCATE then break end
        self:reallocate()
    end
    return status
end

function Plain:getFactors(rowperm, colperm, Lcolptr, Lrowidx, Lvalue, Ucolptr, Urowidx, Uvalue)
    return B.basiclu_get_factors(self.istore, self.xstore, self.Li, self.Lx, self.Ui, self.Ux, self.Wi,
        self.Wx, rowperm, colperm, Lcolptr, Lrowidx, Lvalue, Ucolptr, Urowidx, Uvalue)
end

-- basiclu_object, as ipx::BasicLuKernel uses it; it reallocates by itself.
local Obj = {}
Obj.__index = Obj

function Obj.new(m, factor)
    local self = setmetatable({ m = m, obj = {} }, Obj)
    self.status = B.basiclu_obj_initialize(self.obj, m)
    if factor then self.obj.realloc_factor = factor end
    self.xstore = self.obj.xstore
    return self
end

function Obj:factorize(A)
    return B.basiclu_obj_factorize(self.obj, A.begin, A["end"], A.index, A.value)
end

function Obj:solveDense(rhs, trans)
    local lhs = vecNew(self.m, 0)
    return B.basiclu_obj_solve_dense(self.obj, rhs, lhs, trans), lhs
end

-- the object keeps the solution in obj.lhs, obj.ilhs, obj.nzlhs; copied out here because the
-- next solve clears it
local function objSolution(obj, m)
    local lhs, ilhs = vecNew(m, 0), vecNew(m, 0)
    for i = 0, m - 1 do lhs[i] = obj.lhs[i] end
    for k = 0, obj.nzlhs - 1 do ilhs[k] = obj.ilhs[k] end
    return lhs, ilhs, obj.nzlhs
end

function Obj:solveSparse(nzrhs, irhs, xrhs, trans)
    local status = B.basiclu_obj_solve_sparse(self.obj, nzrhs, irhs, xrhs, trans)
    if status ~= B.BASICLU_OK then return status end
    return status, objSolution(self.obj, self.m)
end

function Obj:solveForUpdate(nzrhs, irhs, xrhs, trans, want)
    local status = B.basiclu_obj_solve_for_update(self.obj, nzrhs, irhs, xrhs, trans, want and 1 or 0)
    if status ~= B.BASICLU_OK or not want then return status end
    return status, objSolution(self.obj, self.m)
end

function Obj:update(xtbl)
    return B.basiclu_obj_update(self.obj, xtbl)
end

function Obj:getFactors(rowperm, colperm, Lcolptr, Lrowidx, Lvalue, Ucolptr, Urowidx, Uvalue)
    return B.basiclu_obj_get_factors(self.obj, rowperm, colperm, Lcolptr, Lrowidx, Lvalue, Ucolptr,
        Urowidx, Uvalue)
end

local function newLU(kind, m, factor)
    if kind == "obj" then return Obj.new(m, factor) end
    return Plain.new(m, factor)
end

-- ---------------------------------------------------------------------------------------------
-- The checks
-- ---------------------------------------------------------------------------------------------

-- The pattern ilhs[0..nz-1] has distinct indices in range and covers every nonzero of lhs.
local function checkPattern(lhs, ilhs, nz, m)
    REQUIRE(type(nz) == "number" and nz >= 0 and nz <= m, "nzlhs " .. tostring(nz))
    local seen = {}
    for k = 0, nz - 1 do
        local i = ilhs[k]
        REQUIRE(i >= 0 and i < m and not seen[i], "pattern entry " .. tostring(i))
        seen[i] = true
    end
    for i = 0, m - 1 do
        if lhs[i] ~= 0 then REQUIRE(seen[i], "nonzero lhs[" .. i .. "] not in the pattern") end
    end
end

-- Dense and sparse solves of the matrix D the factorisation stands for, both directions.
local function checkSolves(lu, D, m, rng, label, tol)
    tol = tol or TOL_RESIDUAL
    local kind = tol == TOL_RESIDUAL and "" or " after updates"
    for _, trans in ipairs({ "N", "T", "t" }) do
        local isT = trans ~= "N"
        -- dense right-hand side
        local b = vecNew(m, 0)
        for i = 0, m - 1 do b[i] = randomValue(rng) end
        local status, x = lu:solveDense(b, trans)
        REQUIRE(status == B.BASICLU_OK, label .. ": solve_dense status " .. tostring(status))
        local r = residual(D, m, x, b, isT)
        note("solve_dense" .. kind, r)
        CHECK(r <= tol, label .. ": solve_dense " .. trans .. " residual " .. r)
        -- sparse right-hand sides: one entry, a few, a quarter, all
        for _, count in ipairs({ 1, 3, floor(m / 4), m }) do
            count = max(1, min(count, m))
            local rows = permutation(rng, m)
            local irhs, xrhs = vecNew(count, 0), vecNew(count, 0)
            local bd = {}
            for i = 0, m - 1 do bd[i] = 0 end
            for k = 0, count - 1 do
                irhs[k] = rows[k]; xrhs[k] = randomValue(rng); bd[rows[k]] = xrhs[k]
            end
            local status2, lhs, ilhs, nz = lu:solveSparse(count, irhs, xrhs, trans)
            REQUIRE(status2 == B.BASICLU_OK, label .. ": solve_sparse status " .. tostring(status2))
            checkPattern(lhs, ilhs, nz, m)
            local r2 = residual(D, m, lhs, bd, isT)
            note("solve_sparse" .. kind, r2)
            CHECK(r2 <= tol, label .. ": solve_sparse " .. trans .. " residual " .. r2)
            local xd = denseSolve(D, m, bd, isT)
            local diff = 0
            for i = 0, m - 1 do diff = max(diff, abs(xd[i] - lhs[i])) end
            diff = diff / max(1e-300, normInf(xd, m))
            note("sparse vs dense elimination" .. kind, diff)
            CHECK(diff <= TOL_AGREE, label .. ": solve_sparse " .. trans .. " differs from dense elimination by " .. diff)
        end
    end
end

-- get_factors: permutations, shapes of L and U, and P*D*Q = L*U.
local function checkFactors(lu, D, m, label)
    local x = lu.xstore
    local Lnz, Unz = x[B.BASICLU_LNZ], x[B.BASICLU_UNZ]
    local rowperm, colperm = vecNew(m, -1), vecNew(m, -1)
    local Lcolptr, Lrowidx, Lvalue = vecNew(m + 1, 0), vecNew(m + Lnz, 0), vecNew(m + Lnz, 0)
    local Ucolptr, Urowidx, Uvalue = vecNew(m + 1, 0), vecNew(m + Unz, 0), vecNew(m + Unz, 0)
    local status = lu:getFactors(rowperm, colperm, Lcolptr, Lrowidx, Lvalue, Ucolptr, Urowidx, Uvalue)
    REQUIRE(status == B.BASICLU_OK, label .. ": get_factors status " .. tostring(status))
    local seenr, seenc = {}, {}
    for k = 0, m - 1 do
        REQUIRE(rowperm[k] >= 0 and rowperm[k] < m and not seenr[rowperm[k]], label .. ": rowperm")
        REQUIRE(colperm[k] >= 0 and colperm[k] < m and not seenc[colperm[k]], label .. ": colperm")
        seenr[rowperm[k]], seenc[colperm[k]] = true, true
    end
    REQUIRE(Lcolptr[0] == 0 and Lcolptr[m] == m + Lnz, label .. ": L column pointers")
    REQUIRE(Ucolptr[0] == 0 and Ucolptr[m] == m + Unz, label .. ": U column pointers")
    -- L unit lower triangular, diagonal first; U upper triangular, pivot last
    local Ldense, Udense = denseZero(m), denseZero(m)
    for k = 0, m - 1 do
        REQUIRE(Lrowidx[Lcolptr[k]] == k and Lvalue[Lcolptr[k]] == 1, label .. ": L diagonal")
        for p = Lcolptr[k], Lcolptr[k + 1] - 1 do
            REQUIRE(Lrowidx[p] >= k, label .. ": L not lower triangular")
            Ldense[k][Lrowidx[p]] = Lvalue[p]
        end
        REQUIRE(Urowidx[Ucolptr[k + 1] - 1] == k, label .. ": U pivot last")
        for p = Ucolptr[k], Ucolptr[k + 1] - 1 do
            REQUIRE(Urowidx[p] <= k, label .. ": U not upper triangular")
            Udense[k][Urowidx[p]] = Uvalue[p]
        end
    end
    local err = 0
    for c = 0, m - 1 do
        local prod, absprod = {}, {}
        for r = 0, m - 1 do prod[r], absprod[r] = 0, 0 end
        for k = 0, c do
            local u = Udense[c][k]
            if u ~= 0 then
                local Lk = Ldense[k]
                for r = k, m - 1 do
                    prod[r] = prod[r] + Lk[r] * u
                    absprod[r] = absprod[r] + abs(Lk[r] * u)
                end
            end
        end
        local Dc = D[colperm[c]]
        for r = 0, m - 1 do
            local e = abs(prod[r] - Dc[rowperm[r]]) / max(1, absprod[r])
            err = max(err, e)
        end
    end
    note("P*B*Q - L*U", err)
    CHECK(err <= TOL_FACTORS, label .. ": |P*B*Q - L*U| = " .. err)
    return rowperm, colperm
end

-- The pivot sequence after a factorisation, through get_factors (permutations only).
local function pivotSequence(lu, m)
    local rowperm, colperm = vecNew(m, -1), vecNew(m, -1)
    local status = lu:getFactors(rowperm, colperm, nil, nil, nil, nil, nil, nil)
    REQUIRE(status == B.BASICLU_OK, "get_factors (permutations) status " .. tostring(status))
    return rowperm, colperm
end

-- Factorise D and check everything that does not change it. For a singular D, returns the
-- matrix BASICLU actually factorised (dependent columns replaced by unit columns).
local function factorAndCheck(kind, D, m, rng, label, expectSingular)
    local A = toSparse(rng, D, m)
    local lu = newLU(kind, m)
    REQUIRE(lu.status == B.BASICLU_OK, label .. ": initialize status " .. tostring(lu.status))
    local status = lu:factorize(A)
    local rankDense = denseRank(D, m, allCols(m))
    local x = lu.xstore
    local rank = x[B.BASICLU_RANK]
    if rankDense == m then
        REQUIRE(status == B.BASICLU_OK, label .. ": factorize status " .. tostring(status))
        CHECK(not expectSingular, label .. ": matrix meant to be singular has full rank")
    else
        REQUIRE(status == B.BASICLU_WARNING_singular_matrix, label .. ": factorize status " .. tostring(status))
    end
    CHECK(rank == rankDense, label .. ": rank " .. tostring(rank) .. ", dense elimination says " .. rankDense)
    REQUIRE(x[B.BASICLU_STATUS] == status, label .. ": xstore[BASICLU_STATUS]")
    CHECK(x[B.BASICLU_MATRIX_NZ] == nnz(D, m), label .. ": BASICLU_MATRIX_NZ")
    CHECK(x[B.BASICLU_NFACTORIZE] == 1, label .. ": BASICLU_NFACTORIZE")
    CHECK(x[B.BASICLU_NUPDATE] == 0, label .. ": BASICLU_NUPDATE")
    CHECK(x[B.BASICLU_RESIDUAL_TEST] < 1e-12, label .. ": BASICLU_RESIDUAL_TEST " .. tostring(x[B.BASICLU_RESIDUAL_TEST]))
    CHECK(x[B.BASICLU_CONDEST_L] >= 1 and x[B.BASICLU_CONDEST_U] > 0, label .. ": condition estimates")
    note("BASICLU_RESIDUAL_TEST", x[B.BASICLU_RESIDUAL_TEST])

    local Dused = D
    if rank < m then
        -- dependent columns are pivotcol[rank..m-1]; each is replaced by the unit column of its
        -- pivot row
        local rowperm, colperm = pivotSequence(lu, m)
        local kept = {}
        for k = 0, rank - 1 do kept[#kept + 1] = colperm[k] end
        CHECK(denseRank(D, m, kept) == rank, label .. ": the columns kept are not independent")
        Dused = denseCopy(D, m)
        for k = rank, m - 1 do
            local col = Dused[colperm[k]]
            for i = 0, m - 1 do col[i] = 0 end
            col[rowperm[k]] = 1
        end
        REQUIRE(denseRank(Dused, m, allCols(m)) == m, label .. ": with unit columns still singular")
    end
    checkSolves(lu, Dused, m, rng, label)
    checkFactors(lu, Dused, m, label)
    return lu, Dused
end

-- A random sparse column with about `count` entries.
local function randomColumn(rng, m, count)
    local rows = permutation(rng, m)
    local col = {}
    for i = 0, m - 1 do col[i] = 0 end
    for k = 0, max(1, count) - 1 do col[rows[k]] = randomValue(rng) end
    return col
end

-- Replace `count` columns, one after the other, checking the solves after each, and finally
-- compare with a fresh factorisation of the matrix so updated.
local function updateChain(kind, lu, D, m, rng, count, label, factor)
    local done, refactors, tries = 0, 0, 0
    while done < count and tries < 4 * count do
        tries = tries + 1
        local j0 = rng:integer(m)
        local a = randomColumn(rng, m, 1 + rng:integer(max(1, floor(m / 5))))
        if rng:fraction() < 0.3 then -- sometimes keep the pattern of the old column
            for i = 0, m - 1 do if D[j0][i] ~= 0 and a[i] == 0 then a[i] = randomValue(rng) end end
        end
        local irhs, xrhs, nzrhs = vec(), vec(), 0
        for i = 0, m - 1 do
            if a[i] ~= 0 then irhs[nzrhs] = i; xrhs[nzrhs] = a[i]; nzrhs = nzrhs + 1 end
        end
        irhs.n, xrhs.n = nzrhs, nzrhs
        -- the solution of B x = a decides which column may leave, as a ratio test with a
        -- relative pivot tolerance would: |x[j0]| >= 0.1 max |x|, so that the condition of the
        -- matrix does not run away over a long chain
        local xa = denseSolve(D, m, a, false)
        local xmax = normInf(xa, m)
        if abs(xa[j0]) < 0.1 * xmax then
            local candidates = {}
            for j = 0, m - 1 do if abs(xa[j]) >= 0.1 * xmax then candidates[#candidates + 1] = j end end
            j0 = candidates[1 + rng:integer(#candidates)]
        end
        if xmax > 0 then
            local wantF = (done % 2 == 0)
            local status, lhs, ilhs, nz = lu:solveForUpdate(nzrhs, irhs, xrhs, "N", wantF)
            if status == B.BASICLU_ERROR_maximum_updates then
                CHECK(lu.xstore[B.BASICLU_NFORREST] == m, label .. ": maximum updates before m")
                -- refactorise, as IPX does when NeedFreshFactorization says so
                REQUIRE(lu:factorize(toSparse(rng, D, m)) == B.BASICLU_OK, label .. ": refactorize")
                refactors = refactors + 1
                status, lhs, ilhs, nz = lu:solveForUpdate(nzrhs, irhs, xrhs, "N", wantF)
            end
            REQUIRE(status == B.BASICLU_OK, label .. ": solve_for_update N status " .. tostring(status))
            local xtbl
            if wantF then
                checkPattern(lhs, ilhs, nz, m)
                local diff = 0
                for i = 0, m - 1 do diff = max(diff, abs(lhs[i] - xa[i])) end
                diff = diff / max(1e-300, normInf(xa, m))
                note("solve_for_update N", diff)
                CHECK(diff <= TOL_AGREE, label .. ": solve_for_update N differs by " .. diff)
                xtbl = lhs[j0]
            end
            local e = {}
            for i = 0, m - 1 do e[i] = 0 end
            e[j0] = 1
            local ye = denseSolve(D, m, e, true)
            -- the transposed solve with the unit vector: nzrhs and xrhs are not read
            local status2, lhs2, ilhs2, nz2 = lu:solveForUpdate(0, vec(j0), nil, "T", not wantF)
            REQUIRE(status2 == B.BASICLU_OK, label .. ": solve_for_update T status " .. tostring(status2))
            if not wantF then
                checkPattern(lhs2, ilhs2, nz2, m)
                local diff = 0
                for i = 0, m - 1 do diff = max(diff, abs(lhs2[i] - ye[i])) end
                diff = diff / max(1e-300, normInf(ye, m))
                note("solve_for_update T", diff)
                CHECK(diff <= TOL_AGREE, label .. ": solve_for_update T differs by " .. diff)
                -- xtbl as the dot product of the incoming column with that solution
                xtbl = 0
                for i = 0, m - 1 do xtbl = xtbl + a[i] * lhs2[i] end
            end
            local status3 = lu:update(xtbl)
            REQUIRE(status3 == B.BASICLU_OK, label .. ": update status " .. tostring(status3))
            local perr = lu.xstore[B.BASICLU_PIVOT_ERROR]
            note("BASICLU_PIVOT_ERROR", perr)
            CHECK(perr < 1e-8, label .. ": pivot error " .. tostring(perr))
            D[j0] = a
            done = done + 1
            checkSolves(lu, D, m, rng, label .. " after update " .. done, TOL_RESIDUAL_UPDATED)
            -- get_factors is only for a fresh factorisation
            if lu.xstore[B.BASICLU_NUPDATE] > 0 then
                CHECK(lu:getFactors(vecNew(m, 0), vecNew(m, 0)) == B.BASICLU_ERROR_invalid_call,
                    label .. ": get_factors after update")
            end
        end
    end
    CHECK(done == count, label .. ": only " .. done .. " of " .. count .. " updates were safe")
    -- a fresh factorisation of the updated matrix solves the same systems the same way
    local fresh = newLU(kind, m, factor)
    REQUIRE(fresh:factorize(toSparse(rng, D, m)) == B.BASICLU_OK, label .. ": fresh factorize")
    for _, trans in ipairs({ "N", "T" }) do
        local b = vecNew(m, 0)
        for i = 0, m - 1 do b[i] = randomValue(rng) end
        local _, x1 = lu:solveDense(b, trans)
        local _, x2 = fresh:solveDense(b, trans)
        local diff = 0
        for i = 0, m - 1 do diff = max(diff, abs(x1[i] - x2[i])) end
        diff = diff / max(1e-300, normInf(x2, m))
        note("updated vs fresh factorisation", diff)
        CHECK(diff <= TOL_AGREE, label .. ": updated and fresh factorisation differ by " .. diff)
    end
    return done, refactors
end

-- ---------------------------------------------------------------------------------------------
-- Cases
-- ---------------------------------------------------------------------------------------------

local SIZES = { 1, 2, 3, 5, 12, 30, 60, 120 }
local DENSITIES = { 0.02, 0.1, 0.4 }

TEST_CASE("BASICLU check: random sparse matrices", "[basiclu_check]", function()
    need()
    local rng = H.HighsRandom.new(11)
    for _, kind in ipairs({ "plain", "obj" }) do
        for _, m in ipairs(SIZES) do
            for _, density in ipairs(DENSITIES) do
                local label = ("%s m=%d density=%g"):format(kind, m, density)
                factorAndCheck(kind, genRandom(rng, m, density), m, rng, label)
            end
        end
    end
end)

TEST_CASE("BASICLU check: singleton rows and columns around a bump", "[basiclu_check]", function()
    need()
    local rng = H.HighsRandom.new(12)
    local shapes = { -- m, singleton columns, singleton rows, bump density, density off the bump
        { 10, 10, 0, 0.3, 0.3 }, { 10, 0, 10, 0.3, 0.3 }, { 20, 8, 7, 0.5, 0.2 },
        { 40, 15, 15, 0.3, 0.1 }, { 60, 30, 25, 0.6, 0.05 }, { 80, 10, 10, 0.08, 0.05 },
    }
    for _, kind in ipairs({ "plain", "obj" }) do
        for _, s in ipairs(shapes) do
            local label = ("%s singletons m=%d a=%d c=%d"):format(kind, s[1], s[2], s[3])
            local lu = factorAndCheck(kind, genStructured(rng, s[1], s[2], s[3], s[4], s[5]), s[1], rng, label)
            -- all but the bump is found by the singleton passes
            CHECK(lu.xstore[B.BASICLU_BUMP_SIZE] <= s[1] - s[2] - s[3], label .. ": bump size "
                .. tostring(lu.xstore[B.BASICLU_BUMP_SIZE]))
        end
    end
    -- nzbias < 0 eliminates singleton rows first
    for _, s in ipairs(shapes) do
        local label = ("plain nzbias=-1 m=%d"):format(s[1])
        local D = genStructured(rng, s[1], s[2], s[3], s[4], s[5])
        local lu = Plain.new(s[1])
        lu.xstore[B.BASICLU_BIAS_NONZEROS] = -1
        REQUIRE(lu:factorize(toSparse(rng, D, s[1])) == B.BASICLU_OK, label)
        checkSolves(lu, D, s[1], rng, label)
        checkFactors(lu, D, s[1], label)
    end
end)

TEST_CASE("BASICLU check: dense bump", "[basiclu_check]", function()
    need()
    local rng = H.HighsRandom.new(13)
    -- a bump of 90 dense columns needs the general pivot operation (more than 64 rows to update)
    for _, kind in ipairs({ "plain", "obj" }) do
        for _, s in ipairs({ { 30, 5, 5 }, { 100, 5, 5 }, { 110, 15, 5 } }) do
            local label = ("%s dense bump m=%d"):format(kind, s[1])
            local lu = factorAndCheck(kind, genStructured(rng, s[1], s[2], s[3], 1.0, 0.1), s[1], rng, label)
            CHECK(lu.xstore[B.BASICLU_BUMP_SIZE] > 0, label .. ": no bump")
        end
    end
    -- the same without row search and with a search over more candidates
    for _, setting in ipairs({ { B.BASICLU_SEARCH_ROWS, 0 }, { B.BASICLU_MAXN_SEARCH_PIVOT, 50 },
        { B.BASICLU_REL_PIVOT_TOLERANCE, 0.9 }, { B.BASICLU_PAD, 0 }, { B.BASICLU_STRETCH, 0 } }) do
        local m = 70
        local D = genStructured(rng, m, 10, 5, 0.7, 0.2)
        local lu = Plain.new(m)
        lu.xstore[setting[1]] = setting[2]
        local label = ("plain xstore[%d]=%g"):format(setting[1], setting[2])
        REQUIRE(lu:factorize(toSparse(rng, D, m)) == B.BASICLU_OK, label)
        checkSolves(lu, D, m, rng, label)
        checkFactors(lu, D, m, label)
    end
end)

TEST_CASE("BASICLU check: structurally singular", "[basiclu_check]", function()
    need()
    local rng = H.HighsRandom.new(14)
    for _, kind in ipairs({ "plain", "obj" }) do
        for _, m in ipairs({ 2, 5, 20, 60 }) do
            -- an empty column
            local D = genRandom(rng, m, 0.1)
            local j = rng:integer(m)
            for i = 0, m - 1 do D[j][i] = 0 end
            factorAndCheck(kind, D, m, rng, ("%s empty column m=%d"):format(kind, m), true)
            -- an empty row
            D = genRandom(rng, m, 0.1)
            local r = rng:integer(m)
            for jj = 0, m - 1 do D[jj][r] = 0 end
            factorAndCheck(kind, D, m, rng, ("%s empty row m=%d"):format(kind, m), true)
            if m >= 5 then
                -- three columns with entries only in the same two rows
                D = genRandom(rng, m, 0.1)
                local cols, rows = permutation(rng, m), permutation(rng, m)
                for c = 0, 2 do
                    local col = D[cols[c]]
                    for i = 0, m - 1 do col[i] = 0 end
                    col[rows[0]] = randomValue(rng)
                    col[rows[1]] = randomValue(rng)
                end
                factorAndCheck(kind, D, m, rng, ("%s three columns in two rows m=%d"):format(kind, m), true)
                -- a zero block: 4 columns in 2 rows, so rank deficiency 2
                D = genRandom(rng, m, 0.1)
                cols, rows = permutation(rng, m), permutation(rng, m)
                for c = 0, 3 do
                    local col = D[cols[c]]
                    for i = 0, m - 1 do col[i] = 0 end
                    col[rows[0]] = randomValue(rng)
                    col[rows[1]] = randomValue(rng)
                end
                factorAndCheck(kind, D, m, rng, ("%s four columns in two rows m=%d"):format(kind, m), true)
            end
        end
    end
end)

TEST_CASE("BASICLU check: numerically singular", "[basiclu_check]", function()
    need()
    local rng = H.HighsRandom.new(15)
    for _, kind in ipairs({ "plain", "obj" }) do
        for _, m in ipairs({ 2, 6, 25, 80 }) do
            for _, density in ipairs({ 0.1, 0.5 }) do
                -- a column a power of two times another one: elimination cancels exactly
                local D = genRandom(rng, m, density)
                local c = permutation(rng, m)
                for i = 0, m - 1 do D[c[1]][i] = 4 * D[c[0]][i] end
                if m >= 6 then -- and a second pair
                    for i = 0, m - 1 do D[c[3]][i] = -0.5 * D[c[2]][i] end
                end
                factorAndCheck(kind, D, m, rng, ("%s dependent columns m=%d density=%g"):format(kind, m, density), true)
                -- the same with rows
                D = genRandom(rng, m, density)
                local r = permutation(rng, m)
                for j = 0, m - 1 do D[j][r[1]] = 2 * D[j][r[0]] end
                factorAndCheck(kind, D, m, rng, ("%s dependent rows m=%d density=%g"):format(kind, m, density), true)
            end
        end
    end
    -- the all-zero matrix: rank 0, the unit matrix in its place
    for _, m in ipairs({ 1, 4 }) do
        factorAndCheck("plain", denseZero(m), m, rng, ("plain zero matrix m=%d"):format(m), true)
    end
end)

TEST_CASE("BASICLU check: column replacements (Forrest-Tomlin)", "[basiclu_check]", function()
    need()
    local rng = H.HighsRandom.new(16)
    for _, kind in ipairs({ "plain", "obj" }) do
        for _, s in ipairs({ { 1, 3 }, { 3, 10 }, { 5, 25 }, { 12, 30 }, { 40, 60 }, { 90, 40 } }) do
            local m, count = s[1], s[2]
            local label = ("%s updates m=%d"):format(kind, m)
            local D = genRandom(rng, m, 0.08)
            local lu = factorAndCheck(kind, D, m, rng, label)
            local done = updateChain(kind, lu, D, m, rng, count, label)
            CHECK(lu.xstore[B.BASICLU_NUPDATE_TOTAL] == done, label .. ": BASICLU_NUPDATE_TOTAL")
        end
        -- on a matrix with a bump and singletons
        local m = 50
        local D = genStructured(rng, m, 15, 10, 0.4, 0.1)
        local lu = factorAndCheck(kind, D, m, rng, kind .. " updates structured")
        updateChain(kind, lu, D, m, rng, 50, kind .. " updates structured")
    end
end)

TEST_CASE("BASICLU check: as many Forrest-Tomlin updates as allowed", "[basiclu_check]", function()
    need()
    local rng = H.HighsRandom.new(17)
    -- after m Forrest-Tomlin updates solve_for_update refuses with BASICLU_ERROR_maximum_updates;
    -- updateChain then refactorises
    local m = 4
    local D = genRandom(rng, m, 0.9)
    local lu = factorAndCheck("plain", D, m, rng, "maximum updates")
    local _, refactors = updateChain("plain", lu, D, m, rng, 30, "maximum updates")
    CHECK(refactors > 0, "maximum updates never reached")
end)

TEST_CASE("BASICLU check: status codes for bad arguments", "[basiclu_check]", function()
    need()
    local m = 4
    local istore = vecNew(B.BASICLU_SIZE_ISTORE_1 + B.BASICLU_SIZE_ISTORE_M * m, 0)
    local xstore = vecNew(B.BASICLU_SIZE_XSTORE_1 + B.BASICLU_SIZE_XSTORE_M * m, 0)
    CHECK(B.basiclu_initialize(m, nil, xstore) == B.BASICLU_ERROR_argument_missing)
    CHECK(B.basiclu_initialize(m, istore, nil) == B.BASICLU_ERROR_argument_missing)
    CHECK(B.basiclu_initialize(0, istore, xstore) == B.BASICLU_ERROR_invalid_argument)
    CHECK(B.basiclu_initialize(-1, istore, xstore) == B.BASICLU_ERROR_invalid_argument)

    local big = vecNew(100, 0)
    local D = { [0] = { [0] = 2, 0, 0, 0 }, { [0] = 0, 3, 0, 0 }, { [0] = 0, 0, 4, 1 }, { [0] = 1, 0, 0, 5 } }
    local rng = H.HighsRandom.new(18)
    local A = toSparse(rng, D, m)
    -- not an instance
    CHECK(B.basiclu_factorize(istore, xstore, big, big, big, big, big, big, A.begin, A["end"], A.index, A.value, 0)
        == B.BASICLU_ERROR_invalid_store)
    CHECK(B.basiclu_solve_dense(istore, xstore, big, big, big, big, big, big, vecNew(m, 0), vecNew(m, 0), "N")
        == B.BASICLU_ERROR_invalid_store)
    CHECK(B.basiclu_factorize(nil, xstore, big, big, big, big, big, big, A.begin, A["end"], A.index, A.value, 0)
        == B.BASICLU_ERROR_invalid_store)

    local lu = Plain.new(m)
    REQUIRE(lu.status == B.BASICLU_OK)
    local x = lu.xstore
    -- not factorised yet
    CHECK(lu:solveDense(vecNew(m, 0), "N") == B.BASICLU_ERROR_invalid_call)
    CHECK(lu:solveSparse(1, vec(0), vec(1), "N") == B.BASICLU_ERROR_invalid_call)
    CHECK(lu:solveForUpdate(1, vec(0), vec(1), "N", true) == B.BASICLU_ERROR_invalid_call)
    CHECK(lu:update(1) == B.BASICLU_ERROR_invalid_call)
    CHECK(x[B.BASICLU_STATUS] == B.BASICLU_ERROR_invalid_call)
    -- missing arrays
    CHECK(B.basiclu_factorize(lu.istore, x, lu.Li, lu.Lx, lu.Ui, lu.Ux, lu.Wi, lu.Wx, A.begin, A["end"], A.index,
        nil, 0) == B.BASICLU_ERROR_argument_missing)
    CHECK(B.basiclu_factorize(lu.istore, x, nil, lu.Lx, lu.Ui, lu.Ux, lu.Wi, lu.Wx, A.begin, A["end"], A.index,
        A.value, 0) == B.BASICLU_ERROR_argument_missing)
    -- continuing a factorisation that is not in progress
    CHECK(B.basiclu_factorize(lu.istore, x, lu.Li, lu.Lx, lu.Ui, lu.Ux, lu.Wi, lu.Wx, A.begin, A["end"], A.index,
        A.value, 1) == B.BASICLU_ERROR_invalid_call)
    -- invalid matrices: a column end before its begin, a row index out of range, a duplicate
    local bad = toSparse(rng, D, m)
    bad["end"][2] = bad.begin[2] - 1
    CHECK(lu:factorize(bad) == B.BASICLU_ERROR_invalid_argument)
    bad = toSparse(rng, D, m)
    bad.index[bad.begin[3]] = m
    CHECK(lu:factorize(bad) == B.BASICLU_ERROR_invalid_argument)
    bad = toSparse(rng, D, m)
    bad.index[bad.begin[3]] = -1
    CHECK(lu:factorize(bad) == B.BASICLU_ERROR_invalid_argument)
    bad = { begin = vec(0, 2, 3, 4), ["end"] = vec(2, 3, 4, 5), index = vec(0, 0, 1, 2, 3), value = vec(1, 1, 1, 1, 1) }
    CHECK(lu:factorize(bad) == B.BASICLU_ERROR_invalid_argument)

    -- a good factorisation, then bad right-hand sides
    REQUIRE(lu:factorize(A) == B.BASICLU_OK)
    CHECK(lu:solveSparse(1, vec(m), vec(1), "N") == B.BASICLU_ERROR_invalid_argument)
    CHECK(lu:solveSparse(1, vec(-1), vec(1), "T") == B.BASICLU_ERROR_invalid_argument)
    CHECK(lu:solveSparse(-1, vec(0), vec(1), "N") == B.BASICLU_ERROR_invalid_argument)
    CHECK(lu:solveSparse(m + 1, vec(0, 1, 2, 3, 0), vec(1, 1, 1, 1, 1), "N") == B.BASICLU_ERROR_invalid_argument)
    CHECK(B.basiclu_solve_sparse(lu.istore, x, lu.Li, lu.Lx, lu.Ui, lu.Ux, lu.Wi, lu.Wx, 1, vec(0), nil,
        vecNew(m, 0), vecNew(m, 0), "N") == B.BASICLU_ERROR_argument_missing)
    CHECK(B.basiclu_solve_dense(lu.istore, x, lu.Li, lu.Lx, lu.Ui, lu.Ux, lu.Wi, lu.Wx, vecNew(m, 0), nil, "N")
        == B.BASICLU_ERROR_argument_missing)
    CHECK(lu:solveForUpdate(1, vec(m), vec(1), "N", true) == B.BASICLU_ERROR_invalid_argument)
    CHECK(lu:solveForUpdate(0, vec(m), nil, "T", false) == B.BASICLU_ERROR_invalid_argument)
    CHECK(lu:solveForUpdate(0, vec(-1), nil, "T", false) == B.BASICLU_ERROR_invalid_argument)
    CHECK(lu:solveForUpdate(1, vec(0), nil, "N", false) == B.BASICLU_ERROR_argument_missing)
    CHECK(lu:solveForUpdate(1, nil, vec(1), "N", false) == B.BASICLU_ERROR_argument_missing)
    -- the factorisation is still good after those
    checkSolves(lu, D, m, rng, "after bad arguments")
    -- update needs both solves for update first
    REQUIRE(lu:solveForUpdate(2, vec(0, 3), vec(1, 1), "N", false) == B.BASICLU_OK)
    CHECK(lu:update(1) == B.BASICLU_ERROR_invalid_call)
    REQUIRE(lu:solveForUpdate(0, vec(0), nil, "T", false) == B.BASICLU_OK)
    -- a column that makes the matrix singular: replace column 0 by column 1 (scaled)
    REQUIRE(lu:solveForUpdate(1, vec(1), vec(6), "N", false) == B.BASICLU_OK)
    CHECK(lu:update(0) == B.BASICLU_ERROR_singular_update)
    -- the old factorisation is still valid
    checkSolves(lu, D, m, rng, "after singular update")
    -- a time limit already passed
    local lu2 = Plain.new(m)
    lu2.xstore[B.BASICLU_TIME_LIMIT] = -1
    CHECK(lu2:factorize(A) == B.BASICLU_WARNING_timeout)

    -- basiclu_object
    CHECK(B.basiclu_obj_initialize(nil, m) == B.BASICLU_ERROR_argument_missing)
    CHECK(B.basiclu_obj_initialize({}, -1) == B.BASICLU_ERROR_invalid_argument)
    local null = {}
    CHECK(B.basiclu_obj_initialize(null, 0) == B.BASICLU_OK)
    CHECK(null.istore == nil and null.xstore == nil and null.nzlhs == 0)
    CHECK(B.basiclu_obj_factorize(null, A.begin, A["end"], A.index, A.value) == B.BASICLU_ERROR_invalid_object)
    CHECK(B.basiclu_obj_factorize(nil, A.begin, A["end"], A.index, A.value) == B.BASICLU_ERROR_invalid_object)
    CHECK(B.basiclu_obj_solve_dense(null, vecNew(m, 0), vecNew(m, 0), "N") == B.BASICLU_ERROR_invalid_object)
    CHECK(B.basiclu_obj_solve_sparse(null, 1, vec(0), vec(1), "N") == B.BASICLU_ERROR_invalid_object)
    CHECK(B.basiclu_obj_solve_for_update(null, 1, vec(0), vec(1), "N", 1) == B.BASICLU_ERROR_invalid_object)
    CHECK(B.basiclu_obj_update(null, 1) == B.BASICLU_ERROR_invalid_object)
    CHECK(B.basiclu_obj_get_factors(null, vecNew(m, 0), vecNew(m, 0)) == B.BASICLU_ERROR_invalid_object)
    B.basiclu_obj_free(null)
    B.basiclu_obj_free(nil)
    local obj = {}
    REQUIRE(B.basiclu_obj_initialize(obj, m) == B.BASICLU_OK)
    CHECK(obj.realloc_factor == 1.5 and obj.nzlhs == 0)
    CHECK(B.basiclu_obj_solve_dense(obj, vecNew(m, 0), vecNew(m, 0), "N") == B.BASICLU_ERROR_invalid_call)
    REQUIRE(B.basiclu_obj_factorize(obj, A.begin, A["end"], A.index, A.value) == B.BASICLU_OK)
    B.basiclu_obj_free(obj)
    CHECK(obj.istore == nil and obj.xstore == nil and obj.nzlhs == -1)
    CHECK(B.basiclu_obj_factorize(obj, A.begin, A["end"], A.index, A.value) == B.BASICLU_ERROR_invalid_object)
end)

TEST_CASE("BASICLU check: reallocation requests", "[basiclu_check]", function()
    need()
    local rng = H.HighsRandom.new(19)
    -- plain interface from arrays of length 1, grown by exactly what is asked (factor 1) and by 1.5
    for _, factor in ipairs({ 1.0, 1.5 }) do
        for _, s in ipairs({ { 30, 0.3 }, { 80, 0.1 } }) do
            local m = s[1]
            local label = ("plain realloc factor=%g m=%d"):format(factor, m)
            local D = genRandom(rng, m, s[2])
            local lu = Plain.new(m, factor)
            REQUIRE(lu:factorize(toSparse(rng, D, m)) == B.BASICLU_OK, label)
            CHECK(lu.reallocs > 0, label .. ": no reallocation asked for")
            local x = lu.xstore
            CHECK(x[B.BASICLU_MEMORYL] == lu.Li.n and x[B.BASICLU_MEMORYU] == lu.Ui.n and x[B.BASICLU_MEMORYW] == lu.Wi.n)
            CHECK(x[B.BASICLU_MEMORYL] >= 2 * (x[B.BASICLU_LNZ] + m), label .. ": L storage")
            checkSolves(lu, D, m, rng, label)
            checkFactors(lu, D, m, label)
            local before = lu.reallocs
            updateChain("plain", lu, D, m, rng, 40, label, factor)
            if factor == 1.0 then CHECK(lu.reallocs > before, label .. ": no reallocation during updates") end
        end
    end
    -- basiclu_object starts with arrays of length m and reallocates by itself
    for _, factor in ipairs({ 1.0, 0.5, 1.5 }) do
        local m = 60
        local label = ("obj realloc factor=%g"):format(factor)
        local D = genRandom(rng, m, 0.3)
        local lu = Obj.new(m, factor)
        REQUIRE(lu.xstore[B.BASICLU_MEMORYL] == m and lu.xstore[B.BASICLU_MEMORYU] == m and lu.xstore[B.BASICLU_MEMORYW] == m)
        REQUIRE(lu:factorize(toSparse(rng, D, m)) == B.BASICLU_OK, label)
        local x = lu.xstore
        CHECK(x[B.BASICLU_MEMORYL] > m and x[B.BASICLU_MEMORYU] > m and x[B.BASICLU_MEMORYW] > m, label .. ": no growth")
        checkSolves(lu, D, m, rng, label)
        checkFactors(lu, D, m, label)
        updateChain("obj", lu, D, m, rng, 40, label, factor)
    end
end)

TEST_CASE("BASICLU check: largest residuals", "[basiclu_check]", function()
    need()
    if os.getenv("BASICLU_REPORT") then
        for _, kind in ipairs(worstOrder) do print(("        %-32s %.3g"):format(kind, worst[kind])) end
    end
    CHECK(#worstOrder > 0)
end)
