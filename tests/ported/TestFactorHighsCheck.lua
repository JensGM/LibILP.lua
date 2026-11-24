-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev). MIT licence.
-- Not from HiGHS: scaffolding for FactorHighs (src/ipm/hipo/factorhighs/ and
-- src/ipm/hipo/auxiliary/), the sparse symmetric indefinite LDL^T solver of
-- HiPO. HiGHS's own tests reach it through the HiPO interior point method
-- (TestHipo.lua, and the LP and QP cases run with solver "hipo"); until those
-- run and pass, these checks stand in for them. This file goes when the HiPO
-- tests pass.
--
-- Through the front end FHsolver, as the IPM uses it (analyse, factorise,
-- solve), on symmetric matrices given as HiPO gives them (lower triangle,
-- column-wise, every diagonal entry present):
--   * normal equations A*D*A^T of random sparse A (positive definite);
--   * augmented systems [-D A^T; A reg] of the kind the IPM builds (quasi-definite);
--   * 2D grid Laplacians; a diagonal matrix with both signs; a dense matrix;
-- in several sizes, with block sizes 128 (HiGHS's default) and small ones (so
-- that supernodes span several blocks), with and without pivoting, with the
-- parallel options (run in order on one thread), and with these orderings:
-- natural, reversed and random (made here), and AMD, METIS and RCM when
-- H.amd, H.metis and H.rcm are there. Checked:
--   * several right-hand sides (one call with k > 1, and one by one), against
--     dense Gaussian elimination done here: relative error and relative residual;
--   * forwardSolve, diagSolve, backwardSolve in turn give the same as solve;
--   * the inertia FHsolver reports against the known one;
--   * static regularisation: what getRegularisation reports, and the system
--     that is then solved;
--   * a refactorisation with new values on the same symbolic factorisation.
-- HiGHS 1.16.0 has one format of dense fronts (the hybrid-hybrid format);
-- the full and hybrid-packed formats of older versions are not in it.
--
-- While H.blas (extern/blas, being ported) is missing, a reference BLAS made
-- here stands in for it during these cases only. Random numbers come from
-- H.HighsRandom, so runs repeat. Set FACTORHIGHS_REPORT=1 to print the
-- largest errors.
local H = dofile("tests/load.lua")()

local FILES = {
    "ipm/hipo/auxiliary/Auxiliary", "ipm/hipo/auxiliary/Logger", "ipm/hipo/auxiliary/VectorOperations",
    "ipm/hipo/auxiliary/KrylovMethods",
    "ipm/hipo/factorhighs/ReturnValues", "ipm/hipo/factorhighs/FactorHighsSettings",
    "ipm/hipo/factorhighs/FactorHighsOptions", "ipm/hipo/factorhighs/Timing",
    "ipm/hipo/factorhighs/DataCollector", "ipm/hipo/factorhighs/CallAndTimeBlas", "ipm/hipo/factorhighs/Swaps",
    "ipm/hipo/factorhighs/DgemmParallel", "ipm/hipo/factorhighs/DenseFactKernel",
    "ipm/hipo/factorhighs/DenseFactHybrid", "ipm/hipo/factorhighs/Symbolic", "ipm/hipo/factorhighs/Analyse",
    "ipm/hipo/factorhighs/CliqueStack", "ipm/hipo/factorhighs/FormatHandler",
    "ipm/hipo/factorhighs/HybridHybridFormatHandler", "ipm/hipo/factorhighs/SolveHandler",
    "ipm/hipo/factorhighs/HybridSolveHandler", "ipm/hipo/factorhighs/Numeric", "ipm/hipo/factorhighs/Factorise",
    "ipm/hipo/factorhighs/FactorHighs", "ipm/hipo/factorhighs/KrylovMethodsIpm",
    "ipm/hipo/factorhighs/FactorHighs_c_api",
}
local loaded, loadProblem = pcall(dofile("tests/load.lua"), unpack(FILES))

-- METIS (src/extern/metis/) is not in LibILP.toc yet: its files, as
-- TestMetisCheck.lua loads them, when they are there and load
if not H.metis or not H.metis.METIS_NodeND then
    local METIS = {
        "extern/metis/metis",
        "extern/metis/GKlib/GKlib", "extern/metis/GKlib/memory", "extern/metis/GKlib/error",
        "extern/metis/GKlib/random", "extern/metis/GKlib/mcore",
        "extern/metis/libmetis/metislib", "extern/metis/libmetis/gklib", "extern/metis/libmetis/sort",
        "extern/metis/libmetis/wspace", "extern/metis/libmetis/options", "extern/metis/libmetis/auxapi",
        "extern/metis/libmetis/graph", "extern/metis/libmetis/util", "extern/metis/libmetis/mcutil",
        "extern/metis/libmetis/bucketsort", "extern/metis/libmetis/coarsen",
        "extern/metis/libmetis/compress", "extern/metis/libmetis/contig", "extern/metis/libmetis/refine",
        "extern/metis/libmetis/balance", "extern/metis/libmetis/fm", "extern/metis/libmetis/initpart",
        "extern/metis/libmetis/separator", "extern/metis/libmetis/sfm", "extern/metis/libmetis/srefine",
        "extern/metis/libmetis/mmd", "extern/metis/libmetis/ometis",
    }
    pcall(dofile("tests/load.lua"), unpack(METIS))
end
local function metisReady() return H.metis and H.metis.METIS_NodeND and H.metis.METIS_SetDefaultOptions end

local report = os.getenv("FACTORHIGHS_REPORT")
local worst = {}
local function note(kind, value)
    if LibILP.highs.isnan(value) then value = math.huge end
    if not worst[kind] or value > worst[kind] then worst[kind] = value end
end

local function requireLoaded()
    if not loaded then error("the FactorHighs files do not load: " .. tostring(loadProblem), 0) end
end

--------------------------------------------------------------------------
-- A reference BLAS (column-major CBLAS, a C pointer as a table and an offset),
-- for while H.blas is not there
--------------------------------------------------------------------------
local refblas = {}
do
    local CblasNoTrans, CblasUpper, CblasUnit, CblasLeft = 111, 121, 132, 141
    function refblas.daxpy(n, a, x, ox, incx, y, oy, incy)
        for i = 0, n - 1 do y[oy + i * incy] = y[oy + i * incy] + a * x[ox + i * incx] end
    end
    function refblas.dcopy(n, x, ox, incx, y, oy, incy)
        for i = 0, n - 1 do y[oy + i * incy] = x[ox + i * incx] end
    end
    function refblas.dscal(n, a, x, ox, incx)
        for i = 0, n - 1 do x[ox + i * incx] = a * x[ox + i * incx] end
    end
    function refblas.dswap(n, x, ox, incx, y, oy, incy)
        for i = 0, n - 1 do
            x[ox + i * incx], y[oy + i * incy] = y[oy + i * incy], x[ox + i * incx]
        end
    end
    function refblas.dgemv(order, trans, m, n, alpha, A, oA, lda, x, ox, incx, beta, y, oy, incy)
        assert(order == 102)
        local leny, lenx = m, n
        if trans ~= CblasNoTrans then leny, lenx = n, m end
        for i = 0, leny - 1 do
            local sum = 0.0
            for j = 0, lenx - 1 do
                local a = trans == CblasNoTrans and A[oA + i + j * lda] or A[oA + j + i * lda]
                sum = sum + a * x[ox + j * incx]
            end
            local yi = oy + i * incy
            y[yi] = (beta == 0 and 0 or beta * y[yi]) + alpha * sum
        end
    end
    function refblas.dtrsv(order, uplo, trans, diag, n, A, oA, lda, x, ox, incx)
        assert(order == 102)
        local function a(i, j)
            if trans == CblasNoTrans then return A[oA + i + j * lda] end
            return A[oA + j + i * lda]
        end
        -- op(A) is upper triangular if (U and N) or (L and T)
        local upper = (uplo == CblasUpper) == (trans == CblasNoTrans)
        if upper then
            for i = n - 1, 0, -1 do
                local sum = x[ox + i * incx]
                for j = i + 1, n - 1 do sum = sum - a(i, j) * x[ox + j * incx] end
                if diag ~= CblasUnit then sum = sum / a(i, i) end
                x[ox + i * incx] = sum
            end
        else
            for i = 0, n - 1 do
                local sum = x[ox + i * incx]
                for j = 0, i - 1 do sum = sum - a(i, j) * x[ox + j * incx] end
                if diag ~= CblasUnit then sum = sum / a(i, i) end
                x[ox + i * incx] = sum
            end
        end
    end
    function refblas.dger(order, m, n, alpha, x, ox, incx, y, oy, incy, A, oA, lda)
        assert(order == 102)
        for j = 0, n - 1 do
            local yj = alpha * y[oy + j * incy]
            for i = 0, m - 1 do
                A[oA + i + j * lda] = A[oA + i + j * lda] + x[ox + i * incx] * yj
            end
        end
    end
    function refblas.dgemm(order, ta, tb, m, n, k, alpha, A, oA, lda, B, oB, ldb, beta, C, oC, ldc)
        assert(order == 102)
        for j = 0, n - 1 do
            for i = 0, m - 1 do
                local sum = 0.0
                for l = 0, k - 1 do
                    local a = ta == CblasNoTrans and A[oA + i + l * lda] or A[oA + l + i * lda]
                    local b = tb == CblasNoTrans and B[oB + l + j * ldb] or B[oB + j + l * ldb]
                    sum = sum + a * b
                end
                local c = oC + i + j * ldc
                C[c] = (beta == 0 and 0 or beta * C[c]) + alpha * sum
            end
        end
    end
    function refblas.dtrsm(order, side, uplo, transa, diag, m, n, alpha, A, oA, lda, B, oB, ldb)
        assert(order == 102 and side == CblasLeft)
        for j = 0, n - 1 do
            for i = 0, m - 1 do B[oB + i + j * ldb] = alpha * B[oB + i + j * ldb] end
            refblas.dtrsv(order, uplo, transa, diag, m, A, oA, lda, B, oB + j * ldb, 1)
        end
    end
    function refblas.dsyrk() error("reference BLAS: dsyrk is not used by FactorHighs") end
    function refblas.dtpsv() error("reference BLAS: dtpsv is not used by FactorHighs") end
end

-- runs fn with H.blas, the reference one if the port's is not there
local function withBlas(fn)
    local own = rawget(H, "blas")
    if not own then H.blas = refblas end
    local ok, problem = pcall(fn)
    if not own then H.blas = nil end
    if not ok then error(problem, 0) end
end

--------------------------------------------------------------------------
-- Matrices, as HiPO gives them: the lower triangle by columns, diagonal first
--------------------------------------------------------------------------
-- from a table of columns: cols[j] = { [i] = value } for i >= j (j's diagonal always there)
local function toLower(n, cols)
    local ptr, rows, vals = H.vecNew(n + 1, 0), H.vec(), H.vec()
    for j = 0, n - 1 do
        ptr[j] = rows.n
        local list = {}
        for i in pairs(cols[j]) do if i ~= j then list[#list + 1] = i end end
        table.sort(list)
        H.vecPush(rows, j)
        H.vecPush(vals, cols[j][j] or 0.0)
        for _, i in ipairs(list) do
            H.vecPush(rows, i)
            H.vecPush(vals, cols[j][i])
        end
    end
    ptr[n] = rows.n
    return { n = n, nz = rows.n, ptr = ptr, rows = rows, vals = vals }
end

local function emptyCols(n)
    local cols = {}
    for j = 0, n - 1 do cols[j] = {} end
    return cols
end

local function addSym(cols, i, j, value)
    if i < j then i, j = j, i end
    cols[j][i] = (cols[j][i] or 0) + value
end

-- random sparse m x n matrix with an identity in its first m columns (full row rank)
local function randomA(random, m, n, density)
    local A = {} -- A[i] = { [j] = value }
    for i = 0, m - 1 do A[i] = { [i] = 1.0 + random:fraction() } end
    for i = 0, m - 1 do
        for j = m, n - 1 do
            if random:fraction() < density then A[i][j] = 2 * random:fraction() - 1 end
        end
    end
    return A
end

local function randomD(random, n)
    local D = {}
    for j = 0, n - 1 do D[j] = 0.1 + 10 * random:fraction() end
    return D
end

-- normal equations A*D*A^T (m x m)
local function normalEquations(m, n, A, D)
    local cols = emptyCols(m)
    for i = 0, m - 1 do cols[i][i] = 0.0 end
    -- by columns of A
    local byCol = {}
    for i = 0, m - 1 do
        for j, v in pairs(A[i]) do
            byCol[j] = byCol[j] or {}
            byCol[j][#byCol[j] + 1] = { i, v }
        end
    end
    for j = 0, n - 1 do
        local list = byCol[j] or {}
        for a = 1, #list do
            for b = a, #list do
                local ia, va, ib, vb = list[a][1], list[a][2], list[b][1], list[b][2]
                if ia == ib then
                    cols[ia][ia] = cols[ia][ia] + va * D[j] * vb
                else
                    addSym(cols, ia, ib, va * D[j] * vb)
                end
            end
        end
    end
    return toLower(m, cols)
end

-- augmented system [-D A^T; A reg*I] ((n + m) x (n + m))
local function augmentedSystem(m, n, A, D, reg)
    local cols = emptyCols(n + m)
    for j = 0, n - 1 do cols[j][j] = -D[j] end
    for i = 0, m - 1 do
        cols[n + i][n + i] = reg
        for j, v in pairs(A[i]) do cols[j][n + i] = v end
    end
    return toLower(n + m, cols)
end

local function laplacian(k)
    local n = k * k
    local cols = emptyCols(n)
    for r = 0, k - 1 do
        for c = 0, k - 1 do
            local j = r * k + c
            cols[j][j] = 4.0
            if c + 1 < k then cols[j][j + 1] = -1.0 end
            if r + 1 < k then cols[j][j + k] = -1.0 end
        end
    end
    return toLower(n, cols)
end

local function diagonal(random, n)
    local cols = emptyCols(n)
    for j = 0, n - 1 do
        local value = 0.5 + random:fraction()
        if random:fraction() < 0.4 then value = -value end
        cols[j][j] = value
    end
    return toLower(n, cols)
end

-- dense B*B^T + n*I
local function dense(random, n)
    local B = {}
    for i = 0, n - 1 do
        B[i] = {}
        for k = 0, n - 1 do B[i][k] = 2 * random:fraction() - 1 end
    end
    local cols = emptyCols(n)
    for j = 0, n - 1 do
        for i = j, n - 1 do
            local sum = 0.0
            for k = 0, n - 1 do sum = sum + B[i][k] * B[j][k] end
            if i == j then sum = sum + n end
            cols[j][i] = sum
        end
    end
    return toLower(n, cols)
end

-- full dense copy (M[i][j], both triangles)
local function toDense(M, shift)
    local F = {}
    for i = 0, M.n - 1 do
        F[i] = {}
        for j = 0, M.n - 1 do F[i][j] = 0.0 end
    end
    for j = 0, M.n - 1 do
        for el = M.ptr[j], M.ptr[j + 1] - 1 do
            local i = M.rows[el]
            F[i][j] = F[i][j] + M.vals[el]
            if i ~= j then F[j][i] = F[j][i] + M.vals[el] end
        end
    end
    if shift then
        for i = 0, M.n - 1 do F[i][i] = F[i][i] + shift[i] end
    end
    return F
end

-- dense Gaussian elimination with partial pivoting: solves F x = b
local function denseSolve(F, b, n)
    local a = {}
    for i = 0, n - 1 do
        a[i] = {}
        for j = 0, n - 1 do a[i][j] = F[i][j] end
        a[i][n] = b[i]
    end
    for k = 0, n - 1 do
        local p, best = k, math.abs(a[k][k])
        for i = k + 1, n - 1 do
            if math.abs(a[i][k]) > best then p, best = i, math.abs(a[i][k]) end
        end
        a[k], a[p] = a[p], a[k]
        for i = k + 1, n - 1 do
            local f = a[i][k] / a[k][k]
            if f ~= 0 then
                for j = k, n do a[i][j] = a[i][j] - f * a[k][j] end
            end
        end
    end
    local x = {}
    for i = n - 1, 0, -1 do
        local sum = a[i][n]
        for j = i + 1, n - 1 do sum = sum - a[i][j] * x[j] end
        x[i] = sum / a[i][i]
    end
    return x
end

local function norm(v, n, offset)
    local s = 0.0
    for i = 0, n - 1 do s = s + v[(offset or 0) + i] ^ 2 end
    return math.sqrt(s)
end

-- relative residual |F x - b| / |b| and relative error |x - x_ref| / |x_ref|
local function errors(F, x, offset, b, xref, n)
    local r, e = 0.0, 0.0
    for i = 0, n - 1 do
        local sum = 0.0
        for j = 0, n - 1 do sum = sum + F[i][j] * x[offset + j] end
        r = r + (sum - b[i]) ^ 2
        e = e + (x[offset + i] - xref[i]) ^ 2
    end
    local nb, nx = norm(b, n), norm(xref, n)
    return math.sqrt(r) / (nb > 0 and nb or 1), math.sqrt(e) / (nx > 0 and nx or 1)
end

--------------------------------------------------------------------------
-- Orderings
--------------------------------------------------------------------------
local function natural(n)
    local perm = H.vecNew(n, 0)
    for i = 0, n - 1 do perm[i] = i end
    return perm
end

local orderings = {
    { name = "natural", make = function(M) return natural(M.n) end },
    { name = "reversed", make = function(M)
        local perm = H.vecNew(M.n, 0)
        for i = 0, M.n - 1 do perm[i] = M.n - 1 - i end
        return perm
    end },
    { name = "random", make = function(M, random)
        local perm = natural(M.n)
        random:shuffle(perm, M.n)
        return perm
    end },
}
-- the orderings of extern/, when they are there (through FHsolver, as the IPM calls them)
local function externOrderings()
    local list = {}
    if H.amd then
        list[#list + 1] = { name = "amd", make = function(M, random, FH)
            local perm = H.vecNew(M.n, 0)
            REQUIRE(FH:reorderAmd(M.n, M.nz, M.rows, M.ptr, perm, false) == 0)
            return perm
        end }
    end
    if metisReady() then
        list[#list + 1] = { name = "metis", make = function(M, random, FH)
            local perm = H.vecNew(M.n, 0)
            REQUIRE(FH:reorderMetis(M.n, M.nz, M.rows, M.ptr, perm, false, 0) == 0)
            return perm
        end }
    end
    if H.rcm then
        list[#list + 1] = { name = "rcm", make = function(M, random, FH)
            local perm = H.vecNew(M.n, 0)
            REQUIRE(FH:reorderRcm(M.n, M.nz, M.rows, M.ptr, perm, false) == 0)
            return perm
        end }
    end
    return list
end

--------------------------------------------------------------------------
-- The check of one matrix with one setting
--------------------------------------------------------------------------
-- spec: M, signs, inertia {pos, neg, zero} or nil, tol, nb, pivoting, parallel, perm
local function check(spec, random, label)
    local M = spec.M
    local n = M.n
    local FH = H.Hipo.FHsolver.new()
    if spec.nb then FH:setBlockSize(spec.nb) end
    if spec.pivoting ~= nil then FH:setPivoting(spec.pivoting) end
    if spec.parallel then
        FH:setParallel(true, true)
        FH:setParallelSolve(true, true, true)
    end
    if spec.reg then FH:setRegularisation(spec.reg[1], spec.reg[2]) end
    local S = H.Hipo.Symbolic.new()
    local perm = spec.ordering.make(M, random, FH)
    local status = FH:analyse(S, n, M.nz, M.rows, M.ptr, spec.signs, perm)
    REQUIRE(status == 0, label .. ": analyse " .. tostring(status))
    REQUIRE(not S:empty() or n == 0)
    REQUIRE(S:size() == n)

    local function factoriseAndCheck(vals, what)
        local V = { n = n, nz = M.nz, ptr = M.ptr, rows = M.rows, vals = vals }
        status = FH:factorise(S, n, M.nz, M.rows, M.ptr, vals)
        REQUIRE(status == 0, label .. what .. ": factorise " .. tostring(status))

        -- regularisation applied
        local reg = H.vecNew(n, 0.0)
        FH:getRegularisation(reg)
        local shift = nil
        if spec.reg then
            -- as the code does: the pivot gets the static regularisation twice
            -- (staticReg in blockBunchKaufman or in the no-pivoting branch, and
            -- again in denseFactK), and the record holds it once
            shift = {}
            for i = 0, n - 1 do shift[i] = 2 * reg[i] end
        end
        local F = toDense(V, shift)

        -- right-hand sides: several at once, and one by one
        local k = 3
        local x = H.vecNew(k * n, 0.0)
        local bs, refs = {}, {}
        for r = 0, k - 1 do
            local b = {}
            for i = 0, n - 1 do
                b[i] = 2 * random:fraction() - 1
                x[r * n + i] = b[i]
            end
            bs[r] = b
            refs[r] = denseSolve(F, b, n)
        end
        local single = H.vecNew(n, 0.0)
        for i = 0, n - 1 do single[i] = bs[0][i] end
        REQUIRE(FH:solve(x, k) == 0)
        REQUIRE(FH:solve(single) == 0)
        for r = 0, k - 1 do
            local residual, err = errors(F, x, r * n, bs[r], refs[r], n)
            note(spec.label .. " residual", residual)
            note(spec.label .. " error", err)
            note("orderings: " .. spec.ordering.name, 0)
            local two = 0
            for _, p in ipairs({ FH.N_.pivot_2x2_ }) do
                for sn = 0, p.n - 1 do
                    for i = 0, p[sn].n - 1 do if p[sn][i] ~= 0 then two = two + 1 end end
                end
            end
            note("2x2 pivots in one factorisation, " .. spec.label, two)
            CHECK(residual < spec.tol, ("%s%s: residual %.3g, rhs %d"):format(label, what, residual, r))
            CHECK(err < spec.tol * 1e3, ("%s%s: error %.3g, rhs %d"):format(label, what, err, r))
        end
        for i = 0, n - 1 do
            CHECK(single[i] == x[i], label .. what .. ": one rhs differs from the first of three")
        end
        if spec.reg then
            -- and not M + diag(reg), the regularisation counted once
            local once = {}
            for i = 0, n - 1 do once[i] = reg[i] end
            local G = toDense(V, once)
            local residual_once = errors(G, x, 0, bs[0], refs[0], n)
            local residual_twice = errors(F, x, 0, bs[0], refs[0], n)
            CHECK(residual_once > 1e3 * residual_twice,
                ("%s%s: residual against M + reg %.3g, against M + 2 reg %.3g"):format(label, what, residual_once,
                    residual_twice))
        end

        -- the solve in three steps gives the same
        local y = H.vecNew(n, 0.0)
        for i = 0, n - 1 do y[i] = bs[1][i] end
        REQUIRE(FH:forwardSolve(y) == 0)
        REQUIRE(FH:diagSolve(y) == 0)
        REQUIRE(FH:backwardSolve(y) == 0)
        local diff = 0.0
        for i = 0, n - 1 do diff = math.max(diff, math.abs(y[i] - x[n + i])) end
        CHECK(diff <= 1e-14 * (1 + norm(y, n)), label .. what .. ": three-step solve differs by " .. diff)

        -- inertia
        if spec.inertia then
            local pos, neg, zero = FH:inertia()
            CHECK(pos == spec.inertia[1] and neg == spec.inertia[2] and zero == spec.inertia[3],
                ("%s%s: inertia %s %s %s, expected %d %d %d"):format(label, what, tostring(pos), tostring(neg),
                    tostring(zero), spec.inertia[1], spec.inertia[2], spec.inertia[3]))
        end
        return reg
    end

    local reg = factoriseAndCheck(M.vals, "")
    if spec.reg then
        -- what is recorded: +reg_p for a pivot whose expected sign is positive,
        -- -reg_d for a negative one (staticReg); the header of FactorHighs.h
        -- says the other way round (-reg_p for negative, +reg_d for positive)
        -- (to rounding: the record is the pivot after, minus the pivot before)
        local maxdev = 0.0
        for i = 0, n - 1 do
            local expected = spec.signs[i] > 0 and spec.reg[1] or -spec.reg[2]
            maxdev = math.max(maxdev, math.abs(reg[i] - expected) / math.abs(expected))
        end
        CHECK(maxdev <= 1e-6, label .. ": recorded regularisation differs (relative) by " .. maxdev)
    elseif not spec.allowDynamic then
        for i = 0, n - 1 do CHECK(reg[i] == 0, label .. ": regularisation recorded without any set") end
    end

    -- refactorisation with new values on the same symbolic structure
    if spec.revalue then
        local vals = spec.revalue(random)
        factoriseAndCheck(vals, " (refactorised)")
    end
end

-- the settings each matrix is checked with
local function settings()
    return {
        { nb = nil, pivoting = true },
        { nb = 4, pivoting = true },
        { nb = 3, pivoting = false },
        { nb = 5, pivoting = true, parallel = true },
    }
end

local function runAll(name, specs)
    requireLoaded()
    withBlas(function()
        local random = H.HighsRandom.new(7)
        local all = {}
        for _, o in ipairs(orderings) do all[#all + 1] = o end
        for _, o in ipairs(externOrderings()) do all[#all + 1] = o end
        for _, spec in ipairs(specs) do
            for _, o in ipairs(all) do
                for _, s in ipairs(settings()) do
                    local run = {}
                    for key, value in pairs(spec) do run[key] = value end
                    for key, value in pairs(s) do run[key] = value end
                    run.ordering = o
                    check(run, random, ("%s n=%d %s nb=%s piv=%s%s"):format(spec.label, spec.M.n, o.name,
                        tostring(s.nb or 128), tostring(s.pivoting), s.parallel and " parallel" or ""))
                end
            end
        end
    end)
end

local function signsOf(n, value)
    local signs = H.vecNew(n, value)
    return signs
end

--------------------------------------------------------------------------
-- Cases
--------------------------------------------------------------------------
TEST_CASE("factorhighs-normal-equations", "[factorhighs]", function()
    local random = H.HighsRandom.new(11)
    local specs = {}
    for _, size in ipairs({ { 1, 2 }, { 5, 9 }, { 20, 45 }, { 60, 130 } }) do
        local m, n = size[1], size[2]
        local A = randomA(random, m, n, 4 / n)
        local M = normalEquations(m, n, A, randomD(random, n))
        specs[#specs + 1] = {
            label = "NE", M = M, signs = signsOf(m, 1), inertia = { m, 0, 0 }, tol = 1e-10,
            revalue = function(r) return normalEquations(m, n, A, randomD(r, n)).vals end,
        }
    end
    runAll("NE", specs)
end)

TEST_CASE("factorhighs-augmented-system", "[factorhighs]", function()
    local random = H.HighsRandom.new(12)
    local specs = {}
    for _, size in ipairs({ { 1, 2 }, { 4, 7 }, { 15, 40 }, { 40, 100 } }) do
        local m, n = size[1], size[2]
        local A = randomA(random, m, n, 4 / n)
        local M = augmentedSystem(m, n, A, randomD(random, n), 1e-8)
        local signs = H.vecNew(n + m, -1)
        for i = 0, m - 1 do signs[n + i] = 1 end
        specs[#specs + 1] = {
            -- the (2,2) block is 1e-8: orderings that pivot on it first (reversed)
            -- have growth of about 1/1e-8, and residuals of 1e-8 relative
            label = "AS", M = M, signs = signs, inertia = { m, n, 0 }, tol = 1e-7,
            revalue = function(r) return augmentedSystem(m, n, A, randomD(r, n), 1e-8).vals end,
        }
    end
    runAll("AS", specs)
end)

TEST_CASE("factorhighs-laplacian", "[factorhighs]", function()
    local specs = {}
    for _, k in ipairs({ 1, 3, 8, 13 }) do
        local M = laplacian(k)
        specs[#specs + 1] = {
            label = "Laplacian", M = M, signs = signsOf(M.n, 1), inertia = { M.n, 0, 0 }, tol = 1e-11,
            revalue = function(r)
                local vals = H.vecCopy(M.vals)
                for j = 0, M.n - 1 do vals[M.ptr[j]] = vals[M.ptr[j]] + r:fraction() end
                return vals
            end,
        }
    end
    runAll("Laplacian", specs)
end)

TEST_CASE("factorhighs-diagonal-and-dense", "[factorhighs]", function()
    local random = H.HighsRandom.new(13)
    local specs = {}
    for _, n in ipairs({ 1, 6, 40 }) do
        local M = diagonal(random, n)
        local neg = 0
        local signs = H.vecNew(n, 0)
        for j = 0, n - 1 do if M.vals[M.ptr[j]] < 0 then neg = neg + 1 end end
        specs[#specs + 1] = {
            label = "diagonal (signs unknown)", M = M, signs = signs, inertia = { n - neg, neg, 0 }, tol = 1e-14,
        }
    end
    for _, n in ipairs({ 2, 12, 35, 140 }) do
        local M = dense(random, n)
        specs[#specs + 1] = {
            label = "dense", M = M, signs = signsOf(n, 1), inertia = { n, 0, 0 }, tol = 1e-11,
            revalue = function(r) return dense(r, n).vals end,
        }
    end
    runAll("diagonal and dense", specs)
end)

-- [eps*I B; B^T -eps*I] with B = I + random: eigenvalues +-sqrt(sigma^2 + eps^2),
-- so the inertia is (k, k, 0); the small diagonal makes Bunch-Kaufman take 2x2 pivots
local function saddle(random, k, eps, density)
    local cols = emptyCols(2 * k)
    for j = 0, k - 1 do
        cols[j][j] = eps
        cols[k + j][k + j] = -eps
        cols[j][k + j] = 1.0 + random:fraction()
        for i = 0, k - 1 do
            if i ~= j and random:fraction() < density then cols[j][k + i] = 2 * random:fraction() - 1 end
        end
    end
    return toLower(2 * k, cols)
end

TEST_CASE("factorhighs-indefinite-2x2-pivots", "[factorhighs]", function()
    local random = H.HighsRandom.new(15)
    local specs = {}
    for _, k in ipairs({ 1, 3, 10, 30 }) do
        local M = saddle(random, k, 1e-6, 0.5)
        specs[#specs + 1] = {
            -- pivoting is only within a diagonal block of a supernode: a pivot of
            -- 1e-6 whose partner is in another block stays, residuals reach 1e-8
            label = "saddle (signs unknown)", M = M, signs = signsOf(2 * k, 0), inertia = { k, k, 0 }, tol = 1e-7,
            revalue = function(r)
                local vals = H.vecCopy(M.vals)
                for el = 0, vals.n - 1 do vals[el] = vals[el] * (0.5 + r:fraction()) end
                return vals
            end,
        }
        local signs = H.vecNew(2 * k, 1)
        for i = k, 2 * k - 1 do signs[i] = -1 end
        specs[#specs + 1] = {
            label = "saddle (signs known)", M = M, signs = signs, inertia = { k, k, 0 }, tol = 1e-7,
        }
    end
    runAll("saddle", specs)
    -- the 2x2 branch of the kernel, the solves and the inertia ran
    CHECK((worst["2x2 pivots in one factorisation, saddle (signs unknown)"] or 0) > 0)
end)

TEST_CASE("factorhighs-static-regularisation", "[factorhighs]", function()
    local random = H.HighsRandom.new(14)
    local specs = {}
    local L = laplacian(6)
    specs[#specs + 1] = {
        label = "Laplacian regularised", M = L, signs = signsOf(L.n, 1), inertia = { L.n, 0, 0 }, tol = 1e-11,
        reg = { 1e-3, 2e-3 },
    }
    local m, n = 12, 30
    local A = randomA(random, m, n, 0.15)
    local M = augmentedSystem(m, n, A, randomD(random, n), 0.0)
    local signs = H.vecNew(n + m, -1)
    for i = 0, m - 1 do signs[n + i] = 1 end
    specs[#specs + 1] = {
        label = "AS regularised", M = M, signs = signs, inertia = { m, n, 0 }, tol = 1e-9, reg = { 1e-4, 3e-4 },
        revalue = function(r) return augmentedSystem(m, n, A, randomD(r, n), 0.0).vals end,
    }
    runAll("regularisation", specs)
end)

TEST_CASE("factorhighs-symbolic-and-one-indexing", "[factorhighs]", function()
    requireLoaded()
    withBlas(function()
        local L = laplacian(5)
        local n = L.n
        -- the same matrix with one-based indices, through iperm and the C interface
        local rows1, ptr1 = H.vecCopy(L.rows), H.vecCopy(L.ptr)
        for i = 0, rows1.n - 1 do rows1[i] = rows1[i] + 1 end
        for i = 0, ptr1.n - 1 do ptr1[i] = ptr1[i] + 1 end
        local perm1 = H.vecNew(n, 0)
        for i = 0, n - 1 do perm1[i] = n - i end
        local FH = H.FactorHighs_create()
        local S = H.FactorHighs_symbolic_create()
        H.FactorHighs_setOneIndexing(FH, 1)
        H.FactorHighs_setLogging(FH, 0)
        REQUIRE(H.FactorHighs_analyse(FH, S, n, L.nz, rows1, ptr1, signsOf(n, 1), perm1) == 0)
        H.FactorHighs_symbolic_print(FH, S, 1)
        REQUIRE(H.FactorHighs_factorise(FH, S, n, L.nz, rows1, ptr1, L.vals) == 0)
        local ip = H.vecNew(n, 0)
        H.FactorHighs_iperm(FH, S, ip)
        local seen = {}
        for i = 0, n - 1 do
            CHECK(ip[i] >= 1 and ip[i] <= n)
            seen[ip[i]] = true
        end
        for i = 1, n do CHECK(seen[i]) end
        local x = H.vecNew(n, 1.0)
        REQUIRE(H.FactorHighs_solve(FH, x, 1) == 0)
        local F = toDense(L)
        local b = {}
        for i = 0, n - 1 do b[i] = 1.0 end
        local residual = errors(F, x, 0, b, denseSolve(F, b, n), n)
        note("residual", residual)
        CHECK(residual < 1e-12)
        local pos, neg, zero = H.FactorHighs_inertia(FH, 1e-16)
        CHECK(pos == n and neg == 0 and zero == 0)
        -- the symbolic object can be copied, as the IPM does (std::vector<Symbolic>(k, S))
        local copy = S:copy()
        CHECK(copy:nz() == S:nz() and copy:sn() == S:sn() and copy:flops() == S:flops())
        CHECK(H.vecEqual(copy:iperm(), S:iperm()))
        CHECK(copy:fillin() >= 1)
        H.FactorHighs_destroy(FH)
        H.FactorHighs_symbolic_destroy(S)
    end)
    if report then
        for kind, value in pairs(worst) do print(("FactorHighs: largest %s %.3g"):format(kind, value)) end
    end
end)
