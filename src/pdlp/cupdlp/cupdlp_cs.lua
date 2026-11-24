-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/cupdlp/cupdlp_cs.c and cupdlp_cs.h, HiGHS 1.16.0. MIT licence.
--
-- CSparse routines (after Tim Davis's SuiteSparse) for the sparse matrices
-- of cuPDLP-C. A cupdlp_dcs is a table { nzmax, m, n, p, i, x, nz } with p,
-- i and x vectors (x nil when there are no values). The memory wrappers
-- make, resize and drop vectors; allocation does not fail. cupdlp_dcs_print
-- writes nothing (no output in the port) and returns as the original does.
local H = LibILP.highs

H.cupdlp = H.cupdlp or {}
local C = H.cupdlp

local vecNew, vecResize = H.vecNew, H.vecResize
local math_abs = math.abs

local function MAX(a, b) if a > b then return a end return b end

local function IS_CSC(A) return A and A.nz == -1 end
local function IS_TRIPLET(A) return A and A.nz >= 0 end
C.IS_CSC = IS_CSC
C.IS_TRIPLET = IS_TRIPLET

-- void *cupdlp_dcs_malloc(int n, size_t size): the size of an entry is dropped
function C.cupdlp_dcs_malloc(n) return vecNew(MAX(n, 1), 0) end

-- wrapper for calloc
function C.cupdlp_dcs_calloc(n) return vecNew(MAX(n, 1), 0) end

-- wrapper for free
function C.cupdlp_dcs_free(p) return nil end

-- wrapper for realloc: returns p and ok
function C.cupdlp_dcs_realloc(p, n)
    vecResize(p, MAX(n, 1), 0)
    return p, 1
end

function C.cupdlp_dcs_spalloc(m, n, nzmax, values, triplet)
    local A = {} -- allocate the cupdlp_dcs struct
    A.m = m -- define dimensions and nzmax
    A.n = n
    nzmax = MAX(nzmax, 1)
    A.nzmax = nzmax
    A.nz = (triplet ~= 0) and 0 or -1 -- allocate triplet or comp.col
    A.p = C.cupdlp_dcs_malloc((triplet ~= 0) and nzmax or n + 1)
    A.i = C.cupdlp_dcs_malloc(nzmax)
    A.x = (values ~= 0) and C.cupdlp_dcs_malloc(nzmax) or nil
    return A
end

-- change the max # of entries sparse matrix
function C.cupdlp_dcs_sprealloc(A, nzmax)
    local ok, oki, okj, okx = 0, 0, 1, 1
    if not A then return 0 end
    if nzmax <= 0 then nzmax = IS_CSC(A) and A.p[A.n] or A.nz end
    nzmax = MAX(nzmax, 1)
    A.i, oki = C.cupdlp_dcs_realloc(A.i, nzmax)
    if IS_TRIPLET(A) then A.p, okj = C.cupdlp_dcs_realloc(A.p, nzmax) end
    if A.x then A.x, okx = C.cupdlp_dcs_realloc(A.x, nzmax) end
    ok = (oki ~= 0 and okj ~= 0 and okx ~= 0) and 1 or 0
    if ok ~= 0 then A.nzmax = nzmax end
    return ok
end

-- free a sparse matrix
function C.cupdlp_dcs_spfree(A)
    return nil
end

-- free workspace and return a sparse matrix result
function C.cupdlp_dcs_done(Cm, w, x, ok)
    if ok ~= 0 then return Cm end
    return nil
end

function C.cupdlp_dcs_cumsum(p, c, n)
    local nz, nz2 = 0, 0
    if not p or not c then return -1 end -- check inputs
    for i = 0, n - 1 do
        p[i] = nz
        nz = nz + c[i]
        nz2 = nz2 + c[i] -- also in double to avoid int overflow
        c[i] = p[i] -- also copy p[0..n-1] back into c[0..n-1]
    end
    p[n] = nz
    return nz2 -- return sum (c [0..n-1])
end

-- add an entry to a triplet matrix; return 1 if ok, 0 otherwise
function C.cupdlp_dcs_entry(T, i, j, x)
    if not IS_TRIPLET(T) or i < 0 or j < 0 then return 0 end -- check inputs
    if T.nz >= T.nzmax and C.cupdlp_dcs_sprealloc(T, 2 * T.nzmax) == 0 then return 0 end
    if T.x then T.x[T.nz] = x end
    T.i[T.nz] = i
    T.p[T.nz] = j
    T.nz = T.nz + 1
    T.m = MAX(T.m, i + 1)
    T.n = MAX(T.n, j + 1)
    return 1
end

function C.cupdlp_dcs_compress(T)
    if not IS_TRIPLET(T) then return nil end -- check inputs
    local m = T.m
    local n = T.n
    local Ti = T.i
    local Tj = T.p
    local Tx = T.x
    local nz = T.nz
    local Cm = C.cupdlp_dcs_spalloc(m, n, nz, Tx and 1 or 0, 0) -- allocate result
    local w = C.cupdlp_dcs_calloc(n) -- get workspace
    local Cp = Cm.p
    local Ci = Cm.i
    local Cx = Cm.x
    for k = 0, nz - 1 do w[Tj[k]] = w[Tj[k]] + 1 end -- column counts
    C.cupdlp_dcs_cumsum(Cp, w, n) -- column pointers
    for k = 0, nz - 1 do
        local p = w[Tj[k]]
        w[Tj[k]] = p + 1
        Ci[p] = Ti[k] -- A(i,j) is the pth entry in C
        if Cx then Cx[p] = Tx[k] end
    end
    return C.cupdlp_dcs_done(Cm, w, nil, 1) -- success; free w and return C
end

function C.cupdlp_dcs_norm(A)
    local nrm = 0
    if not IS_CSC(A) or not A.x then return -1 end -- check inputs
    local n = A.n
    local Ap = A.p
    local Ax = A.x
    for j = 0, n - 1 do
        local s = 0
        for p = Ap[j], Ap[j + 1] - 1 do s = s + math_abs(Ax[p]) end
        nrm = MAX(nrm, s)
    end
    return nrm
end

-- Prints nothing (no output in the port); the return values are the original's
function C.cupdlp_dcs_print(A, brief)
    if not A then return 0 end
    return 1
end

function C.cupdlp_dcs_transpose(A, values)
    if not IS_CSC(A) then return nil end -- check inputs
    local m = A.m
    local n = A.n
    local Ap = A.p
    local Ai = A.i
    local Ax = A.x
    local Cm = C.cupdlp_dcs_spalloc(n, m, Ap[n], (values ~= 0 and Ax) and 1 or 0, 0) -- allocate result
    local w = vecNew(m, 0) -- get workspace (cupdlp_calloc)
    local Cp = Cm.p
    local Ci = Cm.i
    local Cx = Cm.x
    for p = 0, Ap[n] - 1 do w[Ai[p]] = w[Ai[p]] + 1 end -- row counts
    C.cupdlp_dcs_cumsum(Cp, w, m) -- row pointers
    for j = 0, n - 1 do
        for p = Ap[j], Ap[j + 1] - 1 do
            local q = w[Ai[p]]
            w[Ai[p]] = q + 1
            Ci[q] = j -- place A(i,j) as entry C(j,i)
            if Cx then Cx[q] = Ax[p] end
        end
    end
    return C.cupdlp_dcs_done(Cm, w, nil, 1) -- success; free w and return C
end
