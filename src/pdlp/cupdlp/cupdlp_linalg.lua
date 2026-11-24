-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/pdlp/cupdlp/cupdlp_linalg.c and cupdlp_linalg.h, HiGHS 1.16.0. MIT licence.
--
-- The linear algebra of cuPDLP-C, CPU build (USE_MY_BLAS).
--
-- Calling conventions of this file:
--   * Where C passes a pointer into an array (x + k), the Lua function takes
--     the array and the offset k as an extra last argument `off` (0 if
--     omitted): cupdlp_projNeg(x, len, off), cupdlp_projPos(x, len, off),
--     cupdlp_projSamelb/ub, cupdlp_projSameLowerBound/UpperBound, GenNorm,
--     twoNorm, infNorm, nrm2, nrminf.
--   * A scalar C returns through a pointer is returned, after the declared
--     return value: `local _, res = cupdlp_dot(w, n, x, y)`;
--     `res = cupdlp_twoNormSquared(w, n, x)` (a void function).
--   * The incx/incy arguments of the BLAS-like functions are kept; they are 1.
local H = LibILP.highs

H.cupdlp = H.cupdlp or {}
local C = H.cupdlp

local math_abs, math_sqrt = math.abs, math.sqrt
local INFINITY = math.huge

-- The function `ScatterCol` performs a scatter operation on a specific
-- column of a matrix.
function C.ScatterCol(w, iCol, multiplier, target)
    local matrix = w.problem.data.csc_matrix
    local colMatBeg, colMatIdx, colMatElem = matrix.colMatBeg, matrix.colMatIdx, matrix.colMatElem
    for p = colMatBeg[iCol], colMatBeg[iCol + 1] - 1 do
        local i = colMatIdx[p]
        target[i] = target[i] + colMatElem[p] * multiplier
    end
end

function C.ScatterRow(w, iRow, multiplier, target)
    local matrix = w.problem.data.csr_matrix
    local rowMatBeg, rowMatIdx, rowMatElem = matrix.rowMatBeg, matrix.rowMatIdx, matrix.rowMatElem
    for p = rowMatBeg[iRow], rowMatBeg[iRow + 1] - 1 do
        local j = rowMatIdx[p]
        target[j] = target[j] + rowMatElem[p] * multiplier
    end
end

function C.AxCPU(w, ax, x)
    local lp = w.problem
    -- memset(ax, 0, ...)
    for i = 0, lp.data.nRows - 1 do ax[i] = 0 end
    local ScatterCol = C.ScatterCol
    for iCol = 0, lp.data.nCols - 1 do
        ScatterCol(w, iCol, x[iCol], ax)
    end
end

function C.ATyCPU(w, aty, y)
    local lp = w.problem
    for j = 0, lp.data.nCols - 1 do aty[j] = 0 end
    local ScatterRow = C.ScatterRow
    for iRow = 0, lp.data.nRows - 1 do
        ScatterRow(w, iRow, y[iRow], aty)
    end
end

function C.nrm2(n, x, incx, off)
    off = off or 0
    local nrm = 0.0
    for i = off, off + n - 1 do
        nrm = nrm + x[i] * x[i]
    end
    return math_sqrt(nrm)
end

function C.nrminf(n, x, incx, off)
    off = off or 0
    local nrm = 0.0
    for i = off, off + n - 1 do
        local tmp = math_abs(x[i])
        if tmp > nrm then nrm = tmp end
    end
    return nrm
end

-- static in the original
local function nrminfindex(n, x, incx)
    local nrm = 0.0
    local index = 0
    for i = 0, n - 1 do
        local tmp = math_abs(x[i])
        if tmp > nrm then
            nrm = tmp
            index = i
        end
    end
    return index
end

function C.twoNorm(x, n, off) return C.nrm2(n, x, 1, off) end

function C.twoNormSquared(x, n) return C.twoNorm(x, n) ^ 2 end

function C.infNorm(x, n, off) return C.nrminf(n, x, 1, off) end

------------------------- new added --------------------
function C.GenNorm(x, n, p, off)
    off = off or 0
    if p == 2.0 then
        return C.twoNorm(x, n, off)
    elseif p == INFINITY then
        return C.infNorm(x, n, off)
    else
        local nrm = 0.0
        for i = off, off + n - 1 do
            nrm = nrm + math_abs(x[i]) ^ p
        end
        return nrm ^ (1.0 / p)
    end
end

-- x = x .* y
function C.cupdlp_cdot(x, y, len)
    for i = 0, len - 1 do x[i] = x[i] * y[i] end
end

-- x = x ./ y
function C.cupdlp_cdiv(x, y, len)
    for i = 0, len - 1 do x[i] = x[i] / y[i] end
end

-- xout = max(x, lb), lb is vector
function C.cupdlp_projLowerBound(x, lb, len)
    for i = 0, len - 1 do
        if not (x[i] > lb[i]) then x[i] = lb[i] end
    end
end

-- xout = min(x, ub), ub is vector
function C.cupdlp_projUpperBound(x, ub, len)
    for i = 0, len - 1 do
        if not (x[i] < ub[i]) then x[i] = ub[i] end
    end
end

-- xout = max(x, lb), lb is number
function C.cupdlp_projSameLowerBound(x, lb, len, off)
    off = off or 0
    for i = off, off + len - 1 do
        if not (x[i] > lb) then x[i] = lb end
    end
end

-- xout = min(x, ub), ub is number
function C.cupdlp_projSameUpperBound(x, ub, len, off)
    off = off or 0
    for i = off, off + len - 1 do
        if not (x[i] < ub) then x[i] = ub end
    end
end

-- xout = max(x, 0)
function C.cupdlp_projPositive(x, len, off) C.cupdlp_projSameLowerBound(x, 0.0, len, off) end

-- xout = min(x, 0)
function C.cupdlp_projNegative(x, len, off) C.cupdlp_projSameUpperBound(x, 0.0, len, off) end

------------------------- new added --------------------

function C.dot(n, x, incx, y, incy)
    local dres = 0.0
    for i = 0, n - 1 do
        dres = dres + x[i] * y[i]
    end
    return dres
end

function C.Dotprod(x, y, n) return C.dot(n, x, 1, y, 1) end

function C.Dotprod_Neumaier(x, y, n) return C.dot(n, x, 1, y, 1) end

-- x = x + weight * y
function C.AddToVector(x, weight, y, n)
    for i = 0, n - 1 do
        x[i] = x[i] + weight * y[i]
    end
end

-- x = weight * x
function C.ScaleVector(weight, x, n)
    for i = 0, n - 1 do
        x[i] = x[i] * weight
    end
end

-- static in the original
local function cupdlp_filter_lower_bound(x, lb, bound, len)
    for i = 0, len - 1 do
        x[i] = lb[i] > bound and lb[i] or 0.0
    end
end

local function cupdlp_filter_upper_bound(x, ub, bound, len)
    for i = 0, len - 1 do
        x[i] = ub[i] < bound and ub[i] or 0.0
    end
end

local function cupdlp_init_vector(x, val, len)
    for i = 0, len - 1 do x[i] = val end
end

-- The getTimeStamp() calls of Ax and ATy only feed timers, which are dropped.
function C.Ax(w, ax, x)
    local d = w.problem.data
    if d.device == C.CPU then
        C.AxCPU(w, ax.data, x.data)
    else
        -- SINGLE_GPU, MULTI_GPU: "GPU not supported in CPU build"; exit(1)
        H.notPorted("Ax on a GPU")
    end
    w.timers.nAxCalls = w.timers.nAxCalls + 1
end

function C.ATy(w, aty, y)
    local d = w.problem.data
    if d.device == C.CPU then
        C.ATyCPU(w, aty.data, y.data)
    else
        H.notPorted("ATy on a GPU")
    end
    w.timers.nAtyCalls = w.timers.nAtyCalls + 1
end

--------------- Apis compatible with both CPU and GPU -------------------
-- only implemented the APis need to be used on GPU

-- functions in cublas

-- alpha is passed by pointer in C: here it is the number
function C.cupdlp_axpy(w, n, alpha, x, y)
    C.AddToVector(y, alpha, x, n)
    return 0
end

function C.cupdlp_dot(w, n, x, y)
    return 0, C.dot(n, x, 1, y, 1)
end

function C.cupdlp_twoNorm(w, n, x)
    return 0, C.nrm2(n, x, 1)
end

function C.cupdlp_infNormIndex(w, n, x)
    return 0, nrminfindex(n, x, 1)
end

function C.cupdlp_scaleVector(w, weight, x, n)
    C.ScaleVector(weight, x, n)
    return 0
end

function C.cupdlp_twoNormSquared(w, n, x)
    local _, res = C.cupdlp_dot(w, n, x, x)
    return res
end

-- ||x - y||_2^2
function C.cupdlp_diffTwoNormSquared(w, x, y, len)
    C.CUPDLP_COPY_VEC(w.buffer2, x, len)
    local alpha = -1.0
    C.cupdlp_axpy(w, len, alpha, y, w.buffer2)
    return C.cupdlp_twoNormSquared(w, len, w.buffer2)
end

-- ||x - y||_2
function C.cupdlp_diffTwoNorm(w, x, y, len)
    C.CUPDLP_COPY_VEC(w.buffer2, x, len)
    local alpha = -1.0
    C.cupdlp_axpy(w, len, alpha, y, w.buffer2)
    local _, res = C.cupdlp_twoNorm(w, len, w.buffer2)
    return res
end

-- (x1 - x2)' (y1 - y2)
function C.cupdlp_diffDotDiff(w, x1, x2, y1, y2, len)
    C.CUPDLP_COPY_VEC(w.buffer2, x1, len)
    local alpha = -1.0
    C.cupdlp_axpy(w, len, alpha, x2, w.buffer2)
    C.CUPDLP_COPY_VEC(w.buffer3, y1, len)
    C.cupdlp_axpy(w, len, alpha, y2, w.buffer3)
    -- reduce step
    local _, res = C.cupdlp_dot(w, len, w.buffer2, w.buffer3)
    return res
end

-- functions not in cublas

-- element wise dot: x = x .* y
function C.cupdlp_edot(x, y, len) C.cupdlp_cdot(x, y, len) end

-- element wise div: x = x ./ y
function C.cupdlp_ediv(x, y, len) C.cupdlp_cdiv(x, y, len) end

function C.cupdlp_projlb(x, lb, len) C.cupdlp_projLowerBound(x, lb, len) end

function C.cupdlp_projub(x, ub, len) C.cupdlp_projUpperBound(x, ub, len) end

function C.cupdlp_projSamelb(x, lb, len, off) C.cupdlp_projSameLowerBound(x, lb, len, off) end

function C.cupdlp_projSameub(x, ub, len, off) C.cupdlp_projSameUpperBound(x, ub, len, off) end

-- xout = max(x, 0)
function C.cupdlp_projPos(x, len, off) C.cupdlp_projSamelb(x, 0.0, len, off) end

-- xout = min(x, 0)
function C.cupdlp_projNeg(x, len, off) C.cupdlp_projSameub(x, 0.0, len, off) end

function C.cupdlp_filterlb(x, lb, bound, len) cupdlp_filter_lower_bound(x, lb, bound, len) end

function C.cupdlp_filterub(x, ub, bound, len) cupdlp_filter_upper_bound(x, ub, bound, len) end

function C.cupdlp_initvec(x, val, len) cupdlp_init_vector(x, val, len) end

-- Returns dMovement, dInteraction
function C.cupdlp_compute_interaction_and_movement(w)
    local iterates = w.iterates
    local nCols = w.problem.nCols
    local nRows = w.problem.nRows
    local beta = math_sqrt(w.stepsize.dBeta)
    local dX = 0.0
    local dY = 0.0

    local iter = w.timers.nIter
    local x = iterates.x[iter % 2]
    local y = iterates.y[iter % 2]
    local aty = iterates.aty[iter % 2]
    local xUpdate = iterates.x[(iter + 1) % 2]
    local yUpdate = iterates.y[(iter + 1) % 2]
    local atyUpdate = iterates.aty[(iter + 1) % 2]

    dX = C.cupdlp_diffTwoNormSquared(w, x.data, xUpdate.data, nCols)
    dY = C.cupdlp_diffTwoNormSquared(w, y.data, yUpdate.data, nRows)
    --      Δx' (AΔy)
    local dInteraction = C.cupdlp_diffDotDiff(w, x.data, xUpdate.data, aty.data, atyUpdate.data, nCols)
    local dMovement = dX * 0.5 * beta + dY / (2.0 * beta)
    return dMovement, dInteraction
end
