-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/guess_basis.cc and guess_basis.h, HiGHS 1.16.0. MIT licence.
--
--   local basis, interrupt = H.Ipx.GuessBasis(control, model, colweights, interrupt)
--
-- (bool& interrupt is returned.) The debug output of the original is dropped.
-- Needs ipx_internal, sparse_matrix, sparse_utils and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local abs, huge = math.abs, math.huge
local vec, vecNew, vecPush = H.vec, H.vecNew, H.vecPush
local max = Ipx.max

-- Computes the pattern of L\AI[:,j] in topological order in pattern[top..m-1].
local function ComputePattern(L, AI, j, rownumber, pattern, pstack, marked, marker)
    local m = L:rows()
    local Lp = L:colptr()
    local Li = L:rowidx()
    local top = m
    local AIp, AIi = AI.colptr_, AI.rowidx_
    for p = AIp[j], AIp[j + 1] - 1 do
        local i = AIi[p]
        if marked[i] ~= marker then
            top = Ipx.DepthFirstSearch(i, Lp, Li, rownumber, top, pattern, marked, marker, pstack)
        end
    end
    return top
end

-- Computes the values of L\AI[:,j] scattered into lhs. Positions that are not
-- in the pattern are not accessed. Returns the position of the maximum entry
-- in lhs that has not been pivotal yet (-1 if no such nonzero).
local function ComputeValues(L, AI, j, rownumber, pattern, top, lhs)
    local m = L:rows()
    local Lp = L:colptr()
    local Li = L:rowidx()
    local Lx = L:values()
    for t = top, m - 1 do lhs[pattern[t]] = 0.0 end
    local AIp, AIi, AIx = AI.colptr_, AI.rowidx_, AI.values_
    for p = AIp[j], AIp[j + 1] - 1 do lhs[AIi[p]] = AIx[p] end -- scatter RHS into lhs
    local lhsmax = 0.0 -- maximum entry that has not been pivotal
    local imax = -1 -- corresponding position in lhs
    for t = top, m - 1 do
        local i = pattern[t]
        local temp = lhs[i]
        local k = rownumber[i]
        if temp ~= 0.0 then
            if k >= 0 then
                -- Row i has been pivotal; update lhs.
                for p = Lp[k], Lp[k + 1] - 1 do
                    local r = Li[p]
                    lhs[r] = lhs[r] - Lx[p] * temp
                end
            elseif abs(temp) > lhsmax then
                -- Row i has not been pivotal; update lhsmax.
                lhsmax = abs(temp)
                imax = i
            end
        end
    end
    return imax
end

-- Performs incomplete left-looking LU factorization of columns with infinite
-- weight. If a candidate column has a sufficiently large entry after being
-- updated by the columns in L, it is added to the basis. The row with maximum
-- entry is chosen as pivot row.
local function ProcessFreeColumns(control, model, weights, basis, rownumber, active, interrupt)
    local m = model:rows()
    local n = model:cols()
    local AI = model:AI()

    -- Workspace and output of left-looking incomplete LU factorization.
    -- L is stored without the unit diagonal, row indices are (unpermuted) row
    -- indices from AI. The upper triangular factor is not stored.
    local pattern, work, marked = vecNew(m, 0), vecNew(m, 0), vecNew(m, -1)
    local lhs = vecNew(m, 0.0)
    local L = Ipx.SparseMatrix.new(m, 0)
    local AIp, AIi = AI.colptr_, AI.rowidx_

    local num_free = 0
    for j = 0, n + m - 1 do
        if weights[j] == huge then
            local top = ComputePattern(L, AI, j, rownumber, pattern, work, marked, j)
            local imax = ComputeValues(L, AI, j, rownumber, pattern, top, lhs)
            local pivot = imax >= 0 and lhs[imax] or 0.0
            if abs(pivot) > Ipx.kLuDependencyTol then
                rownumber[imax] = basis.n
                vecPush(basis, j)
                -- Add new column to L. Discard off-diagonal entries that were not
                -- in the pattern of AI[:,j].
                for t = AIp[j], AIp[j + 1] - 1 do
                    local i = AIi[t]
                    if rownumber[i] < 0 and lhs[i] ~= 0.0 then L:push_back(i, lhs[i] / pivot) end
                end
                L:add_column()
                num_free = num_free + 1
            end
            active[j] = false
            interrupt = control:InterruptCheck() ~= 0
            if interrupt then return interrupt end
        end
    end
    -- (debug output: Number of free variables in starting basis)
    return interrupt
end

-- Adds singleton columns to the basis if their entry is maximum up to a factor
-- 2.0 in its row.
local function ProcessSingletons(control, model, weights, basis, rownumber, active, interrupt)
    local m = model:rows()
    local AI = model:AI()
    local AT = model:AIt()
    local AIp = AI.colptr_
    local ATp, ATi, ATx = AT.colptr_, AT.rowidx_, AT.values_
    local num_singletons = 0
    for i = 0, m - 1 do
        if rownumber[i] < 0 then
            local rowmax = 0.0
            local max_singleton = 0.0
            local jsingleton = -1
            for p = ATp[i], ATp[i + 1] - 1 do
                local j = ATi[p]
                if active[j] then
                    local a = abs(ATx[p]) * weights[j]
                    rowmax = max(rowmax, a)
                    if a > max_singleton and AIp[j + 1] == AIp[j] + 1 then
                        max_singleton = a
                        jsingleton = j
                    end
                end
            end
            if max_singleton > 0.0 and max_singleton >= 0.5 * rowmax then
                rownumber[i] = basis.n
                vecPush(basis, jsingleton)
                active[jsingleton] = false
                num_singletons = num_singletons + 1
            end
            interrupt = control:InterruptCheck() ~= 0
            if interrupt then return interrupt end
        end
    end
    -- (debug output: Number of singletons in starting basis)
    return interrupt
end

-- Computes a matching of active columns with rows that have not been pivotal.
-- Each matched column is added to the basis. Columns are processed in
-- decreasing order of their weight.
local function ProcessRemaining(control, model, weights, basis, rownumber, active, interrupt)
    local m = model:rows()
    local n = model:cols()
    local AI = model:AI()
    local colperm = Ipx.Sortperm(n + m, weights, true)

    -- jmatch[i] == -1  if row i is unmatched but eligible for matching
    -- jmatch[i] == -2  if row i is excluded from being matched
    -- jmatch[i] == j >= 0 if row i is matched to column j
    local jmatch = vecNew(m, -1)
    for i = 0, m - 1 do
        if rownumber[i] >= 0 then jmatch[i] = -2 end
    end
    local marked = vecNew(n + m, -1)
    local Ap = AI:colptr()
    local Ai = AI:rowidx()
    local cheap = vecNew(n + m, 0)
    for j = 0, n + m - 1 do cheap[j] = Ap[j] end
    local work, work2, work3 = vecNew(m, 0), vecNew(m + 1, 0), vecNew(m + 1, 0)
    local num_matched = 0
    local num_failed = 0

    for k = 0, colperm.n - 1 do
        local j = colperm[k]
        if active[j] then
            if weights[j] == 0.0 then break end
            local matched = Ipx.AugmentingPath(j, Ap, Ai, jmatch, cheap, marked, work, work2, work3)
            if matched then
                vecPush(basis, j)
                num_matched = num_matched + 1
            else
                num_failed = num_failed + 1
            end
            if num_failed >= 10 * (m - basis.n) then break end
            interrupt = control:InterruptCheck() ~= 0
            if interrupt then return interrupt end
        end
    end
    for i = 0, m - 1 do
        if jmatch[i] >= 0 then
            -- rownumber[i] = m indicates that row i was matched
            rownumber[i] = m
        end
    end
    -- (debug output: Number of other columns matched / failed)
    return interrupt
end

-- Returns a vector of m column indices (m = model.rows()) as a guess for a
-- basis. Columns with a larger weight are chosen preferably. The basis can be
-- singular (and usually is).
--
-- @colweights size n+m array (n = model.cols()) with entries in the closed
--             interval [0,INFINITY].
function Ipx.GuessBasis(control, model, colweights, interrupt)
    local m = model:rows()
    local n = model:cols()

    -- basis starts empty and is filled one index at a time. rownumber[i] >= 0
    -- iff row i was pivot row when a column was added to the basis. (The
    -- specific value has a different meaning in each method.) A column is
    -- "active" if it is eligible for being added to the basis.
    local basis, rownumber = vec(), vecNew(m, -1)
    local active = vecNew(n + m, true)

    interrupt = ProcessFreeColumns(control, model, colweights, basis, rownumber, active, interrupt)
    if interrupt then return basis, interrupt end
    interrupt = ProcessSingletons(control, model, colweights, basis, rownumber, active, interrupt)
    if interrupt then return basis, interrupt end
    interrupt = ProcessRemaining(control, model, colweights, basis, rownumber, active, interrupt)
    if interrupt then return basis, interrupt end

    -- Complete basis with unit columns.
    for i = 0, m - 1 do
        if rownumber[i] < 0 then vecPush(basis, n + i) end
    end
    return basis, interrupt
end
