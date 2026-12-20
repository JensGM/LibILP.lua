-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/forrest_tomlin.cc and forrest_tomlin.h, HiGHS 1.16.0. MIT licence.
--
-- Generic implementation of the Forrest-Tomlin update [1] that can be used with
-- any LU factorization. The implementation does not exploit hypersparsity,
-- which excludes its use for such problems. For non-hypersparse problems the
-- implementation is better suited than BASICLU, however, because it stores L
-- and U in compressed form with permuted indices; hence solving triangular
-- systems with a dense rhs/lhs accesses memory contiguously.
--
-- [1] J.J.H. Forrest and J.A. Tomlin, "Updated triangular factors of the basis
--     to maintain sparsity in the product form simplex method", Math.
--     Programming 2 (1972)
--
--   H.Ipx.ForrestTomlin.new(control, dim, lu)    takes the LuFactorization lu
-- Needs lu_update, lu_factorization, sparse_matrix and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local abs = math.abs
local vec, vecNew, vecCopy, vecClear, vecPush = H.vec, H.vecNew, H.vecCopy, H.vecClear, H.vecPush
local max = Ipx.max
local TriangularSolve, ScatterColumn, DotColumn = Ipx.TriangularSolve, Ipx.ScatterColumn, Ipx.DotColumn

local ForrestTomlin = setmetatable({}, { __index = Ipx.LuUpdate })
ForrestTomlin.__index = ForrestTomlin
Ipx.ForrestTomlin = ForrestTomlin

-- Maximum # updates before refactorization is required.
ForrestTomlin.kMaxUpdates = 5000
local kMaxUpdates = ForrestTomlin.kMaxUpdates

function ForrestTomlin.new(control, dim, lu)
    return setmetatable({
        updates_ = 0,
        control_ = control,
        dim_ = dim,
        lu_ = lu,
        rowperm_ = vec(), -- row permutation from factorization
        colperm_ = vec(), -- col permutation from factorization
        rowperm_inv_ = vec(), -- inverse permutation of rowperm_
        colperm_inv_ = vec(), -- inverse permutation of colperm_
        dependent_cols_ = vec(), -- passed trough from _Factorize() to _GetFactors()
        L_ = Ipx.SparseMatrix.new(), -- L from factorization
        U_ = Ipx.SparseMatrix.new(), -- U from factorization with spike cols appended
        R_ = Ipx.SparseMatrix.new(), -- cols of R build row eta matrices from updates
        -- replaced_[k] == p if update k replaced position p in pivot sequence.
        -- replaced_.size() is the # updates performed.
        replaced_ = vec(),
        replace_next_ = -1, -- position to be replaced in next update
        have_btran_ = false, -- true if row eta has been computed
        have_ftran_ = false, -- true if spike has been computed
        fill_factor_ = 0.0, -- fill factor from last factorization
        pivottol_ = 0.1, -- LU pivot tolerance for next factorization
        basiclu_time_start_ = 0.0, -- Time start for LU
        basiclu_time_limit_ = math.huge, -- Time limit for LU
        work_ = vecNew(dim + kMaxUpdates, 0.0), -- size dim_ + kMaxUpdates workspace
    }, ForrestTomlin)
end

function ForrestTomlin:_Factorize(Bbegin, Bend, Bi, Bx, strict_abs_pivottol)
    local dim_ = self.dim_
    -- Reset updates.
    self.R_:resize(dim_, 0)
    vecClear(self.replaced_)
    self.replace_next_ = -1
    self.have_btran_ = false
    self.have_ftran_ = false
    self.lu_:Factorize(dim_, Bbegin, Bend, Bi, Bx, self.pivottol_, strict_abs_pivottol,
        self.L_, self.U_, self.rowperm_, self.colperm_, self.dependent_cols_)
    self.rowperm_inv_ = Ipx.InversePerm(self.rowperm_)
    self.colperm_inv_ = Ipx.InversePerm(self.colperm_)

    -- Compute fill factor.
    local bnz = 0
    for j = 0, dim_ - 1 do bnz = bnz + Bend[j] - Bbegin[j] end
    self.fill_factor_ = 1.0 * (self.L_:entries() + self.U_:entries()) / bnz
    -- (debug output of normLinv, normUinv and stability)
    local ret = 0
    if self.lu_:stability() > Ipx.kLuStabilityThreshold then ret = ret + 1 end
    if self.dependent_cols_.n > 0 then ret = ret + 2 end
    return ret
end

function ForrestTomlin:_GetFactors(L, U, rowperm, colperm, dependent_cols)
    if L then L:assign(self.L_) end
    if U then U:assign(self.U_) end
    if rowperm then
        for k = 0, self.rowperm_.n - 1 do rowperm[k] = self.rowperm_[k] end
    end
    if colperm then
        for k = 0, self.colperm_.n - 1 do colperm[k] = self.colperm_[k] end
    end
    if dependent_cols then
        vecClear(dependent_cols)
        for k = 0, self.dependent_cols_.n - 1 do vecPush(dependent_cols, self.dependent_cols_[k]) end
    end
end

function ForrestTomlin:_SolveDense(rhs, lhs, trans)
    if trans == "t" or trans == "T" then
        Ipx.PermuteBack(self.colperm_, rhs, self.work_)
        self:SolvePermuted(self.work_, "T")
        Ipx.Permute(self.rowperm_, self.work_, lhs)
    else
        Ipx.PermuteBack(self.rowperm_, rhs, self.work_)
        self:SolvePermuted(self.work_, "N")
        Ipx.Permute(self.colperm_, self.work_, lhs)
    end
end

function ForrestTomlin:_FtranForUpdate(nb, bi, bx, lhs)
    self:ComputeSpike(nb, bi, bx)
    if lhs == nil then return end
    local work_, dim_, replaced_ = self.work_, self.dim_, self.replaced_
    TriangularSolve(self.U_, work_, "n", "upper", 0)
    -- Move extra variables from updates to replaced positions.
    local num_updates = replaced_.n
    for k = num_updates - 1, 0, -1 do work_[replaced_[k]] = work_[dim_ + k] end
    -- Return lhs without pattern.
    local elements, colperm_ = lhs.elements_, self.colperm_
    for p = 0, dim_ - 1 do elements[colperm_[p]] = work_[p] end
    lhs:InvalidatePattern()
end

function ForrestTomlin:_BtranForUpdate(j, lhs)
    self:ComputeEta(j)
    if lhs == nil then return end
    local work_, dim_, replaced_ = self.work_, self.dim_, self.replaced_
    -- Apply update etas and solve with L'.
    local num_updates = replaced_.n
    for k = num_updates - 1, 0, -1 do
        ScatterColumn(self.R_, k, -work_[dim_ + k], work_)
        work_[replaced_[k]] = work_[dim_ + k]
        work_[dim_ + k] = 0.0
    end
    TriangularSolve(self.L_, work_, "t", "lower", 1)
    -- Return lhs without pattern.
    local elements, rowperm_ = lhs.elements_, self.rowperm_
    for p = 0, dim_ - 1 do elements[rowperm_[p]] = work_[p] end
    lhs:InvalidatePattern()
end

-- Dot product of entries in queues of A1 and A2. Indices must be sorted in
-- increasing order.
local function SparseDot(A1, A2)
    local q1 = A1:queue_size()
    local q2 = A2:queue_size()
    local i1s, x1s, i2s, x2s = A1.rowidx_queue_, A1.values_queue_, A2.rowidx_queue_, A2.values_queue_
    local p1 = 0
    local p2 = 0
    local d = 0.0
    while p1 < q1 and p2 < q2 do
        local i1 = i1s[p1]
        local i2 = i2s[p2]
        if i1 == i2 then
            d = d + x1s[p1] * x2s[p2]
            p1 = p1 + 1
            p2 = p2 + 1
        elseif i1 < i2 then
            p1 = p1 + 1
        else
            p2 = p2 + 1
        end
    end
    return d
end

function ForrestTomlin:_Update(pivot)
    local U_, R_, dim_ = self.U_, self.R_, self.dim_
    local num_updates = self.replaced_.n
    local replace_next_ = self.replace_next_

    -- Find the position of the entry with row index replace_next_ in spike.
    -- If not present, we will have where == qend.
    local qend = U_:queue_size()
    local qindex, qvalue = U_.rowidx_queue_, U_.values_queue_
    local where = 0
    while where < qend and qindex[where] ~= replace_next_ do where = where + 1 end

    -- Compute new diagonal entry of U. newdiag1 will be inserted into U;
    -- newdiag2 would be the same in exact arithmetic and is for monitoring
    -- numerical stability.
    local olddiag = U_:value(U_:end_(replace_next_) - 1)
    local newdiag1 = pivot * olddiag
    local newdiag2 = (where == qend and 0.0 or qvalue[where]) - SparseDot(U_, R_)
    local newdiag_err = abs(newdiag1 - newdiag2)
    local rel_newdiag_err = newdiag_err / abs(newdiag1)

    -- Put new diagonal entry at end of spike.
    if where < qend then
        for l = where, qend - 2 do
            qindex[l] = qindex[l + 1]
            qvalue[l] = qvalue[l + 1]
        end
        qindex[qend - 1] = dim_ + num_updates
        qvalue[qend - 1] = newdiag1
    else
        U_:push_back(dim_ + num_updates, newdiag1)
    end

    -- Overwrite replaced column by unit column in U.
    local end_ = U_:end_(replace_next_)
    local Ux = U_.values_
    for l = U_:begin(replace_next_), end_ - 2 do Ux[l] = 0.0 end
    Ux[end_ - 1] = 1.0

    -- Finish update.
    U_:add_column()
    R_:add_column()
    vecPush(self.replaced_, replace_next_)
    self.replace_next_ = -1
    self.have_btran_ = false
    self.have_ftran_ = false
    if newdiag1 == 0.0 then return -1 end

    -- (debug output if a new eta entry is large)

    -- stability check
    if rel_newdiag_err > Ipx.kFtDiagErrorTol then return 1 end
    return 0
end

function ForrestTomlin:_NeedFreshFactorization()
    local dim_ = self.dim_
    local num_updates = self.replaced_.n
    local Rnz = self.R_:entries() -- nnz in accumulated row etas
    local Lnz = self.L_:entries() + dim_ -- nnz(L) incl. diagonal
    local Unz = self.U_:entries() -- nnz(U) incl. zeroed out columns
    local U0nz = self.U_:begin(dim_) -- nnz(U) after factorization
    if num_updates == kMaxUpdates then return true end
    if num_updates < 100 then return false end
    if Rnz > 1.0 * Lnz then return true end
    if Unz > 1.7 * U0nz then return true end
    return false
end

function ForrestTomlin:_fill_factor() return self.fill_factor_ end

function ForrestTomlin:_pivottol(new_pivottol)
    if new_pivottol == nil then return self.pivottol_ end
    self.pivottol_ = new_pivottol
end

function ForrestTomlin:_timeStart(new_time_start) self.basiclu_time_start_ = new_time_start end
function ForrestTomlin:_timeLimit(new_time_limit) self.basiclu_time_limit_ = new_time_limit end

-- Solves a linear system with the basis matrix. On entry @x holds the
-- permuted right-hand side, on return it holds the permuted solution.
-- @x must have dimension at least dim_ + # computed updates; the additional
-- components are used as workspace.
-- @trans: 't' or 'T' for transposed system.
function ForrestTomlin:SolvePermuted(lhs, trans)
    local dim_, replaced_, R_ = self.dim_, self.replaced_, self.R_
    local num_updates = replaced_.n
    if trans == "t" or trans == "T" then
        -- Move replaced entries to the end of the pivot sequence and zero out
        -- their old position. Because the corresponding columns of U are unit
        -- columns now, the replaced positions remain zero when solving with U'.
        -- This is crucial because we neglected to zero out the corresponding
        -- rows of U in the update, so there are entries in U which actually
        -- should not be there.
        for k = 0, num_updates - 1 do
            lhs[dim_ + k] = lhs[replaced_[k]]
            lhs[replaced_[k]] = 0.0
        end
        TriangularSolve(self.U_, lhs, "t", "upper", 0)
        -- Solve backwards with row eta matrices (leading scatter operations)
        -- and put the entry from the end of the pivot sequence back into the
        -- position that its update replaced.
        for k = num_updates - 1, 0, -1 do
            ScatterColumn(R_, k, -lhs[dim_ + k], lhs)
            lhs[replaced_[k]] = lhs[dim_ + k]
            lhs[dim_ + k] = 0.0
        end
        TriangularSolve(self.L_, lhs, "t", "lower", 1)
    else
        TriangularSolve(self.L_, lhs, "n", "lower", 1)
        -- Solve forward with row eta matrices (leading gather operations) and
        -- put the newly computed entry at the end of the pivot sequence.
        for k = 0, num_updates - 1 do
            lhs[dim_ + k] = lhs[replaced_[k]] - DotColumn(R_, k, lhs)
            lhs[replaced_[k]] = 0.0
        end
        -- The triangular solve with U fills the replaced position with garbage.
        -- This does not hurt because by the fact that the corresponding columns
        -- of U have no nonzero off-diagonal entries, the computed values are
        -- not propagated further. We finally overwrite them with their actual
        -- values from the end of the pivot sequence.
        TriangularSolve(self.U_, lhs, "n", "upper", 0)
        for k = num_updates - 1, 0, -1 do
            lhs[replaced_[k]] = lhs[dim_ + k]
            lhs[dim_ + k] = 0.0
        end
    end
end

-- Computes the spike column for the FT update from
--   R_k^{-1} * ... * R_1^{-1} * L^{-1} * b
-- and stores it in compressed form at the end of U. The spike is also
-- returned as a full vector in work_.
-- @nb, @bi, @bx: b in compressed form.
function ForrestTomlin:ComputeSpike(nb, bi, bx)
    local work_, dim_, replaced_, R_, U_ = self.work_, self.dim_, self.replaced_, self.R_, self.U_
    local num_updates = replaced_.n
    -- Solve L*lhs=b.
    for i = 0, work_.n - 1 do work_[i] = 0.0 end
    local rowperm_inv_ = self.rowperm_inv_
    for p = 0, nb - 1 do work_[rowperm_inv_[bi[p]]] = bx[p] end
    TriangularSolve(self.L_, work_, "n", "lower", 1)

    -- Apply update etas.
    for k = 0, num_updates - 1 do
        work_[dim_ + k] = work_[replaced_[k]] - DotColumn(R_, k, work_)
        work_[replaced_[k]] = 0.0
    end

    -- Store spike in U. Indices are sorted, which is required for the sparse
    -- dot product in Update().
    U_:clear_queue()
    for p = 0, dim_ + num_updates - 1 do
        if work_[p] ~= 0.0 then U_:push_back(p, work_[p]) end
    end
    self.have_ftran_ = true
end

-- Computes the partial BTRAN solution r = ep' * U^{-1}, where ep is the
-- p-th unit vector and p the position of column @j in the pivot sequence.
-- The row eta vector -r/r[p] without the unit diagonal entry is stored in
-- compressed form at end of R. r is returned as a full vector in work_.
function ForrestTomlin:ComputeEta(j)
    local work_, dim_, replaced_, R_ = self.work_, self.dim_, self.replaced_, self.R_
    local num_updates = replaced_.n

    -- Find permuted position of j.
    local pos = self.colperm_inv_[j]
    for k = 0, num_updates - 1 do
        if replaced_[k] == pos then pos = dim_ + k end
    end

    -- Solve lhs'U=e_pos'. Replaced position must remain zero (by the fact that
    -- the corresponding columns of U are unit), so replaced indices cannot
    -- occur in the new eta matrix.
    for i = 0, work_.n - 1 do work_[i] = 0.0 end
    work_[pos] = 1.0
    TriangularSolve(self.U_, work_, "t", "upper", 0)

    -- Queue eta at end of R. Indices are sorted, which is required for the
    -- sparse dot product in Update().
    R_:clear_queue()
    local pivot = work_[pos]
    for i = pos + 1, dim_ + num_updates - 1 do
        if work_[i] ~= 0.0 then R_:push_back(i, -work_[i] / pivot) end
    end
    self.have_btran_ = true
    self.replace_next_ = pos
end
