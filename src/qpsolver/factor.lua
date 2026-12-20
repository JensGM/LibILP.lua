-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/factor.hpp, HiGHS 1.16.0. MIT licence.
--
-- CholeskyFactor: the Cholesky factor of the reduced Hessian Z'QZ, held in
-- the dense vector L of current_k_max * current_k_max entries.
local H = LibILP.highs

local vec, vecNew = H.vec, H.vecNew
local min, max, ceil, floor, sqrt, abs = math.min, math.max, math.ceil, math.floor, math.sqrt, math.abs

local CholeskyFactor = {}
CholeskyFactor.__index = CholeskyFactor
H.CholeskyFactor = CholeskyFactor

function CholeskyFactor.new(rt, bas)
    local self = setmetatable({
        uptodate = false,
        numberofreduces = 0,

        runtime = rt,

        basis = bas,

        current_k = 0,
        current_k_max = 0,
        L = vec(),

        has_negative_eigenvalue = false,
        a = vec(),
    }, CholeskyFactor)
    self.uptodate = false
    self.current_k_max = max(min(ceil(rt.instance.num_var / 16.0), 1000), bas:getnuminactive())
    self.L = vecNew(self.current_k_max * self.current_k_max, 0.0)
    return self
end

function CholeskyFactor:resize(new_k_max)
    -- If new_k_max is ever zero, then current_k_max = 0, so when
    -- 2*current_k_max is passed into resize from expand, new_k_max is
    -- still zero. Observed in #3453, but could not reproduce. No harm
    -- in ensuring that the value used for new_k_max is at least 1.
    new_k_max = max(new_k_max, 1)
    local L_old = self.L
    local L = vecNew(new_k_max * new_k_max, 0.0)
    self.L = L
    -- Driven by #958, changes made in following lines to avoid array
    -- bound error when new_k_max < current_k_max
    local current_k_max = self.current_k_max
    local min_k_max = min(new_k_max, current_k_max)
    for i = 0, min_k_max - 1 do
        for j = 0, min_k_max - 1 do
            L[i * new_k_max + j] = L_old[i * current_k_max + j]
        end
    end
    self.current_k_max = new_k_max
end

-- the factor no longer matches the null space: recompute it when next used
function CholeskyFactor:invalidate() self.uptodate = false end

function CholeskyFactor:recompute()
    local runtime, basis = self.runtime, self.basis
    local QpVector = H.QpVector
    local orig = {}
    local dim_ns = basis:getinactive().n
    self.numberofreduces = 0

    for i = 0, dim_ns - 1 do orig[i] = vecNew(dim_ns, 0.0) end
    self:resize(dim_ns)

    local temp = H.Matrix.new(dim_ns, 0)

    local buffer_Qcol = QpVector.new(runtime.instance.num_var)
    local buffer_ZtQi = QpVector.new(dim_ns)
    for i = 0, runtime.instance.num_var - 1 do
        runtime.instance.Q.mat:extractcol(i, buffer_Qcol)
        basis:Ztprod(buffer_Qcol, buffer_ZtQi)
        temp:append(buffer_ZtQi)
    end
    local temp_t = temp:t()
    for i = 0, dim_ns - 1 do
        basis:Ztprod(temp_t:extractcol(i, buffer_Qcol), buffer_ZtQi)
        local orig_i = orig[i]
        for j = 0, buffer_ZtQi.num_nz - 1 do
            orig_i[buffer_ZtQi.index[j]] = buffer_ZtQi.value[buffer_ZtQi.index[j]]
        end
    end

    local L, current_k_max = self.L, self.current_k_max
    for col = 0, dim_ns - 1 do
        for row = 0, col do
            local sum = 0
            if row == col then
                for k = 0, row - 1 do
                    sum = sum + L[k * current_k_max + row] * L[k * current_k_max + row]
                end
                local d_value = orig[row][row] - sum
                if d_value <= 0 then
                    return H.QpSolverStatus.NOTPOSITIVDEFINITE
                end
                L[row * current_k_max + row] = sqrt(d_value)
            else
                for k = 0, row - 1 do
                    sum = sum + (L[k * current_k_max + col] * L[k * current_k_max + row])
                end
                L[row * current_k_max + col] = (orig[col][row] - sum) / L[row * current_k_max + row]
            end
        end
    end
    self.current_k = dim_ns
    self.uptodate = true

    return H.QpSolverStatus.OK
end

-- Appends the null space column yp to the factor. The new diagonal entry
-- is the Schur complement mu - l'l, with mu = yp'Q yp and l = L^{-1}Z'Q yp.
-- When yp is nearly Q-dependent on the current null space, mu and l'l agree
-- to all digits and their difference is rounding error, possibly negative.
-- For a nonempty null space, the caller passes curvature = p'Qp, with p the
-- Q-conjugate search direction yp - Z(Z'QZ)^{-1}Z'Q yp: this is the same
-- Schur complement, evaluated as a quadratic form without cancellation.
function CholeskyFactor:expand(yp, gyp, l, m, curvature)
    if not self.uptodate then
        return H.QpSolverStatus.OK
    end
    local mu = gyp * yp
    l:resparsify()
    local lambda
    if l.dim > 0 then lambda = curvature else lambda = mu end
    if lambda > 0.0 then
        if self.current_k_max <= self.current_k + 1 then
            self:resize(self.current_k_max * 2)
        end

        local L, current_k_max, current_k = self.L, self.current_k_max, self.current_k
        for i = 0, current_k - 1 do
            L[i * current_k_max + current_k] = l.value[i]
        end
        L[current_k * current_k_max + current_k] = sqrt(lambda)

        self.current_k = current_k + 1
    else
        return H.QpSolverStatus.NOTPOSITIVDEFINITE

        -- (HiGHS keeps here, commented out as unreachable, an update of the
        -- factor for a negative Schur complement)
    end
    return H.QpSolverStatus.OK
end

function CholeskyFactor:solveL(rhs)
    if not self.uptodate then
        -- Recompute Cholesky
        local status = self:recompute()
        if status ~= H.QpSolverStatus.OK then return status end
    end

    if self.current_k ~= rhs.dim then
        return H.QpSolverStatus.kError
    end

    local L, current_k_max = self.L, self.current_k_max
    local value = rhs.value
    for r = 0, rhs.dim - 1 do
        for j = 0, r - 1 do
            value[r] = value[r] - value[j] * L[j * current_k_max + r]
        end

        value[r] = value[r] / L[r * current_k_max + r]
    end
    return H.QpSolverStatus.OK
end

-- solve L' u = v
function CholeskyFactor:solveLT(rhs)
    local L, current_k_max = self.L, self.current_k_max
    local value = rhs.value
    for i = rhs.dim - 1, 0, -1 do
        local sum = 0.0
        for j = rhs.dim - 1, i + 1, -1 do
            sum = sum + value[j] * L[i * current_k_max + j]
        end
        value[i] = (value[i] - sum) / L[i * current_k_max + i]
    end
end

function CholeskyFactor:solve(rhs)
    local status = H.QpSolverStatus.OK
    if not self.uptodate or (self.numberofreduces >= floor(self.runtime.instance.num_var / 2) and
            not self.has_negative_eigenvalue) then
        -- Recompute Cholesky
        status = self:recompute()
        if status ~= H.QpSolverStatus.OK then return status end
    end
    status = self:solveL(rhs)
    if status ~= H.QpSolverStatus.OK then return status end
    self:solveLT(rhs)

    rhs:resparsify()
    return H.QpSolverStatus.OK
end

function CholeskyFactor:eliminate(m, i, j, kmax, currentk)
    -- i = col, j = row
    if m[j * kmax + i] == 0.0 then
        return
    end
    local z = sqrt(m[i * kmax + i] * m[i * kmax + i] + m[j * kmax + i] * m[j * kmax + i])
    local cos_, sin_
    if z == 0 then
        cos_ = 1.0
        sin_ = 0.0
    else
        cos_ = m[i * kmax + i] / z
        sin_ = -m[j * kmax + i] / z
    end

    -- (as in HiGHS, the loops run to the member current_k, not to currentk)
    local current_k = self.current_k
    if sin_ == 0.0 then
        if cos_ > 0.0 then
            -- nothing
        else
            for k = 0, current_k - 1 do
                -- update entry i and j of column k
                local a_ik = m[i * kmax + k]
                -- entry i
                m[i * kmax + k] = -a_ik
                m[j * kmax + k] = -m[j * kmax + k]
            end
        end
    elseif cos_ == 0.0 then
        if sin_ > 0.0 then
            for k = 0, current_k - 1 do
                -- update entry i and j of column k
                local a_ik = m[i * kmax + k]
                -- entry i
                m[i * kmax + k] = -m[j * kmax + k]
                m[j * kmax + k] = a_ik
            end
        else
            for k = 0, current_k - 1 do
                -- update entry i and j of column k
                local a_ik = m[i * kmax + k]
                -- entry i
                m[i * kmax + k] = m[j * kmax + k]
                m[j * kmax + k] = -a_ik
            end
        end
    else
        for k = 0, current_k - 1 do
            -- update entry i and j of column k
            local a_ik = m[i * kmax + k]
            -- entry i
            m[i * kmax + k] = cos_ * a_ik - sin_ * m[j * kmax + k]
            m[j * kmax + k] = sin_ * a_ik + cos_ * m[j * kmax + k]
        end
    end
    m[j * kmax + i] = 0.0
end

function CholeskyFactor:reduce(buffer_d, maxabsd, p_in_v)
    if self.current_k == 0 then
        return
    end
    if not self.uptodate then
        return
    end
    self.numberofreduces = self.numberofreduces + 1

    local p = maxabsd -- col we push to the right and remove
    local L, current_k_max, current_k = self.L, self.current_k_max, self.current_k

    -- start situation: p=3, current_k = 5
    -- |1 x  | |x    |       |1   | |xxxxx|
    -- | 1x  | |xx   |  ===  | 1  | | xxxx|
    -- |  x1 | |xxx  |       |xxxx| |  xxx|
    -- |  x 1| |xxxx |       |  1 | |   xx|
    --         |xxxxx|       |   1| |    x|
    -- next step: move row/col p to the bottom/right

    --> save row p
    local row_p = vecNew(current_k, 0.0)
    for i = 0, current_k - 1 do
        row_p[i] = L[p * current_k_max + i]
    end

    --> move all rows > p up by one row
    for row = p, current_k - 2 do
        for i = 0, current_k - 1 do
            L[row * current_k_max + i] = L[(row + 1) * current_k_max + i]
        end
    end

    --> load row p
    for i = 0, current_k - 1 do
        L[(current_k - 1) * current_k_max + i] = row_p[i]
    end

    --> now move col p to the right in each row
    for row = 0, current_k - 1 do
        local p_entry = L[row * current_k_max + p]
        for col = p, current_k - 2 do
            L[row * current_k_max + col] = L[row * current_k_max + col + 1]
        end
        L[row * current_k_max + current_k - 1] = p_entry
    end

    if current_k == 1 then
        self.current_k = current_k - 1
        return
    end

    if not p_in_v then
        -- situation now:
        -- |1   x| |x    |       |1   | |xxxxx|
        -- | 1  x| |xx   |  ===  | 1  | | xxxx|
        -- |  1 x| |xxx x|       |  1 | |  xx |
        -- |   1x| |xxxxx|       |   1| |   x |
        --         |xx  x|       |xxxx| |  xxx|
        -- next: remove nonzero entries in last column except for diagonal element
        for r = p - 1, 0, -1 do -- to current_k-1
            self:eliminate(L, current_k - 1, r, current_k_max, current_k)
        end

        -- situation now:
        -- |1   x| |x   x|        |xxxx | |1   |
        -- | 1  x| |xx  x|  ===   | xxx | | 1  |
        -- |  1 x| |xxx x|        |  xx | |  1 |
        -- |   1x| |xxxxx|        |   x | |   1|
        --         |    x|        |xxxxx| |xxxx|
        -- next: multiply product
        -- new last row: old last row (first current_k-1 elements) + r *
        -- R_current_k_current_k

        local d_index, d_value = buffer_d.index, buffer_d.value
        for i = 0, buffer_d.num_nz - 1 do
            local idx = d_index[i]
            if idx ~= maxabsd then
                if idx < maxabsd then
                    L[(current_k - 1) * current_k_max + idx] = L[(current_k - 1) * current_k_max + idx] +
                        -d_value[idx] / d_value[maxabsd] * L[(current_k - 1) * current_k_max + current_k - 1]
                else
                    L[(current_k - 1) * current_k_max + idx - 1] = L[(current_k - 1) * current_k_max + idx - 1] +
                        -d_value[idx] / d_value[maxabsd] * L[(current_k - 1) * current_k_max + current_k - 1]
                end
            end
        end
        -- situation now: as above, but no more product
    end
    -- next: eliminate last row
    for i = 0, current_k - 2 do
        self:eliminate(L, i, current_k - 1, current_k_max, current_k)
    end
    self.current_k = current_k - 1
end

-- (prints the factor in HiGHS; the port has no output)
function CholeskyFactor:report(name) end

function CholeskyFactor:density()
    local current_k = self.current_k
    if current_k == 0 then
        return 0.0
    end

    local L, current_k_max = self.L, self.current_k_max
    local num_nz = 0
    for i = 0, current_k - 1 do
        for j = 0, current_k - 1 do
            if abs(L[i * current_k_max + j]) > 1e-7 then
                num_nz = num_nz + 1
            end
        end
    end
    return num_nz / (current_k * (current_k + 1) / 2.0)
end
