-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/maxvolume.cc and maxvolume.h, HiGHS 1.16.0. MIT licence.
--
-- The maxvolume algorithm ("Russian algorithm") for improving the volume of
-- the basis matrix. colscale (const double*) is a vector or nil. The
-- statistic volinc uses math.log(x) / math.log(2) for std::log2.
-- Needs basis, indexed_vector, timer and utils.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local abs, log, math_floor = math.abs, math.log, math.floor
local vec, vecNew, vecPop, vecClear = H.vec, H.vecNew, H.vecPop, H.vecClear
local max, min = Ipx.max, Ipx.min
local LOG2 = log(2)
local function log2(x) return log(x) / LOG2 end

local Maxvolume = {}
Maxvolume.__index = Maxvolume
Ipx.Maxvolume = Maxvolume

Maxvolume.kPivotZeroTol = 1e-7
local kPivotZeroTol = Maxvolume.kPivotZeroTol

function Maxvolume.new(control)
    local self = setmetatable({ control_ = control }, Maxvolume)
    self:Reset()
    return self
end

function Maxvolume:RunSequential(colscale, basis)
    local control_ = self.control_
    local model = basis:model()
    local m = model:rows()
    local n = model:cols()
    local ftran = Ipx.IndexedVector.new(m)
    local timer = Ipx.Timer.new()
    local errflag = 0
    local BASIC, NONBASIC = Ipx.Basis.BASIC, Ipx.Basis.NONBASIC

    local maxpasses = control_:maxpasses()
    local volumetol = max(control_:volume_tol(), 1.0)

    -- Maintain a copy of the inverse scaling factors of basic variables.
    -- If a variable has status BASIC_FREE, its inverse scaling factor is
    -- assumed zero, regardless of the entry in colscale. This ensures that
    -- BASIC_FREE variables are never pivoted out of the basis.
    local invscale_basic = vecNew(m, 0.0)
    for p = 0, m - 1 do
        local j = basis:at(p)
        if basis:StatusOf(j) == BASIC then invscale_basic[p] = colscale and 1.0 / colscale[j] or 1.0 end
    end

    self:Reset()
    while self.passes_ < maxpasses or maxpasses < 0 do
        self.tblnnz_ = 0
        self.tblmax_ = 0.0
        self.frobnorm_squared_ = 0.0
        local updates_last = 0 -- # basis updates in this pass
        local candidates = Ipx.Sortperm(n + m, colscale, false)
        while candidates.n > 0 do
            local j = candidates[candidates.n - 1]
            local dj = colscale and colscale[j] or 1.0
            if dj == 0.0 then break end -- all remaining columns have scaling factor 0
            if basis:StatusOf(j) ~= NONBASIC then
                vecPop(candidates)
            else
                errflag = control_:InterruptCheck()
                if errflag ~= 0 then break end
                basis:SolveForUpdate(j, ftran)
                local pmax = -1
                local vmax = 0.0
                Ipx.for_each_nonzero(ftran, function(p, x)
                    local v = abs(x) * invscale_basic[p] * dj
                    if v > vmax then
                        vmax = v
                        pmax = p
                    end
                    if v ~= 0 then self.tblnnz_ = self.tblnnz_ + 1 end
                    self.frobnorm_squared_ = self.frobnorm_squared_ + v * v
                end)
                self.tblmax_ = max(self.tblmax_, vmax)
                if vmax <= volumetol then
                    self.skipped_ = self.skipped_ + 1
                    vecPop(candidates)
                else
                    local jb = basis:at(pmax)
                    local exchanged
                    errflag, exchanged = basis:ExchangeIfStable(jb, j, ftran.elements_[pmax], -1)
                    if errflag ~= 0 then break end
                    if exchanged then -- (else the factorization was unstable, try again)
                        invscale_basic[pmax] = 1.0 / dj
                        updates_last = updates_last + 1
                        self.volinc_ = self.volinc_ + log2(vmax)
                        vecPop(candidates)
                    end
                end
            end
        end
        self.updates_ = self.updates_ + updates_last
        self.passes_ = self.passes_ + 1
        if updates_last == 0 or errflag ~= 0 then break end
    end
    self.time_ = timer:Elapsed()
    return errflag
end

-- struct Maxvolume::Slice (tblrow_used holds 1 or 0, as the HighsBool of the
-- original is used in arithmetic)
local function NewSlice(m, n)
    return {
        colscale = vecNew(n + m, 0.0),
        invscale_basic = vecNew(m, 0.0),
        tblrow_used = vecNew(m, 0),
        colweights = vecNew(n + m, 0.0),
        lhs = Ipx.IndexedVector.new(m),
        row = Ipx.IndexedVector.new(n + m),
        work = vecNew(m, 0.0),
    }
end

function Maxvolume:RunHeuristic(colscale, basis)
    local control_ = self.control_
    local model = basis:model()
    local m = model:rows()
    local n = model:cols()
    local slice = NewSlice(m, n)
    local errflag = 0
    local timer = Ipx.Timer.new()

    self:Reset()
    local num_slices = 5 + max(math_floor(m / control_:rows_per_slice()), 0)
    num_slices = min(num_slices, m)

    -- Maintain a copy of the inverse scaling factors of basic variables.
    for p = 0, m - 1 do
        local j = basis:at(p)
        if basis:StatusOf(j) == Ipx.Basis.BASIC then
            slice.invscale_basic[p] = colscale and 1.0 / colscale[j] or 1.0
        end
    end

    -- We need to work with a copy of the column scaling factors, in which
    -- skipped columns are set to zero (and not scanned again).
    for j = 0, n + m - 1 do
        if basis:StatusOf(j) == Ipx.Basis.NONBASIC then slice.colscale[j] = colscale and colscale[j] or 1.0 end
    end

    -- Split tableau matrix into num_slices row slices. In each call to
    -- Driver() there is exactly one row from each slice that has
    -- tblrow_used[p] == 1, while the other rows in the slice have
    -- tblrow_used[p] == 0.
    local perm = Ipx.Sortperm(m, slice.invscale_basic, false)
    for s = 0, num_slices - 1 do
        for i = 0, m - 1 do slice.tblrow_used[perm[i]] = (i % num_slices == s) and 1 or 0 end
        errflag = self:Driver(basis, slice)
        if errflag ~= 0 then break end
    end

    self.time_ = timer:Elapsed()
    self.passes_ = -1
    self.slices_ = num_slices
    return errflag
end

function Maxvolume:updates() return self.updates_ end -- # basis updates
function Maxvolume:skipped() return self.skipped_ end -- # columns computed but basis not updated
function Maxvolume:passes() return self.passes_ end -- # passes over tblmatrix (-1 for heuristic)
function Maxvolume:slices() return self.slices_ end -- # slices of tblmatrix formed (heuristic only)
function Maxvolume:volinc() return self.volinc_ end -- log2 of volume increase
function Maxvolume:time() return self.time_ end -- runtime
function Maxvolume:tblnnz() return self.tblnnz_ end -- nnz of tableau matrix
function Maxvolume:tblmax() return self.tblmax_ end -- max entry of scaled tableau matrix
function Maxvolume:frobnorm_squared() return self.frobnorm_squared_ end -- Frob.norm squared of scaled tableau

function Maxvolume:Reset()
    self.updates_ = 0
    self.skipped_ = 0
    self.passes_ = 0
    self.slices_ = 0
    self.volinc_ = 0.0
    self.time_ = 0.0
    self.tblnnz_ = 0
    self.tblmax_ = 0.0
    self.frobnorm_squared_ = 0.0
end

-- Returns a vector holding the indices of the largest and second largest
-- entry in @weights. The index of the largest entry is at the back.
local function FindLargest(weights)
    local n = weights.n
    local jmax = 0 -- index of largest element
    local jmax2 = 0 -- index of second largest element
    local wmax = 0.0
    local wmax2 = 0.0

    for j = 0, n - 1 do
        local w = abs(weights[j])
        if w > wmax then
            wmax2 = wmax
            wmax = w
            jmax2 = jmax
            jmax = j
        elseif w > wmax2 then
            wmax2 = w
            jmax2 = j
        end
    end
    return vec(jmax2, jmax)
end

function Maxvolume:Driver(basis, slice)
    local control_ = self.control_
    local model = basis:model()
    local m = model:rows()
    local n = model:cols()
    local AI = model:AI()
    local errflag = 0

    local volumetol = max(control_:volume_tol(), 1.0)
    local maxskip = control_:maxskip_updates()

    local colscale = slice.colscale
    local invscale_basic = slice.invscale_basic
    local tblrow_used = slice.tblrow_used
    local colweights = slice.colweights
    local lhs = slice.lhs
    local row = slice.row
    local work = slice.work

    -- Compute column weights.
    for p = 0, m - 1 do work[p] = tblrow_used[p] ~= 0 and invscale_basic[p] or 0.0 end
    basis:SolveDense(work, work, "T")
    for j = 0, n + m - 1 do
        if colscale[j] ~= 0 then
            local sum = Ipx.DotColumn(AI, j, work)
            colweights[j] = sum * colscale[j]
        else
            colweights[j] = 0.0
        end
    end

    local candidates = vec()
    local skipped = 0
    while true do
        -- Pick column with maximum weight.
        if candidates.n == 0 then candidates = FindLargest(colweights) end
        local jn = candidates[candidates.n - 1]
        local weight = colweights[jn]
        if weight == 0.0 then break end

        errflag = control_:InterruptCheck()
        if errflag ~= 0 then break end

        -- Find maximum scaled FTRAN entry.
        basis:SolveForUpdate(jn, lhs)
        local pmax = self:ScaleFtran(colscale[jn], invscale_basic, lhs)
        local scaled_pivot = lhs.elements_[pmax]
        local vmax = abs(scaled_pivot)

        -- Skip the column if exchange does not increase volume enough.
        if vmax <= volumetol then
            colweights[jn] = 0.0
            colscale[jn] = 0.0
            vecPop(candidates)
            skipped = skipped + 1
            if skipped > maxskip and maxskip >= 0 then break end
        else
            -- Recompute column weight from FTRAN.
            local weight_recomp = 0.0
            Ipx.for_each_nonzero(lhs, function(p, x)
                if tblrow_used[p] ~= 0 then weight_recomp = weight_recomp + x end
            end)

            -- Update basis.
            local jb = basis:at(pmax)
            basis:TableauRow(jb, lhs, row, true)
            local pivot = row.elements_[jn]
            -- (debug output if |pivot| < 1e-3)
            local exchanged
            errflag, exchanged = basis:ExchangeIfStable(jb, jn, pivot, 0)
            if errflag ~= 0 then break end
            if exchanged then -- (else the factorization was unstable, try again)
                self.updates_ = self.updates_ + 1
                self.volinc_ = self.volinc_ + log2(vmax)

                -- Update colscale and invscale_basic.
                local dn = colscale[jn]
                local dbinv = invscale_basic[pmax]
                colscale[jb] = 1.0 / invscale_basic[pmax]
                invscale_basic[pmax] = 1.0 / colscale[jn]
                colscale[jn] = 0.0

                -- Update column weights.
                local alpha = (tblrow_used[pmax] - weight_recomp) / (dn * pivot)
                Ipx.for_each_nonzero(row, function(j, x)
                    colweights[j] = colweights[j] + alpha * x * colscale[j]
                end)
                colweights[jb] = tblrow_used[pmax] + alpha / dbinv
                colweights[jn] = 0.0
                vecClear(candidates)
            end
        end
    end

    self.skipped_ = self.skipped_ + skipped
    return errflag
end

-- (the lambda of the original changes the entries through a reference:
-- the loop of for_each_nonzero is written out here)
function Maxvolume:ScaleFtran(colscale_jn, invscale_basic, ftran)
    local vmax = 0.0
    local pmax = 0
    local elements = ftran.elements_
    local function fcn(p)
        local pivot = elements[p]
        local scaled_pivot = pivot * colscale_jn * invscale_basic[p]
        local v = abs(scaled_pivot)
        if v > vmax and abs(pivot) > kPivotZeroTol then
            vmax = v
            pmax = p
        end
        elements[p] = scaled_pivot
    end
    if ftran:sparse() then
        local pattern = ftran.pattern_
        for k = 0, ftran.nnz_ - 1 do fcn(pattern[k]) end
    else
        for i = 0, elements.n - 1 do fcn(i) end
    end
    return pmax
end
