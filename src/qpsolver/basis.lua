-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/basis.cpp and basis.hpp, HiGHS 1.16.0. MIT licence.
--
-- Basis: the working set of the active set method, factored with HFactor.
-- A constraint is named by its index: 0 .. num_con - 1 for the rows of A,
-- num_con + j for the bounds of variable j.
--
-- Calling conventions of this file:
--   Basis.new(rt, active, status, inactive)      the vectors are read, as C++ takes them by value
--   basis:btran(rhs, target, buffer, p) and basis:btran(rhs, buffer, p) (a new vector), told
--   apart by the second argument; the same for ftran
--   basis:getactive(), getinactive(), getindexinfactor() return the basis's own vectors (const
--   references in C++)
--
-- `HVector rhs_hvec = vec2hvec(rhs)` copies the buffer that vec2hvec fills
-- into a new HVector, which is then solved with. Here the copy goes into an
-- HVector the basis keeps for it (buffer_rhs_hvec): every field is copied but
-- the work arrays cwork and iwork, which the solves leave as they find them.
-- The messages HiGHS prints (report, "Degeneracy?", "error") are dropped.
local H = LibILP.highs

local vec, vecNew, vecPush, vecResize, vecAssign, vecClear =
    H.vec, H.vecNew, H.vecPush, H.vecResize, H.vecAssign, H.vecClear
local getmetatable, setmetatable = getmetatable, setmetatable

local Basis = {}
Basis.__index = Basis
H.Basis = Basis

-- HVector to = from (the copy constructor and assignment), into an HVector
-- set up with the same size
local function copyHVectorInto(to, from)
    local size = from.size
    to.size = size
    to.count = from.count
    local to_index, to_array, from_index, from_array = to.index, to.array, from.index, from.array
    for i = 0, size - 1 do
        to_index[i] = from_index[i]
        to_array[i] = from_array[i]
    end
    to.synthetic_tick = from.synthetic_tick
    to.next = from.next
    to.packFlag = from.packFlag
    to.packCount = from.packCount
    local to_packIndex, to_packValue, from_packIndex, from_packValue =
        to.packIndex, to.packValue, from.packIndex, from.packValue
    for i = 0, size - 1 do
        to_packIndex[i] = from_packIndex[i]
        to_packValue[i] = from_packValue[i]
    end
    return to
end

function Basis.new(rt, active, status, inactive)
    local QpVector, HVector, BasisStatus = H.QpVector, H.HVector, H.BasisStatus
    local num_var = rt.instance.num_var
    local self = setmetatable({
        buffer_vec2hvec = HVector.new(),
        buffer_rhs_hvec = HVector.new(), -- (the copy of buffer_vec2hvec, see above)
        Ztprod_res = QpVector.new(num_var),
        buffer_Zprod = QpVector.new(num_var),

        runtime = rt,
        basisfactor = H.HFactor.new(),
        updatessinceinvert = 0,

        Atran = nil,

        -- indices of active constraints in basis
        active_constraint_index = vec(),

        -- ids of constraints that are in the basis but not active
        -- I need to extract those columns to get Z
        non_active_constraint_index = vec(),

        -- ids of constraints that are in the basis
        baseindex = vec(),

        -- std::map<int, BasisStatus>: see getstatus
        basisstatus = {},

        -- index i: -1 if constraint not in basis, [0, num_var] if
        -- constraint in basis (active or not)
        constraintindexinbasisfactor = vec(),

        -- buffer to avoid recreating vectors
        buffer_column_aq = QpVector.new(num_var),
        buffer_row_ep = QpVector.new(num_var),

        -- buffers to prevent multiple btran/ftran
        buffered_q = -1,
        buffered_p = -1,
        row_ep = HVector.new(),
        col_aq = HVector.new(),

        reinversion_hint = false,
    }, Basis)
    self.buffer_vec2hvec:setup(num_var)
    self.buffer_rhs_hvec:setup(num_var)

    local basisstatus = self.basisstatus
    for i = 0, rt.instance.num_var + rt.instance.num_con - 1 do
        basisstatus[i] = BasisStatus.kInactive
    end

    local active_constraint_index = self.active_constraint_index
    for i = 0, active.n - 1 do
        vecPush(active_constraint_index, active[i])
        basisstatus[active_constraint_index[i]] = status[i]
    end
    local non_active_constraint_index = self.non_active_constraint_index
    for i = 0, inactive.n - 1 do
        vecPush(non_active_constraint_index, inactive[i])
        basisstatus[non_active_constraint_index[i]] = BasisStatus.kInactiveInBasis
    end

    self.Atran = rt.instance.A:t():copy()

    self.col_aq:setup(num_var)
    self.row_ep:setup(num_var)

    self:build()
    return self
end

function Basis:vec2hvec(v)
    local buffer_vec2hvec = self.buffer_vec2hvec
    buffer_vec2hvec:clear()
    local index, array = buffer_vec2hvec.index, buffer_vec2hvec.array
    local v_index, v_value = v.index, v.value
    for i = 0, v.num_nz - 1 do
        index[i] = v_index[i]
        array[v_index[i]] = v_value[v_index[i]]
    end
    buffer_vec2hvec.count = v.num_nz
    buffer_vec2hvec.packFlag = true
    return buffer_vec2hvec
end

-- QpVector& hvec2vec(const HVector& hvec, QpVector& target)
-- QpVector hvec2vec(const HVector& hvec)
function Basis:hvec2vec(hvec, target)
    if not target then
        local v = H.QpVector.new(hvec.size)
        return self:hvec2vec(hvec, v)
    end
    target:reset()
    local target_index, target_value = target.index, target.value
    local index, array = hvec.index, hvec.array
    for i = 0, hvec.count - 1 do
        target_index[i] = index[i]
        target_value[target_index[i]] = array[index[i]]
    end
    -- for (HighsInt i = 0; i < hvec.size; i++) {
    --   target.index[i] = hvec.index[i];
    --   target.value[i] = hvec.array[i];
    -- }
    target.num_nz = hvec.count
    return target
end

function Basis:getreinversionhint() return self.reinversion_hint end

function Basis:getnupdatessinceinvert() return self.updatessinceinvert end

function Basis:getnumactive() return self.active_constraint_index.n end

function Basis:getnuminactive() return self.non_active_constraint_index.n end

function Basis:getactive() return self.active_constraint_index end

function Basis:getinactive() return self.non_active_constraint_index end

function Basis:getindexinfactor() return self.constraintindexinbasisfactor end

-- basisstatus[conid] of a std::map: a missing key is inserted as kInactive
function Basis:getstatus(conid)
    local status = self.basisstatus[conid]
    if status == nil then
        status = H.BasisStatus.kInactive
        self.basisstatus[conid] = status
    end
    return status
end

function Basis:build()
    --  report();

    self.updatessinceinvert = 0

    local active_constraint_index = self.active_constraint_index
    local non_active_constraint_index = self.non_active_constraint_index
    local baseindex = self.baseindex
    vecResize(baseindex, active_constraint_index.n + non_active_constraint_index.n)
    local constraintindexinbasisfactor = self.constraintindexinbasisfactor
    vecClear(constraintindexinbasisfactor)

    self.basisfactor = H.HFactor.new()

    local Atran = self.Atran
    vecAssign(constraintindexinbasisfactor, Atran.num_row + Atran.num_col, -1)

    local counter = 0
    for k = 0, non_active_constraint_index.n - 1 do
        baseindex[counter] = non_active_constraint_index[k]
        counter = counter + 1
    end
    for k = 0, active_constraint_index.n - 1 do
        baseindex[counter] = active_constraint_index[k]
        counter = counter + 1
    end

    self.basisfactor:setup(Atran.num_col, Atran.num_row, Atran.start, Atran.index, Atran.value, baseindex)
    self.basisfactor:build()

    for i = 0, active_constraint_index.n + non_active_constraint_index.n - 1 do
        constraintindexinbasisfactor[baseindex[i]] = i
    end
end

function Basis:rebuild()
    --  report();

    self.updatessinceinvert = 0
    local constraintindexinbasisfactor = self.constraintindexinbasisfactor
    vecClear(constraintindexinbasisfactor)

    local Atran = self.Atran
    vecAssign(constraintindexinbasisfactor, Atran.num_row + Atran.num_col, -1)

    self.basisfactor:build()

    local baseindex = self.baseindex
    for i = 0, self.active_constraint_index.n + self.non_active_constraint_index.n - 1 do
        constraintindexinbasisfactor[baseindex[i]] = i
    end
    self.reinversion_hint = false
end

-- Prints the basis and checks its counts in HiGHS; the port has no output.
function Basis:report() end

-- move that constraint into V section basis (will correspond to Nullspace
-- from now on)
function Basis:deactivate(conid)
    -- printf("deact %" HIGHSINT_FORMAT "\n", conid);
    self.basisstatus[conid] = H.BasisStatus.kInactiveInBasis
    H.remove(self.active_constraint_index, conid)
    vecPush(self.non_active_constraint_index, conid)
end

function Basis:activate(settings, conid, newstatus, nonactivetoremove, pricing)
    -- printf("activ %" HIGHSINT_FORMAT "\n", conid);
    if not H.contains(self.active_constraint_index, conid) then
        self.basisstatus[nonactivetoremove] = H.BasisStatus.kInactive
        self.basisstatus[conid] = newstatus
        vecPush(self.active_constraint_index, conid)
    else
        -- (HiGHS prints "Degeneracy? constraint %d already in basis")
        return H.QpSolverStatus.DEGENERATE
    end

    -- printf("drop %d\n", nonactivetoremove);
    -- remove non-active row from basis
    local rowtoremove = self.constraintindexinbasisfactor[nonactivetoremove]

    self.baseindex[rowtoremove] = conid
    H.remove(self.non_active_constraint_index, nonactivetoremove)
    self:updatebasis(settings, conid, nonactivetoremove, pricing)

    if self.updatessinceinvert ~= 0 then
        self.constraintindexinbasisfactor[nonactivetoremove] = -1
        self.constraintindexinbasisfactor[conid] = rowtoremove
    end
    return H.QpSolverStatus.OK
end

function Basis:updatebasis(settings, newactivecon, droppedcon, pricing)
    if newactivecon == droppedcon then
        return
    end

    local kHintNotChanged = 99999
    local hint = kHintNotChanged

    local droppedcon_rowindex = self.constraintindexinbasisfactor[droppedcon]
    local row_ep, col_aq = self.row_ep, self.col_aq
    if self.buffered_p ~= droppedcon then
        row_ep:clear()
        row_ep.packFlag = true
        row_ep.index[0] = droppedcon_rowindex
        row_ep.array[droppedcon_rowindex] = 1.0
        row_ep.count = 1
        self.basisfactor:btranCall(row_ep, 1.0)
    end

    pricing:update_weights(self:hvec2vec(col_aq), self:hvec2vec(row_ep), droppedcon, newactivecon)
    local row_out = droppedcon_rowindex

    hint = self.basisfactor:update(col_aq, row_ep, row_out, hint)

    self.updatessinceinvert = self.updatessinceinvert + 1
    if self.updatessinceinvert >= settings.reinvertfrequency or hint ~= kHintNotChanged then
        self.reinversion_hint = true
    end
    -- since basis changed, buffered values are no longer valid
    self.buffered_p = -1
    self.buffered_q = -1
end

-- Keeps the solved vector in `into` (row_ep or col_aq) for the next update
local function bufferInto(into, rhs_hvec)
    into:copy(rhs_hvec)
    for i = 0, rhs_hvec.packCount - 1 do
        into.packIndex[i] = rhs_hvec.packIndex[i]
        into.packValue[i] = rhs_hvec.packValue[i]
    end
    into.packCount = rhs_hvec.packCount
    into.packFlag = rhs_hvec.packFlag
end

-- QpVector& btran(const QpVector& rhs, QpVector& target, bool buffer = false, HighsInt p = -1)
-- QpVector btran(const QpVector& rhs, bool buffer = false, HighsInt p = -1)
function Basis:btran(rhs, target, buffer, p)
    if getmetatable(target) ~= H.QpVector then
        target, buffer, p = nil, target, buffer
    end
    if p == nil then p = -1 end
    local rhs_hvec = copyHVectorInto(self.buffer_rhs_hvec, self:vec2hvec(rhs))
    self.basisfactor:btranCall(rhs_hvec, 1.0)
    if buffer then
        bufferInto(self.row_ep, rhs_hvec)
        self.buffered_q = p
    end
    return self:hvec2vec(rhs_hvec, target)
end

-- QpVector& ftran(const QpVector& rhs, QpVector& target, bool buffer = false, HighsInt q = -1)
-- QpVector ftran(const QpVector& rhs, bool buffer = false, HighsInt q = -1)
function Basis:ftran(rhs, target, buffer, q)
    if getmetatable(target) ~= H.QpVector then
        target, buffer, q = nil, target, buffer
    end
    if q == nil then q = -1 end
    local rhs_hvec = copyHVectorInto(self.buffer_rhs_hvec, self:vec2hvec(rhs))
    self.basisfactor:ftranCall(rhs_hvec, 1.0)
    if buffer then
        bufferInto(self.col_aq, rhs_hvec)
        self.buffered_q = q
    end
    return self:hvec2vec(rhs_hvec, target)
end

function Basis:recomputex(inst)
    local rhs = H.QpVector.new(inst.num_var)
    local BasisStatus = H.BasisStatus
    local constraintindexinbasisfactor = self.constraintindexinbasisfactor

    for i = 0, inst.num_var - 1 do
        local con = self.active_constraint_index[i]
        -- (HiGHS prints "error" if constraintindexinbasisfactor[con] == -1)
        if self:getstatus(con) == BasisStatus.kActiveAtLower then
            if con < inst.num_con then
                rhs.value[constraintindexinbasisfactor[con]] = inst.con_lo[con]
            else
                rhs.value[constraintindexinbasisfactor[con]] = inst.var_lo[con - inst.num_con]
            end
        else
            if con < inst.num_con then
                rhs.value[constraintindexinbasisfactor[con]] = inst.con_up[con]
                -- rhs.value[i] = inst.con_up[con];
            else
                rhs.value[constraintindexinbasisfactor[con]] = inst.var_up[con - inst.num_con]
                -- rhs.value[i] = inst.var_up[con - inst.num_con];
            end
        end

        rhs.index[i] = i
        rhs.num_nz = rhs.num_nz + 1
    end
    local rhs_hvec = copyHVectorInto(self.buffer_rhs_hvec, self:vec2hvec(rhs))
    self.basisfactor:btranCall(rhs_hvec, 1.0)
    return self:hvec2vec(rhs_hvec)
end

function Basis:Ztprod(rhs, target, buffer, q)
    if q == nil then q = -1 end
    local Ztprod_res = self.Ztprod_res
    self:ftran(rhs, Ztprod_res, buffer, q)

    target:reset()
    local non_active_constraint_index = self.non_active_constraint_index
    local constraintindexinbasisfactor = self.constraintindexinbasisfactor
    for i = 0, non_active_constraint_index.n - 1 do
        local nonactive = non_active_constraint_index[i]
        local idx = constraintindexinbasisfactor[nonactive]
        target.index[i] = i
        target.value[i] = Ztprod_res.value[idx]
    end
    target:resparsify()
    return target
end

function Basis:Zprod(rhs, target)
    local buffer_Zprod = self.buffer_Zprod
    buffer_Zprod:reset()
    buffer_Zprod.dim = target.dim
    local non_active_constraint_index = self.non_active_constraint_index
    local constraintindexinbasisfactor = self.constraintindexinbasisfactor
    for i = 0, rhs.num_nz - 1 do
        local nz = rhs.index[i]
        local nonactive = non_active_constraint_index[nz]
        local idx = constraintindexinbasisfactor[nonactive]
        buffer_Zprod.index[i] = idx
        buffer_Zprod.value[idx] = rhs.value[nz]
    end
    buffer_Zprod.num_nz = rhs.num_nz
    return self:btran(buffer_Zprod, target)
end

-- (Basis::write is commented out in HiGHS)
