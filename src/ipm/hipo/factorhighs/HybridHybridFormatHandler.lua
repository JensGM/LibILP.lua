-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/HybridHybridFormatHandler.cpp and HybridHybridFormatHandler.h, HiGHS 1.16.0. MIT licence.
--
-- HybridHybridFormatHandler.new(S, sn, data, frontal, clique_ptr, clique_ptr_offset, FH_opt)
-- (clique_ptr a table and an offset, or nil); a FormatHandler.
--   handler:assembleChild(child_sn, child, child_offset)
--   num = handler:assembleFrontalMultiple(num, child, child_offset, nc, child_sn, row, col, i, j)
--   handler:assembleClique(child, child_offset, nc, child_sn)
local H = LibILP.highs
local Hipo = H.Hipo

local FormatHandler = Hipo.FormatHandler
local vecResize = H.vecResize
local math_min, math_max = math.min, math.max

-- C++ integer division of two Int (truncates toward zero)
local function idiv(a, b)
    local q = a / b
    if q >= 0 then return math.floor(q) end
    return math.ceil(q)
end

local HybridHybridFormatHandler = setmetatable({}, { __index = FormatHandler })
HybridHybridFormatHandler.__index = HybridHybridFormatHandler
Hipo.HybridHybridFormatHandler = HybridHybridFormatHandler

function HybridHybridFormatHandler.new(S, sn, data, frontal, clique_ptr, clique_ptr_offset, FH_opt)
    local self = setmetatable({}, HybridHybridFormatHandler)
    FormatHandler.init(self, S, sn, frontal, clique_ptr, clique_ptr_offset, FH_opt)
    self.diag_start_ = H.vec()
    self.data_ = data
    self.nb_ = self.FH_opt_.nb

    -- initialise frontal and clique
    self:initFrontal()

    -- if CliqueStack is used, clique_ptr already points to a valid region of
    -- memory for the clique. Otherwise, allocate it locally.
    if not self.clique_ptr_ then self:initClique() end
    return self
end

function HybridHybridFormatHandler:initFrontal()
    local n_blocks = idiv(self.sn_size_ - 1, self.nb_) + 1
    vecResize(self.diag_start_, n_blocks)
    local frontal_size = Hipo.getDiagStart(self.ldf_, self.sn_size_, self.nb_, n_blocks, self.diag_start_) +
        Hipo.extra_space_frontal
    local frontal_ = self.frontal_
    vecResize(frontal_, frontal_size)
    for i = 0, frontal_size - 1 do frontal_[i] = 0.0 end

    -- NB: extra_space_frontal is not strictly needed. However, it removes some
    -- weird problem on windows in debug. Who knows what's happening...

    -- frontal_ is actually allocated just the first time, then the memory is
    -- reused from the previous factorisations and just initialised.
end

function HybridHybridFormatHandler:initClique()
    self.clique_ = H.vecNew(self.S_:cliqueSize(self.sn_), 0.0)

    -- If the clique size is zero, do not access the underlying pointer. This
    -- causes strange issues on windows. It's not a problem if clique_ptr_ remains
    -- null, because it will never be used in that case.
    if self.clique_.n ~= 0 then
        self.clique_ptr_ = self.clique_
        self.clique_ptr_offset_ = 0
    end
end

function HybridHybridFormatHandler:assembleFrontal(i, j, val)
    local nb_ = self.nb_
    local block_id = idiv(j, nb_)
    local ldb = self.ldf_ - block_id * nb_
    local i_in_block = i - block_id * nb_
    local j_in_block = j - block_id * nb_
    self.frontal_[self.diag_start_[block_id] + i_in_block + ldb * j_in_block] = val
end

function HybridHybridFormatHandler:assembleFrontalMultiple(num, child_data, child_offset, child_size, child_sn,
                                                           row_c, col_c, row_f, col_f)
    local nb_ = self.nb_
    local block_child_id = idiv(col_c, nb_)
    local jb_child = math_min(nb_, child_size - nb_ * block_child_id)
    local row_c_local = row_c - block_child_id * nb_
    local col_c_local = col_c - block_child_id * nb_
    local start_block_child = self.S_:cliqueBlockStart(child_sn, block_child_id)

    local block_frontal_id = idiv(col_f, nb_)
    local ldb = self.ldf_ - block_frontal_id * nb_
    local row_f_local = row_f - block_frontal_id * nb_
    local col_f_local = col_f - block_frontal_id * nb_

    local source = child_offset + start_block_child + col_c_local + jb_child * row_c_local
    local target = self.diag_start_[block_frontal_id] + row_f_local + ldb * col_f_local
    if num > Hipo.kMinConsecutiveSums then
        Hipo.callAndTime_daxpy(num, 1.0, child_data, source, jb_child, self.frontal_, target, 1, self.data_)
    else
        self.frontal_[target] = self.frontal_[target] + child_data[source]
        num = 1
    end
    return num
end

function HybridHybridFormatHandler:denseFactorise(reg_thresh)
    local status

    -- either clique is valid, or clique is not needed

    status = Hipo.denseFactFP2FH(self.frontal_, 0, self.ldf_, self.sn_size_, self.nb_, self.data_)
    if status ~= 0 then return status end

    -- find the position within pivot_sign corresponding to this supernode
    local sn_start = self.S_:snStart(self.sn_)
    local pivot_sign = self.S_:pivotSign()

    status = Hipo.denseFactFH("H", self.ldf_, self.sn_size_, self.frontal_, 0, self.clique_ptr_,
        self.clique_ptr_offset_, pivot_sign, sn_start, reg_thresh, self.local_reg_, 0, self.swaps_, 0,
        self.pivot_2x2_, 0, self.data_, self.FH_opt_)

    return status
end

function HybridHybridFormatHandler:assembleClique(child_data, child_offset, child_size, child_sn)
    -- assemble the child clique into the current clique by blocks of columns.
    -- within a block, assemble by rows.
    local S_, nb_, sn_size_, ldc_, sn_ = self.S_, self.nb_, self.sn_size_, self.ldc_, self.sn_
    local clique_ptr_, clique_offset = self.clique_ptr_, self.clique_ptr_offset_
    local relind = S_.relind_clique_[child_sn]
    local sums = S_.consecutive_sums_[child_sn]

    local blocks = idiv(child_size - 1, nb_) + 1

    local row_start = 0

    -- go through the blocks of columns of the child sn
    for block = 0, blocks - 1 do
        local block_start = S_:cliqueBlockStart(child_sn, block)

        local col_start = row_start
        local col_end = math_min(col_start + nb_, child_size)

        -- go through the rows within this block
        for row = row_start, child_size - 1 do
            local row_clique = relind[row] - sn_size_

            -- already assembled into frontal
            if row_clique >= 0 then
                -- go through the columns of the block
                local col = col_start
                while col < col_end do
                    local col_clique = relind[col]
                    if col_clique < sn_size_ then
                        col = col + 1
                    else
                        col_clique = col_clique - sn_size_

                        -- information and sizes of child sn
                        local jb_child = math_min(nb_, child_size - nb_ * block)
                        local row_local = row - block * nb_
                        local col_local = col - block * nb_

                        -- sun consecutive entries in a row.
                        -- consecutive need to be reduced, to account for edge of the block
                        local zeros_stored_row = math_max(0, jb_child - (row - row_start) - 1)
                        local consecutive = sums[col]
                        local left_in_child = col_end - col - zeros_stored_row
                        consecutive = math_min(consecutive, left_in_child)

                        -- consecutive need to account also for edge of block in parent
                        local block_in_parent = idiv(col_clique, nb_)
                        local col_end_parent = math_min((block_in_parent + 1) * nb_, ldc_)
                        local left_in_parent = col_end_parent - col_clique
                        consecutive = math_min(consecutive, left_in_parent)

                        -- needed to deal with zeros stored in upper right part of block
                        if consecutive == 0 then break end

                        -- information and sizes of current sn
                        local jb_clique = math_min(nb_, ldc_ - nb_ * block_in_parent)
                        local row_clique_local = row_clique - block_in_parent * nb_
                        local col_clique_local = col_clique - block_in_parent * nb_
                        local block_start_clique = S_:cliqueBlockStart(sn_, block_in_parent)

                        local source = child_offset + block_start + col_local + jb_child * row_local
                        local target = clique_offset + block_start_clique + col_clique_local +
                            jb_clique * row_clique_local
                        if consecutive > Hipo.kMinConsecutiveSums then
                            Hipo.callAndTime_daxpy(consecutive, 1.0, child_data, source, 1, clique_ptr_, target, 1,
                                self.data_)

                            col = col + consecutive
                        else
                            clique_ptr_[target] = clique_ptr_[target] + child_data[source]

                            col = col + 1
                        end
                    end
                end
            end
        end

        row_start = row_start + nb_
    end
end

function HybridHybridFormatHandler:assembleChild(child_sn, child_data, child_offset)
    local S_, sn_size_ = self.S_, self.sn_size_
    local child_begin = S_:snStart(child_sn)
    local child_end = S_:snStart(child_sn + 1)
    local child_sn_size = child_end - child_begin
    local child_clique_size = S_:ptr(child_sn + 1) - S_:ptr(child_sn) - child_sn_size

    -- ASSEMBLE INTO FRONTAL
    -- go through the columns of the contribution of the child
    for col = 0, child_clique_size - 1 do
        -- relative index of column in the frontal matrix
        local col_f = S_:relindClique(child_sn, col)

        if col_f < sn_size_ then
            -- assemble into frontal

            -- go through the rows of the contribution of the child
            local row = col
            while row < child_clique_size do
                -- relative index of the entry in the matrix frontal
                local row_f = S_:relindClique(child_sn, row)

                -- how many entries to sum
                local consecutive = S_:consecutiveSums(child_sn, row)

                consecutive = self:assembleFrontalMultiple(consecutive, child_data, child_offset, child_clique_size,
                    child_sn, row, col, row_f, col_f)

                row = row + consecutive
            end
        else
            break
        end
    end

    -- ASSEMBLE INTO CLIQUE
    self:assembleClique(child_data, child_offset, child_clique_size, child_sn)
end

-- Collects data only with HIPO_COLLECT_EXPENSIVE_DATA: nothing in this build
function HybridHybridFormatHandler:extremeEntries() end
