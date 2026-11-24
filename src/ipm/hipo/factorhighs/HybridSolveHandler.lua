-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/HybridSolveHandler.cpp and HybridSolveHandler.h, HiGHS 1.16.0. MIT licence.
--
-- HybridSolveHandler.new(S, sn_columns, swaps, any_swaps, pivot_2x2, data, options),
-- a SolveHandler. x is a table and an offset (double* x). One thread: the
-- tasks of the parallel solves run in order (children before the parent in
-- the forward solve, after it in the backward solve), and the parallel loop of
-- the diagonal solve is the serial loop.
local H = LibILP.highs
local Hipo = H.Hipo

local SolveHandler = Hipo.SolveHandler
local vec, vecNew, vecResize, vecPush, vecClear = H.vec, H.vecNew, H.vecResize, H.vecPush, H.vecClear
local math_min, math_max, math_abs = math.min, math.max, math.abs

-- C++ integer division of two Int (truncates toward zero)
local function idiv(a, b)
    local q = a / b
    if q >= 0 then return math.floor(q) end
    return math.ceil(q)
end

local HybridSolveHandler = setmetatable({}, { __index = SolveHandler })
HybridSolveHandler.__index = HybridSolveHandler
Hipo.HybridSolveHandler = HybridSolveHandler

function HybridSolveHandler.new(S, sn_columns, swaps, any_swap, pivot_2x2, data, options)
    local self = setmetatable({}, HybridSolveHandler)
    SolveHandler.init(self, S, sn_columns, data, options)
    self.swaps_ = swaps
    self.any_swaps_ = any_swap
    self.pivot_2x2_ = pivot_2x2
    self.parallel_gemv_workspace_ = { n = 0 }
    self.serial_gemv_workspace_ = vec()
    self.first_child_, self.next_child_ = vec(), vec()
    self.task_rows_ = { n = 0 }
    self.task_vals_ = { n = 0 }

    local S_, options_ = self.S_, self.options_
    Hipo.childrenLinkedList(S_:schedule().task_parent, self.first_child_, self.next_child_)

    local need_parallel_work = options_.parallel_backward or options_.parallel_forward
    local need_serial_work = not options_.parallel_backward or not options_.parallel_forward

    -- allocate workspace for gemv
    if need_parallel_work then
        local count = S_:schedule():count()
        local workspace = self.parallel_gemv_workspace_
        workspace.n = count
        for task = 0, count - 1 do
            local largest_front = 0
            local list = S_:schedule().sn_per_task[task]
            for s = 0, list.n - 1 do
                local sn = list[s]
                largest_front = math_max(largest_front, S_:ptr(sn + 1) - S_:ptr(sn))
            end
            workspace[task] = vecNew(largest_front, 0.0)
        end
    end
    if need_serial_work then
        vecResize(self.serial_gemv_workspace_, S_:largestFront(), 0.0)
    end
    return self
end

function HybridSolveHandler:processForwardSn(sn, x, xo, work, task, end_col_in_task)
    -- Blas calls: dtrsv, dgemv
    -- supernode columns in format FH
    if task == nil then task = -1 end
    if end_col_in_task == nil then end_col_in_task = -1 end
    local S_, options_ = self.S_, self.options_
    local nb = options_.nb
    local columns = self.sn_columns_[sn]
    local rows_ = S_.rows_
    local permuteWithSwaps = Hipo.permuteWithSwaps

    -- if running in parallel, the updates to supernodes that do not belong to
    -- this task have to be deferred to avoid data races. Therefore, they are
    -- stored in a buffer and applied serially later.
    local defer = task >= 0

    -- leading size of supernode
    local ldSn = S_:ptr(sn + 1) - S_:ptr(sn)

    -- number of columns in the supernode
    local sn_size = S_:snStart(sn + 1) - S_:snStart(sn)

    -- first colums of the supernode
    local sn_start = S_:snStart(sn)

    -- index to access S->rows for this supernode
    local start_row = S_:ptr(sn)

    -- number of blocks of columns
    local n_blocks = idiv(sn_size - 1, nb) + 1

    -- index to access snColumns[sn]
    local SnCol_ind = 0

    if sn_size < nb then
        -- Fast solve
        -- If supernode is small, avoid making BLAS calls
        local jb = sn_size
        local x_start = sn_start

        local current_swaps = nil
        local any_swaps_in_block = false

        if options_.pivoting then
            any_swaps_in_block = self.any_swaps_[sn][0] ~= 0
            if any_swaps_in_block then
                current_swaps = self.swaps_[sn]
                -- apply swaps to portion of rhs that is affected
                permuteWithSwaps(x, xo + x_start, current_swaps, 0, jb)
            end
        end

        for row = 0, jb - 1 do
            for col = 0, row - 1 do
                x[xo + x_start + row] = x[xo + x_start + row] - columns[col + jb * row] * x[xo + x_start + col]
            end
        end

        for row = jb, ldSn - 1 do
            if defer then
                local row_to_write = rows_[start_row + row]
                if row_to_write < end_col_in_task then
                    for col = 0, jb - 1 do
                        local r = xo + rows_[start_row + row]
                        x[r] = x[r] - columns[col + jb * row] * x[xo + x_start + col]
                    end
                else
                    local task_rows, task_vals = self.task_rows_[task], self.task_vals_[task]
                    vecPush(task_rows, rows_[start_row + row])
                    vecPush(task_vals, 0.0)
                    for col = 0, jb - 1 do
                        task_vals[task_vals.n - 1] = task_vals[task_vals.n - 1] +
                            columns[col + jb * row] * x[xo + x_start + col]
                    end
                end
            else
                for col = 0, jb - 1 do
                    local r = xo + rows_[start_row + row]
                    x[r] = x[r] - columns[col + jb * row] * x[xo + x_start + col]
                end
            end
        end

        if any_swaps_in_block and options_.pivoting then
            -- apply inverse swaps
            permuteWithSwaps(x, xo + x_start, current_swaps, 0, jb, true)
        end
    else
        -- go through blocks of columns for this supernode
        for j = 0, n_blocks - 1 do
            -- number of columns in the block
            local jb = math_min(nb, sn_size - nb * j)

            -- number of entries in diagonal part
            local diag_entries = jb * jb

            -- index to access vector x
            local x_start = sn_start + nb * j

            local current_swaps = nil
            local any_swaps_in_block = false

            if options_.pivoting then
                any_swaps_in_block = self.any_swaps_[sn][j] ~= 0
                if any_swaps_in_block then
                    current_swaps = nb * j
                    -- apply swaps to portion of rhs that is affected
                    permuteWithSwaps(x, xo + x_start, self.swaps_[sn], current_swaps, jb)
                end
            end

            Hipo.callAndTime_dtrsv("U", "T", "U", jb, columns, SnCol_ind, jb, x, xo + x_start, 1, self.data_)

            SnCol_ind = SnCol_ind + diag_entries

            -- temporary space for gemv
            local gemv_size = ldSn - nb * j - jb
            if gemv_size > 0 then
                Hipo.callAndTime_dgemv("T", jb, gemv_size, 1.0, columns, SnCol_ind, jb, x, xo + x_start, 1, 0.0,
                    work, 0, 1, self.data_)

                SnCol_ind = SnCol_ind + jb * gemv_size

                -- scatter solution of gemv
                for i = 0, gemv_size - 1 do
                    local row = rows_[start_row + nb * j + jb + i]

                    if defer then
                        if row < end_col_in_task then
                            x[xo + row] = x[xo + row] - work[i]
                        else
                            vecPush(self.task_rows_[task], row)
                            vecPush(self.task_vals_[task], work[i])
                        end
                    else
                        x[xo + row] = x[xo + row] - work[i]
                    end
                end
            end

            if any_swaps_in_block and options_.pivoting then
                -- apply inverse swaps
                permuteWithSwaps(x, xo + x_start, self.swaps_[sn], current_swaps, jb, true)
            end
        end
    end
end

function HybridSolveHandler:processForwardTask(task, x, xo)
    local S_ = self.S_
    local first_child_, next_child_ = self.first_child_, self.next_child_

    -- wait for children to complete (tg.spawn of each child, then tg.taskWait(): in order)
    local child = first_child_[task]
    while child ~= -1 do
        self:processForwardTask(child, x, xo)
        child = next_child_[child]
    end

    vecClear(self.task_rows_[task])
    vecClear(self.task_vals_[task])

    local list = S_:schedule().sn_per_task[task]
    local lead_sn = list[list.n - 1]
    local end_col_in_task = S_:snStart(lead_sn + 1)

    -- assembel contributions of children
    child = first_child_[task]
    while child ~= -1 do
        local child_rows, child_vals = self.task_rows_[child], self.task_vals_[child]
        for i = 0, child_rows.n - 1 do
            if child_rows[i] < end_col_in_task then
                x[xo + child_rows[i]] = x[xo + child_rows[i]] - child_vals[i]
            else
                vecPush(self.task_rows_[task], child_rows[i])
                vecPush(self.task_vals_[task], child_vals[i])
            end
        end
        child = next_child_[child]
    end

    for s = 0, list.n - 1 do
        if s % 8 == 7 then H.tick() end -- (the port's yield point)
        self:processForwardSn(list[s], x, xo, self.parallel_gemv_workspace_[task], task, end_col_in_task)
    end
    H.tick() -- (the port's yield point)
end

function HybridSolveHandler:forwardSolve(x, xo)
    xo = xo or 0
    local S_ = self.S_
    if self.options_.parallel_forward and S_:schedule().valid then
        -- Hard to parallelise: a sn depends on its children in the tree; multiple
        -- children may be writing to the same location in x at the same time.
        -- Special care is needed for the writes, involving private buffers.
        local count = S_:schedule():count()
        for i = self.task_rows_.n, count - 1 do self.task_rows_[i] = vec() end
        self.task_rows_.n = count
        for i = self.task_vals_.n, count - 1 do self.task_vals_[i] = vec() end
        self.task_vals_.n = count

        for task = 0, count - 1 do
            if S_:schedule().task_parent[task] == -1 then
                self:processForwardTask(task, x, xo)
            end
        end
    else
        for sn = 0, S_:sn() - 1 do
            if sn % 8 == 7 then H.tick() end -- (the port's yield point)
            self:processForwardSn(sn, x, xo, self.serial_gemv_workspace_)
        end
    end
end

function HybridSolveHandler:processBackwardSn(sn, x, xo, work)
    -- Blas calls: dtrsv, dgemv
    -- supernode columns in format FH
    local S_, options_ = self.S_, self.options_
    local nb = options_.nb
    local columns = self.sn_columns_[sn]
    local rows_ = S_.rows_
    local permuteWithSwaps = Hipo.permuteWithSwaps

    -- leading size of supernode
    local ldSn = S_:ptr(sn + 1) - S_:ptr(sn)

    -- number of columns in the supernode
    local sn_size = S_:snStart(sn + 1) - S_:snStart(sn)

    -- first colums of the supernode
    local sn_start = S_:snStart(sn)

    -- index to access S->rows for this supernode
    local start_row = S_:ptr(sn)

    -- number of blocks of columns
    local n_blocks = idiv(sn_size - 1, nb) + 1

    -- index to access snColumns[sn]
    -- initialised with the total number of entries of snColumns[sn]
    local SnCol_ind = columns.n - Hipo.extra_space_frontal

    if sn_size < nb then
        -- Fast solve
        -- If supernode is small, avoid making BLAS calls
        local jb = sn_size
        local x_start = sn_start

        local current_swaps = nil
        local any_swaps_in_block = false

        if options_.pivoting then
            any_swaps_in_block = self.any_swaps_[sn][0] ~= 0
            if any_swaps_in_block then
                current_swaps = self.swaps_[sn]
                -- apply swaps to portion of rhs that is affected
                permuteWithSwaps(x, xo + x_start, current_swaps, 0, jb)
            end
        end

        for row = ldSn - 1, jb, -1 do
            for col = jb - 1, 0, -1 do
                x[xo + x_start + col] = x[xo + x_start + col] -
                    columns[col + row * jb] * x[xo + rows_[start_row + row]]
            end
        end

        for row = jb - 1, 0, -1 do
            for col = row - 1, 0, -1 do
                x[xo + x_start + col] = x[xo + x_start + col] - columns[col + row * jb] * x[xo + x_start + row]
            end
        end

        if any_swaps_in_block and options_.pivoting then
            -- apply inverse swaps
            permuteWithSwaps(x, xo + x_start, current_swaps, 0, jb, true)
        end
    else
        -- go through blocks of columns for this supernode in reverse order
        for j = n_blocks - 1, 0, -1 do
            -- number of columns in the block
            local jb = math_min(nb, sn_size - nb * j)

            -- number of entries in diagonal part
            local diag_entries = jb * jb

            -- index to access vector x
            local x_start = sn_start + nb * j

            local current_swaps = nil
            local any_swaps_in_block = false

            if options_.pivoting then
                any_swaps_in_block = self.any_swaps_[sn][j] ~= 0
                if any_swaps_in_block then
                    current_swaps = nb * j
                    -- apply swaps to portion of rhs that is affected
                    permuteWithSwaps(x, xo + x_start, self.swaps_[sn], current_swaps, jb)
                end
            end

            -- temporary space for gemv
            local gemv_size = ldSn - nb * j - jb
            if gemv_size > 0 then
                -- scatter entries into y
                for i = 0, gemv_size - 1 do
                    local row = rows_[start_row + nb * j + jb + i]
                    work[i] = x[xo + row]
                end

                SnCol_ind = SnCol_ind - jb * gemv_size
                Hipo.callAndTime_dgemv("N", jb, gemv_size, -1.0, columns, SnCol_ind, jb, work, 0, 1, 1.0, x,
                    xo + x_start, 1, self.data_)
            end

            SnCol_ind = SnCol_ind - diag_entries
            Hipo.callAndTime_dtrsv("U", "N", "U", jb, columns, SnCol_ind, jb, x, xo + x_start, 1, self.data_)

            if any_swaps_in_block and options_.pivoting then
                -- apply inverse swaps
                permuteWithSwaps(x, xo + x_start, self.swaps_[sn], current_swaps, jb, true)
            end
        end
    end
end

function HybridSolveHandler:processBackwardTask(task, x, xo)
    local list = self.S_:schedule().sn_per_task[task]
    for s = list.n - 1, 0, -1 do
        if s % 8 == 7 then H.tick() end -- (the port's yield point)
        local sn = list[s]
        self:processBackwardSn(sn, x, xo, self.parallel_gemv_workspace_[task])
    end
    H.tick() -- (the port's yield point)

    -- wait for children to complete (tg.spawn of each child, then tg.taskWait(): in order)
    local child = self.first_child_[task]
    while child ~= -1 do
        self:processBackwardTask(child, x, xo)
        child = self.next_child_[child]
    end
end

function HybridSolveHandler:backwardSolve(x, xo)
    xo = xo or 0
    local S_ = self.S_
    if self.options_.parallel_backward and S_:schedule().valid then
        -- Easy to parallelise: a sn depends on its ancestors in the tree; the
        -- ancestor is the only sn running in a given branch when it writes the
        -- update, so no special care needs to be taken for the writes. Respecting
        -- the dependencies of the tree is enough.
        for task = 0, S_:schedule():count() - 1 do
            if S_:schedule().task_parent[task] == -1 then
                self:processBackwardTask(task, x, xo)
            end
        end
    else
        for sn = S_:sn() - 1, 0, -1 do
            if sn % 8 == 7 then H.tick() end -- (the port's yield point)
            self:processBackwardSn(sn, x, xo, self.serial_gemv_workspace_)
        end
    end
end

function HybridSolveHandler:processDiagSn(sn, x, xo)
    -- supernode columns in format FH
    local S_, options_ = self.S_, self.options_
    local nb = options_.nb
    local columns = self.sn_columns_[sn]
    local pivot_2x2 = self.pivot_2x2_[sn]
    local permuteWithSwaps = Hipo.permuteWithSwaps

    -- leading size of supernode
    local ldSn = S_:ptr(sn + 1) - S_:ptr(sn)

    -- number of columns in the supernode
    local sn_size = S_:snStart(sn + 1) - S_:snStart(sn)

    -- first colums of the supernode
    local sn_start = S_:snStart(sn)

    -- number of blocks of columns
    local n_blocks = idiv(sn_size - 1, nb) + 1

    -- index to access diagonal part of block
    local diag_start = 0

    -- go through blocks of columns for this supernode
    for j = 0, n_blocks - 1 do
        -- number of columns in the block
        local jb = math_min(nb, sn_size - nb * j)

        local current_swaps = nil
        local any_swaps_in_block = false

        if options_.pivoting then
            any_swaps_in_block = self.any_swaps_[sn][j] ~= 0
            if any_swaps_in_block then
                current_swaps = nb * j
                -- apply swaps to portion of rhs that is affected
                permuteWithSwaps(x, xo + sn_start + nb * j, self.swaps_[sn], current_swaps, jb)
            end
        end

        local current_2x2 = nb * j
        local step = 1

        -- go through columns of block
        local col = 0
        while col < jb do
            local xi = xo + sn_start + nb * j + col
            if pivot_2x2[current_2x2 + col] == 0.0 then
                -- 1x1 pivots
                step = 1
                local inv_d = columns[diag_start + col + jb * col]
                x[xi] = x[xi] * inv_d
            else
                -- 2x2 pivots
                step = 2

                -- inverse of 2x2 pivot
                local i_d1 = columns[diag_start + col + jb * col]
                local i_d2 = columns[diag_start + col + 1 + jb * (col + 1)]
                local i_off = pivot_2x2[current_2x2 + col]

                local x1 = x[xi]
                local x2 = x[xi + 1]

                x[xi] = i_d1 * x1 + i_off * x2
                x[xi + 1] = i_d2 * x2 + i_off * x1
            end
            col = col + step
        end

        if any_swaps_in_block and options_.pivoting then
            -- apply inverse swaps
            permuteWithSwaps(x, xo + sn_start + nb * j, self.swaps_[sn], current_swaps, jb, true)
        end

        -- move diag_start forward by number of diagonal entries in block
        diag_start = diag_start + jb * jb

        -- move diag_start forward by number of sub-diagonal entries in block
        diag_start = diag_start + (ldSn - nb * j - jb) * jb
    end
end

function HybridSolveHandler:diagSolve(x, xo)
    xo = xo or 0
    -- options_.parallel_diag: highs::parallel::for_each over the supernodes,
    -- which on one thread is this loop
    for sn = 0, self.S_:sn() - 1 do
        if sn % 16 == 15 then H.tick() end -- (the port's yield point)
        self:processDiagSn(sn, x, xo)
    end
end

function HybridSolveHandler:inertia(tol)
    -- Returns pos, neg, zero.
    local pos = 0
    local neg = 0
    local zero = 0

    local S_ = self.S_
    local nb = self.options_.nb

    for sn = 0, S_:sn() - 1 do
        local columns = self.sn_columns_[sn]
        local pivot_2x2 = self.pivot_2x2_[sn]

        -- leading size of supernode
        local ldSn = S_:ptr(sn + 1) - S_:ptr(sn)

        -- number of columns in the supernode
        local sn_size = S_:snStart(sn + 1) - S_:snStart(sn)

        -- number of blocks of columns
        local n_blocks = idiv(sn_size - 1, nb) + 1

        -- index to access diagonal part of block
        local diag_start = 0

        -- go through blocks of columns for this supernode
        for j = 0, n_blocks - 1 do
            -- number of columns in the block
            local jb = math_min(nb, sn_size - nb * j)
            local current_2x2 = nb * j
            local step = 1

            -- go through columns of block
            local col = 0
            while col < jb do
                if pivot_2x2[current_2x2 + col] == 0.0 then
                    -- 1x1 pivots
                    step = 1
                    local inv_d = columns[diag_start + col + jb * col]
                    local pivot = 1.0 / inv_d

                    if pivot > tol then
                        pos = pos + 1
                    elseif pivot < -tol then
                        neg = neg + 1
                    else
                        zero = zero + 1
                    end
                else
                    -- 2x2 pivots
                    step = 2

                    -- inverse of 2x2 pivot
                    local i_d1 = columns[diag_start + col + jb * col]
                    local i_d2 = columns[diag_start + col + 1 + jb * (col + 1)]
                    local i_off = pivot_2x2[current_2x2 + col]

                    -- determinant and trace of inverse
                    local i_det = i_d1 * i_d2 - i_off * i_off
                    local i_trace = i_d1 + i_d2

                    -- determinant and trace of 2x2 pivot
                    local det = 1.0 / i_det
                    local trace = det * i_trace

                    if math_abs(det) < tol then
                        -- det is zero, so at least one pivot is zero
                        zero = zero + 1

                        if trace > tol then
                            pos = pos + 1
                        elseif trace < -tol then
                            neg = neg + 1
                        else
                            zero = zero + 1
                        end
                    elseif det > tol then
                        -- det is positive, so pivots have same sign
                        if trace > 0 then
                            pos = pos + 2
                        else
                            -- as in HiGHS: neg -= 2
                            neg = neg - 2
                        end
                    else
                        -- indefinite 2x2 pivot
                        pos = pos + 1
                        neg = neg + 1
                    end
                end
                col = col + step
            end

            -- move diag_start forward by number of diagonal entries in block
            diag_start = diag_start + jb * jb

            -- move diag_start forward by number of sub-diagonal entries in block
            diag_start = diag_start + (ldSn - nb * j - jb) * jb
        end
    end
    return pos, neg, zero
end
