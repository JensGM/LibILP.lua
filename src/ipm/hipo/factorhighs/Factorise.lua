-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/Factorise.cpp and Factorise.h, HiGHS 1.16.0. MIT licence.
--
-- Factorise.new(S, n, nz, rowsM, ptrM, valM, FH_opt, logger, data, sn_columns, stack):
-- rowsM, ptrM, valM are tables (the C pointers) read from index 0;
-- sn_columns is the vector of vectors that FHsolver keeps; stack a CliqueStack
-- or nil. fact_obj:run(num) returns true on failure (bool, as in HiGHS).
--
-- One thread: with parallel_tree the children of a supernode, spawned as tasks
-- in HiGHS, are processed one after the other before the supernode itself.
-- A matrix whose size is not the size of S makes run() return true at once:
-- HiGHS goes on there with empty vectors and reads past their end.
local H = LibILP.highs
local Hipo = H.Hipo

local vec, vecNew, vecAssign = H.vec, H.vecNew, H.vecAssign
local math_abs = math.abs
local kHighsInf = H.kHighsInf

local Factorise = {}
Factorise.__index = Factorise
Hipo.Factorise = Factorise

function Factorise.new(S, n, nz, rowsM, ptrM, valM, FH_opt, logger, data, sn_columns, stack)
    local self = setmetatable({
        -- matrix to factorise
        rowsM_ = vec(),
        ptrM_ = vec(),
        valM_ = vec(),
        n_ = 0,
        nzM_ = 0,

        -- symbolic factorisation
        S_ = S,

        -- children in supernodal elimination tree
        first_child_ = vec(),
        next_child_ = vec(),

        -- reverse linked lists of chidlren
        first_child_reverse_ = vec(),
        next_child_reverse_ = vec(),

        -- generated elements, aka Schur complements.
        schur_contribution_ = { n = 0 },

        -- columns of L, stored as dense supernodes
        sn_columns_ = sn_columns,

        -- swaps of columns for each supernode, ordered locally within a block
        swaps_ = { n = 0 },

        -- Information about 2x2 pivots.
        pivot_2x2_ = { n = 0 },

        -- largest diagonal element in the original matrix and norms of columns
        max_diag_ = 0.0,
        min_diag_ = 0.0,
        M_norm1_ = 0.0,

        -- regularisation
        total_reg_ = vec(),

        -- flag to stop computation
        flag_stop_ = false,

        logger_ = logger,
        data_ = data,
        FH_opt_ = FH_opt,

        stack_ = stack,

        size_ok_ = false,
    }, Factorise)

    -- Input the symmetric matrix to be factorised in CSC format and the symbolic
    -- factorisation coming from Analyse.
    -- Only the lower triangular part of the matrix is used.
    -- Diagonal entries must be stored for each column, even if zero.

    self.n_ = n

    if self.n_ ~= S:size() then
        if logger then
            logger:printInfo("Matrix provided to Factorise has size incompatible with symbolic object.\n")
        end
        return self
    end
    self.size_ok_ = true

    -- Make a copy of the matrix to be factorised
    local rowsM_, valM_, ptrM_ = self.rowsM_, self.valM_, self.ptrM_
    for i = 0, nz - 1 do
        rowsM_[i] = rowsM[i]
        valM_[i] = valM[i]
    end
    rowsM_.n, valM_.n = nz, nz
    for i = 0, n do ptrM_[i] = ptrM[i] end
    ptrM_.n = n + 1

    -- adjust data if one-based indexing is used
    if FH_opt.one_indexing then
        for i = 0, rowsM_.n - 1 do rowsM_[i] = rowsM_[i] - 1 end
        for i = 0, ptrM_.n - 1 do ptrM_[i] = ptrM_[i] - 1 end
    end

    -- Permute the matrix.
    -- This also removes any entry not in the lower triangle.
    self:permute(S:iperm())

    self.nzM_ = ptrM_[ptrM_.n - 1]

    -- Double transpose to sort columns
    local temp_ptr = vecNew(self.n_ + 1, 0)
    local temp_rows = vecNew(self.nzM_, 0)
    local temp_val = vecNew(self.nzM_, 0.0)
    Hipo.transpose(ptrM_, rowsM_, valM_, temp_ptr, temp_rows, temp_val)
    Hipo.transpose(temp_ptr, temp_rows, temp_val, ptrM_, rowsM_, valM_)

    -- create linked lists of children in supernodal elimination tree
    Hipo.childrenLinkedList(S:snParent(), self.first_child_, self.next_child_)

    -- create reverse linked lists of children
    self.first_child_reverse_ = H.vecCopy(self.first_child_)
    self.next_child_reverse_ = H.vecCopy(self.next_child_)
    Hipo.reverseLinkedList(self.first_child_reverse_, self.next_child_reverse_)

    -- compute largest diagonal entry in absolute value
    self.max_diag_ = 0.0
    self.min_diag_ = kHighsInf
    for col = 0, self.n_ - 1 do
        local val = math_abs(valM_[ptrM_[col]])
        if self.max_diag_ < val then self.max_diag_ = val end
        if val < self.min_diag_ then self.min_diag_ = val end
    end

    -- one norm of columns of M
    local one_norm_cols = vecNew(self.n_, 0.0)
    for col = 0, self.n_ - 1 do
        for el = ptrM_[col], ptrM_[col + 1] - 1 do
            local row = rowsM_[el]
            local val = valM_[el]
            one_norm_cols[col] = one_norm_cols[col] + math_abs(val)
            if row ~= col then one_norm_cols[row] = one_norm_cols[row] + math_abs(val) end
        end
    end
    -- *std::max_element
    local norm1 = one_norm_cols[0]
    for i = 1, one_norm_cols.n - 1 do
        if norm1 < one_norm_cols[i] then norm1 = one_norm_cols[i] end
    end
    self.M_norm1_ = norm1

    data:setNorms(self.M_norm1_, self.max_diag_)
    return self
end

function Factorise:permute(iperm)
    Hipo.permuteSym(iperm, self.ptrM_, self.rowsM_, self.valM_, true)
end

function Factorise:processSupernode(sn)
    -- Assemble frontal matrix for supernode sn, perform partial factorisation and
    -- store the result.
    local S_, stack_, logger_ = self.S_, self.stack_, self.logger_

    local parallel = self.FH_opt_.parallel_tree
    local serial = not parallel

    if self.flag_stop_ then return end

    if parallel then
        -- spawn children of this supernode in forward order (one thread: they
        -- run here, one after the other)
        local child_to_spawn = self.first_child_[sn]
        while child_to_spawn ~= -1 do
            self:processSupernode(child_to_spawn)
            child_to_spawn = self.next_child_[child_to_spawn]
        end
    end

    -- ===================================================
    -- Supernode information
    -- ===================================================
    -- first and last+1 column of the supernodes
    local sn_begin = S_:snStart(sn)
    local sn_end = S_:snStart(sn + 1)
    local sn_size = sn_end - sn_begin

    -- When the tree is processed in serial, use CliqueStack to store the cliques.
    -- Otherwise, use local storage in FormatHandler.
    local clique_ptr, clique_offset = nil, nil
    if serial then
        local reallocation
        clique_ptr, clique_offset, reallocation = stack_:setup(S_:cliqueSize(sn))
        if reallocation and logger_ then
            logger_:printInfo("Reallocation of CliqueStack\n")
        end
    end

    -- initialise the format handler
    -- this also allocates space for the frontal matrix and schur complement
    local FH = Hipo.HybridHybridFormatHandler.new(S_, sn, self.data_, self.sn_columns_[sn], clique_ptr,
        clique_offset, self.FH_opt_)

    -- ===================================================
    -- Assemble original matrix M into frontal
    -- ===================================================
    local ptrM_, valM_, relind_cols_ = self.ptrM_, self.valM_, S_.relind_cols_
    -- j is relative column index in the frontal matrix
    for j = 0, sn_size - 1 do
        -- column index in the original matrix
        local col = sn_begin + j

        -- go through the column
        for el = ptrM_[col], ptrM_[col + 1] - 1 do
            -- relative row index in the frontal matrix
            local i = relind_cols_[el]

            FH:assembleFrontal(i, j, valM_[el])
        end
    end

    -- ===================================================
    -- Assemble frontal matrices of children
    -- ===================================================
    local child_sn = self.first_child_reverse_[sn]
    while child_sn ~= -1 do
        -- Child contribution is found:
        -- - in cliquestack, if we are processing the tree in serial.
        -- - in schur_contribution_ if we are processing the tree in parallel.
        -- Children are always summed from last to first.

        local child_clique, child_offset

        if parallel then
            if self.flag_stop_ then return end

            child_clique, child_offset = self.schur_contribution_[child_sn], 0

            if child_clique.n == 0 then
                if logger_ then
                    logger_:printInfo("Missing child supernode contribution\n")
                end
                self.flag_stop_ = true
                return
            end
        else
            local child
            child_clique, child_offset, child = stack_:getChild()
        end

        FH:assembleChild(child_sn, child_clique, child_offset)

        -- Schur contribution of the child is no longer needed
        if parallel then
            Hipo.freeVector(self.schur_contribution_[child_sn])
        else
            stack_:popChild()
        end

        -- move on to the next child
        child_sn = self.next_child_reverse_[child_sn]
    end

    if self.flag_stop_ then return end

    -- ===================================================
    -- Partial factorisation
    -- ===================================================
    -- threshold for regularisation
    -- const double reg_thresh = max_diag_ * kDynamicDiagCoeff;
    local reg_thresh = self.M_norm1_ * Hipo.kDynamicDiagCoeff

    local flag = FH:denseFactorise(reg_thresh)
    if flag ~= 0 then
        self.flag_stop_ = true

        if logger_ and flag == Hipo.kRetInvalidInput then
            logger_:printInfo("DenseFact: invalid input\n")
        elseif logger_ and flag == Hipo.kRetInvalidPivot then
            logger_:printInfo("DenseFact: invalid pivot\n")
        end

        return
    end

    -- compute largest elements in factorisation
    FH:extremeEntries()

    -- terminate the format handler
    FH:terminate(self.schur_contribution_[sn], self.total_reg_, self.swaps_[sn], self.pivot_2x2_[sn])

    if serial then stack_:pushWork(sn) end
end

function Factorise:processTreeSerial()
    if not self.stack_ then
        -- processing the tree in serial requires a CliqueStack
        self.flag_stop_ = true
        return
    end
    if self.stack_:empty() then self.stack_:init(self.S_:maxStackSize()) end
    for sn = 0, self.S_:sn() - 1 do
        self:processSupernode(sn)
        H.tick()
    end
end

function Factorise:processTreeParallel()
    -- spawn roots (one thread: in order)
    for sn = 0, self.S_:sn() - 1 do
        if self.S_:snParent(sn) == -1 then
            self:processSupernode(sn)
        end
    end
end

-- vec of vecs resized to count, the new entries empty vectors
local function resizeVectors(v, count)
    for i = v.n, count - 1 do v[i] = vec() end
    v.n = count
end

function Factorise:run(num)
    if not self.size_ok_ then return true end

    local S_ = self.S_
    vecAssign(self.total_reg_, self.n_, 0.0)

    -- allocate space
    resizeVectors(self.schur_contribution_, S_:sn())
    resizeVectors(self.swaps_, S_:sn())
    resizeVectors(self.pivot_2x2_, S_:sn())

    -- This should actually allocate only the first time, then sn_columns_ reuses
    -- the memory of previous factorisations.
    resizeVectors(self.sn_columns_, S_:sn())

    if self.FH_opt_.parallel_tree then
        self:processTreeParallel()
    else
        self:processTreeSerial()
    end

    if self.flag_stop_ then return true end

    Hipo.permuteVector(self.total_reg_, S_:iperm())

    -- move factorisation to numerical object
    num.S_ = S_
    num.sn_columns_ = self.sn_columns_
    num.total_reg_ = self.total_reg_
    num.swaps_ = self.swaps_
    num.pivot_2x2_ = self.pivot_2x2_
    num.data_ = self.data_
    num.options_ = self.FH_opt_
    self.total_reg_, self.swaps_, self.pivot_2x2_ = vec(), { n = 0 }, { n = 0 }

    if num:prepare() ~= 0 then return true end

    return false
end
