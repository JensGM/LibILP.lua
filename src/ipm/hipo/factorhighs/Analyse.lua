-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/Analyse.cpp and Analyse.h, HiGHS 1.16.0. MIT licence.
--
-- Analyse.new(n, nz, rows, ptr, signs, FH_opt, logger, data, perm): rows,
-- ptr, signs and perm are tables (the C pointers), read from index 0.
-- an_obj:run(S) fills the Symbolic S and returns a RetValue.
-- Out-parameters: flops, spops = self:relaxSnMaxNz(), self:relaxSnNetOps();
-- ratio_fake, flops, spops = self:doRelaxSnMaxNz(max_artificial_nz);
-- fr_entries, cl_entries = self:computeStorage(fr, sz).
--
-- std::sort, used here twice to order children, is the local stdSort: the
-- algorithm of GNU libstdc++ (introsort, then insertion sort), so that equal
-- keys come out in the order HiGHS built with GCC gives them.
--
-- util/HighsDisjointSets.h is not ported yet: what this file needs of it is
-- the local DisjointSets below (HighsDisjointSets<false>).
local H = LibILP.highs
local Hipo = H.Hipo

local vec, vecNew, vecAssign, vecResize, vecPush, vecCopy = H.vec, H.vecNew, H.vecAssign, H.vecResize, H.vecPush,
    H.vecCopy
local math_abs, math_floor = math.abs, math.floor
local kHighsInf = H.kHighsInf

local transpose, inversePerm, permuteSym, childrenLinkedList, dfsPostorder, processEdge, subtreeSize, snSpops,
snFlops, counts2Ptr, getDiagStart, maxDepthTree, permuteVector =
    Hipo.transpose, Hipo.inversePerm, Hipo.permuteSym, Hipo.childrenLinkedList, Hipo.dfsPostorder,
    Hipo.processEdge, Hipo.subtreeSize, Hipo.snSpops, Hipo.snFlops, Hipo.counts2Ptr, Hipo.getDiagStart,
    Hipo.maxDepthTree, Hipo.permuteVector

local int32_limit = 2147483647
local int64_limit = math.huge -- std::numeric_limits<int64_t>::max(), only compared with

-- C++ integer division of two Int (truncates toward zero)
local function idiv(a, b)
    local q = a / b
    if q >= 0 then return math_floor(q) end
    return math.ceil(q)
end

-- std::max and std::min
local cmax, cmin = H.stdmax, H.stdmin -- (NaN-safe in the game: util/HighsVec)

-- dst = std::move(src) for a vector the object holds
local function moveInto(dst, src)
    for i = 0, src.n - 1 do dst[i] = src[i] end
    for i = src.n, dst.n - 1 do dst[i] = nil end
    dst.n = src.n
end

--------------------------------------------------------------------------
-- std::sort(v, v + n, comp), as GNU libstdc++ does it
--------------------------------------------------------------------------
local kThreshold = 16

local function adjustHeap(v, first, holeIndex, len, value, comp)
    local topIndex = holeIndex
    local secondChild = holeIndex
    while secondChild < idiv(len - 1, 2) do
        secondChild = 2 * (secondChild + 1)
        if comp(v[first + secondChild], v[first + secondChild - 1]) then secondChild = secondChild - 1 end
        v[first + holeIndex] = v[first + secondChild]
        holeIndex = secondChild
    end
    if len % 2 == 0 and secondChild == idiv(len - 2, 2) then
        secondChild = 2 * (secondChild + 1)
        v[first + holeIndex] = v[first + secondChild - 1]
        holeIndex = secondChild - 1
    end
    -- __push_heap
    local parent = idiv(holeIndex - 1, 2)
    while holeIndex > topIndex and comp(v[first + parent], value) do
        v[first + holeIndex] = v[first + parent]
        holeIndex = parent
        parent = idiv(holeIndex - 1, 2)
    end
    v[first + holeIndex] = value
end

local function heapSort(v, first, last, comp)
    -- __partial_sort(first, last, last): make_heap, then sort_heap
    local len = last - first
    if len >= 2 then
        local parent = idiv(len - 2, 2)
        while true do
            adjustHeap(v, first, parent, len, v[first + parent], comp)
            if parent == 0 then break end
            parent = parent - 1
        end
    end
    while last - first > 1 do
        last = last - 1
        local value = v[last]
        v[last] = v[first]
        adjustHeap(v, first, 0, last - first, value, comp)
    end
end

local function moveMedianToFirst(v, result, a, b, c, comp)
    local function swap(i, j) v[i], v[j] = v[j], v[i] end
    if comp(v[a], v[b]) then
        if comp(v[b], v[c]) then
            swap(result, b)
        elseif comp(v[a], v[c]) then
            swap(result, c)
        else
            swap(result, a)
        end
    elseif comp(v[a], v[c]) then
        swap(result, a)
    elseif comp(v[b], v[c]) then
        swap(result, c)
    else
        swap(result, b)
    end
end

local function unguardedPartition(v, first, last, pivot, comp)
    while true do
        while comp(v[first], v[pivot]) do first = first + 1 end
        last = last - 1
        while comp(v[pivot], v[last]) do last = last - 1 end
        if not (first < last) then return first end
        v[first], v[last] = v[last], v[first]
        first = first + 1
    end
end

local function introsortLoop(v, first, last, depth_limit, comp)
    while last - first > kThreshold do
        if depth_limit == 0 then
            heapSort(v, first, last, comp)
            return
        end
        depth_limit = depth_limit - 1
        local mid = first + idiv(last - first, 2)
        moveMedianToFirst(v, first, first + 1, mid, last - 1, comp)
        local cut = unguardedPartition(v, first + 1, last, first, comp)
        introsortLoop(v, cut, last, depth_limit, comp)
        last = cut
    end
end

local function unguardedLinearInsert(v, last, comp)
    local val = v[last]
    local next = last - 1
    while comp(val, v[next]) do
        v[last] = v[next]
        last = next
        next = next - 1
    end
    v[last] = val
end

local function insertionSort(v, first, last, comp)
    if first == last then return end
    for i = first + 1, last - 1 do
        if comp(v[i], v[first]) then
            local val = v[i]
            for k = i, first + 1, -1 do v[k] = v[k - 1] end
            v[first] = val
        else
            unguardedLinearInsert(v, i, comp)
        end
    end
end

local function stdSort(v, n, comp)
    if n == 0 then return end
    -- __lg(n) * 2
    local lg = 0
    while 2 ^ (lg + 1) <= n do lg = lg + 1 end
    introsortLoop(v, 0, n, lg * 2, comp)
    -- __final_insertion_sort
    if n > kThreshold then
        insertionSort(v, 0, kThreshold, comp)
        for i = kThreshold, n - 1 do unguardedLinearInsert(v, i, comp) end
    else
        insertionSort(v, 0, n, comp)
    end
end

--------------------------------------------------------------------------
-- HighsDisjointSets<false> (util/HighsDisjointSets.h)
--------------------------------------------------------------------------
local DisjointSets = {}
DisjointSets.__index = DisjointSets

function DisjointSets.new(numItems)
    local self = setmetatable({ sizes = vec(), sets = vec(), linkCompressionStack = vec() }, DisjointSets)
    vecAssign(self.sizes, numItems, 1)
    vecResize(self.sets, numItems)
    for i = 0, numItems - 1 do self.sets[i] = i end
    return self
end

function DisjointSets:getSet(item)
    local sets = self.sets
    local repr = sets[item]

    if repr ~= sets[repr] then
        local stack = self.linkCompressionStack
        repeat
            vecPush(stack, item)
            item = repr
            repr = sets[repr]
        until repr == sets[repr]

        repeat
            local i = H.vecPop(stack)
            sets[i] = repr
        until stack.n == 0

        sets[item] = repr
    end

    return repr
end

function DisjointSets:merge(item1, item2)
    local repr1 = self:getSet(item1)
    local repr2 = self:getSet(item2)

    if repr1 == repr2 then return end

    local sets, sizes = self.sets, self.sizes
    if sizes[repr1] > sizes[repr2] then
        sets[repr2] = repr1
        sizes[repr1] = sizes[repr1] + sizes[repr2]
    else
        sets[repr1] = repr2
        sizes[repr2] = sizes[repr2] + sizes[repr1]
    end
end

--------------------------------------------------------------------------
-- Analyse
--------------------------------------------------------------------------

-- Class to perform the analyse phase of the factorisation.
-- The final symbolic factorisation is stored in an object of type Symbolic.
local Analyse = {}
Analyse.__index = Analyse
Hipo.Analyse = Analyse

function Analyse.new(n, nz, rows, ptr, signs, FH_opt, logger, data, perm)
    local self = setmetatable({
        ready_ = false,

        -- Matrix to be factorised, stored in upper and lower triangular format
        rows_upper_ = vec(),
        ptr_upper_ = vec(),
        rows_lower_ = vec(),
        ptr_lower_ = vec(),

        -- info about matrix and factor
        n_ = 0,
        nz_ = 0,
        nz_factor_ = 0,
        dense_ops_ = 0.0,
        dense_ops_norelax_ = 0.0,
        sparse_ops_ = 0.0,
        critical_ops_ = 0.0,
        signs_ = vec(),

        -- Permutation and inverse permutation
        perm_ = vec(),
        iperm_ = vec(),

        -- Elimination tree
        parent_ = vec(),

        -- postorder of the elimination tree
        postorder_ = vec(),

        -- number of entries in each column of L
        col_count_ = vec(),

        -- sparsity pattern of supernodes of L
        rows_sn_ = vec(),
        ptr_sn_ = vec(),

        sn_indices_ = vec(),

        -- fundamental supernodes information
        sn_count_ = 0,
        artificial_nz_ = 0,
        sn_belong_ = vec(),
        sn_start_ = vec(),
        sn_parent_ = vec(),

        -- temporary storage for relaxing supernodes
        fake_nz_ = vec(),
        merged_into_ = vec(),
        merged_sn_ = 0,

        -- relative indices of original columns wrt L columns
        relind_cols_ = vec(),

        -- relative indices of clique wrt parent
        relind_clique_ = { n = 0 },

        -- information about consecutive indices in relindClique
        consecutive_sums_ = { n = 0 },

        -- estimate of maximum storage
        serial_storage_ = 0.0,

        max_stack_size_ = 0,

        clique_block_start_ = { n = 0 },

        FH_opt_ = FH_opt,

        logger_ = logger,
        data_ = data,

        schedule_solve_ = Hipo.TreeSchedule.new(),

        ops_solve_ = 0.0,
        critical_ops_solve_ = 0.0,
        task_ops_solve_ = vec(),
    }, Analyse)

    -- Input the symmetric matrix to be analysed in CSC format.
    -- rows contains the row indices.
    -- ptr contains the starting points of each column.
    -- Only the lower triangular part is used.
    -- Diagonal entries must be stored for each column, even if zero.
    -- signs contains the sign that each pivot should have.

    self.n_ = n
    self.nz_ = nz

    local function copyOf(p, count)
        local v = vecNew(count, 0)
        for i = 0, count - 1 do v[i] = p[i] end
        return v
    end
    self.rows_lower_ = copyOf(rows, self.nz_)
    self.ptr_lower_ = copyOf(ptr, self.n_ + 1)
    self.signs_ = copyOf(signs, self.n_)
    self.perm_ = copyOf(perm, self.n_)

    -- adjust data if one-based indexing is used
    if self.FH_opt_.one_indexing then
        for _, v in ipairs({ self.rows_lower_, self.ptr_lower_, self.perm_ }) do
            for i = 0, v.n - 1 do v[i] = v[i] - 1 end
        end
    end

    -- Create upper triangular part
    vecResize(self.rows_upper_, self.nz_)
    vecResize(self.ptr_upper_, self.n_ + 1)
    transpose(self.ptr_lower_, self.rows_lower_, self.ptr_upper_, self.rows_upper_)

    -- Permute the matrix with identical permutation, to extract upper triangular
    -- part, if the input is not lower triangular.
    local id_perm = vecNew(self.n_, 0)
    for i = 0, self.n_ - 1 do id_perm[i] = i end
    self:permute(id_perm)

    -- actual number of nonzeros of only upper triangular part
    self.nz_ = self.ptr_upper_[self.ptr_upper_.n - 1]

    -- number of nonzeros potentially changed after Permute.
    vecResize(self.rows_upper_, self.nz_)

    -- double transpose to sort columns
    vecResize(self.ptr_lower_, self.n_ + 1)
    vecResize(self.rows_lower_, self.nz_)
    transpose(self.ptr_upper_, self.rows_upper_, self.ptr_lower_, self.rows_lower_)
    transpose(self.ptr_lower_, self.rows_lower_, self.ptr_upper_, self.rows_upper_)

    vecResize(self.iperm_, self.n_)
    inversePerm(self.perm_, self.iperm_)

    self.ready_ = true
    return self
end

function Analyse:permute(iperm)
    local empty_vals = { n = 0 }
    permuteSym(iperm, self.ptr_upper_, self.rows_upper_, empty_vals, false)
end

function Analyse:eTree()
    -- Find elimination tree.
    -- It works only for upper triangular matrices.
    -- The tree is stored in the vector parent:
    --  parent[i] = j
    -- means that j is the parent of i in the tree.
    -- For the root(s) of the tree, parent[root] = -1.

    local n_ = self.n_
    local parent_, ptr_upper_, rows_upper_ = self.parent_, self.ptr_upper_, self.rows_upper_
    vecResize(parent_, n_)
    local ancestor = vecNew(n_, 0)
    local next = 0

    for j = 0, n_ - 1 do
        -- initialise parent and ancestor, which are still unknown
        parent_[j] = -1
        ancestor[j] = -1

        for el = ptr_upper_[j], ptr_upper_[j + 1] - 1 do
            local i = rows_upper_[el]
            while i ~= -1 and i < j do
                -- next is used to move up the tree
                next = ancestor[i]

                -- ancestor keeps track of the known part of the tree, to avoid
                -- repeating (aka path compression): from j there is a known path to i
                ancestor[i] = j

                if next == -1 then parent_[i] = j end
                i = next
            end
        end
    end
end

function Analyse:postorder()
    -- Find a postordering of the elimination tree using depth first search
    local n_ = self.n_

    vecResize(self.postorder_, n_)

    -- create linked list of children
    local head, next = vec(), vec()
    childrenLinkedList(self.parent_, head, next)

    -- Execute depth first search only for root node(s)
    local start = 0
    for node = 0, n_ - 1 do
        if self.parent_[node] == -1 then
            start = dfsPostorder(node, start, head, next, self.postorder_)
        end
    end

    -- Permute elimination tree based on postorder
    local ipost = vecNew(n_, 0)
    inversePerm(self.postorder_, ipost)
    local new_parent = vecNew(n_, 0)
    for i = 0, n_ - 1 do
        if self.parent_[i] ~= -1 then
            new_parent[ipost[i]] = ipost[self.parent_[i]]
        else
            new_parent[ipost[i]] = -1
        end
    end
    self.parent_ = new_parent

    -- Permute matrix based on postorder
    self:permute(ipost)

    -- double transpose to sort columns and compute lower part
    transpose(self.ptr_upper_, self.rows_upper_, self.ptr_lower_, self.rows_lower_)
    transpose(self.ptr_lower_, self.rows_lower_, self.ptr_upper_, self.rows_upper_)

    -- Update perm and iperm
    permuteVector(self.perm_, self.postorder_)
    inversePerm(self.perm_, self.iperm_)
end

function Analyse:colCount()
    -- Columns count using skeleton matrix.
    -- Taken from Tim Davis "Direct Methods for Sparse Linear Systems".
    local n_ = self.n_
    local parent_, ptr_lower_, rows_lower_ = self.parent_, self.ptr_lower_, self.rows_lower_

    local first = vecNew(n_, -1)
    local ancestor = vecNew(n_, -1)
    local max_first = vecNew(n_, -1)
    local prev_leaf = vecNew(n_, -1)

    local col_count_ = self.col_count_
    vecResize(col_count_, n_)

    -- find first descendant
    for k = 0, n_ - 1 do
        local j = k
        col_count_[j] = (first[j] == -1) and 1 or 0
        while j ~= -1 and first[j] == -1 do
            first[j] = k
            j = parent_[j]
        end
    end

    -- each node belongs to a separate set
    for j = 0, n_ - 1 do ancestor[j] = j end

    for k = 0, n_ - 1 do
        local j = k

        -- if not a root, decrement
        if parent_[j] ~= -1 then col_count_[parent_[j]] = col_count_[parent_[j]] - 1 end

        -- process edges of matrix
        for el = ptr_lower_[j], ptr_lower_[j + 1] - 1 do
            processEdge(j, rows_lower_[el], first, max_first, col_count_, prev_leaf, ancestor)
        end

        if parent_[j] ~= -1 then ancestor[j] = parent_[j] end
    end

    -- sum contributions from each child
    for j = 0, n_ - 1 do
        if parent_[j] ~= -1 then
            col_count_[parent_[j]] = col_count_[parent_[j]] + col_count_[j]
        end
    end

    -- compute nonzeros of L
    self.dense_ops_norelax_ = 0.0
    self.nz_factor_ = 0
    for j = 0, n_ - 1 do
        self.nz_factor_ = self.nz_factor_ + col_count_[j]
        self.dense_ops_norelax_ = self.dense_ops_norelax_ + (col_count_[j] - 1) * (col_count_[j] - 1)
    end
end

function Analyse:fundamentalSupernodes()
    -- Find fundamental supernodes.
    local n_ = self.n_
    local parent_, ptr_lower_, rows_lower_ = self.parent_, self.ptr_lower_, self.rows_lower_

    -- isSN[i] is true if node i is the start of a fundamental supernode
    local is_sn = vecNew(n_, false)

    local prev_nonz = vecNew(n_, -1)

    -- compute sizes of subtrees
    local subtree_sizes = vecNew(n_, 0)
    subtreeSize(parent_, subtree_sizes)

    for j = 0, n_ - 1 do
        for el = ptr_lower_[j], ptr_lower_[j + 1] - 1 do
            local i = rows_lower_[el]
            local k = prev_nonz[i]

            -- mark as fundamental sn, nodes which are leaf of subtrees
            if k < j - subtree_sizes[j] + 1 then
                is_sn[j] = true
            end

            -- mark as fundamental sn, nodes which have more than one child
            if parent_[i] ~= -1 and subtree_sizes[i] + 1 ~= subtree_sizes[parent_[i]] then
                is_sn[parent_[i]] = true
            end

            prev_nonz[i] = j
        end
    end

    -- create information about fundamental supernodes
    local sn_belong_ = self.sn_belong_
    vecResize(sn_belong_, n_)
    local sn_number = -1
    for i = 0, n_ - 1 do
        -- if isSN[i] is true, then node i is the start of a new supernode
        if is_sn[i] then sn_number = sn_number + 1 end

        -- mark node i as belonging to the current supernode
        sn_belong_[i] = sn_number
    end

    -- number of supernodes found
    self.sn_count_ = sn_belong_[sn_belong_.n - 1] + 1
    local sn_count_ = self.sn_count_

    -- sn_start_ contains pointers to the starting node of each supernode
    local sn_start_ = self.sn_start_
    vecResize(sn_start_, sn_count_ + 1)
    local next = 0
    for i = 0, n_ - 1 do
        if is_sn[i] then
            sn_start_[next] = i
            next = next + 1
        end
    end
    sn_start_[next] = n_

    -- build supernodal elimination tree
    local sn_parent_ = self.sn_parent_
    vecResize(sn_parent_, sn_count_)
    for i = 0, sn_count_ - 2 do
        local j = parent_[sn_start_[i + 1] - 1]
        if j ~= -1 then
            sn_parent_[i] = sn_belong_[j]
        else
            sn_parent_[i] = -1
        end
    end
    sn_parent_[sn_parent_.n - 1] = -1
end

function Analyse:relaxSupernodes()
    -- Choose which strategy to use for supernode amalgamation.
    -- Relaxing supernodes is fast to run, so just run again the one that is
    -- chosen to set the correct information.

    local flops_1, spops_1 = self:relaxSnMaxNz()
    local ops_1 = flops_1 + Hipo.kSpopsWeightSn * spops_1
    H.tick() -- (the port's yield point; also below)

    local flops_2, spops_2 = self:relaxSnNetOps()
    local ops_2 = flops_2 + Hipo.kSpopsWeightSn * spops_2
    H.tick()

    local total_ops_reduced = ops_2 < ops_1
    local spops_reduced_enough = spops_2 < spops_1 * 0.6

    if total_ops_reduced and spops_reduced_enough then
        self:relaxSnNetOps()
    else
        self:relaxSnMaxNz()
    end
end

function Analyse:relaxSnNetOps()
    -- Returns flops, spops.
    local sn_count_, sn_start_, col_count_ = self.sn_count_, self.sn_start_, self.col_count_
    local kSpopsWeightSn = Hipo.kSpopsWeightSn

    -- =================================================
    -- Build information about supernodes
    -- =================================================
    local sn_size = vecNew(sn_count_, 0)
    local clique_size = vecNew(sn_count_, 0)
    local fake_nz_ = self.fake_nz_
    vecAssign(fake_nz_, sn_count_, 0)
    for i = 0, sn_count_ - 1 do
        sn_size[i] = sn_start_[i + 1] - sn_start_[i]
        clique_size[i] = col_count_[sn_start_[i]] - sn_size[i]
    end

    -- build linked lists of children
    local first_child, next_child = vec(), vec()
    childrenLinkedList(self.sn_parent_, first_child, next_child)

    -- =================================================
    -- Merge supernodes
    -- =================================================
    local merged_into_ = self.merged_into_
    vecAssign(merged_into_, sn_count_, -1)
    self.merged_sn_ = 0

    local function bySize(a, b) return sn_size[a] < sn_size[b] end

    for sn = 0, sn_count_ - 1 do
        -- sort children by increasing size
        local children = vec()
        local child = first_child[sn]
        while child ~= -1 do
            vecPush(children, child)
            child = next_child[child]
        end
        stdSort(children, children.n, bySize)

        for c = 0, children.n - 1 do
            child = children[c]
            -- how many zero rows would become nonzero
            local rows_filled = sn_size[sn] + clique_size[sn] - clique_size[child]

            -- how many zero entries would become nonzero
            local nz_added = rows_filled * sn_size[child]

            -- how many artificial nonzeros would the merged supernode have
            local total_art_nz = nz_added + fake_nz_[sn] + fake_nz_[child]

            local flops_added = rows_filled * rows_filled * sn_size[child] +
                2 * rows_filled *
                (sn_size[child] * (sn_size[child] + clique_size[child]) -
                    idiv(sn_size[child] * (sn_size[child] + 1), 2))

            local spops_removed = idiv(clique_size[child] * (clique_size[child] + 1), 2)

            local net_ops = flops_added - kSpopsWeightSn * spops_removed

            if net_ops < 0 then
                -- merge child with parent
                sn_size[sn] = sn_size[sn] + sn_size[child]
                fake_nz_[sn] = total_art_nz
                self.merged_sn_ = self.merged_sn_ + 1
                merged_into_[child] = sn
            end
        end
    end

    local flops = 0.0
    local spops = 0.0
    for i = 0, sn_count_ - 1 do
        if merged_into_[i] == -1 then
            spops = spops + snSpops(clique_size[i])
            flops = flops + snFlops(sn_size[i], clique_size[i])
        end
    end
    return flops, spops
end

function Analyse:doRelaxSnMaxNz(max_artificial_nz)
    -- Returns ratio_fake, flops, spops.
    local sn_count_, sn_start_, col_count_ = self.sn_count_, self.sn_start_, self.col_count_

    -- =================================================
    -- Build information about supernodes
    -- =================================================
    local sn_size = vecNew(sn_count_, 0)
    local clique_size = vecNew(sn_count_, 0)
    local fake_nz_ = self.fake_nz_
    vecAssign(fake_nz_, sn_count_, 0)
    for i = 0, sn_count_ - 1 do
        sn_size[i] = sn_start_[i + 1] - sn_start_[i]
        clique_size[i] = col_count_[sn_start_[i]] - sn_size[i]
        fake_nz_[i] = 0
    end

    -- build linked lists of children
    local first_child, next_child = vec(), vec()
    childrenLinkedList(self.sn_parent_, first_child, next_child)

    -- =================================================
    -- Merge supernodes
    -- =================================================
    local merged_into_ = self.merged_into_
    vecAssign(merged_into_, sn_count_, -1)
    self.merged_sn_ = 0

    for sn = 0, sn_count_ - 1 do
        -- keep iterating through the children of the supernode, until there's no
        -- more child to merge with

        while true do
            local child = first_child[sn]

            -- info for first criterion
            local nz_fakenz = int64_limit
            local size_fakenz = 0
            local child_fakenz = -1

            while child ~= -1 do
                -- how many zero rows would become nonzero
                local rows_filled = sn_size[sn] + clique_size[sn] - clique_size[child]

                -- how many zero entries would become nonzero
                local nz_added = rows_filled * sn_size[child]

                -- how many artificial nonzeros would the merged supernode have
                local total_art_nz = nz_added + fake_nz_[sn] + fake_nz_[child]

                -- Save child with smallest number of artificial zeros created.
                -- Ties are broken based on size of child.
                if total_art_nz < nz_fakenz or (total_art_nz == nz_fakenz and size_fakenz < sn_size[child]) then
                    nz_fakenz = total_art_nz
                    size_fakenz = sn_size[child]
                    child_fakenz = child
                end

                child = next_child[child]
            end

            if nz_fakenz <= max_artificial_nz then
                -- merging creates fewer nonzeros than the maximum allowed

                -- update information of parent
                sn_size[sn] = sn_size[sn] + size_fakenz
                fake_nz_[sn] = nz_fakenz

                -- count number of merged supernodes
                self.merged_sn_ = self.merged_sn_ + 1

                -- save information about merging of supernodes
                merged_into_[child_fakenz] = sn

                -- remove child from linked list of children
                child = first_child[sn]
                if child == child_fakenz then
                    -- child_smallest is the first child
                    first_child[sn] = next_child[child_fakenz]
                else
                    while next_child[child] ~= child_fakenz do
                        child = next_child[child]
                    end
                    -- now child is the previous child of child_smallest
                    next_child[child] = next_child[child_fakenz]
                end
            else
                -- no more children can be merged with parent
                break
            end
        end
    end

    local flops = 0.0
    local spops = 0.0
    for i = 0, sn_count_ - 1 do
        if merged_into_[i] == -1 then
            spops = spops + snSpops(clique_size[i])
            flops = flops + snFlops(sn_size[i], clique_size[i])
        end
    end

    -- compute total number of artificial nonzeros and artificial ops for this
    -- value of max_artificial_nz
    local temp_art_nz = 0.0
    local temp_art_ops = 0.0
    for sn = 0, sn_count_ - 1 do
        if merged_into_[sn] == -1 then
            temp_art_nz = temp_art_nz + fake_nz_[sn]
            temp_art_ops = temp_art_ops + snFlops(sn_size[sn], clique_size[sn])
        end
    end
    temp_art_ops = temp_art_ops - self.dense_ops_norelax_

    -- if enough fake nz or ops have been added, stop.
    -- With no dense operations at all C++ computes 0 / 0, a NaN; the game's
    -- Lua does not compare a NaN reliably, so nil stands for it (see
    -- relaxSnMaxNz).
    if temp_art_ops == 0 and self.dense_ops_norelax_ == 0 then return nil, flops, spops end
    local ratio_fake = temp_art_ops / (temp_art_ops + self.dense_ops_norelax_)

    return ratio_fake, flops, spops
end

function Analyse:relaxSnMaxNz()
    -- Returns flops, spops.
    -- Child which produces smallest number of fake nonzeros is merged if
    -- resulting sn has fewer than max_artificial_nz fake nonzeros.
    -- Multiple values of max_artificial_nz are tried, chosen with bisection
    -- method, until the percentage of artificial nonzeros is in the range [1,2]%.
    local kLowerRatioRelax, kUpperRatioRelax = Hipo.kLowerRatioRelax, Hipo.kUpperRatioRelax

    local max_artificial_nz = Hipo.kStartThreshRelax
    local largest_below = -1
    local smallest_above = -1

    local best_dist_ratio = kHighsInf
    local best_max_art_nz = -1

    local flops, spops
    for iter = 0, Hipo.kMaxIterRelax - 1 do
        -- relax the supernodes and obtain the ratio of how many new ops have been
        -- added with the current value of max_artificial_nz
        local ratio_fake
        ratio_fake, flops, spops = self:doRelaxSnMaxNz(max_artificial_nz)
        -- nil: C++'s ratio is a NaN, every comparison below is false, and the
        -- "good ratio" branch returns
        if ratio_fake == nil then return flops, spops end

        -- store the best ratio, in case a good ratio is never found
        local dist_ratio_fake = cmin(math_abs(ratio_fake - kLowerRatioRelax), math_abs(ratio_fake - kUpperRatioRelax))
        if dist_ratio_fake < best_dist_ratio then
            best_dist_ratio = dist_ratio_fake
            best_max_art_nz = max_artificial_nz
        end

        -- try to find ratio in interval [0.01,0.02] using bisection
        if ratio_fake < kLowerRatioRelax then
            -- ratio too small
            largest_below = max_artificial_nz
            if smallest_above == -1 then
                max_artificial_nz = max_artificial_nz * 2
            else
                max_artificial_nz = idiv(largest_below + smallest_above, 2)
            end
        elseif ratio_fake > kUpperRatioRelax then
            -- ratio too large
            smallest_above = max_artificial_nz
            if largest_below == -1 then
                max_artificial_nz = idiv(max_artificial_nz, 2)
            else
                max_artificial_nz = idiv(largest_below + smallest_above, 2)
            end
        else
            -- good ratio
            return flops, spops
        end
    end

    -- If reach here, no good ratio was found within kMaxIterRelax
    -- To avoid having a catastrophically bad ratio in pathological problems,
    -- choose the best ratio found

    local _
    _, flops, spops = self:doRelaxSnMaxNz(best_max_art_nz)
    return flops, spops
end

function Analyse:afterRelaxSn()
    local sn_count_, sn_start_, col_count_ = self.sn_count_, self.sn_start_, self.col_count_
    local merged_into_, fake_nz_ = self.merged_into_, self.fake_nz_
    local n_ = self.n_

    -- number of new supernodes
    local new_snCount = sn_count_ - self.merged_sn_

    -- keep track of number of row indices needed for each supernode
    local sn_indices_ = self.sn_indices_
    vecAssign(sn_indices_, new_snCount, 0)

    -- =================================================
    -- Create supernodal permutation
    -- =================================================

    -- permutation of supernodes needed after merging
    local sn_perm = vecNew(sn_count_, 0)

    -- number of new sn that includes the old sn
    local new_id = vecNew(sn_count_, 0)

    -- new sn pointer vector
    local new_snStart = vecNew(new_snCount + 1, 0)

    -- keep track of the children merged into a given supernode
    local received_from = { n = sn_count_ }
    for i = 0, sn_count_ - 1 do received_from[i] = vec() end

    -- index to write into sn_perm
    local start_perm = 0

    -- index to write into new_snStart
    local snStart_ind = 0

    -- next available number for new sn numbering
    local next_id = 0

    for sn = 0, sn_count_ - 1 do
        if merged_into_[sn] > -1 then
            -- Current sn was merged into its parent.
            -- Save information about which supernode sn was merged into
            vecPush(received_from[merged_into_[sn]], sn)
        else
            -- Current sn was not merged into its parent.
            -- It is one of the new sn.

            -- Add merged supernodes to the permutation, recursively.

            snStart_ind = snStart_ind + 1

            -- std::stack<Int> toadd
            local toadd = { sn }
            local top = 1

            while top > 0 do
                local current = toadd[top]

                if received_from[current].n ~= 0 then
                    local list = received_from[current]
                    for i = 0, list.n - 1 do
                        top = top + 1
                        toadd[top] = list[i]
                    end
                    H.vecClear(list)
                else
                    toadd[top] = nil
                    top = top - 1
                    sn_perm[start_perm] = current
                    start_perm = start_perm + 1
                    new_id[current] = next_id

                    -- count number of nodes in each new supernode
                    new_snStart[snStart_ind] = new_snStart[snStart_ind] + sn_start_[current + 1] - sn_start_[current]
                end
            end

            -- keep track of total number of artificial nonzeros
            self.artificial_nz_ = self.artificial_nz_ + fake_nz_[sn]

            -- Compute number of indices for new sn.
            -- This is equal to the number of columns in the new sn plus the clique
            -- size of the original supernode where the children where merged.
            sn_indices_[next_id] = new_snStart[snStart_ind] + col_count_[sn_start_[sn]] - sn_start_[sn + 1] +
                sn_start_[sn]

            next_id = next_id + 1
        end
    end

    -- new_snStart contain the number of cols in each new sn.
    -- sum them to obtain the sn pointers.
    for i = 0, new_snCount - 1 do
        new_snStart[i + 1] = new_snStart[i + 1] + new_snStart[i]
    end

    -- include artificial nonzeros in the nonzeros of the factor
    self.nz_factor_ = self.nz_factor_ + self.artificial_nz_

    -- compute number of flops needed for the factorisation
    self.dense_ops_ = 0.0
    for sn = 0, new_snCount - 1 do
        local colcount_sn = sn_indices_[sn]
        for i = 0, new_snStart[sn + 1] - new_snStart[sn] - 1 do
            self.dense_ops_ = self.dense_ops_ + (colcount_sn - i - 1) * (colcount_sn - i - 1)
        end
    end

    -- =================================================
    -- Create nodal permutation
    -- =================================================
    -- Given the supernodal permutation, find the nodal permutation needed after
    -- sn merging.

    -- permutation to apply to the existing one
    local new_perm = vecNew(n_, 0)

    -- index to write into new_perm
    local start = 0

    for i = 0, sn_count_ - 1 do
        local sn = sn_perm[i]
        for j = sn_start_[sn], sn_start_[sn + 1] - 1 do
            new_perm[start] = j
            start = start + 1
        end
    end

    -- obtain inverse permutation
    local new_iperm = vecNew(n_, 0)
    inversePerm(new_perm, new_iperm)

    -- =================================================
    -- Create new sn elimination tree
    -- =================================================
    local new_snParent = vecNew(new_snCount, -1)
    for i = 0, sn_count_ - 1 do
        if self.sn_parent_[i] ~= -1 then
            local ii = new_id[i]
            local pp = new_id[self.sn_parent_[i]]

            if ii ~= pp then
                new_snParent[ii] = pp
            end
        end
    end

    -- =================================================
    -- Save new information
    -- =================================================

    -- build new snBelong, i.e., the sn to which each column belongs
    local sn_belong_ = self.sn_belong_
    for sn = 0, sn_count_ - 1 do
        for i = sn_start_[sn], sn_start_[sn + 1] - 1 do
            sn_belong_[i] = new_id[sn]
        end
    end
    permuteVector(sn_belong_, new_perm)

    permuteVector(col_count_, new_perm)

    -- Overwrite previous data
    self.sn_parent_ = new_snParent
    self.sn_start_ = new_snStart
    self.sn_count_ = new_snCount

    -- Permute matrix based on new permutation
    self:permute(new_iperm)

    -- double transpose to sort columns and compute lower part
    transpose(self.ptr_upper_, self.rows_upper_, self.ptr_lower_, self.rows_lower_)
    transpose(self.ptr_lower_, self.rows_lower_, self.ptr_upper_, self.rows_upper_)

    -- Update perm and iperm
    permuteVector(self.perm_, new_perm)
    inversePerm(self.perm_, self.iperm_)
end

function Analyse:snPattern()
    local sn_count_, sn_indices_, n_ = self.sn_count_, self.sn_indices_, self.n_
    local ptr_upper_, rows_upper_, sn_belong_, sn_start_, sn_parent_ =
        self.ptr_upper_, self.rows_upper_, self.sn_belong_, self.sn_start_, self.sn_parent_

    -- number of total indices needed
    local indices = 0

    for i = 0, sn_indices_.n - 1 do indices = indices + sn_indices_[i] end

    -- allocate space for sn pattern
    local rows_sn_, ptr_sn_ = self.rows_sn_, self.ptr_sn_
    vecResize(rows_sn_, indices)
    vecResize(ptr_sn_, sn_count_ + 1)

    -- keep track of visited supernodes
    local mark = vecNew(sn_count_, -1)

    -- compute column pointers of L
    local work = vecNew(sn_indices_.n, 0)
    for i = 0, sn_indices_.n - 1 do
        work[i] = sn_indices_[i]
    end
    counts2Ptr(work.n, ptr_sn_, work)

    -- consider each row
    for i = 0, n_ - 1 do
        -- for all entries in the row of lower triangle
        for el = ptr_upper_[i], ptr_upper_[i + 1] - 1 do
            -- there is nonzero (i,j)
            local j = rows_upper_[el]

            -- supernode to which column j belongs to
            local snj = sn_belong_[j]

            -- while supernodes are not yet considered
            while snj ~= -1 and mark[snj] ~= i do
                -- we may end up too far
                if sn_start_[snj] > i then break end

                -- supernode snj is now considered for row i
                mark[snj] = i

                -- there is a nonzero entry in supernode snj at row i
                rows_sn_[work[snj]] = i
                work[snj] = work[snj] + 1

                -- go up the elimination tree
                snj = sn_parent_[snj]
            end
        end
    end
end

function Analyse:relativeIndCols()
    -- Find the relative indices of the original column wrt the frontal matrix of
    -- the corresponding supernode
    local sn_count_, ptr_sn_, sn_start_, ptr_lower_, rows_lower_, rows_sn_ =
        self.sn_count_, self.ptr_sn_, self.sn_start_, self.ptr_lower_, self.rows_lower_, self.rows_sn_

    local relind_cols_ = self.relind_cols_
    vecResize(relind_cols_, self.nz_)

    -- go through the supernodes
    for sn = 0, sn_count_ - 1 do
        local ptL_start = ptr_sn_[sn]
        local ptL_end = ptr_sn_[sn + 1]

        -- go through the columns of the supernode
        for col = sn_start_[sn], sn_start_[sn + 1] - 1 do
            -- go through original column and supernodal column
            local ptA = ptr_lower_[col]
            local ptL = ptL_start

            -- offset wrt ptrLower[col]
            local index = 0

            -- size of the column of the original matrix
            local col_size = ptr_lower_[col + 1] - ptr_lower_[col]

            while ptL < ptL_end do
                -- if found all the relative indices that are needed, stop
                if index == col_size then
                    break
                end

                -- check if indices coincide
                if rows_sn_[ptL] == rows_lower_[ptA] then
                    -- yes: save relative index and move pointers forward
                    -- NB: difference fits into Int
                    relind_cols_[ptr_lower_[col] + index] = ptL - ptL_start
                    index = index + 1
                    ptL = ptL + 1
                    ptA = ptA + 1
                else
                    -- no: move pointer of L forward
                    ptL = ptL + 1
                end
            end
        end
    end
end

function Analyse:relativeIndClique()
    -- Find the relative indices of the child clique wrt the frontal matrix of the
    -- parent supernode
    local sn_count_, ptr_sn_, sn_start_, sn_parent_, rows_sn_ =
        self.sn_count_, self.ptr_sn_, self.sn_start_, self.sn_parent_, self.rows_sn_

    local relind_clique_, consecutive_sums_ = self.relind_clique_, self.consecutive_sums_
    for i = relind_clique_.n, sn_count_ - 1 do relind_clique_[i] = vec() end
    relind_clique_.n = sn_count_
    for i = consecutive_sums_.n, sn_count_ - 1 do consecutive_sums_[i] = vec() end
    consecutive_sums_.n = sn_count_

    for sn = 0, sn_count_ - 1 do
        -- if there is no parent, skip supernode
        if sn_parent_[sn] ~= -1 then
            -- number of nodes in the supernode
            local sn_size = sn_start_[sn + 1] - sn_start_[sn]

            -- column of the first node in the supernode
            local j = sn_start_[sn]

            -- size of the first column of the supernode
            local sn_column_size = ptr_sn_[sn + 1] - ptr_sn_[sn]

            -- size of the clique of the supernode
            local sn_clique_size = sn_column_size - sn_size

            -- count number of assembly operations during factorise
            self.sparse_ops_ = self.sparse_ops_ + snSpops(sn_clique_size)

            local relind = relind_clique_[sn]
            vecResize(relind, sn_clique_size)

            -- iterate through the clique of sn
            local ptr_current = ptr_sn_[sn] + sn_size

            -- iterate through the full column of parent sn
            local ptr_parent = ptr_sn_[sn_parent_[sn]]

            -- keep track of start and end of parent sn column
            local ptr_parent_start = ptr_parent
            local ptr_parent_end = ptr_sn_[sn_parent_[sn] + 1]

            -- where to write into relind
            local index = 0

            -- iterate though the column of the parent sn
            while ptr_parent < ptr_parent_end do
                -- if found all the relative indices that are needed, stop
                if index == sn_clique_size then
                    break
                end

                -- check if indices coincide
                if rows_sn_[ptr_current] == rows_sn_[ptr_parent] then
                    -- yes: save relative index and move pointers forward
                    -- NB: difference fits into Int
                    relind[index] = ptr_parent - ptr_parent_start
                    index = index + 1
                    ptr_parent = ptr_parent + 1
                    ptr_current = ptr_current + 1
                else
                    -- no: move pointer of parent forward
                    ptr_parent = ptr_parent + 1
                end
            end

            -- Difference between consecutive relative indices.
            -- Useful to detect chains of consecutive indices.
            local sums = consecutive_sums_[sn]
            vecResize(sums, sn_clique_size)
            for i = 0, sn_clique_size - 2 do
                sums[i] = relind[i + 1] - relind[i]
            end

            -- Number of consecutive sums that can be done in one blas call.
            sums[sums.n - 1] = 1
            for i = sn_clique_size - 2, 0, -1 do
                if sums[i] > 1 then
                    sums[i] = 1
                elseif sums[i] == 1 then
                    sums[i] = sums[i + 1] + 1
                else
                    if self.logger_ then self.logger_:printInfo("Error in consecutiveSums\n") end
                end
            end
        end
    end
end

function Analyse:computeStorage(fr, sz)
    -- compute storage required by frontal and clique, based on the format used
    -- Returns fr_entries, cl_entries.

    local cl = fr - sz
    local nb = self.FH_opt_.nb

    local n_blocks = idiv(sz - 1, nb) + 1
    local temp = vec()
    local fr_entries = getDiagStart(fr, sz, nb, n_blocks, temp)

    -- clique is stored as a collection of rectangles
    n_blocks = idiv(cl - 1, nb) + 1
    local schur_size = 0
    for j = 0, n_blocks - 1 do
        local jb = cmin(nb, cl - j * nb)
        schur_size = schur_size + (cl - j * nb) * jb
    end
    local cl_entries = schur_size
    return fr_entries, cl_entries
end

function Analyse:computeCriticalPath()
    -- Compute the critical path within the supernodal elimination tree, and the
    -- number of operations along the path. This is the number of operations that
    -- need to be done sequentially while doing tree parallelism.
    local sn_count_, sn_start_, ptr_sn_ = self.sn_count_, self.sn_start_, self.ptr_sn_

    local critical_ops = vecNew(sn_count_, 0.0)

    -- linked lists of children
    local head, next = vec(), vec()
    childrenLinkedList(self.sn_parent_, head, next)

    for sn = 0, sn_count_ - 1 do
        -- supernode size
        local sz = sn_start_[sn + 1] - sn_start_[sn]

        -- frontal size
        local fr = ptr_sn_[sn + 1] - ptr_sn_[sn]

        critical_ops[sn] = snFlops(sz, fr - sz)
    end

    for sn = 0, sn_count_ - 1 do
        -- leaf nodes
        if head[sn] ~= -1 then
            local max_ops = 0.0
            local child = head[sn]
            while child ~= -1 do
                -- critical_ops of this supernode is max over children of
                -- (ops_of_this_sn + critical_ops_of_child)
                max_ops = cmax(max_ops, critical_ops[sn] + critical_ops[child])
                child = next[child]
            end
            critical_ops[sn] = max_ops
        end
    end

    for sn = 0, sn_count_ - 1 do
        self.critical_ops_ = cmax(self.critical_ops_, critical_ops[sn])
    end
end

function Analyse:computeCriticalPathSolve()
    -- Compute the critical path within the task elimination tree, and the
    -- number of operations along the path. This is the number of operations that
    -- need to be done sequentially while doing tree parallelism.
    local schedule_solve_, task_ops_solve_ = self.schedule_solve_, self.task_ops_solve_
    local count = schedule_solve_:count()

    local critical_ops = vecNew(count, 0.0)

    -- linked lists of children
    local head, next = vec(), vec()
    childrenLinkedList(schedule_solve_.task_parent, head, next)

    self.ops_solve_ = 0.0
    self.critical_ops_solve_ = 0.0

    for task = 0, count - 1 do
        critical_ops[task] = task_ops_solve_[task]
        self.ops_solve_ = self.ops_solve_ + task_ops_solve_[task]
    end

    for task = 0, count - 1 do
        -- leaf task
        if head[task] ~= -1 then
            local max_ops = 0.0
            local child = head[task]
            while child ~= -1 do
                -- critical_ops of this supernode is max over children of
                -- (ops_of_this_task + critical_ops_of_child)
                max_ops = cmax(max_ops, critical_ops[task] + critical_ops[child])
                child = next[child]
            end
            critical_ops[task] = max_ops
        end
    end

    for task = 0, count - 1 do
        self.critical_ops_solve_ = cmax(self.critical_ops_solve_, critical_ops[task])
    end
end

function Analyse:reorderChildren()
    local sn_count_, sn_start_, col_count_, n_ = self.sn_count_, self.sn_start_, self.col_count_, self.n_
    local sn_parent_ = self.sn_parent_

    local clique_entries = vecNew(sn_count_, 0)
    local frontal_entries = vecNew(sn_count_, 0)
    local storage = vecNew(sn_count_, 0.0)
    local storage_factors = vecNew(sn_count_, 0.0)

    -- initialise data of supernodes
    for sn = 0, sn_count_ - 1 do
        -- supernode size
        local sz = sn_start_[sn + 1] - sn_start_[sn]

        -- frontal size
        local fr = col_count_[sn_start_[sn]]

        -- compute storage based on format used
        frontal_entries[sn], clique_entries[sn] = self:computeStorage(fr, sz)

        -- compute number of entries in factors within the subtree
        storage_factors[sn] = storage_factors[sn] + frontal_entries[sn]
        if sn_parent_[sn] ~= -1 then
            storage_factors[sn_parent_[sn]] = storage_factors[sn_parent_[sn]] + storage_factors[sn]
        end
    end

    -- linked lists of children
    local head, next = vec(), vec()
    childrenLinkedList(sn_parent_, head, next)

    local function bySecondDecreasing(a, b) return a.second > b.second end

    -- go through the supernodes
    for sn = 0, sn_count_ - 1 do
        -- leaf node
        if head[sn] == -1 then
            storage[sn] = frontal_entries[sn] + clique_entries[sn]
        else
            -- save children and values to sort
            local children = vec()
            local child = head[sn]
            while child ~= -1 do
                local value = storage[child] - clique_entries[child] - storage_factors[child]
                vecPush(children, { first = child, second = value })
                child = next[child]
            end

            -- sort children in decreasing order of the values
            stdSort(children, children.n, bySecondDecreasing)

            -- modify linked lists with new order of children
            head[sn] = children[0].first
            for i = 0, children.n - 2 do
                next[children[i].first] = children[i + 1].first
            end
            next[children[children.n - 1].first] = -1
        end
    end

    -- =================================================
    -- Create supernodal permutation
    -- =================================================
    -- build supernodal permutation with dfs
    local sn_perm = vecNew(sn_count_, 0)
    local start = 0
    for sn = 0, sn_count_ - 1 do
        if sn_parent_[sn] == -1 then start = dfsPostorder(sn, start, head, next, sn_perm) end
    end

    -- =================================================
    -- Create nodal permutation
    -- =================================================
    -- Given the supernodal permutation, find the nodal permutation

    -- permutation to apply to the existing one
    local new_perm = vecNew(n_, 0)

    -- index to write into new_perm
    start = 0

    for i = 0, sn_count_ - 1 do
        local sn = sn_perm[i]
        for j = sn_start_[sn], sn_start_[sn + 1] - 1 do
            new_perm[start] = j
            start = start + 1
        end
    end

    -- obtain inverse permutation
    local new_iperm = vecNew(n_, 0)
    inversePerm(new_perm, new_iperm)

    -- =================================================
    -- Create new sn elimination tree
    -- =================================================
    local isn_perm = vecNew(sn_count_, 0)
    inversePerm(sn_perm, isn_perm)
    local new_sn_parent = vecNew(sn_count_, 0)
    for i = 0, sn_count_ - 1 do
        if sn_parent_[i] ~= -1 then
            new_sn_parent[isn_perm[i]] = isn_perm[sn_parent_[i]]
        else
            new_sn_parent[isn_perm[i]] = -1
        end
    end

    -- =================================================
    -- Create new snBelong
    -- =================================================

    -- build new snBelong, i.e., the sn to which each colum belongs
    local sn_belong_ = self.sn_belong_
    for sn = 0, sn_count_ - 1 do
        for i = sn_start_[sn], sn_start_[sn + 1] - 1 do
            sn_belong_[i] = isn_perm[sn]
        end
    end
    permuteVector(sn_belong_, new_perm)

    -- permute other vectors that may be needed
    permuteVector(col_count_, new_perm)
    permuteVector(self.sn_indices_, sn_perm)

    -- =================================================
    -- Create new snStart
    -- =================================================
    local cols_per_sn = vecNew(sn_count_, 0)

    -- compute size of each supernode
    for sn = 0, sn_count_ - 1 do
        cols_per_sn[sn] = sn_start_[sn + 1] - sn_start_[sn]
    end

    -- permute according to new order of supernodes
    permuteVector(cols_per_sn, sn_perm)

    -- sum number of columns to obtain pointers
    for i = 0, sn_count_ - 2 do
        cols_per_sn[i + 1] = cols_per_sn[i + 1] + cols_per_sn[i]
    end

    for i = 0, sn_count_ - 1 do
        sn_start_[i + 1] = cols_per_sn[i]
    end

    -- =================================================
    -- Save new data
    -- =================================================

    -- Overwrite previous data
    self.sn_parent_ = new_sn_parent

    -- Permute matrix based on new permutation
    self:permute(new_iperm)

    -- double transpose to sort columns and compute lower part
    transpose(self.ptr_upper_, self.rows_upper_, self.ptr_lower_, self.rows_lower_)
    transpose(self.ptr_lower_, self.rows_lower_, self.ptr_upper_, self.rows_upper_)

    -- Update perm and iperm
    permuteVector(self.perm_, new_perm)
    inversePerm(self.perm_, self.iperm_)
end

function Analyse:computeBlockStart()
    local nb = self.FH_opt_.nb
    local sn_count_, sn_start_, ptr_sn_ = self.sn_count_, self.sn_start_, self.ptr_sn_

    local clique_block_start_ = self.clique_block_start_
    for i = clique_block_start_.n, sn_count_ - 1 do clique_block_start_[i] = vec() end
    clique_block_start_.n = sn_count_
    -- compute starting position of each block of columns in the clique, for
    -- each supernode
    for sn = 0, sn_count_ - 1 do
        local sn_size = sn_start_[sn + 1] - sn_start_[sn]
        local ldf = ptr_sn_[sn + 1] - ptr_sn_[sn]
        local ldc = ldf - sn_size
        local n_blocks = idiv(ldc - 1, nb) + 1

        local schur_size = getDiagStart(ldc, ldc, nb, n_blocks, clique_block_start_[sn])
        vecPush(clique_block_start_[sn], schur_size)
    end
end

function Analyse:checkOverflow()
    -- In order to use 32-bit BLAS, any data accessed by BLAS must be addressable
    -- using 32-bit integer offset. If BLAS is given a pointer double* A, the
    -- distance between the first and last entry of A used by BLAS needs to be
    -- smaller than int32_limit. Since the matrices are stored in blocked data
    -- structures, and BLAS only uses contiguous data from a given block of
    -- columns, we need to impose that:
    --   front_size * min(block_size, sn_size) <= int32_limit
    local sn_count_, sn_start_, ptr_sn_ = self.sn_count_, self.sn_start_, self.ptr_sn_

    for sn = 0, sn_count_ - 1 do
        local sn_size = sn_start_[sn + 1] - sn_start_[sn]
        local front_size = ptr_sn_[sn + 1] - ptr_sn_[sn]

        if front_size * cmin(sn_size, self.FH_opt_.nb) > int32_limit then
            return 1
        end
    end

    return 0
end

function Analyse:computeStackSize()
    -- Compute the minimum size of the stack to process the elimination tree
    -- serially.
    local sn_count_, sn_start_, ptr_sn_ = self.sn_count_, self.sn_start_, self.ptr_sn_

    local clique_entries = vecNew(sn_count_, 0)
    local stack_subtrees = vecNew(sn_count_, 0)
    local total_frontal = 0

    -- initialise data of supernodes
    for sn = 0, sn_count_ - 1 do
        -- supernode size
        local sz = sn_start_[sn + 1] - sn_start_[sn]

        -- frontal size
        local fr = ptr_sn_[sn + 1] - ptr_sn_[sn]

        local frontal_entries

        -- compute storage based on format used
        frontal_entries, clique_entries[sn] = self:computeStorage(fr, sz)

        total_frontal = total_frontal + frontal_entries
    end

    -- linked lists of children
    local head, next = vec(), vec()
    childrenLinkedList(self.sn_parent_, head, next)

    -- go through the supernodes
    for sn = 0, sn_count_ - 1 do
        -- leaf node
        if head[sn] == -1 then
            stack_subtrees[sn] = clique_entries[sn]
        else
            -- Compute storage
            -- storage is found as max(storage_1,storage_2), where
            -- storage_1 = max_j stack_size[j] + \sum_{k up to j-1} clique_entries[k]
            -- storage_2 = clique_total_entries (including node itself)

            local clique_partial_entries = 0
            local storage_1 = 0

            local child = head[sn]
            while child ~= -1 do
                local current = stack_subtrees[child] + clique_partial_entries

                clique_partial_entries = clique_partial_entries + clique_entries[child]
                storage_1 = cmax(storage_1, current)

                child = next[child]
            end

            local storage_2 = clique_partial_entries + clique_entries[sn]

            stack_subtrees[sn] = cmax(storage_1, storage_2)
            self.max_stack_size_ = cmax(self.max_stack_size_, stack_subtrees[sn])
        end
    end

    -- minimum storage in serial is equal to the space needed to store the
    -- factorisation and the maximum size of the stack. Times 8 to obtain the
    -- number of bytes.
    self.serial_storage_ = (total_frontal + self.max_stack_size_) * 8
end

function Analyse:computeTreeScheduleSolve()
    local sn_count_, sn_start_, ptr_sn_, sn_parent_ = self.sn_count_, self.sn_start_, self.ptr_sn_, self.sn_parent_
    local schedule_solve_ = self.schedule_solve_

    -- compute number of operations for each supernode
    local sn_ops = vecNew(sn_count_, 0.0)
    local total_ops = 0
    for sn = 0, sn_count_ - 1 do
        local sz = sn_start_[sn + 1] - sn_start_[sn]
        local fr = ptr_sn_[sn + 1] - ptr_sn_[sn]
        local this_sn_dense_ops = sz * (sz + 1) / 2 + sz * (fr - sz)
        sn_ops[sn] = sn_ops[sn] + this_sn_dense_ops
        total_ops = total_ops + this_sn_dense_ops
    end

    local head, next = vec(), vec()
    childrenLinkedList(sn_parent_, head, next)

    local task_ops_thresh = cmax(total_ops * Hipo.kLargeTaskRelativeThresh, Hipo.kLargeTaskAbsoluteThres)

    local sets = DisjointSets.new(sn_count_)
    local child_ops = vecNew(sn_count_, 0.0)
    -- std::map<Int, Int>: operator[] inserts 0 for a missing key
    local task_numbering = {}
    local function numbering(key)
        local value = task_numbering[key]
        if value == nil then
            value = 0
            task_numbering[key] = 0
        end
        return value
    end
    local task_count = 0

    -- Assign supernodes to tasks:
    -- if a supernode is part of a task that is large enough, then the task is
    -- considered complete. Otherwise, the task is still open and the parent
    -- supernode will continue it.
    for sn = 0, sn_count_ - 1 do
        local this_sn_task_ops = sn_ops[sn]
        local child = head[sn]
        while child ~= -1 do
            this_sn_task_ops = this_sn_task_ops + child_ops[child]
            child = next[child]
        end

        local task_large = this_sn_task_ops > task_ops_thresh
        local task_root = sn_parent_[sn] == -1

        if task_large or task_root then
            -- completed a task
            child_ops[sn] = 0.0
            task_numbering[sets:getSet(sn)] = task_count
            task_count = task_count + 1
        else
            -- task still incomplete
            child_ops[sn] = this_sn_task_ops
            sets:merge(sn, sn_parent_[sn])
        end
    end

    local sn_per_task = schedule_solve_.sn_per_task
    for i = sn_per_task.n, task_count - 1 do sn_per_task[i] = vec() end
    sn_per_task.n = task_count
    local task_ops_solve_ = self.task_ops_solve_
    vecAssign(task_ops_solve_, task_count, 0.0)
    for sn = 0, sn_count_ - 1 do
        local task_id = numbering(sets:getSet(sn))
        vecPush(sn_per_task[task_id], sn)
        task_ops_solve_[task_id] = task_ops_solve_[task_id] + sn_ops[sn]
    end

    -- Create tree of dependencies among tasks.
    -- Since the supernodal tree is postordered, the tree of dependencies among
    -- tasks should be automatically postordered as well.
    vecAssign(schedule_solve_.task_parent, task_count, -1)
    for task = 0, task_count - 1 do
        local list = sn_per_task[task]
        for s = 0, list.n - 1 do
            local sn = list[s]
            local child = head[sn]
            while child ~= -1 do
                local child_task = numbering(sets:getSet(child))
                if child_task ~= task then
                    schedule_solve_.task_parent[child_task] = task
                end
                child = next[child]
            end
        end
    end

    schedule_solve_.valid = true

    -- verify that task elimination tree has topological ordering
    for task = 0, task_count - 1 do
        local this_parent = schedule_solve_.task_parent[task]
        if this_parent ~= -1 and this_parent <= task then
            schedule_solve_:clear()
            self.logger_:printInfo("Task tree does not have topological ordering\n")
            break
        end
    end
end

function Analyse:run(S)
    -- Perform analyse phase and store the result into the symbolic object S.
    -- After Run returns, the Analyse object is not valid.

    if not self.ready_ then return Hipo.kRetGeneric end
    if self.n_ == 0 then return Hipo.kRetOk end

    -- (H.tick() between the steps: the port's yield points)
    self:permute(self.iperm_)
    H.tick()
    self:eTree()
    H.tick()
    self:postorder()
    H.tick()

    self:colCount()
    H.tick()

    self:fundamentalSupernodes()
    H.tick()
    self:relaxSupernodes()
    H.tick()
    self:afterRelaxSn()
    H.tick()

    self:reorderChildren()
    H.tick()

    self:snPattern()
    H.tick()

    self:relativeIndCols()
    H.tick()
    self:relativeIndClique()
    H.tick()

    self:computeBlockStart()
    H.tick()
    self:computeCriticalPath()
    H.tick()
    self:computeStackSize()
    H.tick()

    self:computeTreeScheduleSolve()
    H.tick()
    self:computeCriticalPathSolve()
    H.tick()

    -- move relevant stuff into S
    S.n_ = self.n_
    S.sn_ = self.sn_count_
    S.nz_ = self.nz_factor_
    S.fillin_ = self.nz_factor_ / self.nz_
    S.artificial_nz_ = self.artificial_nz_
    S.artificial_ops_ = self.dense_ops_ - self.dense_ops_norelax_
    S.spops_ = self.sparse_ops_
    S.critops_ = self.critical_ops_
    local sn_indices_ = self.sn_indices_
    local largest = sn_indices_[0]
    for i = 1, sn_indices_.n - 1 do if largest < sn_indices_[i] then largest = sn_indices_[i] end end
    S.largest_front_ = largest
    S.serial_storage_ = self.serial_storage_
    S.flops_ = self.dense_ops_
    S.max_stack_size_ = self.max_stack_size_
    S.tree_depth_ = maxDepthTree(self.sn_parent_)
    S.ops_solve_ = self.ops_solve_
    S.critops_solve_ = self.critical_ops_solve_

    -- compute largest supernode
    local sn_start_ = self.sn_start_
    local sn_size = vecNew(sn_start_.n - 1, 0)
    for i = 0, sn_size.n - 1 do sn_size[i] = sn_start_[i + 1] end
    for i = self.sn_count_ - 1, 1, -1 do sn_size[i] = sn_size[i] - sn_size[i - 1] end
    local largest_sn = sn_size[0]
    for i = 1, sn_size.n - 1 do if largest_sn < sn_size[i] then largest_sn = sn_size[i] end end
    S.largest_sn_ = largest_sn

    -- build statistics about supernodes size
    for k = 0, sn_size.n - 1 do
        local i = sn_size[k]
        if i == 1 then S.sn_size_1_ = S.sn_size_1_ + 1 end
        if i <= 10 then S.sn_size_10_ = S.sn_size_10_ + 1 end
        if i <= 100 then S.sn_size_100_ = S.sn_size_100_ + 1 end
    end

    if self:checkOverflow() ~= 0 then
        if self.logger_ then self.logger_:printe("Integer overflow in analyse phase\n") end
        return Hipo.kRetIntOverflow
    end

    -- permute signs of pivots
    S.pivot_sign_ = self.signs_
    self.signs_ = vec()
    permuteVector(S.pivot_sign_, self.perm_)

    S.iperm_ = self.iperm_
    S.rows_ = self.rows_sn_
    S.ptr_ = self.ptr_sn_
    S.sn_parent_ = self.sn_parent_
    S.sn_start_ = self.sn_start_
    S.relind_cols_ = self.relind_cols_
    S.relind_clique_ = self.relind_clique_
    S.consecutive_sums_ = self.consecutive_sums_
    S.clique_block_start_ = self.clique_block_start_
    S.schedule_solve_ = self.schedule_solve_
    -- (moved from: the Analyse object is not valid any more)
    self.iperm_, self.rows_sn_, self.ptr_sn_, self.sn_parent_, self.sn_start_ = vec(), vec(), vec(), vec(), vec()
    self.relind_cols_, self.relind_clique_, self.consecutive_sums_ = vec(), { n = 0 }, { n = 0 }
    self.clique_block_start_, self.schedule_solve_ = { n = 0 }, Hipo.TreeSchedule.new()

    S.empty_ = false

    return Hipo.kRetOk
end
