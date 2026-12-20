-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/Symbolic.cpp and Symbolic.h, HiGHS 1.16.0. MIT licence.
--
-- Symbolic.new() and TreeSchedule.new(); the accessors that are overloaded on
-- their arguments (ptr, snStart, snParent) return the vector without an
-- argument and the entry with one: S:ptr() and S:ptr(i).
-- Copying, which C++ does on assignment (std::vector<Symbolic> symbolics(k, S)):
-- S:copy() is a new deep copy, S:assign(other) a deep copy into S
-- (S = other; for S = std::move(other) the caller may also keep the table).
-- Vectors of vectors are tables with n holding vectors.
--
-- Explanation of relative indices:
-- Each supernode i corresponds to a frontal matrix Fi.
-- The indices of the rows of Fi are called Ri.
-- Ri contains the indices of the supernode
--  {sn_start_[i],...,sn_start_[i+1]-1}
-- and then the indices of the clique, or generated element
-- (i.e., the entries of the Schur complement that are modified).
-- (The rest of this explanation, with its example, is in Symbolic.h.)
local H = LibILP.highs
local Hipo = H.Hipo

local vec = H.vec

-- deep copy of a value: numbers and booleans as they are, tables (vectors,
-- vectors of vectors, TreeSchedule) entry by entry
local function deepCopy(value)
    if type(value) ~= "table" then return value end
    local result = {}
    for key, item in pairs(value) do result[key] = deepCopy(item) end
    return setmetatable(result, getmetatable(value))
end

-- Object to manage the parallel schedule of supernodes for tree parallelism
local TreeSchedule = {}
TreeSchedule.__index = TreeSchedule
Hipo.TreeSchedule = TreeSchedule

function TreeSchedule.new()
    return setmetatable({
        valid = false,
        -- sn_per_task[i] contains the supernodes to process as part of task i. They
        -- are numbered in increasing order and must be processed in the given order,
        -- to guarantee that dependencies are satisfied.
        sn_per_task = { n = 0 },
        -- task elimination tree, giving the tree of dependencies among tasks
        task_parent = vec(),
    }, TreeSchedule)
end

function TreeSchedule:clear()
    H.vecClear(self.sn_per_task)
    H.vecClear(self.task_parent)
    self.valid = false
end

function TreeSchedule:count() return self.task_parent.n end

-- Symbolic factorisation object
local Symbolic = {}
Symbolic.__index = Symbolic
Hipo.Symbolic = Symbolic

function Symbolic.new()
    return setmetatable({
        empty_ = true,

        -- Statistics about symbolic factorisation
        n_ = 0,
        nz_ = 0,
        sn_ = 0,
        fillin_ = 0.0,
        flops_ = 0.0,
        spops_ = 0.0,
        critops_ = 0.0,
        artificial_nz_ = 0,
        artificial_ops_ = 0.0,
        serial_storage_ = 0.0,
        largest_front_ = 0,
        largest_sn_ = 0,
        sn_size_1_ = 0,
        sn_size_10_ = 0,
        sn_size_100_ = 0,

        ops_solve_ = 0.0,
        critops_solve_ = 0.0,

        -- Inverse permutation
        iperm_ = vec(),

        -- Sparsity pattern of each supernode of L
        rows_ = vec(),
        ptr_ = vec(),

        -- Supernodal elimination tree
        sn_parent_ = vec(),

        -- Supernode initial node
        sn_start_ = vec(),

        -- Relative indices of original columns wrt columns of L.
        relind_cols_ = vec(),

        -- Relative indices of clique wrt parent supernode.
        relind_clique_ = { n = 0 },

        -- Number of consecutive sums that can be done with one BLAS call.
        consecutive_sums_ = { n = 0 },

        -- Sign of each pivot (for indefinite factorisation)
        pivot_sign_ = vec(),

        -- Starting position of diagonal blocks for hybrid formats
        clique_block_start_ = { n = 0 },

        max_stack_size_ = 0,
        tree_depth_ = 0,

        schedule_solve_ = TreeSchedule.new(),
    }, Symbolic)
end

function Symbolic:copy() return deepCopy(self) end

function Symbolic:assign(other)
    for key in pairs(self) do self[key] = nil end
    for key, value in pairs(other) do self[key] = deepCopy(value) end
end

-- provide const access to symbolic factorisation
function Symbolic:empty() return self.empty_ end
function Symbolic:nz() return self.nz_ end
function Symbolic:flops() return self.flops_ end
function Symbolic:spops() return self.spops_ end
function Symbolic:critops() return self.critops_ end
function Symbolic:size() return self.n_ end
function Symbolic:sn() return self.sn_ end
function Symbolic:fillin() return self.fillin_ end
function Symbolic:rows(i) return self.rows_[i] end
function Symbolic:ptr(i)
    if i == nil then return self.ptr_ end
    return self.ptr_[i]
end
function Symbolic:snStart(i)
    if i == nil then return self.sn_start_ end
    return self.sn_start_[i]
end
function Symbolic:snParent(i)
    if i == nil then return self.sn_parent_ end
    return self.sn_parent_[i]
end
function Symbolic:relindCols(i) return self.relind_cols_[i] end
function Symbolic:relindClique(i, j) return self.relind_clique_[i][j] end
function Symbolic:consecutiveSums(i, j) return self.consecutive_sums_[i][j] end
function Symbolic:cliqueBlockStart(sn, bl) return self.clique_block_start_[sn][bl] end
function Symbolic:cliqueSize(sn)
    local start = self.clique_block_start_[sn]
    return start[start.n - 1]
end
function Symbolic:maxStackSize() return self.max_stack_size_ end
function Symbolic:largestFront() return self.largest_front_ end
function Symbolic:storage() return self.serial_storage_ end
function Symbolic:depth() return self.tree_depth_ end
function Symbolic:solveTreeSpeedup() return self.ops_solve_ / self.critops_solve_ end

function Symbolic:iperm() return self.iperm_ end
function Symbolic:pivotSign() return self.pivot_sign_ end
function Symbolic:schedule() return self.schedule_solve_ end

local function memoryString(mem)
    local sci = Hipo.sci
    if mem < 1024 then
        return sci(mem, 0, 1) .. " B"
    elseif mem < 1024 * 1024 then
        return sci(mem / 1024, 0, 1) .. " KB"
    elseif mem < 1024 * 1024 * 1024 then
        return sci(mem / 1024 / 1024, 0, 1) .. " MB"
    else
        return sci(mem / 1024 / 1024 / 1024, 0, 1) .. " GB"
    end
end

function Symbolic:print(logger, verbose)
    local textline, sci, fix, integer = Hipo.textline, Hipo.sci, Hipo.fix, Hipo.integer
    local log_stream = {}
    local function put(...)
        for index = 1, select("#", ...) do log_stream[#log_stream + 1] = (select(index, ...)) end
    end
    put("\nFactorisation statistics\n")
    put(textline("Size:"), sci(self.n_, 0, 2), "\n")
    put(textline("Nnz:"), sci(self.nz_, 0, 2), "\n")
    put(textline("Fill-in:"), fix(self.fillin_, 0, 2), "\n")
    put(textline("Serial memory:"), memoryString(self.serial_storage_), "\n")
    put(textline("Flops:"), sci(self.flops_, 0, 1), "\n")
    if verbose and verbose ~= 0 then
        put(textline("Sparse ops:"), sci(self.spops_, 0, 1), "\n")
        put(textline("Critical ops:"), sci(self.critops_, 0, 1), "\n")
        put(textline("Max tree speedup:"), fix(self.flops_ / self.critops_, 0, 2), "\n")
        put(textline("Tree depth:"), integer(self.tree_depth_, 0), "\n")
        put(textline("Number of solve tasks:"), integer(self.schedule_solve_:count(), 0), "\n")
        put(textline("Solve tree speedup:"), fix(self.ops_solve_ / self.critops_solve_, 0, 2), "\n")
        put(textline("Artificial nz:"), sci(self.artificial_nz_, 0, 1), "\n")
        put(textline("Artificial ops:"), sci(self.artificial_ops_, 0, 1), "\n")
        put(textline("Largest front:"), integer(self.largest_front_, 0), "\n")
        put(textline("Largest supernode:"), integer(self.largest_sn_, 0), "\n")
        put(textline("Supernodes:"), integer(self.sn_, 0), "\n")
        put(textline("Sn size <= 1:"), integer(self.sn_size_1_, 0), "\n")
        put(textline("Sn size <= 10:"), integer(self.sn_size_10_, 0), "\n")
        put(textline("Sn size <= 100:"), integer(self.sn_size_100_, 0), "\n")
        put(textline("Sn avg size:"), sci(self.n_ / self.sn_, 0, 1), "\n")
    end
    -- logger.print(log_stream.str().c_str()): the text is the format
    logger:print("%s", table.concat(log_stream))
end
