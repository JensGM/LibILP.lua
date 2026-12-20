-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/ipm/FactorHighsSolver.cpp and FactorHighsSolver.h, HiGHS 1.16.0. MIT licence.
--
-- The bridge from the ipm to the FactorHiGHS direct solver:
-- Hipo.FactorHighsSolver.new(kkt, options, model, regul, info, record, logger),
-- a LinearSolver (ipm/LinearSolver). FH_ is a Hipo.FHsolver
-- (factorhighs/FactorHighs), made with the object; Symbolic objects are
-- copied with S:copy() and moved with S:assign(other).
--
-- One thread: where HiGHS runs the AS analyse and the NE structure as two
-- tasks (kAnalyse), or the orderings with highs::parallel::for_each
-- (kOrderNE, kOrderAS), they run in order, AS first, as in the serial branch.
-- HighsExtras::blas::getInfo() is H.HighsExtras.blas.getInfo() (ipm/HipoWrapper),
-- read when called. The log output is dropped (no output in the port).
local H = LibILP.highs

if type(H.Hipo) ~= "table" or H.Hipo.new then H.Hipo = {} end
H.HIPO = H.Hipo
local Hipo = H.Hipo

local kHighsInf = H.kHighsInf
local vec, vecNew, vecPush, vecResize = H.vec, H.vecNew, H.vecPush, H.vecResize
local ParallelTechnique = H.hipo.ParallelTechnique

local LinearSolver = Hipo.LinearSolver

-- a / b for the size ratios below, with 0 where C++ divides 0 by 0 (an empty
-- or trivial model) and gets a NaN. Every use is `ratio > t` with t >= 0,
-- false for that NaN and for 0 alike; the game's Lua does not compare a NaN
-- reliably, so none is made.
local function sizeRatio(a, b)
    if a == 0 and b == 0 then return 0 end
    return a / b
end

local FactorHighsSolver = setmetatable({}, { __index = LinearSolver })
FactorHighsSolver.__index = FactorHighsSolver
Hipo.FactorHighsSolver = FactorHighsSolver

function FactorHighsSolver.new(kkt, options, model, regul, info, record, logger)
    local FHsolver = Hipo.FHsolver
    if not FHsolver then H.notPorted("hipo::FHsolver") end
    local self = setmetatable({
        valid_ = false,
        FH_ = FHsolver.new(),
        kkt_ = kkt,
        regul_ = regul,
        info_ = info,
        data_ = record,
        logger_ = logger,
        model_ = model,
        options_ = options,

        as_buffer_ = vec(),

        ordering_AS_ = "none",
        ordering_NE_ = "none",
    }, FactorHighsSolver)
    self.FH_:setBlockSize(options.block_size)
    self.FH_:setLogger(logger)
    return self
end

function FactorHighsSolver:clear()
    self.valid_ = false
    self.FH_:newIter()
end

function FactorHighsSolver:type() return Hipo.kFactorHighsType end

-- =========================================================================
-- Analyse phase
-- =========================================================================

function FactorHighsSolver:analyseAS(S)
    -- Perform analyse phase of augmented system and return symbolic factorisation
    -- in object S and the status.
    local kkt_ = self.kkt_

    if not kkt_.AS_ready then return Hipo.kErrorAnalyse end

    local m = self.model_:A().num_row_
    local n = self.model_:A().num_col_

    local pivot_signs = vecNew(n + m, -1)
    for i = 0, m - 1 do pivot_signs[n + i] = 1 end

    local status
    status, self.ordering_AS_ = self:chooseOrdering(kkt_.rowsAS, kkt_.ptrAS, pivot_signs, S, self.ordering_AS_, "AS")

    return status
end

function FactorHighsSolver:analyseNE(S)
    -- Perform analyse phase of normal equations and return symbolic factorisation
    -- in object S and the status. Structure of the matrix must be already
    -- computed.
    local kkt_ = self.kkt_

    if not kkt_.NE_ready then return Hipo.kErrorAnalyse end

    local pivot_signs = vecNew(self.model_:A().num_row_, 1)

    local status
    status, self.ordering_NE_ = self:chooseOrdering(kkt_.rowsNE, kkt_.ptrNE, pivot_signs, S, self.ordering_NE_, "NE")

    return status
end

-- =========================================================================
-- Factorise phase
-- =========================================================================

function FactorHighsSolver:factorAS(scaling)
    local kkt_ = self.kkt_
    if not kkt_:isAS() then return Hipo.kErrorFactorise end

    kkt_:buildASvalues(scaling)

    -- set static regularisation, since it may have changed
    self.FH_:setRegularisation(self.regul_.primal, self.regul_.dual)

    if self.FH_:factorise(kkt_.S, kkt_:n(), kkt_:nz(), kkt_.rowsAS, kkt_.ptrAS, kkt_.valAS) ~= 0 then
        return Hipo.kErrorFactorise
    end
    self.info_.factor_number = self.info_.factor_number + 1

    self.valid_ = true
    return Hipo.kOk
end

function FactorHighsSolver:factorNE(scaling)
    local kkt_ = self.kkt_
    if not kkt_:isNE() then return Hipo.kErrorFactorise end

    kkt_:buildNEvalues(scaling)

    -- set static regularisation, since it may have changed
    self.FH_:setRegularisation(self.regul_.primal, self.regul_.dual)

    if self.FH_:factorise(kkt_.S, kkt_:n(), kkt_:nz(), kkt_.rowsNE, kkt_.ptrNE, kkt_.valNE) ~= 0 then
        return Hipo.kErrorFactorise
    end
    self.info_.factor_number = self.info_.factor_number + 1

    self.valid_ = true
    return Hipo.kOk
end

-- =========================================================================
-- Solve phase
-- =========================================================================

function FactorHighsSolver:solveAS(rhs_x, rhs_y, lhs_x, lhs_y)
    local n = rhs_x.n

    local as_buffer_ = self.as_buffer_
    vecResize(as_buffer_, rhs_x.n + rhs_y.n)
    for i = 0, n - 1 do as_buffer_[i] = rhs_x[i] end
    for i = 0, rhs_y.n - 1 do as_buffer_[n + i] = rhs_y[i] end

    if self.FH_:solve(as_buffer_) ~= 0 then return Hipo.kErrorSolve end
    self.info_.solve_number = self.info_.solve_number + 1

    local back = self.data_:back()
    back.num_solves = back.num_solves + 1

    -- lhs_x.assign(...), lhs_y.assign(...)
    for i = 0, n - 1 do lhs_x[i] = as_buffer_[i] end
    lhs_x.n = n
    local m = as_buffer_.n - n
    for i = 0, m - 1 do lhs_y[i] = as_buffer_[n + i] end
    lhs_y.n = m

    return Hipo.kOk
end

function FactorHighsSolver:solveNE(rhs, lhs)
    -- lhs = rhs
    for i = 0, rhs.n - 1 do lhs[i] = rhs[i] end
    lhs.n = rhs.n

    if self.FH_:solve(lhs) ~= 0 then return Hipo.kErrorSolve end
    self.info_.solve_number = self.info_.solve_number + 1

    local back = self.data_:back()
    back.num_solves = back.num_solves + 1

    return Hipo.kOk
end

-- =========================================================================
-- Automatic selections
-- =========================================================================

function FactorHighsSolver:setup()
    if self.kkt_.S:empty() then
        self:setParallelBeforeSymbolic()
        local status = self:setNla()
        if status ~= 0 then return status end
        self:setParallelAfterSymbolic()
        self:printParallel()
    end

    return Hipo.kOk
end

function FactorHighsSolver:chooseNla()
    local kkt_, model_, options_ = self.kkt_, self.model_, self.options_
    local Symbolic = Hipo.Symbolic
    local symb_NE = Symbolic.new()
    local symb_AS = Symbolic.new()
    local failure_NE = false
    local failure_AS = false
    local overflow_NE = false
    local overflow_AS = false

    local AS_possible = true
    local NE_possible = not model_:nonSeparableQp()

    local expect_AS_much_cheaper = model_:nzNElb() > model_:nzAS() * Hipo.kSkipSystemNzBoundsRatio
    local expect_NE_much_cheaper = model_:nzAS() > model_:nzNEub() * Hipo.kSkipSystemNzBoundsRatio

    local skip_AS = NE_possible and expect_NE_much_cheaper
    local skip_NE = AS_possible and expect_AS_much_cheaper

    local allow_skip_AS = true
    local allow_skip_NE = true

    local function run_structure_NE()
        if not NE_possible or (skip_NE and allow_skip_NE) then
            failure_NE = true
        else
            local status = kkt_:buildNEstructure()
            if status ~= 0 then
                failure_NE = true
                if status == Hipo.kErrorOverflow then overflow_NE = true end
                return
            end
        end
    end

    local function run_analyse_NE()
        if failure_NE then return end
        local NE_status = self:analyseNE(symb_NE)
        if NE_status ~= 0 then failure_NE = true end
    end

    local function run_analyse_AS()
        if not AS_possible or (skip_AS and allow_skip_AS) then
            failure_AS = true
        else
            local AS_status = kkt_:buildASstructure()
            if AS_status == 0 then AS_status = self:analyseAS(symb_AS) end
            if AS_status ~= 0 then failure_AS = true end
            if AS_status == Hipo.kErrorOverflow then overflow_AS = true end

            -- If NE has more nonzeros than the factor of AS, then it's likely that AS
            -- will be preferred, so stop computation of NE.
            -- (Int64 in C++: the product is truncated)
            local NE_nz_limit = math.floor(symb_AS:nz() * Hipo.kSystemSymbNzMult)
            if failure_AS or NE_nz_limit > H.kHighsIInf then NE_nz_limit = H.kHighsIInf end
            kkt_.NE_nz_limit = NE_nz_limit
        end
    end

    -- In parallel, run AS analyse and build NE structure. NE analyse runs only
    -- after AS analyse is finished, so that it can be skipped based on the number
    -- of nz of NE matrix and AS factor.
    -- (With kAnalyse parallel, HiGHS spawns the two as tasks; here they run in order.)
    run_analyse_AS()
    run_structure_NE()

    -- if NE was skipped but AS failed, use NE
    if skip_NE and failure_AS then
        allow_skip_NE = false
        run_structure_NE()
    end

    run_analyse_NE()

    -- if AS was skipped but NE failed, use AS
    if skip_AS and failure_NE then
        allow_skip_AS = false
        run_analyse_AS()
    end

    local status = Hipo.kOk

    if failure_NE and not failure_AS then
        options_.nla = H.kHipoAugmentedString
    elseif failure_AS and not failure_NE then
        options_.nla = H.kHipoNormalEqString
    elseif failure_AS and failure_NE then
        if overflow_AS and overflow_NE then
            status = Hipo.kErrorOverflow
        else
            status = Hipo.kErrorAnalyse
        end
    else
        -- Total number of operations, given by dense flops and sparse indexing
        -- operations, weighted with an empirical factor
        local ops_NE = symb_NE:flops() + symb_NE:spops() * Hipo.kSystemSpopsWeight
        local ops_AS = symb_AS:flops() + symb_AS:spops() * Hipo.kSystemSpopsWeight

        local sn_size_NE = symb_NE:size() / symb_NE:sn()
        local sn_size_AS = symb_AS:size() / symb_AS:sn()

        local ratio_ops = ops_NE / ops_AS
        local ratio_sn = sn_size_AS / sn_size_NE

        local NE_much_more_expensive = ratio_ops > Hipo.kSystemRatioOpsThresh
        local AS_not_too_expensive = ratio_ops > 1.0 / Hipo.kSystemRatioOpsThresh
        local sn_AS_larger_than_NE = ratio_sn > Hipo.kSystemRatioSnThresh

        if NE_much_more_expensive or (sn_AS_larger_than_NE and AS_not_too_expensive) then
            options_.nla = H.kHipoAugmentedString
        else
            options_.nla = H.kHipoNormalEqString
        end
    end

    if status == Hipo.kOk then
        if options_.nla == H.kHipoAugmentedString then
            kkt_.S:assign(symb_AS)
            kkt_:freeNEmemory()
        else
            kkt_.S:assign(symb_NE)
            kkt_:freeASmemory()
        end
    end

    return status
end

-- std::string& ordering is passed in and returned after the status
function FactorHighsSolver:chooseOrdering(rows, ptr, signs, S, ordering, nla)
    -- Run analyse phase.
    -- - If ordering is "amd", "metis", "rcm" run only the ordering requested.
    -- - If ordering is "choose", run "amd", "metis", and choose the best.
    local options_, FH_, kkt_ = self.options_, self.FH_, self.kkt_

    local orderings_to_try = vec()
    if options_.ordering ~= H.kHighsChooseString then
        vecPush(orderings_to_try, options_.ordering)
    else
        vecPush(orderings_to_try, H.kHipoAmdString)
        vecPush(orderings_to_try, H.kHipoMetisString)

        -- rcm is much worse in general, so no point in trying for now
    end

    local k = orderings_to_try.n

    local failure = vecNew(k, false)

    if nla == "NE" then
        if ptr[ptr.n - 1] >= kkt_.NE_nz_limit then return Hipo.kErrorAnalyse, ordering end
    end

    -- compute full-format matrix without diagonal entries
    local full_ptr, full_rows = vec(), vec()
    Hipo.fullFromLower(ptr.n - 1, rows.n, ptr, rows, full_ptr, full_rows)
    local n = full_ptr.n - 1

    local permutations = {}
    for i = 0, k - 1 do permutations[i] = vecNew(n, 0) end

    local symbolics = {}
    for i = 0, k - 1 do symbolics[i] = S:copy() end

    local function run_ordering_and_analyse(i)
        H.tick() -- (the port's yield point)
        if n > 0 then
            if orderings_to_try[i] == H.kHipoMetisString then
                local status = FH_:reorderMetis(n, rows.n, full_rows, full_ptr, permutations[i], true,
                    options_.random_seed)
                if status ~= 0 then failure[i] = true end
            elseif orderings_to_try[i] == H.kHipoAmdString then
                local status = FH_:reorderAmd(n, rows.n, full_rows, full_ptr, permutations[i], true)
                if status ~= 0 then failure[i] = true end
            elseif orderings_to_try[i] == H.kHipoRcmString then
                local status = FH_:reorderRcm(n, rows.n, full_rows, full_ptr, permutations[i], true)
                if status ~= 0 then failure[i] = true end
            end
        end

        if failure[i] then return end
        H.tick() -- (the port's yield point)

        failure[i] = FH_:analyse(symbolics[i], ptr.n - 1, rows.n, rows, ptr, signs, permutations[i]) ~= 0
        H.tick() -- (the port's yield point)
    end

    -- (highs::parallel::for_each over the orderings when parallel: in order here)
    for i = 0, k - 1 do run_ordering_and_analyse(i) end

    local num_success = 0
    for i = 0, k - 1 do
        if not failure[i] then num_success = num_success + 1 end
    end

    if num_success > 0 then
        -- find the ordering with best flops
        local best_flops = kHighsInf
        for i = 0, k - 1 do
            if not failure[i] and symbolics[i]:flops() < best_flops then best_flops = symbolics[i]:flops() end
        end

        -- find orderings with flops within kOrderingFlopsThresh of the best
        local consider = vec()
        for i = 0, k - 1 do
            if not failure[i] and symbolics[i]:flops() <= Hipo.kOrderingFlopsThresh * best_flops then
                vecPush(consider, i)
            end
        end

        -- among them, find the one with largest supernodes
        local best_sn_size = 0.0
        local chosen = -1
        for c = 0, consider.n - 1 do
            local i = consider[c]
            local sn_avg_size = sizeRatio(symbolics[i]:size(), symbolics[i]:sn())
            if sn_avg_size > best_sn_size then
                best_sn_size = sn_avg_size
                chosen = i
            end
        end

        -- fix selection if one or more require too much memory
        -- (computed and not used in HiGHS)
        local best_memory = kHighsInf
        local ind_best_memory = -1
        for i = 0, k - 1 do
            if symbolics[i]:storage() < best_memory then
                best_memory = symbolics[i]:storage()
                ind_best_memory = i
            end
        end

        if n == 0 then chosen = 0 end

        S:assign(symbolics[chosen])
        ordering = orderings_to_try[chosen]
    end

    return num_success > 0 and Hipo.kOk or Hipo.kErrorAnalyse, ordering
end

function FactorHighsSolver:setNla()
    local options_, kkt_ = self.options_, self.kkt_

    if options_.nla == H.kHipoNormalEqString and self.model_:nonSeparableQp() then
        options_.nla = H.kHighsChooseString
    end

    if options_.nla == H.kHipoAugmentedString then
        local status = kkt_:buildASstructure()
        if status == 0 then status = self:analyseAS(kkt_.S) end
        if status == Hipo.kErrorOverflow then
            return Hipo.kErrorOverflow
        elseif status ~= 0 then
            return Hipo.kErrorAnalyse
        end
    elseif options_.nla == H.kHipoNormalEqString then
        local status = kkt_:buildNEstructure()
        if status == 0 then status = self:analyseNE(kkt_.S) end
        if status == Hipo.kErrorOverflow then
            return Hipo.kErrorOverflow
        elseif status ~= 0 then
            return Hipo.kErrorAnalyse
        end
    elseif options_.nla == H.kHighsChooseString then
        local status = self:chooseNla()
        if status ~= 0 then return status end
    end

    return Hipo.kOk
end

function FactorHighsSolver:setParallelBeforeSymbolic()
    local options_, A = self.options_, self.model_:A()

    local parallel_analyse_default = true
    options_:chooseParallel(ParallelTechnique.kAnalyse, parallel_analyse_default)

    local parallel_order_NE_default = true
    options_:chooseParallel(ParallelTechnique.kOrderNE, parallel_order_NE_default)

    local parallel_order_AS_default = true
    -- (kOrderNE again, as in HiGHS)
    options_:chooseParallel(ParallelTechnique.kOrderNE, parallel_order_AS_default)

    local A_nz_per_col = sizeRatio(A:numNz(), A.num_col_)
    local A_nz_per_row = sizeRatio(A:numNz(), A.num_row_)
    local A_is_dense = A_nz_per_col > Hipo.kParallelNEnzPerColThresh or A_nz_per_row > Hipo.kParallelNEnzPerRowThresh
    local A_is_large = A.num_row_ > Hipo.kParallelNEsizeThresh or A.num_col_ > Hipo.kParallelNEsizeThresh

    local parallel_NE_struct_default = A_is_dense and A_is_large
    options_:chooseParallel(ParallelTechnique.kNEStruct, parallel_NE_struct_default)

    local parallel_NE_values_default = A_is_large
    options_:chooseParallel(ParallelTechnique.kNEValues, parallel_NE_values_default)
end

local function is_substring_case(string, substring)
    return H.is_substring_case and H.is_substring_case(string, substring) or
        (string:lower():find(substring:lower(), 1, true) ~= nil)
end

function FactorHighsSolver:setParallelAfterSymbolic()
    local options_, S = self.options_, self.kkt_.S
    local parallel_tree = false
    local parallel_node = false

    local HighsExtras = H.HighsExtras
    if not (HighsExtras and HighsExtras.blas and HighsExtras.blas.getInfo) then
        H.notPorted("HighsExtras::blas::getInfo")
    end
    if is_substring_case(HighsExtras.blas.getInfo().provider, "apple") then
        -- Blas on Apple do not work well with parallel_node, but parallel_tree
        -- seems to always be beneficial.
        parallel_node = false
        parallel_tree = true
    else
        -- Otherwise, parallel_node is active because it is triggered only if the
        -- frontal matrix is large enough anyway.
        parallel_node = true

        -- parallel_tree instead is chosen with a heuristic

        local tree_speedup = sizeRatio(S:flops(), S:critops())
        local sn_size = sizeRatio(S:size(), S:sn())

        local enough_sn = S:sn() > Hipo.kParallelMinNumberSn
        local enough_flops = S:flops() > Hipo.kParallelLargeFlopsThresh
        local speedup_is_large = tree_speedup > Hipo.kParallelLargeSpeedupThresh
        local sn_are_large = sn_size > Hipo.kParallelLargeSnThresh
        local sn_are_not_small = sn_size > Hipo.kParallelSmallSnThresh

        -- parallel_tree is active if the supernodes are large, or if there is a
        -- large expected speedup and the supernodes are not too small, provided
        -- that the number of flops and supernodes is not too small.
        if enough_sn and enough_flops and (sn_are_large or (speedup_is_large and sn_are_not_small)) then
            parallel_tree = true
        end
    end

    -- If serial memory is too large, switch off tree parallelism to avoid
    -- running out of memory
    local num_GB = S:storage() / 1024 / 1024 / 1024
    if num_GB > Hipo.kParallelLargeStorageGB then parallel_tree = false end

    -- switch off tree parallelism if depth of recursion is too large
    if S:depth() > Hipo.kParallelMaxTreeDepth then parallel_tree = false end

    options_:chooseParallel(ParallelTechnique.kTree, parallel_tree)
    options_:chooseParallel(ParallelTechnique.kNode, parallel_node)

    -- choose parallelism for solve phase
    local parallel_forward = false
    local parallel_backward = false
    local parallel_diag = false
    if S:size() > Hipo.kParallelSolveMinSize then
        parallel_diag = true

        if S:solveTreeSpeedup() > Hipo.kParallelForwardMinSpeedup then parallel_forward = true end

        if S:solveTreeSpeedup() > Hipo.kParallelBackwardMinSpeedup then parallel_backward = true end
    end

    options_:chooseParallel(ParallelTechnique.kForwardSolve, parallel_forward)
    options_:chooseParallel(ParallelTechnique.kBackwardSolve, parallel_backward)
    options_:chooseParallel(ParallelTechnique.kDiagonalSolve, parallel_diag)

    self.FH_:setParallel(options_:getParallel(ParallelTechnique.kTree), options_:getParallel(ParallelTechnique.kNode))

    self.FH_:setParallelSolve(options_:getParallel(ParallelTechnique.kForwardSolve),
        options_:getParallel(ParallelTechnique.kBackwardSolve),
        options_:getParallel(ParallelTechnique.kDiagonalSolve))
end

-- (only writes a report)
function FactorHighsSolver:printParallel() end

-- =========================================================================
-- Other stuff
-- =========================================================================

function FactorHighsSolver:flops() return self.kkt_.S:flops() end
function FactorHighsSolver:spops() return self.kkt_.S:spops() end
function FactorHighsSolver:nz() return self.kkt_.S:nz() end
function FactorHighsSolver:getReg(reg) self.FH_:getRegularisation(reg) end
