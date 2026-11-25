-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/ipx/lp_solver.cc and lp_solver.h, HiGHS 1.16.0. MIT licence.
--
-- ipx::LpSolver, the interface of IPX:
--
--   local lps = H.Ipx.LpSolver.new()
--   lps:SetParameters(parameters)                    (copied)
--   lps:SetCallback(callback)                        a HighsCallback
--   local errflag = lps:LoadModel(num_var, offset, obj, lb, ub, num_constr, Ap, Ai, Ax, rhs, constr_type)
--   local status = lps:Solve()
--   local info = lps:GetInfo()                       (a copy)
--   lps:GetInteriorSolution(x, xl, xu, slack, y, zl, zu)
--   lps:GetBasicSolution(x, slack, y, z, cbasis, vbasis)
--
-- The arrays are vectors (zero-based), filled in place where the original
-- writes through a pointer; nil where it passes NULL. constr_type is a vector
-- of the strings "<", "=" and ">". The summary log (PrintSummary) and the
-- debug output are dropped.
-- Needs everything else of src/ipm/ipx/.
local H = LibILP.highs

H.Ipx = H.Ipx or {}
local Ipx = H.Ipx
local setmetatable = setmetatable
local abs, sqrt, huge = math.abs, math.sqrt, math.huge
local INFINITY = huge
local vec, vecNew, vecResize, vecClear = H.vec, H.vecNew, H.vecResize, H.vecClear
local min, isfinite = Ipx.min, Ipx.isfinite
local isinf = H.isinf -- (NaN-safe in the game: util/HighsVec)

local LpSolver = {}
LpSolver.__index = LpSolver
-- assigned unconditionally: src/Shells.lua may have put a shell here
Ipx.LpSolver = LpSolver

function LpSolver.new()
    local self = setmetatable({
        control_ = Ipx.Control.new(),
        info_ = Ipx.Info.new(),
        model_ = Ipx.Model.new(),
        iterate_ = nil,
        basis_ = nil,
        -- Basic solution computed by crossover and basic status of each variable
        -- (one of IPX_nonbasic_lb, IPX_nonbasic_ub, IPX_basic, IPX_superbasic).
        -- If crossover was not run or failed, then basic_statuses_ is empty.
        -- If crossover_weights_ is non-empty at call to RunCrossover(), then it
        -- contains model_.cols() + model_.rows() weights that define the order of
        -- primal and dual pushes.
        x_crossover_ = vec(),
        y_crossover_ = vec(),
        z_crossover_ = vec(),
        crossover_weights_ = vec(),
        basic_statuses_ = vec(),
        -- IPM starting point provided by user (presolved).
        x_start_ = vec(),
        xl_start_ = vec(),
        xu_start_ = vec(),
        y_start_ = vec(),
        zl_start_ = vec(),
        zu_start_ = vec(),
    }, LpSolver)
    return self
end

-- Loads an LP model in the form given in the reference documentation.
-- @num_var: number of variables, must be > 0.
-- @obj: size num_var array of objective coefficients.
-- @lb: size num_var array of variable lower bounds, can have -INFINITY.
-- @lb: size num_var array of variable upper bounds, can have +INFINITY.
-- @num_constr: number of constraints, must be >= 0.
-- @Ap, @Ai, @Ax: constraint matrix in CSC format; indices can be unsorted.
-- @rhs: size num_constr array of right-hand side entries.
-- @constr_type: size num_constr array of entries '>', '<' and '='.
function LpSolver:LoadModel(num_var, offset, obj, lb, ub, num_constr, Ap, Ai, Ax, rhs, constr_type)
    self:ClearModel()
    local errflag = self.model_:Load(self.control_, num_constr, num_var, Ap, Ai, Ax, rhs, constr_type, offset, obj,
        lb, ub)
    self.model_:GetInfo(self.info_)
    return errflag
end

-- Loads a primal-dual point as starting point for the IPM.
function LpSolver:LoadIPMStartingPoint(x, xl, xu, slack, y, zl, zu)
    local m = self.model_:rows()
    local n = self.model_:cols()
    vecResize(self.x_start_, n + m, 0.0)
    vecResize(self.xl_start_, n + m, 0.0)
    vecResize(self.xu_start_, n + m, 0.0)
    vecResize(self.y_start_, m, 0.0)
    vecResize(self.zl_start_, n + m, 0.0)
    vecResize(self.zu_start_, n + m, 0.0)
    local errflag = self.model_:PresolveIPMStartingPoint(x, xl, xu, slack, y, zl, zu,
        self.x_start_, self.xl_start_, self.xu_start_, self.y_start_, self.zl_start_, self.zu_start_)
    if errflag ~= 0 then
        self:ClearIPMStartingPoint()
        return errflag
    end
    self:MakeIPMStartingPointValid()
    return 0
end

-- Solves the model that is currently loaded in the object.
-- Returns GetInfo().status.
function LpSolver:Solve()
    local control_, info_ = self.control_, self.info_
    if self.model_:empty() then
        self.info_.status = H.IPX_STATUS_no_model
        return self.info_.status
    end
    self:ClearSolution()
    control_:ResetTimer()
    control_:OpenLogfile()
    control_:hLog() -- (IPX version 1.0)

    self:InteriorPointSolve()
    if control_.exception_ then return info_.status end -- (an exception: see basiclu_wrapper.lua)

    local run_crossover_on = control_:run_crossover() == 1
    local run_crossover_choose = control_:run_crossover() == -1
    local run_crossover_not_off = run_crossover_choose or run_crossover_on
    local run_crossover = (info_.status_ipm == H.IPX_STATUS_optimal and run_crossover_on) or
        (info_.status_ipm == H.IPX_STATUS_imprecise and run_crossover_not_off)
    if run_crossover then
        control_:hLog() -- (Running crossover as requested / since IPX is imprecise)
        self:BuildCrossoverStartingPoint()
        self:RunCrossover()
    end
    local basis_ = self.basis_
    if basis_ then
        info_.ftran_sparse = basis_:frac_ftran_sparse()
        info_.btran_sparse = basis_:frac_btran_sparse()
        info_.time_lu_invert = basis_:time_factorize()
        info_.time_lu_update = basis_:time_update()
        info_.time_ftran = basis_:time_ftran()
        info_.time_btran = basis_:time_btran()
        info_.mean_fill = basis_:mean_fill()
        info_.max_fill = basis_:max_fill()
    end
    if info_.status_ipm == H.IPX_STATUS_primal_infeas or info_.status_ipm == H.IPX_STATUS_dual_infeas or
        info_.status_crossover == H.IPX_STATUS_primal_infeas or
        info_.status_crossover == H.IPX_STATUS_dual_infeas then
        -- When IPM or crossover detect the model to be infeasible
        -- (currently only the former is implemented), then the problem is
        -- solved.
        info_.status = H.IPX_STATUS_solved
    else
        local method_status = run_crossover and info_.status_crossover or info_.status_ipm
        if method_status == H.IPX_STATUS_optimal or method_status == H.IPX_STATUS_imprecise then
            info_.status = H.IPX_STATUS_solved
        else
            info_.status = H.IPX_STATUS_stopped
        end
    end

    self:PrintSummary()

    info_.time_total = control_:Elapsed()
    control_:CloseLogfile()
    if control_:reportBasisData() then basis_:reportBasisData() end
    return info_.status
end

-- Returns the solver info from the last call to Solve(). (A copy.)
function LpSolver:GetInfo() return self.info_:copy() end

-- Returns the final IPM iterate from the last call to Solve() into user
-- arrays. An iterate is available if GetInfo().status_ipm !=
-- IPX_STATUS_not_run. If no iterate is available, the method does nothing.
-- Returns -1 if no IPM iterate was available and 0 otherwise.
function LpSolver:GetInteriorSolution(x, xl, xu, slack, y, zl, zu)
    local iterate_ = self.iterate_
    if not iterate_ then return -1 end
    self.model_:PostsolveInteriorSolution(iterate_:x(), iterate_:xl(), iterate_:xu(), iterate_:y(), iterate_:zl(),
        iterate_:zu(), x, xl, xu, slack, y, zl, zu)
    return 0
end

-- Returns the basic solution and basis from the last call to Solve() into
-- user arrays. Returns -1 if no basic solution was available and 0 otherwise.
function LpSolver:GetBasicSolution(x, slack, y, z, cbasis, vbasis)
    if self.basic_statuses_.n == 0 then return -1 end
    self.model_:PostsolveBasicSolution(self.x_crossover_, self.y_crossover_, self.z_crossover_, self.basic_statuses_,
        x, slack, y, z)
    self.model_:PostsolveBasis(self.basic_statuses_, cbasis, vbasis)
    return 0
end

-- Returns/sets all parameters. (GetParameters returns a copy.)
function LpSolver:GetParameters() return self.control_:parameters():copy() end
function LpSolver:SetParameters(new_parameters) self.control_:parameters(new_parameters) end

-- Sets the callback in control
function LpSolver:SetCallback(callback) self.control_:callback(callback) end

-- Discards the model and solution (if any) but keeps the parameters.
function LpSolver:ClearModel()
    self.model_:clear()
    self:ClearSolution()
    self:ClearIPMStartingPoint()
end

-- Discards the starting point (if any).
function LpSolver:ClearIPMStartingPoint()
    vecClear(self.x_start_)
    vecClear(self.xl_start_)
    vecClear(self.xu_start_)
    vecClear(self.y_start_)
    vecClear(self.zl_start_)
    vecClear(self.zu_start_)
end

-- Runs crossover for the given starting point. The starting point must be
-- complementary and satisfy bound and sign conditions. Each of the pointer
-- arguments can be NULL, in which case all elements of the vector are assumed
-- to be zero.
function LpSolver:CrossoverFromStartingPoint(x_start, slack_start, y_start, z_start)
    local model_ = self.model_
    local m = model_:rows()
    local n = model_:cols()
    local lb = model_:lb()
    local ub = model_:ub()
    local AI = model_:AI()

    self:ClearSolution()
    self.control_:hLog() -- (Crossover from starting point)

    vecResize(self.x_crossover_, n + m, 0.0)
    vecResize(self.y_crossover_, m, 0.0)
    vecResize(self.z_crossover_, n + m, 0.0)
    vecClear(self.crossover_weights_)
    model_:PresolveStartingPoint(x_start, slack_start, y_start, z_start, self.x_crossover_, self.y_crossover_,
        self.z_crossover_)
    local x_crossover_, z_crossover_ = self.x_crossover_, self.z_crossover_

    -- Check that starting point is complementary and satisfies bound and sign
    -- conditions.
    for j = 0, n + m - 1 do
        if x_crossover_[j] < lb[j] or x_crossover_[j] > ub[j] then return H.IPX_ERROR_invalid_vector end
        if x_crossover_[j] ~= lb[j] and z_crossover_[j] > 0.0 then return H.IPX_ERROR_invalid_vector end
        if x_crossover_[j] ~= ub[j] and z_crossover_[j] < 0.0 then return H.IPX_ERROR_invalid_vector end
    end

    -- Construct starting basis.
    local basis = Ipx.Basis.new(self.control_, model_)
    if self.control_.exception_ then return self.info_.status end -- (new Basis threw: see basiclu_wrapper.lua)
    self.basis_ = basis
    if self.control_:crash_basis() ~= 0 then
        -- Take columns in the following order of priority:
        -- - free columns
        -- - columns between their bounds, in increasing number of nonzeros
        -- - columns with zero dual, in increasing number of nonzeros
        -- - Fixed columns and those with nonzero dual
        local timer = Ipx.Timer.new()
        local colweight = vecNew(n + m, 0.0)
        for j = 0, n + m - 1 do
            local nz = AI:entries(j)
            if lb[j] == ub[j] then
                colweight[j] = 0.0
            elseif isinf(lb[j]) and isinf(ub[j]) then
                colweight[j] = INFINITY
            elseif z_crossover_[j] ~= 0.0 then
                colweight[j] = 0.0
            elseif x_crossover_[j] ~= lb[j] and x_crossover_[j] ~= ub[j] then
                colweight[j] = m + (m - nz + 1)
            else
                colweight[j] = m - nz + 1
            end
        end
        self.basis_:ConstructBasisFromWeights(colweight, self.info_)
        self.info_.time_starting_basis = self.info_.time_starting_basis + timer:Elapsed()
        if self.info_.errflag ~= 0 then
            self:ClearSolution()
            return 0
        end
    end

    self:RunCrossover()
    return 0
end

-- Returns the current IPM iterate without postsolve.
-- Returns -1 if no IPM iterate was available and 0 otherwise.
function LpSolver:GetIterate(x, y, zl, zu, xl, xu)
    local iterate_ = self.iterate_
    if not iterate_ then return -1 end
    local function copy(src, dst)
        if dst then
            for i = 0, src.n - 1 do dst[i] = src[i] end
        end
    end
    copy(iterate_:x(), x)
    copy(iterate_:y(), y)
    copy(iterate_:zl(), zl)
    copy(iterate_:zu(), zu)
    copy(iterate_:xl(), xl)
    copy(iterate_:xu(), xu)
    return 0
end

-- Returns a vector of basic statuses that is consistent with the basis and
-- the bounds from the model.
local function BuildBasicStatuses(basis)
    local model = basis:model()
    local m = model:rows()
    local n = model:cols()
    local lb = model:lb()
    local ub = model:ub()
    local basic_statuses = vecNew(n + m, 0)
    for j = 0, n + m - 1 do
        if basis:IsBasic(j) then
            basic_statuses[j] = H.IPX_basic
        elseif isfinite(lb[j]) then
            basic_statuses[j] = H.IPX_nonbasic_lb
        elseif isfinite(ub[j]) then
            basic_statuses[j] = H.IPX_nonbasic_ub
        else
            basic_statuses[j] = H.IPX_superbasic
        end
    end
    return basic_statuses
end

-- Returns the current basis postsolved.
-- Returns -1 if no basis was available and 0 otherwise.
function LpSolver:GetBasis(cbasis, vbasis)
    if not self.basis_ then return -1 end
    if self.basic_statuses_.n > 0 then
        -- crossover provides basic statuses
        self.model_:PostsolveBasis(self.basic_statuses_, cbasis, vbasis)
    else
        self.model_:PostsolveBasis(BuildBasicStatuses(self.basis_), cbasis, vbasis)
    end
    return 0
end

-- Returns the constraint matrix from the solver (including slack columns)
-- and the diagonal from the (1,1) block of the KKT matrix corresponding to
-- the current IPM iterate.
-- Returns -1 if no IPM iterate was available and 0 otherwise.
function LpSolver:GetKKTMatrix(AIp, AIi, AIx, g)
    local iterate_ = self.iterate_
    if not iterate_ then return -1 end
    if AIp and AIi and AIx then
        local AI = self.model_:AI()
        for j = 0, AI:cols() do AIp[j] = AI.colptr_[j] end
        for p = 0, AI:entries() - 1 do
            AIi[p] = AI.rowidx_[p]
            AIx[p] = AI.values_[p]
        end
    end
    if g then
        local m = self.model_:rows()
        local n = self.model_:cols()
        local State = Ipx.Iterate.State
        for j = 0, n + m - 1 do
            local state = iterate_:StateOf(j)
            if state == State.fixed then
                g[j] = INFINITY
            elseif state == State.free then
                g[j] = 0.0
            else
                g[j] = iterate_:zl(j) / iterate_:xl(j) + iterate_:zu(j) / iterate_:xu(j)
            end
        end
    end
    return 0
end

-- (Efficiently) computes the number of nonzeros per row and column of the
-- symbolic inverse of the basis matrix.
-- Returns -1 if no basis was available and 0 otherwise.
function LpSolver:SymbolicInvert(rowcounts, colcounts)
    if not self.basis_ then return -1 end
    self.basis_:SymbolicInvert(rowcounts, colcounts)
    return 0
end

function LpSolver:setTimerOffset(offset) self.control_:setTimerOffset(offset) end

function LpSolver:ClearSolution()
    self.iterate_ = nil
    self.basis_ = nil
    vecClear(self.x_crossover_)
    vecClear(self.y_crossover_)
    vecClear(self.z_crossover_)
    vecClear(self.crossover_weights_)
    vecClear(self.basic_statuses_)
    self.info_:assign(Ipx.Info.new())
    -- Restore info entries that belong to model.
    self.model_:GetInfo(self.info_)
end

function LpSolver:InteriorPointSolve()
    local control_ = self.control_
    control_:hLog() -- (Interior point solve [for analytic centre])

    -- Allocate new iterate and set tolerances for IPM termination test.
    self.iterate_ = Ipx.Iterate.new(self.model_)
    local iterate_ = self.iterate_
    iterate_:feasibility_tol(control_:ipm_feasibility_tol())
    iterate_:optimality_tol(control_:ipm_optimality_tol())
    if control_:run_crossover() ~= 0 then iterate_:start_crossover_tol(control_:start_crossover_tol()) end

    self:RunIPM()
    if control_.exception_ then return end -- (an exception: see basiclu_wrapper.lua)

    local info_ = self.info_
    iterate_:Postprocess()
    iterate_:EvaluatePostsolved(info_)

    -- Declare status_ipm "imprecise" if the IPM terminated optimal but the
    -- solution after postprocessing/postsolve does not satisfy tolerances.
    if info_.status_ipm == H.IPX_STATUS_optimal then
        if abs(info_.rel_objgap) > control_:ipm_optimality_tol() or
            info_.rel_presidual > control_:ipm_feasibility_tol() or
            info_.rel_dresidual > control_:ipm_feasibility_tol() then
            info_.status_ipm = H.IPX_STATUS_imprecise
        end
    end

    -- Assess the success of analytic centre calculation
    if info_.centring_tried ~= 0 and info_.centring_tried ~= false then
        info_.status_ipm = (info_.centring_success ~= 0 and info_.centring_success ~= false) and
            H.IPX_STATUS_optimal or H.IPX_STATUS_imprecise
    end
end

function LpSolver:RunIPM()
    local ipm = Ipx.IPM.new(self.control_)
    local info_ = self.info_
    info_.centring_tried = 0
    info_.centring_success = 0

    if self.x_start_.n ~= 0 then
        self.control_:hLog() -- (Using starting point provided by user. Skipping initial iterations.)
        self.iterate_:Initialize(self.x_start_, self.xl_start_, self.xu_start_, self.y_start_, self.zl_start_,
            self.zu_start_)
    else
        self:ComputeStartingPoint(ipm)
        if info_.status_ipm ~= H.IPX_STATUS_not_run then return end
        self:RunInitialIPM(ipm)
        if info_.status_ipm ~= H.IPX_STATUS_not_run then return end
    end
    self:BuildStartingBasis()
    if self.control_.exception_ then return end -- (an exception: see basiclu_wrapper.lua)
    if info_.status_ipm ~= H.IPX_STATUS_not_run or (info_.centring_tried ~= 0 and info_.centring_tried ~= false) then
        return
    end
    self:RunMainIPM(ipm)
end

function LpSolver:MakeIPMStartingPointValid()
    local m = self.model_:rows()
    local n = self.model_:cols()
    local lb = self.model_:lb()
    local ub = self.model_:ub()
    local xl = self.xl_start_
    local xu = self.xu_start_
    local zl = self.zl_start_
    local zu = self.zu_start_

    local numComplementarityProducts = 0
    local sumComplementarityProducts = 0.0
    for j = 0, n + m - 1 do
        if xl[j] > 0.0 and zl[j] > 0.0 then
            sumComplementarityProducts = sumComplementarityProducts + xl[j] * zl[j]
            numComplementarityProducts = numComplementarityProducts + 1
        end
        if xu[j] > 0.0 and zu[j] > 0.0 then
            sumComplementarityProducts = sumComplementarityProducts + xu[j] * zu[j]
            numComplementarityProducts = numComplementarityProducts + 1
        end
    end
    local mu = numComplementarityProducts ~= 0 and sumComplementarityProducts / numComplementarityProducts or 1.0

    for j = 0, n + m - 1 do
        if isfinite(lb[j]) then
            if xl[j] == 0.0 and zl[j] == 0.0 then
                xl[j] = sqrt(mu)
                zl[j] = sqrt(mu)
            elseif xl[j] == 0.0 then
                xl[j] = mu / zl[j]
            elseif zl[j] == 0.0 then
                zl[j] = mu / xl[j]
            end
        end
        if isfinite(ub[j]) then
            if xu[j] == 0.0 and zu[j] == 0.0 then
                xu[j] = sqrt(mu)
                zu[j] = sqrt(mu)
            elseif xu[j] == 0.0 then
                xu[j] = mu / zu[j]
            elseif zu[j] == 0.0 then
                zu[j] = mu / xu[j]
            end
        end
    end
end

function LpSolver:ComputeStartingPoint(ipm)
    local timer = Ipx.Timer.new()
    local kkt = Ipx.KKTSolverDiag.new(self.control_, self.model_)

    -- If the starting point procedure fails, then iterate_ remains as
    -- initialized by the constructor, which is a valid state for
    -- postprocessing/postsolving.
    ipm:StartingPoint(kkt, self.iterate_, self.info_)
    self.info_.time_ipm1 = self.info_.time_ipm1 + timer:Elapsed()
end

function LpSolver:RunInitialIPM(ipm)
    local control_, info_ = self.control_, self.info_
    local timer = Ipx.Timer.new()
    local kkt = Ipx.KKTSolverDiag.new(control_, self.model_)

    local switchiter = control_:switchiter()
    if switchiter < 0 then
        -- Switch iteration not specified by user. Run as long as KKT solver
        -- converges within min(500,10+m/20) iterations.
        local m = self.model_:rows()
        kkt:maxiter(min(500, 10 + math.floor(m / 20)))
        ipm:maxiter(control_:ipm_maxiter())
    else
        ipm:maxiter(min(switchiter, control_:ipm_maxiter()))
    end
    ipm:Driver(kkt, self.iterate_, info_)
    local status = info_.status_ipm
    if status == H.IPX_STATUS_optimal then
        -- If the IPM reached its termination criterion in the initial
        -- iterations (happens rarely), we still call the IPM again with basis
        -- preconditioning. In exact arithmetic it would terminate without an
        -- additional iteration. A starting basis is then available for
        -- crossover.
        info_.status_ipm = H.IPX_STATUS_not_run
    elseif status == H.IPX_STATUS_no_progress then
        info_.status_ipm = H.IPX_STATUS_not_run
    elseif status == H.IPX_STATUS_failed then
        info_.status_ipm = H.IPX_STATUS_not_run
        info_.errflag = 0
    elseif status == H.IPX_STATUS_iter_limit then
        if info_.iter < control_:ipm_maxiter() then -- stopped at switchiter
            info_.status_ipm = H.IPX_STATUS_not_run
        end
    end
    info_.time_ipm1 = info_.time_ipm1 + timer:Elapsed()
end

function LpSolver:BuildStartingBasis()
    local control_, info_ = self.control_, self.info_
    if control_:stop_at_switch() < 0 then
        info_.status_ipm = H.IPX_STATUS_debug
        return
    end
    control_:hLog() -- (Constructing starting basis...)
    local basis = Ipx.Basis.new(control_, self.model_)
    if control_.exception_ then return end -- (new Basis threw: see basiclu_wrapper.lua)
    self.basis_ = basis
    Ipx.StartingBasis(self.iterate_, self.basis_, info_)
    if info_.errflag == H.IPX_ERROR_user_interrupt then
        info_.errflag = 0
        info_.status_ipm = H.IPX_STATUS_user_interrupt
        return
    elseif info_.errflag == H.IPX_ERROR_time_interrupt then
        info_.errflag = 0
        info_.status_ipm = H.IPX_STATUS_time_limit
        return
    elseif info_.errflag ~= 0 then
        info_.status_ipm = H.IPX_STATUS_failed
        return
    end
    if self.model_:dualized() then
        info_.dependent_rows, info_.dependent_cols = info_.dependent_cols, info_.dependent_rows
        info_.rows_inconsistent, info_.cols_inconsistent = info_.cols_inconsistent, info_.rows_inconsistent
    end
    if control_:stop_at_switch() > 0 then
        info_.status_ipm = H.IPX_STATUS_debug
        return
    end
    if info_.rows_inconsistent ~= 0 and info_.rows_inconsistent ~= false then
        info_.status_ipm = H.IPX_STATUS_primal_infeas
        return
    end
    if info_.cols_inconsistent ~= 0 and info_.cols_inconsistent ~= false then
        info_.status_ipm = H.IPX_STATUS_dual_infeas
        return
    end
end

function LpSolver:RunMainIPM(ipm)
    local kkt = Ipx.KKTSolverBasis.new(self.control_, self.basis_)
    local timer = Ipx.Timer.new()
    ipm:PrintHeader()
    ipm:maxiter(self.control_:ipm_maxiter())
    ipm:Driver(kkt, self.iterate_, self.info_)
    self.info_.time_ipm2 = timer:Elapsed()
end

function LpSolver:BuildCrossoverStartingPoint()
    local m = self.model_:rows()
    local n = self.model_:cols()

    -- Construct a complementary primal-dual point from the final IPM iterate.
    -- This usually increases the residuals to Ax=b and A'y+z=c.
    vecResize(self.x_crossover_, n + m, 0.0)
    vecResize(self.y_crossover_, m, 0.0)
    vecResize(self.z_crossover_, n + m, 0.0)
    self.iterate_:DropToComplementarity(self.x_crossover_, self.y_crossover_, self.z_crossover_)

    -- Perform dual pushes in increasing order and primal pushes in decreasing
    -- order of the scaling factors from the final IPM iterate.
    vecResize(self.crossover_weights_, n + m, 0.0)
    for j = 0, n + m - 1 do self.crossover_weights_[j] = self.iterate_:ScalingFactor(j) end
end

function LpSolver:RunCrossover()
    local model_, info_, basis_ = self.model_, self.info_, self.basis_
    local m = model_:rows()
    local n = model_:cols()
    local lb = model_:lb()
    local ub = model_:ub()
    local weights = nil
    vecClear(self.basic_statuses_)

    if self.crossover_weights_.n > 0 then weights = self.crossover_weights_ end

    local crossover = Ipx.Crossover.new(self.control_)
    crossover:PushAll(basis_, self.x_crossover_, self.y_crossover_, self.z_crossover_, weights, info_)
    info_.time_crossover = crossover:time_primal() + crossover:time_dual()
    info_.updates_crossover = crossover:primal_pivots() + crossover:dual_pivots()
    if info_.status_crossover ~= H.IPX_STATUS_optimal then
        -- Crossover failed. Discard solution.
        vecClear(self.x_crossover_)
        vecClear(self.y_crossover_)
        vecClear(self.z_crossover_)
        return
    end

    -- Recompute vertex solution and set basic statuses.
    local x_crossover_, z_crossover_ = self.x_crossover_, self.z_crossover_
    basis_:ComputeBasicSolution(x_crossover_, self.y_crossover_, z_crossover_)
    local basic_statuses_ = self.basic_statuses_
    vecResize(basic_statuses_, n + m, 0)
    for j = 0, n + m - 1 do
        if basis_:IsBasic(j) then
            basic_statuses_[j] = H.IPX_basic
        else
            if lb[j] == ub[j] then
                basic_statuses_[j] = z_crossover_[j] >= 0.0 and H.IPX_nonbasic_lb or H.IPX_nonbasic_ub
            elseif x_crossover_[j] == lb[j] then
                basic_statuses_[j] = H.IPX_nonbasic_lb
            elseif x_crossover_[j] == ub[j] then
                basic_statuses_[j] = H.IPX_nonbasic_ub
            else
                basic_statuses_[j] = H.IPX_superbasic
            end
        end
    end
    -- (debug output: bound and dual sign violation, minimum singular value)

    -- Declare crossover status "imprecise" if the vertex solution defined by
    -- the final basis does not satisfy tolerances.
    model_:EvaluateBasicSolution(x_crossover_, self.y_crossover_, z_crossover_, basic_statuses_, info_)
    if info_.primal_infeas > self.control_:pfeasibility_tol() or info_.dual_infeas > self.control_:dfeasibility_tol() then
        info_.status_crossover = H.IPX_STATUS_imprecise
    end
end

-- (the summary log: output is dropped)
function LpSolver:PrintSummary() self.control_:hLog() end
