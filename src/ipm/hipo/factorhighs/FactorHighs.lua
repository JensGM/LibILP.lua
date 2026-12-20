-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/FactorHighs.cpp and FactorHighs.h, HiGHS 1.16.0. MIT licence.
--
-- Direct solver for IPM matrices (see FactorHighs.h for the full description).
-- The symmetric matrix M is given by its lower triangle in CSC format, with
-- every diagonal entry present: ptr (n + 1 entries), rows and vals (nz
-- entries), zero-based tables (vectors), as are signs and perm.
--
--     local S = H.Hipo.Symbolic.new()
--     local FH = H.Hipo.FHsolver.new()
--     FH:analyse(S, n, nz, rows, ptr, signs, perm)
--     FH:factorise(S, n, nz, rows, ptr, vals)
--     FH:solve(x)            -- x is overwritten with M^-1 x
--
-- Every method that returns Int in HiGHS returns a number here, 0 for
-- success, never a boolean: test it with ~= 0 (in Lua 0 is true).
--   FH:solve(x [, k])  and forwardSolve, diagSolve, backwardSolve: k right-hand
--                      sides one after the other in x (k is 1 by default)
--   FH:getRegularisation(reg)     fills reg (n entries)
--   pos, neg, zero = FH:inertia([tol])          tol is 1e-16 by default
--   FH:iperm(S, ip)               fills ip
--   FH:reorderMetis(n, nz, rows, ptr, perm, full_matrix_0, seed)   fill perm and
--   FH:reorderAmd(n, nz, rows, ptr, perm, full_matrix_0)           return 0 on
--   FH:reorderRcm(n, nz, rows, ptr, perm, full_matrix_0)           success
--   FH:setLogger(logger, use_printf)   a Hipo.Logger or nil
-- The orderings call extern/ (H.metis, H.amd, H.rcm), read at call time.
local H = LibILP.highs
local Hipo = H.Hipo

local vec, vecNew = H.vec, H.vecNew

-- constants of extern/HighsMetis.h and extern/amd/amd.h
local METIS_NOPTIONS = 13
local METIS_OPTION_DBGLVL = 3
local METIS_OPTION_SEED = 5
local METIS_OPTION_NO2HOP = 12
local METIS_OK = 1
local AMD_CONTROL = 5
local AMD_INFO = 20
local AMD_OK = 0

local FHsolver = {}
FHsolver.__index = FHsolver
Hipo.FHsolver = FHsolver

function FHsolver.new()
    return setmetatable({
        logger_ = nil,
        data_ = Hipo.DataCollector.new(),
        N_ = Hipo.Numeric.new(),
        serial_stack_ = Hipo.CliqueStack.new(),
        local_logger_ = false,

        options_ = Hipo.FHoptions.new(),

        -- Columns of factorisation, stored by supernode.
        -- This memory is allocated the first time that it is used. Subsequent
        -- factorisations reuse the same memory.
        sn_columns_ = { n = 0 },
    }, FHsolver)
end

-- ~FHsolver(): prints collected data (none in this build). Lua has no
-- destructors; call it where C++ would destroy the object, if at all.
function FHsolver:destroy()
    if self.logger_ then
        self.data_:printTimes(self.logger_)
        self.data_:printIter(self.logger_)
    end
end

function FHsolver:newIter() self.data_:append() end

function FHsolver:setRegularisation(reg_p, reg_d)
    self.options_.reg_p = reg_p or 0.0
    self.options_.reg_d = reg_d or 0.0
end

function FHsolver:analyse(S, n, nz, rows, ptr, signs, perm)
    local an_obj = Hipo.Analyse.new(n, nz, rows, ptr, signs, self.options_, self.logger_, self.data_, perm)
    return an_obj:run(S)
end

function FHsolver:factorise(S, n, nz, rows, ptr, vals)
    local fact_obj = Hipo.Factorise.new(S, n, nz, rows, ptr, vals, self.options_, self.logger_, self.data_,
        self.sn_columns_, self.serial_stack_)
    return fact_obj:run(self.N_) and 1 or 0
end

function FHsolver:solve(x, k) return self.N_:solve(x, k or 1) end
function FHsolver:forwardSolve(x, k) return self.N_:forwardSolve(x, k or 1) end
function FHsolver:diagSolve(x, k) return self.N_:diagSolve(x, k or 1) end
function FHsolver:backwardSolve(x, k) return self.N_:backwardSolve(x, k or 1) end

function FHsolver:getRegularisation(reg) self.N_:getReg(reg) end

function FHsolver:setBlockSize(nb)
    if nb > 0 then self.options_.nb = nb end
end

-- a C++ bool argument: a boolean, or a number as C converts it
local function toBool(value)
    if type(value) == "number" then return value ~= 0 end
    return value and true or false
end

function FHsolver:setPivoting(pivoting) self.options_.pivoting = toBool(pivoting) end

function FHsolver:setParallel(tree, node)
    self.options_.parallel_tree = toBool(tree)
    self.options_.parallel_node = toBool(node)
end

function FHsolver:setParallelSolve(forward, backward, diag)
    self.options_.parallel_forward = toBool(forward)
    self.options_.parallel_backward = toBool(backward)
    self.options_.parallel_diag = toBool(diag)
end

function FHsolver:setLogger(logger, use_printf)
    self.local_logger_ = false

    self.logger_ = logger
    if not self.logger_ then
        self.logger_ = Hipo.Logger.new(toBool(use_printf))
        if self.logger_ then self.local_logger_ = true end
    end
end

function FHsolver:getLogger() return self.logger_ end

function FHsolver:inertia(tol)
    if tol == nil then tol = 1e-16 end
    return self.N_:inertia(tol)
end

function FHsolver:setOneIndexing(one_indexing) self.options_.one_indexing = toBool(one_indexing) end

function FHsolver:iperm(S, ip)
    local iperm = S:iperm()
    local offset = self.options_.one_indexing and 1 or 0
    for i = 0, iperm.n - 1 do
        ip[i] = iperm[i] + offset
    end
end

local function getFull(n, nz, rows, ptr, one_indexing, full_ptr_v, full_rows_v)
    local rows_tmp = vecNew(nz, 0)
    local ptr_tmp = vecNew(n + 1, 0)
    for i = 0, nz - 1 do rows_tmp[i] = rows[i] end
    for i = 0, n do ptr_tmp[i] = ptr[i] end

    if one_indexing then
        for i = 0, nz - 1 do rows_tmp[i] = rows_tmp[i] - 1 end
        for i = 0, n do ptr_tmp[i] = ptr_tmp[i] - 1 end
    end

    -- metis, amd, rcm require a full copy of the matrix, without diagonal
    -- entries
    Hipo.fullFromLower(n, nz, ptr_tmp, rows_tmp, full_ptr_v, full_rows_v)
end

-- HighsExtras::<feature>::<method>, read at call time
local function extras(feature, name)
    local lib = H[feature]
    local fn = lib and lib[name]
    if not fn then H.notPorted(feature .. "::" .. name) end
    return fn
end

function FHsolver:reorderMetis(n, nz, rows, ptr, perm, full_matrix_0, seed)
    local full_ptr, full_rows
    local full_ptr_v, full_rows_v = vec(), vec()
    if full_matrix_0 then
        full_ptr = ptr
        full_rows = rows
    else
        getFull(n, nz, rows, ptr, self.options_.one_indexing, full_ptr_v, full_rows_v)
        full_ptr = full_ptr_v
        full_rows = full_rows_v
    end

    local options = vecNew(METIS_NOPTIONS, 0)
    extras("metis", "METIS_SetDefaultOptions")(options)
    options[METIS_OPTION_SEED] = seed

    options[METIS_OPTION_DBGLVL] = 0

    -- no2hop improves the quality of ordering in general
    options[METIS_OPTION_NO2HOP] = 1

    local iperm = vecNew(n, 0)

    local status = extras("metis", "METIS_NodeND")(n, full_ptr, full_rows, nil, options, perm, iperm)

    if self.options_.one_indexing then
        for i = 0, n - 1 do perm[i] = perm[i] + 1 end
    end

    return status ~= METIS_OK and 1 or 0
end

function FHsolver:reorderAmd(n, nz, rows, ptr, perm, full_matrix_0)
    local full_ptr, full_rows
    local full_ptr_v, full_rows_v = vec(), vec()
    if full_matrix_0 then
        full_ptr = ptr
        full_rows = rows
    else
        getFull(n, nz, rows, ptr, self.options_.one_indexing, full_ptr_v, full_rows_v)
        full_ptr = full_ptr_v
        full_rows = full_rows_v
    end

    local control = vecNew(AMD_CONTROL, 0.0)
    extras("amd", "amd_defaults")(control)
    local info = vecNew(AMD_INFO, 0.0)

    local status = extras("amd", "amd_order")(n, full_ptr, full_rows, perm, control, info)

    if self.options_.one_indexing then
        for i = 0, n - 1 do perm[i] = perm[i] + 1 end
    end

    return status ~= AMD_OK and 1 or 0
end

function FHsolver:reorderRcm(n, nz, rows, ptr, perm, full_matrix_0)
    local full_ptr, full_rows
    local full_ptr_v, full_rows_v = vec(), vec()
    if full_matrix_0 then
        full_ptr = ptr
        full_rows = rows
    else
        getFull(n, nz, rows, ptr, self.options_.one_indexing, full_ptr_v, full_rows_v)
        full_ptr = full_ptr_v
        full_rows = full_rows_v
    end

    local status = extras("rcm", "genrcm")(n, full_ptr[n], full_ptr, full_rows, perm)

    if self.options_.one_indexing then
        for i = 0, n - 1 do perm[i] = perm[i] + 1 end
    end

    return status ~= 0 and 1 or 0
end
