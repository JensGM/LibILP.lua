-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/Numeric.cpp and Numeric.h, HiGHS 1.16.0. MIT licence.
--
-- Numeric allows to perform solve, though a pointer to the numerical factor,
-- that is stored in FHsolver. It also holds auxiliary data about swaps,
-- pivots...
--
-- Numeric.new(). The solves take the vector x and the number of right-hand
-- sides k (k = 1 when it is left out, the overload without k), stored one
-- after the other in x: N:solve(x [, k]), forwardSolve, diagSolve,
-- backwardSolve; they return a RetValue (with k > 1, 0 or 1 as HiGHS's bool).
-- N:getReg(reg) fills reg. pos, neg, zero = N:inertia(tol) (nothing comes
-- back when there is no factorisation, where HiGHS leaves its arguments as
-- they were).
-- One thread: the k solves, tasks in HiGHS, run one after the other.
local H = LibILP.highs
local Hipo = H.Hipo

local vec = H.vec
local math_min = math.min

-- C++ integer division of two Int (truncates toward zero)
local function idiv(a, b)
    local q = a / b
    if q >= 0 then return math.floor(q) end
    return math.ceil(q)
end

local Numeric = {}
Numeric.__index = Numeric
Hipo.Numeric = Numeric

function Numeric.new()
    return setmetatable({
        -- columns of factorisation, stored by supernode
        sn_columns_ = nil,

        -- swaps of columns for each supernode, ordered locally within a block
        swaps_ = { n = 0 },

        -- indicates whether a block of columns in a supernode has any non-identical
        -- swap
        any_swaps_ = { n = 0 },

        pivot_2x2_ = { n = 0 },
        S_ = nil,
        data_ = nil,
        options_ = nil,
        SH_ = nil,

        -- dynamic regularisation applied to the matrix
        total_reg_ = vec(),
    }, Numeric)
end

function Numeric:computeAnySwaps()
    -- compute which blocks of columns require swaps
    local S_ = self.S_
    local any_swaps_ = self.any_swaps_
    for i = any_swaps_.n, S_:sn() - 1 do any_swaps_[i] = vec() end
    any_swaps_.n = S_:sn()
    local nb = self.options_.nb
    for sn = 0, S_:sn() - 1 do
        local sn_size = S_:snStart(sn + 1) - S_:snStart(sn)
        local n_blocks = idiv(sn_size - 1, nb) + 1
        H.vecAssign(any_swaps_[sn], n_blocks, 0)

        local swaps = self.swaps_[sn]
        for j = 0, n_blocks - 1 do
            local jb = math_min(nb, sn_size - nb * j)
            for i = 0, jb - 1 do
                if swaps[nb * j + i] ~= i then
                    any_swaps_[sn][j] = 1
                    break
                end
            end
        end
    end
end

function Numeric:prepare()
    if not self.sn_columns_ or not self.S_ or not self.data_ or not self.options_ then
        return Hipo.kRetInvalidPointer
    end
    self.SH_ = Hipo.HybridSolveHandler.new(self.S_, self.sn_columns_, self.swaps_, self.any_swaps_, self.pivot_2x2_,
        self.data_, self.options_)
    if not self.SH_ then return Hipo.kRetGeneric end
    if self.options_.pivoting then self:computeAnySwaps() end
    return Hipo.kRetOk
end

-- the overloads with one right-hand side, at x + xo
local function solveOne(self, x, xo)
    -- Return the number of solves performed

    if not self.SH_ then return Hipo.kRetGeneric end

    -- permute rhs
    Hipo.permuteVectorInverse(x, self.S_:iperm(), xo)

    -- solve
    self.SH_:forwardSolve(x, xo)
    self.SH_:diagSolve(x, xo)
    self.SH_:backwardSolve(x, xo)

    -- unpermute solution
    Hipo.permuteVector(x, self.S_:iperm(), xo)

    return Hipo.kRetOk
end

local function forwardSolveOne(self, x, xo)
    if not self.SH_ then return Hipo.kRetGeneric end
    Hipo.permuteVectorInverse(x, self.S_:iperm(), xo)
    self.SH_:forwardSolve(x, xo)
    return Hipo.kRetOk
end
local function diagSolveOne(self, x, xo)
    if not self.SH_ then return Hipo.kRetGeneric end
    self.SH_:diagSolve(x, xo)
    return Hipo.kRetOk
end
local function backwardSolveOne(self, x, xo)
    if not self.SH_ then return Hipo.kRetGeneric end
    self.SH_:backwardSolve(x, xo)
    Hipo.permuteVector(x, self.S_:iperm(), xo)
    return Hipo.kRetOk
end

-- #define SOLVE_MULTIPLE(f)
local function solveMultiple(self, f, x, k)
    if k == nil or k == 1 then
        return f(self, x, 0)
    else
        local n = self.S_:size()
        local fail = false
        for i = 0, k - 1 do
            local status = f(self, x, i * n)
            if status ~= 0 then fail = true end
        end
        return fail and 1 or 0
    end
end

function Numeric:solve(x, k) return solveMultiple(self, solveOne, x, k) end
function Numeric:forwardSolve(x, k) return solveMultiple(self, forwardSolveOne, x, k) end
function Numeric:diagSolve(x, k) return solveMultiple(self, diagSolveOne, x, k) end
function Numeric:backwardSolve(x, k) return solveMultiple(self, backwardSolveOne, x, k) end

function Numeric:getReg(reg)
    local total_reg_ = self.total_reg_
    for i = 0, total_reg_.n - 1 do reg[i] = total_reg_[i] end
end

function Numeric:inertia(tol)
    if not self.SH_ then return end
    return self.SH_:inertia(tol)
end
