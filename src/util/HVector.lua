-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HVector.h, HVectorBase.h and HVectorBase.cpp, HiGHS 1.16.0. MIT licence.
--
-- HVector is HVectorBase<double>: a vector held as a full-length array of values together with
-- the list of the indices of its (possible) nonzeros.
--
--   local v = H.HVector.new()
--   v:setup(num_row)
--
-- Fields, as in HiGHS: size, count (the number of indices; negative when the indices are not
-- known), index, array, synthetic_tick, cwork, iwork, next (nil where C++ has a null pointer),
-- packFlag, packCount, packIndex, packValue. index, array, cwork, iwork, packIndex and packValue
-- are vectors of src/util/HighsVec.lua (zero-based, length in the field n).
--
-- The original is a template over the type of the values. HiGHS instantiates it for double
-- (HVector) and for HighsCDouble (HVectorQuad), but nothing in HiGHS 1.16.0 makes an HVectorQuad,
-- so only the double instance is ported: copy() and saxpy() take double vectors and multipliers.
local H = LibILP.highs

local vec, vecResize, vecAssign, vecEqual = H.vec, H.vecResize, H.vecAssign, H.vecEqual

-- lp_data/HConst.h (the fallbacks are HiGHS's values, for when that file is not loaded yet)
local kHighsTiny = H.kHighsTiny or 1e-14
local kHighsZero = H.kHighsZero or 1e-50
-- Hand-tuned (tests/bench/tuning-factor.md): abs(x) < kHighsTiny is written
-- x < kHighsTiny and x > kMinusHighsTiny, and abs(x) >= kHighsTiny is written
-- x >= kHighsTiny or x <= kMinusHighsTiny: the same answer for every x (for a NaN both are
-- false under IEEE comparisons and both true in the game's), without the call of math.abs.
local kMinusHighsTiny = -kHighsTiny

local HVector = {}
HVector.__index = HVector
H.HVector = HVector
H.HVectorBase = HVector

function HVector.new()
    return setmetatable({
        size = 0, -- Dimension of the vector
        count = 0, -- Number of nonzeros
        index = vec(), -- Packed indices of nonzeros
        array = vec(), -- Full-length array of values
        synthetic_tick = 0, -- Synthetic clock for operations with this vector
        -- For update
        cwork = vec(), -- Working buffer for UPDATE
        iwork = vec(), -- integer working buffer for UPDATE
        next = nil, -- Allows vectors to be linked for PAMI
        packFlag = false, -- Flag to indicate whether to pack or not
        packCount = 0, -- Number of nonzeros packed
        packIndex = vec(), -- Packed indices
        packValue = vec(), -- Packed values
    }, HVector)
end

-- Initialise an HVector instance
function HVector:setup(size_)
    H.tick() -- (the port's yield point)
    self.size = size_
    self.count = 0
    vecResize(self.index, size_)
    vecAssign(self.array, size_, 0)
    vecAssign(self.cwork, size_ + 6400, false) -- MAX invert
    vecAssign(self.iwork, size_ * 4, 0)

    self.packCount = 0
    vecResize(self.packIndex, size_)
    vecResize(self.packValue, size_)

    -- Initialise three values that are initialised in clear(), but
    -- weren't originally initialised in setup(). Probably doesn't
    -- matter, since clear() is usually called before a vector is
    -- (re-)used.
    self.packFlag = false
    self.synthetic_tick = 0
    self.next = nil
end

-- Clear an HVector instance
function HVector:clear()
    -- Standard HVector to clear
    local count, size = self.count, self.size
    local dense_clear = count < 0 or count > size * 0.3
    if dense_clear then
        -- Treat the array as full if there are no indices or too many
        -- indices
        vecAssign(self.array, size, 0)
    else
        -- Zero according to the indices of (possible) nonzeros
        local array, index = self.array, self.index
        for i = 0, count - 1 do
            array[index[i]] = 0
        end
    end
    self:clearScalars()
end

-- Clear scalars in an HVector instance
function HVector:clearScalars()
    -- Reset the flag to indicate when to pack
    self.packFlag = false
    -- Zero the number of stored indices
    self.count = 0
    -- Zero the synthetic clock for operations with this vector
    self.synthetic_tick = 0
    -- Initialise the next value
    self.next = nil
end

-- Zero values in Vector.array that do not exceed kHighsTiny in
-- magnitude, maintaining index if it is well defined
function HVector:tight()
    local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loops)
    local totalCount = 0
    local array = self.array
    local count = self.count
    if count < 0 then
        for i = 0, array.n - 1 do
            local value = array[i]
            if value < kHighsTiny and value > kMinusHighsTiny then array[i] = 0 end
        end
    else
        local index = self.index
        for i = 0, count - 1 do
            local my_index = index[i]
            local value = array[my_index]
            if value >= kHighsTiny or value <= kMinusHighsTiny then
                index[totalCount] = my_index
                totalCount = totalCount + 1
            else
                array[my_index] = 0
            end
        end
        self.count = totalCount
    end
end

-- Packing (if packFlag set): Pack values/indices in Vector.array
-- into packValue/Index
function HVector:pack()
    if not self.packFlag then return end
    self.packFlag = false
    local packCount = 0
    local index, array = self.index, self.array
    local packIndex, packValue = self.packIndex, self.packValue
    for i = 0, self.count - 1 do
        local ipack = index[i]
        packIndex[packCount] = ipack
        packValue[packCount] = array[ipack]
        packCount = packCount + 1
    end
    self.packCount = packCount
end

-- Possibly determine the indices from scratch by passing through
-- the array
function HVector:reIndex()
    local size = self.size
    -- Don't do it if there are relatively few nonzeros
    if self.count >= 0 and self.count <= size * 0.1 then return end
    local count = 0
    local index, array = self.index, self.array
    for i = 0, size - 1 do
        if array[i] ~= 0 then
            index[count] = i
            count = count + 1
        end
    end
    self.count = count
end

-- Copy from another HVector structure to this instance
function HVector:copy(from)
    self:clear()
    self.synthetic_tick = from.synthetic_tick
    local fromCount = from.count
    self.count = fromCount
    local fromIndex = from.index
    local fromArray = from.array
    local index, array = self.index, self.array
    for i = 0, fromCount - 1 do
        local iFrom = fromIndex[i]
        local xFrom = fromArray[iFrom]
        index[i] = iFrom
        array[iFrom] = xFrom
    end
end

-- Compute the squared 2-norm of the vector
function HVector:norm2()
    local workCount = self.count
    local workIndex = self.index
    local workArray = self.array

    local result = 0
    for i = 0, workCount - 1 do
        local value = workArray[workIndex[i]]
        result = result + value * value
    end
    return result
end

-- Add a multiple pivotX of *pivot into this vector, maintaining
-- indices of nonzeros but not tracking cancellation.
function HVector:saxpy(pivotX, pivot)
    local workCount = self.count
    local workIndex = self.index
    local workArray = self.array

    local pivotCount = pivot.count
    local pivotIndex = pivot.index
    local pivotArray = pivot.array
    local kHighsTiny, kMinusHighsTiny = kHighsTiny, kMinusHighsTiny -- (hand-tuned: locals in the loop)

    for k = 0, pivotCount - 1 do
        local iRow = pivotIndex[k]
        local x0 = workArray[iRow]
        local x1 = x0 + pivotX * pivotArray[iRow]
        if x0 == 0 then
            workIndex[workCount] = iRow
            workCount = workCount + 1
        end
        workArray[iRow] = (x1 < kHighsTiny and x1 > kMinusHighsTiny) and kHighsZero or x1
    end
    self.count = workCount
end

function HVector:isEqual(v0)
    if self.size ~= v0.size then return false end
    if self.count ~= v0.count then return false end
    if not vecEqual(self.index, v0.index) then return false end
    if not vecEqual(self.array, v0.array) then return false end
    if self.synthetic_tick ~= v0.synthetic_tick then return false end
    return true
end
