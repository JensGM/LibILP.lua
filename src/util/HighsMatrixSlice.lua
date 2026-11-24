-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsMatrixSlice.h, HiGHS 1.16.0. MIT licence.
--
-- A uniform interface to iterate rows and columns in different underlying
-- matrix storage formats. Every slice is walked one way, in place of C++'s
-- range-for over HighsSliceNonzero and of begin()/end() loops:
--
--   for index, value, pos in slice:iter() do ... end
--
-- index is nz.index(), value is nz.value(), pos is iterator.position() for
-- the slices whose iterator has it (the triplet list, tree and position
-- slices: the node in the triplet storage), nil for the others. The entries
-- come in exactly the order the C++ iterator visits them: compressed and
-- indexed in storage order, the list by its links, the pre-order tree as
-- node, left subtree, right subtree, the in-order tree as left subtree, node,
-- right subtree, the position slice in the order of its positions.
--
-- As in C++, iter() is begin(): the head, the root or the descent to the
-- leftmost node is read when the loop starts, and a link is read when the
-- walk advances, after the body for the entry before it. index and value are
-- read when the entry is reached (C++ reads them through the pointer when
-- the body asks; they differ only if the body changes them first).
--
-- Constructors take the C++ constructor's arguments, a vector for each
-- pointer: H.HighsTripletListSlice.new(Arow, Avalue, Anext, colhead[col]),
-- H.HighsTripletTreeSlicePreOrder.new(Acol, Avalue, ARleft, ARright, rowroot[row]),
-- H.HighsTripletTreeSliceInOrder.new(...same...),
-- H.HighsTripletPositionSlice.new(Acol, Avalue, rowpositions, rowpositions.n),
-- H.HighsEmptySlice.new(). For the two slices whose pointers may point into
-- the middle of a vector there is an optional last argument, the offset:
-- H.HighsCompressedSlice.new(index, value, len [, start]) is
-- HighsCompressedSlice(index + start, value + start, len), and
-- H.HighsIndexedSlice.new(index, denseValues, len [, start]) is
-- HighsIndexedSlice(index + start, denseValues, len).
-- HighsMatrixSlice<T>(...) is H.HighsMatrixSlice.new(H.T, ...) (PORTING.md:
-- the template parameter first). HighsSliceNonzero, what the C++ iterator
-- points at, is the index, value pair of iter() and has no class here.
local H = LibILP.highs

local setmetatable = setmetatable

local function class(name)
    local c = {}
    c.__index = c
    H[name] = c
    return c
end

-- template <typename StorageFormat> class HighsMatrixSlice
local HighsMatrixSlice = {}
H.HighsMatrixSlice = HighsMatrixSlice
function HighsMatrixSlice.new(StorageFormat, ...) return StorageFormat.new(...) end

local function done() return nil end

--------------------------------------------------------------------------
-- HighsMatrixSlice<HighsEmptySlice>: begin() == end() == nullptr
--------------------------------------------------------------------------
local HighsEmptySlice = class("HighsEmptySlice")

function HighsEmptySlice.new() return setmetatable({}, HighsEmptySlice) end

function HighsEmptySlice:iter() return done end

--------------------------------------------------------------------------
-- HighsMatrixSlice<HighsCompressedSlice>
--------------------------------------------------------------------------
local HighsCompressedSlice = class("HighsCompressedSlice")

function HighsCompressedSlice.new(index_, value_, len_, start)
    return setmetatable({ index = index_, value = value_, len = len_, start = start or 0 }, HighsCompressedSlice)
end

-- begin() is iterator{index, value}, end() iterator{index + len, nullptr};
-- ++ advances both pointers
function HighsCompressedSlice:iter()
    local index, value = self.index, self.value
    local k = self.start - 1
    local last = self.start + self.len
    return function()
        k = k + 1
        if k >= last then return nil end
        return index[k], value[k]
    end
end

--------------------------------------------------------------------------
-- HighsMatrixSlice<HighsIndexedSlice>
--------------------------------------------------------------------------
local HighsIndexedSlice = class("HighsIndexedSlice")

function HighsIndexedSlice.new(index, denseValues, len, start)
    return setmetatable({ index = index, denseValues = denseValues, len = len, start = start or 0 }, HighsIndexedSlice)
end

-- operator* sets value_ = &denseValues[*index_]
function HighsIndexedSlice:iter()
    local index, denseValues = self.index, self.denseValues
    local k = self.start - 1
    local last = self.start + self.len
    return function()
        k = k + 1
        if k >= last then return nil end
        local i = index[k]
        return i, denseValues[i]
    end
end

--------------------------------------------------------------------------
-- HighsMatrixSlice<HighsTripletListSlice>
--------------------------------------------------------------------------
local HighsTripletListSlice = class("HighsTripletListSlice")

function HighsTripletListSlice.new(nodeIndex, nodeValue, nodeNext, head)
    return setmetatable({ nodeIndex = nodeIndex, nodeValue = nodeValue, nodeNext = nodeNext, head = head },
        HighsTripletListSlice)
end

-- begin() starts at head, end() is iterator{-1}; ++ is currentNode = nodeNext[currentNode]
function HighsTripletListSlice:iter()
    local nodeIndex, nodeValue, nodeNext = self.nodeIndex, self.nodeValue, self.nodeNext
    local currentNode = self.head
    local started = false
    return function()
        if currentNode == -1 then return nil end
        if started then
            currentNode = nodeNext[currentNode]
            if currentNode == -1 then return nil end
        else
            started = true
        end
        return nodeIndex[currentNode], nodeValue[currentNode], currentNode
    end
end

--------------------------------------------------------------------------
-- HighsMatrixSlice<HighsTripletTreeSlicePreOrder>
--------------------------------------------------------------------------
local HighsTripletTreeSlicePreOrder = class("HighsTripletTreeSlicePreOrder")

function HighsTripletTreeSlicePreOrder.new(nodeIndex, nodeValue, nodeLeft, nodeRight, root)
    return setmetatable({ nodeIndex = nodeIndex, nodeValue = nodeValue, nodeLeft = nodeLeft, nodeRight = nodeRight,
        root = root }, HighsTripletTreeSlicePreOrder)
end

function HighsTripletTreeSlicePreOrder:iter()
    -- avoid allocation if there are no elements
    if self.root == -1 then return done end
    local nodeIndex, nodeValue, nodeLeft, nodeRight = self.nodeIndex, self.nodeValue, self.nodeLeft, self.nodeRight
    local currentNode = self.root
    -- std::vector<HighsInt> stack; stack.push_back(-1);
    local stack = { [0] = -1 }
    local top = 0
    local started = false
    return function()
        if currentNode == -1 then return nil end
        if started then
            -- operator++
            if nodeLeft[currentNode] ~= -1 then
                if nodeRight[currentNode] ~= -1 then
                    top = top + 1
                    stack[top] = nodeRight[currentNode]
                end
                currentNode = nodeLeft[currentNode]
            elseif nodeRight[currentNode] ~= -1 then
                currentNode = nodeRight[currentNode]
            else
                currentNode = stack[top]
                top = top - 1
            end
            if currentNode == -1 then return nil end
        else
            started = true
        end
        return nodeIndex[currentNode], nodeValue[currentNode], currentNode
    end
end

--------------------------------------------------------------------------
-- HighsMatrixSlice<HighsTripletTreeSliceInOrder>
--------------------------------------------------------------------------
local HighsTripletTreeSliceInOrder = class("HighsTripletTreeSliceInOrder")

function HighsTripletTreeSliceInOrder.new(nodeIndex, nodeValue, nodeLeft, nodeRight, root)
    return setmetatable({ nodeIndex = nodeIndex, nodeValue = nodeValue, nodeLeft = nodeLeft, nodeRight = nodeRight,
        root = root }, HighsTripletTreeSliceInOrder)
end

function HighsTripletTreeSliceInOrder:iter()
    -- avoid allocation if there are no elements
    if self.root == -1 then return done end
    local nodeIndex, nodeValue, nodeLeft, nodeRight = self.nodeIndex, self.nodeValue, self.nodeLeft, self.nodeRight
    local currentNode = self.root
    local stack = { [0] = -1 }
    local top = 0
    -- the iterator's constructor descends to the leftmost node
    while nodeLeft[currentNode] ~= -1 do
        top = top + 1
        stack[top] = currentNode
        currentNode = nodeLeft[currentNode]
    end
    local started = false
    return function()
        if currentNode == -1 then return nil end
        if started then
            -- operator++
            if nodeRight[currentNode] ~= -1 then
                currentNode = nodeRight[currentNode]
                while nodeLeft[currentNode] ~= -1 do
                    top = top + 1
                    stack[top] = currentNode
                    currentNode = nodeLeft[currentNode]
                end
            else
                currentNode = stack[top]
                top = top - 1
            end
            if currentNode == -1 then return nil end
        else
            started = true
        end
        return nodeIndex[currentNode], nodeValue[currentNode], currentNode
    end
end

--------------------------------------------------------------------------
-- HighsMatrixSlice<HighsTripletPositionSlice>
--------------------------------------------------------------------------
local HighsTripletPositionSlice = class("HighsTripletPositionSlice")

function HighsTripletPositionSlice.new(nodeIndex, nodeValue, nodePositions, len)
    return setmetatable({ nodeIndex = nodeIndex, nodeValue = nodeValue, nodePositions = nodePositions, len = len },
        HighsTripletPositionSlice)
end

-- begin() points at nodePositions, end() at nodePositions + len; operator*
-- moves to node *node, which position() then returns
function HighsTripletPositionSlice:iter()
    local nodeIndex, nodeValue, nodePositions = self.nodeIndex, self.nodeValue, self.nodePositions
    local k = -1
    local last = self.len
    return function()
        k = k + 1
        if k >= last then return nil end
        local currentNode = nodePositions[k]
        return nodeIndex[currentNode], nodeValue[currentNode], currentNode
    end
end
