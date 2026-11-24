-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsDataStack.h, HiGHS 1.16.0. MIT licence.
--
-- A stack of unstructured data. HiGHS stores the raw bytes of trivially
-- copyable values and of std::vectors; here the stack holds the values
-- themselves, one entry per push, in a vector `data`. A position is the
-- number of entries below it, which is what getCurrentDataSize() returns: as
-- in HiGHS, a position given to setPosition is only ever one that
-- getCurrentDataSize returned, so positions compare the same way byte counts
-- do.
--
--   C++                          Lua
--   stack.push(x)                stack:push(x)     x a number, a boolean, a string, or a table for a struct
--   stack.push(v)                stack:push(v)     v a vector (H.vec: a table with a number in field n)
--   stack.pop(x)                 x = stack:pop()   a single value; for a struct also stack:pop(x),
--                                                  which fills the table x and returns it
--   stack.pop(v)                 stack:pop(v)      fills the vector v (entries and n) and returns it;
--                                                  v = stack:pop() returns a new vector
--   stack.resetPosition()        stack:resetPosition()
--   stack.setPosition(p)         stack:setPosition(p)
--   stack.getCurrentDataSize()   stack:getCurrentDataSize()
--   HighsDataStack copy = stack; local copy = stack:copy()
--
-- Value semantics, as the byte copies of HiGHS have: push stores a copy (a
-- struct table is copied one level deep, keeping its metatable; a vector's
-- entries are copied, an entry that is a table one level deep), and pop
-- hands out a copy too. So the caller may change what it pushed or what it
-- popped without changing the stack, and the same entry can be popped again
-- after setPosition. Pop moves the position down and leaves the data, as in
-- HiGHS; push appends at the top whatever the position.
local H = LibILP.highs

local type, rawget, pairs, setmetatable, getmetatable, error = type, rawget, pairs, setmetatable, getmetatable, error

local HighsDataStack = {}
HighsDataStack.__index = HighsDataStack
H.HighsDataStack = HighsDataStack

-- std::vector<char> data; std::size_t position;
function HighsDataStack.new()
    return setmetatable({ data = { n = 0 }, position = 0 }, HighsDataStack)
end

local function isVector(r)
    return type(r) == "table" and type(rawget(r, "n")) == "number"
end

-- a copy of a trivially copyable value: a table for a struct one level deep
local function copyValue(r)
    if type(r) ~= "table" then return r end
    local copy = {}
    for key, value in pairs(r) do copy[key] = value end
    return setmetatable(copy, getmetatable(r))
end

-- the entries of vector r copied into vector target, whose length becomes r.n
local function copyVectorInto(target, r)
    local numData = r.n
    for k = 0, numData - 1 do target[k] = copyValue(r[k]) end
    target.n = numData
    return target
end

function HighsDataStack:resetPosition() self.position = self.data.n end

-- push(const T& r) and push(const std::vector<T>& r)
function HighsDataStack:push(r)
    local data = self.data
    local stored
    if isVector(r) then
        stored = copyVectorInto({}, r)
    else
        stored = copyValue(r)
    end
    data[data.n] = stored
    data.n = data.n + 1
end

-- pop(T& r) and pop(std::vector<T>& r): returns the value; given a table r,
-- fills it (a vector: if numData == 0, r.clear(); else r.resize(numData) and
-- the entries) and returns r
function HighsDataStack:pop(r)
    self.position = self.position - 1
    local stored = self.data[self.position]
    if isVector(stored) then
        if r == nil then return copyVectorInto({}, stored) end
        if not isVector(r) then error("HighsDataStack:pop: a vector was pushed here, not a single value", 2) end
        return copyVectorInto(r, stored)
    end
    if type(r) == "table" and type(stored) == "table" then
        if isVector(r) then error("HighsDataStack:pop: a single value was pushed here, not a vector", 2) end
        for key, value in pairs(stored) do r[key] = value end
        return r
    end
    return copyValue(stored)
end

function HighsDataStack:setPosition(position_) self.position = position_ end

function HighsDataStack:getCurrentDataSize() return self.data.n end

-- the copy constructor and copy assignment: the stored values are never
-- changed in place, so the copy shares them and has its own data vector and
-- position
function HighsDataStack:copy()
    local data = self.data
    local copy = { n = data.n }
    for k = 0, data.n - 1 do copy[k] = data[k] end
    return setmetatable({ data = copy, position = self.position }, HighsDataStack)
end
