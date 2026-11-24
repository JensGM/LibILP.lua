-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HSet.cpp and HSet.h, HiGHS 1.16.0. MIT licence.
--
-- Maintains an unordered set of distinct non-negative integer entries,
-- allowing entries to be removed from the set at cost O(1)
--
-- `in` is a keyword in Lua: HSet::in(entry) is set:in_(entry).
-- There is no output: print() does nothing, and debug() only returns its verdict.
local H = LibILP.highs

local vec, vecResize, vecAssign = H.vec, H.vecResize, H.vecAssign

local min_entry = 0
local no_pointer = min_entry - 1

local HSet = {}
HSet.__index = HSet
H.HSet = HSet

function HSet.new()
    return setmetatable({
        count_ = 0, -- Number of entries
        entry_ = vec(), -- Entries
        setup_ = false,
        debug_ = false,
        allow_assert_ = true,
        output_flag_ = false,
        log_file_ = nil,
        max_entry_ = 0, -- Maximum entry to be in the set.
        pointer_ = vec(), -- Set of pointers into the set
    }, HSet)
end

-- Initialise a set. Neither limit is binding, but more
-- efficient memory-wise if known in advance
function HSet:setup(size, max_entry, output_flag, log_file, debug, allow_assert)
    if output_flag == nil then output_flag = false end
    if debug == nil then debug = false end
    if allow_assert == nil then allow_assert = true end
    self.setup_ = false
    if size <= 0 then return false end
    if max_entry < min_entry then return false end
    self.max_entry_ = max_entry
    self.debug_ = debug
    self.allow_assert_ = allow_assert
    self.output_flag_ = output_flag
    self.log_file_ = log_file
    vecResize(self.entry_, size)
    vecAssign(self.pointer_, self.max_entry_ + 1, no_pointer)
    self.count_ = 0
    self.setup_ = true
    return true
end

-- Clear the set
function HSet:clear()
    if not self.setup_ then self:setup(1, 0) end
    vecAssign(self.pointer_, self.max_entry_ + 1, no_pointer)
    self.count_ = 0
    if self.debug_ then self:debug() end
end

-- Add entry to the set
function HSet:add(entry)
    if entry < min_entry then return false end
    if not self.setup_ then self:setup(1, entry) end
    local pointer_ = self.pointer_
    if entry > self.max_entry_ then
        -- Entry exceeds what's allowable so far so can't be in the list
        vecResize(pointer_, entry + 1)
        for ix = self.max_entry_ + 1, entry - 1 do pointer_[ix] = no_pointer end
        self.max_entry_ = entry
    elseif pointer_[entry] > no_pointer then
        -- Duplicate
        if self.debug_ then self:debug() end
        return false
    end
    -- New entry
    local size = self.entry_.n
    if self.count_ == size then
        size = size + 1
        vecResize(self.entry_, size)
    end
    pointer_[entry] = self.count_
    self.entry_[self.count_] = entry
    self.count_ = self.count_ + 1
    if self.debug_ then self:debug() end
    return true
end

-- Remove entry from the set
function HSet:remove(entry)
    if not self.setup_ then
        self:setup(1, 0)
        if self.debug_ then self:debug() end
        return false
    end
    if entry < min_entry then return false end
    if entry > self.max_entry_ then return false end
    local pointer = self.pointer_[entry]
    if pointer == no_pointer then return false end
    self.pointer_[entry] = no_pointer
    if pointer < self.count_ - 1 then
        local last_entry = self.entry_[self.count_ - 1]
        self.entry_[pointer] = last_entry
        self.pointer_[last_entry] = pointer
    end
    self.count_ = self.count_ - 1
    if self.debug_ then self:debug() end
    return true
end

-- Returns whether entry is in the set
function HSet:in_(entry)
    if entry < min_entry then return false end
    if entry > self.max_entry_ then return false end
    return self.pointer_[entry] ~= no_pointer
end
HSet["in"] = HSet.in_

-- Returns the number of entries in the set
function HSet:count() return self.count_ end

-- Returns the entries in the set
function HSet:entry() return self.entry_ end

-- Debug the set
function HSet:debug()
    if not self.setup_ then return false end
    local max_entry_ok = self.max_entry_ >= min_entry
    if not max_entry_ok then return false end
    local size = self.entry_.n
    local size_count_ok = size >= self.count_
    if not size_count_ok then return false end
    -- Check pointer_ is consistent with count_ and entry_
    local count = 0
    for ix = 0, self.max_entry_ do
        local pointer = self.pointer_[ix]
        if pointer ~= no_pointer then
            local pointer_ok = pointer >= 0 and pointer < self.count_
            if not pointer_ok then return false end
            count = count + 1
            local entry = self.entry_[pointer]
            local entry_ok = entry == ix
            if not entry_ok then return false end
        end
    end
    local count_ok = count == self.count_
    if not count_ok then return false end
    return true
end

-- Print out the set and pointer entries not set to no_pointer (no output in the port)
function HSet:print() end
