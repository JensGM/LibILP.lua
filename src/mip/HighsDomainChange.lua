-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/mip/HighsDomainChange.h, HiGHS 1.16.0. MIT licence.
--
-- HighsDomainChange is a value type in C++: it is copied wherever it is
-- assigned or stored. Here it is a table; the ported code copies it
-- (x:copy()) where the C++ stores a copy that is changed afterwards, and
-- otherwise never changes a domain change it did not make.
local H = LibILP.highs

local setmetatable = setmetatable

-- enum class HighsBoundType { kLower, kUpper };
H.HighsBoundType = { kLower = 0, kUpper = 1 }

local kLower = 0

--------------------------------------------------------------------------
-- struct HighsDomainChange { double boundval; HighsInt column; HighsBoundType boundtype; }
--------------------------------------------------------------------------
local HighsDomainChange = {}
HighsDomainChange.__index = HighsDomainChange
H.HighsDomainChange = HighsDomainChange

-- HighsDomainChange{boundval, column, boundtype} (aggregate initialisation);
-- with no arguments the fields are 0.0, 0 and kLower (uninitialised in C++)
function HighsDomainChange.new(boundval, column, boundtype)
    return setmetatable({ boundval = boundval or 0.0, column = column or 0, boundtype = boundtype or kLower },
        HighsDomainChange)
end

local new = HighsDomainChange.new

function HighsDomainChange:copy() return new(self.boundval, self.column, self.boundtype) end

function HighsDomainChange:assign(other)
    self.boundval = other.boundval
    self.column = other.column
    self.boundtype = other.boundtype
    return self
end

-- bool operator<(const HighsDomainChange& other) const
function HighsDomainChange.lt(self, other)
    if self.column < other.column then return true end
    if other.column < self.column then return false end
    if self.boundtype < other.boundtype then return true end
    if other.boundtype < self.boundtype then return false end
    if self.boundval < other.boundval then return true end
    return false
end

-- bool operator==(const HighsDomainChange& other) const
function HighsDomainChange.equal(self, other)
    return self.boundtype == other.boundtype and self.column == other.column and self.boundval == other.boundval
end

-- bool operator!=(const HighsDomainChange& other) const
function HighsDomainChange.ne(self, other)
    return self.boundtype ~= other.boundtype or self.column ~= other.column or self.boundval ~= other.boundval
end

HighsDomainChange.__lt = HighsDomainChange.lt
HighsDomainChange.__eq = HighsDomainChange.equal

--------------------------------------------------------------------------
-- struct HighsSubstitution { HighsInt substcol; HighsInt staycol; double scale; double offset; }
--------------------------------------------------------------------------
local HighsSubstitution = {}
HighsSubstitution.__index = HighsSubstitution
H.HighsSubstitution = HighsSubstitution

function HighsSubstitution.new(substcol, staycol, scale, offset)
    return setmetatable({ substcol = substcol or 0, staycol = staycol or 0, scale = scale or 0.0, offset = offset or 0.0 },
        HighsSubstitution)
end

function HighsSubstitution:copy() return HighsSubstitution.new(self.substcol, self.staycol, self.scale, self.offset) end
