-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsMemoryAllocation.h, HiGHS 1.16.0. MIT licence.
--
-- okResize, okReserve and okAssign: a vector operation that reports, instead
-- of throwing, when the memory cannot be had. Lua raises its own error when
-- memory runs out (it cannot be caught without pcall, which solver code does
-- not use), so these always succeed and return true. reserve has no
-- counterpart for a Lua table: okReserve only returns true. As in C++, value
-- defaults to T{}: give it for anything but numbers (0).
local H = LibILP.highs

local vecResize, vecAssign = H.vecResize, H.vecAssign

-- bool okResize(std::vector<T>& use_vector, HighsInt dimension, T value = T{})
function H.okResize(use_vector, dimension, value)
    vecResize(use_vector, dimension, value)
    return true
end

-- bool okReserve(std::vector<T>& use_vector, HighsInt dimension)
-- bool okReserve(std::unordered_map<T, T2>& use_map, HighsInt dimension)
function H.okReserve(use_vector, dimension)
    return true
end

-- bool okAssign(std::vector<T>& use_vector, HighsInt dimension, T value = T{})
function H.okAssign(use_vector, dimension, value)
    vecAssign(use_vector, dimension, value)
    return true
end
