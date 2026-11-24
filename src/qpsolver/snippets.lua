-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/snippets.hpp, HiGHS 1.16.0. MIT licence.
--
-- Templates over the type of the elements of a vector; the vectors are those
-- of src/util/HighsVec.lua.
local H = LibILP.highs

function H.contains(vec, element)
    for i = 0, vec.n - 1 do
        if vec[i] == element then return true end
    end
    return false
end

-- std::remove followed by erase: every element equal to element goes, the
-- others keep their order.
function H.remove(vec, element)
    local kept = 0
    for i = 0, vec.n - 1 do
        if vec[i] ~= element then
            vec[kept] = vec[i]
            kept = kept + 1
        end
    end
    for i = kept, vec.n - 1 do vec[i] = nil end
    vec.n = kept
    -- As in HiGHS: erase returns end(), so this is always false
    return false
end

function H.indexof(vec, element)
    for i = 0, vec.n - 1 do
        if vec[i] == element then return i end
    end
    return -1
end
