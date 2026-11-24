-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/FactorHighsOptions.h, HiGHS 1.16.0. MIT licence.
local H = LibILP.highs
local Hipo = H.Hipo

local FHoptions = {}
FHoptions.__index = FHoptions
Hipo.FHoptions = FHoptions

function FHoptions.new()
    return setmetatable({
        reg_p = 0.0,
        reg_d = 0.0,
        nb = Hipo.kBlockSize,
        pivoting = true,
        one_indexing = false,
        parallel_tree = false,
        parallel_node = false,
        parallel_forward = false,
        parallel_backward = false,
        parallel_diag = false,
    }, FHoptions)
end

function FHoptions:copy()
    local other = FHoptions.new()
    for key, value in pairs(self) do other[key] = value end
    return other
end
