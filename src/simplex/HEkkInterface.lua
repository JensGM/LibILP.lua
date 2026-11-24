-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/simplex/HEkkInterface.cpp, HiGHS 1.16.0. MIT licence.
--
-- The methods of HEkk (simplex/HEkk.lua) for changes to its LP. appendColsToLpVectors and
-- appendRowsToLpVectors are functions of lp_data/HighsLpUtils, read from H when they are called.
local H = LibILP.highs

local HEkk = H.HEkk

function HEkk:appendColsToVectors(num_new_col, colCost, colLower, colUpper)
    local appendColsToLpVectors = H.appendColsToLpVectors
    if not appendColsToLpVectors then H.notPorted("appendColsToLpVectors (lp_data/HighsLpUtils)") end
    appendColsToLpVectors(self.lp_, num_new_col, colCost, colLower, colUpper)
end

function HEkk:appendRowsToVectors(num_new_row, rowLower, rowUpper)
    local appendRowsToLpVectors = H.appendRowsToLpVectors
    if not appendRowsToLpVectors then H.notPorted("appendRowsToLpVectors (lp_data/HighsLpUtils)") end
    appendRowsToLpVectors(self.lp_, num_new_row, rowLower, rowUpper)
end
