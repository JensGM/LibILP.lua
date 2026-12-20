-- Ported from check/Avgas.h and Avgas.cpp, HiGHS 1.16.0. MIT licence.
-- Utilities for tests with AVGAS. A helper module, loaded by the tests with
--
--   local Avgas = dofile("tests/ported/Avgas.lua")
--   local avgas = Avgas.new()
--   local avgas_num_col, avgas_num_row = Avgas.avgas_num_col, Avgas.avgas_num_row
--
-- Reference parameters of the original:
--   * a vector is passed in and changed in place;
--   * a number that is only written (lower, upper, cost) is returned;
--   * a number that is read and written (num_row, num_row_nz, num_col,
--     num_col_nz) is passed in and its new value returned:
--       num_row, num_row_nz = avgas:addRow(row, num_row, num_row_nz, rowLower, rowUpper, ARstart, ARindex, ARvalue)
--       local lower, upper = avgas:getRow(row, index, value)
--       num_col, num_col_nz = avgas:addCol(col, num_col, num_col_nz, colCost, colLower, colUpper, Astart, Aindex, Avalue)
--       local cost, lower, upper = avgas:getCol(col, index, value)
local H = dofile("tests/load.lua")()

local dev_run = false

local Avgas = {}
Avgas.__index = Avgas

Avgas.avgas_num_col = 8
Avgas.avgas_num_row = 10

function Avgas.new() return setmetatable({}, Avgas) end

function Avgas:addRow(row, num_row, num_row_nz, rowLower, rowUpper, ARstart, ARindex, ARvalue)
    local index = H.vec()
    local value = H.vec()
    local lower, upper = self:getRow(row, index, value)
    H.vecPush(rowLower, lower)
    H.vecPush(rowUpper, upper)
    local num_nz = index.n
    H.vecPush(ARstart, num_row_nz)
    assert(ARstart.n == num_row + 1)
    for iEl = 0, num_nz - 1 do
        H.vecPush(ARvalue, value[iEl])
        H.vecPush(ARindex, index[iEl])
    end
    num_row = num_row + 1
    num_row_nz = num_row_nz + num_nz
    return num_row, num_row_nz
end

function Avgas:getRow(row, index, value)
    local lower, upper
    H.vecClear(index)
    H.vecClear(value)
    upper = H.kHighsInf
    if row == 0 then
        lower = -1
        H.vecPush(index, 0)
        H.vecPush(value, -1)
        H.vecPush(index, 1)
        H.vecPush(value, -1)
    elseif row == 1 then
        lower = -1
        H.vecPush(index, 2)
        H.vecPush(value, -1)
        H.vecPush(index, 3)
        H.vecPush(value, -1)
    elseif row == 2 then
        lower = -1
        H.vecPush(index, 4)
        H.vecPush(value, -1)
        H.vecPush(index, 5)
        H.vecPush(value, -1)
    elseif row == 3 then
        lower = -1
        H.vecPush(index, 6)
        H.vecPush(value, -1)
        H.vecPush(index, 7)
        H.vecPush(value, -1)
    elseif row == 4 then
        lower = -2
        H.vecPush(index, 0)
        H.vecPush(value, -1)
        H.vecPush(index, 2)
        H.vecPush(value, -1)
        H.vecPush(index, 4)
        H.vecPush(value, -1)
        H.vecPush(index, 6)
        H.vecPush(value, -1)
    elseif row == 5 then
        lower = -2
        H.vecPush(index, 1)
        H.vecPush(value, -1)
        H.vecPush(index, 3)
        H.vecPush(value, -1)
        H.vecPush(index, 5)
        H.vecPush(value, -1)
        H.vecPush(index, 7)
        H.vecPush(value, -1)
    elseif row == 6 then
        lower = 0
        H.vecPush(index, 0)
        H.vecPush(value, 2)
        H.vecPush(index, 2)
        H.vecPush(value, 1)
        H.vecPush(index, 6)
        H.vecPush(value, -1)
    elseif row == 7 then
        lower = 0
        H.vecPush(index, 0)
        H.vecPush(value, 5)
        H.vecPush(index, 2)
        H.vecPush(value, 3)
        H.vecPush(index, 4)
        H.vecPush(value, -3)
        H.vecPush(index, 6)
        H.vecPush(value, -1)
    elseif row == 8 then
        lower = 0
        H.vecPush(index, 1)
        H.vecPush(value, 1)
        H.vecPush(index, 3)
        H.vecPush(value, -1)
        H.vecPush(index, 5)
        H.vecPush(value, -3)
        H.vecPush(index, 7)
        H.vecPush(value, -5)
    elseif row == 9 then
        lower = 0
        H.vecPush(index, 1)
        H.vecPush(value, 1)
        H.vecPush(index, 5)
        H.vecPush(value, -3)
        H.vecPush(index, 7)
        H.vecPush(value, -2)
    else
        -- if (dev_run) printf: dropped
    end
    return lower, upper
end

function Avgas:addCol(col, num_col, num_col_nz, colCost, colLower, colUpper, Astart, Aindex, Avalue)
    local index = H.vec()
    local value = H.vec()
    local cost, lower, upper = self:getCol(col, index, value)
    H.vecPush(colCost, cost)
    H.vecPush(colLower, lower)
    H.vecPush(colUpper, upper)
    local num_nz = index.n
    H.vecPush(Astart, num_col_nz)
    assert(Astart.n == num_col + 1)
    for iEl = 0, num_nz - 1 do
        H.vecPush(Avalue, value[iEl])
        H.vecPush(Aindex, index[iEl])
    end
    num_col = num_col + 1
    num_col_nz = num_col_nz + num_nz
    return num_col, num_col_nz
end

function Avgas:getCol(col, index, value)
    local cost, lower, upper
    H.vecClear(index)
    H.vecClear(value)
    lower = 0
    upper = 1
    if col == 0 then
        cost = 0
        H.vecPush(index, 0)
        H.vecPush(value, -1)
        H.vecPush(index, 4)
        H.vecPush(value, -1)
        H.vecPush(index, 6)
        H.vecPush(value, 2)
        H.vecPush(index, 7)
        H.vecPush(value, 5)
    elseif col == 1 then
        cost = -2
        H.vecPush(index, 0)
        H.vecPush(value, -1)
        H.vecPush(index, 5)
        H.vecPush(value, -1)
        H.vecPush(index, 8)
        H.vecPush(value, 1)
        H.vecPush(index, 9)
        H.vecPush(value, 1)
    elseif col == 2 then
        cost = -1
        H.vecPush(index, 1)
        H.vecPush(value, -1)
        H.vecPush(index, 4)
        H.vecPush(value, -1)
        H.vecPush(index, 6)
        H.vecPush(value, 1)
        H.vecPush(index, 7)
        H.vecPush(value, 3)
    elseif col == 3 then
        cost = -3
        H.vecPush(index, 1)
        H.vecPush(value, -1)
        H.vecPush(index, 5)
        H.vecPush(value, -1)
        H.vecPush(index, 8)
        H.vecPush(value, -1)
    elseif col == 4 then
        cost = -2
        H.vecPush(index, 2)
        H.vecPush(value, -1)
        H.vecPush(index, 4)
        H.vecPush(value, -1)
        H.vecPush(index, 7)
        H.vecPush(value, -3)
    elseif col == 5 then
        cost = -4
        H.vecPush(index, 2)
        H.vecPush(value, -1)
        H.vecPush(index, 5)
        H.vecPush(value, -1)
        H.vecPush(index, 8)
        H.vecPush(value, -3)
        H.vecPush(index, 9)
        H.vecPush(value, -3)
    elseif col == 6 then
        cost = -3
        H.vecPush(index, 3)
        H.vecPush(value, -1)
        H.vecPush(index, 4)
        H.vecPush(value, -1)
        H.vecPush(index, 6)
        H.vecPush(value, -1)
        H.vecPush(index, 7)
        H.vecPush(value, -1)
    elseif col == 7 then
        cost = -5
        H.vecPush(index, 3)
        H.vecPush(value, -1)
        H.vecPush(index, 5)
        H.vecPush(value, -1)
        H.vecPush(index, 8)
        H.vecPush(value, -5)
        H.vecPush(index, 9)
        H.vecPush(value, -2)
    else
        -- if (dev_run) printf: dropped
    end
    return cost, lower, upper
end

return Avgas
