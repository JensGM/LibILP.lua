-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsMatrixPic.cpp and HighsMatrixPic.h, HiGHS 1.16.0. MIT licence.
--
-- Images of the sparsity pattern of a matrix as a .pbm file: free functions,
-- fields of H. The file is written through H.writeFile(path, text) (the
-- std::ofstream of HiGHS); where there is no H.writeFile (in the game),
-- writeRmatrixPicToFile returns kError. As in HiGHS, a file that cannot be
-- written is not noticed.
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsLogType = H.HighsLogType
local vec, vecAssign, vecResize = H.vec, H.vecAssign, H.vecResize
local math_floor, math_max, math_min = math.floor, math.max, math.min
local table_concat = table.concat

function H.writeLpMatrixPicToFile(options, fileprefix, lp)
    return H.writeMatrixPicToFile(options, fileprefix, lp.num_row_, lp.num_col_,
        lp.a_matrix_.start_, lp.a_matrix_.index_)
end

function H.writeHessianPicToFile(options, fileprefix, hessian)
    return H.writeMatrixPicToFile(options, fileprefix, hessian.dim_, hessian.dim_,
        hessian.start_, hessian.index_)
end

function H.writeMatrixPicToFile(options, fileprefix, numRow, numCol, Astart, Aindex)
    if numRow == 0 or numCol == 0 then
        H.highsLogUser(options.log_options, HighsLogType.kError,
            "Cannot generate image of matrix with a zero dimension\n")
        return HighsStatus.kError
    end
    -- assert(numRow > 0); assert(numCol > 0)
    local ARlength = vec()
    local ARstart = vec()
    local ARindex = vec()
    local numNz = Astart[numCol]
    vecAssign(ARlength, numRow, 0)
    vecResize(ARstart, numRow + 1)
    vecResize(ARindex, numNz)
    for iEl = 0, numNz - 1 do ARlength[Aindex[iEl]] = ARlength[Aindex[iEl]] + 1 end
    ARstart[0] = 0
    for iRow = 0, numRow - 1 do ARstart[iRow + 1] = ARstart[iRow] + ARlength[iRow] end
    for iCol = 0, numCol - 1 do
        for iEl = Astart[iCol], Astart[iCol + 1] - 1 do
            local iRow = Aindex[iEl]
            ARindex[ARstart[iRow]] = iCol
            ARstart[iRow] = ARstart[iRow] + 1
        end
    end
    ARstart[0] = 0
    for iRow = 0, numRow - 1 do ARstart[iRow + 1] = ARstart[iRow] + ARlength[iRow] end
    return H.writeRmatrixPicToFile(options, fileprefix, numRow, numCol, ARstart, ARindex)
end

function H.writeRmatrixPicToFile(options, fileprefix, numRow, numCol, ARstart, ARindex)
    if fileprefix == "" then return HighsStatus.kError end
    local filename = fileprefix .. ".pbm"
    -- (std::ofstream f; f.open(filename, std::ios::out): the text is
    -- collected in f and written at the end)
    if H.writeFile == nil then return HighsStatus.kError end
    local f = {}
    local function put(s) f[#f + 1] = s end
    local border_width = 1
    local max_num_pixel_wide = 1600
    local max_num_pixel_deep = 900
    local max_num_matrix_pixel_wide = max_num_pixel_wide - 2 * border_width
    local max_num_matrix_pixel_deep = max_num_pixel_deep - 2 * border_width
    local num_col_per_pixel = 1
    local num_row_per_pixel = 1
    if numCol > max_num_matrix_pixel_wide then
        num_col_per_pixel = math_floor(numCol / max_num_matrix_pixel_wide)
        if num_col_per_pixel * max_num_matrix_pixel_wide < numCol then
            num_col_per_pixel = num_col_per_pixel + 1
        end
    end
    if numRow > max_num_matrix_pixel_deep then
        num_row_per_pixel = math_floor(numRow / max_num_matrix_pixel_deep)
        if num_row_per_pixel * max_num_matrix_pixel_deep < numRow then
            num_row_per_pixel = num_row_per_pixel + 1
        end
    end
    local dim_per_pixel = math_max(num_col_per_pixel, num_row_per_pixel)
    local num_pixel_wide = math_floor(numCol / dim_per_pixel)
    if dim_per_pixel * num_pixel_wide < numCol then num_pixel_wide = num_pixel_wide + 1 end
    local num_pixel_deep = math_floor(numRow / dim_per_pixel)
    if dim_per_pixel * num_pixel_deep < numRow then num_pixel_deep = num_pixel_deep + 1 end
    -- Account for the borders
    num_pixel_wide = num_pixel_wide + 2
    num_pixel_deep = num_pixel_deep + 2
    -- assert(num_pixel_wide <= max_num_pixel_wide); assert(num_pixel_deep <= max_num_pixel_deep)
    H.highsLogUser(options.log_options, HighsLogType.kInfo,
        "Representing matrix sparsity pattern %dx%d .pbm file, mapping entries in square of size %d onto one pixel\n",
        num_pixel_wide, num_pixel_deep, dim_per_pixel)
    local value = vec()
    vecAssign(value, num_pixel_wide, 0)
    put("P1\n")
    put(num_pixel_wide .. " " .. num_pixel_deep .. "\n")
    local pic_num_row = 0
    -- Top border
    for pixel = 0, num_pixel_wide - 1 do put("1 ") end
    put("\n")
    pic_num_row = pic_num_row + 1
    local from_row = 0
    while true do
        local to_row = math_min(from_row + dim_per_pixel, numRow)
        for iRow = from_row, to_row - 1 do
            for iEl = ARstart[iRow], ARstart[iRow + 1] - 1 do
                local iCol = ARindex[iEl]
                local pixel = math_floor(iCol / dim_per_pixel)
                -- assert(pixel < num_pixel_wide - 2)
                value[pixel] = 1
            end
        end
        -- LH border
        put("1 ")
        for pixel = 0, num_pixel_wide - 3 do put(value[pixel] .. " ") end
        -- LH border
        put("1 \n")
        pic_num_row = pic_num_row + 1
        for pixel = 0, num_pixel_wide - 3 do value[pixel] = 0 end
        if to_row == numRow then break end
        from_row = to_row
    end
    -- Bottom border
    for pixel = 0, num_pixel_wide - 1 do put("1 ") end
    put("\n")
    pic_num_row = pic_num_row + 1
    -- assert(pic_num_row == num_pixel_deep)
    H.writeFile(filename, table_concat(f))
    return HighsStatus.kOk
end
