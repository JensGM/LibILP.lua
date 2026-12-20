-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsLp.cpp and HighsLp.h, HiGHS 1.16.0. MIT licence.
--
-- Also holds, as HighsLp.cpp does, the methods of HighsLpMods and
-- HighsNameHash (the structs are declared in lp_data/HStruct.lua).
--
-- Calling conventions of this file:
--   lp:equal(other), and lp == other        bool operator==(const HighsLp&) const
--   lp:copy()                               the copy constructor: HighsLp other = lp;
--   lp:assign(other)                        the copy assignment: lp = other;
--   lp:moveAssign(other)                    the move assignment: lp = std::move(other);
--   new_num_col = lp:deleteColsFromVectors(index_collection)     (HighsInt& new_num_col is returned)
--   new_num_row = lp:deleteRowsFromVectors(index_collection)
--   lp:legalDimensions(message, log_options), lp:trimDimensions(log_options): log_options is not used
--   lp:assess(options) calls assessLp, which is in lp_data/HighsLpUtils (package 5)
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsVarType = H.HighsVarType
local MatrixFormat = H.MatrixFormat
local ObjSense = H.ObjSense
local HighsCDouble = H.HighsCDouble
local HighsSparseMatrix = H.HighsSparseMatrix
local HighsNameHash = H.HighsNameHash
local HighsLpMods = H.HighsLpMods
local HighsScale = H.HighsScale
local vec, vecResize, vecClear, vecCopy, vecEqual = H.vec, H.vecResize, H.vecClear, H.vecCopy, H.vecEqual
local setmetatable, pairs, next = setmetatable, pairs, next

local HighsLp = {}
HighsLp.__index = HighsLp
H.HighsLp = HighsLp

function HighsLp.new()
    local self = setmetatable({
        -- Model data
        num_col_ = 0,
        num_row_ = 0,

        col_cost_ = vec(),
        col_lower_ = vec(),
        col_upper_ = vec(),
        row_lower_ = vec(),
        row_upper_ = vec(),

        a_matrix_ = HighsSparseMatrix.new(),

        sense_ = ObjSense.kMinimize,
        offset_ = 0,

        model_name_ = "",
        origin_name_ = "",
        objective_name_ = "",

        col_name_prefix_ = "",
        row_name_prefix_ = "",
        col_name_suffix_ = 0,
        row_name_suffix_ = 0,

        col_names_ = vec(),
        row_names_ = vec(),

        integrality_ = vec(),

        col_hash_ = HighsNameHash.new(),
        row_hash_ = HighsNameHash.new(),

        scale_ = HighsScale.new(),
        is_scaled_ = false,
        is_moved_ = false,
        cost_row_location_ = -1,
        has_infinite_cost_ = false,
        fme_obj_col_ = -1,
        mods_ = HighsLpMods.new(),
    }, HighsLp)
    self:clear()
    self.a_matrix_.name_ = "HighsLp::a_matrix_"
    return self
end

local function copyNameHash(hash)
    local copy = HighsNameHash.new()
    for name, index in pairs(hash.name2index) do copy.name2index[name] = index end
    copy.num_name_ = hash.num_name_
    return copy
end

local function copyScale(scale)
    local copy = HighsScale.new()
    copy.strategy = scale.strategy
    copy.has_scaling = scale.has_scaling
    copy.num_col = scale.num_col
    copy.num_row = scale.num_row
    copy.cost = scale.cost
    copy.col = vecCopy(scale.col)
    copy.row = vecCopy(scale.row)
    return copy
end

local function copyMods(mods)
    local copy = HighsLpMods.new()
    for key, value in pairs(mods) do copy[key] = vecCopy(value) end
    return copy
end

-- HighsLp& operator=(const HighsLp&)
function HighsLp:assign(lp)
    self.num_col_ = lp.num_col_
    self.num_row_ = lp.num_row_

    self.col_cost_ = vecCopy(lp.col_cost_)
    self.col_lower_ = vecCopy(lp.col_lower_)
    self.col_upper_ = vecCopy(lp.col_upper_)
    self.row_lower_ = vecCopy(lp.row_lower_)
    self.row_upper_ = vecCopy(lp.row_upper_)

    self.a_matrix_ = lp.a_matrix_:copy()

    self.sense_ = lp.sense_
    self.offset_ = lp.offset_

    self.model_name_ = lp.model_name_
    self.origin_name_ = lp.origin_name_
    self.objective_name_ = lp.objective_name_

    self.col_name_prefix_ = lp.col_name_prefix_
    self.row_name_prefix_ = lp.row_name_prefix_
    self.col_name_suffix_ = lp.col_name_suffix_
    self.row_name_suffix_ = lp.row_name_suffix_

    self.col_names_ = vecCopy(lp.col_names_)
    self.row_names_ = vecCopy(lp.row_names_)

    self.integrality_ = vecCopy(lp.integrality_)

    self.col_hash_ = copyNameHash(lp.col_hash_)
    self.row_hash_ = copyNameHash(lp.row_hash_)

    self.scale_ = copyScale(lp.scale_)
    self.is_scaled_ = lp.is_scaled_
    self.is_moved_ = lp.is_moved_
    self.cost_row_location_ = lp.cost_row_location_
    self.has_infinite_cost_ = lp.has_infinite_cost_
    self.fme_obj_col_ = lp.fme_obj_col_
    self.mods_ = copyMods(lp.mods_)
    return self
end

-- HighsLp(const HighsLp&)
function HighsLp:copy() return setmetatable({}, HighsLp):assign(self) end

-- A moved-from HighsSparseMatrix (its defaulted move): the scalars stay, the
-- string and the vectors are empty ones of its own
local function movedFromMatrix(matrix)
    local moved = HighsSparseMatrix.new()
    moved.format_ = matrix.format_
    moved.num_col_ = matrix.num_col_
    moved.num_row_ = matrix.num_row_
    return moved
end

-- A moved-from HighsScale (its implicit move): the scalars stay, the vectors are empty
local function movedFromScale(scale)
    local moved = HighsScale.new()
    moved.strategy = scale.strategy
    moved.has_scaling = scale.has_scaling
    moved.num_col = scale.num_col
    moved.num_row = scale.num_row
    moved.cost = scale.cost
    return moved
end

-- HighsLp& operator=(HighsLp&&), the implicit move assignment: lp = std::move(other) is
-- lp:moveAssign(other). This LP, which stays the same table, takes over the members of other
-- (the same vector and matrix tables, as a moved std::vector keeps its buffer); other is left
-- as C++ leaves a moved-from HighsLp: its scalars unchanged, and its strings, vectors, matrix,
-- scale, name hashes and mods empty ones of its own (libstdc++ empties a moved string). (Lua:
-- without this, the two LPs would share their vectors, and clearing one would clear the other.)
function HighsLp:moveAssign(lp)
    if rawequal(self, lp) then return self end
    for key, value in pairs(lp) do self[key] = value end
    lp.col_cost_ = vec()
    lp.col_lower_ = vec()
    lp.col_upper_ = vec()
    lp.row_lower_ = vec()
    lp.row_upper_ = vec()
    lp.a_matrix_ = movedFromMatrix(self.a_matrix_)
    lp.model_name_ = ""
    lp.origin_name_ = ""
    lp.objective_name_ = ""
    lp.col_name_prefix_ = ""
    lp.row_name_prefix_ = ""
    lp.col_names_ = vec()
    lp.row_names_ = vec()
    lp.integrality_ = vec()
    lp.col_hash_ = HighsNameHash.new()
    lp.row_hash_ = HighsNameHash.new()
    lp.scale_ = movedFromScale(self.scale_)
    lp.mods_ = HighsLpMods.new()
    return self
end

function HighsLp:isMip()
    local integrality_ = self.integrality_
    local integrality_size = integrality_.n
    if integrality_size ~= 0 then
        for iCol = 0, self.num_col_ - 1 do
            if integrality_[iCol] ~= HighsVarType.kContinuous then return true end
        end
    end
    return false
end

function HighsLp:hasInfiniteCost(infinite_cost)
    local col_cost_ = self.col_cost_
    for iCol = 0, self.num_col_ - 1 do
        if col_cost_[iCol] >= infinite_cost then return true end
        if col_cost_[iCol] <= -infinite_cost then return true end
    end
    return false
end

function HighsLp:hasSemiVariables()
    local integrality_ = self.integrality_
    local integrality_size = integrality_.n
    if integrality_size ~= 0 then
        for iCol = 0, self.num_col_ - 1 do
            if integrality_[iCol] == HighsVarType.kSemiContinuous or integrality_[iCol] == HighsVarType.kSemiInteger then
                return true
            end
        end
    end
    return false
end

function HighsLp:hasMods()
    local mods_ = self.mods_
    return mods_.save_non_semi_variable_index.n > 0 or mods_.save_inconsistent_semi_variable_index.n > 0 or
        mods_.save_relaxed_semi_variable_lower_bound_index.n > 0 or
        mods_.save_tightened_semi_variable_upper_bound_index.n > 0 or mods_.save_inf_cost_variable_index.n > 0
end

function HighsLp:needsMods(infinite_cost) return self.has_infinite_cost_ or self:hasSemiVariables() end

function HighsLp:equal(lp)
    local equal = self:equalButForNames(lp)
    equal = self:equalNames(lp) and equal
    return equal
end
HighsLp.__eq = HighsLp.equal

function HighsLp:equalButForNames(lp)
    local equal = self:equalButForScalingAndNames(lp)
    equal = self:equalScaling(lp) and equal
    return equal
end

function HighsLp:equalButForScalingAndNames(lp)
    local equal_vectors = self:equalVectors(lp)
    local equal_matrix = self.a_matrix_:equal(lp.a_matrix_)
    return equal_vectors and equal_matrix
end

function HighsLp:equalVectors(lp)
    local equal_vectors = true
    equal_vectors = self.num_col_ == lp.num_col_ and equal_vectors
    equal_vectors = self.num_row_ == lp.num_row_ and equal_vectors
    equal_vectors = self.sense_ == lp.sense_ and equal_vectors
    equal_vectors = self.offset_ == lp.offset_ and equal_vectors
    equal_vectors = self.model_name_ == lp.model_name_ and equal_vectors
    equal_vectors = vecEqual(self.col_cost_, lp.col_cost_) and equal_vectors
    equal_vectors = vecEqual(self.col_upper_, lp.col_upper_) and equal_vectors
    equal_vectors = vecEqual(self.col_lower_, lp.col_lower_) and equal_vectors
    equal_vectors = vecEqual(self.row_upper_, lp.row_upper_) and equal_vectors
    equal_vectors = vecEqual(self.row_lower_, lp.row_lower_) and equal_vectors
    return equal_vectors
end

function HighsLp:equalNames(lp)
    local equal = true
    equal = self.objective_name_ == lp.objective_name_ and equal
    equal = vecEqual(self.row_names_, lp.row_names_) and equal
    equal = vecEqual(self.col_names_, lp.col_names_) and equal
    return equal
end

function HighsLp:equalScaling(lp)
    local equal = true
    equal = self.scale_.strategy == lp.scale_.strategy and equal
    equal = self.scale_.has_scaling == lp.scale_.has_scaling and equal
    equal = self.scale_.num_col == lp.scale_.num_col and equal
    equal = self.scale_.num_row == lp.scale_.num_row and equal
    equal = self.scale_.cost == lp.scale_.cost and equal
    equal = vecEqual(self.scale_.col, lp.scale_.col) and equal
    equal = vecEqual(self.scale_.row, lp.scale_.row) and equal
    return equal
end

function HighsLp:numNz() return self.a_matrix_:numNz() end

function HighsLp:isEmpty() return self.num_col_ <= 0 and self.num_row_ <= 0 end

function HighsLp:objectiveValue(solution) return self:objectiveCDoubleValue(solution):double() end

function HighsLp:objectiveCDoubleValue(solution)
    local col_cost_ = self.col_cost_
    local objective_function_value = HighsCDouble.new(self.offset_)
    local term = HighsCDouble.new(0)
    for iCol = 0, self.num_col_ - 1 do
        -- objective_function_value += static_cast<HighsCDouble>(this->col_cost_[iCol]) * solution[iCol];
        term.hi, term.lo = col_cost_[iCol], 0.0
        term:mul(solution[iCol])
        objective_function_value:add(term)
    end
    return objective_function_value
end

function HighsLp:setMatrixDimensions()
    self.a_matrix_.num_col_ = self.num_col_
    self.a_matrix_.num_row_ = self.num_row_
end

function HighsLp:resetScale()
    -- Should allow user-supplied scale to be retained
    --  const bool dimensions_ok =
    --    this->scale_.num_col_ == this->num_col_ &&
    --    this->scale_.num_row_ == this->num_row_;
    self:clearScale()
end

function HighsLp:setFormat(format) self.a_matrix_:setFormat(format) end

function HighsLp:setEmptyColwise(num_col) self.a_matrix_:setEmptyColwise(num_col) end

function HighsLp:isColwise() return self.a_matrix_:isColwise() end

function HighsLp:isRowwise() return self.a_matrix_:isRowwise() end

function HighsLp:ensureColwise() self.a_matrix_:ensureColwise() end

function HighsLp:ensureRowwise() self.a_matrix_:ensureRowwise() end

function HighsLp:exactResize()
    vecResize(self.col_cost_, self.num_col_)
    vecResize(self.col_lower_, self.num_col_)
    vecResize(self.col_upper_, self.num_col_)
    vecResize(self.row_lower_, self.num_row_)
    vecResize(self.row_upper_, self.num_row_)
    self.a_matrix_:exactResize()

    if self.col_names_.n ~= 0 then vecResize(self.col_names_, self.num_col_, "") end
    if self.row_names_.n ~= 0 then vecResize(self.row_names_, self.num_row_, "") end
    if self.integrality_.n ~= 0 then vecResize(self.integrality_, self.num_col_, HighsVarType.kContinuous) end
end

function HighsLp:okNames()
    if self.col_names_.n ~= self.num_col_ then return false end
    if self.row_names_.n ~= self.num_row_ then return false end
    -- Look for names that are empty or have spaces
    for iCol = 0, self.num_col_ - 1 do
        local name = self.col_names_[iCol]
        if #name == 0 then return false end
        local space_pos = name:find(" ", 1, true)
        if space_pos ~= nil then return false end
    end
    for iRow = 0, self.num_row_ - 1 do
        local name = self.row_names_[iRow]
        if #name == 0 then return false end
        local space_pos = name:find(" ", 1, true)
        if space_pos ~= nil then return false end
    end
    return true
end

function HighsLp:clear()
    self.num_col_ = 0
    self.num_row_ = 0

    vecClear(self.col_cost_)
    vecClear(self.col_lower_)
    vecClear(self.col_upper_)
    vecClear(self.row_lower_)
    vecClear(self.row_upper_)

    self.a_matrix_:clear()

    self.sense_ = ObjSense.kMinimize
    self.offset_ = 0

    self.model_name_ = ""
    self.origin_name_ = ""
    self.objective_name_ = ""

    self.col_name_prefix_ = ""
    self.row_name_prefix_ = ""
    self.col_name_suffix_ = 0
    self.row_name_suffix_ = 0
    vecClear(self.col_names_)
    vecClear(self.row_names_)

    vecClear(self.integrality_)

    self.col_hash_:clear()
    self.row_hash_:clear()

    self:clearScale()
    self.is_scaled_ = false
    self.is_moved_ = false
    self.cost_row_location_ = -1
    self.has_infinite_cost_ = false
    self.fme_obj_col_ = -1
    self.mods_:clear()
end

function HighsLp:clearScale()
    local scale_ = self.scale_
    scale_.strategy = H.kSimplexScaleStrategyOff
    scale_.has_scaling = false
    scale_.num_col = 0
    scale_.num_row = 0
    scale_.cost = 0
    vecClear(scale_.col)
    vecClear(scale_.row)
end

function HighsLp:clearScaling()
    self:unapplyScale()
    self:clearScale()
end

function HighsLp:applyScale()
    -- Ensure that any scaling is applied
    local scale = self.scale_
    if self.is_scaled_ then
        -- Already scaled - so check that there is scaling and return
        return
    end
    -- No scaling currently applied
    self.is_scaled_ = false
    if scale.has_scaling then
        -- Apply the scaling to the bounds, costs and matrix, and record
        -- that it has been applied
        local col_lower_, col_upper_, col_cost_ = self.col_lower_, self.col_upper_, self.col_cost_
        local row_lower_, row_upper_ = self.row_lower_, self.row_upper_
        for iCol = 0, self.num_col_ - 1 do
            col_lower_[iCol] = col_lower_[iCol] / scale.col[iCol]
            col_upper_[iCol] = col_upper_[iCol] / scale.col[iCol]
            col_cost_[iCol] = col_cost_[iCol] * scale.col[iCol]
        end
        for iRow = 0, self.num_row_ - 1 do
            row_lower_[iRow] = row_lower_[iRow] * scale.row[iRow]
            row_upper_[iRow] = row_upper_[iRow] * scale.row[iRow]
        end
        self.a_matrix_:applyScale(scale)
        self.is_scaled_ = true
    end
end

function HighsLp:unapplyScale()
    -- Ensure that any scaling is not applied
    local scale = self.scale_
    if not self.is_scaled_ then
        -- Not scaled so return
        return
    end
    -- Already scaled - so check that there is scaling
    -- Unapply the scaling to the bounds, costs and matrix, and record
    -- that it has been unapplied
    local col_lower_, col_upper_, col_cost_ = self.col_lower_, self.col_upper_, self.col_cost_
    local row_lower_, row_upper_ = self.row_lower_, self.row_upper_
    for iCol = 0, self.num_col_ - 1 do
        col_lower_[iCol] = col_lower_[iCol] * scale.col[iCol]
        col_upper_[iCol] = col_upper_[iCol] * scale.col[iCol]
        col_cost_[iCol] = col_cost_[iCol] / scale.col[iCol]
    end
    for iRow = 0, self.num_row_ - 1 do
        row_lower_[iRow] = row_lower_[iRow] / scale.row[iRow]
        row_upper_[iRow] = row_upper_[iRow] / scale.row[iRow]
    end
    self.a_matrix_:unapplyScale(scale)
    self.is_scaled_ = false
end

function HighsLp:moveBackLpAndUnapplyScaling(lp)
    -- *this = std::move(lp)
    self:moveAssign(lp)
    self:unapplyScale()
end

function HighsLp:addColNames(name, num_new_col)
    -- Don't add names if there are no columns being added
    if self.num_col_ == 0 then return end
    local col_names_size = self.col_names_.n
    if col_names_size <= 0 then return end
    -- Handle the addition of user-defined names later
    -- Blank names for the new columns were added in
    -- appendColsToLpVectors
end

function HighsLp:addRowNames(name, num_new_row)
    -- Don't add names if there are no rows being added
    if self.num_row_ == 0 then return end
    local row_names_size = self.row_names_.n
    if row_names_size <= 0 then return end
    -- Handle the addition of user-defined names later
    -- Blank names for the new rows were added in appendRowsToLpVectors
end

-- void deleteColsFromVectors(HighsInt& new_num_col, const HighsIndexCollection& index_collection):
-- returns new_num_col
function HighsLp:deleteColsFromVectors(index_collection)
    local new_num_col
    local from_k, to_k = H.limits(index_collection)
    -- Initialise new_num_col in case none is removed due to from_k > to_k
    new_num_col = self.num_col_
    if from_k > to_k then return new_num_col end

    local delete_from_col
    local delete_to_col
    local keep_from_col
    local keep_to_col = -1
    local current_set_entry = 0

    local col_cost_, col_lower_, col_upper_ = self.col_cost_, self.col_lower_, self.col_upper_
    local col_names_, integrality_ = self.col_names_, self.integrality_
    local col_dim = self.num_col_
    new_num_col = 0
    local have_names = (col_names_.n ~= 0)
    local have_integrality = (integrality_.n ~= 0)
    for k = from_k, to_k do
        delete_from_col, delete_to_col, keep_from_col, keep_to_col, current_set_entry = H.updateOutInIndex(
            index_collection, delete_from_col, delete_to_col, keep_from_col, keep_to_col, current_set_entry)
        -- Account for the initial columns being kept
        if k == from_k then new_num_col = delete_from_col end
        if delete_to_col >= col_dim - 1 then break end
        for col = keep_from_col, keep_to_col do
            col_cost_[new_num_col] = col_cost_[col]
            col_lower_[new_num_col] = col_lower_[col]
            col_upper_[new_num_col] = col_upper_[col]
            if have_names then col_names_[new_num_col] = col_names_[col] end
            if have_integrality then integrality_[new_num_col] = integrality_[col] end
            new_num_col = new_num_col + 1
        end
        if keep_to_col >= col_dim - 1 then break end
    end
    vecResize(col_cost_, new_num_col)
    vecResize(col_lower_, new_num_col)
    vecResize(col_upper_, new_num_col)
    if have_integrality then vecResize(integrality_, new_num_col) end
    if have_names then vecResize(col_names_, new_num_col, "") end
    return new_num_col
end

-- void deleteRowsFromVectors(HighsInt& new_num_row, const HighsIndexCollection& index_collection):
-- returns new_num_row
function HighsLp:deleteRowsFromVectors(index_collection)
    local new_num_row
    local from_k, to_k = H.limits(index_collection)
    -- Initialise new_num_row in case none is removed due to from_k > to_k
    new_num_row = self.num_row_
    if from_k > to_k then return new_num_row end

    local delete_from_row
    local delete_to_row
    local keep_from_row
    local keep_to_row = -1
    local current_set_entry = 0

    local row_lower_, row_upper_, row_names_ = self.row_lower_, self.row_upper_, self.row_names_
    local row_dim = self.num_row_
    new_num_row = 0
    local have_names = row_names_.n > 0
    for k = from_k, to_k do
        delete_from_row, delete_to_row, keep_from_row, keep_to_row, current_set_entry = H.updateOutInIndex(
            index_collection, delete_from_row, delete_to_row, keep_from_row, keep_to_row, current_set_entry)
        if k == from_k then
            -- Account for the initial rows being kept
            new_num_row = delete_from_row
        end
        if delete_to_row >= row_dim - 1 then break end
        for row = keep_from_row, keep_to_row do
            row_lower_[new_num_row] = row_lower_[row]
            row_upper_[new_num_row] = row_upper_[row]
            if have_names then row_names_[new_num_row] = row_names_[row] end
            new_num_row = new_num_row + 1
        end
        if keep_to_row >= row_dim - 1 then break end
    end
    vecResize(row_lower_, new_num_row)
    vecResize(row_upper_, new_num_row)
    if have_names then vecResize(row_names_, new_num_row, "") end
    return new_num_row
end

function HighsLp:deleteCols(index_collection)
    local new_num_col = self:deleteColsFromVectors(index_collection)
    self.a_matrix_:deleteCols(index_collection)
    self.num_col_ = new_num_col
end

function HighsLp:deleteRows(index_collection)
    local new_num_row = self:deleteRowsFromVectors(index_collection)
    self.a_matrix_:deleteRows(index_collection)
    self.num_row_ = new_num_row
end

function HighsLp:clearAllNameHash()
    self.col_hash_:clear()
    self.row_hash_:clear()
end

function HighsLp:legalDimensions(message, log_options)
    local ok = true
    local num_col = self.num_col_
    local num_row = self.num_row_
    ok = num_col >= 0 and ok
    ok = num_row >= 0 and ok
    if not ok then return ok end

    local col_cost_size = self.col_cost_.n
    local col_lower_size = self.col_lower_.n
    local col_upper_size = self.col_upper_.n
    local col_names_size = self.col_names_.n
    local integrality_size = self.integrality_.n
    local legal_col_cost_size = col_cost_size >= num_col
    local legal_col_lower_size = col_lower_size >= num_col
    local legal_col_upper_size = col_upper_size >= num_col
    local legal_col_names_size = col_names_size == 0 or col_names_size >= num_col
    local legal_integrality_size = integrality_size == 0 or integrality_size >= num_col
    ok = legal_col_cost_size and ok
    ok = legal_col_lower_size and ok
    ok = legal_col_upper_size and ok
    ok = legal_integrality_size and ok
    ok = legal_col_names_size and ok

    local legal_format = self.a_matrix_.format_ == MatrixFormat.kColwise or
        self.a_matrix_.format_ == MatrixFormat.kRowwise
    ok = legal_format and ok
    local legal_matrix_dimensions = self.a_matrix_:legalDimensions(log_options)
    ok = legal_matrix_dimensions and ok

    local row_lower_size = self.row_lower_.n
    local row_upper_size = self.row_upper_.n
    local row_names_size = self.row_names_.n
    local legal_row_lower_size = row_lower_size >= num_row
    local legal_row_upper_size = row_upper_size >= num_row
    local legal_row_names_size = row_names_size == 0 or row_names_size >= num_row
    ok = legal_row_lower_size and ok
    ok = legal_row_upper_size and ok
    ok = legal_row_names_size and ok

    local legal_a_matrix_num_col = self.a_matrix_.num_col_ == num_col
    local legal_a_matrix_num_row = self.a_matrix_.num_row_ == num_row
    ok = legal_a_matrix_num_col and ok
    ok = legal_a_matrix_num_row and ok

    local scale_strategy = self.scale_.strategy
    local legal_scale_strategy = scale_strategy >= 0
    ok = legal_scale_strategy and ok
    local scale_row_size = self.scale_.row.n
    local scale_col_size = self.scale_.col.n
    local legal_scale_num_col = false
    local legal_scale_num_row = false
    local legal_scale_row_size = false
    local legal_scale_col_size = false
    if self.scale_.has_scaling then
        legal_scale_num_col = self.scale_.num_col == num_col
        legal_scale_num_row = self.scale_.num_row == num_row
        legal_scale_row_size = scale_row_size >= num_row
        legal_scale_col_size = scale_col_size >= num_col
    else
        legal_scale_num_col = self.scale_.num_col == 0
        legal_scale_num_row = self.scale_.num_row == 0
        legal_scale_row_size = scale_row_size == 0
        legal_scale_col_size = scale_col_size == 0
    end
    ok = legal_scale_num_col and ok
    ok = legal_scale_num_row and ok
    ok = legal_scale_col_size and ok
    ok = legal_scale_row_size and ok

    return ok
end

function HighsLp:trimDimensions(log_options)
    local num_col = self.num_col_
    local num_row = self.num_row_

    local trimmed = 0
    local status = HighsStatus.kOk

    local function logTrimming(name)
        if trimmed == 0 then return end
        status = HighsStatus.kWarning
    end

    trimmed = self.col_cost_.n - num_col
    if trimmed ~= 0 then
        vecResize(self.col_cost_, num_col)
        logTrimming("col_cost_")
    end

    trimmed = self.col_lower_.n - num_col
    if trimmed ~= 0 then
        vecResize(self.col_lower_, num_col)
        logTrimming("col_lower_")
    end

    trimmed = self.col_upper_.n - num_col
    if trimmed ~= 0 then
        vecResize(self.col_upper_, num_col)
        logTrimming("col_upper_")
    end

    trimmed = self.row_lower_.n - num_row
    if trimmed ~= 0 then
        vecResize(self.row_lower_, num_row)
        logTrimming("row_lower_")
    end

    trimmed = self.row_upper_.n - num_row
    if trimmed ~= 0 then
        vecResize(self.row_upper_, num_row)
        logTrimming("row_upper_")
    end

    if self.col_names_.n ~= 0 then
        trimmed = self.col_names_.n - num_col
        if trimmed ~= 0 then
            vecResize(self.col_names_, num_col, "")
            logTrimming("col_names_")
        end
    end

    if self.row_names_.n ~= 0 then
        trimmed = self.row_names_.n - num_row
        if trimmed ~= 0 then
            vecResize(self.row_names_, num_row, "")
            logTrimming("row_names_")
        end
    end

    if self.integrality_.n ~= 0 then
        trimmed = self.integrality_.n - num_col
        if trimmed ~= 0 then
            vecResize(self.integrality_, num_col, HighsVarType.kContinuous)
            logTrimming("integrality_")
        end
    end

    local matrix_trim_status = self.a_matrix_:trimDimensions(log_options)

    if matrix_trim_status == HighsStatus.kWarning then return matrix_trim_status end
    return status
end

function HighsLp:assess(options)
    -- Just in case it's not yet been done
    self:setMatrixDimensions()
    -- assessLp is in lp_data/HighsLpUtils
    return H.assessLp(self, options)
end

function HighsLp:unapplyMods()
    local mods_ = self.mods_
    local integrality_ = self.integrality_
    -- Restore any non-semi types
    local num_non_semi = mods_.save_non_semi_variable_index.n
    for k = 0, num_non_semi - 1 do
        local iCol = mods_.save_non_semi_variable_index[k]
        if integrality_[iCol] == HighsVarType.kContinuous then
            integrality_[iCol] = HighsVarType.kSemiContinuous
        else
            integrality_[iCol] = HighsVarType.kSemiInteger
        end
    end
    -- Restore any inconsistent semi variables
    local num_inconsistent_semi = mods_.save_inconsistent_semi_variable_index.n
    for k = 0, num_inconsistent_semi - 1 do
        local iCol = mods_.save_inconsistent_semi_variable_index[k]
        self.col_lower_[iCol] = mods_.save_inconsistent_semi_variable_lower_bound_value[k]
        self.col_upper_[iCol] = mods_.save_inconsistent_semi_variable_upper_bound_value[k]
        integrality_[iCol] = mods_.save_inconsistent_semi_variable_type[k]
    end
    -- Restore any relaxed lower bounds
    local relaxed_semi_variable_lower_index = mods_.save_relaxed_semi_variable_lower_bound_index
    local relaxed_semi_variable_lower_value = mods_.save_relaxed_semi_variable_lower_bound_value
    local num_lower_bound = relaxed_semi_variable_lower_index.n
    for k = 0, num_lower_bound - 1 do
        local iCol = relaxed_semi_variable_lower_index[k]
        self.col_lower_[iCol] = relaxed_semi_variable_lower_value[k]
    end
    -- Restore any tightened upper bounds
    local tightened_semi_variable_upper_bound_index = mods_.save_tightened_semi_variable_upper_bound_index
    local tightened_semi_variable_upper_bound_value = mods_.save_tightened_semi_variable_upper_bound_value
    local num_upper_bound = tightened_semi_variable_upper_bound_index.n
    for k = 0, num_upper_bound - 1 do
        local iCol = tightened_semi_variable_upper_bound_index[k]
        self.col_upper_[iCol] = tightened_semi_variable_upper_bound_value[k]
    end

    mods_:clear()
end

--------------------------------------------------------------------------
-- HighsLpMods
--------------------------------------------------------------------------
function HighsLpMods:clear()
    vecClear(self.save_non_semi_variable_index)
    vecClear(self.save_inconsistent_semi_variable_index)
    vecClear(self.save_inconsistent_semi_variable_lower_bound_value)
    vecClear(self.save_inconsistent_semi_variable_upper_bound_value)
    vecClear(self.save_inconsistent_semi_variable_type)
    vecClear(self.save_relaxed_semi_variable_lower_bound_index)
    vecClear(self.save_relaxed_semi_variable_lower_bound_value)
    vecClear(self.save_tightened_semi_variable_upper_bound_index)
    vecClear(self.save_tightened_semi_variable_upper_bound_value)
    vecClear(self.save_inf_cost_variable_index)
    vecClear(self.save_inf_cost_variable_cost)
    vecClear(self.save_inf_cost_variable_lower)
    vecClear(self.save_inf_cost_variable_upper)
end

function HighsLpMods:isClear()
    if self.save_non_semi_variable_index.n ~= 0 then return false end
    if self.save_inconsistent_semi_variable_index.n ~= 0 then return false end
    if self.save_inconsistent_semi_variable_lower_bound_value.n ~= 0 then return false end
    if self.save_inconsistent_semi_variable_upper_bound_value.n ~= 0 then return false end
    if self.save_inconsistent_semi_variable_type.n ~= 0 then return false end
    if self.save_relaxed_semi_variable_lower_bound_index.n ~= 0 then return false end
    if self.save_relaxed_semi_variable_lower_bound_value.n ~= 0 then return false end
    if self.save_tightened_semi_variable_upper_bound_index.n ~= 0 then return false end
    if self.save_tightened_semi_variable_upper_bound_value.n ~= 0 then return false end
    return true
end

--------------------------------------------------------------------------
-- HighsNameHash
--------------------------------------------------------------------------
-- name2index.emplace(name, index) inserts unless the name is there:
-- `if name2index[name] == nil then name2index[name] = index end`.
function HighsNameHash:form(names)
    self:clear()
    local name2index = self.name2index
    local num_name = 0
    for index = 0, names.n - 1 do
        local name = names[index]
        local existing = name2index[name]
        local duplicate = existing ~= nil
        if not duplicate then
            name2index[name] = index
            num_name = num_name + 1
        else
            -- Find the original
            if existing >= 0 then
                -- search->second is is the index associated with the first
                -- occurrence of the name (not the position in name2index), so
                -- initialise the duplicate count
                name2index[name] = -1
            else
                -- search->second < 0, then -search->second is the duplicate
                -- count, so increase it
                name2index[name] = existing - 1
            end
        end
    end
    self.num_name_ = num_name
end

function HighsNameHash:hasDuplicate(names)
    self:clear()
    local name2index = self.name2index
    local has_duplicate = false
    for index = 0, names.n - 1 do
        local name = names[index]
        has_duplicate = name2index[name] ~= nil
        if has_duplicate then break end
        name2index[name] = index
        self.num_name_ = self.num_name_ + 1
    end
    self:clear()
    return has_duplicate
end

function HighsNameHash:addName(index, name)
    if self:size() == 0 then return end
    self:addNameFindsDuplicate(index, name)
end

function HighsNameHash:addNameFindsDuplicate(index, name)
    local name2index = self.name2index
    local existing = name2index[name]
    local duplicate = existing ~= nil
    if duplicate then
        -- Find the original and mark it as duplicate
        if existing >= 0 then
            name2index[name] = -1
        else
            name2index[name] = existing - 1
        end
        return true
    end
    name2index[name] = index
    self.num_name_ = self.num_name_ + 1
    return false
end

function HighsNameHash:updateFindsDuplicate(index, old_name, new_name)
    local name2index = self.name2index
    -- Update duplication data for old_name, erasing it if it disappears
    local find_result = name2index[old_name]
    if find_result ~= nil then
        -- Old name is present, so find out if it's a duplicate
        if find_result < 0 then
            -- At least one duplicate of old_name
            name2index[old_name] = find_result + 1
        else
            -- Old name was unique, so erase it
            name2index[old_name] = nil
            self.num_name_ = self.num_name_ - 1
        end
    end
    return self:addNameFindsDuplicate(index, new_name)
end

function HighsNameHash:ok(names)
    local num_name = names.n
    local helper = {}
    for index = 0, num_name - 1 do
        if helper[names[index]] == nil then helper[names[index]] = 0 end
    end
    for unique_name in pairs(helper) do
        local find_result = self.name2index[unique_name]
        if find_result == nil then return false end
        local count = 0
        for index = 0, num_name - 1 do
            if names[index] == unique_name then count = count + 1 end
        end
        if (count == 1 and find_result < 0) or (count > 1 and count ~= 1 - find_result) then return false end
    end
    return true
end
