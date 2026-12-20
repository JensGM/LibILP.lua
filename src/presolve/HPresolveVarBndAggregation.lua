-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/presolve/HPresolveVarBndAggregation.cpp, HiGHS 1.16.0. MIT licence.
--
-- Methods of HPresolve (src/presolve/HPresolve.lua, which loads first).
-- A HighsImplications::VarBound is a table { coef = , constant = , origin = }
-- with minValue() and maxValue() (src/mip/HighsImplications.lua); the copies
-- made here keep the metatable of the bound they copy. The struct
-- colImpliedBounds is { originalBound = , standardBound = }.
local H = LibILP.highs

local HPresolve = H.HPresolve
if type(HPresolve) ~= "table" or HPresolve.Result == nil then
    error("src/presolve/HPresolveVarBndAggregation.lua: load src/presolve/HPresolve.lua first")
end

local kHighsInf = H.kHighsInf
local HighsVarType = H.HighsVarType
local HighsCDouble = H.HighsCDouble
local math_abs, math_ceil, math_floor = math.abs, math.ceil, math.floor
local stdmax, stdmin = H.stdmax, H.stdmin
local setmetatable, getmetatable = setmetatable, getmetatable


-- HighsImplications::VarBound v = vb (a copy)
local function copyVarBound(vb)
    return setmetatable({ coef = vb.coef, constant = vb.constant, origin = vb.origin }, getmetatable(vb))
end

-- HighsImplications::VarBound{coef, constant, origin}, of the same type as `like`
local function newVarBound(like, coef, constant, origin)
    return setmetatable({ coef = coef, constant = constant, origin = origin }, getmetatable(like))
end

function HPresolve:extractVarBounds(row)
    -- extract variable bound constraints from the row
    local model = self.model
    local mipsolver = self.mipsolver
    local Avalue, Acol = self.Avalue, self.Acol

    -- return if row is empty or a singleton or contains no integer variables
    if mipsolver == nil or self.rowsize[row] <= 1 or self.rowsizeInteger[row] == 0 then return end

    -- check if variable bounds can be derived from row
    local impliedRowBounds = self.impliedRowBounds
    local numInfSumLower = impliedRowBounds:getNumInfSumLower(row)
    local numInfSumUpper = impliedRowBounds:getNumInfSumUpper(row)
    local useLhs = model.row_lower_[row] ~= -kHighsInf and numInfSumUpper <= 1
    local useRhs = model.row_upper_[row] ~= kHighsInf and numInfSumLower <= 1
    if not useLhs and not useRhs then return end

    -- check if row contains a single binary variable
    local binCol = -1
    local binCoef = 0.0
    for index, value in self:getRowVector(row):iter() do
        -- skip fixed variables
        if model.col_lower_[index] ~= model.col_upper_[index] then
            -- find binary variable
            if model.integrality_[index] == HighsVarType.kInteger and model.col_lower_[index] == 0.0 and
                model.col_upper_[index] == 1.0 then
                -- return if there is more than one binary variable
                if binCol ~= -1 then return end
                binCol = index
                binCoef = value
            end
        end
    end
    -- return if there is no binary variable
    if binCol == -1 then return end

    local implications = mipsolver.mipdata_.implications
    for index, value in self:getRowVector(row):iter() do
        -- skip fixed variables
        -- skip binary variable
        if model.col_lower_[index] ~= model.col_upper_[index] and index ~= binCol then
            -- compute VLB constant
            local vlbConstant = -kHighsInf
            if useLhs then
                local residual = impliedRowBounds:getResidualSumUpper(row, index, value, binCol, binCoef, 0.0)
                if residual ~= kHighsInf then
                    vlbConstant = ((HighsCDouble.new(model.row_lower_[row]) - residual) / math_abs(value)):double()
                    useLhs = numInfSumUpper == 0
                end
            end

            -- compute VUB constant
            local vubConstant = kHighsInf
            if useRhs then
                local residual = impliedRowBounds:getResidualSumLower(row, index, value, binCol, binCoef, 0.0)
                if residual ~= -kHighsInf then
                    vubConstant = ((HighsCDouble.new(model.row_upper_[row]) - residual) / math_abs(value)):double()
                    useRhs = numInfSumLower == 0
                end
            end

            -- switch sign if continuous variable has a negative coefficient
            if value < 0 then
                vlbConstant = vlbConstant * -1
                vubConstant = vubConstant * -1
                vlbConstant, vubConstant = vubConstant, vlbConstant
            end

            -- compute coefficient for binary variable
            local vbCoef = -binCoef / value

            -- only record origin for size-2 one-sided rows that can be safely rewritten
            local origin = (self.rowsize[row] == 2 and not self:isRanged(row)) and row or -1

            -- add VLB
            if vlbConstant ~= -kHighsInf then
                implications:addVLB(index, binCol, vbCoef, vlbConstant, model.col_lower_[index],
                    model.integrality_[index] ~= HighsVarType.kContinuous, origin)
            end

            -- add VUB
            if vubConstant ~= kHighsInf then
                implications:addVUB(index, binCol, vbCoef, vubConstant, model.col_upper_[index],
                    model.integrality_[index] ~= HighsVarType.kContinuous, origin)
            end

            -- stop if no additional variable bounds can be found
            if not useLhs and not useRhs then break end
        end
    end
end

function HPresolve:aggregateVarBounds()
    local mipsolver = self.mipsolver
    if mipsolver == nil then return end
    local model = self.model
    local colDeleted = self.colDeleted

    local implications = mipsolver.mipdata_.implications
    local cliquetable = mipsolver.mipdata_.cliquetable
    local CliqueVar = H.HighsCliqueTable.CliqueVar

    -- data structures
    local vlbs = H.HighsHashTree.new()
    local vubs = H.HighsHashTree.new()
    local vlbsClique = H.vec()
    local vubsClique = H.vec()
    local vlbsCover = H.vec()
    local vubsCover = H.vec()
    local rowConsumed = H.vecNew(model.num_row_, false)

    -- initialise counters
    local numRowsRemoved = 0
    local numRowsModified = 0
    local numVarsLifted = 0

    for col = 0, model.num_col_ - 1 do
        if col % 8 == 7 then H.tick() end -- (the port's yield point)
        -- skip deleted and binary columns (aggregate VLBs/VUBs on non-binary
        -- columns)
        if not (colDeleted[col] or self:isBinary(col)) then
            -- (`continue` in the C++ is a break out of this repeat ... until true block)
            repeat
                H.tick() -- (the port's yield point)
                -- clear vectors
                vlbs:clear()
                vubs:clear()
                H.vecClear(vlbsClique)
                H.vecClear(vubsClique)

                -- get lower bound and upper bound
                local lb = model.col_lower_[col]
                local ub = model.col_upper_[col]

                -- the minimum (maximum) of every VLB (VUB) is a valid lower (upper) bound,
                -- so tighten lb (ub) such that the standardized forms below imply the VLBs
                -- (VUBs) exactly; the column bounds in the model are not changed
                implications:getVlbs(col):for_each(function(binaryCol, vlb)
                    if not colDeleted[binaryCol] then lb = stdmax(lb, vlb:minValue()) end
                end)
                implications:getVubs(col):for_each(function(binaryCol, vub)
                    if not colDeleted[binaryCol] then ub = stdmin(ub, vub:maxValue()) end
                end)

                if model.integrality_[col] ~= HighsVarType.kContinuous then
                    lb = math_ceil(lb - mipsolver.mipdata_.feastol)
                    ub = math_floor(ub + mipsolver.mipdata_.feastol)
                end

                -- nothing to aggregate if the column has no VLBs and VUBs
                if lb <= -kHighsInf and ub >= kHighsInf then break end

                -- nothing to aggregate if the tightened bounds fix the column or cross; the
                -- latter indicates infeasibility, which is left to other reductions
                if lb >= ub then break end

                -- compute range
                local range = kHighsInf
                if lb > -kHighsInf and ub < kHighsInf then range = (HighsCDouble.new(ub) - lb):double() end

                -- number of VLBs (VUBs) whose origin row could be rewritten
                local numVlbOrigins = 0
                local numVubOrigins = 0

                -- collect VLBs: y >= coef * x + constant
                -- standardized form: y >= a * x + lb, where a > 0
                if lb > -kHighsInf then
                    implications:getVlbs(col):for_each(function(binaryCol, vlb)
                        -- skip deleted cols
                        if colDeleted[binaryCol] then return end
                        -- skip if the VLB is dominated by the global lower bound
                        if implications:redundantVlb(vlb, lb) then return end
                        -- tighten so that minValue() >= lb
                        local v = copyVarBound(vlb)
                        implications:tightenVlb(v, lb)
                        -- standardize: a = maxValue() - lb
                        local newCoef = v.constant - HighsCDouble.new(lb)
                        if v.coef > 0 then newCoef:add(v.coef) end
                        -- skip if the standardized coefficient exceeds the variable range
                        if newCoef:gt(range + mipsolver.mipdata_.feastol) then return end
                        vlbs:insert(binaryCol, {
                            originalBound = v,
                            standardBound = newVarBound(v, newCoef:double(), lb, v.origin),
                        })
                        if v.origin >= 0 then numVlbOrigins = numVlbOrigins + 1 end
                    end)
                end
                -- collect VUBs: y <= coef * x + constant
                -- standardized form: y <= ub - a * x, where a > 0
                if ub < kHighsInf then
                    implications:getVubs(col):for_each(function(binaryCol, vub)
                        -- skip deleted cols
                        if colDeleted[binaryCol] then return end
                        -- skip if the VUB is dominated by the global upper bound
                        if implications:redundantVub(vub, ub) then return end
                        -- tighten so that maxValue() <= ub
                        local v = copyVarBound(vub)
                        implications:tightenVub(v, ub)
                        -- standardize: a = ub - minValue()
                        local newCoef = HighsCDouble.new(ub) - v.constant
                        if v.coef < 0 then newCoef:sub(v.coef) end
                        -- skip if the standardized coefficient exceeds the variable range
                        if newCoef:gt(range + mipsolver.mipdata_.feastol) then return end
                        vubs:insert(binaryCol, {
                            originalBound = v,
                            standardBound = newVarBound(v, newCoef:double(), ub, v.origin),
                        })
                        if v.origin >= 0 then numVubOrigins = numVubOrigins + 1 end
                    end)
                end

                -- only bounds with an origin row can be merged, so there is nothing to do
                -- if no VLB and no VUB has one
                if numVlbOrigins == 0 and numVubOrigins == 0 then break end

                -- set up cliques for the sides with an origin row
                if numVlbOrigins > 0 then
                    vlbs:for_each(function(binaryCol, bounds)
                        local val = bounds.originalBound.coef > 0 and 1 or 0
                        H.vecPush(vlbsClique, CliqueVar.new(binaryCol, val))
                    end)
                end
                if numVubOrigins > 0 then
                    vubs:for_each(function(binaryCol, bounds)
                        local val = bounds.originalBound.coef < 0 and 1 or 0
                        H.vecPush(vubsClique, CliqueVar.new(binaryCol, val))
                    end)
                end

                -- clique cover (clears the covers, which stay empty without cliques)
                cliquetable:cliqueCover(vlbsClique, vlbsCover)
                H.tick() -- (the port's yield point)
                cliquetable:cliqueCover(vubsClique, vubsCover)
                H.tick() -- (the port's yield point)

                local function mergeCliques(cover, boundsMap, baseBound, direction)
                    for c = 0, cover.n - 1 do
                        local clique = cover[c]
                        if clique.n >= 2 then
                            -- find an unconsumed row to reuse and remove the rest
                            local row = -1
                            for v = 0, clique.n - 1 do
                                local var = clique[v]
                                local bounds = boundsMap:find(var.col).value_
                                local currentrow = bounds.originalBound.origin
                                if currentrow >= 0 and not rowConsumed[currentrow] then
                                    rowConsumed[currentrow] = true
                                    if row == -1 then
                                        row = currentrow
                                    else
                                        self:removeRow(currentrow)
                                        numRowsRemoved = numRowsRemoved + 1
                                    end
                                end
                            end
                            if row ~= -1 then
                                -- origin is invalidated when row bounds change, so the
                                -- row must still be one-sided

                                -- rewrite the reused row with the aggregated constraint
                                self:unlinkRow(row)
                                self:addToMatrix(row, col, 1.0)
                                numRowsModified = numRowsModified + 1

                                local rowBound = HighsCDouble.new(baseBound)
                                for v = 0, clique.n - 1 do
                                    local var = clique[v]
                                    local bounds = boundsMap:find(var.col).value_
                                    local a = bounds.standardBound.coef
                                    numVarsLifted = numVarsLifted + 1
                                    if var.val == 1 then
                                        self:addToMatrix(row, var.col, -direction * a)
                                    else
                                        self:addToMatrix(row, var.col, direction * a)
                                        rowBound:add(direction * a)
                                    end
                                end

                                if direction > 0 then
                                    self:changeRowLower(row, rowBound:double())
                                    self:changeRowUpper(row, kHighsInf)
                                else
                                    self:changeRowLower(row, -kHighsInf)
                                    self:changeRowUpper(row, rowBound:double())
                                end
                            end
                        end
                    end
                end

                if lb > -kHighsInf then mergeCliques(vlbsCover, vlbs, lb, 1) end
                if ub < kHighsInf then mergeCliques(vubsCover, vubs, ub, -1) end
            until true
        end
    end

    -- (the "Implied variable bound aggregation: ..." dev log line is dropped)
    local _ = numRowsRemoved + numRowsModified + numVarsLifted
end
