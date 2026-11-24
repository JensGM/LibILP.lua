-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsRanging.cpp and HighsRanging.h, HiGHS 1.16.0. MIT licence.
--
-- LP ranging data: the structs HighsRangingRecord and HighsRanging, getRangingData (the ranging
-- computation over the optimal simplex basis of the HEkk instance of a HighsLpSolverObject) and
-- writeRangingFile.
--
--   local ranging = H.HighsRanging.new()
--   ranging:invalidate(), ranging:clear()
--   ranging:copy(), ranging:assign(other)       the copy constructor and the copy assignment
--   status = H.getRangingData(ranging, solver_object)      ranging is cleared and filled in place
--   H.writeRangingFile(file, lp, objective_function_value, basis, solution, ranging, style)
--       file is a FILE* as io/HighsIO.lua describes it: anything with write (H.stdout, H.fopen)
--
-- Read from other files when called, not when loaded: highsLogUser and highsDoubleToString
-- (io/HighsIO), statusToString (lp_data/HighsModelUtils), and of the solver object's
-- ekk_instance_ (simplex/HEkk) status_.initialised_for_solve, unscaleSimplex(lp),
-- ftran(column, expected_density), info_ and basis_.
local H = LibILP.highs

local HVector = H.HVector
local HighsStatus = H.HighsStatus
local HighsModelStatus = H.HighsModelStatus
local HighsLogType = H.HighsLogType
local ObjSense = H.ObjSense
local kHighsInf = H.kHighsInf
local vecNew, vecClear = H.vecNew, H.vecClear
local fabs = math.abs
local string_format = string.format

-- std::min and std::max: the first argument unless the second is strictly smaller (larger)
local function min(a, b)
    if b < a then return b end
    return a
end
local function max(a, b)
    if a < b then return b end
    return a
end

local function highsLogUser(...) return H.highsLogUser(...) end

-- to = from (the copy assignment of a std::vector), into the table `to`
local function vecSet(to, from)
    local n = from.n
    for i = 0, n - 1 do to[i] = from[i] end
    to.n = n
end

-- to = {from.begin() + first, from.begin() + last}
local function vecSetRange(to, from, first, last)
    local n = last - first
    for i = 0, n - 1 do to[i] = from[first + i] end
    to.n = n
end

-- std::transform(v.cbegin(), v.cend(), v.begin(), std::negate<double>())
local function negate(v)
    for i = 0, v.n - 1 do v[i] = -v[i] end
end

local HighsRangingRecord = {}
HighsRangingRecord.__index = HighsRangingRecord
H.HighsRangingRecord = HighsRangingRecord

function HighsRangingRecord.new()
    return setmetatable({
        value_ = H.vec(),
        objective_ = H.vec(),
        in_var_ = H.vec(),
        ou_var_ = H.vec(),
    }, HighsRangingRecord)
end

function HighsRangingRecord:assign(record)
    vecSet(self.value_, record.value_)
    vecSet(self.objective_, record.objective_)
    vecSet(self.in_var_, record.in_var_)
    vecSet(self.ou_var_, record.ou_var_)
    return self
end

function HighsRangingRecord:copy() return HighsRangingRecord.new():assign(self) end

local HighsRanging = {}
HighsRanging.__index = HighsRanging
H.HighsRanging = HighsRanging

local record_names = { "col_cost_up", "col_cost_dn", "col_bound_up", "col_bound_dn", "row_bound_up", "row_bound_dn" }

function HighsRanging.new()
    return setmetatable({
        valid = false,
        col_cost_up = HighsRangingRecord.new(),
        col_cost_dn = HighsRangingRecord.new(),
        col_bound_up = HighsRangingRecord.new(),
        col_bound_dn = HighsRangingRecord.new(),
        row_bound_up = HighsRangingRecord.new(),
        row_bound_dn = HighsRangingRecord.new(),
    }, HighsRanging)
end

function HighsRanging:assign(ranging)
    self.valid = ranging.valid
    for _, name in ipairs(record_names) do self[name]:assign(ranging[name]) end
    return self
end

function HighsRanging:copy() return HighsRanging.new():assign(self) end

function HighsRanging:invalidate() self.valid = false end

function HighsRanging:clear()
    self:invalidate()
    vecClear(self.col_cost_up.value_)
    vecClear(self.col_cost_up.objective_)
    vecClear(self.col_cost_up.in_var_)
    vecClear(self.col_cost_up.ou_var_)
    vecClear(self.col_cost_dn.value_)
    vecClear(self.col_cost_dn.objective_)
    vecClear(self.col_cost_dn.in_var_)
    vecClear(self.col_cost_dn.ou_var_)
    vecClear(self.col_bound_up.value_)
    vecClear(self.col_bound_up.objective_)
    vecClear(self.col_bound_up.in_var_)
    vecClear(self.col_bound_up.ou_var_)
    vecClear(self.col_bound_dn.value_)
    vecClear(self.col_bound_dn.objective_)
    vecClear(self.col_bound_dn.in_var_)
    vecClear(self.col_bound_dn.ou_var_)
    vecClear(self.row_bound_up.value_)
    vecClear(self.row_bound_up.objective_)
    vecClear(self.row_bound_up.in_var_)
    vecClear(self.row_bound_up.ou_var_)
    vecClear(self.row_bound_dn.value_)
    vecClear(self.row_bound_dn.objective_)
    vecClear(self.row_bound_dn.in_var_)
    vecClear(self.row_bound_dn.ou_var_)
end

local function infProduct(value)
    -- Multiplying value and kHighsInf
    if value == 0 then
        return 0
    else
        return value * kHighsInf
    end
end

local function possInfProduct(poss_inf, value)
    -- Multiplying something that could be infinite and value
    if value == 0 then
        return 0
    else
        return poss_inf * value
    end
end

function H.getRangingData(ranging, solver_object)
    ranging:clear()
    if solver_object.model_status_ ~= HighsModelStatus.kOptimal then
        highsLogUser(solver_object.options_.log_options, HighsLogType.kError,
            "Cannot get ranging without an optimal solution\n")
        return HighsStatus.kError
    end
    local ekk_instance = solver_object.ekk_instance_
    if not ekk_instance.status_.initialised_for_solve then
        highsLogUser(solver_object.options_.log_options, HighsLogType.kError,
            "Cannot get ranging without a valid Simplex instance\n")
        return HighsStatus.kError
    end
    local use_lp = solver_object.lp_

    -- Unscale the simplex data if the LP has been solved in the scaled space
    ekk_instance:unscaleSimplex(use_lp)

    -- Aliases
    local simplex_info = ekk_instance.info_
    local simplex_basis = ekk_instance.basis_
    local value_ = simplex_info.workValue_
    local dual_ = simplex_info.workDual_
    local cost_ = simplex_info.workCost_
    local lower_ = simplex_info.workLower_
    local upper_ = simplex_info.workUpper_
    local Bvalue_ = simplex_info.baseValue_
    local Blower_ = simplex_info.baseLower_
    local Bupper_ = simplex_info.baseUpper_
    local Nflag_ = simplex_basis.nonbasicFlag_
    local Nmove_ = simplex_basis.nonbasicMove_
    local Bindex_ = simplex_basis.basicIndex_
    local matrix = use_lp.a_matrix_

    -- Local copies of scalars

    local numRow = use_lp.num_row_
    local numCol = use_lp.num_col_
    local numTotal = numCol + numRow
    local H_TT = 1e-13
    local H_INF = kHighsInf
    local objective = solver_object.highs_info_.objective_function_value

    -- Code written for minimization problems. Maximization problems are
    -- solved by using negated costs in the simplex solver and
    -- minimizing. Thus dual information in the simplex solver is
    -- negated for maximization problems. The objective has the right
    -- sign, though. Maximization problems are, thus, accommodated by
    -- applying the sign multiplier to dual information.
    local sense = 1
    if use_lp.sense_ == ObjSense.kMaximize then sense = -1 end

    local iWork_ = vecNew(numTotal, 0)
    local dWork_ = vecNew(numTotal, 0)
    local column = HVector.new()
    column:setup(numRow)

    local xi = H.vecCopy(Bvalue_)
    for i = 0, numRow - 1 do
        xi[i] = max(xi[i], Blower_[i])
        xi[i] = min(xi[i], Bupper_[i])
    end
    local dj = H.vecCopy(dual_)
    for j = 0, numTotal - 1 do
        if Nflag_[j] ~= 0 and (lower_[j] ~= upper_[j]) then
            if value_[j] == lower_[j] then dj[j] = max(dj[j], 0.0) end
            if value_[j] == upper_[j] then dj[j] = min(dj[j], 0.0) end
            if lower_[j] == -H_INF and upper_[j] == H_INF then dj[j] = 0 end
        end
    end
    --
    -- Ranging 1.2. prepare "delta" space
    --
    local dxi_inc = vecNew(numRow, 0)
    local dxi_dec = vecNew(numRow, 0)
    for i = 0, numRow - 1 do
        dxi_inc[i] = Bupper_[i] - xi[i]
        dxi_dec[i] = Blower_[i] - xi[i]
    end

    local ddj_inc = vecNew(numTotal, 0)
    local ddj_dec = vecNew(numTotal, 0)
    for j = 0, numTotal - 1 do
        if Nflag_[j] ~= 0 then
            ddj_inc[j] = (value_[j] == lower_[j]) and (H_INF) or (-dj[j])
            ddj_dec[j] = (value_[j] == upper_[j]) and (-H_INF) or (-dj[j])
        end
    end

    --
    -- Ranging 1.3. prepare "theta" space
    --
    local tol_a = 1e-9
    local THETA_INF = H_INF / 1e40

    local txj_inc = vecNew(numTotal, THETA_INF) -- theta
    local axj_inc = vecNew(numTotal, 0) -- alpha
    local ixj_inc = vecNew(numTotal, -1) -- i-out
    local wxj_inc = vecNew(numTotal, 0) -- which bound is limiting
    local jxj_inc = vecNew(numTotal, -1) -- j = n(i), (with bound flip)

    local txj_dec = vecNew(numTotal, -THETA_INF)
    local axj_dec = vecNew(numTotal, 0)
    local ixj_dec = vecNew(numTotal, -1)
    local wxj_dec = vecNew(numTotal, 0)
    local jxj_dec = vecNew(numTotal, -1)

    local tci_inc = vecNew(numRow, THETA_INF) -- theta
    local aci_inc = vecNew(numRow, 0) -- alpha
    local jci_inc = vecNew(numRow, -1) -- column index

    local tci_dec = vecNew(numRow, -THETA_INF)
    local aci_dec = vecNew(numRow, 0)
    local jci_dec = vecNew(numRow, -1)

    -- Major "theta" loop
    for j = 0, numTotal - 1 do
        -- Skip basic column
        if Nflag_[j] ~= 0 then
            -- Form updated column
            column:clear()
            matrix:collectAj(column, j, 1)

            local expected_density = ekk_instance.info_.col_aq_density
            ekk_instance:ftran(column, expected_density)
            local nWork = 0
            local column_index, column_array = column.index, column.array
            for k = 0, column.count - 1 do
                local iRow = column_index[k]
                local alpha = column_array[iRow]
                if fabs(alpha) > tol_a then
                    iWork_[nWork] = iRow
                    dWork_[nWork] = alpha
                    nWork = nWork + 1
                end
            end
            -- Standard primal ratio test
            local myt_inc = THETA_INF
            local myt_dec = -THETA_INF
            local myk_inc = -1
            local myk_dec = -1
            for k = 0, nWork - 1 do
                local i = iWork_[k]
                local alpha = dWork_[k]
                local theta_inc = (alpha < 0 and dxi_inc[i] or dxi_dec[i]) / -alpha
                local theta_dec = (alpha > 0 and dxi_inc[i] or dxi_dec[i]) / -alpha
                if myt_inc > theta_inc then myt_inc, myk_inc = theta_inc, k end
                if myt_dec < theta_dec then myt_dec, myk_dec = theta_dec, k end
            end

            if myk_inc ~= -1 then
                local i = iWork_[myk_inc]
                local alpha = dWork_[myk_inc]
                ixj_inc[j] = i
                axj_inc[j] = alpha
                txj_inc[j] = (alpha < 0 and dxi_inc[i] or dxi_dec[i]) / -alpha
                wxj_inc[j] = (alpha < 0 and 1 or -1)
            end

            if myk_dec ~= -1 then
                local i = iWork_[myk_dec]
                local alpha = dWork_[myk_dec]
                ixj_dec[j] = i
                axj_dec[j] = alpha
                txj_dec[j] = (alpha > 0 and dxi_inc[i] or dxi_dec[i]) / -alpha
                wxj_dec[j] = (alpha > 0 and 1 or -1)
            end

            -- Accumulated dual ratio test
            local myd_inc = ddj_inc[j]
            local myd_dec = ddj_dec[j]
            for k = 0, nWork - 1 do
                local i = iWork_[k]
                local alpha = dWork_[k]
                local theta_inc = (alpha < 0 and myd_inc or myd_dec) / -alpha
                local theta_dec = (alpha > 0 and myd_inc or myd_dec) / -alpha
                if tci_inc[i] > theta_inc then
                    tci_inc[i], aci_inc[i], jci_inc[i] = theta_inc, alpha, j
                end
                if tci_dec[i] < theta_dec then
                    tci_dec[i], aci_dec[i], jci_dec[i] = theta_dec, alpha, j
                end
            end
        end
    end

    -- Additional j-out for primal ratio test (considering bound flip)
    for j = 0, numTotal - 1 do
        if Nflag_[j] ~= 0 then
            -- J-out for x_j = l_j
            if Nmove_[j] == 1 then
                local value = value_[j] + txj_inc[j]
                if ixj_inc[j] ~= -1 and value <= upper_[j] then
                    jxj_inc[j] = Bindex_[ixj_inc[j]]
                elseif value > upper_[j] then
                    jxj_inc[j] = j
                end
            end
            -- J-out for x_j = u_j
            if Nmove_[j] == -1 then
                local value = value_[j] + txj_dec[j]
                if ixj_dec[j] ~= -1 and value >= lower_[j] then
                    jxj_dec[j] = Bindex_[ixj_dec[j]]
                elseif value < lower_[j] then
                    jxj_dec[j] = j
                end
            end
            -- J-out for free variable
            if lower_[j] == -H_INF and upper_[j] == H_INF then
                if ixj_inc[j] ~= -1 then
                    jxj_dec[j] = Bindex_[ixj_inc[j]]
                    jxj_inc[j] = jxj_dec[j]
                end
                if ixj_dec[j] ~= -1 then
                    jxj_dec[j] = Bindex_[ixj_dec[j]]
                    jxj_inc[j] = jxj_dec[j]
                end
            end
        end
    end

    --
    -- Ranging 2. cost ranging
    --
    local c_up_c, c_dn_c = vecNew(numTotal, 0), vecNew(numTotal, 0)
    local c_up_f, c_dn_f = vecNew(numTotal, 0), vecNew(numTotal, 0)
    local c_up_e, c_dn_e = vecNew(numTotal, 0), vecNew(numTotal, 0)
    local c_up_l, c_dn_l = vecNew(numTotal, 0), vecNew(numTotal, 0)

    --
    -- Ranging 2.1. nonbasic cost ranging
    --
    --  const HighsInt check_col = 2951;
    for j = 0, numCol - 1 do
        if Nflag_[j] ~= 0 then
            -- Primal value and its sign
            local value = value_[j]
            local vsign = (value > 0) and 1 or (value < 0 and -1 or 0)

            -- Increase c_j
            if ddj_inc[j] ~= H_INF then
                c_up_c[j] = cost_[j] + ddj_inc[j]
                c_up_f[j] = objective + sense * possInfProduct(ddj_inc[j], value) -- value * ddj_inc[j];
                c_up_e[j] = j
                c_up_l[j] = jxj_dec[j]
            else
                c_up_c[j] = H_INF
                c_up_f[j] = objective + sense * infProduct(vsign) -- vsign * H_INF;
                c_up_e[j] = -1
                c_up_l[j] = -1
            end

            -- Decrease c_j
            if ddj_dec[j] ~= H_INF then
                c_dn_c[j] = cost_[j] + ddj_dec[j]
                c_dn_f[j] = objective + sense * possInfProduct(ddj_dec[j], value) -- value * ddj_dec[j];
                c_dn_e[j] = j
                c_dn_l[j] = jxj_inc[j]
            else
                -- (HiGHS writes the c_up_ entries here, not c_dn_: ported as it is)
                c_up_c[j] = -H_INF
                c_up_f[j] = objective - sense * infProduct(vsign) -- vsign * H_INF;
                c_up_e[j] = -1
                c_up_l[j] = -1
            end
        end
    end

    --
    -- Ranging 2.2. basic cost ranging
    --

    for i = 0, numRow - 1 do
        if Bindex_[i] < numCol then
            -- Primal variable and its sign
            local j, je = Bindex_[i], nil
            local value = xi[i]
            local vsign = (value > 0) and 1 or (value < 0 and -1 or 0)

            -- Increase c_i
            if jci_inc[i] ~= -1 then
                c_up_c[j] = cost_[j] + tci_inc[i]
                c_up_f[j] = objective + sense * possInfProduct(tci_inc[i], value) -- value * tci_inc[i];
                je = jci_inc[i]
                c_up_e[j] = je
                c_up_l[j] = Nmove_[je] > 0 and jxj_inc[je] or jxj_dec[je]
            else
                c_up_c[j] = H_INF
                c_up_f[j] = objective + sense * infProduct(vsign) -- vsign * H_INF;
                c_up_e[j] = -1
                c_up_l[j] = -1
            end

            -- Decrease c_i
            if jci_dec[i] ~= -1 then
                c_dn_c[j] = cost_[j] + tci_dec[i]
                c_dn_f[j] = objective + sense * possInfProduct(tci_dec[i], value) -- value * tci_dec[i];
                je = jci_dec[i]
                c_dn_e[j] = je
                c_dn_l[j] = Nmove_[je] > 0 and jxj_inc[je] or jxj_dec[je]
            else
                c_dn_c[j] = -H_INF
                c_dn_f[j] = objective - sense * infProduct(vsign) -- H_INF * vsign;
                c_dn_e[j] = -1
                c_dn_l[j] = -1
            end
        end
    end

    --
    -- Ranging 3. bounds ranging
    --
    local b_up_b, b_dn_b = vecNew(numTotal, 0), vecNew(numTotal, 0)
    local b_up_f, b_dn_f = vecNew(numTotal, 0), vecNew(numTotal, 0)
    local b_up_e, b_dn_e = vecNew(numTotal, 0), vecNew(numTotal, 0)
    local b_up_l, b_dn_l = vecNew(numTotal, 0), vecNew(numTotal, 0)

    --
    -- Ranging 3.1. nonbasic bounds ranging
    --
    for j = 0, numTotal - 1 do
        if Nflag_[j] ~= 0 then
            -- FREE variable
            if lower_[j] == -H_INF and upper_[j] == H_INF then
                b_up_b[j] = H_INF
                b_up_f[j] = objective
                b_up_e[j] = -1
                b_up_l[j] = -1
                b_dn_b[j] = -H_INF
                b_dn_f[j] = objective
                b_dn_e[j] = -1
                b_dn_l[j] = -1
            else
                -- Dual value and its sign
                local dualv = dj[j]
                local dsign = (dualv > 0) and 1 or (dualv < 0 and -1 or 0)

                -- Increase x_j
                if ixj_inc[j] ~= -1 then
                    local i = ixj_inc[j]
                    b_up_b[j] = value_[j] + txj_inc[j]
                    b_up_f[j] = objective + sense * possInfProduct(txj_inc[j], dualv) -- txj_inc[j] * dualv;
                    b_up_e[j] = wxj_inc[j] > 0 and jci_inc[i] or jci_dec[i]
                    b_up_l[j] = Bindex_[i]
                else
                    b_up_b[j] = H_INF
                    b_up_f[j] = objective + sense * infProduct(dsign) -- H_INF * dsign;
                    b_up_e[j] = -1
                    b_up_l[j] = -1
                end

                -- Check if b_up_b > upper
                if value_[j] ~= upper_[j] and b_up_b[j] > upper_[j] then
                    b_up_b[j] = upper_[j]
                    b_up_f[j] = objective + sense * (upper_[j] - lower_[j]) * dualv
                    b_up_e[j] = j
                    b_up_l[j] = j
                end

                -- Decrease x_j
                if ixj_dec[j] ~= -1 then
                    local i = ixj_dec[j]
                    b_dn_b[j] = value_[j] + txj_dec[j]
                    b_dn_f[j] = objective + sense * possInfProduct(txj_dec[j], dualv) -- txj_dec[j] * dualv;
                    b_dn_e[j] = wxj_dec[j] > 0 and jci_inc[i] or jci_dec[i]
                    b_dn_l[j] = Bindex_[i]
                else
                    b_dn_b[j] = -H_INF
                    b_dn_f[j] = objective - sense * infProduct(dsign) -- H_INF * dsign;
                    b_dn_e[j] = -1
                    b_dn_l[j] = -1
                end

                -- Check if b_dn_b < lower
                if value_[j] ~= lower_[j] and b_dn_b[j] < lower_[j] then
                    b_dn_b[j] = lower_[j]
                    b_dn_f[j] = objective + sense * (lower_[j] - upper_[j]) * dualv
                    b_dn_e[j] = j
                    b_dn_l[j] = j
                end
            end
        end
    end

    --
    -- Ranging 3.2. basic bounds ranging
    --
    for i = 0, numRow - 1 do
        for dir = -1, 1, 2 do
            local j = Bindex_[i]
            -- double& newx, newf, HighsInt& j_enter, j_leave: the vector written, at entry j
            local newx = dir == -1 and b_dn_b or b_up_b
            local newf = dir == -1 and b_dn_f or b_up_f
            local j_enter = dir == -1 and b_dn_e or b_up_e
            local j_leave = dir == -1 and b_dn_l or b_up_l

            local j_in = dir == -1 and jci_inc[i] or jci_dec[i]
            local a_in = dir == -1 and aci_inc[i] or aci_dec[i]
            if j_in ~= -1 then
                local jmove = Nmove_[j_in]
                local i_out = jmove > 0 and ixj_inc[j_in] or ixj_dec[j_in]
                local j_out = jmove > 0 and jxj_inc[j_in] or jxj_dec[j_in]
                local w_out = jmove > 0 and wxj_inc[j_in] or wxj_dec[j_in]
                local tt = jmove > 0 and txj_inc[j_in] or txj_dec[j_in]
                if j_out == j_in then
                    -- Bound flip
                    local delta = jmove * (upper_[j_in] - lower_[j_in])
                    newx[j] = xi[i] - delta * a_in
                    newf[j] = objective + sense * delta * dual_[j_in]
                    j_enter[j] = j_in
                    j_leave[j] = j_out
                elseif j_out ~= -1 then
                    -- Regular
                    local delta = w_out > 0 and dxi_inc[i_out] or dxi_dec[i_out]
                    local a_out = jmove > 0 and axj_inc[j_in] or axj_dec[j_in]
                    newx[j] = xi[i] + delta * a_in / a_out
                    newf[j] = objective + sense * tt * dual_[j_in]
                    j_enter[j] = j_in
                    j_leave[j] = j_out
                else
                    -- Primal ratio test failed - change unlimitedly
                    --
                    -- While still limited by its own bounds
                    --
                    -- Its own bounds could just be inf
                    newx[j] = dir == -1 and lower_[j] or upper_[j]
                    newf[j] = objective
                    j_enter[j] = -1
                    j_leave[j] = -1
                end
            else
                -- Dual ratio test failed - just stay
                newx[j] = xi[i]
                newf[j] = objective
                j_enter[j] = -1
                j_leave[j] = -1
            end
        end
    end

    --
    -- Ranging 4.1.1 Trim small value to zero
    --

    for j = 0, numCol - 1 do
        if fabs(c_up_c[j]) < H_TT then c_up_c[j] = 0 end
        if fabs(c_dn_c[j]) < H_TT then c_dn_c[j] = 0 end
        if fabs(b_up_b[j]) < H_TT then b_up_b[j] = 0 end
        if fabs(b_dn_b[j]) < H_TT then b_dn_b[j] = 0 end
    end
    do
        local j = numCol
        for i = 0, numRow - 1 do
            if fabs(b_up_b[j]) < H_TT then b_up_b[j] = 0 end
            if fabs(b_dn_b[j]) < H_TT then b_dn_b[j] = 0 end
            j = j + 1
        end
    end

    --
    -- Ranging 4.2. Put to output buffer
    --

    if sense > 0 then
        vecSet(ranging.col_cost_up.value_, c_up_c)
        vecSet(ranging.col_cost_dn.value_, c_dn_c)
        vecSet(ranging.col_cost_up.objective_, c_up_f)
        vecSet(ranging.col_cost_dn.objective_, c_dn_f)
        vecSet(ranging.col_cost_up.in_var_, c_up_e)
        vecSet(ranging.col_cost_dn.in_var_, c_dn_e)
        vecSet(ranging.col_cost_up.ou_var_, c_up_l)
        vecSet(ranging.col_cost_dn.ou_var_, c_dn_l)
    else
        -- For maximization problems, flip data and negate the cost values
        vecSet(ranging.col_cost_up.value_, c_dn_c)
        vecSet(ranging.col_cost_dn.value_, c_up_c)
        vecSet(ranging.col_cost_up.objective_, c_dn_f)
        vecSet(ranging.col_cost_dn.objective_, c_up_f)
        vecSet(ranging.col_cost_up.in_var_, c_dn_e)
        vecSet(ranging.col_cost_dn.in_var_, c_up_e)
        vecSet(ranging.col_cost_up.ou_var_, c_dn_l)
        vecSet(ranging.col_cost_dn.ou_var_, c_up_l)
        negate(ranging.col_cost_up.value_)
        negate(ranging.col_cost_dn.value_)
    end

    vecSetRange(ranging.col_bound_up.value_, b_up_b, 0, numCol)
    vecSetRange(ranging.col_bound_dn.value_, b_dn_b, 0, numCol)
    vecSetRange(ranging.col_bound_up.objective_, b_up_f, 0, numCol)
    vecSetRange(ranging.col_bound_dn.objective_, b_dn_f, 0, numCol)
    vecSetRange(ranging.col_bound_up.in_var_, b_up_e, 0, numCol)
    vecSetRange(ranging.col_bound_dn.in_var_, b_dn_e, 0, numCol)
    vecSetRange(ranging.col_bound_up.ou_var_, b_up_l, 0, numCol)
    vecSetRange(ranging.col_bound_dn.ou_var_, b_dn_l, 0, numCol)

    -- Flip all data and negate the row bound values
    vecSetRange(ranging.row_bound_up.value_, b_dn_b, numCol, numTotal)
    negate(ranging.row_bound_up.value_)

    vecSetRange(ranging.row_bound_dn.value_, b_up_b, numCol, numTotal)
    negate(ranging.row_bound_dn.value_)

    vecSetRange(ranging.row_bound_up.objective_, b_dn_f, numCol, numTotal)
    vecSetRange(ranging.row_bound_dn.objective_, b_up_f, numCol, numTotal)
    vecSetRange(ranging.row_bound_up.in_var_, b_dn_e, numCol, numTotal)
    vecSetRange(ranging.row_bound_dn.in_var_, b_up_e, numCol, numTotal)
    vecSetRange(ranging.row_bound_up.ou_var_, b_dn_l, numCol, numTotal)
    vecSetRange(ranging.row_bound_dn.ou_var_, b_up_l, numCol, numTotal)

    ranging.valid = true
    local log_dev_level = solver_object.options_.log_dev_level
    if log_dev_level and log_dev_level ~= 0 then
        H.writeRangingFile(H.stdout, use_lp, solver_object.highs_info_.objective_function_value,
            solver_object.basis_, solver_object.solution_, ranging, H.kSolutionStylePretty)
    end
    return HighsStatus.kOk
end

-- fprintf(file, format, ...)
local function fprintf(file, format, ...) file:write(string_format(format, ...)) end

function H.writeRangingFile(file, lp, objective_function_value, basis, solution, ranging, style)
    local highsDoubleToString, statusToString = H.highsDoubleToString, H.statusToString
    local kRangingValueToStringTolerance = H.kRangingValueToStringTolerance
    if not ranging.valid then
        fprintf(file, "None\n")
        return
    end
    fprintf(file, "Valid\n")
    local pretty = style == H.kSolutionStylePretty
    local pretty_cost_format =
        "%6d   %4s  %-10.4g %-10.4g            %-10.4g            %-10.4g " ..
        "%-10.4g %-s\n"
    local raw_cost_format = "%-s %s %s %s %s\n"

    local pretty_bound_format =
        "%6d   %4s  %-10.4g %-10.4g %-10.4g %-10.4g %-10.4g %-10.4g %-10.4g " ..
        "%-s\n"
    local raw_bound_format = "%-s %s %s %s %s\n"

    local dn_objective
    local up_objective
    local dn_value
    local up_value

    local objective = highsDoubleToString(objective_function_value, kRangingValueToStringTolerance)
    fprintf(file, "Objective %s\n", objective)
    if pretty then
        fprintf(file,
            "\n                                            Cost ranging\n" ..
            "Column Status  DownObj    Down                  Value             " ..
            "    Up         UpObj      Name\n")
    else
        fprintf(file, "\n# Cost ranging\n")
    end
    for iCol = 0, lp.num_col_ - 1 do
        local name = lp.col_names_[iCol]
        if pretty then
            fprintf(file, pretty_cost_format, iCol,
                statusToString(basis.col_status[iCol], lp.col_lower_[iCol], lp.col_upper_[iCol]),
                ranging.col_cost_dn.objective_[iCol],
                ranging.col_cost_dn.value_[iCol], lp.col_cost_[iCol],
                ranging.col_cost_up.value_[iCol],
                ranging.col_cost_up.objective_[iCol], name)
        else
            dn_objective = highsDoubleToString(ranging.col_cost_dn.objective_[iCol], kRangingValueToStringTolerance)
            up_objective = highsDoubleToString(ranging.col_cost_up.objective_[iCol], kRangingValueToStringTolerance)
            dn_value = highsDoubleToString(ranging.col_cost_dn.value_[iCol], kRangingValueToStringTolerance)
            up_value = highsDoubleToString(ranging.col_cost_up.value_[iCol], kRangingValueToStringTolerance)
            fprintf(file, raw_cost_format, name, dn_objective, dn_value, up_value, up_objective)
        end
    end
    if pretty then
        fprintf(file,
            "\n                                            Bound ranging\n" ..
            "Column Status  DownObj    Down       Lower      Value      Upper " ..
            "     Up         UpObj      Name\n")
    else
        fprintf(file, "\n# Bound ranging\n# Columns\n")
    end
    for iCol = 0, lp.num_col_ - 1 do
        local name = lp.col_names_[iCol]
        if pretty then
            fprintf(file, pretty_bound_format, iCol,
                statusToString(basis.col_status[iCol], lp.col_lower_[iCol], lp.col_upper_[iCol]),
                ranging.col_bound_dn.objective_[iCol],
                ranging.col_bound_dn.value_[iCol], lp.col_lower_[iCol],
                solution.col_value[iCol], lp.col_upper_[iCol],
                ranging.col_bound_up.value_[iCol],
                ranging.col_bound_up.objective_[iCol], name)
        else
            dn_objective = highsDoubleToString(ranging.col_bound_dn.objective_[iCol], kRangingValueToStringTolerance)
            up_objective = highsDoubleToString(ranging.col_bound_up.objective_[iCol], kRangingValueToStringTolerance)
            dn_value = highsDoubleToString(ranging.col_bound_dn.value_[iCol], kRangingValueToStringTolerance)
            up_value = highsDoubleToString(ranging.col_bound_up.value_[iCol], kRangingValueToStringTolerance)
            fprintf(file, raw_bound_format, name, dn_objective, dn_value, up_value, up_objective)
        end
    end

    if pretty then
        fprintf(file,
            "                                            Bound ranging\n" ..
            "   Row Status  DownObj    Down       Lower      Value      Upper " ..
            "     Up         UpObj      Name\n")
    else
        fprintf(file, "# Rows\n")
    end
    for iRow = 0, lp.num_row_ - 1 do
        local name = lp.row_names_[iRow]
        if pretty then
            fprintf(file, pretty_bound_format, iRow,
                statusToString(basis.row_status[iRow], lp.row_lower_[iRow], lp.row_upper_[iRow]),
                ranging.row_bound_dn.objective_[iRow],
                ranging.row_bound_dn.value_[iRow], lp.row_lower_[iRow],
                solution.row_value[iRow], lp.row_upper_[iRow],
                ranging.row_bound_up.value_[iRow],
                ranging.row_bound_up.objective_[iRow], name)
        else
            dn_objective = highsDoubleToString(ranging.row_bound_dn.objective_[iRow], kRangingValueToStringTolerance)
            up_objective = highsDoubleToString(ranging.row_bound_up.objective_[iRow], kRangingValueToStringTolerance)
            dn_value = highsDoubleToString(ranging.row_bound_dn.value_[iRow], kRangingValueToStringTolerance)
            up_value = highsDoubleToString(ranging.row_bound_up.value_[iRow], kRangingValueToStringTolerance)
            fprintf(file, raw_bound_format, name, dn_objective, dn_value, up_value, up_objective)
        end
    end
end
