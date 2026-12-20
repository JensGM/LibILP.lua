-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/model/HighsModel.cpp and HighsModel.h, HiGHS 1.16.0. MIT licence.
--
--   model:equal(other), and model == other     bool operator==(const HighsModel&) const
--   model:copy(), model:assign(other)          the copy constructor and the copy assignment
local H = LibILP.highs

local HighsStatus = H.HighsStatus
local HighsLp = H.HighsLp
local HighsHessian = H.HighsHessian
local vecAssign = H.vecAssign

local HighsModel = {}
HighsModel.__index = HighsModel
H.HighsModel = HighsModel

function HighsModel.new() return setmetatable({ lp_ = HighsLp.new(), hessian_ = HighsHessian.new() }, HighsModel) end

function HighsModel:copy() return setmetatable({ lp_ = self.lp_:copy(), hessian_ = self.hessian_:copy() }, HighsModel) end

function HighsModel:assign(model)
    self.lp_ = model.lp_:copy()
    self.hessian_ = model.hessian_:copy()
    return self
end

function HighsModel:equal(model)
    local equal = self:equalButForNames(model)
    equal = self.lp_:equalNames(model.lp_) and equal
    return equal
end
HighsModel.__eq = HighsModel.equal

function HighsModel:equalButForNames(model)
    local equal = self.lp_:equalButForNames(model.lp_)
    equal = self.hessian_:equal(model.hessian_) and equal
    return equal
end

function HighsModel:isQp() return (self.hessian_.dim_ ~= 0 or self.hessian_:isOracle()) end

function HighsModel:isMip() return self.lp_:isMip() end

function HighsModel:isEmpty() return (self.lp_.num_col_ == 0 and self.lp_.num_row_ == 0) end

function HighsModel:needsMods(infinite_cost) return self.lp_:needsMods(infinite_cost) end

function HighsModel:hasMods() return self.lp_:hasMods() end

function HighsModel:lpHessianDimensionsCompatible(log_options)
    if not self.hessian_:isEmpty() and self.lp_.num_col_ < self.hessian_:dim() then return HighsStatus.kError end
    return HighsStatus.kOk
end

function HighsModel:assess(options)
    local lp_status = self.lp_:assess(options)
    local hessian_status = self.hessian_:assess(options)
    if lp_status == HighsStatus.kError or hessian_status == HighsStatus.kError or
        self:lpHessianDimensionsCompatible(options.log_options) == HighsStatus.kError then
        return HighsStatus.kError
    end
    if lp_status == HighsStatus.kWarning or hessian_status == HighsStatus.kWarning then return HighsStatus.kWarning end
    return HighsStatus.kOk
end

function HighsModel:clear()
    self.lp_:clear()
    self.hessian_:clear()
end

function HighsModel:objectiveValue(solution)
    return self.hessian_:objectiveValue(solution) + self.lp_:objectiveValue(solution)
end

function HighsModel:objectiveGradient(solution, gradient)
    if self:isQp() then
        self.hessian_:product(solution, gradient)
    else
        vecAssign(gradient, self.lp_.num_col_, 0)
    end
    for iCol = 0, self.lp_.num_col_ - 1 do gradient[iCol] = gradient[iCol] + self.lp_.col_cost_[iCol] end
end
