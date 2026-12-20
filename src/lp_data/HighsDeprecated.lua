-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/lp_data/HighsDeprecated.cpp, HiGHS 1.16.0. MIT licence.
--
-- The deprecated methods of the class Highs (lp_data/Highs.lua). Each gives a deprecation message
-- and calls the method that replaces it. The overloads are one method, as in Highs.lua:
--   setHighsOptionValue(option, value)    a boolean, a number or a string
--   getHighsOptionValue(option)           returns status, value
--   getHighsOptionType(option)            returns status, type
--   getHighsInfoValue(info)               returns status, value
-- setHighsLogfile(logfile) and setHighsOutput(output) take a file that is not used, as in HiGHS.
-- getModelStatus(scaled_model), the deprecated overload of getModelStatus, is in Highs.lua.
local H = LibILP.highs

local Highs = H.Highs
local HighsStatus = H.HighsStatus

function Highs:setLogCallback(user_log_callback, user_log_callback_data)
    self:deprecationMessage("setLogCallback", "setCallback")
    self.options_.log_options.user_log_callback = user_log_callback
    self.options_.log_options.user_log_callback_data = user_log_callback_data
    return HighsStatus.kOk
end

-- HighsStatus setHighsOptionValue(const std::string& option, const bool value), and the overloads
-- for HighsInt, double, std::string and const char*
function Highs:setHighsOptionValue(option, value)
    self:deprecationMessage("setHighsOptionValue", "setOptionValue")
    return self:setOptionValue(option, value)
end

function Highs:readHighsOptions(filename)
    self:deprecationMessage("readHighsOptions", "readOptions")
    return self:readOptions(filename)
end

function Highs:passHighsOptions(options)
    self:deprecationMessage("passHighsOptions", "passOptions")
    return self:passOptions(options)
end

-- HighsStatus getHighsOptionValue(const std::string& option, bool& value), and the overloads for
-- HighsInt&, double& and std::string&: returns status, value
function Highs:getHighsOptionValue(option)
    self:deprecationMessage("getHighsOptionValue", "getOptionValue")
    return self:getOptionValue(option)
end

-- returns status, type
function Highs:getHighsOptionType(option)
    self:deprecationMessage("getHighsOptionType", "getOptionType")
    return self:getOptionType(option)
end

function Highs:resetHighsOptions()
    self:deprecationMessage("resetHighsOptions", "resetOptions")
    return self:resetOptions()
end

-- HighsStatus writeHighsOptions(const std::string& filename, const bool report_only_deviations = true)
function Highs:writeHighsOptions(filename, report_only_non_default_values)
    if report_only_non_default_values == nil then report_only_non_default_values = true end
    self:deprecationMessage("writeHighsOptions", "writeOptions")
    return self:writeOptions(filename, report_only_non_default_values)
end

function Highs:getHighsOptions()
    self:deprecationMessage("getHighsOptions", "getOptions")
    return self:getOptions()
end

function Highs:setHighsLogfile(logfile)
    self:deprecationMessage("setHighsLogfile", "None")
    self.options_.output_flag = false
    return HighsStatus.kOk
end

function Highs:setHighsOutput(output)
    self:deprecationMessage("setHighsOutput", "None")
    self.options_.output_flag = false
    return HighsStatus.kOk
end

function Highs:getHighsInfo()
    self:deprecationMessage("getHighsInfo", "getInfo")
    return self:getInfo()
end

-- HighsStatus getHighsInfoValue(const std::string& info, HighsInt& value), and the overload for
-- double&: returns status, value
function Highs:getHighsInfoValue(info)
    self:deprecationMessage("getHighsInfoValue", "getInfoValue")
    return self:getInfoValue(info)
end

function Highs:writeHighsInfo(filename)
    self:deprecationMessage("writeHighsInfo", "writeInfo")
    return self:writeInfo(filename)
end

function Highs:getHighsInfinity()
    self:deprecationMessage("getHighsInfinity", "getInfinity")
    return self:getInfinity()
end

function Highs:getHighsRunTime()
    self:deprecationMessage("getHighsRunTime", "getRunTime")
    return self:getRunTime()
end
