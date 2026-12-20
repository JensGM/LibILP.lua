-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/pricing.hpp, HiGHS 1.16.0. MIT licence.
--
-- Pricing is an abstract class in HiGHS. A pricing here is any table with
-- the three methods
--
--   minidx = pricing:price(x, gradient)
--   pricing:update_weights(aq, ep, p, q)
--   pricing:recompute()
--
-- as DantzigPricing, DevexPricing and SteepestEdgePricing have them; their
-- metatables fall back on this one, whose methods are pure virtual.
local H = LibILP.highs

local Pricing = {}
Pricing.__index = Pricing
H.Pricing = Pricing

function Pricing:price(x, gradient) error("Pricing::price is pure virtual", 2) end

function Pricing:update_weights(aq, ep, p, q) error("Pricing::update_weights is pure virtual", 2) end

function Pricing:recompute() error("Pricing::recompute is pure virtual", 2) end
