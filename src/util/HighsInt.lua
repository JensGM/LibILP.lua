-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/util/HighsInt.h and HighsType.h, HiGHS 1.16.0. MIT licence.
--
-- The typedefs have no counterpart: HighsInt and HighsUInt are whole Lua
-- numbers (PORTING.md, "Numbers"), HighsBool (uint8_t, used where
-- vector<bool> would not be thread-safe) is a boolean or 0/1 as each file
-- says. What is left is the macro of the printf format of a HighsInt, which
-- is bare in H (PORTING.md: macros are bare): HiGHS is built without
-- HIGHSINT64, so a HighsInt is an int and prints with "d".
local H = LibILP.highs

H.HIGHSINT64 = false
H.HIGHSINT_FORMAT = "d"
