-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/ipm/hipo/factorhighs/ReturnValues.h, HiGHS 1.16.0. MIT licence.
--
-- enum RetValue: Hipo.RetValue.kRetOk and, as a plain enum, Hipo.kRetOk.
local H = LibILP.highs
local Hipo = H.Hipo

Hipo.RetValue = {
    kRetOk = 0,
    kRetInvalidInput = 1,
    kRetOutOfMemory = 2,
    kRetInvalidPivot = 3,
    kRetOrderingError = 4,
    kRetIntOverflow = 5,
    kRetInvalidPointer = 6,
    kRetGeneric = 7,
}
for name, value in pairs(Hipo.RetValue) do Hipo[name] = value end
