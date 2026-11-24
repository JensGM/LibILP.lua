-- This file is part of LibILP, a Lua port of HiGHS (https://highs.dev).
-- Ported from highs/qpsolver/qpconst.hpp, HiGHS 1.16.0. MIT licence.
--
-- The enums of the active set QP solver. They are enum classes, so they are
-- reached only as H.QpSolverStatus.OK, H.QpModelStatus.kOptimal and so on.
local H = LibILP.highs

H.QpSolverStatus = { OK = 0, NOTPOSITIVDEFINITE = 1, DEGENERATE = 2, kError = 3 }

H.QpModelStatus = {
    kNotset = 0,
    kUndetermined = 1,
    kOptimal = 2,
    kUnbounded = 3,
    kInfeasible = 4,
    kIterationLimit = 5,
    kTimeLimit = 6,
    kLargeNullspace = 7,
    kNonConvex = 8,
    kInterrupt = 9,
    kError = 10,
}

H.BasisStatus = {
    kInactive = 0,
    kActiveAtLower = 1,
    kActiveAtUpper = 2,
    kInactiveInBasis = 3,
}
