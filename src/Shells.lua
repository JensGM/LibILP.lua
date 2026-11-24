-- The classes of HiGHS that the tests use and that are not ported yet, as
-- shells: making one raises "not ported: <name>". A line is taken out of
-- this file when the class's own file (named beside it) is written; the
-- file is gone when the port is complete.
local H = LibILP.highs

local function shell(name) H[name] = H[name] or H.shell(name) end

shell("HPresolve")         -- src/presolve/HPresolve.lua          (package 6)
shell("HighsCliqueTable")  -- src/mip/HighsCliqueTable.lua        (package 7)
shell("HighsMipSolver")    -- src/mip/HighsMipSolver.lua          (package 8)

-- Namespaces: ipx:: is H.Ipx, HiPO is there if H.Hipo is (package 11).
H.Ipx = H.Ipx or { LpSolver = H.shell("Ipx.LpSolver"), Parameters = H.shell("Ipx.Parameters") }
H.Hipo = H.Hipo or H.shell("Hipo")
H.HIPO = H.HIPO or H.Hipo
