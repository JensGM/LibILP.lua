-- From check/TestFortranAPI.f90, HiGHS 1.16.0. MIT licence.
--
-- Not applicable (see PORTING.md, Scope): the file is a Fortran program
-- (fortrantest) that solves one small LP through HiGHS's Fortran interface
-- (highs_fortran_api), a binding that does not exist in Lua. It is kept as one
-- case under the program's name, and skipped.
dofile("tests/load.lua")()

TEST_CASE("fortrantest", "[fortrantest]", function()
    SKIP("the Fortran interface: a binding that does not exist in Lua")
end)
