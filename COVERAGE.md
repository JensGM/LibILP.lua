# Coverage of the HiGHS sources

Every source file under `reference/HiGHS/highs/` and `reference/HiGHS/extern/`
(.h, .hpp, .hh, .c, .cc, .cpp), HiGHS 1.16.0, and where it stands in the port.
Audit of 2026-11-24. States: **a** ported (a Lua file exists under `src/`,
same path and name or named in a Lua file's header); **b** being written (its
part has an owner); **c** not applicable (PORTING.md, Scope); **d** nobody's.
A file of a part in progress that already has a Lua file counts as **a**.

| State | Files | Lines |
|---|---:|---:|
| a ported | 568 | 196053 |
| b being written | 14 | 1729 |
| c not applicable | 22 | 38045 |
| d nobody's | 0 | 0 |

Files of **a** whose Lua file is under a third of the C++ lines (C++ lines
summed over all files merged into that Lua file):

| Lua file | Lua lines | C++ lines | Sources | Why (a guess) |
|---|---:|---:|---|---|
| `src/extern/amd/SuiteSparse_config.lua` | 33 | 110 | extern/amd/SuiteSparse_config.c, extern/amd/SuiteSparse_config.h | C configuration macros and printf hooks; nothing to carry over |
| `src/extern/amd/amd.lua` | 79 | 494 | extern/amd/amd.h, extern/amd/amd_internal.h | headers: long documentation comments, prototypes and macros |
| `src/extern/amd/amd_info.lua` | 29 | 125 | extern/amd/amd_info.c | amd_info only prints statistics: output dropped |
| `src/extern/metis/GKlib/GKlib.lua` | 61 | 305 | extern/metis/GKlib/gk_arch.h, extern/metis/GKlib/gk_defs.h, extern/metis/GKlib/GKlib.h, extern/metis/GKlib/gk_macros.h, extern/metis/GKlib/gk_mangle.h, extern/metis/GKlib/gk_struct.h, extern/metis/GKlib/gk_types.h | headers of macros, typedefs and prototypes |
| `src/extern/metis/libmetis/metislib.lua` | 83 | 666 | extern/metis/libmetis/defs.h, extern/metis/libmetis/gklib_defs.h, extern/metis/libmetis/macros.h, extern/metis/libmetis/metislib.h, extern/metis/libmetis/metis_mangle.h, extern/metis/libmetis/proto.h, extern/metis/libmetis/stdheaders.h, extern/metis/libmetis/struct.h | headers of macros, structs and prototypes |
| `src/ipm/basiclu/basiclu_initialize.lua` | 27 | 143 | highs/ipm/basiclu/basiclu_initialize.c, highs/ipm/basiclu/basiclu_initialize.h | C wrapper: argument checks and long doc comment |
| `src/ipm/basiclu/basiclu_solve_dense.lua` | 34 | 121 | highs/ipm/basiclu/basiclu_solve_dense.c, highs/ipm/basiclu/basiclu_solve_dense.h | C wrapper: argument checks and long doc comment |
| `src/ipm/basiclu/basiclu_solve_for_update.lua` | 64 | 248 | highs/ipm/basiclu/basiclu_solve_for_update.c, highs/ipm/basiclu/basiclu_solve_for_update.h | C wrapper: argument checks and long doc comment |
| `src/ipm/basiclu/basiclu_solve_sparse.lua` | 52 | 175 | highs/ipm/basiclu/basiclu_solve_sparse.c, highs/ipm/basiclu/basiclu_solve_sparse.h | C wrapper: argument checks and long doc comment |
| `src/ipm/basiclu/basiclu_update.lua` | 33 | 169 | highs/ipm/basiclu/basiclu_update.c, highs/ipm/basiclu/basiclu_update.h | C wrapper: argument checks and long doc comment |
| `src/ipm/hipo/factorhighs/DataCollector.lua` | 55 | 410 | highs/ipm/hipo/factorhighs/DataCollector.cpp, highs/ipm/hipo/factorhighs/DataCollector.h | statistics and timing collection only in a build HiGHS does not make: no-ops |
| `src/ipm/hipo/factorhighs/Timing.lua` | 30 | 113 | highs/ipm/hipo/factorhighs/Timing.h | timer enum; the timing is dropped |
| `src/ipm/ipx/info.lua` | 29 | 151 | highs/ipm/ipx/info.cc, highs/ipm/ipx/info.h | the formatted output (operator<<) is dropped |
| `src/ipm/ipx/ipx_c.lua` | 42 | 130 | highs/ipm/ipx/ipx_c.cc, highs/ipm/ipx/ipx_c.h | the C interface of IPX, mostly argument passing |
| `src/mip/HighsDebugSol.lua` | 50 | 449 | highs/mip/HighsDebugSol.cpp, highs/mip/HighsDebugSol.h | only the HIGHS_DEBUGSOL-off version (empty methods): the checking version is not ported |
| `src/pdlp/cupdlp/cupdlp_defs.lua` | 105 | 463 | highs/pdlp/cupdlp/cupdlp_defs.h, highs/pdlp/cupdlp/cupdlp.h | C structs and macros, CUDA parts left out |
| `src/pdlp/cupdlp/glbopts.lua` | 69 | 342 | highs/pdlp/cupdlp/glbopts.h | C macros (allocation, printing, CUDA) folded |
| `src/pdlp/hipdlp/logger.lua` | 96 | 306 | highs/pdlp/hipdlp/logger.cc, highs/pdlp/hipdlp/logger.hpp | logging: output dropped |
| `src/util/HighsInt.lua` | 13 | 57 | highs/util/HighsInt.h, highs/util/HighsType.h | typedefs: only the format macro remains |

## What was nobody's

At the audit (2026-11-24, before this porting), these 18 files (2,635 lines)
belonged to no part. All were small; they are ported now:

| Path | Lines | Lua file |
|---|---:|---|
| `extern/pdqsort/pdqsort.h` | 532 | `src/extern/pdqsort/pdqsort.lua` |
| `highs/lp_data/HighsAnalysis.h` | 23 | `src/lp_data/HighsAnalysis.lua` |
| `highs/parallel/HighsCombinable.h` | 116 | `src/parallel/HighsParallel.lua` |
| `highs/parallel/HighsMutex.h` | 123 | `src/parallel/HighsParallel.lua` |
| `highs/parallel/HighsParallel.h` | 143 | `src/parallel/HighsParallel.lua` |
| `highs/parallel/HighsSpinMutex.h` | 52 | `src/parallel/HighsParallel.lua` |
| `highs/simplex/HSimplexDebug.cpp` | 145 | `src/simplex/HSimplexDebug.lua` |
| `highs/simplex/HSimplexDebug.h` | 48 | `src/simplex/HSimplexDebug.lua` |
| `highs/simplex/HSimplexReport.cpp` | 77 | `src/simplex/HSimplexReport.lua` |
| `highs/simplex/HSimplexReport.h` | 21 | `src/simplex/HSimplexReport.lua` |
| `highs/simplex/SimplexTimer.h` | 414 | `src/simplex/SimplexTimer.lua` |
| `highs/util/FactorTimer.h` | 199 | `src/util/FactorTimer.lua` |
| `highs/util/HighsInt.h` | 36 | `src/util/HighsInt.lua` |
| `highs/util/HighsMatrixPic.cpp` | 157 | `src/util/HighsMatrixPic.lua` |
| `highs/util/HighsMatrixPic.h` | 42 | `src/util/HighsMatrixPic.lua` |
| `highs/util/HighsMemoryAllocation.h` | 63 | `src/util/HighsMemoryAllocation.lua` |
| `highs/util/HighsTimer.h` | 423 | `src/util/HighsTimer.lua` |
| `highs/util/HighsType.h` | 21 | `src/util/HighsInt.lua` |

## All files

| Path | Lines | State | Lua file or owner |
|---|---:|---|---|
| `extern/amd/amd_1.c` | 172 | a | `src/extern/amd/amd_1.lua` (AMD, in progress) |
| `extern/amd/amd_2.c` | 1761 | a | `src/extern/amd/amd_2.lua` (AMD, in progress) |
| `extern/amd/amd_aat.c` | 179 | a | `src/extern/amd/amd_aat.lua` (AMD, in progress) |
| `extern/amd/amd_control.c` | 70 | a | `src/extern/amd/amd_control.lua` (AMD, in progress) |
| `extern/amd/amd_defaults.c` | 37 | a | `src/extern/amd/amd_defaults.lua` (AMD, in progress) |
| `extern/amd/amd.h` | 357 | a | `src/extern/amd/amd.lua` (AMD, in progress) |
| `extern/amd/amd_info.c` | 125 | a | `src/extern/amd/amd_info.lua` (AMD, in progress) |
| `extern/amd/amd_internal.h` | 137 | a | `src/extern/amd/amd.lua` (AMD, in progress) |
| `extern/amd/amd_order.c` | 195 | a | `src/extern/amd/amd_order.lua` (AMD, in progress) |
| `extern/amd/amd_postorder.c` | 140 | a | `src/extern/amd/amd_postorder.lua` (AMD, in progress) |
| `extern/amd/amd_post_tree.c` | 105 | a | `src/extern/amd/amd_post_tree.lua` (AMD, in progress) |
| `extern/amd/amd_preprocess.c` | 107 | a | `src/extern/amd/amd_preprocess.lua` (AMD, in progress) |
| `extern/amd/amd_valid.c` | 93 | a | `src/extern/amd/amd_valid.lua` (AMD, in progress) |
| `extern/amd/SuiteSparse_config.c` | 54 | a | `src/extern/amd/SuiteSparse_config.lua` (AMD, in progress) |
| `extern/amd/SuiteSparse_config.h` | 56 | a | `src/extern/amd/SuiteSparse_config.lua` (AMD, in progress) |
| `extern/blas/myblas.cpp` | 24 | a | `src/extern/blas/myblas.lua` (BLAS, in progress) |
| `extern/blas/mycblas.h` | 117 | a | `src/extern/blas/mycblas.lua` (BLAS, in progress) |
| `extern/catch/catch.hpp` | 18861 | c | Catch2 test library |
| `extern/cli11/CLI11.hpp` | 11546 | c | CLI11 command-line library (the app) |
| `extern/HighsExtrasApiBinding.h` | 126 | b | HiPO (HighsExtras API) |
| `extern/HighsExtrasApi.cpp` | 91 | b | HiPO (HighsExtras API) |
| `extern/HighsExtrasApi.h` | 80 | b | HiPO (HighsExtras API) |
| `extern/HighsExtrasExternalDeps.cpp` | 36 | a | `src/ipm/HipoWrapper.lua` (HiPO (HighsExtras API), in progress) |
| `extern/HighsExtrasExternalDeps.h` | 224 | a | `src/ipm/HipoWrapper.lua` (HiPO (HighsExtras API), in progress) |
| `extern/HighsMetis.h` | 78 | a | `src/extern/metis/metis.lua` (METIS, in progress) |
| `extern/metis/GKlib/error.c` | 21 | a | `src/extern/metis/GKlib/error.lua` (METIS, in progress) |
| `extern/metis/GKlib/gk_arch.h` | 64 | a | `src/extern/metis/GKlib/GKlib.lua` (METIS, in progress) |
| `extern/metis/GKlib/gk_defs.h` | 19 | a | `src/extern/metis/GKlib/GKlib.lua` (METIS, in progress) |
| `extern/metis/GKlib/GKlib.h` | 61 | a | `src/extern/metis/GKlib/GKlib.lua` (METIS, in progress) |
| `extern/metis/GKlib/gk_macros.h` | 54 | a | `src/extern/metis/GKlib/GKlib.lua` (METIS, in progress) |
| `extern/metis/GKlib/gk_mangle.h` | 26 | a | `src/extern/metis/GKlib/GKlib.lua` (METIS, in progress) |
| `extern/metis/GKlib/gk_mkblas.h` | 51 | a | `src/extern/metis/libmetis/gklib.lua` (METIS, in progress) |
| `extern/metis/GKlib/gk_mkmemory.h` | 80 | a | `src/extern/metis/libmetis/gklib.lua` (METIS, in progress) |
| `extern/metis/GKlib/gk_mkpqueue.h` | 329 | a | `src/extern/metis/libmetis/gklib.lua` (METIS, in progress) |
| `extern/metis/GKlib/gk_mkrandom.h` | 89 | a | `src/extern/metis/libmetis/gklib.lua` (METIS, in progress) |
| `extern/metis/GKlib/gk_ms_inttypes.h` | 41 | b | METIS |
| `extern/metis/GKlib/gk_ms_stat.h` | 22 | b | METIS |
| `extern/metis/GKlib/gk_ms_stdint.h` | 41 | b | METIS |
| `extern/metis/GKlib/gk_proto.h` | 52 | b | METIS |
| `extern/metis/GKlib/gk_struct.h` | 66 | a | `src/extern/metis/GKlib/GKlib.lua` (METIS, in progress) |
| `extern/metis/GKlib/gk_types.h` | 15 | a | `src/extern/metis/GKlib/GKlib.lua` (METIS, in progress) |
| `extern/metis/GKlib/mcore.c` | 176 | a | `src/extern/metis/GKlib/mcore.lua` (METIS, in progress) |
| `extern/metis/GKlib/memory.c` | 23 | a | `src/extern/metis/GKlib/memory.lua` (METIS, in progress) |
| `extern/metis/GKlib/random.c` | 37 | a | `src/extern/metis/GKlib/random.lua` (METIS, in progress) |
| `extern/metis/libmetis/auxapi.c` | 27 | a | `src/extern/metis/libmetis/auxapi.lua` (METIS, in progress) |
| `extern/metis/libmetis/balance.c` | 491 | a | `src/extern/metis/libmetis/balance.lua` (METIS, in progress) |
| `extern/metis/libmetis/bucketsort.c` | 44 | a | `src/extern/metis/libmetis/bucketsort.lua` (METIS, in progress) |
| `extern/metis/libmetis/coarsen.c` | 898 | a | `src/extern/metis/libmetis/coarsen.lua` (METIS, in progress) |
| `extern/metis/libmetis/compress.c` | 231 | a | `src/extern/metis/libmetis/compress.lua` (METIS, in progress) |
| `extern/metis/libmetis/contig.c` | 83 | a | `src/extern/metis/libmetis/contig.lua` (METIS, in progress) |
| `extern/metis/libmetis/defs.h` | 39 | a | `src/extern/metis/libmetis/metislib.lua` (METIS, in progress) |
| `extern/metis/libmetis/fm.c` | 527 | a | `src/extern/metis/libmetis/fm.lua` (METIS, in progress) |
| `extern/metis/libmetis/gklib.c` | 38 | a | `src/extern/metis/libmetis/gklib.lua` (METIS, in progress) |
| `extern/metis/libmetis/gklib_defs.h` | 33 | a | `src/extern/metis/libmetis/metislib.lua` (METIS, in progress) |
| `extern/metis/libmetis/graph.c` | 268 | a | `src/extern/metis/libmetis/graph.lua` (METIS, in progress) |
| `extern/metis/libmetis/initpart.c` | 385 | a | `src/extern/metis/libmetis/initpart.lua` (METIS, in progress) |
| `extern/metis/libmetis/macros.h` | 59 | a | `src/extern/metis/libmetis/metislib.lua` (METIS, in progress) |
| `extern/metis/libmetis/mcutil.c` | 162 | a | `src/extern/metis/libmetis/mcutil.lua` (METIS, in progress) |
| `extern/metis/libmetis/metislib.h` | 37 | a | `src/extern/metis/libmetis/metislib.lua` (METIS, in progress) |
| `extern/metis/libmetis/metis_mangle.h` | 163 | a | `src/extern/metis/libmetis/metislib.lua` (METIS, in progress) |
| `extern/metis/libmetis/mmd.c` | 598 | a | `src/extern/metis/libmetis/mmd.lua` (METIS, in progress) |
| `extern/metis/libmetis/ometis.c` | 661 | a | `src/extern/metis/libmetis/ometis.lua` (METIS, in progress) |
| `extern/metis/libmetis/options.c` | 260 | a | `src/extern/metis/libmetis/options.lua` (METIS, in progress) |
| `extern/metis/libmetis/proto.h` | 189 | a | `src/extern/metis/libmetis/metislib.lua` (METIS, in progress) |
| `extern/metis/libmetis/refine.c` | 99 | a | `src/extern/metis/libmetis/refine.lua` (METIS, in progress) |
| `extern/metis/libmetis/separator.c` | 57 | a | `src/extern/metis/libmetis/separator.lua` (METIS, in progress) |
| `extern/metis/libmetis/sfm.c` | 581 | a | `src/extern/metis/libmetis/sfm.lua` (METIS, in progress) |
| `extern/metis/libmetis/sort.cpp` | 12 | a | `src/extern/metis/libmetis/sort.lua` (METIS, in progress) |
| `extern/metis/libmetis/srefine.c` | 152 | a | `src/extern/metis/libmetis/srefine.lua` (METIS, in progress) |
| `extern/metis/libmetis/stdheaders.h` | 29 | a | `src/extern/metis/libmetis/metislib.lua` (METIS, in progress) |
| `extern/metis/libmetis/struct.h` | 117 | a | `src/extern/metis/libmetis/metislib.lua` (METIS, in progress) |
| `extern/metis/libmetis/util.c` | 59 | a | `src/extern/metis/libmetis/util.lua` (METIS, in progress) |
| `extern/metis/libmetis/wspace.c` | 91 | a | `src/extern/metis/libmetis/wspace.lua` (METIS, in progress) |
| `extern/metis/metis.h` | 189 | a | `src/extern/metis/metis.lua` (METIS, in progress) |
| `extern/OrderingPrint.h` | 9 | b | HiPO (ordering debug print) |
| `extern/pdqsort/pdqsort.h` | 532 | a | `src/extern/pdqsort/pdqsort.lua` |
| `extern/rcm/rcm.cpp` | 880 | a | `src/extern/rcm/rcm.lua` (RCM, in progress) |
| `extern/rcm/rcm.h` | 31 | a | `src/extern/rcm/rcm.lua` (RCM, in progress) |
| `extern/zstr/strict_fstream.hpp` | 237 | c | zstr/zlib (H.ZLIB_FOUND not set) |
| `extern/zstr/zstr.hpp` | 473 | c | zstr/zlib (H.ZLIB_FOUND not set) |
| `highs/HighsExternalApi.cpp` | 116 | c | loading external native libraries |
| `highs/HighsExternalApi.h` | 237 | a | `src/ipm/HipoWrapper.lua` |
| `highs/HighsExternalDeps.cpp` | 47 | a | `src/ipm/HipoWrapper.lua` |
| `highs/HighsExternalDeps.h` | 42 | a | `src/ipm/HipoWrapper.lua` |
| `highs/Highs.h` | 1933 | a | `src/lp_data/Highs.lua` |
| `highs/interfaces/highs_c_api.cpp` | 1836 | c | C and Fortran interfaces |
| `highs/interfaces/highs_c_api.h` | 2791 | c | C and Fortran interfaces |
| `highs/io/Filereader.cpp` | 87 | a | `src/io/Filereader.lua` |
| `highs/io/Filereader.h` | 45 | a | `src/io/Filereader.lua` |
| `highs/io/FilereaderLp.cpp` | 265 | a | `src/io/FilereaderLp.lua` |
| `highs/io/FilereaderLp.h` | 49 | a | `src/io/FilereaderLp.lua` |
| `highs/io/FilereaderMps.cpp` | 86 | a | `src/io/FilereaderMps.lua` |
| `highs/io/FilereaderMps.h` | 27 | a | `src/io/FilereaderMps.lua` |
| `highs/io/HighsIO.cpp` | 386 | a | `src/io/HighsIO.lua` |
| `highs/io/HighsIO.h` | 126 | a | `src/io/HighsIO.lua` |
| `highs/io/HMpsFF.cpp` | 2113 | a | `src/io/HMpsFF.lua` |
| `highs/io/HMpsFF.h` | 245 | a | `src/io/HMpsFF.lua` |
| `highs/io/HMPSIO.cpp` | 1004 | a | `src/io/HMPSIO.lua` |
| `highs/io/HMPSIO.h` | 78 | a | `src/io/HMPSIO.lua` |
| `highs/io/LoadOptions.cpp` | 62 | a | `src/lp_data/HighsOptions.lua` |
| `highs/io/LoadOptions.h` | 24 | a | `src/lp_data/HighsOptions.lua` |
| `highs/io/LpReader.cpp` | 1329 | a | `src/io/LpReader.lua` |
| `highs/io/LpReader.h` | 37 | a | `src/io/LpReader.lua` |
| `highs/ipm/basiclu/basiclu_factorize.c` | 132 | a | `src/ipm/basiclu/basiclu_factorize.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_factorize.h` | 256 | a | `src/ipm/basiclu/basiclu_factorize.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_get_factors.c` | 148 | a | `src/ipm/basiclu/basiclu_get_factors.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_get_factors.h` | 108 | a | `src/ipm/basiclu/basiclu_get_factors.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu.h` | 171 | a | `src/ipm/basiclu/basiclu.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_initialize.c` | 24 | a | `src/ipm/basiclu/basiclu_initialize.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_initialize.h` | 119 | a | `src/ipm/basiclu/basiclu_initialize.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_object.c` | 325 | a | `src/ipm/basiclu/basiclu_object.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_object.h` | 30 | a | `src/ipm/basiclu/basiclu_object.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_obj_factorize.h` | 34 | a | `src/ipm/basiclu/basiclu_object.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_obj_free.h` | 19 | a | `src/ipm/basiclu/basiclu_object.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_obj_get_factors.h` | 34 | a | `src/ipm/basiclu/basiclu_object.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_obj_initialize.h` | 46 | a | `src/ipm/basiclu/basiclu_object.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_obj_solve_dense.h` | 29 | a | `src/ipm/basiclu/basiclu_object.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_obj_solve_for_update.h` | 42 | a | `src/ipm/basiclu/basiclu_object.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_obj_solve_sparse.h` | 32 | a | `src/ipm/basiclu/basiclu_object.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_obj_update.h` | 31 | a | `src/ipm/basiclu/basiclu_object.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_solve_dense.c` | 46 | a | `src/ipm/basiclu/basiclu_solve_dense.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_solve_dense.h` | 75 | a | `src/ipm/basiclu/basiclu_solve_dense.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_solve_for_update.c` | 79 | a | `src/ipm/basiclu/basiclu_solve_for_update.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_solve_for_update.h` | 169 | a | `src/ipm/basiclu/basiclu_solve_for_update.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_solve_sparse.c` | 63 | a | `src/ipm/basiclu/basiclu_solve_sparse.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_solve_sparse.h` | 112 | a | `src/ipm/basiclu/basiclu_solve_sparse.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_update.c` | 44 | a | `src/ipm/basiclu/basiclu_update.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/basiclu_update.h` | 125 | a | `src/ipm/basiclu/basiclu_update.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_build_factors.c` | 442 | a | `src/ipm/basiclu/lu_build_factors.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_condest.c` | 124 | a | `src/ipm/basiclu/lu_condest.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_def.h` | 39 | a | `src/ipm/basiclu/lu_def.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_dfs.c` | 141 | a | `src/ipm/basiclu/lu_dfs.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_factorize_bump.c` | 60 | a | `src/ipm/basiclu/lu_factorize_bump.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_file.c` | 184 | a | `src/ipm/basiclu/lu_file.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_file.h` | 21 | a | `src/ipm/basiclu/lu_file.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_garbage_perm.c` | 53 | a | `src/ipm/basiclu/lu_garbage_perm.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_initialize.c` | 58 | a | `src/ipm/basiclu/lu_initialize.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_internal.c` | 358 | a | `src/ipm/basiclu/lu_internal.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_internal.h` | 224 | a | `src/ipm/basiclu/lu_internal.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_list.h` | 173 | a | `src/ipm/basiclu/lu_list.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_markowitz.c` | 188 | a | `src/ipm/basiclu/lu_markowitz.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_matrix_norm.c` | 51 | a | `src/ipm/basiclu/lu_matrix_norm.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_pivot.c` | 1247 | a | `src/ipm/basiclu/lu_pivot.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_residual_test.c` | 155 | a | `src/ipm/basiclu/lu_residual_test.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_setup_bump.c` | 199 | a | `src/ipm/basiclu/lu_setup_bump.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_singletons.c` | 512 | a | `src/ipm/basiclu/lu_singletons.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_solve_dense.c` | 129 | a | `src/ipm/basiclu/lu_solve_dense.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_solve_for_update.c` | 360 | a | `src/ipm/basiclu/lu_solve_for_update.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_solve_sparse.c` | 284 | a | `src/ipm/basiclu/lu_solve_sparse.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_solve_symbolic.c` | 48 | a | `src/ipm/basiclu/lu_solve_symbolic.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_solve_triangular.c` | 140 | a | `src/ipm/basiclu/lu_solve_triangular.lua` (BASICLU, in progress) |
| `highs/ipm/basiclu/lu_update.c` | 908 | a | `src/ipm/basiclu/lu_update.lua` (BASICLU, in progress) |
| `highs/ipm/hipo/auxiliary/Auxiliary.cpp` | 367 | a | `src/ipm/hipo/auxiliary/Auxiliary.lua` (HiPO, in progress) |
| `highs/ipm/hipo/auxiliary/Auxiliary.h` | 131 | a | `src/ipm/hipo/auxiliary/Auxiliary.lua` (HiPO, in progress) |
| `highs/ipm/hipo/auxiliary/IntConfig.h` | 26 | b | HiPO |
| `highs/ipm/hipo/auxiliary/KrylovMethods.cpp` | 191 | a | `src/ipm/hipo/auxiliary/KrylovMethods.lua` (HiPO, in progress) |
| `highs/ipm/hipo/auxiliary/KrylovMethods.h` | 29 | a | `src/ipm/hipo/auxiliary/KrylovMethods.lua` (HiPO, in progress) |
| `highs/ipm/hipo/auxiliary/Logger.cpp` | 53 | a | `src/ipm/hipo/auxiliary/Logger.lua` (HiPO, in progress) |
| `highs/ipm/hipo/auxiliary/Logger.h` | 93 | a | `src/ipm/hipo/auxiliary/Logger.lua` (HiPO, in progress) |
| `highs/ipm/hipo/auxiliary/VectorOperations.cpp` | 71 | a | `src/ipm/hipo/auxiliary/VectorOperations.lua` (HiPO, in progress) |
| `highs/ipm/hipo/auxiliary/VectorOperations.h` | 40 | a | `src/ipm/hipo/auxiliary/VectorOperations.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/Analyse.cpp` | 1458 | a | `src/ipm/hipo/factorhighs/Analyse.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/Analyse.h` | 129 | a | `src/ipm/hipo/factorhighs/Analyse.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/CallAndTimeBlas.cpp` | 114 | a | `src/ipm/hipo/factorhighs/CallAndTimeBlas.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/CallAndTimeBlas.h` | 45 | a | `src/ipm/hipo/factorhighs/CallAndTimeBlas.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/CliqueStack.cpp` | 81 | a | `src/ipm/hipo/factorhighs/CliqueStack.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/CliqueStack.h` | 82 | a | `src/ipm/hipo/factorhighs/CliqueStack.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/DataCollector.cpp` | 325 | a | `src/ipm/hipo/factorhighs/DataCollector.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/DataCollector.h` | 85 | a | `src/ipm/hipo/factorhighs/DataCollector.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/DenseFact.h` | 48 | a | `src/ipm/hipo/factorhighs/DenseFactHybrid.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/DenseFactHybrid.cpp` | 280 | a | `src/ipm/hipo/factorhighs/DenseFactHybrid.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/DenseFactKernel.cpp` | 291 | a | `src/ipm/hipo/factorhighs/DenseFactKernel.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/DgemmParallel.cpp` | 37 | a | `src/ipm/hipo/factorhighs/DgemmParallel.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/DgemmParallel.h` | 31 | a | `src/ipm/hipo/factorhighs/DgemmParallel.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/FactorHighs_c_api.cpp` | 104 | a | `src/ipm/hipo/factorhighs/FactorHighs_c_api.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/FactorHighs_c_api_example.c` | 143 | b | HiPO |
| `highs/ipm/hipo/factorhighs/FactorHighs_c_api.h` | 69 | a | `src/ipm/hipo/factorhighs/FactorHighs_c_api.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/FactorHighs.cpp` | 205 | a | `src/ipm/hipo/factorhighs/FactorHighs.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/FactorHighs.h` | 177 | a | `src/ipm/hipo/factorhighs/FactorHighs.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/FactorHighsOptions.h` | 23 | a | `src/ipm/hipo/factorhighs/FactorHighsOptions.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/FactorHighsSettings.h` | 61 | a | `src/ipm/hipo/factorhighs/FactorHighsSettings.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/Factorise.cpp` | 321 | a | `src/ipm/hipo/factorhighs/Factorise.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/Factorise.h` | 85 | a | `src/ipm/hipo/factorhighs/Factorise.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/FormatHandler.cpp` | 46 | a | `src/ipm/hipo/factorhighs/FormatHandler.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/FormatHandler.h` | 89 | a | `src/ipm/hipo/factorhighs/FormatHandler.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/HybridHybridFormatHandler.cpp` | 289 | a | `src/ipm/hipo/factorhighs/HybridHybridFormatHandler.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/HybridHybridFormatHandler.h` | 32 | a | `src/ipm/hipo/factorhighs/HybridHybridFormatHandler.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/HybridSolveHandler.cpp` | 636 | a | `src/ipm/hipo/factorhighs/HybridSolveHandler.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/HybridSolveHandler.h` | 43 | a | `src/ipm/hipo/factorhighs/HybridSolveHandler.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/KrylovMethodsIpm.cpp` | 82 | a | `src/ipm/hipo/factorhighs/KrylovMethodsIpm.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/KrylovMethodsIpm.h` | 44 | a | `src/ipm/hipo/factorhighs/KrylovMethodsIpm.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/Numeric.cpp` | 125 | a | `src/ipm/hipo/factorhighs/Numeric.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/Numeric.h` | 63 | a | `src/ipm/hipo/factorhighs/Numeric.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/ReturnValues.h` | 18 | a | `src/ipm/hipo/factorhighs/ReturnValues.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/SolveHandler.cpp` | 9 | a | `src/ipm/hipo/factorhighs/SolveHandler.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/SolveHandler.h` | 52 | a | `src/ipm/hipo/factorhighs/SolveHandler.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/Swaps.cpp` | 69 | a | `src/ipm/hipo/factorhighs/Swaps.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/Swaps.h` | 18 | a | `src/ipm/hipo/factorhighs/Swaps.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/Symbolic.cpp` | 104 | a | `src/ipm/hipo/factorhighs/Symbolic.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/Symbolic.h` | 233 | a | `src/ipm/hipo/factorhighs/Symbolic.lua` (HiPO, in progress) |
| `highs/ipm/hipo/factorhighs/Timing.h` | 113 | a | `src/ipm/hipo/factorhighs/Timing.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Control.cpp` | 37 | a | `src/ipm/hipo/ipm/Control.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Control.h` | 40 | a | `src/ipm/hipo/ipm/Control.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/FactorHighsSolver.cpp` | 705 | a | `src/ipm/hipo/ipm/FactorHighsSolver.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/FactorHighsSolver.h` | 66 | a | `src/ipm/hipo/ipm/FactorHighsSolver.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Info.h` | 76 | a | `src/ipm/hipo/ipm/Info.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/IpmData.cpp` | 8 | a | `src/ipm/hipo/ipm/IpmData.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/IpmData.h` | 34 | a | `src/ipm/hipo/ipm/IpmData.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Iterate.cpp` | 695 | a | `src/ipm/hipo/ipm/Iterate.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Iterate.h` | 179 | a | `src/ipm/hipo/ipm/Iterate.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/KktMatrix.cpp` | 352 | a | `src/ipm/hipo/ipm/KktMatrix.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/KktMatrix.h` | 57 | a | `src/ipm/hipo/ipm/KktMatrix.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/LinearSolver.h` | 95 | a | `src/ipm/hipo/ipm/LinearSolver.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Model.cpp` | 459 | a | `src/ipm/hipo/ipm/Model.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Model.h` | 147 | a | `src/ipm/hipo/ipm/Model.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Options.h` | 53 | a | `src/ipm/hipo/ipm/Options.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Parameters.h` | 83 | a | `src/ipm/hipo/ipm/Parameters.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/PreProcess.cpp` | 690 | a | `src/ipm/hipo/ipm/PreProcess.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/PreProcess.h` | 104 | a | `src/ipm/hipo/ipm/PreProcess.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Refine.cpp` | 213 | a | `src/ipm/hipo/ipm/Solver.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Solver.cpp` | 1584 | a | `src/ipm/hipo/ipm/Solver.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Solver.h` | 336 | a | `src/ipm/hipo/ipm/Solver.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/Status.h` | 101 | a | `src/ipm/hipo/ipm/Status.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/UpLookingSolver.cpp` | 293 | a | `src/ipm/hipo/ipm/UpLookingSolver.lua` (HiPO, in progress) |
| `highs/ipm/hipo/ipm/UpLookingSolver.h` | 73 | a | `src/ipm/hipo/ipm/UpLookingSolver.lua` (HiPO, in progress) |
| `highs/ipm/ipx/basiclu_kernel.cc` | 71 | a | `src/ipm/ipx/basiclu_kernel.lua` (IPX, in progress) |
| `highs/ipm/ipx/basiclu_kernel.h` | 20 | a | `src/ipm/ipx/basiclu_kernel.lua` (IPX, in progress) |
| `highs/ipm/ipx/basiclu_wrapper.cc` | 375 | a | `src/ipm/ipx/basiclu_wrapper.lua` (IPX, in progress) |
| `highs/ipm/ipx/basiclu_wrapper.h` | 53 | a | `src/ipm/ipx/basiclu_wrapper.lua` (IPX, in progress) |
| `highs/ipm/ipx/basis.cc` | 978 | a | `src/ipm/ipx/basis.lua` (IPX, in progress) |
| `highs/ipm/ipx/basis.h` | 342 | a | `src/ipm/ipx/basis.lua` (IPX, in progress) |
| `highs/ipm/ipx/conjugate_residuals.cc` | 217 | a | `src/ipm/ipx/conjugate_residuals.lua` (IPX, in progress) |
| `highs/ipm/ipx/conjugate_residuals.h` | 74 | a | `src/ipm/ipx/conjugate_residuals.lua` (IPX, in progress) |
| `highs/ipm/ipx/control.cc` | 151 | a | `src/ipm/ipx/control.lua` (IPX, in progress) |
| `highs/ipm/ipx/control.h` | 168 | a | `src/ipm/ipx/control.lua` (IPX, in progress) |
| `highs/ipm/ipx/crossover.cc` | 483 | a | `src/ipm/ipx/crossover.lua` (IPX, in progress) |
| `highs/ipm/ipx/crossover.h` | 157 | a | `src/ipm/ipx/crossover.lua` (IPX, in progress) |
| `highs/ipm/ipx/diagonal_precond.cc` | 70 | a | `src/ipm/ipx/diagonal_precond.lua` (IPX, in progress) |
| `highs/ipm/ipx/diagonal_precond.h` | 45 | a | `src/ipm/ipx/diagonal_precond.lua` (IPX, in progress) |
| `highs/ipm/ipx/forrest_tomlin.cc` | 368 | a | `src/ipm/ipx/forrest_tomlin.lua` (IPX, in progress) |
| `highs/ipm/ipx/forrest_tomlin.h` | 106 | a | `src/ipm/ipx/forrest_tomlin.lua` (IPX, in progress) |
| `highs/ipm/ipx/guess_basis.cc` | 242 | a | `src/ipm/ipx/guess_basis.lua` (IPX, in progress) |
| `highs/ipm/ipx/guess_basis.h` | 21 | a | `src/ipm/ipx/guess_basis.lua` (IPX, in progress) |
| `highs/ipm/ipx/indexed_vector.cc` | 30 | a | `src/ipm/ipx/indexed_vector.lua` (IPX, in progress) |
| `highs/ipm/ipx/indexed_vector.h` | 113 | a | `src/ipm/ipx/indexed_vector.lua` (IPX, in progress) |
| `highs/ipm/ipx/info.cc` | 124 | a | `src/ipm/ipx/info.lua` (IPX, in progress) |
| `highs/ipm/ipx/info.h` | 27 | a | `src/ipm/ipx/info.lua` (IPX, in progress) |
| `highs/ipm/ipx/ipm.cc` | 931 | a | `src/ipm/ipx/ipm.lua` (IPX, in progress) |
| `highs/ipm/ipx/ipm.h` | 94 | a | `src/ipm/ipx/ipm.lua` (IPX, in progress) |
| `highs/ipm/ipx/ipx_c.cc` | 83 | a | `src/ipm/ipx/ipx_c.lua` (IPX, in progress) |
| `highs/ipm/ipx/ipx_c.h` | 47 | a | `src/ipm/ipx/ipx_c.lua` (IPX, in progress) |
| `highs/ipm/ipx/ipx_config.h` | 9 | a | `src/ipm/ipx/ipx_status.lua` (IPX, in progress) |
| `highs/ipm/ipx/ipx_info.h` | 111 | a | `src/ipm/ipx/ipx_info.lua` (IPX, in progress) |
| `highs/ipm/ipx/ipx_internal.h` | 89 | a | `src/ipm/ipx/ipx_internal.lua` (IPX, in progress) |
| `highs/ipm/ipx/ipx_parameters.h` | 76 | a | `src/ipm/ipx/ipx_parameters.lua` (IPX, in progress) |
| `highs/ipm/ipx/ipx_status.h` | 57 | a | `src/ipm/ipx/ipx_status.lua` (IPX, in progress) |
| `highs/ipm/ipx/iterate.cc` | 683 | a | `src/ipm/ipx/iterate.lua` (IPX, in progress) |
| `highs/ipm/ipx/iterate.h` | 331 | a | `src/ipm/ipx/iterate.lua` (IPX, in progress) |
| `highs/ipm/ipx/kkt_solver_basis.cc` | 397 | a | `src/ipm/ipx/kkt_solver_basis.lua` (IPX, in progress) |
| `highs/ipm/ipx/kkt_solver_basis.h` | 66 | a | `src/ipm/ipx/kkt_solver_basis.lua` (IPX, in progress) |
| `highs/ipm/ipx/kkt_solver.cc` | 23 | a | `src/ipm/ipx/kkt_solver.lua` (IPX, in progress) |
| `highs/ipm/ipx/kkt_solver_diag.cc` | 120 | a | `src/ipm/ipx/kkt_solver_diag.lua` (IPX, in progress) |
| `highs/ipm/ipx/kkt_solver_diag.h` | 48 | a | `src/ipm/ipx/kkt_solver_diag.lua` (IPX, in progress) |
| `highs/ipm/ipx/kkt_solver.h` | 70 | a | `src/ipm/ipx/kkt_solver.lua` (IPX, in progress) |
| `highs/ipm/ipx/linear_operator.cc` | 10 | a | `src/ipm/ipx/linear_operator.lua` (IPX, in progress) |
| `highs/ipm/ipx/linear_operator.h` | 26 | a | `src/ipm/ipx/linear_operator.lua` (IPX, in progress) |
| `highs/ipm/ipx/lp_solver.cc` | 677 | a | `src/ipm/ipx/lp_solver.lua` (IPX, in progress) |
| `highs/ipm/ipx/lp_solver.h` | 204 | a | `src/ipm/ipx/lp_solver.lua` (IPX, in progress) |
| `highs/ipm/ipx/lu_factorization.cc` | 131 | a | `src/ipm/ipx/lu_factorization.lua` (IPX, in progress) |
| `highs/ipm/ipx/lu_factorization.h` | 79 | a | `src/ipm/ipx/lu_factorization.lua` (IPX, in progress) |
| `highs/ipm/ipx/lu_update.cc` | 70 | a | `src/ipm/ipx/lu_update.lua` (IPX, in progress) |
| `highs/ipm/ipx/lu_update.h` | 133 | a | `src/ipm/ipx/lu_update.lua` (IPX, in progress) |
| `highs/ipm/ipx/maxvolume.cc` | 337 | a | `src/ipm/ipx/maxvolume.lua` (IPX, in progress) |
| `highs/ipm/ipx/maxvolume.h` | 54 | a | `src/ipm/ipx/maxvolume.lua` (IPX, in progress) |
| `highs/ipm/ipx/model.cc` | 1528 | a | `src/ipm/ipx/model.lua` (IPX, in progress) |
| `highs/ipm/ipx/model.h` | 413 | a | `src/ipm/ipx/model.lua` (IPX, in progress) |
| `highs/ipm/ipx/multistream.h` | 52 | b | IPX |
| `highs/ipm/ipx/normal_matrix.cc` | 126 | a | `src/ipm/ipx/normal_matrix.lua` (IPX, in progress) |
| `highs/ipm/ipx/normal_matrix.h` | 44 | a | `src/ipm/ipx/normal_matrix.lua` (IPX, in progress) |
| `highs/ipm/ipx/power_method.h` | 44 | a | `src/ipm/ipx/power_method.lua` (IPX, in progress) |
| `highs/ipm/IpxSolution.h` | 32 | a | `src/ipm/IpxWrapper.lua` (IPX, in progress) |
| `highs/ipm/ipx/sparse_matrix.cc` | 382 | a | `src/ipm/ipx/sparse_matrix.lua` (IPX, in progress) |
| `highs/ipm/ipx/sparse_matrix.h` | 195 | a | `src/ipm/ipx/sparse_matrix.lua` (IPX, in progress) |
| `highs/ipm/ipx/sparse_utils.cc` | 92 | a | `src/ipm/ipx/sparse_utils.lua` (IPX, in progress) |
| `highs/ipm/ipx/sparse_utils.h` | 58 | a | `src/ipm/ipx/sparse_utils.lua` (IPX, in progress) |
| `highs/ipm/ipx/splitted_normal_matrix.cc` | 180 | a | `src/ipm/ipx/splitted_normal_matrix.lua` (IPX, in progress) |
| `highs/ipm/ipx/splitted_normal_matrix.h` | 69 | a | `src/ipm/ipx/splitted_normal_matrix.lua` (IPX, in progress) |
| `highs/ipm/ipx/starting_basis.cc` | 182 | a | `src/ipm/ipx/starting_basis.lua` (IPX, in progress) |
| `highs/ipm/ipx/starting_basis.h` | 39 | a | `src/ipm/ipx/starting_basis.lua` (IPX, in progress) |
| `highs/ipm/ipx/symbolic_invert.cc` | 183 | a | `src/ipm/ipx/symbolic_invert.lua` (IPX, in progress) |
| `highs/ipm/ipx/symbolic_invert.h` | 29 | a | `src/ipm/ipx/symbolic_invert.lua` (IPX, in progress) |
| `highs/ipm/ipx/timer.cc` | 16 | a | `src/ipm/ipx/timer.lua` (IPX, in progress) |
| `highs/ipm/ipx/timer.h` | 25 | a | `src/ipm/ipx/timer.lua` (IPX, in progress) |
| `highs/ipm/ipx/utils.cc` | 95 | a | `src/ipm/ipx/utils.lua` (IPX, in progress) |
| `highs/ipm/ipx/utils.h` | 37 | a | `src/ipm/ipx/utils.lua` (IPX, in progress) |
| `highs/ipm/IpxWrapper.cpp` | 1500 | a | `src/ipm/IpxWrapper.lua` (IPX, in progress) |
| `highs/ipm/IpxWrapper.h` | 103 | a | `src/ipm/IpxWrapper.lua` (IPX, in progress) |
| `highs/lp_data/HConst.h` | 507 | a | `src/lp_data/HConst.lua` |
| `highs/lp_data/HighsAnalysis.h` | 23 | a | `src/lp_data/HighsAnalysis.lua` |
| `highs/lp_data/HighsCallback.cpp` | 284 | a | `src/lp_data/HighsCallback.lua` |
| `highs/lp_data/HighsCallback.h` | 106 | a | `src/lp_data/HighsCallback.lua` |
| `highs/lp_data/HighsCallbackStruct.h` | 78 | a | `src/lp_data/HighsCallbackStruct.lua` |
| `highs/lp_data/Highs.cpp` | 5213 | a | `src/lp_data/Highs.lua` |
| `highs/lp_data/HighsDebug.cpp` | 54 | a | `src/lp_data/HighsDebug.lua` |
| `highs/lp_data/HighsDebug.h` | 34 | a | `src/lp_data/HighsDebug.lua` |
| `highs/lp_data/HighsDeprecated.cpp` | 181 | a | `src/lp_data/HighsDeprecated.lua` |
| `highs/lp_data/HighsIis.cpp` | 1290 | a | `src/lp_data/HighsIis.lua` |
| `highs/lp_data/HighsIis.h` | 139 | a | `src/lp_data/HighsIis.lua` |
| `highs/lp_data/HighsInfo.cpp` | 441 | a | `src/lp_data/HighsInfo.lua` |
| `highs/lp_data/HighsInfoDebug.cpp` | 175 | a | `src/lp_data/HighsInfoDebug.lua` |
| `highs/lp_data/HighsInfoDebug.h` | 27 | a | `src/lp_data/HighsInfoDebug.lua` |
| `highs/lp_data/HighsInfo.h` | 460 | a | `src/lp_data/HighsInfo.lua` |
| `highs/lp_data/HighsInterface.cpp` | 4677 | a | `src/lp_data/HighsInterface.lua` |
| `highs/lp_data/HighsLp.cpp` | 903 | a | `src/lp_data/HighsLp.lua` |
| `highs/lp_data/HighsLp.h` | 117 | a | `src/lp_data/HighsLp.lua` |
| `highs/lp_data/HighsLpSolverObject.h` | 49 | a | `src/lp_data/HighsLpSolverObject.lua` |
| `highs/lp_data/HighsLpUtils.cpp` | 3878 | a | `src/lp_data/HighsLpUtils.lua` |
| `highs/lp_data/HighsLpUtils.h` | 335 | a | `src/lp_data/HighsLpUtils.lua` |
| `highs/lp_data/HighsMipSolverObject.h` | 47 | a | `src/lp_data/HighsSolve.lua` |
| `highs/lp_data/HighsModelUtils.cpp` | 1718 | a | `src/lp_data/HighsModelUtils.lua` |
| `highs/lp_data/HighsModelUtils.h` | 137 | a | `src/lp_data/HighsModelUtils.lua` |
| `highs/lp_data/HighsOptions.cpp` | 1180 | a | `src/lp_data/HighsOptions.lua` |
| `highs/lp_data/HighsOptions.h` | 1814 | a | `src/lp_data/HighsOptions.lua` |
| `highs/lp_data/HighsQpSolverObject.h` | 47 | a | `src/lp_data/HighsSolve.lua` |
| `highs/lp_data/HighsRanging.cpp` | 733 | a | `src/lp_data/HighsRanging.lua` |
| `highs/lp_data/HighsRanging.h` | 43 | a | `src/lp_data/HighsRanging.lua` |
| `highs/lp_data/HighsRunData.cpp` | 248 | a | `src/lp_data/HighsRunData.lua` |
| `highs/lp_data/HighsRunData.h` | 233 | a | `src/lp_data/HighsRunData.lua` |
| `highs/lp_data/HighsSolution.cpp` | 2483 | a | `src/lp_data/HighsSolution.lua` |
| `highs/lp_data/HighsSolutionDebug.cpp` | 490 | a | `src/lp_data/HighsSolutionDebug.lua` |
| `highs/lp_data/HighsSolutionDebug.h` | 87 | a | `src/lp_data/HighsSolutionDebug.lua` |
| `highs/lp_data/HighsSolution.h` | 186 | a | `src/lp_data/HighsSolution.lua` |
| `highs/lp_data/HighsSolve.cpp` | 1084 | a | `src/lp_data/HighsSolve.lua` |
| `highs/lp_data/HighsSolve.h` | 41 | a | `src/lp_data/HighsSolve.lua` |
| `highs/lp_data/HighsStatus.cpp` | 48 | a | `src/lp_data/HighsStatus.lua` |
| `highs/lp_data/HighsStatus.h` | 29 | a | `src/lp_data/HighsStatus.lua` |
| `highs/lp_data/HStruct.h` | 294 | a | `src/lp_data/HStruct.lua` |
| `highs/mip/feasibilityjump.hh` | 813 | a | `src/mip/feasibilityjump.lua` (MIP solver, in progress) |
| `highs/mip/HighsCliqueTable.cpp` | 2408 | a | `src/mip/HighsCliqueTable.lua` (MIP solver, in progress) |
| `highs/mip/HighsCliqueTable.h` | 382 | a | `src/mip/HighsCliqueTable.lua` (MIP solver, in progress) |
| `highs/mip/HighsConflictPool.cpp` | 217 | a | `src/mip/HighsConflictPool.lua` (MIP solver, in progress) |
| `highs/mip/HighsConflictPool.h` | 127 | a | `src/mip/HighsConflictPool.lua` (MIP solver, in progress) |
| `highs/mip/HighsCutGeneration.cpp` | 1485 | a | `src/mip/HighsCutGeneration.lua` (MIP solver, in progress) |
| `highs/mip/HighsCutGeneration.h` | 116 | a | `src/mip/HighsCutGeneration.lua` (MIP solver, in progress) |
| `highs/mip/HighsCutPool.cpp` | 664 | a | `src/mip/HighsCutPool.lua` (MIP solver, in progress) |
| `highs/mip/HighsCutPool.h` | 196 | a | `src/mip/HighsCutPool.lua` (MIP solver, in progress) |
| `highs/mip/HighsDebugSol.cpp` | 316 | a | `src/mip/HighsDebugSol.lua` (MIP solver, in progress) |
| `highs/mip/HighsDebugSol.h` | 133 | a | `src/mip/HighsDebugSol.lua` (MIP solver, in progress) |
| `highs/mip/HighsDomainChange.h` | 48 | a | `src/mip/HighsDomainChange.lua` (MIP solver, in progress) |
| `highs/mip/HighsDomain.cpp` | 4213 | a | `src/mip/HighsDomain.lua` (MIP solver, in progress) |
| `highs/mip/HighsDomain.h` | 898 | a | `src/mip/HighsDomain.lua` (MIP solver, in progress) |
| `highs/mip/HighsDynamicRowMatrix.cpp` | 199 | a | `src/mip/HighsDynamicRowMatrix.lua` (MIP solver, in progress) |
| `highs/mip/HighsDynamicRowMatrix.h` | 102 | a | `src/mip/HighsDynamicRowMatrix.lua` (MIP solver, in progress) |
| `highs/mip/HighsFeasibilityJump.cpp` | 139 | a | `src/mip/HighsFeasibilityJump.lua` (MIP solver, in progress) |
| `highs/mip/HighsGFkSolve.cpp` | 106 | a | `src/mip/HighsGFkSolve.lua` (MIP solver, in progress) |
| `highs/mip/HighsGFkSolve.h` | 439 | a | `src/mip/HighsGFkSolve.lua` (MIP solver, in progress) |
| `highs/mip/HighsImplications.cpp` | 1072 | a | `src/mip/HighsImplications.lua` (MIP solver, in progress) |
| `highs/mip/HighsImplications.h` | 287 | a | `src/mip/HighsImplications.lua` (MIP solver, in progress) |
| `highs/mip/HighsLpAggregator.cpp` | 59 | a | `src/mip/HighsLpAggregator.lua` (MIP solver, in progress) |
| `highs/mip/HighsLpAggregator.h` | 50 | a | `src/mip/HighsLpAggregator.lua` (MIP solver, in progress) |
| `highs/mip/HighsLpRelaxation.cpp` | 1669 | a | `src/mip/HighsLpRelaxation.lua` (MIP solver, in progress) |
| `highs/mip/HighsLpRelaxation.h` | 378 | a | `src/mip/HighsLpRelaxation.lua` (MIP solver, in progress) |
| `highs/mip/HighsMachineSchedSeparator.cpp` | 336 | a | `src/mip/HighsMachineSchedSeparator.lua` (MIP solver, in progress) |
| `highs/mip/HighsMachineSchedSeparator.h` | 71 | a | `src/mip/HighsMachineSchedSeparator.lua` (MIP solver, in progress) |
| `highs/mip/HighsMipSolver.cpp` | 1679 | a | `src/mip/HighsMipSolver.lua` (MIP solver, in progress) |
| `highs/mip/HighsMipSolverData.cpp` | 3103 | a | `src/mip/HighsMipSolverData.lua` (MIP solver, in progress) |
| `highs/mip/HighsMipSolverData.h` | 296 | a | `src/mip/HighsMipSolverData.lua` (MIP solver, in progress) |
| `highs/mip/HighsMipSolver.h` | 188 | a | `src/mip/HighsMipSolver.lua` (MIP solver, in progress) |
| `highs/mip/HighsMipWorker.cpp` | 214 | a | `src/mip/HighsMipWorker.lua` (MIP solver, in progress) |
| `highs/mip/HighsMipWorker.h` | 193 | a | `src/mip/HighsMipWorker.lua` (MIP solver, in progress) |
| `highs/mip/HighsModkSeparator.cpp` | 267 | a | `src/mip/HighsModkSeparator.lua` (MIP solver, in progress) |
| `highs/mip/HighsModkSeparator.h` | 60 | a | `src/mip/HighsModkSeparator.lua` (MIP solver, in progress) |
| `highs/mip/HighsNodeQueue.cpp` | 444 | a | `src/mip/HighsNodeQueue.lua` (MIP solver, in progress) |
| `highs/mip/HighsNodeQueue.h` | 312 | a | `src/mip/HighsNodeQueue.lua` (MIP solver, in progress) |
| `highs/mip/HighsObjectiveFunction.cpp` | 124 | a | `src/mip/HighsObjectiveFunction.lua` (MIP solver, in progress) |
| `highs/mip/HighsObjectiveFunction.h` | 71 | a | `src/mip/HighsObjectiveFunction.lua` (MIP solver, in progress) |
| `highs/mip/HighsPathSeparator.cpp` | 552 | a | `src/mip/HighsPathSeparator.lua` (MIP solver, in progress) |
| `highs/mip/HighsPathSeparator.h` | 39 | a | `src/mip/HighsPathSeparator.lua` (MIP solver, in progress) |
| `highs/mip/HighsPrimalHeuristics.cpp` | 1853 | a | `src/mip/HighsPrimalHeuristics.lua` (MIP solver, in progress) |
| `highs/mip/HighsPrimalHeuristics.h` | 97 | a | `src/mip/HighsPrimalHeuristics.lua` (MIP solver, in progress) |
| `highs/mip/HighsPseudocost.cpp` | 135 | a | `src/mip/HighsPseudocost.lua` (MIP solver, in progress) |
| `highs/mip/HighsPseudocost.h` | 507 | a | `src/mip/HighsPseudocost.lua` (MIP solver, in progress) |
| `highs/mip/HighsRedcostFixing.cpp` | 330 | a | `src/mip/HighsRedcostFixing.lua` (MIP solver, in progress) |
| `highs/mip/HighsRedcostFixing.h` | 45 | a | `src/mip/HighsRedcostFixing.lua` (MIP solver, in progress) |
| `highs/mip/HighsSearch.cpp` | 1921 | a | `src/mip/HighsSearch.lua` (MIP solver, in progress) |
| `highs/mip/HighsSearch.h` | 283 | a | `src/mip/HighsSearch.lua` (MIP solver, in progress) |
| `highs/mip/HighsSeparation.cpp` | 230 | a | `src/mip/HighsSeparation.lua` (MIP solver, in progress) |
| `highs/mip/HighsSeparation.h` | 43 | a | `src/mip/HighsSeparation.lua` (MIP solver, in progress) |
| `highs/mip/HighsSeparator.cpp` | 45 | a | `src/mip/HighsSeparator.lua` (MIP solver, in progress) |
| `highs/mip/HighsSeparator.h` | 62 | a | `src/mip/HighsSeparator.lua` (MIP solver, in progress) |
| `highs/mip/HighsTableauSeparator.cpp` | 244 | a | `src/mip/HighsTableauSeparator.lua` (MIP solver, in progress) |
| `highs/mip/HighsTableauSeparator.h` | 34 | a | `src/mip/HighsTableauSeparator.lua` (MIP solver, in progress) |
| `highs/mip/HighsTransformedLp.cpp` | 621 | a | `src/mip/HighsTransformedLp.lua` (MIP solver, in progress) |
| `highs/mip/HighsTransformedLp.h` | 73 | a | `src/mip/HighsTransformedLp.lua` (MIP solver, in progress) |
| `highs/mip/MipTimer.h` | 642 | b | MIP solver |
| `highs/model/HighsHessian.cpp` | 842 | a | `src/model/HighsHessian.lua` |
| `highs/model/HighsHessian.h` | 67 | a | `src/model/HighsHessian.lua` |
| `highs/model/HighsHessianUtils.cpp` | 621 | a | `src/model/HighsHessianUtils.lua` |
| `highs/model/HighsHessianUtils.h` | 46 | a | `src/model/HighsHessianUtils.lua` |
| `highs/model/HighsModel.cpp` | 72 | a | `src/model/HighsModel.lua` |
| `highs/model/HighsModel.h` | 49 | a | `src/model/HighsModel.lua` |
| `highs/parallel/HighsBinarySemaphore.h` | 112 | c | OS-thread semaphore |
| `highs/parallel/HighsCacheAlign.h` | 86 | c | cache-line alignment for threads |
| `highs/parallel/HighsCombinable.h` | 116 | a | `src/parallel/HighsParallel.lua` |
| `highs/parallel/HighsMutex.h` | 123 | a | `src/parallel/HighsParallel.lua` |
| `highs/parallel/HighsParallel.h` | 143 | a | `src/parallel/HighsParallel.lua` |
| `highs/parallel/HighsRaceTimer.h` | 38 | c | race between OS threads (unused outside parallel/) |
| `highs/parallel/HighsSchedulerConstants.h` | 21 | c | task scheduler constants |
| `highs/parallel/HighsSpinMutex.h` | 52 | a | `src/parallel/HighsParallel.lua` |
| `highs/parallel/HighsSplitDeque.h` | 625 | c | work-stealing deque on OS threads |
| `highs/parallel/HighsTaskExecutor.cpp` | 170 | c | task executor on OS threads |
| `highs/parallel/HighsTaskExecutor.h` | 217 | c | task executor on OS threads |
| `highs/parallel/HighsTask.h` | 166 | c | task object of the OS-thread scheduler |
| `highs/pdlp/cupdlp/cuda/test_cublas.c` | 153 | c | GPU code |
| `highs/pdlp/cupdlp/cuda/test_cuda_linalg.c` | 78 | c | GPU code |
| `highs/pdlp/cupdlp/cupdlp_cs.c` | 214 | a | `src/pdlp/cupdlp/cupdlp_cs.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_cs.h` | 40 | a | `src/pdlp/cupdlp/cupdlp_cs.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_defs.h` | 447 | a | `src/pdlp/cupdlp/cupdlp_defs.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp.h` | 16 | a | `src/pdlp/cupdlp/cupdlp_defs.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_linalg.c` | 802 | a | `src/pdlp/cupdlp/cupdlp_linalg.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_linalg.h` | 189 | a | `src/pdlp/cupdlp/cupdlp_linalg.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_proj.c` | 148 | a | `src/pdlp/cupdlp/cupdlp_proj.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_proj.h` | 19 | a | `src/pdlp/cupdlp/cupdlp_proj.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_restart.c` | 124 | a | `src/pdlp/cupdlp/cupdlp_restart.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_restart.h` | 31 | a | `src/pdlp/cupdlp/cupdlp_restart.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_scaling.c` | 425 | a | `src/pdlp/cupdlp/cupdlp_scaling.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_scaling.h` | 26 | a | `src/pdlp/cupdlp/cupdlp_scaling.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_solver.c` | 1498 | a | `src/pdlp/cupdlp/cupdlp_solver.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_solver.h` | 105 | a | `src/pdlp/cupdlp/cupdlp_solver.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_step.c` | 478 | a | `src/pdlp/cupdlp/cupdlp_step.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_step.h` | 37 | a | `src/pdlp/cupdlp/cupdlp_step.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_utils.c` | 1850 | a | `src/pdlp/cupdlp/cupdlp_utils.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/cupdlp_utils.h` | 212 | a | `src/pdlp/cupdlp/cupdlp_utils.lua` (PDLP, in progress) |
| `highs/pdlp/cupdlp/glbopts.h` | 342 | a | `src/pdlp/cupdlp/glbopts.lua` (PDLP, in progress) |
| `highs/pdlp/CupdlpWrapper.cpp` | 849 | a | `src/pdlp/CupdlpWrapper.lua` (PDLP, in progress) |
| `highs/pdlp/CupdlpWrapper.h` | 108 | a | `src/pdlp/CupdlpWrapper.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/defs.hpp` | 222 | a | `src/pdlp/hipdlp/defs.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/gpu_backend.hpp` | 224 | c | GPU code |
| `highs/pdlp/hipdlp/linalg.cc` | 230 | a | `src/pdlp/hipdlp/linalg.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/linalg.hpp` | 61 | a | `src/pdlp/hipdlp/linalg.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/logger.cc` | 225 | a | `src/pdlp/hipdlp/logger.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/logger.hpp` | 81 | a | `src/pdlp/hipdlp/logger.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/pdhg.cc` | 2895 | a | `src/pdlp/hipdlp/pdhg.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/pdhg.hpp` | 336 | a | `src/pdlp/hipdlp/pdhg.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/pdhg_kernels.hpp` | 75 | c | GPU code |
| `highs/pdlp/hipdlp/pdlp_gpu_debug.hpp` | 62 | c | GPU code (CPU/GPU comparison) |
| `highs/pdlp/hipdlp/restart.cc` | 132 | a | `src/pdlp/hipdlp/restart.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/restart.hpp` | 96 | a | `src/pdlp/hipdlp/restart.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/scaling.cc` | 307 | a | `src/pdlp/hipdlp/scaling.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/scaling.hpp` | 74 | a | `src/pdlp/hipdlp/scaling.lua` (PDLP, in progress) |
| `highs/pdlp/hipdlp/solver_results.hpp` | 65 | a | `src/pdlp/hipdlp/solver_results.lua` (PDLP, in progress) |
| `highs/pdlp/HiPdlpTimer.h` | 155 | b | PDLP |
| `highs/pdlp/HiPdlpWrapper.cpp` | 144 | a | `src/pdlp/HiPdlpWrapper.lua` (PDLP, in progress) |
| `highs/pdlp/HiPdlpWrapper.h` | 26 | a | `src/pdlp/HiPdlpWrapper.lua` (PDLP, in progress) |
| `highs/presolve/HighsPostsolveStack.cpp` | 1764 | a | `src/presolve/HighsPostsolveStack.lua` (presolve, in progress) |
| `highs/presolve/HighsPostsolveStack.h` | 1333 | a | `src/presolve/HighsPostsolveStack.lua` (presolve, in progress) |
| `highs/presolve/HighsSymmetry.cpp` | 1866 | a | `src/presolve/HighsSymmetry.lua` (presolve, in progress) |
| `highs/presolve/HighsSymmetry.h` | 316 | a | `src/presolve/HighsSymmetry.lua` (presolve, in progress) |
| `highs/presolve/HPresolveAggregator.cpp` | 248 | a | `src/presolve/HPresolveAggregator.lua` (presolve, in progress) |
| `highs/presolve/HPresolveAnalysis.cpp` | 264 | a | `src/presolve/HPresolveAnalysis.lua` (presolve, in progress) |
| `highs/presolve/HPresolveAnalysis.h` | 72 | a | `src/presolve/HPresolveAnalysis.lua` (presolve, in progress) |
| `highs/presolve/HPresolveCliqueTable.cpp` | 309 | a | `src/presolve/HPresolveCliqueTable.lua` (presolve, in progress) |
| `highs/presolve/HPresolveCliqueTable.h` | 59 | a | `src/presolve/HPresolveCliqueTable.lua` (presolve, in progress) |
| `highs/presolve/HPresolveColStuffing.cpp` | 253 | a | `src/presolve/HPresolveColStuffing.lua` (presolve, in progress) |
| `highs/presolve/HPresolve.cpp` | 5046 | a | `src/presolve/HPresolve.lua` (presolve, in progress) |
| `highs/presolve/HPresolveDependent.cpp` | 276 | a | `src/presolve/HPresolveDependent.lua` (presolve, in progress) |
| `highs/presolve/HPresolveDominatedCols.cpp` | 443 | a | `src/presolve/HPresolveDominatedCols.lua` (presolve, in progress) |
| `highs/presolve/HPresolveDualFixing.cpp` | 361 | a | `src/presolve/HPresolveDualFixing.lua` (presolve, in progress) |
| `highs/presolve/HPresolveEnumeration.cpp` | 532 | a | `src/presolve/HPresolveEnumeration.lua` (presolve, in progress) |
| `highs/presolve/HPresolveFourierMotzkin.cpp` | 863 | a | `src/presolve/HPresolveFourierMotzkin.lua` (presolve, in progress) |
| `highs/presolve/HPresolve.h` | 622 | a | `src/presolve/HPresolve.lua` (presolve, in progress) |
| `highs/presolve/HPresolveImpliedInts.cpp` | 192 | a | `src/presolve/HPresolveImpliedInts.lua` (presolve, in progress) |
| `highs/presolve/HPresolveInitialSweep.cpp` | 446 | a | `src/presolve/HPresolveInitialSweep.lua` (presolve, in progress) |
| `highs/presolve/HPresolveInitialSweep.h` | 54 | a | `src/presolve/HPresolveInitialSweep.lua` (presolve, in progress) |
| `highs/presolve/HPresolveParallelRowsAndCols.cpp` | 768 | a | `src/presolve/HPresolveParallelRowsAndCols.lua` (presolve, in progress) |
| `highs/presolve/HPresolveProbing.cpp` | 498 | a | `src/presolve/HPresolveProbing.lua` (presolve, in progress) |
| `highs/presolve/HPresolveProbingUtil.cpp` | 376 | a | `src/presolve/HPresolveProbingUtil.lua` (presolve, in progress) |
| `highs/presolve/HPresolveSparsify.cpp` | 259 | a | `src/presolve/HPresolveSparsify.lua` (presolve, in progress) |
| `highs/presolve/HPresolveStrengthenIneq.cpp` | 275 | a | `src/presolve/HPresolveStrengthenIneq.lua` (presolve, in progress) |
| `highs/presolve/HPresolveTest.cpp` | 82 | a | `src/presolve/HPresolveTest.lua` (presolve, in progress) |
| `highs/presolve/HPresolveUtils.cpp` | 99 | a | `src/presolve/HPresolveUtils.lua` (presolve, in progress) |
| `highs/presolve/HPresolveUtils.h` | 63 | a | `src/presolve/HPresolveUtils.lua` (presolve, in progress) |
| `highs/presolve/HPresolveVarBndAggregation.cpp` | 329 | a | `src/presolve/HPresolveVarBndAggregation.lua` (presolve, in progress) |
| `highs/presolve/HPresolveZeroCostSingleton.cpp` | 74 | a | `src/presolve/HPresolveZeroCostSingleton.lua` (presolve, in progress) |
| `highs/presolve/ICrash.cpp` | 474 | a | `src/presolve/ICrash.lua` (presolve, in progress) |
| `highs/presolve/ICrash.h` | 121 | a | `src/presolve/ICrash.lua` (presolve, in progress) |
| `highs/presolve/ICrashUtil.cpp` | 267 | a | `src/presolve/ICrashUtil.lua` (presolve, in progress) |
| `highs/presolve/ICrashUtil.h` | 62 | a | `src/presolve/ICrashUtil.lua` (presolve, in progress) |
| `highs/presolve/ICrashX.cpp` | 318 | a | `src/presolve/ICrashX.lua` (presolve, in progress) |
| `highs/presolve/ICrashX.h` | 23 | a | `src/presolve/ICrashX.lua` (presolve, in progress) |
| `highs/presolve/PresolveComponent.cpp` | 34 | a | `src/presolve/PresolveComponent.lua` (presolve, in progress) |
| `highs/presolve/PresolveComponent.h` | 88 | a | `src/presolve/PresolveComponent.lua` (presolve, in progress) |
| `highs/presolve/PresolveTimer.h` | 249 | b | presolve |
| `highs/qpsolver/a_asm.cpp` | 141 | a | `src/qpsolver/a_asm.lua` |
| `highs/qpsolver/a_asm.hpp` | 78 | a | `src/qpsolver/a_asm.lua` |
| `highs/qpsolver/a_quass.cpp` | 233 | a | `src/qpsolver/a_quass.lua` |
| `highs/qpsolver/a_quass.hpp` | 22 | a | `src/qpsolver/a_quass.lua` |
| `highs/qpsolver/basis.cpp` | 443 | a | `src/qpsolver/basis.lua` |
| `highs/qpsolver/basis.hpp` | 159 | a | `src/qpsolver/basis.lua` |
| `highs/qpsolver/dantzigpricing.hpp` | 78 | a | `src/qpsolver/dantzigpricing.lua` |
| `highs/qpsolver/devexpricing.hpp` | 106 | a | `src/qpsolver/devexpricing.lua` |
| `highs/qpsolver/eventhandler.hpp` | 30 | a | `src/qpsolver/eventhandler.lua` |
| `highs/qpsolver/factor.hpp` | 437 | a | `src/qpsolver/factor.lua` |
| `highs/qpsolver/feasibility_bounded.hpp` | 171 | a | `src/qpsolver/feasibility_bounded.lua` |
| `highs/qpsolver/feasibility_highs.hpp` | 304 | a | `src/qpsolver/feasibility_highs.lua` |
| `highs/qpsolver/gradient.hpp` | 46 | a | `src/qpsolver/gradient.lua` |
| `highs/qpsolver/instance.hpp` | 75 | a | `src/qpsolver/instance.lua` |
| `highs/qpsolver/matrix.hpp` | 577 | a | `src/qpsolver/matrix.lua` |
| `highs/qpsolver/pricing.hpp` | 22 | a | `src/qpsolver/pricing.lua` |
| `highs/qpsolver/QpAsmWrapper.cpp` | 271 | a | `src/qpsolver/QpAsmWrapper.lua` |
| `highs/qpsolver/QpAsmWrapper.h` | 28 | a | `src/qpsolver/QpAsmWrapper.lua` |
| `highs/qpsolver/qpconst.hpp` | 35 | a | `src/qpsolver/qpconst.lua` |
| `highs/qpsolver/qpvector.hpp` | 242 | a | `src/qpsolver/qpvector.lua` |
| `highs/qpsolver/quass.cpp` | 595 | a | `src/qpsolver/quass.lua` |
| `highs/qpsolver/quass.hpp` | 28 | a | `src/qpsolver/quass.lua` |
| `highs/qpsolver/ratiotest.cpp` | 146 | a | `src/qpsolver/ratiotest.lua` |
| `highs/qpsolver/ratiotest.hpp` | 26 | a | `src/qpsolver/ratiotest.lua` |
| `highs/qpsolver/reducedcosts.hpp` | 46 | a | `src/qpsolver/reducedcosts.lua` |
| `highs/qpsolver/reducedgradient.hpp` | 95 | a | `src/qpsolver/reducedgradient.lua` |
| `highs/qpsolver/runtime.hpp` | 45 | a | `src/qpsolver/runtime.lua` |
| `highs/qpsolver/scaling.cpp` | 123 | a | `src/qpsolver/scaling.lua` |
| `highs/qpsolver/scaling.hpp` | 15 | a | `src/qpsolver/scaling.lua` |
| `highs/qpsolver/settings.hpp` | 85 | a | `src/qpsolver/settings.lua` |
| `highs/qpsolver/snippets.hpp` | 36 | a | `src/qpsolver/snippets.lua` |
| `highs/qpsolver/statistics.hpp` | 30 | a | `src/qpsolver/statistics.lua` |
| `highs/qpsolver/steepestedgepricing.hpp` | 171 | a | `src/qpsolver/steepestedgepricing.lua` |
| `highs/simplex/HApp.h` | 533 | a | `src/simplex/HApp.lua` |
| `highs/simplex/HEkkControl.cpp` | 146 | a | `src/simplex/HEkkControl.lua` |
| `highs/simplex/HEkk.cpp` | 4419 | a | `src/simplex/HEkk.lua` |
| `highs/simplex/HEkkDebug.cpp` | 1722 | a | `src/simplex/HEkkDebug.lua` |
| `highs/simplex/HEkkDual.cpp` | 3007 | a | `src/simplex/HEkkDual.lua` (dual simplex engine, in progress) |
| `highs/simplex/HEkkDual.h` | 513 | a | `src/simplex/HEkkDual.lua` (dual simplex engine, in progress) |
| `highs/simplex/HEkkDualMulti.cpp` | 1020 | a | `src/simplex/HEkkDualMulti.lua` (dual simplex engine, in progress) |
| `highs/simplex/HEkkDualRHS.cpp` | 535 | a | `src/simplex/HEkkDualRHS.lua` (dual simplex engine, in progress) |
| `highs/simplex/HEkkDualRHS.h` | 134 | a | `src/simplex/HEkkDualRHS.lua` (dual simplex engine, in progress) |
| `highs/simplex/HEkkDualRow.cpp` | 697 | a | `src/simplex/HEkkDualRow.lua` (dual simplex engine, in progress) |
| `highs/simplex/HEkkDualRow.h` | 201 | a | `src/simplex/HEkkDualRow.lua` (dual simplex engine, in progress) |
| `highs/simplex/HEkk.h` | 419 | a | `src/simplex/HEkk.lua` |
| `highs/simplex/HEkkInterface.cpp` | 26 | a | `src/simplex/HEkkInterface.lua` |
| `highs/simplex/HEkkPrimal.cpp` | 2984 | a | `src/simplex/HEkkPrimal.lua` |
| `highs/simplex/HEkkPrimal.h` | 191 | a | `src/simplex/HEkkPrimal.lua` |
| `highs/simplex/HighsSimplexAnalysis.cpp` | 1495 | a | `src/simplex/HighsSimplexAnalysis.lua` |
| `highs/simplex/HighsSimplexAnalysis.h` | 500 | a | `src/simplex/HighsSimplexAnalysis.lua` |
| `highs/simplex/HSimplex.cpp` | 330 | a | `src/simplex/HSimplex.lua` |
| `highs/simplex/HSimplexDebug.cpp` | 145 | a | `src/simplex/HSimplexDebug.lua` |
| `highs/simplex/HSimplexDebug.h` | 48 | a | `src/simplex/HSimplexDebug.lua` |
| `highs/simplex/HSimplex.h` | 42 | a | `src/simplex/HSimplex.lua` |
| `highs/simplex/HSimplexNla.cpp` | 517 | a | `src/simplex/HSimplexNla.lua` |
| `highs/simplex/HSimplexNlaDebug.cpp` | 373 | a | `src/simplex/HSimplexNla.lua` |
| `highs/simplex/HSimplexNlaFreeze.cpp` | 28 | a | `src/simplex/HSimplexNla.lua` |
| `highs/simplex/HSimplexNla.h` | 158 | a | `src/simplex/HSimplexNla.lua` |
| `highs/simplex/HSimplexNlaProductForm.cpp` | 113 | a | `src/simplex/HSimplexNla.lua` |
| `highs/simplex/HSimplexReport.cpp` | 77 | a | `src/simplex/HSimplexReport.lua` |
| `highs/simplex/HSimplexReport.h` | 21 | a | `src/simplex/HSimplexReport.lua` |
| `highs/simplex/SimplexConst.h` | 273 | a | `src/simplex/SimplexConst.lua` |
| `highs/simplex/SimplexStruct.h` | 263 | a | `src/simplex/SimplexStruct.lua` |
| `highs/simplex/SimplexTimer.h` | 414 | a | `src/simplex/SimplexTimer.lua` |
| `highs/util/FactorTimer.h` | 199 | a | `src/util/FactorTimer.lua` |
| `highs/util/HFactorConst.h` | 81 | a | `src/util/HFactor.lua` |
| `highs/util/HFactor.cpp` | 2712 | a | `src/util/HFactor.lua` |
| `highs/util/HFactorDebug.cpp` | 231 | a | `src/util/HFactor.lua` |
| `highs/util/HFactorDebug.h` | 55 | a | `src/util/HFactor.lua` |
| `highs/util/HFactorExtend.cpp` | 231 | a | `src/util/HFactor.lua` |
| `highs/util/HFactor.h` | 612 | a | `src/util/HFactor.lua` |
| `highs/util/HFactorRefactor.cpp` | 304 | a | `src/util/HFactor.lua` |
| `highs/util/HFactorUtils.cpp` | 122 | a | `src/util/HFactor.lua` |
| `highs/util/HighsCDouble.h` | 331 | a | `src/util/HighsCDouble.lua` |
| `highs/util/HighsComponent.h` | 53 | a | `src/presolve/PresolveComponent.lua` |
| `highs/util/HighsDataStack.h` | 83 | a | `src/util/HighsDataStack.lua` (MIP/presolve util, in progress) |
| `highs/util/HighsDisjointSets.h` | 107 | a | `src/util/HighsDisjointSets.lua` (MIP/presolve util, in progress) |
| `highs/util/HighsDynamicLibrary.cpp` | 97 | c | loading external native libraries |
| `highs/util/HighsDynamicLibrary.h` | 61 | c | loading external native libraries |
| `highs/util/HighsHash.cpp` | 10 | a | `src/util/HighsHash.lua` |
| `highs/util/HighsHash.h` | 1289 | a | `src/util/HighsHash.lua` |
| `highs/util/HighsHashTree.h` | 1472 | a | `src/util/HighsHashTree.lua` |
| `highs/util/HighsIntegers.h` | 212 | a | `src/util/HighsIntegers.lua` |
| `highs/util/HighsInt.h` | 36 | a | `src/util/HighsInt.lua` |
| `highs/util/HighsLinearSumBounds.cpp` | 284 | a | `src/util/HighsLinearSumBounds.lua` (MIP/presolve util, in progress) |
| `highs/util/HighsLinearSumBounds.h` | 206 | a | `src/util/HighsLinearSumBounds.lua` (MIP/presolve util, in progress) |
| `highs/util/HighsMatrixPic.cpp` | 157 | a | `src/util/HighsMatrixPic.lua` |
| `highs/util/HighsMatrixPic.h` | 42 | a | `src/util/HighsMatrixPic.lua` |
| `highs/util/HighsMatrixSlice.h` | 561 | a | `src/util/HighsMatrixSlice.lua` (MIP/presolve util, in progress) |
| `highs/util/HighsMatrixUtils.cpp` | 527 | a | `src/util/HighsMatrixUtils.lua` |
| `highs/util/HighsMatrixUtils.h` | 58 | a | `src/util/HighsMatrixUtils.lua` |
| `highs/util/HighsMemoryAllocation.h` | 63 | a | `src/util/HighsMemoryAllocation.lua` |
| `highs/util/HighsRandom.h` | 242 | a | `src/util/HighsRandom.lua` |
| `highs/util/HighsRbTree.h` | 452 | a | `src/util/HighsRbTree.lua` |
| `highs/util/HighsSort.cpp` | 364 | a | `src/util/HighsSort.lua` |
| `highs/util/HighsSort.h` | 131 | a | `src/util/HighsSort.lua` |
| `highs/util/HighsSparseMatrix.cpp` | 1772 | a | `src/util/HighsSparseMatrix.lua` |
| `highs/util/HighsSparseMatrix.h` | 181 | a | `src/util/HighsSparseMatrix.lua` |
| `highs/util/HighsSparseVectorSum.h` | 98 | a | `src/util/HighsSparseVectorSum.lua` |
| `highs/util/HighsSplay.h` | 135 | a | `src/util/HighsSplay.lua` (MIP/presolve util, in progress) |
| `highs/util/HighsTimer.h` | 423 | a | `src/util/HighsTimer.lua` |
| `highs/util/HighsType.h` | 21 | a | `src/util/HighsInt.lua` |
| `highs/util/HighsUtils.cpp` | 1279 | a | `src/util/HighsUtils.lua` |
| `highs/util/HighsUtils.h` | 281 | a | `src/util/HighsUtils.lua` |
| `highs/util/HSet.cpp` | 197 | a | `src/util/HSet.lua` |
| `highs/util/HSet.h` | 89 | a | `src/util/HSet.lua` |
| `highs/util/HVectorBase.cpp` | 271 | a | `src/util/HVector.lua` |
| `highs/util/HVectorBase.h` | 102 | a | `src/util/HVector.lua` |
| `highs/util/HVector.h` | 22 | a | `src/util/HVector.lua` |
| `highs/util/stringutil.cpp` | 131 | a | `src/util/stringutil.lua` |
| `highs/util/stringutil.h` | 179 | a | `src/util/stringutil.lua` |
