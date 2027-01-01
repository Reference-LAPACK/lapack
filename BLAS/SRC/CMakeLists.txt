#######################################################################
#  This is the makefile to create a library for the BLAS.
#  The files are grouped as follows:
#
#       SBLAS1 -- Single precision real BLAS routines
#       CBLAS1 -- Single precision complex BLAS routines
#       DBLAS1 -- Double precision real BLAS routines
#       ZBLAS1 -- Double precision complex BLAS routines
#
#       CB1AUX -- Real BLAS routines called by complex routines
#       ZB1AUX -- D.P. real BLAS routines called by d.p. complex
#                 routines
#
#      ALLBLAS -- Auxiliary routines for Level 2 and 3 BLAS
#
#       SBLAS2 -- Single precision real BLAS2 routines
#       CBLAS2 -- Single precision complex BLAS2 routines
#       DBLAS2 -- Double precision real BLAS2 routines
#       ZBLAS2 -- Double precision complex BLAS2 routines
#
#       SBLAS3 -- Single precision real BLAS3 routines
#       CBLAS3 -- Single precision complex BLAS3 routines
#       DBLAS3 -- Double precision real BLAS3 routines
#       ZBLAS3 -- Double precision complex BLAS3 routines
#
#######################################################################

#---------------------------------------------------------
#  Level 1 BLAS
#---------------------------------------------------------

set(LAPACK_INSTALL_EXPORT_NAME ${BLASLIB}-targets)

set(SBLAS1
  isamax.f sasum.f saxpy.f saxpby.f scopy.f sdot.f snrm2.f90 srot.f srotg.f90
  sscal.f sswap.f sdsdot.f srotmg.f srotm.f)

set(CBLAS1
  scabs1.f scasum.f scnrm2.f90 icamax.f90 caxpy.f caxpby.f ccopy.f cdotc.f
  cdotu.f csscal.f crotg.f90 cscal.f cswap.f csrot.f)

set(DBLAS1
  idamax.f dasum.f daxpy.f daxpby.f dcopy.f ddot.f dnrm2.f90 drot.f drotg.f90
  dscal.f dsdot.f dswap.f drotmg.f drotm.f)

set(DB1AUX sscal.f isamax.f)

set(ZBLAS1
  dcabs1.f dzasum.f dznrm2.f90 izamax.f90 zaxpy.f zaxpby.f zcopy.f zdotc.f
  zdotu.f zdscal.f zrotg.f90 zscal.f zswap.f zdrot.f)

set(CB1AUX
  isamax.f idamax.f sasum.f saxpy.f scopy.f sdot.f sgemm.f sgemv.f snrm2.f90
  srot.f sscal.f sswap.f)

set(ZB1AUX
  icamax.f90 idamax.f cgemm.f cherk.f cscal.f ctrsm.f dasum.f daxpy.f dcopy.f
  ddot.f dgemm.f dgemv.f dnrm2.f90 drot.f dscal.f dswap.f scabs1.f)

#---------------------------------------------------------------------
#  Auxiliary routines needed by both the Level 2 and Level 3 BLAS
#---------------------------------------------------------------------
set(ALLBLAS lsame.f xerbla.f xerbla_array.f iblaver.f)

#---------------------------------------------------------
#  Level 2 BLAS
#---------------------------------------------------------
set(SBLAS2
  sgemv.f sgbmv.f ssymv.f ssbmv.f sspmv.f strmv.f stbmv.f stpmv.f strsv.f
  stbsv.f stpsv.f sger.f ssyr.f sspr.f ssyr2.f sspr2.f sskewsymv.f sskewsyr2.f)

set(CBLAS2
  cgemv.f cgbmv.f chemv.f chbmv.f chpmv.f ctrmv.f ctbmv.f ctpmv.f ctrsv.f
  ctbsv.f ctpsv.f cgerc.f cgeru.f cher.f chpr.f cher2.f chpr2.f)

set(DBLAS2
  dgemv.f dgbmv.f dsymv.f dsbmv.f dspmv.f dtrmv.f dtbmv.f dtpmv.f dtrsv.f
  dtbsv.f dtpsv.f dger.f dsyr.f dspr.f dsyr2.f dspr2.f dskewsymv.f dskewsyr2.f)

set(ZBLAS2
  zgemv.f zgbmv.f zhemv.f zhbmv.f zhpmv.f ztrmv.f ztbmv.f ztpmv.f ztrsv.f
  ztbsv.f ztpsv.f zgerc.f zgeru.f zher.f zhpr.f zher2.f zhpr2.f)

#---------------------------------------------------------
#  Level 3 BLAS
#---------------------------------------------------------
set(SBLAS3
  sgemm.f ssymm.f ssyrk.f ssyr2k.f strmm.f strsm.f sgemmtr.f sskewsymm.f
  sskewsyr2k.f)

set(CBLAS3
  cgemm.f csymm.f csyrk.f csyr2k.f ctrmm.f ctrsm.f chemm.f cherk.f cher2k.f
  cgemmtr.f)

set(DBLAS3
  dgemm.f dsymm.f dsyrk.f dsyr2k.f dtrmm.f dtrsm.f dgemmtr.f dskewsymm.f
  dskewsyr2k.f)

set(ZBLAS3
  zgemm.f zsymm.f zsyrk.f zsyr2k.f ztrmm.f ztrsm.f zhemm.f zherk.f zher2k.f
  zgemmtr.f)


set(SOURCES)
if(BUILD_SINGLE)
  list(APPEND SOURCES ${SBLAS1} ${ALLBLAS} ${SBLAS2} ${SBLAS3})
endif()
if(BUILD_DOUBLE)
  list(APPEND SOURCES
       ${DBLAS1} ${DB1AUX} ${ALLBLAS} ${DBLAS2} ${DBLAS3} ${SBLAS3})
endif()
if(BUILD_COMPLEX)
  list(APPEND SOURCES ${CBLAS1} ${CB1AUX} ${ALLBLAS} ${CBLAS2} ${CBLAS3})
endif()
if(BUILD_COMPLEX16)
  list(APPEND SOURCES ${ZBLAS1} ${ZB1AUX} ${ALLBLAS} ${ZBLAS2} ${ZBLAS3})
endif()
list(REMOVE_DUPLICATES SOURCES)

# lsame.f, xerbla.f and xerbla_array.f are also compiled into liblapack
# (see SRC/CMakeLists.txt: ../INSTALL/lsame.f, xerbla.f, xerbla_array.f,
# with different content). With one-object-per-source archives this
# duplication is benign (the linker pulls only the objects it needs, first
# archive wins per symbol), but unity builds batch many sources into a single
# object, so linking pulls both definitions at once ("multiple definition of
# `lsame_'", ...). Keep these files out of the unity batches to restore the
# fine-grained resolution. No-op for non-unity builds.
set_source_files_properties(lsame.f xerbla.f xerbla_array.f
  PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)

# The XERBLA handler module gets its own object library so that it can be
# built without nagfor's -thread_safe (see CMAKE/CheckLAPACKCompilerFlags.cmake).
set(XERBLA_MODULE xerbla_blas.f90)

if(BUILD_DEFAULT_API)
  add_library(${BLASLIB}_obj OBJECT ${SOURCES})
  lapack_add_coverage(${BLASLIB}_obj)

  add_library(${BLASLIB}_xerbla_obj OBJECT ${XERBLA_MODULE})
  set_target_properties(${BLASLIB}_xerbla_obj PROPERTIES LAPACK_NO_THREAD_SAFE ON)
  lapack_add_coverage(${BLASLIB}_xerbla_obj)
endif()

if(BUILD_INDEX64_EXT_API)
  include(ExtendedAPIHelpers)
  generate_64bit_suffixed_sources(${BLASLIB} SOURCES SOURCES_64)

  # Same duplication as above applies to the generated _64 sources.
  # Explicit list: no-op if a source is unused in this configuration.
  set_source_files_properties(
    "${CMAKE_CURRENT_BINARY_DIR}/${BLASLIB}_64_sources/lsame_64.f"
    "${CMAKE_CURRENT_BINARY_DIR}/${BLASLIB}_64_sources/xerbla_64.f"
    "${CMAKE_CURRENT_BINARY_DIR}/${BLASLIB}_64_sources/xerbla_array_64.f"
    PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)

  add_library(${BLASLIB}_64_obj OBJECT ${SOURCES_64})
  target_compile_options(${BLASLIB}_64_obj PRIVATE ${FOPT_ILP64})

  generate_64bit_suffixed_sources(${BLASLIB}_xerbla XERBLA_MODULE XERBLA_MODULE_64)
  add_library(${BLASLIB}_xerbla_64_obj OBJECT ${XERBLA_MODULE_64})
  target_compile_options(${BLASLIB}_xerbla_64_obj PRIVATE ${FOPT_ILP64})
  set_target_properties(${BLASLIB}_xerbla_64_obj PROPERTIES LAPACK_NO_THREAD_SAFE ON)
endif()

add_library(${BLASLIB}
  $<$<BOOL:${BUILD_DEFAULT_API}>: $<TARGET_OBJECTS:${BLASLIB}_obj>>
  $<$<BOOL:${BUILD_DEFAULT_API}>: $<TARGET_OBJECTS:${BLASLIB}_xerbla_obj>>
  $<$<BOOL:${BUILD_INDEX64_EXT_API}>: $<TARGET_OBJECTS:${BLASLIB}_64_obj>>
  $<$<BOOL:${BUILD_INDEX64_EXT_API}>: $<TARGET_OBJECTS:${BLASLIB}_xerbla_64_obj>>)

# For flang, use C linker instead of Fortran linker to avoid macOS-specific flags
# that CMake adds (tested CMake 4.2).
if(CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang")
  set_target_properties (${BLASLIB} PROPERTIES LINKER_LANGUAGE C)
endif()

set_target_properties(
  ${BLASLIB} PROPERTIES
  VERSION ${LAPACK_VERSION}
  SOVERSION ${LAPACK_MAJOR_VERSION}
  ${_lapack_spdx_license}
  )
lapack_add_coverage(${BLASLIB})
lapack_install_library(${BLASLIB})

add_library(BLAS::BLAS ALIAS ${BLASLIB})
install(EXPORT ${BLASLIB}-targets
  FILE ${BLASLIB}-targets.cmake
  NAMESPACE BLAS::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${LAPACKLIB}-${LAPACK_VERSION}
  COMPONENT Development
)

if( TEST_FORTRAN_COMPILER )
  add_dependencies( ${BLASLIB} run_test_zcomplexabs run_test_zcomplexdiv run_test_zcomplexmult run_test_zminMax )
endif()
