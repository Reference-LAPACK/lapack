enable_language(Fortran)

# Check for any necessary platform specific compiler flags
include(CheckLAPACKCompilerFlags)
CheckLAPACKCompilerFlags()

if(MSVC_VERSION)
#  string(REPLACE "/STACK:10000000" "/STACK:900000000000000000"
#    CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
  string(REGEX REPLACE "(.*)/STACK:(.*) (.*)" "\\1/STACK:900000000000000000 \\3"
    CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
endif()
add_subdirectory(LIN)
add_subdirectory(EIG)


function(_add_lapack_test output input target)
  lapack_test_input(TEST_INPUT "${LAPACK_SOURCE_DIR}/TESTING/${input}")
  set(TEST_OUTPUT "${LAPACK_BINARY_DIR}/TESTING/${output}")

  string(REPLACE "." "_" input_name ${input})
  lapack_runtest_command(test_command ${target}
    INPUT "${TEST_INPUT}" OUTPUT "${TEST_OUTPUT}")
  add_test(NAME LAPACK-${target}_${input_name} COMMAND ${test_command})
endfunction()

function(add_lapack_test output input target)
  if(BUILD_DEFAULT_API)
    _add_lapack_test(${output} ${input} ${target})
  endif()

  if(BUILD_INDEX64_EXT_API)
    get_filename_component(output_name "${output}" NAME_WE)
    get_filename_component(output_ext "${output}" EXT)
    _add_lapack_test("${output_name}_64${output_ext}" ${input} ${target}_64)
  endif()
endfunction()

if(BUILD_SINGLE)
  # ======== SINGLE LIN TESTS ===========================
  add_lapack_test(stest.out stest.in xlintsts)

  # ======== SINGLE RFP LIN TESTS ========================
  add_lapack_test(stest_rfp.out stest_rfp.in xlintstrfs)

  # ======== SINGLE EIG TESTS ===========================
  add_lapack_test(snep.out nep.in xeigtsts)
  add_lapack_test(ssep.out sep.in xeigtsts)
  add_lapack_test(ssteds.out steds.in test_ssteds_interfaces)
  add_lapack_test(ssteds_error_locations.out steds.in test_ssteds_error_locations)
  add_lapack_test(ssteds_merge_failures.out steds.in test_ssteds_merge_failures)
  add_lapack_test(sse2.out se2.in xeigtsts)
  add_lapack_test(ssvd.out svd.in xeigtsts)
  add_lapack_test(sec.out sec.in xeigtsts)
  add_lapack_test(sed.out sed.in xeigtsts)
  add_lapack_test(sgg.out sgg.in xeigtsts)
  add_lapack_test(sgd.out sgd.in xeigtsts)
  add_lapack_test(ssb.out ssb.in xeigtsts)
  add_lapack_test(ssg.out ssg.in xeigtsts)
  add_lapack_test(sbal.out sbal.in xeigtsts)
  add_lapack_test(sbak.out sbak.in xeigtsts)
  add_lapack_test(sgbal.out sgbal.in xeigtsts)
  add_lapack_test(sgbak.out sgbak.in xeigtsts)
  add_lapack_test(sbb.out sbb.in xeigtsts)
  add_lapack_test(sglm.out glm.in xeigtsts)
  add_lapack_test(sgqr.out gqr.in xeigtsts)
  add_lapack_test(sgsv.out gsv.in xeigtsts)
  add_lapack_test(scsd.out csd.in xeigtsts)
  add_lapack_test(scsd1.out csd1.in xeigtsts)
  add_lapack_test(slse.out lse.in xeigtsts)

  # ======== SINGLE DMD EIG TESTS ===========================
  add_lapack_test(sdmd.out sdmd.in xdmdeigtsts)

  # ======== SINGLE QZ SCALING REGRESSION ====================
  if(BUILD_DEFAULT_API)
    add_test(NAME LAPACK-test_sgges3_scaling COMMAND $<TARGET_FILE:test_sgges3_scaling>)
    add_test(NAME LAPACK-test_sgghd3_initz_lwork COMMAND $<TARGET_FILE:test_sgghd3_initz_lwork>)
    add_test(NAME LAPACK-test_sgesvj_emptsw COMMAND $<TARGET_FILE:test_sgesvj_emptsw>)
    add_test(NAME LAPACK-test_ssvd_range_boundaries COMMAND $<TARGET_FILE:test_ssvd_range_boundaries>)
    add_test(NAME LAPACK-test_sgesdd_small_values COMMAND $<TARGET_FILE:test_sgesdd_small_values>)
    add_test(NAME LAPACK-test_sbdsdc_small_values COMMAND $<TARGET_FILE:test_sbdsdc_small_values>)
    add_test(NAME LAPACK-test_slasdz_threshold COMMAND $<TARGET_FILE:test_slasdz_threshold>)
  endif()
  if(BUILD_INDEX64_EXT_API)
    add_test(NAME LAPACK-test_sgges3_scaling_64 COMMAND $<TARGET_FILE:test_sgges3_scaling_64>)
    add_test(NAME LAPACK-test_sgghd3_initz_lwork_64 COMMAND $<TARGET_FILE:test_sgghd3_initz_lwork_64>)
    add_test(NAME LAPACK-test_sgesvj_emptsw_64 COMMAND $<TARGET_FILE:test_sgesvj_emptsw_64>)
    add_test(NAME LAPACK-test_ssvd_range_boundaries_64 COMMAND $<TARGET_FILE:test_ssvd_range_boundaries_64>)
    add_test(NAME LAPACK-test_sgesdd_small_values_64 COMMAND $<TARGET_FILE:test_sgesdd_small_values_64>)
    add_test(NAME LAPACK-test_sbdsdc_small_values_64 COMMAND $<TARGET_FILE:test_sbdsdc_small_values_64>)
    add_test(NAME LAPACK-test_slasdz_threshold_64 COMMAND $<TARGET_FILE:test_slasdz_threshold_64>)
  endif()
endif()

if(BUILD_DOUBLE)
  # ======== DOUBLE LIN TESTS ===========================
  add_lapack_test(dtest.out dtest.in xlintstd)

  # ======== DOUBLE RFP LIN TESTS ========================
  add_lapack_test(dtest_rfp.out dtest_rfp.in xlintstrfd)

  # ======== DOUBLE EIG TESTS ===========================
  add_lapack_test(dnep.out nep.in xeigtstd)
  add_lapack_test(dsep.out sep.in xeigtstd)
  add_lapack_test(dsteds.out steds.in test_dsteds_interfaces)
  add_lapack_test(dsteds_error_locations.out steds.in test_dsteds_error_locations)
  add_lapack_test(dsteds_merge_failures.out steds.in test_dsteds_merge_failures)
  add_lapack_test(dse2.out se2.in xeigtstd)
  add_lapack_test(dsvd.out svd.in xeigtstd)
  add_lapack_test(dec.out dec.in xeigtstd)
  add_lapack_test(ded.out ded.in xeigtstd)
  add_lapack_test(dgg.out dgg.in xeigtstd)
  add_lapack_test(dgd.out dgd.in xeigtstd)
  add_lapack_test(dsb.out dsb.in xeigtstd)
  add_lapack_test(dsg.out dsg.in xeigtstd)
  add_lapack_test(dbal.out dbal.in xeigtstd)
  add_lapack_test(dbak.out dbak.in xeigtstd)
  add_lapack_test(dgbal.out dgbal.in xeigtstd)
  add_lapack_test(dgbak.out dgbak.in xeigtstd)
  add_lapack_test(dbb.out dbb.in xeigtstd)
  add_lapack_test(dglm.out glm.in xeigtstd)
  add_lapack_test(dgqr.out gqr.in xeigtstd)
  add_lapack_test(dgsv.out gsv.in xeigtstd)
  add_lapack_test(dcsd.out csd.in xeigtstd)
  add_lapack_test(dcsd1.out csd1.in xeigtstd)
  add_lapack_test(dlse.out lse.in xeigtstd)

  # ======== DOUBLE DMD EIG TESTS ===========================
  add_lapack_test(ddmd.out ddmd.in xdmdeigtstd)

  # ======== DOUBLE QZ SCALING REGRESSION ====================
  if(BUILD_DEFAULT_API)
    add_test(NAME LAPACK-test_dgges3_scaling COMMAND $<TARGET_FILE:test_dgges3_scaling>)
    add_test(NAME LAPACK-test_dgghd3_initz_lwork COMMAND $<TARGET_FILE:test_dgghd3_initz_lwork>)
    add_test(NAME LAPACK-test_dgesvj_emptsw COMMAND $<TARGET_FILE:test_dgesvj_emptsw>)
    add_test(NAME LAPACK-test_dsvd_range_boundaries COMMAND $<TARGET_FILE:test_dsvd_range_boundaries>)
    add_test(NAME LAPACK-test_dgesdd_small_values COMMAND $<TARGET_FILE:test_dgesdd_small_values>)
    add_test(NAME LAPACK-test_dbdsdc_small_values COMMAND $<TARGET_FILE:test_dbdsdc_small_values>)
    add_test(NAME LAPACK-test_dlasdz_threshold COMMAND $<TARGET_FILE:test_dlasdz_threshold>)
  endif()
  if(BUILD_INDEX64_EXT_API)
    add_test(NAME LAPACK-test_dgges3_scaling_64 COMMAND $<TARGET_FILE:test_dgges3_scaling_64>)
    add_test(NAME LAPACK-test_dgghd3_initz_lwork_64 COMMAND $<TARGET_FILE:test_dgghd3_initz_lwork_64>)
    add_test(NAME LAPACK-test_dgesvj_emptsw_64 COMMAND $<TARGET_FILE:test_dgesvj_emptsw_64>)
    add_test(NAME LAPACK-test_dsvd_range_boundaries_64 COMMAND $<TARGET_FILE:test_dsvd_range_boundaries_64>)
    add_test(NAME LAPACK-test_dgesdd_small_values_64 COMMAND $<TARGET_FILE:test_dgesdd_small_values_64>)
    add_test(NAME LAPACK-test_dbdsdc_small_values_64 COMMAND $<TARGET_FILE:test_dbdsdc_small_values_64>)
    add_test(NAME LAPACK-test_dlasdz_threshold_64 COMMAND $<TARGET_FILE:test_dlasdz_threshold_64>)
  endif()
endif()

if(BUILD_COMPLEX)
  # ======== COMPLEX LIN TESTS ========================
  add_lapack_test(ctest.out ctest.in xlintstc)

  # ======== COMPLEX RFP LIN TESTS ========================
  add_lapack_test(ctest_rfp.out ctest_rfp.in xlintstrfc)

  # ======== COMPLEX EIG TESTS ===========================
  add_lapack_test(cnep.out nep.in xeigtstc)
  add_lapack_test(csep.out sep.in xeigtstc)
  add_lapack_test(cse2.out se2.in xeigtstc)
  add_lapack_test(csvd.out svd.in xeigtstc)
  add_lapack_test(cec.out cec.in xeigtstc)
  add_lapack_test(ced.out ced.in xeigtstc)
  add_lapack_test(cgg.out cgg.in xeigtstc)
  add_lapack_test(cgd.out cgd.in xeigtstc)
  add_lapack_test(csb.out csb.in xeigtstc)
  add_lapack_test(csg.out csg.in xeigtstc)
  add_lapack_test(cbal.out cbal.in xeigtstc)
  add_lapack_test(cbak.out cbak.in xeigtstc)
  add_lapack_test(cgbal.out cgbal.in xeigtstc)
  add_lapack_test(cgbak.out cgbak.in xeigtstc)
  add_lapack_test(cbb.out cbb.in xeigtstc)
  add_lapack_test(cglm.out glm.in xeigtstc)
  add_lapack_test(cgqr.out gqr.in xeigtstc)
  add_lapack_test(cgsv.out gsv.in xeigtstc)
  add_lapack_test(ccsd.out csd.in xeigtstc)
  add_lapack_test(ccsd1.out csd1.in xeigtstc)
  add_lapack_test(clse.out lse.in xeigtstc)

  # ======== COMPLEX DMD EIG TESTS ===========================
  add_lapack_test(cdmd.out cdmd.in xdmdeigtstc)

  # ======== COMPLEX QZ SCALING REGRESSION ===================
  if(BUILD_DEFAULT_API)
    add_test(NAME LAPACK-test_cgges3_scaling COMMAND $<TARGET_FILE:test_cgges3_scaling>)
    add_test(NAME LAPACK-test_cgghd3_initz_lwork COMMAND $<TARGET_FILE:test_cgghd3_initz_lwork>)
    add_test(NAME LAPACK-test_cgesvj_emptsw COMMAND $<TARGET_FILE:test_cgesvj_emptsw>)
    add_test(NAME LAPACK-test_csvd_range_boundaries COMMAND $<TARGET_FILE:test_csvd_range_boundaries>)
    add_test(NAME LAPACK-test_cgesdd_small_values COMMAND $<TARGET_FILE:test_cgesdd_small_values>)
  endif()
  if(BUILD_INDEX64_EXT_API)
    add_test(NAME LAPACK-test_cgges3_scaling_64 COMMAND $<TARGET_FILE:test_cgges3_scaling_64>)
    add_test(NAME LAPACK-test_cgghd3_initz_lwork_64 COMMAND $<TARGET_FILE:test_cgghd3_initz_lwork_64>)
    add_test(NAME LAPACK-test_cgesvj_emptsw_64 COMMAND $<TARGET_FILE:test_cgesvj_emptsw_64>)
    add_test(NAME LAPACK-test_csvd_range_boundaries_64 COMMAND $<TARGET_FILE:test_csvd_range_boundaries_64>)
    add_test(NAME LAPACK-test_cgesdd_small_values_64 COMMAND $<TARGET_FILE:test_cgesdd_small_values_64>)
  endif()
endif()

if(BUILD_COMPLEX16)

  # ======== COMPLEX16 LIN TESTS ========================
  add_lapack_test(ztest.out ztest.in xlintstz)

  # ======== COMPLEX16 RFP LIN TESTS ========================
  add_lapack_test(ztest_rfp.out ztest_rfp.in xlintstrfz)

  # ======== COMPLEX16 EIG TESTS ===========================
  add_lapack_test(znep.out nep.in xeigtstz)
  add_lapack_test(zsep.out sep.in xeigtstz)
  add_lapack_test(zse2.out se2.in xeigtstz)
  add_lapack_test(zsvd.out svd.in xeigtstz)
  add_lapack_test(zec.out zec.in xeigtstz)
  add_lapack_test(zed.out zed.in xeigtstz)
  add_lapack_test(zgg.out zgg.in xeigtstz)
  add_lapack_test(zgd.out zgd.in xeigtstz)
  add_lapack_test(zsb.out zsb.in xeigtstz)
  add_lapack_test(zsg.out zsg.in xeigtstz)
  add_lapack_test(zbal.out zbal.in xeigtstz)
  add_lapack_test(zbak.out zbak.in xeigtstz)
  add_lapack_test(zgbal.out zgbal.in xeigtstz)
  add_lapack_test(zgbak.out zgbak.in xeigtstz)
  add_lapack_test(zbb.out zbb.in xeigtstz)
  add_lapack_test(zglm.out glm.in xeigtstz)
  add_lapack_test(zgqr.out gqr.in xeigtstz)
  add_lapack_test(zgsv.out gsv.in xeigtstz)
  add_lapack_test(zcsd.out csd.in xeigtstz)
  add_lapack_test(zcsd1.out csd1.in xeigtstz)
  add_lapack_test(zlse.out lse.in xeigtstz)

  # ======== COMPLEX16 DMD EIG TESTS ===========================
  add_lapack_test(zdmd.out zdmd.in xdmdeigtstz)

  # ======== COMPLEX16 WORKSPACE QUERY PRECISION TEST ===========
  if(BUILD_DEFAULT_API)
    add_test(NAME LAPACK-test_wq_zrwork COMMAND $<TARGET_FILE:test_wq_zrwork>)
    add_test(NAME LAPACK-test_zgges3_scaling COMMAND $<TARGET_FILE:test_zgges3_scaling>)
    add_test(NAME LAPACK-test_zgghd3_initz_lwork COMMAND $<TARGET_FILE:test_zgghd3_initz_lwork>)
    add_test(NAME LAPACK-test_zgesvj_emptsw COMMAND $<TARGET_FILE:test_zgesvj_emptsw>)
    add_test(NAME LAPACK-test_zsvd_range_boundaries COMMAND $<TARGET_FILE:test_zsvd_range_boundaries>)
    add_test(NAME LAPACK-test_zgesdd_small_values COMMAND $<TARGET_FILE:test_zgesdd_small_values>)
  endif()
  if(BUILD_INDEX64_EXT_API)
    add_test(NAME LAPACK-test_wq_zrwork_64 COMMAND $<TARGET_FILE:test_wq_zrwork_64>)
    add_test(NAME LAPACK-test_zgges3_scaling_64 COMMAND $<TARGET_FILE:test_zgges3_scaling_64>)
    add_test(NAME LAPACK-test_zgghd3_initz_lwork_64 COMMAND $<TARGET_FILE:test_zgghd3_initz_lwork_64>)
    add_test(NAME LAPACK-test_zgesvj_emptsw_64 COMMAND $<TARGET_FILE:test_zgesvj_emptsw_64>)
    add_test(NAME LAPACK-test_zsvd_range_boundaries_64 COMMAND $<TARGET_FILE:test_zsvd_range_boundaries_64>)
    add_test(NAME LAPACK-test_zgesdd_small_values_64 COMMAND $<TARGET_FILE:test_zgesdd_small_values_64>)
  endif()
endif()


if(BUILD_SINGLE AND BUILD_DOUBLE)
  # ======== SINGLE-DOUBLE PROTO LIN TESTS ==============
  add_lapack_test(dstest.out dstest.in xlintstds)
endif()


if(BUILD_COMPLEX AND BUILD_COMPLEX16)
  # ======== COMPLEX-COMPLEX16 LIN TESTS ========================
  add_lapack_test(zctest.out zctest.in xlintstzc)
endif()
