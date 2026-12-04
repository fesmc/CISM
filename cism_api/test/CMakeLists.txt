# cism_api_test: drives CISM through cism_api, for tests/cism_api/run_tests.sh

add_executable(cism_api_test cism_api_test.F90)

IF (CISM_FORCE_FORTRAN_LINKER)
  SET_PROPERTY(TARGET cism_api_test PROPERTY LINKER_LANGUAGE Fortran)
ENDIF()

target_link_libraries(cism_api_test
    glimmercismfortran
    ${CISM_NETCDF_LIBS}
    ${CISM_MPI_LIBS}
    ${CISM_IMPLICIT_LINK_LIBS}
    ${CISM_EXTRA_LIBS}
)
