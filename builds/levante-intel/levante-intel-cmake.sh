#!/bin/bash
# CMake configuration of CISM on DKRZ Levante (Intel ifx 2023.2, OpenMPI 5.0.8).
# In the build directory (this one, or any other with the CISM source as argument):
#   bash levante-intel-cmake.sh [CISM source dir, default ../..]
#   source levante-intel-modules && make -j 8
# Products: lib/libglimmercismfortran.a, fortran_mod_files/, cism_driver/cism_driver.
set -e
CISM_SRC=${1:-../..}
source "$(dirname "$(readlink -f "$0")")/levante-intel-modules"
NF=$(nf-config --prefix); NC=$(nc-config --prefix)

rm -f CMakeCache.txt; rm -rf CMakeFiles
cmake \
  -D CISM_BUILD_CISM_DRIVER:BOOL=ON \
  -D CISM_USE_GPTL_INSTRUMENTATION:BOOL=OFF \
  -D CISM_COUPLED:BOOL=OFF \
  -D CISM_USE_CISM_FRONT_END:BOOL=OFF \
  -D CISM_BUILD_API_TEST:BOOL=ON \
  -D CISM_NETCDF_DIR=$NF \
  -D CMAKE_C_COMPILER=mpicc \
  -D CMAKE_Fortran_COMPILER=mpif90 \
  -D CMAKE_Fortran_FLAGS:STRING="-O2 -fp-model precise -march=core-avx2 -traceback" \
  -D CMAKE_C_FLAGS:STRING="-O2 -fp-model precise" \
  -D CMAKE_EXE_LINKER_FLAGS:STRING="-qmkl=sequential -L$NC/lib -Wl,-rpath,$NF/lib -Wl,-rpath,$NC/lib -Wl,-rpath,$MKLROOT/lib/intel64" \
  -D CMAKE_VERBOSE_MAKEFILE:BOOL=OFF \
  "$CISM_SRC"
