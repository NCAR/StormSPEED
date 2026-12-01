#!/bin/bash
# g++ for HOMME's C++ in NVHPC CPU builds with HOMME_BFB_TESTING=TRUE.
# buildlib copies this to EXEROOT/gxx_bfb_wrapper, filling in @GXX@ (NVHPC's own
# g++, the GPU build's nvcc host compiler) and @MPICH@ (CRAY_MPICH_DIR), and uses it
# as CXX.  The case's CXXFLAGS are nvc++ flags (and carry the CPPDEFS), so drop
# the nvc++-only ones and add g++'s: no FP contraction (no FMA), MPI headers.
args=()
for a in "$@"; do
  case "$a" in
    -Mnofma|-Mflushz|-Kieee|-tp=*|-mp|-gopt|-time|-traceback|-Minfo*|-Mvect*) ;;
    *) args+=("$a") ;;
  esac
done
exec @GXX@ -ffp-contract=off -I@MPICH@/include "${args[@]}"
