/*
 * Bit-for-bit (HOMME_BFB_TESTING) builds: give the CPU the GPU's handling of
 * subnormal numbers.  NVHPC CPU builds use -Mflushz, so the program starts with
 * flush-to-zero (FTZ) and denormals-are-zero (DAZ) set in MXCSR, and all CPU code
 * in the process (Fortran, and Hommexx's C++ in CPU builds) flushes subnormals.
 * NVIDIA GPUs keep double-precision subnormals.  Clearing FTZ and DAZ makes the
 * CPU side behave like the GPU.  Returns the previous MXCSR (0 where not x86).
 */
#if defined(__x86_64__) || defined(__i386__)
#include <xmmintrin.h>
#endif

unsigned int homme_bfb_fp_env_like_gpu(void)
{
#if defined(__x86_64__) || defined(__i386__)
  unsigned int old = _mm_getcsr();
  _mm_setcsr(old & ~(0x8000u | 0x0040u));   /* FTZ is bit 15, DAZ bit 6 */
  return old;
#else
  return 0u;
#endif
}
