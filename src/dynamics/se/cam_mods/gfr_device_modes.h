/* Device-coupling modes for the SE HOMME backend (GPU work, opt-in).
 * CAM's configure keeps only the LAST -cppdefs value, so each testmod sets one
 * macro naming its mode, and this header derives everything that mode implies.
 *   SE_GFR_DEVICE_CHECK                  shadow check (answers unchanged)
 *   SE_GFR_DEVICE_COUPLING               "Use": device remap, HOMME push/pull on
 *   SE_GFR_DEVICE_RESIDENT               "Resident": device remap, push/pull off
 *   SE_GFR_DEVICE_RESIDENT_KEEP_PULL     diagnostic: Resident, but keep the pull
 *   SE_GFR_DEVICE_USE_SKIP_PULL          diagnostic: Use, but drop the pull
 *   SE_GFR_DEVICE_CHECK_P0               test: shadow check with HOMME's Fortran p0 = 1000 mb
 *                                        (HOMME fork physical_constants reads the same macro)
 *   SE_GFR_DEVICE_CHECK_CONST            test: shadow check with all HOMME Fortran constants = Hommexx's
 *   SE_GFR_DEVICE_CHECK_CONST_BFB        CHECK_CONST, built in BFB testing mode (as below)
 *   SE_GFR_DEVICE_RESIDENT_BFB           Resident, built for bit-for-bit CPU-vs-GPU testing (buildlib adds
 *                                        HOMMEXX_BFB_TESTING and no-FMA C++ flags when it sees *_BFB)   */
#ifndef SE_GFR_DEVICE_MODES_H
#define SE_GFR_DEVICE_MODES_H
#if defined(SE_GFR_DEVICE_CHECK_CONST_BFB)
#  define SE_GFR_DEVICE_CHECK_CONST
#endif
#if defined(SE_GFR_DEVICE_CHECK_P0) || defined(SE_GFR_DEVICE_CHECK_CONST)
#  define SE_GFR_DEVICE_CHECK
#endif
#if defined(SE_GFR_DEVICE_RESIDENT_BFB)
#  define SE_GFR_DEVICE_RESIDENT
#endif
#if defined(SE_GFR_DEVICE_RESIDENT_KEEP_PULL)
#  define SE_GFR_DEVICE_RESIDENT
#  define SE_GFR_KEEP_PULL
#endif
#if defined(SE_GFR_DEVICE_USE_SKIP_PULL)
#  define SE_GFR_DEVICE_COUPLING
#  define SE_GFR_SKIP_PULL
#endif
#if defined(SE_GFR_DEVICE_RESIDENT) && !defined(SE_GFR_DEVICE_COUPLING)
#  define SE_GFR_DEVICE_COUPLING
#endif
#endif
