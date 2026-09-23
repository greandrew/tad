// aad/cuda.hpp — host/device annotation and host-only assert (DESIGN.md §2, §8).
#pragma once

#if defined(__CUDACC__)
#  define AAD_HD __host__ __device__
#else
#  define AAD_HD
#endif

// Host-only assert: compiled out on device and in NDEBUG builds.
#if !defined(__CUDA_ARCH__) && !defined(NDEBUG)
#  include <cassert>
#  define AAD_ASSERT(c) assert(c)
#else
#  define AAD_ASSERT(c) ((void)0)
#endif
