cmake_minimum_required(VERSION 3.24)
project(aad LANGUAGES CXX)

# ---- options ---------------------------------------------------------------
option(AAD_CUDA "Build the CUDA (device) tests with nvcc, CUDA 13+" OFF)
option(AAD_CUDA_FMAD "Allow FMA contraction on device (OFF = --fmad=false, the bitwise configuration)" ON)
set(AAD_CUDA_ARCH "native" CACHE STRING "CUDA architectures (must be >= 60 for double atomicAdd)")
set(AAD_CODIPACK_DIR "" CACHE PATH "CoDiPack include directory; enables the CoDiPack columns of bench/adjoint_bench")
option(AAD_BENCH "Build bench/ (forward_bench, adjoint_bench); the study harness turns it off in blinded snapshots" ON)
option(AAD_STUDY_BENCH "Build study/bench (perf_bench: primal/adjoint timing for study/results/perf)" OFF)

# ---- host toolchain --------------------------------------------------------
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

add_library(aad INTERFACE)
add_library(aad::aad ALIAS aad)
target_include_directories(aad INTERFACE
  ${CMAKE_CURRENT_SOURCE_DIR}/include   # <aad/aad.hpp>
  ${CMAKE_CURRENT_SOURCE_DIR})          # "src/forward/<name>.hpp", "src/adjoint/<name>_adj.hpp"
target_compile_features(aad INTERFACE cxx_std_20)
target_compile_options(aad INTERFACE
  $<$<COMPILE_LANGUAGE:CXX>:-Wall -Wextra -Werror>)

# ---- CUDA ------------------------------------------------------------------
if(AAD_CUDA)
  enable_language(CUDA)
  find_package(CUDAToolkit 13 REQUIRED)
  set(CMAKE_CUDA_STANDARD 20)
  set(CMAKE_CUDA_STANDARD_REQUIRED ON)
  set(CMAKE_CUDA_EXTENSIONS OFF)
  set(CMAKE_CUDA_ARCHITECTURES ${AAD_CUDA_ARCH})
  target_compile_definitions(aad INTERFACE AAD_HAVE_CUDA=1 AAD_CUDA_FMAD=$<BOOL:${AAD_CUDA_FMAD}>)
  target_compile_options(aad INTERFACE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-relaxed-constexpr -Werror all-warnings -Xcompiler=-Wall,-Wextra,-Werror>
    $<$<AND:$<COMPILE_LANGUAGE:CUDA>,$<NOT:$<BOOL:${AAD_CUDA_FMAD}>>>:--fmad=false>)
endif()

# ---- docs (Doxygen) --------------------------------------------------------
find_package(Doxygen QUIET OPTIONAL_COMPONENTS dot)
if(DOXYGEN_FOUND)
  set(DOXYGEN_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/docs")   # HTML in <build>/docs/html
  set(DOXYGEN_WARN_LOGFILE "${CMAKE_BINARY_DIR}/doxygen-warnings.txt")
  if(DOXYGEN_DOT_FOUND)
    set(DOXYGEN_HAVE_DOT YES)
  else()
    set(DOXYGEN_HAVE_DOT NO)
  endif()
  configure_file(docs/Doxyfile.in ${CMAKE_BINARY_DIR}/Doxyfile @ONLY)
  add_custom_target(docs
    COMMAND ${DOXYGEN_EXECUTABLE} ${CMAKE_BINARY_DIR}/Doxyfile
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    COMMENT "Generating API documentation with Doxygen"
    VERBATIM)
else()
  message(STATUS "Doxygen not found; the 'docs' target is unavailable")
endif()

# ---- tests -----------------------------------------------------------------
include(CTest)
if(BUILD_TESTING)
  add_subdirectory(tests)
  if(AAD_BENCH)
    add_subdirectory(bench)   # forward_bench, ctest name bench_forward (Session 2, Gate 2)
  endif()
endif()
if(AAD_STUDY_BENCH)
  add_subdirectory(study/bench)   # perf_bench (study/PROTOCOL.md, RQ2)
endif()
