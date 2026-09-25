# doctest single header, vendored at tests/doctest.h
add_library(doctest INTERFACE)
target_include_directories(doctest INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})

# Core / math tests appear in Sessions 1–2; registered when the files exist.
foreach(core_test test_core test_math)
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${core_test}.cpp)
    add_executable(${core_test} ${core_test}.cpp)
    target_link_libraries(${core_test} PRIVATE aad::aad doctest)
    add_test(NAME ${core_test} COMMAND ${core_test})
  endif()
endforeach()

# One executable per adjoint: tests/adjoint/test_<name>.cpp -> ctest name adjoint_<name>.
# Zero-touch registration (CONFIGURE_DEPENDS re-globs on every build); the writer never edits CMake.
file(GLOB AAD_ADJOINT_TESTS CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/adjoint/test_*.cpp)
foreach(src ${AAD_ADJOINT_TESTS})
  get_filename_component(stem ${src} NAME_WE)          # test_<name>
  string(REGEX REPLACE "^test_" "" name ${stem})
  set(target adjoint_${name})
  add_executable(${target} ${src})
  target_link_libraries(${target} PRIVATE aad::aad doctest)
  add_test(NAME ${target} COMMAND ${target})
endforeach()

# Primal tests of forward functions (Tier B): tests/primal/test_<name>.cpp -> ctest name primal_<name>.
file(GLOB AAD_PRIMAL_TESTS CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/primal/test_*.cpp)
foreach(src ${AAD_PRIMAL_TESTS})
  get_filename_component(stem ${src} NAME_WE)
  string(REGEX REPLACE "^test_" "" name ${stem})
  set(target primal_${name})
  add_executable(${target} ${src})
  target_link_libraries(${target} PRIVATE aad::aad doctest)
  add_test(NAME ${target} COMMAND ${target})
endforeach()

# Device tests (Session 3): tests/cuda/*.cu -> ctest name cuda_<name>.
if(AAD_CUDA)
  file(GLOB AAD_CUDA_TESTS CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/cuda/*.cu)
  foreach(src ${AAD_CUDA_TESTS})
    get_filename_component(stem ${src} NAME_WE)
    set(target cuda_${stem})
    add_executable(${target} ${src})
    target_link_libraries(${target} PRIVATE aad::aad doctest)
    add_test(NAME ${target} COMMAND ${target})
  endforeach()
endif()
