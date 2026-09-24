# Forward-overhead benchmark (PROMPTS.md Session 2 / Gate 2). Built at -O2 as the prompt specifies:
# CMAKE_CXX_FLAGS_RELEASE (-O3) comes earlier on the command line and the last -O wins.
add_executable(forward_bench forward_bench.cpp)
target_link_libraries(forward_bench PRIVATE aad::aad)
target_compile_options(forward_bench PRIVATE -O2)
# Registered with ctest so it runs under the same command as everything else
# (`ctest --test-dir build -R bench_forward -V` prints the ratio). It always exits 0: the gate is
# read by a human, not enforced by CI (timing on shared runners is noisy).
add_test(NAME bench_forward COMMAND forward_bench)
set_tests_properties(bench_forward PROPERTIES LABELS bench)

# Derivative cost per point (plain / dual / f_adj, optionally CoDiPack). ctest name bench_adjoint.
add_executable(adjoint_bench adjoint_bench.cpp)
target_link_libraries(adjoint_bench PRIVATE aad::aad)
target_compile_options(adjoint_bench PRIVATE -O2)
if(AAD_CODIPACK_DIR)
  target_include_directories(adjoint_bench SYSTEM PRIVATE ${AAD_CODIPACK_DIR})
  target_compile_definitions(adjoint_bench PRIVATE AAD_HAVE_CODIPACK=1)
endif()
add_test(NAME bench_adjoint COMMAND adjoint_bench)
set_tests_properties(bench_adjoint PROPERTIES LABELS bench)
