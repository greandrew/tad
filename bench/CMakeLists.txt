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
