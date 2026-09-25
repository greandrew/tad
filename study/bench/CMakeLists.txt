# study/bench — the study's timing harness (study/PROTOCOL.md §Performance protocol).
# Enabled with -DAAD_STUDY_BENCH=ON; built at -O2 like bench/ so the numbers are comparable with
# bench_forward / bench_adjoint. perf_bench_cuda appears when the tree is configured with
# -DAAD_CUDA=ON. Neither is registered with ctest: study/bench/run_perf.sh runs them pinned and
# records the environment.
add_executable(perf_bench perf_bench.cpp)
target_link_libraries(perf_bench PRIVATE aad::aad)
target_compile_options(perf_bench PRIVATE -O2)
target_include_directories(perf_bench PRIVATE ${PROJECT_SOURCE_DIR})   # study/bench/, bench/gradbench/aad/
find_package(Threads REQUIRED)
target_link_libraries(perf_bench PRIVATE Threads::Threads)

if(AAD_CUDA)
  add_executable(perf_bench_cuda perf_bench.cu)
  target_link_libraries(perf_bench_cuda PRIVATE aad::aad)
  target_compile_options(perf_bench_cuda PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-O2>)
endif()
