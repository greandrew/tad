# GradBench C++ tool: one executable per eval, built by cpp.py via `make -C tools/aad bin/<eval>`.
# include/ holds a copy of the aad headers (include/aad/) and, from Session A3, the forward and
# adjoint sources (include/src/...), placed there by bench/gradbench/sync.sh in the aad repository.
EXECUTABLES=hello gmm ba ode llsq

include ../../cpp/common.mk

# aad is C++20 (DESIGN.md §1); the later -std wins over common.mk's -std=c++17.
CXXFLAGS+=-std=c++20 -Iinclude
LDFLAGS+=-pthread
