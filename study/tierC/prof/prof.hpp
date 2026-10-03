// study/tierC/prof/prof.hpp — call counts and exclusive time per Tier C function and path (force-included
// into the profiling copy made by instrument_prof.py; experimenter tool, host only, single thread).
// kind 0: primal on double; 2: primal on dual<double>; 1: the adjoint. Exclusive time = the scope's rdtsc
// span minus the spans of the profiled scopes it called.
#pragma once
#include <x86intrin.h>
#include <type_traits>

namespace aad { template <class T> struct dual; }

namespace tierc_prof {
inline long calls[12][3] = {};
inline unsigned long long excl[12][3] = {};
inline unsigned long long child_stack[256] = {};
inline int depth = 0;
struct scope {
    int id, kind;
    unsigned long long t0;
    scope(int i, int k) : id(i), kind(k), t0(__rdtsc()) {
        ++calls[id][kind];
        child_stack[++depth] = 0;
    }
    ~scope() {
        const unsigned long long span = __rdtsc() - t0;
        excl[id][kind] += span - child_stack[depth];
        --depth;
        child_stack[depth] += span;
    }
};
inline void reset() {
    for (auto& r : calls) for (auto& c : r) c = 0;
    for (auto& r : excl) for (auto& c : r) c = 0;
}
}  // namespace tierc_prof

template <class S>
constexpr int tierc_prof_kind() { return std::is_same_v<std::remove_cv_t<S>, double> ? 0 : 2; }
#define TIERC_PROF_CAT2(a, b) a##b
#define TIERC_PROF_CAT(a, b) TIERC_PROF_CAT2(a, b)
#define TIERC_PROF(id, kind) tierc_prof::scope TIERC_PROF_CAT(tierc_prof_scope_, __LINE__)(id, kind)
