// study/tierC/prof/memory_B.cpp — Stage B copy of memory.cpp (Session C4; the Stage A tool stays unchanged): modes
// water (the hydrosphere of Rice's median planet outside-in from the surface) and shot (one three-layer shot at its
// root B1, 218 K); the others as in memory.cpp. The
// host-only adjoints keep per-iteration state in std::deque (DESIGN R5), the only heap use in the library;
// a counting global operator new/delete records the live bytes and their high-water mark during one call of
// evolve_step_adj, integrate_layer_adj (mantle outside-in from the surface; core inside-out) and
// shot_residual_adj at the Earth-like root, next to the primal (which allocates nothing). With the
// iteration counts from the primal (accepted steps) this gives the storage per step. Process peak RSS
// (getrusage) is printed too; run one mode per process for a clean RSS. Prints JSON.
//   memory_B <evolve|mantle|core|water|shot>
#include <aad/aad.hpp>
#include "src/forward/tierC/evolve_step.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/forward/tierC/shot_residual.hpp"
#include "src/adjoint/evolve_step_adj.hpp"
#include "src/adjoint/integrate_layer_adj.hpp"
#include "src/adjoint/shot_residual_adj.hpp"

#include <sys/resource.h>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <string>

namespace {
std::size_t live = 0, peak = 0, n_alloc = 0;
}
void* operator new(std::size_t n) {
    void* p = std::malloc(n + 16);
    if (!p) throw std::bad_alloc();
    *static_cast<std::size_t*>(p) = n;
    live += n;
    ++n_alloc;
    if (live > peak) peak = live;
    return static_cast<char*>(p) + 16;
}
void operator delete(void* p) noexcept {
    if (!p) return;
    char* b = static_cast<char*>(p) - 16;
    live -= *reinterpret_cast<std::size_t*>(b);
    std::free(b);
}
void operator delete(void* p, std::size_t) noexcept { operator delete(p); }

namespace {
struct meas {
    std::size_t peak_bytes, allocations;
};
template <class F>
meas measure(F f) {
    const std::size_t base = live;
    peak = live;
    n_alloc = 0;
    f();
    return {peak - base, n_alloc};
}
long maxrss_kib() {
    rusage u{};
    getrusage(RUSAGE_SELF, &u);
    return u.ru_maxrss;
}
using aad::ad;
}  // namespace

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "shot";
    const long rss0 = maxrss_kib();
    meas mp{}, ma{};
    if (mode == "evolve") {   // one step of the suggested length, Brg outside-in (first attempt accepted)
        const double t0 = 3.45e27, y0[3] = {392577939.02909106, 1123688676190.1467, 424.12947257294832}, h = 2.7835562276572896e+25,
                     k1[3] = {-9.6416047891801359e-20, 5.6395166742279844e-16, 4.3580372116707233e-26}, rho = 5.3553644192913179, Mt = 5.9722e27;
        mp = measure([&] {
            double y[3], d[3], t, hn;
            int st;
            evolve_step(t0, y0, h, t0 + 20 * h, k1, 0, rho, Mt, 1e-12, -1, 5, y, d, t, hn, st);
        });
        ma = measure([&] {
            ad<double> a0(t0), ay[3] = {ad<double>(y0[0]), ad<double>(y0[1]), ad<double>(y0[2])}, ah(h), a1(t0 + 20 * h),
                ak[3] = {ad<double>(k1[0]), ad<double>(k1[1]), ad<double>(k1[2])}, ar(rho), aM(Mt), y[3], d[3], t, out;
            for (int j = 0; j < 3; j++) { y[j].a = 1; d[j].a = 1; }
            t.a = 1;
            out.a = 1;
            double hn;
            int st;
            evolve_step_adj(a0, ay, ah, a1, ak, 0, ar, aM, 1e-12, -1, 5, y, d, t, hn, st, out);
        });
    } else if (mode == "water") {   // B1's hydrosphere: Ice Ih, Dummy, VI, VII, three located switches
        const double s[8] = {0, 664919796.34522021, 1e5, 218, 47201018668277272, 0.92102755436654993, 4.2815299020000038e+26, 6.2051158e27};
        mp = measure([&] {
            const double y0[3] = {s[1], s[2], s[3]};
            double o[4], c[4];
            integrate_layer(s[0], y0, s[4], s[5], s[6], s[7], 1e15, 1e-12, -1, 2, 7, o, c);
        });
        ma = measure([&] {
            ad<double> m0(s[0]), y0[3] = {ad<double>(s[1]), ad<double>(s[2]), ad<double>(s[3])}, h0(s[4]), r0(s[5]), me(s[6]), Mt(s[7]), o[4];
            for (auto& v : o) v.a = 1;
            double c[4];
            integrate_layer_adj(m0, y0, h0, r0, me, Mt, 1e15, 1e-12, -1, 2, 7, o, c);
        });
    } else if (mode == "mantle" || mode == "core") {
        const bool m = mode == "mantle";
        const double s[8] = {m ? 0 : 1e14, m ? 627777825.43872023 : 11705.053506211831, m ? 1e5 : 4494394793979.0498, m ? 300 : 616.74608539221947,
                             m ? 38968505624521000 : 2.5e13, m ? 3.2216970699172753 : 14.886451291215568, m ? 4.0312350000000001e+27 : 1.1944400000000001e+27,
                             5.9722e27};
        const int dir = m ? -1 : 1, layer = m ? 1 : 0, ph = m ? 2 : 0;
        const double Pst = m ? 1e15 : 1e5;
        mp = measure([&] {
            const double y0[3] = {s[1], s[2], s[3]};
            double o[4], c[4];
            integrate_layer(s[0], y0, s[4], s[5], s[6], s[7], Pst, 1e-12, dir, layer, ph, o, c);
        });
        ma = measure([&] {
            ad<double> m0(s[0]), y0[3] = {ad<double>(s[1]), ad<double>(s[2]), ad<double>(s[3])}, h0(s[4]), r0(s[5]), me(s[6]), Mt(s[7]), o[4];
            for (auto& v : o) v.a = 1;
            double c[4];
            integrate_layer_adj(m0, y0, h0, r0, me, Mt, Pst, 1e-12, dir, layer, ph, o, c);
        });
    } else {
        const double x[6] = {664919796.34522021, 4393545561936.3188, 533.05205975497233, 1.039, 0.307, 0.624};
        mp = measure([&] {
            double F[3];
            shot_residual(x[0], x[1], x[2], x[3], x[4], x[5], 218.0, 1e5, 1e-12, F);
        });
        ma = measure([&] {
            ad<double> a[6] = {ad<double>(x[0]), ad<double>(x[1]), ad<double>(x[2]), ad<double>(x[3]), ad<double>(x[4]), ad<double>(x[5])}, F[3];
            for (auto& f : F) f.a = 1;
            shot_residual_adj(a[0], a[1], a[2], a[3], a[4], a[5], 218.0, 1e5, 1e-12, F);
        });
    }
    std::printf("{\"mode\": \"%s\", \"primal_peak_heap_bytes\": %zu, \"primal_allocations\": %zu, \"adjoint_peak_heap_bytes\": %zu, "
                "\"adjoint_allocations\": %zu, \"maxrss_kib_before\": %ld, \"maxrss_kib_after\": %ld}\n",
                mode.c_str(), mp.peak_bytes, mp.allocations, ma.peak_bytes, ma.allocations, rss0, maxrss_kib());
    return 0;
}
