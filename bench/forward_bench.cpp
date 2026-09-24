// bench/forward_bench.cpp — forward-sweep abstraction overhead (PROMPTS.md Session 2, Gate 2).
// Compares f_example<double> against the same expression evaluated on ad<double> (the forward
// sweep of f_example_adj), same inputs, same memory traffic, built at -O2 (bench/CMakeLists.txt).
// Gate: ratio <= 1.1 on the f_example pair. Because libm sin dominates that pair, a second,
// transcendental-free pair (rational) is reported so the ratio measures something. Exit 0 always.
#include <aad/aad.hpp>
#include "src/forward/f_example.hpp"
#include "src/forward/rational.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <random>
#include <vector>

namespace {

constexpr std::size_t N = std::size_t(1) << 20;
constexpr int reps = 20;

using clock_t_ = std::chrono::steady_clock;
using aad::ad;

double checksum_sink = 0.0;   // keeps the loops alive; printed so the compiler cannot drop them

struct pair_result { double t_plain, t_ad, sum_plain, sum_ad; };

template <class F>
double timed(F&& body, double& sum) {
    const auto t0 = clock_t_::now();
    sum = body();
    const auto t1 = clock_t_::now();
    return std::chrono::duration<double>(t1 - t0).count();
}

// Both loops read x1[i], x2[i] from the same vectors and write one double; the ad<double> loop
// builds its leaves in registers, exactly as the forward sweep of an adjoint body does.
template <class Plain, class Ad>
pair_result run_pair(const std::vector<double>& x1, const std::vector<double>& x2, std::vector<double>& out,
                     Plain plain, Ad adf) {
    pair_result res{1e300, 1e300, 0.0, 0.0};
    auto loop_plain = [&] {
        for (std::size_t i = 0; i < N; ++i) out[i] = plain(x1[i], x2[i]);
        double s = 0; for (std::size_t i = 0; i < N; i += 4093) s += out[i]; return s;
    };
    auto loop_ad = [&] {
        for (std::size_t i = 0; i < N; ++i) out[i] = adf(x1[i], x2[i]);
        double s = 0; for (std::size_t i = 0; i < N; i += 4093) s += out[i]; return s;
    };
    // Alternate the order each rep so neither variant systematically inherits a warm cache; min time.
    for (int rep = 0; rep < reps; ++rep) {
        if (rep % 2 == 0) {
            res.t_plain = std::min(res.t_plain, timed(loop_plain, res.sum_plain));
            res.t_ad    = std::min(res.t_ad,    timed(loop_ad,    res.sum_ad));
        } else {
            res.t_ad    = std::min(res.t_ad,    timed(loop_ad,    res.sum_ad));
            res.t_plain = std::min(res.t_plain, timed(loop_plain, res.sum_plain));
        }
    }
    return res;
}

}  // namespace

int main() {
    std::vector<double> x1(N), x2(N), out(N);
    std::mt19937_64 g(0x5e551002);
    std::uniform_real_distribution<double> u(-2.0, 2.0);
    for (std::size_t i = 0; i < N; ++i) { x1[i] = u(g); x2[i] = u(g); }

    // Pair 1 (the gate): f_example<double> vs the same expression on ad<double>.
    const auto p1 = run_pair(x1, x2, out,
        [](double a, double b) { return f_example(a, b); },
        [](double a_, double b_) {
            ad<double> x1v(a_), x2v(b_);
            ad<double> t = x1v * x2v;
            ad<double> y = aad::sin(t) + x1v;
            return y.v;
        });
    // Pair 2 (informational): rational<double> vs its ad<double> forward sweep — no libm call.
    const auto p2 = run_pair(x1, x2, out,
        [](double a, double b) { return rational(a, b); },
        [](double a_, double b_) {
            ad<double> x(a_), yv(b_);
            const bool b1 = (x.v > 0.0);
            ad<double> out_;
            if (b1) { out_ = (x * yv + 1.0) / (x + 2.0); } else { out_ = (x - yv) / (1.0 + yv * yv); }
            return out_.v;
        });

    checksum_sink = p1.sum_plain + p1.sum_ad + p2.sum_plain + p2.sum_ad;
    const double ratio1 = p1.t_ad / p1.t_plain;
    const double ratio2 = p2.t_ad / p2.t_plain;
    std::printf("forward_bench: N=%zu reps=%d (min time per pass, seconds)\n", N, reps);
    std::printf("  f_example  double %.6f  ad<double> %.6f  ratio %.3f  (checksums %.6g %.6g)\n",
                p1.t_plain, p1.t_ad, ratio1, p1.sum_plain, p1.sum_ad);
    std::printf("  rational   double %.6f  ad<double> %.6f  ratio %.3f  (checksums %.6g %.6g)\n",
                p2.t_plain, p2.t_ad, ratio2, p2.sum_plain, p2.sum_ad);
    std::printf("  gate: %s (f_example ratio %.3f <= 1.1)\n", ratio1 <= 1.1 ? "PASS" : "FAIL", ratio1);
    return 0;
}
