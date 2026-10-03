// tests/adjoint/test_burgers_steps.cpp — V1/V2/V3 for burgers_steps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <tuple>

// burgers_steps<N, M>(u0[M]): N Murman-Roe upwind steps of inviscid Burgers on M periodic cells, J = sum u^2. The
// M array elements are the flat arguments of the drivers; the lambdas pack them into u0[] for the call (and unpack
// the adjoints afterwards). Cases: N = 16, M = 8 (state carried across steps, shocks and sonic points form from
// random data); N = 2, M = 3 (odd periodic wrap); N = 1, M = 1 (every loop runs once; ip = im = i, so the update is
// the identity and J = u0^2).
// Domain u0 in [-1, 1] (the stated stability range, CFL <= 0.5). Kinks: the upwind switch at a = (u_i + u_ip)/2 = 0.
// V1 points must sit >= 10h from it (h = eps^(1/3) ~ 6e-6); the "V1 points clear of the kink" test case checks that
// moving any argument by +-10h changes no upwind decision of any step, so a reseeded generator cannot silently put a
// random point on the kink. A bare |a| floor is the wrong test here: Murman-Roe keeps stationary expansion shocks
// (u_i ~ -u_ip) whose a sits near 0 for many steps but barely moves with the inputs (random point 1 of <16,8> has
// |a| = 3e-6 at u = -0.7366 | 0.7366 when the test was written, yet no decision flips within +-10h). Hand-chosen points. V1: a positive profile 0.5 + 0.4 sin (every interface upwinds
// from the left) and a negative one -0.3 - 0.5 cos (from the right). V2/V3 exactly on the kink: u0 = 0 (a = 0 at
// every interface, arm a >= 0 taken) and a stationary shock +1 ... +1, -1 ... -1 (a = 0 exactly at both jumps, the
// state never changes).

namespace {

template <int N, int M>
struct burgers_case {
    // Forward on double / long double / dual: pack the flat arguments into u0[], call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == M);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        S u0[M] = {a...};
        return burgers_steps<N, M>(u0);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == M + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[M];
        for (int i = 0; i < M; ++i) u0[i] = *p[i];
        burgers_steps_adj<N, M>(u0, *p[M]);
        for (int i = 0; i < M; ++i) *p[i] = u0[i];
    };

    // The upwind decisions a >= 0 of every interface of every step (the forward's predicate, on long double as V1's
    // reference), and the smallest |a| with the two cell values that formed it.
    struct trace {
        std::array<bool, std::size_t(N * M)> b{};
        long double amin = 1e300L, ui = 0, uip = 0;
    };
    static trace run(const std::array<long double, M>& x) {
        trace t;
        long double u[M];
        for (int i = 0; i < M; ++i) u[i] = x[i];
        for (int n = 0; n < N; ++n) {
            long double F[M];
            for (int i = 0; i < M; ++i) {
                const int ip = (i + 1) % M;
                const long double a = 0.5L * (u[i] + u[ip]);
                if (std::fabs(a) < t.amin) { t.amin = std::fabs(a); t.ui = u[i]; t.uip = u[ip]; }
                t.b[std::size_t(n * M + i)] = a >= 0;
                F[i] = a >= 0 ? 0.5L * u[i] * u[i] : 0.5L * u[ip] * u[ip];
            }
            for (int i = 0; i < M; ++i) u[i] = u[i] - 0.5L * (F[i] - F[(i + M - 1) % M]);
        }
        return t;
    }

    static aad::verify::spec<M> make_spec(const char* name) {
        aad::verify::spec<M> s{name, {}, {}, {}};
        std::array<double, M> pos{}, neg{}, zero{}, shock{};
        for (int i = 0; i < M; ++i) {
            const double x = 6.283185307179586 * (i + 0.5) / M;
            s.domain[i] = {-1.0, 1.0};
            pos[i] = 0.5 + 0.4 * std::sin(x);
            neg[i] = -0.3 - 0.5 * std::cos(x);
            zero[i] = 0.0;
            shock[i] = 2 * i < M ? 1.0 : -1.0;
        }
        s.v1_points = {pos, neg};
        s.v23_points = {zero, shock, pos};
        return s;
    }
};

using B16x8 = burgers_case<16, 8>;
using B2x3 = burgers_case<2, 3>;
using B1x1 = burgers_case<1, 1>;
const auto spec_16x8 = B16x8::make_spec("burgers_steps<16,8>");
const auto spec_2x3 = B2x3::make_spec("burgers_steps<2,3>");
const auto spec_1x1 = B1x1::make_spec("burgers_steps<1,1>");

// DESIGN §9: a V1 point sits >= 10h from the kink on each side. Checked directly: moving any one argument by
// +-10 h_i (V1's step, verify.hpp fd_step) leaves every upwind decision of every step unchanged, so no central
// difference straddles the a = 0 switch. The smallest |a| is reported for information.
template <class C, std::size_t M>
void check_clear(const aad::verify::spec<M>& s) {
    const auto pts = aad::verify::points(s, s.v1_points);
    for (std::size_t p = 0; p < pts.size(); ++p) {
        const auto x = aad::verify::widen(pts[p]);
        const auto t0 = C::run(x);
        MESSAGE("V1 point " << p << " min |a| " << double(t0.amin) << " at u_i " << double(t0.ui) << ", u_ip "
                            << double(t0.uip) << " (" << doctest::String(s.name) << ")");
        for (std::size_t i = 0; i < M; ++i) {
            const long double h = aad::verify::fd_step(pts[p][i], s.domain[i]);
            for (const long double d : {-10 * h, 10 * h}) {
                auto xd = x;
                xd[i] += d;
                INFO("V1 " << doctest::String(s.name) << " point " << p << " component " << i << " shift " << double(d));
                CHECK(C::run(xd).b == t0.b);
            }
        }
    }
}

}  // namespace

TEST_CASE("V1 points clear of the kink: burgers_steps") {
    check_clear<B16x8>(spec_16x8);
    check_clear<B2x3>(spec_2x3);
    // M = 1: ip = i, a = u0 and both arms give the same flux; no kink, nothing to check.
}
TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_16x8, B16x8::f, B16x8::adj);
    ::aad::verify::v1(spec_2x3, B2x3::f, B2x3::adj);
    ::aad::verify::v1(spec_1x1, B1x1::f, B1x1::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_16x8, B16x8::f, B16x8::adj);
    ::aad::verify::v2(spec_2x3, B2x3::f, B2x3::adj);
    ::aad::verify::v2(spec_1x1, B1x1::f, B1x1::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_16x8, B16x8::f, B16x8::adj);
    ::aad::verify::v3(spec_2x3, B2x3::f, B2x3::adj);
    ::aad::verify::v3(spec_1x1, B1x1::f, B1x1::adj);
}
