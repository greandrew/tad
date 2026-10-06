// tests/adjoint/verify.hpp — the V1/V2/V3 drivers (scalar-return and in-out state functions) with the
// DESIGN.md §9 tolerances hard-coded. V1's reference difference uses the forward instantiated on
// long double (host only, §7); V2's condition factor is the tangent's own rounding on the same path.
// Library infrastructure: adjoint tests include it and declare only function, adjoint, arity,
// domain and hand-chosen points. adjoint-writer never edits this file. Host-only test code.
#pragma once
#include <aad/aad.hpp>
#include "doctest.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <tuple>
#include <vector>

namespace aad::verify {

struct range { double lo, hi; };

// What a test declares. Nothing else (in particular, no tolerance).
template <std::size_t N>
struct spec {
    const char* name;                                     // seeds the generator and labels messages
    range domain[N];                                      // per-argument [lo, hi] for the random points
    std::vector<std::array<double, N>> v1_points{};       // extra V1 points, >= 10h from any kink (h: fd_step)
    std::vector<std::array<double, N>> v23_points{};      // extra V2/V3 points; may sit exactly on a kink
};

// DESIGN.md §9 — the only copy of these numbers.
namespace tol {
constexpr double v1_rel    = 1e-6;    // |fd - ad| <= max(v1_rel * max(1, |fd|, |f(x)|/D_i), v2_cond * r_i),
                                      // fd taken on f<long double>, r_i the tangent's own rounding in
                                      // component i (same split test as V2)
constexpr double v2_abs    = 1e-12;   // |<ybar,ydot> - <xbar,xdot>| <= max(v2_abs, v2_cond * d) * scale
constexpr double v2_cond   = 10.0;    // d = |<ybar, ydot(xdot) - ydot(u) - ydot(xdot - u)>| / scale, u a random
                                      // split (the largest of v2_splits): the tangent's own rounding, on the
                                      // same execution path
constexpr int    v2_splits = 3;
constexpr double v3_value  = 1e-14;   // |y.v - f(x)| <= v3_value * max(1, |y|)
constexpr double v3_double = 1e-14;   // |xbar2 - 2 xbar1| <= v3_double * max(1, |xbar1|)  (§9: not bitwise)
}  // namespace tol

constexpr int k_random_points = 8;   // fixed by §9, not test-settable

inline std::uint64_t seed_for(const char* name) {
    std::uint64_t h = 0xcbf29ce484222325ull;   // FNV-1a 64
    for (const char* p = name; *p; ++p) { h ^= static_cast<unsigned char>(*p); h *= 0x100000001b3ull; }
    return 0x9E3779B97F4A7C15ull ^ h;
}
inline double u01(std::mt19937_64& g) { return double(g() >> 11) * 0x1.0p-53; }   // uniform [0,1), stdlib-independent

template <std::size_t N>
std::vector<std::array<double, N>> points(const spec<N>& s, const std::vector<std::array<double, N>>& extra) {
    std::mt19937_64 g(seed_for(s.name));
    std::vector<std::array<double, N>> out;
    for (int p = 0; p < k_random_points; ++p) {
        std::array<double, N> x{};
        for (std::size_t i = 0; i < N; ++i) x[i] = s.domain[i].lo + u01(g) * (s.domain[i].hi - s.domain[i].lo);
        out.push_back(x);
    }
    out.insert(out.end(), extra.begin(), extra.end());
    return out;
}

// Arity handled by std::apply over std::array.
template <class F, std::size_t N>
double eval(F& f, const std::array<double, N>& x) {
    return std::apply([&](auto... a) { return f(a...); }, x);
}
template <class F, std::size_t N>
dual<double> eval(F& f, const std::array<dual<double>, N>& x) {
    return std::apply([&](auto... a) { return f(a...); }, x);
}
// V1's long-double reference (DESIGN §9): the same forward, instantiated on long double.
template <class F, std::size_t N>
long double eval(F& f, const std::array<long double, N>& x) {
    return std::apply([&](auto... a) { return f(a...); }, x);
}
template <class F, std::size_t N>
dual<long double> eval(F& f, const std::array<dual<long double>, N>& x) {
    return std::apply([&](auto... a) { return f(a...); }, x);
}
template <std::size_t N>
std::array<long double, N> widen(const std::array<double, N>& x) {
    std::array<long double, N> w{};
    for (std::size_t i = 0; i < N; ++i) w[i] = x[i];
    return w;
}
template <class A, std::size_t N>
void call_adj(A& adj, std::array<ad<double>, N>& x, ad<double>& y) {
    std::apply([&](auto&... a) { adj(a..., y); }, x);
}

// x̄ = ∂y/∂x · ȳ from a single adjoint call with fresh zero input adjoints.
template <class A, std::size_t N>
std::array<double, N> gradient(A& adj, const std::array<double, N>& x, double ybar) {
    std::array<ad<double>, N> xs{};
    for (std::size_t i = 0; i < N; ++i) xs[i] = ad<double>(x[i]);
    ad<double> y(std::numeric_limits<double>::quiet_NaN());   // value ignored on entry (§4)
    y.a = ybar;
    call_adj(adj, xs, y);
    std::array<double, N> g{};
    for (std::size_t i = 0; i < N; ++i) g[i] = xs[i].a;
    return g;
}

// r_i: the rounding of the tangent's component i on the same execution path, |ydot(e_i) - ydot(u) -
// ydot(e_i - u)| for random u (largest of v2_splits): a correct adjoint deviates from the exact
// derivative by about that much, which for a long chain can exceed V1's 1e-6 (DESIGN §9).
template <class F, std::size_t N>
double tangent_rounding(F& f, const std::array<double, N>& x, std::size_t i, std::mt19937_64& g) {
    std::array<dual<double>, N> e{};
    for (std::size_t j = 0; j < N; ++j) e[j] = dual<double>(x[j], j == i ? 1.0 : 0.0);
    const double t = eval(f, e).d;
    double r = 0.0;
    for (int k = 0; k < 3; ++k) {
        std::array<dual<double>, N> a{}, b{};
        for (std::size_t j = 0; j < N; ++j) {
            const double u = 2.0 * u01(g) - 1.0;
            a[j] = dual<double>(x[j], u);
            b[j] = dual<double>(x[j], (j == i ? 1.0 : 0.0) - u);
        }
        r = std::max(r, std::fabs(t - (eval(f, a).d + eval(f, b).d)));
    }
    return r;
}

// D_i = max(|lo_i|, |hi_i|): the argument's magnitude; |f(x)|/D_i is the derivative scale V1 measures
// against, so a weakly coupled argument (|df/dx_i| large but |df/dx_i|·D_i << |f|) is judged on the
// change it causes in f, not on a relative accuracy no difference quotient can deliver (DESIGN §9).
inline double dom_mag(const range& d) { return std::max(std::fabs(d.lo), std::fabs(d.hi)); }

// V1 step (DESIGN §9): h_i = eps^(1/3) * max(|x_i|, D_i), D_i = max(|lo_i|, |hi_i|) of the declared
// domain — a floor of 1 was a 0.1 % step on arguments of magnitude 0.005 (truncation error 1e-6).
inline double fd_step(double x, const range& d) {
    const double cbrt_eps = std::cbrt(std::numeric_limits<double>::epsilon());
    return cbrt_eps * std::max(std::fabs(x), std::max(std::fabs(d.lo), std::fabs(d.hi)));
}

// V1: central finite difference on f<long double> (DESIGN §9): the reference carries the function's
// truncation error at step h but not double's rounding, which a difference quotient amplifies by 1/h.
template <std::size_t N, class F, class A>
void v1(const spec<N>& s, F f, A adj) {
    const auto pts = points(s, s.v1_points);
    std::mt19937_64 rg(seed_for(s.name) + 3);
    double max_rel = 0.0;
    for (std::size_t p = 0; p < pts.size(); ++p) {
        const auto& x = pts[p];
        const auto g = gradient(adj, x, 1.0);
        const double fx = std::fabs(eval(f, x));
        for (std::size_t i = 0; i < N; ++i) {
            const long double h = fd_step(x[i], s.domain[i]);
            auto xp = widen(x); xp[i] += h;
            auto xm = widen(x); xm[i] -= h;
            const double fd = double((eval(f, xp) - eval(f, xm)) / (xp[i] - xm[i]));   // realised step
            const double err = std::fabs(fd - g[i]);
            const double ref = std::max({1.0, std::fabs(fd), fx / dom_mag(s.domain[i])});   // unit-invariant floor
            const double r = tangent_rounding(f, x, i, rg);
            max_rel = std::max(max_rel, err / ref);
            INFO("V1 " << doctest::String(s.name) << " point " << p << " component " << i << " x=" << x[i]
                       << " fd=" << fd << " ad=" << g[i] << " tangent rounding r=" << r);
            CHECK(err <= std::max(tol::v1_rel * ref, tol::v2_cond * r));
        }
    }
    MESSAGE("V1 max rel err " << max_rel << " (" << doctest::String(s.name) << ", " << pts.size() << " points)");
}

// V2: dot-product test <ybar, ydot> == <xbar, xdot>, ydot from f<dual>, xbar from f_adj.
template <std::size_t N, class F, class A>
void v2(const spec<N>& s, F f, A adj) {
    const auto pts = points(s, s.v23_points);
    std::mt19937_64 g(seed_for(s.name) + 1);
    double max_abs = 0.0, max_c = 1.0;
    for (std::size_t p = 0; p < pts.size(); ++p) {
        const auto& x = pts[p];
        std::array<double, N> xdot{};
        for (std::size_t i = 0; i < N; ++i) xdot[i] = 2.0 * u01(g) - 1.0;
        const double ybar = 2.0 * u01(g) - 1.0;
        std::array<dual<double>, N> xd{};
        for (std::size_t i = 0; i < N; ++i) xd[i] = dual<double>(x[i], xdot[i]);
        const double ydot = eval(f, xd).d;
        double dsplit = 0.0;   // same values, same path: the splits differ from ydot by rounding only
        for (int k = 0; k < tol::v2_splits; ++k) {
            std::array<dual<double>, N> xu{}, xr{};
            for (std::size_t i = 0; i < N; ++i) {
                const double u = 2.0 * u01(g) - 1.0;
                xu[i] = dual<double>(x[i], u);
                xr[i] = dual<double>(x[i], xdot[i] - u);
            }
            dsplit = std::max(dsplit, std::fabs(ybar * ydot - ybar * (eval(f, xu).d + eval(f, xr).d)));
        }
        const auto xbar = gradient(adj, x, ybar);
        const double lhs = ybar * ydot;
        double rhs = 0.0;
        for (std::size_t i = 0; i < N; ++i) rhs += xbar[i] * xdot[i];
        const double scale = std::max({1.0, std::fabs(lhs), std::fabs(rhs)});
        const double err = std::fabs(lhs - rhs);
        const double d = dsplit / scale;   // the tangent's own rounding
        const double bound = std::max(tol::v2_abs, tol::v2_cond * d);
        max_abs = std::max(max_abs, err);
        max_c = std::max(max_c, bound / tol::v2_abs);
        INFO("V2 " << doctest::String(s.name) << " point " << p << " <ybar,ydot>=" << lhs << " <xbar,xdot>=" << rhs
                   << " tangent rounding d=" << d);
        CHECK(err <= bound * scale);
    }
    MESSAGE("V2 max abs err " << max_abs << " (" << doctest::String(s.name) << ", condition factor " << max_c << ")");
}

// V3: the §4 contract. Seed, call: y.a == 0, y.v == f(x), input values unchanged;
// reseed without zeroing input adjoints, call again: input adjoints doubled.
template <std::size_t N, class F, class A>
void v3(const spec<N>& s, F f, A adj) {
    const auto pts = points(s, s.v23_points);
    std::mt19937_64 g(seed_for(s.name) + 2);
    bool ok = true;
    for (std::size_t p = 0; p < pts.size(); ++p) {
        const auto& x = pts[p];
        const double mag = 0.5 + 0.5 * u01(g);
        const double ybar = (u01(g) < 0.5) ? -mag : mag;   // nonzero, |ybar| <= 1
        INFO("V3 " << doctest::String(s.name) << " point " << p << " ybar=" << ybar);

        std::array<ad<double>, N> xs{};
        for (std::size_t i = 0; i < N; ++i) xs[i] = ad<double>(x[i]);
        ad<double> y(std::numeric_limits<double>::quiet_NaN());
        y.a = ybar;
        call_adj(adj, xs, y);

        const bool consumed = (y.a == 0.0);
        CHECK(consumed);
        const double fx = eval(f, x);
        const bool value_ok = std::fabs(y.v - fx) <= tol::v3_value * std::max(1.0, std::fabs(y.v));
        INFO("y.v=" << y.v << " f(x)=" << fx);
        CHECK(value_ok);
        ok = ok && consumed && value_ok;
        std::array<double, N> g1{};
        for (std::size_t i = 0; i < N; ++i) {
            const bool input_unchanged = std::bit_cast<std::uint64_t>(xs[i].v) == std::bit_cast<std::uint64_t>(x[i]);
            INFO("input " << i);
            CHECK(input_unchanged);
            ok = ok && input_unchanged;
            g1[i] = xs[i].a;
        }

        y.a = ybar;   // reseed; input adjoints deliberately NOT zeroed
        call_adj(adj, xs, y);
        const bool consumed2 = (y.a == 0.0);
        CHECK(consumed2);
        ok = ok && consumed2;
        for (std::size_t i = 0; i < N; ++i) {
            const bool doubled = std::fabs(xs[i].a - 2.0 * g1[i]) <= tol::v3_double * std::max(1.0, std::fabs(g1[i]));
            INFO("input " << i << " xbar1=" << g1[i] << " xbar2=" << xs[i].a);
            CHECK(doubled);
            ok = ok && doubled;
        }
    }
    MESSAGE("V3 " << doctest::String(ok ? "ok" : "fail") << " (" << doctest::String(s.name) << ")");
}

// ---- State functions (DESIGN §4 in-out parameters, §9 `_io` drivers) --------------------------
// void f(S& s..., S x...): all N arguments are ad<double>& in the adjoint, in the same order;
// io[i] marks the in-out slots. Outputs are the post-states of the in-out slots.

template <std::size_t N>
struct io_spec {
    const char* name;
    bool io[N];                                           // in-out mask
    range domain[N];                                      // per-argument [lo, hi] for the pre-states / inputs
    std::vector<std::array<double, N>> v1_points{};
    std::vector<std::array<double, N>> v23_points{};
    std::size_t outputs() const { std::size_t m = 0; for (std::size_t i = 0; i < N; ++i) m += io[i]; return m; }
};

template <std::size_t N>
std::vector<std::array<double, N>> points(const io_spec<N>& s, const std::vector<std::array<double, N>>& extra) {
    spec<N> plain{s.name, {}, {}, {}};
    for (std::size_t i = 0; i < N; ++i) plain.domain[i] = s.domain[i];
    return points(plain, extra);
}

// Run the forward on a copy of the argument array; in-out slots come back holding the post-state.
template <class F, class S, std::size_t N>
std::array<S, N> eval_io(F& f, const std::array<S, N>& x) {
    std::array<S, N> a = x;
    std::apply([&](auto&... v) { f(v...); }, a);
    return a;
}

template <class F, std::size_t N>
double tangent_rounding_io(F& f, const std::array<double, N>& x, std::size_t i, std::size_t m, std::mt19937_64& g) {
    std::array<dual<double>, N> e{};
    for (std::size_t j = 0; j < N; ++j) e[j] = dual<double>(x[j], j == i ? 1.0 : 0.0);
    const double t = eval_io(f, e)[m].d;
    double r = 0.0;
    for (int k = 0; k < 3; ++k) {
        std::array<dual<double>, N> a{}, b{};
        for (std::size_t j = 0; j < N; ++j) {
            const double u = 2.0 * u01(g) - 1.0;
            a[j] = dual<double>(x[j], u);
            b[j] = dual<double>(x[j], (j == i ? 1.0 : 0.0) - u);
        }
        r = std::max(r, std::fabs(t - (eval_io(f, a)[m].d + eval_io(f, b)[m].d)));
    }
    return r;
}

// Seed the in-out slots with ybar (pure inputs 0), call once, return every slot's .a.
template <class A, std::size_t N>
std::array<double, N> gradient_io(A& adj, const io_spec<N>& s, const std::array<double, N>& x,
                                  const std::array<double, N>& ybar) {
    std::array<ad<double>, N> xs{};
    for (std::size_t i = 0; i < N; ++i) { xs[i] = ad<double>(x[i]); xs[i].a = s.io[i] ? ybar[i] : 0.0; }
    std::apply([&](auto&... a) { adj(a...); }, xs);
    std::array<double, N> g{};
    for (std::size_t i = 0; i < N; ++i) g[i] = xs[i].a;
    return g;
}

// V1 (io): for every in-out slot m and every argument i, ∂post_m/∂pre_i by central difference.
template <std::size_t N, class F, class A>
void v1_io(const io_spec<N>& s, F f, A adj) {
    const auto pts = points(s, s.v1_points);
    std::mt19937_64 rg(seed_for(s.name) + 3);
    double max_rel = 0.0;
    for (std::size_t p = 0; p < pts.size(); ++p) {
        const auto& x = pts[p];
        for (std::size_t m = 0; m < N; ++m) {
            if (!s.io[m]) continue;
            std::array<double, N> e{};
            e[m] = 1.0;
            const auto g = gradient_io(adj, s, x, e);
            const double fx = std::fabs(eval_io(f, x)[m]);
            for (std::size_t i = 0; i < N; ++i) {
                const long double h = fd_step(x[i], s.domain[i]);
                auto xp = widen(x); xp[i] += h;
                auto xm = widen(x); xm[i] -= h;
                const double fd = double((eval_io(f, xp)[m] - eval_io(f, xm)[m]) / (xp[i] - xm[i]));
                const double err = std::fabs(fd - g[i]);
                const double ref = std::max({1.0, std::fabs(fd), fx / dom_mag(s.domain[i])});   // unit-invariant floor
                const double r = tangent_rounding_io(f, x, i, m, rg);
                max_rel = std::max(max_rel, err / ref);
                INFO("V1 " << doctest::String(s.name) << " point " << p << " output " << m << " component " << i
                           << " x=" << x[i] << " fd=" << fd << " ad=" << g[i] << " tangent rounding r=" << r);
                CHECK(err <= std::max(tol::v1_rel * ref, tol::v2_cond * r));
            }
        }
    }
    MESSAGE("V1 max rel err " << max_rel << " (" << doctest::String(s.name) << ", " << pts.size() << " points, "
                              << s.outputs() << " outputs)");
}

// V2 (io): <ybar, ydot> over the in-out slots == <xbar, xdot> over all arguments.
template <std::size_t N, class F, class A>
void v2_io(const io_spec<N>& s, F f, A adj) {
    const auto pts = points(s, s.v23_points);
    std::mt19937_64 g(seed_for(s.name) + 1);
    double max_abs = 0.0, max_c = 1.0;
    for (std::size_t p = 0; p < pts.size(); ++p) {
        const auto& x = pts[p];
        std::array<double, N> xdot{}, ybar{};
        for (std::size_t i = 0; i < N; ++i) xdot[i] = 2.0 * u01(g) - 1.0;
        for (std::size_t i = 0; i < N; ++i) ybar[i] = s.io[i] ? 2.0 * u01(g) - 1.0 : 0.0;
        std::array<dual<double>, N> xd{};
        for (std::size_t i = 0; i < N; ++i) xd[i] = dual<double>(x[i], xdot[i]);
        const auto yd = eval_io(f, xd);
        const auto xbar = gradient_io(adj, s, x, ybar);
        double lhs = 0.0, rhs = 0.0;
        for (std::size_t i = 0; i < N; ++i) { if (s.io[i]) lhs += ybar[i] * yd[i].d; rhs += xbar[i] * xdot[i]; }
        double dsplit = 0.0;   // same values, same path: the splits differ from lhs by rounding only
        for (int k = 0; k < tol::v2_splits; ++k) {
            std::array<dual<double>, N> xu{}, xr{};
            for (std::size_t i = 0; i < N; ++i) {
                const double u = 2.0 * u01(g) - 1.0;
                xu[i] = dual<double>(x[i], u);
                xr[i] = dual<double>(x[i], xdot[i] - u);
            }
            const auto yu = eval_io(f, xu);
            const auto yr = eval_io(f, xr);
            double split = 0.0;
            for (std::size_t i = 0; i < N; ++i) if (s.io[i]) split += ybar[i] * (yu[i].d + yr[i].d);
            dsplit = std::max(dsplit, std::fabs(lhs - split));
        }
        const double scale = std::max({1.0, std::fabs(lhs), std::fabs(rhs)});
        const double err = std::fabs(lhs - rhs);
        const double d = dsplit / scale;   // the tangent's own rounding
        const double bound = std::max(tol::v2_abs, tol::v2_cond * d);
        max_abs = std::max(max_abs, err);
        max_c = std::max(max_c, bound / tol::v2_abs);
        INFO("V2 " << doctest::String(s.name) << " point " << p << " <ybar,ydot>=" << lhs << " <xbar,xdot>=" << rhs
                   << " tangent rounding d=" << d);
        CHECK(err <= bound * scale);
    }
    MESSAGE("V2 max abs err " << max_abs << " (" << doctest::String(s.name) << ", condition factor " << max_c << ")");
}

// V3 (io): seed, call: in-out .v == post-state from f<double>, pure-input .v unchanged; restore the
// in-out .v to the pre-state, reseed, call again (pure-input .a NOT zeroed): pure-input adjoints
// doubled, in-out adjoints equal to the first call (the seed slot is replaced, not accumulated).
template <std::size_t N, class F, class A>
void v3_io(const io_spec<N>& s, F f, A adj) {
    const auto pts = points(s, s.v23_points);
    std::mt19937_64 g(seed_for(s.name) + 2);
    bool ok = true;
    for (std::size_t p = 0; p < pts.size(); ++p) {
        const auto& x = pts[p];
        std::array<double, N> ybar{};
        for (std::size_t i = 0; i < N; ++i) {
            const double mag = 0.5 + 0.5 * u01(g);
            ybar[i] = s.io[i] ? ((u01(g) < 0.5) ? -mag : mag) : 0.0;
        }
        INFO("V3 " << doctest::String(s.name) << " point " << p);
        std::array<ad<double>, N> xs{};
        for (std::size_t i = 0; i < N; ++i) { xs[i] = ad<double>(x[i]); xs[i].a = ybar[i]; }
        std::apply([&](auto&... a) { adj(a...); }, xs);
        const auto post = eval_io(f, x);
        std::array<double, N> g1{};
        for (std::size_t i = 0; i < N; ++i) {
            INFO("slot " << i << " io=" << s.io[i] << " .v=" << xs[i].v << " expected=" << post[i]);
            bool slot_ok;
            if (s.io[i]) {
                slot_ok = std::fabs(xs[i].v - post[i]) <= tol::v3_value * std::max(1.0, std::fabs(xs[i].v));
            } else {
                slot_ok = std::bit_cast<std::uint64_t>(xs[i].v) == std::bit_cast<std::uint64_t>(x[i]);
            }
            CHECK(slot_ok);
            ok = ok && slot_ok;
            g1[i] = xs[i].a;
        }
        for (std::size_t i = 0; i < N; ++i) if (s.io[i]) { xs[i].v = x[i]; xs[i].a = ybar[i]; }   // restore + reseed
        std::apply([&](auto&... a) { adj(a...); }, xs);
        for (std::size_t i = 0; i < N; ++i) {
            const double expect = s.io[i] ? g1[i] : 2.0 * g1[i];
            const bool doubled = std::fabs(xs[i].a - expect) <= tol::v3_double * std::max(1.0, std::fabs(g1[i]));
            INFO("slot " << i << " io=" << s.io[i] << " xbar1=" << g1[i] << " xbar2=" << xs[i].a);
            CHECK(doubled);
            ok = ok && doubled;
        }
    }
    MESSAGE("V3 " << doctest::String(ok ? "ok" : "fail") << " (" << doctest::String(s.name) << ")");
}

}  // namespace aad::verify

// State function: three TEST_CASEs. NAME(s..., x...) runs on double and dual<double> with the
// in-out slots passed as lvalues; NAME##_adj receives all N ad<double>& in the same order.
#define AAD_VERIFY_ADJOINT_IO(NAME, SPEC)                                                         \
    TEST_CASE("V1 finite difference: " #NAME) {                                                  \
        ::aad::verify::v1_io(SPEC, [](auto&... x) { NAME(x...); }, [](auto&... a) { NAME##_adj(a...); }); \
    }                                                                                            \
    TEST_CASE("V2 dot-product: " #NAME) {                                                        \
        ::aad::verify::v2_io(SPEC, [](auto&... x) { NAME(x...); }, [](auto&... a) { NAME##_adj(a...); }); \
    }                                                                                            \
    TEST_CASE("V3 contract: " #NAME) {                                                           \
        ::aad::verify::v3_io(SPEC, [](auto&... x) { NAME(x...); }, [](auto&... a) { NAME##_adj(a...); }); \
    }

// One line per adjoint test: three TEST_CASEs. NAME is instantiated on double and dual<double>
// through the generic lambda; NAME##_adj receives N ad<double>& inputs then the ad<double>& output.
#define AAD_VERIFY_ADJOINT(NAME, SPEC)                                                            \
    TEST_CASE("V1 finite difference: " #NAME) {                                                  \
        ::aad::verify::v1(SPEC, [](auto... x) { return NAME(x...); }, [](auto&... a) { NAME##_adj(a...); }); \
    }                                                                                            \
    TEST_CASE("V2 dot-product: " #NAME) {                                                        \
        ::aad::verify::v2(SPEC, [](auto... x) { return NAME(x...); }, [](auto&... a) { NAME##_adj(a...); }); \
    }                                                                                            \
    TEST_CASE("V3 contract: " #NAME) {                                                           \
        ::aad::verify::v3(SPEC, [](auto... x) { return NAME(x...); }, [](auto&... a) { NAME##_adj(a...); }); \
    }

// The same tests without V1, for a project that does not run finite differences (L-Galaxies-AD bans them): two
// TEST_CASEs, V2 and V3, with the drivers, tolerances and points of the forms above. They also avoid instantiating
// NAME on `long double` (the V1 reference), which a kernel with a mixed-type literal such as `aad::pow(x, 2.0)`
// cannot compile.
#define AAD_VERIFY_ADJOINT_IO_NO_V1(NAME, SPEC)                                                   \
    TEST_CASE("V2 dot-product: " #NAME) {                                                        \
        ::aad::verify::v2_io(SPEC, [](auto&... x) { NAME(x...); }, [](auto&... a) { NAME##_adj(a...); }); \
    }                                                                                            \
    TEST_CASE("V3 contract: " #NAME) {                                                           \
        ::aad::verify::v3_io(SPEC, [](auto&... x) { NAME(x...); }, [](auto&... a) { NAME##_adj(a...); }); \
    }

#define AAD_VERIFY_ADJOINT_NO_V1(NAME, SPEC)                                                      \
    TEST_CASE("V2 dot-product: " #NAME) {                                                        \
        ::aad::verify::v2(SPEC, [](auto... x) { return NAME(x...); }, [](auto&... a) { NAME##_adj(a...); }); \
    }                                                                                            \
    TEST_CASE("V3 contract: " #NAME) {                                                           \
        ::aad::verify::v3(SPEC, [](auto... x) { return NAME(x...); }, [](auto&... a) { NAME##_adj(a...); }); \
    }
