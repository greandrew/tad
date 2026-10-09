// tests/test_partials.cpp — every partial of the op tables (math.hpp §2, the arithmetic tables of expr.hpp) against
// the exact derivative, over the representable range including the tails. The reference is the closed-form derivative
// evaluated in long double (64-bit significand, exponent range to 1e4932, so no reference overflows or underflows
// early) from the same double argument, written independently of the op table (sec²u = 1/cos²u for tan, not
// 1 + tan²u; sech²u = 4t/(1+t)², t = e^(−2|u|), for tanh). Each partial is reached on three paths: dual<double>
// (the V2 tangent), an ad<double>& leaf child and a node child (`+x`) of `adj(y) = f(...)`; binary functions on every
// operand shape: dual–dual (seeds (1,0) and (0,1)), dual–scalar, scalar–dual, leaf–leaf, node–node, leaf–scalar,
// scalar–leaf.
//
// Tolerance: |got − ref| ≤ tol · max(|ref|, DBL_MIN), with ε = 2^−53 (u, w are the arguments, as in partials.md) and
//   tol = 8ε (4 ulp)              every partial, except
//   tol = 16ε                     cbrt: v = cbrt u carries glibc's own error (up to 6ε measured), doubled by v²;
//   tol = (8 + u²)ε               erf: the exponent u·u is rounded, error ≤ u²·ε relative (backward stable);
//   tol = (8 + |(w−1)·ln u|)ε     pow ∂/∂u: the exponent w − 1 is rounded, same mechanism.
// The floor DBL_MIN makes the bound absolute (8ε·DBL_MIN ≈ 4 subnormal ulps) only where the exact derivative is
// itself subnormal or underflows to zero; a reference beyond DBL_MAX requires the infinity of the same sign. The
// reference's own error (long double functions, the final rounding to double) is below 0.6ε.
// No point is compared bitwise.
//
// Domains stop where a partial is known to lose the derivative through an intermediate overflow or underflow that is
// not fixed in the library (reported, not tested): atan |u| > 1.34e154 (u² overflows; the exact value is subnormal),
// log10 u > DBL_MAX/ln 10 (exact value subnormal), atan2 with |u| or |w| > 1.34e154 or both < 1.5e−154 (u² + w²
// overflows / underflows), pow with |w·ln u| > 700 (u^w or u^(w−1) leaves the range while the partial need not).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>

#include <cmath>
#include <limits>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

using T = double;
using L = long double;
using aad::ad;
using aad::adj;
using aad::dual;

namespace {

constexpr T eps = std::numeric_limits<T>::epsilon() / 2;   // 2^−53
constexpr T dbl_min = std::numeric_limits<T>::min();
constexpr T dbl_max = std::numeric_limits<T>::max();
constexpr T tol8 = 8 * eps;

// ---- points ---------------------------------------------------------------------------------------------------
std::vector<T> lin(T lo, T hi, int n) {
    std::vector<T> p;
    for (int i = 0; i <= n; ++i) p.push_back(lo + (hi - lo) * T(i) / T(n));
    return p;
}
std::vector<T> mag(T lo, T hi, int n) {   // n + 1 log-spaced magnitudes in [lo, hi]
    std::vector<T> p;
    const T a = std::log(lo), b = std::log(hi);
    for (int i = 0; i <= n; ++i) p.push_back(std::exp(a + (b - a) * T(i) / T(n)));
    return p;
}
std::vector<T> pm(const std::vector<T>& p) {   // both signs
    std::vector<T> q;
    for (T x : p) { q.push_back(x); q.push_back(-x); }
    return q;
}
std::vector<T> cat(std::vector<T> a, const std::vector<T>& b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

// ---- comparison -----------------------------------------------------------------------------------------------
// One tally per (partial, path): every point is checked, the first-worst offender is reported.
struct tally {
    std::string what;
    long points = 0, bad = 0;
    double excess = 0;   // worst |got − ref| / (tol · max(|ref|, DBL_MIN)); NaN or a wrong infinity counts as inf
    T x = 0, w = 0, got = 0;
    L ref = 0;

    void add(T got_, L ref_, T tol, T x_, T w_ = 0) {
        ++points;
        double e;
        if (std::fabs(ref_) > L(dbl_max))
            e = (std::isinf(got_) && std::signbit(got_) == std::signbit(ref_)) ? 0.0
                                                                                : std::numeric_limits<double>::infinity();
        else if (!std::isfinite(got_))
            e = std::numeric_limits<double>::infinity();
        else
            e = static_cast<double>(std::fabs(L(got_) - ref_) / (L(tol) * std::fmax(std::fabs(ref_), L(dbl_min))));
        if (!(e <= 1.0)) ++bad;
        if (!(e <= excess)) { excess = e; x = x_; w = w_; got = got_; ref = ref_; }
    }
    std::string report() const {
        std::ostringstream s;
        s.precision(17);
        s << what << ": " << bad << " of " << points << " points outside tolerance; worst excess " << excess
          << " at u = " << x << ", w = " << w << ": got " << got << ", exact " << static_cast<T>(ref);
        return s.str();
    }
};

#define AAD_CHECK_TALLY(t) CHECK_MESSAGE((t).bad == 0, (t).report())

// ---- drivers --------------------------------------------------------------------------------------------------
// F: generic callable f(x) (dual, ad<T>& leaf, node). R: exact derivative on long double. Tol: tolerance at x.
template <class F, class R, class Tol>
void unary_partial(const char* name, const std::vector<T>& xs, F f, R ref, Tol tol) {
    tally td{std::string(name) + " dual"}, tl{std::string(name) + " leaf"}, tn{std::string(name) + " node"};
    for (T x : xs) {
        const L r = ref(L(x));
        const T t = tol(x);
        dual<T> xd(x, T(1));
        td.add(f(xd).d, r, t, x);
        ad<T> xl(x), yl;
        yl.a = T(1);
        adj(yl) = f(xl);
        tl.add(xl.a, r, t, x);
        ad<T> xn(x), yn;
        yn.a = T(1);
        adj(yn) = f(+xn);
        tn.add(xn.a, r, t, x);
    }
    AAD_CHECK_TALLY(td);
    AAD_CHECK_TALLY(tl);
    AAD_CHECK_TALLY(tn);
}

// Both partials of f(a, b) on every operand shape. RL, RR: exact ∂/∂u, ∂/∂w; TolL, TolR: tolerances at (a, b).
// keep(a, b) selects the points (domain restrictions that depend on both arguments).
template <class F, class RL, class RR, class TolL, class TolR, class Keep>
void binary_partials(const char* name, const std::vector<T>& as, const std::vector<T>& bs, F f, RL refl, RR refr,
                     TolL toll, TolR tolr, Keep keep) {
    const std::string n(name);
    tally dd_l{n + " d/du dual-dual"}, dd_r{n + " d/dw dual-dual"}, ds{n + " d/du dual-scalar"},
        sd{n + " d/dw scalar-dual"}, ll_l{n + " d/du leaf-leaf"}, ll_r{n + " d/dw leaf-leaf"},
        nn_l{n + " d/du node-node"}, nn_r{n + " d/dw node-node"}, ls{n + " d/du leaf-scalar"},
        sl{n + " d/dw scalar-leaf"};
    for (T a : as)
        for (T b : bs) {
            if (!keep(a, b)) continue;
            const L rl = refl(L(a), L(b)), rr = refr(L(a), L(b));
            const T tl = toll(a, b), tr = tolr(a, b);
            {
                dual<T> x(a, T(1)), w(b, T(0));
                dd_l.add(f(x, w).d, rl, tl, a, b);
            }
            {
                dual<T> x(a, T(0)), w(b, T(1));
                dd_r.add(f(x, w).d, rr, tr, a, b);
            }
            {
                dual<T> x(a, T(1));
                T c = b;
                ds.add(f(x, c).d, rl, tl, a, b);
            }
            {
                dual<T> w(b, T(1));
                T c = a;
                sd.add(f(c, w).d, rr, tr, a, b);
            }
            {
                ad<T> x(a), w(b), y;
                y.a = T(1);
                adj(y) = f(x, w);
                ll_l.add(x.a, rl, tl, a, b);
                ll_r.add(w.a, rr, tr, a, b);
            }
            {
                ad<T> x(a), w(b), y;
                y.a = T(1);
                adj(y) = f(+x, +w);
                nn_l.add(x.a, rl, tl, a, b);
                nn_r.add(w.a, rr, tr, a, b);
            }
            {
                ad<T> x(a), y;
                T c = b;
                y.a = T(1);
                adj(y) = f(x, c);
                ls.add(x.a, rl, tl, a, b);
            }
            {
                ad<T> w(b), y;
                T c = a;
                y.a = T(1);
                adj(y) = f(c, w);
                sl.add(w.a, rr, tr, a, b);
            }
        }
    AAD_CHECK_TALLY(dd_l);
    AAD_CHECK_TALLY(dd_r);
    AAD_CHECK_TALLY(ds);
    AAD_CHECK_TALLY(sd);
    AAD_CHECK_TALLY(ll_l);
    AAD_CHECK_TALLY(ll_r);
    AAD_CHECK_TALLY(nn_l);
    AAD_CHECK_TALLY(nn_r);
    AAD_CHECK_TALLY(ls);
    AAD_CHECK_TALLY(sl);
}

const auto all_points = [](T, T) { return true; };
const auto tol_fixed = [](auto...) { return tol8; };

// Wide symmetric magnitude sets.
const std::vector<T> tiny_to_one = mag(1e-300, 1.0, 1000);

}  // namespace

// ---- unary ----------------------------------------------------------------------------------------------------
TEST_CASE("partial: sin, cos, tan") {
    const auto xs = cat(lin(-1e6, 1e6, 20000), pm(mag(1e-300, 1e6, 2000)));
    unary_partial("sin", xs, [](auto&& x) { return aad::sin(x); }, [](L x) { return std::cos(x); }, tol_fixed);
    unary_partial("cos", xs, [](auto&& x) { return aad::cos(x); }, [](L x) { return -std::sin(x); }, tol_fixed);
    // tan: the doubles next to the poles ±π/2, 3π/2 (partials ~1e31) and the wide sets.
    const auto ts = cat(xs, {1.5707963267948966, 1.5707963267948963, -1.5707963267948966, 4.7123889803846897});
    unary_partial("tan", ts, [](auto&& x) { return aad::tan(x); },
                  [](L x) { const L c = std::cos(x); return 1 / (c * c); }, tol_fixed);
}

TEST_CASE("partial: exp, expm1 (exp u down to the last subnormal, up to DBL_MAX)") {
    const auto xs = cat(lin(-745, 709.78, 20000), pm(tiny_to_one));
    unary_partial("exp", xs, [](auto&& x) { return aad::exp(x); }, [](L x) { return std::exp(x); }, tol_fixed);
    unary_partial("expm1", xs, [](auto&& x) { return aad::expm1(x); }, [](L x) { return std::exp(x); }, tol_fixed);
}

TEST_CASE("partial: log, log1p, log10") {
    unary_partial("log", mag(1e-307, 1e308, 4000), [](auto&& x) { return aad::log(x); }, [](L x) { return 1 / x; },
                  tol_fixed);
    std::vector<T> l1 = cat(lin(-0.999999, 1e6, 20000), pm(tiny_to_one));
    for (T e : mag(0x1p-52, 0.5, 400)) l1.push_back(T(-1) + e);   // next to the pole at −1
    l1 = cat(l1, mag(1.0, 1e300, 400));
    unary_partial("log1p", l1, [](auto&& x) { return aad::log1p(x); }, [](L x) { return 1 / (1 + x); }, tol_fixed);
    unary_partial("log10", mag(1e-300, 1e307, 4000), [](auto&& x) { return aad::log10(x); },
                  [](L x) { return 1 / (x * std::numbers::ln10_v<L>); }, tol_fixed);
}

TEST_CASE("partial: sqrt, cbrt (subnormal to DBL_MAX)") {
    const auto xs = mag(1e-320, 1e308, 4000);
    unary_partial("sqrt", xs, [](auto&& x) { return aad::sqrt(x); }, [](L x) { return 1 / (2 * std::sqrt(x)); },
                  tol_fixed);
    unary_partial("cbrt", pm(xs), [](auto&& x) { return aad::cbrt(x); },
                  [](L x) { const L c = std::cbrt(x); return 1 / (3 * c * c); }, [](T) { return 16 * eps; });
}

TEST_CASE("partial: abs (sign u, sign(±0) = +1)") {
    const auto xs = cat(pm(mag(1e-320, 1e308, 400)), {0.0, -0.0});
    unary_partial("abs", xs, [](auto&& x) { return aad::abs(x); }, [](L x) { return x >= 0 ? L(1) : L(-1); },
                  tol_fixed);
}

TEST_CASE("partial: tanh (sech²u through the subnormal tail)") {
    // |u| ≤ 750: past 373.5 the exact 4e^(−2|u|) is below half the smallest subnormal, so the partial must be 0.
    const auto xs = cat(lin(-750, 750, 30000), pm(mag(1e-300, 30, 2000)));
    unary_partial("tanh", xs, [](auto&& x) { return aad::tanh(x); },
                  [](L x) { const L t = std::exp(-2 * std::fabs(x)); return 4 * t / ((1 + t) * (1 + t)); },
                  tol_fixed);
}

TEST_CASE("partial: sinh, cosh") {
    const auto xs = cat(lin(-710.47, 710.47, 20000), pm(tiny_to_one));
    unary_partial("sinh", xs, [](auto&& x) { return aad::sinh(x); }, [](L x) { return std::cosh(x); }, tol_fixed);
    unary_partial("cosh", xs, [](auto&& x) { return aad::cosh(x); }, [](L x) { return std::sinh(x); }, tol_fixed);
}

TEST_CASE("partial: atan, erf") {
    unary_partial("atan", cat(pm(mag(1e-300, 1e154, 4000)), {0.0}), [](auto&& x) { return aad::atan(x); },
                  [](L x) { return 1 / (1 + x * x); }, tol_fixed);
    // erf: to |u| = 27.3, where the exact (2/√π)e^(−u²) is below the smallest subnormal.
    unary_partial("erf", cat(lin(-27.3, 27.3, 20000), pm(tiny_to_one)), [](auto&& x) { return aad::erf(x); },
                  [](L x) { return 2 / std::sqrt(std::numbers::pi_v<L>) * std::exp(-x * x); },
                  [](T x) { return (8 + x * x) * eps; });
}

TEST_CASE("partial: neg, pos") {
    const auto xs = pm(mag(1e-300, 1e300, 400));
    unary_partial("neg", xs, [](auto&& x) { return -x; }, [](L) { return L(-1); }, tol_fixed);
    unary_partial("pos", xs, [](auto&& x) { return +x; }, [](L) { return L(1); }, tol_fixed);
}

// ---- binary ---------------------------------------------------------------------------------------------------
TEST_CASE("partial: + - * /") {
    const auto xs = pm(mag(1e-150, 1e150, 60));
    binary_partials("add", xs, xs, [](auto&& a, auto&& b) { return a + b; }, [](L, L) { return L(1); },
                    [](L, L) { return L(1); }, tol_fixed, tol_fixed, all_points);
    binary_partials("sub", xs, xs, [](auto&& a, auto&& b) { return a - b; }, [](L, L) { return L(1); },
                    [](L, L) { return L(-1); }, tol_fixed, tol_fixed, all_points);
    binary_partials("mul", xs, xs, [](auto&& a, auto&& b) { return a * b; }, [](L, L b) { return b; },
                    [](L a, L) { return a; }, tol_fixed, tol_fixed, all_points);
    binary_partials("div", xs, xs, [](auto&& a, auto&& b) { return a / b; }, [](L, L b) { return 1 / b; },
                    [](L a, L b) { return -a / (b * b); }, tol_fixed, tol_fixed, all_points);
}

TEST_CASE("partial: pow (u > 0, both partials; u < 0 with integer w, d/du only)") {
    const auto dl = [](L a, L b) { return b * std::pow(a, b - 1); };
    const auto dr = [](L a, L b) { return std::pow(a, b) * std::log(a); };
    const auto tl = [](T a, T b) { return (8 + std::fabs((b - 1) * std::log(a))) * eps; };
    const auto in_range = [](T a, T b) {   // u^w, u^(w−1) and the partials well inside the normal range
        return std::fabs(b * std::log(a)) <= 700 && std::fabs((b - 1) * std::log(a)) <= 700;
    };
    const auto f = [](auto&& a, auto&& b) { return aad::pow(a, b); };
    binary_partials("pow", mag(1e-100, 1e100, 120), cat(lin(-3, 3, 60), lin(-50, 50, 40)), f, dl, dr, tl, tol_fixed,
                    in_range);
    binary_partials("pow near u = 1", lin(0.999, 1.001, 100), pm(mag(1e3, 1e5, 40)), f, dl, dr, tl, tol_fixed,
                    in_range);
    // Negative base, integer exponent: only the constant-exponent shapes (∂/∂w = u^w·log u is NaN for u < 0).
    tally d{"pow u<0 d/du dual-scalar"}, l{"pow u<0 d/du leaf-scalar"}, n{"pow u<0 d/du node-scalar"};
    for (T a : lin(-5, -0.1, 49))
        for (T b : lin(-6, 6, 12)) {
            const L r = dl(L(a), L(b));
            const T t = tl(-a, b);
            d.add(aad::pow(dual<T>(a, T(1)), b).d, r, t, a, b);
            ad<T> x(a), y;
            y.a = T(1);
            adj(y) = aad::pow(x, b);
            l.add(x.a, r, t, a, b);
            ad<T> xn(a), yn;
            yn.a = T(1);
            adj(yn) = aad::pow(+xn, b);
            n.add(xn.a, r, t, a, b);
        }
    AAD_CHECK_TALLY(d);
    AAD_CHECK_TALLY(l);
    AAD_CHECK_TALLY(n);
}

TEST_CASE("partial: atan2, hypot") {
    const auto xs = cat(pm(mag(1e-150, 1e150, 100)), {0.0});
    const auto not_both_zero = [](T a, T b) { return a != 0 || b != 0; };
    binary_partials("atan2", xs, xs, [](auto&& a, auto&& b) { return aad::atan2(a, b); },
                    [](L a, L b) { return b / (a * a + b * b); }, [](L a, L b) { return -a / (a * a + b * b); },
                    tol_fixed, tol_fixed, not_both_zero);
    const auto hs = cat(pm(mag(1e-300, 1e300, 100)), {0.0});
    binary_partials("hypot", hs, hs, [](auto&& a, auto&& b) { return aad::hypot(a, b); },
                    [](L a, L b) { return a / std::hypot(a, b); }, [](L a, L b) { return b / std::hypot(a, b); },
                    tol_fixed, tol_fixed, not_both_zero);
}

TEST_CASE("partial: min, max (ties choose the first argument)") {
    const auto xs = lin(-3, 3, 60);   // includes every tie a == b
    binary_partials("min", xs, xs, [](auto&& a, auto&& b) { return aad::min(a, b); },
                    [](L a, L b) { return a <= b ? L(1) : L(0); }, [](L a, L b) { return a <= b ? L(0) : L(1); },
                    tol_fixed, tol_fixed, all_points);
    binary_partials("max", xs, xs, [](auto&& a, auto&& b) { return aad::max(a, b); },
                    [](L a, L b) { return a >= b ? L(1) : L(0); }, [](L a, L b) { return a >= b ? L(0) : L(1); },
                    tol_fixed, tol_fixed, all_points);
}
