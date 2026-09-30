// tests/adjoint/test_shot_residual.cpp — V1/V2/V3 for shot_residual (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/shot_residual.hpp"
#include "src/adjoint/shot_residual_adj.hpp"

#include <array>
#include <cmath>
#include <type_traits>
#include <vector>

// shot_residual(Rp, Pc, Tc, M, fc, Tsurf, P0, ode_tol, F[3]). Differentiated: Rp (cm), Pc (microbar), Tc (K), M (Earth
// masses), fc. Tsurf, P0 and ode_tol are R7 and fixed per case in the wrapper lambdas. Flat `_io` argument list: 0 Rp,
// 1 Pc, 2 Tc, 3 M, 4 fc (pure inputs), 5-7 F (output slots, io mask true; written once, never read: pre-state ignored,
// domain [0, 1] arbitrary, adjoint 0 on exit). F is dimensionless; each input is expressed in the power of two nearest
// the middle of its domain (exact rescaling, test_integrate_layer.cpp precedent), so derivatives are O(1).
// Paths. Earth-like case (fc 0.30-0.35): the fitting mass 0.2 Mtot lies in the core, so the inside-out branch is the
// core alone (hcp) and the outside-in branch crosses the mantle (Fo -> Wds -> Rwd -> Brg -> PPv, each switch cut at the
// phase boundary by integrate_layer) and continues into the core (bc). fitting_method case (|fc - 0.2| < 8e-5): the
// fitting mass is moved to 0.2002 Mtot (bf), above the core-mantle boundary, so the inside-out branch continues into the
// mantle (bm) and the outside-in branch is the mantle alone. Between them the two cases take both arms of bf, bm and bc.
// Both have hcp centres (ph_c == 0: Pc >= 1e11, Tc <= 5500). Mars-like case (M 0.100-0.114, fc 0.23-0.27, Rp ~3.4e8,
// Pc 3.8e11-4.2e11, Tc 3800-4200): the centre is liquid Fe (ph_c == 1, the second row of the core-phase table used by
// gam); the melting curve (<= 2962 K at 42 GPa) and the Anderson bound (Pg >= (Tc - 3020)/110 <= 10.7 GPa) are >= 800 K /
// 27 GPa away at every random point. The path is otherwise the Earth-like one (bf, bm false; bc true, the outside-in
// branch entering the core at ~400 K in hcp).
// ode_tol = 1e-10 as in test_integrate_layer.cpp: the step control is not differentiated and the phase-boundary chord
// carries rounding growing as 1/ode_tol (integrate_layer.hpp), so the forward's own derivative (f<dual>) agrees with FD
// best near there (observed V1 8e-7 at 1e-10, 1.8e-6 at 1e-12 on Rp, with V2 at 1e-14 relative in both). The Mars-like
// case uses 1e-11 on the same grounds: at 1e-10 the FD of F0/F1 in M and fc differs from f<dual> by up to 1.1e-5 (V2
// 1.1e-14), erratically in ode_tol (1e-8 .. 1e-12: 4e-8, 9e-5, 1.1e-5, 3e-8, 2e-7 at one point) and not shrinking with
// the step, i.e. the executed step sequence changing between x +- h; f<dual> itself moves by <= 1e-6 over that range.
// V1 hand points: fc = 0.2 +- 1.2e-4, just outside the bf window (|fc - 0.2| = 1e-4) on both sides, 2e-5 (>= 16 h) from
// it; the random points of the second case lie inside it, >= 2e-5 from it; Mars (3.39e8, 4e11, 4000, 0.107, 0.25), liquid
// centre. V2/V3 hand points: fc = 0.2001 and 0.1999
// (on the bf flip), fc = 0.15 (bm without bf), Pc = 1e11 and 3e11 (the inside-out branch reaches P0 before the fitting
// mass: bxi, MAGRATHEA's extrapolation), Rp = 3e8 (the outside-in branch reaches P_max before it: bxo), Mars-like Tc =
// 2940 / 2930 at Pc = 4e11 (either side of the ph_c flip at 2936 K). The corrections
// read the grid point before the last one, which the step control placed (not differentiated, shot_residual.hpp), and
// the branch stops where the grid crosses P0 / P_max, so they are not V1 points. Not reached: rho_c < 0.01 (bg; the
// central density of iron at P >= 0 is ~8 g/cm^3 or more) and M1 = 0.9 Mc (cores below ~1e14 g); the failure exits give
// NaN outputs (no V1-V3 check).
namespace {

constexpr int NA = 8;
using pt = std::array<double, NA>;

struct scase {
    const char* name;
    double Tsurf;
    double P0;
    double ode_tol;
    aad::verify::range dom[5];   // cgs: Rp, Pc, Tc, M, fc
    std::vector<pt> v1;          // cgs, outputs 0
    std::vector<pt> v23;         // cgs, outputs 0
};

// A cgs point: (Rp, Pc, Tc, M, fc); output slots 0.
pt P5(double Rp, double Pc, double Tc, double M, double fc) { return pt{Rp, Pc, Tc, M, fc, 0, 0, 0}; }

double pow2_near(double lo, double hi) { return std::exp2(std::round(std::log2(0.5 * (std::fabs(lo) + std::fabs(hi))))); }

std::array<double, NA> units(const scase& c) {
    std::array<double, NA> U{};
    for (int i = 0; i < 5; ++i) U[i] = pow2_near(c.dom[i].lo, c.dom[i].hi);
    for (int i = 5; i < NA; ++i) U[i] = 1;
    return U;
}

std::vector<scase> make_cases() {
    std::vector<scase> cs;
    // Earth-like: bf false, bm false, bc true.
    cs.push_back(scase{"shot_residual earth-like core+mantle", 300, 1e6, 1e-10,
                       {{6.30e8, 6.45e8}, {3.5e12, 3.7e12}, {4500, 5500}, {0.95, 1.05}, {0.30, 0.35}},
                       {},
                       {P5(6.371e8, 1e11, 2000, 1, 0.325), P5(6.371e8, 3e11, 2000, 1, 0.325),
                        P5(3e8, 3.6e12, 5000, 1, 0.325), P5(6.371e8, 3.6e12, 5000, 1, 0.15)}});
    // fitting_method window: bf true, bm true, bc false (random points); hand points just outside the window.
    cs.push_back(scase{"shot_residual fitting-mass shift", 300, 1e6, 1e-10,
                       {{6.30e8, 6.45e8}, {3.5e12, 3.7e12}, {4500, 5500}, {0.95, 1.05}, {0.19992, 0.20008}},
                       {P5(6.371e8, 3.6e12, 5000, 1, 0.20012), P5(6.371e8, 3.6e12, 5000, 1, 0.19988)},
                       {P5(6.371e8, 3.6e12, 5000, 1, 0.2001), P5(6.371e8, 3.6e12, 5000, 1, 0.1999),
                        P5(6.371e8, 3.6e12, 5000, 1, 0.2)}});
    // Mars-like liquid-iron centre: ph_c == 1 (bf false, bm false, bc true); V2/V3 hand points on either side of the
    // melting curve at 40 GPa (12.8 * 40 + 2424 = 2936 K): 2940 K liquid, 2930 K hcp.
    cs.push_back(scase{"shot_residual mars-like liquid core", 300, 1e6, 1e-11,
                       {{3.35e8, 3.45e8}, {3.8e11, 4.2e11}, {3800, 4200}, {0.100, 0.114}, {0.23, 0.27}},
                       {P5(3.39e8, 4e11, 4000, 0.107, 0.25)},
                       {P5(3.39e8, 4e11, 2940, 0.107, 0.25), P5(3.39e8, 4e11, 2930, 0.107, 0.25)}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const scase& c) {
    const auto U = units(c);
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 5);
        sp.domain[i] = (i >= 5) ? aad::verify::range{0, 1} : aad::verify::range{c.dom[i].lo / U[i], c.dom[i].hi / U[i]};
    }
    auto scale = [&](pt p) { for (int i = 0; i < 5; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, copy F into the output slots.
auto forward_at(const scase& c) {
    return [c, U = units(c)](auto& Rp, auto& Pc, auto& Tc, auto& M, auto& fc, auto& F0, auto& F1, auto& F2) {
        using S = std::remove_reference_t<decltype(Rp)>;
        S F[3];
        const S fcs = S(U[4]) * fc;
        shot_residual(S(U[0]) * Rp, S(U[1]) * Pc, S(U[2]) * Tc, S(U[3]) * M, fcs, S(1) - fcs, S(c.Tsurf), S(c.P0),
                      S(c.ode_tol), F);   // f_m = 1 - f_c: the core-mantle planet (no water layer)
        F0 = F[0];
        F1 = F[1];
        F2 = F[2];
    };
}

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, input adjoints accumulate
// times U; F values and adjoints (0 on exit) copied back into the output slots.
auto adjoint_at(const scase& c) {
    return [c, U = units(c)](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> x[5];
        for (int i = 0; i < 5; ++i) x[i].v = U[i] * s[i]->v;
        aad::ad<double> F[3];
        for (int k = 0; k < 3; ++k) F[k].a = s[5 + k]->a;
        shot_residual_adj(x[0], x[1], x[2], x[3], x[4], c.Tsurf, c.P0, c.ode_tol, F);
        for (int i = 0; i < 5; ++i) s[i]->a += U[i] * x[i].a;
        for (int k = 0; k < 3; ++k) {
            s[5 + k]->v = F[k].v;
            s[5 + k]->a = F[k].a;
        }
    };
}

}  // namespace

TEST_CASE("V1 finite difference: shot_residual") {
    for (const auto& c : make_cases()) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: shot_residual") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: shot_residual") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
