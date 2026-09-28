// tests/adjoint/test_shot_residual.cpp — V1/V2/V3 for shot_residual (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/shot_residual.hpp"
#include "src/adjoint/shot_residual_adj.hpp"

#include <array>
#include <type_traits>
#include <vector>

// shot_residual(Rp, Pc, Tc, M, fc, Tsurf, P0, ode_tol, F[3]): Rp (cm), Pc (microbar), Tc (K), M (Earth masses) and fc
// differentiated; Tsurf = 300 K, the surface pressure P0 and ode_tol are R7, fixed per case in the wrapper lambdas.
// Three differentiated outputs, so the `_io` drivers run on a flat argument list: 0 Rp, 1 Pc, 2 Tc, 3 M, 4 fc (pure
// inputs), 5-7 F (output slots, io mask true; written once, never read: pre-state ignored, domain [0, 1] arbitrary,
// adjoint 0 on exit).
// Units: Rp, Pc, Tc in a power-of-two unit U (exact rescaling), so V1's relative criterion judges derivatives of order
// one; domains and points are declared in cgs and divided by U in make_spec.
// ode_tol is 1e-11, as in test_integrate_layer.cpp's crossing cases: the derivative is taken at the executed step
// sequence (integrate_layer's contract), so V1's difference quotient also sees the omitted response of the step
// control, which grows with ode_tol (at 1e-10 it reached 1.4e-6 relative, V1's resolution).
// Cases (Earth-mass planets, a 300 K surface adiabat): "core fit" (fc 0.30-0.35): the fitting mass
// 0.2 Mtot lies in the core, so the inside-out branch integrates the core only and the outside-in branch the mantle,
// then the core (the bco arm); "mantle fit" (fc 0.12-0.18): the inside-out branch integrates the core, then the mantle
// (the bml arm), the outside-in branch the mantle only; "core fit 1 GPa surface": the core-fit domain with P0 = 1e10
// microbar. The random points stay > 0.1 in fc from the fitting-mass shift (bfit, |fc - 0.2| < 1e-4) and from the
// kinks of min(Mfit, Mc ME) and min(Mtot - Mfit, Mm ME) near fc = 0.2; M1 = min(1e14, 0.9 Mc ME) is always 1e14; every
// random point reaches the fitting mass on both branches (no extrapolation). The outside-in mantle crosses the
// Ol -> Wds -> Rwd -> Brg -> PPv boundaries (integrate_layer's boundary refinement, differentiated, not a kink); at
// the random points the core stays in Fe hcp on both branches. The derivative is taken at the executed step sequence
// (integrate_layer's contract). The liquid-iron centre arm (ph_c = 1: its phase-table constants, the phase-1 EOS in
// eos_density / eos_dP, and the inside-out core integration starting in liquid iron): V1 and V2/V3 point Pc = 3.6e12,
// Tc = 8000 (core fit) and Pc = 3.3e12, Tc = 7600 (mantle fit, then the bml arm). Fe is liquid when T > 12.8 Pg + 2424
// and T > 13.7 Pg + 2328 (the second binds above 106.7 GPa), Pg >= (T - 3020)/110 and T <= 10000. At 360 GPa the
// melting line is 7260 K, 740 K below Tc; at Tc = 8000 it lies at 414 GPa, 54 GPa above Pc. The other liquid limits are
// at 45 GPa and 10000 K. At 330 GPa / 7600 K the distances are 751 K and 55 GPa. h_Tc = 6.1e-6 * 8000 = 0.05 K and
// h_Pc = 6.1e-6 * 3.9e12 = 2.4e7 (0.0024 GPa). So ph_c and ph_i0 (at P1, T1: the central ball is 1e14 g, and P1 and T1
// differ from Pc and Tc by far less than these distances) are the same at x +- h. V2/V3 also sit on the melting line
// at 360 GPa (Tc = 7260). The bfit arm: V1 point fc = 0.20005 (5e-5 from its threshold and 1.5e-4 from the min kinks at
// fc = 0.2002, h = 1.2e-6), where the shifted fitting mass lies 1.5e-4 Mtot above the core-mantle boundary.
// Extrapolation arms, V2/V3 only: they are taken when a branch stops at its pressure limit (P <= P0 inside-out,
// P >= P_max = 1e15 outside-in) before the fitting mass, and that stop is a grid point chosen by the step control,
// whose position the executed-step derivative does not follow (integrate_layer's P_stop exit, a loop-count kink for
// V1: measured dr/dRp -302 from the tangent against -0.008 between the step-count jumps of the forward); the
// extrapolations also use the non-differentiated grid point before the last (ctl). bxo: a small trial radius (core fit,
// mantle fit). bxi: a low central pressure, in the 1 GPa surface case: at P0 = 1 bar the inside-out step that
// overshoots P0 has a non-finite right-hand side and is retried, and integrate_layer_adj returns NaN adjoints for a
// retried step (the non-finite values remain in its reverse sweep, test_integrate_layer.cpp "Not covered"); at 1 GPa
// the branch stops before any retry.
// Not covered: the failure exits (no phase, a non-finite density or integration) set F to NaN, a constant; the reset
// of the adiabatic-step density guess (bg) needs a central density below 0.01 g/cm^3 or not finite, which exits
// earlier (not reachable with a finite rho_c of iron).
namespace {

constexpr int NA = 8;
using pt = std::array<double, NA>;

struct scase {
    const char* name;
    double P0;
    double tol;
    double U[NA];
    aad::verify::range dom[5];   // cgs domains of the five inputs
    std::vector<pt> v1;          // cgs, outputs 0
    std::vector<pt> v23;         // cgs, outputs 0
};

// A cgs point: (Rp, Pc, Tc, M, fc); output slots 0.
pt P5(double Rp, double Pc, double Tc, double M, double fc) { return pt{Rp, Pc, Tc, M, fc, 0, 0, 0}; }

std::vector<scase> make_cases() {
    std::vector<scase> cs;
    cs.push_back(scase{"shot_residual core fit", 1e5, 1e-11,
                       {0x1p29, 0x1p41, 0x1p12, 1, 1, 1, 1, 1},
                       {{6.2e8, 6.5e8}, {3.3e12, 3.9e12}, {3000.0, 4500.0}, {0.9, 1.1}, {0.30, 0.35}},
                       {P5(6.4e8, 3.6e12, 8000, 1, 0.325)},     // ph_c = 1 (liquid centre)
                       {P5(4.0e8, 3.6e12, 4000, 1, 0.325),      // bxo (mantle stops at P_max, no core arm)
                        P5(6.4e8, 3.6e12, 8000, 1, 0.325),      // ph_c = 1 (liquid centre)
                        P5(6.4e8, 3.6e12, 7260, 1, 0.325)}});   // on the melting line at 360 GPa
    cs.push_back(scase{"shot_residual mantle fit", 1e5, 1e-11,
                       {0x1p29, 0x1p41, 0x1p12, 1, 1, 1, 1, 1},
                       {{6.5e8, 6.8e8}, {3.0e12, 3.6e12}, {3000.0, 4500.0}, {0.9, 1.1}, {0.12, 0.18}},
                       {P5(6.6e8, 3.3e12, 4000, 1, 0.20005),    // bfit
                        P5(6.6e8, 3.3e12, 7600, 1, 0.15)},      // ph_c = 1, then the bml arm
                       {P5(4.5e8, 3.6e12, 4000, 1, 0.15),       // bxo
                        P5(6.6e8, 3.3e12, 7600, 1, 0.15)}});    // ph_c = 1, then the bml arm
    cs.push_back(scase{"shot_residual core fit 1 GPa surface", 1e10, 1e-11,
                       {0x1p29, 0x1p41, 0x1p12, 1, 1, 1, 1, 1},
                       {{6.2e8, 6.5e8}, {3.3e12, 3.9e12}, {3000.0, 4500.0}, {0.9, 1.1}, {0.30, 0.35}},
                       {},
                       {P5(6.4e8, 3.0e11, 2000, 1, 0.325), P5(6.4e8, 1.0e12, 2000, 1, 0.325)}});   // bxi
    return cs;
}

aad::verify::io_spec<NA> make_spec(const scase& c) {
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 5);
        sp.domain[i] = (i >= 5) ? aad::verify::range{0.0, 1.0} : aad::verify::range{c.dom[i].lo / c.U[i], c.dom[i].hi / c.U[i]};
    }
    auto scale = [&](pt p) { for (int i = 0; i < 5; ++i) p[i] /= c.U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

auto forward_at(const scase& c) {
    return [c](auto& Rp, auto& Pc, auto& Tc, auto& M, auto& fc, auto& F0, auto& F1, auto& F2) {
        using S = std::remove_reference_t<decltype(Rp)>;
        S F[3];
        shot_residual(S(c.U[0]) * Rp, S(c.U[1]) * Pc, S(c.U[2]) * Tc, S(c.U[3]) * M, S(c.U[4]) * fc, S(300.0), S(c.P0),
                      S(c.tol), F);
        F0 = S(1.0 / c.U[5]) * F[0];
        F1 = S(1.0 / c.U[6]) * F[1];
        F2 = S(1.0 / c.U[7]) * F[2];
    };
}

auto adjoint_at(const scase& c) {
    return [c](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> Rp(c.U[0] * s[0]->v), Pc(c.U[1] * s[1]->v), Tc(c.U[2] * s[2]->v), M(c.U[3] * s[3]->v),
            fc(c.U[4] * s[4]->v);
        aad::ad<double> F[3];
        for (int j = 0; j < 3; ++j) F[j].a = s[5 + j]->a / c.U[5 + j];
        shot_residual_adj(Rp, Pc, Tc, M, fc, 300.0, c.P0, c.tol, F);
        s[0]->a += c.U[0] * Rp.a;
        s[1]->a += c.U[1] * Pc.a;
        s[2]->a += c.U[2] * Tc.a;
        s[3]->a += c.U[3] * M.a;
        s[4]->a += c.U[4] * fc.a;
        for (int j = 0; j < 3; ++j) {
            s[5 + j]->v = F[j].v / c.U[5 + j];
            s[5 + j]->a = F[j].a;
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
