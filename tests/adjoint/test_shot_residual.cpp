// tests/adjoint/test_shot_residual.cpp — V1/V2/V3 for shot_residual (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/shot_residual.hpp"
#include "src/adjoint/shot_residual_adj.hpp"

#include <array>
#include <cmath>
#include <string>
#include <type_traits>
#include <vector>

// shot_residual(Rp, Pc, Tc, M, fc, fm, Tsurf, P0, ode_tol, F[3]): Rp, Pc, Tc, M, fc, fm differentiated; Tsurf, P0 and
// ode_tol are R7 constants fixed per spec in the wrappers.
// Flattening (integrate_layer precedent): driver arguments 0-5 are Rp, Pc, Tc, M, fc, fm (pure inputs); 6-8 are the
// output slots F[0..2] (in-out mask true, pre-state ignored by the function, domain [0, 1] arbitrary).
// Constants: P0 = 1e5 microbar (MAGRATHEA's P_surface), ode_tol = 1e-12 (MAGRATHEA's tightened runs), Tsurf = 100 K
// (Ice Ih at the surface). F is a normalised difference of the two branches' end states, so a central difference of
// it in M, fc or fm (derivatives of order 1, step 6e-6) resolves the integrations' noise in F directly: V1 needs that
// noise below ~1e-11. Two sources exceed it (measured at the converged centres below, |fd - ad| / max(1, |fd|) for M):
// the step control, which is not differentiated (integrate_layer; 3e-6 ... 6e-6 at ode_tol 1e-10, 2e-7 ... 6e-7 at
// 1e-11, <= 5.5e-8 at 1e-12 for M, fc and fm alike), and Ice VI/VII's density slope kink at 300 K, which the step control
// does not locate (eos_density, integrate_layer: up to 2e-3 at Tsurf = 218 K, where a deep hydrosphere warms through
// 300 K and reaches 471 K). At Tsurf = 100 K every hydrosphere here stays below 300 K (bottom at 127 K ... 215 K).
// Specs (three-layer planets: iron core, silicate mantle, water/ice; centres solved for (Rp, Pc, Tc) by Newton on this
// forward, |F| <= 1.2e-10). Each spec's domain keeps every random point on one execution path, read off the mass
// fractions (Mtot = M; the fitting mass Mfit = 0.2 M unless moved):
// - "three-layer": fc 0.30-0.31, water 0.06-0.08. Inside-out the core reaches Mfit; outside-in the water, the mantle
//   (bottom at 1 - fc < 0.8) and the core run.
// - "water world": fc + fm = 0.2 + d, -2e-5 <= d <= 8e-5 (|d| < 1e-4 - 10 h), water 0.8: the mantle-water boundary lies
//   at Mfit, which moves to 0.2002 M; inside-out the core, the mantle and then the water (from 0.2 + d) reach it;
//   outside-in the water reaches it (water 0.8 - d > 0.7998 + 1.2e-4), the mantle and the core are skipped.
// V1 hand points (three-layer spec; every predicate >= 10 h of that spec from its threshold):
// - "mantle" (fc 0.1, fm 0.45): inside-out the core, then the mantle reaches Mfit; outside-in the water and the mantle
//   reach it (1 - fc > 0.8), the core is skipped.
// - "fitting mass moved past the core-mantle boundary" (fc 0.2, fm 0.75): |Mc - Mfit| = 0 < 1e-4 M, the mantle heavier
//   than 5e-4 M: Mfit = 0.2002 M; the inside-out mantle runs 2e-4 M to it; outside-in the mantle reaches it.
// - "skipped mantle mass" (fc 0.2, fm 4e-4 < 5e-4, water 0.7996): the arm with MAGRATHEA's int accumulator (skipped =
//   0); the inside-out mantle reaches Mfit = 0.2002 M (fc + fm = 0.2004); outside-in the water stops at 0.7996 M, the
//   mantle reaches Mfit.
// V2/V3 only (kinks of the forward, DESIGN §9): planets on a face of the simplex, where a central difference in fc or
// fm straddles the skip of a layer (forward doc: the derivative is that of the skip branch) — a two-layer planet with
// fm = 1 - fc in floating point (water exactly 0: no water layer either way) and a planet with no mantle (fm = 0) —
// and far trial points where a branch stops short of the fitting mass: Pc / 5 (inside-out the pressure reaches P0 first:
// the extrapolation to Mfit) and Rp / 1.9 (outside-in the pressure reaches 1e15 microbar: the radius extrapolation),
// each on a three-layer and on a two-layer planet.
// Not reachable, so no hand point: the reset of the ball's density guess (rho_c < 0.01 g/cm^3 for iron), the arms
// "Mfit unchanged" under a moved fitting mass (they need both outer layers below 5e-4 M with a boundary at 0.2 M).
// "failure": exits of the forward (massless core, no central phase, no phase at the surface after the inside-out
// branch ran): every output NaN, the seeds consumed, every input adjoint 0.
namespace {

using ad = aad::ad<double>;
using aad::verify::range;
using pt6 = std::array<double, 6>;   // Rp, Pc, Tc, M, fc, fm

constexpr double kTsurf = 100;
constexpr double kP0 = 1e5;
constexpr double kTol = 1e-12;

const pt6 kThree = {664421793.07725513, 4402841720865.9922, 243.92422740189826, 1.0389999999999999, 0.307, 0.624};
const pt6 kMantle = {782915507.81067216, 2764818637531.752, 319.59585467774747, 1.0389999999999999, 0.1, 0.45};
const pt6 kCoreMantle = {655694243.99105048, 3434743652758.2241, 211.16748328628563, 0.94, 0.2, 0.75};
const pt6 kSkipped = {825031312.45951605, 2604985009794.7036, 290.66969780293078, 1, 0.2, 4e-4};
const pt6 kWater = {837452288.49121928, 2141197624966.2864, 282.52594718870392, 1, 0.1, 0.10005};

struct sr_spec {
    const char* name;
    range dom[6];
    std::vector<pt6> v1;
    std::vector<pt6> v23;
};

const std::vector<sr_spec> specs = {
    {"three-layer",
     {{6.635e8, 6.655e8}, {4.39e12, 4.42e12}, {241, 247}, {1.03, 1.05}, {0.30, 0.31}, {0.62, 0.63}},
     {kMantle, kCoreMantle, kSkipped},
     {kThree, kMantle, kCoreMantle, kSkipped,
      // two-layer planet on the face fm = 1 - fc (water exactly 0)
      {627777825.43873799, 4343730776337.5728, 610.03110387664265, 1, 0.325, 1.0 - 0.325},
      // no mantle (fm = 0): the water directly on the core
      {740063395.22645092, 4611841353100.0088, 760.97673399120652, 1.0389999999999999, 0.5, 0},
      // Pc / 5: inside-out the pressure reaches P0 short of the fitting mass (three-layer, two-layer)
      {664421793.07725513, 880568344173.19844, 243.92422740189826, 1.0389999999999999, 0.307, 0.624},
      {627777825.43873799, 868746155267.51465, 610.03110387664265, 1, 0.325, 1.0 - 0.325},
      // Rp / 1.9: outside-in the pressure reaches 1e15 microbar short of the fitting mass (three-layer, two-layer)
      {349695680.56697638, 4402841720865.9922, 243.92422740189826, 1.0389999999999999, 0.307, 0.624},
      {345277803.99130595, 4343730776337.5728, 610.03110387664265, 1, 0.325, 1.0 - 0.325}}},
    {"water world",
     {{8.367e8, 8.382e8}, {2.135e12, 2.148e12}, {280, 285}, {0.99, 1.01}, {0.09997, 0.10003}, {0.10001, 0.10005}},
     {},
     {kWater}},
};

std::vector<std::array<double, 9>> widen_io(const std::vector<pt6>& p) {
    std::vector<std::array<double, 9>> q;
    for (const auto& a : p) {
        std::array<double, 9> w{};
        for (int i = 0; i < 6; ++i) w[i] = a[i];
        q.push_back(w);
    }
    return q;
}
aad::verify::io_spec<9> io_spec(const sr_spec& c, const std::string& name) {
    aad::verify::io_spec<9> s{name.c_str(), {}, {}, widen_io(c.v1), widen_io(c.v23)};
    for (int i = 0; i < 9; ++i) {
        s.io[i] = (i >= 6);
        s.domain[i] = (i < 6) ? c.dom[i] : range{0, 1};
    }
    return s;
}
void forward_io(auto& Rp, auto& Pc, auto& Tc, auto& M, auto& fc, auto& fm, auto& F0, auto& F1, auto& F2) {
    using S = std::remove_reference_t<decltype(Rp)>;
    S F[3]{};
    shot_residual(Rp, Pc, Tc, M, fc, fm, S(kTsurf), S(kP0), S(kTol), F);
    F0 = F[0];
    F1 = F[1];
    F2 = F[2];
}
// Struct copies carry .v and .a both ways (test code only).
void adjoint_io(ad& Rp, ad& Pc, ad& Tc, ad& M, ad& fc, ad& fm, ad& F0, ad& F1, ad& F2) {
    ad F[3] = {F0, F1, F2};
    shot_residual_adj(Rp, Pc, Tc, M, fc, fm, kTsurf, kP0, kTol, F);
    F0 = F[0];
    F1 = F[1];
    F2 = F[2];
}
auto fwd = [](auto&... a) { forward_io(a...); };
auto adj_fn = [](auto&... a) { adjoint_io(a...); };
std::string spec_name(const sr_spec& c) { return std::string("shot_residual ") + c.name; }

}  // namespace

// Every random point is a shot whose two branches reach the fitting mass (no extrapolation, which gives |F1| ~ 1).
TEST_CASE("paths: shot_residual") {
    for (const auto& c : specs) {
        const auto pts = aad::verify::points(io_spec(c, spec_name(c)), {});
        for (const auto& x : pts) {
            double F[3];
            shot_residual(x[0], x[1], x[2], x[3], x[4], x[5], kTsurf, kP0, kTol, F);
            INFO(spec_name(c) << " F = " << F[0] << " " << F[1] << " " << F[2]);
            for (int i = 0; i < 3; ++i) CHECK(std::fabs(F[i]) < 0.1);
        }
    }
}
TEST_CASE("V1 finite difference: shot_residual") {
    for (const auto& c : specs) ::aad::verify::v1_io(io_spec(c, spec_name(c)), fwd, adj_fn);
}
TEST_CASE("V2 dot-product: shot_residual") {
    for (const auto& c : specs) ::aad::verify::v2_io(io_spec(c, spec_name(c)), fwd, adj_fn);
}
TEST_CASE("V3 contract: shot_residual") {
    for (const auto& c : specs) ::aad::verify::v3_io(io_spec(c, spec_name(c)), fwd, adj_fn);
}
// Exits of the forward: F stays NaN, so the seeds are consumed and nothing is pushed.
TEST_CASE("failure: shot_residual") {
    struct fail_pt { pt6 x; double Tsurf; };
    const fail_pt pts[] = {
        {{kThree[0], kThree[1], kThree[2], kThree[3], 0.0, kThree[5]}, kTsurf},   // massless core
        {{kThree[0], -kThree[1], kThree[2], kThree[3], kThree[4], kThree[5]}, kTsurf},   // no central phase (P <= 0)
        {kThree, 400},   // no ported water phase at the surface (liquid), after the inside-out branch ran
    };
    for (const auto& p : pts) {
        double F[3];
        shot_residual(p.x[0], p.x[1], p.x[2], p.x[3], p.x[4], p.x[5], p.Tsurf, kP0, 1e-10, F);
        ad a[6];
        for (int i = 0; i < 6; ++i) a[i] = ad(p.x[i]);
        ad Fa[3];
        for (int j = 0; j < 3; ++j) Fa[j].a = 1.0;
        shot_residual_adj(a[0], a[1], a[2], a[3], a[4], a[5], p.Tsurf, kP0, 1e-10, Fa);
        for (int j = 0; j < 3; ++j) {
            CHECK(std::isnan(F[j]));
            CHECK(std::isnan(Fa[j].v));
            CHECK(Fa[j].a == 0.0);
        }
        for (int i = 0; i < 6; ++i) CHECK(a[i].a == 0.0);
    }
}
