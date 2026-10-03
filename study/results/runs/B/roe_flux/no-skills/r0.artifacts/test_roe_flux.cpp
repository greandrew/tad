// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <array>
#include <cmath>
#include <type_traits>
#include <vector>

// roe_flux(qL[3], qR[3], F[3]): qL, qR = (rho, u, p) pure inputs, F three pure output slots. Flattening
// (ring_fractions precedent): driver arguments 0-2 are qL, 3-5 qR, 6-8 the output slots F[0..2] (in-out mask true,
// pre-state ignored by the function, domain [0, 1] arbitrary).
// Kinks: s2 = |ut| at ut = 0 (a true kink: the contact wave has no entropy fix) and the Harten switches
// |l1| = delta, |l3| = delta (C1: value and first derivative agree, the second jumps). The abs inside the unfixed
// arms never reaches 0 (|l| >= delta > 0). Domains, one spec each:
//   wide        rho, p in [0.2, 2], u in [-1.5, 1.5] (the primal test's domain; mixes every regime)
//   subsonic    |u| <= 0.5 with c >= 0.37: both acoustic waves unfixed
//   sonic+      rho, p ~ 1, u in [0.95, 1.4]: l1 = u - c near 0, mostly the fixed arm of b1
//   sonic-      the mirror: l3 near 0, mostly the fixed arm of b3
//   supersonic  u in [2, 4]: every eigenvalue positive, no fix
// The coverage case below checks that b1 and b3 each take both arms, and that every V1 point sits >= 1e-3 from
// ut = 0 and from |l1| = delta, |l3| = delta (>> 10h; h <= 6.1e-6 * 4 on these domains).
// Hand points (rho, u, p | rho, u, p). V1: equal states (F = f(q), all alpha = 0); Sod with a drift u = 0.05 (off
// the ut = 0 kink); Lax's problem; a pure contact (only alpha2 != 0); equal and jumped states at u = 0.93 (b1 true,
// |l1| - delta = 0.017) and u = 0.96 (b1 false), u = 1.2 (l1 ~ 0 inside the fix), and their u -> -u mirrors (b3).
// V2/V3 (may sit on kinks): Sod exactly (ut = 0, abs takes sign(0) = +1), equal states at u = 0, at u = +-0.8 c
// (|l| = delta up to rounding) and at u = +-c (l1 or l3 = 0 up to rounding), plus the V1 hand points.
namespace {

using ad = aad::ad<double>;
using aad::verify::range;
using pt = std::array<double, 9>;

constexpr double c1 = 1.1832159566199232;   // sqrt(1.4): sound speed at rho = p = 1

pt P(double rl, double ul, double pl, double rr, double ur, double pr) { return {rl, ul, pl, rr, ur, pr, 0, 0, 0}; }

const std::vector<pt> v1_hand = {
    P(1, 0.3, 1, 1, 0.3, 1),
    P(1, 0.05, 1, 0.125, 0.05, 0.1),
    P(0.445, 0.698, 3.528, 0.5, 0, 0.571),
    P(1, 0.2, 1, 0.5, 0.2, 1),
    P(1, 0.93, 1, 1, 0.93, 1),
    P(1, 0.93, 1, 0.97, 0.95, 1.02),
    P(1, 0.96, 1, 1, 0.96, 1),
    P(1, 0.96, 1, 0.97, 0.98, 1.02),
    P(1, 1.2, 1, 1.05, 1.17, 1.03),
    P(1, -0.93, 1, 1, -0.93, 1),
    P(1.02, -0.95, 0.97, 1, -0.93, 1),
    P(1, -0.96, 1, 1, -0.96, 1),
    P(1.02, -0.98, 0.97, 1, -0.96, 1),
    P(1.05, -1.17, 1.03, 1, -1.2, 1),
};
std::vector<pt> v23_hand() {
    std::vector<pt> p = {
        P(1, 0, 1, 0.125, 0, 0.1),
        P(1, 0, 1, 1, 0, 1),
        P(1, 0.8 * c1, 1, 1, 0.8 * c1, 1),
        P(1, -0.8 * c1, 1, 1, -0.8 * c1, 1),
        P(1, c1, 1, 1, c1, 1),
        P(1, -c1, 1, 1, -c1, 1),
    };
    p.insert(p.end(), v1_hand.begin(), v1_hand.end());
    return p;
}

aad::verify::io_spec<9> make_spec(const char* name, range r, range u, range p) {
    return aad::verify::io_spec<9>{
        name,
        {false, false, false, false, false, false, true, true, true},
        {r, u, p, r, u, p, {0, 1}, {0, 1}, {0, 1}},
        v1_hand,
        v23_hand()};
}

const aad::verify::io_spec<9> specs[] = {
    make_spec("roe_flux wide", {0.2, 2.0}, {-1.5, 1.5}, {0.2, 2.0}),
    make_spec("roe_flux subsonic", {0.2, 2.0}, {-0.5, 0.5}, {0.2, 2.0}),
    make_spec("roe_flux sonic+", {0.9, 1.1}, {0.95, 1.4}, {0.9, 1.1}),
    make_spec("roe_flux sonic-", {0.9, 1.1}, {-1.4, -0.95}, {0.9, 1.1}),
    make_spec("roe_flux supersonic", {0.5, 1.5}, {2.0, 4.0}, {0.5, 1.5}),
};

// Forward on double / dual<double>: pack the flat slots into the array parameters, call, unpack.
auto roe_flux_flat = [](auto& rl, auto& ul, auto& pl, auto& rr, auto& ur, auto& pr, auto& f0, auto& f1, auto& f2) {
    using S = std::remove_reference_t<decltype(rl)>;
    const S qL[3] = {rl, ul, pl};
    const S qR[3] = {rr, ur, pr};
    S F[3] = {f0, f1, f2};
    roe_flux(qL, qR, F);
    f0 = F[0];
    f1 = F[1];
    f2 = F[2];
};
// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
auto roe_flux_adj_flat = [](ad& rl, ad& ul, ad& pl, ad& rr, ad& ur, ad& pr, ad& f0, ad& f1, ad& f2) {
    ad qL[3] = {rl, ul, pl};
    ad qR[3] = {rr, ur, pr};
    ad F[3] = {f0, f1, f2};
    roe_flux_adj(qL, qR, F);
    rl = qL[0];
    ul = qL[1];
    pl = qL[2];
    rr = qR[0];
    ur = qR[1];
    pr = qR[2];
    f0 = F[0];
    f1 = F[1];
    f2 = F[2];
};

// The forward's decision quantities on double: ut, |l1| - delta, |l3| - delta.
std::array<double, 3> kinks(const pt& x) {
    const double g = 1.4;
    const double EL = x[2] / (g - 1) + 0.5 * x[0] * x[1] * x[1], ER = x[5] / (g - 1) + 0.5 * x[3] * x[4] * x[4];
    const double HL = (EL + x[2]) / x[0], HR = (ER + x[5]) / x[3];
    const double wl = std::sqrt(x[0]), wr = std::sqrt(x[3]);
    const double u = (wl * x[1] + wr * x[4]) / (wl + wr), H = (wl * HL + wr * HR) / (wl + wr);
    const double c = std::sqrt((g - 1) * (H - 0.5 * u * u)), d = 0.2 * c;
    return {u, std::fabs(u - c) - d, std::fabs(u + c) - d};
}

}  // namespace

TEST_CASE("coverage: roe_flux branches and V1 kink distance") {
    int b1f = 0, b3f = 0, both = 0;
    for (const auto& s : specs) {
        for (const auto& x : aad::verify::points(s, s.v1_points)) {
            const auto k = kinks(x);
            CHECK(std::fabs(k[0]) >= 1e-3);
            CHECK(std::fabs(k[1]) >= 1e-3);
            CHECK(std::fabs(k[2]) >= 1e-3);
            b1f += k[1] < 0;
            b3f += k[2] < 0;
            both += k[1] >= 0 && k[2] >= 0;
        }
    }
    MESSAGE("V1 points: b1 fixed arm " << b1f << ", b3 fixed arm " << b3f << ", both unfixed " << both);
    CHECK(b1f >= 4);
    CHECK(b3f >= 4);
    CHECK(both >= 4);
}
TEST_CASE("V1 finite difference: roe_flux") {
    for (const auto& s : specs) ::aad::verify::v1_io(s, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V2 dot-product: roe_flux") {
    for (const auto& s : specs) ::aad::verify::v2_io(s, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V3 contract: roe_flux") {
    for (const auto& s : specs) ::aad::verify::v3_io(s, roe_flux_flat, roe_flux_adj_flat);
}
