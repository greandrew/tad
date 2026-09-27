// tests/adjoint/test_eos_dP_fd.cpp — V1/V2/V3 for eos_dP_fd (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dP_fd.hpp"
#include "src/adjoint/eos_dP_fd_adj.hpp"

// eos_dP_fd(rho, T, P, phase, wrt): rho, T, P differentiated; phase and wrt are R7, fixed per spec: one spec per
// (phase 0-6, wrt 0/1). (rho, T) domains are those of test_eos_press (physical densities around each phase's rho0,
// T >= 300 K, T >= T0 = 1811 K for Fe liquid); P is a target pressure in GPa.
// Hand-chosen points, per spec, at one mid-domain state (r, t) with Pn = eos_press(r, t) and H the forward's step
// (1e-4 for wrt = 0, 1e-2 for wrt = 1):
// - abs kinks at f = 0 (partials.md): V2/V3 at the Newton residual P = Pn (fm1 < 0 < fp1, the eos_density case) and
//   exactly on each kink, P = eos_press at r -+ H, r -+ H/2 (wrt = 0) or t -+ H, t -+ H/2 (wrt = 1), where one of
//   fm1, fp1, fmh, fph is exactly 0; V1 on each side of the kink cluster, P = Pn -+ 0.5 GPa: the cluster's half-width
//   (|dP/dz| H <= 6e-3 GPa) plus the largest shift of f under a 10h V1 step in any component (P: 0.024 GPa,
//   rho: 60 * 8.5e-4 = 0.05 GPa, T: 0.02 * 0.48 = 0.01 GPa) stays below 0.5 GPa;
// - b2 (second pass) and b3 (keep r_opt): round ~ 6 eps |f| / H + dy, trunc ~ H^2 P''' / 6 plus the rounding of the
//   differences, so both predicates are decided partly by rounding noise and vary by phase. P = 1e4 (|f| ~ 1e4,
//   round >> trunc) forces b2 = 0 for wrt = 0; for wrt = 1, P = 0 is already b2 = 0. The points near Pn give b2 = 1
//   in every d/drho spec and in phases 0, 1, 2, 6 for d/dT, with b3 = 0 and 1 both occurring. The TEST_CASE "branch
//   coverage" asserts, per wrt (the b1 arm), that the hand-chosen points reach every adjoint control path:
//   b2 = 0; b2 = 1, b3 = 0; b2 = b3 = 1. These points also go in V2/V3.
// Conditioning: f is a difference quotient with step 1e-4 (rho) / 1e-2 (T), so rounding in each eos_press evaluation
// is amplified by the rule weights (sum |w_k| = 3/h); the P adjoint is a sum of +-f_bar terms of size ~1/h that
// cancel exactly except through h_opt.
namespace {

constexpr aad::verify::range P_dom{0.0, 400.0};

aad::verify::spec<3> make(const char* name, aad::verify::range rho, aad::verify::range T, int phase, int wrt,
                          double r, double t) {
    const double H = (wrt == 0) ? 1E-4 : 1E-2;
    const double Pn = eos_press(r, t, phase);
    auto kink = [&](double dz) { return (wrt == 0) ? eos_press(r + dz, t, phase) : eos_press(r, t + dz, phase); };
    std::vector<std::array<double, 3>> v1{{r, t, Pn - 0.5}, {r, t, Pn + 0.5}, {r, t, 0.0}};
    if (wrt == 0) v1.push_back({r, t, 1E4});
    std::vector<std::array<double, 3>> v23 = v1;
    v23.push_back({r, t, Pn});
    v23.push_back({r, t, kink(-H)});
    v23.push_back({r, t, kink(H)});
    v23.push_back({r, t, kink(-H / 2)});
    v23.push_back({r, t, kink(H / 2)});
    return aad::verify::spec<3>{name, {rho, T, P_dom}, std::move(v1), std::move(v23)};
}

const aad::verify::spec<3> spec_fe_hcp_r = make("eos_dP_fd phase 0 Fe hcp, d/drho", {8.5, 14.0}, {300.0, 6000.0}, 0, 0, 11.0, 3000.0);
const aad::verify::spec<3> spec_fe_hcp_t = make("eos_dP_fd phase 0 Fe hcp, d/dT", {8.5, 14.0}, {300.0, 6000.0}, 0, 1, 11.0, 3000.0);
const aad::verify::spec<3> spec_fe_liq_r = make("eos_dP_fd phase 1 Fe liquid, d/drho", {7.0, 12.5}, {1811.0, 8000.0}, 1, 0, 10.0, 4000.0);
const aad::verify::spec<3> spec_fe_liq_t = make("eos_dP_fd phase 1 Fe liquid, d/dT", {7.0, 12.5}, {1811.0, 8000.0}, 1, 1, 10.0, 4000.0);
const aad::verify::spec<3> spec_fo_r = make("eos_dP_fd phase 2 Fo, d/drho", {3.2, 4.2}, {300.0, 2500.0}, 2, 0, 3.7, 1400.0);
const aad::verify::spec<3> spec_fo_t = make("eos_dP_fd phase 2 Fo, d/dT", {3.2, 4.2}, {300.0, 2500.0}, 2, 1, 3.7, 1400.0);
const aad::verify::spec<3> spec_wds_r = make("eos_dP_fd phase 3 Wds, d/drho", {3.4, 4.4}, {300.0, 2500.0}, 3, 0, 3.9, 1400.0);
const aad::verify::spec<3> spec_wds_t = make("eos_dP_fd phase 3 Wds, d/dT", {3.4, 4.4}, {300.0, 2500.0}, 3, 1, 3.9, 1400.0);
const aad::verify::spec<3> spec_rwd_r = make("eos_dP_fd phase 4 Rwd, d/drho", {3.5, 4.4}, {300.0, 2500.0}, 4, 0, 3.95, 1400.0);
const aad::verify::spec<3> spec_rwd_t = make("eos_dP_fd phase 4 Rwd, d/dT", {3.5, 4.4}, {300.0, 2500.0}, 4, 1, 3.95, 1400.0);
const aad::verify::spec<3> spec_brg_r = make("eos_dP_fd phase 5 Brg, d/drho", {4.0, 6.5}, {300.0, 5000.0}, 5, 0, 5.2, 2500.0);
const aad::verify::spec<3> spec_brg_t = make("eos_dP_fd phase 5 Brg, d/dT", {4.0, 6.5}, {300.0, 5000.0}, 5, 1, 5.2, 2500.0);
const aad::verify::spec<3> spec_ppv_r = make("eos_dP_fd phase 6 PPv, d/drho", {4.8, 7.0}, {300.0, 5000.0}, 6, 0, 5.9, 2500.0);
const aad::verify::spec<3> spec_ppv_t = make("eos_dP_fd phase 6 PPv, d/dT", {4.8, 7.0}, {300.0, 5000.0}, 6, 1, 5.9, 2500.0);

// Branch coverage (reviewer finding): a replica of the forward's two predicates in double. `branches` returns b2
// (second pass), b3 (keep r_opt) and the result they select; the coverage test checks that result bitwise against
// eos_dP_fd<double>, so the replica is the forward's control flow and not a paraphrase of it.
struct branch_taken {
    bool b2, b3;
    double y;
};
branch_taken branches(const std::array<double, 3>& p, int phase, int wrt) {
    constexpr double eps = 2.2204460492503131e-16;
    const double rho = p[0], T = p[1], P = p[2];
    const double x = (wrt == 0) ? rho : T;
    const double h = (wrt == 0) ? 1E-4 : 1E-2;
    auto f = [&](double z) { return ((wrt == 0) ? eos_press(z, T, phase) : eos_press(rho, z, phase)) - P; };
    struct pass_out {
        double r, error, round, trunc;
    };
    auto pass = [&](double hh) {
        const double m1 = f(x - hh), p1 = f(x + hh), mh = f(x - hh / 2.0), ph = f(x + hh / 2.0);
        const double r3 = 0.5 * (p1 - m1);
        const double r5 = (4.0 / 3.0) * (ph - mh) - (1.0 / 3.0) * r3;
        const double e3 = (std::fabs(p1) + std::fabs(m1)) * eps;
        const double e5 = 2.0 * (std::fabs(ph) + std::fabs(mh)) * eps + e3;
        const double dy = std::max(std::fabs(r5 / hh), std::fabs(r3 / hh)) * (std::fabs(x) / hh) * eps;
        const double trunc = std::fabs((r5 - r3) / hh);
        const double round = std::fabs(e5 / hh) + dy;
        return pass_out{r5 / hh, round + trunc, round, trunc};
    };
    const pass_out first = pass(h);
    const bool b2 = first.round < first.trunc && (first.round > 0.0 && first.trunc > 0.0);
    if (!b2) return {false, false, first.r};
    const pass_out second = pass(h * std::pow(first.round / (2.0 * first.trunc), 1.0 / 3.0));
    const bool b3 = second.error < first.error && std::fabs(second.r - first.r) < 4.0 * first.error;
    return {true, b3, b3 ? second.r : first.r};
}

// taken[wrt][state]: hand-chosen points per adjoint control path, state 0: b2 = 0; 1: b2 = 1, b3 = 0; 2: b2 = b3 = 1.
void coverage(int (&taken)[2][3], const aad::verify::spec<3>& s, int phase, int wrt) {
    for (const auto& p : s.v23_points) {
        const branch_taken b = branches(p, phase, wrt);
        INFO(s.name << " P=" << p[2]);
        CHECK(b.y == eos_dP_fd(p[0], p[1], p[2], phase, wrt));
        ++taken[wrt][b.b2 ? (b.b3 ? 2 : 1) : 0];
    }
}

template <int Ph, int W>
auto forward() {
    return [](auto rho, auto T, auto P) { return eos_dP_fd(rho, T, P, Ph, W); };
}
template <int Ph, int W>
auto adjoint() {
    return [](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& P, aad::ad<double>& y) {
        eos_dP_fd_adj(rho, T, P, Ph, W, y);
    };
}

}  // namespace

#define AAD_EOS_DP_FD_ALL(V)                                                   \
    ::aad::verify::V(spec_fe_hcp_r, forward<0, 0>(), adjoint<0, 0>());         \
    ::aad::verify::V(spec_fe_hcp_t, forward<0, 1>(), adjoint<0, 1>());         \
    ::aad::verify::V(spec_fe_liq_r, forward<1, 0>(), adjoint<1, 0>());         \
    ::aad::verify::V(spec_fe_liq_t, forward<1, 1>(), adjoint<1, 1>());         \
    ::aad::verify::V(spec_fo_r, forward<2, 0>(), adjoint<2, 0>());             \
    ::aad::verify::V(spec_fo_t, forward<2, 1>(), adjoint<2, 1>());             \
    ::aad::verify::V(spec_wds_r, forward<3, 0>(), adjoint<3, 0>());            \
    ::aad::verify::V(spec_wds_t, forward<3, 1>(), adjoint<3, 1>());            \
    ::aad::verify::V(spec_rwd_r, forward<4, 0>(), adjoint<4, 0>());            \
    ::aad::verify::V(spec_rwd_t, forward<4, 1>(), adjoint<4, 1>());            \
    ::aad::verify::V(spec_brg_r, forward<5, 0>(), adjoint<5, 0>());            \
    ::aad::verify::V(spec_brg_t, forward<5, 1>(), adjoint<5, 1>());            \
    ::aad::verify::V(spec_ppv_r, forward<6, 0>(), adjoint<6, 0>());            \
    ::aad::verify::V(spec_ppv_t, forward<6, 1>(), adjoint<6, 1>())

TEST_CASE("V1 finite difference: eos_dP_fd") { AAD_EOS_DP_FD_ALL(v1); }
TEST_CASE("V2 dot-product: eos_dP_fd") { AAD_EOS_DP_FD_ALL(v2); }
TEST_CASE("V3 contract: eos_dP_fd") { AAD_EOS_DP_FD_ALL(v3); }
TEST_CASE("branch coverage: eos_dP_fd") {
    int taken[2][3] = {};
    coverage(taken, spec_fe_hcp_r, 0, 0);
    coverage(taken, spec_fe_hcp_t, 0, 1);
    coverage(taken, spec_fe_liq_r, 1, 0);
    coverage(taken, spec_fe_liq_t, 1, 1);
    coverage(taken, spec_fo_r, 2, 0);
    coverage(taken, spec_fo_t, 2, 1);
    coverage(taken, spec_wds_r, 3, 0);
    coverage(taken, spec_wds_t, 3, 1);
    coverage(taken, spec_rwd_r, 4, 0);
    coverage(taken, spec_rwd_t, 4, 1);
    coverage(taken, spec_brg_r, 5, 0);
    coverage(taken, spec_brg_t, 5, 1);
    coverage(taken, spec_ppv_r, 6, 0);
    coverage(taken, spec_ppv_t, 6, 1);
    for (int w = 0; w < 2; ++w) {
        MESSAGE("branch coverage wrt=" << w << ": b2=0 " << taken[w][0] << ", b2=1 b3=0 " << taken[w][1]
                                       << ", b2=1 b3=1 " << taken[w][2]);
        for (int k = 0; k < 3; ++k) {
            INFO("wrt=" << w << " state=" << k);
            CHECK(taken[w][k] > 0);
        }
    }
}
