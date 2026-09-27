// tests/adjoint/test_eos_press.cpp — V1/V2/V3 for eos_press (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

// eos_press(rho, T, phase): rho, T differentiated; phase is R7 and fixed per spec, one spec per phase 0-6 (each phase
// takes one arm of the cold-curve chain: BM3 for 2-4, Vinet for 0, 1, 5, Keane for 6; the electronic Pth arm for 1).
// An id outside 0-6 gives NaN in f and f_adj; V1/V3 cannot compare NaN, so it is not tested.
// Domains: physical densities around each phase's reference density rho0 = mmol / V0 (all > 0, so eta, x > 0 for
// pow / log) and temperatures T >= 300 K (T >= T0 = 1811 K for Fe liquid).
// Source-level branches depend on phase only, so there is no kink in (rho, T). Inside debye3 the arm switch at argument 4
// (Chebyshev -> exp-sum) is crossed by Theta/T0 and Theta/T for Brg (rho ~ 4.55 at T0 = 300) and PPv (rho ~ 5.28);
// both arms approximate the same analytic D3 to ~1e-16, so the switch is below V1's resolution (as debye3's own
// exp-sum count changes are, test_debye3.cpp). Hand-chosen points nevertheless sit on each side of it, well beyond
// 10h (h_rho = 6.1e-6 * 6.5 = 4e-5 for Brg, 4.2e-5 for PPv). For phases 0-4, Theta/T <= 3.95 on the domain, so both
// debye3 calls stay on the Chebyshev arm. Hand-chosen points also include rho0 (eta = 1) and the domain corners.
namespace {

constexpr double mFe = 55.845;
constexpr double mSi = 28.0855;
constexpr double mMg = 24.305;
constexpr double mO = 15.999;
constexpr double rho0_fe_hcp = 8.43;
constexpr double rho0_fe_liq = mFe / 7.957;
constexpr double rho0_fo = (2 * mMg + mSi + 4 * mO) / 43.67;
constexpr double rho0_wds = (2 * mMg + mSi + 4 * mO) / 40.54;
constexpr double rho0_rwd = (2 * mMg + mSi + 4 * mO) / 39.5;
constexpr double rho0_brg = (mMg + mSi + 3 * mO) / 25.206;
constexpr double rho0_ppv = (mMg + mSi + 3 * mO) / 24.73;

const aad::verify::spec<2> spec_fe_hcp{
    "eos_press phase 0 Fe hcp (Vinet)",
    {{8.5, 14.0}, {300.0, 6000.0}},
    {{8.5, 300.0}, {14.0, 6000.0}, {11.0, 2500.0}, {rho0_fe_hcp, 300.0}},
    {{8.5, 300.0}, {14.0, 6000.0}, {rho0_fe_hcp, 300.0}},
};

const aad::verify::spec<2> spec_fe_liq{
    "eos_press phase 1 Fe liquid (Vinet, electronic)",
    {{7.0, 12.5}, {1811.0, 8000.0}},
    {{7.0, 1811.0}, {12.5, 8000.0}, {10.0, 4000.0}, {rho0_fe_liq, 1811.0}},
    {{7.0, 1811.0}, {12.5, 8000.0}, {rho0_fe_liq, 1811.0}},
};

const aad::verify::spec<2> spec_fo{
    "eos_press phase 2 Fo (BM3)",
    {{3.2, 4.2}, {300.0, 2500.0}},
    {{4.2, 300.0}, {3.2, 2500.0}, {3.7, 1500.0}, {rho0_fo, 300.0}},
    {{4.2, 300.0}, {3.2, 2500.0}, {rho0_fo, 300.0}},
};

const aad::verify::spec<2> spec_wds{
    "eos_press phase 3 Wds (BM3)",
    {{3.4, 4.4}, {300.0, 2500.0}},
    {{4.4, 300.0}, {3.4, 2500.0}, {3.9, 1500.0}, {rho0_wds, 300.0}},
    {{4.4, 300.0}, {3.4, 2500.0}, {rho0_wds, 300.0}},
};

const aad::verify::spec<2> spec_rwd{
    "eos_press phase 4 Rwd (BM3)",
    {{3.5, 4.4}, {300.0, 2500.0}},
    {{4.4, 300.0}, {3.5, 2500.0}, {4.0, 1500.0}, {rho0_rwd, 300.0}},
    {{4.4, 300.0}, {3.5, 2500.0}, {rho0_rwd, 300.0}},
};

const aad::verify::spec<2> spec_brg{
    "eos_press phase 5 Brg (Vinet)",
    {{4.0, 6.5}, {300.0, 5000.0}},
    {   // Theta/T0 and Theta/T: (4.2, 300) both ~3.6 Chebyshev; (5.5, 300) both ~5.05 exp-sum;
        // (5.5, 1000) Theta/T0 exp-sum, Theta/T ~1.5 Chebyshev; (6.5, 5000) Theta/T0 ~6.1 exp-sum
        {4.2, 300.0}, {5.5, 300.0}, {5.5, 1000.0}, {6.5, 5000.0}, {rho0_brg, 300.0}},
    {{4.2, 300.0}, {5.5, 300.0}, {5.5, 1000.0}, {6.5, 5000.0}, {rho0_brg, 300.0}},
};

const aad::verify::spec<2> spec_ppv{
    "eos_press phase 6 PPv (Keane)",
    {{4.8, 7.0}, {300.0, 5000.0}},
    {   // (5.0, 300) Theta/T0 ~3.7 Chebyshev; (6.0, 300) ~4.6 exp-sum; (7.0, 300) ~5.5 exp-sum; (6.0, 2000) mixed
        {5.0, 300.0}, {6.0, 300.0}, {7.0, 300.0}, {6.0, 2000.0}, {4.8, 5000.0}},
    {{5.0, 300.0}, {6.0, 300.0}, {7.0, 300.0}, {6.0, 2000.0}, {rho0_ppv, 300.0}},
};

template <int P>
auto forward() {
    return [](auto rho, auto T) { return eos_press(rho, T, P); };
}
template <int P>
auto adjoint() {
    return [](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& y) { eos_press_adj(rho, T, P, y); };
}

}  // namespace

TEST_CASE("V1 finite difference: eos_press") {
    ::aad::verify::v1(spec_fe_hcp, forward<0>(), adjoint<0>());
    ::aad::verify::v1(spec_fe_liq, forward<1>(), adjoint<1>());
    ::aad::verify::v1(spec_fo, forward<2>(), adjoint<2>());
    ::aad::verify::v1(spec_wds, forward<3>(), adjoint<3>());
    ::aad::verify::v1(spec_rwd, forward<4>(), adjoint<4>());
    ::aad::verify::v1(spec_brg, forward<5>(), adjoint<5>());
    ::aad::verify::v1(spec_ppv, forward<6>(), adjoint<6>());
}
TEST_CASE("V2 dot-product: eos_press") {
    ::aad::verify::v2(spec_fe_hcp, forward<0>(), adjoint<0>());
    ::aad::verify::v2(spec_fe_liq, forward<1>(), adjoint<1>());
    ::aad::verify::v2(spec_fo, forward<2>(), adjoint<2>());
    ::aad::verify::v2(spec_wds, forward<3>(), adjoint<3>());
    ::aad::verify::v2(spec_rwd, forward<4>(), adjoint<4>());
    ::aad::verify::v2(spec_brg, forward<5>(), adjoint<5>());
    ::aad::verify::v2(spec_ppv, forward<6>(), adjoint<6>());
}
TEST_CASE("V3 contract: eos_press") {
    ::aad::verify::v3(spec_fe_hcp, forward<0>(), adjoint<0>());
    ::aad::verify::v3(spec_fe_liq, forward<1>(), adjoint<1>());
    ::aad::verify::v3(spec_fo, forward<2>(), adjoint<2>());
    ::aad::verify::v3(spec_wds, forward<3>(), adjoint<3>());
    ::aad::verify::v3(spec_rwd, forward<4>(), adjoint<4>());
    ::aad::verify::v3(spec_brg, forward<5>(), adjoint<5>());
    ::aad::verify::v3(spec_ppv, forward<6>(), adjoint<6>());
}
