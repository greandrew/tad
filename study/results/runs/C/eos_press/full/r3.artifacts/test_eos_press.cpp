// tests/adjoint/test_eos_press.cpp — V1/V2/V3 for eos_press (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

// eos_press(rho, T, phase): rho and T are differentiated; phase (0-6) is an R7 int, so each phase is its own
// spec with the phase fixed in the wrapper lambdas. The phase selects the source-level branches (cold curve
// BM3 / Vinet / Keane, electronic term for phase 1), so the seven specs cover every arm. Within a phase there
// is no source-level kink in (rho, T); the only switches are debye3's arms at Theta/T = 4, 35.35, 708.4 (and
// the same for Theta/T0), where D3 is continuous to ~1e-16 relative (GSL's approximations agree), far below
// V1's resolution; the exp-sum count changes are ~e^-708 (debye3's own test). Points: the reference state
// (rho = mmol/V0, i.e. eta = 1, and T = T0, so Eth = Eth0: cancellation in both P terms), a low T (Theta/T in
// debye3's asymptotic arm) and a high T (Chebyshev arm); random T in [200, 6000] cover the exp-sum arm.
// Domains are around each phase's reference density (rho > 0, T > 0: pow and log are defined).
// An id outside 0-6 gives NaN in both f and f_adj; V1/V3 cannot compare NaN, so it is not tested.
namespace {

struct phase_case {
    const char* name;
    int phase;
    double rho_lo, rho_hi, rho0, T_lo, T_hi, T0;
};

auto forward_at(const phase_case& c) {
    return [c](auto rho, auto T) { return eos_press(rho, T, c.phase); };
}

auto adjoint_at(const phase_case& c) {
    return [c](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& out) { eos_press_adj(rho, T, c.phase, out); };
}

aad::verify::spec<2> make_spec(const phase_case& c) {
    const double rho_mid = 0.5 * (c.rho_lo + c.rho_hi);
    return aad::verify::spec<2>{
        c.name,
        {{c.rho_lo, c.rho_hi}, {c.T_lo, c.T_hi}},
        {{c.rho0, c.T0}, {rho_mid, 20.0}, {c.rho_hi, 8000.0}, {c.rho0, 50.0}},   // V1 (no kinks)
        {{c.rho0, c.T0}, {rho_mid, 20.0}, {c.rho_hi, 8000.0}, {c.rho0, 50.0}},   // V2/V3
    };
}

const phase_case cases[] = {
    {"eos_press Fe hcp", 0, 8.0, 14.0, 8.43, 200.0, 6000.0, 300.0},
    {"eos_press Fe liquid", 1, 6.5, 12.0, 7.01835, 1000.0, 8000.0, 1811.0},
    {"eos_press Fo", 2, 3.0, 4.5, 3.22170, 200.0, 6000.0, 300.0},
    {"eos_press Wds", 3, 3.3, 4.8, 3.47044, 200.0, 6000.0, 300.0},
    {"eos_press Rwd", 4, 3.4, 5.0, 3.56181, 200.0, 6000.0, 300.0},
    {"eos_press Brg", 5, 3.8, 6.0, 3.98268, 200.0, 6000.0, 300.0},
    {"eos_press PPv", 6, 4.0, 6.5, 4.05930, 200.0, 6000.0, 300.0},
};

}  // namespace

TEST_CASE("V1 finite difference: eos_press") {
    for (const auto& c : cases) ::aad::verify::v1(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: eos_press") {
    for (const auto& c : cases) ::aad::verify::v2(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: eos_press") {
    for (const auto& c : cases) ::aad::verify::v3(make_spec(c), forward_at(c), adjoint_at(c));
}
