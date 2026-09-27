// tests/adjoint/test_eos_press.cpp — V1/V2/V3 for eos_press (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

#include <vector>

// eos_press(rho, T, phase): phase (R7) selects the parameter row and the arms (BM3: 2, 3, 4; Vinet: 0, 1, 5;
// Keane: 6; electronic thermal term: 1 only), so each phase is its own case with a fixed phase in the wrappers.
// Id outside 0-6 gives NaN in f and f_adj; V1/V3 cannot compare NaN, so it is not a case.
// Domains: rho around and above the reference density mmol/V0 (eta ~ 1 .. 1.7), T > 0. Within a phase the
// function is smooth in (rho, T) except through debye3's arm switches at z = Theta/T (and z0 = Theta/T0) = 4,
// 35.35, 708.4. Fe hcp, Fe liquid, Fo, Wds, Rwd keep z, z0 < 4 over their domains (Rwd capped at rho 4.4 for that);
// Brg and PPv cross z0 = 4 inside the domain (the random points sit far more than 10h from it; debye3's switches
// are continuous to rounding). Hand-chosen V1 points: Fe hcp at low T puts z in debye3's exp-sum (T = 100, z ~ 6)
// and asymptotic (T = 15, z ~ 40) arms; Brg and PPv at both ends of rho put z0 either side of 4; the reference
// density eta = 1 for each phase. V2/V3 use the same points.
namespace {

struct phase_case {
    const char* name;
    int phase;
    aad::verify::range rho, T;
    std::vector<std::array<double, 2>> points;
};

const phase_case cases[] = {
    {"eos_press Fe hcp", 0, {8.5, 14.0}, {300.0, 6000.0}, {{8.43, 300.0}, {12.0, 100.0}, {12.0, 15.0}, {14.0, 6000.0}}},
    {"eos_press Fe liquid", 1, {7.0, 13.0}, {1900.0, 6000.0}, {{7.018, 1811.0}, {13.0, 6000.0}, {10.0, 2500.0}}},
    {"eos_press Fo", 2, {3.2, 4.2}, {300.0, 2500.0}, {{3.2217, 300.0}, {4.2, 300.0}, {4.2, 2500.0}}},
    {"eos_press Wds", 3, {3.4, 4.4}, {300.0, 2500.0}, {{3.4704, 300.0}, {4.4, 300.0}, {4.4, 2500.0}}},
    {"eos_press Rwd", 4, {3.5, 4.4}, {300.0, 2500.0}, {{3.5618, 300.0}, {4.4, 300.0}, {4.4, 2500.0}}},
    {"eos_press Brg", 5, {4.0, 6.0}, {300.0, 4000.0}, {{3.9827, 300.0}, {4.2, 300.0}, {6.0, 300.0}, {6.0, 4000.0}}},
    {"eos_press PPv", 6, {4.8, 6.5}, {300.0, 5000.0}, {{4.0593, 300.0}, {4.8, 300.0}, {6.5, 300.0}, {6.5, 5000.0}}},
};

auto forward_at(const phase_case& c) {
    return [ph = c.phase](auto rho, auto T) { return eos_press(rho, T, ph); };
}

auto adjoint_at(const phase_case& c) {
    return [ph = c.phase](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& out) {
        eos_press_adj(rho, T, ph, out);
    };
}

aad::verify::spec<2> make_spec(const phase_case& c) {
    return aad::verify::spec<2>{c.name, {c.rho, c.T}, c.points, c.points};
}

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
