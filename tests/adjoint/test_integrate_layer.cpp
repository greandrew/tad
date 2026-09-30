// tests/adjoint/test_integrate_layer.cpp — V1/V2/V3 for integrate_layer (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/adjoint/integrate_layer_adj.hpp"

#include <array>
#include <cmath>
#include <string>
#include <type_traits>
#include <vector>

// integrate_layer(m0, y0[3], h0, rho0, m_end, Mtot, P_stop, ode_tol, dir, layer, phase0, out[4], ctl[4]): m0, y0 = (r, P, T),
// h0, rho0, m_end and Mtot differentiated; P_stop, ode_tol, dir, layer and phase0 are R7 controls fixed per case in the
// wrappers; ctl is the non-differentiated output, not checked by V1-V3.
// Flattening (evolve_step precedent): driver arguments 0-7 are m0, r, P, T, h0, rho0, m_end, Mtot (pure inputs); 8-11 are
// the output slots out[0..3] = (m, r, P, T) at the end (in-out mask true, pre-state ignored by the function, domain [0, 1]
// arbitrary).
// Cases: realistic layers of MAGRATHEA planets (the golden inputs of tests/primal/test_integrate_layer*.cpp, some layers
// shortened to keep V1 affordable), each chosen for the paths it exercises at every random point (checked by "paths"):
// a core outside-in with no phase change; a core inside-out from the centre (~475 adaptive steps); a mantle outside-in
// from the surface through Fo | Wds | Rwd | Brg (three phase-boundary halvings and cut crossing steps, boundary lines with
// cT and cTT); a mantle inside-out through PPv | Brg whose first step is far too long (two retries of a non-finite step
// with a halved, non-differentiated step); a hydrosphere outside-in through Ice Ih | Dummy | VI | VII (vertical lines and
// the Dunaeva curve below 2.216 GPa); a hot core inside-out through the Fe melting line (layer 0 coefficients); Ice VI
// outside-in from 2.0-2.1 GPa into Ice VII across the Dunaeva curve (start phase 9).
// V1: the step-size control is not differentiated (forward doc), so the adjoint omits the steps' response to the state,
// of the order of ode_tol relative; ode_tol 1e-10 (1e-12 for the hydrosphere, as in MAGRATHEA's runs) keeps that far below
// V1's 1e-6. The phase boundaries are not kinks of the outputs: the crossing is cut on the boundary, so the switch position
// moves with the inputs (forward doc). Hand points: each case's golden input (V1 and V2/V3); V2/V3 also on the second
// attempt's final-step clip tie of the retry case (h0 / 2 == m_end - m0), and on three paths that exist only at the
// rounding level of the boundary function g (V2/V3 only: V1's step moves the start across the boundary):
// - crossing without a bracket (hydrosphere case): Ice Ih one ulp below P = 0.208566 GPa, one first step whose end lands
//   exactly on the line, so g1 == 0 and the switch stays at the end of the step;
// - Newton fraction clamped at 2 and at -1 (Ice VI case): Ice VI two T-ulps above the Dunaeva curve, one first step of
//   about one P-ulp; g's rounding (terms of ~4000 K) exceeds the analytic slope over the step (~1e-13 K), so gs / slope
//   exceeds the clamp. m0 = 0 keeps the step representable in m.
// Not reachable, so no hand point: the halving loop's failure (step below h_max / 10). The loop halves to (h_max/2, h_max]
// and goes lower only on a rejection by the control (status failure), three of them needed; its fixed steps are at most
// half of an adaptive step from the same phase that passed the same control, and the RKF45 error estimate scales as h^5,
// so the control never rejects them (no rejection observed on any case's inputs at ode_tol 1e-10 ... 1e-2). A non-finite
// fixed step does not halve (it restores, and the loop ends at the same h). The failure arm itself (outputs NaN, the
// seeds consumed, zero adjoints) is common to every failure flag and covered by "failure".
// "failure": a hydrosphere too hot for any ported phase fails after the first step: every output NaN, every input adjoint 0.
namespace {

using ad = aad::ad<double>;
using aad::verify::range;
using pt8 = std::array<double, 8>;   // m0, r, P, T, h0, rho0, m_end, Mtot

struct il_case {
    const char* name;
    int dir, layer, phase0;
    double P_stop, ode_tol;
    range dom[8];
    std::vector<pt8> v1;
    std::vector<pt8> v23;
    int end_phase;   // phase at the end of the layer at every random point
};

const std::vector<il_case> cases = {
    {"0 Fe hcp core outside-in", -1, 0, 0, 1e15, 1e-10,
     {{4.00e27, 4.06e27}, {3.26e8, 3.31e8}, {1.51e12, 1.55e12}, {445, 460}, {1.2e23, 1.6e23}, {11.8, 11.9},
      {4.74e27, 4.80e27}, {5.95e27, 6.0e27}},
     {{4.0312350000000001e+27, 328512700.08320326, 1528503236004.8301, 453.83399337307327, 1.3742999250651413e+23,
       11.854083614096316, 4.7777599999999999e+27, 5.9722e+27}},
     {{4.0312350000000001e+27, 328512700.08320326, 1528503236004.8301, 453.83399337307327, 1.3742999250651413e+23,
       11.854083614096316, 4.7777599999999999e+27, 5.9722e+27}},
     0},
    {"0 Fe hcp core inside-out from the centre", 1, 0, 0, 1e5, 1e-10,
     {{0.9e14, 1.1e14}, {11600, 11850}, {4.3e12, 4.45e12}, {600, 620}, {2.2e13, 2.8e13}, {14.6, 15.0}, {1.9e26, 2.1e26},
      {5.9e27, 6.0e27}},
     {{1e14, 11729.838251060526, 4376366458390.6777, 608.93215879066963, 25000000000000, 14.792286858998841, 2e26,
       5.9722e+27}},
     {{1e14, 11729.838251060526, 4376366458390.6777, 608.93215879066963, 25000000000000, 14.792286858998841, 2e26,
       5.9722e+27}},
     0},
    {"2 mantle outside-in Fo-Wds-Rwd-Brg", -1, 1, 2, 1e15, 1e-10,
     {{0, 1e20}, {6.25e8, 6.30e8}, {0.9e5, 1.1e5}, {295, 305}, {3.5e16, 4.3e16}, {3.2, 3.25}, {1.45e27, 1.55e27},
      {5.95e27, 6.0e27}},
     {{0, 627786569.47848773, 100000, 300, 38970676770223760, 3.2216970699172753, 1.5e27, 5.9722e+27}},
     {{0, 627786569.47848773, 100000, 300, 38970676770223760, 3.2216970699172753, 1.5e27, 5.9722e+27}},
     5},
    {"6 mantle inside-out PPv-Brg retried first step", 1, 1, 6, 1e5, 1e-10,
     {{1.12e27, 1.125e27}, {2.75e8, 2.76e8}, {1.59e12, 1.60e12}, {450, 465}, {2.9e27, 3.1e27}, {5.7, 5.8},
      {2.48e27, 2.52e27}, {5.6e27, 5.62e27}},
     {{1.1227736e+27, 275642000.75224197, 1597890242263.7283, 457.25394462927494, 3e27, 5.7601749411686614, 2.5e27,
       5.6138679999999999e+27}},
     {{1.1227736e+27, 275642000.75224197, 1597890242263.7283, 457.25394462927494, 3e27, 5.7601749411686614, 2.5e27,
       5.6138679999999999e+27},
      {1.1227736e+27, 275642000.75224197, 1597890242263.7283, 457.25394462927494, 2 * (2.5e27 - 1.1227736e+27),
       5.7601749411686614, 2.5e27, 5.6138679999999999e+27}},
     5},
    {"7 hydrosphere outside-in Ih-Dummy-VI-VII", -1, 2, 7, 1e15, 1e-12,
     {{0, 1e20}, {6.62e8, 6.68e8}, {0.9e5, 1.1e5}, {215, 221}, {4.4e16, 5.0e16}, {0.91, 0.93}, {4.2e26, 4.35e26},
      {6.18e27, 6.23e27}},
     {{0, 664919796.34522021, 100000, 218, 47201018668277272, 0.92102755436654993, 4.2815299020000038e+26, 6.2051158e+27}},
     {{0, 664919796.34522021, 100000, 218, 47201018668277272, 0.92102755436654993, 4.2815299020000038e+26, 6.2051158e+27},
      // crossing step ending exactly on P = 0.208566 GPa: g1 == 0, no bracket, the switch stays at the step's end
      {0, 640000000, 2085659999.9999998, 218, 31622776.601683792, 0.94036381875679476, 1e+20, 6.1999999999999999e+27}},
     10},
    {"9 Ice VI outside-in VI-VII", -1, 2, 9, 1e15, 1e-12,
     {{1.0e26, 1.01e26}, {6.49e8, 6.51e8}, {2.0e10, 2.1e10}, {275, 335}, {0.8e22, 1.2e22}, {1.42, 1.44}, {1.3e26, 1.31e26},
      {6.18e27, 6.22e27}},
     {{1.005e26, 6.5e8, 2.05e10, 305, 1e22, 1.43, 1.3e26, 6.2e27}},
     {{1.005e26, 6.5e8, 2.05e10, 305, 1e22, 1.43, 1.3e26, 6.2e27},
      // Newton step of the boundary solve clamped at s = 2 (unclamped 2.139)
      {0, 650000000, 21000004938.271198, 261.98135695382445, 10544691628.556911, 1.4306164688386855, 1e13,
       6.1999999999999999e+27},
      // Newton step clamped at s = -1 (unclamped -1.015)
      {0, 650000000, 21000004938.271198, 261.9813569538245, 27705660357.384827, 1.4306164688386855, 1e13,
       6.1999999999999999e+27}},
     10},
    {"0 Fe hot core inside-out hcp-liquid", 1, 0, 0, 1e5, 1e-10,
     {{0.99e27, 1.01e27}, {2.65e8, 2.69e8}, {2.28e12, 2.32e12}, {5150, 5250}, {0.9e25, 1.1e25}, {12.3, 12.7},
      {1.88e27, 1.92e27}, {5.95e27, 6.0e27}},
     {{1.0e27, 2.67e8, 2.3e12, 5200, 1e25, 12.5, 1.9e27, 5.9722e27}},
     {{1.0e27, 2.67e8, 2.3e12, 5200, 1e25, 12.5, 1.9e27, 5.9722e27}},
     1},
};

std::vector<std::array<double, 12>> widen_io(const std::vector<pt8>& p) {
    std::vector<std::array<double, 12>> q;
    for (const auto& a : p) {
        std::array<double, 12> w{};
        for (int i = 0; i < 8; ++i) w[i] = a[i];
        q.push_back(w);
    }
    return q;
}
aad::verify::io_spec<12> io_spec(const il_case& c, const std::string& name) {
    aad::verify::io_spec<12> s{name.c_str(), {}, {}, widen_io(c.v1), widen_io(c.v23)};
    for (int i = 0; i < 12; ++i) {
        s.io[i] = (i >= 8);
        s.domain[i] = (i < 8) ? c.dom[i] : range{0, 1};
    }
    return s;
}
auto forward_io(const il_case& c) {
    return [dir = c.dir, layer = c.layer, ph0 = c.phase0, Ps = c.P_stop, tol = c.ode_tol](
               auto& m0, auto& r, auto& P, auto& T, auto& h0, auto& rho0, auto& me, auto& M, auto& o0, auto& o1, auto& o2,
               auto& o3) {
        using S = std::remove_reference_t<decltype(m0)>;
        const S y0[3] = {r, P, T};
        S out[4]{};
        aad::scalar_t<S> ctl[4]{};
        integrate_layer(m0, y0, h0, rho0, me, M, S(Ps), S(tol), dir, layer, ph0, out, ctl);
        o0 = out[0];
        o1 = out[1];
        o2 = out[2];
        o3 = out[3];
    };
}
// Struct copies carry .v and .a both ways (test code only).
auto adjoint_io(const il_case& c) {
    return [dir = c.dir, layer = c.layer, ph0 = c.phase0, Ps = c.P_stop, tol = c.ode_tol](
               ad& m0, ad& r, ad& P, ad& T, ad& h0, ad& rho0, ad& me, ad& M, ad& o0, ad& o1, ad& o2, ad& o3) {
        ad y0[3] = {r, P, T};
        ad out[4] = {o0, o1, o2, o3};
        double ctl[4];
        integrate_layer_adj(m0, y0, h0, rho0, me, M, Ps, tol, dir, layer, ph0, out, ctl);
        r = y0[0];
        P = y0[1];
        T = y0[2];
        o0 = out[0];
        o1 = out[1];
        o2 = out[2];
        o3 = out[3];
    };
}
std::string case_name(const il_case& c) { return std::string("integrate_layer ") + c.name; }

}  // namespace

// Each case's random points reach the end of the layer in the phase it is meant to end in (so the phase boundaries it
// is meant to cross are crossed); the V1 statements above are relative to these paths.
TEST_CASE("paths: integrate_layer") {
    for (const auto& c : cases) {
        const auto pts = aad::verify::points(io_spec(c, case_name(c)), {});
        for (const auto& x : pts) {
            const double y0[3] = {x[1], x[2], x[3]};
            double out[4], ctl[4];
            integrate_layer(x[0], y0, x[4], x[5], x[6], x[7], c.P_stop, c.ode_tol, c.dir, c.layer, c.phase0, out, ctl);
            INFO(case_name(c) << " out = " << out[0] << " " << out[1] << " " << out[2] << " " << out[3]);
            CHECK(out[0] == x[6]);
            CHECK(magrathea_find_phase(c.layer, out[2], out[3]) == c.end_phase);
        }
    }
}
TEST_CASE("V1 finite difference: integrate_layer") {
    for (const auto& c : cases) ::aad::verify::v1_io(io_spec(c, case_name(c)), forward_io(c), adjoint_io(c));
}
TEST_CASE("V2 dot-product: integrate_layer") {
    for (const auto& c : cases) ::aad::verify::v2_io(io_spec(c, case_name(c)), forward_io(c), adjoint_io(c));
}
TEST_CASE("V3 contract: integrate_layer") {
    for (const auto& c : cases) ::aad::verify::v3_io(io_spec(c, case_name(c)), forward_io(c), adjoint_io(c));
}
// A failed integration: every output is the constant NaN, so the seeds are consumed and nothing is pushed.
TEST_CASE("failure: integrate_layer") {
    const double x[8] = {0, 664919796.34522021, 100000, 400, 47201018668277272, 0.92102755436654993, 4.28e+26, 6.2051158e+27};
    const double y0[3] = {x[1], x[2], x[3]};
    double out[4], ctl[4];
    integrate_layer(x[0], y0, x[4], x[5], x[6], x[7], 1e15, 1e-12, -1, 2, 7, out, ctl);
    ad m0(x[0]), ya[3] = {ad(x[1]), ad(x[2]), ad(x[3])}, h0(x[4]), rho0(x[5]), me(x[6]), M(x[7]);
    ad o[4];
    double ct[4];
    for (int j = 0; j < 4; ++j) o[j].a = 1.0;
    integrate_layer_adj(m0, ya, h0, rho0, me, M, 1e15, 1e-12, -1, 2, 7, o, ct);
    for (int j = 0; j < 4; ++j) {
        CHECK(std::isnan(out[j]));
        CHECK(std::isnan(o[j].v));
        CHECK(std::isnan(ct[j]));
        CHECK(o[j].a == 0.0);
    }
    CHECK(m0.a == 0.0);
    for (int j = 0; j < 3; ++j) CHECK(ya[j].a == 0.0);
    CHECK(h0.a == 0.0);
    CHECK(rho0.a == 0.0);
    CHECK(me.a == 0.0);
    CHECK(M.a == 0.0);
}
