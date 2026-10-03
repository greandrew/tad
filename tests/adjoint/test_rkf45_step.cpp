// tests/adjoint/test_rkf45_step.cpp — V1/V2/V3 for rkf45_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/adjoint/rkf45_step_adj.hpp"

#include <array>
#include <string>
#include <type_traits>
#include <vector>

// rkf45_step(t, h, y[3], k1[3], Mtot, rho_guess, dir, phase, y1[3], err[3], dydt_out[3]) -> rho: t, h, y = (r, P, T),
// k1, Mtot and rho_guess differentiated; dir and phase are R7 control integers fixed per case in the wrappers; err is the
// non-differentiated output (R7), not checked by V1-V3.
// Flattening (hydro_rhs / ring_fractions precedent): driver arguments 0-9 are t, h, r, P, T, k1r, k1P, k1T, Mtot,
// rho_guess (pure inputs); for the io driver 10-12 are the output slots y1[0..2], 13-15 dydt_out[0..2] and 16 the
// returned density (in-out mask true, pre-state ignored by the function, domain [0, 1] arbitrary).
// Scale: P and its rates exceed r's and T's by many orders of magnitude, so V2 and V3 also run once per output alone
// ("projection": the scalar driver on one output, the other seeds 0). V1 on the io driver is already per output.
// Cases: each phase / direction runs at toy scale (hydro_rhs test's x ~ 5e20 g, r ~ 2 cm, h ~ 0.1 g, so the step moves
// P by a few percent and the derivatives are O(1e-3)-O(1e12), which V1 and V2 resolve) and at planet scale (m ~ 1e27 g,
// r ~ 4e8 cm, h ~ 1e25 g). k1 is an independent input; its domain brackets hydro_rhs at the domain centre, so every
// stage state stays in the phase's EOS domain (P > 0, T of Ice VII > 300 K by >> 10h: eos_density's T0 kink). The
// rho_guess domain [-2, 0] is eos_density's default start; the Fe hcp outside-in cases use a supplied guess.
// Every stage is finite at the random points, so f2 ... f7 are all true there. Branch points:
// - "end-point failure": P small and h chosen with h |dP/dm| / P in [1.16, 1.34] and k1P = -|dP/dm| / 2, so y1's P is
//   ~ -0.17 P < 0 (eos_density returns NaN, f7 false: dydt_out is NaN and the returned guess is rho6) while every
//   stage state keeps P >= ~0.15 P; both predicates are >> 10h from flipping over the whole (narrow) domain. Only the
//   finite outputs y1[0..2] and the density are checked (scalar driver, V1 included). f2 ... f6 false make y1 NaN
//   (every later stage reads the NaN derivative), so those arms have no finite output to check.
// - V2/V3 only: Ice VII with T = 300 and k1T = 0 (stage 2 evaluates eos_density exactly at its T0 kink); Fe hcp
//   outside-in with rho_guess = 0.5 exactly (eos_density's supplied-guess threshold, stage 2).
namespace {

using ad = aad::ad<double>;
using aad::verify::range;
using pt10 = std::array<double, 10>;   // t, h, r, P, T, k1r, k1P, k1T, Mtot, rho_guess

struct step_case {
    const char* name;
    int phase, dir;
    range dom[10];
    std::vector<pt10> v1;
    std::vector<pt10> v23;
};

const step_case cases[] = {
    {"0 Fe hcp inside-out toy", 0, 1,
     {{2e20, 8e20}, {0.05, 0.2}, {1.8, 2.5}, {1.5e12, 3e12}, {2500, 4000}, {1e-3, 2.5e-3}, {-4e11, -1e11}, {-150, -30},
      {2e21, 3e21}, {-2, 0}},
     {{5e20, 0.1, 2, 2e12, 3000, 0.00162746, -1.65965e11, -74.3086, 2.5e21, -1}},
     {{5e20, 0.1, 2, 2e12, 3000, 0.00162746, -1.65965e11, -74.3086, 2.5e21, -1}}},
    {"0 Fe hcp outside-in guess toy", 0, -1,
     {{2e20, 8e20}, {0.03, 0.1}, {1.8, 2.5}, {1.5e12, 3e12}, {2500, 4000}, {-2.5e-3, -1e-3}, {2e11, 1.5e12}, {100, 500},
      {2e21, 3e21}, {11, 14}},
     {{5e20, 0.1, 2, 2e12, 3000, -0.00162746, 6.63859e11, 297.234, 2.5e21, 12}},
     {{5e20, 0.1, 2, 2e12, 3000, -0.00162746, 6.63859e11, 297.234, 2.5e21, 12},
      {5e20, 0.1, 2, 2e12, 3000, -0.00162746, 6.63859e11, 297.234, 2.5e21, 0.5}}},
    {"5 Brg inside-out toy", 5, 1,
     {{2e20, 8e20}, {0.05, 0.2}, {1.8, 2.5}, {6e11, 1.1e12}, {2000, 3500}, {2.5e-3, 5e-3}, {-4e11, -1e11}, {-150, -30},
      {2e21, 3e21}, {-2, 0}},
     {{5e20, 0.1, 2, 8e11, 2500, 0.00402966, -1.65965e11, -95.6613, 2.5e21, -1}},
     {{5e20, 0.1, 2, 8e11, 2500, 0.00402966, -1.65965e11, -95.6613, 2.5e21, -1}}},
    {"10 Ice VII hot outside-in toy", 10, -1,
     {{2e20, 8e20}, {0.01, 0.03}, {1.8, 2.5}, {1e11, 2.5e11}, {400, 700}, {-1.2e-2, -6e-3}, {2e11, 1.5e12}, {300, 1500},
      {2e21, 3e21}, {-2, 0}},
     {{5e20, 0.02, 2, 1.5e11, 500, -0.00983993, 6.63859e11, 826.587, 2.5e21, -1}},
     {{5e20, 0.02, 2, 1.5e11, 500, -0.00983993, 6.63859e11, 826.587, 2.5e21, -1},
      {5e20, 0.02, 2, 1.5e11, 300, -0.00983993, 6.63859e11, 0, 2.5e21, -1}}},
    {"0 Fe hcp inside-out planet", 0, 1,
     {{1e27, 2e27}, {5e24, 1.5e25}, {3e8, 4e8}, {1.5e12, 3e12}, {2500, 4000}, {4e-20, 7e-20}, {-8e-16, -3e-16},
      {-5e-25, -1.5e-25}, {4e27, 6e27}, {-2, 0}},
     {{1.5e27, 1e25, 3.5e8, 2e12, 4000, 5.35989e-20, -5.30866e-16, -3.25465e-25, 5e27, -1}},
     {{1.5e27, 1e25, 3.5e8, 2e12, 4000, 5.35989e-20, -5.30866e-16, -3.25465e-25, 5e27, -1}}},
    {"0 Fe hcp outside-in guess planet", 0, -1,
     {{1e27, 3e27}, {5e24, 1.5e25}, {3e8, 4e8}, {1.5e12, 3e12}, {2500, 4000}, {-7e-20, -4e-20}, {5e-16, 2e-15},
      {3e-25, 1.2e-24}, {5e27, 6e27}, {11, 14}},
     {{2e27, 1e25, 3.5e8, 2e12, 4000, -5.35989e-20, 1.06173e-15, 6.50929e-25, 5.5e27, 12}},
     {{2e27, 1e25, 3.5e8, 2e12, 4000, -5.35989e-20, 1.06173e-15, 6.50929e-25, 5.5e27, 12}}},
    {"5 Brg inside-out planet", 5, 1,
     {{2e27, 4e27}, {5e24, 1.5e25}, {4.5e8, 5.5e8}, {6e11, 1.1e12}, {2000, 3500}, {5e-20, 8e-20}, {-4e-16, -1.5e-16},
      {-2.5e-25, -0.5e-25}, {5e27, 6e27}, {-2, 0}},
     {{3e27, 1e25, 5e8, 8e11, 2500, 6.44745e-20, -2.54922e-16, -1.46936e-25, 5.5e27, -1}},
     {{3e27, 1e25, 5e8, 8e11, 2500, 6.44745e-20, -2.54922e-16, -1.46936e-25, 5.5e27, -1}}},
    {"10 Ice VII hot outside-in planet", 10, -1,
     {{5e26, 1.5e27}, {5e24, 1.5e25}, {6e8, 8e8}, {8e10, 2.5e11}, {400, 700}, {-1.2e-19, -6e-20}, {3e-17, 1.5e-16},
      {4e-26, 1.5e-25}, {3.5e27, 4.5e27}, {-2, 0}},
     {{1e27, 1e25, 7e8, 1e11, 500, -8.69204e-20, 6.63583e-17, 8.94074e-26, 4e27, -1}},
     {{1e27, 1e25, 7e8, 1e11, 500, -8.69204e-20, 6.63583e-17, 8.94074e-26, 4e27, -1}}},
};

// f7 false: the end-point call fails (y1's P < 0), every stage finite; the returned guess is rho6.
const step_case failure = {
    "0 Fe hcp inside-out end-point failure", 0, 1,
    {{1.48e27, 1.52e27}, {2.3e25, 2.4e25}, {3.48e8, 3.52e8}, {0.99e10, 1.01e10}, {950, 1050}, {7.5e-20, 8.3e-20},
     {-2.7e-16, -2.6e-16}, {-7e-25, -6.5e-25}, {4.9e27, 5.1e27}, {-2, 0}},
    {{1.5e27, 2.35464e25, 3.5e8, 1e10, 1000, 7.91571e-20, -2.65433e-16, -6.75516e-25, 5e27, -1}},
    {{1.5e27, 2.35464e25, 3.5e8, 1e10, 1000, 7.91571e-20, -2.65433e-16, -6.75516e-25, 5e27, -1}}};

// ---- all seven outputs: io driver, 17 flat arguments ----
std::vector<std::array<double, 17>> widen_io(const std::vector<pt10>& p) {
    std::vector<std::array<double, 17>> q;
    for (const auto& a : p) {
        std::array<double, 17> w{};
        for (int i = 0; i < 10; ++i) w[i] = a[i];
        q.push_back(w);
    }
    return q;
}
aad::verify::io_spec<17> io_spec(const step_case& c, const std::string& name) {
    aad::verify::io_spec<17> s{name.c_str(), {}, {}, widen_io(c.v1), widen_io(c.v23)};
    for (int i = 0; i < 17; ++i) {
        s.io[i] = (i >= 10);
        s.domain[i] = (i < 10) ? c.dom[i] : range{0, 1};
    }
    return s;
}
auto forward_io(int ph, int dir) {
    return [ph, dir](auto& t, auto& h, auto& r, auto& P, auto& T, auto& kr, auto& kP, auto& kT, auto& M, auto& g,
                     auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& rho) {
        using S = std::remove_reference_t<decltype(t)>;
        const S y[3] = {r, P, T};
        const S k1[3] = {kr, kP, kT};
        S y1[3]{};
        aad::scalar_t<S> err[3]{};
        S d[3]{};
        rho = rkf45_step(t, h, y, k1, M, g, dir, ph, y1, err, d);
        o0 = y1[0];
        o1 = y1[1];
        o2 = y1[2];
        d0 = d[0];
        d1 = d[1];
        d2 = d[2];
    };
}
// Struct copies carry .v and .a both ways (test code only).
auto adjoint_io(int ph, int dir) {
    return [ph, dir](ad& t, ad& h, ad& r, ad& P, ad& T, ad& kr, ad& kP, ad& kT, ad& M, ad& g, ad& o0, ad& o1, ad& o2,
                     ad& d0, ad& d1, ad& d2, ad& rho) {
        ad y[3] = {r, P, T};
        ad k1[3] = {kr, kP, kT};
        ad y1[3] = {o0, o1, o2};
        double err[3];
        ad d[3] = {d0, d1, d2};
        rkf45_step_adj(t, h, y, k1, M, g, dir, ph, y1, err, d, rho);
        r = y[0];
        P = y[1];
        T = y[2];
        kr = k1[0];
        kP = k1[1];
        kT = k1[2];
        o0 = y1[0];
        o1 = y1[1];
        o2 = y1[2];
        d0 = d[0];
        d1 = d[1];
        d2 = d[2];
    };
}

// ---- one output alone (k = 0-2: y1[k]; 3-5: dydt_out[k - 3]; 6: the density): scalar driver, other seeds 0 ----
aad::verify::spec<10> proj_spec(const step_case& c, const std::string& name) {
    aad::verify::spec<10> s{name.c_str(), {}, c.v1, c.v23};
    for (int i = 0; i < 10; ++i) s.domain[i] = c.dom[i];
    return s;
}
auto forward_proj(int ph, int dir, int k) {
    return [ph, dir, k](auto t, auto h, auto r, auto P, auto T, auto kr, auto kP, auto kT, auto M, auto g) {
        using S = decltype(t);
        const S y[3] = {r, P, T};
        const S k1[3] = {kr, kP, kT};
        S y1[3]{};
        aad::scalar_t<S> err[3]{};
        S d[3]{};
        const S rho = rkf45_step(t, h, y, k1, M, g, dir, ph, y1, err, d);
        return k < 3 ? y1[k] : (k < 6 ? d[k - 3] : rho);
    };
}
auto adjoint_proj(int ph, int dir, int k) {
    return [ph, dir, k](ad& t, ad& h, ad& r, ad& P, ad& T, ad& kr, ad& kP, ad& kT, ad& M, ad& g, ad& o) {
        ad y[3] = {r, P, T};
        ad k1[3] = {kr, kP, kT};
        ad y1[3]{};
        double err[3];
        ad d[3]{};
        ad rho;
        if (k < 3) y1[k].a = o.a; else if (k < 6) d[k - 3].a = o.a; else rho.a = o.a;
        rkf45_step_adj(t, h, y, k1, M, g, dir, ph, y1, err, d, rho);
        r = y[0];
        P = y[1];
        T = y[2];
        kr = k1[0];
        kP = k1[1];
        kT = k1[2];
        const ad& res = k < 3 ? y1[k] : (k < 6 ? d[k - 3] : rho);
        o.v = res.v;
        o.a = res.a;
    };
}

const char* const out_name[7] = {"y1_r", "y1_P", "y1_T", "dydt_r", "dydt_P", "dydt_T", "rho"};
constexpr int failure_outputs[4] = {0, 1, 2, 6};   // the finite outputs of the end-point failure case
std::string case_name(const step_case& c, const char* what) { return std::string("rkf45_step ") + c.name + " " + what; }

}  // namespace

TEST_CASE("V1 finite difference: rkf45_step") {
    for (const auto& c : cases)
        ::aad::verify::v1_io(io_spec(c, case_name(c, "all")), forward_io(c.phase, c.dir), adjoint_io(c.phase, c.dir));
    for (int k : failure_outputs)
        ::aad::verify::v1(proj_spec(failure, case_name(failure, out_name[k])), forward_proj(failure.phase, failure.dir, k),
                          adjoint_proj(failure.phase, failure.dir, k));
}
TEST_CASE("V2 dot-product: rkf45_step") {
    for (const auto& c : cases) {
        ::aad::verify::v2_io(io_spec(c, case_name(c, "all")), forward_io(c.phase, c.dir), adjoint_io(c.phase, c.dir));
        for (int k = 0; k < 7; ++k)
            ::aad::verify::v2(proj_spec(c, case_name(c, out_name[k])), forward_proj(c.phase, c.dir, k),
                              adjoint_proj(c.phase, c.dir, k));
    }
    for (int k : failure_outputs)
        ::aad::verify::v2(proj_spec(failure, case_name(failure, out_name[k])), forward_proj(failure.phase, failure.dir, k),
                          adjoint_proj(failure.phase, failure.dir, k));
}
TEST_CASE("V3 contract: rkf45_step") {
    for (const auto& c : cases) {
        ::aad::verify::v3_io(io_spec(c, case_name(c, "all")), forward_io(c.phase, c.dir), adjoint_io(c.phase, c.dir));
        for (int k = 0; k < 7; ++k)
            ::aad::verify::v3(proj_spec(c, case_name(c, out_name[k])), forward_proj(c.phase, c.dir, k),
                              adjoint_proj(c.phase, c.dir, k));
    }
    for (int k : failure_outputs)
        ::aad::verify::v3(proj_spec(failure, case_name(failure, out_name[k])), forward_proj(failure.phase, failure.dir, k),
                          adjoint_proj(failure.phase, failure.dir, k));
}
