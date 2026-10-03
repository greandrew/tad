// tests/adjoint/test_hydro_rhs.cpp — V1/V2/V3 for hydro_rhs (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"

#include <string>
#include <type_traits>
#include <vector>

// hydro_rhs(x, y[3], Mtot, rho_guess, dir, phase, dydx[3]) -> rho: x, y = (r, P, T), Mtot and rho_guess differentiated;
// dir and phase are R7 control integers, fixed per case in the wrapper lambdas (dir = +1 and -1 for every case). The
// dir test is decided by the case, so it is not a kink.
// Flattening (ring_fractions precedent): driver arguments 0-5 are x, r, P, T, Mtot, rho_guess (pure inputs); for the
// io driver 6-8 are the output slots dydx[0..2] and 9 the returned density (in-out mask true, pre-state ignored by the
// function, domain [0, 1] arbitrary). The wrappers pack them into the array parameters and unpack afterwards.
// Scale: dydx[1] = G x / (4 pi r^4) exceeds dydx[2] (eos_dTdm, the same x / r^4 times dT/dP) by ~1e9 at any (x, r), and
// dydx[0] = 1 / (4 pi r^2 rho) is ~1e-3. So V2 and V3 also run once per output alone ("projection": the scalar driver
// on dydx[k] or on the density, the other output seeds 0), so each output is compared at its own scale. V1 on the io
// driver is already per output (seed e_m, reference |f_m|).
// Domains: x in [1e20, 1e21] g and r in [1.5, 3] cm (eos_dTdm test's scale: |dT/dm| 1-1e3, r >= 1 off its centre arm),
// Mtot in [2e21, 3e21] (so Mtot - x in [1e21, 2.9e21] > 0 for dir = -1; unused for dir = +1). (P, T, rho_guess) domains
// and hand rows are test_eos_density.cpp's default-start cases for every phase, plus its Fe hcp supplied-guess case and
// its Fe liquid below-P0 case (density = rho_guess, so d rho / d rho_guess = 1 reaches the outputs). Ice VI / VII have
// cold (T <= 299) and hot (T >= 301) cases, >> 10h from eos_density's T0 = 300 K kink; V2/V3 rows sit at T = 300.
// Hand points per (P, T, g) row at (x, r, Mtot) = (5e20, 2, 2.5e21); with the first row also eos_dTdm's r < 1 centre
// switch at r = 0.5 (V1, h_r = 1.8e-5 so >> 10h below 1) and r = 1 exactly (V2/V3 only), and a realistic
// planet-interior point (x = 2e27, r = 4e8, Mtot = 6e27) in both lists.
namespace {

using ad = aad::ad<double>;
using row = std::array<double, 3>;   // (P, T, rho_guess)
using aad::verify::range;

struct rhs_case {
    const char* name;
    int phase;
    range P, T, g;
    std::vector<row> v1;
    std::vector<row> v23;
};

const rhs_case cases[] = {
    {"0 Fe hcp default", 0, {1e11, 9e12}, {300.0, 4000.0}, {-2.0, 0.0},
     {{220832467200.09, 300, -1}, {1428344431400.1858, 3200, -1}, {8801402886124.5508, 300, -1}},
     {{220832467200.09, 300, -1}, {9023902672132.1074, 3200, -1}}},
    {"0 Fe hcp guess", 0, {1e12, 4e12}, {300.0, 3000.0}, {10.0, 16.0},
     {{4376356676588.9673, 608.93177680783731, 14.792279053146308}},
     {{7432689596213.7568, 707.08043067030599, 16.882851357230034}, {3674195093966.0728, 578.36429024947427, 14.222123689493703}}},
    {"1 Fe liquid default", 1, {1.5e11, 4.5e12}, {1000.0, 4000.0}, {-2.0, 0.0},
     {{494643004531.47052, 1500, -1}, {2042751083326.1245, 3200, -1}},
     {{107564063589.86874, 3200, -1}, {4529751353201.0645, 1500, -1}}},
    {"1 Fe liquid below P0", 1, {1e3, 9e5}, {1000.0, 4000.0}, {0.6, 20.0},
     {{5e5, 1811, 7.0}, {5e5, 2000, -1}},
     {{0, 1811, 0.5}, {9.99e5, 1811, 0.4999}, {1e6, 1811, -1}}},
    {"2 Fo default", 2, {1e9, 1.3e11}, {300.0, 2000.0}, {-2.0, 0.0},
     {{1.2e10, 650, -1}, {1.18e11, 3200, -1}},
     {{0, 300, -1}, {100000, 300, -1}, {118448342648.99564, 3200, -1}}},
    {"3 Wds default", 3, {1e10, 2.3e11}, {300.0, 2000.0}, {-2.0, 0.0},
     {{196275316279.41364, 300, -1}, {56157065220.064125, 1500, -1}},
     {{0, 300, -1}, {323232705579.64783, 3200, -1}}},
    {"4 Rwd default", 4, {1e10, 2.4e11}, {300.0, 2000.0}, {-2.0, 0.0},
     {{215943298437.35593, 300, -1}, {58769397262.330963, 1500, -1}},
     {{0, 300, -1}, {6134864508117.6172, 300, -1}}},
    {"5 Brg default", 5, {2.3e11, 1.2e12}, {300.0, 4000.0}, {-2.0, 0.0},
     {{664113817880.64502, 385.41565806149021, -1}, {1162233006737.7473, 650, -1}},
     {{94205412375.224503, 3200, -1}, {6852221840618.9941, 300, -1}}},
    {"6 PPv default", 6, {1.2e12, 1e13}, {300.0, 4000.0}, {-2.0, 0.0},
     {{1225844536822.585, 300, -1}, {7330850112842.9922, 3200, -1}},
     {{0, 300, -1}, {82583834441.640945, 1500, -1}}},
    {"7 Ice Ih default", 7, {1e7, 2e9}, {100.0, 270.0}, {-2.0, 0.0},
     {{1e9, 218, -1}},
     {{100000, 218, -1}, {2085656269.3157907, 218, -1}}},
    {"8 Ice Dummy default", 8, {2e9, 6.3e9}, {150.0, 350.0}, {-2.0, 0.0},
     {{4e9, 218, -1}},
     {{2085660000.2861674, 218, -1}}},
    {"9 Ice VI cold default", 9, {6.3e9, 2.2e10}, {150.0, 299.0}, {-2.0, 0.0},
     {{1.2e10, 218, -1}, {1.2e10, 299, -1}},
     {{1.2e10, 300, -1}, {6324001487.7953959, 218.00000137378885, -1}}},
    {"9 Ice VI hot default", 9, {6.3e9, 2.2e10}, {301.0, 500.0}, {-2.0, 0.0},
     {{1.2e10, 301, -1}, {2.2e10, 450, -1}},
     {{1.2e10, 300, -1}, {6.4e9, 450, -1}}},
    {"10 Ice VII cold default", 10, {2.2e10, 3e11}, {150.0, 299.0}, {-2.0, 0.0},
     {{1e11, 218, -1}, {1e11, 299, -1}},
     {{1e11, 300, -1}, {20619990717.905113, 231.07950964514367, -1}}},
    {"10 Ice VII hot default", 10, {2.2e10, 3e11}, {301.0, 800.0}, {-2.0, 0.0},
     {{1e11, 301, -1}, {211225245944.98074, 380.62526069062284, -1}},
     {{1e11, 300, -1}, {3e11, 300.00009999999997, -1}}},
    {"11 Ice X default", 11, {3e11, 7e12}, {150.0, 2000.0}, {-2.0, 0.0},
     {{6e11, 218, -1}, {3e12, 300, -1}},
     {{309000000055.08331, 471.09620295257292, -1}}},
};

constexpr double xh = 5e20, rh = 2.0, Mh = 2.5e21;   // hand-point scale
constexpr double xR = 2e27, rR = 4e8, MR = 6e27;     // realistic planet interior

using pt6 = std::array<double, 6>;   // x, r, P, T, Mtot, rho_guess
pt6 at(double x, double r, const row& w, double M) { return {x, r, w[0], w[1], M, w[2]}; }

std::vector<pt6> v1_points(const rhs_case& c) {
    std::vector<pt6> p;
    for (const auto& w : c.v1) p.push_back(at(xh, rh, w, Mh));
    p.push_back(at(xh, 0.5, c.v1[0], Mh));
    p.push_back(at(xR, rR, c.v1[0], MR));
    return p;
}
std::vector<pt6> v23_points(const rhs_case& c) {
    std::vector<pt6> p;
    for (const auto& w : c.v23) p.push_back(at(xh, rh, w, Mh));
    p.push_back(at(xh, 0.5, c.v23[0], Mh));
    p.push_back(at(xh, 1.0, c.v23[0], Mh));
    p.push_back(at(xR, rR, c.v23[0], MR));
    return p;
}

// ---- all four outputs: io driver, 10 flat arguments ----
std::vector<std::array<double, 10>> widen_io(const std::vector<pt6>& p) {
    std::vector<std::array<double, 10>> q;
    for (const auto& a : p) q.push_back({a[0], a[1], a[2], a[3], a[4], a[5], 0, 0, 0, 0});
    return q;
}
aad::verify::io_spec<10> io_spec(const rhs_case& c, const std::string& name) {
    return aad::verify::io_spec<10>{
        name.c_str(),
        {false, false, false, false, false, false, true, true, true, true},
        {{1e20, 1e21}, {1.5, 3.0}, c.P, c.T, {2e21, 3e21}, c.g, {0, 1}, {0, 1}, {0, 1}, {0, 1}},
        widen_io(v1_points(c)),
        widen_io(v23_points(c))};
}
auto forward_io(int ph, int dir) {
    return [ph, dir](auto& x, auto& r, auto& P, auto& T, auto& M, auto& g, auto& d0, auto& d1, auto& d2, auto& rho) {
        using S = std::remove_reference_t<decltype(x)>;
        const S y[3] = {r, P, T};
        S d[3]{};
        rho = hydro_rhs(x, y, M, g, dir, ph, d);
        d0 = d[0];
        d1 = d[1];
        d2 = d[2];
    };
}
// Struct copies carry .v and .a both ways (test code only).
auto adjoint_io(int ph, int dir) {
    return [ph, dir](ad& x, ad& r, ad& P, ad& T, ad& M, ad& g, ad& d0, ad& d1, ad& d2, ad& rho) {
        ad y[3] = {r, P, T};
        ad d[3] = {d0, d1, d2};
        hydro_rhs_adj(x, y, M, g, dir, ph, d, rho);
        r = y[0];
        P = y[1];
        T = y[2];
        d0 = d[0];
        d1 = d[1];
        d2 = d[2];
    };
}

// ---- one output alone (k = 0, 1, 2: dydx[k]; k = 3: the density): scalar driver, other seeds 0 ----
aad::verify::spec<6> proj_spec(const rhs_case& c, const std::string& name) {
    return aad::verify::spec<6>{name.c_str(), {{1e20, 1e21}, {1.5, 3.0}, c.P, c.T, {2e21, 3e21}, c.g}, v1_points(c),
                                v23_points(c)};
}
auto forward_proj(int ph, int dir, int k) {
    return [ph, dir, k](auto x, auto r, auto P, auto T, auto M, auto g) {
        using S = decltype(x);
        const S y[3] = {r, P, T};
        S d[3]{};
        const S rho = hydro_rhs(x, y, M, g, dir, ph, d);
        return k < 3 ? d[k] : rho;
    };
}
auto adjoint_proj(int ph, int dir, int k) {
    return [ph, dir, k](ad& x, ad& r, ad& P, ad& T, ad& M, ad& g, ad& o) {
        ad y[3] = {r, P, T};
        ad d[3]{};
        ad rho;
        if (k < 3) d[k].a = o.a; else rho.a = o.a;
        hydro_rhs_adj(x, y, M, g, dir, ph, d, rho);
        r = y[0];
        P = y[1];
        T = y[2];
        const ad& res = (k < 3) ? d[k] : rho;
        o.v = res.v;
        o.a = res.a;
    };
}

const char* const out_name[4] = {"dydx0", "dydx1", "dydx2", "rho"};
std::string case_name(const rhs_case& c, int dir, const char* what) {
    return std::string("hydro_rhs ") + c.name + (dir > 0 ? " dir+1 " : " dir-1 ") + what;
}

}  // namespace

TEST_CASE("V1 finite difference: hydro_rhs") {
    for (const auto& c : cases)
        for (int dir : {1, -1}) {
            const std::string n = case_name(c, dir, "all");
            ::aad::verify::v1_io(io_spec(c, n), forward_io(c.phase, dir), adjoint_io(c.phase, dir));
        }
}
TEST_CASE("V2 dot-product: hydro_rhs") {
    for (const auto& c : cases)
        for (int dir : {1, -1}) {
            const std::string n = case_name(c, dir, "all");
            ::aad::verify::v2_io(io_spec(c, n), forward_io(c.phase, dir), adjoint_io(c.phase, dir));
            for (int k = 0; k < 4; ++k) {
                const std::string nk = case_name(c, dir, out_name[k]);
                ::aad::verify::v2(proj_spec(c, nk), forward_proj(c.phase, dir, k), adjoint_proj(c.phase, dir, k));
            }
        }
}
TEST_CASE("V3 contract: hydro_rhs") {
    for (const auto& c : cases)
        for (int dir : {1, -1}) {
            const std::string n = case_name(c, dir, "all");
            ::aad::verify::v3_io(io_spec(c, n), forward_io(c.phase, dir), adjoint_io(c.phase, dir));
            for (int k = 0; k < 4; ++k) {
                const std::string nk = case_name(c, dir, out_name[k]);
                ::aad::verify::v3(proj_spec(c, nk), forward_proj(c.phase, dir, k), adjoint_proj(c.phase, dir, k));
            }
        }
}
