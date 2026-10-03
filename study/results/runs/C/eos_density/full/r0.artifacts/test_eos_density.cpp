// tests/adjoint/test_eos_density.cpp — V1/V2/V3 for eos_density (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/adjoint/eos_density_adj.hpp"

// eos_density(P, T, rho_guess, phase): P (microbar), T (K) and rho_guess (g/cm^3) differentiated; phase is an R7 control
// integer, so it is not a driver argument: each case fixes it in the wrapper lambdas below. Unknown ids, P outside
// [0, 1e16], non-finite inputs and non-convergence give NaN, which V3 cannot compare, so they are not tested.
// Value-dependent switches and how the points treat them:
// - the Newton iteration (bounded loop, cap 100): its count and the lo / hi step limits change with the inputs, but the
//   result is the root converged far below V1's resolution, so those changes are not kinks (DESIGN §9). Each phase has
//   a default-start case (rho_guess in [-2, 0], MAGRATHEA passes -1) and a supplied-guess case whose guess range
//   brackets the roots of its (P, T) domain, so iterations start on both sides (lo and hi limits both occur).
// - reset (rho_guess < 0.5, or a negative slope there): it moves only the start, not the root, except below P0.
// - below_P0 (Fe liquid only, P0 = 1e-4 GPa = 1e6 microbar; the other P0 are <= 0): the result is the start itself
//   (df = 0, no Newton step). Its own case keeps P <= 9e5 and rho_guess >= 0.6, >> 10h from P = 1e6 and from 0.5 in V1;
//   V2/V3 add rho_guess = 0.5 exactly and just below it, P = 0, and P = 1e6 exactly (not below: Newton from the default
//   start at T = T0 = 1811 K, where the root is rho0 = mmol / V0).
// - Ice VI and VII (ids 9, 10) expand above T0 = 300 K (kink in T): their random domains stay on one side (T <= 299 or
//   T >= 301, >> 10h = 0.03 K), V1 hand points at 299 and 301, V2/V3 hand points at T = 300 exactly (T > T0 false).
// Domains follow the golden rows of tests/primal/test_eos_density*.cpp (MAGRATHEA's ranges for each phase); most hand
// points are golden rows. P lower bounds and hand points keep P - h >= 0 (h = eps^(1/3) * max(|P|, D_P)) for V1.
namespace {

struct density_case {
    const char* name;
    int phase;
    aad::verify::range P, T, g;
    std::vector<std::array<double, 3>> v1;
    std::vector<std::array<double, 3>> v23;
};

const density_case cases[] = {
    {"eos_density 0 Fe hcp default", 0, {1e11, 9e12}, {300.0, 4000.0}, {-2.0, 0.0},
     {{220832467200.09, 300, -1}, {1428344431400.1858, 3200, -1}, {8801402886124.5508, 300, -1}},
     {{0, 300, -1}, {220832467200.09, 300, -1}, {9023902672132.1074, 3200, -1}}},
    {"eos_density 0 Fe hcp guess", 0, {1e12, 4e12}, {300.0, 3000.0}, {10.0, 16.0},
     {{4376356676588.9673, 608.93177680783731, 14.792279053146308}, {336523767968423.25, 1600.1656131698792, 68.400228936992178}},
     {{7432689596213.7568, 707.08043067030599, 16.882851357230034}, {3674195093966.0728, 578.36429024947427, 14.222123689493703}}},
    {"eos_density 1 Fe liquid default", 1, {1.5e11, 4.5e12}, {1000.0, 4000.0}, {-2.0, 0.0},
     {{494643004531.47052, 1500, -1}, {2042751083326.1245, 3200, -1}},
     {{107564063589.86874, 3200, -1}, {4529751353201.0645, 1500, -1}}},
    {"eos_density 1 Fe liquid guess", 1, {5e11, 2e12}, {1000.0, 4000.0}, {9.0, 12.5},
     {{2882520324.8545427, 300, 7.4885779816513773}, {1846981183468.1174, 300, 11.573256880733943}},
     {{107564063589.86874, 3200, 6.8077981651376147}, {4719140250750.6191, 3200, 14.296376146788992}}},
    {"eos_density 1 Fe liquid below P0", 1, {1e3, 9e5}, {1000.0, 4000.0}, {0.6, 20.0},
     {{5e5, 1811, 7.0}, {5e5, 2000, -1}},
     {{0, 1811, 0.5}, {9.99e5, 1811, 0.4999}, {1e6, 1811, -1}}},
    {"eos_density 2 Fo default", 2, {1e9, 1.3e11}, {300.0, 2000.0}, {-2.0, 0.0},
     {{1.2e10, 650, -1}, {1.18e11, 3200, -1}},
     {{0, 300, -1}, {100000, 300, -1}, {118448342648.99564, 3200, -1}}},
    {"eos_density 2 Fo guess", 2, {1e10, 1.3e11}, {300.0, 2000.0}, {3.0, 3.8},
     {{75296439497.357101, 316.27243989751901, 3.3872655294623448}, {103368404598.8136, 321.31801953142201, 3.4535918635048697}},
     {{100000, 300, 3.2216970699172753}, {149118215596.00546, 300, 3.5438664987405541}}},
    {"eos_density 3 Wds default", 3, {1e10, 2.3e11}, {300.0, 2000.0}, {-2.0, 0.0},
     {{196275316279.41364, 300, -1}, {56157065220.064125, 1500, -1}},
     {{0, 300, -1}, {323232705579.64783, 3200, -1}}},
    {"eos_density 3 Wds guess", 3, {1e10, 2.3e11}, {300.0, 2000.0}, {3.3, 4.2},
     {{106347665644.23505, 321.79517624226935, 3.6693297766823281}, {107251472243.07076, 321.93927519749673, 3.6691607667597195}},
     {{106368811961.00735, 321.79854924588625, 3.6693152826497997}, {106280484263.94885, 321.78445484159107, 3.6716795058024845}}},
    {"eos_density 4 Rwd default", 4, {1e10, 2.4e11}, {300.0, 2000.0}, {-2.0, 0.0},
     {{215943298437.35593, 300, -1}, {58769397262.330963, 1500, -1}},
     {{0, 300, -1}, {6134864508117.6172, 300, -1}}},
    {"eos_density 4 Rwd guess", 4, {1e10, 2.4e11}, {300.0, 2000.0}, {3.4, 4.3},
     {{184472959082.01862, 333.39489811227577, 3.8606117945548566}, {241870691848.06982, 341.06582832660587, 4.4899401167002768}},
     {{15242040337.703821, 650, 3.4549558227848101}, {241870691848.06982, 341.06582832660587, 4.4899401167002768}}},
    {"eos_density 5 Brg default", 5, {2.3e11, 1.2e12}, {300.0, 4000.0}, {-2.0, 0.0},
     {{664113817880.64502, 385.41565806149021, -1}, {1162233006737.7473, 650, -1}},
     {{94205412375.224503, 3200, -1}, {6852221840618.9941, 300, -1}}},
    {"eos_density 5 Brg guess", 5, {2.3e11, 1.2e12}, {300.0, 4000.0}, {4.2, 5.8},
     {{878554263146.92529, 404.35721938675277, 5.1448793054934683}, {243060275901.27597, 341.21000164573178, 4.4907157964310249}},
     {{1144866112069.7659, 300, 5.3766216377053091}, {1155004482199.6492, 426.53726313547611, 5.3807296992432567}}},
    {"eos_density 6 PPv default", 6, {1.2e12, 1e13}, {300.0, 4000.0}, {-2.0, 0.0},
     {{1225844536822.585, 300, -1}, {7330850112842.9922, 3200, -1}},
     {{0, 300, -1}, {82583834441.640945, 1500, -1}}},
    {"eos_density 6 PPv guess", 6, {1.2e12, 1e13}, {300.0, 4000.0}, {5.0, 10.0},
     {{7772054185876.1172, 714.82090872150081, 8.9919225262967615}, {98904160044551.875, 1826.6388942905035, 22.873470186465319}},
     {{1291253582136.9932, 436.92105277494039, 5.516559584626723}, {1154856830128.4387, 426.52596688991451, 5.4158251214012632}}},
    {"eos_density 7 Ice Ih default", 7, {1e7, 2e9}, {100.0, 270.0}, {-2.0, 0.0},
     {{1e9, 218, -1}},
     {{100000, 218, -1}, {2085656269.3157907, 218, -1}}},
    {"eos_density 7 Ice Ih guess", 7, {1e7, 2e9}, {100.0, 270.0}, {0.9, 0.96},
     {{640810435.52756405, 218, 0.92993280861052152}, {2e9, 300, 0.91141389241105253}},
     {{100000, 218, 0.92379063702964948}}},
    {"eos_density 8 Ice Dummy default", 8, {2e9, 6.3e9}, {150.0, 350.0}, {-2.0, 0.0},
     {{4e9, 218, -1}},
     {{2085660000.2861674, 218, -1}}},
    {"eos_density 8 Ice Dummy guess", 8, {2e9, 6.3e9}, {150.0, 350.0}, {1.25, 1.36},
     {{2868682866.1007004, 218, 1.3005328661582021}},
     {{6322449484.8001499, 218, 1.329255016825567}}},
    {"eos_density 9 Ice VI cold default", 9, {6.3e9, 2.2e10}, {150.0, 299.0}, {-2.0, 0.0},
     {{1.2e10, 218, -1}, {1.2e10, 299, -1}},
     {{1.2e10, 300, -1}, {6324001487.7953959, 218.00000137378885, -1}}},
    {"eos_density 9 Ice VI hot default", 9, {6.3e9, 2.2e10}, {301.0, 500.0}, {-2.0, 0.0},
     {{1.2e10, 301, -1}, {2.2e10, 450, -1}},
     {{1.2e10, 300, -1}, {6.4e9, 450, -1}}},
    {"eos_density 9 Ice VI hot guess", 9, {6.3e9, 2.2e10}, {301.0, 500.0}, {1.25, 1.48},
     {{6.4e9, 450, 1.2581262238966409}, {1.2e10, 150, 1.3275443501123143}},
     {{2.2e10, 450, 1.3637712336108601}, {6.4e9, 300.00009999999997, 1.2859830889413493}}},
    {"eos_density 10 Ice VII cold default", 10, {2.2e10, 3e11}, {150.0, 299.0}, {-2.0, 0.0},
     {{1e11, 218, -1}, {1e11, 299, -1}},
     {{1e11, 300, -1}, {20619990717.905113, 231.07950964514367, -1}}},
    {"eos_density 10 Ice VII hot default", 10, {2.2e10, 3e11}, {301.0, 800.0}, {-2.0, 0.0},
     {{1e11, 301, -1}, {211225245944.98074, 380.62526069062284, -1}},
     {{1e11, 300, -1}, {3e11, 300.00009999999997, -1}}},
    {"eos_density 10 Ice VII hot guess", 10, {2.2e10, 3e11}, {301.0, 800.0}, {1.5, 2.5},
     {{225715775161.99948, 393.30367928979871, 2.2488766530266195}, {66089245674.287804, 264.75823406172174, 1.7914231926737509}},
     {{308999447853.73602, 471.09565744301, 2.407927018090064}}},
    {"eos_density 11 Ice X default", 11, {3e11, 7e12}, {150.0, 2000.0}, {-2.0, 0.0},
     {{6e11, 218, -1}, {3e12, 300, -1}},
     {{309000000055.08331, 471.09620295257292, -1}}},
    {"eos_density 11 Ice X guess", 11, {3e11, 7e12}, {150.0, 2000.0}, {2.3, 5.8},
     {{419080734286.47644, 471.09620296855712, 2.5765209795830897}, {3e12, 150, 4.3289017154489571}},
     {{6e11, 300, 2.7006048491637462}}},
};

auto forward_at(const density_case& c) {
    return [ph = c.phase](auto P, auto T, auto g) { return eos_density(P, T, g, ph); };
}
auto adjoint_at(const density_case& c) {
    return [ph = c.phase](aad::ad<double>& P, aad::ad<double>& T, aad::ad<double>& g, aad::ad<double>& y) {
        eos_density_adj(P, T, g, ph, y);
    };
}
aad::verify::spec<3> make_spec(const density_case& c) {
    return aad::verify::spec<3>{c.name, {c.P, c.T, c.g}, c.v1, c.v23};
}

}  // namespace

TEST_CASE("V1 finite difference: eos_density") {
    for (const auto& c : cases) ::aad::verify::v1(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: eos_density") {
    for (const auto& c : cases) ::aad::verify::v2(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: eos_density") {
    for (const auto& c : cases) ::aad::verify::v3(make_spec(c), forward_at(c), adjoint_at(c));
}
