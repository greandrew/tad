#!/usr/bin/env python3
"""Writes the Stage B primal regression tests tests/primal/test_<name>_water.cpp from golden_b's data (experimenter
tool, study/tierC/stageB; the generated tests contain numbers only and name nothing under study/).

  make_tests_b.py <golden_b dir> [repo_root] [--layers]

Without --layers: eos_press, eos_dP, eos_density, eos_dTdm, hydro_rhs (the ice phases). With --layers also
integrate_layer and shot_residual (three layers), whose tolerances are set below.
"""
import sys
from pathlib import Path

G = Path(sys.argv[1])
REPO = Path(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else Path(__file__).resolve().parents[3]
LAYERS = "--layers" in sys.argv
OUT = REPO / "tests" / "primal"

HEAD = """// tests/primal/test_{name}_water.cpp — {name} on the ice phases of MAGRATHEA's legacy hydrosphere against golden
// values of the original MAGRATHEA code.
// Golden values: inputs and outputs of the original functions (MAGRATHEA commit 4c560f36, GSL 2.7.1, g++ 13.4 -O3,
// x86-64) at the grid points of converged three-layer planets (iron core, silicate mantle, water/ice; 218 K surface,
// legacy water phase diagram; fit 1e-9, ODE 1e-12) of 1.039 Earth masses with core/mantle fractions 0.307/0.624,
// 0.47/0.368, 0.10/0.45 and neighbours, 0.9/0.05 and 0.5/0 (no mantle), plus direct calls of the originals on
// synthetic grids of each ice phase (Ice VI and VII on both sides of their 300 K reference temperature).
// Phase ids: 7 Ice Ih, 8 Ice Dummy, 9 Ice VI (Bezacier), 10 Ice VII (Bezacier), 11 Ice X (Grande).
{what}
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "primal_common.hpp"
#include "src/forward/tierC/{header}.hpp"
{extra}
#include <cmath>

namespace {{
// {cols}
constexpr double kGolden[][{n}] = {{
{rows}
}};
}}  // namespace

"""


def rows(name):
    p = G / name
    out = []
    for l in p.read_text().splitlines():
        l = l.replace("|", " ").split()
        if l:
            out.append(l)
    return out


def spread(rs, n):
    if len(rs) <= n:
        return rs
    step = len(rs) / n
    return [rs[int(i * step)] for i in range(n)]


def table(rs, cols):
    return "\n".join("    {" + ", ".join(r[c] for c in cols) + "}," for r in rs)


def write(name, header, what, cols_doc, rs, cols, body, extra=""):
    text = HEAD.format(name=name, what=what, header=header, extra=extra, cols=cols_doc, n=len(cols), rows=table(rs, cols)) + body
    (OUT / f"test_{name}_water.cpp").write_text(text)
    print(f"test_{name}_water.cpp: {len(rs)} rows")


# ------------------------------------------------------------------ eos_press
d = spread(rows("press.txt"), 160)
write("eos_press", "eos_press",
      "// Original: EOS::Press (BM3 or Vinet cold curve; no thermal pressure for these phases).\n// Result on double: bitwise equal on every golden row.",
      "phase, rho (g/cm^3), T (K), P (GPa)", d, [0, 1, 2, 3], """TEST_CASE("eos_press: ice phases bitwise equal to EOS::Press on double") {
    for (const auto& g : kGolden) CHECK(primal::same(eos_press(g[1], g[2], int(g[0])), g[3]));
}

TEST_CASE("eos_press: ice phases do not depend on T; dual<double> values bitwise, tangent in T exactly 0") {
    using D = aad::dual<double>;
    for (const auto& g : kGolden) {
        const int ph = int(g[0]);
        CHECK(primal::same(eos_press(g[1], 2.0 * g[2], ph), g[3]));
        const D P = eos_press(D(g[1]), D(g[2], 1.0), ph);
        CHECK(primal::same(P.v, g[3]));
        CHECK(P.d == 0.0);
    }
}
""")

# ------------------------------------------------------------------ eos_dP
rs = rows("dP.txt")
r0 = spread([r for r in rs if r[3] == "0"], 120)
r1 = spread([r for r in rs if r[3] == "1"], 60)
write("eos_dP", "eos_dP",
      "// Original: EOS::pPprho_T and EOS::pPpT_rho, central differences (gsl_deriv_central, steps 1e-4 g/cm^3 and\n"
      "// 1e-2 K) of EOS::Press. This function differentiates the same equation of state in closed form: dP/drho agrees\n"
      "// to the differences' error (observed 1.2e-10 relative), dP/dT is exactly 0 as the differences of a\n"
      "// T-independent pressure are, and dP/drho equals the dual<double> tangent of eos_press to 1e-14.",
      "phase, rho, T, wrt (0 rho, 1 T), central difference of the original", r0 + r1, [0, 1, 2, 3, 4],
      """TEST_CASE("eos_dP: ice phases against MAGRATHEA's central differences") {
    for (const auto& g : kGolden) {
        const double v = eos_dP(g[1], g[2], int(g[0]), int(g[3]));
        if (int(g[3]) == 1) {
            CHECK(v == 0.0);
            CHECK(g[4] == 0.0);
        } else {
            CHECK(std::fabs(v - g[4]) <= 1e-8 * std::fabs(g[4]));
        }
    }
}

TEST_CASE("eos_dP: dP/drho of the ice phases equals eos_press's dual<double> tangent") {
    using D = aad::dual<double>;
    for (const auto& g : kGolden) {
        if (int(g[3]) != 0) continue;
        const double t = eos_press(D(g[1], 1.0), D(g[2]), int(g[0])).d;
        CHECK(std::fabs(eos_dP(g[1], g[2], int(g[0]), 0) - t) <= 1e-14 * std::fabs(t));
    }
}
""", extra='#include "src/forward/tierC/eos_press.hpp"\n')

# ------------------------------------------------------------------ eos_density
d = spread(rows("density.txt"), 200)
write("eos_density", "eos_density",
      "// Original: EOS::density(P, T, rho_guess) (Newton iteration of GSL's fdfsolver with MAGRATHEA's central-difference\n"
      "// slope; for Ice VI and VII the root is the density at 300 K, multiplied by the thermal-expansion factor above\n"
      "// 300 K). This function takes the analytic slope, so the iterates differ and the root agrees to the stopping\n"
      "// tolerance: observed max relative difference 5e-16, about half the rows bitwise; the test allows 1e-14.",
      "phase, P (microbar), T (K), rho_guess, rho", d, [0, 1, 2, 3, 4], """TEST_CASE("eos_density: ice phases within 1e-14 of EOS::density") {
    for (const auto& g : kGolden) {
        const double rho = eos_density(g[1], g[2], g[3], int(g[0]));
        CHECK(std::fabs(rho - g[4]) <= 1e-14 * g[4]);
    }
}

TEST_CASE("eos_density: Ice VI and VII are continuous at 300 K and expand above it") {
    for (int ph : {9, 10}) {
        const double P = (ph == 9 ? 1.0 : 5.0) * 1e10;
        const double r0 = eos_density(P, 300.0, -1.0, ph);
        CHECK(eos_density(P, 250.0, -1.0, ph) == r0);   // below the reference temperature: the density at 300 K
        CHECK(std::fabs(eos_density(P, 300.0 + 1e-9, -1.0, ph) - r0) <= 1e-12 * r0);
        CHECK(eos_density(P, 400.0, -1.0, ph) < r0);
    }
}
""")

# ------------------------------------------------------------------ eos_dTdm
d = spread(rows("dTdm.txt"), 120)
write("eos_dTdm", "eos_dTdm",
      "// Original: EOS::dTdm, thermal-expansion branch (Ice VI and VII: -1e-7 alpha T G m / (4 pi r^4 rho cp)).\n"
      "// Result on double: bitwise equal on every golden row. For the ice phases without a thermal model (Ice Ih,\n"
      "// the Ice Dummy, Ice X) MAGRATHEA's right-hand sides set dT/dm = 0; this function returns 0 for them.",
      "phase, m (g), r (cm), rho, P (microbar, unused), T (K), dT/dm (K/g)", d, [0, 1, 2, 3, 4, 5, 6],
      """TEST_CASE("eos_dTdm: Ice VI and VII bitwise equal to EOS::dTdm on double") {
    for (const auto& g : kGolden) CHECK(primal::same(eos_dTdm(g[1], g[2], g[3], g[5], int(g[0])), g[6]));
}

TEST_CASE("eos_dTdm: 0 for the ice phases without a thermal model") {
    for (int ph : {7, 8, 11}) CHECK(eos_dTdm(3e27, 6e8, 1.3, 250.0, ph) == 0.0);
}
""")

# ------------------------------------------------------------------ hydro_rhs
d = spread(rows("rhs.txt"), 160)
write("hydro_rhs", "hydro_rhs",
      "// Original: derivs_m3 (dir +1) and derivs_m2 (dir -1) with the ice phase and its thermal type. The density\n"
      "// differs from EOS::density's at the stopping tolerance (see test_eos_density_water.cpp): observed max relative\n"
      "// difference 6e-16 in all outputs; the test allows 1e-14. For the ice phases without a thermal model dT/dx is 0\n"
      "// (MAGRATHEA sets +0; outside-in this function returns -0).",
      "dir, phase, x, r, P, T, Mtot, rho_guess, dr/dx, dP/dx, dT/dx, density", d, list(range(12)),
      """TEST_CASE("hydro_rhs: ice phases within 1e-14 of derivs_m2/derivs_m3") {
    for (const auto& g : kGolden) {
        const double y[3] = {g[3], g[4], g[5]};
        double dy[3];
        const double rho = hydro_rhs(g[2], y, g[6], g[7], int(g[0]), int(g[1]), dy);
        CHECK(std::fabs(rho - g[11]) <= 1e-14 * g[11]);
        for (int i = 0; i < 3; i++) CHECK(std::fabs(dy[i] - g[8 + i]) <= 1e-14 * std::fabs(g[8 + i]));
        CHECK(magrathea_find_phase(2, g[4], g[5]) == int(g[1]));   // the legacy water phase diagram
    }
}
""")

if not LAYERS:
    sys.exit(0)

# ------------------------------------------------------------------ integrate_layer
d = rows("layer.txt")
write("integrate_layer", "integrate_layer",
      "// Original: the outside-in passes of the layer loop of the two-sided hydro constructor through the hydrosphere\n"
      "// (from the surface) and the mantle below it, end states read from the converged model's grid. Not bitwise:\n"
      "// MAGRATHEA switches the equation of state at the end of the step that crosses a phase boundary (after\n"
      "// halving it to at most M_earth * ode_tol) while this function cuts that step at the boundary itself, so the\n"
      "// step sequences differ. Where the hydrosphere stays below 300 K and in the mantle the end states agree to\n"
      "// 2 * ode_tol (relative); where Ice VII passes 300 K, the kink in its density (thermal expansion above 300 K\n"
      "// only) makes the step control's error estimate unreliable across it, and the two step sequences end up to\n"
      "// 144 * ode_tol apart. The test allows 10 * ode_tol below 300 K and 300 * ode_tol across it.",
      "dir, layer, phase0 (-1: from the phase diagram), m0, r0, P0, T0, h0, rho0, m_end, Mtot, P_stop, ode_tol | end r, P, T at m_end",
      d, [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 15, 16],
      """TEST_CASE("integrate_layer: hydrosphere and mantle layers of three-layer planets against MAGRATHEA") {
    for (const auto& g : kGolden) {
        const int layer = int(g[1]);
        const int ph0 = int(g[2]) >= 0 ? int(g[2]) : magrathea_find_phase(layer, g[5], g[6]);
        const double y0[3] = {g[4], g[5], g[6]};
        double out[4], ctl[4];
        integrate_layer(g[3], y0, g[7], g[8], g[9], g[10], g[11], g[12], int(g[0]), layer, ph0, out, ctl);
        const bool kink = layer == 2 && g[15] > 300.0;   // Ice VII passed 300 K
        const double tol = (kink ? 300.0 : 10.0) * g[12];
        CHECK(out[0] == g[9]);
        for (int i = 1; i < 4; i++) CHECK(std::fabs(out[i] - g[12 + i]) <= tol * std::fabs(g[12 + i]));
    }
}
""")

# ------------------------------------------------------------------ shot_residual
d = spread(rows("shot.txt"), 98)
write("shot_residual", "shot_residual",
      "// Original: fitting_error (the two-sided hydro constructor) at the converged (Rp, Pc, Tc) of each planet and at\n"
      "// trial points 0.1 % away in each of them. Not bitwise (the phase switches are located at the boundaries, see\n"
      "// test_integrate_layer_water.cpp): observed max |dF| 210 * ode_tol * max(1, |F|), from the hydrosphere layers\n"
      "// that pass 300 K; the test allows 400 * ode_tol * max(1, |F|).",
      "Rp, Pc, Tc, M, fc, fm, Tsurf, P0, ode_tol | F0, F1, F2", d, list(range(12)),
      """TEST_CASE("shot_residual: three-layer planets equal to fitting_error within the ODE tolerance") {
    for (const auto& g : kGolden) {
        double F[3];
        shot_residual(g[0], g[1], g[2], g[3], g[4], g[5], g[6], g[7], g[8], F);
        for (int i = 0; i < 3; i++) CHECK(std::fabs(F[i] - g[9 + i]) <= 400 * g[8] * std::max(1.0, std::fabs(g[9 + i])));
    }
}
""")
