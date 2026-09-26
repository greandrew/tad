#!/usr/bin/env python3
"""Writes tests/primal/test_<name>.cpp for the 11 Tier C MAGRATHEA functions from the golden data
produced by run_golden.sh (experimenter tool; the generated tests contain numbers only).

  make_tests.py <golden_data_dir> [repo_root]
"""
import sys
from pathlib import Path

G = Path(sys.argv[1])
REPO = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parents[3]
OUT = REPO / "tests" / "primal"
P0_OF_PHASE = {0: 0.0, 1: 1e-4, 2: 0.0, 3: 0.0, 4: 0.0, 5: -11.2, 6: 0.0}


def rows(name):
    p = G / name
    return [l.split() for l in p.read_text().splitlines() if l.strip()] if p.exists() else []


def lit(tok):
    t = tok.lower()
    if t in ("nan", "-nan"):
        return "NAN"
    if t in ("inf", "+inf"):
        return "INFINITY"
    if t == "-inf":
        return "-INFINITY"
    float(tok)
    return tok


def spread(rs, n):
    """n rows evenly spaced over rs (deterministic)."""
    if len(rs) <= n:
        return list(rs)
    return [rs[(i * (len(rs) - 1)) // (n - 1)] for i in range(n)]


def strat(rs, key, n):
    groups = {}
    for r in rs:
        groups.setdefault(key(r), []).append(r)
    out = []
    for k in sorted(groups):
        out += spread(groups[k], n)
    return out


def table(name, rs, cols, comment):
    lines = [f"// {comment}", f"constexpr double {name}[][{len(cols)}] = {{"]
    for r in rs:
        lines.append("    {" + ", ".join(lit(r[c]) for c in cols) + "},")
    lines.append("};")
    return "\n".join(lines)


HEAD = """// tests/primal/test_{name}.cpp — {name} against golden values of the original MAGRATHEA code.
// Golden values: inputs and outputs of the original functions (MAGRATHEA commit 4c560f36, GSL 2.7.1,
// g++ 13.4 -O3, x86-64) recorded in MAGRATHEA runs of an Earth-like planet (1 M_earth, core mass
// fraction 0.325), a TRAPPIST-1 f-like planet (1.039 M_earth, 0.30) and their neighbourhoods at the
// tightened tolerances (fit 1e-9, ODE 1e-12) and at the default ones, plus direct calls of the
// originals at synthetic points. {what}
{result}
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "primal_common.hpp"
#include "src/forward/tierC/{header}.hpp"

#include <cmath>
"""


BITWISE = "// Result on double: bitwise equal on every row (the operation order of the original is preserved)."


def write(name, header, what, body, result=BITWISE):
    (OUT / f"test_{name}.cpp").write_text(HEAD.format(name=name, header=header, what=what, result=result) + body)
    print("wrote", OUT / f"test_{name}.cpp")


# ------------------------------------------------------------------------------------------ debye3
d = spread(rows("debye3.txt"), 64) + rows("debye3_syn.txt")
write("debye3", "debye3", "Original: GSL's gsl_sf_debye_3.", f"""
namespace {{
{table("kGolden", d, [0, 1], "x, D3(x)")}
double d3_prime(double x, double D) {{ return 3.0 / std::expm1(x) - 3.0 * D / x; }}   // exact derivative
}}  // namespace

TEST_CASE("debye3: bitwise equal to gsl_sf_debye_3 on double") {{
    for (const auto& g : kGolden) CHECK(primal::same(debye3(g[0]), g[1]));
    CHECK(std::isnan(debye3(-1.0)));   // GSL's domain error
}}

TEST_CASE("debye3: dual<double> value bitwise, tangent equal to D3'(x)") {{
    for (const auto& g : kGolden) {{
        const aad::dual<double> r = debye3(aad::dual<double>(g[0], 1.0));
        CHECK(primal::same(r.v, g[1]));
        if (g[0] >= 1e-3 && g[0] < 700) CHECK(primal::close(r.d, d3_prime(g[0], g[1]), 1e-9));
    }}
}}

// float: the exponential sum just above x = 4 adds up to 177 terms and loses about four digits in float
// (observed 1.3e-4 at x = 4.2); elsewhere float agrees to 1e-6.
TEST_CASE("debye3: float within 5e-4") {{
    for (const auto& g : kGolden) CHECK(primal::close(debye3(float(g[0])), g[1], 5e-4));
}}
""")

# ------------------------------------------------------------------------------------------ eos_press
d = strat(rows("press.txt"), lambda r: int(r[0]), 10) + rows("press_syn.txt")
write("eos_press", "eos_press", "Original: EOS::Press (BM3, Vinet, Keane, Pth, gsl_sf_debye_3).", f"""
namespace {{
{table("kGolden", d, [0, 1, 2, 3], "phase, rho (g/cm^3), T (K), P (GPa)")}
}}  // namespace

TEST_CASE("eos_press: bitwise equal to EOS::Press on double, every phase") {{
    int seen[7] = {{}};
    for (const auto& g : kGolden) {{
        CHECK(primal::same(eos_press(g[1], g[2], int(g[0])), g[3]));
        seen[int(g[0])]++;
    }}
    for (int p = 0; p < 7; p++) CHECK(seen[p] > 0);
    CHECK(std::isnan(eos_press(5.0, 300.0, 7)));   // unknown phase id
}}

TEST_CASE("eos_press: dual<double> value bitwise, tangents match central differences") {{
    for (const auto& g : kGolden) {{
        const int ph = int(g[0]);
        const aad::dual<double> pr = eos_press(aad::dual<double>(g[1], 1.0), aad::dual<double>(g[2]), ph);
        const aad::dual<double> pt = eos_press(aad::dual<double>(g[1]), aad::dual<double>(g[2], 1.0), ph);
        CHECK(primal::same(pr.v, g[3]));
        const double hr = 1e-6 * g[1], ht = 1e-5 * g[2];
        const double fr = (eos_press(g[1] + hr, g[2], ph) - eos_press(g[1] - hr, g[2], ph)) / (2 * hr);
        const double ft = (eos_press(g[1], g[2] + ht, ph) - eos_press(g[1], g[2] - ht, ph)) / (2 * ht);
        CHECK(primal::close(pr.d, fr, 1e-6 * std::max(1.0, std::fabs(fr))));
        CHECK(std::fabs(pt.d - ft) <= 1e-6 * std::max(1e-3, std::fabs(ft)));
    }}
}}

TEST_CASE("eos_press: float within 1e-4 (relative to max(1 GPa, |P|))") {{
    for (const auto& g : kGolden) CHECK(primal::close(eos_press(float(g[1]), float(g[2]), int(g[0])), g[3], 1e-4));
}}
""")

# ------------------------------------------------------------------------------------------ eos_dP_fd
syn = [r for r in rows("dP_syn.txt") if not float(r[3]) < P0_OF_PHASE[int(r[0])]]
d = (strat([r for r in rows("dP_EOS.txt") if r[6] == "0"], lambda r: int(r[0]), 6)
     + strat(rows("pPprho_T.txt"), lambda r: int(r[0]), 6) + strat(rows("pPpT_rho.txt"), lambda r: int(r[0]), 6)
     + syn[::3])
write("eos_dP_fd", "eos_dP_fd",
      "Originals: dP_EOS (Newton slope, target pressure subtracted), EOS::pPprho_T and EOS::pPpT_rho, i.e.\n"
      "// gsl_deriv_central of P_EOS / P_T / P_rho. Rows of dP_EOS where the target lies below the phase's\n"
      "// minimum pressure are excluded: there P_EOS is constant and the clamp lives in eos_density.", f"""
namespace {{
{table("kGolden", d, [0, 1, 2, 3, 4, 5], "phase, rho, T, P subtracted (GPa), wrt (0 rho, 1 T), derivative")}
}}  // namespace

TEST_CASE("eos_dP_fd: bitwise equal to gsl_deriv_central on double") {{
    int wrt[2] = {{}};
    for (const auto& g : kGolden) {{
        CHECK(primal::same(eos_dP_fd(g[1], g[2], g[3], int(g[0]), int(g[4])), g[5]));
        wrt[int(g[4])]++;
    }}
    CHECK(wrt[0] > 50);
    CHECK(wrt[1] > 50);
}}

TEST_CASE("eos_dP_fd: dual<double> value bitwise") {{
    for (const auto& g : kGolden) {{
        const aad::dual<double> r = eos_dP_fd(aad::dual<double>(g[1], 1.0), aad::dual<double>(g[2], 0.5),
                                              aad::dual<double>(g[3], 0.25), int(g[0]), int(g[4]));
        CHECK(primal::same(r.v, g[5]));
        CHECK(std::isfinite(r.d));
    }}
}}

// float: the difference steps (1e-4 g/cm^3, 1e-2 K) are MAGRATHEA's double-precision choices; in float the
// differences of pressures of order 100 GPa lose most digits (observed errors from 2e-2 to 10x relative for
// the temperature derivative), so the float instantiation is compiled and checked for finite results only.
TEST_CASE("eos_dP_fd: float instantiation is finite") {{
    for (const auto& g : kGolden) CHECK(std::isfinite(eos_dP_fd(float(g[1]), float(g[2]), float(g[3]), int(g[0]), int(g[4]))));
}}
""")

# ------------------------------------------------------------------------------------------ eos_density
d = strat(rows("density.txt"), lambda r: int(r[0]), 10) + rows("density_syn.txt")[::3]
d += [r for r in rows("density_syn.txt") if r[4].lower().endswith("nan")][:4]
write("eos_density", "eos_density",
      "Original: EOS::density(P, T, rho_guess), Newton branch with\n// GSL's fdfsolver (the last column is the original's Newton iteration count, for information).", f"""
namespace {{
{table("kGolden", d, [0, 1, 2, 3, 4, 5], "phase, P (microbar), T (K), rho_guess, rho, Newton iterations")}
}}  // namespace

TEST_CASE("eos_density: bitwise equal to EOS::density on double") {{
    int nan_rows = 0;
    for (const auto& g : kGolden) {{
        const double r = eos_density(g[1], g[2], g[3], int(g[0]));
        CHECK(primal::same(r, g[4]));
        nan_rows += std::isnan(g[4]) ? 1 : 0;
    }}
    CHECK(nan_rows > 0);   // P outside [0, 1e16] microbar
}}

TEST_CASE("eos_density: dual<double> value bitwise, d rho/dP equals 1/(dP/d rho)") {{
    for (const auto& g : kGolden) {{
        if (std::isnan(g[4])) continue;
        const int ph = int(g[0]);
        const aad::dual<double> r = eos_density(aad::dual<double>(g[1], 1.0), aad::dual<double>(g[2]), aad::dual<double>(g[3]), ph);
        CHECK(primal::same(r.v, g[4]));
        const aad::dual<double> p = eos_press(aad::dual<double>(g[4], 1.0), aad::dual<double>(g[2]), ph);   // GPa per g/cm^3
        CHECK(primal::close(r.d * 1e10 * p.d, 1.0, 1e-6));
    }}
}}

// float: the stopping test |d rho| < 1e-16 + 1e-11 |rho| lies below float resolution, so the iteration
// stops only when an iterate repeats exactly; otherwise it returns NaN after 100 iterations, as the
// original does when it does not converge. Where it returns a value, it is accurate.
TEST_CASE("eos_density: float returns NaN or a value within 1e-5") {{
    for (const auto& g : kGolden) {{
        if (std::isnan(g[4])) continue;
        const float r = eos_density(float(g[1]), float(g[2]), float(g[3]), int(g[0]));
        CHECK((std::isnan(r) || primal::close(r, g[4], 1e-5)));
    }}
}}
""")

# ------------------------------------------------------------------------------------------ eos_dTdm
d = strat(rows("dTdm.txt"), lambda r: int(r[0]), 10) + rows("dTdm_syn.txt")[::3]
write("eos_dTdm", "eos_dTdm",
      "Original: EOS::dTdm (Debye phases; the original also takes P,\n// which these phases do not use: column 4, not passed).", f"""
namespace {{
{table("kGolden", d, [0, 1, 2, 3, 4, 5, 6], "phase, m (g), r (cm), rho, P (microbar, unused), T (K), dT/dm (K/g)")}
}}  // namespace

TEST_CASE("eos_dTdm: bitwise equal to EOS::dTdm on double") {{
    int centre = 0;
    for (const auto& g : kGolden) {{
        CHECK(primal::same(eos_dTdm(g[1], g[2], g[3], g[5], int(g[0])), g[6]));
        centre += g[2] < 1 ? 1 : 0;
    }}
    CHECK(centre > 0);   // r < 1 cm: the centre branch returns 0
}}

TEST_CASE("eos_dTdm: dual<double> value bitwise, tangent in m equals dT/dm / m (linear in m)") {{
    for (const auto& g : kGolden) {{
        const aad::dual<double> r = eos_dTdm(aad::dual<double>(g[1], 1.0), aad::dual<double>(g[2]), aad::dual<double>(g[3]),
                                             aad::dual<double>(g[5]), int(g[0]));
        CHECK(primal::same(r.v, g[6]));
        CHECK(std::fabs(r.d - g[6] / g[1]) <= 1e-14 * std::fabs(g[6] / g[1]));
    }}
}}

// float: the two numerical partial derivatives inside are not meaningful in float (see eos_dP_fd); the
// float instantiation is compiled and checked for the sign of the gradient only.
TEST_CASE("eos_dTdm: float instantiation has the sign of the double result") {{
    for (const auto& g : kGolden) {{
        const float v = eos_dTdm(float(g[1]), float(g[2]), float(g[3]), float(g[5]), int(g[0]));
        CHECK(((v > 0) == (g[6] > 0) || v == 0));
    }}
}}
""")

# ------------------------------------------------------------------------------------------ hydro_rhs
d = strat([r for r in rows("rhs.txt") if r[12] == "0"], lambda r: (int(r[0]), int(r[1])), 9)
write("hydro_rhs", "hydro_rhs", "Originals: derivs_m3 (inside-out) and derivs_m2 (outside-in).", f"""
namespace {{
{table("kGolden", d, list(range(12)), "dir, phase, x, r, P, T, Mtot, rho_guess, dr/dx, dP/dx, dT/dx, density (the next guess)")}
}}  // namespace

TEST_CASE("hydro_rhs: bitwise equal to derivs_m3 / derivs_m2 on double") {{
    int dirs[2] = {{}};
    for (const auto& g : kGolden) {{
        const double y[3] = {{g[3], g[4], g[5]}};
        double dy[3];
        const double rho = hydro_rhs(g[2], y, g[6], g[7], int(g[0]), int(g[1]), dy);
        CHECK(primal::same(rho, g[11]));
        for (int i = 0; i < 3; i++) CHECK(primal::same(dy[i], g[8 + i]));
        dirs[g[0] > 0 ? 1 : 0]++;
    }}
    CHECK(dirs[0] > 0);
    CHECK(dirs[1] > 0);
}}

TEST_CASE("hydro_rhs: dual<double> values bitwise") {{
    for (const auto& g : kGolden) {{
        const aad::dual<double> y[3] = {{aad::dual<double>(g[3], 1.0), aad::dual<double>(g[4], 1e3), aad::dual<double>(g[5], 1e-3)}};
        aad::dual<double> dy[3];
        const aad::dual<double> rho = hydro_rhs(aad::dual<double>(g[2]), y, aad::dual<double>(g[6]), aad::dual<double>(g[7]), int(g[0]), int(g[1]), dy);
        CHECK(primal::same(rho.v, g[11]));
        for (int i = 0; i < 3; i++) CHECK(primal::same(dy[i].v, g[8 + i]));
    }}
}}

// float: the density inversion may not meet its 1e-11 stop in float (see eos_density), which makes the
// derivatives NaN, as a failed density does in the original; otherwise they keep about two digits.
TEST_CASE("hydro_rhs: float gives NaN or the order of magnitude") {{
    for (const auto& g : kGolden) {{
        const float y[3] = {{float(g[3]), float(g[4]), float(g[5])}};
        float dy[3];
        hydro_rhs(float(g[2]), y, float(g[6]), float(g[7]), int(g[0]), int(g[1]), dy);
        CHECK((std::isnan(dy[0]) || std::fabs(dy[0] - g[8]) <= 1e-3 * std::fabs(g[8])));
    }}
}}
""")

# ------------------------------------------------------------------------------------------ rkf45_step
d = strat([r for r in rows("rkf45_step.txt") if r[22] == "0"], lambda r: (int(r[0]), int(r[1])), 10)
write("rkf45_step", "rkf45_step",
      "Original: GSL's rkf45 step (gsl_odeiv2_step_apply) with MAGRATHEA's\n// derivs_m3 / derivs_m2, from states of MAGRATHEA's evolve loop (step clipped at the layer end as evolve does).", f"""
namespace {{
{table("kGolden", d, list(range(22)), "dir, phase, t, h, y[3], k1[3], Mtot, rho_guess | y1[3], err[3], dydt_out[3], last density")}
}}  // namespace

TEST_CASE("rkf45_step: bitwise equal to GSL's rkf45 step on double") {{
    for (const auto& g : kGolden) {{
        const double y[3] = {{g[4], g[5], g[6]}}, k1[3] = {{g[7], g[8], g[9]}};
        double y1[3], err[3], dout[3];
        const double rho = rkf45_step(g[2], g[3], y, k1, g[10], g[11], int(g[0]), int(g[1]), y1, err, dout);
        CHECK(primal::same(rho, g[21]));
        for (int i = 0; i < 3; i++) {{
            CHECK(primal::same(y1[i], g[12 + i]));
            CHECK(primal::same(err[i], g[15 + i]));
            CHECK(primal::same(dout[i], g[18 + i]));
        }}
    }}
}}

TEST_CASE("rkf45_step: dual<double> values bitwise") {{
    for (int k = 0; k < int(sizeof(kGolden) / sizeof(kGolden[0])); k += 7) {{
        const auto& g = kGolden[k];
        using D = aad::dual<double>;
        const D y[3] = {{D(g[4], 1.0), D(g[5]), D(g[6])}}, k1[3] = {{D(g[7]), D(g[8]), D(g[9])}};
        D y1[3], err[3], dout[3];
        const D rho = rkf45_step(D(g[2]), D(g[3], 1.0), y, k1, D(g[10]), D(g[11]), int(g[0]), int(g[1]), y1, err, dout);
        CHECK(primal::same(rho.v, g[21]));
        for (int i = 0; i < 3; i++) CHECK(primal::same(y1[i].v, g[12 + i]));
    }}
}}
""")

# ------------------------------------------------------------------------------------------ rkf45_hnew
d = spread(rows("rkf45_hnew.txt")[:-57], 40) + rows("rkf45_hnew.txt")[-57:]
write("rkf45_hnew", "rkf45_hnew",
      "Original: GSL's gsl_odeiv2_control_hadjust with\n// gsl_odeiv2_control_y_new(1e-15, eps_rel), on the replayed steps and on synthetic errors around the\n// thresholds r = 1.1 and r = 0.5 and the limits (last column: GSL's status -1 decrease, 0 none, 1 increase).", f"""
namespace {{
{table("kGolden", d, list(range(10)), "h, y[3], err[3], eps_rel, h_new, status")}
}}  // namespace

TEST_CASE("rkf45_hnew: bitwise equal to GSL's standard control on double") {{
    int status[3] = {{}};
    for (const auto& g : kGolden) {{
        const double y[3] = {{g[1], g[2], g[3]}}, err[3] = {{g[4], g[5], g[6]}};
        const double hn = rkf45_hnew(g[0], y, err, g[7]);
        CHECK(primal::same(hn, g[8]));
        CHECK((hn < g[0]) == (g[9] < 0));   // a decrease is a rejection
        status[int(g[9]) + 1]++;
    }}
    for (int s = 0; s < 3; s++) CHECK(status[s] > 0);
}}

TEST_CASE("rkf45_hnew: dual<double> value bitwise, d h_new / d h = h_new / h") {{
    for (const auto& g : kGolden) {{
        using D = aad::dual<double>;
        const D y[3] = {{D(g[1]), D(g[2]), D(g[3])}}, err[3] = {{D(g[4]), D(g[5]), D(g[6])}};
        const D hn = rkf45_hnew(D(g[0], 1.0), y, err, D(g[7]));
        CHECK(primal::same(hn.v, g[8]));
        CHECK(primal::close(hn.d, g[8] / g[0], 1e-15));
    }}
}}

TEST_CASE("rkf45_hnew: float within 1e-5 away from the thresholds r = 0.5, 1.1") {{
    for (const auto& g : kGolden) {{
        const float y[3] = {{float(g[1]), float(g[2]), float(g[3])}}, err[3] = {{float(g[4]), float(g[5]), float(g[6])}};
        const double ratio = g[8] / g[0];
        double rmax = 0;
        for (int i = 0; i < 3; i++) rmax = std::max(rmax, std::fabs(g[4 + i]) / (g[7] * std::fabs(g[1 + i]) + 1e-15));
        if (std::fabs(rmax - 0.5) < 1e-6 || std::fabs(rmax - 1.1) < 1e-6) continue;   // float may take the other branch
        CHECK(std::fabs(rkf45_hnew(float(g[0]), y, err, float(g[7])) / float(g[0]) - ratio) <= 1e-5 * ratio);
    }}
}}
""")

# ------------------------------------------------------------------------------------------ evolve_step
E = [l.replace("|", " ").split() for l in (G / "evolve_step.txt").read_text().splitlines() if l.strip()]
final = [r for r in E if r[7] == r[16]]
big = [r for k, r in enumerate(E) if k % 10 == 5]
normal = [r for k, r in enumerate(E) if k % 10 not in (0, 5)]
d = strat(normal, lambda r: (int(r[0]), int(r[11])), 10) + spread(final, 12) + spread(big, 12)
write("evolve_step", "evolve_step",
      "Original: GSL's gsl_odeiv2_evolve_apply (rkf45, control_y(1e-15,\n// eps_rel)) with MAGRATHEA's derivs_m3 / derivs_m2, replayed from states of MAGRATHEA's evolve loop: with\n// the start derivative computed (fresh evolve) and reused (count > 0), with the interval ending inside\n// the step (final-step clip) and with an 8x step (rejections and retries).", f"""
namespace {{
{table("kGolden", d, list(range(25)), "dir, phase, t0, h, y0[3], t1, dydt_in[3], reuse, rho_guess, Mtot, eps_rel | status, t, h_next, y[3], dydt_out[3], density")}
}}  // namespace

TEST_CASE("evolve_step: bitwise equal to gsl_odeiv2_evolve_apply on double") {{
    int finals = 0, reuses = 0;
    for (const auto& g : kGolden) {{
        const double y0[3] = {{g[4], g[5], g[6]}}, din[3] = {{g[8], g[9], g[10]}};
        double y[3], d[3], th[2];
        int status = -1;
        const double rho = evolve_step(g[2], y0, g[3], g[7], din, int(g[11]), g[12], g[13], g[14], int(g[0]), int(g[1]), y, d, th, status);
        CHECK(status == int(g[15]));
        CHECK(primal::same(th[0], g[16]));
        CHECK(primal::same(th[1], g[17]));
        for (int i = 0; i < 3; i++) {{
            CHECK(primal::same(y[i], g[18 + i]));
            CHECK(primal::same(d[i], g[21 + i]));
        }}
        CHECK(primal::same(rho, g[24]));
        finals += th[0] == g[7] ? 1 : 0;
        reuses += int(g[11]);
    }}
    CHECK(finals > 0);   // final-step clip
    CHECK(reuses > 0);   // reused start derivative
}}

TEST_CASE("evolve_step: dual<double> values bitwise") {{
    using D = aad::dual<double>;
    for (int k = 0; k < int(sizeof(kGolden) / sizeof(kGolden[0])); k += 9) {{
        const auto& g = kGolden[k];
        const D y0[3] = {{D(g[4], 1.0), D(g[5]), D(g[6])}}, din[3] = {{D(g[8]), D(g[9]), D(g[10])}};
        D y[3], d[3], th[2];
        int status = -1;
        evolve_step(D(g[2]), y0, D(g[3], 1.0), D(g[7]), din, int(g[11]), D(g[12]), D(g[13]), D(g[14]), int(g[0]), int(g[1]), y, d, th, status);
        CHECK(status == int(g[15]));
        CHECK(primal::same(th[0].v, g[16]));
        for (int i = 0; i < 3; i++) CHECK(primal::same(y[i].v, g[18 + i]));
    }}
}}
""")

# ------------------------------------------------------------------------------------------ integrate_layer
L = rows("layer.txt")
pairs = []
for k in range(len(L) - 1):
    if L[k][0] == "S" and L[k + 1][0] == "E":
        pairs.append(L[k][1:] + L[k + 1][1:])
pairs = [r for r in pairs if r[13] == r[9]]   # the layer reached its end mass (not the P >= 1e15 stop)
d = strat(pairs, lambda r: (int(r[0]), int(r[1]), r[12]), 8)
write("integrate_layer", "integrate_layer",
      "Original: one pass of the layer loop of the two-sided\n// hydro constructor (gsl_odeiv2_evolve_apply, phase-boundary step halving with\n// gsl_odeiv2_evolve_apply_fixed_step, final-step clipping), start and end states recorded around the loop.",
      f"""
namespace {{
{table("kGolden", d, list(range(21)), "dir, layer, phase0, m0, r0, P0, T0, h0, rho0, m_end, Mtot, P_stop, ode_tol | m, r, P, T, h, previous grid M, P, T")}
}}  // namespace

bool bitwise(const double* out, const double* g) {{
    for (int i = 0; i < 8; i++)
        if (!primal::same(out[i], g[i])) return false;
    return true;
}}

TEST_CASE("integrate_layer: equal to MAGRATHEA's layer loop within the ODE tolerance") {{
    int kinds[2][2] = {{}}, exact = 0, moved = 0;
    for (const auto& g : kGolden) {{
        const double y0[3] = {{g[4], g[5], g[6]}};
        double out[8];
        integrate_layer(g[3], y0, g[7], g[8], g[9], g[10], g[11], g[12], int(g[0]), int(g[1]), int(g[2]), out);
        kinds[g[0] > 0 ? 1 : 0][int(g[1])]++;
        if (int(g[1]) == 0) {{
            CHECK(bitwise(out, &g[13]));   // one phase: MAGRATHEA's path exactly
            exact++;
            continue;
        }}
        // mantle: every switch sits on the phase boundary instead of MAGRATHEA's step grid
        CHECK(primal::same(out[0], g[13]));
        for (int i = 1; i < 4; i++) CHECK(std::fabs(out[i] - g[13 + i]) <= 50 * g[12] * std::fabs(g[13 + i]));
        moved += bitwise(out, &g[13]) ? 0 : 1;
    }}
    CHECK(kinds[0][0] > 0);   // outside-in core
    CHECK(kinds[0][1] > 0);   // outside-in mantle
    CHECK(kinds[1][0] > 0);   // inside-out core
    CHECK(kinds[1][1] > 0);   // inside-out mantle (fitting mass above the core-mantle boundary)
    CHECK(exact > 0);
    CHECK(moved > 0);
}}

TEST_CASE("integrate_layer: dual<double> values bitwise equal to double") {{
    using D = aad::dual<double>;
    for (int k : {{0, int(sizeof(kGolden) / sizeof(kGolden[0])) - 1}}) {{
        const auto& g = kGolden[k];
        const double y0[3] = {{g[4], g[5], g[6]}};
        double out[8];
        integrate_layer(g[3], y0, g[7], g[8], g[9], g[10], g[11], g[12], int(g[0]), int(g[1]), int(g[2]), out);
        const D y0d[3] = {{D(g[4], 1.0), D(g[5]), D(g[6])}};
        D outd[8];
        integrate_layer(D(g[3]), y0d, D(g[7]), D(g[8]), D(g[9], 1.0), D(g[10]), D(g[11]), D(g[12]), int(g[0]), int(g[1]), int(g[2]), outd);
        for (int i = 0; i < 8; i++) CHECK(primal::same(outd[i].v, out[i]));
    }}
}}
""", result="""// Result on double: layers without a phase change (the core layers here) are bitwise equal: the
// operation order of the original is preserved. Where the phase changes (the mantle), MAGRATHEA switches
// the equation of state at the end of the step that crosses the boundary (after halving it to at most
// M_earth * ode_tol); this function cuts that step at the boundary itself. The switch moves by less than
// one such step, and the step sequence after it changes, so the end state differs at the level of the
// integration tolerance: observed max relative difference in r, P, T of 1.7e-12 at ode_tol 1e-12 and
// 9.6e-11 at 1e-10 over 1,228 recorded layers; the test allows 50 * ode_tol. The end mass is the same;
// the last step size and the previous grid point follow the new step sequence and are not compared.
// Excluded: 4 layers of far-from-root trial states that stop at P >= 1e15 microbar before their end mass
// (where that stop falls depends on the step grid).""")

# ------------------------------------------------------------------------------------------ shot_residual
fe = [r for r in rows("fitting_error.txt") if r[13] == "0"]
tight = [r for r in fe if r[7] == "9.9999999999999998e-13"]
dflt = [r for r in fe if r[7] != "9.9999999999999998e-13"]
shift = [r for r in dflt if abs(float(r[4]) - 0.2) < 1e-12]
d = spread(tight, 30) + spread([r for r in dflt if r not in shift], 10) + spread(shift, 4)
d = [r[:9] + r[9:12] for r in d] + [r[:12] for r in rows("fitting_error_syn.txt") if r[12] == "0"]
write("shot_residual", "shot_residual",
      "Original: fitting_error (two-sided hydro constructor) with the\n// fitting mass of fitting_method; includes trial points of the multiroot solver, points with the\n// fitting mass moved off the core-mantle boundary (core fraction 0.2), and trial points far from the\n// root where a branch stops short of the fitting mass (the extrapolation corrections).", f"""
namespace {{
{table("kGolden", d, list(range(12)), "Rp (cm), Pc (microbar), Tc (K), M (M_earth), fc, Tsurf, P0, ode_tol, Mfit (information), F[3]")}
}}  // namespace

TEST_CASE("shot_residual: equal to fitting_error within the ODE tolerance") {{
    for (const auto& g : kGolden) {{
        double F[3];
        shot_residual(g[0], g[1], g[2], g[3], g[4], g[5], g[6], g[7], F);
        // the outside-in branch stopped at P >= 1e15 microbar (radius collapse): F0 < -1, F1 = -1 + O(1e-6)
        const bool collapsed = g[9] < -1.0;
        for (int i = 0; i < 3; i++) {{
            const double tol = collapsed ? 2e-6 : 50 * g[7] * std::max(1.0, std::fabs(g[9 + i]));
            CHECK(std::fabs(F[i] - g[9 + i]) <= tol);
        }}
    }}
}}

TEST_CASE("shot_residual: dual<double> values bitwise equal to double") {{
    using D = aad::dual<double>;
    for (int k : {{0, 35}}) {{
        const auto& g = kGolden[k];
        double F[3];
        shot_residual(g[0], g[1], g[2], g[3], g[4], g[5], g[6], g[7], F);
        D Fd[3];
        shot_residual(D(g[0]), D(g[1]), D(g[2]), D(g[3], 1.0), D(g[4]), D(g[5]), D(g[6]), D(g[7]), Fd);
        for (int i = 0; i < 3; i++) {{
            CHECK(primal::same(Fd[i].v, F[i]));
            CHECK(std::isfinite(Fd[i].d));
        }}
    }}
}}
""", result="""// Result on double: not bitwise. MAGRATHEA switches the equation of state at the end of the step that
// crosses a mantle phase boundary; this function (through integrate_layer) cuts that step at the
// boundary. F then differs at the level of the integration tolerance: observed max |dF| over 408 recorded
// shots 3.6e-9 (a far trial point at ode_tol 1e-10); the test allows 50 * ode_tol * max(1, |F|). Trial
// points whose outside-in branch collapses (P >= 1e15 microbar before the fitting mass, F0 < -1) stop on
// a step that depends on the step grid: observed |dF| up to 1.2e-6, allowed 2e-6.""")

# ------------------------------------------------------------------------------------------ mode8_loglik
d = rows("mode8.txt")
write("mode8_loglik", "mode8_loglik",
      "Original: the likelihood of log_likelihood (Mode 8) with the\n// TRAPPIST-1 f priors M = 1.039 +- 0.031, R = 1.045 +- 0.013 (radius from the model it solved).", f"""
namespace {{
{table("kGolden", d, [0, 1, 2, 3], "M (M_earth), core fraction (information), R (R_earth), ln L")}
constexpr double Mobs = 1.039, sM = 0.031, Robs = 1.045, sR = 0.013;
}}  // namespace

TEST_CASE("mode8_loglik: bitwise equal to log_likelihood on double") {{
    for (const auto& g : kGolden) CHECK(primal::same(mode8_loglik(g[0], g[2], Mobs, sM, Robs, sR), g[3]));
}}

TEST_CASE("mode8_loglik: dual<double> value bitwise, analytic tangents") {{
    using D = aad::dual<double>;
    for (const auto& g : kGolden) {{
        const D lm = mode8_loglik(D(g[0], 1.0), D(g[2]), D(Mobs), D(sM), D(Robs), D(sR));
        const D lr = mode8_loglik(D(g[0]), D(g[2], 1.0), D(Mobs), D(sM), D(Robs), D(sR));
        CHECK(primal::same(lm.v, g[3]));
        CHECK(primal::close(lm.d, -(g[0] - Mobs) / (sM * sM), 1e-14));
        CHECK(primal::close(lr.d, -(g[2] - Robs) / (sR * sR), 1e-14));
    }}
}}

TEST_CASE("mode8_loglik: float within 1e-5") {{
    for (const auto& g : kGolden)
        CHECK(primal::close(mode8_loglik(float(g[0]), float(g[2]), float(Mobs), float(sM), float(Robs), float(sR)), g[3], 1e-5));
}}
""")
