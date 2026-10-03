// retry_probe — candidate hidden-test points that reach the non-finite retry paths (experimenter code,
// study/tierC/stageB). Built against the event-counting copy of the forward headers
// (grad/instrument_counts.py <repo> build/instrB): tierc_cnt = {evolve EBADFUNC, layer halving retry,
// fixed-step EBADFUNC, rkf45 stage density not finite, shot extrap in, shot extrap out}.
#include <aad/aad.hpp>
#include "src/forward/tierC/evolve_step.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include <cstdio>
#include <cstring>
#include <initializer_list>

static void reset() { std::memset(tierc_cnt, 0, sizeof tierc_cnt); }
static void counts(const char* what) {
    std::printf("%-44s counts:", what);
    for (int k = 0; k < 6; k++) std::printf(" %ld", tierc_cnt[k]);
    std::printf("\n");
}

int main() {
    const double Mtot = 6.2051158e27;   // Rice's median planet (1.039 M_earth)
    // Ice Ih near the surface, inside-out: a step long enough that a stage reaches P < 0 (density NaN)
    const double m0 = 6.201322752325966e27, r0 = 664180182.9308877, P0 = 640810435.52756405, T0 = 218;   // 0.064 GPa
    for (double h : {1e23, 2e24, 4e24, 8e24}) {
        reset();
        double y0[3] = {r0, P0, T0}, k1[3], y[3], d[3], t, hn;
        const double rho = hydro_rhs(m0, y0, Mtot, 0.921, 1, 7, k1);
        int status = -1;
        const double g = evolve_step(m0, y0, h, 1.01 * Mtot, k1, 1, rho, Mtot, 1e-12, 1, 7, y, d, t, hn, status);
        char buf[96];
        std::snprintf(buf, sizeof buf, "evolve_step in/7 P %.3g h %.0e", P0, h);
        counts(buf);
        std::printf("   status %d  y %.6g %.6g %.6g  t-m0 %.3g  dydt_out %.3g %.3g %.3g  rho %.6g  h_next %.3g\n", status, y[0], y[1],
                    y[2], t - m0, d[0], d[1], d[2], g, hn);
    }
    // integrate_layer inside-out through the Ice Ih surface layer to the surface pressure, first step long
    for (double h0 : {1e23, 2e24, 4e24, 8e24}) {
        reset();
        const double y0[3] = {r0, P0, T0};
        double out[4], ctl[4];
        integrate_layer(m0, y0, h0, 0.921, 1.01 * Mtot, Mtot, 1e5, 1e-12, 1, 2, 7, out, ctl);
        char buf[96];
        std::snprintf(buf, sizeof buf, "integrate_layer in/Ih to P0, h0 %.0e", h0);
        counts(buf);
        std::printf("   out m-m0 %.6g r %.9g P %.6g T %.6g\n", out[0] - m0, out[1], out[2], out[3]);
    }
    // from deeper (Ice VII at 4.1 GPa) inside-out to the surface: VII -> VI (curve) -> Dummy -> Ih -> P0
    {
        reset();
        const double y0[3] = {635199528.60619032, 41391960505.754204, 246.42811694264458};
        double out[4], ctl[4];
        integrate_layer(5.9781241000091534e27, y0, 1e23, 1.678521030960207, Mtot, Mtot, 1e5, 1e-12, 1, 2, 10, out, ctl);
        counts("integrate_layer in/VII->surface");
        std::printf("   out m %.9g r %.9g P %.6g T %.6g\n", out[0], out[1], out[2], out[3]);
    }
    return 0;
}
