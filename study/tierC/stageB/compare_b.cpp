// compare_b — the extracted Stage B functions against golden_b's rows of unmodified MAGRATHEA (experimenter code,
// study/tierC/stageB). Header-only: builds against the repository's headers, no MAGRATHEA link.
//   compare_b <golden dir>
// Prints, per function, the rows compared, how many are bitwise equal, and the largest relative deviation.
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_press.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/forward/tierC/shot_residual.hpp"
#include "src/forward/tierC/magrathea_params.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {
std::vector<std::vector<double>> rows(const std::string& path) {
    std::vector<std::vector<double>> r;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        for (char& c : line)
            if (c == '|') c = ' ';
        std::istringstream is(line);
        std::vector<double> v;
        double x;
        while (is >> x) v.push_back(x);
        if (!v.empty()) r.push_back(v);
    }
    return r;
}
double rel(double a, double b) { return a == b ? 0.0 : std::fabs(a - b) / std::max(std::fabs(b), 1e-300); }
struct Stat {
    const char* name;
    int n = 0, bitwise = 0;
    double worst = 0;
    void add(double a, double b) {
        n++;
        if (a == b || (std::isnan(a) && std::isnan(b))) bitwise++;
        else worst = std::max(worst, rel(a, b));
    }
    void print() const { std::printf("%-26s rows %4d  bitwise %4d  max rel %.2e\n", name, n, bitwise, worst); }
};
}  // namespace

int main(int argc, char** argv) {
    const std::string d = argc > 1 ? argv[1] : ".";
    using D = aad::dual<double>;
    Stat sp{"eos_press"}, sd0{"eos_dP rho (vs central)"}, sd0t{"eos_dP rho (vs dual)"}, sd1{"eos_dP T (vs central)"},
        sn{"eos_density"}, st{"eos_dTdm (type 9)"}, sr{"hydro_rhs dr,dP"}, srT{"hydro_rhs dT"}, srho{"hydro_rhs rho"},
        sl{"integrate_layer (r,P,T)"}, ss{"shot_residual F"}, sph{"magrathea_find_phase"};
    for (auto& g : rows(d + "/press.txt")) sp.add(eos_press(g[1], g[2], int(g[0])), g[3]);
    for (auto& g : rows(d + "/dP.txt")) {
        const int id = int(g[0]), wrt = int(g[3]);
        const double v = eos_dP(g[1], g[2], id, wrt);
        if (wrt == 0) {
            sd0.add(v, g[4]);
            sd0t.add(v, eos_press(D(g[1], 1.0), D(g[2]), id).d);
        } else {
            sd1.add(v, g[4]);
        }
    }
    for (auto& g : rows(d + "/density.txt")) sn.add(eos_density(g[1], g[2], g[3], int(g[0])), g[4]);
    for (auto& g : rows(d + "/dTdm.txt")) st.add(eos_dTdm(g[1], g[2], g[3], g[5], int(g[0])), g[6]);
    for (auto& g : rows(d + "/rhs.txt")) {
        const double y[3] = {g[3], g[4], g[5]};
        double dy[3];
        const double rho = hydro_rhs(g[2], y, g[6], g[7], int(g[0]), int(g[1]), dy);
        sr.add(dy[0], g[8]);
        sr.add(dy[1], g[9]);
        srT.add(dy[2] == 0 ? 0.0 : dy[2], g[10] == 0 ? 0.0 : g[10]);   // -0 vs +0 for the isothermal phases
        srho.add(rho, g[11]);
        sph.add(magrathea_find_phase(2, g[4], g[5]), g[1]);
    }
    double layer_worst_tol = 0;
    for (auto& g : rows(d + "/layer.txt")) {
        // dir layer ph0 m0 r0 P0 T0 h0 rho0 m_end Mtot P_stop tol | m r P T
        const int layer = int(g[1]);
        const int ph0 = int(g[2]) >= 0 ? int(g[2]) : magrathea_find_phase(layer, g[5], g[6]);
        const double y0[3] = {g[4], g[5], g[6]};
        double out[4], ctl[4];
        integrate_layer(g[3], y0, g[7], g[8], g[9], g[10], g[11], g[12], int(g[0]), layer, ph0, out, ctl);
        for (int i = 1; i < 4; i++) {
            sl.add(out[i], g[13 + i]);
            layer_worst_tol = std::max(layer_worst_tol, rel(out[i], g[13 + i]) / g[12]);
        }
    }
    double shot_worst_tol = 0;
    for (auto& g : rows(d + "/shot.txt")) {
        double F[3];
        shot_residual(g[0], g[1], g[2], g[3], g[4], g[5], g[6], g[7], g[8], F);
        for (int i = 0; i < 3; i++) {
            ss.add(F[i], g[9 + i]);
            shot_worst_tol = std::max(shot_worst_tol, std::fabs(F[i] - g[9 + i]) / (g[8] * std::max(1.0, std::fabs(g[9 + i]))));
        }
    }
    for (const Stat* s : {&sp, &sd0, &sd0t, &sd1, &sn, &st, &sr, &srT, &srho, &sph, &sl, &ss}) s->print();
    std::printf("integrate_layer: max rel / ode_tol %.2f; shot_residual: max |dF| / (ode_tol max(1,|F|)) %.2f\n", layer_worst_tol,
                shot_worst_tol);
}
