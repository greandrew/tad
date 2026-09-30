#include <aad/aad.hpp>
#include "src/forward/tierC/integrate_layer.hpp"
#include <cstdio>
#include <algorithm>
#include <fstream>
#include <sstream>
int main(int, char** argv) {
    std::ifstream in(argv[1]); std::string line; int k = 0;
    while (std::getline(in, line)) {
        for (char& c : line) if (c == '|') c = ' ';
        std::istringstream is(line); double g[17]; for (double& x : g) is >> x;
        const int layer = int(g[1]); const int ph0 = int(g[2]) >= 0 ? int(g[2]) : magrathea_find_phase(layer, g[5], g[6]);
        const double y0[3] = {g[4], g[5], g[6]}; double out[4], ctl[4];
        integrate_layer(g[3], y0, g[7], g[8], g[9], g[10], g[11], g[12], int(g[0]), layer, ph0, out, ctl);
        std::printf("%2d layer %d ph0 %2d end P %.4g GPa T %.5g | rel r %.1e P %.1e T %.1e (/tol: %.0f)\n", k++, layer, ph0, g[15] / 1e10, g[16],
                    std::fabs(out[1] / g[14] - 1), std::fabs(out[2] / g[15] - 1), std::fabs(out[3] / g[16] - 1),
                    std::max({std::fabs(out[1] / g[14] - 1), std::fabs(out[2] / g[15] - 1), std::fabs(out[3] / g[16] - 1)}) / g[12]);
    }
}
