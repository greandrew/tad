// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// State function (DESIGN §4 array parameters): u[0..n*n-1] are in-out slots (each read before it is written),
// west/east/south/north[0..n-1] and f[0..n*n-1] pure inputs; h2 is an R7 constant. The forward's in-place grid is
// SSA-renamed per sweep: U[s][k] is cell k after s sweeps, so the Gauss-Seidel west/south neighbours read U[s+1] and
// the east/north neighbours read U[s]. The forward's index selects depend on the cell (r, c) only, never on values or
// on the sweep, so they are recorded once per cell in bw/be/bs/bn (R4) and read by every sweep in both directions.
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: bw[k], be[k], bs[k], bn[k] recorded once per cell (R4; index-only predicates, identical in every sweep); U[0][k] snapshot of u[k] before its update (R6); U[s][k] stored per sweep (R5); uw[s][k], ue[s][k], us[s][k], un[s][k] stored per iteration (R5); u[k] written once from U[K][k] (R6)
    // ARGS: u private; west private; east private; south private; north private; f private
    // ---- forward sweep ----
    const T h2 = T(1) / T((n + 1) * (n + 1));
    bool bw[n * n];
    bool be[n * n];
    bool bs[n * n];
    bool bn[n * n];
    aad::ad<T> U[K + 1][n * n];
    aad::ad<T> uw[K][n * n];
    aad::ad<T> ue[K][n * n];
    aad::ad<T> us[K][n * n];
    aad::ad<T> un[K][n * n];
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) {
            const int k = r * n + c;
            bw[k] = (c > 0);
            be[k] = (c < n - 1);
            bs[k] = (r > 0);
            bn[k] = (r < n - 1);
        }
    }
    for (int k = 0; k < n * n; ++k) {
        U[0][k] = +u[k];
    }
    for (int s = 0; s < K; ++s) {
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) {
                const int k = r * n + c;
                if (bw[k]) { uw[s][k] = +U[s + 1][k - 1]; } else { uw[s][k] = +west[r]; }
                if (be[k]) { ue[s][k] = +U[s][k + 1]; } else { ue[s][k] = +east[r]; }
                if (bs[k]) { us[s][k] = +U[s + 1][k - n]; } else { us[s][k] = +south[c]; }
                if (bn[k]) { un[s][k] = +U[s][k + n]; } else { un[s][k] = +north[c]; }
                U[s + 1][k] = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k]);
            }
        }
    }
    for (int k = 0; k < n * n; ++k) {
        u[k] = +U[K][k];
    }
    // ---- reverse sweep ----
    for (int k = n * n - 1; k >= 0; --k) {
        adj(u[k]) = +U[K][k];
    }
    for (int s = K - 1; s >= 0; --s) {
        for (int r = n - 1; r >= 0; --r) {
            for (int c = n - 1; c >= 0; --c) {
                const int k = r * n + c;
                adj(U[s + 1][k]) = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k]);
                if (bn[k]) { adj(un[s][k]) = +U[s][k + n]; } else { adj(un[s][k]) = +north[c]; }
                if (bs[k]) { adj(us[s][k]) = +U[s + 1][k - n]; } else { adj(us[s][k]) = +south[c]; }
                if (be[k]) { adj(ue[s][k]) = +U[s][k + 1]; } else { adj(ue[s][k]) = +east[r]; }
                if (bw[k]) { adj(uw[s][k]) = +U[s + 1][k - 1]; } else { adj(uw[s][k]) = +west[r]; }
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) {
        adj(U[0][k]) = +u[k];
    }
}
