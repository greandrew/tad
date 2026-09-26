// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// State function (DESIGN §4 array parameters): u[0..n*n-1] are in-out slots (each read before it is written); west, east,
// south, north, f are pure-input arrays. U[s][k] is cell k after s sweeps: the Gauss-Seidel in-place reads of u (west/south
// neighbours already swept, east/north not yet) are reads of U[s + 1] and U[s]; u is snapshotted into U[0] and written once.
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 (stmt 0) plain T constant (R7), live; u snapshotted into U[0][k] before update (R6), read only in its snapshot and written once (stmt 7); U[s][k] stored per sweep (R5); uw[s][k], ue[s][k], us[s][k], un[s][k] stored per iteration (R5); bw[s][k], be[s][k], bs[s][k], bn[s][k] recorded per iteration (R4, R5); update linear, no partial needs a stored value
    // ARGS: u private; west private; east private; south private; north private; f private
    // ---- forward sweep ----
    const T h2 = T(1) / T((n + 1) * (n + 1));
    aad::ad<T> U[K + 1][n * n];
    aad::ad<T> uw[K][n * n];
    aad::ad<T> ue[K][n * n];
    aad::ad<T> us[K][n * n];
    aad::ad<T> un[K][n * n];
    bool bw[K][n * n];
    bool be[K][n * n];
    bool bs[K][n * n];
    bool bn[K][n * n];
    for (int k = 0; k < n * n; ++k) { U[0][k] = +u[k]; }
    for (int s = 0; s < K; ++s) {
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) {
                const int k = r * n + c;
                bw[s][k] = (c > 0);
                if (bw[s][k]) { uw[s][k] = +U[s + 1][k - 1]; } else { uw[s][k] = +west[r]; }
                be[s][k] = (c < n - 1);
                if (be[s][k]) { ue[s][k] = +U[s][k + 1]; } else { ue[s][k] = +east[r]; }
                bs[s][k] = (r > 0);
                if (bs[s][k]) { us[s][k] = +U[s + 1][k - n]; } else { us[s][k] = +south[c]; }
                bn[s][k] = (r < n - 1);
                if (bn[s][k]) { un[s][k] = +U[s][k + n]; } else { un[s][k] = +north[c]; }
                U[s + 1][k] = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k]);
            }
        }
    }
    for (int k = 0; k < n * n; ++k) { u[k] = +U[K][k]; }
    // ---- reverse sweep ----
    for (int k = n * n - 1; k >= 0; --k) { adj(u[k]) = +U[K][k]; }
    for (int s = K - 1; s >= 0; --s) {
        for (int r = n - 1; r >= 0; --r) {
            for (int c = n - 1; c >= 0; --c) {
                const int k = r * n + c;
                adj(U[s + 1][k]) = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k]);
                if (bn[s][k]) { adj(un[s][k]) = +U[s][k + n]; } else { adj(un[s][k]) = +north[c]; }
                if (bs[s][k]) { adj(us[s][k]) = +U[s + 1][k - n]; } else { adj(us[s][k]) = +south[c]; }
                if (be[s][k]) { adj(ue[s][k]) = +U[s][k + 1]; } else { adj(ue[s][k]) = +east[r]; }
                if (bw[s][k]) { adj(uw[s][k]) = +U[s + 1][k - 1]; } else { adj(uw[s][k]) = +west[r]; }
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) { adj(U[0][k]) = +u[k]; }
}
