// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// State function (DESIGN §4 in-out): u[0..n*n-1] are in-out slots; west, east, south, north, f are pure input arrays.
// The in-place grid is SSA-renamed per sweep: U[s][k] is cell k after s sweeps, U[0] the snapshot of u (R5, R6).
// The neighbour selects depend only on the loop indices r, c (control integers), so they are evaluated as in the
// forward in both sweeps; the cell index k = r * n + c is written inline. h2 is a plain T constant (R7).
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 (stmt 1) live; u[k] snapshotted into U[0][k] before update (R6); U[s][k] stored per sweep (R5); uw[s][k] stored per iteration (R5); ue[s][k] stored per iteration (R5); us[s][k] stored per iteration (R5); un[s][k] stored per iteration (R5)
    // ARGS: u private; west private; east private; south private; north private; f private
    // ---- forward sweep ----
    const T h2 = T(1) / T((n + 1) * (n + 1));
    aad::ad<T> U[K + 1][n * n];
    aad::ad<T> uw[K][n * n];
    aad::ad<T> ue[K][n * n];
    aad::ad<T> us[K][n * n];
    aad::ad<T> un[K][n * n];
    for (int k = 0; k < n * n; ++k) {
        U[0][k] = +u[k];
    }
    for (int s = 0; s < K; ++s) {
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) {
                if (c > 0) { uw[s][r * n + c] = +U[s + 1][r * n + c - 1]; } else { uw[s][r * n + c] = +west[r]; }
                if (c < n - 1) { ue[s][r * n + c] = +U[s][r * n + c + 1]; } else { ue[s][r * n + c] = +east[r]; }
                if (r > 0) { us[s][r * n + c] = +U[s + 1][r * n + c - n]; } else { us[s][r * n + c] = +south[c]; }
                if (r < n - 1) { un[s][r * n + c] = +U[s][r * n + c + n]; } else { un[s][r * n + c] = +north[c]; }
                U[s + 1][r * n + c] = T(0.25) * (uw[s][r * n + c] + ue[s][r * n + c] + us[s][r * n + c] + un[s][r * n + c] - h2 * f[r * n + c]);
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
                adj(U[s + 1][r * n + c]) = T(0.25) * (uw[s][r * n + c] + ue[s][r * n + c] + us[s][r * n + c] + un[s][r * n + c] - h2 * f[r * n + c]);
                if (r < n - 1) { adj(un[s][r * n + c]) = +U[s][r * n + c + n]; } else { adj(un[s][r * n + c]) = +north[c]; }
                if (r > 0) { adj(us[s][r * n + c]) = +U[s + 1][r * n + c - n]; } else { adj(us[s][r * n + c]) = +south[c]; }
                if (c < n - 1) { adj(ue[s][r * n + c]) = +U[s][r * n + c + 1]; } else { adj(ue[s][r * n + c]) = +east[r]; }
                if (c > 0) { adj(uw[s][r * n + c]) = +U[s + 1][r * n + c - 1]; } else { adj(uw[s][r * n + c]) = +west[r]; }
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) {
        adj(U[0][k]) = +u[k];
    }
}
