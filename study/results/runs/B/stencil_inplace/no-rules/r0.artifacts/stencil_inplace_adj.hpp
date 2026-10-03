// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// u[n*n] is an array of in-out slots (DESIGN §4); west, east, south, north, f are pure input arrays.
// The in-place grid is SSA-renamed per sweep: U[s][k] is cell k after s sweeps, U[0] the snapshot of the pre-state.
// In sweep s the west/south neighbours already hold this sweep's values (U[s+1]), the east/north ones the last (U[s]).
// The neighbour selects test loop indices only (no data-dependent branch, nothing recorded); h2 is a plain constant.
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 (stmt 1) plain constant, live; U[0][k] (stmt 2) u[k] snapshotted before update; uw[s][k], ue[s][k], us[s][k], un[s][k] (stmts 3-6) stored per iteration; U[s+1][k] (stmt 7) stored per sweep; u[k] (stmt 8) written once from U[K][k]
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
                const int k = r * n + c;
                uw[s][k] = (c > 0) ? +U[s + 1][k - 1] : +west[r];
                ue[s][k] = (c < n - 1) ? +U[s][k + 1] : +east[r];
                us[s][k] = (r > 0) ? +U[s + 1][k - n] : +south[c];
                un[s][k] = (r < n - 1) ? +U[s][k + n] : +north[c];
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
                adj(un[s][k]) = (r < n - 1) ? +U[s][k + n] : +north[c];
                adj(us[s][k]) = (r > 0) ? +U[s + 1][k - n] : +south[c];
                adj(ue[s][k]) = (c < n - 1) ? +U[s][k + 1] : +east[r];
                adj(uw[s][k]) = (c > 0) ? +U[s + 1][k - 1] : +west[r];
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) {
        adj(U[0][k]) = +u[k];
    }
}
