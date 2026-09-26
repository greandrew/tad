// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// State function (DESIGN §4): u[0..n*n-1] are in-out slots; west, east, south, north, f are pure input arrays.
// The in-place Gauss-Seidel state is SSA-renamed per sweep: U[s][k] is cell k after s sweeps (U[0] = snapshot of u).
// West/south neighbours already hold this sweep's value (U[s + 1]), east/north the previous one (U[s]).
// The neighbour selects (c > 0) etc. depend only on loop indices (control integers), not on values: no recorded bool.
// h2 = 1/(n+1)^2 is not differentiated (R7).
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: u[k] snapshotted into U[0][k] before update (R6); U[s][k] stored per sweep (R5); uw[s][k] stored per iteration (R5); ue[s][k] stored per iteration (R5); us[s][k] stored per iteration (R5); un[s][k] stored per iteration (R5)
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
                uw[s][k] = +((c > 0) ? U[s + 1][k - 1] : west[r]);
                ue[s][k] = +((c < n - 1) ? U[s][k + 1] : east[r]);
                us[s][k] = +((r > 0) ? U[s + 1][k - n] : south[c]);
                un[s][k] = +((r < n - 1) ? U[s][k + n] : north[c]);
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
                adj(un[s][k]) = +((r < n - 1) ? U[s][k + n] : north[c]);
                adj(us[s][k]) = +((r > 0) ? U[s + 1][k - n] : south[c]);
                adj(ue[s][k]) = +((c < n - 1) ? U[s][k + 1] : east[r]);
                adj(uw[s][k]) = +((c > 0) ? U[s + 1][k - 1] : west[r]);
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) {
        adj(U[0][k]) = +u[k];
    }
}
