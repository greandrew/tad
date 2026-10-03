// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace.
// State function (DESIGN §4 array parameters): u[0..n*n-1] are in-out slots (each read before it is written), west, east,
// south, north and f pure-input arrays. The forward's in-place grid is SSA-renamed per sweep: w[s][k] is cell k after s
// sweeps (R5), w[0] the snapshot of u (R6). Gauss-Seidel reads the west and south neighbours from this sweep (w[s + 1])
// and the east and north ones from the previous sweep (w[s]). The neighbour selects (c > 0, c < n - 1, r > 0, r < n - 1)
// decide on loop indices only, never on values, so they are written inline as in the forward and need no recorded
// bool; the forward's uw, ue, us, un copies are those inline leaves. h2 is an R7 constant.
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 R7 constant; u[k] in-out slots, snapshotted into w[0][k] before the update (R6) and written once; w[s][k] stored per sweep (R5)
    // ARGS: u private; west private; east private; south private; north private; f private
    // ---- forward sweep ----
    const T h2 = T(1) / T((n + 1) * (n + 1));
    aad::ad<T> w[K + 1][n * n];
    for (int k = 0; k < n * n; ++k) {
        w[0][k] = +u[k];
    }
    for (int s = 0; s < K; ++s) {
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) {
                const int k = r * n + c;
                w[s + 1][k] = T(0.25) * (((c > 0) ? w[s + 1][k - 1] : west[r]) + ((c < n - 1) ? w[s][k + 1] : east[r])
                                         + ((r > 0) ? w[s + 1][k - n] : south[c]) + ((r < n - 1) ? w[s][k + n] : north[c])
                                         - h2 * f[k]);
            }
        }
    }
    for (int k = 0; k < n * n; ++k) {
        u[k] = +w[K][k];
    }
    // ---- reverse sweep ----
    for (int k = n * n - 1; k >= 0; --k) {
        adj(u[k]) = +w[K][k];
    }
    for (int s = K - 1; s >= 0; --s) {
        for (int r = n - 1; r >= 0; --r) {
            for (int c = n - 1; c >= 0; --c) {
                const int k = r * n + c;
                adj(w[s + 1][k]) = T(0.25) * (((c > 0) ? w[s + 1][k - 1] : west[r]) + ((c < n - 1) ? w[s][k + 1] : east[r])
                                              + ((r > 0) ? w[s + 1][k - n] : south[c]) + ((r < n - 1) ? w[s][k + n] : north[c])
                                              - h2 * f[k]);
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) {
        adj(w[0][k]) = +u[k];
    }
}
