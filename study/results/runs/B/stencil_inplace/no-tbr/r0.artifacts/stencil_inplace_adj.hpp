// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// State function (DESIGN §4 array parameters): u[0..n*n-1] are in-out slots, west/east/south/north/f pure inputs.
// The in-place grid u is snapshotted into U[0][k] (R6), U[s][k] is cell k after s sweeps (R5, fixed K and n), and
// u is written back once from U[K][k]. The forward's neighbour copies uw/ue/us/un are renamings of the selected leaf;
// their selects depend only on the loop indices r, c (addressing, not a value branch), so they appear inline.
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // ARGS: u private; west private; east private; south private; north private; f private
    // ---- forward sweep ----
    aad::ad<T> U[K + 1][n * n];
    for (int k = 0; k < n * n; ++k) {
        U[0][k] = +u[k];
    }
    const T h2 = T(1) / T((n + 1) * (n + 1));
    for (int s = 0; s < K; ++s) {
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) {
                const int k = r * n + c;
                U[s + 1][k] = T(0.25) * (((c > 0) ? U[s + 1][k - 1] : west[r]) + ((c < n - 1) ? U[s][k + 1] : east[r]) + ((r > 0) ? U[s + 1][k - n] : south[c]) + ((r < n - 1) ? U[s][k + n] : north[c]) - h2 * f[k]);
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
                adj(U[s + 1][k]) = T(0.25) * (((c > 0) ? U[s + 1][k - 1] : west[r]) + ((c < n - 1) ? U[s][k + 1] : east[r]) + ((r > 0) ? U[s + 1][k - n] : south[c]) + ((r < n - 1) ? U[s][k + n] : north[c]) - h2 * f[k]);
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) {
        adj(U[0][k]) = +u[k];
    }
}
