// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace.
// State function (DESIGN §4 array parameters): u[0..n*n-1] are in-out slots (each read before it is written),
// west/east/south/north/f pure inputs. The forward's in-place grid is SSA-renamed per sweep (R5): U[s][k] is the
// value of cell k after s sweeps, U[0] the snapshot of the pre-state (R6), U[K] copied back into u. Within sweep s
// the west/south neighbours are already this sweep's values (U[s + 1]), the east/north ones the previous sweep's
// (U[s]). The neighbour selects depend on the indices only, so uw/ue/us/un are reference aliases of the selected
// leaf (not copies, R8); h2 is a plain-T constant (R7). The map is affine: no branches on values, no kinks.
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 plain T (R7); U[0][k] snapshot of u[k] before the sweeps (R6); U[s][k] stored per sweep (R5); u[k] in-out slots, read only in their snapshot and written once
    // ARGS: u private; west private; east private; south private; north private; f private
    // ---- forward sweep ----
    const T h2 = T(1) / T((n + 1) * (n + 1));
    aad::ad<T> U[K + 1][n * n];
    for (int k = 0; k < n * n; ++k) {
        U[0][k] = +u[k];
    }
    for (int s = 0; s < K; ++s) {
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) {
                const int k = r * n + c;
                aad::ad<T>& uw = (c > 0) ? U[s + 1][k - 1] : west[r];
                aad::ad<T>& ue = (c < n - 1) ? U[s][k + 1] : east[r];
                aad::ad<T>& us = (r > 0) ? U[s + 1][k - n] : south[c];
                aad::ad<T>& un = (r < n - 1) ? U[s][k + n] : north[c];
                U[s + 1][k] = T(0.25) * (uw + ue + us + un - h2 * f[k]);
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
                aad::ad<T>& uw = (c > 0) ? U[s + 1][k - 1] : west[r];
                aad::ad<T>& ue = (c < n - 1) ? U[s][k + 1] : east[r];
                aad::ad<T>& us = (r > 0) ? U[s + 1][k - n] : south[c];
                aad::ad<T>& un = (r < n - 1) ? U[s][k + n] : north[c];
                adj(U[s + 1][k]) = T(0.25) * (uw + ue + us + un - h2 * f[k]);
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) {
        adj(U[0][k]) = +u[k];
    }
}
