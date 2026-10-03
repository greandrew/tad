// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// State function (DESIGN §4 array parameters): u[0..n*n-1] are in-out slots, west/east/south/north/f are pure inputs.
// The grid is overwritten K times in place; every sweep's values are stored per sweep and cell (w[s][k], R5), with
// w[0] the snapshot of the pre-state (R6) and u written once at the end from w[K]. The cell index k = r * n + c
// (a plain int, R7) is written out inline at every use so forward and reverse statements carry identical text.
// The four neighbour selects are source-level branches on the loop indices; each is recorded per iteration (R4, R5).
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 (stmt 0) plain-T constant (R7), not mirrored; u[k] snapshotted into w[0][k] before update (R6), written once from w[K][k] (stmt 11); w[s][k] stored per sweep and cell (R5); uw[s][k], ue[s][k], us[s][k], un[s][k] stored per iteration (R5); bw[s][k], be[s][k], bs[s][k], bn[s][k] recorded per iteration (R4, R5); every partial is constant (stmts 1, 3, 5, 7, 9, 11 identity, stmt 10 linear), so no value is needed at a reverse position
    // ARGS: u private; west private; east private; south private; north private; f private
    // ---- forward sweep ----
    const T h2 = T(1) / T((n + 1) * (n + 1));
    aad::ad<T> w[K + 1][n * n];
    aad::ad<T> uw[K][n * n];
    aad::ad<T> ue[K][n * n];
    aad::ad<T> us[K][n * n];
    aad::ad<T> un[K][n * n];
    bool bw[K][n * n];
    bool be[K][n * n];
    bool bs[K][n * n];
    bool bn[K][n * n];
    for (int k = 0; k < n * n; ++k) { w[0][k] = +u[k]; }
    for (int s = 0; s < K; ++s) {
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) {
                bw[s][r * n + c] = (c > 0);
                if (bw[s][r * n + c]) { uw[s][r * n + c] = +w[s + 1][r * n + c - 1]; } else { uw[s][r * n + c] = +west[r]; }
                be[s][r * n + c] = (c < n - 1);
                if (be[s][r * n + c]) { ue[s][r * n + c] = +w[s][r * n + c + 1]; } else { ue[s][r * n + c] = +east[r]; }
                bs[s][r * n + c] = (r > 0);
                if (bs[s][r * n + c]) { us[s][r * n + c] = +w[s + 1][r * n + c - n]; } else { us[s][r * n + c] = +south[c]; }
                bn[s][r * n + c] = (r < n - 1);
                if (bn[s][r * n + c]) { un[s][r * n + c] = +w[s][r * n + c + n]; } else { un[s][r * n + c] = +north[c]; }
                w[s + 1][r * n + c] = T(0.25) * (uw[s][r * n + c] + ue[s][r * n + c] + us[s][r * n + c] + un[s][r * n + c] - h2 * f[r * n + c]);
            }
        }
    }
    for (int k = 0; k < n * n; ++k) { u[k] = +w[K][k]; }
    // ---- reverse sweep ----
    for (int k = n * n - 1; k >= 0; --k) { adj(u[k]) = +w[K][k]; }
    for (int s = K - 1; s >= 0; --s) {
        for (int r = n - 1; r >= 0; --r) {
            for (int c = n - 1; c >= 0; --c) {
                adj(w[s + 1][r * n + c]) = T(0.25) * (uw[s][r * n + c] + ue[s][r * n + c] + us[s][r * n + c] + un[s][r * n + c] - h2 * f[r * n + c]);
                if (bn[s][r * n + c]) { adj(un[s][r * n + c]) = +w[s][r * n + c + n]; } else { adj(un[s][r * n + c]) = +north[c]; }
                if (bs[s][r * n + c]) { adj(us[s][r * n + c]) = +w[s + 1][r * n + c - n]; } else { adj(us[s][r * n + c]) = +south[c]; }
                if (be[s][r * n + c]) { adj(ue[s][r * n + c]) = +w[s][r * n + c + 1]; } else { adj(ue[s][r * n + c]) = +east[r]; }
                if (bw[s][r * n + c]) { adj(uw[s][r * n + c]) = +w[s + 1][r * n + c - 1]; } else { adj(uw[s][r * n + c]) = +west[r]; }
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) { adj(w[0][k]) = +u[k]; }
}
