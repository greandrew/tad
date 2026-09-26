// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// State function (DESIGN §4 array parameters): u[0..n*n-1] are in-out slots (each read before it is written); west, east,
// south, north and f are pure inputs. The forward's in-place grid is SSA-renamed per sweep: U[s][k] is u[k] after s sweeps,
// so the already-updated west/south neighbours are U[s + 1] and the not-yet-updated east/north neighbours are U[s] (R5).
// The neighbour copies uw, ue, us, un are per-iteration locals (R8 value copies); their selects depend on the loop indices
// only and are recorded per iteration in bw, be, bs, bn (R4). h2 depends on n only: a plain T (R7). k = r * n + c is inline.
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 (stmt 1) plain T, live (R7); u[k] snapshotted into U[0][k] before update (R6), written once (stmt 8); U[s][k] stored per sweep (R5); uw[s][k] stored per iteration (R5); ue[s][k] stored per iteration (R5); us[s][k] stored per iteration (R5); un[s][k] stored per iteration (R5); bw[s][k] recorded per iteration (R4, R5); be[s][k] recorded per iteration (R4, R5); bs[s][k] recorded per iteration (R4, R5); bn[s][k] recorded per iteration (R4, R5)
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
    for (int k = 0; k < n * n; ++k) {
        U[0][k] = +u[k];
    }
    for (int s = 0; s < K; ++s) {
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) {
                bw[s][r * n + c] = (c > 0);
                if (bw[s][r * n + c]) { uw[s][r * n + c] = +U[s + 1][r * n + c - 1]; } else { uw[s][r * n + c] = +west[r]; }
                be[s][r * n + c] = (c < n - 1);
                if (be[s][r * n + c]) { ue[s][r * n + c] = +U[s][r * n + c + 1]; } else { ue[s][r * n + c] = +east[r]; }
                bs[s][r * n + c] = (r > 0);
                if (bs[s][r * n + c]) { us[s][r * n + c] = +U[s + 1][r * n + c - n]; } else { us[s][r * n + c] = +south[c]; }
                bn[s][r * n + c] = (r < n - 1);
                if (bn[s][r * n + c]) { un[s][r * n + c] = +U[s][r * n + c + n]; } else { un[s][r * n + c] = +north[c]; }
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
                if (bn[s][r * n + c]) { adj(un[s][r * n + c]) = +U[s][r * n + c + n]; } else { adj(un[s][r * n + c]) = +north[c]; }
                if (bs[s][r * n + c]) { adj(us[s][r * n + c]) = +U[s + 1][r * n + c - n]; } else { adj(us[s][r * n + c]) = +south[c]; }
                if (be[s][r * n + c]) { adj(ue[s][r * n + c]) = +U[s][r * n + c + 1]; } else { adj(ue[s][r * n + c]) = +east[r]; }
                if (bw[s][r * n + c]) { adj(uw[s][r * n + c]) = +U[s + 1][r * n + c - 1]; } else { adj(uw[s][r * n + c]) = +west[r]; }
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) {
        adj(U[0][k]) = +u[k];
    }
}
