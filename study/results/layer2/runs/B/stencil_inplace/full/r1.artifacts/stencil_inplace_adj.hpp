// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// State function (DESIGN §4 array parameters): u[0..n*n-1] are in-out slots (each is read, as an east/north neighbour of
// an earlier cell, before it is written); west, east, south, north, f are pure inputs; h2 is an R7 constant.
// The in-place grid is SSA-renamed per sweep: U[s][k] is cell k after s sweeps, so a west/south neighbour reads U[s+1]
// (already updated this sweep) and an east/north neighbour reads U[s] (R5). The forward's neighbour locals uw, ue, us, un
// are stored per iteration; their index-dependent selects are recorded per iteration in bw, be, bs, bn (R4).
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 (stmt 1) plain T, live (R7); U[0][k] snapshot of u[k] before its update (R6); U[s][k] stored per sweep (R5); uw[s][k], ue[s][k], us[s][k], un[s][k] stored per iteration (R5); bw[s][k], be[s][k], bs[s][k], bn[s][k] recorded per iteration (R4, R5); u[k] in-out slots, read only in their snapshot and written once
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
                if (bn[s][k]) { adj(un[s][k]) = +U[s][k + n]; } else { adj(un[s][k]) = +north[c]; }
                if (bs[s][k]) { adj(us[s][k]) = +U[s + 1][k - n]; } else { adj(us[s][k]) = +south[c]; }
                if (be[s][k]) { adj(ue[s][k]) = +U[s][k + 1]; } else { adj(ue[s][k]) = +east[r]; }
                if (bw[s][k]) { adj(uw[s][k]) = +U[s + 1][k - 1]; } else { adj(uw[s][k]) = +west[r]; }
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) {
        adj(U[0][k]) = +u[k];
    }
}
