// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// Array parameters (DESIGN §4): u[0..n*n-1] are in-out slots (neighbours are read before the cell is written);
// west, east, south, north, f are pure inputs. Gauss–Seidel state is per sweep: v[s][r][c] is cell k = r*n + c
// after s sweeps, so the west/south neighbours read v[s + 1] (already updated) and east/north read v[s].
// The four neighbour selects branch on loop indices only (R7 ints), recorded per iteration (R4, R5).
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 (stmt 1) plain T constant, live (R7); u[k] snapshotted into v[0][r][c] before update (R6), written once from v[K][r][c]; v[s][r][c] stored per sweep (R5); uw[s][r][c], ue[s][r][c], us[s][r][c], un[s][r][c] stored per iteration (R5); bw[s][r][c], be[s][r][c], bs[s][r][c], bn[s][r][c] recorded per iteration from loop indices (R4, R5)
    // ARGS: u private; west private; east private; south private; north private; f private
    // ---- forward sweep ----
    const T h2 = T(1) / T((n + 1) * (n + 1));
    aad::ad<T> v[K + 1][n][n];
    aad::ad<T> uw[K][n][n];
    aad::ad<T> ue[K][n][n];
    aad::ad<T> us[K][n][n];
    aad::ad<T> un[K][n][n];
    bool bw[K][n][n];
    bool be[K][n][n];
    bool bs[K][n][n];
    bool bn[K][n][n];
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) {
            v[0][r][c] = +u[r * n + c];
        }
    }
    for (int s = 0; s < K; ++s) {
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) {
                bw[s][r][c] = (c > 0);
                if (bw[s][r][c]) { uw[s][r][c] = +v[s + 1][r][c - 1]; } else { uw[s][r][c] = +west[r]; }
                be[s][r][c] = (c < n - 1);
                if (be[s][r][c]) { ue[s][r][c] = +v[s][r][c + 1]; } else { ue[s][r][c] = +east[r]; }
                bs[s][r][c] = (r > 0);
                if (bs[s][r][c]) { us[s][r][c] = +v[s + 1][r - 1][c]; } else { us[s][r][c] = +south[c]; }
                bn[s][r][c] = (r < n - 1);
                if (bn[s][r][c]) { un[s][r][c] = +v[s][r + 1][c]; } else { un[s][r][c] = +north[c]; }
                v[s + 1][r][c] = T(0.25) * (uw[s][r][c] + ue[s][r][c] + us[s][r][c] + un[s][r][c] - h2 * f[r * n + c]);
            }
        }
    }
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) {
            u[r * n + c] = +v[K][r][c];
        }
    }
    // ---- reverse sweep ----
    for (int r = n - 1; r >= 0; --r) {
        for (int c = n - 1; c >= 0; --c) {
            adj(u[r * n + c]) = +v[K][r][c];
        }
    }
    for (int s = K - 1; s >= 0; --s) {
        for (int r = n - 1; r >= 0; --r) {
            for (int c = n - 1; c >= 0; --c) {
                adj(v[s + 1][r][c]) = T(0.25) * (uw[s][r][c] + ue[s][r][c] + us[s][r][c] + un[s][r][c] - h2 * f[r * n + c]);
                if (bn[s][r][c]) { adj(un[s][r][c]) = +v[s][r + 1][c]; } else { adj(un[s][r][c]) = +north[c]; }
                if (bs[s][r][c]) { adj(us[s][r][c]) = +v[s + 1][r - 1][c]; } else { adj(us[s][r][c]) = +south[c]; }
                if (be[s][r][c]) { adj(ue[s][r][c]) = +v[s][r][c + 1]; } else { adj(ue[s][r][c]) = +east[r]; }
                if (bw[s][r][c]) { adj(uw[s][r][c]) = +v[s + 1][r][c - 1]; } else { adj(uw[s][r][c]) = +west[r]; }
            }
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        for (int c = n - 1; c >= 0; --c) {
            adj(v[0][r][c]) = +u[r * n + c];
        }
    }
}
