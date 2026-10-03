// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// Array parameters (DESIGN §4): u[n*n] are in-out slots (every cell is read before it is written); west, east, south,
// north[n] and f[n*n] are pure inputs. The in-place grid is snapshotted into U[0][k] (R6, R8), each sweep's state is
// its own SSA layer U[s+1][k] (R5), and u[k] is written back once at the end (in-out slot canonical form).
// The neighbour selects of the forward test control integers only (c, r against 0 and n-1); each decision is recorded
// per iteration in a bool (R4) and the selected value copy uw/ue/us/un is its own stored local (R5, R8).
// h2 is an R7 constant built from literals and the template parameter n.
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 (stmt 1) plain T, live (R7); U[0][k] (stmt 2) snapshot of in-out u[k] before its update (R6); bw[s][k], be[s][k], bs[s][k], bn[s][k] (stmts 3a-3d) recorded per iteration (R4, R5); uw[s][k], ue[s][k], us[s][k], un[s][k] (stmts 3a-3d) stored per iteration (R5); U[s+1][k] (stmt 3e) stored per sweep (R5); u[k] (stmt 4) written once from U[K][k], read only in its snapshot (R6)
    // ARGS: u private; west private; east private; south private; north private; f private
    // ---- forward sweep ----
    const T h2 = T(1) / T((n + 1) * (n + 1));
    aad::ad<T> U[K + 1][n * n];
    bool bw[K][n * n];
    bool be[K][n * n];
    bool bs[K][n * n];
    bool bn[K][n * n];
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
