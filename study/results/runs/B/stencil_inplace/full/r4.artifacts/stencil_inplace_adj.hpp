// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// State function (DESIGN §4 array parameters): u[0..n*n-1] are in-out slots (each read before it is written); west, east,
// south, north[0..n-1] and f[0..n*n-1] are pure inputs. The in-place Gauss-Seidel grid is SSA-renamed per sweep: U[s][k]
// is cell k after s sweeps (U[0] the snapshot of u), so the already-updated west/south neighbours are U[s + 1][...] and
// the not-yet-updated east/north neighbours U[s][...]. The neighbour copies uw, ue, us, un are per-(sweep, cell) locals;
// their interior/boundary selects depend on the loop indices r, c only (control integers), not on values, so no bool is
// recorded and the same index test is written in both sweeps. h2 is an R7 constant.
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 (stmt 1) plain T, live (R7); U[0][k] snapshot of u[k] before its update (R6); U[s][k] stored per sweep (R5); uw[s][k] stored per iteration (R5); ue[s][k] stored per iteration (R5); us[s][k] stored per iteration (R5); un[s][k] stored per iteration (R5); u[k] read only in its snapshot and written once (R6)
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
                if (c > 0) { uw[s][k] = +U[s + 1][k - 1]; } else { uw[s][k] = +west[r]; }
                if (c < n - 1) { ue[s][k] = +U[s][k + 1]; } else { ue[s][k] = +east[r]; }
                if (r > 0) { us[s][k] = +U[s + 1][k - n]; } else { us[s][k] = +south[c]; }
                if (r < n - 1) { un[s][k] = +U[s][k + n]; } else { un[s][k] = +north[c]; }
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
                if (r < n - 1) { adj(un[s][k]) = +U[s][k + n]; } else { adj(un[s][k]) = +north[c]; }
                if (r > 0) { adj(us[s][k]) = +U[s + 1][k - n]; } else { adj(us[s][k]) = +south[c]; }
                if (c < n - 1) { adj(ue[s][k]) = +U[s][k + 1]; } else { adj(ue[s][k]) = +east[r]; }
                if (c > 0) { adj(uw[s][k]) = +U[s + 1][k - 1]; } else { adj(uw[s][k]) = +west[r]; }
            }
        }
    }
    for (int k = n * n - 1; k >= 0; --k) {
        adj(U[0][k]) = +u[k];
    }
}
