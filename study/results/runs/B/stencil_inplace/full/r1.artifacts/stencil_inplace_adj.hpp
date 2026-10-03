// src/adjoint/stencil_inplace_adj.hpp — adjoint of src/forward/tierB/stencil_inplace.hpp::stencil_inplace (derived via derive-adjoint).
// State function (DESIGN §4 array parameters): u[0..n*n-1] are in-out slots (each read before it is written);
// west, east, south, north[0..n-1] and f[0..n*n-1] are pure differentiated inputs. The forward's in-place grid u is
// snapshotted into U[0][k] (R6), SSA-renamed per sweep: U[s][k] is cell k after s sweeps (R5), and written back once.
// The neighbour selects (c > 0, c < n - 1, r > 0, r < n - 1) depend on the loop indices only, not on values: they are
// re-evaluated from the same indices in the reverse sweep, like the loop bounds (no recorded bool, no kink).
// h2 = 1/(n+1)^2 is not differentiated (R7) and has no reverse statement.
#pragma once
#include <aad/aad.hpp>

template <int K, int n, class T>
AAD_HD void stencil_inplace_adj(aad::ad<T> (&u)[n * n], aad::ad<T> (&west)[n], aad::ad<T> (&east)[n],
                                aad::ad<T> (&south)[n], aad::ad<T> (&north)[n], aad::ad<T> (&f)[n * n]) {
    // TBR: h2 R7 constant; U[0][k] snapshot of u[k] before its update (R6); U[s][k] stored per sweep (R5); uw[s][k], ue[s][k], us[s][k], un[s][k] stored per sweep (R5); all statements linear, no partial reads a value; u[k] in-out slots, read only in their snapshot and written once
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
