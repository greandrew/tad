// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise (derived via derive-adjoint).
// L0[0..N-1] and lam[0..N-2] are pure input arrays (never written); Z (the path's normals) is not differentiated (R7) and
// keeps its forward type; the return value is the trailing ad<T>& output.
// The forward's in-place rates L[i] (a local array) are SSA-renamed per step: L[n][i] is rate i after n steps, assigned for
// n <= min(i, Nmat) only (step n updates i = n+1 ... N-1), so the rates read after the path are L[Nmat][i] (i >= Nmat) and
// L[n][n] (n < Nmat, frozen at maturity). The running drift sum is sum[n][i] (after term i), the per-term volatility copy
// v[n][i]; V[k][m] is swaption k's partial sum after m terms. len and strike are control constants of k only (R7).
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat],
                               aad::ad<T>& out) {
    // TBR: L[n][i] stored per step (R5); v[n][i] stored per iteration (R5); sum[n][i] stored per iteration (R5); B[j] stored per iteration (R5); V[k][m] stored per iteration (R5); b[k] recorded per iteration from .v (R4, R5); payoff[k] stored per iteration (R5); disc[n] stored per iteration (R5)
    // ARGS: L0 uniform; lam uniform
    // ---- forward sweep ----
    constexpr double libor_delta = 0.25;
    constexpr int    libor_nopt  = 15;
    constexpr int    N = Nmat + 40;
    const T delta = T(libor_delta);
    const T sqh = aad::sqrt(delta);
    aad::ad<T> L[Nmat + 1][N];
    aad::ad<T> v[Nmat][N];
    aad::ad<T> sum[Nmat][N];
    aad::ad<T> B[N + 1];
    aad::ad<T> V[libor_nopt][41];
    bool b[libor_nopt];
    aad::ad<T> payoff[libor_nopt + 1];
    aad::ad<T> disc[Nmat + 1];
    for (int i = 0; i < N; ++i) {
        L[0][i] = +L0[i];
    }
    for (int n = 0; n < Nmat; ++n) {
        sum[n][n] = T(0);
        for (int i = n + 1; i < N; ++i) {
            v[n][i] = +lam[i - n - 1];
            sum[n][i] = sum[n][i - 1] + v[n][i] * delta * L[n][i] / (T(1) + delta * L[n][i]);
            L[n + 1][i] = L[n][i] * aad::exp((v[n][i] * sum[n][i] - T(0.5) * v[n][i] * v[n][i]) * delta + v[n][i] * sqh * Z[n]);
        }
    }
    B[Nmat] = T(1);
    for (int j = Nmat; j < N; ++j) {
        B[j + 1] = B[j] / (T(1) + delta * L[Nmat][j]);
    }
    payoff[0] = T(0);
    for (int k = 0; k < libor_nopt; ++k) {
        const int    len    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        const double strike = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        V[k][0] = T(0);
        for (int i = Nmat; i < Nmat + len; ++i) {
            V[k][i - Nmat + 1] = V[k][i - Nmat] + delta * B[i + 1] * (L[Nmat][i] - T(strike));
        }
        b[k] = (V[k][len].v > T(0));
        if (b[k]) { payoff[k + 1] = payoff[k] + V[k][len]; } else { payoff[k + 1] = +payoff[k]; }
    }
    disc[0] = T(1);
    for (int n = 0; n < Nmat; ++n) {
        disc[n + 1] = disc[n] / (T(1) + delta * L[n][n]);
    }
    out = disc[Nmat] * payoff[libor_nopt];
    // ---- reverse sweep ----
    adj(out) = disc[Nmat] * payoff[libor_nopt];
    for (int n = Nmat - 1; n >= 0; --n) {
        adj(disc[n + 1]) = disc[n] / (T(1) + delta * L[n][n]);
    }
    adj(disc[0]) = T(1);
    for (int k = libor_nopt - 1; k >= 0; --k) {
        const int    len    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        const double strike = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        if (b[k]) { adj(payoff[k + 1]) = payoff[k] + V[k][len]; } else { adj(payoff[k + 1]) = +payoff[k]; }
        for (int i = Nmat + len - 1; i >= Nmat; --i) {
            adj(V[k][i - Nmat + 1]) = V[k][i - Nmat] + delta * B[i + 1] * (L[Nmat][i] - T(strike));
        }
        adj(V[k][0]) = T(0);
    }
    adj(payoff[0]) = T(0);
    for (int j = N - 1; j >= Nmat; --j) {
        adj(B[j + 1]) = B[j] / (T(1) + delta * L[Nmat][j]);
    }
    adj(B[Nmat]) = T(1);
    for (int n = Nmat - 1; n >= 0; --n) {
        for (int i = N - 1; i >= n + 1; --i) {
            adj(L[n + 1][i]) = L[n][i] * aad::exp((v[n][i] * sum[n][i] - T(0.5) * v[n][i] * v[n][i]) * delta + v[n][i] * sqh * Z[n]);
            adj(sum[n][i]) = sum[n][i - 1] + v[n][i] * delta * L[n][i] / (T(1) + delta * L[n][i]);
            adj(v[n][i]) = +lam[i - n - 1];
        }
        adj(sum[n][n]) = T(0);
    }
    for (int i = N - 1; i >= 0; --i) {
        adj(L[0][i]) = +L0[i];
    }
}
