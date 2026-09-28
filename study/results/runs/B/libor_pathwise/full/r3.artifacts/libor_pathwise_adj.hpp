// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise (derived via derive-adjoint).
// L0, lam are differentiated input arrays (never written); Z is not differentiated (R7) and keeps its forward type;
// the return value is the trailing ad<T>& output. The forward's in-place rates L[i] are SSA-renamed per step:
// Ls[n][i] is L[i] after n steps (row n+1 assigned for i >= n+1 only, R5); the frozen rate L[n] read by the discount
// loop is Ls[n][n]. The running sums sum, V, payoff, disc are the per-iteration elements sm[n][i], Vs[k][m], P[k],
// D[n]; the forward's const alias v = lam[i - n - 1] is written inline as the input element it names.
// delta, sqh, len[k], strike[k] are not differentiated (R7); the payoff branch is recorded in b[k] from .v (R4).
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat],
                               aad::ad<T>& out) {
    // TBR: libor_delta, libor_nopt, N constexpr (R7); delta, sqh plain T, live (R7); Ls[n][i] stored per step (R5); sm[n][i] stored per step (R5); B[j] stored per iteration (R5); P[k] stored per iteration (R5); len[k], strike[k] plain, recorded per iteration (R7, R5); Vs[k][m] stored per iteration (R5); b[k] recorded per iteration from .v (R4, R5); D[n] stored per iteration (R5); no external state written, no snapshot
    // ARGS: L0 uniform; lam uniform
    // ---- forward sweep ----
    constexpr double libor_delta = 0.25;
    constexpr int libor_nopt = 15;
    constexpr int N = Nmat + 40;
    const T delta = T(libor_delta);
    const T sqh = aad::sqrt(delta);
    aad::ad<T> Ls[Nmat + 1][N];
    aad::ad<T> sm[Nmat][N + 1];
    aad::ad<T> B[N + 1];
    aad::ad<T> P[libor_nopt + 1];
    int len[libor_nopt];
    double strike[libor_nopt];
    aad::ad<T> Vs[libor_nopt][N - Nmat + 1];
    bool b[libor_nopt];
    aad::ad<T> D[Nmat + 1];
    for (int i = 0; i < N; ++i) {
        Ls[0][i] = +L0[i];
    }
    for (int n = 0; n < Nmat; ++n) {
        sm[n][n + 1] = T(0);
        for (int i = n + 1; i < N; ++i) {
            sm[n][i + 1] = sm[n][i] + lam[i - n - 1] * delta * Ls[n][i] / (T(1) + delta * Ls[n][i]);
            Ls[n + 1][i] = Ls[n][i] * aad::exp((lam[i - n - 1] * sm[n][i + 1] - T(0.5) * lam[i - n - 1] * lam[i - n - 1]) * delta + lam[i - n - 1] * sqh * Z[n]);
        }
    }
    B[Nmat] = T(1);
    for (int j = Nmat; j < N; ++j) {
        B[j + 1] = B[j] / (T(1) + delta * Ls[Nmat][j]);
    }
    P[0] = T(0);
    for (int k = 0; k < libor_nopt; ++k) {
        len[k] = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        strike[k] = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        Vs[k][0] = T(0);
        for (int i = Nmat; i < Nmat + len[k]; ++i) {
            Vs[k][i - Nmat + 1] = Vs[k][i - Nmat] + delta * B[i + 1] * (Ls[Nmat][i] - T(strike[k]));
        }
        b[k] = (Vs[k][len[k]].v > T(0));
        if (b[k]) { P[k + 1] = P[k] + Vs[k][len[k]]; } else { P[k + 1] = +P[k]; }
    }
    D[0] = T(1);
    for (int n = 0; n < Nmat; ++n) {
        D[n + 1] = D[n] / (T(1) + delta * Ls[n][n]);
    }
    out = D[Nmat] * P[libor_nopt];
    // ---- reverse sweep ----
    adj(out) = D[Nmat] * P[libor_nopt];
    for (int n = Nmat - 1; n >= 0; --n) {
        adj(D[n + 1]) = D[n] / (T(1) + delta * Ls[n][n]);
    }
    adj(D[0]) = T(1);
    for (int k = libor_nopt - 1; k >= 0; --k) {
        if (b[k]) { adj(P[k + 1]) = P[k] + Vs[k][len[k]]; } else { adj(P[k + 1]) = +P[k]; }
        for (int i = Nmat + len[k] - 1; i >= Nmat; --i) {
            adj(Vs[k][i - Nmat + 1]) = Vs[k][i - Nmat] + delta * B[i + 1] * (Ls[Nmat][i] - T(strike[k]));
        }
        adj(Vs[k][0]) = T(0);
    }
    adj(P[0]) = T(0);
    for (int j = N - 1; j >= Nmat; --j) {
        adj(B[j + 1]) = B[j] / (T(1) + delta * Ls[Nmat][j]);
    }
    adj(B[Nmat]) = T(1);
    for (int n = Nmat - 1; n >= 0; --n) {
        for (int i = N - 1; i >= n + 1; --i) {
            adj(Ls[n + 1][i]) = Ls[n][i] * aad::exp((lam[i - n - 1] * sm[n][i + 1] - T(0.5) * lam[i - n - 1] * lam[i - n - 1]) * delta + lam[i - n - 1] * sqh * Z[n]);
            adj(sm[n][i + 1]) = sm[n][i] + lam[i - n - 1] * delta * Ls[n][i] / (T(1) + delta * Ls[n][i]);
        }
        adj(sm[n][n + 1]) = T(0);
    }
    for (int i = N - 1; i >= 0; --i) {
        adj(Ls[0][i]) = +L0[i];
    }
}
