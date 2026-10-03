// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise (derived via derive-adjoint).
// L0[0..N-1] and lam[0..N-2] are pure input arrays (never written); Z is not differentiated and keeps its forward type;
// the return value is the trailing ad<T>& output. The forward's in-place local rates L[i] are SSA-renamed by version:
// Ls[n][i] is L[i] after n steps, defined for i >= n (step n updates i = n+1..N-1 only, so rate i ends at version
// min(i, Nmat)). The running sums sum, V, payoff, disc are SSA-renamed per iteration (sm, Vs, P, D; Vs[k][m] is V after
// m terms, m <= 40 = the longest swaption, hence its extent 41); the source branch
// V > 0 is recorded in b[k] from .v and its else arm (payoff unchanged) is the value copy P[k+1] = +P[k].
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat],
                               aad::ad<T>& out) {
    // TBR: delta (stmt 1), sqh (stmt 2) constants, not differentiated; Ls[n][i] stored per step (stmt 3, 7); vv[n][i] stored per iteration (stmt 5); sm[n][i] stored per iteration (stmt 4, 6); B[j] (stmt 8, 9) live; len, strike not differentiated, recomputed from k; Vs[k][m] stored per iteration (stmt 11, 12); b[k] recorded per iteration from .v (stmt 13); P[k] stored per iteration (stmt 10, 14); D[n] stored per iteration (stmt 15, 16); no external state written, no snapshot
    // ARGS: L0 uniform; lam uniform
    // ---- forward sweep ----
    constexpr double libor_delta = 0.25;
    constexpr int    libor_nopt  = 15;
    constexpr int    N = Nmat + 40;
    const T delta = T(libor_delta);
    const T sqh = aad::sqrt(delta);
    aad::ad<T> Ls[Nmat + 1][N];
    aad::ad<T> vv[Nmat][N];
    aad::ad<T> sm[Nmat][N];
    aad::ad<T> B[N + 1];
    aad::ad<T> Vs[libor_nopt][41];
    bool b[libor_nopt];
    aad::ad<T> P[libor_nopt + 1];
    aad::ad<T> D[Nmat + 1];
    for (int i = 0; i < N; ++i) {
        Ls[0][i] = +L0[i];
    }
    for (int n = 0; n < Nmat; ++n) {
        sm[n][n] = T(0);
        for (int i = n + 1; i < N; ++i) {
            vv[n][i] = +lam[i - n - 1];
            sm[n][i] = sm[n][i - 1] + vv[n][i] * delta * Ls[n][i] / (T(1) + delta * Ls[n][i]);
            Ls[n + 1][i] = Ls[n][i] * aad::exp((vv[n][i] * sm[n][i] - T(0.5) * vv[n][i] * vv[n][i]) * delta + vv[n][i] * sqh * Z[n]);
        }
    }
    B[Nmat] = T(1);
    for (int j = Nmat; j < N; ++j) {
        B[j + 1] = B[j] / (T(1) + delta * Ls[Nmat][j]);
    }
    P[0] = T(0);
    for (int k = 0; k < libor_nopt; ++k) {
        const int    len    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        const double strike = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        Vs[k][0] = T(0);
        for (int i = Nmat; i < Nmat + len; ++i) {
            Vs[k][i - Nmat + 1] = Vs[k][i - Nmat] + delta * B[i + 1] * (Ls[Nmat][i] - T(strike));
        }
        b[k] = (Vs[k][len].v > T(0));
        if (b[k]) { P[k + 1] = P[k] + Vs[k][len]; } else { P[k + 1] = +P[k]; }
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
        const int    len    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        const double strike = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        if (b[k]) { adj(P[k + 1]) = P[k] + Vs[k][len]; } else { adj(P[k + 1]) = +P[k]; }
        for (int i = Nmat + len - 1; i >= Nmat; --i) {
            adj(Vs[k][i - Nmat + 1]) = Vs[k][i - Nmat] + delta * B[i + 1] * (Ls[Nmat][i] - T(strike));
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
            adj(Ls[n + 1][i]) = Ls[n][i] * aad::exp((vv[n][i] * sm[n][i] - T(0.5) * vv[n][i] * vv[n][i]) * delta + vv[n][i] * sqh * Z[n]);
            adj(sm[n][i]) = sm[n][i - 1] + vv[n][i] * delta * Ls[n][i] / (T(1) + delta * Ls[n][i]);
            adj(vv[n][i]) = +lam[i - n - 1];
        }
        adj(sm[n][n]) = T(0);
    }
    for (int i = N - 1; i >= 0; --i) {
        adj(Ls[0][i]) = +L0[i];
    }
}
