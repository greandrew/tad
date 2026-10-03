// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise (derived via derive-adjoint).
// L0[N] and lam[N-1] (N = Nmat + 40) are pure input arrays (never written); Z[Nmat] is path data (R7, plain T);
// the return value is the trailing ad<T>& output y.
// The forward's in-place rates L[i] are SSA-renamed per step: L[n][i] is rate i after n steps (R5). Step n updates
// only i >= n+1, so rate i's final value is L[min(i, Nmat)][i]: the expiry section reads L[Nmat][j] (j >= Nmat), the
// discount reads L[n][n] (n < Nmat); no frozen copies are made. The alias `const S v = lam[i-n-1]` is the value
// copy v[n][i] = +lam[i-n-1] (R8); the running sums are sm[n][i] (sm[n][n] = 0), B[j], V[k][i] (V[k][Nmat] = 0),
// P[k] (payoff), D[n] (discount). delta, sqh, len[k], strike[k] are non-differentiated (R7); b[k] records V > 0 (R4).
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat],
                               aad::ad<T>& y) {
    // TBR: delta, sqh R7 plain T constants; L[n][i] stored per step (R5); v[n][i] stored per step (R5); sm[n][i] stored per step (R5); B[j] stored per iteration (R5); len[k], strike[k] recorded per iteration (R7); V[k][i] stored per iteration (R5); b[k] recorded per iteration from .v (R4, R5); P[k] stored per iteration (R5); D[n] stored per iteration (R5); no external state written, no snapshot
    // ARGS: L0 uniform; lam uniform
    // ---- forward sweep ----
    constexpr double libor_delta = 0.25;
    constexpr int libor_nopt = 15;
    constexpr int N = Nmat + 40;
    const T delta = T(libor_delta);
    const T sqh = aad::sqrt(delta);
    aad::ad<T> L[Nmat + 1][N];
    aad::ad<T> v[Nmat][N];
    aad::ad<T> sm[Nmat][N];
    aad::ad<T> B[N + 1];
    int len[libor_nopt];
    double strike[libor_nopt];
    aad::ad<T> V[libor_nopt][N + 1];
    bool b[libor_nopt];
    aad::ad<T> P[libor_nopt + 1];
    aad::ad<T> D[Nmat + 1];
    for (int i = 0; i < N; ++i) {
        L[0][i] = +L0[i];
    }
    for (int n = 0; n < Nmat; ++n) {
        sm[n][n] = T(0);
        for (int i = n + 1; i < N; ++i) {
            v[n][i] = +lam[i - n - 1];
            sm[n][i] = sm[n][i - 1] + v[n][i] * delta * L[n][i] / (T(1) + delta * L[n][i]);
            L[n + 1][i] = L[n][i] * aad::exp((v[n][i] * sm[n][i] - T(0.5) * v[n][i] * v[n][i]) * delta + v[n][i] * sqh * Z[n]);
        }
    }
    B[Nmat] = T(1);
    for (int j = Nmat; j < N; ++j) {
        B[j + 1] = B[j] / (T(1) + delta * L[Nmat][j]);
    }
    P[0] = T(0);
    for (int k = 0; k < libor_nopt; ++k) {
        len[k] = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        strike[k] = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        V[k][Nmat] = T(0);
        for (int i = Nmat; i < Nmat + len[k]; ++i) {
            V[k][i + 1] = V[k][i] + delta * B[i + 1] * (L[Nmat][i] - T(strike[k]));
        }
        b[k] = (V[k][Nmat + len[k]].v > T(0));
        if (b[k]) { P[k + 1] = P[k] + V[k][Nmat + len[k]]; } else { P[k + 1] = +P[k]; }
    }
    D[0] = T(1);
    for (int n = 0; n < Nmat; ++n) {
        D[n + 1] = D[n] / (T(1) + delta * L[n][n]);
    }
    y = D[Nmat] * P[libor_nopt];
    // ---- reverse sweep ----
    adj(y) = D[Nmat] * P[libor_nopt];
    for (int n = Nmat - 1; n >= 0; --n) {
        adj(D[n + 1]) = D[n] / (T(1) + delta * L[n][n]);
    }
    adj(D[0]) = T(1);
    for (int k = libor_nopt - 1; k >= 0; --k) {
        if (b[k]) { adj(P[k + 1]) = P[k] + V[k][Nmat + len[k]]; } else { adj(P[k + 1]) = +P[k]; }
        for (int i = Nmat + len[k] - 1; i >= Nmat; --i) {
            adj(V[k][i + 1]) = V[k][i] + delta * B[i + 1] * (L[Nmat][i] - T(strike[k]));
        }
        adj(V[k][Nmat]) = T(0);
    }
    adj(P[0]) = T(0);
    for (int j = N - 1; j >= Nmat; --j) {
        adj(B[j + 1]) = B[j] / (T(1) + delta * L[Nmat][j]);
    }
    adj(B[Nmat]) = T(1);
    for (int n = Nmat - 1; n >= 0; --n) {
        for (int i = N - 1; i >= n + 1; --i) {
            adj(L[n + 1][i]) = L[n][i] * aad::exp((v[n][i] * sm[n][i] - T(0.5) * v[n][i] * v[n][i]) * delta + v[n][i] * sqh * Z[n]);
            adj(sm[n][i]) = sm[n][i - 1] + v[n][i] * delta * L[n][i] / (T(1) + delta * L[n][i]);
            adj(v[n][i]) = +lam[i - n - 1];
        }
        adj(sm[n][n]) = T(0);
    }
    for (int i = N - 1; i >= 0; --i) {
        adj(L[0][i]) = +L0[i];
    }
}
