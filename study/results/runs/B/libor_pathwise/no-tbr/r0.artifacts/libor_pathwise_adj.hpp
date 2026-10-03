// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise (derived via derive-adjoint).
// L0 and lam are pure input arrays (never written); Z is not differentiated (R7) and keeps its forward type; the return
// value is the trailing ad<T>& output. The forward's in-place rates L[i] are SSA-renamed by step: L[n][i] is rate i after
// n steps. Step n updates rates i = n+1 .. N-1, so it reads L[n][i] and writes L[n+1][i]; rate i is frozen at version
// min(i, Nmat): the payoff reads L[Nmat][j] (j >= Nmat), the discount L[n][n] (n < Nmat). Elements L[k][i], i < k, are
// never assigned or read. The running sums (drift s, swap value V, payoff P, discount D) are stored per iteration (R5);
// the per-swaption length and strike are R7 locals recorded once per k, the exercise decision as bool b[k] (R4).
// The forward's alias `const S v = lam[i - n - 1]` is written inline as lam[i - n - 1].
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat],
                               aad::ad<T>& out) {
    // ARGS: L0 uniform; lam uniform
    // ---- forward sweep ----
    constexpr double libor_delta = 0.25;
    constexpr int    libor_nopt  = 15;
    constexpr int    N = Nmat + 40;
    const T delta = T(libor_delta);
    const T sqh = aad::sqrt(delta);
    aad::ad<T> L[Nmat + 1][N];
    aad::ad<T> s[Nmat][N + 1];
    aad::ad<T> B[N + 1];
    aad::ad<T> V[libor_nopt][N + 1];
    aad::ad<T> P[libor_nopt + 1];
    aad::ad<T> D[Nmat + 1];
    int len[libor_nopt];
    double strike[libor_nopt];
    bool b[libor_nopt];
    for (int i = 0; i < N; ++i) {
        L[0][i] = +L0[i];
    }
    for (int n = 0; n < Nmat; ++n) {
        s[n][n + 1] = T(0);
        for (int i = n + 1; i < N; ++i) {
            s[n][i + 1] = s[n][i] + lam[i - n - 1] * delta * L[n][i] / (T(1) + delta * L[n][i]);
            L[n + 1][i] = L[n][i] * aad::exp((lam[i - n - 1] * s[n][i + 1] - T(0.5) * lam[i - n - 1] * lam[i - n - 1]) * delta + lam[i - n - 1] * sqh * Z[n]);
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
    out = D[Nmat] * P[libor_nopt];
    // ---- reverse sweep ----
    adj(out) = D[Nmat] * P[libor_nopt];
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
            adj(L[n + 1][i]) = L[n][i] * aad::exp((lam[i - n - 1] * s[n][i + 1] - T(0.5) * lam[i - n - 1] * lam[i - n - 1]) * delta + lam[i - n - 1] * sqh * Z[n]);
            adj(s[n][i + 1]) = s[n][i] + lam[i - n - 1] * delta * L[n][i] / (T(1) + delta * L[n][i]);
        }
        adj(s[n][n + 1]) = T(0);
    }
    for (int i = N - 1; i >= 0; --i) {
        adj(L[0][i]) = +L0[i];
    }
}
