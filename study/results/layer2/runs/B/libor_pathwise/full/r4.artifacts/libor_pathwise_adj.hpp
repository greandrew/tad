// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise (derived via derive-adjoint).
// L0[0..N-1] and lam[0..N-2] are pure input arrays (never written); Z is not differentiated (R7) and keeps its forward type.
// The forward's in-place rates L[i] (a local array) are SSA-renamed per step: L[n][i] is L_i after n steps (R5), defined for
// i >= n (step n updates i = n+1 .. N-1 only), so the frozen rate L_n (n < Nmat) is L[n][n] and L_j (j >= Nmat) is L[Nmat][j].
// The forward's value copy v = lam[i - n - 1] is the SSA local v[n][i] = +lam[i - n - 1] (R8); len and strike are plain
// control values recorded per k (R7). All trip counts are fixed (template Nmat, constexpr N, len a function of k only).
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat], aad::ad<T>& out) {
    // TBR: libor_delta, libor_nopt, N R7 constexpr constants; delta, sqh (stmt 0) plain T constants (R7), live; L[n][i] stored per step (R5, L[0][i] stmt 1, L[n + 1][i] stmt 5); sum[n][i] stored per step (R5, stmts 2, 4); v[n][i] stored per step (R5, stmt 3); B[j] stored per iteration (R5, stmts 6-7); payoff[k] stored per iteration (R5, stmts 8, 12); len[k], strike[k] plain control values recorded per k (R7); V[k][m] stored per iteration (R5, stmts 9-10); b[k] recorded per k from V[k][len[k]].v (R4, R5, stmt 11); disc[n] stored per iteration (R5, stmts 13-14); no external state written, no snapshot
    // ARGS: L0 uniform; lam uniform
    // ---- forward sweep ----
    constexpr double libor_delta = 0.25;
    constexpr int    libor_nopt  = 15;
    constexpr int    N = Nmat + 40;
    const T delta = T(libor_delta);
    const T sqh = aad::sqrt(delta);
    aad::ad<T> L[Nmat + 1][N];
    aad::ad<T> sum[Nmat][N];
    aad::ad<T> v[Nmat][N];
    aad::ad<T> B[N + 1];
    aad::ad<T> payoff[libor_nopt + 1];
    int len[libor_nopt];
    double strike[libor_nopt];
    aad::ad<T> V[libor_nopt][41];
    bool b[libor_nopt];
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
        len[k]    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        strike[k] = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        V[k][0] = T(0);
        for (int i = Nmat; i < Nmat + len[k]; ++i) {
            V[k][i - Nmat + 1] = V[k][i - Nmat] + delta * B[i + 1] * (L[Nmat][i] - T(strike[k]));
        }
        b[k] = (V[k][len[k]].v > T(0));
        if (b[k]) { payoff[k + 1] = payoff[k] + V[k][len[k]]; } else { payoff[k + 1] = +payoff[k]; }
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
        if (b[k]) { adj(payoff[k + 1]) = payoff[k] + V[k][len[k]]; } else { adj(payoff[k + 1]) = +payoff[k]; }
        for (int i = Nmat + len[k] - 1; i >= Nmat; --i) {
            adj(V[k][i - Nmat + 1]) = V[k][i - Nmat] + delta * B[i + 1] * (L[Nmat][i] - T(strike[k]));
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
