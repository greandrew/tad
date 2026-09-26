// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise (derived via derive-adjoint).
// L0, lam are read-only array inputs (accumulated); Z is the path's data (R7) and keeps its forward type.
// Lh[n][i] is the value of L[i] after n time steps; rate L[n] frozen at its maturity is Lh[n][n].
// The source-level `if (V > 0)` has no else arm; the SSA phi is the else arm p[k + 1] = +p[k] (R1, R8).
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat],
                               aad::ad<T>& y) {
    // TBR: delta plain T (R7) live; sqh plain T (R7) live; Lh[n][i] stored per step (R5, stmts 1, 5); sum[n][i] stored per step and index (R5, stmts 2, 4); v[n][i] stored per step and index (R5, stmt 3); B[j] stored per index (R5, stmts 6, 7); p[k] stored per iteration (R5, stmts 8, 11); len[k] plain int stored per iteration (R7, R5); strike[k] plain double stored per iteration (R7, R5); Vs[k][i] stored per swaption and index (R5, stmts 9, 10); b[k] recorded per iteration from .v (R4, R5); d[n] stored per iteration (R5, stmts 12, 13)
    // ARGS: L0 uniform; lam uniform
    // ---- forward sweep ----
    constexpr double libor_delta = 0.25;
    constexpr int    libor_nopt  = 15;
    constexpr int    N = Nmat + 40;
    const T delta = T(libor_delta);
    const T sqh = aad::sqrt(delta);
    aad::ad<T> Lh[Nmat + 1][N];
    aad::ad<T> sum[Nmat][N];
    aad::ad<T> v[Nmat][N];
    aad::ad<T> B[N + 1];
    aad::ad<T> p[libor_nopt + 1];
    int        len[libor_nopt];
    double     strike[libor_nopt];
    aad::ad<T> Vs[libor_nopt][N + 1];
    bool       b[libor_nopt];
    aad::ad<T> d[Nmat + 1];
    for (int i = 0; i < N; ++i) {
        Lh[0][i] = +L0[i];
    }
    for (int n = 0; n < Nmat; ++n) {
        sum[n][n] = T(0);
        for (int i = n + 1; i < N; ++i) {
            v[n][i]      = +lam[i - n - 1];
            sum[n][i]    = sum[n][i - 1] + v[n][i] * delta * Lh[n][i] / (T(1) + delta * Lh[n][i]);
            Lh[n + 1][i] = Lh[n][i] * aad::exp((v[n][i] * sum[n][i] - T(0.5) * v[n][i] * v[n][i]) * delta + v[n][i] * sqh * Z[n]);
        }
    }
    B[Nmat] = T(1);
    for (int j = Nmat; j < N; ++j) {
        B[j + 1] = B[j] / (T(1) + delta * Lh[Nmat][j]);
    }
    p[0] = T(0);
    for (int k = 0; k < libor_nopt; ++k) {
        len[k]    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        strike[k] = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        Vs[k][Nmat] = T(0);
        for (int i = Nmat; i < Nmat + len[k]; ++i) {
            Vs[k][i + 1] = Vs[k][i] + delta * B[i + 1] * (Lh[Nmat][i] - T(strike[k]));
        }
        b[k] = (Vs[k][Nmat + len[k]].v > T(0));
        if (b[k]) { p[k + 1] = p[k] + Vs[k][Nmat + len[k]]; } else { p[k + 1] = +p[k]; }
    }
    d[0] = T(1);
    for (int n = 0; n < Nmat; ++n) {
        d[n + 1] = d[n] / (T(1) + delta * Lh[n][n]);
    }
    y = d[Nmat] * p[libor_nopt];
    // ---- reverse sweep ----
    adj(y) = d[Nmat] * p[libor_nopt];
    for (int n = Nmat - 1; n >= 0; --n) {
        adj(d[n + 1]) = d[n] / (T(1) + delta * Lh[n][n]);
    }
    adj(d[0]) = T(1);
    for (int k = libor_nopt - 1; k >= 0; --k) {
        if (b[k]) { adj(p[k + 1]) = p[k] + Vs[k][Nmat + len[k]]; } else { adj(p[k + 1]) = +p[k]; }
        for (int i = Nmat + len[k] - 1; i >= Nmat; --i) {
            adj(Vs[k][i + 1]) = Vs[k][i] + delta * B[i + 1] * (Lh[Nmat][i] - T(strike[k]));
        }
        adj(Vs[k][Nmat]) = T(0);
    }
    adj(p[0]) = T(0);
    for (int j = N - 1; j >= Nmat; --j) {
        adj(B[j + 1]) = B[j] / (T(1) + delta * Lh[Nmat][j]);
    }
    adj(B[Nmat]) = T(1);
    for (int n = Nmat - 1; n >= 0; --n) {
        for (int i = N - 1; i >= n + 1; --i) {
            adj(Lh[n + 1][i]) = Lh[n][i] * aad::exp((v[n][i] * sum[n][i] - T(0.5) * v[n][i] * v[n][i]) * delta + v[n][i] * sqh * Z[n]);
            adj(sum[n][i])    = sum[n][i - 1] + v[n][i] * delta * Lh[n][i] / (T(1) + delta * Lh[n][i]);
            adj(v[n][i])      = +lam[i - n - 1];
        }
        adj(sum[n][n]) = T(0);
    }
    for (int i = N - 1; i >= 0; --i) {
        adj(Lh[0][i]) = +L0[i];
    }
}
