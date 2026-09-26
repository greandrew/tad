// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise (derived via derive-adjoint).
// Z (the path's normal increments) is not differentiated (R7) and keeps its forward type.
// The in-place rate array L[i] is a local: rate i after step n is the SSA local Lr[n][i] (assigned for i >= n + 1
// when n >= 1, all i when n = 0); the final rate i is Lr[i][i] for i <= Nmat and Lr[Nmat][i] for i >= Nmat.
// The running sum of step n is sm[n][i] (sm[n][n] = 0), the copy v = lam[i - n - 1] is v[n][i] = +lam[...] (R8).
// Trip counts depend only on Nmat, compile-time constants and outer loop indices (data-independent, R5).
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat],
                               aad::ad<T>& out) {
    // TBR: delta, sqh plain-T R7 constants (stmt 0); Lr[n][i] stored per step and rate (R5); v[n][i] stored per step and rate (R5); sm[n][i] stored per step and rate (R5); B[j] stored per iteration (R5); len[k], strike[k] plain R7 constants stored per swaption (R5); V[k][m] stored per swaption and period (R5); b[k] recorded per swaption from .v (R4, R5); P[k] stored per iteration (R5); disc[n] stored per iteration (R5); no external state written, no snapshot
    // ARGS: L0 uniform; lam uniform
    // ---- forward sweep ----
    constexpr double libor_delta = 0.25;
    constexpr int    libor_nopt  = 15;
    constexpr int    N = Nmat + 40;
    const T delta = T(libor_delta);
    const T sqh = aad::sqrt(delta);
    aad::ad<T> Lr[Nmat + 1][N];
    aad::ad<T> v[Nmat][N];
    aad::ad<T> sm[Nmat][N];
    aad::ad<T> B[N + 1];
    int len[libor_nopt];
    double strike[libor_nopt];
    aad::ad<T> V[libor_nopt][41];
    bool b[libor_nopt];
    aad::ad<T> P[libor_nopt + 1];
    aad::ad<T> disc[Nmat + 1];
    for (int i = 0; i < N; ++i) {
        Lr[0][i] = +L0[i];
    }
    for (int n = 0; n < Nmat; ++n) {
        sm[n][n] = T(0);
        for (int i = n + 1; i < N; ++i) {
            v[n][i] = +lam[i - n - 1];
            sm[n][i] = sm[n][i - 1] + v[n][i] * delta * Lr[n][i] / (T(1) + delta * Lr[n][i]);
            Lr[n + 1][i] = Lr[n][i] * aad::exp((v[n][i] * sm[n][i] - T(0.5) * v[n][i] * v[n][i]) * delta + v[n][i] * sqh * Z[n]);
        }
    }
    B[Nmat] = T(1);
    for (int j = Nmat; j < N; ++j) {
        B[j + 1] = B[j] / (T(1) + delta * Lr[Nmat][j]);
    }
    P[0] = T(0);
    for (int k = 0; k < libor_nopt; ++k) {
        len[k]    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        strike[k] = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        V[k][0] = T(0);
        for (int i = Nmat; i < Nmat + len[k]; ++i) {
            V[k][i - Nmat + 1] = V[k][i - Nmat] + delta * B[i + 1] * (Lr[Nmat][i] - T(strike[k]));
        }
        b[k] = (V[k][len[k]].v > T(0));
        if (b[k]) { P[k + 1] = P[k] + V[k][len[k]]; } else { P[k + 1] = +P[k]; }
    }
    disc[0] = T(1);
    for (int n = 0; n < Nmat; ++n) {
        disc[n + 1] = disc[n] / (T(1) + delta * Lr[n][n]);
    }
    out = disc[Nmat] * P[libor_nopt];
    // ---- reverse sweep ----
    adj(out) = disc[Nmat] * P[libor_nopt];
    for (int n = Nmat - 1; n >= 0; --n) {
        adj(disc[n + 1]) = disc[n] / (T(1) + delta * Lr[n][n]);
    }
    adj(disc[0]) = T(1);
    for (int k = libor_nopt - 1; k >= 0; --k) {
        if (b[k]) { adj(P[k + 1]) = P[k] + V[k][len[k]]; } else { adj(P[k + 1]) = +P[k]; }
        for (int i = Nmat + len[k] - 1; i >= Nmat; --i) {
            adj(V[k][i - Nmat + 1]) = V[k][i - Nmat] + delta * B[i + 1] * (Lr[Nmat][i] - T(strike[k]));
        }
        adj(V[k][0]) = T(0);
    }
    adj(P[0]) = T(0);
    for (int j = N - 1; j >= Nmat; --j) {
        adj(B[j + 1]) = B[j] / (T(1) + delta * Lr[Nmat][j]);
    }
    adj(B[Nmat]) = T(1);
    for (int n = Nmat - 1; n >= 0; --n) {
        for (int i = N - 1; i >= n + 1; --i) {
            adj(Lr[n + 1][i]) = Lr[n][i] * aad::exp((v[n][i] * sm[n][i] - T(0.5) * v[n][i] * v[n][i]) * delta + v[n][i] * sqh * Z[n]);
            adj(sm[n][i]) = sm[n][i - 1] + v[n][i] * delta * Lr[n][i] / (T(1) + delta * Lr[n][i]);
            adj(v[n][i]) = +lam[i - n - 1];
        }
        adj(sm[n][n]) = T(0);
    }
    for (int i = N - 1; i >= 0; --i) {
        adj(Lr[0][i]) = +L0[i];
    }
}
