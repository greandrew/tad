// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise (derived via derive-adjoint).
// Z (normal increments) is not differentiated (R7) and keeps its forward type; delta, sqh, len[k], strike[k] are R7 plain locals.
// The forward's in-place rate vector L[i] is split into per-step rows L[n][i] (rate i after n steps, R5): row n is assigned
// only for i >= n (rates i <= n are frozen), which is exactly the set every later statement reads — the final rate i is
// L[i < Nmat ? i : Nmat][i]. The loop-local copy v = lam[i - n - 1] is the SSA local v[n][i] = +lam[i - n - 1] (R8).
// The source-level `if (V > 0)` is recorded per swaption in b[k] (R4); its missing else arm is the value copy +P[k] (R1).
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat],
                               aad::ad<T>& out) {
    // TBR: L[n][i] stored per step (R5); v[n][i] stored per step (R5); sum[n][i] stored per step (R5); B[j] stored per period (R5); len[k], strike[k] plain R7 per swaption; V[k][m] stored per swaption and period (R5); b[k] recorded per swaption from .v (R4, R5); P[k] stored per swaption (R5); D[n] stored per period (R5); no external state written, no snapshot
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
    int        len[libor_nopt];
    double     strike[libor_nopt];
    aad::ad<T> V[libor_nopt][41];
    bool       b[libor_nopt];
    aad::ad<T> P[libor_nopt + 1];
    aad::ad<T> D[Nmat + 1];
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
    P[0] = T(0);
    for (int k = 0; k < libor_nopt; ++k) {
        len[k]    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        strike[k] = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        V[k][0] = T(0);
        for (int i = Nmat; i < Nmat + len[k]; ++i) {
            V[k][i - Nmat + 1] = V[k][i - Nmat] + delta * B[i + 1] * (L[Nmat][i] - T(strike[k]));
        }
        b[k] = (V[k][len[k]].v > T(0));
        if (b[k]) { P[k + 1] = P[k] + V[k][len[k]]; } else { P[k + 1] = +P[k]; }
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
        if (b[k]) { adj(P[k + 1]) = P[k] + V[k][len[k]]; } else { adj(P[k + 1]) = +P[k]; }
        for (int i = Nmat + len[k] - 1; i >= Nmat; --i) {
            adj(V[k][i - Nmat + 1]) = V[k][i - Nmat] + delta * B[i + 1] * (L[Nmat][i] - T(strike[k]));
        }
        adj(V[k][0]) = T(0);
    }
    adj(P[0]) = T(0);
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
