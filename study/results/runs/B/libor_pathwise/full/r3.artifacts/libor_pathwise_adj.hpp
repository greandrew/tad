// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise (derived via derive-adjoint).
// Scalar-return function: the differentiated arrays L0[N], lam[N-1] (N = Nmat + 40) are pure inputs, Z[Nmat] is R7 and keeps
// its forward type, the return value is the trailing ad<T>& output. The forward's in-place local L[i] is SSA-renamed per step:
// L[n][i] is rate i after n steps (only i > n-1 is assigned at step n), so the frozen rate L_i is L[min(i, Nmat)][i]. The
// running sums sum[n][i], V[k][i], payoff[k], disc[n] and the volatility copy v[n][i] are stored per iteration (R5); the
// swaption lengths len[k] and strikes strike[k] are R7 control constants recorded in the forward sweep, read by the reverse
// loop bounds; the exercise decision V_k > 0 is recorded in b[k] (R4). The forward's missing else arm (payoff unchanged) is
// the SSA identity copy payoff[k + 1] = +payoff[k] (R1, R8).
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat], aad::ad<T>& out) {
    // TBR: libor_delta, libor_nopt, N constexpr scalars (R7); delta (stmt 1) plain T, live (R7); sqh (stmt 2) plain T, live (R7); L[n][i] stored per step (R5); sum[n][i] stored per step (R5); v[n][i] stored per step (R5); B[j] stored per iteration (R5); payoff[k] stored per iteration (R5); len[k] plain int, recorded per iteration (R7, R5); strike[k] plain double, recorded per iteration (R7, R5); V[k][i] stored per iteration (R5); b[k] recorded per iteration from .v (R4, R5); disc[n] stored per iteration (R5); no external state written, no snapshot
    // ARGS: L0 uniform; lam uniform
    // ---- forward sweep ----
    constexpr double libor_delta = 0.25;
    constexpr int    libor_nopt  = 15;
    constexpr int    N = Nmat + 40;
    aad::ad<T> L[Nmat + 1][N];
    aad::ad<T> sum[Nmat][N];
    aad::ad<T> v[Nmat][N];
    aad::ad<T> B[N + 1];
    aad::ad<T> payoff[libor_nopt + 1];
    int len[libor_nopt];
    double strike[libor_nopt];
    aad::ad<T> V[libor_nopt][N + 1];
    bool b[libor_nopt];
    aad::ad<T> disc[Nmat + 1];
    const T delta = T(libor_delta);
    const T sqh = aad::sqrt(delta);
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
        V[k][Nmat] = T(0);
        for (int i = Nmat; i < Nmat + len[k]; ++i) {
            V[k][i + 1] = V[k][i] + delta * B[i + 1] * (L[Nmat][i] - T(strike[k]));
        }
        b[k] = (V[k][Nmat + len[k]].v > T(0));
        if (b[k]) { payoff[k + 1] = payoff[k] + V[k][Nmat + len[k]]; } else { payoff[k + 1] = +payoff[k]; }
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
        if (b[k]) { adj(payoff[k + 1]) = payoff[k] + V[k][Nmat + len[k]]; } else { adj(payoff[k + 1]) = +payoff[k]; }
        for (int i = Nmat + len[k] - 1; i >= Nmat; --i) {
            adj(V[k][i + 1]) = V[k][i] + delta * B[i + 1] * (L[Nmat][i] - T(strike[k]));
        }
        adj(V[k][Nmat]) = T(0);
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
