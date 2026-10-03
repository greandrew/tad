// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise (derived by hand).
// Scalar-return function: L0[N] and lam[N-1] are differentiated pure input arrays, Z[Nmat] is path data (R7, plain T),
// the discounted payoff is the trailing output. The forward's in-place rates are SSA-renamed: L[n][i] is rate i after
// n updates; rate i is updated at steps 0 .. i-1 only, so at step n it reads L[n][i] (i > n), is frozen at maturity as
// L[n][n], and holds L[Nmat][i] at expiry (i >= Nmat); L[n][i] with n > i is never assigned or read. The running drift
// sum of step n is sm[n][i] (the sum before term i), the volatility copy v = lam[i-n-1] is read from lam directly, and
// delta, sqh, len and strike are R7 constants recomputed in each sweep. The payoff's conditional update is renamed
// P[k+1] = P[k] + V on the taken arm and P[k+1] = +P[k] otherwise, with the decision recorded in b[k] (R4).
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat],
                               aad::ad<T>& out) {
    // TBR: libor_delta, libor_nopt, N constexpr (R7); delta, sqh plain T (R7); L[n][i] stored per update (R5); sm[n][i] stored per step and term (R5); B[j] stored per iteration (R5); V[k][j] stored per swaption and term (R5); b[k] recorded per swaption from V[k][len].v (R4, R5); P[k] stored per swaption (R5); D[n] stored per iteration (R5); no external state written, no snapshot
    // ARGS: L0 uniform; lam uniform
    // ---- forward sweep ----
    constexpr double libor_delta = 0.25;
    constexpr int    libor_nopt  = 15;
    constexpr int    N = Nmat + 40;
    const T delta = T(libor_delta);
    const T sqh = aad::sqrt(delta);
    aad::ad<T> L[Nmat + 1][N];
    aad::ad<T> sm[Nmat][N + 1];
    aad::ad<T> B[N + 1];
    aad::ad<T> V[libor_nopt][41];
    bool b[libor_nopt];
    aad::ad<T> P[libor_nopt + 1];
    aad::ad<T> D[Nmat + 1];
    for (int i = 0; i < N; ++i) {
        L[0][i] = +L0[i];
    }
    for (int n = 0; n < Nmat; ++n) {
        sm[n][n + 1] = T(0);
        for (int i = n + 1; i < N; ++i) {
            sm[n][i + 1] = sm[n][i] + lam[i - n - 1] * delta * L[n][i] / (T(1) + delta * L[n][i]);
            L[n + 1][i] = L[n][i] * aad::exp((lam[i - n - 1] * sm[n][i + 1] - T(0.5) * lam[i - n - 1] * lam[i - n - 1]) * delta + lam[i - n - 1] * sqh * Z[n]);
        }
    }
    B[Nmat] = T(1);
    for (int j = Nmat; j < N; ++j) {
        B[j + 1] = B[j] / (T(1) + delta * L[Nmat][j]);
    }
    P[0] = T(0);
    for (int k = 0; k < libor_nopt; ++k) {
        const int len    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        const T   strike = k % 3 == 0 ? T(0.045) : k % 3 == 1 ? T(0.05) : T(0.055);
        V[k][0] = T(0);
        for (int i = Nmat; i < Nmat + len; ++i) {
            V[k][i - Nmat + 1] = V[k][i - Nmat] + delta * B[i + 1] * (L[Nmat][i] - strike);
        }
        b[k] = (V[k][len].v > T(0));
        if (b[k]) { P[k + 1] = P[k] + V[k][len]; } else { P[k + 1] = +P[k]; }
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
        const int len    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        const T   strike = k % 3 == 0 ? T(0.045) : k % 3 == 1 ? T(0.05) : T(0.055);
        if (b[k]) { adj(P[k + 1]) = P[k] + V[k][len]; } else { adj(P[k + 1]) = +P[k]; }
        for (int i = Nmat + len - 1; i >= Nmat; --i) {
            adj(V[k][i - Nmat + 1]) = V[k][i - Nmat] + delta * B[i + 1] * (L[Nmat][i] - strike);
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
            adj(L[n + 1][i]) = L[n][i] * aad::exp((lam[i - n - 1] * sm[n][i + 1] - T(0.5) * lam[i - n - 1] * lam[i - n - 1]) * delta + lam[i - n - 1] * sqh * Z[n]);
            adj(sm[n][i + 1]) = sm[n][i] + lam[i - n - 1] * delta * L[n][i] / (T(1) + delta * L[n][i]);
        }
        adj(sm[n][n + 1]) = T(0);
    }
    for (int i = N - 1; i >= 0; --i) {
        adj(L[0][i]) = +L0[i];
    }
}
