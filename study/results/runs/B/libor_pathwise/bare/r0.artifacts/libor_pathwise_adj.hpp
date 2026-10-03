// src/adjoint/libor_pathwise_adj.hpp — adjoint of src/forward/tierB/libor_pathwise.hpp::libor_pathwise.
// Scalar-return function: L0[0..N-1] and lam[0..N-2] are differentiated pure inputs (never written), Z[0..Nmat-1]
// is not differentiated (R7) and comes in as plain T; the discounted payoff is the trailing ad<T>& output.
// The forward's in-place rates L[i] are SSA-renamed per step: L[n][i] is rate i after n steps (R5). Step n
// writes only i >= n+1, so rate i is last written at step min(i, Nmat) - 1: the frozen L_n (n < Nmat) used in
// the discount is L[n][n], the rates used at expiry (i >= Nmat) are L[Nmat][i]. Entries L[n][i], i < n, are
// never written or read. The running drift sum of step n is sm[n][i] (sm[n][n] = 0, the sum through term i),
// the bond chain B[j], each swap value's running sum Vs[k][m], the payoff P[k] and the discount D[n] are stored
// per iteration (R5). The volatility copy v = lam[i - n - 1] is read as the leaf itself. The swaption exercise
// test V > 0 is recorded as pk[k] from .v (R4); the else arm (payoff unchanged) is the identity P[k+1] = +P[k].
#pragma once
#include <aad/aad.hpp>

template <int Nmat, class T>
AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat],
                               aad::ad<T>& out) {
    // TBR: libor_delta, libor_nopt R7 constexpr constants; delta, sqh plain T (R7); Z R7 input, read only; L[n][i] stored per step (R5); sm[n][i] stored per term (R5); B[j] stored per iteration (R5); Vs[k][m] stored per term (R5); pk[k] recorded per swaption from .v (R4, R5); P[k] stored per swaption (R5); D[n] stored per iteration (R5); no external state written, no snapshot
    // ARGS: L0 uniform; lam uniform
    // ---- forward sweep ----
    constexpr double libor_delta = 0.25;
    constexpr int    libor_nopt  = 15;
    constexpr int    N = Nmat + 40;
    const T delta = T(libor_delta);
    const T sqh = aad::sqrt(delta);
    aad::ad<T> L[Nmat + 1][N];
    aad::ad<T> sm[Nmat][N];
    aad::ad<T> B[N + 1];
    aad::ad<T> Vs[libor_nopt][41];
    bool pk[libor_nopt];
    aad::ad<T> P[libor_nopt + 1];
    aad::ad<T> D[Nmat + 1];
    for (int i = 0; i < N; ++i) {
        L[0][i] = +L0[i];
    }
    for (int n = 0; n < Nmat; ++n) {
        sm[n][n] = T(0);
        for (int i = n + 1; i < N; ++i) {
            sm[n][i] = sm[n][i - 1] + lam[i - n - 1] * delta * L[n][i] / (T(1) + delta * L[n][i]);
            L[n + 1][i] = L[n][i] * aad::exp((lam[i - n - 1] * sm[n][i] - T(0.5) * lam[i - n - 1] * lam[i - n - 1]) * delta
                                             + lam[i - n - 1] * sqh * Z[n]);
        }
    }
    B[Nmat] = T(1);
    for (int j = Nmat; j < N; ++j) {
        B[j + 1] = B[j] / (T(1) + delta * L[Nmat][j]);
    }
    P[0] = T(0);
    for (int k = 0; k < libor_nopt; ++k) {
        const int    len    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        const double strike = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        Vs[k][0] = T(0);
        for (int i = Nmat; i < Nmat + len; ++i) {
            Vs[k][i - Nmat + 1] = Vs[k][i - Nmat] + delta * B[i + 1] * (L[Nmat][i] - T(strike));
        }
        pk[k] = (Vs[k][len].v > T(0));
        if (pk[k]) { P[k + 1] = P[k] + Vs[k][len]; } else { P[k + 1] = +P[k]; }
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
        const int    len    = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
        const double strike = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
        if (pk[k]) { adj(P[k + 1]) = P[k] + Vs[k][len]; } else { adj(P[k + 1]) = +P[k]; }
        for (int i = Nmat + len - 1; i >= Nmat; --i) {
            adj(Vs[k][i - Nmat + 1]) = Vs[k][i - Nmat] + delta * B[i + 1] * (L[Nmat][i] - T(strike));
        }
        adj(Vs[k][0]) = T(0);
    }
    adj(P[0]) = T(0);
    for (int j = N - 1; j >= Nmat; --j) {
        adj(B[j + 1]) = B[j] / (T(1) + delta * L[Nmat][j]);
    }
    adj(B[Nmat]) = T(1);
    for (int n = Nmat - 1; n >= 0; --n) {
        for (int i = N - 1; i >= n + 1; --i) {
            adj(L[n + 1][i]) = L[n][i] * aad::exp((lam[i - n - 1] * sm[n][i] - T(0.5) * lam[i - n - 1] * lam[i - n - 1]) * delta
                                                  + lam[i - n - 1] * sqh * Z[n]);
            adj(sm[n][i]) = sm[n][i - 1] + lam[i - n - 1] * delta * L[n][i] / (T(1) + delta * L[n][i]);
        }
        adj(sm[n][n]) = T(0);
    }
    for (int i = N - 1; i >= 0; --i) {
        adj(L[0][i]) = +L0[i];
    }
}
