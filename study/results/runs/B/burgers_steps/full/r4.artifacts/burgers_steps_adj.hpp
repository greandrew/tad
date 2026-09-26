// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// Scalar-return function: u0[0..M-1] is a read-only array input (M slots, accumulated), J the trailing output. The in-place
// state u of step n is U[n][i] (R5); the fluxes of step n are F[n][i], all computed from U[n] before the update; the wave
// speed a is only a predicate (R7), recorded as b[n][i] (R4). The J sum's first iteration is peeled (J[0] = U[N][0]^2,
// bitwise 0 + u^2) so no ad<T> holds the constant S(0) (R7); requires M >= 1.
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& out) {
    // TBR: burgers_lambda constexpr scalar (R7); U[n][i] stored per step (R5); F[n][i] stored per step (R5); b[n][i] recorded per iteration from .v (R4, R5); J[i] stored per iteration (R5)
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;
    aad::ad<T> U[N + 1][M];
    aad::ad<T> F[N][M];
    bool b[N][M];
    aad::ad<T> J[M];
    for (int i = 0; i < M; ++i) { U[0][i] = +u0[i]; }
    for (int n = 0; n < N; ++n) {
        for (int i = 0; i < M; ++i) {
            const int ip = (i + 1) % M;
            b[n][i] = (T(0.5) * (U[n][i].v + U[n][ip].v) >= T(0));
            if (b[n][i]) { F[n][i] = T(0.5) * U[n][i] * U[n][i]; } else { F[n][i] = T(0.5) * U[n][ip] * U[n][ip]; }
        }
        for (int i = 0; i < M; ++i) {
            const int im = (i + M - 1) % M;
            U[n + 1][i] = U[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im]);
        }
    }
    J[0] = U[N][0] * U[N][0];
    for (int i = 1; i < M; ++i) { J[i] = J[i - 1] + U[N][i] * U[N][i]; }
    out = +J[M - 1];
    // ---- reverse sweep ----
    adj(out) = +J[M - 1];
    for (int i = M - 1; i >= 1; --i) { adj(J[i]) = J[i - 1] + U[N][i] * U[N][i]; }
    adj(J[0]) = U[N][0] * U[N][0];
    for (int n = N - 1; n >= 0; --n) {
        for (int i = M - 1; i >= 0; --i) {
            const int im = (i + M - 1) % M;
            adj(U[n + 1][i]) = U[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im]);
        }
        for (int i = M - 1; i >= 0; --i) {
            const int ip = (i + 1) % M;
            if (b[n][i]) { adj(F[n][i]) = T(0.5) * U[n][i] * U[n][i]; } else { adj(F[n][i]) = T(0.5) * U[n][ip] * U[n][ip]; }
        }
    }
    for (int i = M - 1; i >= 0; --i) { adj(U[0][i]) = +u0[i]; }
}
