// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// Scalar-return function: the initial state u0[M] is the differentiated input, J the trailing output. The in-place state u of
// the forward is U[n][i] (cell i after n steps, R5); the per-step flux array F is F[n][i]; the running sum J is J[i]. The wave
// speed a only feeds the upwind predicate, so it is a plain T from .v (R7) and its decision is recorded in b[n][i] (R4).
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& out) {
    // TBR: U[n][i] stored per step and cell (R5); a plain T (R7), read only by the predicate, not needed in reverse; b[n][i] recorded per step and interface from .v (R4, R5); F[n][i] stored per step and interface (R5); J[i] stored per iteration (R5)
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;
    aad::ad<T> U[N + 1][M];
    bool b[N][M];
    aad::ad<T> F[N][M];
    aad::ad<T> J[M + 1];
    for (int i = 0; i < M; ++i) {
        U[0][i] = +u0[i];
    }
    for (int n = 0; n < N; ++n) {
        for (int i = 0; i < M; ++i) {
            const int ip = (i + 1) % M;
            const T a = T(0.5) * (U[n][i].v + U[n][ip].v);
            b[n][i] = (a >= T(0));
            if (b[n][i]) { F[n][i] = T(0.5) * U[n][i] * U[n][i]; } else { F[n][i] = T(0.5) * U[n][ip] * U[n][ip]; }
        }
        for (int i = 0; i < M; ++i) {
            const int im = (i + M - 1) % M;
            U[n + 1][i] = U[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im]);
        }
    }
    J[0] = T(0);
    for (int i = 0; i < M; ++i) {
        J[i + 1] = J[i] + U[N][i] * U[N][i];
    }
    out = +J[M];
    // ---- reverse sweep ----
    adj(out) = +J[M];
    for (int i = M - 1; i >= 0; --i) {
        adj(J[i + 1]) = J[i] + U[N][i] * U[N][i];
    }
    adj(J[0]) = T(0);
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
    for (int i = M - 1; i >= 0; --i) {
        adj(U[0][i]) = +u0[i];
    }
}
