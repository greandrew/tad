// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// Scalar-return function: the M-cell initial state u0 is the differentiated input, J the trailing output. The in-place
// state u[i] of the forward is u[n][i] after n steps (R5); the flux of step n is F[n][i]; the wave speed a is used only
// in the predicate, so it is not differentiated (R7) and the branch is recorded in b[n][i] from .v (R4).
// The first term of the sum is peeled (J[0] = u[N][0] * u[N][0]) so no ad<T> holds the constant S(0) (R7); M >= 1.
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& out) {
    // TBR: burgers_lambda constexpr (R7); u[n][i] stored per step and cell (R5); b[n][i] recorded per step and cell from .v (R4, R5); F[n][i] stored per step and cell (R5); J[i] stored per iteration (R5)
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;
    aad::ad<T> u[N + 1][M];
    bool b[N][M];
    aad::ad<T> F[N][M];
    aad::ad<T> J[M];
    for (int i = 0; i < M; ++i) {
        u[0][i] = +u0[i];
    }
    for (int n = 0; n < N; ++n) {
        for (int i = 0; i < M; ++i) {
            b[n][i] = (T(0.5) * (u[n][i].v + u[n][(i + 1) % M].v) >= T(0));
            if (b[n][i]) { F[n][i] = T(0.5) * u[n][i] * u[n][i]; } else { F[n][i] = T(0.5) * u[n][(i + 1) % M] * u[n][(i + 1) % M]; }
        }
        for (int i = 0; i < M; ++i) {
            u[n + 1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][(i + M - 1) % M]);
        }
    }
    J[0] = u[N][0] * u[N][0];
    for (int i = 1; i < M; ++i) {
        J[i] = J[i - 1] + u[N][i] * u[N][i];
    }
    out = +J[M - 1];
    // ---- reverse sweep ----
    adj(out) = +J[M - 1];
    for (int i = M - 1; i >= 1; --i) {
        adj(J[i]) = J[i - 1] + u[N][i] * u[N][i];
    }
    adj(J[0]) = u[N][0] * u[N][0];
    for (int n = N - 1; n >= 0; --n) {
        for (int i = M - 1; i >= 0; --i) {
            adj(u[n + 1][i]) = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][(i + M - 1) % M]);
        }
        for (int i = M - 1; i >= 0; --i) {
            if (b[n][i]) { adj(F[n][i]) = T(0.5) * u[n][i] * u[n][i]; } else { adj(F[n][i]) = T(0.5) * u[n][(i + 1) % M] * u[n][(i + 1) % M]; }
        }
    }
    for (int i = M - 1; i >= 0; --i) {
        adj(u[0][i]) = +u0[i];
    }
}
