// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// u0[0..M-1] is a read-only array input (M slots, accumulated); the return value J is the trailing output.
// The in-place state u[i] is stored per time step as u[n][i] (R5); the wave speed a is only a predicate, recorded as b[n][i] (R4).
// The periodic neighbour indices ip = (i + 1) % M and im = (i + M - 1) % M are written inline so both sweeps share the statement text.
// The first iteration of the J sum is peeled (s[0] = u[N][0] * u[N][0]) so no ad<T> holds the constant S(0) (R7); requires M >= 1.
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& J) {
    // TBR: u[n][i] stored per step (R5); b[n][i] recorded per step from .v (R4, R5); F[n][i] stored per step (R5); s[i] stored per iteration (R5)
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;   // dt / dx
    aad::ad<T> u[N + 1][M];
    aad::ad<T> F[N][M];
    bool b[N][M];
    aad::ad<T> s[M];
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
    s[0] = u[N][0] * u[N][0];
    for (int i = 1; i < M; ++i) {
        s[i] = s[i - 1] + u[N][i] * u[N][i];
    }
    J = +s[M - 1];
    // ---- reverse sweep ----
    adj(J) = +s[M - 1];
    for (int i = M - 1; i >= 1; --i) {
        adj(s[i]) = s[i - 1] + u[N][i] * u[N][i];
    }
    adj(s[0]) = u[N][0] * u[N][0];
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
