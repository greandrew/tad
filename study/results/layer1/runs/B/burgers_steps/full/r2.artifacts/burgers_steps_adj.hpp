// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// u0[0..M-1] is a read-only array input (M slots, accumulated). The overwritten state u[i] is the per-step array u[n][i];
// the wave speed a is only read by the predicate, so it is not differentiated (R7) and lives in the recorded b[n][i].
// The sum J = 0 + u0^2 + ... has its first iteration peeled (J[0] = u*u, bitwise equal) so no ad<T> holds the constant 0 (R7).
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& out) {
    // TBR: u[n][i] stored per step (R5); F[n][i] stored per step (R5); b[n][i] recorded per step from .v (R4, R5); J[i] stored per iteration (R5)
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;   // dt / dx
    aad::ad<T> u[N + 1][M];
    aad::ad<T> F[N][M];
    bool b[N][M];
    aad::ad<T> J[M];
    for (int i = 0; i < M; ++i) { u[0][i] = +u0[i]; }
    for (int n = 0; n < N; ++n) {
        for (int i = 0; i < M; ++i) {
            b[n][i] = (T(0.5) * (u[n][i].v + u[n][(i + 1) % M].v) >= T(0));
            if (b[n][i]) { F[n][i] = T(0.5) * u[n][i] * u[n][i]; } else { F[n][i] = T(0.5) * u[n][(i + 1) % M] * u[n][(i + 1) % M]; }
        }
        for (int i = 0; i < M; ++i) { u[n + 1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][(i + M - 1) % M]); }
    }
    J[0] = u[N][0] * u[N][0];
    for (int i = 1; i < M; ++i) { J[i] = J[i - 1] + u[N][i] * u[N][i]; }
    out = +J[M - 1];
    // ---- reverse sweep ----
    adj(out) = +J[M - 1];
    for (int i = M - 1; i >= 1; --i) { adj(J[i]) = J[i - 1] + u[N][i] * u[N][i]; }
    adj(J[0]) = u[N][0] * u[N][0];
    for (int n = N - 1; n >= 0; --n) {
        for (int i = M - 1; i >= 0; --i) { adj(u[n + 1][i]) = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][(i + M - 1) % M]); }
        for (int i = M - 1; i >= 0; --i) {
            if (b[n][i]) { adj(F[n][i]) = T(0.5) * u[n][i] * u[n][i]; } else { adj(F[n][i]) = T(0.5) * u[n][(i + 1) % M] * u[n][(i + 1) % M]; }
        }
    }
    for (int i = M - 1; i >= 0; --i) { adj(u[0][i]) = +u0[i]; }
}
