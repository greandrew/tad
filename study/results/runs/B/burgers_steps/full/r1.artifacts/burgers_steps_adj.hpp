// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// Scalar-return function: u0[0..M-1] is a read-only array input (M slots, accumulated), J the trailing output. The
// loop-carried state u of the forward is u[n][i] (R5); the flux of step n is F[n][i]; the upwind predicate on the wave
// speed a = 0.5 (u_i + u_ip) is recorded in b[n][i] from .v (a feeds only the predicate, so it is not an ad<T> local, R7).
// The sum J = 0 + ... is peeled (J[0] = u[N][0] * u[N][0]) so no ad<T> holds the constant 0 (R7); requires N >= 1, M >= 1.
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& out) {
    // TBR: burgers_lambda (stmt 0) constexpr scalar, live (R7); u[n][i] stored per step (R5); b[n][i] recorded per step from .v (R4, R5); F[n][i] stored per step (R5); J[i] (stmts 5-6) live
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;
    aad::ad<T> u[N + 1][M];
    aad::ad<T> F[N][M];
    bool b[N][M];
    aad::ad<T> J[M];
    for (int i = 0; i < M; ++i) {
        u[0][i] = +u0[i];
    }
    for (int n = 0; n < N; ++n) {
        for (int i = 0; i < M; ++i) {
            const int ip = (i + 1) % M;
            b[n][i] = (T(0.5) * (u[n][i].v + u[n][ip].v) >= T(0));
            if (b[n][i]) { F[n][i] = T(0.5) * u[n][i] * u[n][i]; } else { F[n][i] = T(0.5) * u[n][ip] * u[n][ip]; }
        }
        for (int i = 0; i < M; ++i) {
            const int im = (i + M - 1) % M;
            u[n + 1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im]);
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
            const int im = (i + M - 1) % M;
            adj(u[n + 1][i]) = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im]);
        }
        for (int i = M - 1; i >= 0; --i) {
            const int ip = (i + 1) % M;
            if (b[n][i]) { adj(F[n][i]) = T(0.5) * u[n][i] * u[n][i]; } else { adj(F[n][i]) = T(0.5) * u[n][ip] * u[n][ip]; }
        }
    }
    for (int i = M - 1; i >= 0; --i) {
        adj(u[0][i]) = +u0[i];
    }
}
