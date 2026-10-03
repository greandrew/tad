// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// Scalar-return function: u0[M] is a pure-input array (read, never written), J the trailing output. The in-place state
// u[i] after step n is the SSA local U[n][i] (R5); the per-step flux F[i] is F[n][i]; the running sum J is J[i].
// The wave speed a is used only in the upwind predicate, so it is a plain T from .v (R7) and the decision is recorded in
// b[n][i] (R4). ip, im are control integers (periodic neighbour indices), recomputed identically in the reverse loops.
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& out) {
    // TBR: burgers_lambda (stmt 0) constexpr R7 constant; U[n][i] (stmts 1, 5) stored per step (R5); a (stmt 2) plain T from .v, predicate only, not needed in reverse (R7); b[n][i] (stmt 3) recorded per step from .v (R4, R5); F[n][i] (stmt 4) stored per step (R5); J[i] (stmts 6-7) stored per iteration (R5); no external state written, no snapshot
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;
    aad::ad<T> U[N + 1][M];
    aad::ad<T> F[N][M];
    bool b[N][M];
    aad::ad<T> J[M + 1];
    for (int i = 0; i < M; ++i) {
        U[0][i] = +u0[i];
    }
    for (int n = 0; n < N; ++n) {
        for (int i = 0; i < M; ++i) {
            const int ip = (i + 1) % M;
            const T a = T(0.5) * (U[n][i].v + U[n][ip].v);
            b[n][i] = (a >= T(0));
            if (b[n][i]) {
                F[n][i] = T(0.5) * U[n][i] * U[n][i];
            } else {
                F[n][i] = T(0.5) * U[n][ip] * U[n][ip];
            }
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
            if (b[n][i]) {
                adj(F[n][i]) = T(0.5) * U[n][i] * U[n][i];
            } else {
                adj(F[n][i]) = T(0.5) * U[n][ip] * U[n][ip];
            }
        }
    }
    for (int i = M - 1; i >= 0; --i) {
        adj(U[0][i]) = +u0[i];
    }
}
