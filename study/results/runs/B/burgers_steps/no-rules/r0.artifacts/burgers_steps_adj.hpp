// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// u0[M] is a pure-input array; the scalar return J is the trailing output. The in-place state u[i] after n steps is the
// SSA local U[n][i]; the per-step flux array F is F[n][i]; the running sum J is Js[i]. The wave speed a only feeds the
// branch predicate, so it is a plain T from .v and the branch is recorded in b[n][i]. Trip counts N, M are compile-time.
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& J) {
    // TBR: burgers_lambda (stmt 0) constexpr constant; U[n][i] (stmts 1, 7) stored per step; ip (stmt 2) int recomputed; a (stmt 3) plain T not differentiated; b[n][i] (stmt 4) recorded per step from .v; F[n][i] (stmt 5) stored per step; im (stmt 6) int recomputed; Js[i] (stmts 8-9) stored per iteration
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;
    aad::ad<T> U[N + 1][M];
    bool b[N][M];
    aad::ad<T> F[N][M];
    aad::ad<T> Js[M + 1];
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
    Js[0] = T(0);
    for (int i = 0; i < M; ++i) {
        Js[i + 1] = Js[i] + U[N][i] * U[N][i];
    }
    J = +Js[M];
    // ---- reverse sweep ----
    adj(J) = +Js[M];
    for (int i = M - 1; i >= 0; --i) {
        adj(Js[i + 1]) = Js[i] + U[N][i] * U[N][i];
    }
    adj(Js[0]) = T(0);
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
