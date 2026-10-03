// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps.
// Scalar-return function with a differentiated array input u0[M] and J as the trailing output. The in-place state u of
// the forward is U[n][i] (cell i after n steps, R5); the per-step flux array F is F[n][i]; the running sum J is Js[i]
// (Js[0] = 0). The wave speed a only feeds the upwind predicate, so it is a plain T computed from .v (R7) and the
// decision is recorded in b[n][i] (R4); at a = 0 the derivative is that of the arm taken (a >= 0: upwind cell i).
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& J) {
    // TBR: burgers_lambda constexpr scalar (R7); U[n][i] stored per step (R5); a plain T from .v, dead after b (R7); b[n][i] recorded per step and interface (R4, R5); F[n][i] stored per step (R5); Js[i] stored per iteration (R5); no external state written, no snapshot
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;   // dt / dx
    aad::ad<T> U[N + 1][M];
    aad::ad<T> F[N][M];
    bool b[N][M];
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
