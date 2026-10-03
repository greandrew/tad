// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// Array parameter (DESIGN §4): u0[M] is a pure differentiated input, read only in its copy into U[0][i] (R8).
// The in-place state u is a local: cell i after n steps is the SSA local U[n][i]; the update of step n reads only
// U[n][·] and the fluxes F[n][·] of the same step, so each step is one new row. The wave speed a is used only in the
// predicate and is not differentiated (R7): a plain T from .v. The running sum J is Js[i] (Js[0] = T(0)).
// burgers_lambda is the forward's function-local constexpr scalar, kept as a plain R7 constant (§8).
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& out) {
    // TBR: burgers_lambda (stmt 0) R7 constexpr constant; U[n][i] stored per step (R5); a (stmt 2) plain T from .v, forward only (R7); b[n][i] recorded per step from .v (R4, R5); F[n][i] stored per step (R5); Js[i] stored per iteration (R5)
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;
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
    out = +Js[M];
    // ---- reverse sweep ----
    adj(out) = +Js[M];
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
