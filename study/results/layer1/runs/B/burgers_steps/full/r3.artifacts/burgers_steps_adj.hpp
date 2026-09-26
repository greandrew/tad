// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// u0[0..M-1] is a pure-input array (const in the forward); the in-place state u[] of the forward is the per-step local
// u[n][i] (R5), the per-step flux array F[] is F[n][i]. The wave speed a only feeds the predicate: recorded in b[n][i]
// from .v (R4, R7). The accumulator J is the per-cell local Js[i]; the return value is the trailing output J.
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& J) {
    // TBR: u[n][i] stored per step (R5); F[n][i] stored per step (R5); b[n][i] recorded per step from .v (R4, R5); Js[i] stored per iteration (R5); no external state written, no snapshot
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;   // dt / dx
    aad::ad<T> u[N + 1][M];
    aad::ad<T> F[N][M];
    bool b[N][M];
    aad::ad<T> Js[M + 1];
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
    Js[0] = T(0);
    for (int i = 0; i < M; ++i) {
        Js[i + 1] = Js[i] + u[N][i] * u[N][i];
    }
    J = +Js[M];
    // ---- reverse sweep ----
    adj(J) = +Js[M];
    for (int i = M - 1; i >= 0; --i) {
        adj(Js[i + 1]) = Js[i] + u[N][i] * u[N][i];
    }
    adj(Js[0]) = T(0);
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
