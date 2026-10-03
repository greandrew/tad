// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// The in-place state array u is a local: cell i after step n is the SSA local U[n][i] (U[0] the copy of u0, R8);
// the flux through interface i + 1/2 at step n is F[n][i]. The upwind branch a >= 0 is recorded per step and
// interface from .v (b[n][i]), with a computed exactly as the forward does, so ties (a == 0) take the same arm.
// The running sum of squares is Js[i] (Js[0] = 0). Trip counts are N and M only (data-independent, R5).
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& out) {
    // TBR: burgers_lambda plain R7 constant (stmt 0); U[n][i] stored per step and cell (R5); F[n][i] stored per step and interface (R5); b[n][i] recorded per step and interface from .v (R4, R5); Js[i] stored per iteration (R5); no external state written, no snapshot
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;   // dt / dx
    aad::ad<T> U[N + 1][M];
    aad::ad<T> F[N > 0 ? N : 1][M];
    bool b[N > 0 ? N : 1][M];
    aad::ad<T> Js[M + 1];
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
            if (b[n][i]) { adj(F[n][i]) = T(0.5) * U[n][i] * U[n][i]; } else { adj(F[n][i]) = T(0.5) * U[n][ip] * U[n][ip]; }
        }
    }
    for (int i = M - 1; i >= 0; --i) {
        adj(U[0][i]) = +u0[i];
    }
}
