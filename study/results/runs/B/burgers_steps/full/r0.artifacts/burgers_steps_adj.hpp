// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// u0[M] is a differentiated pure-input array (DESIGN §4). The in-place state u[i] is a local: cell i after n steps is the
// SSA local U[n][i]; the flux of step n at interface i+1/2 is Fl[n][i]; the running sum J is Js[i].
// The wave speed a only feeds the upwind predicate, so it is not differentiated (R7): it is evaluated on .v inside the
// recorded bool b[n][i] (R4), one element per step and cell. burgers_lambda is the forward's constexpr scalar (R7, §8).
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& out) {
    // TBR: burgers_lambda R7 constexpr scalar; U[n][i] (stmts 1, 4) stored per step and cell (R5); b[n][i] (stmt 2) recorded per step and cell from .v (R4, R5); Fl[n][i] (stmt 3) stored per step and cell (R5); Js[i] (stmts 5, 6) stored per iteration (R5); no external state written, no snapshot
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;
    aad::ad<T> U[N + 1][M];
    aad::ad<T> Fl[N][M];
    bool b[N][M];
    aad::ad<T> Js[M + 1];
    for (int i = 0; i < M; ++i) {
        U[0][i] = +u0[i];
    }
    for (int n = 0; n < N; ++n) {
        for (int i = 0; i < M; ++i) {
            const int ip = (i + 1) % M;
            b[n][i] = (T(0.5) * (U[n][i].v + U[n][ip].v) >= T(0));
            if (b[n][i]) {
                Fl[n][i] = T(0.5) * U[n][i] * U[n][i];
            } else {
                Fl[n][i] = T(0.5) * U[n][ip] * U[n][ip];
            }
        }
        for (int i = 0; i < M; ++i) {
            const int im = (i + M - 1) % M;
            U[n + 1][i] = U[n][i] - T(burgers_lambda) * (Fl[n][i] - Fl[n][im]);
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
            adj(U[n + 1][i]) = U[n][i] - T(burgers_lambda) * (Fl[n][i] - Fl[n][im]);
        }
        for (int i = M - 1; i >= 0; --i) {
            const int ip = (i + 1) % M;
            if (b[n][i]) {
                adj(Fl[n][i]) = T(0.5) * U[n][i] * U[n][i];
            } else {
                adj(Fl[n][i]) = T(0.5) * U[n][ip] * U[n][ip];
            }
        }
    }
    for (int i = M - 1; i >= 0; --i) {
        adj(U[0][i]) = +u0[i];
    }
}
