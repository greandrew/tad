// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// u0[M] is a pure-input array (DESIGN §4). The in-place state u[i] is a local: cell i after n steps is the SSA local
// u[n][i]; the flux of step n is F[n][i], its upwind decision b[n][i] recorded once from .v (R4, R5). The wave speed a
// only feeds the predicate, so it is a plain T (R7) with no reverse statement. Trip counts N, M are template
// parameters (fixed loops, R5); ip / im are control integers recomputed in the reverse loops.
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& out) {
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;
    aad::ad<T> u[N + 1][M];
    aad::ad<T> F[N][M];
    bool b[N][M];
    aad::ad<T> J[M + 1];
    for (int i = 0; i < M; ++i) {
        u[0][i] = +u0[i];
    }
    for (int n = 0; n < N; ++n) {
        for (int i = 0; i < M; ++i) {
            const int ip = (i + 1) % M;
            const T a = T(0.5) * (u[n][i].v + u[n][ip].v);
            b[n][i] = (a >= T(0));
            if (b[n][i]) { F[n][i] = T(0.5) * u[n][i] * u[n][i]; } else { F[n][i] = T(0.5) * u[n][ip] * u[n][ip]; }
        }
        for (int i = 0; i < M; ++i) {
            const int im = (i + M - 1) % M;
            u[n + 1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im]);
        }
    }
    J[0] = T(0);
    for (int i = 0; i < M; ++i) {
        J[i + 1] = J[i] + u[N][i] * u[N][i];
    }
    out = +J[M];
    // ---- reverse sweep ----
    adj(out) = +J[M];
    for (int i = M - 1; i >= 0; --i) {
        adj(J[i + 1]) = J[i] + u[N][i] * u[N][i];
    }
    adj(J[0]) = T(0);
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
