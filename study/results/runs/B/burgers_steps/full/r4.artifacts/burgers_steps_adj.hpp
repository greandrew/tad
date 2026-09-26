// src/adjoint/burgers_steps_adj.hpp — adjoint of src/forward/tierB/burgers_steps.hpp::burgers_steps (derived via derive-adjoint).
// u0[0..M-1] is a read-only array input (M slots, accumulated); J is the scalar return output. The in-place state
// u[i] of the forward is renamed per step, u[n][i] (R5); F[i] per step, F[n][i]; the wave speed a only feeds the
// predicate, so it is not differentiated (R7) and is recorded as b[n][i] from .v (R4). The J = S(0) initialisation is
// peeled into js[0] = u[N][0] * u[N][0] so no ad<T> holds a constant (R7); requires N >= 1, M >= 1.
#pragma once
#include <aad/aad.hpp>

template <int N, int M, class T>
AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& J) {
    // TBR: u[0][i] value copy of u0[i] (R8); u[n][i] stored per step (R5); F[n][i] stored per step (R5); b[n][i] recorded per step and cell from .v (R4, R5); js[i] stored per iteration (R5)
    // ARGS: u0 private
    // ---- forward sweep ----
    constexpr double burgers_lambda = 0.5;   // dt / dx
    aad::ad<T> u[N + 1][M];
    aad::ad<T> F[N][M];
    bool b[N][M];
    aad::ad<T> js[M];
    for (int i = 0; i < M; ++i) { u[0][i] = +u0[i]; }
    for (int n = 0; n < N; ++n) {
        for (int i = 0; i < M; ++i) {
            b[n][i] = (T(0.5) * (u[n][i].v + u[n][(i + 1) % M].v) >= T(0));
            if (b[n][i]) { F[n][i] = T(0.5) * u[n][i] * u[n][i]; } else { F[n][i] = T(0.5) * u[n][(i + 1) % M] * u[n][(i + 1) % M]; }
        }
        for (int i = 0; i < M; ++i) { u[n + 1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][(i + M - 1) % M]); }
    }
    js[0] = u[N][0] * u[N][0];
    for (int i = 1; i < M; ++i) { js[i] = js[i - 1] + u[N][i] * u[N][i]; }
    J = +js[M - 1];
    // ---- reverse sweep ----
    adj(J) = +js[M - 1];
    for (int i = M - 1; i >= 1; --i) { adj(js[i]) = js[i - 1] + u[N][i] * u[N][i]; }
    adj(js[0]) = u[N][0] * u[N][0];
    for (int n = N - 1; n >= 0; --n) {
        for (int i = M - 1; i >= 0; --i) { adj(u[n + 1][i]) = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][(i + M - 1) % M]); }
        for (int i = M - 1; i >= 0; --i) {
            if (b[n][i]) { adj(F[n][i]) = T(0.5) * u[n][i] * u[n][i]; } else { adj(F[n][i]) = T(0.5) * u[n][(i + 1) % M] * u[n][(i + 1) % M]; }
        }
    }
    for (int i = M - 1; i >= 0; --i) { adj(u[0][i]) = +u0[i]; }
}
