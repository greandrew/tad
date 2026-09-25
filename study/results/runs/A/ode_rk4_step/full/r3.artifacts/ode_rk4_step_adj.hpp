// src/adjoint/ode_rk4_step_adj.hpp — adjoint of src/forward/gradbench/ode_rk4_step.hpp::ode_rk4_step (derived via derive-adjoint).
// Array parameters (DESIGN §4): y[0..N-1] are in-out slots (each read before written), x[0..N-1] pure inputs; h is R7.
// The forward's loop-carried copies (yprev = yi, k1 = k1i, ..., k4 = k4i) are index renames onto the per-iteration
// locals yp[i-1], k1[i-1], ..., k4[i-1] (R5); their initialisations (yprev = y[0], k1..k4 = x[0]) are +copies.
#pragma once
#include <aad/aad.hpp>

template <int N, class T>
AAD_HD void ode_rk4_step_adj(aad::ad<T> (&y)[N], aad::ad<T> (&x)[N], T h) {
    // TBR: yp[i] (stmts 1, 7) snapshot of y[i] before its update (R6), stored per iteration and live for k1[i+1], k2[i+1], k3[i+1], k4[i+1] (R5); k1[i], k2[i], k3[i], k4[i] (stmts 2-5, 8-11) stored per iteration (R5), k1[i-1], k2[i-1], k3[i-1] live for k2[i], k3[i], k4[i]; y[i] (stmts 6, 12) written once, on a RHS only in its snapshot
    // ARGS: y private; x private
    // ---- forward sweep ----
    aad::ad<T> yp[N];
    aad::ad<T> k1[N];
    aad::ad<T> k2[N];
    aad::ad<T> k3[N];
    aad::ad<T> k4[N];
    yp[0] = +y[0];
    k1[0] = +x[0];
    k2[0] = +x[0];
    k3[0] = +x[0];
    k4[0] = +x[0];
    y[0]  = yp[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0]);
    for (int i = 1; i < N; ++i) {
        yp[i] = +y[i];
        k1[i] = x[i] * yp[i - 1];
        k2[i] = x[i] * (yp[i - 1] + T(0.5) * h * k1[i - 1]);
        k3[i] = x[i] * (yp[i - 1] + T(0.5) * h * k2[i - 1]);
        k4[i] = x[i] * (yp[i - 1] + h * k3[i - 1]);
        y[i]  = yp[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i]);
    }
    // ---- reverse sweep ----
    for (int i = N - 1; i >= 1; --i) {
        adj(y[i])  = yp[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i]);
        adj(k4[i]) = x[i] * (yp[i - 1] + h * k3[i - 1]);
        adj(k3[i]) = x[i] * (yp[i - 1] + T(0.5) * h * k2[i - 1]);
        adj(k2[i]) = x[i] * (yp[i - 1] + T(0.5) * h * k1[i - 1]);
        adj(k1[i]) = x[i] * yp[i - 1];
        adj(yp[i]) = +y[i];
    }
    adj(y[0])  = yp[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0]);
    adj(k4[0]) = +x[0];
    adj(k3[0]) = +x[0];
    adj(k2[0]) = +x[0];
    adj(k1[0]) = +x[0];
    adj(yp[0]) = +y[0];
}
