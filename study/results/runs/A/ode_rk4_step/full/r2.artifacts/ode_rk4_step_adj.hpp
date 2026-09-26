// src/adjoint/ode_rk4_step_adj.hpp — adjoint of src/forward/gradbench/ode_rk4_step.hpp::ode_rk4_step (derived via derive-adjoint).
// State function (DESIGN §4 array parameters): y[0..N-1] are in-out slots, x[0..N-1] pure inputs, h an R7 constant.
// The forward's loop-carried copies (yprev = yi; k1 = k1i; ...) are SSA renames: yprev in iteration i is the
// snapshot y0[i - 1], k1..k4 are k1[i - 1]..k4[i - 1]; the per-iteration storage is the arrays below (R5).
#pragma once
#include <aad/aad.hpp>

template <int N, class T>
AAD_HD void ode_rk4_step_adj(aad::ad<T> (&y)[N], aad::ad<T> (&x)[N], T h) {
    // TBR: y0[i] snapshot of y[i] before its update (R6), stored per element (R5); k1[i], k2[i], k3[i], k4[i] stored per iteration (R5); y[i] in-out slots written once after their snapshot, read on a RHS only in the snapshot
    // ARGS: y private; x private
    // ---- forward sweep ----
    aad::ad<T> y0[N];
    aad::ad<T> k1[N];
    aad::ad<T> k2[N];
    aad::ad<T> k3[N];
    aad::ad<T> k4[N];
    y0[0] = +y[0];
    k1[0] = +x[0];
    k2[0] = +x[0];
    k3[0] = +x[0];
    k4[0] = +x[0];
    y[0] = y0[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0]);
    for (int i = 1; i < N; ++i) {
        y0[i] = +y[i];
        k1[i] = x[i] * y0[i - 1];
        k2[i] = x[i] * (y0[i - 1] + T(0.5) * h * k1[i - 1]);
        k3[i] = x[i] * (y0[i - 1] + T(0.5) * h * k2[i - 1]);
        k4[i] = x[i] * (y0[i - 1] + h * k3[i - 1]);
        y[i] = y0[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i]);
    }
    // ---- reverse sweep ----
    for (int i = N - 1; i >= 1; --i) {
        adj(y[i]) = y0[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i]);
        adj(k4[i]) = x[i] * (y0[i - 1] + h * k3[i - 1]);
        adj(k3[i]) = x[i] * (y0[i - 1] + T(0.5) * h * k2[i - 1]);
        adj(k2[i]) = x[i] * (y0[i - 1] + T(0.5) * h * k1[i - 1]);
        adj(k1[i]) = x[i] * y0[i - 1];
        adj(y0[i]) = +y[i];
    }
    adj(y[0]) = y0[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0]);
    adj(k4[0]) = +x[0];
    adj(k3[0]) = +x[0];
    adj(k2[0]) = +x[0];
    adj(k1[0]) = +x[0];
    adj(y0[0]) = +y[0];
}
