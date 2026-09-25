// src/adjoint/ode_rk4_step_adj.hpp — adjoint of src/forward/gradbench/ode_rk4_step.hpp::ode_rk4_step (derived via derive-adjoint).
// State function (DESIGN §4): y[0..N-1] are in-out slots, x[0..N-1] pure inputs, h an R7 constant (plain T).
// The forward's loop-carried yprev / k1..k4 become per-iteration locals yp[i], k1[i]..k4[i] (R5); yp[i] is the
// snapshot of y[i] taken where the forward reads it (yprev = y[0], yi = y[i]), before y[i] is updated (R6).
#pragma once
#include <aad/aad.hpp>

template <int N, class T>
AAD_HD void ode_rk4_step_adj(aad::ad<T> (&y)[N], aad::ad<T> (&x)[N], T h) {
    // TBR: yp[i] snapshot of in-out slot y[i] before its update (R6), stored per iteration and live (R5); k1[i], k2[i], k3[i], k4[i] stored per iteration (R5); y[i] written once, read only by its snapshot statement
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
    y[0] = yp[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0]);
    for (int i = 1; i < N; ++i) {
        yp[i] = +y[i];
        k1[i] = x[i] * yp[i - 1];
        k2[i] = x[i] * (yp[i - 1] + T(0.5) * h * k1[i - 1]);
        k3[i] = x[i] * (yp[i - 1] + T(0.5) * h * k2[i - 1]);
        k4[i] = x[i] * (yp[i - 1] + h * k3[i - 1]);
        y[i] = yp[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i]);
    }
    // ---- reverse sweep ----
    for (int i = N - 1; i >= 1; --i) {
        adj(y[i]) = yp[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i]);
        adj(k4[i]) = x[i] * (yp[i - 1] + h * k3[i - 1]);
        adj(k3[i]) = x[i] * (yp[i - 1] + T(0.5) * h * k2[i - 1]);
        adj(k2[i]) = x[i] * (yp[i - 1] + T(0.5) * h * k1[i - 1]);
        adj(k1[i]) = x[i] * yp[i - 1];
        adj(yp[i]) = +y[i];
    }
    adj(y[0]) = yp[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0]);
    adj(k4[0]) = +x[0];
    adj(k3[0]) = +x[0];
    adj(k2[0]) = +x[0];
    adj(k1[0]) = +x[0];
    adj(yp[0]) = +y[0];
}
