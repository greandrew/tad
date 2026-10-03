// src/adjoint/ode_rk4_step_adj.hpp — adjoint of src/forward/gradbench/ode_rk4_step.hpp::ode_rk4_step (derived via derive-adjoint).
// State function (DESIGN §4 array parameters): y[0..N-1] are in-out slots (each read before it is written), x[0..N-1]
// pure inputs, h an R7 constant. The forward's per-iteration yi and ys are the elements yi[i], ys[i] (ys[0] is never
// assigned or read: component 0 has no scaling); the loop-carried yprev and k1..k4 of the forward are the
// component-(i-1) elements yi[i-1], k1[i-1]..k4[i-1]; the end-of-iteration copies (yprev = yi, k1 = k1i, ...) are that renaming.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/gradbench/ode_rk4_step.hpp"

template <int N, class T>
AAD_HD void ode_rk4_step_adj(aad::ad<T> (&y)[N], aad::ad<T> (&x)[N], T h) {
    // TBR: yi[i] snapshot of y[i] before its update (R6), stored per component (R5); k1[i] stored per component (R5); k2[i] stored per component (R5); k3[i] stored per component (R5); k4[i] stored per component (R5); ys[i] stored per component (R5)
    // ARGS: y private; x private
    // ---- forward sweep ----
    aad::ad<T> yi[N];
    aad::ad<T> k1[N];
    aad::ad<T> k2[N];
    aad::ad<T> k3[N];
    aad::ad<T> k4[N];
    aad::ad<T> ys[N];
    yi[0] = +y[0];
    k1[0] = +x[0];
    k2[0] = +x[0];
    k3[0] = +x[0];
    k4[0] = +x[0];
    y[0] = yi[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0]);
    for (int i = 1; i < N; ++i) {
        yi[i] = +y[i];
        k1[i] = x[i] * yi[i - 1];
        k2[i] = x[i] * (yi[i - 1] + T(0.5) * h * k1[i - 1]);
        k3[i] = x[i] * (yi[i - 1] + T(0.5) * h * k2[i - 1]);
        k4[i] = x[i] * (yi[i - 1] + h * k3[i - 1]);
        ys[i] = yi[i] * (T(1) + T(0.1) * x[i]);
        y[i] = ys[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i]);
    }
    // ---- reverse sweep ----
    for (int i = N - 1; i >= 1; --i) {
        adj(y[i]) = ys[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i]);
        adj(ys[i]) = yi[i] * (T(1) + T(0.1) * x[i]);
        adj(k4[i]) = x[i] * (yi[i - 1] + h * k3[i - 1]);
        adj(k3[i]) = x[i] * (yi[i - 1] + T(0.5) * h * k2[i - 1]);
        adj(k2[i]) = x[i] * (yi[i - 1] + T(0.5) * h * k1[i - 1]);
        adj(k1[i]) = x[i] * yi[i - 1];
        adj(yi[i]) = +y[i];
    }
    adj(y[0]) = yi[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0]);
    adj(k4[0]) = +x[0];
    adj(k3[0]) = +x[0];
    adj(k2[0]) = +x[0];
    adj(k1[0]) = +x[0];
    adj(yi[0]) = +y[0];
}
