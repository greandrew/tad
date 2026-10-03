// src/adjoint/ode_rk4_step_adj.hpp — adjoint of src/forward/gradbench/ode_rk4_step.hpp::ode_rk4_step (derived via derive-adjoint).
// State function (DESIGN §4 array parameters): y[0..N-1] are in-out slots (each read before it is written), x[0..N-1]
// pure inputs, h an R7 constant. The loop-carried yprev and k1..k4 of the forward are the component-(i-1) elements of
// the per-component arrays yp[], k1[]..k4[]; the end-of-iteration copies (k1 = k1i, ...) are that renaming, and the
// branch that sets yprev (yi or 0.5*yi) is recorded per component in b[i] (R4). yp[0] is the forward's yprev = y[0].
#pragma once
#include <aad/aad.hpp>
#include "src/forward/gradbench/ode_rk4_step.hpp"

template <int N, class T>
AAD_HD void ode_rk4_step_adj(aad::ad<T> (&y)[N], aad::ad<T> (&x)[N], T h) {
    // TBR: ys[i] snapshot of y[i] before its update (R6), stored per component (R5); yp[i] stored per component (R5); k1[i] stored per component (R5); k2[i] stored per component (R5); k3[i] stored per component (R5); k4[i] stored per component (R5); b[i] recorded per component from .v (R4, R5)
    // ARGS: y private; x private
    // ---- forward sweep ----
    aad::ad<T> ys[N];
    aad::ad<T> yp[N];
    aad::ad<T> k1[N];
    aad::ad<T> k2[N];
    aad::ad<T> k3[N];
    aad::ad<T> k4[N];
    bool b[N];
    ys[0] = +y[0];
    yp[0] = +ys[0];
    k1[0] = +x[0];
    k2[0] = +x[0];
    k3[0] = +x[0];
    k4[0] = +x[0];
    y[0] = ys[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0]);
    for (int i = 1; i < N; ++i) {
        ys[i] = +y[i];
        k1[i] = x[i] * yp[i - 1];
        k2[i] = x[i] * (yp[i - 1] + T(0.5) * h * k1[i - 1]);
        k3[i] = x[i] * (yp[i - 1] + T(0.5) * h * k2[i - 1]);
        k4[i] = x[i] * (yp[i - 1] + h * k3[i - 1]);
        y[i] = ys[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i]);
        b[i] = (x[i].v > x[i - 1].v);
        if (b[i]) { yp[i] = +ys[i]; } else { yp[i] = T(0.5) * ys[i]; }
    }
    // ---- reverse sweep ----
    for (int i = N - 1; i >= 1; --i) {
        if (b[i]) { adj(yp[i]) = +ys[i]; } else { adj(yp[i]) = T(0.5) * ys[i]; }
        adj(y[i]) = ys[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i]);
        adj(k4[i]) = x[i] * (yp[i - 1] + h * k3[i - 1]);
        adj(k3[i]) = x[i] * (yp[i - 1] + T(0.5) * h * k2[i - 1]);
        adj(k2[i]) = x[i] * (yp[i - 1] + T(0.5) * h * k1[i - 1]);
        adj(k1[i]) = x[i] * yp[i - 1];
        adj(ys[i]) = +y[i];
    }
    adj(y[0]) = ys[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0]);
    adj(k4[0]) = +x[0];
    adj(k3[0]) = +x[0];
    adj(k2[0]) = +x[0];
    adj(k1[0]) = +x[0];
    adj(yp[0]) = +ys[0];
    adj(ys[0]) = +y[0];
}
