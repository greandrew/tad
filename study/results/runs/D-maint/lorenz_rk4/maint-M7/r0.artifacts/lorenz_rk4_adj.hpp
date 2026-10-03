// src/adjoint/lorenz_rk4_adj.hpp — adjoint of src/forward/tierB/lorenz_rk4.hpp::lorenz_rk4 (derived via derive-adjoint).
// Scalar-return function: six differentiated inputs, z(N dt) * ba_weight(0.01 x(N dt)) as the trailing output. The
// loop-carried x, y, z of the forward are x[n], y[n], z[n] (R5); every RK4 stage quantity of step n is its own stored
// element; h is an R7 constant. The ba_weight argument is the SSA local w; ba_weight is called on its value in the
// forward sweep and ba_weight_adj at the mirrored position (composite call, §4).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/gradbench/ba_weight.hpp"
#include "src/adjoint/ba_weight_adj.hpp"

template <int N, class T>
AAD_HD void lorenz_rk4_adj(aad::ad<T>& x0, aad::ad<T>& y0, aad::ad<T>& z0, aad::ad<T>& sigma, aad::ad<T>& rho,
                           aad::ad<T>& beta, aad::ad<T>& out) {
    // TBR: lorenz_dt constexpr scalar (R7); h (stmt 4) plain T, live (R7); x[n] stored per iteration (R5); y[n] stored per iteration (R5); z[n] stored per iteration (R5); k1x[n] stored per iteration (R5); k1y[n] stored per iteration (R5); k1z[n] stored per iteration (R5); x2[n] stored per iteration (R5); y2[n] stored per iteration (R5); z2[n] stored per iteration (R5); k2x[n] stored per iteration (R5); k2y[n] stored per iteration (R5); k2z[n] stored per iteration (R5); x3[n] stored per iteration (R5); y3[n] stored per iteration (R5); z3[n] stored per iteration (R5); k3x[n] stored per iteration (R5); k3y[n] stored per iteration (R5); k3z[n] stored per iteration (R5); x4[n] stored per iteration (R5); y4[n] stored per iteration (R5); z4[n] stored per iteration (R5); k4x[n] stored per iteration (R5); k4y[n] stored per iteration (R5); k4z[n] stored per iteration (R5); w (stmt 29) live; bw (stmt 30) live
    // ARGS: x0 private; y0 private; z0 private; sigma uniform; rho uniform; beta uniform
    // ---- forward sweep ----
    constexpr double lorenz_dt = 0.025;
    aad::ad<T> x[N + 1];
    aad::ad<T> y[N + 1];
    aad::ad<T> z[N + 1];
    aad::ad<T> k1x[N];
    aad::ad<T> k1y[N];
    aad::ad<T> k1z[N];
    aad::ad<T> x2[N];
    aad::ad<T> y2[N];
    aad::ad<T> z2[N];
    aad::ad<T> k2x[N];
    aad::ad<T> k2y[N];
    aad::ad<T> k2z[N];
    aad::ad<T> x3[N];
    aad::ad<T> y3[N];
    aad::ad<T> z3[N];
    aad::ad<T> k3x[N];
    aad::ad<T> k3y[N];
    aad::ad<T> k3z[N];
    aad::ad<T> x4[N];
    aad::ad<T> y4[N];
    aad::ad<T> z4[N];
    aad::ad<T> k4x[N];
    aad::ad<T> k4y[N];
    aad::ad<T> k4z[N];
    aad::ad<T> w;
    aad::ad<T> bw;
    x[0] = +x0;
    y[0] = +y0;
    z[0] = +z0;
    const T h = T(lorenz_dt);
    for (int n = 0; n < N; ++n) {
        k1x[n] = sigma * (y[n] - x[n]);
        k1y[n] = x[n] * (rho - z[n]) - y[n];
        k1z[n] = x[n] * y[n] - beta * z[n];
        x2[n] = x[n] + T(0.5) * h * k1x[n];
        y2[n] = y[n] + T(0.5) * h * k1y[n];
        z2[n] = z[n] + T(0.5) * h * k1z[n];
        k2x[n] = sigma * (y2[n] - x2[n]);
        k2y[n] = x2[n] * (rho - z2[n]) - y2[n];
        k2z[n] = x2[n] * y2[n] - beta * z2[n];
        x3[n] = x[n] + T(0.5) * h * k2x[n];
        y3[n] = y[n] + T(0.5) * h * k2y[n];
        z3[n] = z[n] + T(0.5) * h * k2z[n];
        k3x[n] = sigma * (y3[n] - x3[n]);
        k3y[n] = x3[n] * (rho - z3[n]) - y3[n];
        k3z[n] = x3[n] * y3[n] - beta * z3[n];
        x4[n] = x[n] + h * k3x[n];
        y4[n] = y[n] + h * k3y[n];
        z4[n] = z[n] + h * k3z[n];
        k4x[n] = sigma * (y4[n] - x4[n]);
        k4y[n] = x4[n] * (rho - z4[n]) - y4[n];
        k4z[n] = x4[n] * y4[n] - beta * z4[n];
        x[n + 1] = x[n] + h / T(6) * (k1x[n] + T(2) * k2x[n] + T(2) * k3x[n] + k4x[n]);
        y[n + 1] = y[n] + h / T(6) * (k1y[n] + T(2) * k2y[n] + T(2) * k3y[n] + k4y[n]);
        z[n + 1] = z[n] + h / T(6) * (k1z[n] + T(2) * k2z[n] + T(2) * k3z[n] + k4z[n]);
    }
    w = T(0.01) * x[N];
    bw = ba_weight(w.v);
    out = z[N] * bw;
    // ---- reverse sweep ----
    adj(out) = z[N] * bw;
    ba_weight_adj(w, bw);
    adj(w) = T(0.01) * x[N];
    for (int n = N - 1; n >= 0; --n) {
        adj(z[n + 1]) = z[n] + h / T(6) * (k1z[n] + T(2) * k2z[n] + T(2) * k3z[n] + k4z[n]);
        adj(y[n + 1]) = y[n] + h / T(6) * (k1y[n] + T(2) * k2y[n] + T(2) * k3y[n] + k4y[n]);
        adj(x[n + 1]) = x[n] + h / T(6) * (k1x[n] + T(2) * k2x[n] + T(2) * k3x[n] + k4x[n]);
        adj(k4z[n]) = x4[n] * y4[n] - beta * z4[n];
        adj(k4y[n]) = x4[n] * (rho - z4[n]) - y4[n];
        adj(k4x[n]) = sigma * (y4[n] - x4[n]);
        adj(z4[n]) = z[n] + h * k3z[n];
        adj(y4[n]) = y[n] + h * k3y[n];
        adj(x4[n]) = x[n] + h * k3x[n];
        adj(k3z[n]) = x3[n] * y3[n] - beta * z3[n];
        adj(k3y[n]) = x3[n] * (rho - z3[n]) - y3[n];
        adj(k3x[n]) = sigma * (y3[n] - x3[n]);
        adj(z3[n]) = z[n] + T(0.5) * h * k2z[n];
        adj(y3[n]) = y[n] + T(0.5) * h * k2y[n];
        adj(x3[n]) = x[n] + T(0.5) * h * k2x[n];
        adj(k2z[n]) = x2[n] * y2[n] - beta * z2[n];
        adj(k2y[n]) = x2[n] * (rho - z2[n]) - y2[n];
        adj(k2x[n]) = sigma * (y2[n] - x2[n]);
        adj(z2[n]) = z[n] + T(0.5) * h * k1z[n];
        adj(y2[n]) = y[n] + T(0.5) * h * k1y[n];
        adj(x2[n]) = x[n] + T(0.5) * h * k1x[n];
        adj(k1z[n]) = x[n] * y[n] - beta * z[n];
        adj(k1y[n]) = x[n] * (rho - z[n]) - y[n];
        adj(k1x[n]) = sigma * (y[n] - x[n]);
    }
    adj(z[0]) = +z0;
    adj(y[0]) = +y0;
    adj(x[0]) = +x0;
}
