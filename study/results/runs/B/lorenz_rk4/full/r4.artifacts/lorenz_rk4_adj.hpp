// src/adjoint/lorenz_rk4_adj.hpp — adjoint of src/forward/tierB/lorenz_rk4.hpp::lorenz_rk4 (derived via derive-adjoint).
// All six parameters are differentiated scalar inputs; the return value z(N dt) is the trailing ad<T>& output zN.
// Fixed loop (R5, template trip count N): the loop-carried x, y, z are SSA-renamed to x[i], y[i], z[i] (state after
// i steps); the per-step RK4 stages k1x .. k4z and stage points x2 .. z4 are stored per iteration. The step h is an
// R7 constant (plain T), built from the forward's constexpr lorenz_dt.
#pragma once
#include <aad/aad.hpp>

template <int N, class T>
AAD_HD void lorenz_rk4_adj(aad::ad<T>& x0, aad::ad<T>& y0, aad::ad<T>& z0, aad::ad<T>& sigma, aad::ad<T>& rho, aad::ad<T>& beta, aad::ad<T>& zN) {
    // TBR: h (plain T, R7) live; x[i] stored per iteration (R5); y[i] stored per iteration (R5); z[i] stored per iteration (R5); k1x[i] stored per iteration (R5); k1y[i] stored per iteration (R5); k1z[i] stored per iteration (R5); x2[i] stored per iteration (R5); y2[i] stored per iteration (R5); z2[i] stored per iteration (R5); k2x[i] stored per iteration (R5); k2y[i] stored per iteration (R5); k2z[i] stored per iteration (R5); x3[i] stored per iteration (R5); y3[i] stored per iteration (R5); z3[i] stored per iteration (R5); k3x[i] stored per iteration (R5); k3y[i] stored per iteration (R5); k3z[i] stored per iteration (R5); x4[i] stored per iteration (R5); y4[i] stored per iteration (R5); z4[i] stored per iteration (R5); k4x[i] stored per iteration (R5); k4y[i] stored per iteration (R5); k4z[i] stored per iteration (R5)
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
    x[0] = +x0;
    y[0] = +y0;
    z[0] = +z0;
    const T h = T(lorenz_dt);
    for (int i = 0; i < N; ++i) {
        k1x[i] = sigma * (y[i] - x[i]);
        k1y[i] = x[i] * (rho - z[i]) - y[i];
        k1z[i] = x[i] * y[i] - beta * z[i];
        x2[i] = x[i] + T(0.5) * h * k1x[i];
        y2[i] = y[i] + T(0.5) * h * k1y[i];
        z2[i] = z[i] + T(0.5) * h * k1z[i];
        k2x[i] = sigma * (y2[i] - x2[i]);
        k2y[i] = x2[i] * (rho - z2[i]) - y2[i];
        k2z[i] = x2[i] * y2[i] - beta * z2[i];
        x3[i] = x[i] + T(0.5) * h * k2x[i];
        y3[i] = y[i] + T(0.5) * h * k2y[i];
        z3[i] = z[i] + T(0.5) * h * k2z[i];
        k3x[i] = sigma * (y3[i] - x3[i]);
        k3y[i] = x3[i] * (rho - z3[i]) - y3[i];
        k3z[i] = x3[i] * y3[i] - beta * z3[i];
        x4[i] = x[i] + h * k3x[i];
        y4[i] = y[i] + h * k3y[i];
        z4[i] = z[i] + h * k3z[i];
        k4x[i] = sigma * (y4[i] - x4[i]);
        k4y[i] = x4[i] * (rho - z4[i]) - y4[i];
        k4z[i] = x4[i] * y4[i] - beta * z4[i];
        x[i + 1] = x[i] + h / T(6) * (k1x[i] + T(2) * k2x[i] + T(2) * k3x[i] + k4x[i]);
        y[i + 1] = y[i] + h / T(6) * (k1y[i] + T(2) * k2y[i] + T(2) * k3y[i] + k4y[i]);
        z[i + 1] = z[i] + h / T(6) * (k1z[i] + T(2) * k2z[i] + T(2) * k3z[i] + k4z[i]);
    }
    zN = +z[N];
    // ---- reverse sweep ----
    adj(zN) = +z[N];
    for (int i = N - 1; i >= 0; --i) {
        adj(z[i + 1]) = z[i] + h / T(6) * (k1z[i] + T(2) * k2z[i] + T(2) * k3z[i] + k4z[i]);
        adj(y[i + 1]) = y[i] + h / T(6) * (k1y[i] + T(2) * k2y[i] + T(2) * k3y[i] + k4y[i]);
        adj(x[i + 1]) = x[i] + h / T(6) * (k1x[i] + T(2) * k2x[i] + T(2) * k3x[i] + k4x[i]);
        adj(k4z[i]) = x4[i] * y4[i] - beta * z4[i];
        adj(k4y[i]) = x4[i] * (rho - z4[i]) - y4[i];
        adj(k4x[i]) = sigma * (y4[i] - x4[i]);
        adj(z4[i]) = z[i] + h * k3z[i];
        adj(y4[i]) = y[i] + h * k3y[i];
        adj(x4[i]) = x[i] + h * k3x[i];
        adj(k3z[i]) = x3[i] * y3[i] - beta * z3[i];
        adj(k3y[i]) = x3[i] * (rho - z3[i]) - y3[i];
        adj(k3x[i]) = sigma * (y3[i] - x3[i]);
        adj(z3[i]) = z[i] + T(0.5) * h * k2z[i];
        adj(y3[i]) = y[i] + T(0.5) * h * k2y[i];
        adj(x3[i]) = x[i] + T(0.5) * h * k2x[i];
        adj(k2z[i]) = x2[i] * y2[i] - beta * z2[i];
        adj(k2y[i]) = x2[i] * (rho - z2[i]) - y2[i];
        adj(k2x[i]) = sigma * (y2[i] - x2[i]);
        adj(z2[i]) = z[i] + T(0.5) * h * k1z[i];
        adj(y2[i]) = y[i] + T(0.5) * h * k1y[i];
        adj(x2[i]) = x[i] + T(0.5) * h * k1x[i];
        adj(k1z[i]) = x[i] * y[i] - beta * z[i];
        adj(k1y[i]) = x[i] * (rho - z[i]) - y[i];
        adj(k1x[i]) = sigma * (y[i] - x[i]);
    }
    adj(z[0]) = +z0;
    adj(y[0]) = +y0;
    adj(x[0]) = +x0;
}
