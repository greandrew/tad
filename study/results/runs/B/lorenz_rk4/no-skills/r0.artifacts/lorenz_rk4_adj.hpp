// src/adjoint/lorenz_rk4_adj.hpp — adjoint of src/forward/tierB/lorenz_rk4.hpp::lorenz_rk4 (derived via derive-adjoint).
// Fixed trip count N (template parameter, R5). The loop-carried state x, y, z of the forward is SSA-renamed per step:
// xs[n], ys[n], zs[n] hold the state after n steps (xs[0] = +x0, ...); every stage local of step n (k1x .. k4z,
// x2 .. z4) is the element [n] of a per-step array. The step h is a plain-T R7 constant. The return value z is the
// trailing ad<T>& output out = +zs[N]; xs[N], ys[N] are computed as in the forward and receive zero seeds.
#pragma once
#include <aad/aad.hpp>

template <int N, class T>
AAD_HD void lorenz_rk4_adj(aad::ad<T>& x0, aad::ad<T>& y0, aad::ad<T>& z0, aad::ad<T>& sigma, aad::ad<T>& rho,
                           aad::ad<T>& beta, aad::ad<T>& out) {
    // TBR: lorenz_dt, h plain-T R7 constants; xs[n], ys[n], zs[n] stored per step (R5); k1x[n], k1y[n], k1z[n], x2[n], y2[n], z2[n], k2x[n], k2y[n], k2z[n], x3[n], y3[n], z3[n], k3x[n], k3y[n], k3z[n], x4[n], y4[n], z4[n], k4x[n], k4y[n], k4z[n] stored per step (R5); no external state written, no snapshot
    // ARGS: x0 private; y0 private; z0 private; sigma uniform; rho uniform; beta uniform
    // ---- forward sweep ----
    constexpr double lorenz_dt = 0.025;
    const T h = T(lorenz_dt);
    aad::ad<T> xs[N + 1];
    aad::ad<T> ys[N + 1];
    aad::ad<T> zs[N + 1];
    aad::ad<T> k1x[N], k1y[N], k1z[N];
    aad::ad<T> x2[N], y2[N], z2[N];
    aad::ad<T> k2x[N], k2y[N], k2z[N];
    aad::ad<T> x3[N], y3[N], z3[N];
    aad::ad<T> k3x[N], k3y[N], k3z[N];
    aad::ad<T> x4[N], y4[N], z4[N];
    aad::ad<T> k4x[N], k4y[N], k4z[N];
    xs[0] = +x0;
    ys[0] = +y0;
    zs[0] = +z0;
    for (int n = 0; n < N; ++n) {
        k1x[n] = sigma * (ys[n] - xs[n]);
        k1y[n] = xs[n] * (rho - zs[n]) - ys[n];
        k1z[n] = xs[n] * ys[n] - beta * zs[n];
        x2[n] = xs[n] + T(0.5) * h * k1x[n];
        y2[n] = ys[n] + T(0.5) * h * k1y[n];
        z2[n] = zs[n] + T(0.5) * h * k1z[n];
        k2x[n] = sigma * (y2[n] - x2[n]);
        k2y[n] = x2[n] * (rho - z2[n]) - y2[n];
        k2z[n] = x2[n] * y2[n] - beta * z2[n];
        x3[n] = xs[n] + T(0.5) * h * k2x[n];
        y3[n] = ys[n] + T(0.5) * h * k2y[n];
        z3[n] = zs[n] + T(0.5) * h * k2z[n];
        k3x[n] = sigma * (y3[n] - x3[n]);
        k3y[n] = x3[n] * (rho - z3[n]) - y3[n];
        k3z[n] = x3[n] * y3[n] - beta * z3[n];
        x4[n] = xs[n] + h * k3x[n];
        y4[n] = ys[n] + h * k3y[n];
        z4[n] = zs[n] + h * k3z[n];
        k4x[n] = sigma * (y4[n] - x4[n]);
        k4y[n] = x4[n] * (rho - z4[n]) - y4[n];
        k4z[n] = x4[n] * y4[n] - beta * z4[n];
        xs[n + 1] = xs[n] + h / T(6) * (k1x[n] + T(2) * k2x[n] + T(2) * k3x[n] + k4x[n]);
        ys[n + 1] = ys[n] + h / T(6) * (k1y[n] + T(2) * k2y[n] + T(2) * k3y[n] + k4y[n]);
        zs[n + 1] = zs[n] + h / T(6) * (k1z[n] + T(2) * k2z[n] + T(2) * k3z[n] + k4z[n]);
    }
    out = +zs[N];
    // ---- reverse sweep ----
    adj(out) = +zs[N];
    for (int n = N - 1; n >= 0; --n) {
        adj(zs[n + 1]) = zs[n] + h / T(6) * (k1z[n] + T(2) * k2z[n] + T(2) * k3z[n] + k4z[n]);
        adj(ys[n + 1]) = ys[n] + h / T(6) * (k1y[n] + T(2) * k2y[n] + T(2) * k3y[n] + k4y[n]);
        adj(xs[n + 1]) = xs[n] + h / T(6) * (k1x[n] + T(2) * k2x[n] + T(2) * k3x[n] + k4x[n]);
        adj(k4z[n]) = x4[n] * y4[n] - beta * z4[n];
        adj(k4y[n]) = x4[n] * (rho - z4[n]) - y4[n];
        adj(k4x[n]) = sigma * (y4[n] - x4[n]);
        adj(z4[n]) = zs[n] + h * k3z[n];
        adj(y4[n]) = ys[n] + h * k3y[n];
        adj(x4[n]) = xs[n] + h * k3x[n];
        adj(k3z[n]) = x3[n] * y3[n] - beta * z3[n];
        adj(k3y[n]) = x3[n] * (rho - z3[n]) - y3[n];
        adj(k3x[n]) = sigma * (y3[n] - x3[n]);
        adj(z3[n]) = zs[n] + T(0.5) * h * k2z[n];
        adj(y3[n]) = ys[n] + T(0.5) * h * k2y[n];
        adj(x3[n]) = xs[n] + T(0.5) * h * k2x[n];
        adj(k2z[n]) = x2[n] * y2[n] - beta * z2[n];
        adj(k2y[n]) = x2[n] * (rho - z2[n]) - y2[n];
        adj(k2x[n]) = sigma * (y2[n] - x2[n]);
        adj(z2[n]) = zs[n] + T(0.5) * h * k1z[n];
        adj(y2[n]) = ys[n] + T(0.5) * h * k1y[n];
        adj(x2[n]) = xs[n] + T(0.5) * h * k1x[n];
        adj(k1z[n]) = xs[n] * ys[n] - beta * zs[n];
        adj(k1y[n]) = xs[n] * (rho - zs[n]) - ys[n];
        adj(k1x[n]) = sigma * (ys[n] - xs[n]);
    }
    adj(zs[0]) = +z0;
    adj(ys[0]) = +y0;
    adj(xs[0]) = +x0;
}
