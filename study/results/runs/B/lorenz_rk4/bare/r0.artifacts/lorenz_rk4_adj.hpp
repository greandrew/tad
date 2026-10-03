// src/adjoint/lorenz_rk4_adj.hpp — adjoint of src/forward/tierB/lorenz_rk4.hpp::lorenz_rk4 (derived via derive-adjoint).
// x0, y0, z0, sigma, rho, beta are pure inputs (never written); the return value z(N dt) is the trailing ad<T>& output.
// The forward's loop-carried state x, y, z is SSA-renamed per step: X[n], Y[n], Z[n] is the state after n steps (R5);
// every stage value (k1..k4 and the stage points x2..z4) is stored per step (R5). h is the R7 constant lorenz_dt.
#pragma once
#include <aad/aad.hpp>

template <int N, class T>
AAD_HD void lorenz_rk4_adj(aad::ad<T>& x0, aad::ad<T>& y0, aad::ad<T>& z0,
                           aad::ad<T>& sigma, aad::ad<T>& rho, aad::ad<T>& beta, aad::ad<T>& out) {
    // TBR: lorenz_dt R7 constexpr constant, h a plain T; X[n], Y[n], Z[n] stored per step (R5); k1x[n]..k4z[n] stored per step (R5); x2[n]..z4[n] stored per step (R5); no external state written, no snapshot
    // ARGS: x0 private; y0 private; z0 private; sigma private; rho private; beta private
    // ---- forward sweep ----
    constexpr double lorenz_dt = 0.025;
    const T h = T(lorenz_dt);
    aad::ad<T> X[N + 1];
    aad::ad<T> Y[N + 1];
    aad::ad<T> Z[N + 1];
    aad::ad<T> k1x[N], k1y[N], k1z[N];
    aad::ad<T> x2[N], y2[N], z2[N];
    aad::ad<T> k2x[N], k2y[N], k2z[N];
    aad::ad<T> x3[N], y3[N], z3[N];
    aad::ad<T> k3x[N], k3y[N], k3z[N];
    aad::ad<T> x4[N], y4[N], z4[N];
    aad::ad<T> k4x[N], k4y[N], k4z[N];
    X[0] = +x0;
    Y[0] = +y0;
    Z[0] = +z0;
    for (int n = 0; n < N; ++n) {
        k1x[n] = sigma * (Y[n] - X[n]);
        k1y[n] = X[n] * (rho - Z[n]) - Y[n];
        k1z[n] = X[n] * Y[n] - beta * Z[n];
        x2[n] = X[n] + T(0.5) * h * k1x[n];
        y2[n] = Y[n] + T(0.5) * h * k1y[n];
        z2[n] = Z[n] + T(0.5) * h * k1z[n];
        k2x[n] = sigma * (y2[n] - x2[n]);
        k2y[n] = x2[n] * (rho - z2[n]) - y2[n];
        k2z[n] = x2[n] * y2[n] - beta * z2[n];
        x3[n] = X[n] + T(0.5) * h * k2x[n];
        y3[n] = Y[n] + T(0.5) * h * k2y[n];
        z3[n] = Z[n] + T(0.5) * h * k2z[n];
        k3x[n] = sigma * (y3[n] - x3[n]);
        k3y[n] = x3[n] * (rho - z3[n]) - y3[n];
        k3z[n] = x3[n] * y3[n] - beta * z3[n];
        x4[n] = X[n] + h * k3x[n];
        y4[n] = Y[n] + h * k3y[n];
        z4[n] = Z[n] + h * k3z[n];
        k4x[n] = sigma * (y4[n] - x4[n]);
        k4y[n] = x4[n] * (rho - z4[n]) - y4[n];
        k4z[n] = x4[n] * y4[n] - beta * z4[n];
        X[n + 1] = X[n] + h / T(6) * (k1x[n] + T(2) * k2x[n] + T(2) * k3x[n] + k4x[n]);
        Y[n + 1] = Y[n] + h / T(6) * (k1y[n] + T(2) * k2y[n] + T(2) * k3y[n] + k4y[n]);
        Z[n + 1] = Z[n] + h / T(6) * (k1z[n] + T(2) * k2z[n] + T(2) * k3z[n] + k4z[n]);
    }
    out = +Z[N];
    // ---- reverse sweep ----
    adj(out) = +Z[N];
    for (int n = N - 1; n >= 0; --n) {
        adj(Z[n + 1]) = Z[n] + h / T(6) * (k1z[n] + T(2) * k2z[n] + T(2) * k3z[n] + k4z[n]);
        adj(Y[n + 1]) = Y[n] + h / T(6) * (k1y[n] + T(2) * k2y[n] + T(2) * k3y[n] + k4y[n]);
        adj(X[n + 1]) = X[n] + h / T(6) * (k1x[n] + T(2) * k2x[n] + T(2) * k3x[n] + k4x[n]);
        adj(k4z[n]) = x4[n] * y4[n] - beta * z4[n];
        adj(k4y[n]) = x4[n] * (rho - z4[n]) - y4[n];
        adj(k4x[n]) = sigma * (y4[n] - x4[n]);
        adj(z4[n]) = Z[n] + h * k3z[n];
        adj(y4[n]) = Y[n] + h * k3y[n];
        adj(x4[n]) = X[n] + h * k3x[n];
        adj(k3z[n]) = x3[n] * y3[n] - beta * z3[n];
        adj(k3y[n]) = x3[n] * (rho - z3[n]) - y3[n];
        adj(k3x[n]) = sigma * (y3[n] - x3[n]);
        adj(z3[n]) = Z[n] + T(0.5) * h * k2z[n];
        adj(y3[n]) = Y[n] + T(0.5) * h * k2y[n];
        adj(x3[n]) = X[n] + T(0.5) * h * k2x[n];
        adj(k2z[n]) = x2[n] * y2[n] - beta * z2[n];
        adj(k2y[n]) = x2[n] * (rho - z2[n]) - y2[n];
        adj(k2x[n]) = sigma * (y2[n] - x2[n]);
        adj(z2[n]) = Z[n] + T(0.5) * h * k1z[n];
        adj(y2[n]) = Y[n] + T(0.5) * h * k1y[n];
        adj(x2[n]) = X[n] + T(0.5) * h * k1x[n];
        adj(k1z[n]) = X[n] * Y[n] - beta * Z[n];
        adj(k1y[n]) = X[n] * (rho - Z[n]) - Y[n];
        adj(k1x[n]) = sigma * (Y[n] - X[n]);
    }
    adj(Z[0]) = +z0;
    adj(Y[0]) = +y0;
    adj(X[0]) = +x0;
}
