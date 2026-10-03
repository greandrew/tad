// src/adjoint/lorenz_rk4_adj.hpp — adjoint of src/forward/tierB/lorenz_rk4.hpp::lorenz_rk4 (derived via derive-adjoint).
// Scalar return: the six parameters are pure inputs (by value in the forward), the return value is the trailing out.
// The loop-carried state x, y, z is stored per step in x[N + 1], y[N + 1], z[N + 1]; every RK4 stage local is its own
// per-step array element (R5). lorenz_dt and h are not differentiated (R7).
#pragma once
#include <aad/aad.hpp>

template <int N, class T>
AAD_HD void lorenz_rk4_adj(aad::ad<T>& x0, aad::ad<T>& y0, aad::ad<T>& z0, aad::ad<T>& sigma, aad::ad<T>& rho,
                           aad::ad<T>& beta, aad::ad<T>& out) {
    // TBR: lorenz_dt (stmt 1) constexpr double (R7); h (stmt 2) plain T (R7), live; x[n] stored per iteration (R5, x[0] stmt 3, x[n + 1] stmt 27); y[n] stored per iteration (R5, y[0] stmt 4, y[n + 1] stmt 28); z[n] stored per iteration (R5, z[0] stmt 5, z[n + 1] stmt 29); k1x[n] (stmt 6) stored per iteration (R5); k1y[n] (stmt 7) stored per iteration (R5); k1z[n] (stmt 8) stored per iteration (R5); x2[n] (stmt 9) stored per iteration (R5); y2[n] (stmt 10) stored per iteration (R5); z2[n] (stmt 11) stored per iteration (R5); k2x[n] (stmt 12) stored per iteration (R5); k2y[n] (stmt 13) stored per iteration (R5); k2z[n] (stmt 14) stored per iteration (R5); x3[n] (stmt 15) stored per iteration (R5); y3[n] (stmt 16) stored per iteration (R5); z3[n] (stmt 17) stored per iteration (R5); k3x[n] (stmt 18) stored per iteration (R5); k3y[n] (stmt 19) stored per iteration (R5); k3z[n] (stmt 20) stored per iteration (R5); x4[n] (stmt 21) stored per iteration (R5); y4[n] (stmt 22) stored per iteration (R5); z4[n] (stmt 23) stored per iteration (R5); k4x[n] (stmt 24) stored per iteration (R5); k4y[n] (stmt 25) stored per iteration (R5); k4z[n] (stmt 26) stored per iteration (R5)
    // ARGS: x0 private; y0 private; z0 private; sigma uniform; rho uniform; beta uniform
    // ---- forward sweep ----
    constexpr double lorenz_dt = 0.025;
    const T h = T(lorenz_dt);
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
    for (int n = 0; n < N; ++n) {
        k1x[n]   = sigma * (y[n] - x[n]);
        k1y[n]   = x[n] * (rho - z[n]) - y[n];
        k1z[n]   = x[n] * y[n] - beta * z[n];
        x2[n]    = x[n] + T(0.5) * h * k1x[n];
        y2[n]    = y[n] + T(0.5) * h * k1y[n];
        z2[n]    = z[n] + T(0.5) * h * k1z[n];
        k2x[n]   = sigma * (y2[n] - x2[n]);
        k2y[n]   = x2[n] * (rho - z2[n]) - y2[n];
        k2z[n]   = x2[n] * y2[n] - beta * z2[n];
        x3[n]    = x[n] + T(0.5) * h * k2x[n];
        y3[n]    = y[n] + T(0.5) * h * k2y[n];
        z3[n]    = z[n] + T(0.5) * h * k2z[n];
        k3x[n]   = sigma * (y3[n] - x3[n]);
        k3y[n]   = x3[n] * (rho - z3[n]) - y3[n];
        k3z[n]   = x3[n] * y3[n] - beta * z3[n];
        x4[n]    = x[n] + h * k3x[n];
        y4[n]    = y[n] + h * k3y[n];
        z4[n]    = z[n] + h * k3z[n];
        k4x[n]   = sigma * (y4[n] - x4[n]);
        k4y[n]   = x4[n] * (rho - z4[n]) - y4[n];
        k4z[n]   = x4[n] * y4[n] - beta * z4[n];
        x[n + 1] = x[n] + h / T(6) * (k1x[n] + T(2) * k2x[n] + T(2) * k3x[n] + k4x[n]);
        y[n + 1] = y[n] + h / T(6) * (k1y[n] + T(2) * k2y[n] + T(2) * k3y[n] + k4y[n]);
        z[n + 1] = z[n] + h / T(6) * (k1z[n] + T(2) * k2z[n] + T(2) * k3z[n] + k4z[n]);
    }
    out = +z[N];
    // ---- reverse sweep ----
    adj(out) = +z[N];
    for (int n = N - 1; n >= 0; --n) {
        adj(z[n + 1]) = z[n] + h / T(6) * (k1z[n] + T(2) * k2z[n] + T(2) * k3z[n] + k4z[n]);
        adj(y[n + 1]) = y[n] + h / T(6) * (k1y[n] + T(2) * k2y[n] + T(2) * k3y[n] + k4y[n]);
        adj(x[n + 1]) = x[n] + h / T(6) * (k1x[n] + T(2) * k2x[n] + T(2) * k3x[n] + k4x[n]);
        adj(k4z[n])   = x4[n] * y4[n] - beta * z4[n];
        adj(k4y[n])   = x4[n] * (rho - z4[n]) - y4[n];
        adj(k4x[n])   = sigma * (y4[n] - x4[n]);
        adj(z4[n])    = z[n] + h * k3z[n];
        adj(y4[n])    = y[n] + h * k3y[n];
        adj(x4[n])    = x[n] + h * k3x[n];
        adj(k3z[n])   = x3[n] * y3[n] - beta * z3[n];
        adj(k3y[n])   = x3[n] * (rho - z3[n]) - y3[n];
        adj(k3x[n])   = sigma * (y3[n] - x3[n]);
        adj(z3[n])    = z[n] + T(0.5) * h * k2z[n];
        adj(y3[n])    = y[n] + T(0.5) * h * k2y[n];
        adj(x3[n])    = x[n] + T(0.5) * h * k2x[n];
        adj(k2z[n])   = x2[n] * y2[n] - beta * z2[n];
        adj(k2y[n])   = x2[n] * (rho - z2[n]) - y2[n];
        adj(k2x[n])   = sigma * (y2[n] - x2[n]);
        adj(z2[n])    = z[n] + T(0.5) * h * k1z[n];
        adj(y2[n])    = y[n] + T(0.5) * h * k1y[n];
        adj(x2[n])    = x[n] + T(0.5) * h * k1x[n];
        adj(k1z[n])   = x[n] * y[n] - beta * z[n];
        adj(k1y[n])   = x[n] * (rho - z[n]) - y[n];
        adj(k1x[n])   = sigma * (y[n] - x[n]);
    }
    adj(z[0]) = +z0;
    adj(y[0]) = +y0;
    adj(x[0]) = +x0;
}
