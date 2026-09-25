#pragma once
/// @file
/// @brief Tier B: classical fourth-order Runge–Kutta integration of the Lorenz-63 system (written
/// from the textbook specification, Session B1). Registry hashes the marked region only.

#include <aad/aad.hpp>

/// @brief @f$N@f$ classical RK4 steps of size @f$\Delta t = 0.025@f$ for
/// @f$\dot x = \sigma(y - x)@f$, @f$\dot y = x(\rho - z) - y@f$, @f$\dot z = xy - \beta z@f$ from
/// @f$(x_0, y_0, z_0)@f$, returning the final @f$z@f$. The default @f$N = 32@f$ integrates to
/// @f$T = 0.8@f$, below two Lyapunov times of the chaotic regime. The adjoint is `lorenz_rk4_adj`.
/// @tparam N number of steps, a compile-time trip count (R5)
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param x0 initial x (differentiated)
/// @param y0 initial y (differentiated)
/// @param z0 initial z (differentiated)
/// @param sigma Prandtl number @f$\sigma@f$ (differentiated)
/// @param rho Rayleigh number @f$\rho@f$ (differentiated)
/// @param beta geometric factor @f$\beta@f$ (differentiated)
/// @return @f$z(N\Delta t)@f$
// AAD-FORWARD-BEGIN lorenz_rk4
template <int N, class S>
AAD_HD S lorenz_rk4(S x0, S y0, S z0, S sigma, S rho, S beta) {
    constexpr double lorenz_dt = 0.025;   // time step
    S x = x0;
    S y = y0;
    S z = z0;
    const S h = S(lorenz_dt);
    for (int n = 0; n < N; ++n) {
        const S k1x = sigma * (y - x);
        const S k1y = x * (rho - z) - y;
        const S k1z = x * y - beta * z;
        const S x2 = x + S(0.5) * h * k1x;
        const S y2 = y + S(0.5) * h * k1y;
        const S z2 = z + S(0.5) * h * k1z;
        const S k2x = sigma * (y2 - x2);
        const S k2y = x2 * (rho - z2) - y2;
        const S k2z = x2 * y2 - beta * z2;
        const S x3 = x + S(0.5) * h * k2x;
        const S y3 = y + S(0.5) * h * k2y;
        const S z3 = z + S(0.5) * h * k2z;
        const S k3x = sigma * (y3 - x3);
        const S k3y = x3 * (rho - z3) - y3;
        const S k3z = x3 * y3 - beta * z3;
        const S x4 = x + h * k3x;
        const S y4 = y + h * k3y;
        const S z4 = z + h * k3z;
        const S k4x = sigma * (y4 - x4);
        const S k4y = x4 * (rho - z4) - y4;
        const S k4z = x4 * y4 - beta * z4;
        x = x + h / S(6) * (k1x + S(2) * k2x + S(2) * k3x + k4x);
        y = y + h / S(6) * (k1y + S(2) * k2y + S(2) * k3y + k4y);
        z = z + h / S(6) * (k1z + S(2) * k2z + S(2) * k3z + k4z);
    }
    return z;
}
// AAD-FORWARD-END lorenz_rk4
