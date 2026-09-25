#pragma once
/// @file
/// @brief Tier B: explicit first-order upwind steps of the 1-D inviscid Burgers equation on a
/// periodic grid (written from the textbook specification, Session B1). Registry hashes the marked
/// region only.

#include <aad/aad.hpp>

/// @brief @f$N@f$ conservative upwind (Murman–Roe) steps of @f$u_t + (\tfrac12 u^2)_x = 0@f$ on
/// @f$M@f$ periodic cells with @f$\lambda = \Delta t/\Delta x = 0.5@f$, returning
/// @f$J = \sum_i (u_i^N)^2@f$. The flux at interface @f$i+\tfrac12@f$ (cells @f$i@f$ and
/// @f$i+1 \bmod M@f$) is @f$f(u_i)@f$ if the wave speed @f$a = \tfrac12(u_i + u_{i+1}) \ge 0@f$, else
/// @f$f(u_{i+1})@f$, with @f$f(u) = \tfrac12 u^2@f$; the update is
/// @f$u_i^{n+1} = u_i^n - \lambda\,(F_{i+1/2} - F_{i-1/2})@f$. The flux is continuous at @f$a = 0@f$
/// (a kink in its derivative only). Stable (CFL @f$\le 0.5@f$) for @f$|u| \le 1@f$. The adjoint is
/// `burgers_steps_adj`.
/// @tparam N number of time steps, a compile-time trip count (R5)
/// @tparam M number of cells, a compile-time trip count (R5)
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param u0 the initial state (differentiated)
/// @return the sum of squares of the state after @f$N@f$ steps
// AAD-FORWARD-BEGIN burgers_steps
template <int N, int M, class S>
AAD_HD S burgers_steps(const S (&u0)[M]) {
    constexpr double burgers_lambda = 0.5;   // dt / dx
    S u[M];
    for (int i = 0; i < M; ++i) {
        u[i] = u0[i];
    }
    for (int n = 0; n < N; ++n) {
        S F[M];   // F[i]: flux through the interface between cell i and cell i+1 (periodic)
        for (int i = 0; i < M; ++i) {
            const int ip = (i + 1) % M;
            const S a = S(0.5) * (u[i] + u[ip]);
            if (a >= S(0)) {
                F[i] = S(0.5) * u[i] * u[i];
            } else {
                F[i] = S(0.5) * u[ip] * u[ip];
            }
        }
        for (int i = 0; i < M; ++i) {
            const int im = (i + M - 1) % M;
            u[i] = u[i] - S(burgers_lambda) * (F[i] - F[im]);
        }
    }
    S J = S(0);
    for (int i = 0; i < M; ++i) {
        J = J + u[i] * u[i];
    }
    return J;
}
// AAD-FORWARD-END burgers_steps
