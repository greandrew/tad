#pragma once
/// @file
/// @brief GradBench `ode`: one fourth-order Runge-Kutta step of the cmpad `an_ode` system (Tier A,
/// written from `evals/ode/README.md` and the cmpad `an_ode` documentation, Session A2). Registry
/// hashes the marked region only.

#include <aad/aad.hpp>

/// @brief One classical RK4 step of size @f$h@f$ for the autonomous system
/// @f$y_0' = x_0@f$, @f$y_i' = x_i\, y_{i-1}@f$ (@f$i > 0@f$):
/// @f$y \leftarrow y + \tfrac h6 (k_1 + 2k_2 + 2k_3 + k_4)@f$ with @f$k_1 = f(y)@f$,
/// @f$k_2 = f(y + \tfrac h2 k_1)@f$, @f$k_3 = f(y + \tfrac h2 k_2)@f$, @f$k_4 = f(y + h k_3)@f$.
/// The README prints @f$y_i' = \sum_{j=1}^{i} x_j\, y_{i-1}@f$, but the cmpad analytic solution
/// @f$y_i(t) = t^{i+1}/(i+1)! \prod_{j \le i} x_j@f$ and GradBench's validator both give
/// @f$y_i' = x_i\, y_{i-1}@f$, which is implemented (study/PROTOCOL.md §11). Component @f$i@f$ of
/// every stage depends only on component @f$i-1@f$ of the previous stage, so the step is one pass
/// over @f$i@f$ carrying @f$y_{i-1}@f$ (pre-step) and the previous stage values. GradBench's primal is @f$y(2)@f$ from
/// @f$y(0) = 0@f$ after @f$s@f$ steps with @f$h = 2/s@f$; the tool's driver runs the steps.
/// The adjoint is `ode_rk4_step_adj` (DESIGN.md §4: `y` is an array of in-out slots).
/// @tparam N state and parameter size, a compile-time trip count (R5)
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param[in,out] y the state, updated in place from @f$y(t)@f$ to @f$y(t + h)@f$
/// @param x the ODE parameters (differentiated)
/// @param h the step size (not differentiated, R7)
// AAD-FORWARD-BEGIN ode_rk4_step
template <int N, class S>
AAD_HD void ode_rk4_step(S (&y)[N], const S (&x)[N], S h) {
    S yprev = y[0];   // y_{i-1} at the start of the step
    S k1 = x[0];      // f_0 = x_0 in every stage
    S k2 = x[0];
    S k3 = x[0];
    S k4 = x[0];
    y[0] = y[0] + h / S(6) * (k1 + S(2) * k2 + S(2) * k3 + k4);
    for (int i = 1; i < N; ++i) {
        const S yi  = y[i];
        const S k1i = x[i] * yprev;
        const S k2i = x[i] * (yprev + S(0.5) * h * k1);
        const S k3i = x[i] * (yprev + S(0.5) * h * k2);
        const S k4i = x[i] * (yprev + h * k3);
        y[i]  = yi + h / S(6) * (k1i + S(2) * k2i + S(2) * k3i + k4i);
        yprev = yi;
        k1    = k1i;
        k2    = k2i;
        k3    = k3i;
        k4    = k4i;
    }
}
// AAD-FORWARD-END ode_rk4_step
