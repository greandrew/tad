#pragma once
/// @file
/// @brief Tier B: Gauss–Seidel sweeps of the 5-point Laplacian, updating the grid in place (written
/// from the textbook specification, Session B1). Registry hashes the marked region only.

#include <aad/aad.hpp>

/// @brief @f$K@f$ lexicographic Gauss–Seidel sweeps for @f$\Delta u = f@f$ on the unit square with
/// an @f$n \times n@f$ interior, @f$h = 1/(n+1)@f$, updating @f$u@f$ **in place**:
/// @f$u_k \leftarrow \tfrac14\,(u_W + u_E + u_S + u_N - h^2 f_k)@f$ for @f$k = 0 \dots n^2-1@f$, where a
/// neighbour outside the interior is read from the corresponding boundary edge. Cells are row-major,
/// @f$k = r n + c@f$, row @f$r@f$ from south to north, column @f$c@f$ from west to east, so the west
/// and south neighbours already hold this sweep's values. The adjoint is `stencil_inplace_adj`
/// (DESIGN.md §4: `u` is an array of in-out slots).
/// @tparam K number of sweeps, a compile-time trip count (R5)
/// @tparam n interior cells per side, a compile-time trip count (R5)
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param[in,out] u the interior values, updated in place (differentiated)
/// @param west boundary values at column @f$-1@f$, one per row (differentiated)
/// @param east boundary values at column @f$n@f$, one per row (differentiated)
/// @param south boundary values at row @f$-1@f$, one per column (differentiated)
/// @param north boundary values at row @f$n@f$, one per column (differentiated)
/// @param f the right-hand side at the interior cells (differentiated)
// AAD-FORWARD-BEGIN stencil_inplace
template <int K, int n, class S>
AAD_HD void stencil_inplace(S (&u)[n * n], const S (&west)[n], const S (&east)[n],
                            const S (&south)[n], const S (&north)[n], const S (&f)[n * n]) {
    const S h2 = S(1) / S((n + 1) * (n + 1));
    for (int s = 0; s < K; ++s) {
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) {
                const int k = r * n + c;
                const S uw = (c > 0) ? u[k - 1] : west[r];
                const S ue = (c < n - 1) ? u[k + 1] : east[r];
                const S us = (r > 0) ? u[k - n] : south[c];
                const S un = (r < n - 1) ? u[k + n] : north[c];
                u[k] = S(0.25) * (uw + ue + us + un - h2 * f[k]);
            }
        }
    }
}
// AAD-FORWARD-END stencil_inplace
