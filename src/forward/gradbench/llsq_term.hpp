#pragma once
/// @file
/// @brief GradBench `llsq`: one data point's term of the linear least-squares objective (Tier A,
/// written from `evals/llsq/README.md` and the cmpad `llsq_obj` documentation, Session A2).
/// Registry hashes the marked region only.

#include <aad/aad.hpp>

/// @brief @f$\tfrac12 \big(s - \sum_{j=0}^{M-1} x_j t^j\big)^2@f$ with
/// @f$s = \mathrm{sign}(t)@f$ (@f$-1@f$, @f$0@f$, @f$+1@f$ for @f$t <, =, > 0@f$). GradBench's
/// objective is the sum of this over @f$t_i = -1 + 2i/(n-1)@f$, @f$i = 0 \dots n-1@f$; the tool's
/// driver forms that sum. The adjoint is `llsq_term_adj` (DESIGN.md §4).
/// @tparam M number of polynomial coefficients, a compile-time trip count (R5)
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param x the coefficients @f$x_0 \dots x_{M-1}@f$ (differentiated)
/// @param t the sample location @f$t_i \in [-1, 1]@f$ (data: not differentiated, R7)
/// @return the point's term
// AAD-FORWARD-BEGIN llsq_term
template <int M, class S>
AAD_HD S llsq_term(const S (&x)[M], S t) {
    S s = S(0);
    if (t > S(0)) {
        s = S(1);
    } else if (t < S(0)) {
        s = S(-1);
    }
    S r = s;
    S p = S(1);   // t^j
    for (int j = 0; j < M; ++j) {
        r = r - x[j] * p;
        p = p * t;
    }
    return S(0.5) * r * r;
}
// AAD-FORWARD-END llsq_term
