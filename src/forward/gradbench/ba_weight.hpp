#pragma once
/// @file
/// @brief GradBench `ba`: weight regulariser of one observation (Tier A, written from
/// `evals/ba/README.md` and ADBench paper Eq. 12, Session A2). Registry hashes the marked region only.

#include <aad/aad.hpp>

/// @brief Weight error @f$1 - w^2@f$, which penalises a weight that deviates from 1.
/// The adjoint is `ba_weight_adj` (DESIGN.md §4).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param w the observation's weight (differentiated)
/// @return @f$1 - w^2@f$
// AAD-FORWARD-BEGIN ba_weight
template <class S>
AAD_HD S ba_weight(S w) {
    return S(1) - w * w;
}
// AAD-FORWARD-END ba_weight
