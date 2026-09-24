// src/forward/exponential_tail.hpp — the exponential-disc tail (1 + u) / exp(u), from L-Galaxies-AD
// include/ADUtils.hpp:328-358 (ExponentialTail). L-Galaxies-AD injects the closed-form derivative
// -u/exp(u) to survive exp overflow; here the expression is differentiated through, and the test
// domain keeps u well below the overflow band. Registry hashes the marked region only.
#pragma once
#include <aad/aad.hpp>

// AAD-FORWARD-BEGIN exponential_tail
template <class S>
AAD_HD S exponential_tail(S u) {
    return (S(1) + u) / aad::exp(u);
}
// AAD-FORWARD-END exponential_tail
