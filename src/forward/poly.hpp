// src/forward/poly.hpp — two-variable polynomial (Session 1 test function). Registry hashes the marked region only.
#pragma once
#include <aad/aad.hpp>

// AAD-FORWARD-BEGIN poly
template <class S>
AAD_HD S poly(S x, S y) {
    return x * x * y + S(2) * x - y * y * y;
}
// AAD-FORWARD-END poly
