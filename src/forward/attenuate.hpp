// src/forward/attenuate.hpp — exp/log/sqrt chain (Session 2 test function). Registry hashes the marked region only.
#pragma once
#include <aad/aad.hpp>

// AAD-FORWARD-BEGIN attenuate
template <class S>
AAD_HD S attenuate(S x, S y) {
    S t = aad::sqrt(x * x + y);           // y > 0
    return aad::exp(-t) * aad::log(S(1) + t);
}
// AAD-FORWARD-END attenuate
