// src/forward/chain.hpp — three-statement chain with an overwritten local (Session 1 test function). Registry hashes the marked region only.
#pragma once
#include <aad/aad.hpp>

// AAD-FORWARD-BEGIN chain
template <class S>
AAD_HD S chain(S x, S y) {
    S t = x * y;
    t = t + x;
    return t / y;
}
// AAD-FORWARD-END chain
