// src/forward/f_example.hpp — the DESIGN.md §4 example. Registry hashes the marked region only.
#pragma once
#include <aad/aad.hpp>

// AAD-FORWARD-BEGIN f_example
template <class S>
AAD_HD S f_example(S x1, S x2) {
    S t = x1 * x2;
    return aad::sin(t) + x1;
}
// AAD-FORWARD-END f_example
