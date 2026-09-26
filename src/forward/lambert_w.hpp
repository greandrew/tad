// src/forward/lambert_w.hpp — principal branch of the Lambert W function by Newton iteration,
// stopped at a tolerance under a compile-time cap: development fixture for the bounded-loop form
// (DESIGN.md R5). Registry hashes the marked region only.
#pragma once
#include <aad/aad.hpp>

/// @brief Principal branch of Lambert W: the w with w·e^w = y, by Newton iteration.
///
/// Starts from w = log1p(y) and applies Newton steps dw = (w·e^w − y) / (e^w·(w + 1)) until
/// |dw| < 1e-13, at most @p NMAX steps, so the number of steps is decided at run time.
/// Domain y ∈ [0, 20]; @p NMAX = 32 is far above the 5–7 steps needed there in `double`.
/// Device use: one thread per point, y private. The adjoint is `lambert_w_adj` (DESIGN.md §4).
/// @tparam NMAX cap on the number of Newton steps.
/// @param y argument, y ≥ 0.
/// @return W(y).
// AAD-FORWARD-BEGIN lambert_w
template <int NMAX, class S>
AAD_HD S lambert_w(S y) {
    S w = aad::log1p(y);
    for (int i = 0; i < NMAX; ++i) {
        S ew = aad::exp(w);
        S dw = (w * ew - y) / (ew * (w + S(1)));
        w = w - dw;
        if (aad::abs(dw) < S(1e-13)) break;
    }
    return w;
}
// AAD-FORWARD-END lambert_w
