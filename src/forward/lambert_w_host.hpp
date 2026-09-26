// src/forward/lambert_w_host.hpp — principal branch of the Lambert W function by Newton iteration
// with no cap on the number of steps: development fixture for the host-only loop form
// (DESIGN.md R5). Registry hashes the marked region only.
#pragma once
#include <aad/aad.hpp>

/// @brief Principal branch of Lambert W: the w with w·e^w = y, by Newton iteration (host only).
///
/// Starts from w = log1p(y) and applies Newton steps dw = (w·e^w − y) / (e^w·(w + 1)) until
/// |dw| < 1e-13, with no cap on the number of steps. Host-only (`AAD_HOST`, registry
/// `profile = "host"`): it never runs on device. Domain y ∈ [0, 20]; instantiate on `double`
/// (a `float` iteration may never reach the tolerance). The adjoint is `lambert_w_host_adj`
/// (DESIGN.md §4).
/// @param y argument, y ≥ 0.
/// @return W(y).
// AAD-FORWARD-BEGIN lambert_w_host
template <class S>
AAD_HOST S lambert_w_host(S y) {
    S w = aad::log1p(y);
    for (;;) {
        S ew = aad::exp(w);
        S dw = (w * ew - y) / (ew * (w + S(1)));
        w = w - dw;
        if (aad::abs(dw) < S(1e-13)) break;
    }
    return w;
}
// AAD-FORWARD-END lambert_w_host
