// study/hidden_tests/tierB/roe_flux_points.hpp — hidden-test spec and pack for roe_flux.
// Flat slots: 0-2 qL (rho, u, p), 3-5 qR, 6-8 F (output slots, io = true, pre-state ignored).
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierB/roe_flux.hpp"

namespace hidden {
inline const aad::verify::io_spec<9> roe_flux_spec{
    "hidden:roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.2, 2}, {-1.5, 1.5}, {0.2, 2}, {0.2, 2}, {-1.5, 1.5}, {0.2, 2}, {-1, 1}, {-1, 1}, {-1, 1}},
    {   // V1: each >= 10h from u~ = 0
        {1, 0.3, 1, 0.125, 0.1, 0.1, 0, 0, 0},              // Sod-like, moving
        {1, 1.05, 1, 1.1, 1.1, 1.05, 0, 0, 0},              // |lambda1| inside the Harten fix
        {1, 2.5, 1, 0.8, 2.4, 0.8, 0, 0, 0},                // supersonic: every |lambda| >= delta
        {0.6, -0.9, 1.4, 1.3, -1.2, 0.5, 0, 0, 0},          // left-moving, lambda3 inside the fix
    },
    {   // V2/V3: on the kinks
        {1, 0, 1, 0.125, 0, 0.1, 0, 0, 0},                  // Sod: uL = uR = 0, u~ = 0 (abs kink)
        {1, 0.5, 1, 0.25, -1, 0.5, 0, 0, 0},                // u~ = 0 exactly with different states
        {1, 0.5, 1, 1, 0.5, 1, 0, 0, 0},                    // qL = qR: zero wave strengths
        {1, 1.1832159566199232, 1, 1, 1.1832159566199232, 1, 0, 0, 0},   // sonic: lambda1 ~ 0
        {1, 1.1832159566199232, 1, 0.9, 1.2, 0.95, 0, 0, 0},             // near-sonic with jumps
    },
};

template <class S, class... A>
void roe_flux_pack(S& a0, A&... a) {
    static_assert(sizeof...(a) == 8);
    S* p[9] = {&a0, &a...};
    S qL[3], qR[3], F[3];
    for (int i = 0; i < 3; ++i) { qL[i] = *p[i]; qR[i] = *p[3 + i]; F[i] = *p[6 + i]; }
    if constexpr (is_ad<S>) {
        roe_flux_adj(qL, qR, F);
    } else {
        roe_flux(qL, qR, F);
    }
    for (int i = 0; i < 3; ++i) { *p[i] = qL[i]; *p[3 + i] = qR[i]; *p[6 + i] = F[i]; }
}
inline constexpr auto roe_flux_f = [](auto&... a) { roe_flux_pack(a...); };
}  // namespace hidden
