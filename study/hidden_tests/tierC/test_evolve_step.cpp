// study/hidden_tests/tierC/test_evolve_step.cpp — hidden V1-V3 test of evolve_step_adj (Tier C, Session C1; revised in C2).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/evolve_step.hpp"
#include "src/adjoint/evolve_step_adj.hpp"
#include "evolve_step_points.hpp"

using R0 = hidden::evolve_step_pack<0, 1e-12, -1, 5>;
using R1 = hidden::evolve_step_pack<1, 1e-8, 1, 0>;
using FO = hidden::evolve_step_pack<1, 1e-8, -1, 2>;
HIDDEN_VERIFY_IO("evolve_step reuse 0 Brg", hidden::evolve_step_r0, [](auto&... a) { R0::run(a...); }, [](auto&... a) { R0::run(a...); })
HIDDEN_VERIFY_IO("evolve_step reuse 1 Fe", hidden::evolve_step_r1, [](auto&... a) { R1::run(a...); }, [](auto&... a) { R1::run(a...); })
HIDDEN_VERIFY_IO("evolve_step reuse 1 Fo", hidden::evolve_step_fo, [](auto&... a) { FO::run(a...); }, [](auto&... a) { FO::run(a...); })
// Stage B (C4): Ice VII, Ice Ih, and GSL_EBADFUNC (V2/V3: the outputs are the inputs and a Newton guess; V1
// would difference an identity)
using VII = hidden::evolve_step_pack<0, 1e-12, -1, 10>;
using IH = hidden::evolve_step_pack<1, 1e-8, -1, 7>;
using BAD = hidden::evolve_step_bad_pack<1, 1e-12, 1, 7>;
HIDDEN_VERIFY_IO("evolve_step reuse 0 Ice VII", hidden::evolve_step_vii, [](auto&... a) { VII::run(a...); }, [](auto&... a) { VII::run(a...); })
HIDDEN_VERIFY_IO("evolve_step reuse 1 Ice Ih", hidden::evolve_step_ih, [](auto&... a) { IH::run(a...); }, [](auto&... a) { IH::run(a...); })
HIDDEN_VERIFY_IO_23("evolve_step EBADFUNC", hidden::evolve_step_bad, [](auto&... a) { BAD::run(a...); }, [](auto&... a) { BAD::run(a...); })

// h_next and status are non-differentiated outputs (DESIGN.md §4, R7): the drivers do not check them; the
// adjoint must set them as the forward does (the V3 value check extended to them). h_next comes from the
// rounding-dominated error estimate, so it is compared to 1e-3 relative; status exactly.
template <class Call>
void ctl_values(const aad::verify::io_spec<19>& s) {
    for (const auto& x : hidden::native_inputs<11>(s, Call::sc)) {
        auto xd = x;
        auto xa = hidden::as_ad(x);
        std::array<double, 8> od{};
        std::array<aad::ad<double>, 8> oa{};
        std::array<double, 2> cd{}, ca{};
        Call::run(xd, od, cd);
        Call::run(xa, oa, ca);
        CHECK(hidden::close_rel(ca[0], cd[0], 1e-3));
        CHECK(ca[1] == cd[1]);
    }
}
TEST_CASE("hidden V3: evolve_step non-differentiated outputs h_next, status") {
    ctl_values<hidden::evolve_step_call<0, 1e-12, -1, 5>>(hidden::evolve_step_r0);
    ctl_values<hidden::evolve_step_call<1, 1e-8, 1, 0>>(hidden::evolve_step_r1);
    ctl_values<hidden::evolve_step_call<1, 1e-8, -1, 2>>(hidden::evolve_step_fo);
    ctl_values<hidden::evolve_step_call<0, 1e-12, -1, 10>>(hidden::evolve_step_vii);
    ctl_values<hidden::evolve_step_call<1, 1e-8, -1, 7>>(hidden::evolve_step_ih);
}
