// study/hidden_tests/tierC/test_rkf45_step.cpp — hidden V1-V3 test of rkf45_step_adj (Tier C, Session C1; revised in C2).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/adjoint/rkf45_step_adj.hpp"
#include "rkf45_step_points.hpp"

using P0 = hidden::rkf45_step_pack<-1, 5>;
using P1 = hidden::rkf45_step_pack<1, 0>;

HIDDEN_VERIFY_IO("rkf45_step outside-in Brg", hidden::rkf45_step_out5, [](auto&... a) { P0::run(a...); }, [](auto&... a) { P0::run(a...); })
HIDDEN_VERIFY_IO("rkf45_step inside-out Fe", hidden::rkf45_step_in0, [](auto&... a) { P1::run(a...); }, [](auto&... a) { P1::run(a...); })
// Stage B (C4): the ice phases
using P10 = hidden::rkf45_step_pack<-1, 10>;
using P7 = hidden::rkf45_step_pack<-1, 7>;
HIDDEN_VERIFY_IO("rkf45_step outside-in Ice VII", hidden::rkf45_step_out10, [](auto&... a) { P10::run(a...); }, [](auto&... a) { P10::run(a...); })
HIDDEN_VERIFY_IO("rkf45_step outside-in Ice Ih", hidden::rkf45_step_out7, [](auto&... a) { P7::run(a...); }, [](auto&... a) { P7::run(a...); })

// The error estimate is a non-differentiated output (DESIGN.md §4, R7): the drivers do not check it; the
// adjoint must set it as the forward does (the V3 value check extended to it). It is a difference of
// two solutions, so a last-bit difference in the adjoint's forward sweep moves it by ~1e-16 of the state:
// allowed 1e-13 of the state.
template <class Call>
void err_values(const aad::verify::io_spec<17>& s) {
    for (const auto& x : hidden::native_inputs<10>(s, Call::sc)) {
        auto xd = x;
        auto xa = hidden::as_ad(x);
        const auto ef = Call::ctl(xd);
        const auto ea = Call::ctl(xa);
        for (int i = 0; i < 3; ++i) CHECK(std::fabs(ea[i] - ef[i]) <= 1e-13 * std::fabs(x[2 + i]));
    }
}
TEST_CASE("hidden V3: rkf45_step non-differentiated output err") {
    err_values<hidden::rkf45_step_call<-1, 5>>(hidden::rkf45_step_out5);
    err_values<hidden::rkf45_step_call<1, 0>>(hidden::rkf45_step_in0);
    err_values<hidden::rkf45_step_call<-1, 10>>(hidden::rkf45_step_out10);
    err_values<hidden::rkf45_step_call<-1, 7>>(hidden::rkf45_step_out7);
}
