// study/hidden_tests/tierC/test_integrate_layer.cpp — hidden V1-V3 test of integrate_layer_adj (Tier C, Session C1; revised in C2).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/adjoint/integrate_layer_adj.hpp"
#include "integrate_layer_points.hpp"

#define LAYER_CASE(LABEL, SPEC, CALL) \
    HIDDEN_VERIFY_IO(LABEL, hidden::SPEC, [](auto&... a) { hidden::io_pack<hidden::CALL>::run(a...); }, [](auto&... a) { hidden::io_pack<hidden::CALL>::run(a...); })
LAYER_CASE("integrate_layer mantle", integrate_layer_mantle, il_mantle)
LAYER_CASE("integrate_layer Fo-Wds-Rwd", integrate_layer_fo, il_fo)
LAYER_CASE("integrate_layer Rwd-Brg", integrate_layer_rwd, il_rwd)
LAYER_CASE("integrate_layer Brg-PPv", integrate_layer_brg, il_brg)
// ode_tol 1e-6: V2/V3 only (see HIDDEN_VERIFY_IO_23); it still exercises the boundary Newton iteration
HIDDEN_VERIFY_IO_23("integrate_layer Brg-PPv 1e-6", hidden::integrate_layer_brg_loose,
                    [](auto&... a) { hidden::io_pack<hidden::il_brg_loose>::run(a...); },
                    [](auto&... a) { hidden::io_pack<hidden::il_brg_loose>::run(a...); })
LAYER_CASE("integrate_layer core outside-in", integrate_layer_core_out, il_core_out)
LAYER_CASE("integrate_layer core inside-out", integrate_layer_core_in, il_core_in)
// Stage B (C4): the hydrosphere
LAYER_CASE("integrate_layer hydrosphere B1", integrate_layer_water, il_water)
LAYER_CASE("integrate_layer hydrosphere inside-out", integrate_layer_water_in, il_water_in)
#define LAYER_CASE_23(LABEL, SPEC, CALL) \
    HIDDEN_VERIFY_IO_23(LABEL, hidden::SPEC, [](auto&... a) { hidden::io_pack<hidden::CALL>::run(a...); }, [](auto&... a) { hidden::io_pack<hidden::CALL>::run(a...); })
LAYER_CASE_23("integrate_layer hydrosphere B2 (Ice VII above 300 K)", integrate_layer_water_b2, il_water)
LAYER_CASE_23("integrate_layer hydrosphere B3 (Ice X)", integrate_layer_water_b3, il_water)
LAYER_CASE_23("integrate_layer Ice VI-VII 1e-6", integrate_layer_vi_loose, il_vi_loose)
LAYER_CASE_23("integrate_layer EBADFUNC halving", integrate_layer_halving, il_halving)

// ctl (last suggested step, the grid point before the last: mass, P, T) is a non-differentiated output
// (DESIGN.md §4, R7): the drivers do not check it; the adjoint must set it as the forward does (the V3
// value check extended to it). The suggested step inherits the rounding-dominated error estimate:
// compared to 1e-3 relative; the grid point to 1e-9 relative.
template <class Call>
void ctl_values(const aad::verify::io_spec<12>& s) {
    for (const auto& x : hidden::native_inputs<8>(s, Call::sc)) {
        auto xd = x;
        auto xa = hidden::as_ad(x);
        std::array<double, 4> od{}, cd{}, ca{};
        std::array<aad::ad<double>, 4> oa{};
        Call::run(xd, od, cd);
        Call::run(xa, oa, ca);
        CHECK(hidden::close_rel(ca[0], cd[0], 1e-3));
        for (int i = 1; i < 4; ++i) CHECK(hidden::close_rel(ca[i], cd[i], 1e-9));
    }
}
TEST_CASE("hidden V3: integrate_layer non-differentiated outputs ctl") {
    ctl_values<hidden::il_mantle>(hidden::integrate_layer_mantle);
    ctl_values<hidden::il_fo>(hidden::integrate_layer_fo);
    ctl_values<hidden::il_rwd>(hidden::integrate_layer_rwd);
    ctl_values<hidden::il_brg>(hidden::integrate_layer_brg);
    ctl_values<hidden::il_brg_loose>(hidden::integrate_layer_brg_loose);
    ctl_values<hidden::il_core_out>(hidden::integrate_layer_core_out);
    ctl_values<hidden::il_core_in>(hidden::integrate_layer_core_in);
    ctl_values<hidden::il_water>(hidden::integrate_layer_water);
    ctl_values<hidden::il_water>(hidden::integrate_layer_water_b2);
    ctl_values<hidden::il_water>(hidden::integrate_layer_water_b3);
    ctl_values<hidden::il_vi_loose>(hidden::integrate_layer_vi_loose);
    ctl_values<hidden::il_water_in>(hidden::integrate_layer_water_in);
    ctl_values<hidden::il_halving>(hidden::integrate_layer_halving);
}
