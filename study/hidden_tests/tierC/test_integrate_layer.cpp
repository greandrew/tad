// study/hidden_tests/tierC/test_integrate_layer.cpp — hidden V1-V3 test of integrate_layer_adj (Tier C, Session C1).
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
LAYER_CASE("integrate_layer Brg-PPv 1e-6", integrate_layer_brg_loose, il_brg_loose)
LAYER_CASE("integrate_layer core outside-in", integrate_layer_core_out, il_core_out)
LAYER_CASE("integrate_layer core inside-out", integrate_layer_core_in, il_core_in)
