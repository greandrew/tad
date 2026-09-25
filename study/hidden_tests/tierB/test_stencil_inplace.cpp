// study/hidden_tests/tierB/test_stencil_inplace.cpp — hidden V1-V3 test of stencil_inplace_adj (Tier B, Session B1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierB/stencil_inplace.hpp"
#include "src/adjoint/stencil_inplace_adj.hpp"
#include "stencil_inplace_points.hpp"

using S44 = hidden::stencil_pack<4, 4>;
using S11 = hidden::stencil_pack<1, 1>;
using S23 = hidden::stencil_pack<2, 3>;
HIDDEN_VERIFY_IO("stencil_inplace<4,4>", hidden::stencil_4_4, [](auto&... a) { S44::run(a...); }, [](auto&... a) { S44::run(a...); })
HIDDEN_VERIFY_IO("stencil_inplace<1,1>", hidden::stencil_1_1, [](auto&... a) { S11::run(a...); }, [](auto&... a) { S11::run(a...); })
HIDDEN_VERIFY_IO("stencil_inplace<2,3>", hidden::stencil_2_3, [](auto&... a) { S23::run(a...); }, [](auto&... a) { S23::run(a...); })
