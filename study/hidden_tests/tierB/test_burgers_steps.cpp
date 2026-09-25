// study/hidden_tests/tierB/test_burgers_steps.cpp — hidden V1-V3 test of burgers_steps_adj (Tier B, Session B1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"
#include "burgers_steps_points.hpp"

using B16 = hidden::burgers_pack<16, 16>;
using B1 = hidden::burgers_pack<1, 3>;
HIDDEN_VERIFY("burgers_steps<16,16>", hidden::burgers_16_16, [](auto... x) { return B16::f(x...); }, [](auto&... a) { B16::adj(a...); })
HIDDEN_VERIFY("burgers_steps<1,3>", hidden::burgers_1_3, [](auto... x) { return B1::f(x...); }, [](auto&... a) { B1::adj(a...); })
