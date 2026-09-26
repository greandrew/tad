// study/hidden_tests/tierB/test_lorenz_rk4.cpp — hidden V1-V3 test of lorenz_rk4_adj (Tier B, Session B1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"
#include "lorenz_rk4_points.hpp"

using L32 = hidden::lorenz_pack<32>;
using L1 = hidden::lorenz_pack<1>;
HIDDEN_VERIFY("lorenz_rk4<32>", hidden::lorenz_32, [](auto... x) { return L32::f(x...); }, [](auto&... a) { L32::adj(a...); })
HIDDEN_VERIFY("lorenz_rk4<1>", hidden::lorenz_1, [](auto... x) { return L1::f(x...); }, [](auto&... a) { L1::adj(a...); })
