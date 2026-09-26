// study/hidden_tests/tierB/test_libor_pathwise.cpp — hidden V1-V3 test of libor_pathwise_adj (Tier B, Session B1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierB/libor_pathwise.hpp"
#include "src/adjoint/libor_pathwise_adj.hpp"
#include "libor_pathwise_points.hpp"

using P4 = hidden::libor_pack<4>;
using P1 = hidden::libor_pack<1>;
using P40 = hidden::libor_pack<40>;
HIDDEN_VERIFY("libor_pathwise<4>", hidden::libor_4, [](auto... x) { return P4::f(x...); }, [](auto&... a) { P4::adj(a...); })
HIDDEN_VERIFY("libor_pathwise<1>", hidden::libor_1, [](auto... x) { return P1::f(x...); }, [](auto&... a) { P1::adj(a...); })
HIDDEN_VERIFY("libor_pathwise<40>", hidden::libor_40, [](auto... x) { return P40::f(x...); }, [](auto&... a) { P40::adj(a...); })
