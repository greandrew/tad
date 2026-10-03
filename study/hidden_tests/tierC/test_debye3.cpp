// study/hidden_tests/tierC/test_debye3.cpp — hidden V1-V3 test of debye3_adj (Tier C, Session C1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"
#include "debye3_points.hpp"

using P = hidden::debye3_pack;
HIDDEN_VERIFY("debye3", hidden::debye3_spec, [](auto... x) { return P::f(x...); }, [](auto&... a) { P::adj(a...); })
