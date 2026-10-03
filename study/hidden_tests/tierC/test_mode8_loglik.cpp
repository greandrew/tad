// study/hidden_tests/tierC/test_mode8_loglik.cpp — hidden V1-V3 test of mode8_loglik_adj (Tier C, Session C1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"
#include "mode8_loglik_points.hpp"

using P = hidden::mode8_loglik_pack;
HIDDEN_VERIFY("mode8_loglik", hidden::mode8_loglik_spec, [](auto... x) { return P::f(x...); }, [](auto&... a) { P::adj(a...); })
