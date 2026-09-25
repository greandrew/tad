// study/hidden_tests/tierB/test_piecewise_mix.cpp — hidden V1-V3 test of piecewise_mix_adj (Tier B, Session B1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"
#include "piecewise_mix_points.hpp"

using PM = hidden::piecewise_mix_pack;
HIDDEN_VERIFY("piecewise_mix", hidden::piecewise_mix_spec, [](auto... x) { return PM::f(x...); }, [](auto&... a) { PM::adj(a...); })
