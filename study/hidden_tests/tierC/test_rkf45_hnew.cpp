// study/hidden_tests/tierC/test_rkf45_hnew.cpp — hidden V1-V3 test of rkf45_hnew_adj (Tier C, Session C1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"
#include "rkf45_hnew_points.hpp"

using D = hidden::rkf45_hnew_pack<1e-12, true>;
using X = hidden::rkf45_hnew_pack<0.5, false>;
HIDDEN_VERIFY("rkf45_hnew", hidden::rkf45_hnew_default, [](auto... x) { return D::f(x...); }, [](auto&... a) { D::adj(a...); })
HIDDEN_VERIFY("rkf45_hnew exact thresholds", hidden::rkf45_hnew_exact, [](auto... x) { return X::f(x...); }, [](auto&... a) { X::adj(a...); })
