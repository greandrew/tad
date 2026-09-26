// study/hidden_tests/tierC/test_rkf45_step.cpp — hidden V1-V3 test of rkf45_step_adj (Tier C, Session C1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/adjoint/rkf45_step_adj.hpp"
#include "rkf45_step_points.hpp"

using P0 = hidden::rkf45_step_pack<-1, 5>;
using P1 = hidden::rkf45_step_pack<1, 0>;

HIDDEN_VERIFY_IO("rkf45_step outside-in Brg", hidden::rkf45_step_out5, [](auto&... a) { P0::run(a...); }, [](auto&... a) { P0::run(a...); })
HIDDEN_VERIFY_IO("rkf45_step inside-out Fe", hidden::rkf45_step_in0, [](auto&... a) { P1::run(a...); }, [](auto&... a) { P1::run(a...); })
