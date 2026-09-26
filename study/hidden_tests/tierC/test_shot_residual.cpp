// study/hidden_tests/tierC/test_shot_residual.cpp — hidden V1-V3 test of shot_residual_adj (Tier C, Session C1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/shot_residual.hpp"
#include "src/adjoint/shot_residual_adj.hpp"
#include "shot_residual_points.hpp"

using P = hidden::shot_residual_pack;
HIDDEN_VERIFY_IO("shot_residual", hidden::shot_residual_spec, [](auto&... a) { P::run(a...); }, [](auto&... a) { P::run(a...); })
