// study/hidden_tests/tierC/test_shot_residual.cpp — hidden V1-V3 test of shot_residual_adj (Tier C, Session C1;
// Stage B, C4: three layers). Run by study/hidden_verify.py against every repeat's adjoint; never visible to a
// derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/shot_residual.hpp"
#include "src/adjoint/shot_residual_adj.hpp"
#include "shot_residual_points.hpp"

using P2 = hidden::shot_residual_2l_pack;
using P3 = hidden::shot_residual_pack<218>;
HIDDEN_VERIFY_IO("shot_residual", hidden::shot_residual_spec, [](auto&... a) { P2::run(a...); }, [](auto&... a) { P2::run(a...); })
HIDDEN_VERIFY_IO("shot_residual three layers", hidden::shot_residual_b, [](auto&... a) { P3::run(a...); }, [](auto&... a) { P3::run(a...); })
HIDDEN_VERIFY_IO_23("shot_residual no mantle", hidden::shot_residual_fm0, [](auto&... a) { P3::run(a...); }, [](auto&... a) { P3::run(a...); })
