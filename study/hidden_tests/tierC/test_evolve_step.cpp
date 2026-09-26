// study/hidden_tests/tierC/test_evolve_step.cpp — hidden V1-V3 test of evolve_step_adj (Tier C, Session C1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/evolve_step.hpp"
#include "src/adjoint/evolve_step_adj.hpp"
#include "evolve_step_points.hpp"

using R0 = hidden::evolve_step_pack<0, 1e-12, -1, 5>;
using R1 = hidden::evolve_step_pack<1, 1e-8, 1, 0>;
using FO = hidden::evolve_step_pack<1, 1e-8, -1, 2>;
HIDDEN_VERIFY_IO("evolve_step reuse 0 Brg", hidden::evolve_step_r0, [](auto&... a) { R0::run(a...); }, [](auto&... a) { R0::run(a...); })
HIDDEN_VERIFY_IO("evolve_step reuse 1 Fe", hidden::evolve_step_r1, [](auto&... a) { R1::run(a...); }, [](auto&... a) { R1::run(a...); })
HIDDEN_VERIFY_IO("evolve_step reuse 1 Fo", hidden::evolve_step_fo, [](auto&... a) { FO::run(a...); }, [](auto&... a) { FO::run(a...); })
