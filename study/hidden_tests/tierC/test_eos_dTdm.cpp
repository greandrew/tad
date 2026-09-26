// study/hidden_tests/tierC/test_eos_dTdm.cpp — hidden V1-V3 test of eos_dTdm_adj (Tier C, Session C1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"
#include "eos_dTdm_points.hpp"

HIDDEN_VERIFY("eos_dTdm phase 0", hidden::eos_dTdm_0, [](auto... x) { return hidden::eos_dTdm_pack<0>::f(x...); }, [](auto&... a) { hidden::eos_dTdm_pack<0>::adj(a...); })
HIDDEN_VERIFY("eos_dTdm phase 5", hidden::eos_dTdm_5, [](auto... x) { return hidden::eos_dTdm_pack<5>::f(x...); }, [](auto&... a) { hidden::eos_dTdm_pack<5>::adj(a...); })
HIDDEN_VERIFY("eos_dTdm phase 6", hidden::eos_dTdm_6, [](auto... x) { return hidden::eos_dTdm_pack<6>::f(x...); }, [](auto&... a) { hidden::eos_dTdm_pack<6>::adj(a...); })
