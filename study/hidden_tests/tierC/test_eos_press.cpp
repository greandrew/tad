// study/hidden_tests/tierC/test_eos_press.cpp — hidden V1-V3 test of eos_press_adj (Tier C, Session C1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"
#include "eos_press_points.hpp"

HIDDEN_VERIFY("eos_press phase 0", hidden::eos_press_0, [](auto... x) { return hidden::eos_press_pack<0>::f(x...); }, [](auto&... a) { hidden::eos_press_pack<0>::adj(a...); })
HIDDEN_VERIFY("eos_press phase 1", hidden::eos_press_1, [](auto... x) { return hidden::eos_press_pack<1>::f(x...); }, [](auto&... a) { hidden::eos_press_pack<1>::adj(a...); })
HIDDEN_VERIFY("eos_press phase 2", hidden::eos_press_2, [](auto... x) { return hidden::eos_press_pack<2>::f(x...); }, [](auto&... a) { hidden::eos_press_pack<2>::adj(a...); })
HIDDEN_VERIFY("eos_press phase 3", hidden::eos_press_3, [](auto... x) { return hidden::eos_press_pack<3>::f(x...); }, [](auto&... a) { hidden::eos_press_pack<3>::adj(a...); })
HIDDEN_VERIFY("eos_press phase 4", hidden::eos_press_4, [](auto... x) { return hidden::eos_press_pack<4>::f(x...); }, [](auto&... a) { hidden::eos_press_pack<4>::adj(a...); })
HIDDEN_VERIFY("eos_press phase 5", hidden::eos_press_5, [](auto... x) { return hidden::eos_press_pack<5>::f(x...); }, [](auto&... a) { hidden::eos_press_pack<5>::adj(a...); })
HIDDEN_VERIFY("eos_press phase 6", hidden::eos_press_6, [](auto... x) { return hidden::eos_press_pack<6>::f(x...); }, [](auto&... a) { hidden::eos_press_pack<6>::adj(a...); })
