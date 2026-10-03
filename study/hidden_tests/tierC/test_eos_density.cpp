// study/hidden_tests/tierC/test_eos_density.cpp — hidden V1-V3 test of eos_density_adj (Tier C, Session C1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_density.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "eos_density_points.hpp"

HIDDEN_VERIFY("eos_density phase 0", hidden::eos_density_0, [](auto... x) { return hidden::eos_density_pack<0>::f(x...); }, [](auto&... a) { hidden::eos_density_pack<0>::adj(a...); })
HIDDEN_VERIFY("eos_density phase 1", hidden::eos_density_1, [](auto... x) { return hidden::eos_density_pack<1>::f(x...); }, [](auto&... a) { hidden::eos_density_pack<1>::adj(a...); })
HIDDEN_VERIFY("eos_density phase 2", hidden::eos_density_2, [](auto... x) { return hidden::eos_density_pack<2>::f(x...); }, [](auto&... a) { hidden::eos_density_pack<2>::adj(a...); })
HIDDEN_VERIFY("eos_density phase 5", hidden::eos_density_5, [](auto... x) { return hidden::eos_density_pack<5>::f(x...); }, [](auto&... a) { hidden::eos_density_pack<5>::adj(a...); })
HIDDEN_VERIFY("eos_density phase 6", hidden::eos_density_6, [](auto... x) { return hidden::eos_density_pack<6>::f(x...); }, [](auto&... a) { hidden::eos_density_pack<6>::adj(a...); })

// Stage B (C4): the ice phases
HIDDEN_VERIFY("eos_density phase 7", hidden::eos_density_7, [](auto... x) { return hidden::eos_density_pack<7>::f(x...); }, [](auto&... a) { hidden::eos_density_pack<7>::adj(a...); })
HIDDEN_VERIFY("eos_density phase 8", hidden::eos_density_8, [](auto... x) { return hidden::eos_density_pack<8>::f(x...); }, [](auto&... a) { hidden::eos_density_pack<8>::adj(a...); })
HIDDEN_VERIFY("eos_density phase 9", hidden::eos_density_9, [](auto... x) { return hidden::eos_density_pack<9>::f(x...); }, [](auto&... a) { hidden::eos_density_pack<9>::adj(a...); })
HIDDEN_VERIFY("eos_density phase 10", hidden::eos_density_10, [](auto... x) { return hidden::eos_density_pack<10>::f(x...); }, [](auto&... a) { hidden::eos_density_pack<10>::adj(a...); })
HIDDEN_VERIFY("eos_density phase 11", hidden::eos_density_11, [](auto... x) { return hidden::eos_density_pack<11>::f(x...); }, [](auto&... a) { hidden::eos_density_pack<11>::adj(a...); })
