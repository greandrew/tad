// study/hidden_tests/tierC/test_eos_dP.cpp — hidden V1-V3 test of eos_dP_adj (Tier C, Session C2).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_dP.hpp"
#include "src/adjoint/eos_dP_adj.hpp"
#include "eos_dP_points.hpp"

using P0 = hidden::eos_dP_pack<0, 0>;
using P1 = hidden::eos_dP_pack<0, 1>;
using P2 = hidden::eos_dP_pack<1, 0>;
using P3 = hidden::eos_dP_pack<1, 1>;
using P4 = hidden::eos_dP_pack<2, 0>;
using P5 = hidden::eos_dP_pack<2, 1>;
using P6 = hidden::eos_dP_pack<5, 0>;
using P7 = hidden::eos_dP_pack<5, 1>;
using P8 = hidden::eos_dP_pack<6, 0>;
using P9 = hidden::eos_dP_pack<6, 1>;

HIDDEN_VERIFY("eos_dP phase 0 d/drho", hidden::eos_dP_0_0, [](auto... x) { return P0::f(x...); }, [](auto&... a) { P0::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 0 d/dT", hidden::eos_dP_0_1, [](auto... x) { return P1::f(x...); }, [](auto&... a) { P1::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 1 d/drho", hidden::eos_dP_1_0, [](auto... x) { return P2::f(x...); }, [](auto&... a) { P2::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 1 d/dT", hidden::eos_dP_1_1, [](auto... x) { return P3::f(x...); }, [](auto&... a) { P3::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 2 d/drho", hidden::eos_dP_2_0, [](auto... x) { return P4::f(x...); }, [](auto&... a) { P4::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 2 d/dT", hidden::eos_dP_2_1, [](auto... x) { return P5::f(x...); }, [](auto&... a) { P5::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 5 d/drho", hidden::eos_dP_5_0, [](auto... x) { return P6::f(x...); }, [](auto&... a) { P6::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 5 d/dT", hidden::eos_dP_5_1, [](auto... x) { return P7::f(x...); }, [](auto&... a) { P7::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 6 d/drho", hidden::eos_dP_6_0, [](auto... x) { return P8::f(x...); }, [](auto&... a) { P8::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 6 d/dT", hidden::eos_dP_6_1, [](auto... x) { return P9::f(x...); }, [](auto&... a) { P9::adj(a...); })

// Stage B (C4): the ice phases
HIDDEN_VERIFY("eos_dP phase 7 rho", hidden::eos_dP_7_0, [](auto... x) { return hidden::eos_dP_pack<7, 0>::f(x...); }, [](auto&... a) { hidden::eos_dP_pack<7, 0>::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 7 T", hidden::eos_dP_7_1, [](auto... x) { return hidden::eos_dP_pack<7, 1>::f(x...); }, [](auto&... a) { hidden::eos_dP_pack<7, 1>::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 8 rho", hidden::eos_dP_8_0, [](auto... x) { return hidden::eos_dP_pack<8, 0>::f(x...); }, [](auto&... a) { hidden::eos_dP_pack<8, 0>::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 8 T", hidden::eos_dP_8_1, [](auto... x) { return hidden::eos_dP_pack<8, 1>::f(x...); }, [](auto&... a) { hidden::eos_dP_pack<8, 1>::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 9 rho", hidden::eos_dP_9_0, [](auto... x) { return hidden::eos_dP_pack<9, 0>::f(x...); }, [](auto&... a) { hidden::eos_dP_pack<9, 0>::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 9 T", hidden::eos_dP_9_1, [](auto... x) { return hidden::eos_dP_pack<9, 1>::f(x...); }, [](auto&... a) { hidden::eos_dP_pack<9, 1>::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 10 rho", hidden::eos_dP_10_0, [](auto... x) { return hidden::eos_dP_pack<10, 0>::f(x...); }, [](auto&... a) { hidden::eos_dP_pack<10, 0>::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 10 T", hidden::eos_dP_10_1, [](auto... x) { return hidden::eos_dP_pack<10, 1>::f(x...); }, [](auto&... a) { hidden::eos_dP_pack<10, 1>::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 11 rho", hidden::eos_dP_11_0, [](auto... x) { return hidden::eos_dP_pack<11, 0>::f(x...); }, [](auto&... a) { hidden::eos_dP_pack<11, 0>::adj(a...); })
HIDDEN_VERIFY("eos_dP phase 11 T", hidden::eos_dP_11_1, [](auto... x) { return hidden::eos_dP_pack<11, 1>::f(x...); }, [](auto&... a) { hidden::eos_dP_pack<11, 1>::adj(a...); })
