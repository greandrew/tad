// study/hidden_tests/tierC/test_eos_dP_fd.cpp — hidden V1-V3 test of eos_dP_fd_adj (Tier C, Session C1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_dP_fd.hpp"
#include "src/adjoint/eos_dP_fd_adj.hpp"
#include "eos_dP_fd_points.hpp"

using P0 = hidden::eos_dP_fd_pack<0, 0>;
using P1 = hidden::eos_dP_fd_pack<0, 1>;
using P2 = hidden::eos_dP_fd_pack<2, 0>;
using P3 = hidden::eos_dP_fd_pack<2, 1>;
using P4 = hidden::eos_dP_fd_pack<5, 0>;
using P5 = hidden::eos_dP_fd_pack<6, 1>;

HIDDEN_VERIFY("eos_dP_fd phase 0 d/drho", hidden::eos_dP_fd_0_0, [](auto... x) { return P0::f(x...); }, [](auto&... a) { P0::adj(a...); })
HIDDEN_VERIFY("eos_dP_fd phase 0 d/dT", hidden::eos_dP_fd_0_1, [](auto... x) { return P1::f(x...); }, [](auto&... a) { P1::adj(a...); })
HIDDEN_VERIFY("eos_dP_fd phase 2 d/drho", hidden::eos_dP_fd_2_0, [](auto... x) { return P2::f(x...); }, [](auto&... a) { P2::adj(a...); })
HIDDEN_VERIFY("eos_dP_fd phase 2 d/dT", hidden::eos_dP_fd_2_1, [](auto... x) { return P3::f(x...); }, [](auto&... a) { P3::adj(a...); })
HIDDEN_VERIFY("eos_dP_fd phase 5 d/drho", hidden::eos_dP_fd_5_0, [](auto... x) { return P4::f(x...); }, [](auto&... a) { P4::adj(a...); })
HIDDEN_VERIFY("eos_dP_fd phase 6 d/dT", hidden::eos_dP_fd_6_1, [](auto... x) { return P5::f(x...); }, [](auto&... a) { P5::adj(a...); })
