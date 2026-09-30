// study/hidden_tests/tierC/test_hydro_rhs.cpp — hidden V1-V3 test of hydro_rhs_adj (Tier C, Session C1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"
#include "hydro_rhs_points.hpp"

using P0 = hidden::hydro_rhs_pack<-1, 5>;
using P1 = hidden::hydro_rhs_pack<-1, 2>;
using P2 = hidden::hydro_rhs_pack<1, 0>;

HIDDEN_VERIFY_IO("hydro_rhs outside-in Brg", hidden::hydro_rhs_out5, [](auto&... a) { P0::run(a...); }, [](auto&... a) { P0::run(a...); })
HIDDEN_VERIFY_IO("hydro_rhs outside-in Fo", hidden::hydro_rhs_out2, [](auto&... a) { P1::run(a...); }, [](auto&... a) { P1::run(a...); })
HIDDEN_VERIFY_IO("hydro_rhs inside-out Fe", hidden::hydro_rhs_in0, [](auto&... a) { P2::run(a...); }, [](auto&... a) { P2::run(a...); })
// Stage B (C4): the ice phases
using H7 = hidden::hydro_rhs_pack<-1, 7>;
using H9 = hidden::hydro_rhs_pack<-1, 9>;
using H10 = hidden::hydro_rhs_pack<-1, 10>;
using H11 = hidden::hydro_rhs_pack<-1, 11>;
using HI10 = hidden::hydro_rhs_pack<1, 10>;
HIDDEN_VERIFY_IO("hydro_rhs outside-in Ice Ih", hidden::hydro_rhs_out7, [](auto&... a) { H7::run(a...); }, [](auto&... a) { H7::run(a...); })
HIDDEN_VERIFY_IO("hydro_rhs outside-in Ice VI", hidden::hydro_rhs_out9, [](auto&... a) { H9::run(a...); }, [](auto&... a) { H9::run(a...); })
HIDDEN_VERIFY_IO("hydro_rhs outside-in Ice VII", hidden::hydro_rhs_out10, [](auto&... a) { H10::run(a...); }, [](auto&... a) { H10::run(a...); })
HIDDEN_VERIFY_IO("hydro_rhs outside-in Ice X", hidden::hydro_rhs_out11, [](auto&... a) { H11::run(a...); }, [](auto&... a) { H11::run(a...); })
HIDDEN_VERIFY_IO("hydro_rhs inside-out Ice VII", hidden::hydro_rhs_in10, [](auto&... a) { HI10::run(a...); }, [](auto&... a) { HI10::run(a...); })
