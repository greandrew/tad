// study/hidden_tests/tierB/test_roe_flux.cpp — hidden V1-V3 test of roe_flux_adj (Tier B, Session B1).
// Run by study/hidden_verify.py against every repeat's adjoint; never visible to a derivation session.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"
#include "roe_flux_points.hpp"

HIDDEN_VERIFY_IO("roe_flux", hidden::roe_flux_spec, hidden::roe_flux_f, hidden::roe_flux_f)
