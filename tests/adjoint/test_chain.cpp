// tests/adjoint/test_chain.cpp — V1/V2/V3 for chain (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/chain.hpp"
#include "src/adjoint/chain_adj.hpp"

// chain(x, y) = (x*y + x) / y: no branches or kinks; the only constraint is y != 0 (final division).
// Random domain keeps y in [0.5, 2.5]; extra points cover negative y, x = 0 (d/dx = (y+1)/y, d/dy = 0)
// and a point where x*y + x = 0 (y = -1, d/dy = -x*(y+1)/y^2 vanishes).
static const aad::verify::spec<2> chain_spec{
    "chain",
    {{-2.0, 2.0}, {0.5, 2.5}},
    {{1.0, -1.0}, {-1.5, -0.7}, {0.0, 1.0}, {2.0, 0.25}},   // V1 extra points (no kinks, so no distance constraint applies)
    {{1.0, -1.0}, {-1.5, -0.7}, {0.0, 1.0}, {2.0, 0.25}},   // V2/V3 extra points
};

AAD_VERIFY_ADJOINT(chain, chain_spec)
