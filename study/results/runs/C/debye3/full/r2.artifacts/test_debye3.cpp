// tests/adjoint/test_debye3.cpp — V1/V2/V3 for debye3 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

// x = Θ/T ≥ 0 (x < 0 is GSL's domain error, NaN: not tested). Domain [0, 40] covers the Chebyshev
// region (x ≤ 4), the exponential sum (4 < x < x_expsum ≈ 35.35) and the start of the asymptotic
// region; h = ε^{1/3}·max(|x|, 40) ≈ 2.4e-4 inside the domain, so V1 points keep ≥ 10h ≈ 2.4e-3 from
// the region boundaries x_series ≈ 4.2e-8, 4, x_expsum and xcut ≈ 708.396 (for |x| > 40, 10h ≈ 6e-5·|x|).
// The series region x < x_series is narrower than 10h and is exercised by V2/V3 only. The recorded
// count nexp = ⌊xcut/x⌋ changes at x = xcut/k, where the value moves by ~e^{-708}: not a kink (§9).
// V2/V3 points sit exactly on each region boundary and on one nexp change (xcut/100).
static const aad::verify::spec<1> debye3_spec{
    "debye3",
    {{0.0, 40.0}},
    {{0.01}, {0.5}, {2.0}, {3.99}, {4.01}, {10.0}, {20.0}, {35.3}, {35.4}, {100.0}, {708.3}, {708.5}, {750.0}},
    {{0.0},
     {1e-8},
     {2.0 * 1.41421356237309504880168872421 * 1.4901161193847656e-08},
     {4.0},
     {-(0.69314718055994530942 + (-3.6043653389117154e+01))},
     {-(-7.0839641853226408e+02) / 100.0},
     {-(-7.0839641853226408e+02)},
     {800.0}},
};

AAD_VERIFY_ADJOINT(debye3, debye3_spec)
