// tests/primal/primal_common.hpp — helpers for the Tier B primal tests (plain-double references).
#pragma once
#include <aad/aad.hpp>
#include "doctest.h"

#include <cmath>
#include <cstdint>
#include <random>

namespace primal {
inline double u01(std::mt19937_64& g) { return double(g() >> 11) * 0x1.0p-53; }
inline double uniform(std::mt19937_64& g, double lo, double hi) { return lo + u01(g) * (hi - lo); }
inline bool close(double a, double b, double rel) { return std::fabs(a - b) <= rel * std::max(1.0, std::fabs(b)); }
}  // namespace primal
