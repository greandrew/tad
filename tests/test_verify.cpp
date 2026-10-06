// tests/test_verify.cpp — the V1-free verification macros AAD_VERIFY_ADJOINT_NO_V1 and AAD_VERIFY_ADJOINT_IO_NO_V1
// (tests/adjoint/verify.hpp) on two reference adjoints: a pure function (f_example) and a state function with in-out
// slots (sf_substeps). Each macro must register exactly the V2 and V3 cases, with the same drivers, tolerances and
// points as the three-case forms (whose V1 case is the only difference); the specs are the reference tests' own.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "adjoint/verify.hpp"
#include "src/forward/f_example.hpp"
#include "src/adjoint/f_example_adj.hpp"
#include "src/forward/sf_substeps.hpp"
#include "src/adjoint/sf_substeps_adj.hpp"

static const aad::verify::spec<2> f_example_spec{
    "f_example",
    {{-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 1.3}, {1.7, 0.0}, {1.0, 1.5707963267948966}, {-1.2, 0.8}},   // V1 extra points (not run here)
    {{0.0, 1.3}, {1.7, 0.0}, {1.0, 1.5707963267948966}, {-1.2, 0.8}},   // V2/V3 extra points
};

static const aad::verify::io_spec<12> sf_substeps_spec{
    "sf_substeps",
    {true, true, true, false, false, false, false, false, false, false, false, false},
    {{1.0, 5.0}, {1.0, 10.0}, {5.0, 50.0}, {150.0, 250.0}, {150.0, 250.0}, {0.005, 0.02},
     {0.03, 0.1}, {0.1, 0.2}, {3.0, 8.0}, {80.0, 150.0}, {2.0, 4.0}, {1.0e6, 5.0e6}},
    {   // V1 extra points (not run here; their margins are documented in tests/adjoint/test_sf_substeps.cpp)
        {2.0, 3.0, 10.0, 200.0, 200.0, 0.02, 0.05, 0.15, 5.0, 100.0, 3.0, 5.0e4},          // energy cap on
        {0.1, 3.0, 10.0, 200.0, 200.0, 0.01, 0.05, 0.15, 5.0, 100.0, 3.0, 3.0e6},          // threshold off
        {0.2, 1.0, 5.0, 150.0, 150.0, 0.02, 1.0, 0.1, 100.0, 150.0, 2.0, 5.0e6},           // cold cap + rescale
        {0.2, 1.0, 5.0, 150.0, 150.0, 0.005, 1.0, 0.1, 7.0 / 3.0, 150.0, 2.0, 5.0e6},      // rescale only
    },
    {   // V2/V3 extra points, the same trajectories
        {2.0, 3.0, 10.0, 200.0, 200.0, 0.02, 0.05, 0.15, 5.0, 100.0, 3.0, 5.0e4},          // energy cap on
        {0.1, 3.0, 10.0, 200.0, 200.0, 0.01, 0.05, 0.15, 5.0, 100.0, 3.0, 3.0e6},          // threshold off
        {0.2, 1.0, 5.0, 150.0, 150.0, 0.02, 1.0, 0.1, 100.0, 150.0, 2.0, 5.0e6},           // cold cap + rescale
        {0.2, 1.0, 5.0, 150.0, 150.0, 0.005, 1.0, 0.1, 7.0 / 3.0, 150.0, 2.0, 5.0e6},      // rescale only
    },
};

AAD_VERIFY_ADJOINT_NO_V1(f_example, f_example_spec)
AAD_VERIFY_ADJOINT_IO_NO_V1(sf_substeps, sf_substeps_spec)
