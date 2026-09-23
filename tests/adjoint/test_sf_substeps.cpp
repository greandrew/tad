// tests/adjoint/test_sf_substeps.cpp — V1/V2/V3 for sf_substeps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/sf_substeps.hpp"
#include "src/adjoint/sf_substeps_adj.hpp"

// sf_substeps(coldGas&, stars&, hotGas&, vmax, vvir, rgas, sfe, sfrColdCrit, epsReheat, vpre, slope, etaEnergy):
// state function, the first three slots are in-out. Each of the 20 substeps has six branches:
//   threshold     coldGas > coldCrit                        (star formation on/off)
//   energy cap 1  reheat0 > newStars * capFac               (provisional reheating clipped)
//   cold cap 1    reheat0 > coldGas                         (provisional reheating clipped)
//   rescale       reheat0 + newStars > coldGas              (newStars rescaled)
//   energy cap 2  reheated > newStars * capFac              (recomputed reheating clipped)
//   cold cap 2    reheated > coldGas after star formation   (recomputed reheating clipped)
// Random domain (L-Galaxies code units): coldCrit = sfrColdCrit*vmax*rgas/2 <= 0.5 < coldGas, so the
// threshold is on; reheatFac = epsReheat*(0.5 + (vpre/vmax)^slope) <= 12 < capFac = etaEnergy/vvir^2
// >= 16, so both energy caps are off; newStars <= 0.05*(coldGas - coldCrit) per step and reheat0 <=
// 0.6*(coldGas - coldCrit), so cold cap 1 and the rescale are off; the recomputed reheating equals
// reheat0 and is below coldGas - newStars >= coldGas - 0.05*(coldGas - coldCrit), so cold cap 2 is off;
// coldGas - coldCrit shrinks by a factor >= 0.35 per step without crossing the threshold. No branch
// flips within the FD step at any random point.
// pow(vmax/vpre, slope) with differentiated slope needs vmax/vpre > 0: automatic in the domain.
// Hand-chosen points (argument order as above). §9 only asks that every predicate stay >= 10h from its
// threshold at a V1 point; branches that differ between substeps are fine. Where the outputs vary as
// 1/rgas (newStars = sfe*(coldGas - coldCrit)*vmax/rgas*dt), rgas sits at the top of its domain so the
// V1 step h = eps^(1/3) is a small relative step on it (central-difference truncation ~ (h/rgas)^2).
//   energy cap on   : etaEnergy = 5e4 -> capFac = 1.25 < reheatFac = 3.125, so both energy caps are on at
//                     every step (fixed ratio, far from the flip); cold caps and rescale off. V1 ok.
//   threshold off   : coldGas = 0.1 < coldCrit = 0.15, nothing happens at any step (far from the flip). V1 ok.
//   cold cap+rescale: coldGas = 0.2, sfe = 1, epsReheat = 100, vmax = vpre -> at step 0 reheat0 = 0.56 > 0.2
//                     (cold cap 1), 0.2 + 0.0038 > 0.2 (rescale), reheated = 0.55 > 0.196 (cold cap 2), all
//                     percent-level margins; coldGas becomes exactly zero (cm - cm) and from step 1 on
//                     every per-step quantity is exactly T(0) whatever the inputs, so the remaining
//                     predicates cannot move under the FD step. V1 ok.
//   rescale only    : coldGas = 0.2, sfe = 1, epsReheat = 7/3 -> at step 0 reheat0 = 0.17 < 0.2 (cold cap 1
//                     off) and reheat0 + newStars = 0.22 > 0.2 (rescale on, margin 0.019). Whenever the
//                     rescale fires without cold cap 1 the recomputed reheating equals the remaining cold
//                     gas analytically, so cold cap 2 sits on a tie that rounding resolves either way;
//                     both arms give the same value and the same partials (reheated = coldGas after star
//                     formation, next coldGas = 0), so it is not a kink and V1 is unaffected; from step 1
//                     on the threshold is off with coldGas ~ 1e-17 << coldCrit. V1 ok.
// All four hand-chosen points are also V2/V3 points (V2/V3 may sit on the flips anyway).
static const aad::verify::io_spec<12> sf_substeps_spec{
    "sf_substeps",
    {true, true, true, false, false, false, false, false, false, false, false, false},
    {{1.0, 5.0}, {1.0, 10.0}, {5.0, 50.0}, {150.0, 250.0}, {150.0, 250.0}, {0.005, 0.02},
     {0.03, 0.1}, {0.1, 0.2}, {3.0, 8.0}, {80.0, 150.0}, {2.0, 4.0}, {1.0e6, 5.0e6}},
    {   // V1 extra points, every predicate >= 10h from its threshold (or unable to move, see above)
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

AAD_VERIFY_ADJOINT_IO(sf_substeps, sf_substeps_spec)
