// src/forward/sf_substeps.hpp — L-Galaxies star formation + supernova feedback over the STEPS
// substeps of one snapshot interval, ported from L-Galaxies-AD (C++ port of L-Galaxies 2020):
//   Croton star-formation rate      include/ModelStarFormation.hpp:613-641 (calculateCrotonStarFormationRate)
//   substep loop, stars = strdot*dt include/ModelStarFormation.hpp:195-305, ModelParam.hpp:760 (mSteps = 20)
//   stars rescale by reheating      include/StarFormationUtil.hpp:200-236 (update_stars_due_to_reheat)
//   order within a substep          include/ModelStarFormation.hpp:382-484: updateStarsDueToReheat, then
//                                   updateFromStarFormation (cold -> stars), then SN_feedback
//   Guo2010 SN reheating + caps     include/StarFormationUtil.hpp:124-194 (compute_sn_reheating), called
//                                   from the feedback path at :1110-1125 on the post-star-formation cold gas;
//                                   update_from_feedback (:920+) moves the reheated mass cold -> hot
// Simplifications for the port: no rings / H2 / density scaling / Eagle rescaling / ejection; the gas
// radius, Vmax and Vvir are held fixed over the substeps (in the model they are galaxy state updated
// elsewhere); dt is a fixed code-unit substep. State is updated in place (DESIGN §4 in-out).
// Code units as in L-Galaxies: masses 1e10 Msun/h, lengths Mpc/h, velocities km/s, time Mpc/h /
// (km/s); etaEnergy = EtaSN * EnergySN in code units (~3e6 (km/s)^2).
// Registry hashes the marked region only.
#pragma once
#include <aad/aad.hpp>

// AAD-FORWARD-BEGIN sf_substeps
inline constexpr int    sf_steps = 20;       // ModelParam::mSteps
inline constexpr double sf_dt    = 1.0e-5;   // one substep in code time units

template <class S>
AAD_HD void sf_substeps(S& coldGas, S& stars, S& hotGas,
                        S vmax, S vvir, S rgas,
                        S sfe, S sfrColdCrit, S epsReheat, S vpre, S slope, S etaEnergy) {
    const S tdyn      = rgas / vmax;
    const S coldCrit  = sfrColdCrit * vmax * rgas * S(0.5);
    const S reheatFac = epsReheat * (S(0.5) + S(1) / aad::pow(vmax / vpre, slope));
    const S capFac    = etaEnergy / (vvir * vvir);
    for (int i = 0; i < sf_steps; ++i) {
        // star formation (Croton 2006): strdot = sfe * (cold - coldCrit) / tdyn above the threshold
        S newStars = S(0);
        if (coldGas > coldCrit) {
            newStars = sfe * (coldGas - coldCrit) / tdyn * S(sf_dt);
        }
        // update_stars_due_to_reheat: a provisional reheating from the current cold gas decides
        // whether the new stars are rescaled so that stars + reheated fit in the cold gas
        S reheat0 = reheatFac * newStars;
        if (reheat0 > newStars * capFac) {
            reheat0 = newStars * capFac;
        }
        if (reheat0 > coldGas) {
            reheat0 = coldGas;
        }
        if (reheat0 + newStars > coldGas) {
            newStars = newStars * (coldGas / (reheat0 + newStars));
        }
        // update_from_star_formation: cold -> stars
        coldGas = coldGas - newStars;
        stars   = stars + newStars;
        // SN_feedback: reheating recomputed from the rescaled stars (Guo 2010, energy cap) and
        // capped by the cold gas that remains after star formation; cold -> hot
        S reheated = reheatFac * newStars;
        if (reheated > newStars * capFac) {
            reheated = newStars * capFac;
        }
        if (reheated > coldGas) {
            reheated = coldGas;
        }
        coldGas = coldGas - reheated;
        hotGas  = hotGas + reheated;
    }
}
// AAD-FORWARD-END sf_substeps
