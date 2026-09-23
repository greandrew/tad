// src/adjoint/sf_substeps_adj.hpp — adjoint of src/forward/sf_substeps.hpp::sf_substeps (derived via derive-adjoint).
// State function (DESIGN §4 in-out): coldGas, stars, hotGas are in-out slots; the other nine are pure inputs.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/sf_substeps.hpp"   // sf_steps (trip count) and sf_dt (literal) are R7 constants

template <class T>
AAD_HD void sf_substeps_adj(aad::ad<T>& coldGas, aad::ad<T>& stars, aad::ad<T>& hotGas,
                            aad::ad<T>& vmax, aad::ad<T>& vvir, aad::ad<T>& rgas,
                            aad::ad<T>& sfe, aad::ad<T>& sfrColdCrit, aad::ad<T>& epsReheat,
                            aad::ad<T>& vpre, aad::ad<T>& slope, aad::ad<T>& etaEnergy) {
    // TBR: tdyn (stmt 1) live; coldCrit (stmt 2) live; reheatFac (stmt 3) live; capFac (stmt 4) live; coldGas snapshotted into c[0] before update (R6); stars snapshotted into s[0] before update (R6); hotGas snapshotted into h[0] before update (R6); c[i], s[i], h[i] stored per iteration (R5); ns0[i], rh0[i], rh1[i], rh2[i], ns1[i], cm[i], re0[i], re1[i], re2[i] stored per iteration (R5); b1[i], b2[i], b3[i], b4[i], b5[i], b6[i] recorded per iteration from .v (R4, R5)
    // ARGS: coldGas private; stars private; hotGas private; vmax private; vvir private; rgas private; sfe uniform; sfrColdCrit uniform; epsReheat uniform; vpre uniform; slope uniform; etaEnergy uniform
    // ---- forward sweep ----
    aad::ad<T> tdyn      = rgas / vmax;
    aad::ad<T> coldCrit  = sfrColdCrit * vmax * rgas * T(0.5);
    aad::ad<T> reheatFac = epsReheat * (T(0.5) + T(1) / aad::pow(vmax / vpre, slope));
    aad::ad<T> capFac    = etaEnergy / (vvir * vvir);
    aad::ad<T> c[sf_steps + 1];
    aad::ad<T> s[sf_steps + 1];
    aad::ad<T> h[sf_steps + 1];
    aad::ad<T> ns0[sf_steps];
    aad::ad<T> rh0[sf_steps];
    aad::ad<T> rh1[sf_steps];
    aad::ad<T> rh2[sf_steps];
    aad::ad<T> ns1[sf_steps];
    aad::ad<T> cm[sf_steps];
    aad::ad<T> re0[sf_steps];
    aad::ad<T> re1[sf_steps];
    aad::ad<T> re2[sf_steps];
    bool b1[sf_steps];
    bool b2[sf_steps];
    bool b3[sf_steps];
    bool b4[sf_steps];
    bool b5[sf_steps];
    bool b6[sf_steps];
    c[0] = +coldGas;
    s[0] = +stars;
    h[0] = +hotGas;
    for (int i = 0; i < sf_steps; ++i) {
        b1[i] = (c[i].v > coldCrit.v);
        if (b1[i]) { ns0[i] = sfe * (c[i] - coldCrit) / tdyn * T(sf_dt); } else { ns0[i] = T(0); }
        rh0[i] = reheatFac * ns0[i];
        b2[i] = (rh0[i].v > ns0[i].v * capFac.v);
        if (b2[i]) { rh1[i] = ns0[i] * capFac; } else { rh1[i] = +rh0[i]; }
        b3[i] = (rh1[i].v > c[i].v);
        if (b3[i]) { rh2[i] = +c[i]; } else { rh2[i] = +rh1[i]; }
        b4[i] = (rh2[i].v + ns0[i].v > c[i].v);
        if (b4[i]) { ns1[i] = ns0[i] * (c[i] / (rh2[i] + ns0[i])); } else { ns1[i] = +ns0[i]; }
        cm[i]    = c[i] - ns1[i];
        s[i + 1] = s[i] + ns1[i];
        re0[i] = reheatFac * ns1[i];
        b5[i] = (re0[i].v > ns1[i].v * capFac.v);
        if (b5[i]) { re1[i] = ns1[i] * capFac; } else { re1[i] = +re0[i]; }
        b6[i] = (re1[i].v > cm[i].v);
        if (b6[i]) { re2[i] = +cm[i]; } else { re2[i] = +re1[i]; }
        c[i + 1] = cm[i] - re2[i];
        h[i + 1] = h[i] + re2[i];
    }
    coldGas = +c[sf_steps];
    stars   = +s[sf_steps];
    hotGas  = +h[sf_steps];
    // ---- reverse sweep ----
    adj(hotGas)  = +h[sf_steps];
    adj(stars)   = +s[sf_steps];
    adj(coldGas) = +c[sf_steps];
    for (int i = sf_steps - 1; i >= 0; --i) {
        adj(h[i + 1]) = h[i] + re2[i];
        adj(c[i + 1]) = cm[i] - re2[i];
        if (b6[i]) { adj(re2[i]) = +cm[i]; } else { adj(re2[i]) = +re1[i]; }
        if (b5[i]) { adj(re1[i]) = ns1[i] * capFac; } else { adj(re1[i]) = +re0[i]; }
        adj(re0[i]) = reheatFac * ns1[i];
        adj(s[i + 1]) = s[i] + ns1[i];
        adj(cm[i])    = c[i] - ns1[i];
        if (b4[i]) { adj(ns1[i]) = ns0[i] * (c[i] / (rh2[i] + ns0[i])); } else { adj(ns1[i]) = +ns0[i]; }
        if (b3[i]) { adj(rh2[i]) = +c[i]; } else { adj(rh2[i]) = +rh1[i]; }
        if (b2[i]) { adj(rh1[i]) = ns0[i] * capFac; } else { adj(rh1[i]) = +rh0[i]; }
        adj(rh0[i]) = reheatFac * ns0[i];
        if (b1[i]) { adj(ns0[i]) = sfe * (c[i] - coldCrit) / tdyn * T(sf_dt); } else { adj(ns0[i]) = T(0); }
    }
    adj(h[0]) = +hotGas;
    adj(s[0]) = +stars;
    adj(c[0]) = +coldGas;
    adj(capFac)    = etaEnergy / (vvir * vvir);
    adj(reheatFac) = epsReheat * (T(0.5) + T(1) / aad::pow(vmax / vpre, slope));
    adj(coldCrit)  = sfrColdCrit * vmax * rgas * T(0.5);
    adj(tdyn)      = rgas / vmax;
}
