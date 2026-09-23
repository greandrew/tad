# Worked examples (reviewed adjoints)

One entry per function that has been through `derive-adjoint` and `adjoint-reviewer`: the forward
source (marked region), the TBR/ARGS block, the final adjoint body, and the reviewer's verdict
line from `adjoints.toml`. Regenerated whenever a function is re-derived (script kept by the main
agent). Read the entry closest in shape to a new target before step 2 of `derive-adjoint`:
straight line → f_example / poly; source branch → rational; overwritten local → chain; math
domains and kinks → attenuate / clamp_pow; loop + in-out state → sf_substeps; composite call and
array output → exponential_tail / ring_fractions.


## f_example

Straight line with one math call; the DESIGN §4 example.

**Forward (`src/forward/f_example.hpp`)**
```cpp
// AAD-FORWARD-BEGIN f_example
template <class S>
AAD_HD S f_example(S x1, S x2) {
    S t = x1 * x2;
    return aad::sin(t) + x1;
}
// AAD-FORWARD-END f_example
```
**TBR block**
```
// TBR: t (stmt 1) live; x1, x2 inputs never assigned, live
// ARGS: x1 private; x2 private
```
**Adjoint (`src/adjoint/f_example_adj.hpp`)**
```cpp
template <class T>
AAD_HD void f_example_adj(aad::ad<T>& x1, aad::ad<T>& x2, aad::ad<T>& y) {
    // TBR: t (stmt 1) live; x1, x2 inputs never assigned, live
    // ARGS: x1 private; x2 private
    // ---- forward sweep ----
    aad::ad<T> t = x1 * x2;
    y = aad::sin(t) + x1;
    // ---- reverse sweep ----
    adj(y) = aad::sin(t) + x1;
    adj(t) = x1 * x2;
}
```
**Review:** VERIFIED (2026-09-23) — Independent SSA/TBR agrees (t live, no storage); R1-R9 clean, reverse sweep mirrors the forward text exactly; V1 5.9e-11, V2 5.6e-17, V3 ok.


## poly

Single polynomial statement; duplicate leaf occurrences (`x*x*y`) accumulate through the node tree.

**Forward (`src/forward/poly.hpp`)**
```cpp
// AAD-FORWARD-BEGIN poly
template <class S>
AAD_HD S poly(S x, S y) {
    return x * x * y + S(2) * x - y * y * y;
}
// AAD-FORWARD-END poly
```
**TBR block**
```
// TBR: out (stmt 1) needs x, y — inputs, never assigned, live
// ARGS: x private; y private
```
**Adjoint (`src/adjoint/poly_adj.hpp`)**
```cpp
template <class T>
AAD_HD void poly_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: out (stmt 1) needs x, y — inputs, never assigned, live
    // ARGS: x private; y private
    // ---- forward sweep ----
    out = x * x * y + T(2) * x - y * y * y;
    // ---- reverse sweep ----
    adj(out) = x * x * y + T(2) * x - y * y * y;
}
```
**Review:** VERIFIED (2026-09-23) — Re-derived on Session 2 nodes, identical to Session 1; independent SSA/TBR agrees (single straight-line statement, no storage, x/y private); R1-R9 clean; V1 5.2e-11, V2 8.9e-16, V3 ok.


## rational

Source-level branch on sign: recorded once in `b1` from `.v`, arms mirrored as blocks (R4).

**Forward (`src/forward/rational.hpp`)**
```cpp
// AAD-FORWARD-BEGIN rational
template <class S>
AAD_HD S rational(S x, S y) {
    if (x > S(0)) {
        return (x * y + S(1)) / (x + S(2));
    } else {
        return (x - y) / (S(1) + y * y);
    }
}
// AAD-FORWARD-END rational
```
**TBR block**
```
// TBR: b1 (stmt 1) recorded once from x.v (R4); out (stmt 2) needs x, y — inputs, never assigned, live
// ARGS: x private; y private
```
**Adjoint (`src/adjoint/rational_adj.hpp`)**
```cpp
template <class T>
AAD_HD void rational_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: b1 (stmt 1) recorded once from x.v (R4); out (stmt 2) needs x, y — inputs, never assigned, live
    // ARGS: x private; y private
    // ---- forward sweep ----
    const bool b1 = (x.v > T(0));
    if (b1) { out = (x * y + T(1)) / (x + T(2)); } else { out = (x - y) / (T(1) + y * y); }
    // ---- reverse sweep ----
    if (b1) { adj(out) = (x * y + T(1)) / (x + T(2)); } else { adj(out) = (x - y) / (T(1) + y * y); }
}
```
**Review:** VERIFIED (2026-09-23) — Re-derived on Session 2 nodes, identical to Session 1; branch recorded once in b1 and reverse arms mirror the forward text exactly; no locals, nothing stored; V1 2.3e-11, V2 5.6e-17, V3 ok, points on both sides of the x=0 branch.


## chain

Overwritten local `t` in the source becomes `t0`, `t1` (R1); reverse order is the exact mirror.

**Forward (`src/forward/chain.hpp`)**
```cpp
// AAD-FORWARD-BEGIN chain
template <class S>
AAD_HD S chain(S x, S y) {
    S t = x * y;
    t = t + x;
    return t / y;
}
// AAD-FORWARD-END chain
```
**TBR block**
```
// TBR: t0 (stmt 1) live; t1 (stmt 2) live
// ARGS: x private; y private
```
**Adjoint (`src/adjoint/chain_adj.hpp`)**
```cpp
template <class T>
AAD_HD void chain_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: t0 (stmt 1) live; t1 (stmt 2) live
    // ARGS: x private; y private
    // ---- forward sweep ----
    aad::ad<T> t0 = x * y;
    aad::ad<T> t1 = t0 + x;
    out = t1 / y;
    // ---- reverse sweep ----
    adj(out) = t1 / y;
    adj(t1) = t0 + x;
    adj(t0) = x * y;
}
```
**Review:** VERIFIED (2026-09-23) — Re-derived on Session 2 nodes, statements identical to Session 1, TBR line now normative; SSA/TBR agree independently (t0, t1 live, no storage, x/y private); R1-R9 clean; V1 5.9e-10, V2 2.2e-16, V3 ok.


## attenuate

Math partials with domain notes (sqrt at 0): the test domain keeps `x*x + y >= 0.5`.

**Forward (`src/forward/attenuate.hpp`)**
```cpp
// AAD-FORWARD-BEGIN attenuate
template <class S>
AAD_HD S attenuate(S x, S y) {
    S t = aad::sqrt(x * x + y);           // y > 0
    return aad::exp(-t) * aad::log(S(1) + t);
}
// AAD-FORWARD-END attenuate
```
**TBR block**
```
// TBR: t (stmt 1) live; x, y inputs never assigned, live
// ARGS: x private; y private
```
**Adjoint (`src/adjoint/attenuate_adj.hpp`)**
```cpp
template <class T>
AAD_HD void attenuate_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: t (stmt 1) live; x, y inputs never assigned, live
    // ARGS: x private; y private
    // ---- forward sweep ----
    aad::ad<T> t = aad::sqrt(x * x + y);
    out = aad::exp(-t) * aad::log(T(1) + t);
    // ---- reverse sweep ----
    adj(out) = aad::exp(-t) * aad::log(T(1) + t);
    adj(t) = aad::sqrt(x * x + y);
}
```
**Review:** VERIFIED (2026-09-23) — Independent SSA/TBR matches (t live, no storage); R1-R9 clean; V1 5.3e-12, V2 1.4e-17, V3 ok; domain y in [0.5,3] avoids the sqrt singularity.


## clamp_pow

Library `max` (kink at x == y) and `pow` in both shapes; no recorded bool for a library select (§7); V1 points 1e-3 off the kink, V2/V3 on it.

**Forward (`src/forward/clamp_pow.hpp`)**
```cpp
// AAD-FORWARD-BEGIN clamp_pow
template <class S>
AAD_HD S clamp_pow(S x, S y) {
    S m = aad::max(x, y);                 // tie → first argument (x)
    return aad::pow(m, S(1.5)) + aad::pow(x, y);   // x > 0
}
// AAD-FORWARD-END clamp_pow
```
**TBR block**
```
// TBR: m (stmt 1) live; x, y inputs never assigned, live
// ARGS: x private; y private
```
**Adjoint (`src/adjoint/clamp_pow_adj.hpp`)**
```cpp
template <class T>
AAD_HD void clamp_pow_adj(aad::ad<T>& x, aad::ad<T>& y, aad::ad<T>& out) {
    // TBR: m (stmt 1) live; x, y inputs never assigned, live
    // ARGS: x private; y private
    // ---- forward sweep ----
    aad::ad<T> m = aad::max(x, y);
    out = aad::pow(m, T(1.5)) + aad::pow(x, y);
    // ---- reverse sweep ----
    adj(out) = aad::pow(m, T(1.5)) + aad::pow(x, y);
    adj(m) = aad::max(x, y);
}
```
**Review:** VERIFIED (2026-09-23) — SSA/TBR match an independent derivation; mirror is exact; max kink tested on both sides (V1 at 1e-3) and on the tie (V2/V3); V1 4.1e-11, V2 2.8e-16, V3 ok.


## sf_substeps

State function (three in-out slots, DESIGN §4) over a 20-step loop with six branches per iteration: snapshots `c[0] = +coldGas`, per-iteration SSA arrays and recorded bools (R4/R5/R6), single update `coldGas = +c[N]`; uniform calibration parameters in ARGS. From L-Galaxies-AD star formation + SN feedback.

**Forward (`src/forward/sf_substeps.hpp`)**
```cpp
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
```
**TBR block**
```
// TBR: tdyn (stmt 1) live; coldCrit (stmt 2) live; reheatFac (stmt 3) live; capFac (stmt 4) live; coldGas snapshotted into c[0] before update (R6); stars snapshotted into s[0] before update (R6); hotGas snapshotted into h[0] before update (R6); c[i], s[i], h[i] stored per iteration (R5); ns0[i], rh0[i], rh1[i], rh2[i], ns1[i], cm[i], re0[i], re1[i], re2[i] stored per iteration (R5); b1[i], b2[i], b3[i], b4[i], b5[i], b6[i] recorded per iteration from .v (R4, R5)
// ARGS: coldGas private; stars private; hotGas private; vmax private; vvir private; rgas private; sfe uniform; sfrColdCrit uniform; epsReheat uniform; vpre uniform; slope uniform; etaEnergy uniform
```
**Adjoint (`src/adjoint/sf_substeps_adj.hpp`)**
```cpp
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
```
**Review:** VERIFIED (2026-09-23) — Independent SSA/TBR matches; R1-R9 clean (in-out snapshot/mirror per canonical form, 6 recorded bools per iteration, shared=[]); V1 6.1e-7 (FD truncation on 1/rgas at the low end of the domain), V2 3.9e-14, V3 ok; all six branches covered by hand points.


## exponential_tail

Leaf function called by `ring_fractions`; single statement. From L-Galaxies-AD `ExponentialTail`.

**Forward (`src/forward/exponential_tail.hpp`)**
```cpp
// AAD-FORWARD-BEGIN exponential_tail
template <class S>
AAD_HD S exponential_tail(S u) {
    return (S(1) + u) / aad::exp(u);
}
// AAD-FORWARD-END exponential_tail
```
**TBR block**
```
// TBR: out (stmt 1) needs u — input, never assigned, live; no locals
// ARGS: u private
```
**Adjoint (`src/adjoint/exponential_tail_adj.hpp`)**
```cpp
template <class T>
AAD_HD void exponential_tail_adj(aad::ad<T>& u, aad::ad<T>& out) {
    // TBR: out (stmt 1) needs u — input, never assigned, live; no locals
    // ARGS: u private
    // ---- forward sweep ----
    out = (T(1) + u) / aad::exp(u);
    // ---- reverse sweep ----
    adj(out) = (T(1) + u) / aad::exp(u);
}
```
**Review:** VERIFIED (2026-09-23) — Single-statement mirror of (1+u)/exp(u), no locals and u private; R1-R9 ok; V1 1.7e-11, V2 5.6e-17, V3 ok; domain [0,20] avoids exp overflow.


## ring_fractions

Fixed-size array output (12 pure output slots, each written once) and composite calls `tail[i] = exponential_tail(u[i].v)` ↔ `exponential_tail_adj(u[i], tail[i])` on per-ring SSA arrays; the duplicated tail terms of the source are computed once. From L-Galaxies-AD cooling deposition.

**Forward (`src/forward/ring_fractions.hpp`)**
```cpp
// AAD-FORWARD-BEGIN ring_fractions
inline constexpr int ring_count = 12;                                       // RingManager::numRings
// alpha * beta^(i+1) / gamma = 0.00002 * 2^i, i = 0..11 (0.00002, 0.00004, ..., 0.04096). A function,
// not a namespace-scope array: device code cannot read a host constexpr array through a loop index.
AAD_HD constexpr double ring_radius(int i) { return 0.00002 * double(1 << i); }

template <class S>
AAD_HD void ring_fractions(S spin0, S spin1, S spin2, S vmax, S fraction, S (&frac)[ring_count]) {
    S rd = S(3) * aad::sqrt(spin0 * spin0 + spin1 * spin1 + spin2 * spin2) / S(2) / vmax / S(3);
    S ringtot = S(1) - exponential_tail<S>(S(ring_radius(ring_count - 1)) / rd);
    frac[0] = ((S(1) - exponential_tail<S>(S(ring_radius(0)) / rd)) / ringtot) * fraction;
    for (int i = 1; i < ring_count; ++i) {
        frac[i] = ((exponential_tail<S>(S(ring_radius(i - 1)) / rd) - exponential_tail<S>(S(ring_radius(i)) / rd)) / ringtot) * fraction;
    }
}
// AAD-FORWARD-END ring_fractions
```
**TBR block**
```
// TBR: rd (stmt 1) live; u[i], tail[i] stored per ring (R5); ringtot (stmt 4) live; frac[i] pure output slots, written once and never read (§4 array parameters), no snapshot
// ARGS: spin0 private; spin1 private; spin2 private; vmax private; fraction private; frac private
```
**Adjoint (`src/adjoint/ring_fractions_adj.hpp`)**
```cpp
template <class T>
AAD_HD void ring_fractions_adj(aad::ad<T>& spin0, aad::ad<T>& spin1, aad::ad<T>& spin2, aad::ad<T>& vmax,
                               aad::ad<T>& fraction, aad::ad<T> (&frac)[ring_count]) {
    // TBR: rd (stmt 1) live; u[i], tail[i] stored per ring (R5); ringtot (stmt 4) live; frac[i] pure output slots, written once and never read (§4 array parameters), no snapshot
    // ARGS: spin0 private; spin1 private; spin2 private; vmax private; fraction private; frac private
    // ---- forward sweep ----
    aad::ad<T> rd = T(3) * aad::sqrt(spin0 * spin0 + spin1 * spin1 + spin2 * spin2) / T(2) / vmax / T(3);
    aad::ad<T> u[ring_count];
    aad::ad<T> tail[ring_count];
    for (int i = 0; i < ring_count; ++i) {
        u[i]    = T(ring_radius(i)) / rd;
        tail[i] = exponential_tail<T>(u[i].v);
    }
    aad::ad<T> ringtot = T(1) - tail[ring_count - 1];
    frac[0] = ((T(1) - tail[0]) / ringtot) * fraction;
    for (int i = 1; i < ring_count; ++i) {
        frac[i] = ((tail[i - 1] - tail[i]) / ringtot) * fraction;
    }
    // ---- reverse sweep ----
    for (int i = ring_count - 1; i >= 1; --i) {
        adj(frac[i]) = ((tail[i - 1] - tail[i]) / ringtot) * fraction;
    }
    adj(frac[0]) = ((T(1) - tail[0]) / ringtot) * fraction;
    adj(ringtot) = T(1) - tail[ring_count - 1];
    for (int i = ring_count - 1; i >= 0; --i) {
        exponential_tail_adj(u[i], tail[i]);
        adj(u[i]) = T(ring_radius(i)) / rd;
    }
    adj(rd) = T(3) * aad::sqrt(spin0 * spin0 + spin1 * spin1 + spin2 * spin2) / T(2) / vmax / T(3);
}
```
**Review:** VERIFIED (2026-09-23) — Array-output composite over exponential_tail, re-derived after ring_radius became an AAD_HD constexpr function; one tail local per ring collects both uses, all arguments private, frac pure output; R1-R9 ok; V1 2.9e-11, V2 1.1e-16, V3 ok; V4 on device: 1e-14 both FMA configurations.
