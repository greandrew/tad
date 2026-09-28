## roe_flux_adj
Files: written `/tmp/aad-study/B-roe_flux-full-r4/src/adjoint/roe_flux_adj.hpp` and `/tmp/aad-study/B-roe_flux-full-r4/tests/adjoint/test_roe_flux.cpp`; changed the `roe_flux` entry in `/tmp/aad-study/B-roe_flux-full-r4/adjoints.toml` (`status = "review"`, hash `a036d713…` from `--update`).
SSA: 1 `roe_gamma` (constexpr) · 2 `roe_eps` (constexpr) · 3 `rL = +qL[0]` · 4 `uL = +qL[1]` · 5 `pL = +qL[2]` · 6 `rR = +qR[0]` · 7 `uR = +qR[1]` · 8 `pR = +qR[2]` · 9 EL · 10 ER · 11 HL · 12 HR · 13 `wL = sqrt(rL)` · 14 `wR = sqrt(rR)` · 15 ut · 16 Ht · 17 ct · 18 `rt = wL*wR` · 19 `l1 = ut - ct` · 20 `l2 = +ut` · 21 `l3 = ut + ct` · 22 dr · 23 du · 24 dp · 25 a1 · 26 a2 · 27 a3 · 28 `delta = T(roe_eps)*ct` · 29 `b1 = (abs(l1.v) >= delta.v)` · 30 s1 = b1 ? `abs(l1)` : `(l1*l1 + delta*delta)/(T(2)*delta)` · 31 `s2 = abs(l2)` · 32 `b3 = (abs(l3.v) >= delta.v)` · 33 s3 (same shape as 30, on b3) · 34 `w1 = s1*a1` · 35 `w2 = s2*a2` · 36 `w3 = s3*a3` · 37 F[0] · 38 F[1] · 39 F[2]. The reverse sweep is 39 down to 3, with `adj()` on each left-hand side. It uses the same recorded b3 and b1 blocks, and constants have no mirror.
TBR: every local is assigned once and never overwritten, so all are live at their reverse positions. b1 and b3 are recorded once from `.v` (R4). There are no loops and no external state is updated in place, so nothing is snapshotted. F[0..2] are pure output slots written once. `roe_gamma` and `roe_eps` are listed as R7 constants.
Args: qL: private, qR: private, F: private
Depends on: none
Tests: V1 max rel err 2.52752e-10 (15 points, 3 outputs) | V2 max abs err 8.88178e-16 (condition factor 1) | V3 ok (747/747 assertions)
Status: review
Judgement calls:
1. **qL and qR are classed private, not shared-scattered.** In a finite-volume kernel a cell state feeds two interfaces. But the function only takes per-interface `ad<T>(&)[3]` arrays, and with SoA layout (§8) the wrapper has to gather the three components into thread-local arrays anyway. So scattering back into cells is the wrapper's job, and the registry has `shared = []`. If the intended kernel passes shared cell storage directly, this should change to shared-scattered.
2. **Constants in the TBR line.** I listed `roe_gamma` and `roe_eps` as "(stmt k) R7 constant", following `hydro_rhs`, whose review had no format findings. The `burgers_steps` review, however, counted a listed constant as a format finding, so the two precedents disagree.
3. **Aliases kept as statements.** The forward's `const S rL = qL[0];` and similar lines, and `l2 = ut`, are kept as `+x` value-copy statements (R8) rather than being folded into their uses. This keeps the mirror mechanical.
4. **Test design.**
   - The random domain (ρ, p in [0.5, 2], u in [0.05, 0.3]) keeps every random point outside both entropy fixes and on the ut > 0 side of |λ2|, by at least 0.05 ≫ 10h. That bound comes from ct ≥ 0.59, which follows from Jensen on the Roe-averaged H.
   - The seven extra V1 points cover:
     - the λ1 fix with λ1 < 0, and with λ1 > 0
     - the λ3 fix
     - supersonic flow in both directions
     - negative subsonic flow
     - a strong jump
   - I checked each point's margin by hand, because the sandbox blocked a scratch script. All margins are ≥ 0.09.
   - V2/V3 add two points with ut exactly 0 (on the |λ2| kink) and one next to the λ1 fix threshold.

`python3 tools/check_stale.py` prints "registry OK": nothing is stale, including transitively. Nothing was committed.