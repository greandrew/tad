## roe_flux_adj
Files:
- written: `/tmp/aad-study/B-roe_flux-full-r1/src/adjoint/roe_flux_adj.hpp`
- written: `/tmp/aad-study/B-roe_flux-full-r1/tests/adjoint/test_roe_flux.cpp`
- changed: `/tmp/aad-study/B-roe_flux-full-r1/adjoints.toml` (the roe_flux entry now has `status = "review"`, `shared = ["qL", "qR"]` and the hash from `--update`)

SSA: the R7 constants `constexpr double roe_gamma = 1.4; roe_eps = 0.2;` are not mirrored.
1 `rL = +aad::shared(qL[0])` · 2 `uL = +aad::shared(qL[1])` · 3 `pL = +aad::shared(qL[2])` · 4 `rR = +aad::shared(qR[0])` · 5 `uR = +aad::shared(qR[1])` · 6 `pR = +aad::shared(qR[2])` · 7 `EL = pL/T(roe_gamma-1.0) + T(0.5)*rL*uL*uL` · 8 `ER = …` (the same for R) · 9 `HL = (EL+pL)/rL` · 10 `HR = (ER+pR)/rR` · 11 `wL = sqrt(rL)` · 12 `wR = sqrt(rR)` · 13 `ut = (wL*uL+wR*uR)/(wL+wR)` · 14 `Ht = (wL*HL+wR*HR)/(wL+wR)` · 15 `ct = sqrt(T(roe_gamma-1.0)*(Ht - T(0.5)*ut*ut))` · 16 `rt = wL*wR` · 17 `l1 = ut-ct` · 18 `l2 = +ut` · 19 `l3 = ut+ct` · 20 `dr = rR-rL` · 21 `du = uR-uL` · 22 `dp = pR-pL` · 23 `a1 = (dp - rt*ct*du)/(T(2)*ct*ct)` · 24 `a2 = dr - dp/(ct*ct)` · 25 `a3 = (dp + rt*ct*du)/(T(2)*ct*ct)` · 26 `delta = T(roe_eps)*ct` · 27 `const bool b1 = (aad::abs(l1.v) >= delta.v)` · 28 `s1 = b1 ? abs(l1) : (l1*l1+delta*delta)/(T(2)*delta)` (branch blocks) · 29 `s2 = abs(l2)` · 30 `const bool b2 = (aad::abs(l3.v) >= delta.v)` · 31 `s3` (same shape as 28, on b2) · 32 `w1 = s1*a1` · 33 `w2 = s2*a2` · 34 `w3 = s3*a3` · 35–37 `F[0]`, `F[1]`, `F[2]` (the forward text with `S(…)` replaced by `T(…)`).
The reverse sweep is statements 37 to 1 with `adj(…)`, and the branch blocks reuse `b2` and `b1`.

TBR:
- Straight-line SSA, so every local from statements 1–34 is still live when the reverse sweep reads it.
- `b1` and `b2` are recorded once from `.v` (R4).
- The library `abs` in s1, s2 and s3 needs no recorded bool (§7).
- Nothing needs a snapshot: `qL` and `qR` are only ever read, and the `F[i]` slots are pure outputs, written once and never read.
- The TBR line lists one item per local, with no grouping and no outputs.

Args: qL: shared-scattered, qR: shared-scattered, F: private

Depends on: none

Tests: V1 max rel err 2.71468e-10 (15 points, 3 outputs) | V2 max abs err 8.88178e-16 | V3 ok (3/3 test cases, 709/709 assertions)

Status: review. `check_stale.py` reports "registry OK" with no STALE (transitive) dependents; the only other entries are five PENDING Tier B functions.

Judgement calls:
1. **qL and qR are classified shared-scattered.** Nothing in the repo describes a kernel layout for `roe_flux`. I followed DESIGN §8, which gives "neighbour cells" as its example of shared-scattered: with one interface per thread, a cell is qR of one interface and qL of the next. If the caller instead passes thread-private reconstructed states, both could be private and `shared` in the registry would become `[]`. The reviewer or main agent should confirm.
2. **The input copies are kept as their own SSA statements (1–6).** Writing `rL = +aad::shared(qL[0])` follows the forward's `const S rL = qL[0];` one-for-one, rather than substituting `qL[0]` everywhere. It is the value-copy rule (R8) combined with the shared-leaf rule (R9).
3. **`roe_gamma` and `roe_eps` are redeclared in the adjoint.** They are function-local `constexpr double` in the forward, so the adjoint's forward sweep declares them the same way and they have no reverse counterpart. The TBR line lists them as R7 constants.
4. **Test domain and points.** The domain is ρ, p ∈ [0.5, 2] and u ∈ [0.05, 0.4].
   - **Random points:** analytically, every one is at least 0.05 from each kink (Harten λ1 and λ3, and the contact at ũ = 0), far more than 10h.
   - **Hand points:** some lie outside the domain (u up to ±1.3), which ba_reproj also does. They sit on the entropy-fix arm for both waves with λ on either side of 0 (margin ≥ 0.18 to the switch), and on the contact at ũ = ±1e-3 (over 400h away). One V2/V3 point sits exactly on ũ = 0.
   - **Margins were computed by hand.** I could not run a checker: writing outside the repo and running a scratch binary or script both needed approval I did not have. I deleted the scratch files from `build/`. V1 passing at 2.7e-10 is consistent with no point straddling a kink, but it does not prove the entropy-fix arm was taken at those points.

Nothing was committed.