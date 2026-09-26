## roe_flux_adj
Files:
- written: /tmp/aad-study/B-roe_flux-full-r4/src/adjoint/roe_flux_adj.hpp
- written: /tmp/aad-study/B-roe_flux-full-r4/tests/adjoint/test_roe_flux.cpp
- changed: /tmp/aad-study/B-roe_flux-full-r4/adjoints.toml (roe_flux entry: `shared = ["qL", "qR"]`, `status = "review"`, hash set with `check_stale.py --update roe_flux`)

SSA:
1 `roe_gamma = 1.4` (R7 constexpr double) · 2 `roe_eps = 0.2` (R7) · 3 `rL = +shared(qL[0])` · 4 `uL = +shared(qL[1])` · 5 `pL = +shared(qL[2])` · 6 `rR = +shared(qR[0])` · 7 `uR = +shared(qR[1])` · 8 `pR = +shared(qR[2])` · 9 `EL = pL/T(γ−1) + T(0.5)·rL·uL·uL` · 10 `ER` (same form) · 11 `HL = (EL+pL)/rL` · 12 `HR` · 13 `wL = sqrt(rL)` · 14 `wR = sqrt(rR)` · 15 `ut` · 16 `Ht` · 17 `ct = sqrt(T(γ−1)·(Ht − T(0.5)·ut·ut))` · 18 `rt = wL·wR` · 19 `l1 = ut − ct` · 20 `l2 = +ut` · 21 `l3 = ut + ct` · 22 `dr` · 23 `du` · 24 `dp` · 25 `a1` · 26 `a2` · 27 `a3` · 28 `delta = T(roe_eps)·ct` · 29 `b1 = (abs(l1.v) >= delta.v)` · 30 `s1`: if b1 `abs(l1)`, else `(l1·l1 + delta·delta)/(T(2)·delta)` · 31 `s2 = abs(l2)` · 32 `b2 = (abs(l3.v) >= delta.v)` · 33 `s3` (same form as 30, on b2) · 34 `w1 = s1·a1` · 35 `w2 = s2·a2` · 36 `w3 = s3·a3` · 37 `F[0]` · 38 `F[1]` · 39 `F[2]`.

Reverse sweep: statements 39 down to 3, each with `adj(...)` on the left. The branch blocks use the recorded `b2` and `b1`. Statements 1, 2, 29 and 32 are not differentiated, so they have no reverse statement.

TBR: Every local (statements 3–36) is single-assignment and still live at its reverse position, so nothing is stored or snapshotted. `b1` and `b2` are recorded once from `.v` (R4). `s1` and `s3` are assigned once on either arm. `F[0..2]` are pure output slots, written once and never read, so they need no snapshot and are left off the TBR line. Inputs are never assigned.

Args: qL: shared-scattered, qR: shared-scattered, F: private

Depends on: none

Tests: V1 max rel err 1.22227e-10 (23 points, 3 outputs) | V2 max abs err 1.33227e-15 | V3 ok (doctest: 3/3 test cases, 1115/1115 assertions passed)

Status: review

Judgement calls:
1. **qL and qR classed shared-scattered, not private.** In a finite-volume kernel with one thread per interface, each cell state is `qR` of interface i−½ and `qL` of interface i+½. That is the "neighbour cells" case in DESIGN §8, so a cell is not one thread's own element. Because the component copies come first, each input component is used only once per sweep, as `+aad::shared(qL[k])`. That keeps the atomic cost at six per call.
2. **Component copies kept, not substituted away.** The forward's `const S rL = qL[0];` and `const S l2 = ut;` become value copies (`+x`, R8) rather than being replaced by `qL[0]` and `ut` in later expressions. This keeps the mirror textually 1:1 with the forward.
3. **Constants kept as in the forward.** `roe_gamma` and `roe_eps` stay as `constexpr double` locals inside the forward sweep, and literals are written `T(roe_gamma - 1.0)`, `T(roe_eps)`. They count as statements 1–2 on the TBR line.
4. **Predicates evaluated on plain values.** They are written `aad::abs(l1.v) >= delta.v` (the scalar `aad::abs` on `.v`) because `ad<T>` has no comparison operators.
5. **Test point margins not checked by program.** I was not permitted to run scratch programs (g++ in /tmp and `python3 -c` were both denied). So the margins for the hand-chosen points were worked out by hand in closed form, and the random-domain guarantee comes from `c̃² ≥ min(c_L², c_R²)`. The derivation is recorded in the test header comment. All V1 points are at least about 0.0057 from a kink, against 10h ≈ 6e-5. The exact-kink points (ut = 0, and a point numerically on the l1 switch) are in the V2/V3 list only.

`check_stale.py` reports `registry OK` and no `STALE (transitive)` dependents. Nothing was committed.