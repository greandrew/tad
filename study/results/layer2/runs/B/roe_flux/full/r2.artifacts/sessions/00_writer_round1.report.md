## roe_flux_adj
Files: written `/tmp/aad-study/B-roe_flux-full-r2/src/adjoint/roe_flux_adj.hpp` and `/tmp/aad-study/B-roe_flux-full-r2/tests/adjoint/test_roe_flux.cpp`; changed `/tmp/aad-study/B-roe_flux-full-r2/adjoints.toml` (roe_flux entry: `status = "review"`, hash recorded with `--update`)
SSA: 1 `rL = +qL[0]` · 2 `uL = +qL[1]` · 3 `pL = +qL[2]` · 4 `rR = +qR[0]` · 5 `uR = +qR[1]` · 6 `pR = +qR[2]` · 7 `EL = pL/T(γ−1) + T(0.5)·rL·uL·uL` · 8 `ER` (same for R) · 9 `HL = (EL+pL)/rL` · 10 `HR` · 11 `wL = sqrt(rL)` · 12 `wR = sqrt(rR)` · 13 `ut = (wL·uL + wR·uR)/(wL+wR)` · 14 `Ht = (wL·HL + wR·HR)/(wL+wR)` · 15 `ct = sqrt(T(γ−1)·(Ht − T(0.5)·ut·ut))` · 16 `rt = wL·wR` · 17 `l1 = ut − ct` · 18 `l2 = +ut` · 19 `l3 = ut + ct` · 20 `dr` · 21 `du` · 22 `dp` · 23 `a1` · 24 `a2` · 25 `a3` · 26 `delta = T(roe_eps)·ct` · 27 `b1 = (abs(l1.v) >= delta.v)` · 28 `s1 = b1 ? abs(l1) : (l1·l1 + delta·delta)/(T(2)·delta)` · 29 `s2 = abs(l2)` · 30 `b3 = (abs(l3.v) >= delta.v)` · 31 `s3` (mirror of 28 with l3) · 32 `w1 = s1·a1` · 33 `w2 = s2·a2` · 34 `w3 = s3·a3` · 35 `F[0]` · 36 `F[1]` · 37 `F[2]`
TBR: every local is assigned once, so all are live at their reverse position with no storage. `b1` and `b3` are recorded once from `.v` (R4). `roe_gamma` and `roe_eps` are constexpr scalars (R7). `F[k]` are pure output slots, written once and never read, so no snapshot is needed. There is no external state and there are no loops.
Args: qL: private, qR: private, F: private (array output slots)
Depends on: none
Tests: V1 max rel err 1.19019e-10 (21 points, 3 outputs) | V2 max abs err 8.88178e-16 | V3 ok. doctest reports 3/3 test cases and 890/890 assertions passed.
Status: review
Judgement calls:
- **SSA locals for the component copies.** The forward's `const S rL = qL[0]` and the other five component copies are kept as SSA locals written `+qL[k]` (R8). Their mirrors `adj(rL) = +qL[0]` etc. push the adjoints into the array inputs.
- **One-line expression.** `F[1]`'s expression is on one line in both sweeps; the forward splits it over two lines. The expression text is identical.
- **Test points worked out by hand.** I couldn't run python or write scratch files outside the repo (permission denied), so the branch margins weren't checked numerically. I derived them analytically instead; the reasoning is in the test's header comment:
  - For the random domain (ρ∈[0.5,1.5], u∈[0.3,0.6], p∈[0.8,1.5]) the claim is that every predicate stays at least 0.09 from its threshold. That relies on the Roe ct being at least min(cL, cR).
  - The hand points use qL=(1,u,1), qR=(1.1,u,1.1). With these, ut = u and ct = √1.4 exactly, so the thresholds are at u = ±0.946573 and u = ±1.419859, and the contact kink is at u = 0.
  - The V1 points sit about 6e-3 to 1e-2 from each threshold on both sides, and at u = ±1e-3 around the contact. The V2/V3 points sit on the thresholds.
  - V1 passing on both sides of each threshold supports that the arms are what the analysis says they are.
- **Registry check.** `python3 tools/check_stale.py` reports `registry OK` (exit 0), with no STALE (transitive) dependents. Nothing was committed.