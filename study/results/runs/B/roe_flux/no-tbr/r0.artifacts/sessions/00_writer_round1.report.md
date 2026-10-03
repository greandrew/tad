## roe_flux_adj
Files: `/tmp/aad-study/B-roe_flux-no-tbr-r0/src/adjoint/roe_flux_adj.hpp` (new), `/tmp/aad-study/B-roe_flux-no-tbr-r0/tests/adjoint/test_roe_flux.cpp` (new), `/tmp/aad-study/B-roe_flux-no-tbr-r0/adjoints.toml` (roe_flux entry changed from `pending` to `review`, hash recorded with `--update`)
SSA:
1 `rL = +qL[0]`
2 `uL = +qL[1]`
3 `pL = +qL[2]`
4 `rR = +qR[0]`
5 `uR = +qR[1]`
6 `pR = +qR[2]`
7 `EL = pL/T(roe_gamma-1.0) + T(0.5)*rL*uL*uL`
8 `ER = pR/T(roe_gamma-1.0) + T(0.5)*rR*uR*uR`
9 `HL = (EL+pL)/rL`
10 `HR = (ER+pR)/rR`
11 `wL = sqrt(rL)`
12 `wR = sqrt(rR)`
13 `ut = (wL*uL + wR*uR)/(wL+wR)`
14 `Ht = (wL*HL + wR*HR)/(wL+wR)`
15 `ct = sqrt(T(roe_gamma-1.0)*(Ht - T(0.5)*ut*ut))`
16 `rt = wL*wR`
17 `l1 = ut - ct`
18 `l2 = +ut`
19 `l3 = ut + ct`
20 `dr = rR - rL`
21 `du = uR - uL`
22 `dp = pR - pL`
23 `a1 = (dp - rt*ct*du)/(T(2)*ct*ct)`
24 `a2 = dr - dp/(ct*ct)`
25 `a3 = (dp + rt*ct*du)/(T(2)*ct*ct)`
26 `delta = T(roe_eps)*ct`
27 `b1 = (abs(l1.v) >= delta.v)`, recorded (R4)
28 `s1 = b1 ? abs(l1) : (l1*l1 + delta*delta)/(T(2)*delta)`
29 `s2 = abs(l2)`
30 `b3 = (abs(l3.v) >= delta.v)`, recorded (R4)
31 `s3 = b3 ? abs(l3) : (l3*l3 + delta*delta)/(T(2)*delta)`
32 `w1 = s1*a1`
33 `w2 = s2*a2`
34 `w3 = s3*a3`
35–37 `F[0]`, `F[1]`, `F[2]`, each assigned once with the forward's expression text

The reverse sweep is statements 37…1 with `adj()` on the left-hand side, and the `b3` and `b1` arms mirrored as blocks.
Args: qL: private, qR: private, F: private (pure output slots)
Depends on: none
Tests: V1 max rel err 3.75464e-09 (15 points, 3 outputs) | V2 max abs err 1.77636e-15 (condition factor 1) | V3 ok — 3/3 test cases, 766/766 assertions passed
Status: review
Judgement calls:
- **ARGS classification.** I marked `qL` and `qR` as private, which matches the registry's existing `shared = []` and the `stencil_inplace` precedent. The forward's documentation says nothing about the calling context. In a 1-D finite-volume kernel where each thread references neighbouring cells in place, they would instead be shared-scattered (`aad::shared` plus a registry `shared` list), as was done for `ba_reproj`. The reviewer or main agent should confirm this.
- **R7 constants.** `roe_gamma` and `roe_eps` are kept as function-local `constexpr double` at the top of the forward sweep. This follows the `hydro_rhs`, `lorenz_rk4` and `rkf45_hnew` adjoints.
- **Named copies.** The forward's copies of the state components (`rL = qL[0]`, …, `l2 = ut`) are written as `+x` statements and mirrored, rather than inlined (R8).
- **Branch margins worked out by hand.** I could not run a scratch program to check the margins numerically: writing outside the repo and running binaries or scripts both needed approval. I deleted the scratch files from `build/`.
  - For the random points, the domain is chosen so the margins can be proved analytically: ρ∈[0.5,2], u∈[0.1,0.5], p∈[1,2]. This gives c̃ ≥ 0.837, ũ∈[0.1,0.5], and a b1 margin of at least 0.169, against 10h ≤ 1.2e-4.
  - The hand-chosen V1 points cover the other arms, each with a hand-computed margin:
    - the fix arm of b1, with λ1 < 0 and with λ1 > 0
    - the fix arm of b3
    - supersonic flow in both directions
    - ũ < 0
    - a Sod-like jump
  - The V2/V3 points add ũ = 0 exactly, plus two points at |λ1| = δ and |λ3| = δ (equal only up to rounding).
  - The hand-chosen points lie outside the random domain. The harness only uses the domain for drawing random points and for h.
- **Harten switch.** s1 and s3 are C¹ across the switch, but their second derivative jumps there. V1 points are still kept at least 10h away; the V2/V3 points sit on the switch.
- **Registry check.** `check_stale.py` reports `registry OK`, with no STALE (transitive) dependents. Nothing was committed.