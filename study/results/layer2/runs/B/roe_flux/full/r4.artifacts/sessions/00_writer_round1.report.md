## roe_flux_adj

The adjoint is written and passes V1, V2 and V3. It is registered at `status = "review"` with the forward hash recorded, and `check_stale.py` reports `registry OK` with no stale dependents. Nothing was committed.

Files: written `/tmp/aad-study/B-roe_flux-full-r4/src/adjoint/roe_flux_adj.hpp` and `/tmp/aad-study/B-roe_flux-full-r4/tests/adjoint/test_roe_flux.cpp`; changed `/tmp/aad-study/B-roe_flux-full-r4/adjoints.toml` (`roe_flux` entry: `pending` → `review`; `--update` stored hash `a036d713d235…`).

SSA: R7 constants `roe_gamma = 1.4` and `roe_eps = 0.2` stay `constexpr double` and are used as `T(roe_gamma - 1.0)` and `T(roe_eps)`.
1 `rL = +qL[0]`
2 `uL = +qL[1]`
3 `pL = +qL[2]`
4 `rR = +qR[0]`
5 `uR = +qR[1]`
6 `pR = +qR[2]`
7 `EL`
8 `ER`
9 `HL`
10 `HR`
11 `wL = sqrt(rL)`
12 `wR = sqrt(rR)`
13 `ut`
14 `Ht`
15 `ct`
16 `rt`
17 `l1 = ut - ct`
18 `l2 = +ut`
19 `l3 = ut + ct`
20 `dr`
21 `du`
22 `dp`
23 `a1`
24 `a2`
25 `a3`
26 `delta = T(roe_eps) * ct`
27 `b1 = (abs(l1.v) >= delta.v)`
28 `s1` = `b1 ? abs(l1) : (l1*l1 + delta*delta)/(T(2)*delta)`
29 `s2 = abs(l2)`
30 `b3 = (abs(l3.v) >= delta.v)`
31 `s3`, same form as 28 on `b3`
32 `w1`
33 `w2`
34 `w3`
35 `F[0]`
36 `F[1]`
37 `F[2]`
The reverse sweep is this list in reverse order with `adj()` on the left-hand side. Both branches reuse the recorded `b1`/`b3`, with the arms mirrored as blocks.

TBR: every local (statements 1–34) is assigned once and never overwritten, so all are live at their reverse position. `b1` and `b3` are recorded once from `.v` (R4). `F[0..2]` are pure output slots, written once and never read, so no snapshot is needed. There are no loops, no in-place external state, and no R6 snapshots.

Args: qL: private, qR: private, F: private

Depends on: none (no composite calls; `shared = []`)

Tests: V1 max rel err 2.57754e-10 (14 points, 3 outputs) | V2 max abs err 1.77636e-15 | V3 ok (3/3 test cases, 720/720 assertions)

Status: review

Judgement calls:
1. **Argument class.** I classified qL and qR as private rather than shared-scattered. The function receives its own 3-element state arrays and has no index parameters, which is how `stencil_inplace`'s neighbour arrays were classified. If a kernel passes references straight into a shared cell grid, two interface threads would accumulate into one cell, and qL/qR would need to become shared-scattered.
2. **Local value copies kept.** The forward's copies (`const S rL = qL[0]` and so on) are kept as SSA statements `+qL[k]` with their mirrors, rather than replaced by direct `qL[k]` reads, so the adjoint mirrors the forward text exactly.
3. **Margins checked by hand.** I could not check the 10h predicate margins numerically: a scratch C++ file outside the repo and an inline Python script were both refused for lack of permission. I derived the margins analytically instead.
   - Random domain ρ, p ∈ [0.5, 2] and u ∈ [0.05, 0.3]. Here ũ ≥ 0.05, and |λ1| − δ ≥ 0.17 (from c̃ ≥ 0.59).
   - At the transonic hand points I worked the values out by hand: λ1 = 0.020 against δ = 0.231, a margin of 0.21.
   - Negative ũ, both fix arms and supersonic flow are covered by the hand-chosen V1 points.
   - Points sitting on the kinks (ũ = 0 exactly, |λ1| ≈ δ, |λ3| ≈ δ, sonic λ1 ≈ 0) are in V2/V3 only.