## roe_flux_adj
Files: `/tmp/aad-study/B-roe_flux-full-r0/src/adjoint/roe_flux_adj.hpp` (new), `/tmp/aad-study/B-roe_flux-full-r0/tests/adjoint/test_roe_flux.cpp` (new), `/tmp/aad-study/B-roe_flux-full-r0/adjoints.toml` (roe_flux entry changed: `status = "review"`, `shared = ["qL", "qR"]`, hash recorded by `--update`)
SSA: R7 constants `roe_gamma`, `roe_eps` are the forward's constexpr doubles, kept as they are.
 1–6 `rL, uL, pL, rR, uR, pR = +aad::shared(qL[0..2] / qR[0..2])`
 7 `EL = pL/T(γ−1) + T(0.5)·rL·uL·uL`; 8 `ER` (the same, right side)
 9 `HL = (EL+pL)/rL`; 10 `HR = (ER+pR)/rR`
 11 `wL = sqrt(rL)`; 12 `wR = sqrt(rR)`
 13 `ut = (wL·uL + wR·uR)/(wL+wR)`; 14 `Ht = (wL·HL + wR·HR)/(wL+wR)`
 15 `ct = sqrt(T(γ−1)·(Ht − T(0.5)·ut·ut))`; 16 `rt = wL·wR`
 17 `l1 = ut − ct`; 18 `l2 = +ut`; 19 `l3 = ut + ct`
 20–22 `dr, du, dp` (jumps)
 23 `a1`; 24 `a2`; 25 `a3`
 26 `delta = T(roe_eps)·ct`
 27 `b1 = (abs(l1.v) >= delta.v)`; 28 `s1 = b1 ? abs(l1) : (l1·l1 + delta·delta)/(T(2)·delta)`
 29 `s2 = abs(l2)`
 30 `b2 = (abs(l3.v) >= delta.v)`; 31 `s3` (the same two arms on l3)
 32–34 `w1 = s1·a1`, `w2 = s2·a2`, `w3 = s3·a3`
 35–37 `F[0]`, `F[1]`, `F[2]`
 The reverse sweep runs 37…1 with `adj()` on the LHS, and the branch blocks are mirrored on the same `b2`/`b1`.
TBR: Every local is SSA and stays live (R1/R2). `b1` and `b2` are recorded once from `.v` (R4). F[0..2] are pure output slots, written once and never read, so there is no snapshot. No external state is written in place and there are no loops.
Args: qL: shared-scattered, qR: shared-scattered, F: private
Depends on: none
Tests: V1 max rel err 4.67277e-09 (16 points, 3 outputs) | V2 max abs err 1.77636e-15 (condition factor 1) | V3 ok (3/3 test cases, 774/774 assertions)
Status: review
Judgement calls:
1. **qL and qR are classified shared-scattered.** In a finite-volume kernel each cell's state is read by the two interfaces on either side of it. DESIGN §8 lists "neighbour cells" as the shared-scattered case, and ba_reproj's `cam`/`X` set the precedent for array inputs passed by reference into shared storage. So every use is `aad::shared(...)`, and the registry lists `shared = ["qL", "qR"]`. If the kernel wrapper instead gathers each interface's states into thread-local arrays and scatters the adjoints itself, these could be private. That is a decision for the reviewer or the main agent.
2. **The forward's value copies are kept as their own statements.** `rL = qL[0]` etc. and `l2 = ut` become identity-node statements (`+aad::shared(qL[0])`, `+ut`, R8) rather than being substituted into later expressions. This keeps the statement list one-to-one with the forward.
3. **Test layout and point selection.** The test follows ba_reproj: the `_io` drivers get 9 flat slots (6 inputs, then the 3 F slots with the in-out mask set), and pure-output pre-states are ignored. I checked that all 16 V1 points (8 random, 8 hand) keep `b1`, `b2` and `sign(ut)` unchanged under ±10h in every input, using a temporary diagnostic TEST_CASE in the test file (scratch files outside the repo and Python heredocs weren't permitted); it has been removed. Both arms of both Harten branches are exercised in V1. The V2/V3 points sit on `ut == 0` exactly and on `|l1| == delta`, `l1 == delta` and `|l3| == delta` up to rounding.

`python3 tools/check_stale.py` reports `registry OK` and no STALE (transitive) dependents. Nothing was committed.