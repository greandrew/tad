## roe_flux_adj
Files: written: `/tmp/aad-study/B-roe_flux-full-r3/src/adjoint/roe_flux_adj.hpp`, `/tmp/aad-study/B-roe_flux-full-r3/tests/adjoint/test_roe_flux.cpp`. Changed: `/tmp/aad-study/B-roe_flux-full-r3/adjoints.toml` (the `roe_flux` entry went from `pending` to `review`; the hash was set by `--update`).

SSA: 0 `constexpr double roe_gamma = 1.4, roe_eps = 0.2` (R7) · 1 `rL = +qL[0]` · 2 `uL = +qL[1]` · 3 `pL = +qL[2]` · 4 `rR = +qR[0]` · 5 `uR = +qR[1]` · 6 `pR = +qR[2]` · 7 `EL` · 8 `ER` · 9 `HL` · 10 `HR` · 11 `wL = sqrt(rL)` · 12 `wR = sqrt(rR)` · 13 `ut` · 14 `Ht` · 15 `ct` · 16 `rt` · 17 `l1 = ut - ct` · 18 `l2 = +ut` · 19 `l3 = ut + ct` · 20 `dr` · 21 `du` · 22 `dp` · 23 `a1` · 24 `a2` · 25 `a3` · 26 `delta` · 27 `b1 = (abs(l1.v) >= delta.v)` · 28 `s1`: if b1 `abs(l1)`, else `(l1*l1 + delta*delta)/(T(2)*delta)` · 29 `s2 = abs(l2)` · 30 `b2 = (abs(l3.v) >= delta.v)` · 31 `s3`: branch on b2, same shape as 28 · 32–34 `w1..w3` · 35–37 `F[0..2]`. The reverse sweep is statements 37 to 1 in reverse order with `adj()` on the left-hand side, and the b2 and b1 arms are mirrored as blocks.

TBR: every local is assigned once and never overwritten, so each is live at its reverse position. b1 and b2 are recorded once from `.v` (R4). s2 uses the library `abs`, so no recorded bool is needed (§7). `F[0..2]` are pure output slots, written once and never read. No external state is written and no snapshot is needed. No loops.

Args: qL: private, qR: private, F: private

Depends on: none

Tests: V1 max rel err 1.37127e-09 (14 points, 3 outputs) | V2 max abs err 2.66454e-15 | V3 ok. `ctest -R adjoint_` passes 24/24, and `check_stale.py` reports `registry OK`, with no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **Private vs shared for `qL`/`qR`.** In a finite-volume kernel with one thread per interface, the cell state is qL of one interface and qR of the next, so in principle it is shared-scattered. I classed both as private because the adjoint takes `ad<T> (&)[3]`, which cannot be formed from SoA storage. The kernel wrapper therefore has to pack a thread-local copy and scatter it back, as the test does. If a kernel passes references into a shared cell array instead, `qL`/`qR` must become shared-scattered and be wrapped in `aad::shared`.
2. **Constants inside the forward sweep.** `constexpr double roe_gamma` and `roe_eps` are declared inside the forward sweep and named in the TBR line. This follows the verified `burgers_steps_adj` precedent.
3. **Hand-computed test margins.** I was denied permission to run Python and to write a scratch script, so the predicate margins in the test comments were computed by hand, not by script:
   - Random domain (ρ, p ∈ [0.8, 1.2], u ∈ [0.2, 0.5]): every predicate is at least 0.15 from its threshold.
   - Point A: λ1 = −0.011 against δ = 0.237, which puts it in the entropy-fix arm.
   - Point B mirrors A, putting λ3 in the fix arm and ũ below 0.

   The code does not check which arm each hand point takes.
4. **The near-kink point is inert.** The V2/V3 point with |λ1| ≈ δ has du = dp = 0, so a1 = 0 and the s1 switch has no effect there. It only checks that the adjoint is consistent at the switch.