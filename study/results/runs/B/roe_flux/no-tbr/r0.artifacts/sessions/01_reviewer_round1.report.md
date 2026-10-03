## Review: roe_flux_adj — APPROVE

**Independent SSA agrees:** yes, no differences. I built the list from the forward alone before opening the adjoint:
- Inputs: `rL,uL,pL,rR,uR,pR` are value copies `+qL[i]`/`+qR[i]`.
- Intermediates, in order: `EL, ER, HL, HR`, then `wL, wR` (sqrt), `ut, Ht`, `ct` (sqrt), `rt`, then `l1`, `l2 = +ut`, `l3`, then `dr, du, dp`, `a1..a3`, `delta`.
- Branches: `b1`/`b3` are recorded from `.v`; `s1` and `s3` are each assigned once per arm, and `s2 = abs(l2)`.
- Then `w1..w3` and `F[0..2]`, each written once.
- Arguments: `qL` and `qR` are private inputs; `F` is three private array-output slots; nothing is shared. The registry has `shared = []` and the ARGS line matches.
- Math functions: `sqrt` (domain needs ρ > 0 and H̃ − ½ũ² > 0, which holds for ρ, p > 0) and `abs` (kink at `ut = 0` for s2). The Harten switches at |λ₁,₃| = δ are C¹ only, so they also need test points.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** inputs are never assigned. Each `F[i]` is written once. `s1` and `s3` are declared before their branch and assigned once on each arm.
- **R3:** I compared the reverse sweep (lines 66–110) against the forward sweep (lines 16–64) one statement at a time. The order is exactly reversed, the expression text is identical, and branches use the same `b1`/`b3` with mirrored arms.
- **R4:** `b1 = (aad::abs(l1.v) >= delta.v)` gives the same value as the forward predicate, and it is not re-evaluated in the reverse sweep.
- **R7:** literals are written `T(0.5)` and `T(2)`. `roe_gamma` and `roe_eps` are function-local `constexpr` scalars, the same as in the forward, which §9 allows.
- **R8:** the grep found no bare `ad<T>` on any right-hand side.
- **R9:** the grep found no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens.
- **Body and signature:**
  - The body is exactly the ARGS line plus the two sweep markers.
  - The signature maps the forward correctly: `(ad<T>(&qL)[3], ad<T>(&qR)[3], ad<T>(&F)[3])`.
  - The ARGS line is one line in the required format: `qL private; qR private; F private`.

**Tests (run by me):**
- `adjoint_roe_flux`: V1 max rel err 3.75e-09 over 15 points and 3 outputs; V2 max abs err 1.78e-15 (condition factor 1); V3 ok. 766 of 766 assertions passed.
- `check_stale.py`: registry OK.
- The test includes `verify.hpp` and sets no tolerance of its own. `verify.hpp` was last modified on 2026-09-27, before this derivation. The repo is not under git, so I could only check the timestamp, not diff the file.
- The input domain keeps ρ and p positive.
- The V1 hand-picked points cover:
  - b1 false with l1 < 0 and with l1 > 0 (I recomputed point 1: l1 = −0.054, δ = 0.230)
  - b3 false
  - b1 and b3 true
  - `abs(l2)` on both sides of zero, with every point at least 10h from its kink or switch
- The exact kink and switch points (ut = 0, |l1| = δ, |l3| = δ) are used only in V2 and V3, as they should be.
- No aliasing case is needed because no indices are parameters.

**V4:** not run. The verify-adjoint skill lists the device trees under Session 3+; the CUDA tests were outside this review.

**Findings:** none.

**Summary for reviewer_notes:** Exact mirror of the forward with Harten branches recorded from .v (b1, b3); R1–R9 clean, ARGS OK; V1 3.8e-9, V2 1.8e-15, V3 ok; both arms of b1/b3 and abs(ut) covered ≥10h from switches.

One tool call was blocked: a `grep` of DESIGN.md's section headings needed approval, and this session has no way to give it. I read the same sections with the file reader instead, so the review is unaffected.