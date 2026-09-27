## Review: rkf45_hnew_adj — APPROVE

**Independent SSA/TBR agree:** yes. My forward-first analysis matches the adjoint:
- **SSA:** D0–D2, then r0–r2, then rmax, then two predicates recorded from `rmax.v`, then an if / else-if / else chain.
- **Why else-if is valid:** the forward's two early returns can never both be true (rmax > 1.1 vs rmax < 0.5).
- **`r` is shared across both arms:** it is declared ahead of the chain and assigned once in each arm that uses it.
- **Liveness and arguments:** nothing needs storing or a snapshot. h, y and err are private; `eps_rel` is R7 and keeps its forward position.
- **Math functions:** `abs`, `max`, `min` and `pow(u,c)` all have rows in partials.md.
- **Unreachable points:** the `max(·,1)` clamp can't be hit, because rmax < 0.5 gives a factor of at least 1.0102. The `abs(D_i)` kink can't be hit either, since D_i > 0.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `r` is assigned only in arms b1 and b2, and read only there. The output is assigned once on every path.
- **R3:** each arm is reversed statement by statement with identical expression text, followed by rmax, then r2…r0, then D2…D0.
- **R4:** both predicates are computed once from `.v` and never re-evaluated. `b2` is computed unconditionally, which is harmless.
- **R7:** the `constexpr double` locals follow §8 and the verified precedent in roe_flux and lorenz_rk4. Literals are written `T(...)`.
- **R8/R9:** the greps found nothing. The registry `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Signature:** matches §4 exactly.
- **Registry:** `check_stale.py` reports "registry OK", so the forward hash is current.

**Tests (run by me with `ctest -R adjoint_rkf45_hnew`):** 3 test cases and 1568 assertions, all passed.

| Case | V1 max rel err | V2 max abs err |
|---|---|---|
| decrease | 6.5e-9 | 4.4e-16 |
| increase | 3.5e-9 | 1.8e-12 |
| accept | 0 | 0 |
| decrease clamped | 2.1e-12 | 2.8e-17 |
| increase clamped | 3.1e-11 | 0 |
| tiny state | 3.7e-10 | 1.2e-4 |

- **V2, tiny state:** 1.2e-4 is within the relative bound, because the gradient scale there is about 1e15.
- **V3:** ok in all six cases.
- **Test design:**
  - The test includes `verify.hpp` and states no tolerance of its own.
  - Every domain respects h > 0 and eps_rel > 0.
  - Each random domain stays inside a single arm and clamp state. I checked the r_i ranges by hand.
  - V1 hand points sit 1% on each side of both branch thresholds, both clamp kinks and an r0/r1 tie, plus y0 = ±0.1 and e0 = ±1e-5. All are at least 180h from the nearest kink.
  - V2/V3 points sit on the kinks themselves: the thresholds, exact and triple ties, y = 0, e = ±0 and rmax = DBL_MIN.
  - No aliasing case is needed, because no indices are parameters.

**Findings:**
1. `src/adjoint/rkf45_hnew_adj.hpp:13` is a **format finding** against the TBR-block format (non-rejecting). The last `;` item, "no external state written, no snapshot", is prose rather than a local or external-state item. The first item also lists the R7 constexpr constants as one grouped entry. **Fix:** drop the trailing prose item. Optionally drop the constants item too, or keep it to match the roe_flux precedent.
2. Process note, not a rule violation: I couldn't confirm that `tests/adjoint/verify.hpp` is unmodified. There is no checksum in the repo and the tree is not a git checkout. My multi-command inspections were also auto-denied because this session can't approve permission prompts. The file's header says the writer never edits it, and the test uses its fixed drivers unchanged.

**Summary for reviewer_notes:** APPROVE — SSA, mirror, if/else-if chain and recorded b1/b2 all agree with my independent derivation; V1 ≤ 6.5e-9, V2 within scale, V3 ok across 6 domains (decrease/increase/accept arms, both clamps, tiny state) with hand points around every threshold, clamp and tie; minor TBR-line format finding (trailing prose item); verify.hpp integrity not hash-checked (no checksum available).