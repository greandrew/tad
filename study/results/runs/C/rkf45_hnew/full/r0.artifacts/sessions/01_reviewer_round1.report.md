## Review: rkf45_hnew_adj — APPROVE

**Independent SSA/TBR agree:** yes. The adjoint uses the same SSA as mine: D0..D2, r0..r2, rmax, two recorded bools, and the arm locals `rdec`/`rinc`. The TBR line lists D0..D2, r0..r2 and rmax as live, plus the arm locals and b1/b2 (recorded from `rmax.v`). No external state and no loops. The ARGS line is `h private; y private; err private`, which is what I got: `eps_rel` is excluded as an R7 constant and `out` is excluded as the scalar return. Two small differences from mine, both fine:
- The adjoint computes `b2` unconditionally and uses `else if (b2)`. That is the same as the forward's early return, because `rmax > 1.1` rules out `rmax < 0.5`.
- It declares `rdec`/`rinc` ahead of the if-chain, the same pattern the `piecewise_mix` adjoint uses.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1, R2:** each local is assigned once on every path, inputs are never assigned, and `out` is assigned once per arm.
- **R3:** the reverse sweep (adjoint lines 38–53) repeats the forward text in reverse order with the same `b1`/`b2` chain. Inside each arm, `adj(out)` comes before `adj(rdec)`/`adj(rinc)`, then rmax, r2..r0, D2..D0.
- **R4:** both bools are computed once from `.v`.
- **R7:** constants use `T(...)` of `constexpr` scalars, as §8 allows.
- **R8:** the grep found nothing, and the pass-through arm uses `+h`.
- **R9:** no device-primitive tokens, and the registry's `shared` list is empty, so nothing should be wrapped (and nothing is).
- **Signature:** `(h, y[3], err[3], T eps_rel, out)` matches §4.
- **Format:** body is exactly the TBR block plus the two markers. Both comment lines have the right format, with one line each. The trailing TBR item "no external state written, no snapshot" and the constexpr-constants item follow the wording other adjoints in the repo already use.

**Math functions** (all in `partials.md`): `abs`, `max` (including the scalar-left `max(T(dbl_min), r0)`), `min`, `pow(u, c)` and `/`. `pow` is safe because `rmax ≥ DBL_MIN > 0`, and `abs(D_i)` has no kink in the domain because `D_i > 0`.

**Test coverage:** the test includes `verify.hpp` and sets no tolerance of its own. The domain is valid: h > 0 and eps_rel ∈ {1e-6, 1e-10}. Every kink I listed has hand-chosen V1 points:
- each side of the jumps at 1.1 and 0.5, 0.2% away, which is far more than 10h;
- each of r0, r1 and r2 being the maximum, plus a point 0.5% off the r0/r1 tie;
- near the decrease clamp at rmax ≈ 1845 (1800 and 1900);
- near the increase clamp at ≈ 3.4e-5 (3.3e-5 and 3.5e-5);
- `y0 = ±0.05` for the `abs` kink, and mixed signs for err.

V2/V3 also run at exact ties, exactly at the thresholds, at all-zero err (the DBL_MIN floor) and at `y0 = 0`. Aliasing does not apply because no index parameters exist.

**Tests (as run by me):** `adjoint_rkf45_hnew` passed 2029 of 2029 assertions.
- **V1:** largest relative error 1.4e-8 (unit decrease); the other seven cases were at most 5e-10.
- **V2:** all within the harness bound. The largest absolute error was 4.8e-7, in "unit increase clamped", which includes the all-zero-err point where the partials are about 1/D ≈ 1e6.
- **V3:** ok in all 8 cases.
- `tools/check_stale.py` reports "registry OK"; rkf45_hnew is not stale.
- The build tree has no target named `test_rkf45_hnew`; the target is `adjoint_rkf45_hnew`, and building it separately worked. My first attempt, which chained configure, build and test in one command, was blocked by the permission system, so I ran each step on its own.

**Findings:** none.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R4, R7–R9 ok (R5/R6 n/a); the recorded b1/b2 chain mirrors the forward's early returns; V1/V2/V3 pass across 8 cases, with hand points at both branch jumps, both clamps (1845, 3.4e-5), the r_i ties and abs(y) near 0.