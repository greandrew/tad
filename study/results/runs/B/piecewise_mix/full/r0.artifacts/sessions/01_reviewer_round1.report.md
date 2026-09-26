## Review: piecewise_mix_adj — APPROVE

I approve this adjoint. It follows every rule R1–R9 and passes V1, V2 and V3. One setup check was blocked: my first shell command (an `ls` plus registry `grep` after a `cd`) needed approval, which this session can't grant. I read the files directly instead and lost nothing. Separately, the directory isn't a git repo and has no baseline copy of `tests/adjoint/verify.hpp`. So I could not prove that file is unmodified. I did confirm the test includes it and sets no tolerance of its own.

**Independent SSA/TBR agree:** yes. My SSA list, written before opening the adjoint, was: `r, th, lo, hi, d`, then `b1 → lo2`, `b2 → hi2`, `b3 → e`, then `out`. It matches the adjoint statement for statement. The only difference is that the adjoint numbers the bools as separate statements (6–11), which changes nothing. All nine locals stay live, `b1`, `b2` and `b3` are recorded from `.v`, and nothing needs storing or snapshotting. My argument classification (x, y, z all private, none shared) matches the adjoint's ARGS line and the registry's empty `shared` list.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `lo2`, `hi2` and `e` are declared before their branch and assigned once on each path. Inputs are never assigned, and `out` is assigned once.
- **R3:** the reverse sweep is lines 27–35, the exact mirror of lines 11–25. It uses the same `b1`, `b2`, `b3`, and the constant arm mirrors as `adj(e) = T(0)`, which DESIGN.md §3 allows (a plain `T` leaf does nothing in reverse).
- **R4:** the library `min`, `max` and `abs` calls need no recorded bool (§7); the source-level `if`s all use recorded bools.
- **R8:** the grep for bare copies finds nothing; value copies are written `+x`, `+y`, `+z`.
- **R9:** no device primitives, and no argument is wrapped in `aad::shared`, which matches the empty registry list.
- **Signature:** `(x, y, z, out)` follows §4.
- **TBR/ARGS block:** two lines, locals only, and the ARGS line lists `x; y; z` in signature order without the return output.
- **Math functions used:** `hypot`, `atan2`, `min`, `max` and `abs`, each with a row in `partials.md`.

**Test coverage:**
- **Declared domain** is x ∈ [0.5, 2], y ∈ [−2, 2], z ∈ [−2.5, 2.5]. With x ≥ 0.5, random points can never hit the origin (where hypot and atan2 are undefined) or the atan2 cut.
- **V1 points** sit 1e-3 from each kink, on both sides, for x=y, y=z, z=x and d=r. That is ≥ 60h, since h ≤ 1.5e-5, and each point is far from the other kinks. One more point is at x<0, just above the atan2 cut.
- **V2/V3 points** sit exactly on each tie. They include the d=r tie at (0.75, 1, −0.5), where r = 1.25 exactly, the triple tie, and a point on the atan2 cut.
- **Aliasing case:** not applicable, since no indices are parameters.

**Results as run by me** (`ctest -R adjoint_piecewise_mix -V`):

| Check | Result |
|---|---|
| V1 | max relative error 4.48e-11 over 17 points |
| V2 | max absolute error 2.22e-16 |
| V3 | ok |
| Assertions | 221/221 passed |
| `check_stale.py` | registry OK |

**Findings:** none that block approval.
1. Suggestion (not a rule violation): `tests/adjoint/test_piecewise_mix.cpp:25` covers only the y>0 side of the atan2 cut. Adding `{-1.0, -1e-3, 0.5}` would test the other side of the jump. The partial formula is the same on both sides, so this is only for completeness.
2. Note: the hand-chosen x=−1 points (lines 25 and 30) lie outside the declared x domain. That is on purpose, to reach the atan2 cut. It is harmless because the V1 step is still scaled by the domain size.

**Summary for reviewer_notes:** Independent SSA/TBR match; R1–R9 clean (recorded b1/b2/b3, `+x` copies, constant arm `adj(e)=T(0)`); kinks x=y, y=z, z=x, d=r tested both sides at ≥60h plus exact ties; V1 4.5e-11, V2 2.2e-16, V3 ok.