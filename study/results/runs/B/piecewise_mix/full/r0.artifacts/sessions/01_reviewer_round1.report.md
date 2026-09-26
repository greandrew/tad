## Review: piecewise_mix_adj — APPROVE

I approve this adjoint. It matches my own derivation statement by statement, breaks none of the rules, and passes all three test stages. One check I could not do: I didn't confirm that `verify.hpp` is unmodified, because the command to compare its hash with the other study trees was blocked by a permission prompt nobody can answer here. The test does use only the harness drivers and sets no tolerance of its own.

**Independent SSA/TBR agree:** yes, no differences.
- **My SSA before reading the adjoint:** `r = hypot(x,y)`, `th = atan2(y,x)`, `lo = min(x,y)`, `hi = max(y,z)`, `d = abs(z - x)`, then:
  - `b1 = x.v <= y.v` selects `lo2 = +x | +y`
  - `b2 = y.v >= z.v` selects `hi2 = +y | +z`
  - `b3 = d.v >= r.v` selects `e = d - r | T(0)`
  - finally `out = r*lo + th*hi2 + d*lo2 + hi*e`.
- **TBR:** nothing is overwritten, so nothing needs storing or snapshotting. All locals stay live until the reverse sweep, and there is no external state. This matches `adj.hpp:7`.
- **ARGS:** x, y and z are private. The `out` return value is correctly left off, and the `shared` list is empty. This matches `adj.hpp:8`.
- **Math functions** all have rows in `partials.md`: hypot, atan2, min, max and abs.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `lo2`, `hi2` and `e` are each assigned once on every path; inputs are never assigned; `out` is assigned once.
- **R3:** the reverse sweep (lines 26–34) uses the same expression text as the forward sweep in reverse order, and each branch reuses its recorded bool.
- **R4:** b1, b2 and b3 are computed once from `.v`. The library `min`/`max`/`abs` calls need no recorded bool, per `partials.md`.
- **R7:** `e = T(0)` is a constant arm of a local that is differentiated on the other path, so it is not a constant `ad<T>`. Its mirror `adj(e) = T(0)` just clears `e.a`, the same pattern accepted in earlier reviews.
- **R8 / R9:** the greps for bare copies and for `atomic`, `__shfl`, `__sync` and `#if` found nothing.
- **Signature:** `(x, y, z, out)` follows DESIGN §4.
- **Format:** the body is exactly the TBR block plus the two sweep markers. The TBR and ARGS comments are one line each and list only locals on the TBR line.

**Tests** (built and run by me with `ctest -R adjoint_piecewise_mix -V`):

| Stage | Result |
|---|---|
| V1 | max relative error 9.3e-11 over 22 points (8 random, 14 hand-picked) |
| V2 | max absolute error 4.4e-16 |
| V3 | ok |

Test coverage:
- **Kinks:** V1 has points on both sides of every kink (x=y, y=z, z=x, and d=r for both z>x and z<x), each 1e-3 away. The largest step is 1.8e-5, so that is at least 55 steps from the kink.
- **Branches:** every arm of b1, b2 and b3 is exercised.
- **Ties:** V2 and V3 also use points exactly on each tie, including x=y=z.
- **Domain:** random x is kept in [0.25, 2], so the hypot/atan2 singularity at the origin is never reached. The two hand points with x<0 keep |y|=0.5, well away from the atan2 jump.
- **Aliasing:** not needed, since there are no index parameters.

**Findings:** none.

**Summary for reviewer_notes:** Independent SSA/TBR/ARGS agree (no storage; b1–b3 recorded from .v; x/y/z private); exact mirror, R1–R9 and TBR format clean; V1 9.3e-11 (22 pts, all kinks ≥55h both sides), V2 4.4e-16, V3 ok incl. triple tie; verify.hpp integrity not hash-checked (permission blocked).