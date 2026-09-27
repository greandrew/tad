## Review: piecewise_mix_adj — APPROVE

I approve the adjoint. It is a correct mirror of the forward function and V1, V2 and V3 all pass. There is one formatting nit in the TBR comment, which does not block approval.

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same thing independently:
- **SSA order:** r, th, lo, hi, d, then b1 → lo2, b2 → hi2, b3 → e, then out.
- **What must be kept for the reverse sweep:** all eight locals are still in use at the final statement. The three branch flags b1, b2, b3 are recorded once. Nothing needs storing per iteration or snapshotting.
- **Arguments:** x, y and z are all private, and the registry's `shared = []` matches. The return value `out` is correctly left off the ARGS line.
- **Math functions:** `hypot`, `atan2`, `min`, `max` and `abs` each have a row in `partials.md`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each local is assigned once in whichever branch runs, and the inputs are never assigned.
- **R3:** the reverse sweep runs out, e, hi2, lo2, d, hi, lo, th, r, each with the same expression text as its forward statement. The branch arms are mirrored as blocks using the same b1–b3.
- **R4:** each flag is computed from `.v` values in the forward sweep only.
- **R7:** the constant is written `T(0)`. In the else arm, `adj(e) = T(0)` hits the `operator=(T)` in `ad.hpp:65`, which just clears the seed. That is correct.
- **R8:** the grep for `= [a-z_]*;` and `= [a-z_]*\[` found nothing, and value copies use `+x`, `+y`, `+z`.
- **R9:** no atomics, warp intrinsics, `#if` or `aad::shared` appear.
- **Other checks:**
  - A default-constructed `ad<T>` starts with `.a = 0` (`ad.hpp:25`), so declaring lo2, hi2 and e before their branch is safe.
  - The signature `(x, y, z, out)` follows DESIGN §4.
  - `check_stale.py` reports "registry OK".

**Tests (as I ran them):**

| Check | Result |
|---|---|
| V1 | max rel err 9.325e-11 over 21 points, pass |
| V2 | max abs err 4.44e-16, pass |
| V3 | ok |

233 of 233 assertions passed.
- The test includes `verify.hpp` and sets no tolerance of its own. I found no reference copy to diff against, but the file was last changed on 09-23, before the writer's files (09-26).
- The random domain keeps x in [0.2, 2]. That avoids both the atan2 jump and the point x = y = 0.
- V1 has points 1e-3 (about 83h) on both sides of every kink: x=y, y=z, z=x, and d=r with z−x = ±r. It also has three x<0 points well away from the atan2 cut.
- V2/V3 have points exactly on each tie, including x=y=z and the atan2 cut (y=0, x<0).
- No aliasing case is needed because there are no index parameters.

**Findings:**
1. `src/adjoint/piecewise_mix_adj.hpp:8`, TBR format (does not block approval). The TBR line names inputs and adds prose inside items, for example "b1 (stmt 6) recorded once from x.v, y.v, live (R4)". Fix: list locals only with short tags, e.g. `// TBR: r, th, lo, hi, d (stmts 1-5) live; b1 recorded (R4); lo2 live; b2 recorded (R4); hi2 live; b3 recorded (R4); e live`.

**Summary for reviewer_notes:** Exact mirror of the forward with branches recorded as b1–b3 (R4) and library min/max/abs selects; V1 9.3e-11 / V2 4.4e-16 / V3 ok with points on both sides of all kinks and on each tie; one TBR format nit (inputs/prose on the TBR line).

One tool call was blocked by the permission policy: a `cd` followed by a relative-path read. I used absolute paths instead, so nothing in the review was skipped.