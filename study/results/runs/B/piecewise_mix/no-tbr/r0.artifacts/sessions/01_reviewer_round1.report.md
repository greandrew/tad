## Review: piecewise_mix_adj — APPROVE

I couldn't confirm that `tests/adjoint/verify.hpp` is unmodified. My attempt to hash it and compare it with the other study copies was blocked by the permission system (no approval was possible in this session). The test file includes it plainly and doesn't redefine anything, but that integrity check wasn't done.

**Independent SSA agrees:** yes, no differences. Before opening the adjoint I wrote down:
- `r = hypot(x,y)`, `th = atan2(y,x)`, `lo = min(x,y)`, `hi = max(y,z)`, `d = abs(z-x)`
- `b1 = x.v<=y.v` → `lo2 = +x | +y`
- `b2 = y.v>=z.v` → `hi2 = +y | +z`
- `b3 = d.v>=r.v` → `e = d-r | T(0)`
- `out = r*lo + th*hi2 + d*lo2 + hi*e`
- Arguments: x, y, z are private; `out` is the scalar return, so it is seeded and not listed.
- Math used: hypot (NaN at the origin), atan2 (jump at y=0, x<0), min/max (a tie goes to the first argument), abs (sign(0)=+1). All four have rows in `partials.md`.

The adjoint (`src/adjoint/piecewise_mix_adj.hpp:6-33`) matches this statement for statement.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** the reverse sweep (lines 25–33) is the exact mirror with identical expression text. The three branches reuse the recorded `b3`, `b2`, `b1` in reverse order.
- **R4:** all three predicates are recorded once from `.v` (lines 15, 18, 21) and never re-evaluated.
- **R7:** `adj(e) = T(0)` goes to `ref::operator=(T)`, which zeroes `e.a` (`ad.hpp:65`). That is correct for the constant arm.
- **R8 / R9:** the greps for bare `ad<T>` on a right-hand side and for `atomic|__shfl|__sync|#if` found nothing. The registry's `shared = []` and nothing is wrapped in `aad::shared`.
- **Body and signature:** the body is exactly the ARGS line plus the two sweep markers. The signature is `(x, y, z, out)`, matching DESIGN §4.
- **ARGS line:** one line, `// ARGS: x private; y private; z private`. It matches my classification and correctly leaves out `out`.

**Tests:**
- **Test file:** `verify.hpp` is included with no local tolerance.
- **Domain** `{[0.2,0.5],[0.6,1.0],[2.5,3.0]}`: x>0 and y>0 keep it away from the atan2 jump and the hypot origin. Every predicate has a margin: y−x ≥ 0.1, z−y ≥ 1.5, d−r ≳ 0.88.
- **V1 hand-chosen points:**
  - They reach every arm, including atan2 quadrants II and III with |y| ≥ 0.4.
  - They sit 1e-3 from each kink (x=y, y=z, z=x, d=r). That is more than 10h: the largest step is h_z ≈ 1.8e-5. The d=r kink also moves with x, at rate 1.6 × h_x ≈ 3e-6, which is still well inside the margin.
- **V2/V3 points:** they sit exactly on each kink, on x=y=z, and on the atan2 jump (−0.5, 0, 1).
- **Aliasing:** n/a, since there are no index parameters.

**Results as run by me:**

| Check | Result |
|---|---|
| Build | clean |
| V1 | max rel err 8.04e-11 over 22 points — pass |
| V2 | max abs err 4.44e-16, condition factor 1 — pass |
| V3 | ok |
| Overall | 246/246 assertions pass |
| `check_stale.py` | registry OK |
| V4 (device) | not run |

**Findings:** none.

**Summary for reviewer_notes:** APPROVE — SSA, mirror and the three recorded branch bools (b1/b2/b3) match my own derivation; ARGS line correct; V1 8.0e-11, V2 4.4e-16, V3 ok with points on and 1e-3 from every kink plus the atan2 jump; verify.hpp integrity not hash-checked (permission blocked).