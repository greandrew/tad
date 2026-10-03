## Review: piecewise_mix_adj — APPROVE

One command was blocked: a `cat` of the test file after a `cd` needed approval, and this session has no way to grant it. I read the same file with the Read tool instead, so nothing was skipped.

**Independent SSA/TBR agree: yes.** I derived these from the forward function before opening the adjoint:
- **SSA:**
  - `r[0] = hypot(x,y)`
  - fixed loop of 3: `r[i+1] = T(0.5)*(r[i] + (x*x+y*y+T(1))/r[i])`
  - `th = atan2(y,x)`, `lo = min(x,y)`, `hi = max(y,z)`, `d = abs(z-x)`
  - `b1 = x.v<=y.v` → `lo2 = +x | +y`
  - `b2 = y.v>=z.v` → `hi2 = +y | +z`
  - `b3 = d.v>=r[3].v` → `e = d - r[3] | T(0)`
  - `out = r[3]*lo + th*hi2 + d*lo2 + hi*e`
- **TBR:** `r[i]` is stored per iteration (R5); `th, lo, hi, d, lo2, hi2, e` stay live; `b1–b3` are recorded. No external state, so nothing needs a snapshot.
- **ARGS:** x, y, z are all private. The registry `shared` list is `[]`.
- **Math functions:** hypot, atan2, min, max and abs all have rows in `partials.md`. Points I expected the test to cover:
  - hypot and atan2 are undefined at the origin, which also gives `r[0] = 0` and a division by zero in the loop.
  - the atan2 cut at y=0, x<0.
  - ties x=y (min and b1), y=z (max and b2), z=x (abs).
  - the source-level kink at d = r[3].

The adjoint matches all of this statement by statement.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1/R2:** every local is assigned once per path. Inputs are never assigned, `out` once. No LHS appears on its own RHS.
- **R3:** the reverse sweep runs `out, e, hi2, lo2, d, hi, lo, th`, then the loop 2…0, then `r[0]`. Expression text is identical to the forward lines (13↔37, 17↔33, 27↔29), and the same bools are reused.
- **R4:** `b1–b3` are computed once from `.v`, with ties going the same way as the forward. b3 correctly compares against the final `r[3]`.
- **R5:** fixed trip count 3, storage `r[3+1]`, reverse loop `3-1 … 0`.
- **R7:** `T(0.5)`, `T(1)`, `T(0)`.
- **R8:** the grep only matched `r[3]` inside expressions (lines 25, 27, 29). There are no bare copies; value copies use `+x`, `+y`, `+z`.
- **R9:** no atomic, `__shfl`, `__sync` or `#if` tokens; nothing is wrapped in `aad::shared`, which is correct for `shared = []`.
- **Signature:** `(x, y, z, out)` follows DESIGN.md §4. The body is exactly the TBR block plus the two sweep markers.

**Tests:** both specs passed when I ran them; 6/6 cases, 407 assertions.

| Spec | V1 (max rel err) | V2 (max abs err) | V3 |
|---|---|---|---|
| main (17 V1 points) | 4.05e-11 | 8.9e-16, condition factor 1 | ok |
| B2 hidden (12 V1 points) | 1.71e-10 | 2.2e-16 | ok |

- The test includes `verify.hpp` and sets no tolerance of its own.
- The main random domain keeps x in [0.5, 2], away from the origin and the atan2 cut.
- Hand-chosen V1 points sit 1e-3 (≥ 60h) on either side of every kink: x=y, y=z, z=x, and d=r[3]. The test computes that kink from the 3-step loop, z = 0.75 − 1.6007812276, and I checked the value by hand.
- There is also a V1 point just above the atan2 cut on the x<0 side, plus V2/V3 points exactly on each kink, on the triple tie and on the cut.
- No aliasing case is needed because the function takes no index parameters.
- `check_stale.py` reports nothing stale for this function.

**Findings:**
1. `src/adjoint/piecewise_mix_adj.hpp:8` — **format finding** (TBR-line format; does not reject). The TBR items carry extra prose and name inputs: "recorded once from x.v, y.v", "from y.v, z.v", "fixed trip count 3". The TBR line should list locals only. **Fix:** shorten the line to something like `// TBR: r[i] stored per iteration (R5); th (stmt 3) live; lo (stmt 4) live; hi (stmt 5) live; d (stmt 6) live; b1 (stmt 7) recorded (R4); lo2 (stmt 8) live; b2 (stmt 9) recorded (R4); hi2 (stmt 10) live; b3 (stmt 11) recorded (R4); e (stmt 12) live`.

**Not about the adjoint, for the main agent:**
- The doc comment above the forward (`src/forward/tierB/piecewise_mix.hpp:10-16`) still says r = hypot(x,y) and gives the d = r kink in those terms. The code now refines r with three Newton steps, so r is about √(x²+y²+1). The comment should be updated; it sits outside the hashed region, so editing it won't make the adjoint stale.
- In the B2 hidden spec, the point `{0, 0.5, -0.5}` is labelled "d = r exactly", but after this change it is no longer on that kink. The main spec's b3 points cover the kink, so testing isn't missing anything.

**Summary for reviewer_notes:** Independent SSA/TBR matches; R1–R9 clean (3-step r[] loop stored per iteration, b1–b3 recorded from .v); V1 4.0e-11 / 1.7e-10, V2 ≤ 8.9e-16, V3 ok for both specs; one format finding: TBR line has extra prose and names inputs.