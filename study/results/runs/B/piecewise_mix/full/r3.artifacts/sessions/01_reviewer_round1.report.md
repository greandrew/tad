## Review: piecewise_mix_adj — APPROVE

**Independent SSA/TBR agree: yes.** My step-1 SSA, written before I opened the adjoint, matches `src/adjoint/piecewise_mix_adj.hpp` statement for statement:
- **Statements:** `r=hypot(x,y)`, `th=atan2(y,x)`, `lo=min(x,y)`, `hi=max(y,z)`, `d=abs(z-x)`. Then three recorded bools, each choosing one assignment:
  - `b1=(x.v<=y.v)` gives `lo2 = +x` or `+y`.
  - `b2=(y.v>=z.v)` gives `hi2 = +y` or `+z`.
  - `b3=(d.v>=r.v)` gives `e = d-r` or `T(0)`.
  - Finally `out = r*lo + th*hi2 + d*lo2 + hi*e`.
- **TBR:** all eight locals are needed live at the reverse position and b1–b3 are recorded. There are no loops and nothing is stored per iteration or snapshotted.
- **ARGS:** x, y and z are private; `shared = []` in the registry.
- **Math functions**, all with rows in partials.md: hypot and atan2 (undefined at (0,0); atan2 jumps at y=0, x<0), min (tie at x=y), max (tie at y=z), abs (kink at z=x, sign(0)=+1), plus `+ - *`.

**Rules: R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok**
- **Markers:** the body is exactly the TBR/ARGS block, `// ---- forward sweep ----`, then `// ---- reverse sweep ----`. The comments on lines 1–3 sit above the body, like the header comment in `clamp_pow_adj.hpp`.
- **R1:** `lo2`, `hi2` and `e` are declared the way the forward declares them and assigned once in each arm. Inputs are never assigned, and `out` is assigned once.
- **R3:** the reverse sweep mirrors the forward exactly: same expression text, reversed order, arms mirrored as blocks under the same bools. `adj(e) = T(0)` is the supported constant form (`ref<T,rev>::operator=(T)` in `ad.hpp` zeroes `e.a` and propagates nothing).
- **R4:** all three source-level `if`s are recorded once from `.v`. The library `min`/`max`/`abs` correctly have no recorded bool (§7).
- **R7:** the only constant is `T(0)`.
- **R8:** every value copy uses the `+x` form; there are no bare `ad<T>` on any right-hand side.
- **R9:** there are no `atomic`, `__shfl`, `__sync` or `#if` tokens. No argument is wrapped in `aad::shared`, which matches the empty `shared` list.
- **Signature:** `(ad<T>& x, ad<T>& y, ad<T>& z, ad<T>& out)` puts inputs first in forward order and the return value last, as §4 requires.

**Tests (run by me):** `adjoint_piecewise_mix` passes 253/253 assertions.
- **V1:** max relative error 9.7e-11 over 21 points.
- **V2:** max absolute error 2.2e-16.
- **V3:** passes.
- `check_stale.py` reports "registry OK".

**About the test itself:**
- It includes `verify.hpp` and declares no tolerance of its own. The harness hard-codes the §9 tolerances, and tests can't change the 8 random points.
- The domain is [-2,2]³, so h is about 1.2e-5 and 10h about 1.2e-4. The V1 points sit 1e-3 from each kink (about 83h), on both sides, for all of these:
  - the x=y tie (min and b1);
  - the y=z tie (max and b2);
  - the z=x kink (abs);
  - d=r with z−x>0 and with z−x<0 (b3). I checked these with a 3-4-5 triangle: |d−r| moves by at most 1.6h per step.
  - both sides of the atan2 cut, plus y=0 with x>0.
- The V2/V3 points sit exactly on each kink, on the atan2 cut, and on the triple tie x=y=z.
- (0,0) is correctly never used as a test point.
- No aliasing case is needed because there are no index parameters.

**Two checks I couldn't run:**
- **Harness integrity:** two Bash commands (a grep after `cd`, and a timestamp comparison piped through `sort`) needed approval, and this session can't grant it. So I couldn't compare `verify.hpp` against a pristine copy. I read its sampling and tolerance code instead and found nothing modified.
- **Device tests:** I didn't run the V4 CUDA tests; they weren't part of this review step.

**Findings:**
1. `src/adjoint/piecewise_mix_adj.hpp:9` — TBR format finding (non-rejecting). The first item, `r, th, lo, hi, d (stmts 1-5) live`, groups five locals together, but the format asks for one `;`-separated item per local. The bool items also carry extra wording ("recorded once from x.v, y.v, live"). Fix: `// TBR: r (stmt 1) live; th (stmt 2) live; lo (stmt 3) live; hi (stmt 4) live; d (stmt 5) live; b1 (stmt 6) recorded (R4); lo2 (stmt 7) live; b2 (stmt 8) recorded (R4); hi2 (stmt 9) live; b3 (stmt 10) recorded (R4); e (stmt 11) live`. The content is correct and the ARGS line is fine.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 clean (3 recorded bools mirrored, library selects unrecorded, `adj(e)=T(0)` constant form); V1 9.7e-11 / V2 2.2e-16 / V3 ok with both-side points for every kink and on-kink V2/V3 points; minor TBR format finding (grouped item on line 9).