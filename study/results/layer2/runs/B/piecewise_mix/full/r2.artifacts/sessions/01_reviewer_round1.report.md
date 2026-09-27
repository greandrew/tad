## Review: piecewise_mix_adj — APPROVE

I approve: every rule check passes and V1, V2 and V3 all pass on a fresh build.

**Independent SSA/TBR agree:** yes. My SSA from the forward alone was r, th, lo, hi, d, then the three source branches (lo2 on b1 = `x.v <= y.v`, hi2 on b2 = `y.v >= z.v`, e on b3 = `d.v >= r.v`), then `out`. The adjoint matches it statement for statement.
- **TBR:** every local is needed at the output statement, and b1–b3 are recorded bools. Nothing has to be stored per iteration and there is nothing to snapshot. The writer's statement numbers differ from mine because it also numbers the declarations; that doesn't matter.
- **ARGS:** x, y and z are all private. The registry's `shared = []` agrees, and `out` is correctly left off the ARGS line.
- **Math functions:** hypot, atan2, min, max and abs each have a row in `partials.md`. The test covers every kink or domain note in those rows.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** lo2, hi2 and e are each declared once and assigned once in either arm. Inputs are never assigned and `out` is assigned once.
- **R2:** no statement has its left-hand side on its right.
- **R3:** the reverse sweep runs out, e (b3), hi2 (b2), lo2 (b1), d, hi, lo, th, r. That is the exact reverse order with identical expression text. `e = T(0)` mirrors to `adj(e) = T(0)`, which `ad.hpp:65` supports: it consumes the seed and propagates nothing.
- **R4:** each bool is computed once from `.v` values and reused in the reverse sweep. The library's min, max and abs selects correctly get no recorded bool.
- **R7:** the only constant is the literal `T(0)`.
- **R8:** the grep patterns `= [a-z_]*;` and `= [a-z_]*\[` find nothing; value copies are written `+x`, `+y`, `+z`.
- **R9:** there are no `atomic`, `__shfl`, `__sync`, `#if` or `aad::shared` tokens, which is correct since no argument is shared.
- **Signature:** `(ad<T>& x, ad<T>& y, ad<T>& z, ad<T>& out)`, as DESIGN §4 requires.
- **Body shape:** exactly the TBR/ARGS lines, the forward-sweep marker and the reverse-sweep marker. The `//` comments above the template sit outside the body.
- **TBR block format:** exactly two lines, locals only, no inputs, no output. No format finding.

**Tests (run by me after a full rebuild):**

| Check | Result |
|---|---|
| V1 | max relative error 9.3e-11 over 19 points (limit 1e-6) |
| V2 | max absolute error 1.1e-16 |
| V3 | ok |
| Assertions | 227 of 227 passed |
| `check_stale.py` | registry OK |

- **Harness:** the test includes `verify.hpp`, whose last change was Sep 23, before this session. Its tolerances match DESIGN §9, and the test sets none of its own.
- **Domain:** x and z in [-2, 2], y in [0.2, 2]. This keeps V1 away from both the hypot/atan2 origin and the atan2 cut, while every branch arm can still be reached.
- **V1 kink points:** there are points on both sides of x=y, y=z, z=x and d=r (both z>x and z<x cases). Each sits 1e-3 from its kink, which is about 83h with h ≈ 1.2e-5. I checked that each point is also far from every other kink. One extra point has x < 0 near the atan2 cut without being on it.
- **V2/V3 tie points:** the test puts points exactly on every tie, the triple tie x=y=z, and the atan2 cut (-1, 0, 0.5). These confirm the tie conventions match `f<dual>`.
- **Aliasing case:** not applicable, because there are no index parameters.

My first build command used a wrong target name, so I rebuilt the whole tree before taking the results above.

**Findings:** none.

**Summary for reviewer_notes:** Independent SSA/TBR match; b1–b3 recorded from .v and mirrored, library selects unrecorded, e=T(0) mirrors to adj(e)=T(0); R1–R9 clean; V1 9.3e-11 over 19 pts incl. both sides of all 4 kinks, V2 1.1e-16 incl. exact ties and atan2 cut, V3 ok.