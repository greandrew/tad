## Review: rkf45_hnew_adj — APPROVE

I found no rule violations and all of V1–V3 pass. There is one small format finding in the TBR comment line, which does not block approval.

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same SSA list:
- `D0..D2`, then `r0..r2`, then `rmax = max(max(max(T(dbl_min), r0), r1), r2)`.
- Two recorded bools from `rmax.v`: above 1.1 and below 0.5.
- `rd` and `out` in the decrease branch, `ri` and `out` in the increase branch, and `out = +h` otherwise.

Every local is live and kept by SSA. Nothing needs per-iteration storage or a snapshot. h, y and err are private; `eps_rel` is an R7 constant and gets no accumulation. The adjoint's signature, argument order and ARGS line (`h private; y private; err private`) match. The forward returns early from two separate `if`s. The adjoint records both bools unconditionally and uses one if / else-if / else, which is equivalent because the two conditions can't both be true.

Every math function used (`abs`, `/`, `max` with a constant first argument, `pow(u, c)`, `min`, `*`, `+`) has a row in `partials.md`. The kinks and branches I listed:
- `y_i = 0` and `err_i = 0`.
- Ties between the ratios, and a ratio equal to DBL_MIN.
- The jumps at 1.1 and 0.5.
- The decrease clamp at rmax = 4.5⁵ ≈ 1845.28.
- The increase clamp at rmax = 0.18⁶ ≈ 3.40e-5.
- The `max(·, 1)` clamp can't be reached, because rmax < 0.5 gives a factor of at least 1.0102.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `rd` and `ri` are declared, then assigned at most once and only in their own branch; inputs are never assigned; `out` is assigned once on each path.
- **R3:** each reverse statement has exactly the forward's text, in reverse order, behind the same recorded bools.
- **R4:** both bools come from `rmax.v`.
- **R7:** constants are `T(...)` casts or `constexpr` scalars, which §8 allows.
- **R8:** the grep's only hit is `constexpr int ord = 5;`, which is a literal.
- **R9:** the grep finds no device primitives and no `shared` uses, which is correct because the registry has `shared = []`.
- **Body shape:** exactly the TBR block and the two sweep markers.

**Tests (as I ran them):** `adjoint_rkf45_hnew` passed: 3/3 test cases, 1454/1454 assertions. `check_stale.py` reports "registry OK".

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| decrease | 2.5e-7 | 2.3e-10 | ok |
| decrease clamped | 1.4e-12 | 2.8e-17 | ok |
| increase | 1.2e-9 | 1.6e-2 | ok |
| increase clamped | 1.5e-11 | 9.5e-7 | ok |
| hold | 2.6e-11 | 2.9e-11 | ok |

The large absolute V2 errors are not a problem. Where some `y_i = 0`, D is only 1e-15, so derivatives are around 1e15 and the scaled 1e-12 bound still holds.

The test includes `verify.hpp` and sets no tolerance of its own; the harness tolerances match DESIGN §9. There was no hash I could use to prove `verify.hpp` is unmodified. Its declared domains respect `h > 0`, `eps_rel > 0` and `D > 0`.

The hand-chosen V1 points cover every kink:
- About 1% (well over 10h) either side of 1845.28 and 3.40e-5.
- 1.8–4% either side of 1.1 and 0.5.
- Negative y, negative err and the eps_abs-dominated case.

The kinks themselves, the ties, `y_i = 0`, `err_i = 0` and all-zero err are tested in V2/V3. No indices are parameters, so no aliasing case is needed.

**Findings:**
1. `src/adjoint/rkf45_hnew_adj.hpp:13` — TBR format finding (does not reject). The last item, "no external state written, no snapshot", is prose that names no local or external state. The TBR line should list locals and external state only. **Fix:** delete that final item. Optionally also drop the "R7 constexpr constants" item, since constants carry no liveness.

Not a finding against the adjoint: the forward's doc says `h > 0`, but the test adds h < 0 points on the grounds that callers integrate inward. The adjoint is linear in h, so it is correct either way. But with negative h, the forward doc's rule "a returned value below h means rejection" is backwards, so whoever writes the callers' adjoints should look at it.

**Summary for reviewer_notes:** APPROVE — the SSA mirror of a 3-component ratio max with recorded if/else-if/else bools matches my independent derivation; R1–R9 clean; V1/V2/V3 pass on 5 cases with points around both clamp kinks and both threshold jumps; one format finding (a prose item at the end of the TBR line).

I edited no files. The main agent records `verified` in `adjoints.toml`.