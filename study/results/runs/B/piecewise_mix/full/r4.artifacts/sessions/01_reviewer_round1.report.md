## Review: piecewise_mix_adj — APPROVE

**Independent SSA/TBR agree:** yes, no differences. Before opening the adjoint I derived r, th, lo, hi, d from the five library calls, then lo2, hi2, e from the three branches with recorded bools b1–b3, then `out`. My TBR result was that all eight locals must be kept, because the last statement's partials read every one of them. There is no external state, nothing needs a snapshot, and x, y, z are all private (registry `shared = []`). `src/adjoint/piecewise_mix_adj.hpp:10–34` matches this statement for statement, with the same expression text in both sweeps.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **Body (R3):** only the TBR block, `// ---- forward sweep ----` and `// ---- reverse sweep ----`. The reverse order out → e → hi2 → lo2 → d → hi → lo → th → r is the exact mirror.
- **Branches (R4):** b1/b2/b3 are computed once from `.v` (`x.v <= y.v`, `y.v >= z.v`, `d.v >= r.v`). Each keeps the forward's direction, so ties go to the first argument. The reverse sweep reuses the same bools and never re-tests.
- **Constant arm (R7):** `e = T(0)` mirrors to `adj(e) = T(0)`. That empties e's adjoint and pushes nothing, which is the correct derivative for a constant arm.
- **Copies (R8):** value copies are written `+x` / `+y` / `+z`; no bare `ad<T>` appears on any right-hand side.
- **R9:** no atomics, warp intrinsics or `#if`, and no `aad::shared` wrapper, which is correct for an empty `shared` list.
- **Signature:** `(ad<T>& x, ad<T>& y, ad<T>& z, ad<T>& out)` follows DESIGN.md §4.
- **TBR/ARGS:** exactly two lines, no continuation lines. The TBR line lists only locals and the recorded bools, no inputs. The ARGS line is `x private; y private; z private` and correctly leaves out the return output `out`. No format findings.
- **Math rows:** `hypot`, `atan2`, `min`, `max` and `abs` all have rows in `partials.md`, and their tie conventions (first argument; sign(0) = +1) match the branch directions.

**Tests** (`tests/adjoint/test_piecewise_mix.cpp`)
- **Harness:** it includes `verify.hpp` and sets no tolerance of its own. With no git history I could not diff `verify.hpp` against a reference. Its constants match DESIGN.md §9.
- **V1 points:** each kink has a point on both sides, 1e-3 away (about 83h, where h ≈ 1.2e-5): x=y, y=z (both e arms), z=x, d=r, and either side of the atan2 cut for x<0. Each point is ≥ 0.1 from every other kink.
- **V2/V3 points:** these sit exactly on each kink, on the atan2 cut, and at the triple tie x=y=z.
- **Domain:** [-2,2]³ contains the origin, where hypot/atan2 have no partials, but a box can't exclude a single point. No hand-chosen point uses it, and the 8 random points use a fixed seed and passed.
- **Aliasing case:** n/a (no index parameters).
- **My run** (`ctest -R adjoint_piecewise_mix -V`, Release): V1 passed, max rel err 3.36e-10 over 20 points. V2 passed, max abs err 2.22e-16, condition factor 1. V3 passed. 230/230 assertions.
- **V4:** I did not run the device tests; no CUDA tree was used.

**Blocked commands:** two Bash calls were denied because this session can't approve permission prompts:
- a `grep` after `cd` with a relative path (I read DESIGN.md with the Read tool instead);
- a chained configure/build/test command (I ran the build and the test as separate plain commands instead).

Neither affected the verdict.

**Findings:** none.

**Summary for reviewer_notes:** Mirror, recorded bools b1–b3, TBR/ARGS all match independent derivation; tests cover every kink ±1e-3 and on-kink/cut/triple-tie V2/V3 points; V1 3.4e-10, V2 2.2e-16, V3 ok — approved.