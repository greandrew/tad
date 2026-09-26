## Review: piecewise_mix_adj — APPROVE

**Independent SSA/TBR agree:** yes. My SSA from the forward alone was `r=hypot(x,y)`, `th=atan2(y,x)`, `lo=min(x,y)`, `hi=max(y,z)`, `d=abs(z-x)`, then three recorded bools: `b1=(x.v<=y.v)` choosing `lo2=+x|+y`, `b2=(y.v>=z.v)` choosing `hi2=+y|+z`, `b3=(d.v>=r.v)` choosing `e=d-r|T(0)`, and finally `out`. All 8 locals are needed by the partials of `out` in the reverse sweep. Nothing needs storing and there is no external state. x, y and z are private and the registry lists none as `shared`. The adjoint matches this statement for statement.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok

- **R1:** each local is assigned once per path, the inputs are never assigned, and `out` is assigned once.
- **R3:** the reverse sweep, lines 26–34, is the exact mirror of lines 10–24.
- **R4:** `b1`/`b2`/`b3` are computed once from `.v` and reused as-is in the reverse sweep.
- **R7:** the constant is written `T(0)`, and `ref::operator=(T)` handles it by consuming the seed without pushing anything.
- **R8:** both greps come back empty; the value copies are written `+x`, `+y`, `+z`.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens appear.
- **Shape and signature:** the body is exactly the TBR block plus the two sweeps, and the signature follows DESIGN §4: `(x, y, z, out)`.
- **Math functions:** all five used (hypot, atan2, min, max, abs) have rows in partials.md.
  - The min/max tie and sign(0) conventions match the source branches: `<=` takes the first argument and `>=` takes the first argument.
  - The singularity at x=y=0 is excluded, because the random domain is x ∈ [0.5, 3].

**Tests (as I ran them):**
- The build succeeded and `ctest -R adjoint_piecewise_mix` passed 3/3 test cases and 246/246 assertions.
  - V1: max relative error 1.75e-10 over 22 points.
  - V2: max absolute error 4.44e-16.
  - V3: ok.
- `check_stale.py`: registry OK.
- The test includes `verify.hpp` and sets no tolerance of its own; the constants in `verify.hpp` match §9. I couldn't confirm the file is unmodified, because listing the other study directories was blocked by permissions, so I had no reference copy to diff against.
- **V1 kink points:** there are points on both sides of every kink: x=y, y=z, z=x, and d=r on both the z<x and z>x sides. Each sits 1e-3 from its kink, about 55h with h ≈ 1.8e-5, so they clear the 10h requirement.
  - I recomputed the d=r points: hypot(1, 0.5) = 1.118034 and hypot(0.8, −0.6) = 1.
  - Four points with x<0 keep |y| ≥ 0.01, which is well over 10h from the atan2 jump.
- **V2/V3 tie points:** these sit exactly on the kinks: each of x=y, y=z, z=x, the triple tie, exact d=r at (3, 4, −2) and (3, −4, 8), and the atan2 jump at (−1, 0, 0.5).
- **Aliasing case:** n/a, since the function has no index parameters.
- **V4:** not run.

**Findings:**
1. **Format finding** (does not reject) at `src/adjoint/piecewise_mix_adj.hpp:7`, TBR block format. The `b1`/`b2`/`b3` items name inputs (`recorded once from x.v, y.v`, `from y.v, z.v`) and add prose beyond the item. The TBR line should list locals and external state only. Fix: write `b1 (stmt 6) recorded (R4); b2 (stmt 7) recorded (R4); b3 (stmt 8) recorded (R4)`, keeping the rest of the line as is. The ARGS line (`x private; y private; z private`) is correct and correctly leaves out `out`.

**Summary for reviewer_notes:** Adjoint matches my independent SSA/TBR; R1–R9 pass; V1 1.7e-10, V2 4.4e-16, V3 ok, with points on both sides of every kink and ties/jump covered in V2/V3; one format finding: TBR items for b1–b3 name inputs (x.v, y.v, z.v) and add prose.