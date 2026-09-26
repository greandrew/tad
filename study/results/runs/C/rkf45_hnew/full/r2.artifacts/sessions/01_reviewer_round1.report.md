## Review: rkf45_hnew_adj — APPROVE

I approve this adjoint: it follows every rule R1–R9, my own step-1 analysis matches it, and V1/V2/V3 all pass. There are no findings.

**Independent SSA/TBR agree:** yes. The only difference is naming (`b1`/`b2` and `rd`/`ri` versus my `b_dec`/`b_inc` and one `r` per arm).
- **Statements:** `D0..D2`, `r0..r2`, the three-deep `max` chain from `T(dbl_min)` to `rmax`, and the two bools recorded from `rmax.v` all match mine, as do the three arms.
- **TBR:** every local is live as a leaf. There are no loops or external state, so nothing needs storing or snapshotting.
- **ARGS:** `h`, `y` and `err` are private, `eps_rel` is R7, and `out` is correctly not listed. The registry `shared = []` agrees.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **Signature and body:**
  - The signature follows DESIGN.md §4: `(ad<T>& h, ad<T>(&y)[3], ad<T>(&err)[3], T eps_rel, ad<T>& out)`.
  - The body is exactly the TBR block, then `// ---- forward sweep ----`, then `// ---- reverse sweep ----`.
- **R1:** `rd` and `ri` are declared before the branch and each is assigned once, on its own path; `out` is assigned once in each arm.
- **R3:**
  - The reverse sweep repeats the same `if (b1) … else if (b2) … else` chain. Each arm is reversed (`out`, then `rd`/`ri`), followed by `rmax`, then `r2..r0`, then `D2..D0`.
  - Every statement's expression text is identical to its forward-sweep counterpart.
- **R4:** the forward `if` / early-return pair became a single chain. That is fine because the two tests are mutually exclusive and both are computed from `.v`.
- **R7:** the function-local `constexpr double`/`int` scalars are allowed by DESIGN §8 and match the pattern already used in `roe_flux_adj` and `burgers_steps_adj`.
- **R8:** the grep for `= [a-z_]*;` and `= [a-z_]*\[` finds nothing; the only value copy is `out = +h`.
- **R9:** the grep finds no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens, which is correct since nothing is shared.
- **Format:** there are exactly two comment lines, and the TBR line names locals only.

**Math functions** (all have rows in `partials.md`):
- `abs`: kinks at y=0 and err=0. `abs(D)` is always smooth because D ≥ 1e-15.
- `max` and `min`: the ties between the ratios, the DBL_MIN floor, the 0.2 clamp at rmax = 4.5⁵ ≈ 1845.28, and the 5 clamp at rmax = 0.18⁶ ≈ 3.40e-5. The `max(·,1)` kink can't be reached, since whenever rmax < 0.5 the value is at least 1.0102.
- `pow(u,c)`: u ≥ DBL_MIN > 0.
- Division.
- The branch jumps at rmax = 1.1 and 0.5 are discontinuities.

**Test:**
- It includes `verify.hpp`, whose tolerances are the DESIGN §9 values (`1e-6`, `1e-12`, `1e-14`, `1e-14`). I could only compare those values, not diff the file, because this directory isn't a git repo.
- It states no tolerance of its own.
- The domain has h > 0, and `eps_rel = 1e-8` is fixed.
- There are hand-chosen V1 points on both sides of 1.1, 0.5, 1845.28 and 3.40e-5, each 1–2% away (≥ 30h).
- Each of r0, r1 and r2 is the argmax at some point, with a 2% gap to the others.
- y2 = ±1e-9 is about 830h from its abs kink, and negative values of y1 and err are both used.
- Exact ties, the all-zero-err DBL_MIN case, and points sitting on the thresholds appear only in V2/V3, which is correct.
- No aliasing case is needed because there are no index parameters.

**Tests:** I ran `ctest -R adjoint_rkf45_hnew -V` myself; it passed with 1415 of 1415 assertions.

| Test case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| grow | 8.3e-10 | 3.1e-2 | ok |
| shrink | 2.3e-10 | 1.4e-14 | ok |
| floor | 4.9e-8 | 1.2e-7 | ok |
| cap | 6.2e-11 | 64 | ok |
| keep | 5.1e-11 | 2.3e-10 | ok |

The large V2 absolute errors in `cap` and `grow` are expected. The partials with respect to `err` are about 1/D, up to ~1e15, so these cases pass against `1e-12·scale`. V4 is n/a because there is no device test.

**Findings:** none.

**Observation outside the adjoint rules (unverified):** with `T = float`, `T(dbl_min)` underflows to 0. If every err is 0 in that case, `pow(0, 1/6) = 0`, which makes `ri = inf`, and the reverse sweep could push 0·inf = NaN into the err adjoints. The same thing would happen in `f<dual<float>>`, and only the double path is tested, so I'm not rejecting on it.

**Summary for reviewer_notes:** Independent SSA/TBR match; R1–R9 clean (recorded if/else-if/else on rmax.v, mirrored arms, R7 constexpr locals per §8); V1 ≤ 4.9e-8, V2 within scale, V3 ok across grow/shrink/floor/cap/keep, with V1 points on both sides of 1.1, 0.5, 4.5⁵ and 0.18⁶ and of every argmax switch and abs kink.