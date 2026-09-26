## Review: llsq_term_adj — APPROVE

The adjoint in `src/adjoint/llsq_term_adj.hpp` follows every rule and all tests pass. This is a re-review. The registry already carried an earlier R7 rejection (`r[0] = s` kept a constant in an `ad<T>`). The adjoint now peels the first loop iteration, `r[0] = s - x[0] * p[0]` (line 20), so no `ad<T>` holds a constant any more.

**Independent SSA/TBR agree: yes.** The adjoint matches the SSA list, liveness and argument classes I wrote down from the forward function before opening it. Differences, none of which are wrong:
- Peeling the first iteration makes `r` hold M values, not M+1.
- `p` stops at `t^{M-1}`, because the forward's last `p = p*t` is never used.
- All `p[j]` are computed before the `r` loop. This reordering is fine because they are plain `T` and nothing in the reverse sweep mirrors them.

**Rules: R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok**
- **Shape:** the TBR line (9), ARGS line (10), `// ---- forward sweep ----` (11) and `// ---- reverse sweep ----` (23) are all in place, with nothing else in the body.
- **Signature:** `template <int M, class T> (ad<T>(&x)[M], T t, ad<T>& out)` matches DESIGN.md §4. `t` stays plain `T` in its forward position.
- **R1:** `s` is assigned once on each branch arm, `p[j]` and `r[j]` once each, `out` once, and `x` never.
- **R2:** every statement reads a different element from the one it writes (`[j-1]` into `[j]`).
- **R3:** the mirror is exact. Line 24 matches 22 word for word. The reverse loop (line 25, `M-1` down to 1) has the same body as line 21. Line 26 matches 20. The bool and plain-`T` statements (`b1`, `b2`, `s`, `p`) have no mirror, as the canonical forms require.
- **R4:** `b1` and `b2` are recorded once from `t` and never re-evaluated.
- **R5:** the trip count is the template parameter `M`, and `r[j]` and `p[j]` are stored per iteration.
- **R7:** `s` and `p` are plain `T`, and every literal is written `T(...)`.
- **R8:** the grep for bare copies finds only expression right-hand sides (lines 18, 21, 25).
- **R9:** there are no device tokens. The registry `shared` list is `[]` and nothing is wrapped.
- **TBR/ARGS format:** exactly two lines, naming locals only (`s`, `p[j]`, `r[j]`). `ARGS: x uniform` matches my classification: every GradBench term shares `x`, and it is the only argument that accumulates. The return output is not listed.

**Tests** (built and run by me):
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own.
  - `verify.hpp` doesn't mention llsq and was last modified on 2026-09-23, before this derivation. That is the only evidence it is unmodified: the folder is not a git repository, so I couldn't diff it.
  - The domain `x_j ∈ [-2, 2]` is fine because the function is a polynomial in `x` with no constraints.
  - Each branch is covered: `t < 0` (−1, −0.35, −0.5), `t = 0`, `t > 0` (0.6, 1, 0.5), for M=5 and for M=1, where the loop runs zero times.
  - The hand-chosen points are all-zero coefficients and x = (1, 0, …), where the residual is zero at t=1.
  - No V1 kink points are needed, because the `sign(t)` step depends only on `t`, which isn't differentiated.
  - No aliasing case is needed, because there are no index parameters.
- **V1:** max relative error 6.05e-11 over all 8 cases (10 points each).
- **V2:** max absolute error 8.88e-16.
- **V3:** ok in all 8 cases.
- ctest `adjoint_llsq_term` passed: 1160 of 1160 assertions.
- `check_stale.py` prints `registry OK`; llsq_term is not stale.
- V4 (device) was not run because this tree has no CUDA build.

**Findings:** none that block approval.
- Minor: the adjoint only works for `M >= 1`. It says so in the header comment on line 3, but nothing enforces it; with M=0, `r[M - 1]` reads out of bounds under GCC's zero-length-array extension. A `requires (M >= 1)` on the template line would enforce it without adding anything to the body. This is optional, and GradBench's llsq always has at least one coefficient.

**Summary for reviewer_notes:** APPROVE: re-review after the R7 fix; peeling the first iteration removes the constant `ad<T>`, R1–R9 hold, and V1 ≤ 6.1e-11, V2 ≤ 8.9e-16, V3 ok for t<0, t=0 and t>0 with M=5 and M=1.

Two of my commands were blocked by the session's permission rules: a combined `ls`/`find`/`grep` to locate the files, and a chained configure-and-build command. I got the same results with direct reads and separate plain commands, so the review is complete.