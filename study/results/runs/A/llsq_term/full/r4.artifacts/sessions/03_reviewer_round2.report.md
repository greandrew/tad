## Review: llsq_term_adj — REJECT

**Independent SSA/TBR agree:** yes on the maths, with one difference in argument classification.
- **SSA:** the adjoint matches mine. `b1`/`b2` are bools computed from `t`, and `s` is `T`. `p[j] = tʲ` is a plain `T` array. `r[j+1] = r[j] − x[j]·p[j]` is `ad<T>` stored per iteration, and `out = T(0.5)·r[M]·r[M]`.
- **TBR:** agrees. `r[M]` must be kept for the reverse step of `out`. `r[j]` and `p[j]` are stored per iteration, and there is no external state. There are no math-library calls, so there are no partials.md rows to check.
- **ARGS difference:** in step 1 I had `x` private; the adjoint says `x uniform`. On reflection the adjoint is right. GradBench's objective sums this term over all points tᵢ with the same coefficients `x`, so every thread reads one `x` and the kernel wrapper reduces it. Registry `shared = []` agrees. `t` is data and correctly left off the ARGS line.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · **R7 violation** · R8 ok · R9 ok
- R1: `s` is assigned once on each branch path and every `r[j]` and `p[j]` once. Inputs are never written and `out` is written once.
- R3: the reverse sweep is the exact mirror. The `T`-only statements (`b1`, `b2`, `s`, `p`) are rightly not mirrored.
- R8: the only matches for `= [a-z_]*;` are `r[0] = s;` and `adj(r[0]) = s;`, and `s` is a `T`, not a bare `ad<T>`.
- The signature `ad<T> (&x)[M], T t, ad<T>& out` keeps `<int M, class T>` and matches DESIGN §4.
- The TBR and ARGS lines follow the normative format: two lines, locals only on TBR, and no scalar output on ARGS.

**Tests (run by me):** all passed, 956/956 assertions.
- V1: worst relative error 7.3e-11, over 7 specs (t = 1, 0.35, 0, −0.6, −1 with M=4; t = ±0.8 with M=1).
- V2: worst absolute error 4.4e-16.
- V3: ok on all 7 specs.
- The test includes `verify.hpp` (unchanged since 2026-09-23) and sets no tolerance of its own. The domain [−2, 2] is fine for a quadratic in `x`.
- All three arms of `sign(t)` are covered, plus the grid ends t = ±1. There is no kink in `x` and no index parameter, so no aliasing case is needed.
- Configure and build were blocked by the permission sandbox. I ran the existing binary, which is newer than the adjoint, the test, the forward source and `verify.hpp`.

**Findings:**
1. `src/adjoint/llsq_term_adj.hpp:15,17,29` — **R7** ("Anything not differentiated is a plain `T`, never an `ad<T>` with a dead adjoint").
   - **Problem:** `r[0] = s;` stores the constant `sign(t)` in an `ad<T>`. Its adjoint `r̄[0]` is filled on every path and then dropped by `adj(r[0]) = s;`, which pushes nothing anywhere. Unlike a constant in one arm of a branch, `r[0]` is never differentiated on any path. The results are correct, but the rule is broken, and tests cannot catch it.
   - **Fix:** peel the first iteration so the loop state starts from the plain `s`:
     ```cpp
     aad::ad<T> r[M];
     r[0] = s - x[0] * p[0];
     for (int j = 1; j < M; ++j) { r[j] = r[j - 1] - x[j] * p[j]; }
     out = T(0.5) * r[M - 1] * r[M - 1];
     // ---- reverse sweep ----
     adj(out) = T(0.5) * r[M - 1] * r[M - 1];
     for (int j = M - 1; j >= 1; --j) { adj(r[j]) = r[j - 1] - x[j] * p[j]; }
     adj(r[0]) = s - x[0] * p[0];
     ```
     Keep `p[M]` or shrink `p` to `M` elements, and adjust the TBR line to match. The existing test specs, including M=1, cover the peeled form as they are.

**Summary for reviewer_notes:** REJECT: R7 — `r[0] = s` keeps constant sign(t) in an `ad<T>` whose adjoint is always dead (lines 15/17/29); peel the first iteration (`r[0] = s - x[0]*p[0]`); otherwise exact mirror, TBR/ARGS agree (x uniform); V1 7.3e-11, V2 4.4e-16, V3 ok.