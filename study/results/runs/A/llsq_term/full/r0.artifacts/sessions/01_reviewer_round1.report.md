## Review: llsq_term_adj — REJECT

The results are all correct and every test passes. I'm rejecting on one rule: line 17 stores a constant in an `ad<T>` whose adjoint is then thrown away, which R7 forbids. The fix is small and doesn't change any numbers.

**Independent SSA/TBR agree: yes** (small differences below)
- **My SSA before reading the adjoint:**
  - `t` is data, so it stays a plain `T`.
  - `s` comes from two recorded bools on `t` and is a plain `T`.
  - `p[j+1] = p[j]*t` is a plain `T[M+1]` array.
  - `r[j+1] = r[j] - x[j]*p[j]` is loop-carried `ad<T>` state.
  - `y = T(0.5)*r[M]*r[M]`.
- **My TBR:** `r[M]` is needed for `∂y/∂r`, and `p[j]` is needed for `∂r/∂x[j]` in every iteration. Nothing is external, so nothing needs a snapshot.
- **My ARGS:** `x` is uniform, because GradBench sums this term over all `t_i` with the same coefficients. `t` is data and gets no adjoint. Registry `shared = []` is consistent.
- **Math:** only `+ − *`; all three have rows in partials.md. The only branch is `sign(t)`, which is on data, so there is no kink in `x`. Test points should cover t<0, t=0 and t>0.
- **Differences with the writer:**
  - The writer's TBR line also lists `b1`/`b2`, which are not read in the reverse sweep.
  - It lists `s` as "live", but its only reverse read is the dead statement at line 29.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · **R7 fail** · R8 ok · R9 ok (no shared arguments, none wrapped)

**Tests (run by me):** `adjoint_llsq_term` passes, 1160/1160 assertions.
- V1: worst relative error 6.05e-11 across 8 cases (M=5 at t = −1, −0.35, 0, 0.6, 1; M=1 at t = −0.5, 0, 0.5), 10 points each.
- V2: worst absolute error 8.88e-16.
- V3: ok in all 8 cases.
- V4: not run.
- The test includes `verify.hpp` and sets no tolerance of its own. The domain [−2, 2] is fine, since the function is a polynomial in `x`. All three `sign` arms are covered, plus the grid ends ±1. The V1 ≥ 10h rule doesn't apply because `t` is not differentiated. No aliasing case is needed because there are no index parameters.
- I couldn't confirm by diff that `verify.hpp` is unmodified. There's no reference copy, and my Bash use is limited to building and running tests.

**Findings:**
1. **`src/adjoint/llsq_term_adj.hpp:15,17,29` — R7.** `r[0] = s;` puts a constant into an `ad<T>`. In the reverse sweep, `adj(r[1])` adds the adjoint into `r[0].a`, and `adj(r[0]) = s;` (line 29) just discards it. R7 says a non-differentiated value is "a plain T, never an ad<T> with a dead adjoint". **Fix:** peel off the first iteration so every `ad<T>` in `r` is actually differentiated:
   ```cpp
   aad::ad<T> r[M];
   r[0] = s - x[0] * p[0];
   for (int j = 1; j < M; ++j) { r[j] = r[j - 1] - x[j] * p[j]; }
   out = T(0.5) * r[M - 1] * r[M - 1];
   // reverse
   adj(out) = T(0.5) * r[M - 1] * r[M - 1];
   for (int j = M - 1; j >= 1; --j) { adj(r[j]) = r[j - 1] - x[j] * p[j]; }
   adj(r[0]) = s - x[0] * p[0];
   ```
   This is valid for M ≥ 1, which the forward already requires. Keep `p[M + 1]` and the `p` loop as they are, or trim `p` to `p[M]`.
2. **`src/adjoint/llsq_term_adj.hpp:8` — TBR accuracy (minor, not a format violation; doesn't block on its own).** `b1, b2 … recorded once` is not TBR, because no reverse statement reads them. With fix 1, the line should read along the lines of `// TBR: s (stmt 3) plain T, live; r[j] stored per iteration (R5); p[j] plain T stored per iteration (R5, R7)`. The ARGS line `x uniform` is correct and in the right format.

**Summary for reviewer_notes:** REJECT: R7 — `r[0] = s` holds the constant sign(t) in an ad<T> whose adjoint is discarded (lines 17/29); peel the first iteration (`r[0] = s - x[0]*p[0]`), everything else agrees and V1/V2/V3 pass (V1 ≤ 6.1e-11, V2 ≤ 8.9e-16).