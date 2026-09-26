## llsq_term_adj
Files: `/tmp/aad-study/A-llsq_term-full-r4/src/adjoint/llsq_term_adj.hpp` (new), `/tmp/aad-study/A-llsq_term-full-r4/tests/adjoint/test_llsq_term.cpp` (new), `/tmp/aad-study/A-llsq_term-full-r4/adjoints.toml` (the `llsq_term` entry now has status `review` and a hash from `--update`)
SSA:
1. `const bool b1 = (t > T(0));` (R4)
2. `const bool b2 = (t < T(0));` (R4)
3. `T s;` set by `if (b1) { s = T(1); } else if (b2) { s = T(-1); } else { s = T(0); }` (plain T, R7)
4. `r[0] = s;` (`ad<T> r[M+1]`)
5. `p[0] = T(1);` (`T p[M+1]`, R7)
6. loop `j = 0 … M-1`:
   - 6a `r[j + 1] = r[j] - x[j] * p[j];`
   - 6b `p[j + 1] = p[j] * t;` (R7)
7. `out = T(0.5) * r[M] * r[M];`

Reverse sweep: `adj(out)` = stmt 7, then the loop `j = M-1 … 0` with `adj(r[j + 1])` = stmt 6a, then `adj(r[0]) = s;`. The plain-T and bool statements (1, 2, 3, 5, 6b) are forward-only.
TBR: b1 and b2 (stmts 1–2) are recorded once from t and stay live (R4). s (stmt 3) is live. r[j] and p[j] are stored per iteration (R5). There is no external state: x is a pure input array and is never written, so no snapshot is needed.
Args: x: private (t is data under R7 and not accumulated; out is the scalar return output and is not listed)
Depends on: none
Tests: V1 max rel err 7.33e-11 (worst of 7 specs, M=4 t=0.35) | V2 max abs err 4.44e-16 (worst, M=4 t=-1) | V3 ok (all 7 specs)
Status: review
Judgement calls:
1. **t is R7.** The forward doc says t is data and not differentiated, so the adjoint signature is `template <int M, class T> llsq_term_adj(aad::ad<T> (&x)[M], T t, aad::ad<T>& out)`. As a result s = sign(t) and p[j] = t^j are plain `T` locals with no reverse statements.
2. **The branch has no reverse mirror.** b1 and b2 are recorded as R4 requires, but both arms only assign the plain-T `s`. There is nothing to mirror, so the reverse sweep has no `if`. The source `S s = 0` followed by overwrites is rewritten as a single assignment on each of three arms (R1). b2 is recorded unconditionally rather than only when `!b1`; this gives the same result because `t < 0` implies `!(t > 0)`.
3. **`r[0]` is an `ad<T>` holding a constant.** It is `r[0] = s;`, mirrored as `adj(r[0]) = s;`, which uses `ref<T,rev>::operator=(T)` to consume the adjoint. I kept `r[0]` as element 0 of the R5 loop-state array rather than peeling the first iteration. One could argue this is an `ad<T>` with a dead adjoint under R7; precedent is `ns0[i] = T(0)` in sf_substeps.
4. **Test layout.** Because t is R7, it cannot be a harness argument: V1 and V2 would differentiate with respect to it. The test therefore calls `v1`/`v2`/`v3` directly on 7 specs with fixed t:
   - M=4 at t = 1, 0.35, 0, -0.6, -1, which covers all three sign arms and the GradBench grid ends.
   - M=1 at t = ±0.8, the shortest loop.

   Wrapper functors pack the flat x arguments into the array; the struct copies happen only in test code, following the ring_fractions test. The function has no kink in x (it is quadratic in x), so V1 has no kink-distance constraint. Hand points are x = 0 and points where the residual is zero.

Registry: `python3 tools/check_stale.py` reports `registry OK`, with no STALE or `STALE (transitive)` entries. Nothing was committed.