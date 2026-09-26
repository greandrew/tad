## llsq_term_adj
Files: written `/tmp/aad-study/A-llsq_term-full-r1/src/adjoint/llsq_term_adj.hpp` and `/tmp/aad-study/A-llsq_term-full-r1/tests/adjoint/test_llsq_term.cpp`; changed the `llsq_term` entry in `/tmp/aad-study/A-llsq_term-full-r1/adjoints.toml` (status `review`; hash `c799aa45…` set with `--update`)
SSA:
1. `const bool b1 = (t > T(0));`
2. `const bool b2 = (t < T(0));`
3. `T s; if (b1) { s = T(1); } else if (b2) { s = T(-1); } else { s = T(0); }`
4. `r[0] = s;` (`ad<T> r[M+1]`)
5. `p[0] = T(1);` (`T p[M+1]`)
6. for j = 0..M-1: (6a) `r[j+1] = r[j] - x[j] * p[j];` (6b) `p[j+1] = p[j] * t;`
7. `out = T(0.5) * r[M] * r[M];`
Reverse sweep: `adj(out)` from 7, then 6a with j running from M-1 down to 0, then `adj(r[0]) = s;`. Statements 1, 2, 3, 5 and 6b produce only plain `T` or `bool` values (R7), so they run in the forward sweep only, as the recorded bools do in sf_substeps.
TBR: b1 and b2 are recorded once from t and used only in the forward sweep (R4, R7). s is a plain T and stays live. r[j] is stored per iteration (R5). p[j] is a plain T, stored per iteration (R5, R7), and still live when 6a is mirrored. There is no external state, so nothing needs a snapshot.
Args: x: uniform (t is R7 and gets no adjoint; out is the scalar return output, so it is not listed)
Depends on: none (shared = [])
Tests: V1 max rel err 5.44e-11 | V2 max abs err 4.44e-16 | V3 ok (7 specs, all passed: 3 test cases, 940 assertions)
Status: review
Judgement calls:
- **SSA for `s`:** the forward sets `s = S(0)` and then may overwrite it. I wrote `s` as a single `T` assigned once on each of the three paths, with the zero moved into the final `else`. Both bools are recorded unconditionally. The forward only tests `t < 0` when `t > 0` is false, but the check has no side effects, so the result is the same.
- **`x` is uniform, not private:** in `bench/gradbench/aad/llsq.cpp`, every sample `t_i` reads the same coefficients `x`, so each thread should accumulate its own copy and the kernel wrapper reduces them. The registry `shared` list stays empty.
- **Test driver:** `t` is an R7 argument with no adjoint slot, so the `AAD_VERIFY_ADJOINT` macro can't be used. It would take a finite difference in `t`. Instead the test calls `aad::verify::v1`/`v2`/`v3` directly, with lambdas that hold `t` fixed. There is one spec per `t` value: M=4 at t = 0.6, -0.35, 0, 1, -1 and M=1 at t = 0.6, 0. This covers every arm of `sign(t)` and both ends of the GradBench grid. test_ring_fractions.cpp calls the drivers with custom lambdas in the same way.
- **No kink points:** the only branch is on `t`, which is never differentiated, so the function has no kinks in `x`. The `t == 0` arm is therefore a normal V1 point, with no 10h spacing rule. Hand-chosen points are `x = 0` and the corner of the domain with the largest residual.
- **Registry check:** `python3 tools/check_stale.py` reports `registry OK`, with no STALE (transitive) dependents. Nothing was committed.