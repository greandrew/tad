## llsq_term_adj
Files: written `/tmp/aad-study/A-llsq_term-full-r2/src/adjoint/llsq_term_adj.hpp` and `/tmp/aad-study/A-llsq_term-full-r2/tests/adjoint/test_llsq_term.cpp`; changed the `llsq_term` entry in `/tmp/aad-study/A-llsq_term-full-r2/adjoints.toml` (status `pending` → `review`; hash set by `check_stale.py --update`)
SSA:
1. `const bool b1 = (t > T(0));`
2. `const bool b2 = (t < T(0));`
3. `T s;` with `if (b1) { s = T(1); } else if (b2) { s = T(-1); } else { s = T(0); }` (plain T, R7)
4. `r[0] = s;`
5. `p[0] = T(1);` (plain T)
6. for j = 0…M−1: `r[j + 1] = r[j] - x[j] * p[j];`
7. for j = 0…M−1: `p[j + 1] = p[j] * t;` (plain T)
8. `out = T(0.5) * r[M] * r[M];`

The reverse sweep is `adj(out)` (8), then the j-loop from M−1 down to 0 with `adj(r[j + 1])` (6), then `adj(r[0]) = s;` (4). Statements 1–3, 5 and 7 assign plain `T`/`bool` locals, so they have no `adj()` form and appear only in the forward sweep.
TBR: `b1`, `b2` are recorded once from `t` and stay live (R4). `s` is live. `r[j]` is stored per iteration (R5) and `r[M]` is live for statement 8. `p[j]` (plain T) is stored per iteration (R5) and is live for statement 6. No external state is updated, so there are no snapshots.
Args: x: uniform (the `t` argument is R7 data, never accumulated, so it is not listed)
Depends on: none
Tests: V1 max rel err 4.40e-11 (worst of 5 t-cases, 11 points each) | V2 max abs err 1.78e-15 | V3 ok (all 5 cases)
Status: review
Judgement calls:
1. **Test harness workaround for `t` (the one to check).** `verify.hpp` has no way to pass an R7 argument: it hands every argument to the adjoint as `ad<double>&`, and V1/V2 would vary `t` and compare against a zero adjoint. I did not edit the harness. Instead the test fixes `t` per case and captures it in lambdas that pack the four x arguments into an array. This follows the pattern `test_ring_fractions.cpp` already uses to flatten an array. The five cases are t = +0.6, −0.35, 0, +1 and −1, so every sign arm and both GradBench endpoints are covered. Since `t` is never varied, the branch on it is not a kink in x, so no ≥10h placement was needed. The test uses M = 4. If fixing `t` like this is not acceptable, the harness would need support for R7 arguments, which is a library change.
2. **`x` classified uniform, not private.** GradBench's objective sums this term over all `t_i` with one shared coefficient vector, so on a device every thread reads the same `x`. The kernel wrapper reduces it; the adjoint body is unaffected and `shared = []`.
3. **Plain locals written in SSA form.** `s` is written with two bools and a block branch instead of the forward's default-then-overwrite. `p` is stored as `T p[M + 1]`. Both are plain `T` and appear only in the forward sweep, as the `bool b*[i]` recordings do in `sf_substeps_adj`. `b2` is computed every time even though the forward only tests `t < 0` in its else arm; it is a pure comparison on data, so this changes nothing.

Registry check: after `--update`, `python3 tools/check_stale.py` prints "registry OK" and exits 0. It reports no STALE (transitive) dependents; the only other lines are PENDING for gmm_beta, gmm_loglik, gmm_log_wishart, ba_reproj, ba_weight and ode_rk4_step. Nothing committed.