## llsq_term_adj
Files: written `/tmp/aad-study/A-llsq_term-full-r0/src/adjoint/llsq_term_adj.hpp`, `/tmp/aad-study/A-llsq_term-full-r0/tests/adjoint/test_llsq_term.cpp`; changed `/tmp/aad-study/A-llsq_term-full-r0/adjoints.toml` (the `llsq_term` entry: `pending` → `review`, and the hash set by `check_stale.py --update`)
SSA:
1. `b1 = (t > T(0))` (bool, R4)
2. `b2 = (t < T(0))` (bool, R4)
3. `s`: `if (b1) s = T(1); else if (b2) s = T(-1); else s = T(0);` (plain T, R7)
4. `r[0] = s`
5. `p[0] = T(1)` (plain T)
6. for j = 0..M-1: 6a `r[j+1] = r[j] - x[j]*p[j]`; 6b `p[j+1] = p[j]*t` (plain T)
7. `out = T(0.5)*r[M]*r[M]`

Reverse sweep: 7, then 6a for j = M-1..0, then 4 (`adj(r[0]) = s;` only consumes the seed). The plain `T` and `bool` statements are not mirrored.
TBR: b1, b2 (stmts 1-2) recorded once from t, plain bool (R4, R7); s (stmt 3) plain T, live; r[j] stored per iteration (R5); p[j] plain T stored per iteration (R5, R7). No external state and no snapshots.
Args: x: uniform (every data point reads the same coefficients; `shared = []`). t is R7 data, receives no accumulation and is not listed.
Depends on: none
Tests: V1 max rel err 6.05e-11 | V2 max abs err 8.88e-16 | V3 ok (all 8 cases)
- These are the worst values over 8 test cases, each with 8 random points plus 2 hand-chosen points:
  - M=5 at t = -1, -0.35, 0, 0.6, 1
  - M=1 at t = -0.5, 0, 0.5
- The full ctest suite passes (12/12).
- `check_stale.py` says "registry OK". No STALE (transitive) dependents; only the 6 other gradbench entries are still pending.
Status: review
Judgement calls:
1. **Signature for a read-only array input.** DESIGN §4 covers pure-output and in-out arrays only. I mapped `const S (&x)[M]` to `aad::ad<T> (&x)[M]`, in the same position, with every element a pure input (read, never assigned). The template order `<int M, class T>` matches the forward.
2. **`r[0]` is an `ad<T>` holding a constant.** Following the forward, `r[0]` is element 0 of the `ad<T>` loop-state array, set from the plain `T` s (`r[0] = s;`). It is mirrored as `adj(r[0]) = s;`, the same way sf_substeps handles `ns0[i] = T(0)`. A strict reading of R7 ("never an ad<T> with a dead adjoint") would peel iteration 0 instead. I did not, because that would break the loop mirror and the M-uniform form.
3. **The sign branch has no reverse mirror.** Both branch predicates read only `t`, which is data, and the arms assign only the plain `T` s. So b1 and b2 are recorded in the forward sweep per R4, and the branch does not appear in the reverse sweep, as with sf_substeps' bools. The branch is not a kink in `x`.
4. **Test structure.** The scalar drivers in `verify.hpp` treat every argument as differentiated, so `t` cannot be a driver argument. Each test case fixes `t` in wrapper lambdas, uses a `spec<M>` named after it (e.g. "llsq_term M=5 t=0.6"), and flattens `x` into M driver arguments. The test is written as explicit TEST_CASEs looping over the cases, as test_ring_fractions.cpp does, not as the `AAD_VERIFY_ADJOINT` macro. No tolerances are restated. The harness has no driver for R7 scalar parameters; a reusable one would be a harness change, which I did not make.