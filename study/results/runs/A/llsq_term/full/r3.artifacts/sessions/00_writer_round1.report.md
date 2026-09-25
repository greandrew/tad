## llsq_term_adj
Files: written `/tmp/aad-study/A-llsq_term-full-r3/src/adjoint/llsq_term_adj.hpp` and `/tmp/aad-study/A-llsq_term-full-r3/tests/adjoint/test_llsq_term.cpp`. Changed `/tmp/aad-study/A-llsq_term-full-r3/adjoints.toml` (the `llsq_term` entry is now `pending` → `review`, and `--update` stored the hash `c799aa453cd1…`).
Signature: `template <int M, class T> AAD_HD void llsq_term_adj(aad::ad<T> (&x)[M], T t, aad::ad<T>& out)`
SSA:
1. `const bool b1 = (t > T(0));`
2. `const bool b2 = (t < T(0));`
3. `T s; if (b1) { s = T(1); } else if (b2) { s = T(-1); } else { s = T(0); }`
4. `r[0] = s;`
5. `p[0] = T(1);`
6. loop `j = 0 … M-1`: 6a `r[j + 1] = r[j] - x[j] * p[j];` 6b `p[j + 1] = p[j] * t;`
7. `out = T(0.5) * r[M] * r[M];`

Reverse sweep: 7, then 6a with `j = M-1 … 0`, then 4, each with `adj()` on the left-hand side.
TBR: b1 and b2 are recorded once from `t` and used only in the forward sweep (R4, R7). s is a plain `T`, live, and a constant leaf of stmt 4, so its partial is never evaluated. r[j] is stored per iteration (R5). p[j] is a plain `T` stored per iteration because the partial of 6a with respect to `x[j]` reads it (R5, R7). There is no external state and no snapshots.
Args: x: uniform (t is an R7 constant and out is the scalar return, so neither is listed)
Depends on: none (`depends_on = []`, `shared = []`)
Tests: V1 max rel err 5.2e-10 | V2 max abs err 8.9e-15 | V3 ok
- Each size was run at each t in {1, 0.5, 0, -0.5, -1}:
  - M=5: V1 5.64e-11 / 5.66e-11 / 4.58e-12 / 5.21e-11 / 4.81e-11; V2 2.2e-16 / 2.2e-16 / 1.4e-17 / 2.2e-16 / 1.1e-16; V3 ok at every t.
  - M=128: V1 5.22e-10 / 7.39e-11 / 3.33e-12 / 7.51e-11 / 1.96e-10; V2 7.1e-15 / 5.6e-16 / 2.8e-17 / 2.2e-16 / 8.9e-15; V3 ok at every t.
- All 18505 assertions passed, and all 10 `adjoint_` ctests pass.
- `check_stale.py` prints "registry OK" and reports no STALE (transitive) dependents.
Status: review
Judgement calls:
1. **`t` is not differentiated.** The forward doc says `t` is data (R7), so it keeps its forward position as a plain `T` rather than becoming `ad<T>&`.
2. **Forward-only plain-`T` statements.** `s` and `p[j]` depend only on `t`, so they are plain `T`. Their statements (3, 5, 6b, including the whole sign branch) cannot be wrapped in `adj()`, so the reverse sweep has no mirror for them, just as recorded bools have none. No existing adjoint has a plain-`T` local yet, so this is the first case of that reading of R3/R7.
3. **Three-way branch.** R4 needs every predicate recorded up front, so `b2 = (t < T(0))` is recorded even though the forward only tests it in the `else` arm. The two are equal in value because `t` is plain data and the comparison has no side effects.
4. **`x` is uniform.** It is the coefficient vector that every sample `t_i` reads, so it is classed as uniform rather than shared-scattered, and `shared = []`.
5. **Test layout.** The scalar harness treats every flat argument as differentiated and has no slot for an R7 scalar, so:
   - The flat argument list is `x_0 … x_{M-1}`, and `t` is fixed per run through a lambda capture, covering all three branch arms.
   - The test calls `aad::verify::v1/v2/v3` directly instead of using `AAD_VERIFY_ADJOINT`, the same way the existing `test_ring_fractions.cpp` does.
   - The branch depends only on `t`, so for fixed `t` the function is smooth in `x` and no point needs a 10h kink offset.
   - It covers M=5 and M=128, the size `bench/gradbench/aad/llsq.cpp` is compiled for.
   - The spec for M=128 is built by a helper function, because 128 domain entries can't reasonably be written out by hand.