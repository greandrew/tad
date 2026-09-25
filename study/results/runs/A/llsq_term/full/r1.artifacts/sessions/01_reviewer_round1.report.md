## Review: llsq_term_adj — APPROVE

**Independent SSA/TBR agree:** yes. My own derivation, done before opening the adjoint, matches it statement for statement:
- `s` (the sign of `t`) is a plain `T`, chosen by two flags computed from `t`.
- `p[M+1]` holds tʲ as plain `T`, stored per iteration because it is the partial with respect to `x[j]`.
- `r[M+1]` is `ad<T>` stored per iteration (R5). `r[M]` is needed by the return statement.
- No external state is written, so nothing is snapshotted.
- ARGS: `x` is uniform, which is right because every data point in the GradBench sum reads the same coefficient vector. `t` is data (R7) and is correctly not listed; the return output is correctly not listed.
- The signature `(ad<T> (&x)[M], T t, ad<T>& out)` follows DESIGN §4.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `s` is assigned once on each branch path. Each element of `r` and `p` is assigned once. The input `x` is never assigned, and `out` is assigned once.
- **R3:** the return statement and the loop body are mirrored with identical text. The loop runs from `M-1` down to 0, and `adj(r[0]) = s;` closes it. The plain-`T` lines (the `s` branch and the `p` update) correctly have no reverse counterpart.
- **R4:** the flags `b1` and `b2` are computed once from `t`. `t` is plain data, so no `.v` is involved.
- **R5:** the trip count is the template parameter `M`.
- **R7:** all literals are written `T(...)`.
- **R8:** the grep found lines 17, 20, 21, 27 and 29, and none is a violation. On lines 17 and 29 the right-hand side is the plain-`T` value `s`, not an `ad<T>` copy. On the other three it is an arithmetic expression.
- **R9:** the file contains no `atomic`, `__shfl`, `__sync` or `#if` tokens. The registry's `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Structure:** the body is exactly the TBR block, the forward sweep and the reverse sweep. The TBR and ARGS comments are one line each, name no inputs, and ARGS lists only `x`.

**Tests (run by me after `cmake --build`):** `ctest -R adjoint_llsq_term -V` passed 3 of 3 test cases and 940 of 940 assertions.
- **V1:** largest relative error 5.4e-11 (M=4, t=−0.35), against a 1e-6 limit.
- **V2:** largest absolute error 4.4e-16.
- **V3:** passed for all 7 specs.
- **Coverage:** every arm of the sign branch is exercised (t = 0.6, −0.35, 0), plus the grid ends t = ±1. M=1 covers the single-iteration loop.
- **Kinks and aliasing:** there are no kinks in the differentiated argument `x` (the only branch is on the data `t`), so the 10h rule doesn't apply. There are no index parameters, so no aliasing case is needed.
- **Harness:** the test includes `verify.hpp` and sets no tolerance of its own; `verify.hpp`'s tolerances match DESIGN §9.
- **Registry:** `check_stale.py` reports "registry OK".

**Findings:** none.

**Summary for reviewer_notes:** SSA/TBR independently confirmed (s and p[j] plain T; r[j] per-iteration ad, x uniform); R1–R9 clean; V1 ≤ 5.4e-11, V2 ≤ 4.4e-16, V3 ok on t ∈ {0.6, −0.35, 0, ±1}, M ∈ {4, 1}.

One command was blocked: an earlier directory listing was denied by the permission rules. It only duplicated reads I then did by absolute path, so nothing in the review depends on it.