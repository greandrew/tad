## Review: lorenz_rk4_adj — APPROVE

**Independent SSA/TBR agree:** yes, with one classification difference. My SSA before opening the adjoint matches the code:
- `x[N+1]`, `y[N+1]`, `z[N+1]` are the loop state, starting from `+x0`, `+y0`, `+z0`.
- Each iteration stores its own `k1x…k4z[n]` and `x2…z4[n]`.
- `h` is a plain `T` (R7).
- `w = T(0.01) * x[N]` is a separate SSA local, so the composite call is `bw = ba_weight(w.v)` ↔ `ba_weight_adj(w, bw)`.
- Then `out = z[N] * bw`.
- TBR matches: per-iteration storage for the products; `w` and `bw` live; nothing external, so no snapshots.
- The only math is arithmetic plus the pure call `ba_weight` (`1 − w²`). There are no kinks and no domain limits, so no kink points are needed.

The difference: ARGS has σ, ρ, β as `uniform` where I had `private`. Both are valid under DESIGN §8 ("a constant being calibrated" fits the Lorenz parameters). Neither class wraps the argument, and `shared = []`, so the code is the same either way.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** inputs are never assigned and `out` is assigned once. `ba_weight_adj` writes `bw.v` again with the same value, which is the normal recompute inside a composite call.
- **R3:** I compared all 24 loop statements one by one. Each reverse statement has the same text as its forward statement, in exact reverse order (z+, y+, x+, k4z … k1x). The tail (out, `ba_weight_adj`, w) and the prologue (z0, y0, x0) are mirrored too.
- **R5:** a fixed loop with template trip count `N`, run backwards from `N-1` to 0, with no exit test.
- **R7:** constants are `T(0.5)`, `T(2)`, `T(6)` and `T(0.01)`, and `h` is `const T`.
- **R8:** no bare `ad<T>` on any right-hand side.
- **R9:** no atomic, `__shfl`, `__sync`, `#if` or `shared` tokens.
- **Signature:** six `ad<T>&` inputs in forward order, then the trailing `out` (§4).
- **Body:** only the TBR block, `// ---- forward sweep ----` and `// ---- reverse sweep ----`.
- **TBR/ARGS format:** exactly two lines, no inputs on the TBR line, ARGS in signature order and `out` not listed. The statement numbers match my count (h = stmt 4, w = 29, bw = 30).

**Tests (run by me):** `cmake --build build -j`, then `ctest -R adjoint_lorenz_rk4 -V`: 9/9 cases and 1012 assertions passed.

| Spec | V1 max rel err | V2 max abs err (condition factor) | V3 |
|---|---|---|---|
| N=32 | 8.07e-7 | 1.69e-14 (cf 1) | ok |
| N=1 | 7.6e-14 | 2.2e-16 | ok |
| B2 points, N=32 | 6.3e-8 | 1.4e-14 | ok |
| B2 points, N=1 | 4.7e-13 | 5.9e-17 | ok |

- `check_stale.py` reports "registry OK".
- I did not run V4: no CUDA tree was in scope.
- The test includes `verify.hpp` and sets no tolerance of its own. The domain is the chaotic regime, which is valid. No aliasing case is needed because there are no index parameters.

**Two things were blocked.** The permission system denied two compound Bash commands and there was no way to approve them, so I worked around them:
- The R8/R9 grep and scripted mirror diff: I did those checks by reading the code instead.
- The combined configure+build+test command: I ran the build and the test as separate commands instead.

**Findings:** none against the adjoint.

Outside the adjoint, the forward's doc comment no longer matches the code: `src/forward/tierB/lorenz_rk4.hpp:9-12` and `:21` still say the function returns "the final z". It now returns `z · ba_weight(0.01·x)`. The fix is to update the `@brief`/`@return` above the BEGIN marker, which leaves the hash unchanged. This does not affect the verdict.

**Summary for reviewer_notes:** M7 composite ba_weight(0.01 x_N) tail mirrored correctly (w SSA local, ba_weight_adj at mirrored position); independent SSA/TBR agree (σ,ρ,β uniform vs my private: no code effect); R1–R9 and TBR/ARGS format clean; V1 8.1e-7 / V2 1.7e-14 / V3 ok (N=32, N=1, B2 points); forward doc still says "returns final z".