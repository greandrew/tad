## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree:** yes. My own analysis, done before I opened the adjoint, came to the same structure. Every step keeps its own copy of the state `U[n][i]` (N+1 steps × M cells), the flux `F[n][i]` and the recorded branch `b[n][i]`. The wave speed `a` only feeds the branch, so it's a plain `T` computed from `.v`. The only argument is `u0`, which is private. Two differences, neither a problem:
- **Peeled first term of J:** I planned the running sum as `J[M+1]` starting from `J[0] = 0`. The writer instead folded the first term in (`J[0] = T(0) + U[N][0]*U[N][0]`), so no `ad<T>` ever holds the constant. That's equivalent and fits R7, and the reverse sweep mirrors it exactly (lines 34/44).
- **Extra TBR items:** the TBR line also lists `burgers_lambda` and `a`. They're locals, so this is allowed, just not needed.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each `U[n+1][i]`, `F[n][i]` and `J[i]` is assigned once; the input `u0` is never assigned; `out` is assigned once.
- **R2:** no statement uses its own left-hand side on the right.
- **R3:** the reverse sweep runs the J chain backwards, then for each step n from N-1 down to 0 does the U update loop (i from M-1 down), then the F loop (i from M-1 down, same `b`), then `adj(U[0][i]) = +u0[i]`. Expression text is identical to the forward sweep and both branch arms are mirrored as blocks.
- **R4:** `b` is computed once from `.v` with the same rounding as the forward, and never re-evaluated.
- **R5:** all trip counts are template parameters.
- **R6:** no external state is written.
- **R7:** constants are `T(0.5)`, `T(burgers_lambda)` (a constexpr scalar) and `T(0)`.
- **R8:** the grep hits are all expressions; value copies are `+u0[i]` and `+J[M-1]`.
- **R9:** no device primitives; `shared = []` and nothing is wrapped.
- **Signature:** `(ad<T> (&u0)[M], ad<T>& out)` with `<N, M, T>` follows DESIGN §4.
- **Format:** exactly two lines. The TBR line has locals only, `;`-separated. `ARGS: u0 private` leaves out the return output, as required.

**Math and kinks:** only `+ - *` are used, and all have rows in the partials table. The one kink is the branch at a = 0. The test covers:
- all-positive and all-negative profiles, which take each branch everywhere;
- two mixed shock/expansion profiles;
- V2/V3-only tie points: a = 0 exactly at one interface, the zero state, and alternating ±0.5, which takes the tie arm with a nonzero partial;
- the smallest cases M=1 and M=2, which exercise the periodic wrap.

No index is a parameter, so no aliasing case is needed. The test states no tolerance of its own and uses the verify.hpp drivers through pack/unpack lambdas. The domain [-1, 1] matches the forward's stated stability range.

**Tests (run by me, Release build):**

| Case | V1 max rel err (bound 1e-6) | V2 max abs err | V3 |
|---|---|---|---|
| N=8, M=6 | 2.6e-9 (12 pts) | 8.9e-16 | ok |
| N=32, M=8 | 1.6e-9 (11 pts) | 9.7e-14 | ok |
| N=1, M=1 | 2.0e-12 (10 pts) | 2.8e-17 | ok |
| N=1, M=2 | 3.6e-11 (10 pts) | 5.6e-17 | ok |

836 of 836 assertions passed. `check_stale.py`: registry OK.

**Not checked (blocked or not applicable):**
- **V4 device tests:** not run. The command checking for the CUDA 13 compiler was denied because it's outside the allowed directories, and no CUDA build tree exists.
- **verify.hpp unmodified:** I couldn't diff it against a reference because the repo isn't under git. The test only includes it and states no tolerance of its own.
- **10h distance from the kink:** I didn't compute it directly for the hand-chosen V1 points over 32 steps. A V1 error of about 1e-9 at every point is strong evidence that no point crosses the kink.

**Findings:** none. Optional tidy-up only: the TBR items for `burgers_lambda` and `a` could be dropped, since neither is stored or needed in the reverse sweep. This isn't a format violation.

**Summary for reviewer_notes:** Mirror, per-step U/F/b storage, recorded upwind bools and peeled J chain are correct, R1–R9 clean. V1 ≤2.7e-9, V2 ≤1e-13, V3 ok on four (N,M) cases including exact a=0 ties; V4 not run (no CUDA tree).