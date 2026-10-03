## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree:** yes. My SSA from the forward alone was:
- `u[0][i] = +u0[i]`
- `b[n][i]` recorded from `.v` as `T(0.5)*(u[n][i].v+u[n][ip].v) >= T(0)`
- `F[n][i]` taken from the arm `b` selects
- `u[n+1][i] = u[n][i] - T(λ)*(F[n][i]-F[n][im])`
- J built from per-index partial sums, then `out = +J`

The multiplications need `u[n][·]`, so `u` is stored for every step and cell. `F` and `b` are also stored per step and cell. `a` is a predicate-only value, so it stays non-differentiated (R7). There is one argument, `u0`, and it is private. No functions from partials.md are used. The only kink is `a = 0` at any interface in any step.

The adjoint differs from my SSA in one way: it peels the first term of J (`J[0] = u[N][0]*u[N][0]`) instead of starting from `S(0)`. The value is the same (`0 + x == x`, and `u*u ≥ 0`), and it avoids an `ad<T>` holding a constant. That is acceptable.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **Body shape:** only the TBR/ARGS lines and the two sweep markers, nothing else.
- **R1 and R2:** every `u[n+1][i]`, `F[n][i]`, `J[i]` and `out` is assigned once per path, and `u0` is never assigned. No left-hand side appears on its own right-hand side (`u[n+1]` vs `u[n]`, `J[i]` vs `J[i-1]`).
- **R3:** the reverse sweep mirrors the forward exactly:

  | Forward line | Reverse line |
  |---|---|
  | 20 | 51 |
  | 25 | 47 |
  | 28 | 44 |
  | 31 | 41 |
  | 33 | 39 |
  | 35 | 37 |

  The expression text is identical and the order is reversed. Inside each step, the reverse runs the `u`-update loop before the flux loop, and both loops run `M-1…0`. The step loop runs `N-1…0`.
- **R4:** each `b[n][i]` is computed once from `.v` (line 24) and reused in the reverse sweep, never re-evaluated.
- **R5:** the trip counts are the template parameters `N` and `M`, with per-step storage.
- **R7:** constants are `T(0.5)` and `T(burgers_lambda)`. `burgers_lambda` is a `constexpr` scalar, which DESIGN §8 permits.
- **R8:** the greps for bare `ad<T>` on a right-hand side find nothing. The only value copies are `+u0[i]` and `+J[M-1]`.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens. The registry's `shared = []`, so no argument should be wrapped, and none is.
- **Signature:** `<N, M, T>` with `ad<T> (&u0)[M]` followed by the trailing `ad<T>& out`, which matches DESIGN §4.
- **TBR/ARGS format:** exactly two lines. The TBR line names no inputs, and the ARGS line (`u0 private`) omits the scalar output as it should.

**Tests** (run by me: `ctest -R adjoint_burgers_steps`, 986/986 assertions passed; `tools/check_stale.py` reports "registry OK"):

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| positive `<8,8>` | 3.0e-12 | 6.7e-16 | ok |
| negative `<8,8>` | 4.3e-12 | 8.9e-16 | ok |
| mixed `<2,4>` | 1.7e-11 | 2.2e-16 | ok |
| two `<1,2>` | 4.7e-12 | 1.7e-16 | ok |
| one `<2,1>` | 1.0e-15 | 1.1e-16 | ok |

V2 ran with condition factor 1 in every case.

The test harness checks out:
- The test includes `verify.hpp` and sets no tolerance of its own.
- I re-derived the claim that the mixed domain keeps min|a| ≥ 0.08 in step 1: the tightest interface is (2,3), where u2'+u3' ≤ −0.16. The positive and negative domains stay monotone at CFL 0.5.
- V1 has hand-chosen points on both arms, plus points either side of `a = 0` at about ±2.5e-4. That is about 83h along u0 and 275h along u3, so the ≥ 10h requirement holds.
- V2 and V3 include points exactly on the kink.
- The one- and two-cell cases cover `ip == im`. Indices are not parameters, so no aliasing case is needed.
- I could not hash `verify.hpp` myself: that shell command was blocked in this session. Its header says the writer never edits it.

**Findings:** none. One optional nit, which does not block approval: the TBR item `burgers_lambda constexpr (R7)` names a compile-time constant rather than a recorded value. It is harmless noise and could be dropped.

**Summary for reviewer_notes:** APPROVE: exact mirror with per-step u/F/b storage and J[0] peeled (no ad<T> constant); V1 ≤ 1.7e-11 incl. ±2.5e-4 near-kink points, V2 ≤ 8.9e-16, V3 ok on 5 cases.