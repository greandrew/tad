## Review: burgers_steps_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived: `u[0][i] = +u0[i]`; per step, a bool `b[n][i]` recorded from `.v` (the wave speed `a` only feeds the predicate, so it is not an `ad<T>`); `F[n][i]` in the then or else arm; `u[n+1][i] = u[n][i] − λ·(F[n][i] − F[n][im])`; then the J sum stored per iteration. `u` and `F` are stored per step and `b` is recorded per step. Nothing external is written, so no snapshot. ARGS: `u0` private, nothing shared. The only operations are `+ − *`, so no partials.md notes apply. The one kink is at `u_i + u_{i+1} = 0`. The adjoint matches all of this, with two differences:
- It peels the zero off the J sum: `J[0] = u*u` instead of `J[0] = T(0)` followed by `J[1] = J[0] + u*u`. The result is bitwise identical, because `0 + x*x == x*x` when `x*x ≥ +0`.
- It declares the step size as a `constexpr double burgers_lambda` local, the same way the forward does.

**Rules:** R1 ok · R2 ok · R3 ok (update loop reversed before the flux loop in each step, steps run `N−1 … 0`, same text on both sides, `adj()` on the left) · R4 ok (`b[n][i]` is computed from `.v` and never re-evaluated) · R5 ok (fixed template trip counts, stored per step, reverse loops count down) · R6 n/a · R7 ok · R8 ok (the grep hits are only `int` loop counters) · R9 ok (no hits, `shared = []`, nothing wrapped in `aad::shared`). The signature `<int N, int M, class T>(ad<T> (&u0)[M], ad<T>& out)` follows DESIGN §4.

**Tests:** I ran them myself: `cmake --build build` then `ctest -R adjoint_burgers_steps -V`.
- **V1 max relative error:** 2.40e-11 (N8 M6 right-moving), 1.18e-11 (N8 M6 left-moving), 1.51e-11 (N1 M3), 2.02e-15 (N1 M1).
- **V2 max absolute error:** ≤ 5.6e-16 on every spec, condition factor 1.
- **V3:** ok on all 4 specs.
- **Totals:** 820/820 assertions pass. `check_stale.py`: registry OK.
- **Test contents:** the test includes `verify.hpp` and sets no tolerance of its own. Both flux branches are hand-picked in V1 (N1 M3, every |a| ≥ 0.1, far more than 10h ≈ 6e-5). Exact ties at a = 0 are in V2/V3. The index expressions depend only on the loop variables, so no aliasing case is needed.

**Findings** (none of them block approval):
1. **Format finding** — `src/adjoint/burgers_steps_adj.hpp:11`, TBR line.
   - `burgers_lambda (stmt 0) constexpr scalar, live (R7)` is a constant, not something to record, and has prose added.
   - `J[i] (stmts 5-6) live` describes a value carried through a loop.
   - Fix: `// TBR: u[n][i] stored per step (R5); b[n][i] recorded per step from .v (R4, R5); F[n][i] stored per step (R5); J[i] stored per iteration (R5)`.
2. **Style, bitwise-equivalent** — `burgers_steps_adj.hpp:5, 33–43`.
   - The peeled sum departs from the form in the verified adjoints `gmm_beta_adj.hpp:21/43` and `gmm_loglik_adj.hpp:40/53`, which keep `acc[0] = T(0)` mirrored by `adj(acc[0]) = T(0)`.
   - The comment's R7 reason ("no ad<T> holds the constant 0") conflicts with that precedent.
   - Suggested fix at the next re-derivation: `ad<T> J[M + 1]; J[0] = T(0);` and a matching `adj(J[0]) = T(0);`.
3. **Edge case** — `burgers_steps_adj.hpp:16–17`.
   - `F[N][M]` and `b[N][M]` are zero-length arrays when N = 0, so `burgers_steps_adj<0, M>` does not compile, although the forward accepts N = 0.
   - It is documented only in the line 5 comment. Accept it as a precondition, or give the arrays size `N > 0 ? N : 1`.
4. **Informational, test** — `test_burgers_steps.cpp:91`.
   - `spec_13` declares domain `[0.1, 1]` while all its hand points have mixed signs.
   - This is harmless: the domain only controls the random points (kept same-sign, away from the kink) and the finite-difference step scale (1 either way).
   - Mixed-sign N=8 data is checked only in V2/V3. That is acceptable because the N=1 V1 cases cover both branches.

I could not confirm that `verify.hpp` is unmodified by comparing file timestamps: the listing was blocked by the permission system because this session has no approval prompt. I confirmed only that the test includes it and states no tolerance of its own.

**Summary for reviewer_notes:** SSA/TBR independently confirmed, R1–R9 clean, V1 ≤ 2.4e-11 / V2 ≤ 5.6e-16 / V3 ok on N8M6 (both directions), N1M3 (both branches by hand), N1M1; minor: TBR line format, peeled J accumulator differs from the `acc[0]=T(0)` precedent, N ≥ 1 needed to compile.