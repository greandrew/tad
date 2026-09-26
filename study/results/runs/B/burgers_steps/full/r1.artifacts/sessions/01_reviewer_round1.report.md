## Review: burgers_steps_adj — APPROVE

**Do my own SSA and TBR conclusions match the adjoint?** Yes. I worked them out from the forward function before opening the adjoint, and the adjoint matches:
- **State:** `U[n][i]` holds the state after step n, (N+1)×M values, each assigned once.
- **Branch:** `b[n][i]` records the upwind decision from `.v`, following R4.
- **Wave speed:** `a` is used only in the predicate, so it is a plain `T` (R7) and never becomes an `ad<T>`.
- **Stored values:** `F[n][i]` is stored per step. `J[0..M]` is the running-sum chain, and `out` is assigned once.
- **Arguments:** `u0` is private, nothing is shared, and the registry's `shared = []` agrees.
- **Math:** only `+ − *`, all listed in `partials.md`.
- **Kink:** `u_i + u_{i+1} = 0` at any interface and step; ties go to the left state.
- **Aliasing:** does not apply, because the indices are loop counters, not parameters.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1/R2:** `U[n+1][i]`, `F[n][i]` (once per branch), `J[i+1]` and `out` are each assigned once. `u0` is only read. No left-hand side appears on its own right-hand side.
- **R3:** the reverse sweep mirrors the forward exactly.
  - The order is `out` ← J loop reversed ← `J[0]` ← for n = N−1…0: the update loop reversed, then the flux loop reversed ← `U[0]` loop reversed.
  - The expression text is identical at lines 20/64, 28/57, 30/59, 35/52, 40/46 and 42/44.
  - The same `b[n][i]` is reused in the reverse sweep, not re-evaluated.
- **R5:** fixed loops over the template parameters N and M, with per-step storage for the loop-carried state.
- **R7:** constants are `T(0.5)`, `T(0)`, and `T(burgers_lambda)` built from a `constexpr` scalar.
- **R8:** grepping for bare `ad<T>` on a right-hand side finds nothing; copies use `+u0[i]` and `+J[M]`.
- **R9:** no atomics, warp intrinsics or `#if`, and no `aad::shared` wrapping, which is correct since nothing is shared.
- **Signature:** `(ad<T> (&u0)[M], ad<T>& out)` with template `<int N, int M, class T>` follows DESIGN §4.
- **Body layout:** the TBR block, then the forward-sweep marker, then the reverse-sweep marker, and nothing else.

**Tests I ran** (`ctest -R adjoint_burgers_steps -V`: 883 assertions passed; `check_stale.py`: registry OK):

| Test | Cases covered | Result |
|---|---|---|
| V1 | N8M6 (9 pts), N8M6-neg (8), N2M6 (10), N1M2 (10), N1M1 (9) | max rel err 7.8e-11 |
| V2 | all 5 cases | max abs err 1.1e-15 |
| V3 | all 5 cases | ok |
| V4 | — | n/a: there is no CUDA build tree or device test for this function in this workspace |

**Test file check:**
- It includes `verify.hpp` and sets no tolerance of its own. I couldn't confirm that `verify.hpp` is unmodified, because git isn't available here.
- Both domains, [0.2, 1] and [−1, −0.2], stay within the stability bound |u| ≤ 1. With a one-signed start, the monotone scheme keeps every predicate at least 0.2 away from 0.
- I recomputed the hand-chosen mixed-sign V1 margins myself:
  - {0.8, 0.6, 0.4, −0.3, −0.5, −0.7}: min |a| = 0.05 at step 0 and 0.03125 at step 1.
  - {−0.6, −0.3, 0.2, 0.5, 0.7, 0.9}: min |a| = 0.05 and 0.04375.
  - All of these are well above 10h ≈ 6e-5.
- Both branches are covered: all-if, all-else, and mixed.
- Points sitting exactly on the kink (a = 0 everywhere, a = 0 at a single interface, the zero state) are used only for V2/V3, as the rules require.
- Both wrap-around cases are covered: M = 2 and M = 1 (where ip = im = i).
- No aliasing case is needed.

**Findings:**
1. `src/adjoint/burgers_steps_adj.hpp:11`, TBR format. This does not reject the adjoint, but it should be fixed.
   - **Problem:** the line ends with the prose item `no external state written, no snapshot`, which names no local or external state. It also lists `burgers_lambda` and `a`, which need nothing recorded.
   - **Fix:** `// TBR: U[n][i] stored per step (R5); b[n][i] recorded per step from .v (R4, R5); F[n][i] stored per step (R5); J[i] stored per iteration (R5)`

**Summary for reviewer_notes:** Mirror, R1–R9 and signature correct; V1 7.8e-11, V2 1.1e-15, V3 ok on N8M6 (± domains), N2M6 mixed-arm, N1M2, N1M1; kink margins checked by hand; minor format finding: TBR line has a trailing prose item and lists non-recorded `burgers_lambda`/`a`.