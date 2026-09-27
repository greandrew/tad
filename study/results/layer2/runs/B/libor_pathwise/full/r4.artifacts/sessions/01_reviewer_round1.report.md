## Review: libor_pathwise_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote my own analysis from the forward alone before opening the adjoint, and it matches on every point:
- **SSA:**
  - Rates are stored per step as `L[n][i]`. The frozen rate is `L[n][n]` for n < Nmat and `L[Nmat][j]` for j ≥ Nmat.
  - `sum`, `B`, `V[k][m]`, `payoff` and `disc` are each a chain with one stored element per iteration, and each `payoff` step has two arms.
  - Each swaption's branch is recorded as `b[k]`, computed from `.v`.
- **TBR:** all of the above are stored per iteration. There is no external state, so nothing needs a snapshot.
- **ARGS:** `L0` and `lam` are uniform (every path reads the same calibration values). `Z` is not differentiated and keeps its plain `T` type. The registry has `shared = []`.
- **Math:** `sqrt` is only applied to a constant, and `exp` has no domain note in `partials.md`. The one kink is the source-level `V_k > 0` test.

The writer's one difference is harmless: it stores `v[n][i] = +lam[i-n-1]` as a value copy and mirrors it with `adj(v[n][i]) = +lam[...]`. That's correct but uses more storage than reading `lam` directly.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **R3:** the reverse sweep mirrors the forward exactly. The inner loop body reverses (L, sum, v), each loop's constant initialiser comes after its reversed loop, and the loops run from `N-1` down to `n+1`, then `n-1` down to 0.
- **R4:** the reverse sweep reuses the recorded `b[k]` and never re-evaluates the test.
- **R5:** every trip count is fixed (`Nmat`, `N`, and `len[k]` depends only on k).
- **R8:** the grep hits are all compound expressions, not bare copies.
- **R9:** there are no atomics, device intrinsics, `#if`, or `aad::shared`.
- The signature mapping and argument order follow DESIGN §4.
- Accumulator arrays start from constant `ad<T>` values (`sum[n][n] = T(0)`, `B[Nmat] = T(1)`). Verified adjoints such as gmm_loglik, llsq_term and burgers_steps use the same pattern, so I did not flag it.

**Tests (run by me):** `adjoint_libor_pathwise` passed, 8706 assertions, for both Nmat = 4 and the paper's Nmat = 40.
- **V1:** max relative error 2.67e-10 (Nmat 4) and 4.88e-10 (Nmat 40), 11 points each.
- **V2:** max absolute error 7.1e-15 and 3.6e-15.
- **V3:** ok for both.
- `check_stale.py`: registry OK.
- The harness tolerances (1e-6 / 1e-12 / 1e-14) match DESIGN §9, and the test sets none of its own. There is no git repo here, so I could not diff `verify.hpp` against a reference.
- The hand-chosen points cover both arms of `V_k > 0`. At "above" the smallest |V_k| is about 4.9e-4 by my own calculation, far more than an FD step can move V_k, so the ≥10h rule holds. "On kink" is used for V2/V3 only. No aliasing case is needed because the indices are compile-time.
- **Not run:** V4 (device). I didn't configure a CUDA tree. A combined build-and-test command was also refused because this session can't approve shell operators; I re-ran the steps as separate commands.

**Findings:**
1. `src/adjoint/libor_pathwise_adj.hpp:12`, TBR format: the last item, "no external state written, no snapshot", is prose rather than a local or an external-state item. **Fix:** drop that item. The line is otherwise fine (two lines, locals only, ARGS in signature order without `out`). This does not block approval.
2. Minor, test (`tests/adjoint/test_libor_pathwise.cpp:72-77`): the hand-chosen points use `lam = 0`, outside the declared `lam` domain [0.1, 0.3]. The function is valid there and the step size h comes from the domain size, so the test is still sound. **Fix (optional):** widen the declared domain to [0, 0.3], or leave a comment explaining the choice.

**Summary for reviewer_notes:** APPROVE — the SSA of the per-step rates `L[n][i]` (frozen `L[n][n]`) and the recorded branches `b[k]` mirror the forward exactly and follow R1–R9. V1 ≤ 4.9e-10, V2 ≤ 7.1e-15 and V3 pass for Nmat = 4 and 40, and ARGS are `L0`/`lam` uniform. One format finding: the last TBR item is prose.