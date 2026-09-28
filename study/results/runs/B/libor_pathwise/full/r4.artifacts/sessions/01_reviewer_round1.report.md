## Review: libor_pathwise_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same structure:
- **Rates:** each step gets its own copy, `L[n][i]` = rate i after n steps. A rate's final value is `L[min(i,Nmat)][i]`, so the expiry section reads `L[Nmat][j]` and the discount reads `L[n][n]`. No frozen copies are needed.
- **Stored values:** the running sum is stored per step. `B`, `V[k][·]`, `P` and `D` are stored per iteration. The 15 branch results `b[k]` are recorded from `.v`.
- **Values copied instead of snapshotted:** the forward's alias `v = lam[...]` becomes the value copy `+lam[...]`. No external state is written, so nothing needs a snapshot.
- **ARGS:** `L0 uniform; lam uniform`. `Z` is a constant (R7) and gets no accumulation, and the registry's `shared = []` is correct.
- **Math:** `sqrt` is only applied to the constant δ, and `exp` has no kink. The only kinks are the 15 `V_k > 0` branches, and the domain needs 1+δL > 0.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok

- **R1:** I traced every read: each `L`, `sm`, `v`, `B`, `V`, `P` and `D` element is assigned exactly once before use, and the inputs are never assigned.
- **R3:** the reverse sweep is the exact mirror. Order is `y`, `D` reversed, `D[0]`, then `k` reversed (`P` inside `if (b[k])`, then `V` reversed, then `V[k][Nmat]`), then `P[0]`, `B` reversed, `B[Nmat]`, the path steps reversed with `i` going N-1…n+1 in the order L, sm, v, then `sm[n][n]`, and finally the `L0` copies. Every adjoint is complete before it is consumed.
- **R4:** each `b[k]` is recorded once from `.v` and never re-evaluated.
- **R5:** all loops are fixed; the trip count `len[k]` comes from the compile-time `k` and is recorded.
- **R8:** the grep hits are all expressions; there is no bare `ad<T>` on any right-hand side.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `aad::shared` tokens.
- **Signature:** matches DESIGN §4: `(ad<T>(&)[N], ad<T>(&)[N-1], const T(&)[Nmat], ad<T>& y)`.

**Tests (run by me, `ctest -R adjoint_libor_pathwise -V`, all passed):**

| Case | V1 max rel err (11 points) | V2 max abs err (condition factor 1) | V3 |
|---|---|---|---|
| Nmat 1 | 4.07e-14 | 8.9e-16 | ok |
| Nmat 4 | 5.85e-14 | 4.4e-15 | ok |
| Nmat 40 | 1.37e-13 | 4.9e-16 | ok |

- 11,589 assertions, 0 failed; `check_stale.py` reports the registry OK.
- The test includes `verify.hpp` and sets no tolerance of its own. The domains keep 1+δL > 0.
- The V1 hand points cover both branch arms: L0 = 0.05 is mixed, 0.08 has all 15 in the money, 0.03 has none.
- The V2/V3 point with lam = 0 puts the strike-0.05 swaptions exactly on V_k = 0, which exercises the tie (else) arm on a consistent path.
- No indices are parameters, so no aliasing case is needed.
- I could not diff `verify.hpp` because the directory is not a git repo; the test includes the shared harness rather than a local copy.

**Findings:**
1. `src/adjoint/libor_pathwise_adj.hpp:15` — TBR format finding (non-blocking). The last item, "no external state written, no snapshot", is prose, not a local or an external-state item. Fix: delete that item.

**Checked and accepted, not findings:**
- `B[Nmat] = T(1)`, `P[0]`, `D[0]`, `V[k][Nmat]` and `sm[n][n]` are `ad<T>` array elements that start from a literal constant. This is the loop-state form already used by verified adjoints (debye3, llsq_term, gmm_*, burgers_steps).
- `double strike[]` keeps the forward's own `double` constant and converts it with `T(strike[k])`, mirroring `S(strike)`. `eos_press` sets the precedent.
- The adjoint stores about 3·Nmat·(Nmat+40) `ad<T>` values, roughly 150 KB per thread at Nmat = 40. That matters for device stack size, not correctness.

**Summary for reviewer_notes:** Per-step SSA of the in-place rates and a correct mirror with the 15 recorded swaption branches; V1 ≤1.4e-13, V2 ≤4.4e-15, V3 ok for Nmat 1/4/40; one non-blocking TBR format fix (drop the prose item "no external state written, no snapshot").