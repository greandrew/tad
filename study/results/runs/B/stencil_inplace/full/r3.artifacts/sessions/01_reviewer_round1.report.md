## Review: stencil_inplace_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived this from the forward alone: per-sweep SSA storage `U[K+1][n*n]`, then `U[0][k] = +u[k]` as the snapshot, then `U[s+1][k]` reading west/south neighbours from `U[s+1]` and east/north from `U[s]` or a boundary, then `u[k] = +U[K][k]` written once. `h2` is a plain `T`, and every argument is private (the registry's `shared` list is `[]`). The function is linear, so all partials are constants and nothing is needed for the partials themselves; the per-iteration storage is there only because R1 and R6 require it. The writer made the neighbour selects SSA locals `uw/ue/us/un[s][k] = +…` under recorded bools, where I would have left them to be inlined per branch; both are valid. The pre-state of `u[0]` is never read, so its adjoint on exit is 0, and the in-out form handles that.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R3:** each reverse statement has the same text as its forward statement. The per-cell order is U, un, us, ue, uw, which mirrors bw/uw…bn/un/U. The s, r and c loops each run backwards, and the snapshot and write-back loops are mirrored.
- **R4:** the predicates test loop indices only, not values. They are recorded once in `bw/be/bs/bn` and never re-evaluated.
- **R5:** K and n are template-constant trip counts, with storage per sweep and per cell.
- **R6:** `u[k]` appears on a RHS only in the snapshot (line 26) and its mirror (line 64).
- **R8 and R9:** the greps for `= [a-z_]*;` and `= [a-z_]*\[` found nothing, and neither did the grep for `atomic`, `__shfl`, `__sync`, `#if` and `shared`.
- **Signature:** matches DESIGN §4. It is `<int K, int n, class T>`, with every array parameter as `ad<T>(&)[N]` in forward order.
- **TBR/ARGS format:** exactly two lines. The TBR line names locals and external state (`u` as in-out) and no pure inputs. The ARGS line lists all six arguments in signature order, all private, and there is no scalar return.

**Tests (run by me):**
- The test includes `verify.hpp` and sets no tolerance of its own.
- The domain is u and boundaries in [-1, 1], f in [-5, 5], which fits an unconstrained linear map.
- There are no kinks and no math functions, so no partials.md rows or kink points are needed. Indices are not parameters, so no aliasing case is needed.
- Instantiations are K1/n1 (only the boundary arms), K3/n3 and K5/n4 (both arms).

| Check | K1 n1 | K3 n3 | K5 n4 |
|---|---|---|---|
| V1 max rel err (9 points) | 2.25e-15 | 5.94e-15 | 6.01e-15 |
| V2 max abs err (condition factor 1) | 5.6e-17 | 2.2e-16 | 1.1e-16 |
| V3 | ok | ok | ok |

11106 of 11106 assertions passed, and `check_stale.py` reports "registry OK". V4 (device) was not run because the reviewer protocol only asks for `verify-adjoint` on host.

**Findings:** none that block approval.
1. `src/adjoint/stencil_inplace_adj.hpp:17-24`: with `K = 0`, the arrays `bool bw[K][n*n]` and `ad<T> uw[K][n*n]` have size zero. That is a GNU extension and would fail a `-pedantic` build. The canonical fixed-loop form has the same property, no test uses K=0, and no rule covers it. If K=0 ever matters, the fix is a `static_assert(K >= 1)` in the forward or sizing the arrays `K > 0 ? K : 1`.

**Not checked:** I couldn't confirm that `verify.hpp` is unmodified. The directory isn't a git repo, and my attempt to compare file timestamps needed approval and was denied. Its tolerances are hard-coded ("fixed by §9, not test-settable"), and the test only calls its drivers.

**Summary for reviewer_notes:** Per-sweep SSA in-out form (U[0] snapshot, U[K] write-back) with index-selected neighbours recorded per iteration mirrors the forward exactly; R1–R9 clean, all args private; V1 ≤6e-15, V2 ≤2.2e-16, V3 ok at K1n1/K3n3/K5n4.