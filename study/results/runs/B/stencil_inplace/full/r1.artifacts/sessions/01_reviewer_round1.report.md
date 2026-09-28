## Review: stencil_inplace_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint, I derived the same structure from the forward:
- The in-out grid is copied into `U[0][k] = +u[k]` before any update (R6).
- Each sweep writes new locals `U[s+1][k] = T(0.25)*(W+E+S+N - h2*f[k])`. West and south neighbours come from `U[s+1]`, east and north from `U[s]`, and cells on the edge read the boundary arrays.
- `u[k]` is written once at the end, `h2` is a plain `T` (R7), and the loops are fixed.
- Every statement is linear, so no partial needs a stored value; the storage is there only because R1/R6 require it.
- No math functions are used, so there are no partials.md rows and no kinks.
- All arguments are private, which matches `shared = []`.

The one difference is that the writer also stores the neighbour picks as locals `uw/ue/us/un[s][k]`. That is allowed, but it is extra storage the TBR analysis doesn't need (4·K·n² `ad<T>`).

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R3:** the reverse sweep is the exact mirror. The write-back loop is reversed first, then the per-cell order `U`, `un`, `us`, `ue`, `uw` inside reversed `s`/`r`/`c` loops, then the snapshot is mirrored last. Each `adj()` is only reached after every statement that reads that value has been reversed.
- **R4 n/a:** the predicates `c>0`, `c<n-1`, `r>0`, `r<n-1` depend only on loop indices. They are control conditions like loop bounds, not value branches, so checking them again in the reverse sweep is sound.
- **R6:** `u[k]` appears on a right-hand side only in its snapshot (line 24) and that snapshot's mirror (line 58).
- **R8:** every value copy uses `+x`.
- **R9:** no atomics or `#if`, and no `aad::shared`, which is consistent with `shared = []`.
- **Signature:** the argument order `(u, west, east, south, north, f)` and the template order `<K, n, T>` match the forward. The adjoint is `AAD_HD` like the forward.
- **ARGS line:** it lists all six arguments in signature order, all private, and has no scalar output.

**Tests (run by me after building the tree):**
- **V1** max relative error: 7.97e-15 (K3 n3), 5.94e-15 (K2 n4), 6.40e-15 (K4 n2), 2.25e-15 (K1 n1).
- **V2** max absolute error: 2.2e-16, 5.0e-16, 1.1e-16, 5.6e-17, condition factor 1 in every case.
- **V3:** ok for all four cases.
- 14432 of 14432 assertions passed, and `check_stale.py` reports "registry OK".
- The test includes `verify.hpp` and sets no tolerance of its own. With no git history here, I couldn't diff `verify.hpp` against a baseline.
- The domains are fine for a linear function. There are no kinks, and indices aren't parameters, so no aliasing case is needed.
- The hand-chosen points are the zero state, the sweep's fixed point and a checkerboard. The smallest case, K1 n1, puts every neighbour on the boundary.
- V4 was not run: no device tree.

**Blocked commands:** two bash commands were denied (no approval is available in this session): a registry grep that used `cd`, and a combined grep/stale-check that used a shell variable. They weren't needed: I read the registry entry with an absolute-path grep, did the R8/R9 checks by reading all 60 lines of the adjoint, and ran the stale check on its own.

**Findings:**
1. **Format finding** at `src/adjoint/stencil_inplace_adj.hpp:14` (TBR block format). The item "all statements linear, no partial reads a value" is a comment, not a local or external state. The item "u[k] in-out slots, read only in their snapshot and written once" repeats the snapshot item. **Fix:** make the line `// TBR: h2 R7 constant; U[0][k] snapshot of u[k] before its update (R6); U[s][k] stored per sweep (R5); uw[s][k], ue[s][k], us[s][k], un[s][k] stored per sweep (R5)`. This does not by itself reject.
2. **Note, not a rule violation:** the neighbour locals `uw/ue/us/un` could be dropped by putting the neighbour choice directly in the update expression. That would save 4·K·n² `ad<T>` of stack, which matters on device for larger `K` and `n`. No change is required.

**Summary for reviewer_notes:** Correct mirror of the in-place Gauss–Seidel stencil (snapshot U[0], per-sweep U[s], one write-back), rules R1–R9 ok, V1 ≤ 8e-15, V2 ≤ 5e-16, V3 ok on four (K,n) cases; one format finding: the TBR line has a comment item that names no local.