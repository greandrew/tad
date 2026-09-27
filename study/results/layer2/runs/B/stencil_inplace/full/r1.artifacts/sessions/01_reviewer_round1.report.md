## Review: stencil_inplace_adj — APPROVE

The adjoint follows every rule and all three verification tests pass on the three grid sizes I ran. I found no rule violations and no format findings; there are two minor, non-blocking observations below.

**Does my own analysis agree with the adjoint?** Yes. I did my analysis from the forward function before opening the adjoint:
- **Values and storage:** the grid `u` is an in-out array. It is snapshotted into `U[0][k]`, stored per sweep as `U[s+1][k]`, and written once at the end with `u[k] = +U[K][k]`.
- **Neighbours:** west and south read this sweep's values (`U[s+1]`), east and north read the previous sweep's (`U[s]`), and edge cells read the boundary arrays. `h2` is a plain `T` constant.
- **What must be kept for the reverse sweep:** the update is linear with constant partials (0.25 and −0.25·h2), so no values are needed. Only the storage that the single-assignment rule forces is kept (R5/R6).
- **Math functions:** none, so there are no kinks. Indices are not parameters, so no aliasing case is needed.
- **Argument classes:** all private, which matches the registry's empty `shared` list.

One difference in style, not correctness: the writer kept the forward's neighbour locals `uw/ue/us/un` as per-iteration stored locals, each set in an `if`/`else` on a stored bool. I would have used them directly inside the update expression. Both are correct.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** every `U`, `uw…un` and bool element is assigned once per path; inputs are never assigned; `u[k]` is written once (line 46).
- **R3:** the reverse sweep is an exact mirror. It consumes the seeds (line 50), then mirrors the update and each neighbour copy in reverse order (lines 56–60) with loops `s`, `r`, `c` reversed, then writes the pre-state adjoint (line 65).
- **R4:** the four predicates are index tests on loop integers, not values. They are recorded once (lines 33–39) and reused in reverse, never re-evaluated.
- **R5:** the fixed form is used, with `ad<T> U[K+1][n*n]` and per-iteration arrays.
- **R6:** `u[k]` appears on a right-hand side only in its snapshot (line 27) and that line's mirror (line 65).
- **R7:** `T(0.25)`, `T(1)` and a plain-`T` `h2` are used.
- **R8:** every value copy is written `+x`; there is no bare `ad<T>` on any right-hand side.
- **R9:** no device primitives and no `aad::shared`, consistent with `shared = []`.
- **Signature:** matches DESIGN §4 (`template <int K, int n, class T>`, six array arguments in forward order).
- **Body layout:** exactly the two comment lines, then `// ---- forward sweep ----`, then `// ---- reverse sweep ----`.
- **ARGS line:** lists all six arguments in signature order; there is no scalar return output.

**Tests (as run by me, after a full rebuild):**
- **Setup:** the test includes `verify.hpp`, which is dated Sep 23 and so predates this session, and states no tolerance of its own. Domains are u and the edges in [−1, 1] and f in [−10, 10]; the function has no domain constraints. Hand-chosen points are a boundary-only problem, a checkerboard Poisson problem, and zero.
- **Cases:** K3/n3, K2/n4 and K1/n1. The first two exercise every select arm, including cells whose neighbours are all interior; the last reads every neighbour from the boundary.
- **V1:** maximum relative error 1.99e-11 (K3 n3), 1.38e-11 (K2 n4), 6.88e-12 (K1 n1).
- **V2:** maximum absolute error 2.2e-16, 3.3e-16, 1.1e-16.
- **V3:** ok for all three cases.
- **Totals:** 12321 of 12321 assertions passed.

**Findings:** none that reject.
1. Minor, `src/adjoint/stencil_inplace_adj.hpp:13`: the last TBR item ("u[k] in-out slots, read only in their snapshot and written once") repeats the `U[0][k]` snapshot item. It is inside a `;`-separated item, so it is not a format violation. Trimming it is optional.
2. Minor, `src/adjoint/stencil_inplace_adj.hpp:17–25`: storing `uw/ue/us/un` and four bool arrays per iteration costs about 5·K·n² `ad<T>` plus 4·K·n² bools on the stack. None of it is needed for derivatives, since the partials are constant and the selects depend only on indices. It is allowed by R1/R5, but it may matter for device stack size at larger K and n.

**Summary for reviewer_notes:** Snapshot, per-sweep storage and single-write in-out form are correct, the mirror is exact, and the index selects are recorded; V1 ≤ 2e-11, V2 ≤ 3.3e-16 and V3 ok on K3n3, K2n4 and K1n1; no rule violations (TBR line slightly redundant, per-iteration neighbour storage not needed for derivatives).