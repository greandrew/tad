## Review: stencil_inplace_adj — APPROVE

**Do my SSA/TBR independently agree:** yes. The one difference is that the writer adds per-iteration value copies `uw/ue/us/un[s][k]` and records the index-only neighbour choices in `bw/be/bs/bn[s][k]`. My plan put the neighbour directly into the update expression. Both are valid under R4/R8. The core matches mine:
- **Storage:** `U[K+1][n*n]` (the grid after each sweep), with snapshot `U[0][k] = +u[k]` and the single write-back `u[k] = +U[K][k]`.
- **Neighbours:** west/south read `U[s+1]` (already updated this sweep) and east/north read `U[s]`.
- **Constant:** `h2` is a plain `T` (R7).
- **TBR:** every partial is a constant (0.25 and −0.25·h2), so no values are strictly needed. Storing one copy of the grid per sweep is still required by R1.
- **ARGS:** every argument is private and nothing is shared, which matches the registry's `shared = []`.
- **Math functions:** none (only `+ - *`), so there are no rows to check in `partials.md`, no kinks and no domain limits. No index is a function parameter, so no aliasing case is needed.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** each `U[s][k]`, `uw…un[s][k]` and `bw…bn[s][k]` is assigned once; inputs are never assigned; each `u[k]` is written once at `:45`.
- **R2:** no statement's left-hand side appears on its own right-hand side (`uw` reads `U[s+1][k-1]`, never `[k]`).
- **R3:** the reverse sweep is an exact mirror:
  - The expression text matches line for line: `:40↔:54`, `:39↔:55`, `:37↔:56`, `:35↔:57`, `:33↔:58`, `:45↔:49`, `:27↔:63`.
  - Loops run `K-1…0`, `n-1…0`, `n-1…0` and `n²-1…0`.
  - Each `U[·][j]` gets all its adjoint contributions before its own reverse statement runs.
- **R4:** the neighbour choices are recorded bools, set from the loop indices only (no `.v` involved) and never re-evaluated.
- **R5:** all loop counts are fixed template parameters.
- **R6:** `u[k]` appears on a right-hand side only in its snapshot and that snapshot's mirror.
- **R7:** constants are written `T(1)` and `T(0.25)`.
- **R8:** the grep for a bare `ad<T>` on a right-hand side found nothing.
- **R9:** the grep for `atomic`, `__shfl`, `__sync`, `#if`, `shared` found nothing.
- **Signature:** `<int K, int n, class T>` in the forward's order, with each array as `ad<T>(&)[N]` in place.

**Tests (as I ran them):**
- **V1** max rel err: 2.27e-11 (K3 n3), 2.06e-11 (K2 n4), 6.87e-12 (K1 n1).
- **V2** max abs err: 2.2e-16, 3.3e-16, 1.1e-16.
- **V3** ok in all three cases.
- 12150 of 12150 assertions passed; `check_stale.py` reports "registry OK".
- **V4** (device) not run: no CUDA tree was configured.
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. The domain is unconstrained, which is right for an affine function. The n=1 case covers the boundary arm of all four neighbour choices, and n=3 and n=4 cover the interior arms. The hand-chosen points are a Dirichlet problem and a mixed boundary state.
- **Not checked:** I could not confirm `verify.hpp` is unmodified. My cross-tree hash comparison was blocked because it needed an approval this session can't grant. The local sha256 is `c47eefa0…96bc`; the main agent could compare it against the reference.

**Findings:**
1. `src/adjoint/stencil_inplace_adj.hpp:13` — **format finding** (TBR block format; does not reject on its own). Two TBR items carry prose beyond the item form:
   - `h2 (stmt 1) plain T, live (R7)`
   - `u[k] snapshotted into U[0][k] before update (R6), written once (stmt 8)` — the "stmt 8" number also doesn't correspond to any clear statement count.

   Fix: use plain items, e.g. `h2 (stmt 1) live; u[k] snapshotted before update (R6); U[s][k] stored per sweep (R5); …`.
2. Advisory, not a rule violation: stack use is (5K+1)·n² `ad<T>` plus 4K·n² bools, against the (K+1)·n² that SSA strictly needs. The neighbour choices depend only on indices, so recording them per iteration is redundant but correct. This matters only for device instantiations with large K or n.

**Summary for reviewer_notes:** Approved: exact canonical mirror of per-sweep SSA grid U[K+1][n*n] with R6 snapshot/write-back and index-only recorded selects, V1/V2/V3 pass (K3n3, K2n4, K1n1), V4 not run; minor TBR-line format prose.