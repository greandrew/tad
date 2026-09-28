## Review: stencil_inplace_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived a snapshot `U[0][k] = +u[k]`, one SSA layer `U[s+1][k]` per sweep, and a single write-back `u[k] = +U[K][k]`. West and south neighbours come from layer s+1 (or the boundary); east and north come from layer s (or the boundary). The statement is linear, so no partial needs a stored value. But every version of every cell needs its own adjoint slot, so storage is required anyway. The writer's version matches this. It also keeps each neighbour value as its own stored local and records the four edge tests as bools. Those tests depend only on the loop indices, so recording them is harmless and simply mirrored. Arguments: all private (u in-out; west, east, south, north, f inputs), registry `shared = []`, which agrees with the ARGS line. The function uses no library math (only `+ - *` and constants), so no partials.md rows, kinks or domain notes apply.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok (index-only tests recorded as bools, never re-evaluated) · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok

- **R1:** each U element and each neighbour local is assigned once per path. Inputs are never assigned. Each `u[k]` is written once (line 47).
- **R3:** lines 42↔57 have identical text. Lines 35/37/39/41 mirror 61/60/59/58 in reverse order with the same bools. Line 28 mirrors 66 and line 47 mirrors 51. All loops run in reverse (`s`, `r`, `c` from the top down to 0; the `k` loops from n²−1 down to 0).
- **R5:** fixed loops over the template parameters K and n, with storage per iteration.
- **R6:** `u[k]` appears on a right-hand side only inside its snapshot (line 28 and its mirror, line 66).
- **R7:** `h2` is a plain `T`; the literals are `T(0.25)` and `T(1)`.
- **R8/R9:** the greps found no bare `ad<T>` copy, `atomic`, `__shfl`, `__sync`, `#if`, `shared` or `std::`.
- **Signature:** matches the forward (`<int K, int n, class T>`, same argument order, arrays as `ad<T>(&)[…]`).
- **Body shape:** exactly the TBR/ARGS lines followed by the two sweep markers. The `//` header comment above `#pragma once` is outside the body and every other adjoint in the repo has the same kind.

**Tests (my runs):**
- **Build:** `cmake --build build -j`, then `ctest -R adjoint_stencil_inplace -V`: passed, 13365/13365 assertions.
- **V1:** max relative error 1.46e-14 (K3 n4), 9.8e-15 (K2 n3), 2.2e-15 (K1 n1), 11 points each.
- **V2:** max absolute error 2.8e-16, 1.1e-16, 5.6e-17; condition factor 1.
- **V3:** ok for all three cases.
- **Registry:** `check_stale.py` reports "registry OK".
- **Test content:** it includes `verify.hpp` and states no tolerance. It calls `v1_io`/`v2_io`/`v3_io` directly because the `AAD_VERIFY_ADJOINT_IO` macro can't take the K and n template arguments. The domain is sensible. There are no value branches or kinks, and every index is a loop index, so no aliasing case is needed. The three cases cover interior, edge and corner cells, plus n=1 where every neighbour comes from the boundary.
- **V4:** not run.

**Findings:**
1. src/adjoint/stencil_inplace_adj.hpp:14 — format finding on the TBR line (does not reject, but should be fixed). Some items carry explanatory text beyond the short item form: "h2 (stmt 1) plain T, live (R7)" and "u[k] (stmt 4) written once from U[K][k], read only in its snapshot (R6)". Also, `h2` is a plain constant, not a stored value. Fix: drop the `h2` item and shorten the items, e.g. `// TBR: U[0][k] snapshot of u[k] before update (R6); bw/be/bs/bn[s][k] recorded per iteration (R4, R5); uw/ue/us/un[s][k] stored per iteration (R5); U[s+1][k] stored per sweep (R5)`.
2. I couldn't confirm that `tests/adjoint/verify.hpp` is unmodified, because the repo has no reference hash for it. What I could see is consistent: its tolerances match DESIGN §9.
3. Not a rule violation: stack use is about (5K+1)·n² `ad<T>` objects plus 4K·n² bools. The canonical form requires this, but it grows quickly with K and n, which matters for per-thread storage on the device.

One command was blocked: a combined grep that used a shell variable needed approval that isn't available here. I reran it as plain greps, so no check was skipped.

**Summary for reviewer_notes:** APPROVE — snapshot, per-sweep SSA layers and recorded edge bools agree with independent derivation, exact mirror; V1 1.5e-14, V2 2.8e-16, V3 ok for K3n4, K2n3, K1n1; minor TBR-line format finding (constant and extra text in items); verify.hpp integrity not hash-checked (no reference hash).