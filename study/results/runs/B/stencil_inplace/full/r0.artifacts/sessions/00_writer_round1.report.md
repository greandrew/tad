## stencil_inplace_adj
Files:
- Written: `/tmp/aad-study/B-stencil_inplace-full-r0/src/adjoint/stencil_inplace_adj.hpp`
- Written: `/tmp/aad-study/B-stencil_inplace-full-r0/tests/adjoint/test_stencil_inplace.cpp`
- Changed: `/tmp/aad-study/B-stencil_inplace-full-r0/adjoints.toml` (status `pending` → `review`; hash set by `--update`)

SSA: loops over sweep s = 0…K-1 and cell k = r·n + c, in the forward's order. The loops are fixed (R5) and the reverse runs s, r, c backwards.
1. `h2 = T(1) / T((n + 1) * (n + 1))` (plain T, R7)
2. `U[0][k] = +u[k]` for every k (snapshot of the in-out slot)
3. `bw[s][k] = (c > 0)`; `if (bw) uw[s][k] = +U[s+1][k-1] else uw[s][k] = +west[r]`
4. `be[s][k] = (c < n-1)`; `if (be) ue[s][k] = +U[s][k+1] else ue[s][k] = +east[r]`
5. `bs[s][k] = (r > 0)`; `if (bs) us[s][k] = +U[s+1][k-n] else us[s][k] = +south[c]`
6. `bn[s][k] = (r < n-1)`; `if (bn) un[s][k] = +U[s][k+n] else un[s][k] = +north[c]`
7. `U[s+1][k] = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k])`
8. `u[k] = +U[K][k]` for every k (the one write-back)

TBR:
- h2 (stmt 1) is a plain T and live.
- `u[k]` is snapshotted into `U[0][k]` before the update. The slot appears on a right-hand side only in its snapshot and is written once.
- `U[s][k]`, `uw`, `ue`, `us`, `un` are stored per sweep.
- `bw`, `be`, `bs`, `bn` are recorded per sweep.
- Each item has its own `;`-separated entry, and no inputs are listed.
- As a side effect of the maths, `U[0][0]` is never read, so the pre-state adjoint of `u[0]` is 0. Gauss–Seidel overwrites cell 0 without using its old value.

Args: u private; west private; east private; south private; north private; f private

Depends on: none (shared = [])

Tests: V1 max rel err 2.74e-11 (K3 n4), 2.02e-11 (K2 n3), 6.88e-12 (K1 n1), 8.02e-12 (K1 n2) | V2 max abs err 4.44e-16 (K3 n4), 1.25e-16, 1.11e-16, 1.11e-16 | V3 ok (all four cases)
- 14432 of 14432 assertions passed.
- `check_stale.py` reports "registry OK", with no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **The four `?:` selects are handled as R4 branches.** Each is recorded in a `bool` array per sweep, with its arms written as blocks of `+x` copies (the `piecewise_mix` precedent). Their predicates read only the control integers `r` and `c`, not `.v`, so there is no `.v` to record from. I recorded them anyway so the reverse sweep never re-evaluates a predicate, as R3/R4 require.
2. **`const int k = r * n + c;` is written in both loop bodies.** It is copied verbatim from the forward and is a control integer, outside R1. It is not a statement with a mirror.
3. **All six arrays are classified private, not shared-scattered.** One call sweeps the whole grid in sequence, so the grid is one thread's instance. No other thread writes these elements. The in-out "replaced, not accumulated" contract on `u` also assumes the slot is private.
4. **The test uses the `_io` drivers directly with a pack/unpack wrapper** (the `ode_rk4_step` pattern), because `AAD_VERIFY_ADJOINT_IO` cannot name a template with `<K, n>`. There are 2n² + 4n flattened arguments, and the in-out mask is true only on the u slots. The post-state is linear in every argument, so there are no kinks and the V1 and V2/V3 hand-chosen point lists are the same.

Nothing was committed.