## stencil_inplace_adj
Files: written `/tmp/aad-study/B-stencil_inplace-no-tbr-r0/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-no-tbr-r0/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-no-tbr-r0/adjoints.toml` (status `pending` → `review`, hash recorded with `--update`).
SSA:
1. `k = 0…n²-1`: `U[0][k] = +u[k]`. This snapshots the in-out slot (R6, R8).
2. `const T h2 = T(1) / T((n + 1) * (n + 1))`. Plain `T` (R7), so it has no reverse statement.
3. Loops `s = 0…K-1`, `r = 0…n-1`, `c = 0…n-1`, with `k = r*n + c`: `U[s+1][k] = T(0.25) * (((c > 0) ? U[s+1][k-1] : west[r]) + ((c < n-1) ? U[s][k+1] : east[r]) + ((r > 0) ? U[s+1][k-n] : south[c]) + ((r < n-1) ? U[s][k+n] : north[c]) - h2 * f[k])`. This is the fixed loop (R5) with storage `U[K+1][n*n]`. The west and south neighbours read sweep `s+1`, the east and north neighbours read sweep `s`. The left-hand side never appears on the right (R2).
4. `k = 0…n²-1`: `u[k] = +U[K][k]`. This is the single write-back.

The reverse sweep runs statement 4 with `k` from n²-1 down to 0, then statement 3 with `s`, `r` and `c` all reversed, then statement 1 with `k` reversed. Each uses identical text with `adj()` on the left-hand side.
Args: u: private, west: private, east: private, south: private, north: private, f: private
Depends on: none (`depends_on = []`, `shared = []`)
Tests: V1 max rel err 1.33e-14 (K2 n3) / 1.43e-14 (K3 n4) / 3.94e-15 (K1 n1) | V2 max abs err 1.11e-16 / 2.78e-16 / 5.55e-17 (condition factor 1) | V3 ok (all three cases). 3/3 test cases and 12321/12321 assertions pass. `check_stale.py` reports `registry OK`, with no transitive STALE dependents.
Status: review
Judgement calls:
1. **Neighbour selects are not recorded as bools.** The four `?:` selects in the forward test only the loop indices `r` and `c`, never a `.v`. I treated them as neighbour addressing rather than value branches (R4), so there is no recorded `bool`. They appear inline with identical text in both sweeps, like `(i + 1) % M` in `burgers_steps_adj`. A ternary on two `ad<T>` lvalues yields `ad<T>&`, so it binds as a leaf child.
2. **`uw/ue/us/un` are not separate locals.** These are value copies of the one selected leaf. I substituted them as renamings, following the `ode_rk4_step_adj` precedent ("the end-of-iteration copies … are that renaming"). Giving each its own SSA statement would need four `[K][n*n]` arrays and changes no partial.
3. **All arguments are private.** One call owns its whole grid and its boundary and right-hand-side arrays. No other thread touches them, so nothing is shared-scattered or uniform. This would need revisiting only if a kernel wrapper split one grid across threads or shared `f` or the boundaries between points.
4. **Test points.** The function is linear with no kinks, so the domain is [-1, 1] for every argument. I added a zero-guess point with unit boundaries, a mixed-sign point, and the zero point (V2/V3 only). Cases are (K, n) = (2, 3), (3, 4) and (1, 1); the last runs every loop once and every neighbour is a boundary. There are no index parameters, so there is no aliasing case.

The adjoint body has no TBR line: the procedure for this run specifies ARGS, then the forward sweep, then the reverse sweep, and nothing else. Nothing was committed.