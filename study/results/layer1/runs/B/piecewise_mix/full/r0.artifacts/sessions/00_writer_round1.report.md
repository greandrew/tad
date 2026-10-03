## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-full-r0/src/adjoint/piecewise_mix_adj.hpp`, `/tmp/aad-study/B-piecewise_mix-full-r0/tests/adjoint/test_piecewise_mix.cpp`; changed `/tmp/aad-study/B-piecewise_mix-full-r0/adjoints.toml` (status `pending` → `review`, hash set with `--update`)
SSA: 1 `r = hypot(x, y)` · 2 `th = atan2(y, x)` · 3 `lo = min(x, y)` · 4 `hi = max(y, z)` · 5 `d = abs(z - x)` · 6 `b1 = (x.v <= y.v)` · 7 `lo2 = b1 ? +x : +y` · 8 `b2 = (y.v >= z.v)` · 9 `hi2 = b2 ? +y : +z` · 10 `b3 = (d.v >= r.v)` · 11 `e = b3 ? d - r : T(0)` · 12 `out = r*lo + th*hi2 + d*lo2 + hi*e`
TBR: Every local (r, th, lo, hi, d, lo2, hi2, e) is assigned once and is still live when the reverse sweep reaches it. b1, b2 and b3 are each set once from `.v` and reused in the reverse sweep (R4). There is no external state, so nothing needs a snapshot or per-iteration storage. The library `min`/`max`/`abs` calls need no recorded bool (§7).
Args: x: private, y: private, z: private
Depends on: none (`depends_on = []`, `shared = []`)
Tests: V1 max rel err 4.48064e-11 (17 points) | V2 max abs err 2.22045e-16 | V3 ok
Status: review
Judgement calls:
- The locals `lo2`, `hi2` and `e` are declared without a value (`aad::ad<T> lo2;`) just before their branch, as in the forward source, and each arm assigns them once. This follows the existing `ba_reproj_adj` pattern.
- The `else` arm of b3 is `e = T(0);` and its reverse is `adj(e) = T(0);`. That uses the `ref<T,rev>::operator=(T)` overload, the same form as in `sf_substeps_adj`.
- The test's random x range is [0.5, 2]. This keeps the random points away from the origin, where the `hypot`/`atan2` partials are undefined, and from the `atan2` jump at y = 0, x < 0. For x < 0, one V1 point sits just above the jump (y = 1e-3) and one V2/V3 point sits on it (y = 0).
- For each kink (x=y, y=z, z=x, d=r), the V1 points sit 1e-3 either side, which is at least 60h. The V2/V3 points sit exactly on each kink, plus the point x = y = z.

`python3 tools/check_stale.py` exits 0 ("registry OK"). No dependents are STALE (transitive). The only other lines are PENDING entries for roe_flux, burgers_steps, lorenz_rk4, stencil_inplace and libor_pathwise. Nothing has been committed.