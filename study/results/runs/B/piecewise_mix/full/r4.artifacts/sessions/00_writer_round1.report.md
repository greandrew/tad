## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-full-r4/src/adjoint/piecewise_mix_adj.hpp` and `/tmp/aad-study/B-piecewise_mix-full-r4/tests/adjoint/test_piecewise_mix.cpp`; changed `/tmp/aad-study/B-piecewise_mix-full-r4/adjoints.toml` (entry moved from `pending` to `review`, forward hash `dd4cd576…` recorded by `check_stale.py --update`)
SSA:
1. `r = hypot(x, y)`
2. `th = atan2(y, x)`
3. `lo = min(x, y)`
4. `hi = max(y, z)`
5. `d = abs(z - x)`
6. `b1 = (x.v <= y.v)`
7. `lo2 = b1 ? +x : +y`
8. `b2 = (y.v >= z.v)`
9. `hi2 = b2 ? +y : +z`
10. `b3 = (d.v >= r.v)`
11. `e = b3 ? d - r : T(0)`
12. `out = r*lo + th*hi2 + d*lo2 + hi*e`

The reverse sweep is the exact mirror: `adj(out)`, then the three branch blocks in reverse order (b3, b2, b1) using the same recorded bools, then `adj(d)`, `adj(hi)`, `adj(lo)`, `adj(th)`, `adj(r)`.
TBR: every local (`r, th, lo, hi, d, lo2, hi2, e`) is single-assigned and still live at its reverse position. `b1`, `b2` and `b3` are recorded once from `.v` (R4). There is no loop and no external state, so no snapshots are needed. The library `min`/`max`/`abs` selects need no recorded bool (§7).
Args: x: private, y: private, z: private
Depends on: none
Tests: V1 max rel err 3.35575e-10 (20 points) | V2 max abs err 2.22045e-16 (condition factor 1) | V3 ok
Status: review
Judgement calls:
- **Branch on a literal:** the `else` arm of `e` is `e = T(0);`, mirrored as `adj(e) = T(0);`. This follows the existing precedent in `sf_substeps_adj`, and `ref<T,rev>::operator=(T)` just consumes the seed.
- **Where the branch locals live:** `lo2`, `hi2` and `e` are declared as `ad<T>` just before their branches and assigned in both arms. Each bool is recorded directly before its branch, following the `hydro_rhs_adj` layout.
- **Test domain and points:** the domain is [-2, 2]^3, so h ≈ 1.2e-5. The V1 kink points sit 1e-3 (about 83h) either side of each kink: x = y, y = z (both `e` arms), z = x, d = r, and the atan2 cut at y = ±1e-3 with x < 0. The V2/V3 points sit exactly on each kink, on the atan2 cut (y = 0, x = -1), and at the triple tie x = y = z. The origin x = y = 0 is excluded, since the hypot and atan2 partials are undefined there.
- **Registry check:** `python3 tools/check_stale.py` reports `registry OK`, with no `STALE (transitive)` dependents. Nothing was committed.