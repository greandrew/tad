## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-full-r2/src/adjoint/piecewise_mix_adj.hpp` and `/tmp/aad-study/B-piecewise_mix-full-r2/tests/adjoint/test_piecewise_mix.cpp`; changed `/tmp/aad-study/B-piecewise_mix-full-r2/adjoints.toml` (status set from `pending` to `review`; `forward_sha256` set by `--update`, dd4cd5760067…)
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

The reverse sweep is this list in reverse order with `adj()` on each left-hand side. Each branch is mirrored as a block on the same recorded bool.

TBR: r, th, lo, hi and d (statements 1–5) are live. b1, b2 and b3 (statements 6, 8, 10) are recorded once from `.v` and never re-evaluated (R4). lo2, hi2 and e (statements 7, 9, 11) are live on whichever arm ran. `min`, `max` and `abs` are library selects that get re-evaluated on leaves that have not changed, so they need no recorded bool. There is no external state, loop or snapshot.
Args: x: private, y: private, z: private
Depends on: none (`shared = []`, no `profile`)
Tests: V1 max rel err 9.325e-11 (19 points) | V2 max abs err 1.11022e-16 | V3 ok
Status: review
Judgement calls:
- **Test domain:** y is limited to [0.2, 2] so the 8 random points stay away from the atan2 jump (y = 0 with x < 0) and from the point x = y = 0, where the hypot/atan2 partials are undefined. x and z cover [-2, 2], so every branch arm can be reached.
- **Points near kinks:** the V1 points sit 1e-3 (about 83h, with h ≈ 1.2e-5) from one kink each and far from the others, on both sides of x = y, y = z, z = x, and d = r (for both z > x and z < x).
- **Points on kinks:** the V2/V3 points sit exactly on each kink, on the triple tie (1, 1, 1), and on the atan2 cut (-1, 0, 0.5). The x = y = 0 point is left out on purpose because the partials there are NaN, as documented.
- **Declaring before the branch:** lo2, hi2 and e are declared as `aad::ad<T>` before their branch, as the forward does and as `roe_flux_adj` does. They are assigned once in either arm, which satisfies R1.
- **Constant arm:** `adj(e) = T(0)` uses the constant-RHS overload in `ref<T, rev>`, as `sf_substeps_adj` already does.

`check_stale.py` reports "registry OK" with no stale dependents (STALE (transitive) or otherwise). Nothing was committed.