## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-full-r2/src/adjoint/piecewise_mix_adj.hpp` and `/tmp/aad-study/B-piecewise_mix-full-r2/tests/adjoint/test_piecewise_mix.cpp`; changed `/tmp/aad-study/B-piecewise_mix-full-r2/adjoints.toml` (status `pending` → `review`, hash recorded by `--update`, now `dd4cd576…`)
SSA:
1. `r = hypot(x, y)`
2. `th = atan2(y, x)`
3. `lo = min(x, y)`
4. `hi = max(y, z)`
5. `d = abs(z - x)`
6. `b1 = (x.v <= y.v)`
7. `if (b1) lo2 = +x else lo2 = +y`
8. `b2 = (y.v >= z.v)`
9. `if (b2) hi2 = +y else hi2 = +z`
10. `b3 = (d.v >= r.v)`
11. `if (b3) e = d - r else e = T(0)`
12. `out = r*lo + th*hi2 + d*lo2 + hi*e`

The reverse sweep is statements 12 down to 1 with `adj()` on the left and the same `b1`/`b2`/`b3`, arms mirrored as blocks.
TBR: `r`, `th`, `lo`, `hi`, `d`, `lo2`, `hi2` and `e` are each assigned once and still live at their reverse positions. `b1`, `b2` and `b3` are recorded once from `.v` in the forward sweep (R4). There is no external state, loop or snapshot. `min`, `max` and `abs` are library selects that re-run their own comparison in the reverse sweep, so they need no recorded bool.
Args: x: private, y: private, z: private
Depends on: none
Tests: V1 max rel err 2.21101e-10 (21 points) | V2 max abs err 4.44089e-16 | V3 ok (ctest `adjoint_piecewise_mix`: 3/3 test cases, 253/253 assertions passed)
Status: review
Judgement calls:
- **`e = S(0)` arm:** written `e = T(0)` in the forward sweep and mirrored as `adj(e) = T(0)`. The library supports this form: it zeroes `e.a` and pushes nothing further. The same form is used in `sf_substeps_adj`.
- **Branch locals:** `lo2`, `hi2` and `e` are declared without a value (`aad::ad<T> lo2;`) just before their branch. Each is assigned exactly once in every arm (R1).
- **Kink distance of the random points:** I could not print the 8 random points. Both a scratch program under `/tmp` and an inline Python copy of the generator were denied permission. The V1 max rel err of 2.2e-10 shows that no random point sits near a kink; one within 10h would give an error around 1e-2.
- **Test domain:** `x ∈ [0.5, 3]` keeps the random points away from the undefined `hypot`/`atan2` partials at `x = y = 0` and from the `atan2` jump. `y, z ∈ [-1, 3]` cover both arms of every branch.
  - Hand-chosen V1 points sit 1e-3 (about 55h, with h ≈ 1.8e-5) on each side of each kink: `x = y`, `y = z`, `z = x`, and `d = r` on both sides of `z` relative to `x`. They also include three points with `x < 0` for the other `atan2` quadrants.
  - V2/V3 points sit exactly on each kink: the triple tie `x = y = z`, the exact `d = r` points `(3,4,8)` and `(3,4,-2)`, and the `atan2` cut `(-1, 0, 0.5)`.
- **Registry check:** `check_stale.py` reports "registry OK", with no STALE (transitive) dependents. The remaining PENDING entries are `roe_flux`, `burgers_steps`, `lorenz_rk4`, `stencil_inplace` and `libor_pathwise`. Nothing was committed.