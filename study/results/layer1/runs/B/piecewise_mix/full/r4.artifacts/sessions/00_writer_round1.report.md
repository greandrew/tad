## piecewise_mix_adj
Files:
- written: `/tmp/aad-study/B-piecewise_mix-full-r4/src/adjoint/piecewise_mix_adj.hpp`
- written: `/tmp/aad-study/B-piecewise_mix-full-r4/tests/adjoint/test_piecewise_mix.cpp`
- changed: `/tmp/aad-study/B-piecewise_mix-full-r4/adjoints.toml` (entry `piecewise_mix`: `status = "review"`; hash `dd4cd576…` recorded by `check_stale.py --update`)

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

The reverse sweep is statements 12, 11, 9, 7, 5, 4, 3, 2, 1 with `adj()` on the left-hand side. Each branch is mirrored as a block on the same recorded bool.

TBR: `r (stmt 1) live; th (stmt 2) live; lo (stmt 3) live; hi (stmt 4) live; d (stmt 5) live; b1 (stmt 6) recorded once from x.v, y.v (R4); lo2 (stmt 7) live; b2 (stmt 8) recorded once from y.v, z.v (R4); hi2 (stmt 9) live; b3 (stmt 10) recorded once from d.v, r.v (R4); e (stmt 11) live`. There is no external state, loop or snapshot. `min`, `max` and `abs` are library selects, so they need no recorded bool (DESIGN §7).

Args: x: private, y: private, z: private (`out` is the scalar return, so it is not listed; registry `shared = []`)

Depends on: none

Tests:
- V1 max rel err 2.0658e-10 (22 points)
- V2 max abs err 4.44089e-16
- V3 ok
- ctest: 1/1 passed.
- `check_stale.py`: `registry OK`. It lists no STALE entries, transitive or otherwise; only the 5 PENDING tierB entries remain (roe_flux, burgers_steps, lorenz_rk4, stencil_inplace, libor_pathwise).

Status: review

Judgement calls:
- **Test domain:** random y is in [0.25, 2], which keeps V1 away from the atan2 jump (y = 0, x < 0) and from the undefined partials at the origin. Points with y < 0 are hand-chosen, and all have x > 0.
- **Kink points:** V1 kink points sit 1e-3 (about 83h, with h ≈ 1.2e-5) from each kink. The d = r kinks are built from (x, y) = (0.6, 0.8), where r = 1, so z = −0.4 or 1.6. V2/V3 add points exactly on each kink:
  - x = y
  - y = z
  - z = x (abs(0))
  - d = r exactly at (3, 4, −2) and (3, 4, 8)
  - the triple tie (1, 1, 1)
  - y = 0 with x > 0