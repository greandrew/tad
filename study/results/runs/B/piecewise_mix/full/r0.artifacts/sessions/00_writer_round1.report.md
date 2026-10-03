## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-full-r0/src/adjoint/piecewise_mix_adj.hpp` and `/tmp/aad-study/B-piecewise_mix-full-r0/tests/adjoint/test_piecewise_mix.cpp`; changed `/tmp/aad-study/B-piecewise_mix-full-r0/adjoints.toml` (entry `piecewise_mix`: `status = "review"`, `forward_sha256` set via `check_stale.py --update`).
SSA:
1. `r = hypot(x, y)`
2. `th = atan2(y, x)`
3. `lo = min(x, y)`
4. `hi = max(y, z)`
5. `d = abs(z - x)`
6. `b1 = (x.v <= y.v)`; `lo2 = +x` | `lo2 = +y`
7. `b2 = (y.v >= z.v)`; `hi2 = +y` | `hi2 = +z`
8. `b3 = (d.v >= r.v)`; `e = d - r` | `e = T(0)`
9. `out = r*lo + th*hi2 + d*lo2 + hi*e`

The reverse sweep is statements 9 → 1 with `adj(...)` on the left-hand side. The branches use the same recorded `b3`, `b2`, `b1` and their arms are mirrored as blocks. The constant arm is `adj(e) = T(0)`, which consumes the seed.
TBR: `r`, `th`, `lo`, `hi`, `d` (statements 1–5) and `lo2`, `hi2`, `e` (statements 6–8) are single-assignment and live at their reverse positions. `b1`, `b2`, `b3` are recorded once from `.v` (R4). There are no loops and no external state, so nothing is snapshotted. The library `min`/`max`/`abs` selects are re-evaluated in the reverse sweep on inputs R1 leaves unchanged, so no bool is recorded for them.
Args: x: private, y: private, z: private
Depends on: none
Tests: V1 max rel err 8.43498e-11 (19 points) | V2 max abs err 8.88178e-16 (condition factor 1) | V3 ok (217/217 assertions)
Status: review (`python3 tools/check_stale.py` → `registry OK`, no transitive STALE dependents)
Judgement calls:
- **Test domain:** y ∈ [0.25, 2] (x, z ∈ [-2, 2]). This keeps away from the atan2 jump at y = 0, x < 0 and from the undefined hypot/atan2 partials at the origin. Every branch still takes both arms, and atan2 sees both half-planes (hand point (-1.5, 0.3, 0.5)).
- **Random points not checked directly:** the sandbox blocked a scratch program that would compute each random point's distance to the kinks. Instead I relied on V1 passing at 8.4e-11: a finite difference that straddled a kink would have failed.
- **Kink test points:** V1 points sit 1e-3 (about 83h, h ≈ 1.21e-5) from each kink on both sides: x=y, y=z, z=x, and d=r on both the z<x and z>x sides. V2/V3 points sit exactly on every kink, including a triple tie x=y=z and d == r, using hypot(0.75, 1) = 1.25 with z = -0.5 and z = 2.0.

Not committed.