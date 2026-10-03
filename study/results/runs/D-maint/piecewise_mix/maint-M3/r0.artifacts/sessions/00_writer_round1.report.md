## piecewise_mix_adj
Files: changed `/tmp/aad-study/D-maint-piecewise_mix-maint-M3-r0/src/adjoint/piecewise_mix_adj.hpp` (added SSA statement 12 for `q`, the `+ q` term in the output, and `q` on the TBR line) and `/tmp/aad-study/D-maint-piecewise_mix-maint-M3-r0/adjoints.toml` (entry changed, hash re-recorded). `/tmp/aad-study/D-maint-piecewise_mix-maint-M3-r0/tests/adjoint/test_piecewise_mix.cpp` is unchanged.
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
12. `q = T(0.1) * r * d` (new)
13. `out = r*lo + th*hi2 + d*lo2 + hi*e + q` (now includes `+ q`)

The reverse sweep is these statements in reverse order. The new reverse statement is `adj(q) = T(0.1) * r * d;`, placed right after `adj(out)`.
TBR: All locals (r, th, lo, hi, d, lo2, hi2, e, and the new q from statement 12) are assigned once and still hold their values when the reverse sweep reads them. b1, b2 and b3 are worked out once from `.v` and reused in the reverse sweep (R4). There is no external state, no loop and nothing that needs a snapshot.
Args: x: private, y: private, z: private
Depends on: none
Tests: V1 max rel err 4.09425e-11 (17 points; 1.80308e-10 on the 12 B2 points) | V2 max abs err 4.44089e-16 (both sets, condition factor 1) | V3 ok (both sets). 6/6 test cases and 407/407 assertions passed. After `--update`, `check_stale.py` says "registry OK", with no transitive stale dependents.
Status: review
Judgement calls:
- **Test file:** I left it unchanged. q adds no new kink: its only non-smooth part is `d = |z−x|` at z = x, which is already tested at ≥60h on both sides and exactly on the tie.
- **Old review fields:** I removed `verified_at` and set `reviewer_notes = ""`. Both described the previous approval of the old forward, and keeping them on a `review` entry would be misleading.
- **First test run:** it failed (V1, and V3 y.v ≠ f(x)) only because my first build command used the wrong target name, so the test binary still held the old adjoint. Rebuilding target `adjoint_piecewise_mix` fixed it. The numbers above are from the rebuilt binary.

Nothing was committed.