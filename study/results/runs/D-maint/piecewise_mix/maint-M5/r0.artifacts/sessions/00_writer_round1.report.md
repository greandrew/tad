## piecewise_mix_adj
I re-derived the adjoint after the forward change, and it passes V1, V2 and V3. The change was a fixed 3-step refinement of `r` (`r = 0.5*(r + (x²+y²+1)/r)`), so `r` now tends to √(x²+y²+1) instead of `hypot(x, y)`. The entry is at `review` and the registry check reports `registry OK`, so there are no `STALE (transitive)` dependents. Nothing was committed.

Files: /tmp/aad-study/D-maint-piecewise_mix-maint-M5-r0/src/adjoint/piecewise_mix_adj.hpp (rewritten), /tmp/aad-study/D-maint-piecewise_mix-maint-M5-r0/tests/adjoint/test_piecewise_mix.cpp (main spec's d = r points and header comment changed), /tmp/aad-study/D-maint-piecewise_mix-maint-M5-r0/adjoints.toml (status, hash, notes)
SSA:
1. `r[0] = hypot(x, y)`
2. `for i = 0..2: r[i+1] = T(0.5) * (r[i] + (x*x + y*y + T(1)) / r[i])` (fixed loop, R5; reverse runs i = 2..0)
3. `th = atan2(y, x)`
4. `lo = min(x, y)`
5. `hi = max(y, z)`
6. `d = abs(z - x)`
7. `b1 = (x.v <= y.v)`
8. `lo2 = b1 ? +x : +y`
9. `b2 = (y.v >= z.v)`
10. `hi2 = b2 ? +y : +z`
11. `b3 = (d.v >= r[3].v)`
12. `e = b3 ? d - r[3] : T(0)`
13. `out = r[3]*lo + th*hi2 + d*lo2 + hi*e`

TBR: each `r[i]` is stored per iteration with a fixed trip count of 3 (R5). th, lo, hi, d, lo2, hi2 and e are live. b1, b2 and b3 are each recorded once from `.v` (R4). There is no external state and nothing needs a snapshot.
Args: x: private, y: private, z: private
Depends on: none
Tests: V1 max rel err 4.04962e-11 (17 points), 1.70627e-10 (B2 points, 12) | V2 max abs err 8.88178e-16, 2.22045e-16 (B2), condition factor 1 | V3 ok (both specs); 6/6 test cases, 407/407 assertions
Status: review
Judgement calls:
- **Trip count:** I wrote the literal `3` from the forward source, with storage `r[3 + 1]` and a reverse loop from `3 - 1` down to 0. I did not introduce a named `constexpr` for it.
- **Moved test points:** the old d = r test points assumed r = 1.25 and no longer sit on that kink. Python was not allowed in this session, so I worked out r[3] by hand for (x, y) = (0.75, 1): 1.25 → 1.65 → 1.6015151515… → 1.6007812276024197. That puts the kink at z = −0.8507812276024197.
  - The new V1 points are z = −0.8497812276 and −0.8517812276, about 1e-3 (≥ 60h) on either side of the kink.
  - The V2/V3 "on kink" point sits on the kink only to rounding, because r[3] is not exactly representable.
  - I checked by hand that all other V1 points are ≥ 0.086 from d = r[3].
- **Frozen B2 section left alone:** one of its V2/V3 points, {0, 0.5, −0.5}, is commented "d = r exactly" but no longer is: r[3] ≈ 1.118 and d = 0.5. It is still a valid V2/V3 point; the comment is now wrong but I left it unedited.
- **Old verification data removed:** I deleted `verified_at` and cleared `reviewer_notes` in the registry entry, because they described the adjoint of the previous forward function.