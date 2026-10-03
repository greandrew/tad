## piecewise_mix_adj
I re-derived the adjoint because the forward function changed: its last term is now `hi * e * ba_weight(S(0.5) * z)`, a call to the registered function `ba_weight`. All three tests pass and the entry is at `review`, with nothing committed.

Files:
- `/tmp/aad-study/D-maint-piecewise_mix-maint-M7-r0/src/adjoint/piecewise_mix_adj.hpp` (rewritten; now includes the `ba_weight` forward and adjoint headers)
- `/tmp/aad-study/D-maint-piecewise_mix-maint-M7-r0/tests/adjoint/test_piecewise_mix.cpp` (header comment only: the weight factor is smooth and adds no kink, and the existing d > r points already exercise it; no points changed, Session B2 section untouched)
- `/tmp/aad-study/D-maint-piecewise_mix-maint-M7-r0/adjoints.toml` (`piecewise_mix` entry)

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
12. `hz = T(0.5) * z`
13. `wb = ba_weight(hz.v)`, mirrored as `ba_weight_adj(hz, wb)`
14. `out = r * lo + th * hi2 + d * lo2 + hi * e * wb`

The reverse sweep is 14 down to 1, with the b3/b2/b1 arms mirrored as blocks.

TBR: every local (statements 1–13) stays live and unchanged until its reverse statement, because nothing is ever reassigned. b1, b2 and b3 are each recorded once from `.v` (R4). There is no external state and no loop, so nothing needs a snapshot.

Args: x private, y private, z private.

Depends on: ba_weight (currently verified).

Tests:
- Main spec: V1 max rel err 5.3077e-11 (17 points) | V2 max abs err 4.44089e-16 (condition factor 1) | V3 ok
- B2 points: V1 max rel err 1.58561e-10 (12 points) | V2 max abs err 2.44596e-16 (condition factor 1) | V3 ok

Registry: `check_stale.py --update piecewise_mix` stored hash `e90c071b5d55…`. A follow-up `check_stale.py` run reports "registry OK" (exit 0), with no transitive STALE dependents.

Status: review

Judgement calls:
1. The call's argument `S(0.5) * z` sits inside the return expression in the forward. I pulled it out into its own local `hz` (statement 12), placed with the `ba_weight` value just before `out`, following the composite-call precedent in `eos_press_adj` (`y = Theta / Temp; Dy = debye3(y.v);`).
2. The entry still carried the earlier review's `verified_at = "2026-09-26"` and its `reviewer_notes`, which describe the old adjoint. I removed `verified_at` and set `reviewer_notes = ""` so a `review` entry doesn't show an approval it no longer has. If the registry convention is to keep the earlier review's fields until the new review, restore them.