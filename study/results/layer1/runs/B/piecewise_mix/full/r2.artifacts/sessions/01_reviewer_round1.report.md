## Review: piecewise_mix_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived, from the forward function alone:
- **SSA:** `r = hypot(x,y)`, `th = atan2(y,x)`, `lo = min(x,y)`, `hi = max(y,z)`, `d = abs(z - x)`, then `b1 = (x.v <= y.v)` choosing `lo2 = +x | +y`, `b2 = (y.v >= z.v)` choosing `hi2 = +y | +z`, `b3 = (d.v >= r.v)` choosing `e = d - r | T(0)`, and finally `out = r*lo + th*hi2 + d*lo2 + hi*e`.
- **TBR:** all eight locals are live at the reverse of the final statement. `b1`, `b2` and `b3` are recorded once. Nothing needs storing or snapshotting.
- **Arguments:** x, y and z are private. The registry `shared` list is `[]`.
- **Math functions:** `hypot`, `atan2`, `min`, `max` and `abs` all have rows in `partials.md`. Their notes call for these test points: ties at x=y and y=z, `abs` at z=x with sign(0)=+1, the atan2 jump at y=0 with x<0, the undefined point at the origin, and the source-branch kink at d=r.

The adjoint matches this exactly: same statements, same bools, same tie arms (`<=` for the min/`lo2` side, `>=` for the max/`hi2` side), and the same reversed order `out, e, hi2, lo2, d, hi, lo, th, r`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- R1: `lo2`, `hi2` and `e` are assigned once per path; inputs are never assigned; `out` is assigned once.
- R3: the expression text is identical in both sweeps, and the branch arms are mirrored as blocks under the same bools.
- R4: the bools are computed from `.v` and not re-evaluated in the reverse sweep.
- R7: the constant is written `T(0)`.
- R8: value copies are `+x`, `+y`, `+z`; the grep for bare `ad<T>` on a right-hand side found nothing.
- R9: no atomic, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared` (none is needed).
- Signature `(x, y, z, out)` follows DESIGN §4.
- The body is exactly the TBR block plus the two sweep markers. The TBR block is two lines. The TBR line names locals only, and the ARGS line reads `x private; y private; z private` in signature order with no `out`.

**Tests (run by me):**
- The test includes `verify.hpp` and states no tolerance of its own. The file shows no sign of changes: it has only the §9 constants and a fixed random-point count.
- **Domain:** x ∈ [0.5, 3] keeps random points away from the origin and the atan2 jump. y, z ∈ [-1, 3] reach both arms of every select.
- **V1 kink points:** there are points 1e-3 (about 55h, where h ≈ 1.8e-5) on both sides of x=y, y=z, z=x and d=r (on both the z>x and z<x sides). I checked that the other predicates at those points are well away from their thresholds. Three points with x<0 cover the other atan2 quadrants.
- **V2/V3 on-kink points:** exact ties, the triple tie (1,1,1), exact d=r at (3,4,8) and (3,4,-2), and the atan2 cut at (-1,0,0.5).
- **Aliasing case:** n/a (no index parameters).
- **Results** from `ctest -R adjoint_piecewise_mix -V`:
  - V1 max rel err 2.21e-10 over 21 points: pass.
  - V2 max abs err 4.44e-16: pass.
  - V3 ok.
  - 253 of 253 assertions passed.
- **V4:** n/a, because no CUDA tree was requested.
- `check_stale.py` reports "registry OK", so the entry is not stale.

**Findings:** none.

**Summary for reviewer_notes:** Independent SSA/TBR matches; R1–R9 clean (3 recorded bools, `+x` copies, `T(0)`); tests cover every kink, tie and atan2 cut; V1 2.2e-10, V2 4.4e-16, V3 ok.

One command was blocked: a `grep` over `DESIGN.md` after a `cd` needed approval, which this session can't give. It didn't matter, because I read the same sections (§3–§7) with the Read tool.