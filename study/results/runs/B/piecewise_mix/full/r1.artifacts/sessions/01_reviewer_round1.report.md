## Review: piecewise_mix_adj — APPROVE

**Independent SSA/TBR agree: yes.** I worked out the SSA before opening the adjoint and it matches `src/adjoint/piecewise_mix_adj.hpp:12-34` statement for statement:
- **Locals:** `r` (hypot), `th` (atan2), `lo` (min), `hi` (max), `d = abs(z - x)`.
- **Branches:** three recorded bools, each set from `.v` values: `b1` picks `lo2 = +x | +y`, `b2` picks `hi2 = +y | +z`, `b3` picks `e = d - r | T(0)`.
- **Output:** `out = r*lo + th*hi2 + d*lo2 + hi*e`.
- **TBR:** every local is live at its reverse position; nothing needs to be stored or snapshotted.
- **ARGS:** x, y, z private; no shared arguments, and the registry's `shared = []` agrees; `out` is correctly not listed.
- **Math functions:** hypot, atan2, min, max and abs all have rows in `partials.md`. The library ties (min to x, max to y, abs taking sign(0) = +1) match the source-level branches (`x <= y`, `y >= z`, `d >= r`), so the two are consistent at exact ties.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `lo2`, `hi2` and `e` are declared first (line 17) and assigned once on each path. Inputs are never assigned; `out` is assigned once.
- **R3:** the reverse sweep is the exact mirror, with identical expression text and the same bools.
- **R4:** `b1`, `b2` and `b3` are computed once from `.v` and never re-evaluated.
- **R7:** the only literal is `T(0)`.
- **R8 and R9:** grepping for bare `ad<T>` copies, `atomic`, `__shfl`, `__sync` and `#if` found nothing, and no argument is wrapped in `aad::shared`.
- **Signature:** `(x, y, z, out)`, in DESIGN.md §4 order.
- **Body shape:** TBR line, ARGS line, forward marker, reverse marker, nothing else.

**Tests (full rebuild, then `ctest -R adjoint_piecewise_mix -V`):**
- **V1** max rel err 9.3e-11 over 21 points.
- **V2** max abs err 4.4e-16.
- **V3** ok.
- **Registry:** `check_stale.py` reports "registry OK".
- **Test file:** it includes `verify.hpp`, whose tolerances match DESIGN.md §9, and sets no tolerance of its own.
- **Domain:** y ∈ [0.25, 2] rules out the hypot/atan2 origin and the atan2 jump.
- **V1 kink points:** there is a pair on each side of x=y, y=z, z=x and d=r (both z = x ± r). Each is 1e-3 (about 83h, with h ≈ 1.2e-5) from its own kink; I checked each is far from all the others.
- **V2/V3 exact-kink points:** every tie, plus the triple tie (1,1,1) and the atan2 point y=0, x<0.
- **Aliasing case:** not needed, since there are no index parameters.

**Findings:**
1. `src/adjoint/piecewise_mix_adj.hpp:9` — format finding (TBR format; does not block approval). The `b1`, `b2` and `b3` items add prose that names the inputs, such as "recorded once from x.v, y.v, live (R4)". The commas inside those items also make them read like several items. Fix: `b1 (stmt 6) recorded (R4); … b2 (stmt 8) recorded (R4); … b3 (stmt 10) recorded (R4)`.

**Summary for reviewer_notes:** Independent SSA/TBR match; R1–R9 clean (three branches recorded as bools, library ties consistent with the source-level branches); V1 9.3e-11, V2 4.4e-16, V3 ok; one format finding: TBR items for b1–b3 name inputs.