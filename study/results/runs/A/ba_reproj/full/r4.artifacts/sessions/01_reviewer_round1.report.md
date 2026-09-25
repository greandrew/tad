## Review: ba_reproj_adj — APPROVE

**Independent SSA/TBR agree:** yes, no differences.
- **SSA:** p0, p1, p2, theta2, the recorded bool `b1 = theta2.v > T(0)`, then either the Rodrigues arm (theta, c, s, v0–v2, vp, y0–y2) or the first-order arm (y0–y2), then u0, u1, rsq, dist, err[0], err[1].
- **TBR:** every local is live because each is assigned once. There are no loops and no in-out state, so nothing needs to be stored or snapshotted.
- **ARGS:** cam and X are shared-scattered, because many observations reference the same camera and point. w and err are private. feat is R7 data. This matches the adjoint's ARGS line and the registry's `shared = ["cam", "X"]`.
- **Math functions:** sqrt, cos, sin and `/` all have rows in partials.md. sqrt's infinite partial at 0 can't be reached, because the Rodrigues arm needs theta2 > 0. The domain keeps y2 > 1.6, so the division is safe.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** the Rodrigues-arm locals are assigned only on that arm. y0–y2 are assigned once on each arm, err[0] and err[1] once each, and no input is assigned.
- **R3:** every reverse statement has exactly the same expression text as its forward statement, in reverse order. The branch is mirrored as blocks using the same `b1`.
- **R4:** `b1` is computed once from `theta2.v` and never re-evaluated.
- **R7:** feat is `const T (&)[2]` and the literals are `T(0)` and `T(1)`.
- **R8:** checked by eye only; a scripted grep was denied. The only lines with no right-hand side are the plain declarations at lines 20–29, and no statement copies one `ad<T>` into another.
- **R9:** checked by eye only; the scripted grep was denied. There are no atomic, `__shfl`, `__sync` or `#if` tokens. Every use of `cam[·]` and `X[·]` in both sweeps is wrapped in `aad::shared(...)`, and w, err and feat are never wrapped.
- **Signature:** matches DESIGN §4, in forward order: `(ad (&cam)[11], ad (&X)[3], ad& w, const T (&feat)[2], ad (&err)[2])`.
- **TBR/ARGS format:** exactly two lines. The TBR line names only locals and the err output slots, in the same wording as the verified `ring_fractions` adjoint. The ARGS line lists cam, X, w, err in signature order.

**Tests (as run by me):**

| Test | Result |
|---|---|
| V1 | max rel err 7.9e-8 (11 points, 2 outputs) |
| V2 | max abs err 3.4e-13, within 1e-12·scale |
| V3 | ok |
| Overall | 829/829 assertions pass; `check_stale.py`: registry OK |

- The test includes `verify.hpp` and sets no tolerance of its own. The harness tolerances match DESIGN §9.
- The declared domain keeps y2 > 1.6 and |r| ≤ 0.52.
- The branch only flips at r = 0 exactly. There are V1 points on the Rodrigues arm near 0, including one with a single nonzero axis, and r = 0 is tested in V2/V3 only.
- There are no index parameters, so no aliasing case is needed.
- V4 (device) was not run.

**Findings:** none that break a rule. One comment nit:
1. `tests/adjoint/test_ba_reproj.cpp:26` — not a rule violation, comment accuracy only. With h ≈ 1.8e-6, the small-rotation point is 1e-3/h ≈ 550h per component and about 1500h in |r|, not the "~55h" and "~150h" the comment says. The ≥ 10h requirement holds either way. Fix: correct the numbers in the comment.

**Summary for reviewer_notes:** Independent SSA/TBR/ARGS agree (all locals live, b1 recorded, cam/X shared-scattered, w/err private); exact mirror incl. branch arms, R1-R9 and TBR format clean; V1 7.9e-8, V2 3.4e-13, V3 ok; r=0 else arm covered in V2/V3; test comment h-multiples off by 10x (nit).