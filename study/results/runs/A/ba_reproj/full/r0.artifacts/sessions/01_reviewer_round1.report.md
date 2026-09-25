## Review: ba_reproj_adj — APPROVE

I'm approving it: V1, V2 and V3 all pass, no rule is broken, and there is one minor format issue in the `// TBR:` line that doesn't block approval. I couldn't run the registry staleness check or the device test (details at the end).

**Independent SSA/TBR agree: yes** (differences: none in substance)

My own analysis, done before reading the adjoint:
- **SSA:** `p0..p2`, `theta2`, recorded bool `b1 = theta2.v > T(0)`.
  - Then arm: `theta, c, s, v0..v2, vp, y0..y2`.
  - Else arm: `y0..y2` (first-order rotation).
  - After the branch: `u0, u1, rsq, dist`, then `err[0]`, `err[1]` (each written once).
- **TBR:** every local stays live by R1 (single assignment). Nothing needs to be stored, and there are no R6 snapshots: no external state is updated in place, and `err` is only ever written.
- **ARGS:**

  | Argument | Class |
  |---|---|
  | `cam` | shared-scattered |
  | `X` | shared-scattered |
  | `w` | private |
  | `feat` | R7 data, not listed |
  | `err` | private (array output slots) |

  This matches the registry's `shared = ["cam","X"]`.
- **Math functions and test points:**
  - `sqrt`: its derivative is infinite at 0, but `b1` keeps it away from 0.
  - `cos`, `sin`: no domain notes.
  - `/`: there is a pole at `y2 = 0`, so the domain must keep `y2` away from 0.
  - Points needed: the else arm at r = 0 (V2/V3), and the then arm at small |r| for V1.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `y0..y2` and the then-arm temporaries are declared before the branch and assigned once on each path. Inputs are never assigned, and `err[0]`/`err[1]` are assigned once each.
- **R3:** the reverse order is exact (err1, err0, dist, rsq, u1, u0, the branch mirrored by blocks, theta2, p2, p1, p0), and the expression text is identical statement by statement.
- **R8:** no `= name;` and no `= name[` on any right-hand side.
- **R9:** `cam` and `X` are wrapped in `aad::shared(...)` at every use in both sweeps. `w` and `err` are never wrapped. The body has no atomics, warp intrinsics, `__sync` or `#if`.
- **Signature:** matches DESIGN §4 — `cam`, `X` and `w` become `ad<T>`, `feat` stays `const T(&)[2]` in place, `err` becomes `ad<T>(&)[2]` last. The ARGS line is in signature order, with `feat` left out correctly.

**Tests:** `ctest -R adjoint_ba_reproj -V`
- V1 max relative error 2.07e-10 (12 points, 2 outputs).
- V2 max absolute error 6.66e-16.
- V3 ok.
- 863 of 863 assertions passed.
- V4 not run (no CUDA tree).

The test itself:
- It includes `verify.hpp` and sets no tolerance of its own.
- The domain keeps `y2` above 1.9, well clear of the division's pole.
- The else arm is covered at r = 0 exactly by a V2/V3 point.
- A small-rotation V1 point at |r| ≈ 2e-4 is far more than 10h from r = 0 (10h ≈ 1.8e-5).
- The else arm can't have a V1 point, because any finite-difference step leaves it; the V2 point at r = 0 is what checks that arm's mirror.
- No aliasing case is needed, because no index is a parameter.

**Findings:**
1. `src/adjoint/ba_reproj_adj.hpp:13` — format finding (TBR line; does not reject). The last item, "err[0], err[1] pure output slots written once and never read (§4 array parameters), no snapshot", names output arguments. The TBR line should list only locals and external state, and this item is prose. **Fix:** delete that item; `err` belongs only on the ARGS line (`err private`), where it already is.

**Summary for reviewer_notes:** Mirror and SSA exact, `cam`/`X` wrapped in `aad::shared` at every use, `b1` recorded; V1 2.1e-10, V2 6.7e-16, V3 ok; minor TBR format finding (the `err` output is listed on the TBR line).

**Not done:**
- `python3 tools/check_stale.py` was blocked by the permission system (it needs approval, and none is available in this session). I wanted it to confirm that the registry's forward hash is current. The main agent should run it before setting the entry to `verified`.
- I couldn't confirm that `verify.hpp` is unmodified, because I had no reference copy or hash to compare it against. I only confirmed that the test includes it and states no tolerance of its own.