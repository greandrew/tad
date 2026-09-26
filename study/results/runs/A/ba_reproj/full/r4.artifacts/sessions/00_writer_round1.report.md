## ba_reproj_adj
Files: written `/tmp/aad-study/A-ba_reproj-full-r4/src/adjoint/ba_reproj_adj.hpp` and `/tmp/aad-study/A-ba_reproj-full-r4/tests/adjoint/test_ba_reproj.cpp`; changed `/tmp/aad-study/A-ba_reproj-full-r4/adjoints.toml` (the `ba_reproj` entry now has `status = "review"`, `shared = ["cam", "X"]`, and hash `254380cea42c…` from `--update`).

SSA: every use of `cam[k]` and `X[k]` is wrapped in `aad::shared(...)` in both sweeps.
1 `p0 = X[0] - cam[3]` · 2 `p1 = X[1] - cam[4]` · 3 `p2 = X[2] - cam[5]` · 4 `theta2 = cam[0]*cam[0] + cam[1]*cam[1] + cam[2]*cam[2]` · 5 `const bool b1 = (theta2.v > T(0))`
b1 arm: 6 `theta = sqrt(theta2)` · 7 `c = cos(theta)` · 8 `s = sin(theta)` · 9–11 `v0, v1, v2 = cam[k] / theta` · 12 `vp = v0*p0 + v1*p1 + v2*p2` · 13–15 `y0, y1, y2` (the Rodrigues form, same text as the forward, literal `T(1)`)
else arm: 16–18 `y0, y1, y2` (the first-order form `p + r × p`)
19 `u0 = y0 / y2` · 20 `u1 = y1 / y2` · 21 `rsq = u0*u0 + u1*u1` · 22 `dist = T(1) + cam[9]*rsq + cam[10]*rsq*rsq` · 23 `err[0] = w * (u0*dist*cam[6] + cam[7] - feat[0])` · 24 `err[1] = w * (u1*dist*cam[6] + cam[8] - feat[1])`
The reverse sweep is statements 24 down to 1, with the branch mirrored using the same `b1`.

TBR: every local is live at its reverse position, and no local or output slot is assigned twice. `b1` is recorded once from `theta2.v`. `y0`, `y1` and `y2` are assigned once per arm. `err[0]` and `err[1]` are pure output slots, written once and never read, so they need no snapshot. There is no external state and there are no loops.

Args: cam: shared-scattered, X: shared-scattered, w: private, err: private. `feat` is R7 data (`const T (&feat)[2]`) and receives no accumulation.

Depends on: none

Tests: V1 max rel err 7.85514e-08 (11 points, 2 outputs) | V2 max abs err 3.41061e-13 | V3 ok. All 829 assertions pass, and the full ctest suite passes 12 of 12.

Status: review

Judgement calls:
1. **`cam` and `X` are shared-scattered, not private.** Our tool (`bench/gradbench/aad/ba.cpp`) sends observation i to camera `obs[2i]` and point `obs[2i+1]`. Many observations therefore share each camera and point, so a per-observation kernel accumulates into them from several threads. They are not uniform, because each thread reads a different camera or point. `w` and `err` belong to one observation each.
2. **Locals that exist on only one arm.** The forward declares `theta, c, s, v0, v1, v2, vp` inside the `theta2 > 0` arm. The adjoint declares them as `aad::ad<T>` before the branch and assigns them on that arm only, so they are unassigned and unread on the else path. I read R1 ("assigned once on every path") as allowing this, since no path assigns them twice. The alternative was to invent else-arm assignments the forward does not have.
3. **`feat` is not a driver argument in the test.** Its adjoint is never accumulated (R7), so as a flattened `_io` argument V1 would compare the finite difference (−w) against 0 and fail. It is instead a fixed constant, `ba_feat = {12.5, -7.25}`, shared by the forward and adjoint lambdas, in the same packing style as `test_ring_fractions.cpp`.
4. **Where the `r = 0` points go.** At `r = 0` the value and first derivative are exact on both arms, so it is not a true kink. It is still the point where `b1` flips, so it appears in the V2/V3 points only. The V1 points on the Rodrigues arm with small rotation are `r = (1e-3, -2e-3, 1.5e-3)` (about 55h per component) and `r = (0, 0, 1e-3)`.

No transitive STALE dependents: `check_stale.py` reports "registry OK", with only PENDING lines for the other GradBench functions. Nothing was committed.