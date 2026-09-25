## ba_reproj_adj
Files: written `/tmp/aad-study/A-ba_reproj-full-r3/src/adjoint/ba_reproj_adj.hpp` and `/tmp/aad-study/A-ba_reproj-full-r3/tests/adjoint/test_ba_reproj.cpp`; changed `/tmp/aad-study/A-ba_reproj-full-r3/adjoints.toml` (the `ba_reproj` entry now has `shared = ["cam", "X"]`, `status = "review"` and a forward hash recorded with `--update`).
SSA:
 1 p0 = X[0] − cam[3]
 2 p1 = X[1] − cam[4]
 3 p2 = X[2] − cam[5]
 4 theta2 = cam[0]² + cam[1]² + cam[2]²
 5 b1 = (theta2.v > T(0))
 b1 arm:
 6 theta = sqrt(theta2)
 7 c = cos(theta)
 8 s = sin(theta)
 9 v0 = cam[0]/theta
 10 v1 = cam[1]/theta
 11 v2 = cam[2]/theta
 12 vp = v0·p0 + v1·p1 + v2·p2
 13–15 y0, y1, y2 (Rodrigues)
 else arm:
 13'–15' y0, y1, y2 (first-order form p + r × p)
 16 u0 = y0/y2
 17 u1 = y1/y2
 18 rsq = u0² + u1²
 19 dist = T(1) + cam[9]·rsq + cam[10]·rsq·rsq
 20 err[0] = w·(u0·dist·cam[6] + cam[7] − feat[0])
 21 err[1] = w·(u1·dist·cam[6] + cam[8] − feat[1])
TBR: Every local is SSA and still live at its reverse position. b1 is recorded once from theta2.v (R4). theta, c, s, v0, v1, v2 and vp are assigned only in the b1 arm. y0, y1 and y2 are assigned once in each arm. err[0] and err[1] are pure output slots that are written once and never read, so nothing needs a snapshot. There are no loops or in-place updates.
Args: cam: shared-scattered, X: shared-scattered, w: private, err: private (feat is R7 data and gets no adjoint).
Depends on: none
Tests: V1 max rel err 1.6846e-10 (11 points, 2 outputs) | V2 max abs err 3.55271e-15 | V3 ok
Status: review
Judgement calls:
1. **Classing `cam` and `X` as shared-scattered.** In `bench/gradbench/aad/ba.cpp`, each observation picks its camera and point by index through `obs[]`, so many threads write into the same camera or point. Because of this, every use is wrapped in `aad::shared(...)` in both sweeps and the registry lists them under `shared`. If the planned kernel instead gives each thread its own copy of `cam` and `X` (for example, per-observation Jacobian rows), they could be private. That changes only the wrapping, not any of the math.
2. **Locals that exist in only one branch arm.** theta, c, s, v0, v1, v2 and vp exist only in the forward's `theta2 > 0` arm. I declare them before the branch and assign each once in that arm. On the else path they are never assigned or read. I did not pad the else arm with extra assignments, because the forward has none.
3. **`feat` fixed in the test.** The adjoint signature keeps `const T (&feat)[2]` in place (DESIGN §4, R7). `verify.hpp` has no way to pass an argument that is not differentiated. So the test uses 17 flat slots (11 for `cam`, 3 for `X`, 1 for `w`, 2 for the `err` outputs) and holds `feat` at a fixed test value (0.1, −0.2) in both lambdas, which means `feat` does not vary across the random points.
4. **Branch-point test points.** The else arm is taken only when r = (0,0,0) exactly, where the function is smooth. That point, and a tiny rotation with theta = 1e-8, are used for V2/V3 only. The V1 test points are all on the b1 arm.

The full ctest suite passes (12/12). `check_stale.py` reports "registry OK" with no STALE (transitive) dependents; only the 6 PENDING entries are listed. Nothing was committed.