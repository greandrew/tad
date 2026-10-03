## Review: lorenz_rk4_adj — APPROVE

I approve this adjoint. All 9 test cases pass when I run them, and I found no rule or format violations. The main change from the earlier version is the new `dz = 0.01·x·y·h` term. That term uses the *updated* `x` and `y`, and the adjoint handles it correctly: it uses `x[n+1], y[n+1]` in both sweeps, and the reverse step for `dz` comes right after `z[n+1]` and before `y[n+1]` and `x[n+1]`.

**Independent SSA/TBR agree: yes.** My step-1 list matches the adjoint:
- `x/y/z[N+1]` stored per iteration.
- 22 per-iteration arrays: 12 `k*`, 9 stage points, plus `dz`.
- `h` is a plain `T`.
- `out = +z[N]`.
- The ARGS line has the 6 inputs in signature order, `out` left off, and sigma/rho/beta marked uniform. The registry has `shared = []` and nothing is wrapped in `aad::shared`.
- Only `+ − * /` are used, so there is no kink or domain restriction.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** every array element is assigned once; inputs are never assigned; `out` is assigned once.
- **R3:** I checked adjoint lines 72–102 against 39–70 line by line. The expression text is identical, the order is exactly reversed, and the initial copies are undone as z, y, x.
- **R5:** `N` is a template parameter and the reverse loop runs `N-1 … 0`.
- **R7:** `T(0.5)`, `T(2)`, `T(6)`, `T(0.01)`, and `T h = T(lorenz_dt)`.
- **R8:** the grep only matched lines where the RHS continues with an operator, so there are no bare copies.
- **R9:** none of `atomic`, `__shfl`, `__sync`, `#if`, `shared` appear.
- **Shape:** signature mapping follows §4. The body is the TBR line, the ARGS line, the forward-sweep marker and the reverse-sweep marker, with nothing else. `check_stale.py` reports "registry OK".

**Tests (run by me with `ctest -R adjoint_lorenz_rk4`, 9/9 passed, 1012 assertions):**

| Spec | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| main N=32 | 6.0e-7 (FD-limited at N=32) | 1.1e-14 | ok |
| main N=1 | 4.4e-14 | 1.1e-16 | ok |
| B2 N=32 | 6.4e-8 | 2.2e-15 | ok |
| B2 N=1 | 2.5e-13 | 5.6e-17 | ok |

- The test includes `tests/adjoint/verify.hpp` and sets no tolerance of its own.
- The domain (state near the attractor, parameters near the chaotic regime) is valid.
- No kink points are needed. No aliasing case is needed either, because there are no index parameters.

**Findings:** none. Two small remarks that don't block approval:
1. `tests/adjoint/test_lorenz_rk4.cpp:13–16`: the header comment describes the plain RK4 step and doesn't mention the `dz` term. It is still right that the function is a polynomial with no kinks. Optionally add a sentence about `dz` the next time the test is touched.
2. This directory isn't a git repository, so I couldn't diff `verify.hpp` against a baseline. I confirmed it is included and that the test adds no tolerances, but not that the file is byte-for-byte unmodified.

**Summary for reviewer_notes:** Independent SSA/TBR match incl. new dz term on updated x[n+1], y[n+1] (mirrored between z[n+1] and y[n+1]); 22 per-iteration stage arrays, R7 h; R1–R9 clean; V1 6.0e-7 (N=32, FD-limited), V2 1.1e-14, V3 ok for N=32 and N=1 (main + B2 points).

Two of my commands were blocked by the sandbox, and I worked around both. One redirected a configure log to `/tmp` outside the workspace; I didn't need it because the build tree already existed. The other used `$?`; I reran it as separate commands. Neither affected the review.