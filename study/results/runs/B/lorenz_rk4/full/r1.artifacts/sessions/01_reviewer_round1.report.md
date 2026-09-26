## Review: lorenz_rk4_adj — APPROVE

I'm approving: every rule check passes and the host tests (V1–V3) pass. I did not run the device check (V4).

**Independent SSA/TBR agree:** yes, no differences. My own analysis from the forward function matched the adjoint:
- **Math:** only `+ - * /`, so no partials.md rows apply and there are no kinks, branches or domain limits.
- **Loop:** fixed trip count `N`. The carried state `x, y, z` becomes `[N+1]` arrays and the 21 per-step locals (k1x…k4z, x2…z4) become `[N]` arrays, all stored per iteration. Stage values have to be kept because the reverse sweep needs them.
- **Constants:** `h` is a plain `T` constant.
- **Output:** `out = +z[N]`.
- **ARGS:** x0, y0, z0 private; sigma, rho, beta uniform. The registry's shared list is empty.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each array element is assigned once; the inputs are only read (`x[0] = +x0`, etc.); `out` is assigned once at `src/adjoint/lorenz_rk4_adj.hpp:69`.
- **R3:** the permission layer blocked my scripted diff, so I compared all 24 loop statements and the 3 boundary statements by eye. Each reverse line has exactly the same expression text as its forward line, in reversed order:
  - loop body: lines 44–67 mirror lines 96–73;
  - boundary: `adj(out)` at 71 mirrors line 69, and `adj(z[0])`, `adj(y[0])`, `adj(x[0])` at 98–100 mirror lines 42–40.
- **R5:** fixed loop over the compile-time `N`, reversed as `N-1 … 0`.
- **R7:** constants are `T(0.5)`, `T(6)` and `T(2)`, a `constexpr double lorenz_dt`, and `const T h`.
- **R8:** no bare `ad<T>` on any right-hand side.
- **R9:** none of the forbidden tokens appear, and there is no `aad::shared`, which is correct because the shared list is empty.
- **Structure and format:** the body is exactly the TBR/ARGS lines followed by the forward and reverse sweep markers. The signature follows DESIGN §4 (six inputs in place, then the trailing `ad<T>& out`). The TBR line lists locals only and ARGS lists the six inputs in signature order without `out`; both are single lines.

**Tests** (I built the tree and ran `ctest -R adjoint_lorenz_rk4 -V`):

| Case | V1 max rel err (10 points) | V2 max abs err | V3 |
|---|---|---|---|
| N=32 | 1.81e-9 | 2.66e-15 | ok |
| N=1 | 6.20e-11 | 1.11e-16 | ok |

- 6/6 test cases and 440/440 assertions passed, and `check_stale.py` reports "registry OK".
- The test includes `verify.hpp` and states no tolerance of its own. Its input domain is reasonable for a polynomial function.
- The test has two hand-chosen points: the classical start and the origin equilibrium. It needs no kink points (no kinks) and no aliasing case (no index parameters).
- I did not check that `verify.hpp` is byte-for-byte unmodified, because this directory is not a git repository and I had nothing to compare against.

**Findings:** none.
- One point you might misread in the TBR line: it has no "n recorded" item. That is correct for a fixed loop, which uses the compile-time `N` with no recorded count, as in the fixed-loop canonical form, so it is not a finding.

**Summary for reviewer_notes:** SSA/TBR independently confirmed (fixed RK4 loop, x/y/z + 21 stage locals stored per step, h R7), exact mirror by eye, R1–R9 clean, V1 ≤1.8e-9, V2 ≤2.7e-15, V3 ok for N=32 and N=1; V4 not run.