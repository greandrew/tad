## Review: lorenz_rk4_adj — APPROVE

I approve this adjoint: I found no rule violations and no format problems, and V1–V3 pass. V4 was not run.

**Independent SSA/TBR agree:** yes, with one difference in argument classification, which I don't count as a finding.
- **My step-1 analysis:**
  - The loop has a fixed trip count from the template parameter `N`.
  - x, y and z carry across iterations, so they need storage `x/y/z[N+1]`, starting from `+x0/+y0/+z0`.
  - All 21 values computed inside each iteration need their own `[N]` array, because the products (`x*(rho-z)`, `x*y`, `beta*z`, `sigma*(y-x)`) need the values from that iteration in the reverse sweep.
  - `h`, `0.5`, `2` and `6` are plain `T` constants (R7).
  - There is no external state, no branch, no math function (so no partials.md rows and no kinks), and nothing is shared.
  - The adjoint matches all of this.
- **The difference:** I classed all six arguments as private. The ARGS line marks `sigma`, `rho` and `beta` as `uniform`. That is a valid class and a reasonable one for model parameters being calibrated. The body is the same either way (plain `+=`), and the registry's `shared = []` is consistent with both.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **Structure:** the body is exactly the TBR/ARGS lines followed by the two sweep markers (`src/adjoint/lorenz_rk4_adj.hpp:11–100`). Lines 1–4 are plain `//` comments above the function, not inside the body.
- **R1/R2:** every array element is assigned once. `out` is assigned once (line 69), and the inputs are never assigned. The left-hand side `x[n+1]` never appears on its own right-hand side, which reads `x[n]`.
- **R3:** I compared the reverse sweep (lines 71–100) with the forward (lines 40–69) statement by statement. The expressions are textually identical, in exactly reversed order, with `adj()` on the left and the loop running `N-1 … 0`.
- **R5:** this is the fixed form, with storage per iteration and no exit test.
- **R7:** `h` is `const T` from a `constexpr` scalar, and the literals are `T(0.5)`, `T(2)` and `T(6)`.
- **R8:** every value copy uses `+x0/+y0/+z0/+z[N]`, and no right-hand side is a bare `ad<T>`.
- **R9:** there are no `atomic`, `__shfl`, `__sync` or `#if` tokens and no `aad::shared`, which matches `shared = []`.
- **Signature:** it is `<int N, class T>`, then the six inputs as `ad<T>&` in the forward's order, then a trailing `out` (DESIGN §4).
- **TBR/ARGS format:** exactly two lines. The TBR line lists only locals, `;`-separated. The ARGS line names all six inputs in signature order and leaves out `out`.

**Tests:** I ran `ctest -R adjoint_lorenz_rk4 -V` myself; all 560 assertions passed.

| Test | N = 32 | N = 1 |
|---|---|---|
| V1 max relative error (12 points) | 9.78e-10 | 5.0e-14 |
| V2 max absolute error (condition factor 1) | 1.1e-15 | 1.1e-16 |
| V3 | ok | ok |

- `check_stale.py` reports `registry OK`.
- The test includes `verify.hpp` and declares only a domain and extra points. The `spec` struct has no tolerance field, so the test cannot set one.
- There are no domain constraints, branches or kinks, so no kink points are needed. There are no index parameters, so no aliasing case is needed.
- The hand-chosen points cover the classical case, the origin (a fixed point), the fixed point C+ and a point with negative x0 and y0. The all-zero point is used in V2/V3 only.
- V4 (device) was not run.

**Findings:** none.

**Not done:**
- Two Bash commands were denied because they need approval that nobody can give in this session: a grep/cat command using a shell variable, and a build-and-test command chained with `&&`. I ran the build and ctest as separate commands instead, and did the R8/R9 token checks by reading the full adjoint rather than with grep.
- I could not confirm that `verify.hpp` is unmodified: the directory is not a git repository, so there is no pristine copy to diff against. The header does say the writer never edits it.

**Summary for reviewer_notes:** Fixed-loop RK4 adjoint matches its forward statement for statement with all 24 per-iteration arrays stored; R1–R9 and TBR/ARGS format ok (params marked uniform); V1 9.8e-10 (N32), V2 1.1e-15, V3 ok for N=32 and N=1; V4 not run.