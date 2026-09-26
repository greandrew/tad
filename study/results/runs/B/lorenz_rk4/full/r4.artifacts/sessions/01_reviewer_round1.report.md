## Review: lorenz_rk4_adj — APPROVE

**Independent SSA/TBR agree:** yes, with one difference that isn't a finding. I worked out the SSA before opening the adjoint:
- The loop-carried `x`, `y`, `z` become per-iteration arrays `x[N+1]`, `y[N+1]`, `z[N+1]`, starting from `+x0`, `+y0`, `+z0`.
- All 21 RK stage locals (`k1x`…`k4z`, `x2`…`z4`) need their own `[N]` arrays. The product partials (`sigma*(y−x)`, `x*(rho−z)`, `x*y`, `beta*z`) need the stage values at the reverse position, and each stage local is its own SSA local.
- `h`, `T(0.5)`, `T(2)` and `h/T(6)` are plain-`T` constants.
- The function only uses `+ − *` (partials.md rows 14–16) and a constant division, so there are no kinks, domain limits, branches, snapshots or shared arguments.

The adjoint matches all of this.

The difference: I would have marked all six arguments `private`. The writer marked `sigma`, `rho` and `beta` as `uniform`. That is defensible, since these are the model parameters you would calibrate across points. It doesn't change the adjoint body, where both classes accumulate thread-privately, and registry `shared = []` is right either way.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok

- **Structure:** the body is exactly the TBR/ARGS lines, `// ---- forward sweep ----`, then `// ---- reverse sweep ----`.
- **R1/R2:** every array element and `out` is assigned once, the inputs are never assigned, and no left-hand side appears on its own right-hand side.
- **R3:** I checked all 24 loop statements one by one (lines 44–67 against 96–73). The expression text is identical, the order is reversed, and `out` and the initial copies (lines 69/71 and 40–42/98–100) mirror correctly. The forward sweep also matches the source: `x3` and `x4` start from `x[n]`, and the weights are 1/2/2/1.
- **R5:** the trip count is the template parameter `N` with an `int` index, and the reverse loop runs `N−1…0`.
- **R7:** constants are written `T(0.5)`, `T(2)`, `T(6)`; `lorenz_dt` is a `constexpr` scalar, which §8 allows.
- **R8:** every value copy uses `+` (lines 40–42, 69, 71, 98–100).
- **R9:** there are no atomic, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared`, which is correct for an empty `shared` list.
- **Signature:** six inputs, then a trailing `ad<T>& out`; `template <int N, class T>` matches the forward.
- **Format:** exactly two lines. The TBR line lists only locals, and the ARGS line lists the six inputs in signature order without `out`.

I checked R8, R9 and the mirror by reading the file rather than with grep/diff scripts. Those Bash calls were blocked because they needed approval, and my instructions limit Bash to building and running tests anyway.

**Tests:**
- The test includes `tests/adjoint/verify.hpp` and sets no tolerance of its own. It calls `v1/v2/v3` directly for fixed `N` = 32 and 1, which is equivalent to the macro. I couldn't compare checksums against other trees (that command was also blocked), but reading the file shows the stock harness with the §9 constants.
- The domain is the chaotic regime, and the function has no constraints to respect. The hand-picked points are the classical start, the origin, the fixed point C+ and a ρ < 1 case. No kink or aliasing points are needed.

As run by me (`ctest -R adjoint_lorenz_rk4 -V`):

| N | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| 32 | 4.6e-9 (12 points) | 4.4e-15 | ok |
| 1 | 3.2e-11 | 1.1e-16 | ok |

All 6 test cases passed. `check_stale.py` reports `registry OK` (lorenz_rk4 not stale). V4 (device) was not run.

**Findings:** none.

**Summary for reviewer_notes:** Exact mirror with per-step storage of state and all 21 RK stages (R5); no branches or kinks; V1 4.6e-9 / V2 4.4e-15 / V3 ok at N=32 and N=1; sigma, rho and beta marked uniform (acceptable).