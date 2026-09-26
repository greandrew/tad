## Review: lorenz_rk4_adj — APPROVE

The adjoint is correct and follows every rule. The tests all pass, so the main agent can set the registry entry to `verified`.

**Independent SSA/TBR agree:** yes, no differences.
- **SSA:** my SSA matches the writer's exactly.
  - The loop state is renamed to `x[N+1], y[N+1], z[N+1]`, set up with `+x0`, `+y0`, `+z0`.
  - Each of the 21 stage and `k` values gets its own slot per step: `k1x[N] … k4z[N]` and `x2[N] … z4[N]`.
  - The step `h` stays a plain `T` constant.
- **TBR:** all of those locals are stored per step (R5), and there is no external state.
- **ARGS:** all six inputs are private. The registry lists none as `shared`, and the return `out` is correctly left off the ARGS line.
- **Math functions:** none. The function only uses `+ − *` and divides by constants, so there are no kinks, branches or domain limits.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** I compared every reverse line with its forward line (73↔67 through 96↔44, 98–100↔40–42, 71↔69). The text is identical and the order is exactly reversed.
- **R5:** the loop is fixed at `N`, a template parameter. The reverse loop runs `N-1 … 0` with no exit test.
- **R7:** `constexpr double lorenz_dt` is a `constexpr` scalar, which §8 allows. It is only used to build the plain-`T` constant `h`, exactly as the forward does.
- **R8:** the grep for `= v;` and `= v[i];` finds only full expressions that start with an array element. No line copies an `ad<T>` object.
- **R9:** no forbidden tokens. The registry lists nothing as `shared` and nothing is wrapped.
- **Signature (§4):** the six inputs stay in place as `ad<T>&`, followed by one trailing `ad<T>& out`. `N` is a template parameter.
- **Format:** the body is exactly the TBR line, the ARGS line, the forward-sweep marker and the reverse-sweep marker. There are no continuation lines and no inputs on the TBR line.

**Tests (run by me):** the build is clean and `adjoint_lorenz_rk4` passes (3 test cases, 528 assertions). `check_stale.py` reports "registry OK".

| Check | N = 32 | N = 1 | Limit |
|---|---|---|---|
| V1 max relative error (12 points) | 2.82e-8 | 8.08e-11 | 1e-6 |
| V2 max absolute error | 7.1e-15 | 1.1e-16 | 1e-12 · scale |
| V3 | ok | ok | — |

- The test includes `verify.hpp`, which predates this derivation and has the §9 tolerances. The test states no tolerance of its own.
- The domain is the chaotic regime, which is sensible since the function has no constraints.
- No kink points are needed because there are no kinks.
- No aliasing case is needed because there are no index parameters.
- The hand-chosen points cover the classical start, the origin fixed point, a mirrored start and a non-chaotic value of ρ.
- I did not run V4 (device) because this review only covered the host build.

**Findings:** none.

Two of my shell commands were blocked because they needed approval and there was no way to give it. One used `cd` plus relative-path reads; I redid it with absolute-path reads. The other hashed `verify.hpp` against sibling study directories; I dropped that comparison. The only effect is that I judged `verify.hpp` unmodified from its date and matching tolerances, not by comparing it with another copy.

**Summary for reviewer_notes:** Fixed-N RK4 loop with per-step SSA storage of the state and all 21 stage/k locals; reverse sweep is an exact text mirror; all 6 inputs private, no math functions or kinks; V1 2.8e-8 (N32) / 8.1e-11 (N1), V2 ≤ 7.1e-15, V3 ok.