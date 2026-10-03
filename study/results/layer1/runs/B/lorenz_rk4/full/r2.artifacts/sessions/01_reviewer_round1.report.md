## Review: lorenz_rk4_adj — APPROVE

I approve this adjoint. It follows all nine rules, the TBR/ARGS lines agree with my own analysis, and all V1–V3 tests pass when I run them.

**Independent SSA/TBR agree:** yes. The only differences are in how things are described:
- **Stage values:** I found that the values of the k stages (k1x … k4z) are never read by any partial. They are used linearly with constant coefficients, so their per-step array slots only hold adjoints. The TBR line says "stored per iteration" for them. That is true, just coarser than it could be.
- **Argument classes:** sigma, rho and beta are listed as `uniform`, where I had defaulted to *private*. Both readings are defensible, and `uniform` agrees with the registry's `shared = []`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok (no shared leaves)

- **Shape:** the body is exactly the TBR/ARGS lines, `// ---- forward sweep ----`, then `// ---- reverse sweep ----`. The signature is `<int N, class T>` with the six inputs as `ad<T>&` in forward order and a trailing `out`.
- **R1/R2:** each array element and `out` is assigned exactly once, and no input is ever assigned. `x[n+1]` and `x[n]` are distinct SSA locals, so no statement reads what it writes.
- **R3:** I compared all 28 statement pairs line by line (for example forward 44↔96, 65↔75, 40↔100, 69↔71). The expression text is identical, the order is fully reversed, and the loop runs `N-1 … 0`.
- **R5:** the trip count is the template parameter `N` and the index is an `int`. The state arrays are `[N+1]` and the 21 stage locals are `[N]`.
- **R7:** the literals are `T(0.5)`, `T(2)` and `T(6)`. `h` is a plain `T`. `lorenz_dt` is the forward's own `constexpr double`, which §9 allows as a constexpr scalar.
- **R8:** every copy is written `+x0`, `+y0`, `+z0` or `+z[N]`. The grep hits for `= x[…` are all operands of longer expressions, not bare copies.
- **R9:** there are no `atomic`, `__shfl`, `__sync` or `#if` tokens.
- **Math:** only `+ - * /`, all of which have rows in `partials.md` with no kink or domain notes. There are no branches and no index parameters, so the test needs no kink points and no aliasing case.
- **TBR/ARGS format:** both are single lines. The TBR line names only locals and does not list an input. The ARGS line lists x0, y0 and z0 as private and sigma, rho and beta as uniform, in signature order, and leaves out `out`.

**Tests (my run, host, Release):**

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| N=32 | 1.14e-8 (12 points) | 8.88e-15 | ok |
| N=1 | 8.93e-11 (12 points) | 1.11e-16 | ok |

- **Totals:** 6 of 6 test cases and 528 of 528 assertions pass. `check_stale.py` reports "registry OK" with lorenz_rk4 not stale. I did not run V4; no device tree was configured for this review.
- **Test file:** it includes `verify.hpp`, which is untouched (last modified 09-23, with the §9 tolerances hard-coded). It sets no tolerance of its own.
- **Domain and hand points:** the polynomial has no constraints to respect. The hand-chosen points are the classical start, the origin equilibrium, a point on the attractor and a sub-critical ρ = 0.5.
- **Narrowed domain:** the writer narrowed ρ to [25, 32] after a finite-difference truncation miss at ρ = 21.8, and says the error shrank by h² as h did. That is plausible and not an adjoint error, since V2 checks against the dual forward at every point. The narrowing still reduces how much of the input space V1 covers.

**Findings:** none that block approval. Two non-blocking notes:
1. `src/adjoint/lorenz_rk4_adj.hpp:11` (TBR precision, not a rule violation): the k-stage items could read "slot only (value not read)" instead of "stored per iteration". No fix required.
2. `src/adjoint/lorenz_rk4_adj.hpp:16–39` (device note, not a rule violation): at N=32 the arrays hold about 771 `ad<double>` values, roughly 12 KB per thread. That is fine on the host but will spill to local memory on the device. Worth recording if a V4 kernel is added.

**Summary for reviewer_notes:** Exact R3 mirror of the RK4 Lorenz loop with per-step storage of state and all 21 stage locals (R5); host V1 ≤1.1e-8, V2 ≤8.9e-15, V3 ok for N=32 and N=1; no rule findings.