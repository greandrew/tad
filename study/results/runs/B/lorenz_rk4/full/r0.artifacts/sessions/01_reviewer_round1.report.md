## Review: lorenz_rk4_adj — APPROVE

I found no rule violations, and all three host tests pass (V1, V2, V3). I approve the adjoint as written; nothing needs changing.

**Independent SSA/TBR agree: yes** (no differences). I wrote down my own analysis from the forward function before reading the adjoint, and the adjoint matches it:
- **SSA:** the loop-carried state is stored as `x[N+1]`, `y[N+1]`, `z[N+1]`, starting from `x[0] = +x0` etc. Each of the 21 per-step values (`k1x`…`k4z`, `x2`…`z4`) has its own array of size `[N]`. `h` is a plain `T` constant, and the output is `out = +z[N]`.
- **TBR:** the reverse sweep needs the stored state and the stage values (`x2`…`z4`) at each step. There is no external state, so nothing needs a snapshot.
- **Math:** only `+ − * /`, dividing only by the constant `T(6)`. There are no library math functions, so no `partials.md` rows apply and there are no kinks or domain limits to test.
- **Arguments:** `x0`, `y0` and `z0` are private. `sigma`, `rho` and `beta` could be private or uniform; the writer chose uniform, which is valid. The registry's `shared` list is empty, which is correct.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **Body shape:** the body is exactly the two-line TBR/ARGS block, then `// ---- forward sweep ----`, then `// ---- reverse sweep ----`. The comments on lines 1–4 sit outside the function.
- **R1 / R2:** every array element is assigned once, the inputs are never assigned, and `out` is assigned once. No statement reads the element it writes (`x[n+1]` reads only `x[n]`).
- **R3 (mirror):** I checked all 24 loop statements, the three initialisations and the output by eye. The reverse sweep (lines 71–100) is the forward sweep (lines 40–69) in reverse order with identical expression text. My mechanical diff of this was blocked, as noted above.
- **R5:** the loop has a fixed trip count `N` (a template parameter), keeps storage for every step, and the reverse loop runs `N-1 … 0` with no exit test.
- **R7:** constants are written `T(0.5)`, `T(2)`, `T(6)` and `const T h`; `lorenz_dt` is a `constexpr` scalar.
- **R8:** value copies use `+x0`, `+z[N]` and so on, and no statement copies a bare `ad<T>`.
- **R9:** there are no atomics, warp intrinsics or `#if` lines, and no `aad::shared` calls, which matches the empty `shared` list.
- **Signature:** `template <int N, class T>`, with the six inputs in forward order and a trailing `ad<T>& out`.
- **TBR/ARGS format:** exactly two lines. The TBR line names only locals, and the ARGS line lists all six inputs in signature order and leaves out `out`.

**Tests (run by me with `ctest -R adjoint_lorenz_rk4 -V`):**

| Check | N = 32 | N = 1 |
|---|---|---|
| V1 max rel err (11 points) | 1.21e-9 | 2.06e-14 |
| V2 max abs err (condition factor 1) | 1.55e-15 | 1.11e-16 |
| V3 | ok | ok |

- All 516 assertions pass, and `tools/check_stale.py` reports "registry OK".
- The test includes `verify.hpp` and sets no tolerance of its own. The domain covers the classical chaotic regime, and the hand-chosen points include the classical start, a point near a fixed point, `rho = 0.5` and the origin.
- No kink points or aliasing case are needed, since there are no branches, kinks or index parameters.
- I didn't run the device test (V4) because no CUDA build trees were in scope for this review.

**Findings:** none.
- One minor point that doesn't count as a finding: the TBR line lists `h` ("plain-T R7 constant … never reassigned"). That is allowed because `h` is a local, but it isn't needed.

**Summary for reviewer_notes:** Fixed RK4 loop with every step stored as SSA arrays; the reverse sweep mirrors the forward exactly; R1–R9 clean; V1 1.2e-9 / V2 1.6e-15 / V3 ok for N = 32 and N = 1; sigma, rho and beta classed uniform.