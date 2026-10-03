## Review: lorenz_rk4_adj — APPROVE

I approve this adjoint. One caveat: I could not rebuild it, so the test results below come from the binary already in `build/`. Rebuild and re-run before you set `verified`:

```
cmake --build build -j && ctest --test-dir build -R adjoint_lorenz_rk4
```

**Independent SSA agrees:** yes, statement for statement.
- **My SSA from the forward function:**
  - State `x/y/z[N+1]` is stored per step, with `x[0] = +x0` and so on.
  - The 21 stage values (`k1x … k4z`, `x2 … z4`) each get their own `[N]` array.
  - `h` is a plain `T` constant, and `S(0.5)`/`S(6)`/`S(2)` become `T(0.5)`/`T(6)`/`T(2)`.
  - The return value is written once to the trailing `ad<T>& out` as `+z[N]`.
- **Math used:** only `+ − * /`. All have rows in `partials.md`, and none has a kink or domain note. There are no branches.
- **One difference (accepted):** I had classified all six inputs as private. The writer's ARGS line has `sigma`, `rho` and `beta` as **uniform**. DESIGN §8 gives "a constant being calibrated" as the example of a uniform parameter, and the Lorenz parameters fit that. Neither class is wrapped in the body and the registry's `shared = []`, so the code is the same either way.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **Shape:** the body is exactly the ARGS line plus the two sweep markers (lines 11–99). The ARGS line is one line, lists the inputs in signature order, and leaves out `out`.
- **Signature:** six `ad<T>&` inputs in their forward positions, then the trailing `ad<T>& out`, with `template <int N, class T>`. This matches DESIGN §4.
- **R1/R2:** each array element is assigned once. Inputs are never assigned, and `out` is assigned once (line 68). No left-hand side appears on its own right-hand side.
- **R3 (mirror):** I compared lines 72–95 with lines 43–66 one by one. The expression text is identical, the order is reversed, and the reverse loop runs `N-1 … 0`. Lines 97–99 mirror lines 38–40 (`z`, `y`, `x`). `h` and `lorenz_dt` are not differentiated and correctly have no mirror.
- **R5:** this is a fixed loop on the template trip count, with per-step storage for the loop-carried state.
- **R7:** every literal is wrapped as `T(...)`. `constexpr double lorenz_dt` is a `constexpr` scalar, which §8 allows.
- **R8:** the grep found no bare `ad<T>` on any right-hand side. Its hits were expressions such as `x[n] * …`, and every value copy is written `+x`.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens, and no `shared` wrapping, which is correct since the registry list is empty.

**Test file:** it includes `verify.hpp`, sets no tolerance of its own, and the domain has no constraints to break. With no kinks, branches or index parameters, it needs no kink or aliasing points. The extra points cover the classical case, the fixed point at the origin and a sub-critical `rho = 0.5`, and both N = 32 and N = 1 are tested. I could not check that `verify.hpp` is unmodified, because there is no git baseline here.

**Tests (my run of `ctest -R adjoint_lorenz_rk4`, from the existing binary):**
- V1 max relative error 8.5e-10 (N32, 11 points) and 3.7e-14 (N1, 10 points): pass.
- V2 max absolute error 1.1e-15 (N32) and 2.2e-16 (N1), condition factor 1: pass.
- V3 ok for both N.
- 462 of 462 assertions passed.

**What was blocked:** both commands that configure and build the tree were refused because this session cannot answer permission prompts. The adjoint itself is fine under the rules whatever the rebuild shows; the caveat only concerns how fresh the test binary is.

**Findings:** none.

**Summary for reviewer_notes:** Fixed-loop RK4 adjoint mirrors the forward exactly; R1–R9 clean; sigma/rho/beta marked uniform (DESIGN §8 calibration parameter, accepted); V1/V2/V3 pass on the existing build, rebuild not possible in the review session.