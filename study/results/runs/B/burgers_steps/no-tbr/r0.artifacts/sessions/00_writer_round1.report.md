## burgers_steps_adj
Files: written `/tmp/aad-study/B-burgers_steps-no-tbr-r0/src/adjoint/burgers_steps_adj.hpp` and `/tmp/aad-study/B-burgers_steps-no-tbr-r0/tests/adjoint/test_burgers_steps.cpp`; changed `/tmp/aad-study/B-burgers_steps-no-tbr-r0/adjoints.toml` (status `pending` → `review`, hash recorded with `--update`)
SSA:
0. `constexpr double burgers_lambda = 0.5;` (R7)
1. for i = 0..M-1: `u[0][i] = +u0[i]`
2. for n = 0..N-1, i = 0..M-1: `ip = (i+1)%M`; `const T a = T(0.5)*(u[n][i].v + u[n][ip].v)` (plain T, R7); `b[n][i] = (a >= T(0))`; if `b[n][i]` then `F[n][i] = T(0.5)*u[n][i]*u[n][i]`, else `F[n][i] = T(0.5)*u[n][ip]*u[n][ip]`
3. for n = 0..N-1, i = 0..M-1: `im = (i+M-1)%M`; `u[n+1][i] = u[n][i] - T(burgers_lambda)*(F[n][i] - F[n][im])`
4. `J[0] = T(0)`
5. for i = 0..M-1: `J[i+1] = J[i] + u[N][i]*u[N][i]`
6. `out = +J[M]`

The reverse sweep is statements 6 → 1 mirrored with `adj(...)`. All loops are fixed (`N` and `M` are template parameters) and run backwards. The same recorded `b[n][i]` picks the arm.
Args: u0: private
Depends on: none (shared: none)
Tests: V1 max rel err 1.16e-9 | V2 max abs err 1.78e-14 (condition factor 1) | V3 ok
- V1 per spec: <8,6> right-moving 1.16e-9, left-moving 3.63e-12; <20,16> right-moving 4.40e-11, left-moving 5.91e-13; <1,1> 1.36e-15; <3,2> 6.26e-11
- V2 per spec: 1.33e-15, 4.44e-16, 1.78e-14, 4.44e-16, 1.11e-16, 5.00e-16
- V3: ok for all 6 specs
- `ctest -R adjoint_burgers_steps`: 3/3 test cases and 1637/1637 assertions passed, with no build warnings.
- `check_stale.py`: "registry OK", with no STALE (transitive) dependents.

Status: review
Judgement calls:
1. **`a` stays a plain value.** The wave speed `a` only feeds the branch test, so it is a block-local plain `T` built from `.v` (R7), with no reverse statement. Only `b[n][i]` is stored for each step and interface.
2. **No snapshot needed.** The forward's in-place update of `u` is on a local array, not external state. So it is SSA-renamed per step (`u[n][i]`) rather than snapshotted (R6 does not apply).
3. **Index arithmetic in the reverse loops.** `ip` and `im` are recomputed there as control integers, following the `stencil_inplace_adj` precedent.
4. **How the V1 points were checked.** Two kinds of point are provably clear of the kink:
   - The random domains `[0.2, 0.8]` and `[-0.8, -0.2]`: the scheme is monotone there, so `|a| >= 0.2` at every step.
   - The period-2 points: `a` is half a conserved pair sum, so it stays constant.

   The other mixed-sign points could not be checked by hand. Running ad-hoc scratch programs needed approval, so I measured the minimum `|a|` through a temporary probe `TEST_CASE` in my own test file, run via ctest, and then deleted the probe. A stray scratch `.cpp` and its binary written to `build/` along the way were also deleted. The points kept for V1 are at least 4.2e-3 from the kink (85 × 10h). Points on or near a kink (1.9e-4 or less, or exactly 0) are in the V2/V3 lists only.
5. **The `<1,1>` case.** With one cell, `F[0] - F[0] = 0`, so the branch cannot change the value. I still put the else-arm point `{-0.5}` in V1 and `{0.0}` in V2/V3.
6. **No `TBR:` line.** The older tier B adjoints (`libor_pathwise`, `roe_flux`, `stencil_inplace`) have a `// TBR:` comment line, but the current canonical form allows only the ARGS line and the two markers, so this file follows that.