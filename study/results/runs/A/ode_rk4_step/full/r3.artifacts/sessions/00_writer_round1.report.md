## ode_rk4_step_adj
Files: `/tmp/aad-study/A-ode_rk4_step-full-r3/src/adjoint/ode_rk4_step_adj.hpp` (new), `/tmp/aad-study/A-ode_rk4_step-full-r3/tests/adjoint/test_ode_rk4_step.cpp` (new), `/tmp/aad-study/A-ode_rk4_step-full-r3/adjoints.toml` (entry changed from `pending` to `review`; hash `d1cbd660c52c…` set by `--update`)
SSA:
1. `yp[0] = +y[0]` (snapshot)
2. `k1[0] = +x[0]`
3. `k2[0] = +x[0]`
4. `k3[0] = +x[0]`
5. `k4[0] = +x[0]`
6. `y[0] = yp[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0])`
Loop `i = 1..N-1` (reverse loop runs `i = N-1..1`):
7. `yp[i] = +y[i]` (snapshot)
8. `k1[i] = x[i] * yp[i-1]`
9. `k2[i] = x[i] * (yp[i-1] + T(0.5) * h * k1[i-1])`
10. `k3[i] = x[i] * (yp[i-1] + T(0.5) * h * k2[i-1])`
11. `k4[i] = x[i] * (yp[i-1] + h * k3[i-1])`
12. `y[i] = yp[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i])`
TBR:
- `yp[i]` is the snapshot of `y[i]` taken before its update (R6). It is stored per iteration and still live when `k1[i+1]`, `k2[i+1]`, `k3[i+1]` and `k4[i+1]` need it (R5).
- `k1[i]`, `k2[i]`, `k3[i]` and `k4[i]` are stored per iteration (R5). `k1[i-1]`, `k2[i-1]` and `k3[i-1]` are still live when `k2[i]`, `k3[i]` and `k4[i]` need them.
- Each `y[i]` is written once and appears on a right-hand side only in its snapshot.
- Statements 6 and 12 are linear with constant coefficients (`h` is R7), so they need no values.
Args: y: private (in-out array), x: private; h is R7, with no accumulation
Depends on: none (`shared = []`)
Tests: V1 max rel err 2.13487e-11 (10 points, 5 outputs) | V2 max abs err 3.33067e-16 | V3 ok (3/3 test cases, 710/710 assertions)
Status: review
Judgement calls:
1. **Loop carries.** The forward copies `yprev = yi` and `k1..k4 = k*i` at the end of each iteration. I turned these into array indices (`yp[i-1]`, `k*[i-1]`) instead of writing extra `+` copy statements. The starting values (`yprev = y[0]`, `k1..k4 = x[0]`) are kept as `+` copies, in the loop canonical form's `s[0] = +x0` shape; `yp[0]` also serves as the R6 snapshot of `y[0]`.
2. **Where `y[i]` is written.** Each `y[i]` is updated in place at the forward's own position, right after its snapshot, per the Snapshot canonical form (`grid[j] = g0 + x`). I did not collect the updates and write them all back at the end.
3. **`x` is private, not uniform.** Each problem instance owns its ODE parameters, and the driver accumulates across RK4 steps one after another, not across threads. The adjoint body is the same either way.
4. **`h` is fixed in the test.** The `_io` drivers differentiate every flat argument, so `h` cannot be one of them: V1 would compare a nonzero finite difference against an adjoint of 0. The test fixes `h = 0.5` (GradBench with s = 4) and flattens `y[5]` (in-out) and `x[5]` (inputs) into 10 driver arguments, following the `ring_fractions` test. Only this one `h` value is tested.
5. **Stack size at GradBench sizes (report only, not changed).** The adjoint keeps 5·N `ad<T>` locals on the stack, 80·N bytes for `double`. At GradBench's N = 100000 that is 8 MB, the usual default stack limit, so the A3 gradient wiring will likely overflow the stack there. R5 needs per-iteration storage and allocation is not allowed in `src/`, so fixing this is a design decision, not something I can change here.

Registry check: `check_stale.py` reports `registry OK` and no `STALE (transitive)` dependents; the other six GradBench entries are still `PENDING`. Nothing is committed.