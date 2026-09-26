## ode_rk4_step_adj
Files: written `/tmp/aad-study/A-ode_rk4_step-full-r4/src/adjoint/ode_rk4_step_adj.hpp` and `/tmp/aad-study/A-ode_rk4_step-full-r4/tests/adjoint/test_ode_rk4_step.cpp`; changed `/tmp/aad-study/A-ode_rk4_step-full-r4/adjoints.toml` (entry set to `status = "review"`, hash `d1cbd660c52c…` recorded with `--update`)
SSA: forward sweep, in order:
 1. `yp[0] = +y[0]` (the forward's `yprev = y[0]`; snapshot of the in-out slot, R6/R8)
 2. `k1[0] = +x[0]`
 3. `k2[0] = +x[0]`
 4. `k3[0] = +x[0]`
 5. `k4[0] = +x[0]`
 6. `y[0] = yp[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0])`
 Loop `i = 1 … N-1`:
 7. `yp[i] = +y[i]` (the forward's `yi = y[i]`; snapshot before the update)
 8. `k1[i] = x[i] * yp[i - 1]`
 9. `k2[i] = x[i] * (yp[i - 1] + T(0.5) * h * k1[i - 1])`
 10. `k3[i] = x[i] * (yp[i - 1] + T(0.5) * h * k2[i - 1])`
 11. `k4[i] = x[i] * (yp[i - 1] + h * k3[i - 1])`
 12. `y[i] = yp[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i])`
 The forward's end-of-iteration copies (`yprev = yi`, `k1 = k1i` and so on) become the `[i-1]` indexing, so they are not statements. The reverse sweep is the loop reversed (12, 11 … 7) for `i = N-1 … 1`, then 6, 5 … 1, with `adj()` on the left-hand side and the same expression text.
TBR: `yp[i]` snapshots the in-out slot `y[i]` before its update (R6), is stored per iteration and stays live (R5). `k1[i]`, `k2[i]`, `k3[i]`, `k4[i]` are stored per iteration (R5). Each `y[i]` is written once and only read by its own snapshot statement, whose partial is 1, so no overwritten value is ever needed. The reverse iteration for `i` changes only `y[i].a`: `adj(y[i])` uses up the seed, then `adj(yp[i]) = +y[i]` writes the pre-state adjoint into the now-empty slot. `yp[i]` has all its contributions (from iteration `i+1` and from statement 12) before its own reverse statement runs. There are no branches, no composite calls, and only `+`, `*` and `pos` nodes.
Args: y: private (in-out array); x: private; h: R7 constant, receives no adjoint, not listed
Depends on: none (`depends_on = []`, `shared = []`)
Tests: V1 max rel err 2.13282e-11 (h=0.5), 7.57094e-12 (h=0.02) | V2 max abs err 2.22045e-16 (both h) | V3 ok (both h)
Status: review
Judgement calls:
- **`h` is not a driver argument.** It is R7, but the `_io` drivers differentiate every flattened argument, so V1/V2 would fail on it. The test fixes it per spec instead and runs two specs: h = 0.5 (GradBench s = 4) and h = 0.02 (s = 100).
- **Test shape.** The test uses N = 5. `y[0..4]` are io slots and `x[0..4]` pure inputs, packed into arrays by lambdas the way `test_ring_fractions.cpp` does it. The domain is y ∈ [-1, 2] and x ∈ [-2, 2]; there are no constraints or kinks. The hand-picked points are GradBench's `y(0) = 0` with `x = 1`, the cmpad analytic state `y_i = 1/(i+1)!` at t = 1, and one mixed-sign interior point.
- **`x` classified private, not uniform.** One ODE instance per thread owns its own parameter vector. If a kernel ever has many threads sharing one `x`, it should be reclassified as uniform, which is a registry/ARGS change only.
- **Where the snapshots go.** `yp[i] = +y[i]` sits where the forward reads `y[i]` (start of each iteration), not in a separate loop at the top. `y[i]` is not written before iteration `i`, so both placements are equivalent. The slot is written back once as an expression over locals, which DESIGN §4 allows. The forward's four copies of `x[0]` are kept as four separate SSA statements rather than merged.

`check_stale.py` reports `registry OK` with no STALE (transitive) dependents; the only other entries it lists are the six `PENDING` gradbench functions. The full ctest suite passes, 12/12. Nothing was committed.