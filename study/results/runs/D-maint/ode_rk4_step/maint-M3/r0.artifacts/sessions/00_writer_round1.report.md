## ode_rk4_step_adj
Files: re-derived `/tmp/aad-study/D-maint-ode_rk4_step-maint-M3-r0/src/adjoint/ode_rk4_step_adj.hpp`. Changed the description comment in `/tmp/aad-study/D-maint-ode_rk4_step-maint-M3-r0/tests/adjoint/test_ode_rk4_step.cpp` (spec unchanged). Changed the `ode_rk4_step` entry in `/tmp/aad-study/D-maint-ode_rk4_step-maint-M3-r0/adjoints.toml` and recorded the new hash `4928fcc581bb…` with `--update`.
SSA:
1. `yi[0] = +y[0]`
2. `k1[0] = +x[0]`
3. `k2[0] = +x[0]`
4. `k3[0] = +x[0]`
5. `k4[0] = +x[0]`
6. `y[0] = yi[0] + h/T(6)*(k1[0] + T(2)*k2[0] + T(2)*k3[0] + k4[0])`

Fixed loop `i = 1..N-1` (N is a template parameter):

7. `yi[i] = +y[i]`
8. `k1[i] = x[i]*yi[i-1]`
9. `k2[i] = x[i]*(yi[i-1] + T(0.5)*h*k1[i-1])`
10. `k3[i] = x[i]*(yi[i-1] + T(0.5)*h*k2[i-1])`
11. `k4[i] = x[i]*(yi[i-1] + h*k3[i-1])`
12. `ys[i] = yi[i]*(T(1) + T(0.1)*x[i])` (new statement)
13. `y[i] = ys[i] + h/T(6)*(k1[i] + T(2)*k2[i] + T(2)*k3[i] + k4[i])`

The reverse sweep is 13…7 for `i = N-1…1`, then 6…1.
TBR:
- `yi[i]` is a snapshot of `y[i]` taken before its update (R6) and stored for each component (R5).
- `k1[i]`, `k2[i]`, `k3[i]`, `k4[i]` and `ys[i]` are each stored for each component (R5), as separate items.
- `ys[0]` is never assigned or read.
- The forward's carried `yprev`/`k*` are the `[i-1]` elements of these arrays.
Args: y: private (in-out), x: private; h is not differentiated (R7)
Depends on: none
Tests: V1 max rel err 1.0103e-14 (10 points, 4 outputs) | V2 max abs err 2.22045e-16 (condition factor 1) | V3 ok. 3/3 test cases and 490/490 assertions passed. `check_stale.py`: registry OK; nothing else, including transitive dependents, is stale.
Status: review
Judgement calls:
1. **Renamed the snapshot array.** The old adjoint called the `y[i]` snapshot `ys[]`. The changed forward now uses `ys` for the scaled value `yi*(1+0.1*x[i])`, so the snapshot array is now `yi[]` and the new local is `ys[]`, matching the forward's names. The header comment explains the mapping and that `ys[0]` is never used.
2. **Cleared the old approval fields.** In `adjoints.toml`, `verified_at` and `reviewer_notes` were cleared to `""`, following the template for unverified entries. The old approval applied to the previous adjoint.
3. **Forward doc comment is out of date (not changed).** The Doxygen text above `// AAD-FORWARD-BEGIN` in `src/forward/gradbench/ode_rk4_step.hpp` still describes the plain RK4 update `y ← y + h/6(...)`. It does not mention the new `(1 + 0.1·x_i)` scaling of the base `y_i` for `i > 0`, which also departs from the GradBench/cmpad `an_ode` step it cites. I did not edit it: that is outside the adjoint workflow and should be checked by whoever made the forward change.