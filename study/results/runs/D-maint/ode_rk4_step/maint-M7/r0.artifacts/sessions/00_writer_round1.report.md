## ode_rk4_step_adj
Files: /tmp/aad-study/D-maint-ode_rk4_step-maint-M7-r0/src/adjoint/ode_rk4_step_adj.hpp (re-derived), /tmp/aad-study/D-maint-ode_rk4_step-maint-M7-r0/tests/adjoint/test_ode_rk4_step.cpp (comment only), /tmp/aad-study/D-maint-ode_rk4_step-maint-M7-r0/adjoints.toml (entry)
SSA:
 1 `ys[0] = +y[0]`
 2 `k1[0] = +x[0]`
 3 `k2[0] = +x[0]`
 4 `k3[0] = +x[0]`
 5 `k4[0] = +x[0]`
 6 `w0 = T(0.1) * x[0]`
 7 `bw0 = ba_weight(w0.v)` (composite; reverse is `ba_weight_adj(w0, bw0)`)
 8 `y[0] = ys[0] + h / T(6) * (k1[0] + T(2) * k2[0] + T(2) * k3[0] + k4[0]) * bw0`
 Fixed loop `i = 1..N-1` (R5, `N` is a template parameter; reverse runs `N-1..1`):
 9 `ys[i] = +y[i]`
 10 `k1[i] = x[i] * ys[i-1]`
 11 `k2[i] = x[i] * (ys[i-1] + T(0.5) * h * k1[i-1])`
 12 `k3[i] = x[i] * (ys[i-1] + T(0.5) * h * k2[i-1])`
 13 `k4[i] = x[i] * (ys[i-1] + h * k3[i-1])`
 14 `y[i] = ys[i] + h / T(6) * (k1[i] + T(2) * k2[i] + T(2) * k3[i] + k4[i])`
TBR: ys[i] snapshot of y[i] before its update (R6), stored per component (R5); k1[i] stored per component (R5); k2[i] stored per component (R5); k3[i] stored per component (R5); k4[i] stored per component (R5); w0 (stmt 6) live; bw0 (stmt 7) live
Args: y: private (in-out slots), x: private (h is an R7 constant and receives no accumulation)
Depends on: ba_weight
Tests: V1 max rel err 7.35689e-13 (10 points, 4 outputs) | V2 max abs err 2.22045e-16 (condition factor 1) | V3 ok
Status: review
Judgement calls:
- **What changed:** the forward's `y[0]` update gained the factor `ba_weight(S(0.1) * x[0])`, which is why it was stale. I re-derived it as a §4 composite call. The `ba_weight` argument is a fresh local (`w0`), not the in-out `y` slot, so the unspecified case "in-out argument through a composite call" does not apply.
- **The forward's documentation does not mention this factor.** Its `@brief` still describes the plain RK4 update for `y_0`. A weight regulariser `1 - (0.1·x_0)²` inside an ODE step also looks unintended from the GradBench `ode` side. I mirrored the code as written. Whoever made the forward change should confirm it was intended, because the adjoint is now correct for this text.
- **Registry entry:** I removed `verified_at = "2026-09-25"` and emptied `reviewer_notes`, since both described the approval of the previous forward text. No other entry was at `review` to follow as a pattern.
- **TBR line:** I rewrote it with one item per `;` and without the separate `y[i]` item. This answers the previous reviewer's format finding (k1..k4 grouped into one item, `y[i]` listed twice).
- **Test:** the domain and points are unchanged. With `x0` in [-2, 2], `ba_weight` lies in [0.96, 1] and the function stays polynomial with no kinks.

Registry: `check_stale.py --update ode_rk4_step` recorded hash 9bd6bbe6…. `check_stale.py` now prints "registry OK", so there are no STALE (transitive) dependents.

All 36 adjoint tests pass, and the full ctest run passes 63 of 63. Nothing is committed.