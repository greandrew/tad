## ode_rk4_step_adj
I re-derived the adjoint for the changed forward function. V1, V2 and V3 all pass, it is registered at `status = "review"`, and `check_stale.py` now reports "registry OK". Nothing was committed.

Files:
- `/tmp/aad-study/D-maint-ode_rk4_step-maint-M4-r0/src/adjoint/ode_rk4_step_adj.hpp` (rewritten)
- `/tmp/aad-study/D-maint-ode_rk4_step-maint-M4-r0/tests/adjoint/test_ode_rk4_step.cpp` (domain, points and comment changed)
- `/tmp/aad-study/D-maint-ode_rk4_step-maint-M4-r0/adjoints.toml` (status set to review, hash updated)

SSA (loop statements 8–15 run for i = 1..N-1; reverse loop runs N-1..1, then statements 7..1):
1. `ys[0] = +y[0]` (R6 snapshot)
2. `yp[0] = +ys[0]` (the forward's `yprev = y[0]`)
3. `k1[0] = +x[0]`
4. `k2[0] = +x[0]`
5. `k3[0] = +x[0]`
6. `k4[0] = +x[0]`
7. `y[0] = ys[0] + h/T(6)*(k1[0] + T(2)*k2[0] + T(2)*k3[0] + k4[0])`
8. `ys[i] = +y[i]`
9. `k1[i] = x[i]*yp[i-1]`
10. `k2[i] = x[i]*(yp[i-1] + T(0.5)*h*k1[i-1])`
11. `k3[i] = x[i]*(yp[i-1] + T(0.5)*h*k2[i-1])`
12. `k4[i] = x[i]*(yp[i-1] + h*k3[i-1])`
13. `y[i] = ys[i] + h/T(6)*(k1[i] + T(2)*k2[i] + T(2)*k3[i] + k4[i])`
14. `b[i] = (x[i].v > x[i-1].v)` (recorded, no mirror)
15. `if (b[i]) { yp[i] = +ys[i]; } else { yp[i] = T(0.5)*ys[i]; }`

TBR: ys[i] is the snapshot of y[i] before its update (R6), stored per component (R5). yp[i], k1[i], k2[i], k3[i] and k4[i] are each stored per component (R5), listed as separate items. b[i] is recorded per component from `.v` (R4, R5). y[i] appears on a right-hand side only inside its snapshot.

Args: y: private, x: private

Depends on: none

Tests: V1 max rel err 7.86256e-15 (13 points, 4 outputs) | V2 max abs err 4.44089e-16 (condition factor 1) | V3 ok

Status: review

Judgement calls:
1. **`yprev` became its own array.** The forward's `yprev` is now a real local, `yp[]`, because the new branch can halve it. Before, it was just another name for `ys[i-1]`. `yp[0] = +ys[0]` keeps the forward's `yprev = y[0]` separate from the R6 snapshot `ys[0] = +y[0]`. That costs one extra copy but keeps the loop body the same for every i.
2. **Dead last statement kept.** `yp[N-1]` and `b[N-1]` are never read afterwards. I still assign and mirror them so the reverse sweep stays an exact mirror; that reverse statement does nothing because its adjoint is 0.
3. **Test domain narrowed.** Random-point x domains are now disjoint: x0 in [-2,-0.25], x1 in [0.25,2], x2 in [-2,0], x3 in [-2,2]. This keeps the live predicates (x1 vs x0, x2 vs x1) at least 0.25 from their thresholds, against 10h ≈ 1.2e-4. These thresholds are jumps in the value, not just kinks. As a result every random point takes b1 true and b2 false. Four hand-chosen V1 points cover all four (b1, b2) combinations, with gaps of at least 0.5. Two V2/V3-only points sit exactly on the ties x1 == x0 and x2 == x1. x3 keeps the full range because b3 only sets the dead `yp[3]`.
4. **Old approval removed from the registry.** I deleted `verified_at` and emptied `reviewer_notes`, because both described the review of the previous derivation. No `STALE (transitive)` dependents were reported.