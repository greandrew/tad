I wrote the adjoint and its test, but the test doesn't fully pass. V1 fails on one component out of 66 at N=32: rel err 1.12e-6 against a bound of 1e-6. V2 and V3 pass. The adjoint matches the forward-mode tangent to 15 digits; the failure comes from the finite-difference step in the test harness (detail below). I did not change any domain, points or tolerance to make it pass. How to handle it is your decision. `ctest -R adjoint_lorenz_rk4` will show as failed until then.

## lorenz_rk4_adj
Files: written `/tmp/aad-study/B-lorenz_rk4-no-rules-r0/src/adjoint/lorenz_rk4_adj.hpp`, `/tmp/aad-study/B-lorenz_rk4-no-rules-r0/tests/adjoint/test_lorenz_rk4.cpp`; changed `/tmp/aad-study/B-lorenz_rk4-no-rules-r0/adjoints.toml` (lorenz_rk4: `status = "review"`, hash 6eda1b438f72… recorded by `--update`)
SSA: (`h = T(0.025)` is a plain constant and is not differentiated; per-step locals are indexed `[n]`, and `x[n],y[n],z[n]` is the state after n steps)
 0a–0c. `x[0] = +x0; y[0] = +y0; z[0] = +z0`
 for n = 0..N−1:
 1. `k1x[n] = sigma*(y[n]−x[n])`  2. `k1y[n] = x[n]*(rho−z[n])−y[n]`  3. `k1z[n] = x[n]*y[n]−beta*z[n]`
 4–6. `x2/y2/z2[n] = {x,y,z}[n] + T(0.5)*h*k1{x,y,z}[n]`
 7–9. `k2{x,y,z}[n]` = right-hand side at `(x2,y2,z2)[n]`
 10–12. `x3/y3/z3[n] = {x,y,z}[n] + T(0.5)*h*k2{x,y,z}[n]`
 13–15. `k3{x,y,z}[n]` = right-hand side at `(x3,y3,z3)[n]`
 16–18. `x4/y4/z4[n] = {x,y,z}[n] + h*k3{x,y,z}[n]`
 19–21. `k4{x,y,z}[n]` = right-hand side at `(x4,y4,z4)[n]`
 22–24. `{x,y,z}[n+1] = {x,y,z}[n] + h/T(6)*(k1 + T(2)*k2 + T(2)*k3 + k4)`
 25. `out = +z[N]`
 The reverse sweep is 25, then 24…1 for n = N−1..0, then 0c, 0b, 0a.
TBR: every local is assigned once and indexed per step, so every partial operand is still live and unchanged at its reverse position. Nothing outside the function is written and no snapshot is needed. `h` is a constant. The loop has a fixed trip count N, with no branches and no recorded count.
Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform (registry `shared = []`)
Depends on: none
Tests: V1 max rel err 1.12116e-06 (lorenz_rk4<32>, 11 points, FAIL on 1 of 66 components) and 1.38611e-13 (lorenz_rk4<1>) | V2 max abs err 5.88418e-15 (<32>, condition factor 1) and 2.22045e-16 (<1>) | V3 ok (<32>) and ok (<1>)
Status: review
Judgement calls:
1. **V1 failure.** It is random point 4 (12.01, −10.61, 23.28, 8.026, 31.08, 2.742), component z0: fd = −282.115659, ad = −282.115343, err 3.16e-4 against a bound of 2.82e-4. The harness step there is h = ε^{1/3}·40 ≈ 2.4e-4.
   - I added a temporary step-halving check to the test, ran it through ctest, and then removed it. fd − ad went −3.16e-4 → −7.91e-5 → −1.98e-5 → −4.94e-6 → −1.24e-6, a factor of 4.00 per halving. That is pure O(h²) truncation, converging on the adjoint value.
   - At that point the adjoint equals the `f<dual>` tangent to 15 digits in all six components.
   - The V1 bound covers the tangent's rounding (r = 1.7e-13 here) but not the difference quotient's truncation error, which is large for 32 chaotic RK4 steps at the harness step size.
   - Options are a harness or DESIGN §9 decision, or a deliberate domain choice. Both are outside my remit, so I left the test failing.
2. **Status despite the failure.** I set `review` as instructed, even though V1 does not fully pass. Change it if you'd rather it stay `pending` until the V1 question is settled.
3. **sigma, rho, beta classed as uniform.** They are model parameters shared across an ensemble of trajectories, as with libor_pathwise's `L0` and `lam`. If each device thread carries its own parameter set, they would be private instead. Neither choice changes the adjoint code.
4. **Per-step storage.** The adjoint keeps 3·(N+1) + 21·N `ad<T>` locals, about 12 KB per thread at N=32 for double. That follows the burgers_steps precedent rather than recomputing each step.
5. **Test domain and points.** The domain is x, y ∈ [−15, 15], z ∈ [5, 40], σ ∈ [8, 12], ρ ∈ [20, 35], β ∈ [2, 3.5], taken from `tests/primal/test_lorenz_rk4.cpp`. Hand points are the classic start, the origin fixed point and a start on the z-axis. Instantiations are N=32 and N=1. There are no kinks, so the hand points are in both the V1 and V2/V3 lists. The test calls the `v1`/`v2`/`v3` drivers directly because `AAD_VERIFY_ADJOINT` cannot paste `_adj` onto `lorenz_rk4<32>`.

`check_stale.py` reports "registry OK", with no STALE (transitive) dependents. Nothing was committed.